//! The selection driver: gate once, score batches in a stable visit order,
//! keep the best per fold and band, stop at convergence.

use std::ops::ControlFlow;

use timsquery::models::FlatIdx;
use timsquery::traits::Target;
use tracing::warn;

use super::convergence::Convergence;
use super::heaps::{
    CALIBRANT_RT_BANDS,
    CalibrantPick,
    StratifiedCalibrantHeaps,
};
use super::{
    CalibrationConfig,
    RtLink,
};
use crate::ScorerQueriable;
use crate::data_sources::reference_library::ReferenceLibrary;
use crate::rt_calibration::{
    LibraryRT,
    ObservedRTSeconds,
};
use crate::scoring::phase1_dump::{
    Phase1Dump,
    Rows,
};
use crate::scoring::pipeline::{
    CalibrantWorker,
    Scorer,
};
use crate::scoring::query_bounds::QueryBounds;
use crate::scoring::skip::SkipReason;
use crate::scoring::timings::PrescoreTimings;
use crate::utils::maybe_par::BlockWorkers;

/// Fixed so a run and its calibrant-search history can be reproduced exactly.
const VISIT_ORDER_SEED: u64 = 0x05EE_D130;

/// What calibrant search and calibration read.
pub struct CalibrantInputs<'a> {
    /// The library calibrant search walks: `--calib-lib`, else the main
    /// library.
    pub library: &'a ReferenceLibrary,
    /// Places each calibrant on the main library's RT axis.
    pub link: &'a RtLink,
    pub config: &'a CalibrationConfig,
    /// Where calibrant search looks: [`QueryBounds::broad`].
    pub bounds: &'a QueryBounds,
    /// Slots per batch; the convergence stop is checked after each.
    pub batch_size: usize,
}

/// The selected calibrants and what scoring them cost.
pub struct Calibrants {
    /// Fold by fold, band by band, each band best first.
    pub picks: Vec<CalibrantPick>,
    pub timings: PrescoreTimings,
}

/// The per-batch observer stopped calibrant search after batch `batch`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Aborted {
    pub batch: usize,
}

/// The run-level calibrants after a batch merged, as the observer sees them.
pub struct CalibrantView<'a> {
    heaps: &'a StratifiedCalibrantHeaps<Option<f64>>,
}

impl<'a> CalibrantView<'a> {
    /// Fold by fold, band by band, each band best first.
    pub fn iter(&self) -> impl Iterator<Item = &'a CalibrantPick> + Clone {
        self.heaps.iter()
    }
}

/// A calibrant search over the slots that passed the range gate.
pub struct CalibrantSearch<'a, I: ScorerQueriable> {
    scorer: &'a Scorer<I>,
    inputs: &'a CalibrantInputs<'a>,
    dump: Option<&'a Phase1Dump>,
    gated: Vec<FlatIdx>,
    timings: PrescoreTimings,
}

impl<'a, I: ScorerQueriable> CalibrantSearch<'a, I> {
    /// Gates the library once, in visit order: slots outside the fragmented
    /// range ([`Scorer::admits`]) are counted as skips and never batched, so
    /// batches and visit counts (the convergence checkpoints) cover only
    /// scorable slots whatever else the library holds. With `dump`, every
    /// candidate scored is written there, accepted or not.
    pub fn new(
        scorer: &'a Scorer<I>,
        inputs: &'a CalibrantInputs<'a>,
        dump: Option<&'a Phase1Dump>,
    ) -> Self {
        assert!(inputs.batch_size > 0);
        let mut timings = PrescoreTimings::default();
        // Ordered by flat index, not source-order chunks: libraries are
        // commonly ordered by RT, sequence, or decoy variant, and a prefix
        // stop must not inherit any of those structures.
        let gated = gate(
            scorer,
            inputs.library,
            inputs.library.flats_in_stable_order(VISIT_ORDER_SEED),
            &mut timings,
        );
        Self {
            scorer,
            inputs,
            dump,
            gated,
            timings,
        }
    }

    /// The batches [`Self::run`] scores at most.
    pub fn n_batches(&self) -> usize {
        self.gated.len().div_ceil(self.inputs.batch_size)
    }

    /// Scores batch after batch. After each merge `observer` sees the
    /// run-level calibrants and may stop the search; then the convergence
    /// stop is checked, except after the last batch.
    ///
    /// # Errors
    ///
    /// [`Aborted`] when `observer` breaks.
    pub fn run(
        self,
        observer: &mut dyn FnMut(usize, CalibrantView<'_>) -> ControlFlow<()>,
    ) -> Result<Calibrants, Aborted> {
        let Self {
            scorer,
            inputs,
            dump,
            gated,
            mut timings,
        } = self;
        let library = inputs.library;
        let rt_range = library.rt_range();
        let capacity_per_band = capacity_per_rt_band(inputs.config);
        let acquisition_rt_range = scorer.acquisition_rt_range_seconds();
        let mut heaps = StratifiedCalibrantHeaps::for_library(
            capacity_per_band,
            rt_range,
            acquisition_rt_range,
        );
        let mut convergence = inputs.link.convergence_rt_range(library).and_then(|range| {
            Convergence::new(inputs.config, range, acquisition_rt_range)
                .inspect_err(|error| {
                    warn!(
                        ?error,
                        "could not initialize Phase-1 convergence; running exhaustively"
                    );
                })
                .ok()
        });
        let mut batches = BatchScorer {
            scorer,
            library,
            bounds: inputs.bounds,
            capacity_per_band,
            library_rt_range: rt_range,
            workers: BlockWorkers::new(),
            dump,
        };
        let total = gated.len();
        let mut visited = 0usize;
        for (index, batch) in gated.chunks(inputs.batch_size).enumerate() {
            visited += batch.len();
            let batch_heaps = batches.score(batch, &mut timings);
            heaps.merge_linked(batch_heaps, |pick| inputs.link.linked_rt(library, pick));
            if observer(index, CalibrantView { heaps: &heaps }).is_break() {
                return Err(Aborted { batch: index });
            }
            if visited < total
                && convergence
                    .as_mut()
                    .is_some_and(|tracker| tracker.observe(&heaps, visited))
            {
                break;
            }
        }
        assert!(visited <= total, "visited={visited} total={total}");
        Ok(Calibrants {
            picks: heaps.into_vec(),
            timings,
        })
    }
}

fn capacity_per_rt_band(config: &CalibrationConfig) -> usize {
    config.n_calibrants.div_ceil(CALIBRANT_RT_BANDS).max(1)
}

/// The slots of `flats` that pass [`Scorer::admits`], in their given order;
/// the rest are counted as skips.
fn gate<I: ScorerQueriable>(
    scorer: &Scorer<I>,
    library: &ReferenceLibrary,
    flats: Vec<FlatIdx>,
    timings: &mut PrescoreTimings,
) -> Vec<FlatIdx> {
    let n_flats = flats.len();
    let gated: Vec<FlatIdx> = flats
        .into_iter()
        .filter(|&flat| {
            let passes = scorer.admits(&library.item_at(flat));
            if !passes {
                timings
                    .skips
                    .bump(SkipReason::PrecursorOutOfFragmentedRange);
            }
            passes
        })
        .collect();
    assert!(gated.len() <= n_flats);
    timings.n_passed_filter += gated.len();
    gated
}

/// Scratch and run inputs shared by successive batches.
struct BatchScorer<'a, I: ScorerQueriable> {
    scorer: &'a Scorer<I>,
    library: &'a ReferenceLibrary,
    bounds: &'a QueryBounds,
    capacity_per_band: usize,
    library_rt_range: Option<(f32, f32)>,
    workers: BlockWorkers<CalibrantWorker>,
    dump: Option<&'a Phase1Dump>,
}

impl<I: ScorerQueriable> BatchScorer<'_, I> {
    /// Score gated slots into bounded fold- and band-stratified sets, not yet
    /// linked.
    #[cfg_attr(
        feature = "instrumentation",
        tracing::instrument(skip_all, level = "trace")
    )]
    fn score(
        &mut self,
        flats: &[FlatIdx],
        timings: &mut PrescoreTimings,
    ) -> StratifiedCalibrantHeaps<()> {
        let Self {
            scorer,
            library,
            bounds,
            capacity_per_band,
            library_rt_range,
            ref mut workers,
            dump,
        } = *self;
        let num_cycles = scorer.num_cycles();
        let acquisition_rt_range = scorer.acquisition_rt_range_seconds();
        let (heaps, batch_timings) = workers.fold_reduce(
            flats,
            || {
                tracing::debug!(
                    target: "alloc_track",
                    phase = "phase1_prescore",
                    num_cycles,
                    "worker init: CalibrantWorker"
                );
                // Calibrant extractions keep at most `TOP_N_FRAGMENTS` rows,
                // so one worker fits every batch it is reused for.
                CalibrantWorker::new(num_cycles, dump.is_some())
            },
            |worker, chunk| {
                let mut heaps = StratifiedCalibrantHeaps::for_library(
                    capacity_per_band,
                    library_rt_range,
                    acquisition_rt_range,
                );
                let mut t = PrescoreTimings::default();
                let mut rows = dump.map(|dump| Rows::new(dump, library));
                for &flat in chunk {
                    let query = library.item_at(flat);
                    match scorer.prescore_within(&query, bounds, worker, &mut t, rows.as_mut()) {
                        Ok((pick, rank)) => heaps.push(CalibrantPick {
                            flat,
                            library_rt: query.library_rt().unwrap_or(LibraryRT(f32::NAN)),
                            apex_rt: ObservedRTSeconds(pick.retention_time_ms() as f32 / 1000.0),
                            rank,
                            linked_rt: (),
                        }),
                        Err(reason) => t.skips.bump(reason),
                    }
                }
                if let Some(rows) = rows {
                    rows.write();
                }
                (heaps, t)
            },
            |(heaps, timings), (partial_heaps, partial_timings)| {
                heaps.merge_in_place(partial_heaps);
                *timings += partial_timings;
            },
        );
        *timings += batch_timings;
        heaps
    }
}

/// Test seam: one batch of every gated slot, rescored on demand with the
/// same workers, so a test can warm them and then measure one pass.
#[cfg(feature = "test-support")]
pub(crate) struct GatedBatch<'a, I: ScorerQueriable> {
    batches: BatchScorer<'a, I>,
    gated: Vec<FlatIdx>,
}

#[cfg(feature = "test-support")]
impl<'a, I: ScorerQueriable> GatedBatch<'a, I> {
    /// Gates `library`'s slots in their arena order, counting into `timings`.
    pub(crate) fn new(
        scorer: &'a Scorer<I>,
        library: &'a ReferenceLibrary,
        bounds: &'a QueryBounds,
        config: &CalibrationConfig,
        timings: &mut PrescoreTimings,
    ) -> Self {
        let gated = gate(
            scorer,
            library,
            library.geometry().flats().collect(),
            timings,
        );
        let batches = BatchScorer {
            scorer,
            library,
            bounds,
            capacity_per_band: capacity_per_rt_band(config),
            library_rt_range: library.rt_range(),
            workers: BlockWorkers::new(),
            dump: None,
        };
        Self { batches, gated }
    }

    pub(crate) fn len(&self) -> usize {
        self.gated.len()
    }

    /// Scores every gated slot as one batch; returns how many it kept.
    pub(crate) fn score(&mut self, timings: &mut PrescoreTimings) -> usize {
        self.batches.score(&self.gated, timings).iter().count()
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Gate `flats` and score them as one batch into sets of two per band.
    pub(crate) fn score_slots<I: ScorerQueriable>(
        scorer: &Scorer<I>,
        library: &ReferenceLibrary,
        bounds: &QueryBounds,
        flats: Vec<FlatIdx>,
        dump: Option<&Phase1Dump>,
    ) -> Vec<CalibrantPick<()>> {
        let mut timings = PrescoreTimings::default();
        let gated = gate(scorer, library, flats, &mut timings);
        let mut batches = BatchScorer {
            scorer,
            library,
            bounds,
            capacity_per_band: 2,
            library_rt_range: library.rt_range(),
            workers: BlockWorkers::new(),
            dump,
        };
        batches.score(&gated, &mut timings).into_vec()
    }
}
