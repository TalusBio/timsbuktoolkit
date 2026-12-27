//! The selection driver: gate once, score batches in a stable visit order,
//! keep the best per fold and band, stop at convergence.

use rt_calibration::{
    CalibrantFit,
    CurveStatus,
    LibraryRT,
    NoCurve,
    ObservedRTSeconds,
    RtCalibrationError,
    RtCalibrator,
    RtCalibratorConfig,
};
use timsquery::models::FlatIdx;
use timsquery::traits::Target;
use tracing::{
    info,
    warn,
};

use super::convergence::{
    linked_halves,
    log_batch,
};
use super::link::MIN_SHARED_FRAGMENTS;
use super::top_n::{
    CALIBRANT_RT_BANDS,
    CalibrantPick,
    StratifiedTopN,
};
use super::{
    CalibrationConfig,
    RtLink,
};
use crate::ScorerQueriable;
use crate::data_sources::reference_library::ReferenceLibrary;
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

/// What calibrant search reads.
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
    /// The RT fit of `picks`, or why there is none.
    pub fit: Result<CalibrantFit<FlatIdx>, NoCurve>,
    pub timings: PrescoreTimings,
}

/// A calibrant search over the slots that passed the range gate.
pub struct CalibrantSearch<'a, I: ScorerQueriable> {
    scorer: &'a Scorer<I>,
    inputs: &'a CalibrantInputs<'a>,
    dump: Option<&'a Phase1Dump>,
    gated: Vec<FlatIdx>,
    calibrator: RtCalibrator<FlatIdx>,
    timings: PrescoreTimings,
}

impl<'a, I: ScorerQueriable> CalibrantSearch<'a, I> {
    /// Gates the library once, in visit order: slots outside the fragmented
    /// range ([`Scorer::admits`]) are counted as skips and never batched, so
    /// batches and visit counts (the convergence checkpoints) cover only
    /// scorable slots whatever else the library holds. With `dump`, every
    /// candidate scored is written there, accepted or not.
    ///
    /// # Errors
    ///
    /// A `grid_size` or `min_rt_tolerance_minutes` no RT fit can use.
    pub fn new(
        scorer: &'a Scorer<I>,
        inputs: &'a CalibrantInputs<'a>,
        dump: Option<&'a Phase1Dump>,
    ) -> Result<Self, RtCalibrationError> {
        assert!(inputs.batch_size > 0);
        let calibrator = RtCalibrator::new(RtCalibratorConfig {
            grid_bins: inputs.config.grid_size,
            lookback: inputs.config.dp_lookback,
            min_half_width_seconds: f64::from(inputs.config.min_rt_tolerance_minutes) * 60.0,
        })?;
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
        Ok(Self {
            scorer,
            inputs,
            dump,
            gated,
            calibrator,
            timings,
        })
    }

    /// The batches [`Self::run`] scores at most.
    pub fn n_batches(&self) -> usize {
        self.gated.len().div_ceil(self.inputs.batch_size)
    }

    /// Scores batch after batch until the RT curve settles or the library
    /// ends. `batch_done` is called after each batch.
    pub fn run(self, batch_done: &mut dyn FnMut()) -> Calibrants {
        let Self {
            scorer,
            inputs,
            dump,
            gated,
            mut calibrator,
            mut timings,
        } = self;
        let library = inputs.library;
        let rt_range = library.rt_range();
        let capacity_per_band = capacity_per_rt_band(inputs.config);
        let acquisition_rt_range = scorer.acquisition_rt_range_seconds();
        let mut heaps =
            StratifiedTopN::for_library(capacity_per_band, rt_range, acquisition_rt_range);
        let mut batches = CalibrantBatchScorer {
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
        for batch in gated.chunks(inputs.batch_size) {
            visited += batch.len();
            let batch_heaps = batches.score(batch, &mut timings);
            heaps.merge_linked(batch_heaps, |pick| inputs.link.linked_rt(library, pick));
            batch_done();
            // Observed after the last batch too: its fit is the search's curve.
            let status = calibrator.observe(&linked_halves(&heaps));
            log_batch(&calibrator.state(), status, visited, total);
            if let CurveStatus::Settled(_) = status {
                info!(visited, total, "The RT curve has settled");
                break;
            }
        }
        assert!(visited <= total, "visited={visited} total={total}");
        let picks = heaps.into_vec();
        if inputs.link.matches_main() {
            report_match_rate(&picks);
        }
        let fit = calibrator.fit();
        if let Err(reason) = &fit {
            warn!("Every library entry will be searched over the whole run: {reason}");
        }
        Calibrants {
            picks,
            fit,
            timings,
        }
    }
}

/// How many calibrants of a separate library have an RT on the main one's axis.
fn report_match_rate(picks: &[CalibrantPick]) {
    let total = picks.len();
    let matched = picks.iter().filter(|p| p.linked_rt.is_some()).count();
    let rate = matched as f64 / total.max(1) as f64;
    if matched < 2 || rate < 0.10 {
        warn!(
            "Calibration: only {matched}/{total} calibrants ({:.1}%) matched the main speclib (>= {MIN_SHARED_FRAGMENTS} shared fragments). \
             RT fitting may fail; m/z and mobility calibration still run. Common causes: main speclib \
             entries carry < {MIN_SHARED_FRAGMENTS} usable fragments (e.g. over-aggressive fragment filtering on load), or the \
             calib lib and main speclib m/z scales don't align.",
            rate * 100.0,
        );
    } else {
        info!(
            "Calibration: {matched} of {total} calibrants matched in main speclib (>={MIN_SHARED_FRAGMENTS} shared fragments)"
        );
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
struct CalibrantBatchScorer<'a, I: ScorerQueriable> {
    scorer: &'a Scorer<I>,
    library: &'a ReferenceLibrary,
    bounds: &'a QueryBounds,
    capacity_per_band: usize,
    library_rt_range: Option<(f32, f32)>,
    workers: BlockWorkers<CalibrantWorker>,
    dump: Option<&'a Phase1Dump>,
}

impl<I: ScorerQueriable> CalibrantBatchScorer<'_, I> {
    /// Score gated slots into bounded fold- and band-stratified sets, not yet
    /// linked.
    #[cfg_attr(
        feature = "instrumentation",
        tracing::instrument(skip_all, level = "trace")
    )]
    fn score(&mut self, flats: &[FlatIdx], timings: &mut PrescoreTimings) -> StratifiedTopN<()> {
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
                CalibrantWorker::new(library.ion_limits(), num_cycles, dump.is_some())
            },
            |worker, chunk| {
                let mut heaps = StratifiedTopN::for_library(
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
        let mut batches = CalibrantBatchScorer {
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
