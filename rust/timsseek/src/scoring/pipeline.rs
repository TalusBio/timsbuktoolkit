//! Peptide scoring pipeline.
//!
//! # Performance-Critical Design: Buffer Reuse
//!
//! The scoring pipeline processes thousands of peptide queries per second. To achieve this
//! throughput, it's critical to minimize allocations in the hot path.
//!
//! One worker per Rayon thread and consumer, reused across blocks and batches
//! (without Rayon, one worker scores the entire batch):
//! - [`CalibrantWorker`]: extraction scratch and raw trace buffers; apex
//!   measurement scratch only when the calibrant dump is on.
//! - [`MainWorker`]: extraction scratch, trace buffers (smoothing buffers only
//!   when main scoring smooths), apex measurement scratch and the
//!   [`SpectrumScratch`] collectors.
//!
//! ## Scoring Pipeline
//!
//! 1. **Calibrant search**: broad extraction, raw fill, [`profile_argmax`],
//!    and the [`calibrant_rank`] at the pick.
//! 2. **Main scoring**, one kernel per query: [`Scorer::admits`], extraction
//!    within the bounds, fill, [`profile_argmax`], [`measure_apex`], Poisson
//!    evidence on the raw pick, the apex spectrum and optional transmission,
//!    and `assemble_row`; or a reject with its stage.

use super::blocks::apex_profile::ApexProfile;
use super::blocks::by_ions::{
    ByIonRun,
    ByIons,
};
use super::blocks::transmission::{
    Profile,
    Sweep,
    Transmission,
};
use crate::calibration::ScoringCalibration;
use crate::data_sources::reference_library::{
    ExpectedIntensity,
    RefQuery,
    ReferenceLibrary,
};
use crate::errors::TimsSeekError;
use crate::scoring::query_bounds::QueryBounds;
use crate::traits::BatchIndex;
use crate::utils::maybe_par::{
    self,
    BlockWorkers,
};
use crate::{
    IonAnnot,
    ScorerQueriable,
    timed,
};
use std::collections::HashMap;
use std::sync::Mutex;
use timscentroid::rt_mapping::{
    MS1CycleIndex,
    RTIndex,
};
use timsquery::models::FlatIdx;
use timsquery::traits::{
    KeyLike,
    Target,
};
use timsquery::utils::TupleRange;
use timsquery::{
    ExtractionQuery,
    IonLimits,
    ResolvedRt,
};

use super::accumulator::IonSearchAccumulator;
use super::apex_finding::{
    ApexBlocks,
    ApexScratch,
    Extraction,
    Located,
    Pick,
    measure_apex,
    profile_argmax,
};
use super::blocks::counts::FinalizeCounts;
use super::blocks::identity::Identity;
use super::blocks::poisson::{
    PoissonEvidence,
    measure_poisson,
};
use super::blocks::rt::Rt;
use super::blocks::scan_fit::ScanFitScores;
use super::blocks::shadow::ShadowScores;
use super::params::ScoringParams;
use super::phase1_record::Phase1Record;
use super::rank::{
    RankScore,
    calibrant_rank,
};
use super::results::{
    ApexLocation,
    ScoredCandidate,
    ScoringFields,
};
use super::scan_fit::ScanFitRun;
use super::skip::{
    SkipCounts,
    SkipReason,
    apex_error_to_skip,
};
use super::spectrum::{
    SpectralBlocks,
    SpectrumScratch,
};
use super::timings::{
    PrescoreTimings,
    ScoreTimings,
};
use super::traces::{
    Smoothing,
    TraceBuffers,
    TraceSpec,
};

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Phase3Stage {
    #[default]
    PrecursorRange,
    ExpectedFragments,
    Extraction,
    Apex,
    Finalize,
    Scored,
}

/// One selected scoring slot's Phase 3 outcome. The caller preallocates slots
/// so scoring records only requested candidates, including prefilter rejects.
#[derive(Debug, Default)]
pub struct Phase3Trace {
    pub stage: Phase3Stage,
    pub skip: Option<SkipReason>,
    pub rt_window: Option<ResolvedRt>,
    pub main_score: Option<f32>,
    pub apex_rt_seconds: Option<f32>,
    pub matched_fragments: Option<u8>,
}

impl Phase3Trace {
    /// Records a candidate's outcome: the stage that rejected it and why, or
    /// the apex snapshot of its row.
    fn record(&mut self, outcome: &Result<ScoredCandidate, Rejected>) {
        match outcome {
            Ok(candidate) => {
                let scoring = &candidate.scoring;
                self.stage = Phase3Stage::Scored;
                self.main_score = Some(scoring.primary.main_score);
                self.apex_rt_seconds = Some(scoring.rt.obs_rt_seconds);
                self.matched_fragments = Some(scoring.finalize_counts.n_scored_fragments);
            }
            Err(rejected) => {
                self.stage = rejected.stage;
                self.skip = Some(rejected.reason);
            }
        }
    }
}

/// Where and why main scoring rejected a candidate.
#[derive(Debug, Clone, Copy)]
struct Rejected {
    stage: Phase3Stage,
    reason: SkipReason,
}

impl Rejected {
    fn at(stage: Phase3Stage) -> impl Fn(SkipReason) -> Self {
        move |reason| Self { stage, reason }
    }
}

struct BatchScoring<'a> {
    calibration: &'a ScoringCalibration,
    sweep: Option<Sweep>,
    scan_fit: ScanFitRun<'a>,
}

type TraceSlots = HashMap<FlatIdx, Mutex<Phase3Trace>>;

/// Scratch and run inputs shared by successive Phase 3 batches.
pub struct BatchScorer<'a, I: BatchIndex> {
    scorer: &'a Scorer<I>,
    library: &'a ReferenceLibrary,
    batch: BatchScoring<'a>,
    traces: Option<&'a TraceSlots>,
    workers: BlockWorkers<MainWorker>,
}

impl<'a, I: BatchIndex> BatchScorer<'a, I> {
    pub fn library(&self) -> &'a ReferenceLibrary {
        self.library
    }

    /// Maximum rows across all batches of this library.
    pub fn result_bound(&self) -> usize {
        self.scorer.count_in_fragmented_range(self.library)
    }

    /// Finish the run with the same windows, calibration and library used for extraction.
    pub fn fit_scans(self, rows: &mut [ScoredCandidate]) -> Result<(), TimsSeekError> {
        drop(self.workers);
        self.batch.scan_fit.score(rows, self.library)
    }

    pub fn score(&mut self, flats: &[FlatIdx]) -> (Vec<ScoredCandidate>, ScoreTimings, SkipCounts) {
        if self.traces.is_some() {
            self.score_batch::<true>(flats)
        } else {
            self.score_batch::<false>(flats)
        }
    }

    fn score_batch<const TRACE: bool>(
        &mut self,
        flats: &[FlatIdx],
    ) -> (Vec<ScoredCandidate>, ScoreTimings, SkipCounts) {
        let Self {
            scorer,
            library,
            ref batch,
            traces,
            ref mut workers,
        } = *self;
        let num_cycles = scorer.num_cycles();
        let results = workers.fold_reduce(
            flats,
            || {
                tracing::debug!(
                    target: "alloc_track",
                    phase = "phase3_score",
                    num_cycles,
                    max_frags = TOP_N_FRAGMENTS,
                    "worker init: MainWorker"
                );
                MainWorker::new(library.ion_limits(), num_cycles, scorer.scoring.main)
            },
            |worker, chunk| {
                let mut acc = IonSearchAccumulator::default();
                for &flat in chunk {
                    let query = library.item_at(flat);
                    let mut trace = if TRACE {
                        traces
                            .expect("traced batch has trace slots")
                            .get(&flat)
                            .map(|entry| entry.lock().expect("trace slot poisoned"))
                    } else {
                        None
                    };
                    let _span =
                        tracing::span!(tracing::Level::TRACE, "score_calibrated_item").entered();
                    let mut timings = ScoreTimings::default();
                    let result = scorer.score_main::<TRACE>(
                        &query,
                        flat,
                        batch,
                        worker,
                        &mut timings,
                        trace.as_deref_mut(),
                    );
                    if TRACE && let Some(mut trace) = trace {
                        trace.record(&result);
                    }
                    acc.fold((result.map_err(|rejected| rejected.reason), timings));
                }
                acc
            },
            IonSearchAccumulator::merge,
        );
        (results.res, results.timings, results.skips)
    }
}

/// One calibrant-search thread's scratch: the broad extraction and raw trace
/// buffers, plus apex measurement scratch only when the calibrant dump is on.
pub struct CalibrantWorker {
    pub(crate) extraction: Extraction<IonAnnot>,
    pub(crate) traces: TraceBuffers,
    dump: Option<ApexScratch>,
}

impl CalibrantWorker {
    /// Scratch for queries of up to `limits` ions and `num_cycles`
    /// cycles; `dumping` adds the measurement scratch the calibrant dump reads.
    #[must_use]
    pub fn new(limits: IonLimits, num_cycles: usize, dumping: bool) -> Self {
        let spec = TraceSpec::new(Smoothing::Off);
        Self {
            extraction: Extraction::with_capacity(limits, num_cycles),
            traces: TraceBuffers::new(spec, num_cycles, TOP_N_FRAGMENTS),
            dump: dumping.then(|| ApexScratch::new(TOP_N_FRAGMENTS)),
        }
    }
}

/// One main-scoring thread's scratch: the extraction, trace buffers
/// (smoothing buffers only when `spec` smooths), apex measurement scratch
/// and the at-apex spectrum collectors.
pub struct MainWorker {
    profile: Option<Profile>,
    pub(crate) extraction: Extraction<IonAnnot>,
    pub(crate) traces: TraceBuffers,
    pub(crate) apex: ApexScratch,
    pub(crate) spectrum: SpectrumScratch,
}

impl MainWorker {
    /// Scratch for queries of up to `limits` ions and `num_cycles` cycles,
    /// filled with `spec` (`[scoring.main]`).
    #[must_use]
    pub fn new(limits: IonLimits, num_cycles: usize, spec: TraceSpec) -> Self {
        Self {
            extraction: Extraction::with_capacity(limits, num_cycles),
            traces: TraceBuffers::new(spec, num_cycles, TOP_N_FRAGMENTS),
            apex: ApexScratch::new(TOP_N_FRAGMENTS),
            spectrum: SpectrumScratch::new(limits),
            profile: None,
        }
    }
}

/// Number of top fragments to retain for scoring (by predicted intensity).
pub const TOP_N_FRAGMENTS: usize = 8;

/// Library-only pre-gate: reject peptides whose library entry carries no
/// predicted fragments before doing any extraction work. Shared by the
/// broad (prescore) and calibrated (score_calibrated) paths so the two
/// don't drift.
#[inline]
fn gate_expected_fragments(query: &RefQuery<'_>) -> Result<(), SkipReason> {
    if query.fragment_count() == 0 {
        return Err(SkipReason::NoExpectedFragments);
    }
    Ok(())
}

/// The row of one scored query: identity and library RT from `query`; the
/// calibrated RT (the primary window's center, NaN on the full run), the
/// observed apex RT and the scored fragment count from `located`; the measured
/// blocks moved in. Without a scoreable mobility axis (mzML/FAIMS) the
/// observed mobility is a sentinel, so every mobility feature is NaN.
fn assemble_row<K: KeyLike>(
    query: &RefQuery<'_>,
    located: &Located<'_, K>,
    apex: ApexBlocks,
    poisson: PoissonEvidence,
    spectral: SpectralBlocks,
    transmission: Transmission,
    mobility_scoreable: bool,
) -> ScoringFields {
    let ApexBlocks {
        peak_width_cycles: _,
        evidence,
        features,
        primary,
        counts,
        intensities,
        apex_lazy,
    } = apex;
    let SpectralBlocks {
        mobility,
        ion_errors,
        rel_intensities,
        secondary_lazy,
    } = spectral;
    let chromatograms = &located.extraction().chromatograms;
    let n_scored_fragments = u8::try_from(chromatograms.fragments.num_ions())
        .expect("pruned extractions keep at most TOP_N_FRAGMENTS fragment rows");
    let mut row = ScoringFields {
        identity: Identity::of(query),
        rt: Rt::new(
            query.library_rt().map_or(f32::NAN, |rt| rt.0),
            chromatograms.rt.center().map_or(f32::NAN, |rt| rt.0),
            located.pick().retention_time_ms() as f32 / 1000.0,
        ),
        mobility,
        primary,
        evidence,
        features,
        apex_lazy,
        secondary_lazy,
        counts,
        finalize_counts: FinalizeCounts { n_scored_fragments },
        intensities,
        ion_errors,
        rel_intensities,
        shadow: ShadowScores::default(),
        scan_fit: ScanFitScores::default(),
        transmission,
        apex_profile: ApexProfile::measure(located.extraction(), located.pick().cycle()),
        // Filled after competition, on the winners.
        by_ions: ByIons::MISSING,
        poisson,
    };
    if !mobility_scoreable {
        row.neutralize_mobility();
    }
    row
}

/// The index and the fragmented precursor range scoring runs against.
pub struct Scorer<I: ScorerQueriable> {
    /// Indexed peak data that implements the required query aggregators.
    pub index: I,

    /// m/z range where peptides were fragmented.
    /// Queries with precursors outside this range are filtered out.
    pub fragmented_range: TupleRange<f64>,

    /// Main-scoring parameters (`[scoring]`). Calibrant search ignores them.
    pub scoring: ScoringParams,
}

impl<I: ScorerQueriable> Scorer<I> {
    /// The precursor-range gate shared by Phase 1 and Phase 3: a query is
    /// scored only when an m/z it is isolated at lies in the acquisition's
    /// fragmented range. Phase 3 rejects the rest as
    /// [`SkipReason::PrecursorOutOfFragmentedRange`], its first check.
    ///
    /// The predicate is [`timsquery::models::precursor_in_fragmented_range`].
    /// A library load keeps a superset of what passes here (a padded range
    /// widened by the charge-1 decoy and isotope reach, tested on the mono), so
    /// this gate still runs on a filtered library and still skips its edge rows.
    pub fn admits(&self, query: &RefQuery<'_>) -> bool {
        timsquery::models::precursor_in_fragmented_range(
            self.fragmented_range,
            query.mono_precursor_mz(),
        )
    }

    /// Library entries that pass [`Self::admits`].
    ///
    /// Phase 3 yields at most one result per entry and none for an entry the
    /// gate rejects, so this is an upper bound on its result count.
    pub fn count_in_fragmented_range(&self, library: &ReferenceLibrary) -> usize {
        let count = library.iter().filter(|query| self.admits(query)).count();
        assert!(
            count <= library.len(),
            "count={count} len={}",
            library.len()
        );
        count
    }

    pub fn acquisition_rt_range_seconds(&self) -> (f64, f64) {
        let (lo, hi) = self.index.ms1_cycle_mapping().range_milis();
        (lo as f64 / 1000.0, hi as f64 / 1000.0)
    }

    /// Main scoring of one query within the calibrated bounds: the range gate, the
    /// primary extraction, the pick and its apex blocks, Poisson evidence,
    /// the at-apex spectrum and the row. A traced candidate gets its
    /// extraction window written here; the caller records the outcome.
    #[cfg_attr(
        feature = "instrumentation",
        tracing::instrument(skip_all, level = "trace")
    )]
    fn score_main<const TRACE: bool>(
        &self,
        query: &RefQuery<'_>,
        flat: FlatIdx,
        batch: &BatchScoring<'_>,
        worker: &mut MainWorker,
        timings: &mut ScoreTimings,
        trace: Option<&mut Phase3Trace>,
    ) -> Result<ScoredCandidate, Rejected>
    where
        I: BatchIndex,
    {
        if !self.admits(query) {
            return Err(Rejected {
                stage: Phase3Stage::PrecursorRange,
                reason: SkipReason::PrecursorOutOfFragmentedRange,
            });
        }
        gate_expected_fragments(query).map_err(Rejected::at(Phase3Stage::ExpectedFragments))?;
        let bounds = batch.calibration.bounds();
        let MainWorker {
            extraction,
            traces,
            apex: apex_scratch,
            spectrum,
            profile,
        } = worker;

        let extracted = timed!(
            timings.extraction,
            tracing::span!(
                tracing::Level::TRACE,
                "score_calibrated::chromatogram_extraction"
            )
            .in_scope(|| {
                super::extraction::build_extraction_into(
                    &mut *extraction,
                    &ExtractionQuery::new(
                        query,
                        bounds.primary(query.library_rt())?,
                        bounds.primary_mobility(query),
                    ),
                    &self.index,
                    bounds.peak(),
                )
            })
        );
        if TRACE
            && let Some(trace) = trace
            && matches!(
                extracted,
                Ok(()) | Err(SkipReason::FragmentsOutsideScanRange | SkipReason::NoObservedSignal)
            )
        {
            // These outcomes all reached a freshly reset collector.
            trace.rt_window = Some(extraction.chromatograms.rt);
        }
        extracted.map_err(Rejected::at(Phase3Stage::Extraction))?;
        let extraction = &*extraction;

        let (located, apex, poisson) = timed!(
            timings.scoring,
            tracing::span!(tracing::Level::TRACE, "score_calibrated::apex_scoring").in_scope(
                move || {
                    let located = Located::new(traces.fill(extraction), profile_argmax, &|idx| {
                        self.map_rt_index_to_milis(idx)
                    })?;
                    let apex = measure_apex(&located, apex_scratch)?;
                    let poisson = measure_poisson(
                        &located,
                        query.iter_expected_fragments(),
                        batch.calibration,
                    );
                    Ok::<_, crate::errors::DataProcessingError>((located, apex, poisson))
                },
            )
        )
        .map_err(|e| Rejected {
            stage: Phase3Stage::Apex,
            reason: apex_error_to_skip(&e),
        })?;
        let pick = *located.pick();

        let (spectral, transmission) = timed!(
            timings.spectral_query,
            tracing::span!(
                tracing::Level::TRACE,
                "score_calibrated::apex_spectrum_extraction"
            )
            .in_scope(|| {
                spectrum.measure_at_apex(
                    &self.index,
                    query,
                    &located,
                    bounds,
                    batch.sweep.as_ref(),
                    profile,
                )
            })
        );

        let scan_context = batch.scan_fit.context(
            query,
            flat,
            extraction.chromatograms.cycle_offset(),
            pick.cycle(),
            apex.peak_width_cycles,
        );
        let scoring = timed!(
            timings.assembly,
            tracing::span!(tracing::Level::TRACE, "score_calibrated::assemble_row").in_scope(
                || {
                    assemble_row(
                        query,
                        &located,
                        apex,
                        poisson,
                        spectral,
                        transmission,
                        self.index.mobility_kind().is_scoreable(),
                    )
                }
            )
        );
        Ok(ScoredCandidate {
            scoring,
            scan_context,
            apex: Some(ApexLocation {
                flat,
                cycle: u32::try_from(extraction.chromatograms.cycle_offset() + pick.cycle())
                    .expect("apex lies on the u32 cycle axis"),
            }),
            meta: None,
        })
    }

    /// Create a scorer that keeps its scratch across Phase 3 batches.
    pub fn batch_scorer<'a>(
        &'a self,
        library: &'a ReferenceLibrary,
        calibration: &'a ScoringCalibration,
        traces: Option<&'a TraceSlots>,
    ) -> Result<BatchScorer<'a, I>, TimsSeekError>
    where
        I: BatchIndex,
    {
        Ok(BatchScorer {
            scorer: self,
            library,
            batch: BatchScoring {
                calibration,
                sweep: Sweep::detect(&self.index),
                scan_fit: self.prepare_scan_fit(calibration.bounds())?,
            },
            traces,
            workers: BlockWorkers::new(),
        })
    }

    /// Measure b/y ion evidence at each row's apex. Run it on competition
    /// winners: nothing before rescoring reads it. Reorders `rows` so that
    /// neighbours read the same peaks.
    pub fn score_by_ions(
        &self,
        rows: &mut [ScoredCandidate],
        library: &ReferenceLibrary,
        calibration: &ScoringCalibration,
    ) where
        I: BatchIndex,
    {
        let bounds = calibration.bounds();
        let Some(run) = ByIonRun::new(&self.index, library, bounds.peak()) else {
            return;
        };
        let apex = |row: &ScoredCandidate| row.apex.expect("main scoring located the apex");
        maybe_par::sort_by_cached_key(rows, |row| {
            (
                run.first_group(row.scoring.identity.precursor_mz),
                apex(row).cycle,
            )
        });
        maybe_par::for_each_mut(rows, |row| {
            let at = apex(row);
            row.scoring.by_ions = run.measure(
                &library.item_at(at.flat),
                at.cycle as usize,
                bounds.refined_mobility(
                    Some(row.scoring.mobility.obs_mobility).filter(|ook0| ook0.is_finite()),
                ),
            );
        });
    }

    /// Bind the feature lanes and extraction to the same acquisition. The
    /// plan only borrows the library and can outlive the phase 3 trace slots.
    pub fn batch_scorer_with_plan<'a, 'lib: 'a>(
        &'a self,
        library: &'lib ReferenceLibrary,
        calibration: &'a ScoringCalibration,
        traces: Option<&'a TraceSlots>,
    ) -> Result<(super::RunPlan<'lib>, BatchScorer<'a, I>), TimsSeekError>
    where
        I: BatchIndex,
    {
        let batches = self.batch_scorer(library, calibration, traces)?;
        let plan = super::RunPlan::with_transmission(library, batches.batch.sweep.is_some());
        Ok((plan, batches))
    }

    /// Calibrant search for one query: the pick and the calibrant rank at
    /// it. With `rows` (dumping), the candidate is appended there: its apex
    /// measurement when it has a pick, else why it has none.
    #[cfg_attr(
        feature = "instrumentation",
        tracing::instrument(name = "prescore", skip_all, level = "trace")
    )]
    pub(crate) fn prescore_within(
        &self,
        query: &RefQuery<'_>,
        bounds: &QueryBounds,
        worker: &mut CalibrantWorker,
        timings: &mut PrescoreTimings,
        rows: Option<&mut super::phase1_dump::Rows<'_>>,
    ) -> Result<(Pick, RankScore), SkipReason> {
        let CalibrantWorker {
            extraction,
            traces,
            dump,
        } = worker;
        let result = self.locate_calibrant(query, bounds, extraction, traces, timings);
        if let Some(rows) = rows {
            let record = match &result {
                Ok((located, rank)) => Ok(Phase1Record::measure(
                    located,
                    *rank,
                    dump.as_mut()
                        .expect("a dumping worker has measurement scratch"),
                )),
                Err(reason) => Err(*reason),
            };
            rows.push(query, record);
        }
        result.map(|(located, rank)| (*located.pick(), rank))
    }

    /// Extraction, raw fill, pick and calibrant rank for one query.
    fn locate_calibrant<'w>(
        &self,
        query: &RefQuery<'_>,
        bounds: &QueryBounds,
        extraction: &'w mut Extraction<IonAnnot>,
        traces: &'w mut TraceBuffers,
        timings: &mut PrescoreTimings,
    ) -> Result<(Located<'w, IonAnnot>, RankScore), SkipReason> {
        assert!(!traces.smooths(), "calibrant fills are raw");
        gate_expected_fragments(query)?;

        timed!(
            timings.extraction,
            tracing::span!(tracing::Level::TRACE, "prescore::extraction").in_scope(|| {
                super::extraction::build_extraction_into(
                    &mut *extraction,
                    &ExtractionQuery::new(
                        query,
                        bounds.primary(query.library_rt())?,
                        bounds.primary_mobility(query),
                    ),
                    &self.index,
                    bounds.peak(),
                )
            })
        )?;
        let extraction: &'w Extraction<IonAnnot> = extraction;

        let result = timed!(
            timings.scoring,
            tracing::span!(tracing::Level::TRACE, "prescore::scoring").in_scope(move || {
                let located = Located::new(traces.fill(extraction), profile_argmax, &|idx| {
                    self.map_rt_index_to_milis(idx)
                })?;
                let rank = calibrant_rank(&located)?;
                Ok((located, rank))
            })
        )
        .map_err(|e| apex_error_to_skip(&e));

        if result.is_ok() {
            timings.n_scored += 1;
        }
        result
    }

    fn map_rt_index_to_milis(&self, rt_index: usize) -> u32 {
        self.index
            .ms1_cycle_mapping()
            .rt_milis_for_index(&MS1CycleIndex::new(rt_index as u32))
            .expect("extraction cycles are clamped to the run's cycle mapping")
    }

    pub(crate) fn num_cycles(&self) -> usize {
        self.index.ms1_cycle_mapping().len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data_sources::reference_library::ReferenceLibrary;
    use timsquery::models::capabilities::TargetCapabilities;
    use timsquery::models::{
        Row,
        TargetColumnsBuilder,
    };

    fn tiny_lazy_lib() -> ReferenceLibrary {
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        geom.push_row(Row {
            precursor_mz: 900.4,
            charge: 2,
            rt: Some(timsquery::models::RtCoordinate::seconds(1.0)),
            mobility: Some(1.0),
            frags: &[
                (IonAnnot::try_from("y3").unwrap(), 300.0),
                (IonAnnot::try_from("y8").unwrap(), 800.0),
            ],
            analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEPTIDEK").as_input(),
            ..Default::default()
        });
        // `Force` so the arena derives the decoy variants these tests score.
        let geom = geom
            .seal(crate::models::DecoyPolicy::Force)
            .expect("fixture ids are usable");
        ReferenceLibrary::from_sealed_arena(timsquery::serde::TargetTable::Mzpaf {
            geom,
            frag_intens: Some(vec![1.0, 0.5]),
        })
        .expect("fixture is a valid reference library")
    }

    /// A row assembled from a real pick on a seven-cycle extraction (full-run
    /// window) and fixed spectral blocks, its mobility axis scoreable or not.
    fn assembled(main_score: f32, mobility_scoreable: bool) -> ScoringFields {
        use super::super::apex_finding::tests::{
            extraction,
            rt_ms,
        };
        use super::super::blocks::ion_errors::IonErrors;
        use super::super::blocks::lazy::SecondaryLazyScores;
        use super::super::blocks::mobility::Mobility;
        use super::super::blocks::relative_intensities::RelativeIntensities;

        let lib = tiny_lazy_lib();
        let query = lib.item_at(lib.geometry().flats().next().unwrap());
        let candidate = extraction(
            &[0.0, 1.0, 4.0, 21.0, 7.0, 1.0, 0.0],
            &[0.0, 1.0, 1.0, 8.0, 2.0, 0.0, 0.0],
        );
        let mut traces = TraceBuffers::new(TraceSpec::new(Smoothing::Off), 7, 1);
        let located = Located::new(traces.fill(&candidate), profile_argmax, &rt_ms).unwrap();
        let mut apex = measure_apex(&located, &mut ApexScratch::new(1)).unwrap();
        apex.primary.main_score = main_score;
        let spectral = SpectralBlocks {
            mobility: Mobility {
                obs_mobility: 1.01,
                delta_ms1_ms2_mobility: 0.02,
                sq_delta_ms1_ms2_mobility: 0.0004,
            },
            ion_errors: IonErrors {
                ms2_mz_errors: [1.5; super::super::NUM_MS2_IONS],
                ms2_mobility_errors: [0.5; super::super::NUM_MS2_IONS],
                ms1_mz_errors: [2.5; super::super::NUM_MS1_IONS],
                ms1_mobility_errors: [0.25; super::super::NUM_MS1_IONS],
            },
            rel_intensities: RelativeIntensities::sample_default(),
            secondary_lazy: SecondaryLazyScores::sample_default(),
        };
        assemble_row(
            &query,
            &located,
            apex,
            PoissonEvidence::MISSING,
            spectral,
            Transmission::MISSING,
            mobility_scoreable,
        )
    }

    #[test]
    fn rows_without_a_scoreable_mobility_axis_drop_only_mobility_features() {
        let tims = assembled(5.0, true);
        let mzml = assembled(5.0, false);

        assert_eq!(tims.identity.precursor_mobility, 1.0);
        assert_eq!(tims.mobility.obs_mobility, 1.01);
        assert_eq!(tims.ion_errors.ms2_mobility_errors[0], 0.5);
        assert!(mzml.identity.precursor_mobility.is_nan());
        assert!(mzml.mobility.obs_mobility.is_nan());
        assert!(mzml.mobility.delta_ms1_ms2_mobility.is_nan());
        assert!(mzml.mobility.sq_delta_ms1_ms2_mobility.is_nan());
        assert!(
            mzml.ion_errors
                .ms2_mobility_errors
                .iter()
                .all(|e| e.is_nan())
        );
        assert!(
            mzml.ion_errors
                .ms1_mobility_errors
                .iter()
                .all(|e| e.is_nan())
        );

        // Everything else is the same row: the m/z errors, and every block
        // the axis does not feed.
        assert_eq!(mzml.ion_errors.ms2_mz_errors, tims.ion_errors.ms2_mz_errors);
        assert_eq!(mzml.ion_errors.ms1_mz_errors, tims.ion_errors.ms1_mz_errors);
        let other_lanes = |row: &ScoringFields| {
            let mut lanes = row.rt.nonlinear_feature_array().to_vec();
            lanes.extend(row.primary.nonlinear_feature_array());
            lanes.extend(row.evidence.nonlinear_feature_array());
            lanes.extend(row.features.nonlinear_feature_array());
            lanes.extend(row.counts.nonlinear_feature_array());
            lanes.extend(row.finalize_counts.nonlinear_feature_array());
            lanes.extend(row.intensities.nonlinear_feature_array());
            lanes.extend(row.rel_intensities.nonlinear_feature_array());
            lanes.extend(row.secondary_lazy.linear_feature_array());
            lanes.extend(row.apex_lazy.linear_feature_array());
            lanes.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        };
        assert_eq!(other_lanes(&mzml), other_lanes(&tims));

        // RT: the pick's, and NaN calibrated RT on a full-run window.
        assert_eq!(tims.rt.obs_rt_seconds, 3.0);
        assert!(tims.rt.calibrated_rt_seconds.is_nan());
        assert_eq!(tims.finalize_counts.n_scored_fragments, 1);
    }

    #[test]
    fn an_infinite_main_score_keeps_its_rank() {
        let infinite = assembled(f32::INFINITY, true);
        let finite = assembled(f32::MAX, true);
        assert_eq!(infinite.primary.rank(), f32::INFINITY);
        assert!(
            infinite
                .primary
                .rank()
                .total_cmp(&finite.primary.rank())
                .is_gt()
        );
    }

    /// One MS2 window over 440-560 m/z with a single peak, so Phase 3 can run
    /// end to end without calibration.
    fn one_window_scorer() -> Scorer<timscentroid::IndexedTimstofPeaks> {
        use timscentroid::geometry::QuadrupoleIsolationScheme;
        use timscentroid::indexing::{
            IndexedPeak,
            IndexedPeakGroup,
        };
        use timscentroid::rt_mapping::{
            CycleToRTMapping,
            WindowCycleIndex,
        };
        let ms2 = vec![IndexedPeak {
            mz: 300.0,
            intensity: 1.0,
            mobility_ook0: half::f16::ONE,
            cycle_index: WindowCycleIndex::new(0),
        }];
        let (ms2, _) = IndexedPeakGroup::testing_new(ms2, CycleToRTMapping::new(vec![0]), 4);
        let ms1 = vec![IndexedPeak {
            mz: 500.0,
            intensity: 1.0,
            mobility_ook0: half::f16::ONE,
            cycle_index: MS1CycleIndex::new(0),
        }];
        let (ms1, _) = IndexedPeakGroup::testing_new(ms1, CycleToRTMapping::new(vec![0]), 4);
        let window = QuadrupoleIsolationScheme::from_xxyy([(440.0, 560.0, 0.0, 2.0)].into_iter());
        Scorer {
            index: timscentroid::IndexedTimstofPeaks::from_parts(ms1, vec![(window, ms2)]),
            fragmented_range: (440.0, 560.0).try_into().unwrap(),
            scoring: crate::scoring::params::ScoringParams {
                main: crate::scoring::traces::TraceSpec::new(
                    crate::scoring::traces::Smoothing::Off,
                ),
            },
        }
    }

    /// Library rows below, inside and above the 440-560 window. The one at 439.5
    /// has its heavier isotopes inside.
    fn precursor_spread_lib() -> ReferenceLibrary {
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        for precursor_mz in [300.0, 439.5, 450.0, 500.0, 559.9, 600.0, 900.0] {
            // The 450 m/z precursor is admitted, but has neither observed fragment.
            let fragment_mz = if precursor_mz == 450.0 { 320.0 } else { 300.0 };
            let frags = [
                (IonAnnot::try_from("y3").unwrap(), fragment_mz),
                (IonAnnot::try_from("y8").unwrap(), 800.0),
            ];
            geom.push_row(Row {
                precursor_mz,
                charge: 2,
                mobility: Some(1.0),
                frags: &frags,
                ..Default::default()
            });
        }
        let geom = geom
            .seal(crate::models::DecoyPolicy::Never)
            .expect("fixture ids are usable");
        let frag_intens = std::iter::repeat_n([1.0, 0.5], 7).flatten().collect();
        ReferenceLibrary::from_sealed_arena(timsquery::serde::TargetTable::Mzpaf {
            geom,
            frag_intens: Some(frag_intens),
        })
        .expect("fixture is a valid reference library")
    }

    /// The pre-Phase-3 count must agree with the entries Phase 3 does not skip
    /// as out of the fragmented range: it sizes the results buffer.
    #[test]
    fn fragmented_range_count_matches_phase3_range_skips() {
        let scorer = one_window_scorer();
        let lib = precursor_spread_lib();
        let in_range = scorer.count_in_fragmented_range(&lib);
        assert_eq!(in_range, 3);

        let flats: Vec<_> = lib.geometry().flats().collect();
        let calibration = ScoringCalibration::broad(
            &timsquery::Tolerance::default(),
            scorer.index.ms1_cycle_mapping(),
        );
        let trace = flats
            .iter()
            .map(|&flat| (flat, Mutex::new(Phase3Trace::default())))
            .collect::<TraceSlots>();
        for trace in [None, Some(&trace)] {
            let mut scorer = scorer.batch_scorer(&lib, &calibration, trace).unwrap();
            let mut skips = SkipCounts::default();
            let results = flats
                .chunks(2)
                .flat_map(|batch| {
                    let (rows, _, batch_skips) = scorer.score(batch);
                    skips += batch_skips;
                    rows
                })
                .map(|row| row.scoring.identity.precursor_mz)
                .collect::<Vec<_>>();
            assert_eq!(skips.precursor_out_of_fragmented_range, 4);
            assert_eq!(skips.no_observed_signal, 1);
            assert_eq!(skips.total(), 5);
            assert_eq!(results, [500.0, 559.9]);
            assert_eq!(
                in_range,
                lib.len() - usize::try_from(skips.precursor_out_of_fragmented_range).unwrap()
            );
        }
        let out_of_range = trace[&flats[0]].lock().unwrap();
        assert_eq!(out_of_range.stage, Phase3Stage::PrecursorRange);
        assert_eq!(
            out_of_range.skip,
            Some(SkipReason::PrecursorOutOfFragmentedRange)
        );
        let no_signal = trace[&flats[2]].lock().unwrap();
        assert_eq!(no_signal.stage, Phase3Stage::Extraction);
        assert_eq!(no_signal.skip, Some(SkipReason::NoObservedSignal));
    }
}
