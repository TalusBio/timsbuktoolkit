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
//!    evidence on the raw pick, [`QueryBounds::at_apex`], [`measure_spectrum`]
//!    and `assemble_row`; or a reject with its stage.

use crate::data_sources::reference_library::{
    ExpectedIntensity,
    RefQuery,
    ReferenceLibrary,
};
use crate::rt_calibration::{
    LibraryRT,
    ObservedRTSeconds,
};
use crate::scoring::query_bounds::QueryBounds;
use crate::utils::maybe_par::BlockWorkers;
use crate::{
    IonAnnot,
    ScorerQueriable,
    timed,
};
use std::collections::HashMap;
use std::hash::{
    Hash,
    Hasher,
};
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
use super::blocks::shadow::ShadowScores;
use super::params::ScoringParams;
use super::phase1_record::Phase1Record;
use super::rank::{
    RankScore,
    calibrant_rank,
};
use super::results::{
    ScoredCandidate,
    ScoringFields,
};
pub use super::shadow::ShadowRun;
use super::skip::{
    SkipCounts,
    SkipReason,
    apex_error_to_skip,
};
use super::spectrum::{
    SpectralBlocks,
    SpectrumScratch,
    measure_spectrum,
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

#[derive(Clone, Copy)]
struct BatchScoring<'a, 'index> {
    bounds: &'a QueryBounds,
    /// The calibration's Poisson gain; `None` leaves Poisson evidence missing.
    poisson_gain: Option<f64>,
    shadow: Option<&'a ShadowRun<'index>>,
}

/// Scratch and run inputs shared by successive Phase 1 batches.
pub struct PrescoreBatch<'a, I: ScorerQueriable> {
    scorer: &'a Scorer<I>,
    library: &'a ReferenceLibrary,
    bounds: &'a QueryBounds,
    capacity_per_band: usize,
    library_rt_range: Option<(f32, f32)>,
    workers: BlockWorkers<CalibrantWorker>,
    dump: Option<&'a super::phase1_dump::Phase1Dump>,
}

type TraceSlots = HashMap<FlatIdx, Mutex<Phase3Trace>>;

/// Scratch and run inputs shared by successive Phase 3 batches.
pub struct BatchScorer<'a, 'index, I: ScorerQueriable> {
    scorer: &'a Scorer<I>,
    library: &'a ReferenceLibrary,
    batch: BatchScoring<'a, 'index>,
    traces: Option<&'a TraceSlots>,
    workers: BlockWorkers<MainWorker>,
}

impl<I: ScorerQueriable> BatchScorer<'_, '_, I> {
    pub fn score(&mut self, flats: &[FlatIdx]) -> (Vec<ScoredCandidate>, ScoreTimings, SkipCounts) {
        if self.traces.is_some() {
            self.scorer.score_batch::<true>(
                self.library,
                flats,
                self.batch,
                self.traces,
                &mut self.workers,
            )
        } else {
            self.scorer.score_batch::<false>(
                self.library,
                flats,
                self.batch,
                None,
                &mut self.workers,
            )
        }
    }
}

/// One calibrant-search thread's scratch: the broad extraction and raw trace
/// buffers, plus apex measurement scratch only when the calibrant dump is on.
pub struct CalibrantWorker {
    pub(crate) extraction: Option<Extraction<IonAnnot>>,
    pub(crate) traces: TraceBuffers,
    dump: Option<ApexScratch>,
}

impl CalibrantWorker {
    /// Scratch for extractions of up to `num_cycles` cycles; `dumping` adds the
    /// measurement scratch the calibrant dump reads.
    #[must_use]
    pub fn new(num_cycles: usize, dumping: bool) -> Self {
        Self {
            extraction: None,
            traces: TraceBuffers::new(TraceSpec::new(Smoothing::Off), num_cycles, TOP_N_FRAGMENTS),
            dump: dumping.then(|| ApexScratch::new(TOP_N_FRAGMENTS)),
        }
    }
}

/// One main-scoring thread's scratch: the extraction, trace buffers
/// (smoothing buffers only when `spec` smooths), apex measurement scratch
/// and the at-apex spectrum collectors.
pub struct MainWorker {
    pub(crate) extraction: Option<Extraction<IonAnnot>>,
    pub(crate) traces: TraceBuffers,
    pub(crate) apex: ApexScratch,
    pub(crate) spectrum: SpectrumScratch,
}

impl MainWorker {
    /// Scratch for extractions of up to `num_cycles` cycles, filled with
    /// `spec` (`[scoring.main]`).
    #[must_use]
    pub fn new(num_cycles: usize, spec: TraceSpec) -> Self {
        Self {
            extraction: None,
            traces: TraceBuffers::new(spec, num_cycles, TOP_N_FRAGMENTS),
            apex: ApexScratch::new(TOP_N_FRAGMENTS),
            spectrum: SpectrumScratch::default(),
        }
    }
}

/// Lightweight calibrant candidate -- just enough to re-query in Phase 2.
/// Ordered by score, then library index.
#[derive(Debug, Clone)]
pub struct CalibrantCandidate {
    /// The calibrant rank at the pick ([`calibrant_rank`]).
    pub score: RankScore,
    pub apex_rt: ObservedRTSeconds<f32>,
    pub speclib_index: FlatIdx,
    pub library_rt: LibraryRT<f32>,
}

impl PartialEq for CalibrantCandidate {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for CalibrantCandidate {}

impl PartialOrd for CalibrantCandidate {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for CalibrantCandidate {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.score
            .total_cmp(&other.score)
            .then_with(|| self.speclib_index.cmp(&other.speclib_index))
    }
}

pub const CALIBRANT_HEAP_GROUPS: usize = 2;
pub const CALIBRANT_RT_BANDS: usize = 3;

/// FNV-1a hash for assigning opaque library handles to calibration folds and
/// for ordering Phase-1 slots
/// ([`ReferenceLibrary::flats_in_stable_order`](crate::data_sources::reference_library::ReferenceLibrary::flats_in_stable_order)).
///
/// Repeatable within a build: the hash of a value depends only on the bytes its
/// `Hash` impl feeds in. Those bytes are fixed across platforms only where this
/// hasher fixes them (`write_u32`, used by `FlatIdx`, is little-endian); a
/// derived `Hash` over other types may feed different bytes in another Rust
/// version. `FlatIdx` remains responsible for exposing only its `Hash`
/// behavior; this code neither constructs nor decodes one.
pub(crate) struct CalibrantSplitHasher(u64);

impl Default for CalibrantSplitHasher {
    fn default() -> Self {
        Self(0xcbf2_9ce4_8422_2325)
    }
}

impl Hasher for CalibrantSplitHasher {
    fn write(&mut self, bytes: &[u8]) {
        // FNV-1a followed by an avalanche in `finish`. The split needs stable,
        // well-mixed bits, not adversarial collision resistance.
        let mut hash = self.0;
        for byte in bytes {
            hash ^= u64::from(*byte);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
        self.0 = hash;
    }

    fn write_u32(&mut self, value: u32) {
        self.write(&value.to_le_bytes());
    }

    fn finish(&self) -> u64 {
        let mut value = self.0;
        value ^= value >> 33;
        value = value.wrapping_mul(0xff51_afd7_ed55_8ccd);
        value ^= value >> 33;
        value = value.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
        value ^ (value >> 33)
    }
}

fn calibrant_heap_group(index: FlatIdx) -> usize {
    let mut hasher = CalibrantSplitHasher::default();
    index.hash(&mut hasher);
    (hasher.finish() as usize) % CALIBRANT_HEAP_GROUPS
}

/// Two independent calibration folds, each split into equal-width library-RT
/// bands (observed RT when library RT is absent). This is a bounded, mergeable
/// accumulator for the parallel prescore.
pub struct StratifiedCalibrantHeaps {
    heaps: [[CalibrantHeap; CALIBRANT_RT_BANDS]; CALIBRANT_HEAP_GROUPS],
    rt_min: f32,
    band_scale: f32,
    observed_rt_bands: bool,
}

impl StratifiedCalibrantHeaps {
    pub fn new(capacity_per_band: usize, rt_range: (f32, f32)) -> Self {
        let (rt_min, rt_max) = rt_range;
        let band_scale = if rt_max > rt_min {
            CALIBRANT_RT_BANDS as f32 / (rt_max - rt_min)
        } else {
            0.0
        };
        Self {
            heaps: std::array::from_fn(|_| {
                std::array::from_fn(|_| CalibrantHeap::new(capacity_per_band))
            }),
            rt_min,
            band_scale,
            observed_rt_bands: false,
        }
    }

    pub fn for_library(
        capacity: usize,
        library_range: Option<(f32, f32)>,
        observed_range: (f64, f64),
    ) -> Self {
        let mut heaps = Self::new(
            capacity,
            library_range.unwrap_or((observed_range.0 as f32, observed_range.1 as f32)),
        );
        heaps.observed_rt_bands = library_range.is_none();
        heaps
    }

    fn band_of(&self, library_rt: f32) -> usize {
        if self.band_scale == 0.0 {
            return 0;
        }
        (((library_rt - self.rt_min) * self.band_scale) as usize).min(CALIBRANT_RT_BANDS - 1)
    }

    pub fn push(&mut self, candidate: CalibrantCandidate) {
        let group = calibrant_heap_group(candidate.speclib_index);
        let band = self.band_of(if self.observed_rt_bands {
            candidate.apex_rt.0
        } else {
            candidate.library_rt.0
        });
        self.heaps[group][band].push(candidate)
    }

    pub fn merge_in_place(&mut self, other: Self) {
        for (left_group, right_group) in self.heaps.iter_mut().zip(other.heaps) {
            for (left, right) in left_group.iter_mut().zip(right_group) {
                left.merge_in_place(right);
            }
        }
    }

    pub fn group_iter(&self, group: usize) -> impl Iterator<Item = &CalibrantCandidate> + Clone {
        self.heaps[group].iter().flat_map(CalibrantHeap::iter)
    }

    pub fn iter(&self) -> impl Iterator<Item = &CalibrantCandidate> + Clone {
        self.heaps
            .iter()
            .flat_map(|group| group.iter().flat_map(CalibrantHeap::iter))
    }

    pub fn into_vec(self) -> Vec<CalibrantCandidate> {
        self.heaps
            .into_iter()
            .flatten()
            .flat_map(CalibrantHeap::into_vec)
            .collect()
    }
}

/// Bounded top-N set: keeps only the best `capacity` candidates. The
/// candidate order is total (score, then library index), so the set is always
/// sorted and its contents and order do not depend on insertion or merge order.
pub struct CalibrantHeap {
    best: std::collections::BTreeSet<CalibrantCandidate>,
    capacity: usize,
}

impl CalibrantHeap {
    pub fn new(capacity: usize) -> Self {
        Self {
            best: std::collections::BTreeSet::new(),
            capacity,
        }
    }

    /// Non-positive scores are discarded: `score <= 0.0` means "no usable
    /// signal". Rank scores are finite by construction.
    pub fn push(&mut self, candidate: CalibrantCandidate) {
        if candidate.score.get() <= 0.0 {
            return;
        }
        if self.best.len() < self.capacity {
            self.best.insert(candidate);
        } else if let Some(min) = self.best.first()
            && candidate > *min
        {
            self.best.pop_first();
            self.best.insert(candidate);
        }
        assert!(
            self.best.len() <= self.capacity,
            "len={} capacity={}",
            self.best.len(),
            self.capacity
        );
    }

    pub fn merge_in_place(&mut self, other: Self) {
        for item in other.best {
            self.push(item);
        }
    }

    /// Best first.
    pub fn into_vec(self) -> Vec<CalibrantCandidate> {
        self.best.into_iter().rev().collect()
    }

    /// Best first, like [`Self::into_vec`].
    pub fn iter(&self) -> impl Iterator<Item = &CalibrantCandidate> + Clone {
        self.best.iter().rev()
    }
}

/// Calibration configuration -- all tunable parameters with defaults.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CalibrationConfig {
    pub n_calibrants: usize,
    pub grid_size: usize,
    /// Accepted for older configs. The m/z mixture uses a fixed 3 sigma.
    pub mz_sigma: f32,
    pub mobility_sigma: f32,
    pub rt_sigma_factor: f32,
    pub min_rt_tolerance_minutes: f32,
    pub calibration_query_rt_window_minutes: f32,
    pub dp_lookback: usize,
}

/// Phase-2 per-calibrant RT aggregation window. Narrow enough to isolate the
/// apex scan's neighborhood (roughly a handful of cycles) while still averaging
/// across peak width; wider admits neighbor-RT contamination into the stats.
const DEFAULT_CALIBRATION_RT_WINDOW_SECONDS: f32 = 5.0;

impl Default for CalibrationConfig {
    fn default() -> Self {
        Self {
            n_calibrants: 2000,
            grid_size: 100,
            // Keep in sync with `timsseek_cli/assets/default_config.toml`
            // ([calibration]) -- that file carries the rationale for these
            // sigmas, and `config::tests::default_template_parses`
            // fails if the two drift apart.
            mz_sigma: 3.0,
            mobility_sigma: 3.0,
            rt_sigma_factor: 3.0,
            min_rt_tolerance_minutes: 0.5,
            calibration_query_rt_window_minutes: DEFAULT_CALIBRATION_RT_WINDOW_SECONDS / 60.0,
            dp_lookback: 30,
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
    mobility_scoreable: bool,
) -> ScoringFields {
    let ApexBlocks {
        peak_width_cycles: _,
        retention_time_ms: _,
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
    /// scored only when its precursor m/z limits overlap the acquisition's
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
            query.precursor_mz_limits(),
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

    /// Main scoring of one query within `batch.bounds`: the range gate, the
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
        batch: BatchScoring<'_, '_>,
        worker: &mut MainWorker,
        timings: &mut ScoreTimings,
        trace: Option<&mut Phase3Trace>,
    ) -> Result<ScoredCandidate, Rejected> {
        if !self.admits(query) {
            return Err(Rejected {
                stage: Phase3Stage::PrecursorRange,
                reason: SkipReason::PrecursorOutOfFragmentedRange,
            });
        }
        gate_expected_fragments(query).map_err(Rejected::at(Phase3Stage::ExpectedFragments))?;
        let bounds = batch.bounds;
        let MainWorker {
            extraction,
            traces,
            apex: apex_scratch,
            spectrum,
        } = worker;

        let extracted = timed!(
            timings.extraction,
            tracing::span!(tracing::Level::TRACE, "score_calibrated::extraction").in_scope(|| {
                super::extraction::build_extraction_into(
                    &mut *extraction,
                    &ExtractionQuery::new(query, bounds.primary(query.library_rt())?),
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
            trace.rt_window = Some(
                extraction
                    .as_ref()
                    .expect("extraction set by query")
                    .chromatograms
                    .rt,
            );
        }
        extracted.map_err(Rejected::at(Phase3Stage::Extraction))?;
        let extraction = extraction
            .as_ref()
            .expect("extraction set by build_extraction_into");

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
                        batch.poisson_gain,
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

        let spectral = timed!(timings.spectral_query, {
            let rt = bounds.at_apex(ObservedRTSeconds(pick.retention_time_ms() as f32 / 1000.0));
            tracing::span!(tracing::Level::TRACE, "score_calibrated::spectrum")
                .in_scope(|| measure_spectrum(&self.index, query, rt, bounds, spectrum))
        });

        let shadow_context = batch.shadow.and_then(|shadow| {
            shadow.context(
                query,
                flat,
                extraction.chromatograms.cycle_offset(),
                pick.cycle(),
                apex.peak_width_cycles,
            )
        });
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
                        self.index.mobility_kind().is_scoreable(),
                    )
                }
            )
        );
        Ok(ScoredCandidate {
            scoring,
            shadow_context,
        })
    }

    /// Create a scorer that keeps its scratch across Phase 3 batches. Queries
    /// look within `bounds`; `poisson_gain` (the calibration's) enables Poisson
    /// evidence.
    pub fn batch_scorer<'a, 'index>(
        &'a self,
        library: &'a ReferenceLibrary,
        bounds: &'a QueryBounds,
        poisson_gain: Option<f64>,
        traces: Option<&'a TraceSlots>,
        shadow: Option<&'a ShadowRun<'index>>,
    ) -> BatchScorer<'a, 'index, I> {
        BatchScorer {
            scorer: self,
            library,
            batch: BatchScoring {
                bounds,
                poisson_gain,
                shadow,
            },
            traces,
            workers: BlockWorkers::new(),
        }
    }

    fn score_batch<const TRACE: bool>(
        &self,
        lib: &ReferenceLibrary,
        flats: &[FlatIdx],
        batch: BatchScoring<'_, '_>,
        traces: Option<&TraceSlots>,
        workers: &mut BlockWorkers<MainWorker>,
    ) -> (Vec<ScoredCandidate>, ScoreTimings, SkipCounts) {
        let get_item = |f| lib.item_at(f);
        let num_cycles = self.num_cycles();
        // `fold_reduce` scores contiguous blocks, driving the flyweight by
        // index; the flyweight itself is never stored.
        // All Phase 3 extractions retain at most this many fragment rows.
        let max_frags = TOP_N_FRAGMENTS;

        // Range rejects, also folded by the kernel.
        let precursor_oofr_count = flats
            .iter()
            .filter(|&&f| !self.admits(&get_item(f)))
            .count() as u32;

        let mut results = workers.fold_reduce(
            flats,
            || {
                tracing::debug!(
                    target: "alloc_track",
                    phase = "phase3_score",
                    num_cycles,
                    max_frags,
                    "worker init: MainWorker"
                );
                MainWorker::new(num_cycles, self.scoring.main)
            },
            |worker, chunk| {
                let mut acc = IonSearchAccumulator::default();
                for &flat in chunk {
                    let q = get_item(flat);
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
                    let mut t = ScoreTimings::default();
                    let result = self.score_main::<TRACE>(
                        &q,
                        flat,
                        batch,
                        worker,
                        &mut t,
                        trace.as_deref_mut(),
                    );
                    if TRACE && let Some(mut trace) = trace {
                        trace.record(&result);
                    }
                    acc.fold((result.map_err(|rejected| rejected.reason), t));
                }
                acc
            },
            IonSearchAccumulator::merge,
        );

        results.skips.precursor_out_of_fragmented_range = precursor_oofr_count;
        (results.res, results.timings, results.skips)
    }

    /// Calibrant search for one query: the pick and the calibrant rank at it.
    pub fn prescore(
        &self,
        query: &RefQuery<'_>,
        bounds: &QueryBounds,
        worker: &mut CalibrantWorker,
        timings: &mut PrescoreTimings,
    ) -> Result<(Pick, RankScore), SkipReason> {
        let CalibrantWorker {
            extraction, traces, ..
        } = worker;
        self.locate_calibrant(query, bounds, extraction, traces, timings)
            .map(|(located, rank)| (*located.pick(), rank))
    }

    /// [`Self::prescore`], appending the candidate to `rows` when dumping:
    /// its apex measurement when it has a pick, else why it has none.
    #[cfg_attr(
        feature = "instrumentation",
        tracing::instrument(name = "prescore", skip_all, level = "trace")
    )]
    fn prescore_within(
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
        extraction: &'w mut Option<Extraction<IonAnnot>>,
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
                    &ExtractionQuery::new(query, bounds.primary(query.library_rt())?),
                    &self.index,
                    bounds.peak(),
                )
            })
        )?;
        let extraction: &'w Option<Extraction<IonAnnot>> = extraction;
        let extraction = extraction
            .as_ref()
            .expect("extraction set by build_extraction_into");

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

    /// The Phase-1 slots that pass [`Self::admits`], in
    /// their given order; the rest are counted as skips.
    ///
    /// Phase 1 gates before it forms batches and counts visits, so both cover
    /// only scorable slots, and a reload that adds rows outside the range does
    /// not move its convergence checkpoints.
    pub fn phase1_gate(
        &self,
        lib: &ReferenceLibrary,
        flats: Vec<FlatIdx>,
        timings: &mut PrescoreTimings,
    ) -> GatedSlots {
        let gated: Vec<FlatIdx> = flats
            .into_iter()
            .filter(|&flat| {
                let passes = self.admits(&lib.item_at(flat));
                if !passes {
                    timings
                        .skips
                        .bump(SkipReason::PrecursorOutOfFragmentedRange);
                }
                passes
            })
            .collect();
        timings.n_passed_filter += gated.len();
        GatedSlots(gated)
    }

    /// Create a scorer that keeps its scratch across Phase 1 batches, looking
    /// within `bounds` (calibrant search uses [`QueryBounds::broad`]); with
    /// `dump`, every candidate it scores is also written there.
    pub fn prescore_batches<'a>(
        &'a self,
        library: &'a ReferenceLibrary,
        bounds: &'a QueryBounds,
        capacity_per_band: usize,
        library_rt_range: Option<(f32, f32)>,
        dump: Option<&'a super::phase1_dump::Phase1Dump>,
    ) -> PrescoreBatch<'a, I> {
        PrescoreBatch {
            scorer: self,
            library,
            bounds,
            capacity_per_band,
            library_rt_range,
            workers: BlockWorkers::new(),
            dump,
        }
    }

    fn map_rt_index_to_milis(&self, rt_index: usize) -> u32 {
        self.index
            .ms1_cycle_mapping()
            .rt_milis_for_index(&MS1CycleIndex::new(rt_index as u32))
            .expect("extraction cycles are clamped to the run's cycle mapping")
    }

    fn num_cycles(&self) -> usize {
        self.index.ms1_cycle_mapping().len()
    }
}

/// Phase-1 slots that passed [`Scorer::phase1_gate`], in order. Only the gate
/// makes one, so [`PrescoreBatch::score`] is never handed an ungated slot.
pub struct GatedSlots(Vec<FlatIdx>);

impl GatedSlots {
    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Consecutive batches of at most `n` slots, in order.
    pub fn batches(&self, n: usize) -> impl Iterator<Item = GatedBatch<'_>> {
        self.0.chunks(n).map(GatedBatch)
    }
}

/// A batch of [`GatedSlots`].
#[derive(Clone, Copy)]
pub struct GatedBatch<'a>(&'a [FlatIdx]);

impl GatedBatch<'_> {
    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

impl<I: ScorerQueriable> PrescoreBatch<'_, I> {
    /// Score a batch into bounded A/B, library-RT-stratified heaps.
    #[cfg_attr(
        feature = "instrumentation",
        tracing::instrument(skip_all, level = "trace")
    )]
    pub fn score(
        &mut self,
        batch: GatedBatch<'_>,
        timings: &mut PrescoreTimings,
    ) -> StratifiedCalibrantHeaps {
        let flats = batch.0;
        let scorer = self.scorer;
        let library = self.library;
        let get_item = |f| library.item_at(f);
        // The flat index IS the global speclib index (see `Speclib::item_at`),
        // so it doubles as `CalibrantCandidate::speclib_index` -- no separate
        // chunk offset needed. `flats` passed `Scorer::phase1_gate`: a
        // `GatedBatch` comes from nowhere else.

        let num_cycles = scorer.num_cycles();
        let bounds = self.bounds;
        let capacity_per_band = self.capacity_per_band;
        let library_rt_range = self.library_rt_range;
        let dump = self.dump;
        let (heap, par_timings) = self.workers.fold_reduce(
            flats,
            || {
                tracing::debug!(
                    target: "alloc_track",
                    phase = "phase1_prescore",
                    num_cycles,
                    "worker init: CalibrantWorker"
                );
                // Phase 1 extractions keep at most `TOP_N_FRAGMENTS` rows, so
                // one worker fits every batch it is reused for.
                CalibrantWorker::new(num_cycles, dump.is_some())
            },
            |worker, chunk| {
                let mut heap = StratifiedCalibrantHeaps::for_library(
                    capacity_per_band,
                    library_rt_range,
                    scorer.acquisition_rt_range_seconds(),
                );
                let mut t = PrescoreTimings::default();
                let mut rows = dump.map(|dump| super::phase1_dump::Rows::new(dump, library));
                for &flat in chunk {
                    let q = get_item(flat);
                    let result = scorer.prescore_within(&q, bounds, worker, &mut t, rows.as_mut());
                    match result {
                        Ok((pick, rank)) => {
                            let cand = CalibrantCandidate {
                                score: rank,
                                apex_rt: ObservedRTSeconds(
                                    pick.retention_time_ms() as f32 / 1000.0,
                                ),
                                speclib_index: flat,
                                library_rt: q.library_rt().unwrap_or(LibraryRT(f32::NAN)),
                            };
                            heap.push(cand);
                        }
                        Err(reason) => t.skips.bump(reason),
                    }
                }
                if let Some(rows) = rows {
                    rows.write();
                }
                (heap, t)
            },
            |(heap, timings), (partial_heap, partial_timings)| {
                heap.merge_in_place(partial_heap);
                *timings += partial_timings;
            },
        );
        *timings += par_timings;
        heap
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
            mobility: 1.0,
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

    #[test]
    fn calibrant_heap_ties_are_reduction_order_independent() {
        let lib = tiny_lazy_lib();
        let mut flats = lib.geometry().flats();
        let first = flats.next().unwrap();
        let second = flats.next().unwrap();
        let candidate = |speclib_index| CalibrantCandidate {
            score: RankScore::for_tests(10.0),
            apex_rt: ObservedRTSeconds(20.0),
            speclib_index,
            library_rt: LibraryRT(10.0),
        };

        let mut forward = CalibrantHeap::new(1);
        forward.push(candidate(first));
        forward.push(candidate(second));
        let mut reverse = CalibrantHeap::new(1);
        reverse.push(candidate(second));
        reverse.push(candidate(first));

        assert_eq!(
            forward.iter().next().unwrap().speclib_index,
            reverse.iter().next().unwrap().speclib_index
        );
    }

    #[test]
    fn calibrant_heap_order_is_independent_of_insertion_order() {
        let lib = tiny_lazy_lib();
        let flats: Vec<_> = lib.geometry().flats().collect();
        let candidate = |rank: usize| CalibrantCandidate {
            score: RankScore::for_tests(1.0 + rank as f32),
            apex_rt: ObservedRTSeconds(20.0),
            speclib_index: flats[rank % flats.len()],
            library_rt: LibraryRT(10.0),
        };
        let filled = |order: &[usize]| {
            let mut heap = CalibrantHeap::new(4);
            for &rank in order {
                heap.push(candidate(rank));
            }
            heap
        };
        let forward = filled(&[0, 1, 2, 3, 4, 5]);
        let shuffled = filled(&[3, 5, 0, 4, 1, 2]);
        let expected: Vec<_> = [5, 4, 3, 2].map(candidate).to_vec();

        assert!(forward.iter().eq(&expected));
        assert!(shuffled.iter().eq(&expected));
        assert_eq!(forward.into_vec(), expected);
        assert_eq!(shuffled.into_vec(), expected);
    }

    #[test]
    fn rt_free_candidates_are_bounded_by_observed_rt_bands() {
        let lib = tiny_lazy_lib();
        let flat = lib.geometry().flats().next().unwrap();
        let make = || StratifiedCalibrantHeaps::for_library(1, None, (0.0, 300.0));
        let mut direct = make();
        let mut left = make();
        let mut right = make();
        for i in 0..30 {
            let candidate = CalibrantCandidate {
                score: RankScore::for_tests(i as f32 + 1.0),
                apex_rt: ObservedRTSeconds(i as f32 * 10.0),
                library_rt: LibraryRT(f32::NAN),
                speclib_index: flat,
            };
            direct.push(candidate.clone());
            if i % 2 == 0 {
                left.push(candidate);
            } else {
                right.push(candidate);
            }
        }
        left.merge_in_place(right);
        let scores = |heap: StratifiedCalibrantHeaps| {
            let mut scores: Vec<_> = heap.into_vec().into_iter().map(|c| c.score.get()).collect();
            scores.sort_by(f32::total_cmp);
            scores
        };
        let retained = scores(direct);
        assert_eq!(retained.len(), CALIBRANT_RT_BANDS);
        assert_eq!(retained, scores(left));
    }

    #[test]
    fn stratified_calibrant_merge_matches_direct_fold() {
        let lib = tiny_lazy_lib();
        let flats: Vec<_> = lib.geometry().flats().collect();
        let candidates: Vec<_> = (0..12)
            .map(|index| CalibrantCandidate {
                score: RankScore::for_tests(index as f32 + 1.0),
                apex_rt: ObservedRTSeconds(index as f32),
                speclib_index: flats[index % flats.len()],
                library_rt: LibraryRT((index % CALIBRANT_RT_BANDS) as f32 * 10.0 + 1.0),
            })
            .collect();
        let mut direct = StratifiedCalibrantHeaps::new(2, (0.0, 30.0));
        for candidate in candidates.iter().cloned() {
            direct.push(candidate);
        }
        let mut left = StratifiedCalibrantHeaps::new(2, (0.0, 30.0));
        let mut right = StratifiedCalibrantHeaps::new(2, (0.0, 30.0));
        for candidate in candidates[..6].iter().cloned() {
            left.push(candidate);
        }
        for candidate in candidates[6..].iter().cloned() {
            right.push(candidate);
        }
        left.merge_in_place(right);

        let scores = |heaps: &StratifiedCalibrantHeaps| {
            let mut scores: Vec<_> = heaps
                .iter()
                .map(|candidate| candidate.score.get())
                .collect();
            scores.sort_unstable_by(f32::total_cmp);
            scores
        };
        assert_eq!(scores(&direct), scores(&left));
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

    /// Library rows below, inside, straddling and above the 440-560 window.
    fn precursor_spread_lib() -> ReferenceLibrary {
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        let frags = [
            (IonAnnot::try_from("y3").unwrap(), 300.0),
            (IonAnnot::try_from("y8").unwrap(), 800.0),
        ];
        for precursor_mz in [300.0, 439.5, 450.0, 500.0, 559.9, 600.0, 900.0] {
            geom.push_row(Row {
                precursor_mz,
                charge: 2,
                mobility: 1.0,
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
        // The fixture must exercise both sides of the gate.
        assert!(in_range > 0, "in_range={in_range}");
        assert!(
            in_range < lib.len(),
            "in_range={in_range} len={}",
            lib.len()
        );

        let flats: Vec<_> = lib.geometry().flats().collect();
        let bounds = QueryBounds::broad(
            &timsquery::Tolerance::default(),
            scorer.index.ms1_cycle_mapping(),
        );
        let (results, _, skips) = scorer
            .batch_scorer(&lib, &bounds, None, None, None)
            .score(&flats);
        let out_of_range = usize::try_from(skips.precursor_out_of_fragmented_range).unwrap();
        assert_eq!(in_range, lib.len() - out_of_range);
        assert!(
            results.len() <= in_range,
            "results={} in_range={in_range}",
            results.len()
        );
    }
}
