//! Timing instrumentation for the scoring pipeline.
//!
//! This module provides timing measurement for each stage of the scoring process.
//! The timings are aggregated across parallel scoring operations to provide overall
//! performance metrics.
//!
//! Two helpers reduce timing boilerplate:
//!
//! - `timed!` -- times a block and accumulates elapsed into a `Duration` field.
//! - [`TimedStep`] -- progressive CLI output: prints a label immediately, then
//!   appends elapsed time when the work finishes. Re-exported from
//!   [`timscentroid::TimedStep`].

use super::skip::SkipCounts;
use serde::Serialize;
use std::time::Duration;

pub(crate) use timscentroid::timings::ProgressGroup;
pub use timscentroid::timings::{
    TimedStep,
    make_progress_bar,
};

/// Time a block, accumulate elapsed into `$target`, return the block's value.
///
/// ```ignore
/// timed!(timings.extraction, {
///     build_extraction_into(&mut slot, &query, &index, &tolerance, None)
/// })?;
/// ```
#[doc(hidden)]
#[macro_export]
macro_rules! timed {
    ($target:expr, $body:expr) => {{
        let __start = std::time::Instant::now();
        let __result = $body;
        $target += __start.elapsed();
        __result
    }};
}

/// Accumulated timing measurements for the four scoring stages.
///
/// Each field tracks the total time spent in that stage across all queries.
/// When scoring in parallel, timings from all threads are aggregated.
///
/// # Example
///
/// ```ignore
/// let (results, timings) = scorer.score_iter(&queries);
/// println!("Chromatogram extraction {}ms", timings.extraction.as_millis());
/// println!("Apex scoring {}ms", timings.scoring.as_millis());
/// println!("Apex spectrum extraction {}ms", timings.spectral_query.as_millis());
/// ```
#[derive(Debug, Default)]
pub struct ScoreTimings {
    /// Chromatogram extraction across the primary retention time window.
    pub extraction: Duration,

    /// Find and score the apex in the chromatograms.
    pub scoring: Duration,

    /// Apex spectrum extraction, including mobility recentering, the refined
    /// spectrum, optional isotope and transmission queries, and their features.
    pub spectral_query: Duration,

    /// Assemble the candidate row from the measured features.
    pub assembly: Duration,
}

impl Serialize for ScoreTimings {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        use serde::ser::SerializeStruct;
        let mut state = serializer.serialize_struct("ScoreTimings", 4)?;
        state.serialize_field("extraction_ms", &self.extraction.as_millis())?;
        state.serialize_field("scoring_ms", &self.scoring.as_millis())?;
        state.serialize_field("spectral_query_ms", &self.spectral_query.as_millis())?;
        state.serialize_field("assembly_ms", &self.assembly.as_millis())?;
        state.end()
    }
}

impl std::ops::AddAssign for ScoreTimings {
    fn add_assign(&mut self, rhs: Self) {
        self.extraction += rhs.extraction;
        self.scoring += rhs.scoring;
        self.spectral_query += rhs.spectral_query;
        self.assembly += rhs.assembly;
    }
}

/// Timing breakdown for Phase 1 prescore.
#[derive(Debug, Default)]
pub struct PrescoreTimings {
    /// Time spent building extractions (chromatogram collection).
    pub extraction: Duration,
    /// Time spent in the raw fill, the pick and the calibrant rank.
    pub scoring: Duration,
    /// Number of items that passed the fragmented_range filter.
    pub n_passed_filter: usize,
    /// Number of items where prescore returned Some (successful apex).
    pub n_scored: usize,
    /// Per-reason skip counts for peptides that entered prescore but did not
    /// produce an apex.
    pub skips: SkipCounts,
}

impl Serialize for PrescoreTimings {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        use serde::ser::SerializeStruct;
        let mut state = serializer.serialize_struct("PrescoreTimings", 5)?;
        state.serialize_field("extraction_thread_ms", &self.extraction.as_millis())?;
        state.serialize_field("scoring_thread_ms", &self.scoring.as_millis())?;
        state.serialize_field("n_passed_filter", &self.n_passed_filter)?;
        state.serialize_field("n_scored", &self.n_scored)?;
        state.serialize_field("skips", &self.skips)?;
        state.end()
    }
}

impl std::ops::AddAssign for PrescoreTimings {
    fn add_assign(&mut self, rhs: Self) {
        self.extraction += rhs.extraction;
        self.scoring += rhs.scoring;
        self.n_passed_filter += rhs.n_passed_filter;
        self.n_scored += rhs.n_scored;
        self.skips += rhs.skips;
    }
}

/// Rows counted by target/decoy label.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct TargetDecoyCounts {
    pub targets: usize,
    pub decoys: usize,
}

impl TargetDecoyCounts {
    /// Count rows by their label.
    pub fn of(is_target: impl IntoIterator<Item = bool>) -> Self {
        let mut counts = Self::default();
        for is_target in is_target {
            counts.add(is_target);
        }
        counts
    }

    pub fn add(&mut self, is_target: bool) {
        if is_target {
            self.targets += 1;
        } else {
            self.decoys += 1;
        }
    }

    pub fn total(&self) -> usize {
        self.targets + self.decoys
    }
}

impl std::ops::AddAssign for TargetDecoyCounts {
    fn add_assign(&mut self, rhs: Self) {
        self.targets += rhs.targets;
        self.decoys += rhs.decoys;
    }
}

/// Full pipeline report: per-phase timings and result-quality metrics.
/// All timing fields are in milliseconds.
#[derive(Debug, Default, Serialize)]
pub struct PipelineReport {
    /// No calibration, competition, rescoring or q-value filtering was applied.
    pub raw_scores: bool,
    // Per-file: index loading (ms)
    pub load_index_ms: u64,

    // Phase timings (all in ms)
    pub phase1_prescore_ms: u64,
    pub phase1_detail: PrescoreTimings,
    pub phase2_calibration_ms: u64,
    pub phase3_extraction_thread_ms: u64,
    pub phase3_scoring_thread_ms: u64,
    pub phase3_spectral_query_thread_ms: u64,
    pub phase3_assembly_thread_ms: u64,
    pub phase4_competition_ms: u64,
    pub phase5_rescore_ms: u64,
    pub phase6_output_ms: u64,

    // Result quality
    pub total_scored: usize,
    pub total_after_competition: usize,
    /// `total_scored` split by label. Reported in `summary.json` only.
    #[serde(skip)]
    pub scored: TargetDecoyCounts,
    /// `total_after_competition` split by label; zero for raw scores.
    /// Reported in `summary.json` only.
    #[serde(skip)]
    pub competed: TargetDecoyCounts,
    /// Rows written to `results.parquet` by label: those at or under
    /// `--max-qvalue`, or every scored row for raw scores. Reported in
    /// `summary.json` only.
    #[serde(skip)]
    pub written: TargetDecoyCounts,
    pub targets_at_1pct_qval: usize,
    pub targets_at_5pct_qval: usize,
    pub targets_at_10pct_qval: usize,
    /// Of the library written from this run; `None` when none was.
    pub empirical_library_entries: Option<usize>,

    // Skip breakdown per phase (peptides that entered the phase but did not
    // produce a result, grouped by reason).
    pub phase3_skips: SkipCounts,

    /// Incomplete acquisition cycles dropped while indexing; empty for a clean run.
    pub dropped_cycles: Vec<timscentroid::cycles::DroppedCycle>,
    /// Peaks the reader left out of the index.
    pub rejected_peaks: timscentroid::rejected_peaks::RejectedPeaks,
}

/// Terminal state of a run. `Completed` is the normal happy path; `Aborted`
/// means the batch loop stopped early (e.g. I/O error) and the file list is
/// a partial prefix of what was requested. Consumers reading `run_report.json`
/// should treat anything other than `Completed` as incomplete.
#[derive(Debug, Default, Serialize, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum RunStatus {
    #[default]
    Completed,
    Aborted,
}

/// Top-level report for an entire CLI invocation.
/// Contains shared loading costs and per-file pipeline reports.
#[derive(Debug, Default, Serialize)]
pub struct RunReport<'a> {
    /// The resolved decisions of the library the last input was searched
    /// against. A batch input that needs a wider precursor filter reloads the
    /// library, so this, `speclib_entries` and `speclib_precursor_mz_range`
    /// all describe that final library, not the first one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scoring_plan: Option<&'a super::plan::ScoringPlan>,
    /// Present only when a separate calibration library was supplied; read off
    /// the same final load as `scoring_plan`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub calibration_scoring_plan: Option<&'a super::plan::ScoringPlan>,
    /// Terminal status of the run. See [`RunStatus`].
    pub status: RunStatus,
    /// When `status == Aborted`, a short human-readable reason. `None` on
    /// successful runs.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub abort_reason: Option<String>,
    /// Whether the run was allowed to replace existing outputs.
    ///
    /// Recorded here rather than in `config_used.json` because it is a decision
    /// about one invocation and not about how to search -- but recorded, because
    /// "the outputs were already there" is otherwise unrecoverable from the
    /// artifacts.
    pub overwrite: bool,
    pub load_speclib_ms: u64,
    pub load_calib_lib_ms: u64,
    pub speclib_entries: usize,
    pub calib_lib_entries: usize,
    /// The inclusive monoisotopic precursor m/z range the final library was
    /// read through; `None` when it was read unfiltered.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub speclib_precursor_mz_range: Option<[f64; 2]>,
    pub files: Vec<FileReport>,
    /// Top-level run artifacts (run_report.json, config_used.json, etc).
    pub artifacts: Vec<String>,
}

/// Per-file report: file name + pipeline report + output locations.
/// `outputs` lists every file written for this sample (parquet + sidecars)
/// at their final destination URI so a downstream consumer can transfer
/// them with no extra discovery step.
#[derive(Debug, Serialize)]
pub struct FileReport {
    pub file_name: String,
    pub pipeline: PipelineReport,
    pub outputs: Vec<String>,
}
