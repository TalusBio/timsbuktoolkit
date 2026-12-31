//! `summary.json`: one per searched run. What was searched (the input, the
//! library as searched, the build and config), what came out (counts and
//! skips), and how long each stage took.

use std::path::Path;

use serde::{
    Deserialize,
    Serialize,
};
use sha2::{
    Digest,
    Sha256,
};
use timscentroid::cycles::DroppedCycle;
use timscentroid::geometry::{
    QuadrupoleIsolationScheme,
    RingShape,
};
use timscentroid::rejected_peaks::RejectedPeaks;
use timscentroid::rt_mapping::{
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
};
use timscentroid::{
    MobilityAxis,
    UnreadAxis,
};
use timsquery::models::PrecursorFilter;
use timsquery::serde::Fact;
use timsquery::{
    IndexedTimstofPeaks,
    InputChecksum,
};
use timsseek::ReferenceLibrary;
use timsseek::errors::TimsSeekError;
use timsseek::scoring::{
    PipelineReport,
    SkipCounts,
    TargetDecoyCounts,
};

use crate::artifacts::SUMMARY_JSON;
use crate::errors::{
    JsonReadError,
    read_json,
};
use crate::library_fingerprint::LibraryFingerprint;

/// The fingerprint and load policy for the library a run searched.
#[derive(Debug, Serialize)]
pub(crate) struct LibraryProvenance {
    /// `None` for a library predicted in memory, which has no file.
    library_uri: Option<String>,
    load_policy: timsseek::LoadPolicy,
    /// The inclusive precursor m/z range rows were read through; `None` when
    /// read unfiltered. Not part of `load_policy`'s serialized form.
    precursor_mz_range: Option<[f64; 2]>,
    #[serde(flatten)]
    fingerprint: LibraryFingerprint,
}

impl LibraryProvenance {
    /// # Errors
    /// A row that fails to serialize into the fingerprint.
    pub(crate) fn new(
        library_uri: Option<String>,
        load_policy: timsseek::LoadPolicy,
        library: &ReferenceLibrary,
    ) -> Result<Self, serde_json::Error> {
        let precursor_mz_range = match load_policy.precursor {
            PrecursorFilter::Unrestricted => None,
            PrecursorFilter::Within(range) => Some([range.start(), range.end()]),
        };
        Ok(Self {
            library_uri,
            load_policy,
            precursor_mz_range,
            fingerprint: LibraryFingerprint::of(library)?,
        })
    }
}

/// What a run was asked to search, known before it is scored.
pub(crate) struct RunInput<'a> {
    pub run_name: &'a str,
    pub input_uri: &'a str,
    pub input_checksum: &'a InputChecksum,
    pub library_provenance: &'a LibraryProvenance,
    pub config_hash: &'a str,
    pub acquisition: Acquisition,
}

/// SHA-256 (hex) of the resolved config and the q-value cut, the two
/// settings that decide a run's output beyond its input and library.
///
/// # Errors
/// A config that fails to serialize.
pub(crate) fn config_hash(
    config: &crate::config::Config,
    max_qvalue: f32,
) -> Result<String, serde_json::Error> {
    let bytes = serde_json::to_vec(&(config, max_qvalue))?;
    Ok(format!("{:x}", Sha256::digest(bytes)))
}

impl RunInput<'_> {
    fn checksum(&self) -> (&str, ChecksumKind) {
        match self.input_checksum {
            InputChecksum::Raw(digest) => (digest, ChecksumKind::Raw),
            InputChecksum::Index(digest) => (digest, ChecksumKind::Index),
        }
    }

    /// What a file made from this run says about it once it leaves the run's
    /// folder. The names are those of `summary.json` where it has them.
    pub(crate) fn origin(&self) -> Vec<Fact> {
        let (checksum, checksum_kind) = self.checksum();
        let Acquisition {
            kind,
            faims_present: _,
            cycle_count,
            rt_range_seconds,
            isolation_mz_range,
            isolation_ook0_range,
        } = &self.acquisition;
        let LibraryProvenance {
            library_uri,
            load_policy: _,
            precursor_mz_range: _,
            fingerprint,
        } = self.library_provenance;
        let mut origin = vec![
            Fact::new("input_checksum", checksum),
            Fact::new("input_checksum_kind", checksum_kind.name()),
            Fact::new("acquisition_kind", kind.name()),
            Fact::new("cycle_count", cycle_count),
            Fact::range("rt_range_seconds", *rt_range_seconds),
            Fact::range("isolation_mz_range", *isolation_mz_range),
        ];
        if let Some(range) = isolation_ook0_range {
            origin.push(Fact::range("isolation_ook0_range", *range));
        }
        // None for a library predicted in memory: the config says from what.
        if let Some(uri) = library_uri {
            origin.push(Fact::new("parent_library_uri", uri));
        }
        origin.push(Fact::new(
            "parent_library_fingerprint",
            fingerprint.content(),
        ));
        if let Some(sha) = option_env!("TIMSSEEK_GIT_SHA") {
            origin.push(Fact::new("timsseek_git_sha", sha));
        }
        origin.push(Fact::new("config_hash", self.config_hash));
        origin
    }

    /// The run's name with the start of the digests of the file, the library
    /// and the config, which tells apart searches of one run.
    pub(crate) fn identifier(&self) -> String {
        let (checksum, _) = self.checksum();
        let library = self.library_provenance.fingerprint.content();
        let [file, library, config] =
            [checksum, library, self.config_hash].map(|digest| digest.get(..8).unwrap_or(digest));
        format!("{}-{file}-{library}-{config}", self.run_name)
    }

    /// Write `summary.json` into `output_dir`.
    ///
    /// # Errors
    /// A failed serialization or write.
    pub(crate) fn write(
        &self,
        report: &PipelineReport,
        output_dir: &Path,
    ) -> Result<(), TimsSeekError> {
        let (input_checksum, input_checksum_kind) = self.checksum();
        let acquisition = &self.acquisition;
        let summary = RunSummary {
            run_name: self.run_name,
            input_uri: self.input_uri,
            input_checksum,
            input_checksum_kind,
            acquisition_kind: acquisition.kind,
            faims_present: acquisition.faims_present,
            cycle_count: acquisition.cycle_count,
            rt_range_seconds: acquisition.rt_range_seconds,
            dropped_cycles: &report.dropped_cycles,
            rejected_peaks: report.rejected_peaks,
            timsseek_version: env!("CARGO_PKG_VERSION"),
            timsseek_git_sha: option_env!("TIMSSEEK_GIT_SHA"),
            config_hash: self.config_hash,
            library_provenance: self.library_provenance,
            outcome: Outcome::of(report),
        };
        let path = output_dir.join(SUMMARY_JSON);
        let json =
            serde_json::to_vec_pretty(&summary).map_err(|error| TimsSeekError::ParseError {
                msg: format!("serialize {SUMMARY_JSON}: {error}"),
            })?;
        std::fs::write(&path, json).map_err(|source| TimsSeekError::Io {
            source,
            path: Some(path),
        })
    }
}

/// The part of `summary.json` a merge reads.
#[derive(Debug, PartialEq, Deserialize)]
pub(crate) struct SearchedRun {
    pub run_name: String,
    pub timsseek_version: String,
    pub timsseek_git_sha: Option<String>,
}

impl SearchedRun {
    pub(crate) fn read(directory: &Path) -> Result<Self, JsonReadError> {
        read_json(&directory.join(SUMMARY_JSON))
    }
}

#[derive(Serialize)]
struct RunSummary<'a> {
    run_name: &'a str,
    input_uri: &'a str,
    input_checksum: &'a str,
    input_checksum_kind: ChecksumKind,
    acquisition_kind: AcquisitionKind,
    faims_present: bool,
    cycle_count: u32,
    rt_range_seconds: [f64; 2],
    /// Incomplete acquisition cycles dropped while indexing.
    dropped_cycles: &'a [DroppedCycle],
    /// Peaks the reader left out of the index.
    rejected_peaks: RejectedPeaks,
    timsseek_version: &'static str,
    /// `None` for a build outside a git checkout.
    timsseek_git_sha: Option<&'static str>,
    config_hash: &'a str,
    #[serde(flatten)]
    library_provenance: &'a LibraryProvenance,
    #[serde(flatten)]
    outcome: Outcome<'a>,
}

/// What [`InputChecksum`] the run's `input_checksum` is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ChecksumKind {
    Raw,
    Index,
}

impl ChecksumKind {
    fn name(self) -> &'static str {
        match self {
            Self::Raw => "raw",
            Self::Index => "index",
        }
    }
}

impl Serialize for ChecksumKind {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(self.name())
    }
}

/// The counts, skips and stage timings, shaped by how the run scored: raw
/// scores skip calibration, competition and rescoring, so they carry no
/// fields for those stages.
#[derive(Serialize)]
#[serde(tag = "score_kind", rename_all = "snake_case")]
enum Outcome<'a> {
    Raw {
        counts: RawCounts,
        skips: RawSkips<'a>,
        timings_ms: RawTimings,
    },
    Rescored {
        counts: RescoredCounts,
        skips: RescoredSkips<'a>,
        timings_ms: RescoredTimings,
    },
}

#[derive(Serialize)]
struct RawCounts {
    targets_scored: usize,
    decoys_scored: usize,
    targets_written: usize,
    decoys_written: usize,
}

#[derive(Serialize)]
struct RawSkips<'a> {
    phase3: &'a SkipCounts,
}

#[derive(Serialize)]
struct RawTimings {
    load_index: u64,
    phase3_extraction_thread: u64,
    phase3_scoring_thread: u64,
    phase3_spectral_query_thread: u64,
    phase3_assembly_thread: u64,
}

#[derive(Serialize)]
struct RescoredCounts {
    phase1_passed_filter: usize,
    phase1_scored: usize,
    targets_scored: usize,
    decoys_scored: usize,
    targets_after_competition: usize,
    decoys_after_competition: usize,
    targets_written: usize,
    decoys_written: usize,
    targets_at_1pct_qval: usize,
    targets_at_5pct_qval: usize,
    targets_at_10pct_qval: usize,
    /// Null when no library was written.
    empirical_library_entries: Option<usize>,
}

#[derive(Serialize)]
struct RescoredSkips<'a> {
    phase1: &'a SkipCounts,
    phase3: &'a SkipCounts,
}

#[derive(Serialize)]
struct RescoredTimings {
    load_index: u64,
    phase1_prescore: u64,
    phase1_extraction_thread: u64,
    phase1_scoring_thread: u64,
    phase2_calibration: u64,
    phase3_extraction_thread: u64,
    phase3_scoring_thread: u64,
    phase3_spectral_query_thread: u64,
    phase3_assembly_thread: u64,
    phase4_competition: u64,
    phase5_rescore: u64,
    phase6_output: u64,
}

impl<'a> Outcome<'a> {
    fn of(report: &'a PipelineReport) -> Self {
        let PipelineReport {
            raw_scores,
            load_index_ms,
            phase1_prescore_ms,
            phase1_detail,
            phase2_calibration_ms,
            phase3_extraction_thread_ms,
            phase3_scoring_thread_ms,
            phase3_spectral_query_thread_ms,
            phase3_assembly_thread_ms,
            phase4_competition_ms,
            phase5_rescore_ms,
            phase6_output_ms,
            total_scored,
            total_after_competition,
            scored,
            competed,
            written,
            targets_at_1pct_qval,
            targets_at_5pct_qval,
            targets_at_10pct_qval,
            empirical_library_entries,
            phase3_skips,
            dropped_cycles: _,
            rejected_peaks: _,
        } = report;
        assert_eq!(scored.total(), *total_scored);
        assert!(written.targets <= scored.targets);
        assert!(written.decoys <= scored.decoys);
        if *raw_scores {
            assert_eq!(written, scored);
            assert_eq!(*competed, TargetDecoyCounts::default());
            assert_eq!(*empirical_library_entries, None);
            return Self::Raw {
                counts: RawCounts {
                    targets_scored: scored.targets,
                    decoys_scored: scored.decoys,
                    targets_written: written.targets,
                    decoys_written: written.decoys,
                },
                skips: RawSkips {
                    phase3: phase3_skips,
                },
                timings_ms: RawTimings {
                    load_index: *load_index_ms,
                    phase3_extraction_thread: *phase3_extraction_thread_ms,
                    phase3_scoring_thread: *phase3_scoring_thread_ms,
                    phase3_spectral_query_thread: *phase3_spectral_query_thread_ms,
                    phase3_assembly_thread: *phase3_assembly_thread_ms,
                },
            };
        }
        assert_eq!(competed.total(), *total_after_competition);
        assert!(competed.targets <= scored.targets);
        assert!(competed.decoys <= scored.decoys);
        assert!(written.targets <= competed.targets);
        assert!(written.decoys <= competed.decoys);
        Self::Rescored {
            counts: RescoredCounts {
                phase1_passed_filter: phase1_detail.n_passed_filter,
                phase1_scored: phase1_detail.n_scored,
                targets_scored: scored.targets,
                decoys_scored: scored.decoys,
                targets_after_competition: competed.targets,
                decoys_after_competition: competed.decoys,
                targets_written: written.targets,
                decoys_written: written.decoys,
                targets_at_1pct_qval: *targets_at_1pct_qval,
                targets_at_5pct_qval: *targets_at_5pct_qval,
                targets_at_10pct_qval: *targets_at_10pct_qval,
                empirical_library_entries: *empirical_library_entries,
            },
            skips: RescoredSkips {
                phase1: &phase1_detail.skips,
                phase3: phase3_skips,
            },
            timings_ms: RescoredTimings {
                load_index: *load_index_ms,
                phase1_prescore: *phase1_prescore_ms,
                phase1_extraction_thread: millis(phase1_detail.extraction),
                phase1_scoring_thread: millis(phase1_detail.scoring),
                phase2_calibration: *phase2_calibration_ms,
                phase3_extraction_thread: *phase3_extraction_thread_ms,
                phase3_scoring_thread: *phase3_scoring_thread_ms,
                phase3_spectral_query_thread: *phase3_spectral_query_thread_ms,
                phase3_assembly_thread: *phase3_assembly_thread_ms,
                phase4_competition: *phase4_competition_ms,
                phase5_rescore: *phase5_rescore_ms,
                phase6_output: *phase6_output_ms,
            },
        }
    }
}

fn millis(duration: std::time::Duration) -> u64 {
    u64::try_from(duration.as_millis()).expect("a stage takes under 584 million years")
}

/// The acquisition facts read off the index.
pub(crate) struct Acquisition {
    kind: AcquisitionKind,
    faims_present: bool,
    cycle_count: u32,
    rt_range_seconds: [f64; 2],
    /// The precursor m/z the quadrupole passed at any time.
    isolation_mz_range: [f64; 2],
    /// The 1/K0 the isolation windows span; `None` when they have no such bounds.
    isolation_ook0_range: Option<[f64; 2]>,
}

impl Acquisition {
    pub(crate) fn of(index: &IndexedTimstofPeaks) -> Self {
        let cycle_map = index.ms1_cycle_mapping();
        let (rt_start_ms, rt_end_ms) = cycle_map.range_milis();
        let cycle_count = u32::try_from(cycle_map.len()).expect("a cycle count fits u32");
        let kind = AcquisitionKind::of(index);
        // The Bruker index reserves cycle zero and leaves its RT at zero.
        let (cycle_count, rt_start_ms) = match (kind, rt_start_ms) {
            (AcquisitionKind::DiaPasef, 0) => {
                assert!(cycle_count > 1, "cycle_count={cycle_count}");
                let first = cycle_map
                    .rt_milis_for_index(&MS1CycleIndex::new(1))
                    .expect("a diaPASEF index has a cycle after the reserved one");
                (cycle_count - 1, first)
            }
            (
                AcquisitionKind::DiaPasef | AcquisitionKind::Dia | AcquisitionKind::StaggeredDia,
                _,
            ) => (cycle_count, rt_start_ms),
        };
        assert!(
            rt_start_ms <= rt_end_ms,
            "start={rt_start_ms} end={rt_end_ms}"
        );
        let fragmented = index
            .fragmented_range()
            .expect("loading refuses an index without isolation windows");
        Self {
            kind,
            faims_present: matches!(
                index.mobility_axis(),
                MobilityAxis::Unread(UnreadAxis::FaimsVoltage)
            ),
            cycle_count,
            rt_range_seconds: [
                f64::from(rt_start_ms) / 1000.0,
                f64::from(rt_end_ms) / 1000.0,
            ],
            isolation_mz_range: [fragmented.start(), fragmented.end()],
            isolation_ook0_range: match kind {
                AcquisitionKind::DiaPasef => index
                    .ms2_window_groups()
                    .iter()
                    .flat_map(|(scheme, _)| scheme.shapes())
                    .map(RingShape::ook0_range)
                    .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
                    .map(|(low, high)| [low, high]),
                AcquisitionKind::Dia | AcquisitionKind::StaggeredDia => None,
            },
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AcquisitionKind {
    DiaPasef,
    Dia,
    StaggeredDia,
}

impl Serialize for AcquisitionKind {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(self.name())
    }
}

impl AcquisitionKind {
    fn name(self) -> &'static str {
        match self {
            Self::DiaPasef => "diaPASEF",
            Self::Dia => "DIA",
            Self::StaggeredDia => "staggered DIA",
        }
    }

    fn of(index: &IndexedTimstofPeaks) -> Self {
        // mzML uses the same placeholder isolation mobility bounds even when
        // the scan declares 1/K0. Bruker windows carry calibrated bounds.
        let mobility_bounded = index
            .ms2_window_groups()
            .iter()
            .flat_map(|(scheme, _)| scheme.shapes())
            .any(|shape| match shape {
                RingShape::Aabb { im, mz: _ } => *im != (0.0, 2.0),
                RingShape::Trapezoid { .. } | RingShape::Polygon(_) => true,
            });
        match (index.mobility_axis(), mobility_bounded) {
            (MobilityAxis::Ook0, true) => Self::DiaPasef,
            (MobilityAxis::Ook0, false)
            | (MobilityAxis::Absent | MobilityAxis::Unread(_), true | false) => {
                if alternates_windows(index) {
                    Self::StaggeredDia
                } else {
                    Self::Dia
                }
            }
        }
    }
}

/// Whether the MS2 windows alternate between even and odd cycles, the way a
/// staggered DIA scheme does: every window keeps an even/odd pattern, and a
/// window only in even cycles overlaps one only in odd cycles in m/z. Needs
/// two full repetitions; the last cycle may be missing windows it should have,
/// never carry ones it should not.
fn alternates_windows(index: &IndexedTimstofPeaks) -> bool {
    let cycles = u32::try_from(index.ms1_cycle_mapping().len()).expect("a cycle count fits u32");
    if cycles < 4 {
        return false;
    }
    let last = cycles - 1;
    let groups = index.ms2_window_groups();
    let mut even_only = Vec::with_capacity(groups.len());
    let mut odd_only = Vec::with_capacity(groups.len());
    for (scheme, window) in groups {
        let even = window.has_frame(WindowCycleIndex::new(0));
        let odd = window.has_frame(WindowCycleIndex::new(1));
        let breaks_pattern = (2..cycles).any(|cycle| {
            let expected = if cycle.is_multiple_of(2) { even } else { odd };
            let present = window.has_frame(WindowCycleIndex::new(cycle));
            if cycle == last && last >= 4 {
                present && !expected
            } else {
                present != expected
            }
        });
        if breaks_pattern {
            return false;
        }
        match (even, odd) {
            (true, false) => even_only.push(mz_hull(scheme)),
            (false, true) => odd_only.push(mz_hull(scheme)),
            (true, true) | (false, false) => {}
        }
    }
    even_only.iter().any(|&(even_lower, even_upper)| {
        odd_only
            .iter()
            .any(|&(odd_lower, odd_upper)| even_lower < odd_upper && odd_lower < even_upper)
    })
}

/// The m/z extent of a window's isolation shapes.
fn mz_hull(scheme: &QuadrupoleIsolationScheme) -> (f64, f64) {
    let mut hull = (f64::INFINITY, f64::NEG_INFINITY);
    let mut cover = |mz: f64| {
        hull = (hull.0.min(mz), hull.1.max(mz));
    };
    for shape in scheme.shapes() {
        match shape {
            RingShape::Aabb { mz, im: _ } => {
                cover(mz.0);
                cover(mz.1);
            }
            RingShape::Trapezoid {
                im: _,
                mz_lo,
                mz_hi,
            } => {
                cover(mz_lo.0.min(mz_lo.1));
                cover(mz_hi.0.max(mz_hi.1));
            }
            RingShape::Polygon(polygon) => {
                for point in polygon.exterior() {
                    cover(point.x);
                }
            }
        }
    }
    assert!(hull.0 <= hull.1, "a window has an isolation shape");
    hull
}

#[cfg(test)]
pub(crate) mod tests {
    use std::time::Duration;

    use serde_json::json;
    use timscentroid::indexing::{
        IndexedPeak,
        IndexedPeakGroup,
    };
    use timscentroid::rt_mapping::CycleToRTMapping;

    use super::*;

    #[test]
    fn fixed_reports_serialize_all_counts_skips_and_timings() {
        let report = PipelineReport {
            load_index_ms: 11,
            phase1_prescore_ms: 12,
            phase1_detail: timsseek::scoring::PrescoreTimings {
                extraction: Duration::from_micros(13_999),
                scoring: Duration::from_millis(14),
                n_passed_filter: 19,
                n_scored: 17,
                skips: SkipCounts {
                    no_observed_signal: 2,
                    ..SkipCounts::default()
                },
            },
            phase2_calibration_ms: 15,
            phase3_extraction_thread_ms: 16,
            phase3_scoring_thread_ms: 17,
            phase3_spectral_query_thread_ms: 18,
            phase3_assembly_thread_ms: 19,
            phase4_competition_ms: 20,
            phase5_rescore_ms: 21,
            phase6_output_ms: 22,
            total_scored: 9,
            total_after_competition: 5,
            scored: TargetDecoyCounts {
                targets: 5,
                decoys: 4,
            },
            competed: TargetDecoyCounts {
                targets: 3,
                decoys: 2,
            },
            written: TargetDecoyCounts {
                targets: 2,
                decoys: 1,
            },
            targets_at_1pct_qval: 1,
            targets_at_5pct_qval: 2,
            targets_at_10pct_qval: 3,
            empirical_library_entries: Some(6),
            phase3_skips: SkipCounts {
                precursor_out_of_fragmented_range: 3,
                ..SkipCounts::default()
            },
            dropped_cycles: [DroppedCycle {
                first_frame: 7,
                rt_seconds: 0.25,
                has_ms1: true,
                window_groups_present: 1,
                window_groups_expected: 2,
            }]
            .into(),
            rejected_peaks: RejectedPeaks {
                intensity_negative: 3,
                ..RejectedPeaks::default()
            },
            ..PipelineReport::default()
        };
        let phase3_timing = json!({
            "load_index": 11,
            "phase3_extraction_thread": 16,
            "phase3_scoring_thread": 17,
            "phase3_spectral_query_thread": 18,
            "phase3_assembly_thread": 19
        });
        assert_summary(
            &report,
            json!({
                "score_kind": "rescored",
                "counts": {
                    "phase1_passed_filter": 19, "phase1_scored": 17,
                    "targets_scored": 5, "decoys_scored": 4,
                    "targets_after_competition": 3, "decoys_after_competition": 2,
                    "targets_written": 2, "decoys_written": 1,
                    "targets_at_1pct_qval": 1, "targets_at_5pct_qval": 2, "targets_at_10pct_qval": 3,
                    "empirical_library_entries": 6
                },
                "skips": {"phase1": expected_skips(0, 2), "phase3": expected_skips(3, 0)},
                "timings_ms": {
                    "load_index": 11,
                    "phase1_prescore": 12,
                    "phase1_extraction_thread": 13,
                    "phase1_scoring_thread": 14,
                    "phase2_calibration": 15,
                    "phase3_extraction_thread": 16,
                    "phase3_scoring_thread": 17,
                    "phase3_spectral_query_thread": 18,
                    "phase3_assembly_thread": 19,
                    "phase4_competition": 20,
                    "phase5_rescore": 21,
                    "phase6_output": 22
                }
            }),
        );

        let raw = PipelineReport {
            raw_scores: true,
            total_after_competition: 0,
            competed: TargetDecoyCounts::default(),
            written: report.scored,
            empirical_library_entries: None,
            ..report
        };
        assert_summary(
            &raw,
            json!({
                "score_kind": "raw",
                "counts": {
                    "targets_scored": 5, "decoys_scored": 4,
                    "targets_written": 5, "decoys_written": 4
                },
                "skips": {"phase3": expected_skips(3, 0)},
                "timings_ms": phase3_timing
            }),
        );
    }

    fn assert_summary(report: &PipelineReport, outcome: serde_json::Value) {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../timsquery/tests/mzspeclib_files/minimal_predicted_decoy.mzspeclib.txt");
        let policy = timsseek::LoadPolicy {
            decoys: timsseek::DecoyPolicy::Never,
            precursor: PrecursorFilter::Within((400.0, 600.0).try_into().unwrap()),
            ..timsseek::LoadPolicy::default()
        };
        let library = ReferenceLibrary::from_file(&path, policy).unwrap();
        let library_provenance =
            LibraryProvenance::new(Some("library.mzspeclib.txt".into()), policy, &library).unwrap();
        let input = RunInput {
            run_name: "fixture",
            input_uri: "fixture.idx",
            input_checksum: &InputChecksum::Index("index-digest".into()),
            config_hash: "config-digest",
            library_provenance: &library_provenance,
            acquisition: Acquisition::of(&overlapping_dia([[true; 4]; 2])),
        };
        let dir = tempfile::tempdir().unwrap();
        input.write(report, dir.path()).unwrap();
        assert_eq!(
            SearchedRun::read(dir.path()).unwrap(),
            SearchedRun {
                run_name: "fixture".into(),
                timsseek_version: env!("CARGO_PKG_VERSION").into(),
                timsseek_git_sha: option_env!("TIMSSEEK_GIT_SHA").map(Into::into),
            }
        );
        let mut actual: serde_json::Value = read_json(&dir.path().join("summary.json")).unwrap();
        for name in ["library_fingerprint", "entry_key_fingerprint"] {
            let fingerprint = actual.as_object_mut().unwrap().remove(name).unwrap();
            let digest = fingerprint.as_str().unwrap();
            assert_eq!(digest.len(), 64, "{name}");
            assert!(
                digest.bytes().all(|byte| byte.is_ascii_hexdigit()),
                "{name}"
            );
        }

        let mut expected = json!({
            "run_name": "fixture",
            "input_uri": "fixture.idx",
            "input_checksum": "index-digest",
            "input_checksum_kind": "index",
            "acquisition_kind": "DIA",
            "faims_present": false,
            "cycle_count": 4,
            "rt_range_seconds": [0.1, 0.4],
            "dropped_cycles": [{
                "first_frame": 7, "rt_seconds": 0.25, "has_ms1": true,
                "window_groups_present": 1, "window_groups_expected": 2
            }],
            "rejected_peaks": {
                "mz_not_finite": 0, "intensity_not_finite": 0,
                "intensity_negative": report.rejected_peaks.intensity_negative,
                "intensity_zero": 0
            },
            "timsseek_version": env!("CARGO_PKG_VERSION"),
            "timsseek_git_sha": option_env!("TIMSSEEK_GIT_SHA"),
            "config_hash": "config-digest",
            "library_uri": "library.mzspeclib.txt",
            "load_policy": {"decoys": "never", "unannotated": "keep"},
            "precursor_mz_range": [400.0, 600.0],
            "key_source": {"kind": "spectrum_keys", "count": 2}
        });
        expected
            .as_object_mut()
            .unwrap()
            .extend(outcome.as_object().unwrap().clone());
        assert_eq!(actual, expected);
    }

    fn expected_skips(outside_range: u32, no_signal: u32) -> serde_json::Value {
        json!({
            "precursor_out_of_fragmented_range": outside_range,
            "retention_time_out_of_bounds": 0,
            "no_expected_fragments": 0,
            "fragments_outside_scan_range": 0,
            "no_observed_signal": no_signal,
            "apex_empty_data": 0,
            "apex_insufficient_data": 0,
            "apex_non_finite_score": 0,
            "finalize_error": 0,
            "invariant_violation": 0
        })
    }

    /// A DIA run without mobility: one MS2 window group per row of `presence`,
    /// present in the cycles marked `true`.
    pub(crate) fn overlapping_dia<const CYCLES: usize, const WINDOWS: usize>(
        presence: [[bool; CYCLES]; WINDOWS],
    ) -> IndexedTimstofPeaks {
        let cycle_count = u32::try_from(CYCLES).unwrap();
        let cycle_rts = || (1..=cycle_count).map(|cycle| cycle * 100).collect();
        let (ms1, _) = IndexedPeakGroup::testing_new(
            vec![IndexedPeak {
                mz: 500.0,
                intensity: 1.0,
                mobility_ook0: Default::default(),
                cycle_index: MS1CycleIndex::new(0),
            }],
            CycleToRTMapping::new(cycle_rts()),
            4,
        );
        let mut ms2 = Vec::with_capacity(WINDOWS);
        for (window, present) in presence.into_iter().enumerate() {
            let cycle = present.iter().position(|is_present| *is_present).unwrap();
            let (peaks, _) = IndexedPeakGroup::testing_new(
                vec![IndexedPeak {
                    mz: 300.0,
                    intensity: 1.0,
                    mobility_ook0: Default::default(),
                    cycle_index: WindowCycleIndex::new(u32::try_from(cycle).unwrap()),
                }],
                CycleToRTMapping::new(cycle_rts()),
                4,
            );
            let lower = 490.0 + 6.0 * f64::from(u32::try_from(window).unwrap());
            let isolation =
                QuadrupoleIsolationScheme::from_xxyy([(lower, lower + 12.0, 0.0, 2.0)].into_iter());
            ms2.push((isolation, peaks.with_frame_presence(present.to_vec())));
        }
        IndexedTimstofPeaks::from_parts(ms1, ms2).with_mobility_axis(MobilityAxis::Absent)
    }

    #[test]
    fn static_overlapping_windows_are_dia() {
        let index = overlapping_dia([[true; 4]; 2]);
        assert_eq!(AcquisitionKind::of(&index), AcquisitionKind::Dia);
        let acquisition = Acquisition::of(&index);
        assert_eq!(acquisition.cycle_count, 4);
        assert_eq!(acquisition.rt_range_seconds, [0.1, 0.4]);
        assert!(!acquisition.faims_present);
        assert_eq!(acquisition.isolation_mz_range, [490.0, 508.0]);
        assert_eq!(acquisition.isolation_ook0_range, None);
    }

    #[test]
    fn alternating_windows_are_staggered_dia() {
        let index = overlapping_dia([[true, false, true, false], [false, true, false, true]]);
        assert_eq!(AcquisitionKind::of(&index), AcquisitionKind::StaggeredDia);
    }

    #[test]
    fn alternating_windows_allow_a_partial_or_empty_last_cycle() {
        for last_window_present in [true, false] {
            let index = overlapping_dia([
                [true, false, true, false, last_window_present],
                [true, false, true, false, false],
                [false, true, false, true, false],
            ]);
            assert_eq!(AcquisitionKind::of(&index), AcquisitionKind::StaggeredDia);
        }
    }

    /// Two window sets taking turns without overlapping in m/z (here they
    /// touch at one edge) are two DIA schemes interleaved, not a stagger.
    /// Nor is a window every other cycle beside one in every cycle: nothing
    /// alternates with it.
    #[test]
    fn alternating_disjoint_windows_are_dia() {
        let index = overlapping_dia([
            [true, false, true, false],
            [true; 4],
            [false, true, false, true],
        ]);
        assert_eq!(AcquisitionKind::of(&index), AcquisitionKind::Dia);
        let index = overlapping_dia([[true; 4], [false, true, false, true]]);
        assert_eq!(AcquisitionKind::of(&index), AcquisitionKind::Dia);
    }

    #[test]
    fn alternating_windows_reject_unexpected_last_cycle_windows() {
        let index = overlapping_dia([
            [true, false, true, false, true],
            [false, true, false, true, true],
        ]);
        assert_eq!(AcquisitionKind::of(&index), AcquisitionKind::Dia);
    }
}
