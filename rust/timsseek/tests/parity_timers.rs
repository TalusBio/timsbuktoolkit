//! Stage-split timer bucket mapping (checkpoint 0a).
//!
//! The run report's phase timers must keep meaning the same code regions
//! across the refactor (from checkpoint 3, `spectral_query + assembly` is
//! compared as one sum). The golden `timer_buckets.tsv` lists each in-code
//! counter, the report key it is written to, and the region it times. The
//! first two columns are derived from the code (an exhaustive destructure of
//! each timings struct and the serialized report); the region column is the
//! mapping's documentation, checked by review. On the synthetic run every
//! bucket must also record time.

use std::fmt::Write as _;
use std::time::Duration;

use timsquery::models::FlatIdx;
use timsseek::calibration::CalibrationConfig;
use timsseek::scoring::{
    PipelineReport,
    PrescoreTimings,
    ScoreTimings,
};
use timsseek::test_support::golden;
use timsseek::test_support::kernels::CalibrantBatch;
use timsseek::test_support::synthetic::SyntheticRun;

const GOLDEN_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/parity");

/// `(counter, report key, region)`, in report order.
const BUCKETS: [(&str, &str, &str); 6] = [
    (
        "PrescoreTimings.extraction",
        "phase1_detail.extraction_thread_ms",
        "Phase 1 broad extraction: collector reset, index query, zero-intensity and top-N pruning",
    ),
    (
        "PrescoreTimings.scoring",
        "phase1_detail.scoring_thread_ms",
        "Phase 1 find_apex_location: raw traces, profile argmax, calibrant rank",
    ),
    (
        "ScoreTimings.extraction",
        "phase3_extraction_thread_ms",
        "Phase 3 calibrated or full-run extraction: RT window resolve, index query, pruning",
    ),
    (
        "ScoreTimings.scoring",
        "phase3_scoring_thread_ms",
        "Phase 3 find_apex (traces, smoothing, pick, apex blocks) and Poisson evidence",
    ),
    (
        "ScoreTimings.spectral_query",
        "phase3_spectral_query_thread_ms",
        "Phase 3 measure_spectrum: at-apex window, recenter, refine and isotope re-extraction; \
         offsets, relative intensities, secondary lazyscores",
    ),
    (
        "ScoreTimings.assembly",
        "phase3_assembly_thread_ms",
        "Phase 3 assemble_row: identity, RT, scored fragment count, blocks moved in, mobility \
         neutralization",
    ),
];

#[test]
fn stage_split_timer_bucket_mapping() {
    // Exhaustive: a new or renamed bucket breaks the build here.
    let ScoreTimings {
        extraction: _,
        scoring: _,
        spectral_query: _,
        assembly: _,
    } = ScoreTimings::default();
    let PrescoreTimings {
        extraction: _,
        scoring: _,
        n_passed_filter: _,
        n_scored: _,
        skips: _,
    } = PrescoreTimings::default();

    let report = serde_json::to_value(PipelineReport::default()).unwrap();
    let mut text = String::from("counter\treport_key\tregion\n");
    for (counter, key, region) in BUCKETS {
        let mut value = &report;
        for part in key.split('.') {
            value = value
                .get(part)
                .unwrap_or_else(|| panic!("the run report has no {key}"));
        }
        assert!(value.is_u64(), "{key} is a millisecond count");
        writeln!(text, "{counter}\t{key}\t{region}").unwrap();
    }
    golden::check(GOLDEN_DIR, "timer_buckets.tsv", &text, &[0]);

    // Phase 1 keys are written by `PrescoreTimings`' serializer: distinct
    // counter values pin which counter lands in which key. The phase 3 keys
    // are assigned inline in timsseek_cli and are not reachable from here.
    let report = serde_json::to_value(PipelineReport {
        phase1_detail: PrescoreTimings {
            extraction: Duration::from_millis(3),
            scoring: Duration::from_millis(5),
            ..PrescoreTimings::default()
        },
        ..PipelineReport::default()
    })
    .unwrap();
    assert_eq!(report["phase1_detail"]["extraction_thread_ms"], 3);
    assert_eq!(report["phase1_detail"]["scoring_thread_ms"], 5);
}

#[test]
fn every_bucket_records_time_on_the_synthetic_run() {
    let run = SyntheticRun::build();
    let calibration = run.truth_calibration();
    let broad = run.broad_bounds();
    let flats: Vec<FlatIdx> = run.library.geometry().flats().collect();
    let (scored, timings, _) = run
        .scorer
        .batch_scorer(
            &run.library,
            calibration.bounds(),
            calibration.poisson_gain(),
            None,
            None,
        )
        .score(&flats);
    assert!(!scored.is_empty());
    let ScoreTimings {
        extraction,
        scoring,
        spectral_query,
        assembly,
    } = timings;
    for (name, time) in [
        ("extraction", extraction),
        ("scoring", scoring),
        ("spectral_query", spectral_query),
        ("assembly", assembly),
    ] {
        assert!(time > Duration::ZERO, "phase 3 {name} recorded no time");
    }

    let mut prescore = PrescoreTimings::default();
    let mut batch = CalibrantBatch::new(
        &run.scorer,
        &run.library,
        &broad,
        &CalibrationConfig::default(),
        &mut prescore,
    );
    batch.score(&mut prescore);
    assert!(prescore.extraction > Duration::ZERO);
    assert!(prescore.scoring > Duration::ZERO);
    assert!(prescore.n_scored > 0);
}
