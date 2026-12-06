//! Stage-split allocation baseline (checkpoint 0a).
//!
//! Counts heap allocations with `alloc_track`'s global allocator on the
//! synthetic run, single-threaded so the counts are exact:
//!
//! - `worker_init.*`: bytes and allocations to build one per-thread worker, per
//!   worker kind, sized for the run. The gate: no higher than 0a.
//! - `per_candidate.*`: a second scoring pass over the same slots with a warm
//!   worker, so only per-candidate allocations remain. The gate: allocations
//!   no higher than 0a, lowered by each fix.
//!
//! A measure above the golden fails; one below passes and asks for a re-bless
//! (`PARITY_BLESS=1`), so the baseline only moves down. One `#[test]`: the
//! counters are process-wide, and a second test thread would pollute them.

use std::fmt::Write as _;

use alloc_track::{
    Counters,
    TrackingAllocator,
    current,
};
use timsquery::models::FlatIdx;
use timsseek::scoring::pipeline::TOP_N_FRAGMENTS;
use timsseek::scoring::traces::{
    Smoothing,
    TraceBuffers,
    TraceSpec,
};
use timsseek::scoring::{
    CalibrationConfig,
    PrescoreTimings,
};
use timsseek::test_support::golden;
use timsseek::test_support::kernels::{
    WorkerKind,
    new_worker,
};
use timsseek::test_support::synthetic::SyntheticRun;

#[global_allocator]
static GLOBAL: TrackingAllocator = TrackingAllocator::new();

const GOLDEN_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/parity");
const GOLDEN: &str = "alloc_baseline.tsv";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Allocated {
    count: u64,
    bytes: u64,
}

fn since(before: Counters) -> Allocated {
    let after = current();
    Allocated {
        count: after.total_count - before.total_count,
        bytes: after.total_bytes - before.total_bytes,
    }
}

fn measure<T>(work: impl FnOnce() -> T) -> (T, Allocated) {
    let before = current();
    let value = work();
    (value, since(before))
}

struct Row {
    name: &'static str,
    allocated: Allocated,
    /// Candidates the pass scored (0 for worker init).
    candidates: usize,
}

#[test]
fn stage_split_allocation_baseline() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let rows = pool.install(measure_all);

    let mut text = String::from("measure\tallocations\tbytes\tcandidates\n");
    for row in &rows {
        writeln!(
            text,
            "{}\t{}\t{}\t{}",
            row.name, row.allocated.count, row.allocated.bytes, row.candidates
        )
        .unwrap();
    }
    eprint!("{text}");
    if golden::blessing() {
        golden::check(GOLDEN_DIR, GOLDEN, &text, &[0]);
        return;
    }
    let baseline = std::fs::read_to_string(std::path::Path::new(GOLDEN_DIR).join(GOLDEN))
        .expect("alloc baseline exists; bless with PARITY_BLESS=1");
    compare(&baseline, &rows);
}

fn measure_all() -> Vec<Row> {
    let run = SyntheticRun::build();
    let calibration = run.truth_calibration();
    let broad = run.broad_bounds();
    let num_cycles = run.scorer.index.ms1_cycle_mapping().len();
    let flats: Vec<FlatIdx> = run.library.geometry().flats().collect();
    let in_range = run.scorer.count_in_fragmented_range(&run.library);
    let mut rows = Vec::with_capacity(8);

    for (name, kind) in [
        ("worker_init.calibrant", WorkerKind::Calibrant),
        ("worker_init.main_smoothed", WorkerKind::MainSmoothed),
        ("worker_init.main_raw", WorkerKind::MainRaw),
    ] {
        let (worker, allocated) = measure(|| new_worker(kind, num_cycles));
        drop(worker);
        rows.push(Row {
            name,
            allocated,
            candidates: 0,
        });
    }
    assert_smoothing_only_where_spec_smooths(&rows, num_cycles);

    // Phase 3, calibrated: warm the worker on every slot, then measure.
    let mut scorer = run.scorer.batch_scorer(
        &run.library,
        calibration.bounds(),
        calibration.poisson_gain(),
        None,
        None,
    );
    let (warm, _, _) = scorer.score(&flats);
    let ((scored, _, _), allocated) = measure(|| scorer.score(&flats));
    assert_eq!(warm.len(), scored.len());
    rows.push(Row {
        name: "per_candidate.main_calibrated",
        allocated,
        candidates: in_range,
    });
    drop((warm, scored, scorer));

    // Phase 3 without calibration (the raw / decoy-free path).
    let mut scorer = run
        .scorer
        .batch_scorer(&run.library, &broad, None, None, None);
    let (warm, _, _) = scorer.score(&flats);
    let ((scored, _, _), allocated) = measure(|| scorer.score(&flats));
    assert_eq!(warm.len(), scored.len());
    rows.push(Row {
        name: "per_candidate.main_raw",
        allocated,
        candidates: in_range,
    });
    drop((warm, scored, scorer));

    // Phase 1 prescore over the gated slots.
    let config = CalibrationConfig::default();
    let capacity = config
        .n_calibrants
        .div_ceil(timsseek::scoring::CALIBRANT_RT_BANDS);
    let mut timings = PrescoreTimings::default();
    let gated = run.scorer.phase1_gate(&run.library, flats, &mut timings);
    let mut prescore =
        run.scorer
            .prescore_batches(&run.library, &broad, capacity, run.library.rt_range(), None);
    let batch = gated.batches(gated.len()).next().expect("gated slots");
    let warm = prescore.score(batch, &mut timings);
    let (heaps, allocated) = measure(|| prescore.score(batch, &mut timings));
    rows.push(Row {
        name: "per_candidate.prescore",
        allocated,
        candidates: gated.len(),
    });
    drop((warm, heaps));
    rows
}

/// Fails on any measure above its baseline; reports measures below it.
fn compare(baseline: &str, rows: &[Row]) {
    let mut failures = Vec::with_capacity(rows.len());
    let mut lowered = Vec::with_capacity(rows.len());
    for row in rows {
        let line = baseline
            .lines()
            .find(|line| line.split('\t').next() == Some(row.name))
            .unwrap_or_else(|| panic!("{} has no baseline; bless with PARITY_BLESS=1", row.name));
        let fields: Vec<u64> = line
            .split('\t')
            .skip(1)
            .map(|field| field.parse().expect("numeric baseline"))
            .collect();
        let (count, bytes, candidates) = (fields[0], fields[1], fields[2]);
        assert_eq!(
            candidates, row.candidates as u64,
            "{}: the fixture's candidate count moved",
            row.name
        );
        // Worker init is gated on bytes, per-candidate passes on allocations;
        // both columns are reported for each.
        let (measured, limit, unit) = if row.name.starts_with("worker_init") {
            (row.allocated.bytes, bytes, "bytes")
        } else {
            (row.allocated.count, count, "allocations")
        };
        if measured > limit {
            failures.push(format!("{}: {measured} {unit} > 0a {limit}", row.name));
        } else if measured < limit {
            lowered.push(format!("{}: {measured} {unit} < 0a {limit}", row.name));
        }
    }
    if !lowered.is_empty() {
        eprintln!("below the 0a baseline (re-bless to lock in): {lowered:#?}");
    }
    assert!(failures.is_empty(), "allocation regressions: {failures:#?}");
}

/// The two main workers differ by exactly the smoothing buffers, and the
/// calibrant worker allocates exactly the raw trace buffers: neither the
/// calibrant nor a smoothing-off worker owns smoothing buffers.
fn assert_smoothing_only_where_spec_smooths(rows: &[Row], num_cycles: usize) {
    let bytes = |name: &str| {
        rows.iter()
            .find(|row| row.name == name)
            .expect("worker row measured")
            .allocated
            .bytes
    };
    let traces = |smoothing| {
        let spec = TraceSpec::new(smoothing);
        let (buffers, allocated) = measure(|| TraceBuffers::new(spec, num_cycles, TOP_N_FRAGMENTS));
        drop(buffers);
        allocated.bytes
    };
    let raw = traces(Smoothing::Off);
    let smoothing_bytes = traces(Smoothing::SavGol7) - raw;
    assert!(smoothing_bytes > 0, "smoothing buffers allocate");
    assert_eq!(
        bytes("worker_init.main_smoothed") - bytes("worker_init.main_raw"),
        smoothing_bytes
    );
    assert_eq!(bytes("worker_init.calibrant"), raw);
}
