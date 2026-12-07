//! Stage-split parity captures (checkpoint 0a).
//!
//! Every later checkpoint of the stage-split refactor must reproduce these
//! captures on the synthetic run (`timsseek::test_support::synthetic`), or list
//! each difference as float reordering. They are golden text files under
//! `tests/parity/`, key columns first, so two checkpoints diff with `diff`. Run
//! the whole suite with `task parity`.
//!
//! Three kinds of capture:
//!
//! - `e2e_*`: the production orchestration ([`super::execute_pipeline`]) with
//!   shadows on, the Phase-1 dump and a precursor trace of every target row;
//!   `e2e_raw_*` the same for a decoy-free library (the raw path);
//!   `e2e_smoothing_off_*` the supervised path with main-scoring smoothing
//!   off and one slot rejected at the apex stage. Their outputs are the files
//!   a user gets.
//! - `schema_*`, `lanes_*`: Parquet schemas (supervised and raw) and ordered
//!   lane names for the fixture library, an RT-absent isotope-disabled one,
//!   and a decoy-free one.
//! - the library chain: the same phases called one by one with shadows off, so
//!   the gate's two delicate boundaries are captured directly: per-slot Phase-3
//!   outcomes before `IonSearchAccumulator` folds them into counts
//!   (`slots.tsv`), and the winning slot's `FlatIdx` (as library id + variant)
//!   before competition discards it (`winners.tsv`, which must hold a
//!   mass-shift winner). Then the rescore inputs: fold assignment,
//!   representative projected rows, the dashboard frame and q-values.
//!
//! `PARITY_BLESS=1` rewrites the goldens. A mismatch writes `<name>.actual`
//! next to the golden (gitignored) and fails with the first differing line.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;

use timsquery::Target;
use timsquery::models::{
    FlatIdx,
    RowIdx,
};
use timsseek::ScoringFields;
use timsseek::ml::RescoreSeedSalt;
use timsseek::scoring::pipeline::{
    Phase3Stage,
    Phase3Trace,
};
use timsseek::test_support::kernels::{
    all_lane_row,
    fold_assignment,
};
use timsseek::test_support::synthetic::{
    LibraryOptions,
    SyntheticRun,
    broad_tolerance,
};

use super::*;

const GOLDEN_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/parity");
/// Small batches, so Phase 1 convergence checks and batch boundaries happen.
const CHUNK_SIZE: usize = 64;
/// Several threads, so `BlockWorkers` splits batches into blocks.
const THREADS: usize = 4;
/// Rows of the projected-row and dashboard-frame captures.
const REPRESENTATIVE_ROWS: usize = 8;

/// Phase 3 timer keys are assigned in one helper both paths call, and the
/// e2e captures strip `*_ms`, so a swapped assignment would pass them. Pin
/// each counter-to-key assignment in the source, once, and no other writer.
#[test]
fn stage_split_parity_phase3_timer_keys() {
    let source = include_str!("../processing.rs");
    assert_eq!(
        source.matches("set_phase3_timers(&mut report, &").count(),
        2
    );
    for counter in ["extraction", "scoring", "spectral_query", "assembly"] {
        let key = format!("phase3_{counter}_thread_ms");
        let assignment = format!("report.{key} = timings.{counter}.as_millis() as u64;");
        assert_eq!(source.matches(&assignment).count(), 1, "{assignment}");
        assert_eq!(
            source.matches(&key).count(),
            1,
            "only the helper writes {key}"
        );
    }
}

#[test]
fn stage_split_parity_e2e() {
    let run = SyntheticRun::build();
    let dir = tempfile::tempdir().unwrap();
    let selection_path = dir.path().join("trace_request.tsv");
    write_trace_request(&run.library, &selection_path);
    let selection = precursor_trace::TraceSelection::read(&selection_path, &run.library).unwrap();

    let traced = dir.path().join("traced");
    let plain = dir.path().join("plain");
    let report = in_pool(|| run_e2e(&run, &traced, Some(&selection), true));
    in_pool(|| run_e2e(&run, &plain, None, false));

    let results = decode_results(&traced.join(RESULTS_PARQUET));
    // Tracing and the dump only record; the scored output must not move.
    assert_eq!(
        results,
        decode_results(&plain.join(RESULTS_PARQUET)),
        "a traced run must write the same results as an untraced one"
    );
    check_golden("e2e_results.tsv", &results, &[0, 1, 2]);
    let trace = read(&traced.join(crate::artifacts::PRECURSOR_TRACE_TSV));
    let trace_key = [column(&trace, "library_id"), column(&trace, "variant")];
    check_golden("e2e_precursor_trace.tsv", &trace, &trace_key);
    check_golden(
        "e2e_phase1_candidates.tsv",
        &sorted_body(&read(&traced.join(PHASE1_CANDIDATES_TSV))),
        &[0, 1, 2, 3],
    );
    check_golden(
        "e2e_calibration.json",
        &read(&traced.join("calibration.json")),
        &[],
    );
    check_golden(
        "e2e_feature_stats.tsv",
        &read(&traced.join(crate::artifacts::FEATURE_STATS_TSV)),
        &[0, 3],
    );
    check_golden(
        "e2e_feature_importance.tsv",
        &read(&traced.join(crate::artifacts::FEATURE_IMPORTANCE_TSV)),
        &[0, 2],
    );
    check_golden("e2e_report.json", &report_without_timings(&report), &[]);
}

/// A row's `calibrated_rt_seconds` is NaN exactly when its primary window is
/// the full run (raw bounds, or a library without RT under a curve), and
/// otherwise the curve's prediction at its library RT.
#[test]
fn stage_split_parity_calibrated_rt_nan_exactly_on_full_run() {
    use timsseek::rt_calibration::LibraryRT;
    use timsseek::scoring::QueryBounds;

    let run = SyntheticRun::build();
    let calibration = run.truth_calibration();
    let rt_absent = run.library_with(LibraryOptions {
        rt: false,
        ..LibraryOptions::DEFAULT
    });
    let score = |library: &ReferenceLibrary, bounds: &QueryBounds| {
        let flats: Vec<FlatIdx> = library.geometry().flats().collect();
        let (rows, _, _) = run
            .scorer
            .batch_scorer(library, bounds, None, None, None)
            .score(&flats);
        assert!(!rows.is_empty());
        rows.into_iter().map(|row| row.scoring.rt)
    };
    for rt in score(&run.library, calibration.bounds()) {
        let window = calibration
            .bounds()
            .primary(Some(LibraryRT(rt.library_rt)))
            .unwrap();
        assert_eq!(
            rt.calibrated_rt_seconds,
            window.center().expect("a curve window has a center").0
        );
    }
    assert!(score(&run.library, &run.broad_bounds()).all(|rt| rt.calibrated_rt_seconds.is_nan()));
    assert!(score(&rt_absent, calibration.bounds()).all(|rt| rt.calibrated_rt_seconds.is_nan()));
}

/// The supervised path with main-scoring smoothing off, on a library whose
/// row 0 has zero predicted fragment intensities: that strongly eluting
/// target extracts and is then rejected at the apex stage.
#[test]
fn stage_split_parity_e2e_smoothing_off() {
    let mut run = SyntheticRun::build();
    run.scorer.scoring.main.smoothing = timsseek::scoring::traces::Smoothing::Off;
    let library = run.library_with(LibraryOptions {
        zero_predictions: true,
        ..LibraryOptions::DEFAULT
    });
    let dir = tempfile::tempdir().unwrap();
    let selection_path = dir.path().join("trace_request.tsv");
    write_trace_request(&library, &selection_path);
    let selection = precursor_trace::TraceSelection::read(&selection_path, &library).unwrap();
    let out = dir.path().join("out");
    let report = in_pool(|| run_e2e_on(&library, &run, &out, Some(&selection), true));

    check_golden(
        "e2e_smoothing_off_results.tsv",
        &decode_results(&out.join(RESULTS_PARQUET)),
        &[0, 1, 2],
    );
    let trace = read(&out.join(crate::artifacts::PRECURSOR_TRACE_TSV));
    let dropped = column(&trace, "dropped_stage");
    assert!(
        trace
            .lines()
            .any(|line| line.split('\t').nth(dropped) == Some("phase3_apex")),
        "the zero-prediction row must be rejected at the apex stage"
    );
    let trace_key = [column(&trace, "library_id"), column(&trace, "variant")];
    check_golden("e2e_smoothing_off_precursor_trace.tsv", &trace, &trace_key);
    check_golden(
        "e2e_smoothing_off_phase1_candidates.tsv",
        &sorted_body(&read(&out.join(PHASE1_CANDIDATES_TSV))),
        &[0, 1, 2, 3],
    );
    check_golden(
        "e2e_smoothing_off_report.json",
        &report_without_timings(&report),
        &[],
    );
}

/// Calibrant search reads none of `[scoring.main]`: with every main knob
/// changed, a run selects the same calibrants and fits the same calibration,
/// while its main-scoring results move.
#[test]
fn stage_split_parity_calibrants_ignore_scoring_main() {
    use timsseek::scoring::params::{
        BlurPasses,
        NonNegative,
        ProfileParams,
    };
    use timsseek::scoring::traces::{
        Smoothing,
        TraceSpec,
    };

    let default = SyntheticRun::build();
    let mut changed = SyntheticRun::build();
    let knob = |value| NonNegative::new(value).unwrap();
    changed.scorer.scoring.main = TraceSpec {
        smoothing: Smoothing::Off,
        profile: ProfileParams {
            cos_pow: knob(1.0),
            i_exp: knob(0.5),
            s_ratio: knob(0.0),
            blur_passes: BlurPasses::new(0).unwrap(),
        },
    };
    assert_ne!(changed.scorer.scoring, default.scorer.scoring);

    let dir = tempfile::tempdir().unwrap();
    let outputs = [(&default, "default"), (&changed, "changed")].map(|(run, name)| {
        let out = dir.path().join(name);
        in_pool(|| run_e2e(run, &out, None, true));
        out
    });
    let [default_out, changed_out] = &outputs;
    let read_both = |file: &str| [read(&default_out.join(file)), read(&changed_out.join(file))];

    let [default_candidates, changed_candidates] = read_both(PHASE1_CANDIDATES_TSV);
    assert_eq!(
        sorted_body(&default_candidates),
        sorted_body(&changed_candidates)
    );
    let [default_calibration, changed_calibration] = read_both("calibration.json");
    assert_eq!(default_calibration, changed_calibration);
    assert_ne!(
        decode_results(&default_out.join(RESULTS_PARQUET)),
        decode_results(&changed_out.join(RESULTS_PARQUET)),
        "the changed knobs must reach main scoring"
    );
}

/// The decoy-free (raw) path over the same run: full-RT scoring, shadows on,
/// no calibration, competition, rescoring or q-values.
#[test]
fn stage_split_parity_raw_e2e() {
    let run = SyntheticRun::build();
    let library = run.library_with(LibraryOptions {
        decoys: timsseek::DecoyPolicy::Never,
        ..LibraryOptions::DEFAULT
    });
    let dir = tempfile::tempdir().unwrap();
    let selection_path = dir.path().join("trace_request.tsv");
    write_trace_request(&library, &selection_path);
    let selection = precursor_trace::TraceSelection::read(&selection_path, &library).unwrap();
    let traced = dir.path().join("traced");
    let plain = dir.path().join("plain");
    let report = in_pool(|| run_e2e_on(&library, &run, &traced, Some(&selection), false));
    in_pool(|| run_e2e_on(&library, &run, &plain, None, false));
    assert!(report.raw_scores, "a decoy-free library takes the raw path");

    let results = decode_results(&traced.join(RESULTS_PARQUET));
    assert_eq!(
        results,
        decode_results(&plain.join(RESULTS_PARQUET)),
        "a traced raw run must write the same results as an untraced one"
    );
    check_golden("e2e_raw_results.tsv", &results, &[0, 1, 2]);
    let trace = read(&traced.join(crate::artifacts::PRECURSOR_TRACE_TSV));
    let trace_key = [column(&trace, "library_id"), column(&trace, "variant")];
    check_golden("e2e_raw_precursor_trace.tsv", &trace, &trace_key);
    check_golden("e2e_raw_report.json", &report_without_timings(&report), &[]);
}

/// Parquet schemas (supervised and raw) and lane names for three library
/// shapes: the fixture, an RT-absent isotope-disabled one, and a decoy-free
/// one. Only the empty batch reads the schema, so each is an empty file.
#[test]
fn stage_split_parity_schemas() {
    let run = SyntheticRun::build();
    let shapes = [
        ("default", LibraryOptions::DEFAULT),
        (
            "rt_absent_isotopes_off",
            LibraryOptions {
                rt: false,
                fragment_isotopes: false,
                ..LibraryOptions::DEFAULT
            },
        ),
        (
            "no_decoys",
            LibraryOptions {
                decoys: timsseek::DecoyPolicy::Never,
                ..LibraryOptions::DEFAULT
            },
        ),
    ];
    let dir = tempfile::tempdir().unwrap();
    for (shape, options) in shapes {
        let library = run.library_with(options);
        if shape == "rt_absent_isotopes_off" {
            assert!(!library.scoring_plan().fragment_isotopes().enabled);
            assert_eq!(library.geometry().rt_axis(), &timsquery::RtAxis::Absent);
        }
        check_golden(
            &format!("lanes_{shape}.tsv"),
            &lane_names(&library),
            &[0, 1],
        );
        for mode in ["supervised", "raw"] {
            let path = dir.path().join(format!("{shape}_{mode}.parquet"));
            let writer = if mode == "raw" {
                timsseek::scoring::parquet_writer::ResultParquetWriter::raw(&path, 16, &library)
            } else {
                timsseek::scoring::parquet_writer::ResultParquetWriter::new(&path, 16, &library)
            };
            writer.unwrap().close().unwrap();
            check_golden(&format!("schema_{shape}_{mode}.tsv"), &schema(&path), &[0]);
        }
    }
}

/// Raw scoring without shadows streams: the batch loop hands every batch to
/// its sink and holds nothing past it, so memory is one batch plus the
/// writer's row group however large the library.
#[test]
fn raw_scoring_without_shadows_holds_one_batch_at_a_time() {
    let run = SyntheticRun::build();
    let library = run.library_with(LibraryOptions {
        decoys: timsseek::DecoyPolicy::Never,
        ..LibraryOptions::DEFAULT
    });
    assert!(!library.has_decoys());
    let broad = run.broad_bounds();
    let pass = ScoreRun {
        library: &library,
        pipeline: &run.scorer,
        bounds: &broad,
        poisson_gain: None,
        chunk_size: CHUNK_SIZE,
        trace: None,
        shadow: None,
    };
    let mut batches = 0usize;
    let mut rows_max = 0usize;
    let mut rows_total = 0usize;
    let scores = in_pool(|| {
        pass.score(|rows| {
            batches += 1;
            rows_max = rows_max.max(rows.len());
            rows_total += rows.len();
            Ok(())
        })
    })
    .unwrap();
    assert_eq!(batches, library.len().div_ceil(CHUNK_SIZE));
    assert!(rows_max <= CHUNK_SIZE, "rows_max={rows_max}");
    assert!(rows_total > CHUNK_SIZE, "the fixture spans several batches");
    assert_eq!(rows_total, scores.total_scored);
    assert_eq!(scores.scored.total(), rows_total);
}

#[test]
fn stage_split_parity_library_chain() {
    let run = SyntheticRun::build();
    let captures = in_pool(|| library_chain(&run));
    for (name, text, key) in captures {
        check_golden(name, &text, &key);
    }
}

fn in_pool<T: Send>(work: impl FnOnce() -> T + Send) -> T {
    rayon::ThreadPoolBuilder::new()
        .num_threads(THREADS)
        .build()
        .unwrap()
        .install(work)
}

fn run_e2e(
    run: &SyntheticRun,
    out: &Path,
    selection: Option<&precursor_trace::TraceSelection>,
    phase1_candidates: bool,
) -> timsseek::scoring::PipelineReport {
    run_e2e_on(&run.library, run, out, selection, phase1_candidates)
}

fn run_e2e_on(
    library: &ReferenceLibrary,
    run: &SyntheticRun,
    out: &Path,
    selection: Option<&precursor_trace::TraceSelection>,
    phase1_candidates: bool,
) -> timsseek::scoring::PipelineReport {
    std::fs::create_dir_all(out).unwrap();
    let output = OutputConfig {
        uri: out.to_str().unwrap().to_owned(),
    };
    let calibration = CalibrationConfig::default();
    let options = PipelineOptions {
        chunk_size: CHUNK_SIZE,
        output: &output,
        max_qvalue: 1.0,
        tolerance: &broad_tolerance(),
        calibration: &calibration,
        no_feature_stats: false,
        rescore_model: RescoreModel::default(),
        rescore_seed_salt: RescoreSeedSalt::default(),
        trace_selection: selection,
        phase1_candidates,
    };
    execute_pipeline(library, None, &run.scorer, &options).unwrap()
}

/// Every target row, by sequence and charge, so the trace covers every slot.
fn write_trace_request(library: &ReferenceLibrary, path: &Path) {
    let geom = library.geometry();
    let mut text = String::from("modified\tcharge\n");
    for row in geom.rows() {
        let peptide = geom
            .analyte(row)
            .peptide
            .known()
            .expect("fixture rows have peptides");
        writeln!(text, "{}\t{}", peptide.residues, geom.charge(row)).unwrap();
    }
    std::fs::write(path, text).unwrap();
}

/// The library chain, shadows off. Returns `(golden name, text, key columns)`.
fn library_chain(run: &SyntheticRun) -> Vec<(&'static str, String, Vec<usize>)> {
    let library = &run.library;
    let scorer = &run.scorer;
    let config = CalibrationConfig::default();
    let broad = run.broad_bounds();
    let link = RtLink::identity();
    let inputs = CalibrantInputs {
        library,
        link: &link,
        config: &config,
        bounds: &broad,
        batch_size: CHUNK_SIZE,
    };
    let (calibrants, _) = calibration::search_calibrants(scorer, &inputs, None);
    let calibration = calibrate(scorer, &inputs, &calibrants.picks, &broad_tolerance())
        .with_rt_axis(library.geometry().rt_axis());
    assert!(
        calibration.has_rt_calibration(),
        "the synthetic run fits an RT curve"
    );

    let slots = SlotIndex::new(library);
    let flats: Vec<FlatIdx> = library.geometry().flats().collect();
    let traces: HashMap<FlatIdx, std::sync::Mutex<Phase3Trace>> = flats
        .iter()
        .map(|&flat| (flat, Default::default()))
        .collect();
    let mut scored = Vec::with_capacity(flats.len());
    let mut skips = SkipCounts::default();
    let mut batch_scorer = scorer.batch_scorer(
        library,
        calibration.bounds(),
        calibration.poisson_gain(),
        Some(&traces),
        None,
    );
    for batch in flats.chunks(CHUNK_SIZE) {
        let (rows, _, batch_skips) = batch_scorer.score(batch);
        scored.extend(rows);
        skips += batch_skips;
    }
    let slots_tsv = slot_outcomes(library, &flats, &traces, &skips);
    let scored_tsv = scored_rows(library, &slots, &scored);

    let competed = target_decoy_compete(scored, library, None);
    let winners_tsv = winners(library, &slots, &competed);

    let mut ordered = competed.clone();
    let folds = fold_assignment(&mut ordered, RescoreSeedSalt::default());
    let folds_tsv = fold_rows(library, &slots, &ordered, &folds);
    let projected_tsv = projected_rows(library, &slots, &ordered);

    let (finals, _) = rescore_with(
        RescoreModel::default(),
        RescoreSeedSalt::default(),
        competed,
        library,
    )
    .expect("the synthetic run rescores");
    let dashboard_tsv = dashboard_frame(library, &slots, &finals);
    let qvalues_tsv = qvalue_rows(library, &slots, &finals);

    vec![
        ("slots.tsv", slots_tsv, vec![0, 1]),
        ("scored.tsv", scored_tsv, vec![0, 1]),
        ("winners.tsv", winners_tsv, vec![0, 1]),
        ("folds.tsv", folds_tsv, vec![1, 2]),
        ("projected_rows.tsv", projected_tsv, vec![0, 1, 2]),
        ("dashboard_frame.tsv", dashboard_tsv, vec![0, 1, 2]),
        ("qvalues.tsv", qvalues_tsv, vec![0, 1]),
    ]
}

/// Maps a scored row's identity back to the slot it was scored from, and names
/// a slot by its library id and variant: stable across arena layouts.
struct SlotIndex {
    by_identity: HashMap<(RowIdx, bool, u64), FlatIdx>,
}

impl SlotIndex {
    fn new(library: &ReferenceLibrary) -> Self {
        let geom = library.geometry();
        let mut by_identity = HashMap::with_capacity(library.len());
        for flat in geom.flats() {
            let (row, _) = geom.split_flat(flat);
            let key = (
                row,
                geom.is_target(flat),
                library.item_at(flat).mono_precursor_mz().to_bits(),
            );
            assert!(
                by_identity.insert(key, flat).is_none(),
                "ambiguous slot identity"
            );
        }
        Self { by_identity }
    }

    fn flat_of(&self, scoring: &ScoringFields) -> FlatIdx {
        let id = &scoring.identity;
        self.by_identity[&(id.row, id.is_target, id.precursor_mz.to_bits())]
    }
}

/// `library_id\tvariant`: the slot's stable name.
fn slot_name(library: &ReferenceLibrary, flat: FlatIdx) -> String {
    let geom = library.geometry();
    let (row, variant) = geom.split_flat(flat);
    format!("{}\t{variant}", geom.output_id(row))
}

fn stage_name(stage: Phase3Stage) -> &'static str {
    match stage {
        Phase3Stage::PrecursorRange => "precursor_range",
        Phase3Stage::ExpectedFragments => "expected_fragments",
        Phase3Stage::Extraction => "extraction",
        Phase3Stage::Apex => "apex",
        Phase3Stage::Finalize => "finalize",
        Phase3Stage::Scored => "scored",
    }
}

fn opt<T: std::fmt::Debug>(value: Option<T>) -> String {
    value.map_or_else(String::new, |value| format!("{value:?}"))
}

/// One row per library slot: where Phase 3 stopped and why, before any count.
/// The per-reason totals must equal the batch `SkipCounts`.
fn slot_outcomes(
    library: &ReferenceLibrary,
    flats: &[FlatIdx],
    traces: &HashMap<FlatIdx, std::sync::Mutex<Phase3Trace>>,
    skips: &SkipCounts,
) -> String {
    let mut text = String::from(
        "library_id\tvariant\tis_target\tstage\tskip\tmain_score\tapex_rt_seconds\t\
         matched_fragments\trt_window_ms\n",
    );
    let mut recount = SkipCounts::default();
    for &flat in flats {
        let trace = traces[&flat].lock().unwrap();
        if let Some(reason) = trace.skip {
            recount.bump(reason);
        }
        let rt_window = trace.rt_window.map(|rt| {
            let range = rt.range_millis();
            format!("{}..{}", range.start(), range.end())
        });
        writeln!(
            text,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            slot_name(library, flat),
            library.geometry().is_target(flat),
            stage_name(trace.stage),
            opt(trace.skip),
            opt(trace.main_score),
            opt(trace.apex_rt_seconds),
            opt(trace.matched_fragments),
            rt_window.unwrap_or_default(),
        )
        .unwrap();
    }
    assert_eq!(
        format!("{recount:?}"),
        format!("{skips:?}"),
        "per-slot rejects must add up to the folded skip counts"
    );
    text
}

/// Every Phase-3 row before competition: its slot, main score and rank, then
/// its all-lane feature row (result-meta lanes NaN, as before rescore).
fn scored_rows(
    library: &ReferenceLibrary,
    slots: &SlotIndex,
    scored: &[ScoredCandidate],
) -> String {
    let names = timsseek::ml::qvalues::all_feature_name_set(library);
    let mut text = String::from("library_id\tvariant\tis_target\tmain_score\trank");
    for name in &names {
        write!(text, "\t{name}").unwrap();
    }
    text.push('\n');
    for row in scored {
        let flat = slots.flat_of(&row.scoring);
        write!(
            text,
            "{}\t{}\t{:?}\t{:?}",
            slot_name(library, flat),
            row.scoring.identity.is_target,
            row.scoring.primary.main_score,
            row.scoring.primary.rank(),
        )
        .unwrap();
        let lanes = all_lane_row(library, &row.clone().into_competed());
        assert_eq!(lanes.len(), names.len());
        for value in lanes {
            write!(text, "\t{value:?}").unwrap();
        }
        text.push('\n');
    }
    text
}

/// Competition winners, named by slot. The fixture must produce at least one
/// mass-shift (variant > 0) winner: the identity competition must not lose.
fn winners(
    library: &ReferenceLibrary,
    slots: &SlotIndex,
    competed: &[CompetedCandidate],
) -> String {
    let mut text = String::from("library_id\tvariant\tis_target\tmain_score\n");
    let mut mass_shift_winners = 0usize;
    let mut lines = Vec::with_capacity(competed.len());
    for row in competed {
        let flat = slots.flat_of(&row.scoring);
        let (_, variant) = library.geometry().split_flat(flat);
        if variant > 0 {
            mass_shift_winners += 1;
        }
        lines.push(format!(
            "{}\t{}\t{:?}",
            slot_name(library, flat),
            row.scoring.identity.is_target,
            row.scoring.primary.main_score
        ));
    }
    assert!(
        mass_shift_winners > 0,
        "the fixture must have a mass-shift winner"
    );
    lines.sort_unstable();
    for line in lines {
        text.push_str(&line);
        text.push('\n');
    }
    text
}

fn lane_names(library: &ReferenceLibrary) -> String {
    let linear = timsseek::ml::qvalues::linear_feature_name_set(library);
    let nonlinear = timsseek::ml::qvalues::nonlinear_feature_name_set(library);
    let all = timsseek::ml::qvalues::all_feature_name_set(library);
    assert_eq!(all.len(), linear.len() + nonlinear.len());
    let mut text = String::from("lane\tposition\tname\n");
    for (lane, names) in [
        ("linear", &linear),
        ("nonlinear", &nonlinear),
        ("all", &all),
    ] {
        for (position, name) in names.iter().enumerate() {
            writeln!(text, "{lane}\t{position}\t{name}").unwrap();
        }
    }
    text
}

fn fold_rows(
    library: &ReferenceLibrary,
    slots: &SlotIndex,
    ordered: &[CompetedCandidate],
    folds: &[u8],
) -> String {
    let mut text = String::from("position\tlibrary_id\tvariant\tfold\n");
    for (position, (row, fold)) in ordered.iter().zip(folds).enumerate() {
        let flat = slots.flat_of(&row.scoring);
        writeln!(text, "{position}\t{}\t{fold}", slot_name(library, flat)).unwrap();
    }
    text
}

/// The first rows of the fold order, long format: one value per line.
fn projected_rows(
    library: &ReferenceLibrary,
    slots: &SlotIndex,
    ordered: &[CompetedCandidate],
) -> String {
    let names = timsseek::ml::qvalues::all_feature_name_set(library);
    let mut text = String::from("library_id\tvariant\tlane_position\tname\tvalue\n");
    for row in ordered.iter().take(REPRESENTATIVE_ROWS) {
        let slot = slot_name(library, slots.flat_of(&row.scoring));
        for (position, (name, value)) in names.iter().zip(all_lane_row(library, row)).enumerate() {
            writeln!(text, "{slot}\t{position}\t{name}\t{value:?}").unwrap();
        }
    }
    text
}

/// `feature_frame` (the rescore dashboard's input) for the best rows by
/// q-value order, long format.
fn dashboard_frame(
    library: &ReferenceLibrary,
    slots: &SlotIndex,
    finals: &[timsseek::FinalResult],
) -> String {
    let rows = &finals[..REPRESENTATIVE_ROWS.min(finals.len())];
    let (names, matrix) = timsseek::ml::qvalues::feature_frame(library, rows);
    assert_eq!(matrix.len(), names.len() * rows.len());
    let mut text = String::from("library_id\tvariant\tlane_position\tname\tvalue\n");
    for (row, values) in rows.iter().zip(matrix.chunks_exact(names.len())) {
        let slot = slot_name(library, slots.flat_of(&row.scoring));
        for (position, (name, value)) in names.iter().zip(values).enumerate() {
            writeln!(text, "{slot}\t{position}\t{name}\t{value:?}").unwrap();
        }
    }
    text
}

fn qvalue_rows(
    library: &ReferenceLibrary,
    slots: &SlotIndex,
    finals: &[timsseek::FinalResult],
) -> String {
    let mut text = String::from("library_id\tvariant\tis_target\tdiscriminant_score\tqvalue\n");
    let mut lines: Vec<String> = finals
        .iter()
        .map(|row| {
            format!(
                "{}\t{}\t{:?}\t{:?}",
                slot_name(library, slots.flat_of(&row.scoring)),
                row.scoring.identity.is_target,
                row.discriminant_score,
                row.qvalue
            )
        })
        .collect();
    lines.sort_unstable();
    for line in lines {
        text.push_str(&line);
        text.push('\n');
    }
    text
}

fn report_without_timings(report: &timsseek::scoring::PipelineReport) -> String {
    let mut value = serde_json::to_value(report).unwrap();
    strip_timings(&mut value);
    let counts = serde_json::json!({
        "scored": [report.scored.targets, report.scored.decoys],
        "competed": [report.competed.targets, report.competed.decoys],
        "written": [report.written.targets, report.written.decoys],
    });
    value["label_counts"] = counts;
    let mut text = serde_json::to_string_pretty(&value).unwrap();
    text.push('\n');
    text
}

/// Drops every wall-clock field (`*_ms`); counts and skips stay.
fn strip_timings(value: &mut serde_json::Value) {
    if let serde_json::Value::Object(map) = value {
        map.retain(|key, _| !key.ends_with("_ms"));
        for child in map.values_mut() {
            strip_timings(child);
        }
    }
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

fn column(text: &str, name: &str) -> usize {
    text.lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|header| header == name)
        .unwrap_or_else(|| panic!("no {name} column"))
}

/// Header, then the body lines sorted: for files whose row order follows
/// thread scheduling.
fn sorted_body(text: &str) -> String {
    let mut lines = text.lines();
    let header = lines.next().unwrap();
    let mut body: Vec<&str> = lines.collect();
    body.sort_unstable();
    let mut out = String::with_capacity(text.len());
    out.push_str(header);
    out.push('\n');
    for line in body {
        out.push_str(line);
        out.push('\n');
    }
    out
}

/// `results.parquet` as TSV: every column, rows sorted by
/// `(library_id, precursor_charge, precursor_mz)`, those three first.
fn decode_results(path: &Path) -> String {
    use arrow::array::{
        Array,
        AsArray,
    };
    use arrow::datatypes::{
        DataType,
        Float32Type,
        Float64Type,
        Int32Type,
        Int64Type,
        UInt8Type,
        UInt16Type,
        UInt32Type,
        UInt64Type,
    };
    let file = std::fs::File::open(path).unwrap();
    let reader = parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(file)
        .unwrap()
        .build()
        .unwrap();
    let mut header: Vec<String> = Vec::new();
    let mut rows: Vec<Vec<String>> = Vec::new();
    for batch in reader {
        let batch = batch.unwrap();
        if header.is_empty() {
            header = batch
                .schema()
                .fields()
                .iter()
                .map(|f| f.name().clone())
                .collect();
        }
        let mut columns: Vec<Vec<String>> = Vec::with_capacity(batch.num_columns());
        for array in batch.columns() {
            let cell = |i: usize| -> String {
                if array.is_null(i) {
                    return "null".to_owned();
                }
                match array.data_type() {
                    DataType::Float32 => {
                        format!("{:?}", array.as_primitive::<Float32Type>().value(i))
                    }
                    DataType::Float64 => {
                        format!("{:?}", array.as_primitive::<Float64Type>().value(i))
                    }
                    DataType::UInt8 => array.as_primitive::<UInt8Type>().value(i).to_string(),
                    DataType::UInt16 => array.as_primitive::<UInt16Type>().value(i).to_string(),
                    DataType::UInt32 => array.as_primitive::<UInt32Type>().value(i).to_string(),
                    DataType::UInt64 => array.as_primitive::<UInt64Type>().value(i).to_string(),
                    DataType::Int32 => array.as_primitive::<Int32Type>().value(i).to_string(),
                    DataType::Int64 => array.as_primitive::<Int64Type>().value(i).to_string(),
                    DataType::Boolean => array.as_boolean().value(i).to_string(),
                    DataType::Utf8 => array.as_string::<i32>().value(i).to_owned(),
                    other => panic!("results column type {other} has no TSV rendering"),
                }
            };
            columns.push((0..batch.num_rows()).map(cell).collect());
        }
        for i in 0..batch.num_rows() {
            rows.push(columns.iter().map(|column| column[i].clone()).collect());
        }
    }
    let position = |name: &str| header.iter().position(|h| h == name).unwrap();
    let key = [
        position("library_id"),
        position("precursor_charge"),
        position("precursor_mz"),
    ];
    let order: Vec<usize> = key
        .iter()
        .copied()
        .chain((0..header.len()).filter(|i| !key.contains(i)))
        .collect();
    let mut lines: Vec<String> = rows
        .iter()
        .map(|row| {
            order
                .iter()
                .map(|&i| row[i].as_str())
                .collect::<Vec<_>>()
                .join("\t")
        })
        .collect();
    lines.sort_unstable();
    let mut text = order
        .iter()
        .map(|&i| header[i].as_str())
        .collect::<Vec<_>>()
        .join("\t");
    text.push('\n');
    for line in lines {
        text.push_str(&line);
        text.push('\n');
    }
    text
}

fn check_golden(name: &str, actual: &str, key: &[usize]) {
    timsseek::test_support::golden::check(GOLDEN_DIR, name, actual, key);
}

/// One line per Parquet field (`position, name, type, nullable`), then the
/// file's key-value metadata (`#key`, value).
fn schema(path: &Path) -> String {
    let file = std::fs::File::open(path).unwrap();
    let builder =
        parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
    let mut text = String::from("position\tname\ttype\tnullable\n");
    for (position, field) in builder.schema().fields().iter().enumerate() {
        writeln!(
            text,
            "{position}\t{}\t{}\t{}",
            field.name(),
            field.data_type(),
            field.is_nullable()
        )
        .unwrap();
    }
    let metadata = builder.metadata().file_metadata().key_value_metadata();
    let mut pairs: Vec<(String, String)> = metadata
        .into_iter()
        .flatten()
        .filter(|pair| pair.key != "ARROW:schema")
        .map(|pair| (pair.key.clone(), pair.value.clone().unwrap_or_default()))
        .collect();
    pairs.sort_unstable();
    for (key, value) in pairs {
        writeln!(text, "#{key}\t{}", value.replace('\n', "\\n")).unwrap();
    }
    text
}

/// Calibrant selection and calibration over the synthetic run: the RT-bearing
/// fixture (no convergence stop: its off-curve rows widen the sampled library
/// RT range, so the run is exhaustive and the last batch's survivors count);
/// the same with 60 calibrants (bounded bands evict); an RT-absent library
/// with 60 calibrants (observed-RT bands); and an RT-absent `--calib-lib`
/// beside a decoy-free, on-curve RT-bearing main library, whose decoy
/// calibrants match nothing in the main library and whose mapped convergence
/// stops before the last batch. Each capture holds the selection counts, the
/// selected calibrants in order, and the frames the calibration dashboard
/// receives per batch; `calibration.json` holds the fit points in order.
#[test]
fn stage_split_parity_calibrant_selection() {
    let run = SyntheticRun::build();
    let rt_absent = run.library_with(LibraryOptions {
        rt: false,
        ..LibraryOptions::DEFAULT
    });
    let main_without_decoys = run.library_with(LibraryOptions {
        decoys: timsseek::DecoyPolicy::Never,
        off_curve: false,
        ..LibraryOptions::DEFAULT
    });
    let default = CalibrationConfig::default();
    let bounded = CalibrationConfig {
        n_calibrants: 60,
        ..CalibrationConfig::default()
    };
    type Case<'a> = (
        &'a str,
        &'a ReferenceLibrary,
        Option<&'a ReferenceLibrary>,
        &'a CalibrationConfig,
    );
    let cases: [Case<'_>; 4] = [
        ("rt_bearing", &run.library, None, &default),
        ("rt_bearing_bounded", &run.library, None, &bounded),
        ("rt_absent_bounded", &rt_absent, None, &bounded),
        (
            "calib_lib",
            &main_without_decoys,
            Some(&rt_absent),
            &default,
        ),
    ];
    let dir = tempfile::tempdir().unwrap();
    for (name, main, calib_lib, config) in cases {
        let json = dir.path().join(format!("{name}.json"));
        let selection = in_pool(|| calibrant_selection(&run, main, calib_lib, config, &json));
        check_golden(&format!("calibrant_selection_{name}.txt"), &selection, &[]);
        check_golden(&format!("calibration_{name}.json"), &read(&json), &[]);
    }
}

/// `grid_size = 0` cannot build a grid: the run falls back to the configured
/// tolerances and completes.
#[test]
fn stage_split_parity_grid_size_zero_completes() {
    let run = SyntheticRun::build();
    let dir = tempfile::tempdir().unwrap();
    let output = OutputConfig {
        uri: dir.path().to_str().unwrap().to_owned(),
    };
    let calibration = CalibrationConfig {
        grid_size: 0,
        ..CalibrationConfig::default()
    };
    let options = PipelineOptions {
        chunk_size: CHUNK_SIZE,
        output: &output,
        max_qvalue: 1.0,
        tolerance: &broad_tolerance(),
        calibration: &calibration,
        no_feature_stats: true,
        rescore_model: RescoreModel::default(),
        rescore_seed_salt: RescoreSeedSalt::default(),
        trace_selection: None,
        phase1_candidates: false,
    };
    in_pool(|| execute_pipeline(&run.library, None, &run.scorer, &options)).unwrap();
    check_golden(
        "calibration_grid_size_0.json",
        &read(&dir.path().join("calibration.json")),
        &[],
    );
}

/// Calibrant search and calibration as `execute_pipeline` runs them, writing
/// `calibration.json` to `json`. Returns the selection capture.
fn calibrant_selection(
    run: &SyntheticRun,
    main: &ReferenceLibrary,
    calib_lib: Option<&ReferenceLibrary>,
    config: &CalibrationConfig,
    json: &Path,
) -> String {
    let tolerance = broad_tolerance();
    let phase1_lib = calib_lib.unwrap_or(main);
    let link = calib_lib.map_or_else(RtLink::identity, |_| RtLink::to_main(main));
    let broad = run.broad_bounds();
    let inputs = CalibrantInputs {
        library: phase1_lib,
        link: &link,
        config,
        bounds: &broad,
        batch_size: CHUNK_SIZE,
    };
    calibration::frame_capture::take();
    let (calibrants, _) = calibration::search_calibrants(&run.scorer, &inputs, None);
    let frames = calibration::frame_capture::take();
    let timings = &calibrants.timings;

    let mut text = format!(
        "# n_passed_filter={} n_scored={} skips={:?}\n",
        timings.n_passed_filter, timings.n_scored, timings.skips
    );
    text.push_str("# calibrants: order library_id variant apex_rt_seconds rank library_rt\n");
    for (order, candidate) in calibrants.picks.iter().enumerate() {
        writeln!(
            text,
            "{order}\t{}\t{:?}\t{:?}\t{:?}",
            slot_name(phase1_lib, candidate.flat),
            candidate.apex_rt.0,
            candidate.rank.get(),
            candidate.library_rt.0
        )
        .unwrap();
    }
    text.push_str("# frames: batch position library_id variant library_rt observed_rt\n");
    for (batch, points) in frames {
        writeln!(text, "{batch}\tn={}", points.len()).unwrap();
        for (position, (flat, library_rt, observed_rt)) in points.into_iter().enumerate() {
            writeln!(
                text,
                "{batch}\t{position}\t{}\t{library_rt:?}\t{observed_rt:?}",
                slot_name(phase1_lib, flat)
            )
            .unwrap();
        }
    }

    let calibration = calibrate(&run.scorer, &inputs, &calibrants.picks, &tolerance)
        .with_rt_axis(main.geometry().rt_axis());
    let (rt_lo_ms, rt_hi_ms) = run.scorer.index.ms1_cycle_mapping().range_milis();
    calibration
        .save_json(
            [rt_lo_ms as f64 / 1000.0, rt_hi_ms as f64 / 1000.0],
            phase1_lib.len(),
            json,
        )
        .unwrap();
    text
}
