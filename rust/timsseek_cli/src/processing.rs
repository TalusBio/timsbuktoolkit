use super::config::OutputConfig;
use crate::artifacts::{
    FEATURE_IMPORTANCE_TSV,
    FEATURE_STATS_TSV,
    RESULTS_PARQUET,
};
use crate::mem_log::{
    self,
    Candidates,
};
use crate::run_summary::RunInput;
use indicatif::ProgressIterator;
use timsquery::models::aggregators::spectrum_agg::ObservedSpectrum;
use timsquery::{
    IndexedTimstofPeaks,
    Tolerance,
};
use timsseek::calibration::CalibrationConfig;
use timsseek::data_sources::reference_library::ReferenceLibrary;
use timsseek::errors::TimsSeekError;
use timsseek::ml::qvalues::{
    ThresholdCounts,
    report_qvalues_at_thresholds,
};
use timsseek::ml::{
    RescoreFeatureStats,
    RescoreModel,
    RescoreSeedSalt,
    rescore_with,
};
use timsseek::rt_calibration::ScoringCalibration;
use timsseek::scoring::parquet_writer::ResultParquetWriter;
use timsseek::scoring::pipeline::{
    Scorer,
    ShadowRun,
};
use timsseek::scoring::timings::{
    TimedStep,
    make_progress_bar,
};
use timsseek::scoring::{
    PipelineReport,
    ResultMode,
    RunPlan,
    ScoreTimings,
    ScoredCandidate,
    SkipCounts,
    TargetDecoyCounts,
};
use timsseek::{
    IonAnnot,
    ScorerQueriable,
};
use tracing::{
    debug,
    debug_span,
    info,
    warn,
};

mod calibration;
pub(crate) mod precursor_trace;

use precursor_trace::{
    PrecursorTrace,
    TraceSelection,
};

use calibration::calibrate_sample;

fn write_tsv(
    path: &std::path::Path,
    header: &str,
    mut write_rows: impl FnMut(&mut String),
    label: &str,
) -> std::io::Result<()> {
    use std::fmt::Write as _;
    let mut buf = String::new();
    writeln!(buf, "{header}").unwrap();
    write_rows(&mut buf);
    std::fs::write(path, buf)?;
    eprintln!("wrote {label}: {}", path.display());
    tracing::info!(path = %path.display(), "wrote {} tsv", label);
    Ok(())
}

fn write_feature_stats_sidecar(
    stats: &RescoreFeatureStats,
    parquet_path: &std::path::Path,
) -> std::io::Result<()> {
    use std::fmt::Write as _;

    write_tsv(
        &parquet_path.with_file_name(FEATURE_STATS_TSV),
        "name\tmean\tmissing\tfold",
        |buf| {
            for fold in stats.iter() {
                for fs in fold.feature_stats.iter() {
                    writeln!(
                        buf,
                        "{}\t{}\t{}\t{}",
                        fs.name, fs.mean, fs.nan_ratio, fold.fold
                    )
                    .unwrap();
                }
            }
        },
        "feature stats",
    )?;

    write_tsv(
        &parquet_path.with_file_name(FEATURE_IMPORTANCE_TSV),
        "name\tgain\tfold",
        |buf| {
            for fold in stats.iter() {
                for (name, gain) in fold.feature_importance.iter() {
                    writeln!(buf, "{}\t{}\t{}", name, gain, fold.fold).unwrap();
                }
            }
        },
        "feature importance",
    )?;

    Ok(())
}

/// A library without decoys: full-RT scoring and a schema without FDR fields;
/// no calibration, competition, rescoring or q-values.
///
/// Rows stream to the writer batch by batch, so memory stays bounded by one
/// batch and one row group, unless shadows need the run's rows together: then
/// they are retained, shadow-scored and written.
fn score_raw<I: ScorerQueriable>(
    plan: &RunPlan<'_>,
    pipeline: &Scorer<I>,
    calibration: &ScoringCalibration,
    options: &PipelineOptions<'_>,
    mut trace: Option<PrecursorTrace<'_>>,
) -> Result<PipelineReport, TimsSeekError> {
    info!(
        "No decoys: raw spectrum scoring over full acquisition RT; calibration, competition, rescoring and q-value filtering disabled"
    );
    let library = plan.library();
    let path = std::path::Path::new(&options.output.uri).join(RESULTS_PARQUET);
    let io_error = |source| TimsSeekError::Io {
        source,
        path: Some(path.clone()),
    };
    let mut writer = ResultParquetWriter::new(&path, 20_000, plan).map_err(io_error)?;
    let shadow = pipeline.prepare_shadows(calibration.bounds())?;
    let run = ScoreRun {
        library,
        pipeline,
        calibration,
        chunk_size: options.chunk_size,
        trace: trace.as_ref(),
        shadow: shadow.as_ref(),
    };
    let scores = if let Some(shadow) = &shadow {
        let mut rows = Vec::new();
        let scores = run.score(|batch| {
            rows.reserve(batch.len());
            rows.extend(batch);
            Ok(())
        })?;
        let step = TimedStep::begin("Phase 3.5: Shadow scores");
        shadow.score(&mut rows, library)?;
        step.finish();
        write_rows(&mut writer, rows).map_err(io_error)?;
        scores
    } else {
        run.score(|batch| write_rows(&mut writer, batch).map_err(io_error))?
    };
    writer.close().map_err(io_error)?;
    if let Some(trace) = &mut trace {
        trace.write(library, &path, plan.mode())?;
    }
    let mut report = PipelineReport {
        raw_scores: true,
        total_scored: scores.scored.total(),
        scored: scores.scored,
        // Raw scoring writes every scored row.
        written: scores.scored,
        phase3_skips: scores.skips,
        ..Default::default()
    };
    set_phase3_timers(&mut report, &scores.timings);
    println!(
        "{} raw scored candidates; no FDR estimates",
        report.total_scored
    );
    Ok(report)
}

/// The Phase-3 thread timers, one key per counter, on both paths.
fn set_phase3_timers(report: &mut PipelineReport, timings: &ScoreTimings) {
    report.phase3_extraction_thread_ms = timings.extraction.as_millis() as u64;
    report.phase3_scoring_thread_ms = timings.scoring.as_millis() as u64;
    report.phase3_spectral_query_thread_ms = timings.spectral_query.as_millis() as u64;
    report.phase3_assembly_thread_ms = timings.assembly.as_millis() as u64;
}

/// One Phase-3 pass over the whole library: where it looks, with what, and
/// what it records on the way.
struct ScoreRun<'a, 'index, I: ScorerQueriable> {
    library: &'a ReferenceLibrary,
    pipeline: &'a Scorer<I>,
    calibration: &'a ScoringCalibration,
    chunk_size: usize,
    trace: Option<&'a PrecursorTrace<'a>>,
    shadow: Option<&'a ShadowRun<'index>>,
}

/// What a scoring pass adds up to, whichever way its rows were kept.
struct RunScores {
    timings: ScoreTimings,
    skips: SkipCounts,
    scored: TargetDecoyCounts,
}

impl<I: ScorerQueriable> ScoreRun<'_, '_, I> {
    /// The one batch loop. Each batch's rows go to `keep`, which owns the
    /// retention policy: stream them out, or retain them for the run-wide
    /// passes. The loop itself holds at most one batch.
    fn score(
        &self,
        mut keep: impl FnMut(Vec<ScoredCandidate>) -> Result<(), TimsSeekError>,
    ) -> Result<RunScores, TimsSeekError> {
        let n_chunks = self.library.len().div_ceil(self.chunk_size);
        let progress = make_progress_bar(n_chunks as u64, "Phase 3");
        let mut batch_scorer = self.pipeline.batch_scorer(
            self.library,
            self.calibration,
            self.trace.map(|trace| &trace.phase3),
            self.shadow,
        );
        let mut scores = RunScores {
            timings: ScoreTimings::default(),
            skips: SkipCounts::default(),
            scored: TargetDecoyCounts::default(),
        };
        for batch in self.library.chunks(self.chunk_size).progress_with(progress) {
            let (rows, timings, skips) = batch_scorer.score(&batch);
            assert!(
                rows.len() <= batch.len(),
                "rows={} batch={}",
                rows.len(),
                batch.len()
            );
            scores.timings += timings;
            scores.skips += skips;
            for row in &rows {
                scores.scored.add(row.scoring.identity.is_target);
            }
            keep(rows)?;
        }
        Ok(scores)
    }
}

pub struct PipelineOptions<'a> {
    pub chunk_size: usize,
    pub output: &'a OutputConfig,
    pub max_qvalue: f32,
    /// The configured `[analysis] tolerance`: calibrant search, the raw path and
    /// the calibration fallback search with it.
    pub tolerance: &'a Tolerance,
    pub calibration: &'a CalibrationConfig,
    pub no_feature_stats: bool,
    pub rescore_model: RescoreModel,
    pub rescore_seed_salt: RescoreSeedSalt,
    pub trace_selection: Option<&'a TraceSelection>,
    /// `[diagnostics] phase1_candidates`: write every Phase-1 candidate.
    pub phase1_candidates: bool,
}

pub fn execute_pipeline<I>(
    speclib: &ReferenceLibrary,
    calib_lib: Option<&ReferenceLibrary>,
    pipeline: &Scorer<I>,
    options: &PipelineOptions<'_>,
) -> std::result::Result<PipelineReport, TimsSeekError>
where
    I: ScorerQueriable
        + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>
        + alloc_track::HeapSize,
{
    let mut trace = options.trace_selection.map(PrecursorTrace::new);
    let broad = ScoringCalibration::broad(options.tolerance, pipeline.index.ms1_cycle_mapping());
    let plan = RunPlan::new(speclib);
    if plan.mode() == ResultMode::Raw {
        return score_raw(&plan, pipeline, &broad, options, trace);
    }
    let PipelineOptions {
        chunk_size,
        output: out_path,
        max_qvalue,
        no_feature_stats,
        rescore_model,
        rescore_seed_salt,
        ..
    } = *options;
    let mut report = PipelineReport::default();
    let calibration = calibrate_sample(
        speclib,
        calib_lib,
        pipeline,
        broad.bounds(),
        options,
        &mut report,
    )?;
    let shadow = pipeline.prepare_shadows(calibration.bounds())?;

    info!("Phase 3: Scoring with calibrated extraction...");
    timscentroid::indexing::reset_for_each_peak_funnel();
    let step = TimedStep::begin("Phase 3: Score");
    let (mut results, phase3) = phase3_score(
        speclib,
        pipeline,
        &calibration,
        chunk_size,
        trace.as_ref(),
        shadow.as_ref(),
    )?;
    step.finish_with(format_args!("{} peptides", results.len()));
    alloc_track::snap!("Phase 3: Score");
    mem_log::log_phase(
        "score",
        speclib,
        &pipeline.index,
        Candidates::Scored(&results),
    );
    timscentroid::indexing::dump_for_each_peak_funnel("Phase 3");
    timscentroid::indexing::reset_for_each_peak_funnel();
    if let Some(shadow) = shadow {
        let step = TimedStep::begin("Phase 3.5: Shadow scores");
        shadow.score(&mut results, speclib)?;
        step.finish();
        timscentroid::indexing::reset_for_each_peak_funnel();
    }

    mem_log::log_phase(
        "compete_start",
        speclib,
        &pipeline.index,
        Candidates::Scored(&results),
    );
    let step = TimedStep::begin("Phase 4: Compete");
    let competed = timsseek::scoring::competition::compete(results, speclib, trace.as_mut());
    let competed_count = competed.len();
    report.total_after_competition = competed_count;
    report.competed =
        TargetDecoyCounts::of(competed.iter().map(|row| row.scoring.identity.is_target));
    report.phase4_competition_ms = step
        .finish_with(format_args!("{competed_count} candidates"))
        .as_millis() as u64;
    alloc_track::snap!("Phase 4: Compete");
    mem_log::log_phase(
        "compete",
        speclib,
        &pipeline.index,
        Candidates::Competed(&competed),
    );

    let step = TimedStep::begin("Phase 5: Rescore");
    info!(
        "Phase 5 rescore model: {rescore_model:?}, seed salt: {}",
        rescore_seed_salt.0
    );
    let (data, feature_stats) = rescore_with(rescore_model, rescore_seed_salt, competed, &plan)?;
    report.phase5_rescore_ms = step.finish().as_millis() as u64;
    alloc_track::snap!("Phase 5: Rescore");
    mem_log::log_phase("rescore", speclib, &pipeline.index, Candidates::None);

    let _qval_report = record_qvalues(&mut report, &data);

    // The dashboard needs the full population before the writer consumes it.
    #[cfg(feature = "dashboard")]
    let dashboard = crate::dashboard::build(&plan, &data, &feature_stats, &_qval_report);

    let step = TimedStep::begin("Phase 6: Write output");
    let out_path_pq = std::path::Path::new(&out_path.uri).join(RESULTS_PARQUET);
    let io_error = |source| TimsSeekError::Io {
        source,
        path: Some(out_path_pq.clone()),
    };
    let mut writer = ResultParquetWriter::new(&out_path_pq, 20_000, &plan).map_err(io_error)?;
    report.written =
        write_passing_rows(&mut writer, data, max_qvalue, trace.as_mut()).map_err(io_error)?;
    writer.close().map_err(io_error)?;
    if let Some(trace) = &mut trace {
        trace.write(speclib, &out_path_pq, plan.mode())?;
    }
    report.phase6_output_ms = step.finish().as_millis() as u64;
    alloc_track::snap!("Phase 6: Write output");
    mem_log::log_phase("write", speclib, &pipeline.index, Candidates::None);
    info!("Wrote final results to {:?}", out_path_pq);

    if !no_feature_stats && let Err(e) = write_feature_stats_sidecar(&feature_stats, &out_path_pq) {
        tracing::warn!("Failed to write feature_stats sidecar: {}", e);
    }

    // Display after the results are on disk and output timing has stopped.
    #[cfg(feature = "dashboard")]
    if let Some(dash) = dashboard
        && let Err(e) = rescore_dash::run(dash)
    {
        tracing::warn!("rescore dashboard exited with an error: {e}");
    }

    println!();
    println!("{} targets at 1% FDR", report.targets_at_1pct_qval);

    report.total_scored = phase3.scored.total();
    report.scored = phase3.scored;
    report.phase3_skips = phase3.skips;
    set_phase3_timers(&mut report, &phase3.timings);
    Ok(report)
}

fn record_qvalues(report: &mut PipelineReport, rows: &[ScoredCandidate]) -> Vec<ThresholdCounts> {
    let thresholds = report_qvalues_at_thresholds(rows, &[0.01, 0.05, 0.1, 0.5, 1.0]);
    let [one_pct, five_pct, ten_pct, _, _] = thresholds.as_slice() else {
        unreachable!("expected one count per q-value threshold");
    };
    report.targets_at_1pct_qval = one_pct.targets;
    report.targets_at_5pct_qval = five_pct.targets;
    report.targets_at_10pct_qval = ten_pct.targets;
    for &ThresholdCounts { q, targets, decoys } in &thresholds {
        let total = targets + decoys;
        info!("q-value threshold {q:.2}: {targets} targets, {decoys} decoys ({total} total)");
    }
    thresholds
}

fn write_rows(
    writer: &mut ResultParquetWriter<'_>,
    rows: Vec<ScoredCandidate>,
) -> std::io::Result<()> {
    for row in rows {
        writer.add(row)?;
    }
    Ok(())
}

fn write_passing_rows(
    writer: &mut ResultParquetWriter<'_>,
    rows: Vec<ScoredCandidate>,
    max_qvalue: f32,
    mut trace: Option<&mut PrecursorTrace<'_>>,
) -> std::io::Result<TargetDecoyCounts> {
    let mut written = TargetDecoyCounts::default();
    for row in rows {
        let qvalue = row.rescored().qvalue;
        let passes = qvalue <= max_qvalue;
        if let Some(trace) = &mut trace {
            trace.final_q(&row.scoring, qvalue, passes);
        }
        if passes {
            written.add(row.scoring.identity.is_target);
            writer.add(row)?;
        }
    }
    Ok(written)
}

#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
/// Phase 3 on the supervised path: every row is retained for the run-wide
/// passes, in a buffer sized up front to the admitted rows.
fn phase3_score<I: ScorerQueriable>(
    speclib: &ReferenceLibrary,
    pipeline: &Scorer<I>,
    calibration: &ScoringCalibration,
    chunk_size: usize,
    trace: Option<&PrecursorTrace<'_>>,
    shadow: Option<&ShadowRun<'_>>,
) -> Result<(Vec<ScoredCandidate>, RunScores), TimsSeekError> {
    let total_peptides = speclib.len();
    // Each library entry yields at most one result, and an entry outside the
    // fragmented range yields none: Phase 3 skips it through the same gate
    // counted here. So the bound is known before scoring. Growing by doubling
    // instead would leave up to 2x the rows in capacity, live through Phase 4.
    let results_bound = debug_span!("phase3::count_in_fragmented_range")
        .in_scope(|| pipeline.count_in_fragmented_range(speclib));
    debug!(
        results_bound,
        total_peptides, "Phase 3 results bound: library entries in the fragmented range"
    );
    let mut results = Vec::with_capacity(results_bound);
    let run = ScoreRun {
        library: speclib,
        pipeline,
        calibration,
        chunk_size,
        trace,
        shadow,
    };
    let scores = run.score(|batch| {
        // The bound comes from the same gate Phase 3 skips on, so it cannot
        // undercount; if it does, the two have diverged and that is a bug.
        assert!(
            results.capacity() - results.len() >= batch.len(),
            "Phase 3 results bound too small: bound={results_bound} len={} batch={}",
            results.len(),
            batch.len()
        );
        results.extend(batch);
        Ok(())
    })?;
    assert_eq!(results.len(), scores.scored.total());
    // Return the skipped rows' slack. glibc shrinks a large block in place (mremap).
    results.shrink_to_fit();

    let skipped = total_peptides - results.len();
    if skipped > total_peptides / 20 {
        warn!(
            "{}/{} peptides ({:.1}%) produced no Phase 3 result: {}. \
             Check library/acquisition m/z coverage for range skips; check RT calibration only \
             for retention-time skips.",
            skipped,
            total_peptides,
            (skipped as f64 / total_peptides as f64) * 100.0,
            scores.skips.percentage_summary(total_peptides),
        );
    }

    Ok((results, scores))
}

/// Search one run and write its `summary.json` next to the results.
pub fn run_pipeline(
    speclib: &ReferenceLibrary,
    calib_lib: Option<&ReferenceLibrary>,
    pipeline: &Scorer<IndexedTimstofPeaks>,
    load_index_ms: u64,
    options: &PipelineOptions<'_>,
    input: &RunInput<'_>,
) -> std::result::Result<PipelineReport, TimsSeekError> {
    let mut report = execute_pipeline(speclib, calib_lib, pipeline, options)?;
    report.load_index_ms = load_index_ms;
    report.dropped_cycles = pipeline.index.dropped_cycles().to_vec();
    input.write(
        &pipeline.index,
        &report,
        std::path::Path::new(&options.output.uri),
    )?;
    Ok(report)
}
