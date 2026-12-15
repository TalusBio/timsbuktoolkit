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
    BatchScorer,
    Scorer,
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
    let mode = plan.mode();
    let mut report = PipelineReport {
        raw_scores: mode == ResultMode::Raw,
        ..Default::default()
    };
    let calibration = match mode {
        ResultMode::Raw => {
            info!(
                "No decoys: raw spectrum scoring over full acquisition RT; calibration, competition, rescoring and q-value filtering disabled"
            );
            broad
        }
        ResultMode::Rescored => calibrate_sample(
            speclib,
            calib_lib,
            pipeline,
            broad.bounds(),
            options,
            &mut report,
        )?,
    };
    let path = std::path::Path::new(&options.output.uri).join(RESULTS_PARQUET);
    let io_error = |source| TimsSeekError::Io {
        source,
        path: Some(path.clone()),
    };
    let open_writer = || ResultParquetWriter::new(&path, 20_000, &plan).map_err(io_error);
    let mut raw_writer = match mode {
        ResultMode::Raw => Some(open_writer()?),
        ResultMode::Rescored => None,
    };
    let shadow = pipeline.prepare_shadows(calibration.bounds())?;

    let step = (mode == ResultMode::Rescored).then(|| {
        info!("Phase 3: Scoring with calibrated extraction...");
        timscentroid::indexing::reset_for_each_peak_funnel();
        TimedStep::begin("Phase 3: Score")
    });
    // Raw rows stream out unless shadows need the whole run; rescored rows
    // are retained in a buffer sized to the admitted entries.
    let rows = match (raw_writer.as_mut(), shadow.is_some()) {
        (Some(writer), false) => RowSink::Stream(writer),
        (Some(_), true) => RowSink::Grow,
        (None, _) => RowSink::Bounded(
            debug_span!("phase3::count_in_fragmented_range")
                .in_scope(|| pipeline.count_in_fragmented_range(speclib)),
        ),
    };
    let batches = pipeline.batch_scorer(
        speclib,
        &calibration,
        trace.as_ref().map(|trace| &trace.phase3),
        shadow.as_ref(),
    );
    let mut results =
        score_library(batches, speclib, options.chunk_size, rows, &mut report).map_err(io_error)?;
    if let Some(step) = step {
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
    }
    if let Some(shadow) = shadow {
        let step = TimedStep::begin("Phase 3.5: Shadow scores");
        shadow.score(&mut results, speclib)?;
        step.finish();
        if mode == ResultMode::Rescored {
            timscentroid::indexing::reset_for_each_peak_funnel();
        }
    }

    #[cfg(feature = "dashboard")]
    let dashboard;
    let (writer, rescored_output) = match raw_writer {
        Some(mut writer) => {
            #[cfg(feature = "dashboard")]
            {
                dashboard = None;
            }
            write_rows(&mut writer, results).map_err(io_error)?;
            report.written = report.scored;
            (writer, None)
        }
        None => {
            let (data, feature_stats) = compete_and_rescore(
                results,
                &plan,
                pipeline,
                options,
                trace.as_mut(),
                &mut report,
            )?;
            let _thresholds = record_qvalues(&mut report, &data);

            // The dashboard needs the full population before the writer consumes it.
            #[cfg(feature = "dashboard")]
            {
                dashboard = crate::dashboard::build(&plan, &data, &feature_stats, &_thresholds);
            }

            let step = TimedStep::begin("Phase 6: Write output");
            let mut writer = open_writer()?;
            report.written =
                write_passing_rows(&mut writer, data, options.max_qvalue, trace.as_mut())
                    .map_err(io_error)?;
            (writer, Some((step, feature_stats)))
        }
    };
    writer.close().map_err(io_error)?;
    if let Some(trace) = &mut trace {
        trace.write(speclib, &path, mode)?;
    }
    if let Some((step, feature_stats)) = rescored_output {
        report.phase6_output_ms = step.finish().as_millis() as u64;
        alloc_track::snap!("Phase 6: Write output");
        mem_log::log_phase("write", speclib, &pipeline.index, Candidates::None);
        info!("Wrote final results to {:?}", path);

        if !options.no_feature_stats
            && let Err(e) = write_feature_stats_sidecar(&feature_stats, &path)
        {
            warn!("Failed to write feature_stats sidecar: {e}");
        }

        #[cfg(feature = "dashboard")]
        if let Some(dash) = dashboard
            && let Err(e) = rescore_dash::run(dash)
        {
            warn!("rescore dashboard exited with an error: {e}");
        }

        println!();
        println!("{} targets at 1% FDR", report.targets_at_1pct_qval);
    } else {
        println!(
            "{} raw scored candidates; no FDR estimates",
            report.total_scored
        );
    }
    Ok(report)
}

fn compete_and_rescore<I: ScorerQueriable + alloc_track::HeapSize>(
    results: Vec<ScoredCandidate>,
    plan: &RunPlan<'_>,
    pipeline: &Scorer<I>,
    options: &PipelineOptions<'_>,
    trace: Option<&mut PrecursorTrace<'_>>,
    report: &mut PipelineReport,
) -> Result<(Vec<ScoredCandidate>, RescoreFeatureStats), TimsSeekError> {
    let speclib = plan.library();
    let rescore_model = options.rescore_model;
    let rescore_seed_salt = options.rescore_seed_salt;
    mem_log::log_phase(
        "compete_start",
        speclib,
        &pipeline.index,
        Candidates::Scored(&results),
    );
    let step = TimedStep::begin("Phase 4: Compete");
    let competed = timsseek::scoring::competition::compete(results, speclib, trace);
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
    let (data, feature_stats) = rescore_with(rescore_model, rescore_seed_salt, competed, plan)?;
    report.phase5_rescore_ms = step.finish().as_millis() as u64;
    alloc_track::snap!("Phase 5: Rescore");
    mem_log::log_phase("rescore", speclib, &pipeline.index, Candidates::None);

    Ok((data, feature_stats))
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

/// Where [`score_library`] puts each batch's rows.
enum RowSink<'w, 'p> {
    /// Write them out as they come; nothing is retained.
    Stream(&'w mut ResultParquetWriter<'p>),
    /// Retain them, growing per batch (raw rows a run-wide pass still needs).
    Grow,
    /// Retain them in a buffer reserved once for this many rows: each
    /// admitted entry yields at most one, so it never grows while the
    /// workers are live.
    Bounded(usize),
}

#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(name = "phase3_score", skip_all, level = "trace")
)]
fn score_library<I: ScorerQueriable>(
    mut batches: BatchScorer<'_, '_, I>,
    library: &ReferenceLibrary,
    chunk_size: usize,
    mut rows_to: RowSink<'_, '_>,
    report: &mut PipelineReport,
) -> std::io::Result<Vec<ScoredCandidate>> {
    let total_peptides = library.len();
    let mut results = match rows_to {
        RowSink::Bounded(bound) => {
            debug!(
                results_bound = bound,
                total_peptides, "Phase 3 results bound: library entries in the fragmented range"
            );
            Vec::with_capacity(bound)
        }
        RowSink::Stream(_) | RowSink::Grow => Vec::new(),
    };
    let mut timings = ScoreTimings::default();
    let progress = make_progress_bar(total_peptides.div_ceil(chunk_size) as u64, "Phase 3");
    for batch in library.chunks(chunk_size).progress_with(progress) {
        let (rows, batch_timings, skips) = batches.score(&batch);
        assert!(
            rows.len() <= batch.len(),
            "rows={} batch={}",
            rows.len(),
            batch.len()
        );
        timings += batch_timings;
        report.phase3_skips += skips;
        for row in &rows {
            report.scored.add(row.scoring.identity.is_target);
        }

        match &mut rows_to {
            RowSink::Stream(writer) => write_rows(writer, rows)?,
            RowSink::Grow => {
                results.reserve(rows.len());
                results.extend(rows);
            }
            RowSink::Bounded(bound) => {
                // The bound comes from the gate scoring skips on, so it cannot
                // undercount; if it does, the two have diverged.
                assert!(
                    results.capacity() - results.len() >= rows.len(),
                    "Phase 3 results bound too small: bound={bound} len={} batch={}",
                    results.len(),
                    rows.len()
                );
                results.extend(rows);
            }
        }
    }
    drop(batches);

    report.total_scored = report.scored.total();
    report.phase3_extraction_thread_ms = timings.extraction.as_millis() as u64;
    report.phase3_scoring_thread_ms = timings.scoring.as_millis() as u64;
    report.phase3_spectral_query_thread_ms = timings.spectral_query.as_millis() as u64;
    report.phase3_assembly_thread_ms = timings.assembly.as_millis() as u64;
    match rows_to {
        RowSink::Stream(_) => assert!(results.is_empty()),
        RowSink::Grow => assert_eq!(results.len(), report.total_scored),
        RowSink::Bounded(_) => {
            assert_eq!(results.len(), report.total_scored);
            // Release the skipped rows' slack before the run-wide passes.
            results.shrink_to_fit();
            let skipped = total_peptides - results.len();
            if skipped > total_peptides / 20 {
                warn!(
                    "{}/{} peptides ({:.1}%) produced no Phase 3 result: {}. \
                     Check library/acquisition m/z coverage for range skips; check RT calibration \
                     only for retention-time skips.",
                    skipped,
                    total_peptides,
                    (skipped as f64 / total_peptides as f64) * 100.0,
                    report.phase3_skips.percentage_summary(total_peptides),
                );
            }
        }
    }
    Ok(results)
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

#[cfg(test)]
mod tests;
