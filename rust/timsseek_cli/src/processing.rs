use crate::artifacts::{
    EMPIRICAL_LIBRARY,
    FEATURE_IMPORTANCE_TSV,
    FEATURE_STATS_TSV,
    RESULTS_PARQUET,
};
use crate::config::AnalysisConfig;
use crate::empirical_library::Search;
use crate::mem_log::{
    self,
    Candidates,
};
use crate::run_summary::RunInput;
use crate::search::SearchSetup;
use indicatif::ProgressIterator;
use std::path::Path;
use timsquery::models::aggregators::spectrum_agg::ObservedSpectrum;
use timsseek::calibration::{
    ScoringCalibration,
    unobserved_mz,
};
use timsseek::errors::TimsSeekError;
use timsseek::ml::qvalues::{
    ThresholdCounts,
    report_qvalues_at_thresholds,
};
use timsseek::ml::{
    RescoreFeatureStats,
    rescore_with,
};
use timsseek::scoring::empirical::{
    EmpiricalSpectra,
    EmpiricalSpectrum,
};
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
use timsseek::traits::BatchIndex;
use timsseek::{
    IonAnnot,
    ReferenceLibrary,
};
use tracing::{
    debug,
    debug_span,
    info,
    warn,
};

mod calibration;
pub(crate) mod precursor_trace;

use precursor_trace::PrecursorTrace;

impl SearchSetup<'_> {
    /// Score one sample and write its search artifacts.
    pub(super) fn search_sample<I>(
        &self,
        scorer: Scorer<I>,
        input: &RunInput<'_>,
        output_dir: &Path,
    ) -> Result<PipelineReport, TimsSeekError>
    where
        I: BatchIndex
            + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>
            + alloc_track::HeapSize,
    {
        let library = self.library;
        let analysis = &self.config.analysis;
        let mut trace = self.trace_selection.map(PrecursorTrace::new);
        let mode = ResultMode::for_library(library);
        let mut report = PipelineReport {
            raw_scores: mode == ResultMode::Raw,
            ..Default::default()
        };
        let run_mobility = scorer.index.mobility_axis();
        let cycles = scorer.index.ms1_cycle_mapping();
        let calibration = match mode {
            ResultMode::Raw => {
                let fallback_ppm = self.config.calibration.fallback_mz_ppm;
                let tolerance = unobserved_mz(&analysis.tolerance, fallback_ppm);
                info!(
                    "No decoys: raw spectrum scoring over full acquisition RT, MS1 m/z {:?} and MS2 m/z {:?} (at most calibration.fallback_mz_ppm); calibration, competition, rescoring and q-value filtering disabled",
                    tolerance.ms1, tolerance.ms2,
                );
                ScoringCalibration::broad(&tolerance, run_mobility, cycles)
            }
            ResultMode::Rescored => {
                let broad = ScoringCalibration::broad(&analysis.tolerance, run_mobility, cycles);
                self.calibrate_sample(&scorer, broad.bounds(), output_dir, &mut report)?
            }
        };
        let path = output_dir.join(RESULTS_PARQUET);
        let io_error = |source| TimsSeekError::Io {
            source,
            path: Some(path.clone()),
        };
        let (plan, mut batches) = scorer.batch_scorer_with_plan(
            library,
            &calibration,
            trace.as_ref().map(|trace| &trace.phase3),
        )?;
        let open_writer = || ResultParquetWriter::new(&path, 20_000, &plan).map_err(io_error);

        let step = (mode == ResultMode::Rescored).then(|| {
            info!("Phase 3: Scoring with calibrated extraction...");
            timscentroid::indexing::reset_for_each_peak_funnel();
            TimedStep::begin("Phase 3: Score")
        });
        let mut results = score_library(&mut batches, analysis.chunk_size, &mut report);
        if let Some(step) = step {
            step.finish_with(format_args!("{} peptides", results.len()));
            alloc_track::snap!("Phase 3: Score");
            mem_log::log_phase(
                "score",
                library,
                Some(&scorer.index),
                Candidates::Scored(&results),
            );
            timscentroid::indexing::dump_for_each_peak_funnel("Phase 3");
            timscentroid::indexing::reset_for_each_peak_funnel();
        }
        let step = TimedStep::begin("Phase 3.5: Scan fit");
        batches.fit_scans(&mut results)?;
        step.finish();
        if mode == ResultMode::Rescored {
            timscentroid::indexing::reset_for_each_peak_funnel();
        }

        #[cfg(feature = "dashboard")]
        let dashboard;
        let (writer, rescored_output) = match mode {
            ResultMode::Raw => {
                drop(scorer);
                let mut writer = open_writer()?;
                #[cfg(feature = "dashboard")]
                {
                    dashboard = None;
                }
                write_rows(&mut writer, results).map_err(io_error)?;
                report.written = report.scored;
                (writer, None)
            }
            ResultMode::Rescored => {
                let mut competed = compete(results, &plan, trace.as_mut(), &mut report);
                let step = TimedStep::begin("Phase 4.5: b/y ion scores");
                scorer.score_by_ions(&mut competed, library, &calibration);
                step.finish();
                alloc_track::snap!("Phase 4.5: b/y ion scores");
                // Free the peaks before rescoring allocates its working buffers,
                // unless the confident peptides are still to be measured.
                let scorer = (!self.no_empirical_library).then_some(scorer);
                let (data, feature_stats) = rescore(competed, &plan, analysis, &mut report)?;
                let _thresholds = record_qvalues(&mut report, &data);
                let empirical = scorer.and_then(|scorer| {
                    measure_empirical_library(&scorer, &data, library, &calibration)
                });

                // The dashboard needs the full population before the writer consumes it.
                #[cfg(feature = "dashboard")]
                {
                    dashboard = crate::dashboard::build(&plan, &data, &feature_stats, &_thresholds);
                }

                let step = TimedStep::begin("Phase 6: Write output");
                let mut writer = open_writer()?;
                report.written =
                    write_passing_rows(&mut writer, data, self.max_qvalue, trace.as_mut())
                        .map_err(io_error)?;
                let output = RescoredOutput {
                    step,
                    feature_stats,
                    empirical,
                };
                (writer, Some(output))
            }
        };
        writer.close().map_err(io_error)?;
        if let Some(trace) = &mut trace {
            trace.write(library, &path, mode)?;
        }
        if let Some(RescoredOutput {
            step,
            feature_stats,
            empirical,
        }) = rescored_output
        {
            report.phase6_output_ms = step.finish().as_millis() as u64;
            alloc_track::snap!("Phase 6: Write output");
            mem_log::log_phase("write", library, None, Candidates::None);
            info!("Wrote final results to {:?}", path);
            if let Some(spectra) = empirical {
                let path = output_dir.join(EMPIRICAL_LIBRARY);
                // The search results stand without it.
                let search = Search {
                    input,
                    config: self.config,
                    library,
                };
                match crate::empirical_library::write(&path, &search, &spectra) {
                    Ok(()) => report.empirical_library_entries = Some(spectra.len()),
                    Err(e) => {
                        warn!("Failed to write the empirical library: {e}");
                        // Half a library must not be uploaded or searched.
                        if path.exists() {
                            std::fs::remove_file(&path).map_err(|source| TimsSeekError::Io {
                                source,
                                path: Some(path),
                            })?;
                        }
                    }
                }
            }

            if !self.no_feature_stats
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
}

/// What is written once the rescored rows are.
struct RescoredOutput {
    step: TimedStep,
    feature_stats: RescoreFeatureStats,
    empirical: Option<Vec<EmpiricalSpectrum>>,
}

/// The confident rows of `data`, as this run measured them.
fn measure_empirical_library<I: BatchIndex>(
    scorer: &Scorer<I>,
    data: &[ScoredCandidate],
    library: &ReferenceLibrary,
    calibration: &ScoringCalibration,
) -> Option<Vec<EmpiricalSpectrum>> {
    let step = TimedStep::begin("Phase 5.5: Empirical library");
    let Some(EmpiricalSpectra {
        spectra,
        unusable_masses,
        too_few_ions,
    }) = scorer.empirical_spectra(data, library, calibration)
    else {
        step.finish_with(format_args!("none: the run has no RT curve"));
        warn!("No empirical library: without an RT curve its peptides have no library RT");
        return None;
    };
    step.finish_with(format_args!("{} peptides", spectra.len()));
    if unusable_masses > 0 {
        info!(
            "Not in the empirical library: {unusable_masses} peptides whose masses are unknown or disagree with the library's precursor m/z"
        );
    }
    if too_few_ions > 0 {
        warn!(
            "Not in the empirical library: {too_few_ions} confident peptides with too few measured ions"
        );
    }
    Some(spectra)
}

fn compete(
    results: Vec<ScoredCandidate>,
    plan: &RunPlan<'_>,
    trace: Option<&mut PrecursorTrace<'_>>,
    report: &mut PipelineReport,
) -> Vec<ScoredCandidate> {
    let library = plan.library();
    mem_log::log_phase("compete_start", library, None, Candidates::Scored(&results));
    let step = TimedStep::begin("Phase 4: Compete");
    let competed = timsseek::scoring::competition::compete(results, library, trace);
    let competed_count = competed.len();
    report.total_after_competition = competed_count;
    report.competed =
        TargetDecoyCounts::of(competed.iter().map(|row| row.scoring.identity.is_target));
    report.phase4_competition_ms = step
        .finish_with(format_args!("{competed_count} candidates"))
        .as_millis() as u64;
    alloc_track::snap!("Phase 4: Compete");
    mem_log::log_phase("compete", library, None, Candidates::Competed(&competed));
    competed
}

fn rescore(
    competed: Vec<ScoredCandidate>,
    plan: &RunPlan<'_>,
    analysis: &AnalysisConfig,
    report: &mut PipelineReport,
) -> Result<(Vec<ScoredCandidate>, RescoreFeatureStats), TimsSeekError> {
    let library = plan.library();
    let rescore_model = analysis.rescore_model;
    let rescore_seed_salt = analysis.rescore_seed_salt;
    let step = TimedStep::begin("Phase 5: Rescore");
    info!(
        "Phase 5 rescore model: {rescore_model:?}, seed salt: {}",
        rescore_seed_salt.0
    );
    let (mut data, feature_stats) = rescore_with(rescore_model, rescore_seed_salt, competed, plan)?;
    let geometry = library.geometry();
    for row in &mut data {
        let library_row = geometry.row_of(row.scoring.identity.slot);
        if row.scoring.identity.is_target
            && let Some(qvalue) = geometry.experiment_qvalue(library_row)
        {
            row.apply_experiment_qvalue(qvalue);
        }
    }
    report.phase5_rescore_ms = step.finish().as_millis() as u64;
    alloc_track::snap!("Phase 5: Rescore");
    mem_log::log_phase("rescore", library, None, Candidates::None);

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

#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(name = "phase3_score", skip_all, level = "trace")
)]
fn score_library<I: BatchIndex>(
    batches: &mut BatchScorer<'_, I>,
    chunk_size: usize,
    report: &mut PipelineReport,
) -> Vec<ScoredCandidate> {
    let library = batches.library();
    let bound =
        debug_span!("phase3::count_in_fragmented_range").in_scope(|| batches.result_bound());
    let total_peptides = library.len();
    debug!(
        results_bound = bound,
        total_peptides, "Phase 3 results bound: library entries in the fragmented range"
    );
    let mut results = Vec::with_capacity(bound);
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

        assert!(
            results.len() + rows.len() <= bound,
            "Phase 3 results bound too small: bound={bound} len={} batch={}",
            results.len(),
            rows.len()
        );
        results.extend(rows);
    }

    report.total_scored = report.scored.total();
    report.phase3_extraction_thread_ms = timings.extraction.as_millis() as u64;
    report.phase3_scoring_thread_ms = timings.scoring.as_millis() as u64;
    report.phase3_spectral_query_thread_ms = timings.spectral_query.as_millis() as u64;
    report.phase3_assembly_thread_ms = timings.assembly.as_millis() as u64;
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
    results
}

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
        "name\tmean\tmissing",
        |buf| {
            for fs in &stats.features {
                writeln!(buf, "{}\t{}\t{}", fs.name, fs.mean, fs.nan_ratio).unwrap();
            }
        },
        "feature stats",
    )?;

    write_tsv(
        &parquet_path.with_file_name(FEATURE_IMPORTANCE_TSV),
        "name\tgain\tfold",
        |buf| {
            for fold in &stats.folds {
                for (name, gain) in fold.feature_importance.iter() {
                    writeln!(buf, "{}\t{}\t{}", name, gain, fold.fold).unwrap();
                }
            }
        },
        "feature importance",
    )?;

    Ok(())
}

#[cfg(test)]
mod tests;
