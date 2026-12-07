use super::config::OutputConfig;
use crate::artifacts::{
    FEATURE_IMPORTANCE_TSV,
    FEATURE_STATS_TSV,
    PHASE1_CANDIDATES_TSV,
    RESULTS_PARQUET,
};
use crate::mem_log::{
    self,
    Candidates,
};
use crate::run_summary::RunInput;
use indicatif::ProgressIterator;
use timsquery::models::aggregators::spectrum_agg::ObservedSpectrum;
use timsquery::models::tolerance::MzTolerance;
use timsquery::{
    IndexedTimstofPeaks,
    Tolerance,
};
use timsseek::calibration::{
    CalibrantInputs,
    Calibrants,
    CalibrationConfig,
    RtLink,
    calibrate,
};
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
use timsseek::rt_calibration::{
    CalibrationResult,
    MzFitOutcome,
};
use timsseek::scoring::phase1_dump::Phase1Dump;
use timsseek::scoring::pipeline::{
    Scorer,
    ShadowRun,
};
use timsseek::scoring::timings::{
    TimedStep,
    make_progress_bar,
};
use timsseek::scoring::{
    CompetedCandidate,
    PipelineReport,
    QueryBounds,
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
#[cfg(test)]
mod parity;
pub(crate) mod precursor_trace;

use precursor_trace::{
    PrecursorTrace,
    TraceSelection,
};

use calibration::{
    calib_dash_hook,
    check_rt_scale_compatibility,
    search_calibrants,
};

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
    library: &ReferenceLibrary,
    pipeline: &Scorer<I>,
    broad: &QueryBounds,
    options: &PipelineOptions<'_>,
    mut trace: Option<PrecursorTrace<'_>>,
) -> Result<PipelineReport, TimsSeekError> {
    info!(
        "No decoys: raw spectrum scoring over full acquisition RT; calibration, competition, rescoring and q-value filtering disabled"
    );
    let path = std::path::Path::new(&options.output.uri).join(RESULTS_PARQUET);
    let io_error = |source| TimsSeekError::Io {
        source,
        path: Some(path.clone()),
    };
    let mut writer =
        timsseek::scoring::parquet_writer::ResultParquetWriter::raw(&path, 20_000, library)
            .map_err(io_error)?;
    let shadow = pipeline.prepare_shadows(broad)?;
    let run = ScoreRun {
        library,
        pipeline,
        bounds: broad,
        poisson_gain: None,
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
        for row in rows {
            writer.add_raw(row).map_err(io_error)?;
        }
        scores
    } else {
        run.score(|batch| {
            for row in batch {
                writer.add_raw(row).map_err(io_error)?;
            }
            Ok(())
        })?
    };
    writer.close().map_err(io_error)?;
    if let Some(trace) = &mut trace {
        trace.write(library, &path, true)?;
    }
    let mut report = PipelineReport {
        raw_scores: true,
        total_scored: scores.total_scored,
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
    bounds: &'a QueryBounds,
    poisson_gain: Option<f64>,
    chunk_size: usize,
    trace: Option<&'a PrecursorTrace<'a>>,
    shadow: Option<&'a ShadowRun<'index>>,
}

/// What a scoring pass adds up to, whichever way its rows were kept.
struct RunScores {
    timings: ScoreTimings,
    skips: SkipCounts,
    total_scored: usize,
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
            self.bounds,
            self.poisson_gain,
            self.trace.map(|trace| &trace.phase3),
            self.shadow,
        );
        let mut scores = RunScores {
            timings: ScoreTimings::default(),
            skips: SkipCounts::default(),
            total_scored: 0,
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
            scores.total_scored += rows.len();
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

fn mz_fit_summary(tolerance: &MzTolerance, outcome: Option<MzFitOutcome>) -> String {
    let (estimate, status) = match outcome {
        Some(MzFitOutcome::Fitted(fit)) => (Some(fit), ""),
        Some(MzFitOutcome::Fallback { estimate, .. }) => (estimate, ", fallback"),
        None => (None, ""),
    };
    match estimate {
        Some(fit) => format!(
            "{tolerance:?} (mu={:+.3} ppm, sigma={:.3} ppm, bg={:.3}{status})",
            fit.mu, fit.sigma, fit.background_fraction,
        ),
        None => format!("{tolerance:?} (mu=n/a, sigma=n/a, bg=n/a{status})"),
    }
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
    let broad = QueryBounds::broad(options.tolerance, pipeline.index.ms1_cycle_mapping());
    if !speclib.has_decoys() {
        return score_raw(speclib, pipeline, &broad, options, trace);
    }
    let PipelineOptions {
        chunk_size,
        output: out_path,
        max_qvalue,
        tolerance,
        calibration: calib_config,
        no_feature_stats,
        rescore_model,
        rescore_seed_salt,
        phase1_candidates,
        ..
    } = *options;
    // === PHASE 1: Broad prescore -> collect top calibrants ===
    // Use calibration library if provided, otherwise fall back to main speclib
    let phase1_lib = calib_lib.unwrap_or(speclib);
    if let Some(clib) = calib_lib {
        info!(
            "Phase 1: Broad prescore using calibration library ({} entries)...",
            clib.len()
        );
        check_rt_scale_compatibility(speclib, clib);
    } else {
        info!("Phase 1: Broad prescore (unrestricted RT)...");
    }
    let link = calib_lib.map_or_else(RtLink::identity, |_| RtLink::to_main(speclib));
    // Reset the `for_each_peak` filter-funnel counters so the per-phase
    // dump reflects just this phase's work. Both calls no-op when the
    // `query-instr` feature is disabled.
    timscentroid::indexing::reset_for_each_peak_funnel();
    let dump_path = std::path::Path::new(&out_path.uri).join(PHASE1_CANDIDATES_TSV);
    let dump = phase1_candidates
        .then(|| Phase1Dump::create(&dump_path))
        .transpose()
        .map_err(|source| TimsSeekError::Io {
            source,
            path: Some(dump_path.clone()),
        })?;
    let inputs = CalibrantInputs {
        library: phase1_lib,
        link: &link,
        config: calib_config,
        bounds: &broad,
        batch_size: chunk_size,
    };
    let step = TimedStep::begin("Phase 1: Prescore");
    let (
        Calibrants {
            picks: calibrants,
            timings: phase1_timings,
        },
        mut calib_dash_state,
    ) = search_calibrants(pipeline, &inputs, dump.as_ref());
    if let Some(dump) = dump {
        dump.finish().map_err(|source| TimsSeekError::Io {
            source,
            path: Some(dump_path),
        })?;
    }
    let phase1_ms = step
        .finish_with(format_args!(
            "{} calibrants/ {} candidates",
            calibrants.len(),
            phase1_timings.n_scored
        ))
        .as_millis() as u64;
    alloc_track::snap!("Phase 1: Prescore");
    mem_log::log_phase("prescore", speclib, &pipeline.index, Candidates::None);
    timscentroid::indexing::dump_for_each_peak_funnel("Phase 1");
    timscentroid::indexing::reset_for_each_peak_funnel();
    info!(
        "Phase 1 detail: extraction {:?}, scoring {:?}, {} passed filter, {} scored",
        phase1_timings.extraction,
        phase1_timings.scoring,
        phase1_timings.n_passed_filter,
        phase1_timings.n_scored,
    );

    // === PHASE 2: Calibration (fit RT + measure errors + derive tolerances) ===
    info!("Phase 2: Calibration...");
    let step = TimedStep::begin_deferred("Phase 2: Calibrate");
    let calibration = calibrate(pipeline, &inputs, &calibrants, tolerance)
        .with_rt_axis(speclib.geometry().rt_axis());
    let phase2_ms = step
        .finish_with(format_args!(
            "{} fit points → {} path nodes",
            calibration.state().fit_points().len(),
            calibration.ridge_width_summary().map_or(0, |s| s.n_columns),
        ))
        .as_millis() as u64;
    alloc_track::snap!("Phase 2: Calibrate");
    mem_log::log_phase("calibrate", speclib, &pipeline.index, Candidates::None);
    // Print tolerance summary
    if let Some(summary) = calibration.ridge_width_summary() {
        println!(
            "  RT tolerance (ridge): avg {:.0}s, min {:.0}s, max {:.0}s ({} cols, {:.0}% in-ridge)",
            summary.weighted_half_width,
            summary.min_half_width,
            summary.max_half_width,
            summary.n_columns,
            summary.in_ridge_ratio * 100.0,
        );
    }
    let fits = calibration.mz_fits();
    println!(
        "  MS1 m/z: {}   MS2 m/z: {}   mobility: {}   RT fit: {}",
        mz_fit_summary(calibration.ms1_mz_tolerance(), fits.map(|f| f.ms1)),
        mz_fit_summary(calibration.ms2_mz_tolerance(), fits.map(|f| f.ms2)),
        if pipeline.index.mobility_kind().is_scoreable() {
            format!("{:?}", calibration.mobility_tolerance())
        } else {
            "disabled (no searchable axis)".to_owned()
        },
        calibration.has_rt_calibration()
    );

    // Save the calibration for the viewer to load.
    {
        let (rt_lo_ms, rt_hi_ms) = pipeline.index.ms1_cycle_mapping().range_milis();
        let rt_lo = rt_lo_ms as f64 / 1000.0;
        let rt_hi = rt_hi_ms as f64 / 1000.0;
        let cal_json_path = std::path::Path::new(&out_path.uri).join("calibration.json");
        if let Err(e) = calibration.save_json([rt_lo, rt_hi], phase1_lib.len(), &cal_json_path) {
            tracing::warn!("Failed to save calibration: {}", e);
        } else {
            info!("Saved calibration to {:?}", cal_json_path);
        }
    }

    calib_dash_hook::show_final(&mut calib_dash_state, &calibration);

    let shadow = pipeline.prepare_shadows(calibration.bounds())?;

    // === PHASE 3: Narrow scoring with calibrated tolerances ===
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

    // === PHASE 4: Target-decoy competition ===
    mem_log::log_phase(
        "compete_start",
        speclib,
        &pipeline.index,
        Candidates::Scored(&results),
    );
    let step = TimedStep::begin("Phase 4: Compete");
    let mut competed = target_decoy_compete(results, speclib, trace.as_mut());
    competed.sort_unstable_by(|x, y| {
        y.scoring
            .primary
            .rank()
            .partial_cmp(&x.scoring.primary.rank())
            .expect("NaN rank should have been filtered during Phase 3 scoring")
    });
    let total_after_competition = competed.len();
    let competed_counts =
        TargetDecoyCounts::of(competed.iter().map(|row| row.scoring.identity.is_target));
    let phase4_ms = step
        .finish_with(format_args!("{} candidates", total_after_competition))
        .as_millis() as u64;
    alloc_track::snap!("Phase 4: Compete");
    mem_log::log_phase(
        "compete",
        speclib,
        &pipeline.index,
        Candidates::Competed(&competed),
    );

    // === PHASE 5: Rescore ===
    let step = TimedStep::begin("Phase 5: Rescore");
    // The CLI flag overrides the configured model; MLP is the default.
    info!(
        "Phase 5 rescore model: {rescore_model:?}, seed salt: {}",
        rescore_seed_salt.0
    );
    let (data, feature_stats) = rescore_with(rescore_model, rescore_seed_salt, competed, speclib)?;
    let phase5_ms = step.finish().as_millis() as u64;
    alloc_track::snap!("Phase 5: Rescore");
    mem_log::log_phase("rescore", speclib, &pipeline.index, Candidates::None);

    // Collect q-value threshold counts -- full report to log, key result to stdout
    let qval_report = report_qvalues_at_thresholds(&data, &[0.01, 0.05, 0.1, 0.5, 1.0]);
    let mut targets_at_1pct_qval = 0usize;
    let mut targets_at_5pct_qval = 0usize;
    let mut targets_at_10pct_qval = 0usize;
    for &ThresholdCounts { q, targets, decoys } in &qval_report {
        info!(
            "q-value threshold {:.2}: {} targets, {} decoys ({} total)",
            q,
            targets,
            decoys,
            targets + decoys
        );
        if (q - 0.01).abs() < 1e-6 {
            targets_at_1pct_qval = targets;
        } else if (q - 0.05).abs() < 1e-6 {
            targets_at_5pct_qval = targets;
        } else if (q - 0.10).abs() < 1e-6 {
            targets_at_10pct_qval = targets;
        }
    }

    // Built BEFORE Phase 6, because the writer below consumes `data`. So the
    // precompute -- including its ~1 GB feature matrix -- runs while nothing is
    // on disk yet; only the blocking TUI is after the write.
    #[cfg(feature = "dashboard")]
    let dashboard = crate::dashboard::build(speclib, &data, &feature_stats, &qval_report);

    // === PHASE 6: Write Parquet output ===
    let step = TimedStep::begin("Phase 6: Write output");
    let out_path_pq = std::path::Path::new(&out_path.uri).join(RESULTS_PARQUET);
    let mut pq_writer =
        timsseek::scoring::parquet_writer::ResultParquetWriter::new(&out_path_pq, 20_000, speclib)
            .map_err(|e| TimsSeekError::Io {
                path: out_path_pq.clone().into(),
                source: e,
            })?;
    if let Some(trace) = &mut trace {
        for res in &data {
            trace.final_q(&res.scoring, res.qvalue, res.qvalue <= max_qvalue);
        }
    }
    let mut written = TargetDecoyCounts::default();
    for res in data {
        if res.qvalue <= max_qvalue {
            written.add(res.scoring.identity.is_target);
            pq_writer.add(res).map_err(|e| TimsSeekError::Io {
                path: out_path_pq.clone().into(),
                source: e,
            })?;
        }
    }
    pq_writer.close().map_err(|e| TimsSeekError::Io {
        path: out_path_pq.clone().into(),
        source: e,
    })?;
    if let Some(trace) = &mut trace {
        trace.write(speclib, &out_path_pq, false)?;
    }
    let phase6_ms = step.finish().as_millis() as u64;
    alloc_track::snap!("Phase 6: Write output");
    mem_log::log_phase("write", speclib, &pipeline.index, Candidates::None);
    info!("Wrote final results to {:?}", out_path_pq);

    if !no_feature_stats && let Err(e) = write_feature_stats_sidecar(&feature_stats, &out_path_pq) {
        // Non-fatal: log and continue.
        tracing::warn!("Failed to write feature_stats sidecar: {}", e);
    }

    // After Phase 6, so a dashboard left open overnight -- or killed -- still has
    // its results written.
    // No `snap!` around this: it blocks until the user quits, so any measurement
    // taken across it reports how long they looked at the screen.
    #[cfg(feature = "dashboard")]
    if let Some(dash) = dashboard
        && let Err(e) = rescore_dash::run(dash)
    {
        tracing::warn!("rescore dashboard exited with an error: {e}");
    }

    // Key result to stdout. The final output URI is printed by main.rs
    // per-file footer -- out_path_pq here is the local working path (which
    // is a tempdir for remote destinations), not the eventual location.
    println!();
    println!("{} targets at 1% FDR", targets_at_1pct_qval);

    let mut report = PipelineReport {
        raw_scores: false,
        load_index_ms: 0,           // set by caller after return
        dropped_cycles: Vec::new(), // set by caller after return
        phase1_prescore_ms: phase1_ms,
        phase1_detail: phase1_timings,
        phase2_calibration_ms: phase2_ms,
        phase4_competition_ms: phase4_ms,
        phase5_rescore_ms: phase5_ms,
        phase6_output_ms: phase6_ms,
        total_scored: phase3.total_scored,
        total_after_competition,
        scored: phase3.scored,
        competed: competed_counts,
        written,
        targets_at_1pct_qval,
        targets_at_5pct_qval,
        targets_at_10pct_qval,
        phase3_skips: phase3.skips,
        ..Default::default()
    };
    set_phase3_timers(&mut report, &phase3.timings);
    Ok(report)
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
    calibration: &CalibrationResult,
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
        bounds: calibration.bounds(),
        poisson_gain: calibration.poisson_gain(),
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
    assert_eq!(results.len(), scores.total_scored);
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

#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
/// Group complete peptide structure + charge + m/z, then retain the best score,
/// preferring a target on ties. Incomparable chemistry stays row-specific.
fn dedup_by_sequence(
    results: &mut Vec<ScoredCandidate>,
    library: &ReferenceLibrary,
    mut on_drop: impl FnMut(&ScoredCandidate, &ScoredCandidate),
) {
    let chemistry_cmp = |a: &ScoredCandidate, b: &ScoredCandidate| {
        let a = &a.scoring.identity;
        let b = &b.scoring.identity;
        let pa = library
            .geometry()
            .analyte(a.row)
            .peptide
            .known()
            .filter(|p| p.modifications.known().is_some());
        let pb = library
            .geometry()
            .analyte(b.row)
            .peptide
            .known()
            .filter(|p| p.modifications.known().is_some());
        match (pa, pb) {
            (Some(pa), Some(pb)) => pa.residues.cmp(pb.residues).then_with(|| {
                pa.modifications
                    .known()
                    .unwrap()
                    .iter()
                    .map(|(site, m)| (site, m.annotation()))
                    .cmp(
                        pb.modifications
                            .known()
                            .unwrap()
                            .iter()
                            .map(|(site, m)| (site, m.annotation())),
                    )
            }),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => a.row.cmp(&b.row),
        }
    };
    // Sort by the entire duplicate key before ranking survivors. Otherwise a
    // different charge/mz can separate equal keys and escape deduplication.
    let key_cmp = |a: &ScoredCandidate, b: &ScoredCandidate| {
        chemistry_cmp(a, b)
            .then(
                a.scoring
                    .identity
                    .precursor_charge
                    .cmp(&b.scoring.identity.precursor_charge),
            )
            .then(
                a.scoring
                    .identity
                    .precursor_mz
                    .total_cmp(&b.scoring.identity.precursor_mz),
            )
    };
    results.sort_unstable_by(|a, b| {
        key_cmp(a, b)
            .then(
                b.scoring
                    .primary
                    .rank()
                    .total_cmp(&a.scoring.primary.rank()),
            )
            .then(
                b.scoring
                    .identity
                    .is_target
                    .cmp(&a.scoring.identity.is_target),
            )
            .then(
                a.scoring
                    .identity
                    .source_id
                    .cmp(&b.scoring.identity.source_id),
            )
            .then(a.scoring.identity.row.cmp(&b.scoring.identity.row))
    });
    results.dedup_by(|later, kept| {
        let duplicate = key_cmp(later, kept).is_eq();
        if duplicate {
            on_drop(later, kept);
        }
        duplicate
    });
}

/// Targets discarded because another target won their competition, which is the
/// search-side symptom of a library whose groups hold more than one target per
/// charge.
///
/// A target beaten by a *decoy* is ordinary target/decoy competition and is not
/// counted -- that is the mechanism working. Every target past the first in one
/// `(group, charge)` is counted whichever member won, since one of the two is
/// gone either way.
///
/// Reads the vec the competition sort left behind, so competitors are adjacent
/// and this is one pass with no allocation. It has to run after
/// `dedup_by_sequence`: the rows that removes are one precursor listed twice,
/// which is a duplicate rather than a mis-declared group, and counting them here
/// would report a defect the library does not have.
fn targets_beaten_by_targets(sorted: &[ScoredCandidate]) -> usize {
    sorted
        .chunk_by(|a, b| a.scoring.identity.competes_with(&b.scoring.identity))
        .map(|run| {
            run.iter()
                .filter(|c| c.scoring.identity.is_target)
                .count()
                .saturating_sub(1)
        })
        .sum()
}

fn target_decoy_compete(
    mut results: Vec<ScoredCandidate>,
    library: &ReferenceLibrary,
    mut trace: Option<&mut PrecursorTrace<'_>>,
) -> Vec<CompetedCandidate> {
    // TODO: re-implement so we dont drop results but instead just flag them as rejected (maybe
    // a slice where we push rejected results to the end and keep the trailing slice as the "active")

    fn glimpse_result_head(results: &[ScoredCandidate]) -> Vec<String> {
        results[..10.min(results.len())]
            .iter()
            .map(|x| {
                format!(
                    "{} {} {} {}",
                    x.scoring.identity.source_id,
                    x.scoring.identity.precursor_charge,
                    x.scoring.identity.precursor_mz,
                    x.scoring.primary.main_score
                )
            })
            .collect::<Vec<_>>()
    }
    // Deduplicate by sequence, keeping the best scoring target
    // This is meant to remove instances where reversing a target creates another target.
    debug!(
        "First 10 result before deduplication for seq+charge+mz: {:#?}",
        glimpse_result_head(&results)
    );
    if let Some(trace) = &mut trace {
        dedup_by_sequence(&mut results, library, |loser, winner| {
            trace.dropped(&loser.scoring, &winner.scoring, true);
        });
    } else {
        dedup_by_sequence(&mut results, library, |_, _| {});
    }
    debug!(
        "First 10 result after deduplication for seq+charge+mz: {:#?}",
        glimpse_result_head(&results)
    );

    // Sort by competition key so each group's members are adjacent. The
    // winner is found by scanning that group; runner-up ordering is unnecessary.
    results.sort_unstable_by_key(|result| result.scoring.identity.competition_key());
    info!(
        "Number of results before t/d competition: {}",
        results.len()
    );

    let score_cmp = |a: &ScoredCandidate, b: &ScoredCandidate| {
        a.scoring
            .primary
            .rank()
            .partial_cmp(&b.scoring.primary.rank())
            .expect("NaN rank should have been filtered during Phase 3 scoring")
    };
    let competition_groups =
        results.chunk_by(|a, b| a.scoring.identity.competes_with(&b.scoring.identity));
    if let Some(trace) = &mut trace {
        for group in competition_groups.clone() {
            let winner = group
                .iter()
                .max_by(|a, b| score_cmp(a, b))
                .expect("chunk_by yields non-empty runs");
            trace.won(&winner.scoring);
            for loser in group.iter().filter(|&row| !std::ptr::eq(row, winner)) {
                trace.dropped(&loser.scoring, &winner.scoring, false);
            }
        }
    }
    info!(
        "Number of results after t/d competition: {}",
        competition_groups.count()
    );
    let outcompeted_targets = targets_beaten_by_targets(&results);
    if outcompeted_targets > 0 {
        warn!(
            "{outcompeted_targets} targets were discarded because another target won their \
             competition, which is a real identification thrown away to keep another: the \
             library declares competition groups holding more than one target per charge."
        );
    }

    keep_competition_winners(&mut results, score_cmp);
    let mut competed = into_competed_in_place(results);
    // The reused buffer still spans every Phase 3 row; return the losers' share.
    competed.shrink_to_fit();
    competed
}

/// Keep only each competition run's highest-scoring member, in run order, in
/// the front of `sorted`, and drop the rest. Ties keep the last maximum, as
/// [`Iterator::max_by`] does.
///
/// Works in place so Phase 4 never holds a second full-size buffer next to
/// the Phase 3 results.
fn keep_competition_winners(
    sorted: &mut Vec<ScoredCandidate>,
    score_cmp: impl Fn(&ScoredCandidate, &ScoredCandidate) -> std::cmp::Ordering,
) {
    let len = sorted.len();
    let mut winners = 0;
    let mut start = 0;
    while start < len {
        let mut end = start + 1;
        while end < len
            && sorted[end - 1]
                .scoring
                .identity
                .competes_with(&sorted[end].scoring.identity)
        {
            end += 1;
        }
        let (winner, _) = sorted[start..end]
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| score_cmp(a, b))
            .expect("runs are non-empty");
        // `winners <= start`, so the swap only disturbs rows already decided.
        assert!(winners <= start, "winners={winners} start={start}");
        sorted.swap(winners, start + winner);
        winners += 1;
        start = end;
    }
    assert_eq!(start, len);
    sorted.truncate(winners);
}

/// Convert competition winners without a second allocation: std collects a
/// mapped `vec::IntoIter` into its own buffer when the target type is no
/// larger and no more aligned. The const asserts keep that true.
fn into_competed_in_place(winners: Vec<ScoredCandidate>) -> Vec<CompetedCandidate> {
    const {
        assert!(size_of::<CompetedCandidate>() <= size_of::<ScoredCandidate>());
        assert!(align_of::<CompetedCandidate>() == align_of::<ScoredCandidate>());
    }
    let len = winners.len();
    let competed: Vec<CompetedCandidate> = winners
        .into_iter()
        .map(ScoredCandidate::into_competed)
        .collect();
    assert_eq!(competed.len(), len);
    competed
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
mod tests {
    fn fixture_library(results: &mut [ScoredCandidate]) -> ReferenceLibrary {
        use timsquery::models::{
            Row,
            TargetColumnsBuilder,
        };
        use timsquery::serde::TargetTable;
        let mut builder = TargetColumnsBuilder::with_capabilities(
            timsquery::models::TargetCapabilities::default_diann(),
        );
        let frags = [(timsquery::ion::IonAnnot::try_from("y1").unwrap(), 300.0)];
        for (i, c) in results.iter_mut().enumerate() {
            c.scoring.identity.row = test_handles::row(i as u32);
            let analyte = timsquery::chemistry::analyte::Analyte::from_sequence(
                &c.scoring.identity.source_id.to_string(),
            );
            builder.push_row(Row {
                analyte: analyte.as_input(),
                charge: 2,
                precursor_mz: 500.0,
                frags: &frags,
                ..Default::default()
            });
        }
        ReferenceLibrary::try_from(TargetTable::Mzpaf {
            geom: builder.seal(Default::default()).unwrap(),
            frag_intens: Some(vec![1.0; results.len()]),
        })
        .unwrap()
    }
    fn compete(mut results: Vec<ScoredCandidate>) -> Vec<CompetedCandidate> {
        let library = fixture_library(&mut results);
        target_decoy_compete(results, &library, None)
    }

    use super::*;
    use timsquery::models::test_handles;
    use timsseek::scoring::results::ScoringFields;

    /// `group` names the competition group: candidates sharing one compete.
    /// Production reads it off the arena as an opaque code; a fixture only needs
    /// the codes to differ where the test wants different groups.
    fn candidate(seq: &str, mz: f64, is_target: bool, group: u32) -> ScoredCandidate {
        let mut scoring = ScoringFields::sample_default();
        scoring.identity.precursor_mz = mz;
        scoring.identity.source_id = seq.into();
        scoring.identity.is_target = is_target;
        scoring.identity.group = test_handles::group(group);
        // All fixtures tie on score so the (seq, score, is_target) tiebreak arm
        // is what orders them.
        scoring.primary.main_score = 5.0;
        ScoredCandidate::new(scoring)
    }

    fn survivors(mut results: Vec<ScoredCandidate>) -> Vec<(String, u64, bool)> {
        let library = fixture_library(&mut results);
        dedup_by_sequence(&mut results, &library, |_, _| {});
        results
            .iter()
            .map(|c| {
                (
                    c.scoring.identity.source_id.to_string(),
                    c.scoring.identity.precursor_mz.to_bits(),
                    c.scoring.identity.is_target,
                )
            })
            .collect()
    }

    #[test]
    fn structural_dedup_groups_charge_and_mz_before_ranking() {
        let mut a = candidate("AC(UniMod:4)K", 500.0, false, 0);
        let mut b = candidate("AC[UNIMOD:4]K", 500.0, true, 0);
        let mut different_charge = candidate("AC[UNIMOD:4]K", 500.0, true, 1);
        different_charge.scoring.identity.precursor_charge = 3;
        a.scoring.primary.main_score = 5.0;
        b.scoring.primary.main_score = 5.0;
        different_charge.scoring.primary.main_score = 6.0;
        let mut rows = vec![a, different_charge, b];
        let library = fixture_library(&mut rows);
        dedup_by_sequence(&mut rows, &library, |_, _| {});
        assert_eq!(rows.len(), 2);
        assert!(rows.iter().all(|r| r.scoring.identity.is_target));
        assert_eq!(rows[0].scoring.identity.precursor_charge, 2);
        assert_eq!(rows[1].scoring.identity.precursor_charge, 3);
    }

    #[test]
    fn missing_and_unresolved_chemistry_do_not_form_one_duplicate_key() {
        let mut rows = vec![
            candidate("", 500.0, true, 0),
            candidate("", 500.0, false, 1),
            candidate("unknown!", 500.0, true, 2),
            candidate("unknown!", 500.0, false, 3),
            candidate("PEPTIDE", 500.0, true, 4),
        ];
        let library = fixture_library(&mut rows);
        dedup_by_sequence(&mut rows, &library, |_, _| {});
        assert_eq!(rows.len(), 5);
    }

    #[test]
    fn dedup_total_order() {
        // One shared sequence: a target and its ±decoys, all tied on main_score
        // and charge, distinct precursor m/z. Two input orderings differing ONLY
        // in the tie order must produce identical (ordered) survivors.
        let order_a = vec![
            candidate("PEPTIDEK", 501.0, true, 0),
            candidate("PEPTIDEK", 500.0, false, 0),
            candidate("PEPTIDEK", 502.0, false, 0),
        ];
        let order_b = vec![
            candidate("PEPTIDEK", 502.0, false, 0),
            candidate("PEPTIDEK", 500.0, false, 0),
            candidate("PEPTIDEK", 501.0, true, 0),
        ];

        let sa = survivors(order_a);
        let sb = survivors(order_b);
        assert_eq!(sa, sb, "dedup survivors must be order-independent");
        // Duplicate keys are adjacent; distinct m/z values sort ascending.
        assert_eq!(
            sa,
            vec![
                ("PEPTIDEK".to_string(), 500.0f64.to_bits(), false),
                ("PEPTIDEK".to_string(), 501.0f64.to_bits(), true),
                ("PEPTIDEK".to_string(), 502.0f64.to_bits(), false),
            ]
        );
    }

    #[test]
    fn competition_keeps_highest_scoring_member() {
        let mut best = candidate("BEST", 501.0, true, 7);
        best.scoring.primary.main_score = 8.0;
        let mut runner_up = candidate("RUNNER", 502.0, false, 7);
        runner_up.scoring.primary.main_score = 3.0;

        let competed = compete(vec![runner_up, best]);
        assert_eq!(competed.len(), 1);
        assert_eq!(competed[0].scoring.identity.source_id, "BEST".into());
    }

    /// `MassShift` makes every group three members; scan the whole group.
    #[test]
    fn a_three_member_group_keeps_its_winner() {
        let mut best = candidate("BEST", 501.0, true, 7);
        best.scoring.primary.main_score = 8.0;
        let mut middle = candidate("MIDDLE", 502.0, false, 7);
        middle.scoring.primary.main_score = 3.0;
        let mut worst = candidate("WORST", 503.0, false, 7);
        worst.scoring.primary.main_score = 1.0;

        let competed = compete(vec![worst, middle, best]);
        assert_eq!(competed.len(), 1, "one group, one survivor");
        assert_eq!(competed[0].scoring.identity.source_id, "BEST".into());
    }

    #[test]
    fn a_lone_group_member_survives() {
        let mut only = candidate("ALONE", 501.0, true, 7);
        only.scoring.primary.main_score = 8.0;

        let competed = compete(vec![only]);
        assert_eq!(competed.len(), 1);
        assert_eq!(competed[0].scoring.identity.source_id, "ALONE".into());
    }

    /// A target beaten by a decoy is what competition is for, so it counts as
    /// nothing lost.
    #[test]
    fn a_target_losing_to_a_decoy_is_not_counted_as_an_outcompeted_target() {
        let mut target = candidate("PEPTIDEK", 501.0, true, 7);
        target.scoring.primary.main_score = 3.0;
        let mut decoy = candidate("KEDITPEP", 502.0, false, 7);
        decoy.scoring.primary.main_score = 8.0;

        assert_eq!(targets_beaten_by_targets(&[decoy, target]), 0);
    }

    /// Two targets competing at one charge means one of them is discarded to
    /// keep the other, which is the search-side symptom of a mis-declared
    /// group and the number the log has to name.
    #[test]
    fn a_target_losing_to_another_target_is_counted() {
        let mut winner = candidate("PEPTIDEK", 501.0, true, 7);
        winner.scoring.primary.main_score = 8.0;
        let mut loser = candidate("SAMPLERK", 502.0, true, 7);
        loser.scoring.primary.main_score = 3.0;

        assert_eq!(targets_beaten_by_targets(&[winner, loser]), 1);
    }

    /// Groups are found by walking runs of the sort order, so a result that
    /// belongs to a different competition must not be folded into its
    /// neighbour's.
    #[test]
    fn separate_groups_do_not_bleed_into_each_other() {
        let mut a = candidate("A", 501.0, true, 1);
        a.scoring.primary.main_score = 8.0;
        let mut b = candidate("B", 502.0, true, 2);
        b.scoring.primary.main_score = 3.0;

        let competed = compete(vec![a, b]);
        assert_eq!(competed.len(), 2, "two groups, two survivors");
        assert!(
            competed
                .iter()
                .any(|c| c.scoring.identity.source_id == "A".into())
        );
        assert!(
            competed
                .iter()
                .any(|c| c.scoring.identity.source_id == "B".into())
        );
    }

    /// The pre-in-place competition: collect one winner per run into a new
    /// vec. Kept as the reference the in-place path must match bit for bit.
    fn reference_winners(sorted: Vec<ScoredCandidate>) -> Vec<CompetedCandidate> {
        let score_cmp = |a: &ScoredCandidate, b: &ScoredCandidate| {
            a.scoring
                .primary
                .rank()
                .partial_cmp(&b.scoring.primary.rank())
                .unwrap()
        };
        let group_lens: Vec<usize> = sorted
            .chunk_by(|a, b| a.scoring.identity.competes_with(&b.scoring.identity))
            .map(<[_]>::len)
            .collect();
        let mut members = sorted.into_iter();
        group_lens
            .into_iter()
            .map(|len| {
                members
                    .by_ref()
                    .take(len)
                    .max_by(score_cmp)
                    .unwrap()
                    .into_competed()
            })
            .collect()
    }

    /// Many groups of 1-4 members with scores from a small set, so ties pick
    /// between distinct rows and a first-max/last-max mix-up would show.
    #[test]
    fn in_place_competition_matches_the_reference_path() {
        let mut state = 0x9e37_79b9_u32;
        let mut next = |bound: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 16) % bound
        };
        let mut rows = Vec::with_capacity(400);
        for group in 0..100 {
            for member in 0..=next(4) {
                let mut row = candidate(
                    &format!("PEP{group}X{member}"),
                    500.0 + f64::from(member),
                    member == 0,
                    group,
                );
                row.scoring.primary.main_score = f32::from(u8::try_from(next(3)).unwrap());
                rows.push(row);
            }
        }
        rows.sort_unstable_by_key(|row| row.scoring.identity.competition_key());

        let expected = reference_winners(rows.clone());
        keep_competition_winners(&mut rows, |a, b| {
            a.scoring
                .primary
                .rank()
                .partial_cmp(&b.scoring.primary.rank())
                .unwrap()
        });
        let actual = into_competed_in_place(rows);
        assert_eq!(actual.len(), 100);
        assert_eq!(format!("{actual:?}"), format!("{expected:?}"));
    }

    /// A fresh collect would size the output to its length; reusing the
    /// source buffer keeps its bytes, which is what keeps Phase 4 from holding
    /// two full buffers.
    #[test]
    fn competed_conversion_reuses_the_results_buffer() {
        let mut winners = Vec::with_capacity(64);
        winners.push(candidate("A", 500.0, true, 0));
        winners.push(candidate("B", 501.0, false, 1));
        let source_bytes = winners.capacity() * size_of::<ScoredCandidate>();

        let competed = into_competed_in_place(winners);
        assert_eq!(competed.len(), 2);
        assert_eq!(
            competed.capacity(),
            source_bytes / size_of::<CompetedCandidate>()
        );
    }
}
