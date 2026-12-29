//! Sample calibration and its diagnostics.

use crate::artifacts::PHASE1_CANDIDATES_TSV;
use crate::mem_log::{
    self,
    Candidates,
};
use crate::search::SearchSetup;
use rt_calibration::{
    RtCalibrationError,
    RtFit,
};
use std::path::Path;
use timsquery::QueriableData;
use timsquery::models::aggregators::spectrum_agg::ObservedSpectrum;
use timsseek::calibration::{
    CalibrantInputs,
    CalibrantSearch,
    Calibrants,
    FailedMzFit,
    MobilityFit,
    MzFit,
    RtLink,
    ScoringCalibration,
    measure_calibrants,
};
use timsseek::data_sources::reference_library::ReferenceLibrary;
use timsseek::errors::TimsSeekError;
use timsseek::scoring::phase1_dump::Phase1Dump;
use timsseek::scoring::pipeline::Scorer;
use timsseek::scoring::timings::{
    TimedStep,
    make_progress_bar,
};
use timsseek::scoring::{
    PipelineReport,
    QueryBounds,
};
use timsseek::{
    IonAnnot,
    ScorerQueriable,
};
use tracing::{
    info,
    warn,
};

impl SearchSetup<'_> {
    pub(super) fn calibrate_sample<I>(
        &self,
        scorer: &Scorer<I>,
        broad: &QueryBounds,
        output_dir: &Path,
        report: &mut PipelineReport,
    ) -> Result<ScoringCalibration, TimsSeekError>
    where
        I: ScorerQueriable
            + for<'a> QueriableData<ObservedSpectrum<'a, IonAnnot>>
            + alloc_track::HeapSize,
    {
        let library = self.library;
        let (calibration_library, link) = match self.calib_lib {
            Some(calibration_library) => {
                info!(
                    "Phase 1: Broad prescore using calibration library ({} entries)...",
                    calibration_library.len()
                );
                check_rt_scale_compatibility(library, calibration_library);
                (calibration_library, RtLink::to_main(library))
            }
            None => {
                info!("Phase 1: Broad prescore (unrestricted RT)...");
                (library, RtLink::identity())
            }
        };
        timscentroid::indexing::reset_for_each_peak_funnel();
        let dump_path = output_dir.join(PHASE1_CANDIDATES_TSV);
        let dump = self
            .config
            .diagnostics
            .as_ref()
            .is_some_and(|diagnostics| diagnostics.phase1_candidates)
            .then(|| Phase1Dump::create(&dump_path))
            .transpose()
            .map_err(|source| TimsSeekError::Io {
                source,
                path: Some(dump_path.clone()),
            })?;
        let inputs = CalibrantInputs {
            library: calibration_library,
            link: &link,
            config: &self.config.calibration,
            bounds: broad,
            batch_size: self.config.analysis.chunk_size,
        };
        let step = TimedStep::begin("Phase 1: Prescore");
        let calibrants = search_calibrants(scorer, &inputs, dump.as_ref())?;
        let phase1_timings = &calibrants.timings;
        if let Some(dump) = dump {
            dump.finish().map_err(|source| TimsSeekError::Io {
                source,
                path: Some(dump_path),
            })?;
        }
        report.phase1_prescore_ms = step
            .finish_with(format_args!(
                "{} calibrants/ {} candidates",
                calibrants.picks.len(),
                phase1_timings.n_scored
            ))
            .as_millis() as u64;
        alloc_track::snap!("Phase 1: Prescore");
        mem_log::log_phase("prescore", library, Some(&scorer.index), Candidates::None);
        timscentroid::indexing::dump_for_each_peak_funnel("Phase 1");
        timscentroid::indexing::reset_for_each_peak_funnel();
        info!(
            "Phase 1 detail: extraction {:?}, scoring {:?}, {} passed filter, {} scored",
            phase1_timings.extraction,
            phase1_timings.scoring,
            phase1_timings.n_passed_filter,
            phase1_timings.n_scored,
        );

        info!("Phase 2: Calibration...");
        let step = TimedStep::begin_deferred("Phase 2: Calibrate");
        let calibration = measure_calibrants(
            &scorer.index,
            calibration_library,
            &link,
            &calibrants,
            broad,
            &self.config.calibration,
        );
        report.phase1_detail = calibrants.timings;
        let likely_real = calibration.calibrants.likely_real.iter();
        report.phase2_calibration_ms = step
            .finish_with(format_args!(
                "{} calibrants, {} likely real",
                calibration.calibrants.len(),
                likely_real.filter(|&&real| real).count(),
            ))
            .as_millis() as u64;
        alloc_track::snap!("Phase 2: Calibrate");
        mem_log::log_phase("calibrate", library, Some(&scorer.index), Candidates::None);
        println!("  RT: {}", rt_summary(&calibration.rt.fit));
        println!(
            "  MS1 m/z: {}   MS2 m/z: {}   mobility: {}",
            mz_summary(&calibration.ms1_mz.fit),
            mz_summary(&calibration.ms2_mz.fit),
            mobility_summary(&calibration.mobility.fit),
        );

        let calibration_path = output_dir.join("calibration.json");
        let (rt_min_seconds, rt_max_seconds) = scorer.acquisition_rt_range_seconds();
        match calibration.write([rt_min_seconds, rt_max_seconds], library, &calibration_path) {
            Ok(()) => info!("Saved calibration to {:?}", calibration_path),
            Err(error) => warn!("Failed to save calibration: {}", error),
        }
        Ok(calibration.scoring(
            &self.config.analysis.tolerance,
            scorer.index.ms1_cycle_mapping(),
        ))
    }
}

fn rt_summary(fit: &RtFit) -> String {
    match fit {
        RtFit::Curve(curve) => {
            let widths = curve.half_width_seconds();
            let narrowest = widths.iter().copied().fold(f64::INFINITY, f64::min);
            let widest = widths.iter().copied().fold(0.0, f64::max);
            format!("curve ± {narrowest:.0} to {widest:.0} s")
        }
        RtFit::WholeRun { reason } => format!("whole run searched, {reason}"),
    }
}

fn mz_summary(fit: &MzFit) -> String {
    let window = fit.window();
    match fit {
        MzFit::GaussianUniform {
            window: _,
            estimate,
        } => format!(
            "{window:?} (mu={:+.3} ppm, sigma={:.3} ppm, bg={:.3})",
            estimate.mu, estimate.sigma, estimate.background_fraction,
        ),
        MzFit::Fallback {
            window: _,
            tried:
                FailedMzFit::GaussianUniform {
                    failure,
                    n: _,
                    estimate: _,
                },
        } => format!("{window:?} (fallback: {failure})"),
        MzFit::Configured {
            window: _,
            reason: _,
        } => format!("{window:?} (as configured)"),
    }
}

fn mobility_summary(fit: &MobilityFit) -> String {
    match fit {
        MobilityFit::Absent => "not used, the run has no 1/K0".to_owned(),
        MobilityFit::Fitted { model, window: _ } => {
            let widths = model
                .summary()
                .iter()
                .map(|(z, half, n)| format!("{z}+ ±{half:.5} (n={n})"))
                .collect::<Vec<_>>()
                .join(", ");
            match model.library_weight() {
                Some(weight) => {
                    format!("1/K0 from m/z, charge and {weight:.2} x the library's ({widths})")
                }
                None => format!("1/K0 from m/z and charge ({widths})"),
            }
        }
        MobilityFit::RunWide { window } => format!("run-wide {window:?}"),
        MobilityFit::Configured { window } => format!("{window:?} (as configured)"),
    }
}

/// Calibrant search with a progress bar.
#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
fn search_calibrants<I: ScorerQueriable>(
    scorer: &Scorer<I>,
    inputs: &CalibrantInputs<'_>,
    dump: Option<&Phase1Dump>,
) -> Result<Calibrants, RtCalibrationError> {
    let search = CalibrantSearch::new(scorer, inputs, dump)?;
    let n_batches = search.n_batches();
    let pb = make_progress_bar(n_batches as u64, "Phase 1");
    let calibrants = search.run(&mut || pb.inc(1));
    // A convergence stop leaves the bar where it stopped.
    if pb.position() == n_batches as u64 {
        pb.finish_using_style();
    }
    Ok(calibrants)
}

/// Check that two speclibs are on a compatible RT scale.
/// Warns loudly if the RT ranges don't overlap, which would produce a useless calibration.
fn check_rt_scale_compatibility(main_lib: &ReferenceLibrary, calib_lib: &ReferenceLibrary) {
    // Matching re-anchors the calibration library onto the main library axis.
    // Numeric range overlap across unrelated coordinate systems proves nothing.
    if main_lib.geometry().rt_axis() != calib_lib.geometry().rt_axis()
        || !matches!(
            main_lib.geometry().rt_axis(),
            timsquery::RtAxis::NormalizedIndex { scale: Some(_) }
        )
    {
        return;
    }
    fn rt_range(lib: &ReferenceLibrary) -> (f32, f32) {
        lib.rt_range().unwrap_or((0.0, 0.0))
    }

    let (main_min, main_max) = rt_range(main_lib);
    let (calib_min, calib_max) = rt_range(calib_lib);

    info!(
        "RT ranges -- main speclib: [{:.1}, {:.1}]s, calib lib: [{:.1}, {:.1}]s",
        main_min, main_max, calib_min, calib_max
    );

    // Check overlap
    let overlap_start = main_min.max(calib_min);
    let overlap_end = main_max.min(calib_max);

    if overlap_start >= overlap_end {
        warn!("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!");
        warn!("!! RT SCALE MISMATCH: main speclib and calibration library  !!");
        warn!("!! have NO overlapping RT range. The calibration will be    !!");
        warn!("!! meaningless. Ensure both libraries use the same iRT      !!");
        warn!("!! scale (e.g., both from the same prediction model).       !!");
        warn!("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!");
        return;
    }

    let main_span = main_max - main_min;
    let overlap_span = overlap_end - overlap_start;
    let overlap_pct = overlap_span / main_span * 100.0;

    if overlap_pct < 50.0 {
        warn!("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!");
        warn!(
            "!! RT SCALE WARNING: only {:.0}% overlap between main speclib !!",
            overlap_pct
        );
        warn!("!! and calibration library. Calibration may be unreliable.  !!");
        warn!("!! Ensure both libraries use the same iRT scale.            !!");
        warn!("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!");
    } else if overlap_pct < 80.0 {
        warn!(
            "RT overlap between main speclib and calib lib is {:.0}% -- may affect calibration at the extremes",
            overlap_pct
        );
    }
}
