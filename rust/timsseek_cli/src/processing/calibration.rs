//! Sample calibration, diagnostics and the dev-only calibration dashboard.

use crate::artifacts::PHASE1_CANDIDATES_TSV;
use crate::mem_log::{
    self,
    Candidates,
};
use crate::search::SearchSetup;
use std::path::Path;
use timsquery::QueriableData;
use timsquery::models::aggregators::spectrum_agg::ObservedSpectrum;
use timsquery::models::tolerance::MzTolerance;
use timsseek::calibration::{
    Aborted,
    CalibrantInputs,
    CalibrantPick,
    CalibrantSearch,
    Calibrants,
    CalibrationConfig,
    RtLink,
    calibrate,
};
use timsseek::data_sources::reference_library::ReferenceLibrary;
use timsseek::errors::TimsSeekError;
use timsseek::rt_calibration::{
    CalibrationResult,
    MzFitOutcome,
    ScoringCalibration,
};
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
        let (
            Calibrants {
                picks: calibrants,
                shortlist,
                timings: phase1_timings,
            },
            mut calib_dash_state,
        ) = search_calibrants(scorer, &inputs, dump.as_ref());
        if let Some(dump) = dump {
            dump.finish().map_err(|source| TimsSeekError::Io {
                source,
                path: Some(dump_path),
            })?;
        }
        report.phase1_prescore_ms = step
            .finish_with(format_args!(
                "{} calibrants/ {} candidates",
                calibrants.len(),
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

        report.phase1_detail = phase1_timings;

        info!("Phase 2: Calibration...");
        let step = TimedStep::begin_deferred("Phase 2: Calibrate");
        let calibration = calibrate(
            scorer,
            &inputs,
            &calibrants,
            &shortlist,
            &self.config.analysis.tolerance,
        )
        .with_rt_axis(library.geometry().rt_axis());
        report.phase2_calibration_ms = step
            .finish_with(format_args!(
                "{} fit points → {} path nodes",
                calibration.state().fit_points().len(),
                calibration.ridge_width_summary().map_or(0, |s| s.n_columns),
            ))
            .as_millis() as u64;
        alloc_track::snap!("Phase 2: Calibrate");
        mem_log::log_phase("calibrate", library, Some(&scorer.index), Candidates::None);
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
        let peak = calibration.peak_tolerance();
        println!(
            "  MS1 m/z: {}   MS2 m/z: {}   mobility: {}   RT fit: {}",
            mz_fit_summary(&peak.ms1, fits.map(|f| f.ms1)),
            mz_fit_summary(&peak.ms2, fits.map(|f| f.ms2)),
            if let Some(widths) = calibration.mobility_summary() {
                let values = widths
                    .iter()
                    .map(|(z, half, n)| format!("{z}+ ±{half:.5} (n={n})"))
                    .collect::<Vec<_>>()
                    .join(", ");
                format!("MS2 1/K0 (inverse-charge log width, {values})")
            } else if scorer.index.mobility_kind().is_scoreable() {
                format!("run-wide fallback {:?}", peak.mobility)
            } else {
                "disabled (no searchable axis)".to_owned()
            },
            calibration.has_rt_calibration()
        );

        let calibration_path = output_dir.join("calibration.json");
        let (rt_min_seconds, rt_max_seconds) = scorer.acquisition_rt_range_seconds();
        match calibration.save_json(
            [rt_min_seconds, rt_max_seconds],
            calibration_library.len(),
            &calibration_path,
        ) {
            Ok(()) => info!("Saved calibration to {:?}", calibration_path),
            Err(error) => warn!("Failed to save calibration: {}", error),
        }
        calib_dash_hook::show_final(&mut calib_dash_state, &calibration);
        Ok(calibration.into_scoring())
    }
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

/// Calibrant search with a progress bar and the calibration dashboard, which
/// sees the merged calibrants after every batch and may abort the run there
/// (exit 130).
#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
fn search_calibrants<I: ScorerQueriable>(
    scorer: &Scorer<I>,
    inputs: &CalibrantInputs<'_>,
    dump: Option<&Phase1Dump>,
) -> (Calibrants, calib_dash_hook::Dash) {
    let search = CalibrantSearch::new(scorer, inputs, dump);
    let n_batches = search.n_batches();
    let pb = make_progress_bar(n_batches as u64, "Phase 1");
    let mut dash = calib_dash_hook::attach(n_batches, inputs.config);
    let selected = search.run(&mut |batch, calibrants| {
        pb.inc(1);
        calib_dash_hook::on_batch(&mut dash, batch, calibrants.iter())
    });
    let calibrants = match selected {
        Ok(calibrants) => calibrants,
        Err(Aborted { batch }) => {
            warn!("calibration dashboard aborted Phase 1 at chunk {batch}; exiting");
            std::process::exit(130);
        }
    };
    // A convergence stop leaves the bar where it stopped.
    if pb.position() == n_batches as u64 {
        pb.finish_using_style();
    }
    calib_dash_hook::finish(&mut dash);
    (calibrants, dash)
}

/// Feature-gated dashboard hooks with no-op defaults.
mod calib_dash_hook {
    use super::{
        CalibrantPick,
        CalibrationConfig,
        CalibrationResult,
    };
    use std::ops::ControlFlow;

    pub use arm::*;

    #[cfg(feature = "calib-dashboard")]
    mod arm {
        use super::{
            CalibrantPick,
            CalibrationConfig,
            CalibrationResult,
            ControlFlow,
        };
        use std::hash::{
            DefaultHasher,
            Hash,
            Hasher,
        };
        use std::io::IsTerminal;
        use timsquery::models::FlatIdx;

        // Dashboard-private identity for frame-to-frame visualization. Never
        // leaves this optional module or participates in search decisions.
        fn identity_hash(slot: FlatIdx) -> u64 {
            let mut hasher = DefaultHasher::new();
            slot.hash(&mut hasher);
            hasher.finish()
        }

        /// The dashboard for a whole run. Stays `None` inside unless
        /// `TIMSSEEK_CALIB_DASHBOARD` asks for it, so an ordinary run of a
        /// dashboard-enabled binary allocates nothing -- and neither does
        /// anything else in this module that keys off it.
        pub struct Dash {
            inner: Option<calib_dash::CalibDash>,
        }

        fn dashboard_requested() -> bool {
            let Some(raw) = std::env::var_os("TIMSSEEK_CALIB_DASHBOARD") else {
                return false;
            };
            match raw.to_string_lossy().trim().to_ascii_lowercase().as_str() {
                "" => false,
                "1" | "true" | "yes" => true,
                _ => {
                    tracing::warn!(
                        value = ?raw,
                        "TIMSSEEK_CALIB_DASHBOARD is not one of 1/true/yes; leaving the \
                         calibration dashboard off"
                    );
                    false
                }
            }
        }

        /// `n_chunks` is the chunk count of the library Phase 1 actually
        /// walks, which under `--calib-lib` is not the library the rest of the
        /// pipeline scores.
        pub fn attach(n_chunks: usize, config: &CalibrationConfig) -> Dash {
            let inner = dashboard_requested().then(|| {
                if !std::io::stdout().is_terminal() {
                    tracing::warn!(
                        "TIMSSEEK_CALIB_DASHBOARD is set but stdout is not a terminal; the \
                         dashboard will skip every pause and Phase 1 will run unattended"
                    );
                }
                let budget_bytes = match std::env::var_os("CALIB_DASH_FRAME_BUDGET_MB") {
                    None => calib_dash::DEFAULT_RUN_BUDGET_BYTES,
                    Some(raw) => match raw
                        .to_str()
                        .and_then(|v| v.parse::<usize>().ok())
                        .filter(|mb| *mb > 0)
                    {
                        Some(mb) => mb.saturating_mul(1024 * 1024),
                        None => {
                            tracing::warn!(
                                value = ?raw,
                                "CALIB_DASH_FRAME_BUDGET_MB is not a positive whole number \
                                 of megabytes; falling back to the default budget"
                            );
                            calib_dash::DEFAULT_RUN_BUDGET_BYTES
                        }
                    },
                };
                calib_dash::CalibDash::new(
                    n_chunks,
                    config.n_calibrants,
                    config.grid_size,
                    config.dp_lookback,
                    budget_bytes,
                )
            });
            Dash { inner }
        }

        /// Breaks on `Ctrl-C` at a pause, and the caller exits: raw mode
        /// swallows `SIGINT`, and returning to the pipeline would only run
        /// Phases 2 and 3 against a truncated calibrant top-N set.
        pub fn on_batch<'a>(
            dash: &mut Dash,
            chunk: usize,
            calibrants: impl Iterator<Item = &'a CalibrantPick>,
        ) -> ControlFlow<()> {
            let Some(d) = dash.inner.as_mut() else {
                return ControlFlow::Continue(());
            };
            let flow = d.on_batch(
                chunk,
                calibrants.filter(|c| c.library_rt.0.is_finite()).map(|c| {
                    calib_dash::CalibrantPoint {
                        library_rt: c.library_rt.0 as f64,
                        observed_rt: c.apex_rt.0 as f64,
                        identity: identity_hash(c.flat),
                    }
                }),
            );
            if matches!(flow, calib_dash::Flow::Abort) {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        }

        pub fn finish(dash: &mut Dash) {
            if let Some(d) = dash.inner.as_mut() {
                d.finish();
            }
        }

        /// Wires the Phase 2 fit into the Tolerances tab, then pauses so the
        /// tabs and the batch scrubber are reachable before Phase 3 starts.
        pub fn show_final(dash: &mut Dash, calibration: &CalibrationResult) {
            let Some(d) = dash.inner.as_mut() else {
                return;
            };
            let peak = calibration.peak_tolerance();
            let (
                timsquery::models::tolerance::MzTolerance::Ppm(ms1_mz),
                timsquery::models::tolerance::MzTolerance::Ppm(ms2_mz),
            ) = (&peak.ms1, &peak.ms2)
            else {
                return;
            };
            let mobility = if let Some(widths) = calibration.mobility_summary() {
                calib_dash::MobilityWindow::Fitted(
                    widths.into_iter().map(|(z, half, _)| (z, half)).collect(),
                )
            } else if let timsquery::models::tolerance::MobilityTolerance::Pct((lo, hi)) =
                &peak.mobility
            {
                calib_dash::MobilityWindow::Percent((-f64::from(*lo), f64::from(*hi)))
            } else {
                return;
            };
            if !calibration.has_rt_calibration() {
                return;
            }
            let rt_tolerance_seconds = calibration.rt_tolerance_minutes() as f64 * 60.0;
            d.show_final(
                calib_dash::FitRecording::from_state(calibration.state()),
                calib_dash::ToleranceSummary {
                    ms1_mz_ppm: (-ms1_mz.0, ms1_mz.1),
                    ms2_mz_ppm: (-ms2_mz.0, ms2_mz.1),
                    mobility,
                    rt_seconds: rt_tolerance_seconds,
                    n_calibrants: calibration.errors().rt_seconds.n,
                },
            );
            d.present();
        }
    }

    #[cfg(not(feature = "calib-dashboard"))]
    mod arm {
        use super::{
            CalibrantPick,
            CalibrationConfig,
            CalibrationResult,
            ControlFlow,
        };

        pub struct Dash;

        pub fn attach(_n_chunks: usize, _config: &CalibrationConfig) -> Dash {
            Dash
        }

        pub fn on_batch<'a>(
            _dash: &mut Dash,
            _chunk: usize,
            _calibrants: impl Iterator<Item = &'a CalibrantPick>,
        ) -> ControlFlow<()> {
            ControlFlow::Continue(())
        }

        pub fn finish(_dash: &mut Dash) {}

        pub fn show_final(_dash: &mut Dash, _calibration: &CalibrationResult) {}
    }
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
