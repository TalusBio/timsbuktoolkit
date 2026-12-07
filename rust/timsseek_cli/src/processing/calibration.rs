//! The CLI side of calibrant search: the progress bar and the dev-only
//! calibration dashboard, fed by the selection driver's per-batch observer
//! (`timsseek::calibration`), and the RT-scale check of a `--calib-lib`.

use timsseek::ScorerQueriable;
use timsseek::calibration::{
    Aborted,
    CalibrantInputs,
    CalibrantPick,
    CalibrantSearch,
    Calibrants,
    CalibrationConfig,
};
use timsseek::data_sources::reference_library::ReferenceLibrary;
use timsseek::rt_calibration::CalibrationResult;
use timsseek::scoring::phase1_dump::Phase1Dump;
use timsseek::scoring::pipeline::Scorer;
use timsseek::scoring::timings::make_progress_bar;
use tracing::{
    info,
    warn,
};

/// Calibrant search with a progress bar and the calibration dashboard, which
/// sees the merged calibrants after every batch and may abort the run there
/// (exit 130).
#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
pub(super) fn search_calibrants<I: ScorerQueriable>(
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
        #[cfg(test)]
        frame_capture::record(batch, calibrants.iter());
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

/// Test-only record of the frames [`calib_dash_hook::on_batch`] receives: per
/// batch, the merged calibrants with a finite library RT, best first per
/// top-N set, as `(slot, library RT, observed RT)`.
#[cfg(test)]
pub(super) mod frame_capture {
    use super::CalibrantPick;
    use std::cell::RefCell;
    use timsquery::models::FlatIdx;

    pub type Frame = (usize, Vec<(FlatIdx, f64, f64)>);

    thread_local! {
        static FRAMES: RefCell<Vec<Frame>> = const { RefCell::new(Vec::new()) };
    }

    pub fn record<'a>(chunk: usize, calibrants: impl Iterator<Item = &'a CalibrantPick>) {
        let points = calibrants
            .filter(|c| c.library_rt.0.is_finite())
            .map(|c| (c.flat, c.library_rt.0 as f64, c.apex_rt.0 as f64))
            .collect();
        FRAMES.with(|frames| frames.borrow_mut().push((chunk, points)));
    }

    pub fn take() -> Vec<Frame> {
        FRAMES.with(|frames| std::mem::take(&mut *frames.borrow_mut()))
    }
}

/// Everything the pipeline below needs from the dev-only calibration fit
/// dashboard. `arm` is the only `#[cfg]`ed part: it has a real and a no-op
/// version, exposing the same items with the same signatures. Every call site
/// therefore calls unconditionally and `#[cfg]` stays off the search path.
pub(super) mod calib_dash_hook {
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
            let (
                timsquery::models::tolerance::MzTolerance::Ppm(ms1_mz),
                timsquery::models::tolerance::MzTolerance::Ppm(ms2_mz),
                timsquery::models::tolerance::MobilityTolerance::Pct(mobility),
            ) = (
                calibration.ms1_mz_tolerance(),
                calibration.ms2_mz_tolerance(),
                calibration.mobility_tolerance(),
            )
            else {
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
                    mobility_pct: (-f64::from(mobility.0), f64::from(mobility.1)),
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
pub(super) fn check_rt_scale_compatibility(
    main_lib: &ReferenceLibrary,
    calib_lib: &ReferenceLibrary,
) {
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
