//! Where to look: the RT window and peak tolerances every scoring query uses.
//!
//! [`QueryBounds`] is the one owner of these inputs. A calibrated search holds
//! the bounds its [`CalibrationResult`](crate::rt_calibration::CalibrationResult)
//! measured; calibrant search, the fallback after a failed calibration and a
//! decoy-free (raw) search use [`QueryBounds::broad`].

use super::skip::SkipReason;
use calibrt::{
    CalibRtError,
    CalibrationState,
    LibraryRT,
    ObservedRTSeconds,
    RidgeMeasurement,
    ridge_half_width_interp,
};
use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
};
use timsquery::models::tolerance::{
    MobilityTolerance,
    RtTolerance,
};
use timsquery::{
    PeakTolerance,
    ResolvedRt,
    RtSelection,
    Tolerance,
};

/// Refined mobility window, ±%, once calibration measured mobility.
const REFINED_MOBILITY_PCT: f32 = 3.0;

/// Where a query is extracted: its RT window and peak tolerances.
///
/// Holds, once each: the RT map (full run, or a fitted curve with its ridge),
/// the effective peak tolerance (calibrated where measured, else configured),
/// the refined peak tolerance of the at-apex re-queries, and the full-run
/// window (`None` when the acquisition's RT range does not resolve).
pub struct QueryBounds {
    mobility_fit: Option<crate::mobility_fit::Fit>,
    curve: Option<RtCurve>,
    peak: PeakTolerance,
    refined: PeakTolerance,
    full_run: Option<ResolvedRt>,
}

/// A fitted RT curve and the per-query window rule around it.
pub(crate) struct RtCurve {
    /// Holds a curve; its ridge widths set the window where measured.
    pub(crate) grid: CalibrationState,
    /// Window half-width, in minutes, where the grid measured no ridge.
    pub(crate) uniform_minutes: f32,
    /// Floor on a ridge-derived window half-width, in minutes.
    pub(crate) floor_minutes: f32,
}

/// The RT windows the search uses at the nodes of a fitted curve, before
/// clipping to the acquisition: entry `i` of every column belongs to one node.
#[derive(Debug, Clone, serde::Serialize)]
pub struct RtWindows {
    pub library_rt: Vec<f64>,
    pub center_seconds: Vec<f64>,
    pub half_width_seconds: Vec<f64>,
}

impl QueryBounds {
    /// Full-run RT and `tolerance`'s peak windows, unrefined. Its RT component
    /// is never read: the full run needs none, and the at-apex window has its
    /// own.
    #[must_use]
    pub fn broad(tolerance: &Tolerance, cycles: &CycleToRTMapping<MS1CycleIndex>) -> Self {
        Self::measured(None, tolerance.peak_tolerance(), false, cycles)
    }

    /// `mobility_measured` narrows the refined mobility window to
    /// ±[`REFINED_MOBILITY_PCT`]; otherwise the refined queries keep `peak`.
    pub(crate) fn measured(
        curve: Option<RtCurve>,
        peak: PeakTolerance,
        mobility_measured: bool,
        cycles: &CycleToRTMapping<MS1CycleIndex>,
    ) -> Self {
        if let Some(curve) = &curve {
            assert!(curve.grid.curve().is_some(), "an RT map holds a curve");
            assert!(curve.uniform_minutes.is_finite());
            assert!(curve.floor_minutes.is_finite());
        }
        let refined = if mobility_measured {
            PeakTolerance {
                mobility: MobilityTolerance::Pct((REFINED_MOBILITY_PCT, REFINED_MOBILITY_PCT)),
                ..peak.clone()
            }
        } else {
            peak.clone()
        };
        let full_run =
            ResolvedRt::from_mapping(RtSelection::FullRun, &RtTolerance::Unrestricted, cycles).ok();
        Self {
            mobility_fit: None,
            curve,
            peak,
            refined,
            full_run,
        }
    }

    pub(crate) fn install_mobility(&mut self, model: crate::mobility_fit::Fit) {
        self.mobility_fit = Some(model);
        self.refined.mobility =
            MobilityTolerance::Pct((REFINED_MOBILITY_PCT, REFINED_MOBILITY_PCT));
    }

    pub(crate) fn mobility_fit(&self) -> Option<&crate::mobility_fit::Fit> {
        self.mobility_fit.as_ref()
    }

    /// Resolve the mobility center and its tolerance together, so an absolute
    /// half-width cannot accidentally be applied around a library prediction.
    pub(crate) fn primary_peak(&self, query: &impl timsquery::Target) -> (f32, PeakTolerance) {
        crate::mobility_fit::primary(self.mobility_fit(), self.peak(), query)
    }

    /// The primary extraction window for a query at `library_rt`.
    ///
    /// With a curve and a library RT, the predicted RT (extrapolated past the
    /// curve's ends) centers a window clipped to the acquisition; otherwise the
    /// full run. The window's [`ResolvedRt::center`] is `Some` exactly on the
    /// curve path.
    ///
    /// # Errors
    ///
    /// [`SkipReason::RetentionTimeOutOfBounds`] when the curve cannot predict,
    /// the window misses the acquisition, or the full run does not resolve.
    pub fn primary(&self, library_rt: Option<LibraryRT<f32>>) -> Result<ResolvedRt, SkipReason> {
        let full_run = self.full_run.ok_or(SkipReason::RetentionTimeOutOfBounds)?;
        let (Some(curve), Some(library_rt)) = (&self.curve, library_rt) else {
            return Ok(full_run);
        };
        let observed = curve
            .predict(library_rt)
            .map_err(|_| SkipReason::RetentionTimeOutOfBounds)?;
        let minutes = curve.window_minutes(library_rt);
        let window = ResolvedRt::resolve(
            RtSelection::Centered(observed),
            &RtTolerance::Minutes((minutes, minutes)),
            full_run.bounds(),
        )
        .map_err(|_| SkipReason::RetentionTimeOutOfBounds)?;
        assert!(window.center().is_some());
        Ok(window)
    }

    /// Run-wide peak tolerance. For a fitted mobility model the mobility
    /// component is the fallback, and primary queries use `primary_peak`.
    #[must_use]
    pub fn peak(&self) -> &PeakTolerance {
        &self.peak
    }

    /// Peak tolerance of the refined and isotope re-queries.
    #[must_use]
    pub fn refined(&self) -> &PeakTolerance {
        &self.refined
    }

    /// The fitted curve and its window rule, when the RT map is a curve.
    pub(crate) fn rt_curve(&self) -> Option<&RtCurve> {
        self.curve.as_ref()
    }
}

impl RtCurve {
    /// The curve's observed RT for `library_rt`; past either end of the curve,
    /// its extrapolation.
    fn predict(&self, library_rt: LibraryRT<f32>) -> Result<ObservedRTSeconds<f32>, CalibRtError> {
        let curve = self.grid.curve().expect("an RT map holds a curve");
        match curve.predict(LibraryRT(f64::from(library_rt.0))) {
            Ok(rt) => Ok(ObservedRTSeconds(rt.0 as f32)),
            // calibrt reports its extrapolated observed value in this variant.
            Err(CalibRtError::OutOfBounds(seconds)) => Ok(ObservedRTSeconds(seconds as f32)),
            Err(err) => Err(err),
        }
    }

    pub(crate) fn windows(&self) -> RtWindows {
        let nodes = self.grid.curve().expect("an RT map holds a curve").points();
        let half_width = |library: f64| {
            let minutes = self.window_minutes(LibraryRT(library as f32));
            f64::from(minutes) * 60.0
        };
        RtWindows {
            library_rt: nodes.iter().map(|node| node.library).collect(),
            center_seconds: nodes.iter().map(|node| node.observed).collect(),
            half_width_seconds: nodes.iter().map(|node| half_width(node.library)).collect(),
        }
    }

    fn window_minutes(&self, library_rt: LibraryRT<f32>) -> f32 {
        rt_window_minutes(
            self.grid.ridge_widths(),
            library_rt,
            self.floor_minutes,
            self.uniform_minutes,
        )
    }
}

/// Window half-width, in minutes, at `library_rt`: the interpolated ridge
/// half-width floored at `floor_minutes`, or `uniform_minutes` without ridge
/// measurements.
fn rt_window_minutes(
    ridge: &[RidgeMeasurement],
    library_rt: LibraryRT<f32>,
    floor_minutes: f32,
    uniform_minutes: f32,
) -> f32 {
    match ridge_half_width_interp(ridge, f64::from(library_rt.0)) {
        Some(half_width_seconds) => ((half_width_seconds / 60.0) as f32).max(floor_minutes),
        None => uniform_minutes,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use timsquery::models::tolerance::{
        MzTolerance,
        QuadTolerance,
    };

    const ACQUISITION_MS: (u32, u32) = (60_000, 900_000);

    fn cycles() -> CycleToRTMapping<MS1CycleIndex> {
        CycleToRTMapping::new(vec![ACQUISITION_MS.0, 480_000, ACQUISITION_MS.1])
    }

    fn configured() -> Tolerance {
        Tolerance {
            ms1: MzTolerance::Ppm((15.0, 15.0)),
            ms2: MzTolerance::Ppm((20.0, 25.0)),
            rt: RtTolerance::Minutes((1.0, 2.0)),
            mobility: MobilityTolerance::Pct((6.0, 7.0)),
            quad: QuadTolerance::Absolute((0.1, 0.1)),
        }
    }

    /// Observed = 100 s + 2 * library RT over library RT 0..390, with ridge
    /// widths measured along it.
    fn fitted_grid() -> CalibrationState {
        let mut grid = CalibrationState::deferred(16, 4).unwrap();
        grid.refit(
            16,
            (0..40).map(|i| {
                let library = f64::from(i) * 10.0;
                (library, 100.0 + 2.0 * library)
            }),
        )
        .unwrap();
        assert!(!grid.ridge_widths().is_empty());
        grid
    }

    fn calibrated(floor_minutes: f32) -> QueryBounds {
        QueryBounds::measured(
            Some(RtCurve {
                grid: fitted_grid(),
                uniform_minutes: 1.25,
                floor_minutes,
            }),
            configured().peak_tolerance(),
            true,
            &cycles(),
        )
    }

    fn seconds(rt: ResolvedRt) -> (f32, f32) {
        let bounds = rt.bounds();
        (bounds.start().0, bounds.end().0)
    }

    #[test]
    fn non_default_rt_floor_bounds_a_narrow_ridge_window() {
        let max_ridge_minutes = fitted_grid()
            .ridge_widths()
            .iter()
            .map(|ridge| ridge.half_width / 60.0)
            .fold(0.0, f64::max) as f32;
        let floor = max_ridge_minutes + 2.0;
        let rt = calibrated(floor).primary(Some(LibraryRT(200.0))).unwrap();
        let center = rt.center().unwrap().0;
        assert!((center - 500.0).abs() < 1.0, "center={center}");
        let (lo, hi) = seconds(rt);
        let expected_lo = (center / 60.0 - floor) * 60.0;
        let expected_hi = (center / 60.0 + floor) * 60.0;
        assert_eq!((lo, hi), (expected_lo, expected_hi));

        // A floor below every ridge width leaves the ridge window narrower.
        let ridge = calibrated(0.0).primary(Some(LibraryRT(200.0))).unwrap();
        assert!(seconds(ridge).1 - seconds(ridge).0 < hi - lo);
    }

    #[test]
    fn written_windows_are_the_ones_queries_get() {
        for floor_minutes in [0.0, 2.0] {
            let bounds = calibrated(floor_minutes);
            let windows = bounds.rt_curve().unwrap().windows();
            assert!(windows.library_rt.len() >= 2);
            for (i, &library) in windows.library_rt.iter().enumerate() {
                let rt = bounds.primary(Some(LibraryRT(library as f32))).unwrap();
                let (start, end) = (ACQUISITION_MS.0 as f64 / 1e3, ACQUISITION_MS.1 as f64 / 1e3);
                let (center, half) = (windows.center_seconds[i], windows.half_width_seconds[i]);
                let (low, high) = seconds(rt);
                assert!((f64::from(low) - (center - half).max(start)).abs() < 0.01);
                assert!((f64::from(high) - (center + half).min(end)).abs() < 0.01);
            }
        }
    }

    #[test]
    fn missing_ridge_width_takes_the_uniform_window() {
        assert_eq!(rt_window_minutes(&[], LibraryRT(200.0), 9.0, 1.25), 1.25);
        let ridge = [RidgeMeasurement {
            library: LibraryRT(100.0),
            library_bounds: (90.0, 110.0),
            half_width: 30.0,
            ridge_weight: 1.0,
            column_weight: 1.0,
        }];
        assert_eq!(rt_window_minutes(&ridge, LibraryRT(200.0), 0.1, 1.25), 0.5);
        assert_eq!(rt_window_minutes(&ridge, LibraryRT(200.0), 2.0, 1.25), 2.0);
    }

    #[test]
    fn extrapolation_that_still_intersects_the_acquisition_resolves_clipped() {
        let bounds = calibrated(2.0);
        // Library RT -30 extrapolates to observed 40 s, before the 60 s start;
        // the ±2 min window still reaches into the run.
        let rt = bounds.primary(Some(LibraryRT(-30.0))).unwrap();
        let center = rt.center().unwrap().0;
        assert!(center < 60.0, "center={center}");
        let (lo, hi) = seconds(rt);
        assert_eq!(lo, 60.0);
        assert_eq!(hi, (center / 60.0 + 2.0) * 60.0);
        // Far enough out, the window misses the run.
        assert_eq!(
            bounds.primary(Some(LibraryRT(-1000.0))).unwrap_err(),
            SkipReason::RetentionTimeOutOfBounds
        );
    }

    #[test]
    fn unresolvable_full_run_rejects_every_primary_window() {
        // Cycle RTs that run backwards give no acquisition range.
        let backwards = CycleToRTMapping::new(vec![900_000, 60_000]);
        let broad = QueryBounds::broad(&configured(), &backwards);
        let curve = QueryBounds::measured(
            Some(RtCurve {
                grid: fitted_grid(),
                uniform_minutes: 1.25,
                floor_minutes: 0.5,
            }),
            configured().peak_tolerance(),
            false,
            &backwards,
        );
        for bounds in [&broad, &curve] {
            for library_rt in [None, Some(LibraryRT(200.0))] {
                assert_eq!(
                    bounds.primary(library_rt).unwrap_err(),
                    SkipReason::RetentionTimeOutOfBounds
                );
            }
        }
    }

    #[test]
    fn raw_search_scores_the_full_run_with_configured_tolerances() {
        let bounds = QueryBounds::broad(&configured(), &cycles());
        for library_rt in [None, Some(LibraryRT(200.0)), Some(LibraryRT(-1000.0))] {
            let rt = bounds.primary(library_rt).unwrap();
            assert!(rt.center().is_none());
            assert_eq!(seconds(rt), (60.0, 900.0));
        }
        assert_eq!(bounds.peak(), &configured().peak_tolerance());
        assert_eq!(bounds.refined(), bounds.peak());
    }

    #[test]
    fn mobility_measurements_narrow_only_the_refined_mobility() {
        let with = calibrated(0.5);
        let without = QueryBounds::measured(
            Some(RtCurve {
                grid: fitted_grid(),
                uniform_minutes: 1.25,
                floor_minutes: 0.5,
            }),
            configured().peak_tolerance(),
            false,
            &cycles(),
        );
        assert_eq!(with.peak(), without.peak());
        for library_rt in [None, Some(LibraryRT(-30.0)), Some(LibraryRT(200.0))] {
            let (a, b) = (
                with.primary(library_rt).unwrap(),
                without.primary(library_rt).unwrap(),
            );
            assert_eq!(seconds(a), seconds(b));
            assert_eq!(a.center().map(|c| c.0), b.center().map(|c| c.0));
        }
        assert_eq!(without.refined(), without.peak());
        assert_eq!(
            with.refined(),
            &PeakTolerance {
                mobility: MobilityTolerance::Pct((3.0, 3.0)),
                ..configured().peak_tolerance()
            }
        );
    }
}
