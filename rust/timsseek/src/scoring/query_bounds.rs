//! Where to look: the RT window and peak tolerances every scoring query uses.
//!
//! [`QueryBounds`] is the one owner of these inputs. A calibrated search takes
//! them from its [`Calibration`](crate::calibration::Calibration); calibrant
//! search and a decoy-free (raw) search use [`QueryBounds::broad`].

use super::skip::SkipReason;
use crate::calibration::MobilityFit;
use rt_calibration::{
    LibraryRT,
    NoCurve,
    ObservedRTSeconds,
    OutsideCurve,
    RtFit,
};
use timscentroid::MobilityAxis;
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
    ResolvedMobility,
    ResolvedRt,
    RtSelection,
    Tolerance,
};

/// Refined mobility window, ±%, once calibration measured mobility.
const REFINED_MOBILITY_PCT: f32 = 3.0;

/// Where a query is extracted: its RT window and peak tolerances.
pub struct QueryBounds {
    rt: RtFit,
    mobility: MobilityFit,
    peak: PeakTolerance,
    /// Around the observed mobility, for the at-apex re-queries.
    refined_mobility: MobilityTolerance,
    /// `None` when the acquisition's RT range does not resolve.
    full_run: Option<ResolvedRt>,
}

impl QueryBounds {
    /// Full-run RT and `tolerance`'s peak windows, unrefined. Its RT component
    /// is never read: the full run needs none, and the at-apex window has its
    /// own.
    #[must_use]
    pub fn broad(
        tolerance: &Tolerance,
        run_mobility: MobilityAxis,
        cycles: &CycleToRTMapping<MS1CycleIndex>,
    ) -> Self {
        let mobility = MobilityFit::before_calibration(run_mobility, &tolerance.mobility);
        Self::whole_run(mobility, tolerance, cycles)
    }

    pub(crate) fn whole_run(
        mobility: MobilityFit,
        tolerance: &Tolerance,
        cycles: &CycleToRTMapping<MS1CycleIndex>,
    ) -> Self {
        let rt = RtFit::WholeRun {
            reason: NoCurve::NotCalibrated,
        };
        Self::new(rt, mobility, tolerance.peak_tolerance(), cycles)
    }

    /// Measured mobility narrows the refined window to ±[`REFINED_MOBILITY_PCT`].
    pub(crate) fn new(
        rt: RtFit,
        mobility: MobilityFit,
        peak: PeakTolerance,
        cycles: &CycleToRTMapping<MS1CycleIndex>,
    ) -> Self {
        let refined_mobility = if mobility.is_measured() {
            MobilityTolerance::Pct((REFINED_MOBILITY_PCT, REFINED_MOBILITY_PCT))
        } else {
            mobility.window().clone()
        };
        let full_run =
            ResolvedRt::from_mapping(RtSelection::FullRun, &RtTolerance::Unrestricted, cycles).ok();
        Self {
            rt,
            mobility,
            peak,
            refined_mobility,
            full_run,
        }
    }

    pub(crate) fn mobility(&self) -> &MobilityFit {
        &self.mobility
    }

    /// Where the primary extraction of `query` is in mobility.
    pub(crate) fn primary_mobility(&self, query: &impl timsquery::Target) -> ResolvedMobility {
        self.mobility.primary(query)
    }

    /// Where the at-apex re-queries are, once the primary one saw `observed`.
    pub(crate) fn refined_mobility(&self, observed: Option<f32>) -> ResolvedMobility {
        ResolvedMobility::resolve(observed, &self.refined_mobility)
    }

    /// The primary extraction window for a query at `library_rt`.
    ///
    /// With a curve and a library RT, the curve's window, clipped to the
    /// acquisition; otherwise the full run. The window's [`ResolvedRt::center`]
    /// is `Some` exactly on the curve path.
    ///
    /// # Errors
    ///
    /// [`SkipReason::RetentionTimeOutOfBounds`] when the window misses the
    /// acquisition, or the full run does not resolve.
    pub fn primary(&self, library_rt: Option<LibraryRT<f32>>) -> Result<ResolvedRt, SkipReason> {
        let full_run = self.full_run.ok_or(SkipReason::RetentionTimeOutOfBounds)?;
        let (Some(curve), Some(library_rt)) = (self.rt.curve(), library_rt) else {
            return Ok(full_run);
        };
        let window = match curve.window(LibraryRT(f64::from(library_rt.0))) {
            Ok(window) => window,
            // However far past the end; outside the acquisition it is skipped.
            Err(OutsideCurve {
                window,
                seconds_past_end: _,
            }) => window,
        };
        let minutes = (window.half_width_seconds / 60.0) as f32;
        let resolved = ResolvedRt::resolve(
            RtSelection::Centered(ObservedRTSeconds(window.center_seconds as f32)),
            &RtTolerance::Minutes((minutes, minutes)),
            full_run.bounds(),
        )
        .map_err(|_| SkipReason::RetentionTimeOutOfBounds)?;
        assert!(resolved.center().is_some());
        Ok(resolved)
    }

    /// `observed` on the library's RT axis; `None` without a curve.
    pub(crate) fn library_rt_at(&self, observed: ObservedRTSeconds<f32>) -> Option<LibraryRT<f32>> {
        let observed = ObservedRTSeconds(f64::from(observed.0));
        let curve = self.rt.curve()?;
        Some(LibraryRT(curve.library_rt_at(observed).0 as f32))
    }

    pub(crate) fn has_rt_curve(&self) -> bool {
        self.rt.curve().is_some()
    }

    /// The m/z and quadrupole tolerances of every query.
    #[must_use]
    pub fn peak(&self) -> &PeakTolerance {
        &self.peak
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rt_calibration::RtCurve;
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

    /// Observed = 100 s + 2 * library RT over library RT 0..390, ± 1 min at its
    /// start and ± 2 min at its end.
    fn curve() -> RtFit {
        RtFit::Curve(RtCurve::new(vec![0.0, 390.0], vec![100.0, 880.0], vec![60.0, 120.0]).unwrap())
    }

    fn unmeasured() -> MobilityFit {
        MobilityFit::Configured {
            window: configured().mobility,
        }
    }

    fn calibrated(mobility: MobilityFit) -> QueryBounds {
        QueryBounds::new(curve(), mobility, configured().peak_tolerance(), &cycles())
    }

    fn seconds(rt: ResolvedRt) -> (f32, f32) {
        let bounds = rt.bounds();
        (bounds.start().0, bounds.end().0)
    }

    #[test]
    fn the_window_is_the_curves_clipped_to_the_acquisition() {
        let bounds = calibrated(unmeasured());
        let window = |library_rt| {
            let rt = bounds.primary(Some(LibraryRT(library_rt))).unwrap();
            let (start, end) = seconds(rt);
            [rt.center().unwrap().0, start, end].map(f32::round)
        };
        assert_eq!(window(195.0), [490.0, 400.0, 580.0]);
        assert_eq!(window(0.0), [100.0, 60.0, 160.0]);
        // Past the end the window keeps the end's width while it touches the run.
        assert_eq!(window(-15.0), [70.0, 60.0, 130.0]);
        assert_eq!(window(420.0), [940.0, 820.0, 900.0]);
        assert_eq!(
            bounds.primary(Some(LibraryRT(-1000.0))).unwrap_err(),
            SkipReason::RetentionTimeOutOfBounds
        );
        assert_eq!(
            bounds.library_rt_at(ObservedRTSeconds(490.0)),
            Some(LibraryRT(195.0))
        );
        // Without a library RT nothing places it.
        assert_eq!(seconds(bounds.primary(None).unwrap()), (60.0, 900.0));
    }

    #[test]
    fn unresolvable_full_run_rejects_every_primary_window() {
        // Cycle RTs that run backwards give no acquisition range.
        let backwards = CycleToRTMapping::new(vec![900_000, 60_000]);
        let peak = configured().peak_tolerance();
        let broad = QueryBounds::broad(&configured(), MobilityAxis::Ook0, &backwards);
        let curve = QueryBounds::new(curve(), unmeasured(), peak, &backwards);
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
        let bounds = QueryBounds::broad(&configured(), MobilityAxis::Ook0, &cycles());
        for library_rt in [None, Some(LibraryRT(200.0)), Some(LibraryRT(-1000.0))] {
            let rt = bounds.primary(library_rt).unwrap();
            assert!(rt.center().is_none());
            assert_eq!(seconds(rt), (60.0, 900.0));
        }
        assert_eq!(bounds.library_rt_at(ObservedRTSeconds(490.0)), None);
        assert_eq!(bounds.peak(), &configured().peak_tolerance());
        assert_eq!(bounds.refined_mobility, configured().mobility);
    }

    #[test]
    fn measured_mobility_narrows_the_refined_window() {
        let refined = MobilityTolerance::Pct((3.0, 3.0));
        let run_wide = MobilityFit::RunWide {
            window: MobilityTolerance::Pct((4.0, 5.0)),
        };
        assert_eq!(calibrated(run_wide).refined_mobility, refined);
        assert_eq!(calibrated(MobilityFit::at(1.0)).refined_mobility, refined);
        assert_eq!(
            calibrated(unmeasured()).refined_mobility,
            configured().mobility
        );
    }
}
