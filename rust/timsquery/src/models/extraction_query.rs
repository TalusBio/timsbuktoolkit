//! Library coordinates never become acquisition coordinates implicitly.
use crate::models::tolerance::{
    MobilityTolerance,
    RtTolerance,
};
use crate::{
    ObservedRTSeconds,
    Target,
    TupleRange,
};
use half::f16;
use serde::Serialize;
use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex,
};
use timscentroid::utils::OptionallyRestricted;

/// The caller must establish acquisition provenance before centering a query.
///
/// ```compile_fail
/// use timsquery::{LibraryRT, RtSelection};
/// let source_seconds = LibraryRT(120.0f32);
/// let selection = RtSelection::Centered(source_seconds);
/// ```
#[derive(Debug, Clone, Copy)]
pub enum RtSelection {
    FullRun,
    Centered(ObservedRTSeconds<f32>),
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct ResolvedRt {
    // Preserve exact cycle boundaries even when RTs round or repeat.
    #[serde(skip)]
    cycles: Option<TupleRange<MS1CycleIndex>>,
    center: Option<ObservedRTSeconds<f32>>,
    bounds: TupleRange<ObservedRTSeconds<f32>>,
}

impl ResolvedRt {
    pub fn resolve(
        selection: RtSelection,
        tolerance: &RtTolerance,
        acquisition: TupleRange<ObservedRTSeconds<f32>>,
    ) -> Result<Self, crate::DataProcessingError> {
        let invalid = || crate::DataProcessingError::InvalidRtQuery;
        let (start, end) = (acquisition.start().0, acquisition.end().0);
        if !start.is_finite() || !end.is_finite() || start < 0.0 || end < start {
            return Err(invalid());
        }
        let RtSelection::Centered(center) = selection else {
            return Ok(Self {
                cycles: None,
                center: None,
                bounds: acquisition,
            });
        };
        if !center.0.is_finite() || center.0 < 0.0 {
            return Err(invalid());
        }
        // Preserve the configured tolerance's minute-domain arithmetic before
        // converting the resolved bounds to acquisition seconds.
        let center_minutes = center.0 / 60.0;
        let (left, right) = match tolerance {
            RtTolerance::Unrestricted => {
                return Ok(Self {
                    cycles: None,
                    center: Some(center),
                    bounds: acquisition,
                });
            }
            RtTolerance::Minutes((lo, hi)) => (*lo, *hi),
            RtTolerance::Pct((lo, hi)) => {
                (center_minutes * lo / 100.0, center_minutes * hi / 100.0)
            }
        };
        if !left.is_finite() || !right.is_finite() || left < 0.0 || right < 0.0 {
            return Err(invalid());
        }
        let lo = ((center_minutes - left) * 60.0).max(start);
        let hi = ((center_minutes + right) * 60.0).min(end);
        if lo > hi {
            return Err(invalid());
        }
        Ok(Self {
            cycles: None,
            center: Some(center),
            bounds: TupleRange::try_new(ObservedRTSeconds(lo), ObservedRTSeconds(hi))
                .map_err(|_| invalid())?,
        })
    }

    /// The selected cycle and its immediate neighbors, clipped at run edges.
    /// The center and bounds in seconds are reporting metadata.
    ///
    /// # Panics
    /// The apex must belong to this acquisition and cycle times must be ordered.
    pub fn apex_triplet(mapping: &CycleToRTMapping<MS1CycleIndex>, apex: MS1CycleIndex) -> Self {
        assert!(apex.index() < mapping.len());
        let lo = MS1CycleIndex::new(apex.as_u32().saturating_sub(1));
        let hi = if apex.index() + 1 < mapping.len() {
            MS1CycleIndex::new(apex.as_u32() + 1)
        } else {
            apex
        };
        let seconds = |i| {
            let ms = mapping.rt_milis_for_index(&i).expect("bounded cycle");
            ObservedRTSeconds(ms as f32 / 1000.)
        };
        Self {
            cycles: Some(TupleRange::try_new(lo, hi).expect("ordered cycles")),
            center: Some(seconds(apex)),
            bounds: TupleRange::try_new(seconds(lo), seconds(hi)).expect("ordered RTs"),
        }
    }

    /// The window of a collector before its first query.
    pub(crate) fn unset() -> Self {
        let zero = ObservedRTSeconds(0.0);
        Self {
            cycles: None,
            center: None,
            bounds: TupleRange::try_new(zero, zero).expect("ordered RTs"),
        }
    }

    pub fn from_mapping(
        selection: RtSelection,
        tolerance: &RtTolerance,
        mapping: &timscentroid::rt_mapping::CycleToRTMapping<
            timscentroid::rt_mapping::MS1CycleIndex,
        >,
    ) -> Result<Self, crate::DataProcessingError> {
        let (lo, hi) = mapping.range_milis();
        Self::resolve(
            selection,
            tolerance,
            TupleRange::try_new(
                ObservedRTSeconds(lo as f32 / 1000.0),
                ObservedRTSeconds(hi as f32 / 1000.0),
            )
            .map_err(|_| crate::DataProcessingError::InvalidRtQuery)?,
        )
    }

    /// Reporting and prediction metadata.
    pub fn center(&self) -> Option<ObservedRTSeconds<f32>> {
        self.center
    }

    pub fn bounds(&self) -> TupleRange<ObservedRTSeconds<f32>> {
        self.bounds
    }

    /// The same inclusive bounds size the trace and restrict peak visits.
    pub(crate) fn cycle_range(
        &self,
        nearest: impl Fn(u32) -> MS1CycleIndex,
    ) -> TupleRange<MS1CycleIndex> {
        self.cycles.unwrap_or_else(|| {
            let millis = self.range_millis();
            TupleRange::try_new(nearest(millis.start()), nearest(millis.end()))
                .expect("resolved RT bounds are ordered")
        })
    }

    pub fn range_millis(&self) -> TupleRange<u32> {
        self.bounds
            .map_elems(|s| (s.0 * 1000.0) as u32)
            .expect("validated RT bounds")
    }
}

/// Where a query is searched in mobility, in 1/K0 of the run.
#[derive(Debug, Clone, Copy)]
pub struct ResolvedMobility {
    expected: Option<f32>,
    window: OptionallyRestricted<TupleRange<f32>>,
}

impl ResolvedMobility {
    /// `tolerance` around `expected`. The window starts at zero at the lowest: a
    /// tolerance can be wider than its center. Without an `expected` every
    /// mobility is searched.
    ///
    /// # Panics
    /// If `expected` is not a mobility (NaN, infinite, negative).
    pub fn resolve(expected: Option<f32>, tolerance: &MobilityTolerance) -> Self {
        assert!(
            expected.is_none_or(|ook0| ook0.is_finite() && ook0 >= 0.0),
            "expected mobility {expected:?}"
        );
        let around = |ook0: f32, low: f32, high: f32| {
            OptionallyRestricted::Restricted(
                TupleRange::try_new((ook0 - low).max(0.0), ook0 + high)
                    .expect("mobility tolerances are positive"),
            )
        };
        let window = match (expected, tolerance) {
            (None, _) | (Some(_), MobilityTolerance::Unrestricted) => {
                OptionallyRestricted::Unrestricted
            }
            (Some(ook0), &MobilityTolerance::Absolute((low, high))) => around(ook0, low, high),
            (Some(ook0), &MobilityTolerance::Pct((low, high))) => {
                around(ook0, ook0 * (low / 100.0), ook0 * (high / 100.0))
            }
        };
        Self { expected, window }
    }

    /// `tolerance` around the library's mobility, for a run that is not
    /// calibrated.
    pub fn from_library(source: &(impl Target + ?Sized), tolerance: &MobilityTolerance) -> Self {
        Self::resolve(source.mobility_ook0(), tolerance)
    }

    /// The position of a collector before its first query.
    pub(crate) fn unset() -> Self {
        Self::resolve(None, &MobilityTolerance::Unrestricted)
    }

    /// Where the ions are expected, if anything says so. Mobility errors are
    /// relative to it.
    pub fn expected(&self) -> Option<f32> {
        self.expected
    }

    pub fn window(&self) -> OptionallyRestricted<TupleRange<f32>> {
        self.window
    }

    /// The window at the precision peaks are stored in.
    pub fn window_f16(&self) -> OptionallyRestricted<TupleRange<f16>> {
        self.window.map(|window| {
            window
                .map_elems(f16::from_f32)
                .expect("rounding keeps the order")
        })
    }
}

/// Output formats carry the expected mobility alone.
pub(crate) fn serialize_expected_mobility<S: serde::Serializer>(
    mobility: &ResolvedMobility,
    serializer: S,
) -> Result<S::Ok, S::Error> {
    mobility.expected.serialize(serializer)
}

/// Borrows source geometry only during collector construction or reset.
/// Does not implement `Target`: source RT and mobility remain library coordinates.
pub struct ExtractionQuery<'q, T: Target + ?Sized> {
    source: &'q T,
    rt: ResolvedRt,
    mobility: ResolvedMobility,
}

impl<'q, T: Target + ?Sized> ExtractionQuery<'q, T> {
    pub fn new(source: &'q T, rt: ResolvedRt, mobility: ResolvedMobility) -> Self {
        Self {
            source,
            rt,
            mobility,
        }
    }

    pub fn source(&self) -> &'q T {
        self.source
    }

    pub fn rt(&self) -> ResolvedRt {
        self.rt
    }

    pub fn mobility(&self) -> ResolvedMobility {
        self.mobility
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triplet_clips_at_run_edges_and_keeps_exact_cycles() {
        let mapping = CycleToRTMapping::new(vec![0, 110, 110, 2800, 3010]);
        for (i, lo, hi) in [(0, 0, 1), (1, 0, 2), (2, 1, 3), (4, 3, 4)] {
            let rt = ResolvedRt::apex_triplet(&mapping, MS1CycleIndex::new(i));
            let cycles = rt.cycle_range(|_| panic!("exact index must bypass RT lookup"));
            assert_eq!((cycles.start().as_u32(), cycles.end().as_u32()), (lo, hi));
        }
        let single = CycleToRTMapping::new(vec![10]);
        let rt = ResolvedRt::apex_triplet(&single, MS1CycleIndex::new(0));
        assert_eq!(rt.cycles.unwrap().start(), rt.cycles.unwrap().end());
    }

    fn acquisition() -> TupleRange<ObservedRTSeconds<f32>> {
        TupleRange::try_new(ObservedRTSeconds(10.0), ObservedRTSeconds(200.0)).unwrap()
    }

    #[test]
    fn resolves_and_clips_once_on_acquisition_axis() {
        let rt = ResolvedRt::resolve(
            RtSelection::Centered(ObservedRTSeconds(20.0)),
            &RtTolerance::Minutes((0.5, 0.5)),
            acquisition(),
        )
        .unwrap();
        assert_eq!(rt.center(), Some(ObservedRTSeconds(20.0)));
        assert_eq!(
            rt.range_millis(),
            TupleRange::try_new(10_000, 50_000).unwrap()
        );
        let full = ResolvedRt::resolve(
            RtSelection::FullRun,
            &RtTolerance::Minutes((0.01, 0.01)),
            acquisition(),
        )
        .unwrap();
        assert_eq!(full.center(), None);
        assert_eq!(full.bounds(), acquisition());
    }

    #[test]
    fn invalid_center_or_disjoint_window_never_becomes_full_run() {
        for center in [f32::NAN, f32::INFINITY, -1.0] {
            assert!(
                ResolvedRt::resolve(
                    RtSelection::Centered(ObservedRTSeconds(center)),
                    &RtTolerance::Unrestricted,
                    acquisition()
                )
                .is_err()
            );
        }
        assert!(
            ResolvedRt::resolve(
                RtSelection::Centered(ObservedRTSeconds(300.0)),
                &RtTolerance::Minutes((0.1, 0.1)),
                acquisition()
            )
            .is_err()
        );
    }

    #[test]
    fn rejects_invalid_tolerances_and_handles_percentages() {
        for tol in [
            RtTolerance::Minutes((-1.0, 1.0)),
            RtTolerance::Pct((f32::NAN, 1.0)),
        ] {
            assert!(
                ResolvedRt::resolve(
                    RtSelection::Centered(ObservedRTSeconds(100.0)),
                    &tol,
                    acquisition()
                )
                .is_err()
            );
        }
        let rt = ResolvedRt::resolve(
            RtSelection::Centered(ObservedRTSeconds(100.0)),
            &RtTolerance::Pct((10.0, 20.0)),
            acquisition(),
        )
        .unwrap();
        assert_eq!(
            rt.range_millis(),
            TupleRange::try_new(90_000, 120_000).unwrap()
        );
    }

    #[test]
    fn a_mobility_window_wider_than_its_center_starts_at_zero() {
        for tolerance in [
            MobilityTolerance::Absolute((1.2, 1.2)),
            MobilityTolerance::Pct((150.0, 150.0)),
        ] {
            let mobility = ResolvedMobility::resolve(Some(0.8), &tolerance);
            let window = mobility.window_f16().to_option().expect("restricted");
            assert_eq!(window.start(), f16::ZERO);
            assert!(window.end() > f16::from_f32(1.9));
        }
    }

    #[test]
    fn a_library_without_mobility_does_not_restrict_it() {
        use crate::OwnedTarget;
        let tolerance = MobilityTolerance::Pct((3.0, 3.0));
        for placeholder in [f32::NAN, -1.0, 0.0] {
            let target = OwnedTarget::<usize>::builder()
                .id(1)
                .mobility_ook0(placeholder)
                .rt_value(1.0)
                .precursor(400.0, 2)
                .precursor_labels(tinyvec::tiny_vec!(0))
                .fragment_mzs(vec![600.0])
                .fragment_labels(tinyvec::tiny_vec!(0usize))
                .try_build()
                .unwrap();
            let mobility = ResolvedMobility::from_library(&target, &tolerance);
            assert_eq!(mobility.expected(), None);
            assert!(mobility.window().to_option().is_none());
        }
    }

    #[test]
    fn collector_owns_no_source_borrow_and_reset_changes_both_center_and_bounds() {
        use crate::{
            OwnedTarget,
            SpectralCollector,
        };
        let mut collector: SpectralCollector<usize, f32> = {
            let source = OwnedTarget::empty_like();
            let rt = ResolvedRt::resolve(
                RtSelection::FullRun,
                &RtTolerance::Unrestricted,
                acquisition(),
            )
            .unwrap();
            SpectralCollector::new(&ExtractionQuery::new(
                &source,
                rt,
                ResolvedMobility::unset(),
            ))
        };
        let source = OwnedTarget::empty_like();
        let rt = ResolvedRt::resolve(
            RtSelection::Centered(ObservedRTSeconds(100.0)),
            &RtTolerance::Minutes((0.5, 0.5)),
            acquisition(),
        )
        .unwrap();
        let mobility = ResolvedMobility::resolve(Some(0.8), &MobilityTolerance::Pct((3.0, 3.0)));
        collector.reset_with(&ExtractionQuery::new(&source, rt, mobility));
        assert_eq!(collector.mobility.expected(), Some(0.8));
        assert_eq!(collector.rt.center(), Some(ObservedRTSeconds(100.0)));
        assert_eq!(
            collector.rt.range_millis(),
            TupleRange::try_new(70_000, 129_999).unwrap()
        );
    }
}
