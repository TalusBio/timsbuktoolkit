pub mod chromatogram_agg;
pub mod point_agg;
pub mod spectrum_agg;

pub use chromatogram_agg::ChromatogramCollector;
pub use point_agg::PointIntensityAggregator;
pub use spectrum_agg::{
    MzMobilityStatsCollector,
    SpectralCollector,
};

use crate::traits::Target;

/// The most ions of a query that a reused collector takes. Its buffers are
/// allocated for this many once, and a reset with more is a bug in the caller.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IonLimits {
    pub precursors: usize,
    pub fragments: usize,
}

impl IonLimits {
    /// Just enough for `target`.
    pub fn of(target: &impl Target) -> Self {
        Self {
            precursors: target.precursor_count(),
            fragments: target.fragment_count(),
        }
    }

    fn assert_holds(self, target: &impl Target) {
        let Self {
            precursors,
            fragments,
        } = Self::of(target);
        assert!(
            precursors <= self.precursors,
            "{precursors} precursors, {self:?}"
        );
        assert!(
            fragments <= self.fragments,
            "{fragments} fragments, {self:?}"
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::tolerance::RtTolerance;
    use crate::{
        ExtractionQuery,
        ObservedRTSeconds,
        OwnedTarget,
        ResolvedRt,
        RtSelection,
    };
    use timscentroid::rt_mapping::{
        CycleToRTMapping,
        MS1CycleIndex,
    };

    const LIMITS: IonLimits = IonLimits {
        precursors: 3,
        fragments: 40,
    };

    fn target(precursors: i8, fragments: usize) -> OwnedTarget<usize> {
        OwnedTarget::builder()
            .id(1)
            .mobility_ook0(1.0)
            .rt_value(1.0)
            .precursor(500.0, 2)
            .precursor_labels((0..precursors).collect())
            .fragment_labels((0..fragments).collect())
            .fragment_mzs((0..fragments).map(|i| 300.0 + i as f64).collect())
            .try_build()
            .unwrap()
    }

    fn cycles(n: u32) -> CycleToRTMapping<MS1CycleIndex> {
        CycleToRTMapping::new((0..n).map(|i| i * 1000).collect())
    }

    fn whole_run(mapping: &CycleToRTMapping<MS1CycleIndex>) -> ResolvedRt {
        ResolvedRt::from_mapping(RtSelection::FullRun, &RtTolerance::Unrestricted, mapping).unwrap()
    }

    #[test]
    fn a_chromatogram_collector_keeps_its_buffers_up_to_its_limits() {
        let mapping = cycles(50);
        let near = ResolvedRt::from_mapping(
            RtSelection::Centered(ObservedRTSeconds(10.0)),
            &RtTolerance::Minutes((0.05, 0.05)),
            &mapping,
        )
        .unwrap();
        let (small, large) = (target(1, 2), target(3, 40));
        let query = ExtractionQuery::new(&small, near);
        let mut collector =
            ChromatogramCollector::<_, f32>::with_capacity(&query, &mapping, LIMITS, 50).unwrap();
        assert!(collector.num_cycles() < 50);
        let buffers = |c: &ChromatogramCollector<usize, f32>| {
            let row = |a: &crate::MzMajorIntensityArray<_, f32>| a.get_row_idx(0).unwrap().as_ptr();
            (
                c.precursors.mz_order.as_ptr(),
                c.fragments.mz_order.as_ptr(),
                row(&c.fragments),
            )
        };
        let before = buffers(&collector);
        let query = ExtractionQuery::new(&large, whole_run(&mapping));
        collector.try_reset_with(&query, &mapping).unwrap();
        assert_eq!(
            (collector.num_cycles(), collector.fragments.num_ions()),
            (50, 40)
        );
        assert_eq!(buffers(&collector), before);
    }

    #[test]
    #[should_panic(expected = "41 fragments")]
    fn a_reset_with_more_fragments_than_the_limit_is_a_bug() {
        let mapping = cycles(5);
        let (small, large) = (target(1, 2), target(3, 41));
        let query = ExtractionQuery::new(&small, whole_run(&mapping));
        let mut collector =
            ChromatogramCollector::<_, f32>::with_capacity(&query, &mapping, LIMITS, 5).unwrap();
        let query = ExtractionQuery::new(&large, whole_run(&mapping));
        let _ = collector.try_reset_with(&query, &mapping);
    }

    #[test]
    #[should_panic(expected = "50 cycles, max 5")]
    fn a_reset_with_more_cycles_than_the_limit_is_a_bug() {
        let (short, long) = (cycles(5), cycles(50));
        let small = target(1, 2);
        let query = ExtractionQuery::new(&small, whole_run(&short));
        let mut collector =
            ChromatogramCollector::<_, f32>::with_capacity(&query, &short, LIMITS, 5).unwrap();
        let query = ExtractionQuery::new(&small, whole_run(&long));
        let _ = collector.try_reset_with(&query, &long);
    }

    #[test]
    fn a_reused_spectral_collector_keeps_its_buffers_up_to_its_limits() {
        let rt = whole_run(&cycles(5));
        let (small, large) = (target(1, 2), target(3, 40));
        let mut slot: Option<SpectralCollector<usize, f32>> = None;
        let buffers = |c: &SpectralCollector<usize, f32>| {
            let (_, value) = c.iter_fragments().next().unwrap();
            (
                c.fragment_labels.as_ptr(),
                c.fragment_mzs.as_ptr(),
                std::ptr::from_ref(value),
            )
        };
        let query = ExtractionQuery::new(&small, rt);
        let before = buffers(SpectralCollector::reuse(&mut slot, &query, LIMITS));
        let query = ExtractionQuery::new(&large, rt);
        let collector = SpectralCollector::reuse(&mut slot, &query, LIMITS);
        assert_eq!(collector.iter_fragments().count(), 40);
        assert_eq!(buffers(collector), before);
    }

    #[test]
    #[should_panic(expected = "4 precursors")]
    fn a_spectral_reset_with_more_precursors_than_the_limit_is_a_bug() {
        let rt = whole_run(&cycles(5));
        let mut slot: Option<SpectralCollector<usize, f32>> = None;
        SpectralCollector::reuse(&mut slot, &ExtractionQuery::new(&target(1, 2), rt), LIMITS);
        SpectralCollector::reuse(&mut slot, &ExtractionQuery::new(&target(4, 2), rt), LIMITS);
    }
}
