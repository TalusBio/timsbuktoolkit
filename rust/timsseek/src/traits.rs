//! Trait definitions for timsseek query patterns.

use crate::IonAnnot;
use timsquery::models::indexed_data::ProfiledSpectrum;
use timsquery::{
    ChromatogramCollector,
    MzMobilityStatsCollector,
    QueriableData,
    SpectralCollector,
};

/// Trait for indexed data that supports the aggregators needed by [`crate::scoring::pipeline::Scorer`].
///
/// This trait is a convenience bound that documents exactly what query capabilities
/// the scoring engine requires. It's more specific than [`timsquery::GenerallyQueriable`]
/// which includes all standard aggregators.
///
/// # Required Aggregators
///
/// The scorer needs three specific aggregator types:
///
/// - **`ChromatogramCollector<IonAnnot, f32>`**: For prescoring and RT profile extraction
/// - **`SpectralCollector<IonAnnot, MzMobilityStatsCollector>`**: For secondary queries with statistics
/// - **`SpectralCollector<IonAnnot, f32>`**: For isotope pattern scoring
///
/// # Why This Trait?
///
/// Instead of using the general `GenerallyQueriable<IonAnnot>` trait (which includes
/// `PointIntensityAggregator` that Scorer doesn't use), this trait:
///
/// - Documents exactly what Scorer needs
/// - Makes function signatures more explicit
/// - Allows future pipeline variants to have different requirements
///
/// # Example
///
/// ```ignore
/// use timsseek::{Scorer, ScorerQueriable};
/// use timscentroid::IndexedTimstofPeaks;
///
/// # let peaks: IndexedTimstofPeaks = unimplemented!();
/// # let fragmented_range = (400.0, 1200.0).try_into().unwrap();
///
/// // IndexedTimstofPeaks implements ScorerQueriable
/// let scorer = Scorer {
///     index: peaks,
///     fragmented_range,
///     scoring: timsseek::scoring::params::ScoringParams::default(),
/// };
///
/// // Scorer can now use ChromatogramCollector, SpectralCollector variants
/// ```
///
/// # Implementation Note
///
/// This uses a blanket implementation - any type implementing the three required
/// `QueriableData` traits automatically implements `ScorerQueriable`.
pub trait ScorerQueriable:
    QueriableData<ChromatogramCollector<IonAnnot, f32>>
    + QueriableData<SpectralCollector<IonAnnot, MzMobilityStatsCollector>>
    + QueriableData<SpectralCollector<IonAnnot, f32>>
    + MappableRTCycles
{
}

// Blanket implementation: any type with the required QueriableData impls gets ScorerQueriable
impl<I> ScorerQueriable for I where
    I: QueriableData<ChromatogramCollector<IonAnnot, f32>>
        + QueriableData<SpectralCollector<IonAnnot, MzMobilityStatsCollector>>
        + QueriableData<SpectralCollector<IonAnnot, f32>>
        + MappableRTCycles
{
}

/// Phase 3 needs the isolation schedule for the scan fit and can collect
/// an apex-cycle profile during the ordinary spectrum query. Calibration
/// and standalone spectrum measurements don't require these capabilities.
pub trait BatchIndex:
    ScorerQueriable + Ms2WindowAccess + for<'a> QueriableData<ProfiledSpectrum<'a, IonAnnot>>
{
}

impl<I> BatchIndex for I where
    I: ScorerQueriable + Ms2WindowAccess + for<'a> QueriableData<ProfiledSpectrum<'a, IonAnnot>>
{
}

pub trait MappableRTCycles {
    fn ms1_cycle_mapping(
        &self,
    ) -> &timscentroid::rt_mapping::CycleToRTMapping<timscentroid::rt_mapping::MS1CycleIndex>;

    /// The run's mobility-axis kind. Gates the mobility score features: a
    /// non-`Ook0` run neutralizes them (see `ScoringFields::neutralize_mobility`).
    fn mobility_kind(&self) -> &timscentroid::MobilityKind;
}

/// Direct access to each MS2 group's isolation geometry and peaks.
///
/// The slice position is the stable group ID for this run. Calibration and
/// ordinary queries need only `ScorerQueriable`. The scan fit additionally
/// requires this capability so a query-only index cannot silently skip the pass.
pub trait Ms2WindowAccess: MappableRTCycles {
    fn ms2_window_groups(&self) -> &[timscentroid::indexing::Ms2WindowGroup];

    fn ms1_peaks(
        &self,
    ) -> &timscentroid::indexing::IndexedPeakGroup<timscentroid::rt_mapping::MS1CycleIndex>;
}

impl Ms2WindowAccess for timscentroid::IndexedTimstofPeaks {
    fn ms2_window_groups(&self) -> &[timscentroid::indexing::Ms2WindowGroup] {
        self.ms2_window_groups()
    }

    fn ms1_peaks(
        &self,
    ) -> &timscentroid::indexing::IndexedPeakGroup<timscentroid::rt_mapping::MS1CycleIndex> {
        self.ms1_peaks()
    }
}

impl MappableRTCycles for timscentroid::IndexedTimstofPeaks {
    fn ms1_cycle_mapping(
        &self,
    ) -> &timscentroid::rt_mapping::CycleToRTMapping<timscentroid::rt_mapping::MS1CycleIndex> {
        self.ms1_cycle_mapping()
    }

    fn mobility_kind(&self) -> &timscentroid::MobilityKind {
        self.mobility_kind()
    }
}
