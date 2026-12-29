use half::f16;
use rayon::prelude::*;
use timsrust::core::{
    Converter as CalibrationConverter,
    FrameInfo,
    Im as CalibrationIm,
    MSLevel,
    Mz as CalibrationMz,
    ScanIndex as CalibrationScanIndex,
    TofIndex as CalibrationTofIndex,
};
use timsrust::tdf::{
    Metadata,
    TdfFrameReader,
};
use timsrust_calibration::{
    CalibratedScan2ImConverter,
    CalibratedTof2MzConverter,
    RunCalibration,
};
use tracing::{
    info,
    instrument,
    warn,
};

use crate::calibration::{
    TimstofReadError,
    read_calibration,
};
use crate::cycles::{
    CycleTable,
    DroppedCycle,
};
use crate::dimension::MobilityAxis;
use crate::rejected_peaks::RejectedPeaks;
use crate::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
    fill_missing_cycle_rts,
};
use crate::utils::OptionallyRestricted::{
    Restricted,
    Unrestricted,
};
use crate::utils::{
    MobInt,
    OptionallyRestricted,
    TupleRange,
};
pub use timsrust::TimsTofPath;

use crate::centroiding::{
    AggregatedClusteringSummary,
    CentroidingConfig,
    ConvertableDomain,
    IndexingCentroidingConfig,
    PeakCentroider,
};
use crate::geometry::QuadrupoleIsolationScheme;

/// One DIA isolation scheme and its peaks, indexed by window-local cycle.
pub type Ms2WindowGroup = (
    QuadrupoleIsolationScheme,
    IndexedPeakGroup<WindowCycleIndex>,
);
type Ms2WindowGroups = Vec<Ms2WindowGroup>;

impl ConvertableDomain for CalibratedTof2MzConverter {
    fn convert(&self, value: f64) -> f64 {
        let index = CalibrationTofIndex::try_from(value.round().max(0.0) as u32)
            .expect("TOF index must fit in calibration coordinate");
        f64::from(CalibrationConverter::convert(self, index))
    }

    fn invert(&self, value: f64) -> f64 {
        let index: CalibrationTofIndex =
            CalibrationConverter::convert(self, CalibrationMz::from(value));
        u32::from(index) as f64
    }
}

impl ConvertableDomain for CalibratedScan2ImConverter {
    fn convert(&self, value: f64) -> f64 {
        let index = CalibrationScanIndex::try_from(value.round().max(0.0) as u32)
            .expect("scan index must fit in calibration coordinate");
        f64::from(CalibrationConverter::convert(self, index))
    }

    fn invert(&self, value: f64) -> f64 {
        let index: CalibrationScanIndex =
            CalibrationConverter::convert(self, CalibrationIm::from(value));
        u32::from(index) as f64
    }
}

// Context numbers:
// 15_241 - number of frames in a 22 min run
// ~ 1694 per window group
// if post-centroid our max peaks/frame is 20k
// then we can pre-allocate 1694 * 20k = 33_880_000
// peaks per window group ... or calculate it based
// on the number of frames in each group!
// at 12 bytes per peak (4 + 4 + 2 + 2) = 406 MB per window group
// Which is not horrendous tbh ...

// Index columns: 4 B m/z + 4 B intensity + 2 B cycle, plus 2 B mobility on TIMS
// runs only (see `MobilityLayout`).
const _: () = assert!(size_of::<MS1CycleIndex>() == 2);
const _: () = assert!(size_of::<WindowCycleIndex>() == 2);
const _: () = assert!(size_of::<MobInt>() == 2);

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct IndexedPeak<T: RTIndex> {
    pub mz: f32,
    pub intensity: f32,
    pub mobility_ook0: f16,
    pub cycle_index: T,
}

/// Main struct of the whole crate.
/// Holds the pre-indexed peaks after reading a TimsTof DIA file.
/// MS2 peaks are organized by window groups.
/// MS1 peaks are stored in a single block.
///
/// The main flow is:
/// 1. Read the TimsTof file and centroid the frames. (call [IndexedTimstofPeaks::from_timstof_file])
/// 2. Query the peaks using [IndexedTimstofPeaks::query_peaks_ms1] or [IndexedTimstofPeaks::query_peaks_ms2]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct IndexedTimstofPeaks {
    pub(crate) ms2_window_groups: Ms2WindowGroups,
    pub(crate) ms1_peaks: IndexedPeakGroup<MS1CycleIndex>,
    #[serde(rename = "mobility_kind", default = "MobilityAxis::of_older_indices")]
    pub(crate) mobility_axis: MobilityAxis,
    /// Incomplete acquisition cycles dropped mid-run (see [`crate::cycles`]).
    /// Defaults to empty for indices serialized before the field existed: those
    /// were only ever built from runs without interior incomplete cycles,
    /// because indexing such a run panicked.
    #[serde(default)]
    pub(crate) dropped_cycles: Vec<DroppedCycle>,
    /// Peaks the reader left out. Persisted like [`Self::raw_checksum`].
    #[serde(skip)]
    pub(crate) rejected_peaks: RejectedPeaks,
    /// SHA-256 (hex) of the raw files this index was built from. Persisted in
    /// the saved index's metadata, not in this serde form, so a hash of the
    /// serialized peaks never covers it.
    #[serde(skip)]
    pub(crate) raw_checksum: Option<String>,
}

/// Statistics about the indexing process.
///
/// Usually used for logging and performance monitoring.
#[derive(Debug, Clone)]
pub struct IndexBuildingStats {
    pub ms1_total_time: std::time::Duration,
    pub ms2_total_time: std::time::Duration,
    pub ms1_stats: IndexedPeakGroupBuildingStats,
    pub ms2_stats: IndexedPeakGroupBuildingStats,
}

impl std::fmt::Display for IndexBuildingStats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "Index Building Stats:")?;
        writeln!(f, "MS1 Indexing Time: {:.2?}", self.ms1_total_time)?;
        writeln!(f, "MS1 Indexing Stats: {}", self.ms1_stats)?;
        writeln!(f, "MS2 Indexing Time: {:.2?}", self.ms2_total_time)?;
        writeln!(f, "MS2 Indexing Stats: {}", self.ms2_stats)?;
        Ok(())
    }
}

impl IndexedTimstofPeaks {
    /// Create an IndexedTimstofPeaks from pre-built components.
    ///
    /// This is useful for testing - you can build the MS1 and MS2 groups
    /// using `IndexedPeakGroup::new()` with mock data, then combine them here.
    ///
    /// # Example
    /// ```ignore
    /// let ms1_peaks = vec![/* ... */];
    /// let (ms1_group, _) = IndexedPeakGroup::new(ms1_peaks, cycle_to_rt, 4096);
    ///
    /// let ms2_groups = vec![
    ///     (quad_geometry1, ms2_group1),
    ///     (quad_geometry2, ms2_group2),
    /// ];
    ///
    /// let index = IndexedTimstofPeaks::from_parts(ms1_group, ms2_groups);
    /// ```
    pub fn from_parts(
        ms1_peaks: IndexedPeakGroup<MS1CycleIndex>,
        ms2_window_groups: Vec<Ms2WindowGroup>,
    ) -> Self {
        Self {
            ms1_peaks,
            ms2_window_groups,
            mobility_axis: MobilityAxis::Ook0,
            dropped_cycles: Vec::new(),
            rejected_peaks: RejectedPeaks::default(),
            raw_checksum: None,
        }
    }

    /// Incomplete acquisition cycles dropped while indexing (see [`crate::cycles`]).
    pub fn dropped_cycles(&self) -> &[DroppedCycle] {
        &self.dropped_cycles
    }

    /// Peaks the reader left out of the index.
    pub fn rejected_peaks(&self) -> RejectedPeaks {
        self.rejected_peaks
    }

    /// SHA-256 (hex) of the raw files this index was built from; `None` for an
    /// index assembled in memory or saved before the checksum was recorded.
    pub fn raw_checksum(&self) -> Option<&str> {
        self.raw_checksum.as_deref()
    }

    /// Record the raw files' checksum, so a saved index carries it.
    ///
    /// # Panics
    /// When `checksum` is not 64 lowercase hex digits.
    pub fn record_raw_checksum(&mut self, checksum: String) {
        assert_eq!(checksum.len(), 64, "checksum={checksum}");
        assert!(
            checksum
                .bytes()
                .all(|byte| matches!(byte, b'0'..=b'9' | b'a'..=b'f')),
            "checksum={checksum}"
        );
        self.raw_checksum = Some(checksum);
    }

    /// Attach dropped-cycle records, for indices assembled outside [`Self::from_timstof_file`].
    pub fn with_dropped_cycles(mut self, dropped_cycles: Vec<DroppedCycle>) -> Self {
        self.dropped_cycles = dropped_cycles;
        self
    }

    pub fn mobility_axis(&self) -> MobilityAxis {
        self.mobility_axis
    }

    /// Number of distinct MS2 isolation-window groups.
    pub fn n_ms2_window_groups(&self) -> usize {
        self.ms2_window_groups.len()
    }

    /// For an index assembled with [`Self::from_parts`], which assumes 1/K0.
    pub fn with_mobility_axis(mut self, mobility_axis: MobilityAxis) -> Self {
        self.mobility_axis = mobility_axis;
        self
    }

    /// # Errors
    /// Fails when the run has no complete acquisition cycle or too many incomplete
    /// ones (see [`crate::cycles`]), and when its calibration cannot be read or is
    /// of an unsupported kind.
    pub fn from_timstof_file(
        file: &TimsTofPath,
        centroiding_config: IndexingCentroidingConfig,
    ) -> Result<(Self, IndexBuildingStats), TimstofReadError> {
        let frame_reader = file.frame_reader().unwrap();
        let cycles = CycleTable::from_frame_reader(&frame_reader)?;
        let metadata = Metadata::new(file.as_ref()).unwrap();
        let calibration = read_calibration(file)?;
        let mz_converter = calibration.mz_converter_median()?;
        // A run can switch calibration between frames. Every one is checked here, as
        // the readers below assume it.
        calibration.im_converter_median()?;
        for index in frame_reader.iter_indices() {
            if cycles.cycle_of(index).is_some() {
                let frame_id = frame_reader
                    .get_info(index)
                    .expect("the cycle table read this frame's metadata")
                    .index();
                calibration.mz_converter(frame_id)?;
                calibration.im_converter(frame_id)?;
            }
        }
        let mz_range = (
            f64::from(metadata.lower_mz()),
            f64::from(metadata.upper_mz()),
        );
        info!(
            "centroiding m/z tolerance: MS1 {}; MS2 {}",
            centroiding_config
                .ms1
                .mz_tol
                .describe(&mz_converter, mz_range),
            centroiding_config
                .ms2
                .mz_tol
                .describe(&mz_converter, mz_range),
        );

        // Read MS1 peaks (MS1-specific centroiding config)
        let st = std::time::Instant::now();
        let (ms1_peaks, ms1_summ) =
            Self::read_ms1(&frame_reader, &cycles, &calibration, centroiding_config.ms1);
        let read_time_ms1 = st.elapsed();

        // Read MS2 peaks organized by window groups (MS2-specific config)
        let st = std::time::Instant::now();
        let (ms2_window_groups, ms2_summ) = Self::read_ms2_window_groups(
            &frame_reader,
            &cycles,
            &calibration,
            centroiding_config.ms2,
        )
        .unwrap();
        let read_time_ms2 = st.elapsed();

        let out = Self {
            ms2_window_groups,
            ms1_peaks,
            mobility_axis: MobilityAxis::Ook0,
            dropped_cycles: cycles.dropped_interior,
            rejected_peaks: RejectedPeaks::default(),
            raw_checksum: None,
        };
        Ok((
            out,
            IndexBuildingStats {
                ms1_total_time: read_time_ms1,
                ms2_total_time: read_time_ms2,
                ms1_stats: ms1_summ,
                ms2_stats: ms2_summ,
            },
        ))
    }

    /// Rebuild every peak group (MS1 + all MS2 window groups) at a new
    /// bucket size. See `IndexedPeakGroup::rebucket` for the tradeoff.
    pub fn rebucket(self, new_bucket_size: usize) -> Self {
        let ms1_peaks = self.ms1_peaks.rebucket(new_bucket_size);
        let ms2_window_groups = self
            .ms2_window_groups
            .into_iter()
            .map(|(quad, pg)| (quad, pg.rebucket(new_bucket_size)))
            .collect();
        Self {
            ms1_peaks,
            ms2_window_groups,
            mobility_axis: self.mobility_axis,
            dropped_cycles: self.dropped_cycles,
            rejected_peaks: self.rejected_peaks,
            raw_checksum: self.raw_checksum,
        }
    }

    /// The outer m/z bounds for precursor filtering. Every MS2 group must
    /// have valid coverage. An index without MS2 groups has no range.
    pub fn fragmented_range(&self) -> Option<TupleRange<f64>> {
        crate::geometry::fragmented_range_of(self.ms2_window_groups.iter().map(|(wg, _)| wg))
    }

    /// Print a summary of the indexed peaks.
    /// Meant to be a human-readable summary.
    pub fn print_glimpse(&self) {
        println!("Indexed {} MS2 window groups", self.ms2_window_groups.len());
        println!("MS1 Peaks:");
        self.ms1_peaks.print_glimpse();
        for (i, (_wg, peaks)) in self.ms2_window_groups.iter().enumerate() {
            println!("Window Group {}: ", i);
            peaks.print_glimpse();
        }
    }

    /// Query MS1 peaks based on m/z, rt, and im ranges.
    /// All ranges are inclusive.
    pub fn query_peaks_ms1(
        &self,
        mz_range: TupleRange<f32>,
        cycle_range: OptionallyRestricted<TupleRange<MS1CycleIndex>>,
        im_range: OptionallyRestricted<TupleRange<f16>>,
    ) -> impl Iterator<Item = IndexedPeak<MS1CycleIndex>> {
        self.ms1_peaks.query_peaks(mz_range, cycle_range, im_range)
    }

    /// Callback-style MS1 peak scan (see `IndexedPeakGroup::for_each_peak`).
    #[inline]
    pub fn for_each_ms1_peak<F>(
        &self,
        mz_range: TupleRange<f32>,
        cycle_range: OptionallyRestricted<TupleRange<MS1CycleIndex>>,
        im_range: OptionallyRestricted<TupleRange<f16>>,
        f: F,
    ) where
        F: FnMut(&IndexedPeak<MS1CycleIndex>),
    {
        self.ms1_peaks
            .for_each_peak(mz_range, cycle_range, im_range, f)
    }

    /// Query MS2 peaks based on precursor m/z range, fragment m/z range, rt range, and im range.
    /// All ranges are inclusive.
    ///
    /// In essence this is equivalent to sequentially:
    /// 1. Filtering the window groups that intersect with the precursor m/z range
    ///    (and im range if provided) (call [IndexedTimstofPeaks::filter_precursor_ranges])
    /// 2. For each matching window group:
    ///     1. Narrow down the im range for each window group to the intersection of the
    ///        provided im range and the window group's im range (if im range is provided)
    ///        (call [QuadrupoleIsolationScheme::intersects_ranges])
    ///     2. query the peaks using [IndexedPeakGroup::query_peaks] with the fragment
    ///        m/z range, rt range, and the narrowed im range (if provided)
    pub fn query_peaks_ms2(
        &self,
        precursor_range_mz: TupleRange<f32>,
        mz_range: TupleRange<f32>,
        cycle_range: OptionallyRestricted<TupleRange<WindowCycleIndex>>,
        im_range: OptionallyRestricted<TupleRange<f16>>,
    ) -> impl Iterator<
        Item = (
            &QuadrupoleIsolationScheme,
            impl Iterator<Item = IndexedPeak<WindowCycleIndex>>,
        ),
    > {
        self.filter_precursor_ranges(std::iter::once(precursor_range_mz), im_range)
            .map(move |(wg_info, peak_group)| {
                let local_im_range = im_range.map(|r| {
                    wg_info
                        .intersects_ranges(
                            (
                                precursor_range_mz.start() as f64,
                                precursor_range_mz.end() as f64,
                            ),
                            (r.start().to_f64(), r.end().to_f64()),
                        )
                        .map(|(im_start, im_end)| {
                            TupleRange::try_new(f16::from_f64(im_start), f16::from_f64(im_end))
                                .expect("Intersect should always be valid")
                        })
                        .expect("Since we filtered before the precursor range. It should intersect")
                });

                (
                    wg_info,
                    peak_group.query_peaks(mz_range, cycle_range, local_im_range),
                )
            })
    }

    /// The window groups that meet any of `precursor_ranges_mz`, each once.
    pub fn filter_precursor_ranges(
        &self,
        precursor_ranges_mz: impl Iterator<Item = TupleRange<f32>> + Clone,
        ion_mobility_range: OptionallyRestricted<TupleRange<f16>>,
    ) -> impl Iterator<
        Item = &(
            QuadrupoleIsolationScheme,
            IndexedPeakGroup<WindowCycleIndex>,
        ),
    > {
        let im_range = ion_mobility_range
            .map(|r| (r.start().to_f64(), r.end().to_f64()))
            .unwrap_or((f64::MIN, f64::MAX));

        self.ms2_window_groups.iter().filter(move |(wg, _peaks)| {
            precursor_ranges_mz
                .clone()
                .any(|mz| wg.intersects((mz.start() as f64, mz.end() as f64), im_range))
        })
    }

    /// The MS1 peaks of the run.
    pub fn ms1_peaks(&self) -> &IndexedPeakGroup<MS1CycleIndex> {
        &self.ms1_peaks
    }

    pub fn ms1_cycle_mapping(&self) -> &CycleToRTMapping<MS1CycleIndex> {
        &self.ms1_peaks.cycle_to_rt_ms
    }

    /// MS2 peak groups in stable index order.
    pub fn ms2_window_groups(&self) -> &[Ms2WindowGroup] {
        &self.ms2_window_groups
    }

    pub fn rt_ms_to_cycle_index(&self, rt_ms: u32) -> MS1CycleIndex {
        self.ms1_peaks.cycle_to_rt_ms.ms_to_closest_index(rt_ms)
    }

    /// Read MS1 frames and return an IndexedPeakGroup along with building stats.
    ///
    /// To use this outside of the indexing use []
    fn read_ms1(
        frame_reader: &TdfFrameReader,
        cycles: &CycleTable,
        calibration: &RunCalibration,
        centroiding_config: CentroidingConfig,
    ) -> (
        IndexedPeakGroup<MS1CycleIndex>,
        IndexedPeakGroupBuildingStats,
    ) {
        IndexedPeakGroup::read_with_filter(
            frame_reader,
            cycles,
            calibration,
            |meta| matches!(meta.ms_level(), MSLevel::MS1),
            centroiding_config,
            false,
        )
    }

    fn read_ms2_window_groups(
        frame_reader: &TdfFrameReader,
        cycles: &CycleTable,
        calibration: &RunCalibration,
        centroiding_config: CentroidingConfig,
    ) -> Result<(Ms2WindowGroups, IndexedPeakGroupBuildingStats), ()> {
        let mut windows = std::collections::BTreeMap::new();
        for index in frame_reader.iter_indices() {
            let meta = frame_reader.get_info(index).map_err(|_| ())?;
            if meta.ms_level() == MSLevel::MS2 {
                windows
                    .entry(meta.window_group())
                    .or_insert_with(|| meta.quadrupole_settings().clone());
            }
        }
        if windows.is_empty() {
            return Err(());
        }
        let mut out = Vec::with_capacity(windows.len());
        let mut out_stats: Option<IndexedPeakGroupBuildingStats> = None;

        windows.values().for_each(|quad_query| {
            let filter = |meta: &FrameInfo| match meta.ms_level() {
                MSLevel::MS1 => false,
                MSLevel::MS2 => meta.quadrupole_settings().as_ref() == quad_query.as_ref(),
                MSLevel::Unknown => unreachable!(),
            };
            let (indexed_peaks, building_stats) = IndexedPeakGroup::read_with_filter(
                frame_reader,
                cycles,
                calibration,
                filter,
                centroiding_config,
                true,
            );

            let im_converter = calibration.im_converter_median().unwrap();
            let out_wg = QuadrupoleIsolationScheme::from_quad(quad_query, |x| {
                ConvertableDomain::convert(&im_converter, x)
            });

            if let Some(stats) = out_stats.as_mut() {
                *stats = stats.clone().combine(building_stats);
            } else {
                out_stats = Some(building_stats);
            }
            out.push((out_wg, indexed_peaks))
        });

        Ok((out, out_stats.unwrap()))
    }
}

/// 1/K0 reported for every peak of a group without a mobility column (non-TIMS
/// runs). Queries on such runs leave mobility unrestricted; the value only
/// fills `IndexedPeak::mobility_ook0` and sorts as a constant.
pub const MOBILITY_SENTINEL_OOK0: f32 = 1.0;

/// [`MOBILITY_SENTINEL_OOK0`] as a column value.
pub(crate) fn mobility_sentinel() -> MobInt {
    MobInt::from_f16(f16::from_f32(MOBILITY_SENTINEL_OOK0)).expect("sentinel is non-negative")
}

/// Whether a peak group stores one mobility value per peak.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MobilityLayout {
    /// A `MobInt` column (TIMS runs).
    PerPeak,
    /// No column; every peak reads [`MOBILITY_SENTINEL_OOK0`].
    Absent,
}

impl MobilityLayout {
    /// The layout a run with this mobility axis is indexed with. Only a 1/K0 axis
    /// is searchable, so only it pays two bytes per peak.
    pub fn for_axis(axis: MobilityAxis) -> Self {
        match axis {
            MobilityAxis::Ook0 => Self::PerPeak,
            MobilityAxis::Absent | MobilityAxis::Unread(_) => Self::Absent,
        }
    }
}

/// Owned SoA column buffers for a peak set.
///
/// Length-aligned columns carried together as a single value. Fields are
/// private so the "all columns same length" invariant can't be broken by a
/// direct push to one column -- callers go through `push`, which advances all
/// columns in lockstep. The mobility column is absent for
/// [`MobilityLayout::Absent`].
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct PeakColumns<T: RTIndex> {
    mz: Vec<f32>,
    intensity: Vec<f32>,
    mobility: Option<Vec<MobInt>>,
    cycle_index: Vec<T>,
}

impl<T: RTIndex> PeakColumns<T> {
    pub fn with_capacity(n: usize, layout: MobilityLayout) -> Self {
        let mobility = match layout {
            MobilityLayout::PerPeak => Some(Vec::with_capacity(n)),
            MobilityLayout::Absent => None,
        };
        Self {
            mz: Vec::with_capacity(n),
            intensity: Vec::with_capacity(n),
            mobility,
            cycle_index: Vec::with_capacity(n),
        }
    }

    /// Column bytes per peak: f32 mz + f32 intensity + `size_of::<T>()` cycle index,
    /// plus a u16 mobility for [`MobilityLayout::PerPeak`].
    pub fn bytes_per_peak(&self) -> usize {
        let mobility = match self.mobility_layout() {
            MobilityLayout::PerPeak => size_of::<MobInt>(),
            MobilityLayout::Absent => 0,
        };
        size_of::<f32>() * 2 + mobility + size_of::<T>()
    }

    pub fn mobility_layout(&self) -> MobilityLayout {
        match self.mobility {
            Some(_) => MobilityLayout::PerPeak,
            None => MobilityLayout::Absent,
        }
    }

    pub fn len(&self) -> usize {
        self.mz.len()
    }

    pub fn is_empty(&self) -> bool {
        self.mz.is_empty()
    }

    /// Reserve `n` more slots across all columns.
    pub fn reserve(&mut self, n: usize) {
        self.mz.reserve(n);
        self.intensity.reserve(n);
        if let Some(mobility) = &mut self.mobility {
            mobility.reserve(n);
        }
        self.cycle_index.reserve(n);
    }

    /// Empty every column, keeping the allocations for reuse as scratch.
    pub fn clear(&mut self) {
        self.mz.clear();
        self.intensity.clear();
        if let Some(mobility) = &mut self.mobility {
            mobility.clear();
        }
        self.cycle_index.clear();
    }

    /// Atomic row append -- all columns advance together.
    ///
    /// # Panics
    /// If the columns have no mobility column (use [`Self::push_without_mobility`]).
    #[inline]
    pub fn push(&mut self, mz: f32, intensity: f32, mobility: MobInt, cycle_index: T) {
        self.mobility
            .as_mut()
            .expect("push with a mobility value needs MobilityLayout::PerPeak")
            .push(mobility);
        self.mz.push(mz);
        self.intensity.push(intensity);
        self.cycle_index.push(cycle_index);
    }

    /// Atomic row append for [`MobilityLayout::Absent`] columns.
    ///
    /// # Panics
    /// If the columns carry a mobility column.
    #[inline]
    pub fn push_without_mobility(&mut self, mz: f32, intensity: f32, cycle_index: T) {
        assert!(
            self.mobility.is_none(),
            "push_without_mobility needs MobilityLayout::Absent"
        );
        self.mz.push(mz);
        self.intensity.push(intensity);
        self.cycle_index.push(cycle_index);
    }

    /// Borrow all columns as aligned slices (whole-group view).
    pub fn view(&self) -> PeakColumnsView<'_, T> {
        PeakColumnsView {
            mz: &self.mz,
            intensity: &self.intensity,
            mobility: self.mobility.as_deref(),
            cycle_index: &self.cycle_index,
        }
    }
}

/// Borrowed view over aligned SoA columns. Used for whole-group access and,
/// when narrowed via `slice(...)`, for bucket-scoped access.
///
/// Any sub-view obtained by slicing a cycle-sorted range (i.e. a bucket slice
/// from the group) preserves that ordering, so `find_cycle_range` is valid on
/// bucket-scoped views.
#[derive(Debug, Clone, Copy)]
pub struct PeakColumnsView<'a, T: RTIndex> {
    mz: &'a [f32],
    intensity: &'a [f32],
    mobility: Option<&'a [MobInt]>,
    cycle_index: &'a [T],
}

impl<'a, T: RTIndex> PeakColumnsView<'a, T> {
    pub fn mz(&self) -> &'a [f32] {
        self.mz
    }

    pub fn intensity(&self) -> &'a [f32] {
        self.intensity
    }

    /// The mobility column, `None` for [`MobilityLayout::Absent`].
    pub fn mobility(&self) -> Option<&'a [MobInt]> {
        self.mobility
    }

    /// Mobility of row `i`, the sentinel when the column is absent.
    pub fn mobility_at(&self, i: usize) -> MobInt {
        match self.mobility {
            Some(mobility) => mobility[i],
            None => mobility_sentinel(),
        }
    }

    pub fn cycle_index(&self) -> &'a [T] {
        self.cycle_index
    }

    pub fn len(&self) -> usize {
        self.cycle_index.len()
    }

    pub fn is_empty(&self) -> bool {
        self.cycle_index.is_empty()
    }

    /// Materialize a single peak from column index `i`.
    #[inline(always)]
    pub fn materialize(&self, i: usize) -> IndexedPeak<T>
    where
        T: Copy,
    {
        IndexedPeak {
            mz: self.mz[i],
            intensity: self.intensity[i],
            mobility_ook0: self.mobility_at(i).to_f16(),
            cycle_index: self.cycle_index[i],
        }
    }

    /// Narrow to a sub-range across all columns in lockstep.
    #[inline(always)]
    pub fn slice(&self, range: std::ops::Range<usize>) -> Self {
        Self {
            mz: &self.mz[range.clone()],
            intensity: &self.intensity[range.clone()],
            mobility: self.mobility.map(|mobility| &mobility[range.clone()]),
            cycle_index: &self.cycle_index[range],
        }
    }

    /// Binary-search the cycle_index column for rows with cycle in range.
    ///
    /// Caller's responsibility: this view's `cycle_index` slice is sorted
    /// ascending. True for bucket-scoped sub-views of an `IndexedPeakGroup`
    /// (the group's bucketing invariant), undefined otherwise.
    pub fn find_cycle_range(&self, cycle_range: TupleRange<T>) -> std::ops::Range<usize> {
        find_cycle_range(self.cycle_index, cycle_range)
    }
}

/// Binary-search a cycle-sorted column for rows with cycle in range.
fn find_cycle_range<T: RTIndex>(
    cycle_index: &[T],
    cycle_range: TupleRange<T>,
) -> std::ops::Range<usize> {
    let start_idx = cycle_index.partition_point(|x| *x < cycle_range.start());

    // Gallop for the upper bound: buckets are mz-sliced so their rows span
    // the whole acquisition, while an RT window covers a few percent of it,
    // putting the answer a handful of elements past `start_idx`.
    let rest = &cycle_index[start_idx..];
    let end = cycle_range.end();
    let mut hi = 1usize;
    while hi < rest.len() && rest[hi - 1] <= end {
        hi <<= 1;
    }
    // Everything below `lo` is known `<= end`; the answer is in [lo, hi).
    let lo = hi >> 1;
    let hi = hi.min(rest.len());
    let end_idx = start_idx + lo + rest[lo..hi].partition_point(|x| *x <= end);
    start_idx..end_idx
}

/// Where a cycle range last turned up in a bucket. Buckets hold equally many
/// rows spread over the same gradient, so the next bucket's are close by.
#[derive(Debug, Clone, Copy, Default)]
pub struct CycleHint(usize);

/// [`find_cycle_range`], galloping out from `hint` instead of bisecting the
/// whole column.
#[inline]
fn find_cycle_range_near<T: RTIndex>(
    cycle_index: &[T],
    cycle_range: TupleRange<T>,
    hint: &mut CycleHint,
) -> std::ops::Range<usize> {
    const FIRST_STEP: usize = 32;
    let first = cycle_range.start();
    let at = hint.0.min(cycle_index.len());
    let mut step = FIRST_STEP;
    // Rows below `low` come before the range; rows from `high` on do not.
    let (mut low, mut high) = (at, at);
    if at < cycle_index.len() && cycle_index[at] < first {
        loop {
            low = high + 1;
            high = (high + step).min(cycle_index.len());
            step *= 2;
            if high == cycle_index.len() || cycle_index[high] >= first {
                break;
            }
        }
    } else {
        while low > 0 {
            high = low;
            low = low.saturating_sub(step);
            step *= 2;
            if cycle_index[low] < first {
                break;
            }
        }
    }
    let start = low + cycle_index[low..high].partition_point(|x| *x < first);
    let last = cycle_range.end();
    let mut end = start;
    while end < cycle_index.len() && cycle_index[end] <= last {
        end += 1;
    }
    hint.0 = start;
    start..end
}

/// Where a scan reads mobility from. The scan is generic over this, so the
/// storage layout is chosen once per query and the per-peak loop has no
/// layout branch: [`StoredMobility`] compiles to the plain column scan, and
/// [`ConstMobility`] folds the mobility test into a per-chunk constant.
pub(crate) trait MobilityLane: Copy {
    /// What one fixed-N chunk of rows holds.
    type Chunk<const N: usize>: MobilityChunk<N>;

    /// Split into fixed-N chunks plus the `< N` remainder, like
    /// `slice::as_chunks`. Callers zip the chunks with the other columns,
    /// which bound the iteration.
    fn split_chunks<const N: usize>(self) -> (impl Iterator<Item = Self::Chunk<N>>, Self);

    fn get(self, row: usize) -> MobInt;

    fn slice(self, range: std::ops::Range<usize>) -> Self;
}

/// One fixed-N chunk of a [`MobilityLane`].
pub(crate) trait MobilityChunk<const N: usize>: Copy {
    /// Clear lanes whose mobility is outside `[lo, hi]`.
    fn retain_in_range(&self, mask: &mut [bool; N], lo: MobInt, hi: MobInt);

    fn get(&self, lane: usize) -> MobInt;
}

/// A stored mobility column.
#[derive(Debug, Clone, Copy)]
pub(crate) struct StoredMobility<'a>(&'a [MobInt]);

impl<'a> MobilityLane for StoredMobility<'a> {
    type Chunk<const N: usize> = &'a [MobInt; N];

    #[inline(always)]
    fn split_chunks<const N: usize>(self) -> (impl Iterator<Item = &'a [MobInt; N]>, Self) {
        let (chunks, tail) = self.0.as_chunks::<N>();
        (chunks.iter(), StoredMobility(tail))
    }

    #[inline(always)]
    fn get(self, row: usize) -> MobInt {
        self.0[row]
    }

    #[inline(always)]
    fn slice(self, range: std::ops::Range<usize>) -> Self {
        StoredMobility(&self.0[range])
    }
}

impl<const N: usize> MobilityChunk<N> for &[MobInt; N] {
    #[inline(always)]
    fn retain_in_range(&self, mask: &mut [bool; N], lo: MobInt, hi: MobInt) {
        apply_mob_mask::<N>(mask, self, lo, hi);
    }

    #[inline(always)]
    fn get(&self, lane: usize) -> MobInt {
        self[lane]
    }
}

/// The same mobility for every row: groups without a mobility column.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ConstMobility(MobInt);

impl MobilityLane for ConstMobility {
    type Chunk<const N: usize> = ConstMobility;

    #[inline(always)]
    fn split_chunks<const N: usize>(self) -> (impl Iterator<Item = ConstMobility>, Self) {
        (std::iter::repeat(self), self)
    }

    #[inline(always)]
    fn get(self, _row: usize) -> MobInt {
        self.0
    }

    #[inline(always)]
    fn slice(self, _range: std::ops::Range<usize>) -> Self {
        self
    }
}

impl<const N: usize> MobilityChunk<N> for ConstMobility {
    #[inline(always)]
    fn retain_in_range(&self, mask: &mut [bool; N], lo: MobInt, hi: MobInt) {
        let inside = lo <= self.0 && self.0 <= hi;
        for lane in mask.iter_mut() {
            *lane &= inside;
        }
    }

    #[inline(always)]
    fn get(&self, _lane: usize) -> MobInt {
        self.0
    }
}

/// Borrowed bucket columns with mobility read through a [`MobilityLane`]. The
/// query scan's counterpart of [`PeakColumnsView`].
#[derive(Debug, Clone, Copy)]
struct LaneView<'a, T: RTIndex, M: MobilityLane> {
    mz: &'a [f32],
    intensity: &'a [f32],
    mobility: M,
    cycle_index: &'a [T],
}

impl<'a, T: RTIndex, M: MobilityLane> LaneView<'a, T, M> {
    #[inline(always)]
    fn slice(&self, range: std::ops::Range<usize>) -> Self {
        Self {
            mz: &self.mz[range.clone()],
            intensity: &self.intensity[range.clone()],
            mobility: self.mobility.slice(range.clone()),
            cycle_index: &self.cycle_index[range],
        }
    }

    #[inline(always)]
    fn materialize(&self, i: usize) -> IndexedPeak<T> {
        IndexedPeak {
            mz: self.mz[i],
            intensity: self.intensity[i],
            mobility_ook0: self.mobility.get(i).to_f16(),
            cycle_index: self.cycle_index[i],
        }
    }

    /// Split into an iterator of fixed-N chunks plus a sub-view over the
    /// `< N` remainder. Mirrors `slice::as_chunks` across all columns.
    #[inline(always)]
    fn as_chunks<const N: usize>(
        &self,
    ) -> (
        impl Iterator<Item = LaneChunk<'a, T, M, N>> + use<'a, T, M, N>,
        LaneView<'a, T, M>,
    ) {
        let (mz_c, mz_t) = self.mz.as_chunks::<N>();
        let (mob_c, mob_t) = self.mobility.split_chunks::<N>();
        let (int_c, int_t) = self.intensity.as_chunks::<N>();
        let (cyc_c, cyc_t) = self.cycle_index.as_chunks::<N>();
        let iter = mz_c
            .iter()
            .zip(mob_c)
            .zip(int_c.iter())
            .zip(cyc_c.iter())
            .map(|(((mz, mobility), intensity), cycle_index)| LaneChunk {
                mz,
                mobility,
                intensity,
                cycle_index,
            });
        let tail = LaneView {
            mz: mz_t,
            mobility: mob_t,
            intensity: int_t,
            cycle_index: cyc_t,
        };
        (iter, tail)
    }
}

/// Borrowed fixed-N chunk across the columns. Yielded by `LaneView::as_chunks`.
#[derive(Clone, Copy)]
struct LaneChunk<'a, T: RTIndex, M: MobilityLane, const N: usize> {
    mz: &'a [f32; N],
    mobility: M::Chunk<N>,
    intensity: &'a [f32; N],
    cycle_index: &'a [T; N],
}

impl<T: RTIndex, M: MobilityLane, const N: usize> LaneChunk<'_, T, M, N> {
    /// Materialize a single peak from chunk-local index `i`.
    #[inline(always)]
    fn materialize(&self, i: usize) -> IndexedPeak<T> {
        IndexedPeak {
            mz: self.mz[i],
            intensity: self.intensity[i],
            mobility_ook0: self.mobility.get(i).to_f16(),
            cycle_index: self.cycle_index[i],
        }
    }
}

/// Represents a group of indexed peaks, organized into buckets based on m/z ranges.
/// Each bucket internally sorted by retention time (rt).
///
/// Storage is SoA via `PeakColumns<T>`. `bucket_size` + `bucket_mz_ranges`
/// describe bucket boundaries implicitly via column offsets
/// `[k*bucket_size, (k+1)*bucket_size)`.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct IndexedPeakGroup<T: RTIndex> {
    pub(crate) cols: PeakColumns<T>,
    pub(crate) bucket_mz_ranges: Vec<TupleRange<f32>>,
    pub(crate) bucket_size: usize,
    pub(crate) cycle_to_rt_ms: CycleToRTMapping<T>,
    /// Absent for dense groups and older indices without frame presence data.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) frame_present: Option<Vec<bool>>,
    // Only single-cycle profile queries need this derived, per-frame filter.
    #[serde(skip)]
    frame_mz: std::sync::OnceLock<Vec<FrameMz>>,
}

/// One bit per integer m/z, wrapping every 1024 Th. A collision only
/// causes an extra exact lookup. An empty bit rules out a peak.
#[derive(Clone, Copy, Debug, Default)]
struct FrameMz([u64; 16]);

impl FrameMz {
    fn mark(&mut self, mz: f32) {
        let bin = mz as usize;
        self.0[bin / 64 % self.0.len()] |= 1 << (bin % 64);
    }

    fn possible(&self, mz: TupleRange<f32>) -> bool {
        let bin = mz.start() as usize;
        bin != mz.end() as usize || self.0[bin / 64 % self.0.len()] & (1 << (bin % 64)) != 0
    }
}

impl IndexedPeakGroup<WindowCycleIndex> {
    /// Sum intensity in one acquired frame across all mobilities. Narrow
    /// profile queries usually find zero or one row per m/z bucket.
    #[inline]
    pub fn frame_intensity(&self, cycle: WindowCycleIndex, mz: TupleRange<f32>) -> f64 {
        let frames = self.frame_mz.get_or_init(|| {
            let mut frames = vec![FrameMz::default(); self.cycle_to_rt_ms.len()];
            for (&c, &mass) in self.cols.cycle_index.iter().zip(&self.cols.mz) {
                frames[c.index()].mark(mass);
            }
            frames
        });
        if !frames.get(cycle.index()).is_some_and(|f| f.possible(mz)) {
            return 0.0;
        }
        let mut total = 0.0;
        let first = self
            .bucket_mz_ranges
            .partition_point(|r| r.end() < mz.start());
        for (i, bounds) in self.bucket_mz_ranges.iter().enumerate().skip(first) {
            if bounds.start() > mz.end() {
                break;
            }
            let start = i * self.bucket_size;
            let end = (start + self.bucket_size).min(self.num_peaks());
            let cycles = &self.cols.cycle_index[start..end];
            let offset = cycles.partition_point(|&c| c < cycle);
            for row in start + offset..end {
                if self.cols.cycle_index[row] != cycle {
                    break;
                }
                if mz.contains(self.cols.mz[row]) {
                    total += f64::from(self.cols.intensity[row]);
                }
            }
        }
        total
    }

    /// Whether a frame was acquired in this group at the given cycle.
    pub fn has_frame(&self, cycle: WindowCycleIndex) -> bool {
        let index = cycle.index();
        index < self.cycle_to_rt_ms.len()
            && self
                .frame_present
                .as_ref()
                .is_none_or(|present| present[index])
    }
}

/// Statistics about an IndexedPeakGroup.
#[derive(Debug, Clone)]
pub struct IndexedPeakGroupStats {
    pub num_peaks: usize,
    pub num_buckets: usize,
    pub memory_usage_bytes: usize,
    pub sorting_time: std::time::Duration,
    pub bucketing_time: std::time::Duration,
}

impl IndexedPeakGroupStats {
    fn combine(&self, other: &Self) -> Self {
        Self {
            num_peaks: self.num_peaks + other.num_peaks,
            num_buckets: self.num_buckets + other.num_buckets,
            memory_usage_bytes: self.memory_usage_bytes + other.memory_usage_bytes,
            sorting_time: self.sorting_time + other.sorting_time,
            bucketing_time: self.bucketing_time + other.bucketing_time,
        }
    }
}

/// Statistics about the building of an IndexedPeakGroup.
#[derive(Debug, Clone)]
pub struct IndexedPeakGroupBuildingStats {
    pub indexing_stats: IndexedPeakGroupStats,
    pub clustering_stats: Option<AggregatedClusteringSummary>,
    pub read_time: std::time::Duration,
}

impl std::fmt::Display for IndexedPeakGroupBuildingStats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "Indexed Peak Group Building Stats:")?;
        writeln!(f, "Read Time (wall): {:.2?}", self.read_time)?;
        writeln!(f, "Indexing Stats: {:#?}", self.indexing_stats)?;
        match &self.clustering_stats {
            None => writeln!(f, "No Clustering Stats")?,
            Some(s) => {
                let avg_read_time = self.read_time / s.frames_processed as u32;
                writeln!(
                    f,
                    "Average Read Time (wall) per Frame: {:#.2?}",
                    avg_read_time
                )?;
                writeln!(f, "Clustering Stats: {}", s)?;
            }
        }
        Ok(())
    }
}

impl IndexedPeakGroupBuildingStats {
    fn combine(mut self, other: Self) -> Self {
        self.indexing_stats = self.indexing_stats.combine(&other.indexing_stats);
        self.clustering_stats = match (self.clustering_stats, other.clustering_stats) {
            (None, None) => None,
            (Some(s), None) => Some(s),
            (None, Some(s)) => Some(s),
            (Some(s1), Some(s2)) => Some(s1.combine(&s2)),
        };
        self.read_time += other.read_time;
        self
    }
}

// Filter-funnel counters for `for_each_peak`, gated behind the
// `query-instr` feature. Inside `for_each_peak` we accumulate into a
// `FepLocal` (stack-local u32 fields) and flush once per call via a
// handful of atomic adds. With the feature off, `FepLocal` becomes a
// zero-sized struct and every bump / flush compiles to nothing.
#[cfg(feature = "query-instr")]
use std::sync::atomic::AtomicU64;
#[cfg(feature = "query-instr")]
pub static FEP_CALLS: AtomicU64 = AtomicU64::new(0);
#[cfg(feature = "query-instr")]
pub static FEP_BUCKETS: AtomicU64 = AtomicU64::new(0);
#[cfg(feature = "query-instr")]
pub static FEP_BUCKETS_MZ_CONTAINED: AtomicU64 = AtomicU64::new(0);
#[cfg(feature = "query-instr")]
pub static FEP_PEAKS_IN_CYCLE_RANGE: AtomicU64 = AtomicU64::new(0);
#[cfg(feature = "query-instr")]
pub static FEP_PEAKS_AFTER_MZ: AtomicU64 = AtomicU64::new(0);
#[cfg(feature = "query-instr")]
pub static FEP_PEAKS_AFTER_IM: AtomicU64 = AtomicU64::new(0);

/// Per-call filter-funnel counters. Fields only exist when the
/// `query-instr` feature is enabled; the struct is zero-sized
/// otherwise and every method body compiles to nothing.
#[derive(Default)]
struct FepLocal {
    #[cfg(feature = "query-instr")]
    buckets: u32,
    #[cfg(feature = "query-instr")]
    buckets_mz_contained: u32,
    #[cfg(feature = "query-instr")]
    peaks_in_cycle_range: u32,
    #[cfg(feature = "query-instr")]
    peaks_after_mz: u32,
    #[cfg(feature = "query-instr")]
    peaks_after_im: u32,
}

impl FepLocal {
    #[inline(always)]
    #[cfg_attr(not(feature = "query-instr"), allow(unused_variables))]
    fn bump_bucket(&mut self, mz_contained: bool) {
        #[cfg(feature = "query-instr")]
        {
            self.buckets += 1;
            if mz_contained {
                self.buckets_mz_contained += 1;
            }
        }
    }

    #[inline(always)]
    #[cfg_attr(not(feature = "query-instr"), allow(unused_variables))]
    fn bump_in_cycle(&mut self, n: u32) {
        #[cfg(feature = "query-instr")]
        {
            self.peaks_in_cycle_range += n;
        }
    }

    #[inline(always)]
    #[cfg_attr(not(feature = "query-instr"), allow(unused_variables))]
    fn bump_after_mz(&mut self, n: u32) {
        #[cfg(feature = "query-instr")]
        {
            self.peaks_after_mz += n;
        }
    }

    #[inline(always)]
    fn bump_after_im(&mut self) {
        #[cfg(feature = "query-instr")]
        {
            self.peaks_after_im += 1;
        }
    }

    /// Count survivors in a chunk mask and add them to `peaks_after_mz`.
    /// The count loop is compiled out when `query-instr` is disabled.
    #[inline(always)]
    #[cfg_attr(not(feature = "query-instr"), allow(unused_variables))]
    fn count_after_mz_mask<const N: usize>(&mut self, mask: &[bool; N]) {
        #[cfg(feature = "query-instr")]
        {
            let mut c: u32 = 0;
            for i in 0..N {
                c += mask[i] as u32;
            }
            self.peaks_after_mz += c;
        }
    }

    /// Count survivors in a chunk mask and add them to `peaks_after_im`.
    /// The count loop is compiled out when `query-instr` is disabled.
    #[inline(always)]
    #[cfg_attr(not(feature = "query-instr"), allow(unused_variables))]
    fn count_after_im_mask<const N: usize>(&mut self, mask: &[bool; N]) {
        #[cfg(feature = "query-instr")]
        {
            let mut c: u32 = 0;
            for i in 0..N {
                c += mask[i] as u32;
            }
            self.peaks_after_im += c;
        }
    }

    /// Push local counts into the global atomics. One fetch_add per
    /// counter, once per `for_each_peak` call. Destructured so adding
    /// a new field to `FepLocal` fails to compile here unless
    /// matched + flushed.
    #[inline(always)]
    fn flush(&self) {
        #[cfg(feature = "query-instr")]
        {
            use std::sync::atomic::Ordering::Relaxed;
            let Self {
                buckets,
                buckets_mz_contained,
                peaks_in_cycle_range,
                peaks_after_mz,
                peaks_after_im,
            } = *self;
            FEP_CALLS.fetch_add(1, Relaxed);
            FEP_BUCKETS.fetch_add(buckets as u64, Relaxed);
            FEP_BUCKETS_MZ_CONTAINED.fetch_add(buckets_mz_contained as u64, Relaxed);
            FEP_PEAKS_IN_CYCLE_RANGE.fetch_add(peaks_in_cycle_range as u64, Relaxed);
            FEP_PEAKS_AFTER_MZ.fetch_add(peaks_after_mz as u64, Relaxed);
            FEP_PEAKS_AFTER_IM.fetch_add(peaks_after_im as u64, Relaxed);
        }
    }
}

#[cfg_attr(not(feature = "query-instr"), allow(unused_variables))]
pub fn dump_for_each_peak_funnel(label: &str) {
    #[cfg(feature = "query-instr")]
    {
        use std::sync::atomic::Ordering::Relaxed;
        let calls = FEP_CALLS.load(Relaxed);
        let buckets = FEP_BUCKETS.load(Relaxed);
        let buckets_contained = FEP_BUCKETS_MZ_CONTAINED.load(Relaxed);
        let cyc = FEP_PEAKS_IN_CYCLE_RANGE.load(Relaxed);
        let mz_ok = FEP_PEAKS_AFTER_MZ.load(Relaxed);
        let im_ok = FEP_PEAKS_AFTER_IM.load(Relaxed);
        let denom = cyc.max(1);
        eprintln!(
            "[fep-funnel:{label}] calls={calls} buckets={buckets} \
             buckets_mz_contained={buckets_contained} ({:.1}% of visited) \
             in_cycle_range={cyc} after_mz={mz_ok} ({:.1}% pass) \
             after_im={im_ok} ({:.1}% pass, {:.1}% of total) \
             mz_killed={} ({:.1}%) im_killed={} ({:.1}%)",
            100.0 * buckets_contained as f64 / buckets.max(1) as f64,
            100.0 * mz_ok as f64 / denom as f64,
            100.0 * im_ok as f64 / mz_ok.max(1) as f64,
            100.0 * im_ok as f64 / denom as f64,
            cyc - mz_ok,
            100.0 * (cyc - mz_ok) as f64 / denom as f64,
            mz_ok - im_ok,
            100.0 * (mz_ok - im_ok) as f64 / denom as f64,
        );
        if buckets > 0 {
            eprintln!(
                "[fep-funnel:{label}] avg peaks-in-cycle per bucket = {:.1}, avg buckets per call = {:.2}",
                cyc as f64 / buckets as f64,
                buckets as f64 / calls.max(1) as f64,
            );
        }
    }
}

/// Zero the funnel counters -- call between phases so each phase's dump
/// shows its own contribution, not cumulative. No-op when `query-instr`
/// is disabled.
pub fn reset_for_each_peak_funnel() {
    #[cfg(feature = "query-instr")]
    {
        use std::sync::atomic::Ordering::Relaxed;
        FEP_CALLS.store(0, Relaxed);
        FEP_BUCKETS.store(0, Relaxed);
        FEP_BUCKETS_MZ_CONTAINED.store(0, Relaxed);
        FEP_PEAKS_IN_CYCLE_RANGE.store(0, Relaxed);
        FEP_PEAKS_AFTER_MZ.store(0, Relaxed);
        FEP_PEAKS_AFTER_IM.store(0, Relaxed);
    }
}

/// AoS peaks → SoA columns.
///
/// Mobility is re-validated here. Values are known-good because they come
/// from the centroider's `f16::from_f64` on a non-negative converter or from
/// test fixtures; the `expect` is a guard, not error handling.
fn flush_aos_to_soa<T: RTIndex + Copy>(peaks: Vec<IndexedPeak<T>>) -> PeakColumns<T> {
    let mut cols = PeakColumns::with_capacity(peaks.len(), MobilityLayout::PerPeak);
    for p in peaks {
        let mob = MobInt::from_f16(p.mobility_ook0).expect("mobility must be non-neg non-NaN");
        cols.push(p.mz, p.intensity, mob, p.cycle_index);
    }
    cols
}

/// How the global m/z sort compares two values. The two build paths have always
/// used different comparators; they agree on every finite m/z except `-0.0`
/// vs `0.0`, and the sort keeps each one so its output stays bit-for-bit.
#[derive(Debug, Clone, Copy)]
enum MzOrder {
    /// `partial_cmp`, panicking on NaN (initial build and load).
    Partial,
    /// `total_cmp` (`rebucket`).
    Total,
}

/// Where the unsorted columns come from. `Owned` columns are dropped one by one
/// as their sorted copy is built; `Borrowed` columns (a reused scratch) are
/// left untouched and copied.
enum UnsortedColumns<'a, T: RTIndex> {
    Owned(PeakColumns<T>),
    // Only the mzML builder (`mzdata` feature) reuses a scratch buffer.
    #[cfg_attr(not(feature = "mzdata"), allow(dead_code))]
    Borrowed(&'a PeakColumns<T>),
}

impl<T: RTIndex> UnsortedColumns<'_, T> {
    fn view(&self) -> PeakColumnsView<'_, T> {
        match self {
            Self::Owned(cols) => cols.view(),
            Self::Borrowed(cols) => cols.view(),
        }
    }
}

/// Per-bucket sort element.
///
/// `slice::sort_unstable_by` picks its small-sort and partition routines from
/// `size_of::<T>()`, `T: Copy` and `T: Freeze`, so equal-key elements end up in
/// an order that depends on the element type. Peaks used to be sorted as
/// 16-byte `IndexedPeak<u32 cycle>` values; this key keeps that size and those
/// traits, so ties resolve exactly as before and indexed output is unchanged.
#[derive(Debug, Clone, Copy)]
struct BucketSortKey {
    mz: f32,
    slot: u32,
    mobility: MobInt,
    cycle: u32,
}

const _: () = assert!(size_of::<BucketSortKey>() == 16);

/// Sorted, bucketed columns plus the bookkeeping `IndexedPeakGroup` needs.
struct BucketedColumns<T: RTIndex> {
    cols: PeakColumns<T>,
    bucket_mz_ranges: Vec<TupleRange<f32>>,
    sorting_time: std::time::Duration,
    bucketing_time: std::time::Duration,
}

/// Sort peaks by m/z, cut them into `bucket_size` buckets, and sort each bucket
/// by (cycle, mobility).
///
/// Works on the SoA columns through a permutation: an 8-byte `(mz, slot)` pair
/// per peak is sorted, then each column is gathered into its final order. Peak
/// extra memory is the pairs plus one gathered column, instead of a 16-byte AoS
/// copy of every peak next to the SoA one.
///
/// When `check_sorted` is set and the input already passes the bucket-sorted
/// heuristic (a freshly loaded index), no sort happens.
fn sort_into_buckets<T: RTIndex>(
    source: UnsortedColumns<'_, T>,
    bucket_size: usize,
    mz_order: MzOrder,
    check_sorted: bool,
) -> BucketedColumns<T> {
    assert!(bucket_size > 0, "bucket_size must be > 0");
    let st = std::time::Instant::now();
    let view = source.view();
    // An empty group has no buckets; it takes the no-sort path either way.
    let skip_sort = view.is_empty()
        || (check_sorted && is_bucket_sorted_heuristic(view.mz(), view.cycle_index(), bucket_size));
    if skip_sort {
        let bucket_mz_ranges = bucket_mz_ranges_by_scan(view.mz(), bucket_size);
        let sorting_time = st.elapsed();
        let cols = match source {
            UnsortedColumns::Owned(cols) => cols,
            UnsortedColumns::Borrowed(cols) => cols.clone(),
        };
        return BucketedColumns {
            cols,
            bucket_mz_ranges,
            sorting_time,
            bucketing_time: std::time::Duration::ZERO,
        };
    }

    let mut order = sort_pairs_by_mz(view.mz(), mz_order);
    let sorting_time = st.elapsed();
    let st = std::time::Instant::now();
    let bucket_mz_ranges = sort_buckets_by_cycle(&mut order, view, bucket_size);
    let cols = match source {
        UnsortedColumns::Owned(cols) => gather_owned(cols, &order),
        UnsortedColumns::Borrowed(cols) => gather_borrowed(cols, &order),
    };
    assert!(
        {
            let sorted = cols.view();
            is_bucket_sorted_heuristic(sorted.mz(), sorted.cycle_index(), bucket_size)
        },
        "Peaks should be bucket sorted after bucketing step"
    );
    BucketedColumns {
        cols,
        bucket_mz_ranges,
        sorting_time,
        bucketing_time: st.elapsed(),
    }
}

/// `(mz, slot)` for every peak, sorted by m/z.
///
/// rayon's parallel pdqsort decides every move from comparison results and the
/// slice length alone (element size only scales pointer arithmetic), so sorting
/// these pairs yields the same permutation as sorting the full peaks did.
fn sort_pairs_by_mz(mz: &[f32], mz_order: MzOrder) -> Vec<(f32, u32)> {
    let peak_count = u32::try_from(mz.len()).expect("a peak group holds at most u32::MAX peaks");
    let mut order: Vec<(f32, u32)> = Vec::with_capacity(mz.len());
    order.extend(mz.iter().copied().zip(0..peak_count));
    match mz_order {
        MzOrder::Partial => order.par_sort_unstable_by(|x, y| x.0.partial_cmp(&y.0).unwrap()),
        MzOrder::Total => order.par_sort_unstable_by(|x, y| x.0.total_cmp(&y.0)),
    }
    assert_eq!(order.len(), mz.len());
    assert!(
        order.first().unwrap().0 <= order.last().unwrap().0,
        "Peaks should be sorted by m/z after sorting step"
    );
    order
}

/// Sort each `bucket_size` chunk of `order` by (cycle, mobility), in place, and
/// return each bucket's m/z range (first and last m/z before the bucket sort).
fn sort_buckets_by_cycle<T: RTIndex>(
    order: &mut [(f32, u32)],
    columns: PeakColumnsView<'_, T>,
    bucket_size: usize,
) -> Vec<TupleRange<f32>> {
    assert_eq!(columns.len(), order.len());
    let cycle_index = columns.cycle_index();
    let scratch_capacity = bucket_size.min(order.len());
    let ranges: Vec<TupleRange<f32>> = order
        .par_chunks_mut(bucket_size)
        .map_init(
            || Vec::with_capacity(scratch_capacity),
            |scratch: &mut Vec<BucketSortKey>, chunk| {
                let start = chunk.first().unwrap().0;
                let end = chunk.last().unwrap().0;
                scratch.clear();
                scratch.extend(chunk.iter().map(|&(mz, slot)| {
                    let slot_index = usize::try_from(slot).expect("slot fits usize");
                    BucketSortKey {
                        mz,
                        slot,
                        mobility: columns.mobility_at(slot_index),
                        cycle: cycle_index[slot_index].as_u32(),
                    }
                }));
                scratch.sort_unstable_by(|x, y| {
                    x.cycle.cmp(&y.cycle).then(x.mobility.cmp(&y.mobility))
                });
                for (target, key) in chunk.iter_mut().zip(scratch.iter()) {
                    *target = (key.mz, key.slot);
                }
                TupleRange::try_new(start, end).expect("Incoming vec should have been sorted")
            },
        )
        .collect();
    assert_eq!(ranges.len(), order.len().div_ceil(bucket_size));
    ranges
}

/// Bucket m/z ranges of an already bucket-sorted column (min/max per bucket).
fn bucket_mz_ranges_by_scan(mz: &[f32], bucket_size: usize) -> Vec<TupleRange<f32>> {
    mz.par_chunks(bucket_size)
        .map(|chunk| {
            let mut start = f32::MAX;
            let mut end = f32::MIN;
            for &value in chunk {
                if value < start {
                    start = value;
                }
                if value > end {
                    end = value;
                }
            }
            TupleRange::try_new(start, end).expect("Incoming vec should have been sorted")
        })
        .collect()
}

/// Copy `source` into the order given by `order`'s slots.
fn gather<X: Copy + Send + Sync>(source: &[X], order: &[(f32, u32)]) -> Vec<X> {
    assert_eq!(source.len(), order.len());
    let target: Vec<X> = order
        .par_iter()
        .map(|&(_, slot)| source[usize::try_from(slot).expect("slot fits usize")])
        .collect();
    assert_eq!(target.len(), order.len());
    target
}

/// Gather each column, freeing the unsorted one before the next is built.
fn gather_owned<T: RTIndex>(cols: PeakColumns<T>, order: &[(f32, u32)]) -> PeakColumns<T> {
    let PeakColumns {
        mz,
        intensity,
        mobility,
        cycle_index,
    } = cols;
    let mz_sorted = gather(&mz, order);
    drop(mz);
    let intensity_sorted = gather(&intensity, order);
    drop(intensity);
    let mobility_sorted = mobility.map(|mobility| gather(&mobility, order));
    let cycle_index_sorted = gather(&cycle_index, order);
    drop(cycle_index);
    PeakColumns {
        mz: mz_sorted,
        intensity: intensity_sorted,
        mobility: mobility_sorted,
        cycle_index: cycle_index_sorted,
    }
}

fn gather_borrowed<T: RTIndex>(cols: &PeakColumns<T>, order: &[(f32, u32)]) -> PeakColumns<T> {
    PeakColumns {
        mz: gather(&cols.mz, order),
        intensity: gather(&cols.intensity, order),
        mobility: cols
            .mobility
            .as_ref()
            .map(|mobility| gather(mobility, order)),
        cycle_index: gather(&cols.cycle_index, order),
    }
}

/// Pre-convert an `f16` mobility query range to validated `MobInt` bounds.
/// Hoisted out of the inner scan so the filter loop does a raw u16 compare.
#[inline]
fn im_range_to_mob_bounds(
    im_range: OptionallyRestricted<TupleRange<f16>>,
) -> OptionallyRestricted<(MobInt, MobInt)> {
    im_range.map(|r| {
        let lo = MobInt::from_f16(r.start()).expect("im lo must be non-neg non-NaN");
        let hi = MobInt::from_f16(r.end()).expect("im hi must be non-neg non-NaN");
        (lo, hi)
    })
}

/// Heuristic check that columns are already bucket-sorted (mz-monotonic
/// buckets, cycle-sorted within). Cheap enough to run on every build to skip
/// the sort when the input came from a round-trip.
#[instrument(level = "info", skip_all, fields(num_peaks = mz.len(), result))]
fn is_bucket_sorted_heuristic<T: RTIndex>(
    mz: &[f32],
    cycle_index: &[T],
    bucket_size: usize,
) -> bool {
    assert_eq!(mz.len(), cycle_index.len());
    // 1. max mz of each bucket <= min mz of the next bucket
    // 2. each bucket is sorted by cycle_index (fully checked on bucket 0,
    //    first/last only on later buckets -- cheap heuristic)
    let mut last_max = f32::MIN;
    let buckets_ordered = mz.chunks(bucket_size).all(|bucket| {
        let curr_min = bucket.iter().copied().fold(f32::INFINITY, f32::min);
        if curr_min < last_max {
            return false;
        }
        last_max = bucket.iter().copied().fold(f32::NEG_INFINITY, f32::max);
        true
    });
    if !buckets_ordered {
        tracing::Span::current().record("result", false);
        return false;
    }

    let internally_sorted_heuristic: bool =
        cycle_index
            .chunks(bucket_size)
            .enumerate()
            .all(|(i, bucket)| {
                if i == 0 {
                    return bucket.windows(2).all(|w| w[0] <= w[1]);
                }
                bucket.last().unwrap() >= bucket.first().unwrap()
            });

    tracing::Span::current().record("result", internally_sorted_heuristic);
    internally_sorted_heuristic
}

/// Chunk size for the staged autovec path. 8 hits AVX2 (8×f32) and unrolls NEON
/// (4×f32 × 2); the remainder falls through to a scalar tail. Pinned to 8
/// because [`scan_bucket_slice`] walks the mask as a `u64`.
const SCAN_CHUNK: usize = 8;
const _: () = assert!(
    SCAN_CHUNK == 8,
    "scan_bucket_slice packs the lane mask into a u64"
);

#[inline(always)]
fn apply_mz_mask<const N: usize>(
    mask: &mut [bool; N],
    mz_chunk: &[f32; N],
    range: TupleRange<f32>,
) {
    let lo = range.start();
    let hi = range.end();
    for i in 0..N {
        let v = mz_chunk[i];
        mask[i] = lo <= v && v <= hi;
    }
}

#[inline(always)]
fn apply_mob_mask<const N: usize>(
    mask: &mut [bool; N],
    mob_chunk: &[MobInt; N],
    lo: MobInt,
    hi: MobInt,
) {
    for i in 0..N {
        let v = mob_chunk[i];
        mask[i] &= lo <= v && v <= hi;
    }
}

/// Per-bucket inner scan for `for_each_peak`. `mz_filter = Unrestricted` means
/// "the whole bucket is known to be inside the query mz range, skip the per-peak
/// mz compare". With `#[inline(always)]` + the `OptionallyRestricted` split at
/// each call site, LLVM specializes two code paths -- one that branches on mz per
/// peak, one that doesn't.
///
/// Each filter reads only the column it needs (mz or mobility). The full
/// `IndexedPeak<T>` is materialized on survivors before calling `f`, so the
/// callback sees the same `&IndexedPeak<T>` API as the AoS version. LLVM SROA
/// elides the temporary struct when the callback reads a single field.
#[inline(always)]
fn scan_bucket_slice<T, M, F>(
    view: LaneView<'_, T, M>,
    mz_filter: OptionallyRestricted<TupleRange<f32>>,
    im_bounds: OptionallyRestricted<(MobInt, MobInt)>,
    f: &mut F,
    local: &mut FepLocal,
) where
    T: RTIndex + Copy,
    M: MobilityLane,
    F: FnMut(&IndexedPeak<T>),
{
    const N: usize = SCAN_CHUNK;
    let (chunks, tail) = view.as_chunks::<N>();

    // Bulk chunked path: fixed-N mask compute is autovec-friendly.
    // Unrestricted filters leave the mask at [true; N] and the counter
    // tallies N; `count_*_mask` methods are compiled out without the
    // `query-instr` feature.
    for chunk in chunks {
        let mut mask = [true; N];
        if let Restricted(r) = mz_filter {
            apply_mz_mask::<N>(&mut mask, chunk.mz, r);
        }
        local.count_after_mz_mask::<N>(&mask);
        if let Restricted((lo, hi)) = im_bounds {
            chunk.mobility.retain_in_range(&mut mask, lo, hi);
        }
        local.count_after_im_mask::<N>(&mask);
        // Walk the mask as one integer: one branch per *passing* lane. `bool` is
        // one byte valued 0 or 1, so a passing lane is a single set bit at
        // `8 * lane`, and `bits & (bits - 1)` clears it.
        let mut bits = u64::from_le_bytes(mask.map(u8::from));
        while bits != 0 {
            let i = (bits.trailing_zeros() >> 3) as usize;
            bits &= bits - 1;
            let peak = chunk.materialize(i);
            f(&peak);
        }
    }

    // Tail scalar scan over remainder < N.
    let im_ok = |m: MobInt| match im_bounds {
        Restricted((lo, hi)) => lo <= m && m <= hi,
        Unrestricted => true,
    };
    for (i, &mz) in tail.mz.iter().enumerate() {
        let mz_pass = match mz_filter {
            Restricted(r) => r.contains(mz),
            Unrestricted => true,
        };
        if !mz_pass {
            continue;
        }
        local.bump_after_mz(1);
        if !im_ok(tail.mobility.get(i)) {
            continue;
        }
        local.bump_after_im();
        let peak = tail.materialize(i);
        f(&peak);
    }
}

impl<T: RTIndex> IndexedPeakGroup<T> {
    /// From the lowest to the highest m/z with a peak; `None` without peaks.
    pub fn mz_range(&self) -> Option<TupleRange<f32>> {
        let (first, last) = (
            self.bucket_mz_ranges.first()?,
            self.bucket_mz_ranges.last()?,
        );
        Some(TupleRange::try_new(first.start(), last.end()).expect("buckets ascend in m/z"))
    }

    /// Query peaks based on m/z, rt, and im ranges.
    ///
    /// Returns an iterator of owned `IndexedPeak<T>` -- peaks are materialized
    /// from the SoA columns on demand.
    pub fn query_peaks(
        &self,
        mz_range: TupleRange<f32>,
        cycle_range: OptionallyRestricted<TupleRange<T>>,
        im_range: OptionallyRestricted<TupleRange<f16>>,
    ) -> impl Iterator<Item = IndexedPeak<T>> {
        QueryPeaksIterator::new(self, mz_range, cycle_range, im_range)
    }

    /// Callback-style peak scan. Mirrors `query_peaks` but fuses the
    /// consumer body into the inner bucket loop -- no
    /// `Iterator::next` call boundary per peak. Per the flamegraph,
    /// `QueryPeaksIterator::next` takes ~63% of wall at
    /// `RAYON_NUM_THREADS=1`; inlining the consumer via `#[inline]`
    /// lets LLVM schedule the mz/im filter + user body as a single
    /// basic block.
    ///
    /// The mobility layout is matched here, once per call; each arm runs a
    /// scan monomorphized for that layout.
    #[inline]
    pub fn for_each_peak<F>(
        &self,
        mz_range: TupleRange<f32>,
        cycle_range: OptionallyRestricted<TupleRange<T>>,
        im_range: OptionallyRestricted<TupleRange<f16>>,
        f: F,
    ) where
        F: FnMut(&IndexedPeak<T>),
    {
        let im_bounds = im_range_to_mob_bounds(im_range);
        let find = |cycles: &[T]| match cycle_range {
            Restricted(range) => find_cycle_range(cycles, range),
            Unrestricted => 0..cycles.len(),
        };
        match self.cols.mobility.as_deref() {
            Some(mobility) => {
                let lane = StoredMobility(mobility);
                self.for_each_peak_in(lane, mz_range, im_bounds, find, f);
            }
            None => {
                let lane = ConstMobility(mobility_sentinel());
                self.for_each_peak_in(lane, mz_range, im_bounds, find, f);
            }
        }
    }

    /// [`Self::for_each_peak`] for many m/z queries over the same few cycles:
    /// `hint` carries where they sit from one bucket to the next.
    pub fn for_each_peak_near<F>(
        &self,
        hint: &mut CycleHint,
        mz_range: TupleRange<f32>,
        cycle_range: TupleRange<T>,
        im_range: OptionallyRestricted<TupleRange<f16>>,
        f: F,
    ) where
        F: FnMut(&IndexedPeak<T>),
    {
        let im_bounds = im_range_to_mob_bounds(im_range);
        let find = |cycles: &[T]| find_cycle_range_near(cycles, cycle_range, hint);
        match self.cols.mobility.as_deref() {
            Some(mobility) => {
                self.for_each_peak_in(StoredMobility(mobility), mz_range, im_bounds, find, f);
            }
            None => {
                let lane = ConstMobility(mobility_sentinel());
                self.for_each_peak_in(lane, mz_range, im_bounds, find, f);
            }
        }
    }

    /// `find_rows` gives the rows to read of a bucket, from its cycle column.
    #[inline(always)]
    fn for_each_peak_in<M, F>(
        &self,
        mobility: M,
        mz_range: TupleRange<f32>,
        im_bounds: OptionallyRestricted<(MobInt, MobInt)>,
        mut find_rows: impl FnMut(&[T]) -> std::ops::Range<usize>,
        mut f: F,
    ) where
        M: MobilityLane,
        F: FnMut(&IndexedPeak<T>),
    {
        let mut local = FepLocal::default();
        let columns = LaneView {
            mz: &self.cols.mz,
            intensity: &self.cols.intensity,
            mobility,
            cycle_index: &self.cols.cycle_index,
        };
        let bucket_range = self.query_bucket_range(mz_range);
        for bucket_idx in bucket_range {
            let Some(bucket_rows) = self.get_bucket_range(bucket_idx) else {
                continue;
            };
            let bucket = columns.slice(bucket_rows);
            // Bucket fully inside query mz -> skip per-peak mz compare.
            // `scan_bucket_slice` has two specialized bodies the LLVM
            // inliner folds the `OptionallyRestricted` match down to.
            let bucket_mz_contained = mz_range.encloses(self.bucket_mz_ranges[bucket_idx]);
            local.bump_bucket(bucket_mz_contained);
            let rows = find_rows(bucket.cycle_index);
            local.bump_in_cycle(rows.len() as u32);
            let sub = bucket.slice(rows);
            if bucket_mz_contained {
                scan_bucket_slice(sub, Unrestricted, im_bounds, &mut f, &mut local);
            } else {
                scan_bucket_slice(sub, Restricted(mz_range), im_bounds, &mut f, &mut local);
            }
        }
        local.flush();
    }

    /// Create a new IndexedPeakGroup from a vector of peaks.
    ///
    /// The peaks are moved into SoA columns and then go through the canonical
    /// sort (see [`Self::new_from_soa`]).
    ///
    /// NOTE: This internally uses `par_sort_unstable` to sort the peaks
    /// so in theory it should not be called within a parallel loop.
    #[instrument(level = "info", skip_all, fields(num_peaks = peaks.len()))]
    pub(crate) fn new(
        peaks: Vec<IndexedPeak<T>>,
        cycle_to_rt_ms: CycleToRTMapping<T>,
        bucket_size: usize,
    ) -> (Self, IndexedPeakGroupStats) {
        let cols = flush_aos_to_soa(peaks);
        Self::new_from_soa(cols, cycle_to_rt_ms, bucket_size)
    }

    /// Construct from owned SoA columns.
    ///
    /// This is the **canonical** way to build an IndexedPeakGroup - all bucketing
    /// logic lives in [`sort_into_buckets`] to ensure consistency. Already
    /// bucket-sorted input (a freshly loaded index) skips the sort.
    pub(crate) fn new_from_soa(
        cols: PeakColumns<T>,
        cycle_to_rt_ms: CycleToRTMapping<T>,
        bucket_size: usize,
    ) -> (Self, IndexedPeakGroupStats) {
        Self::from_unsorted(UnsortedColumns::Owned(cols), cycle_to_rt_ms, bucket_size)
    }

    /// Construct from a borrowed scratch buffer that the caller reuses for the
    /// next group. The group gets its own exactly sized columns.
    #[instrument(level = "info", skip_all, fields(num_peaks = scratch.len()))]
    #[cfg_attr(not(feature = "mzdata"), allow(dead_code))]
    pub(crate) fn new_from_scratch(
        scratch: &PeakColumns<T>,
        cycle_to_rt_ms: CycleToRTMapping<T>,
        bucket_size: usize,
    ) -> (Self, IndexedPeakGroupStats) {
        Self::from_unsorted(
            UnsortedColumns::Borrowed(scratch),
            cycle_to_rt_ms,
            bucket_size,
        )
    }

    fn from_unsorted(
        source: UnsortedColumns<'_, T>,
        cycle_to_rt_ms: CycleToRTMapping<T>,
        bucket_size: usize,
    ) -> (Self, IndexedPeakGroupStats) {
        {
            let view = source.view();
            // Cheap but worth it -- <40ms even on Hela.
            assert!(view.intensity().iter().all(|&x| x >= 0.0));
            let cycle_count = u32::try_from(cycle_to_rt_ms.len()).expect("cycle count fits u32");
            assert!(cycle_count > 0, "a peak group needs a cycle to RT mapping");
            let max_cycle = T::new(cycle_count - 1);
            assert!(view.cycle_index().iter().all(|&x| x <= max_cycle));
        }
        let BucketedColumns {
            cols,
            bucket_mz_ranges,
            sorting_time,
            bucketing_time,
        } = sort_into_buckets(source, bucket_size, MzOrder::Partial, true);

        let tmp = Self {
            cols,
            bucket_size,
            bucket_mz_ranges,
            cycle_to_rt_ms,
            frame_present: None,
            frame_mz: std::sync::OnceLock::new(),
        };
        let stats = IndexedPeakGroupStats {
            num_peaks: tmp.num_peaks(),
            num_buckets: tmp.bucket_mz_ranges.len(),
            memory_usage_bytes: tmp.aproximate_memory_usage(),
            sorting_time,
            bucketing_time,
        };
        (tmp, stats)
    }

    /// Borrow the four SoA columns as aligned slices.
    pub(crate) fn columns(&self) -> PeakColumnsView<'_, T> {
        self.cols.view()
    }

    /// Set one presence flag per cycle on a group whose RT mapping is already built.
    #[doc(hidden)]
    pub fn with_frame_presence(mut self, frame_present: Vec<bool>) -> Self {
        assert_eq!(frame_present.len(), self.cycle_to_rt_ms.len());
        self.frame_present = Some(frame_present);
        self
    }

    /// Rebuild the bucket layout at a different `new_bucket_size`.
    ///
    /// Consumes `self` and returns a new `IndexedPeakGroup` with the
    /// same peaks, re-chunked. Useful to adjust bucket granularity
    /// between query stages: narrow-tolerance queries (Phase 3) prefer
    /// small buckets, wide queries (Phase 1) tolerate larger ones.
    ///
    /// Cost: one O(N log N) m/z sort of `(mz, slot)` pairs, a cycle sort per
    /// bucket, then one gather per column (see `sort_into_buckets`).
    pub fn rebucket(self, new_bucket_size: usize) -> Self {
        assert!(new_bucket_size > 0, "bucket_size must be > 0");
        if new_bucket_size == self.bucket_size {
            return self;
        }
        let Self {
            cols,
            cycle_to_rt_ms,
            frame_present,
            frame_mz,
            bucket_mz_ranges: _,
            bucket_size: _,
        } = self;
        let BucketedColumns {
            cols,
            bucket_mz_ranges,
            sorting_time: _,
            bucketing_time: _,
        } = sort_into_buckets(
            UnsortedColumns::Owned(cols),
            new_bucket_size,
            MzOrder::Total,
            false,
        );
        Self {
            cols,
            bucket_mz_ranges,
            bucket_size: new_bucket_size,
            cycle_to_rt_ms,
            frame_present,
            frame_mz,
        }
    }

    /// Decompose into raw SoA columns plus metadata. Inverse of `new_from_soa`
    /// in shape (no re-sort).
    pub fn unpack(self) -> (PeakColumns<T>, Vec<u32>, usize, Vec<TupleRange<f32>>) {
        let Self {
            cols,
            bucket_mz_ranges,
            bucket_size,
            cycle_to_rt_ms,
            ..
        } = self;
        (cols, cycle_to_rt_ms.unpack(), bucket_size, bucket_mz_ranges)
    }

    /// Create a new IndexedPeakGroup for testing purposes.
    ///
    /// I only make this public for testing - in real use cases
    /// You should never be used
    #[doc(hidden)]
    pub fn testing_new(
        peaks: Vec<IndexedPeak<T>>,
        cycle_to_rt_ms: CycleToRTMapping<T>,
        bucket_size: usize,
    ) -> (Self, IndexedPeakGroupStats) {
        if cfg!(test) {
            panic!("Not intended to run in production code")
        }
        Self::new(peaks, cycle_to_rt_ms, bucket_size)
    }

    fn aproximate_memory_usage(&self) -> usize {
        let self_mem = std::mem::size_of::<Self>();
        let bucket_mem =
            std::mem::size_of::<TupleRange<f32>>() * (self.bucket_mz_ranges.capacity());
        // All columns have equal length; use the row count × per-peak bytes.
        let col_mem = self.cols.len() * self.cols.bytes_per_peak();
        self_mem + bucket_mem + col_mem + self.frame_mz.get().map_or(0, alloc_track::flat_vec_bytes)
    }

    /// Return a vec of tuples, where each tuple is (frame_index, cycle_index, rt_ms)
    ///
    /// We define each cycle as an occurrence of an MS1 frame.
    /// So if we have              [MS2, MS1, MS2, MS2, MS1, MS2]
    /// the cycle indices would be [  0,   1,   1,   1,   2,   2]
    /// TODO: consider if we want to assign the index to the "closest" MS1 frame
    ///      instead of the previous one.
    fn get_frame_indices_matching(
        frame_reader: &TdfFrameReader,
        cycles: &CycleTable,
        filter: impl Fn(&FrameInfo) -> bool + Sync,
        allow_gaps: bool,
    ) -> Vec<(usize, u32, u32)> {
        let mut indices: Vec<_> = frame_reader.iter_indices().collect();
        indices.sort_unstable();
        let mut out = Vec::with_capacity(indices.len());
        let mut last_pushed_cycle = None;
        for i in indices {
            // Frames of dropped cycles are excluded from every group alike.
            let Some(cycle_index) = cycles.cycle_of(i) else {
                continue;
            };
            let meta = frame_reader.get_info(i).unwrap();
            if filter(&meta) {
                if let Some(last_cycle) = last_pushed_cycle
                    && last_cycle == cycle_index
                {
                    warn!(
                        "Found multiple frames in the same cycle,
                        skipping the non-first ones (cycle: {}, rt: {})
                        this might point to an error when collecting the data
                        (missing ms1 frame)
                        ",
                        last_cycle,
                        meta.rt_in_seconds(),
                    );
                    continue;
                }
                let rt_ms = (meta.rt_in_seconds() * 1000.0).round() as u32;
                out.push((i, cycle_index, rt_ms));
                last_pushed_cycle = Some(cycle_index);
            }
        }
        // MS1 defines the cycle axis. Individual MS2 groups can omit cycles.
        out.windows(2).for_each(|w| {
            // Note: These are assertions instead of errors because
            // they are invariants I am checking, not recoverable errors, none of the logic
            // after this point would make sense if this is not true.
            //
            // This checks that whatever filter is used returns only a single frame within each
            // cycle ...
            assert!(
                w[0].1 < w[1].1,
                "Cycle indices should be strictly increasing, {:?} vs {:?}",
                w[0],
                w[1],
            );
            assert!(
                w[0].2 <= w[1].2,
                "Retention times should be non-decreasing, {:?} vs {:?}",
                w[0],
                w[1],
            );
            if !allow_gaps {
                assert_eq!(
                    w[1].1 - w[0].1,
                    1,
                    "MS1 cycle indices must be consecutive: {} and {}",
                    w[0].1,
                    w[1].1,
                );
            }
        });

        out
    }

    /// Read frames from a FrameReader that match a given filter function.
    #[tracing::instrument(level = "debug", skip_all)]
    fn read_with_filter(
        frame_reader: &TdfFrameReader,
        cycles: &CycleTable,
        calibration: &RunCalibration,
        filter: impl Fn(&FrameInfo) -> bool + Sync,
        centroiding_config: CentroidingConfig,
        allow_gaps: bool,
    ) -> (Self, IndexedPeakGroupBuildingStats) {
        // I dont like this allocation but its not that big of a deal RN ...
        let indices = Self::get_frame_indices_matching(frame_reader, cycles, filter, allow_gaps);

        // I am still not sure what I prefer here ...
        // On the greater schme of things allocating a vec for every frame is not thaaaat bad
        // And according to benchmarks its actually faster than the lock + trim overhead
        //
        // use std::sync::{Arc, Mutex};
        // let total_peaks_estimate = indices.len() * 20_000; // assuming max 20k peaks per frame post-centroid
        // let all_peaks = Arc::new(Mutex::new(Vec::with_capacity(total_peaks_estimate)));

        let mz_median = calibration.mz_converter_median().unwrap();
        let im_median = calibration.im_converter_median().unwrap();
        let st = std::time::Instant::now();
        let _x = indices
            .par_iter()
            .with_min_len(200)
            .map_init(
                || PeakCentroider::with_capacity(500_000, centroiding_config, mz_median, im_median),
                |centroider, idx_tpl| {
                    let (idx, cycle_index, _rt_ms) = *idx_tpl;
                    let frame = match frame_reader.get_frame(idx) {
                        Ok(frame) => frame,
                        Err(error) => {
                            warn!(frame_index = idx, %error, "Skipping unreadable frame");
                            return Err(());
                        }
                    };
                    let frame_id = frame.info().index();
                    let mz_converter = calibration.mz_converter(frame_id).unwrap();
                    let im_converter = calibration.im_converter(frame_id).unwrap();

                    let (reason, peaks_iter) = centroider.centroid_frame(&frame);
                    let tmp = peaks_iter.map(|peak| {
                        let mz =
                            ConvertableDomain::convert(&mz_converter, peak.tof_index as f64) as f32;
                        let mobility_ook0 = f16::from_f64(ConvertableDomain::convert(
                            &im_converter,
                            peak.scan_index as f64,
                        ));
                        let intensity = peak.corrected_intensity as f32;
                        IndexedPeak {
                            mz,
                            intensity,
                            mobility_ook0,
                            cycle_index: T::new(cycle_index),
                        }
                    });
                    // let res_arc = all_peaks.clone();
                    // let mut res = res_arc.lock().unwrap();
                    // res.extend(tmp);
                    Ok((tmp.collect::<Vec<IndexedPeak<T>>>(), reason))
                },
            )
            .map(|x| match x {
                Ok((x, summ)) => (1, 0, x, AggregatedClusteringSummary::from(summ)),
                Err(_) => (0, 1, Vec::new(), AggregatedClusteringSummary::new()),
            })
            .reduce(
                || (0, 0, Vec::new(), AggregatedClusteringSummary::new()),
                |mut a, mut b| {
                    a.2.append(&mut b.2);
                    let out_summ = a.3.combine(&b.3);
                    (a.0 + b.0, a.1 + b.1, a.2, out_summ)
                },
            );

        let read_time = st.elapsed();

        // let unwrapped_mutex = Arc::try_unwrap(all_peaks)
        //     .map_err(|_x| Err::<(), ()>(()))
        //     .unwrap();
        // let mut inner_vec = unwrapped_mutex.into_inner().unwrap();
        // inner_vec.shrink_to_fit();
        let mut inner_vec = _x.2;
        inner_vec.shrink_to_fit();
        let cycle_count = indices.last().map_or(0, |&(_, cycle, _)| {
            usize::try_from(cycle).expect("cycle index fits usize") + 1
        });
        let mut cycle_to_rt_ms = vec![0; cycle_count];
        let mut frame_present = allow_gaps.then(|| vec![false; cycle_count]);
        for (_i, cycle_idx, rt_ms) in indices {
            let cycle_idx = usize::try_from(cycle_idx).expect("cycle index fits usize");
            cycle_to_rt_ms[cycle_idx] = rt_ms;
            if let Some(present) = &mut frame_present {
                present[cycle_idx] = true;
            }
        }
        if let Some(present) = &frame_present {
            fill_missing_cycle_rts(&mut cycle_to_rt_ms, present);
        }

        // 2**12 = 4096 peaks per bucket
        let cycle_mapping = CycleToRTMapping::new(cycle_to_rt_ms);
        let (mut out, stats) = IndexedPeakGroup::new(inner_vec, cycle_mapping, 2usize.pow(12));
        if let Some(present) = frame_present {
            out = out.with_frame_presence(present);
        }
        (
            out,
            IndexedPeakGroupBuildingStats {
                indexing_stats: stats,
                clustering_stats: Some(_x.3),
                read_time,
            },
        )
    }

    /// Query the bucket indices that overlap with the given m/z range.
    fn query_bucket_range(&self, mz_range: TupleRange<f32>) -> std::ops::Range<usize> {
        // `<` not `<=`: `mz_range` is inclusive, so a bucket whose max mz
        // exactly equals the query's lower bound still contains matching peaks
        // and must not be skipped. Using `<=` dropped those peaks and made the
        // query result depend on bucket layout (see the invariance test).
        let start_idx = self
            .bucket_mz_ranges
            .partition_point(|x| x.end() < mz_range.start());
        let end_idx = start_idx
            + self.bucket_mz_ranges[start_idx..].partition_point(|x| x.start() <= mz_range.end());
        // TODO: test since multiple buckets can have the same start/end values.
        start_idx..end_idx
    }

    /// Get a specific bucket by its index.
    fn get_bucket(&self, bucket_idx: usize) -> Option<PeakColumnsView<'_, T>> {
        let r = self.get_bucket_range(bucket_idx)?;
        Some(self.cols.view().slice(r))
    }

    /// Total number of peaks.
    #[inline]
    pub fn num_peaks(&self) -> usize {
        self.cols.len()
    }

    /// Get the range of peak indices for a specific bucket index.
    fn get_bucket_range(&self, bucket_idx: usize) -> Option<std::ops::Range<usize>> {
        let start = bucket_idx * self.bucket_size;
        if start >= self.num_peaks() {
            return None;
        }
        let end = ((bucket_idx + 1) * self.bucket_size).min(self.num_peaks());
        Some(start..end)
    }

    fn print_glimpse(&self) {
        let num_buckets = self.bucket_mz_ranges.len();
        let num_peaks = self.num_peaks();
        let mem_usage = num_peaks * self.cols.bytes_per_peak();
        println!("IndexedPeakGroup Glimpse:");
        println!("  Number of peaks: {}", num_peaks);
        println!("  Number of buckets: {}", num_buckets);
        println!("  Bucket size: {}", self.bucket_size);
        println!(
            "  Estimated memory usage: {:.2} MB",
            mem_usage as f64 / (1024.0 * 1024.0)
        );
    }
}

#[derive(Debug)]
struct QueryPeaksIterator<'a, T: RTIndex> {
    indexed_window_group: &'a IndexedPeakGroup<T>,
    mz_range: TupleRange<f32>,
    cycle_range: OptionallyRestricted<TupleRange<T>>,
    im_bounds: OptionallyRestricted<(MobInt, MobInt)>,
    bucket_idx: usize,
    bucket_end: usize,
    position_in_bucket: usize,
    end_of_current_bucket: usize,
    current_bucket: Option<PeakColumnsView<'a, T>>,
}

impl<'a, T: RTIndex> QueryPeaksIterator<'a, T> {
    pub fn new(
        indexed_window_group: &'a IndexedPeakGroup<T>,
        mz_range: TupleRange<f32>,
        cycle_range: OptionallyRestricted<TupleRange<T>>,
        im_range: OptionallyRestricted<TupleRange<f16>>,
    ) -> Self {
        let bucket_range = indexed_window_group.query_bucket_range(mz_range);
        let im_bounds = im_range_to_mob_bounds(im_range);

        Self {
            indexed_window_group,
            mz_range,
            cycle_range,
            im_bounds,
            bucket_idx: bucket_range.start,
            bucket_end: bucket_range.end,
            position_in_bucket: 0,
            end_of_current_bucket: 0,
            current_bucket: None,
        }
    }
}

impl<'a, T: RTIndex + Copy> QueryPeaksIterator<'a, T> {
    // Advance to the next bucket that matches the m/z range.
    // None if there are no more buckets.
    // Returns the index of the advanced bucket.
    fn advance_bucket(&mut self) -> Option<usize> {
        if self.bucket_idx >= self.bucket_end {
            return None;
        }
        let curr_bucket = self
            .indexed_window_group
            .get_bucket(self.bucket_idx)
            .expect("Bucket index should be valid since we calculated the bucket range in new()");
        self.bucket_idx += 1;
        match self.cycle_range.as_ref() {
            Restricted(cycle_range) => {
                let rt_idx_range = curr_bucket.find_cycle_range(*cycle_range);
                self.position_in_bucket = rt_idx_range.start;
                self.end_of_current_bucket = rt_idx_range.end;
            }
            Unrestricted => {
                self.position_in_bucket = 0;
                self.end_of_current_bucket = curr_bucket.len();
            }
        }
        self.current_bucket = Some(curr_bucket);
        Some(self.bucket_idx - 1)
    }

    fn next_in_current_bucket(&mut self) -> Option<IndexedPeak<T>> {
        // Loop (not recurse) so long filter-reject streaks in dense spectra
        // don't blow the stack.
        while let Some(bucket) = self.current_bucket.as_ref() {
            if self.position_in_bucket >= self.end_of_current_bucket {
                return None;
            }

            let i = self.position_in_bucket;
            self.position_in_bucket += 1;

            if !self.mz_range.contains(bucket.mz()[i]) {
                continue;
            }
            let mob = bucket.mobility_at(i);
            let im_ok = match self.im_bounds {
                Restricted((lo, hi)) => lo <= mob && mob <= hi,
                Unrestricted => true,
            };
            if !im_ok {
                continue;
            }
            return Some(bucket.materialize(i));
        }
        None
    }
}

impl<'a, T: RTIndex + Copy> Iterator for QueryPeaksIterator<'a, T> {
    type Item = IndexedPeak<T>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let peak = self.next_in_current_bucket();
            if peak.is_some() {
                return peak;
            }
            match self.advance_bucket() {
                Some(_) => continue,
                None => return None,
            }
        }
    }
}

impl alloc_track::HeapSize for IndexedTimstofPeaks {
    fn heap_bytes(&self) -> usize {
        let Self {
            ms2_window_groups,
            ms1_peaks,
            mobility_axis: _,
            dropped_cycles,
            rejected_peaks: _,
            raw_checksum,
        } = self;
        let ms2_buffer = ms2_window_groups.capacity()
            * size_of::<(
                QuadrupoleIsolationScheme,
                IndexedPeakGroup<WindowCycleIndex>,
            )>();
        let ms2_groups: usize = ms2_window_groups
            .iter()
            .map(|(scheme, group)| scheme.heap_bytes() + group.heap_bytes())
            .sum();
        // `DroppedCycle` holds only scalars.
        let dropped = dropped_cycles.capacity() * size_of::<crate::cycles::DroppedCycle>();
        let checksum = raw_checksum.as_ref().map_or(0, String::capacity);
        ms2_buffer + ms2_groups + ms1_peaks.heap_bytes() + dropped + checksum
    }
}

impl<T: RTIndex> alloc_track::HeapSize for IndexedPeakGroup<T> {
    fn heap_bytes(&self) -> usize {
        let Self {
            cols,
            bucket_mz_ranges,
            bucket_size: _,
            cycle_to_rt_ms,
            frame_present,
            frame_mz,
        } = self;
        let frame_present = frame_present
            .as_ref()
            .map_or(0, alloc_track::flat_vec_bytes);
        cols.heap_bytes()
            + alloc_track::flat_vec_bytes(bucket_mz_ranges)
            + cycle_to_rt_ms.heap_bytes()
            + frame_present
            + frame_mz.get().map_or(0, alloc_track::flat_vec_bytes)
    }
}

impl<T: RTIndex> alloc_track::HeapSize for PeakColumns<T> {
    fn heap_bytes(&self) -> usize {
        let Self {
            mz,
            intensity,
            mobility,
            cycle_index,
        } = self;
        alloc_track::flat_vec_bytes(mz)
            + alloc_track::flat_vec_bytes(intensity)
            + mobility.as_ref().map_or(0, alloc_track::flat_vec_bytes)
            + alloc_track::flat_vec_bytes(cycle_index)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use half::f16;

    fn tuples_to_peaks<T: RTIndex>(data: &[(f32, f32, f32, u32)]) -> Vec<IndexedPeak<T>> {
        data.iter()
            .map(|&(mz, intensity, im, cycle_index)| IndexedPeak::<T> {
                mz,
                intensity,
                mobility_ook0: f16::from_f32(im),
                cycle_index: T::new(cycle_index),
            })
            .collect()
    }

    /// `metadata.json` alone yields the hull the loaded index reports, even
    /// with every peak shard gone.
    #[test]
    fn saved_index_fragmented_range_reads_metadata_only() {
        let rts = vec![100, 200];
        let (ms1, _) = IndexedPeakGroup::new(
            tuples_to_peaks(&[(500.0, 1.0, 1.0, 0)]),
            CycleToRTMapping::<MS1CycleIndex>::new(rts.clone()),
            4,
        );
        let group = |mz: f32| {
            IndexedPeakGroup::new(
                tuples_to_peaks(&[(mz, 1.0, 1.0, 0)]),
                CycleToRTMapping::<WindowCycleIndex>::new(rts.clone()),
                4,
            )
            .0
        };
        let narrow = QuadrupoleIsolationScheme::from_xxyy([(490.0, 510.0, 0.9, 1.1)].into_iter());
        let wide = QuadrupoleIsolationScheme::from_xxyy([(505.0, 530.5, 0.8, 1.0)].into_iter());
        let index = IndexedTimstofPeaks::from_parts(
            ms1,
            vec![(narrow, group(300.0)), (wide, group(310.0))],
        );
        let dir = tempfile::tempdir().unwrap();
        index.save_to_directory(dir.path()).unwrap();
        let location = || crate::StorageLocation::from_path(dir.path());
        let loaded = IndexedTimstofPeaks::load_from_storage(location()).unwrap();

        for entry in std::fs::read_dir(dir.path()).unwrap() {
            let path = entry.unwrap().path();
            if path.file_name().unwrap() != "metadata.json" {
                std::fs::remove_file(&path)
                    .or_else(|_| std::fs::remove_dir_all(&path))
                    .unwrap();
            }
        }
        let probed = IndexedTimstofPeaks::read_fragmented_range(location())
            .unwrap()
            .unwrap();
        assert_eq!(Some(probed), loaded.fragmented_range());
        assert_eq!(probed.as_tuple(), (490.0, 530.5));
    }

    fn bucket_sorted_aos(peaks: &[IndexedPeak<MS1CycleIndex>], bucket_size: usize) -> bool {
        let mz: Vec<f32> = peaks.iter().map(|p| p.mz).collect();
        let cycles: Vec<MS1CycleIndex> = peaks.iter().map(|p| p.cycle_index).collect();
        is_bucket_sorted_heuristic(&mz, &cycles, bucket_size)
    }

    /// The pre-SoA build: sort 16-byte `IndexedPeak`s by m/z, then each bucket
    /// by (cycle, mobility). Kept verbatim as the reference the SoA sort must
    /// reproduce bit for bit, ties included.
    fn legacy_aos_bucket_sort(
        mut peaks: Vec<IndexedPeak<MS1CycleIndex>>,
        bucket_size: usize,
        mz_order: MzOrder,
    ) -> (Vec<IndexedPeak<MS1CycleIndex>>, Vec<TupleRange<f32>>) {
        match mz_order {
            MzOrder::Partial => peaks.par_sort_unstable_by(|x, y| x.mz.partial_cmp(&y.mz).unwrap()),
            MzOrder::Total => peaks.par_sort_unstable_by(|x, y| x.mz.total_cmp(&y.mz)),
        }
        let ranges = peaks
            .par_chunks_mut(bucket_size)
            .map(|chunk| {
                let start = chunk.first().unwrap().mz;
                let end = chunk.last().unwrap().mz;
                chunk.sort_unstable_by(|x, y| {
                    x.cycle_index
                        .partial_cmp(&y.cycle_index)
                        .unwrap()
                        .then(x.mobility_ook0.partial_cmp(&y.mobility_ook0).unwrap())
                });
                TupleRange::try_new(start, end).unwrap()
            })
            .collect();
        (peaks, ranges)
    }

    /// Tie-heavy peaks: few distinct m/z, cycle and mobility values, so the sorts
    /// see long runs of equal keys and their tie order decides the output.
    fn tie_heavy_peaks(count: usize, seed: u64) -> Vec<IndexedPeak<MS1CycleIndex>> {
        use rand::{
            Rng,
            SeedableRng,
        };
        let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
        let mut peaks = Vec::with_capacity(count);
        for i in 0..count {
            peaks.push(IndexedPeak {
                mz: 400.0 + f32::from(rng.random_range(0u16..64)) * 0.25,
                intensity: i as f32,
                mobility_ook0: f16::from_f32(if rng.random_bool(0.5) { 1.0 } else { 0.9 }),
                cycle_index: MS1CycleIndex::new(rng.random_range(0u32..40)),
            });
        }
        peaks
    }

    /// The SoA build and `rebucket` must order peaks exactly as the legacy AoS
    /// build did, including the order of equal-key peaks: query results sum
    /// intensities in storage order, so a different tie order changes output
    /// bits.
    #[test]
    fn soa_sort_matches_legacy_aos_sort_on_ties() {
        let cycle_to_rt = CycleToRTMapping::<MS1CycleIndex>::new((0..40u32).collect());
        for (count, seed) in [(37usize, 1u64), (5_000, 2), (60_000, 3)] {
            let peaks = tie_heavy_peaks(count, seed);
            for bucket_size in [1usize, 7, 256, 4096] {
                let (expected, expected_ranges) =
                    legacy_aos_bucket_sort(peaks.clone(), bucket_size, MzOrder::Partial);
                let (group, _) =
                    IndexedPeakGroup::new(peaks.clone(), cycle_to_rt.clone(), bucket_size);
                let view = group.columns();
                let got: Vec<_> = (0..view.len()).map(|i| view.materialize(i)).collect();
                assert_eq!(
                    got, expected,
                    "build count={count} bucket_size={bucket_size}"
                );
                assert_eq!(group.bucket_mz_ranges, expected_ranges);

                // `rebucket` starts from the built layout, like production does.
                let (rebucketed_expected, rebucketed_ranges) =
                    legacy_aos_bucket_sort(expected.clone(), 3, MzOrder::Total);
                let rebucketed = group.rebucket(3);
                let view = rebucketed.columns();
                let got: Vec<_> = (0..view.len()).map(|i| view.materialize(i)).collect();
                assert_eq!(got, rebucketed_expected, "rebucket count={count}");
                assert_eq!(rebucketed.bucket_mz_ranges, rebucketed_ranges);
            }
        }
    }

    #[test]
    fn scratch_build_matches_owned_build() {
        let cycle_to_rt = CycleToRTMapping::<MS1CycleIndex>::new((0..40u32).collect());
        let peaks = tie_heavy_peaks(9_000, 4);
        let scratch = flush_aos_to_soa(peaks.clone());
        let (from_scratch, _) =
            IndexedPeakGroup::new_from_scratch(&scratch, cycle_to_rt.clone(), 256);
        let (owned, _) = IndexedPeakGroup::new(peaks, cycle_to_rt, 256);
        let a = from_scratch.columns();
        let b = owned.columns();
        assert_eq!(a.mz(), b.mz());
        assert_eq!(a.intensity(), b.intensity());
        assert_eq!(a.mobility(), b.mobility());
        assert_eq!(a.cycle_index(), b.cycle_index());
        assert_eq!(from_scratch.bucket_mz_ranges, owned.bucket_mz_ranges);
        // Exactly sized: no growth slack carried over from the scratch.
        assert_eq!(from_scratch.cols.mz.capacity(), scratch.len());
    }

    #[test]
    fn empty_group_builds_and_rebuckets() {
        let cycle_to_rt = CycleToRTMapping::<MS1CycleIndex>::new(vec![0]);
        let (group, _) = IndexedPeakGroup::new(Vec::new(), cycle_to_rt, 4);
        assert_eq!(group.num_peaks(), 0);
        assert!(group.bucket_mz_ranges.is_empty());
        let group = group.rebucket(2);
        assert_eq!(group.num_peaks(), 0);
    }

    /// The same peaks with every mobility at the sentinel, once with a stored
    /// column and once without.
    fn sentinel_and_absent_groups(
        peaks: &[IndexedPeak<MS1CycleIndex>],
    ) -> (
        IndexedPeakGroup<MS1CycleIndex>,
        IndexedPeakGroup<MS1CycleIndex>,
    ) {
        let cycle_to_rt = CycleToRTMapping::<MS1CycleIndex>::new((0..40u32).collect());
        let sentinel = f16::from_f32(MOBILITY_SENTINEL_OOK0);
        let with_column: Vec<_> = peaks
            .iter()
            .map(|p| IndexedPeak {
                mobility_ook0: sentinel,
                ..*p
            })
            .collect();
        let mut absent = PeakColumns::with_capacity(peaks.len(), MobilityLayout::Absent);
        for p in peaks {
            absent.push_without_mobility(p.mz, p.intensity, p.cycle_index);
        }
        let (stored, _) = IndexedPeakGroup::new(with_column, cycle_to_rt.clone(), 64);
        let (constant, _) = IndexedPeakGroup::new_from_scratch(&absent, cycle_to_rt, 64);
        assert_eq!(stored.cols.mobility_layout(), MobilityLayout::PerPeak);
        assert_eq!(constant.cols.mobility_layout(), MobilityLayout::Absent);
        (stored, constant)
    }

    /// A group without a mobility column answers every query exactly like one
    /// whose column holds the sentinel everywhere: same peaks, same order, same
    /// reported mobility, including restricted mobility ranges that do and do
    /// not contain the sentinel.
    #[test]
    fn absent_mobility_queries_like_a_sentinel_column() {
        let peaks = tie_heavy_peaks(5_000, 5);
        let (stored, constant) = sentinel_and_absent_groups(&peaks);
        assert_eq!(
            constant.cols.bytes_per_peak() + size_of::<MobInt>(),
            stored.cols.bytes_per_peak()
        );
        let im_ranges = [
            OptionallyRestricted::Unrestricted,
            OptionallyRestricted::Restricted(
                TupleRange::try_new(f16::from_f32(0.9), f16::from_f32(1.1)).unwrap(),
            ),
            OptionallyRestricted::Restricted(
                TupleRange::try_new(f16::from_f32(0.5), f16::from_f32(0.8)).unwrap(),
            ),
        ];
        let cycle_ranges = [
            OptionallyRestricted::Unrestricted,
            OptionallyRestricted::Restricted(
                TupleRange::try_new(MS1CycleIndex::new(3), MS1CycleIndex::new(21)).unwrap(),
            ),
        ];
        let mz_range = TupleRange::try_new(401.0f32, 410.3).unwrap();
        for im_range in im_ranges {
            for cycle_range in cycle_ranges {
                let collect = |group: &IndexedPeakGroup<MS1CycleIndex>| {
                    let mut out = Vec::with_capacity(peaks.len());
                    group.for_each_peak(mz_range, cycle_range, im_range, |p| out.push(*p));
                    out
                };
                assert_eq!(collect(&constant), collect(&stored));
                let iterated: Vec<_> = constant
                    .query_peaks(mz_range, cycle_range, im_range)
                    .collect();
                assert_eq!(iterated, collect(&stored));
            }
        }
    }

    /// A non-TIMS index saves the same file schema as before (a sentinel
    /// mobility column) and loads back without a mobility column.
    #[test]
    fn absent_mobility_round_trips_through_parquet() {
        let peaks = tie_heavy_peaks(3_000, 6);
        let (stored, constant) = sentinel_and_absent_groups(&peaks);
        let index = IndexedTimstofPeaks::from_parts(constant, vec![])
            .with_mobility_axis(MobilityAxis::Absent);
        let dir = tempfile::tempdir().unwrap();
        index.save_to_directory(dir.path()).unwrap();
        let loaded =
            IndexedTimstofPeaks::load_from_storage(crate::StorageLocation::from_path(dir.path()))
                .unwrap();
        assert_eq!(
            loaded.ms1_peaks.cols.mobility_layout(),
            MobilityLayout::Absent
        );
        let a = loaded.ms1_peaks.columns();
        let b = stored.columns();
        assert_eq!(a.mz(), b.mz());
        assert_eq!(a.intensity(), b.intensity());
        assert_eq!(a.cycle_index(), b.cycle_index());

        // The same file read as a TIMS run keeps the (sentinel) column.
        let path = dir.path().join("metadata.json");
        let mut metadata: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        metadata["mobility_kind"] = serde_json::json!("Ook0");
        std::fs::write(&path, serde_json::to_vec(&metadata).unwrap()).unwrap();
        let as_tims =
            IndexedTimstofPeaks::load_from_storage(crate::StorageLocation::from_path(dir.path()))
                .unwrap();
        let c = as_tims.ms1_peaks.columns();
        assert_eq!(c.mobility(), b.mobility());
    }

    #[test]
    fn cycle_index_past_u16_is_refused() {
        assert!(MS1CycleIndex::try_new(u32::from(u16::MAX)).is_some());
        assert!(MS1CycleIndex::try_new(u32::from(u16::MAX) + 1).is_none());
        assert!(WindowCycleIndex::try_new(1 << 20).is_none());
        let too_many: Vec<u32> = (0..=u32::from(u16::MAX) + 1).collect();
        let json = serde_json::to_string(&too_many).unwrap();
        assert!(serde_json::from_str::<CycleToRTMapping<MS1CycleIndex>>(&json).is_err());
        assert!(serde_json::from_str::<MS1CycleIndex>("65536").is_err());
    }
    #[test]
    fn ms2_rt_mapping_stays_sorted_with_a_gap() {
        let present = vec![true, false, true];
        let mut rts = vec![100, 0, 300];
        fill_missing_cycle_rts(&mut rts, &present);
        assert!(rts.is_sorted());
        assert_eq!(rts, [100, 200, 300]);

        let (ms1, _) = IndexedPeakGroup::new(
            tuples_to_peaks(&[(500.0, 1.0, 1.0, 0)]),
            CycleToRTMapping::<MS1CycleIndex>::new(rts.clone()),
            4,
        );
        let (ms2, _) = IndexedPeakGroup::new(
            tuples_to_peaks(&[(300.0, 1.0, 1.0, 0), (300.0, 1.0, 1.0, 2)]),
            CycleToRTMapping::new(rts),
            4,
        );
        let scheme = QuadrupoleIsolationScheme::from_xxyy([(490.0, 510.0, 0.9, 1.1)].into_iter());
        let index =
            IndexedTimstofPeaks::from_parts(ms1, vec![(scheme, ms2.with_frame_presence(present))]);
        let dir = tempfile::tempdir().unwrap();
        index.save_to_directory(dir.path()).unwrap();

        let assert_gap = || {
            let loaded = IndexedTimstofPeaks::load_from_storage(crate::StorageLocation::from_path(
                dir.path(),
            ))
            .unwrap()
            .rebucket(8);
            let group = &loaded.ms2_window_groups()[0].1;
            let cycle = WindowCycleIndex::new(1);
            assert_eq!(group.cycle_to_rt_ms.clone().unpack(), [100, 200, 300]);
            assert_eq!(group.cycle_to_rt_ms.ms_to_closest_index(200), cycle);
            assert!(group.has_frame(WindowCycleIndex::new(0)));
            assert!(!group.has_frame(cycle));
            assert!(group.has_frame(WindowCycleIndex::new(2)));
        };
        assert_gap();

        let path = dir.path().join("metadata.json");
        let mut metadata: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let group = metadata["ms2_window_groups"][0]["group_info"]
            .as_object_mut()
            .unwrap();
        group.remove("frame_present").unwrap();
        group.insert(
            "cycle_to_rt_ms".to_owned(),
            serde_json::json!([100, u32::MAX, 300]),
        );
        std::fs::write(&path, serde_json::to_vec(&metadata).unwrap()).unwrap();
        assert_gap();

        // A legacy cache whose acquired RTs go backwards cannot be repaired.
        metadata["ms2_window_groups"][0]["group_info"]["cycle_to_rt_ms"] =
            serde_json::json!([300, u32::MAX, 100]);
        std::fs::write(&path, serde_json::to_vec(&metadata).unwrap()).unwrap();
        assert!(
            IndexedTimstofPeaks::load_from_storage(crate::StorageLocation::from_path(dir.path()))
                .is_err()
        );
    }

    #[test]
    fn from_parts_defaults_to_ook0() {
        use crate::dimension::MobilityAxis;
        use crate::rt_mapping::CycleToRTMapping;
        let peaks = tuples_to_peaks::<MS1CycleIndex>(&[(100.0, 200.0, 1.0, 0u32)]);
        let (ms1_group, _) = IndexedPeakGroup::new(peaks, CycleToRTMapping::new(vec![0]), 4);
        let index = IndexedTimstofPeaks::from_parts(ms1_group, vec![]);
        assert_eq!(index.mobility_axis(), MobilityAxis::Ook0);
    }

    /// The matched-peak set returned by `for_each_peak` (the production query
    /// path) must NOT depend on `bucket_size` -- bucketing is an index-layout
    /// detail, not a filter. Regression guard for a bucket-boundary bug where
    /// `query_bucket_range` used `end() <= mz_range.start()` and dropped peaks
    /// at exactly the query's (inclusive) lower m/z bound. Stresses duplicated
    /// mz values at would-be chunk boundaries under several cycle/im filters.
    #[test]
    fn for_each_peak_is_bucket_size_invariant() {
        use crate::rt_mapping::CycleToRTMapping;

        let mzs = [
            100.0f32, 100.0, 100.0, 100.5, 100.5, 101.0, 101.0, 101.0, 101.0, 102.0, 103.0, 103.0,
        ];
        let mut data: Vec<(f32, f32, f32, u32)> = Vec::new();
        let mut n = 0u32;
        for (i, &mz) in mzs.iter().enumerate() {
            for k in 0..3u32 {
                let im = 0.8 + 0.1 * (((i as u32 + k) % 5) as f32);
                data.push((mz, 10.0 + n as f32, im, n % 10));
                n += 1;
            }
        }
        let cycle_to_rt = CycleToRTMapping::new((0..10u32).map(|c| c * 1000).collect());
        let peaks = tuples_to_peaks::<MS1CycleIndex>(&data);

        let mz_windows = [
            (99.0f32, 104.0f32),
            (100.0, 101.0),
            (100.5, 101.0),
            (100.4, 100.6),
            (101.0, 101.0),
            (102.5, 103.0),
        ];
        let cycle_opts = [
            OptionallyRestricted::Unrestricted,
            OptionallyRestricted::Restricted(
                TupleRange::try_new(MS1CycleIndex::new(2), MS1CycleIndex::new(7)).unwrap(),
            ),
        ];
        let im_opts = [
            OptionallyRestricted::Unrestricted,
            OptionallyRestricted::Restricted(
                TupleRange::try_new(f16::from_f32(0.85), f16::from_f32(1.05)).unwrap(),
            ),
        ];

        let collect = |bs: usize,
                       mzr: TupleRange<f32>,
                       cr: OptionallyRestricted<TupleRange<MS1CycleIndex>>,
                       imr: OptionallyRestricted<TupleRange<f16>>|
         -> Vec<IndexedPeak<MS1CycleIndex>> {
            let (g, _) = IndexedPeakGroup::new(peaks.clone(), cycle_to_rt.clone(), bs);
            let mut out = Vec::new();
            g.for_each_peak(mzr, cr, imr, |p| out.push(*p));
            out.sort_by(|a, b| {
                a.mz.total_cmp(&b.mz)
                    .then(a.cycle_index.as_u32().cmp(&b.cycle_index.as_u32()))
                    .then(
                        a.mobility_ook0
                            .to_f32()
                            .total_cmp(&b.mobility_ook0.to_f32()),
                    )
                    .then(a.intensity.total_cmp(&b.intensity))
            });
            out
        };

        for &(lo, hi) in &mz_windows {
            let mzr = TupleRange::try_new(lo, hi).unwrap();
            for &cr in &cycle_opts {
                for &imr in &im_opts {
                    let reference = collect(64, mzr, cr, imr);
                    for bs in [1usize, 2, 3, 5, 7, 11] {
                        let got = collect(bs, mzr, cr, imr);
                        assert_eq!(
                            got, reference,
                            "bucket_size={bs} mz=({lo},{hi}) changed the matched-peak set",
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn mass_filter_defers_collisions_and_bin_boundaries_to_exact_lookup() {
        let mut frame = FrameMz::default();
        frame.mark(1124.25);
        assert!(frame.possible(TupleRange::try_new(1124.2, 1124.3).unwrap()));
        assert!(frame.possible(TupleRange::try_new(100.0, 100.5).unwrap()));
        assert!(frame.possible(TupleRange::try_new(99.9, 100.0).unwrap()));
        assert!(!frame.possible(TupleRange::try_new(99.1, 99.9).unwrap()));
    }

    #[test]
    fn frame_intensity_matches_the_generic_scan_at_bucket_and_cycle_boundaries() {
        let peaks = tuples_to_peaks::<WindowCycleIndex>(&[
            (100., 1., 0.9, 0),
            (100., 8., 1., 1),
            (100., 4., 1., 1),
            (100., 16., 1., 1),
            (100., 2., 1., 3),
            (101., 32., 1., 1),
            (102., 64., 1., 3),
        ]);
        for size in [1, 2, 4, 8] {
            let mapping = CycleToRTMapping::new(vec![0, 1000, 2000, 3000]);
            let (group, _) = IndexedPeakGroup::new(peaks.clone(), mapping, size);
            for i in 0..4 {
                let cycle = WindowCycleIndex::new(i);
                let cycles = Restricted(TupleRange::try_new(cycle, cycle).unwrap());
                for (lo, hi) in [
                    (99., 99.),
                    (100., 100.),
                    (100., 101.),
                    (100.5, 102.),
                    (103., 104.),
                ] {
                    let mz = TupleRange::try_new(lo, hi).unwrap();
                    let mut expected = 0.0;
                    group.for_each_peak(mz, cycles, Unrestricted, |p| {
                        expected += f64::from(p.intensity)
                    });
                    assert_eq!(group.frame_intensity(cycle, mz), expected);
                }
            }
        }
    }

    #[test]
    fn test_peak_bucket_query_rt() {
        let test_data = vec![
            (100.0, 200.0, 1.0, 0u32),
            (100.0, 250.0, 1.0, 1u32),
            (100.0, 250.0, 1.0, 1u32),
            (100.0, 250.0, 1.0, 1u32),
            (100.0, 300.0, 1.0, 2u32),
            (100.0, 350.0, 1.0, 3u32),
            (100.0, 400.0, 1.0, 4u32),
        ];

        let peaks = tuples_to_peaks::<MS1CycleIndex>(&test_data);
        let cols = flush_aos_to_soa(peaks);
        let bucket = cols.view();
        let cycle_range = (MS1CycleIndex::new(1), MS1CycleIndex::new(3));
        let rt_idx_range = bucket.find_cycle_range(cycle_range.try_into().unwrap());
        let out: Vec<IndexedPeak<MS1CycleIndex>> =
            rt_idx_range.map(|i| bucket.materialize(i)).collect();
        let expected = tuples_to_peaks::<MS1CycleIndex>(&[
            (100.0, 250.0, 1.0, 1),
            (100.0, 250.0, 1.0, 1),
            (100.0, 250.0, 1.0, 1),
            (100.0, 300.0, 1.0, 2),
            (100.0, 350.0, 1.0, 3),
        ]);

        assert_eq!(out, expected);
    }

    #[test]
    fn test_checking_bucketing() {
        let test_data = vec![
            // mz, intensity, im, cycle_index
            // So everything here is sorted by both mz and cycle_index
            (100.0, 200.0, 1.0, 0u32),
            (100.0, 250.0, 1.0, 1u32),
            (100.0, 250.0, 1.0, 1u32),
            (100.0, 250.0, 1.0, 1u32),
            (150.0, 300.0, 1.0, 2u32),
            (150.0, 350.0, 1.0, 3u32),
            (200.0, 400.0, 1.0, 4u32),
        ];
        let peaks = tuples_to_peaks::<MS1CycleIndex>(&test_data);
        assert!(bucket_sorted_aos(&peaks, 4));

        let test_data = vec![
            // mz, intensity, im, cycle_index
            // all mz's from bucket N are less than (or equal to) all mz's from bucket N+1
            (200.0, 200.0, 1.0, 0u32),
            (100.0, 250.0, 1.0, 2u32),
            (50.0, 250.0, 1.0, 23u32),
            // End bucket 1 (internally sorted by cycle, not mz)
            (2000.0, 250.0, 1.0, 1u32),
            (1900.0, 300.0, 1.0, 2u32),
            (1800.0, 350.0, 1.0, 3u32),
            // End bucket 2
            (20_000.0, 400.0, 1.0, 4u32),
        ];
        let peaks = tuples_to_peaks::<MS1CycleIndex>(&test_data);
        assert!(bucket_sorted_aos(&peaks, 3));
        // This should fail because in bucket 2 we have mz's less than in bucket 1
        assert!(!bucket_sorted_aos(&peaks, 2));
        // Any bucket number other than 3 should fail
        for bucket_size in [1, 2, 4, 5, 10] {
            if bucket_size != 3 {
                assert!(
                    !bucket_sorted_aos(&peaks, bucket_size),
                    "Bucket size {} should fail the check",
                    bucket_size
                );
            }
        }
    }

    /// Every window of every shape matches a straight double-`partition_point`.
    #[test]
    fn find_cycle_range_matches_double_binary_search() {
        fn reference(
            cycle_index: &[MS1CycleIndex],
            lo: MS1CycleIndex,
            hi: MS1CycleIndex,
        ) -> std::ops::Range<usize> {
            let start = cycle_index.partition_point(|x| *x < lo);
            let end = start + cycle_index[start..].partition_point(|x| *x <= hi);
            start..end
        }

        // Shapes chosen to exercise the doubling: empty, singleton, all-equal
        // (answer runs to the end), dense, sparse, and non-power-of-two lengths.
        let shapes: Vec<Vec<u32>> = vec![
            vec![],
            vec![5],
            vec![5, 5, 5, 5],
            (0..17u32).collect(),
            (0..64u32).collect(),
            (0..256u32).collect(),
            (0..256u32).map(|i| i / 8).collect(),
            (0..100u32).map(|i| i * 3).collect(),
            vec![0, 0, 1, 1, 1, 9, 9, 40, 41, 41, 41, 90],
        ];

        for shape in &shapes {
            let cycles: Vec<MS1CycleIndex> = shape.iter().map(|&c| MS1CycleIndex::new(c)).collect();
            // Only `cycle_index` is read; the other columns just build the view.
            let ignored_f32 = vec![0.0f32; cycles.len()];
            let ignored_mob = vec![MobInt::from_f16(f16::from_f32(0.8)).unwrap(); cycles.len()];
            let view = PeakColumnsView {
                mz: &ignored_f32,
                intensity: &ignored_f32,
                mobility: Some(&ignored_mob),
                cycle_index: &cycles,
            };
            let max = shape.iter().copied().max().unwrap_or(0) + 3;
            for lo in 0..=max {
                for hi in lo..=max {
                    let range = TupleRange::try_new(MS1CycleIndex::new(lo), MS1CycleIndex::new(hi))
                        .unwrap();
                    for hint in 0..=cycles.len() + 1 {
                        let mut near = CycleHint(hint);
                        let found = find_cycle_range_near(&cycles, range, &mut near);
                        let expected =
                            reference(&cycles, MS1CycleIndex::new(lo), MS1CycleIndex::new(hi));
                        assert_eq!(found, expected, "{shape:?} {lo}..={hi} from {hint}");
                        assert_eq!(near.0, found.start);
                    }
                    assert_eq!(
                        view.find_cycle_range(range),
                        reference(&cycles, MS1CycleIndex::new(lo), MS1CycleIndex::new(hi)),
                        "len {} window {}..={}",
                        shape.len(),
                        lo,
                        hi
                    );
                }
            }
        }
    }
}
