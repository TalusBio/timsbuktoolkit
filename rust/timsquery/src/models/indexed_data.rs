//! Query execution implementations for indexed timsTOF data.
//!
//! This module implements the [`QueriableData`] trait for [`IndexedTimstofPeaks`],
//! defining how different aggregators extract and accumulate peak data.
//!
//! # Query Flow
//!
//! The query pattern follows these steps:
//!
//! 1. [`PeakTolerance`] defines m/z and quadrupole windows.
//! 2. RT and mobility bounds come from the collector's resolved windows.
//! 3. **Peak Filtering**: Query the indexed data structure for peaks within all ranges
//! 4. **Aggregation**: Accumulate filtered peaks into the aggregator (sum intensities,
//!    build profiles, compute statistics, etc.)
//!
//! # Aggregator-Specific Behavior
//!
//! ## PointIntensityAggregator
//!
//! Sums total intensity across all matching peaks (both MS1 and MS2).
//!
//! - **Precursors**: Queries MS1 data without quadrupole filtering
//! - **Fragments**: Queries MS2 data with quadrupole isolation constraints
//! - **Result**: Single f64 intensity sum
//!
//! ## ChromatogramCollector
//!
//! Builds retention time profiles by binning intensities across RT dimension.
//!
//! - **Binning**: Maps each peak to RT bin based on reference RT array
//! - **Precursors**: MS1 chromatogram trace
//! - **Fragments**: MS2 chromatogram trace per fragment ion
//! - **Result**: Vector of intensities indexed by RT bin
//!
//! ## SpectralCollector
//!
//! Builds m/z spectra by accumulating intensities across mass dimension.
//!
//! - **Binning**: Maps each peak to m/z bin based on reference m/z array
//! - **Precursors**: MS1 spectrum
//! - **Fragments**: MS2 spectrum per fragment ion
//! - **Result**: 2D array (precursor/fragment × m/z bins)
//!
//! # Quadrupole Filtering
//!
//! For MS2 data (fragments), peaks are filtered by quadrupole isolation window:
//!
//! 1. Get quadrupole isolation range from tolerance
//! 2. Filter precursor frames that overlap this range
//! 3. For overlapping frames, constrain ion mobility range to actual isolation window
//! 4. Query peaks within constrained ranges
//!
//! This ensures fragment queries only include peaks from appropriate precursor isolations.
//!
//! # OptionallyRestricted Ranges
//!
//! Some tolerance dimensions use `OptionallyRestricted<TupleRange>` (from `timscentroid::utils`):
//!
//! - `Restricted(range)`: Normal bounded range (e.g., RT window)
//! - `Unrestricted`: No filtering on this dimension (match all values)
//!
//! This allows queries like "all retention times" while still filtering by m/z and mobility.

use crate::models::aggregators::spectrum_agg::{
    MatchedPeak,
    MsLevel,
    ObservedSpectrum,
};
use crate::models::aggregators::{
    ChromatogramCollector,
    MzMobilityStatsCollector,
    PointIntensityAggregator,
    SpectralCollector,
};
use crate::models::tolerance::{
    MzTolerance,
    isolation_mzs,
};
use crate::traits::queriable_data::HasQueryData;
use crate::traits::{
    PeakAddable,
    QueriableData,
};
use crate::{
    KeyLike,
    OptionallyRestricted,
    PeakTolerance,
};
use half::f16;
use timscentroid::indexing::{
    IndexedPeak,
    IndexedPeakGroup,
};
use timscentroid::rt_mapping::{
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
};
use timscentroid::utils::OptionallyRestricted::{
    Restricted,
    Unrestricted,
};
use timscentroid::utils::TupleRange;
use timscentroid::{
    IndexedTimstofPeaks,
    MobilityAxis,
    QuadrupoleIsolationScheme,
};

/// Encapsulates the query ranges computed from an elution group and tolerance.
///
/// This struct centralizes the tolerance-to-range conversion logic that's used
/// across all aggregator implementations, reducing code duplication.
#[derive(Clone)]
struct QueryRanges<M> {
    ms2_mz: MzTolerance,
    /// Ranges of precursor m/z. A window that meets any of them is read.
    quad_ranges: M,
    im_range: OptionallyRestricted<TupleRange<f16>>,
    /// [`searched_mobility`]; unrestricted only without a mobility axis.
    ms2_im_range: OptionallyRestricted<TupleRange<f16>>,
    ms1_cycle_range: OptionallyRestricted<TupleRange<MS1CycleIndex>>,
    ms2_cycle_range: OptionallyRestricted<TupleRange<WindowCycleIndex>>,
}

/// The mobilities at which a query with this window may read fragments, before
/// each isolation window clips them. Without a window, all of them.
pub fn searched_mobility(window: OptionallyRestricted<TupleRange<f16>>) -> TupleRange<f16> {
    window.unwrap_or(TupleRange::try_new(f16::ZERO, f16::MAX).expect("ordered bounds"))
}

/// The mobilities within `mobility` at which a window lets any of `mz_ranges`
/// through, as one span. `None` when it lets none of them through.
pub fn isolated_mobility(
    window: &QuadrupoleIsolationScheme,
    mz_ranges: impl Iterator<Item = TupleRange<f32>>,
    mobility: TupleRange<f16>,
) -> Option<(f64, f64)> {
    let mobility = (mobility.start().to_f64(), mobility.end().to_f64());
    mz_ranges
        .filter_map(|mz| {
            window.intersects_ranges((f64::from(mz.start()), f64::from(mz.end())), mobility)
        })
        .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
}

/// Compute query ranges from query data + tolerance.
fn query_ranges<FH: KeyLike, Q: HasQueryData<FH>, F: Fn(u32) -> MS1CycleIndex>(
    query: &Q,
    tolerance: &PeakTolerance,
    run_mobility: MobilityAxis,
    rt_ms_to_cycle: F,
) -> QueryRanges<impl Iterator<Item = TupleRange<f32>> + Clone + use<FH, Q, F>> {
    let (im_range, ms2_im_range) = match run_mobility {
        MobilityAxis::Ook0 => {
            let window = query.mobility().window_f16();
            (window, Restricted(searched_mobility(window)))
        }
        MobilityAxis::Absent | MobilityAxis::Unread(_) => (Unrestricted, Unrestricted),
    };
    let ms1_cycle_range = Restricted(query.rt().cycle_range(rt_ms_to_cycle));
    let ms2_cycle_range = ms1_to_ms2_cycle_range(&ms1_cycle_range);

    QueryRanges {
        ms2_mz: tolerance.ms2,
        quad_ranges: tolerance.isolation_ranges(isolation_mzs(query.precursor_mono_mz())),
        im_range,
        ms2_im_range,
        ms1_cycle_range,
        ms2_cycle_range,
    }
}

impl<M: Iterator<Item = TupleRange<f32>> + Clone> QueryRanges<M> {
    /// These ranges for other precursor m/z.
    fn with_quad_ranges<N>(&self, quad_ranges: N) -> QueryRanges<N> {
        QueryRanges {
            ms2_mz: self.ms2_mz,
            quad_ranges,
            im_range: self.im_range,
            ms2_im_range: self.ms2_im_range,
            ms1_cycle_range: self.ms1_cycle_range,
            ms2_cycle_range: self.ms2_cycle_range,
        }
    }

    fn intersects(&self, geometry: &QuadrupoleIsolationScheme) -> bool {
        let im_range = self
            .ms2_im_range
            .map(|r| (r.start().to_f64(), r.end().to_f64()))
            .unwrap_or((f64::MIN, f64::MAX));
        self.quad_ranges
            .clone()
            .any(|mz| geometry.intersects((f64::from(mz.start()), f64::from(mz.end())), im_range))
    }

    /// Visit every matching isolation group once, in index order, even if no
    /// fragment peaks match. The collector can initialize window-local state
    /// on entry and finalize it before returning, including for the last group.
    fn for_each_ms2_window(
        &self,
        index: &IndexedTimstofPeaks,
        mut visit: impl FnMut(&QuadrupoleIsolationScheme, FragmentScan<'_>),
    ) {
        for (geometry, peaks) in
            index.filter_precursor_ranges(self.quad_ranges.clone(), self.ms2_im_range)
        {
            let scan = FragmentScan {
                peaks,
                mz: self.ms2_mz,
                cycles: self.ms2_cycle_range,
                mobility: self.constrain_im_for_quadrupole(geometry),
            };
            visit(geometry, scan);
        }
    }

    /// Constrain the IM range based on quadrupole isolation geometry.
    ///
    /// For MS2 queries, the ion mobility range must be further constrained to the
    /// intersection of the original IM tolerance and the quadrupole isolation window.
    fn constrain_im_for_quadrupole(
        &self,
        quad_info: &QuadrupoleIsolationScheme,
    ) -> OptionallyRestricted<TupleRange<f16>> {
        self.ms2_im_range.map(|x| {
            let tmp = isolated_mobility(quad_info, self.quad_ranges.clone(), x);
            let tmp =
                tmp.expect("Since we filtered based on the mz+ims there should always be a match");
            (f16::from_f32(tmp.0 as f32), f16::from_f32(tmp.1 as f32))
                .try_into()
                .unwrap()
        })
    }
}

/// Fragment lookup within one isolation group, using its clipped mobility range.
struct FragmentScan<'a> {
    peaks: &'a IndexedPeakGroup<WindowCycleIndex>,
    mz: MzTolerance,
    cycles: OptionallyRestricted<TupleRange<WindowCycleIndex>>,
    mobility: OptionallyRestricted<TupleRange<f16>>,
}

impl FragmentScan<'_> {
    fn add_spectrum<FH: KeyLike, V: PeakAddable<WindowCycleIndex>>(
        &self,
        spectrum: &mut SpectralCollector<FH, V>,
        mut observe_peak: impl FnMut(MatchedPeak),
    ) {
        for ((_, mz), ion) in spectrum.iter_mut_fragments() {
            self.for_each_peak(*mz, |peak| {
                *ion += *peak;
                if peak.intensity > 0.0 {
                    observe_peak(MatchedPeak::new(MsLevel::Ms2, *mz, peak));
                }
            });
        }
    }

    /// Profile-only windows need intensities from just the selected frame.
    fn add_profile(mut self, fragment_mzs: &[f64], sums: WindowFragmentSums<'_>) {
        let WindowFragmentSums {
            apex_cycle,
            intensities,
        } = sums;
        if matches!(self.mobility, Unrestricted) {
            for (sum, &mz) in intensities.iter_mut().zip(fragment_mzs) {
                *sum += self
                    .peaks
                    .frame_intensity(apex_cycle, self.mz.mz_range_f32(mz as f32));
            }
            return;
        }
        self.cycles = Restricted(TupleRange::try_new(apex_cycle, apex_cycle).unwrap());
        for (sum, &mz) in intensities.iter_mut().zip(fragment_mzs) {
            self.for_each_peak(mz, |peak| *sum += f64::from(peak.intensity));
        }
    }

    /// Visit shared peaks once. A diagonal window can project to different
    /// mobility bounds for the spectrum and the wider profile.
    fn add_shared_window<FH: KeyLike>(
        &self,
        spectrum: &mut SpectralCollector<FH, MzMobilityStatsCollector>,
        sums: WindowFragmentSums<'_>,
        spectrum_im: OptionallyRestricted<TupleRange<f16>>,
        profile_im: OptionallyRestricted<TupleRange<f16>>,
    ) {
        for (((_, mz), ion), sum) in spectrum.iter_mut_fragments().zip(sums.intensities) {
            self.for_each_peak(*mz, |peak| {
                if spectrum_im.is_unrestricted_or(|r| r.contains(peak.mobility_ook0)) {
                    *ion += *peak;
                }
                if peak.cycle_index == sums.apex_cycle
                    && profile_im.is_unrestricted_or(|r| r.contains(peak.mobility_ook0))
                {
                    *sum += f64::from(peak.intensity);
                }
            });
        }
    }

    fn for_each_peak(&self, mz: f64, add: impl FnMut(&IndexedPeak<WindowCycleIndex>)) {
        self.peaks.for_each_peak(
            self.mz.mz_range_f32(mz as f32),
            self.cycles,
            self.mobility,
            add,
        );
    }
}

impl<FH: KeyLike> QueriableData<PointIntensityAggregator<FH>> for IndexedTimstofPeaks {
    fn add_query(&self, aggregator: &mut PointIntensityAggregator<FH>, tolerance: &PeakTolerance) {
        let ranges = query_ranges(&*aggregator, tolerance, self.mobility_axis(), |rt| {
            self.rt_ms_to_cycle_index(rt)
        });

        // Copy iterators to stack before the closures -- can't borrow aggregator
        // immutably (for the iterator) and mutably (for `.intensity +=`) at once.
        let prec_mzs: tinyvec::TinyVec<[f64; 16]> =
            aggregator.iter_precursors().map(|(_, mz)| mz).collect();
        let frag_mzs: tinyvec::TinyVec<[f64; 16]> =
            aggregator.iter_fragments().map(|(_, mz)| mz).collect();
        prec_mzs.iter().for_each(|&mz| {
            let mz_range = tolerance.ms1.mz_range_f32(mz as f32);
            self.for_each_ms1_peak(mz_range, ranges.ms1_cycle_range, ranges.im_range, |peak| {
                aggregator.intensity += peak.intensity as f64;
            });
        });

        ranges.for_each_ms2_window(self, |_, scan| {
            for &mz in &frag_mzs {
                scan.for_each_peak(mz, |peak| {
                    aggregator.intensity += peak.intensity as f64;
                });
            }
        });
    }
}

impl<FH: KeyLike> QueriableData<ChromatogramCollector<FH, f32>> for IndexedTimstofPeaks {
    fn add_query(
        &self,
        aggregator: &mut ChromatogramCollector<FH, f32>,
        tolerance: &PeakTolerance,
    ) {
        let ranges = query_ranges(&*aggregator, tolerance, self.mobility_axis(), |rt| {
            self.rt_ms_to_cycle_index(rt)
        });

        // Locally-accumulated counters: incrementing aggregator fields inside
        // `iter_mut_*` would conflict with the mutable borrow; write back once
        // the loops release it.
        let mut local_ms1_peaks: u64 = 0;
        let mut local_ms2_peaks: u64 = 0;
        let mut local_quads: u32 = 0;

        aggregator
            .iter_mut_precursors()
            .for_each(|((_idx, mz), mut chr)| {
                let mz_range = tolerance.ms1.mz_range_f32(*mz as f32);
                self.for_each_ms1_peak(mz_range, ranges.ms1_cycle_range, ranges.im_range, |peak| {
                    chr.add_at_index(peak.cycle_index.as_u32(), peak.intensity);
                    local_ms1_peaks += 1;
                });
            });

        ranges.for_each_ms2_window(self, |_, scan| {
            local_quads += 1;
            for ((_, mz), mut chr) in aggregator.iter_mut_fragments() {
                scan.for_each_peak(*mz, |peak| {
                    chr.add_at_index(peak.cycle_index.as_u32(), peak.intensity);
                    local_ms2_peaks += 1;
                });
            }
        });

        aggregator.n_precursor_peaks_added = aggregator
            .n_precursor_peaks_added
            .saturating_add(local_ms1_peaks);
        aggregator.n_fragment_peaks_added = aggregator
            .n_fragment_peaks_added
            .saturating_add(local_ms2_peaks);
        aggregator.n_quad_windows_matched = aggregator
            .n_quad_windows_matched
            .saturating_add(local_quads);
    }
}

impl<FH: KeyLike> QueriableData<SpectralCollector<FH, f32>> for IndexedTimstofPeaks {
    fn add_query(&self, aggregator: &mut SpectralCollector<FH, f32>, tolerance: &PeakTolerance) {
        let ranges = query_ranges(&*aggregator, tolerance, self.mobility_axis(), |rt| {
            self.rt_ms_to_cycle_index(rt)
        });

        aggregator
            .iter_mut_precursors()
            .for_each(|((_idx, mz), ion)| {
                let mz_range = tolerance.ms1.mz_range_f32(mz as f32);
                self.for_each_ms1_peak(mz_range, ranges.ms1_cycle_range, ranges.im_range, |peak| {
                    *ion += peak.intensity;
                });
            });

        ranges.for_each_ms2_window(self, |_, scan| {
            for ((_, mz), ion) in aggregator.iter_mut_fragments() {
                scan.for_each_peak(*mz, |peak| *ion += peak.intensity);
            }
        });
    }
}

impl<FH: KeyLike, V: PeakAddable<MS1CycleIndex> + PeakAddable<WindowCycleIndex>>
    QueriableData<SpectralCollector<FH, V>> for IndexedTimstofPeaks
{
    fn add_query(&self, aggregator: &mut SpectralCollector<FH, V>, tolerance: &PeakTolerance) {
        add_spectral_query(self, aggregator, tolerance, |_| {});
    }
}

impl<FH: KeyLike> QueriableData<ObservedSpectrum<'_, FH>> for IndexedTimstofPeaks {
    fn add_query(&self, query: &mut ObservedSpectrum<'_, FH>, tolerance: &PeakTolerance) {
        add_spectral_query(self, query.spectrum, tolerance, &mut *query.observe_peak);
    }
}

/// Measure a quadrupole profile at one cycle alongside a spectrum over
/// its original RT window. Both use the same fragment mass tolerance.
pub struct ProfiledSpectrum<'a, FH: KeyLike> {
    pub spectrum: &'a mut SpectralCollector<FH, MzMobilityStatsCollector>,
    pub apex_cycle: WindowCycleIndex,
    pub profile: &'a mut dyn WindowProfile,
}

/// One acquired isolation window at the apex. The profile owns the storage
/// and lends one intensity sum per fragment, in library order.
struct WindowFragmentSums<'a> {
    apex_cycle: WindowCycleIndex,
    intensities: &'a mut [f64],
}

pub trait WindowProfile: Send + Sync {
    /// Precursor m/z interval to sample along the quadrupole sweep.
    /// The interval belongs to the profile and leaves the spectrum's
    /// isolation tolerance unchanged.
    fn quadrupole_mz_range(&self) -> TupleRange<f32>;

    /// Called once per acquired window intersecting the interval, even
    /// without matching peaks. Return one accumulator per fragment in
    /// library order, or None to skip the window.
    fn fragment_sums(&mut self, geometry: &QuadrupoleIsolationScheme) -> Option<&mut [f64]>;
}

impl<FH: KeyLike> QueriableData<ProfiledSpectrum<'_, FH>> for IndexedTimstofPeaks {
    fn add_query(&self, query: &mut ProfiledSpectrum<'_, FH>, tolerance: &PeakTolerance) {
        let spectrum = &mut *query.spectrum;
        let core = query_ranges(&*spectrum, tolerance, self.mobility_axis(), |rt| {
            self.rt_ms_to_cycle_index(rt)
        });
        let apex_cycle = query.apex_cycle;
        assert!(matches!(core.ms2_cycle_range, Restricted(rt) if rt.contains(apex_cycle)));
        add_spectral_precursors(self, spectrum, &core, tolerance, |_| {});

        let profile = core.with_quad_ranges(std::iter::once(query.profile.quadrupole_mz_range()));
        let both = core.quad_ranges.clone().chain(profile.quad_ranges.clone());
        core.with_quad_ranges(both)
            .for_each_ms2_window(self, |geometry, mut scan| {
                let sums = if scan.peaks.has_frame(apex_cycle) && profile.intersects(geometry) {
                    query.profile.fragment_sums(geometry).map(|intensities| {
                        assert_eq!(intensities.len(), spectrum.fragment_mzs.len());
                        WindowFragmentSums {
                            apex_cycle,
                            intensities,
                        }
                    })
                } else {
                    None
                };
                match (core.intersects(geometry), sums) {
                    (true, Some(sums)) => scan.add_shared_window(
                        spectrum,
                        sums,
                        core.constrain_im_for_quadrupole(geometry),
                        profile.constrain_im_for_quadrupole(geometry),
                    ),
                    (true, None) => {
                        scan.mobility = core.constrain_im_for_quadrupole(geometry);
                        scan.add_spectrum(spectrum, |_| {});
                    }
                    (false, Some(sums)) => {
                        scan.mobility = profile.constrain_im_for_quadrupole(geometry);
                        scan.add_profile(&spectrum.fragment_mzs, sums);
                    }
                    (false, None) => {}
                }
            });
    }
}

fn add_spectral_query<
    FH: KeyLike,
    V: PeakAddable<MS1CycleIndex> + PeakAddable<WindowCycleIndex>,
>(
    index: &IndexedTimstofPeaks,
    aggregator: &mut SpectralCollector<FH, V>,
    tolerance: &PeakTolerance,
    mut observe_peak: impl FnMut(MatchedPeak),
) {
    let ranges = query_ranges(&*aggregator, tolerance, index.mobility_axis(), |rt| {
        index.rt_ms_to_cycle_index(rt)
    });

    add_spectral_precursors(index, aggregator, &ranges, tolerance, &mut observe_peak);
    ranges.for_each_ms2_window(index, |_, scan| {
        scan.add_spectrum(aggregator, &mut observe_peak);
    });
}

fn add_spectral_precursors<FH: KeyLike, V: PeakAddable<MS1CycleIndex>>(
    index: &IndexedTimstofPeaks,
    aggregator: &mut SpectralCollector<FH, V>,
    ranges: &QueryRanges<impl Clone>,
    tolerance: &PeakTolerance,
    mut observe_peak: impl FnMut(MatchedPeak),
) {
    aggregator
        .iter_mut_precursors()
        .for_each(|((label, mz), ion)| {
            let mz_range = tolerance.ms1.mz_range_f32(mz as f32);
            index.for_each_ms1_peak(mz_range, ranges.ms1_cycle_range, ranges.im_range, |peak| {
                *ion += *peak;
                if label >= 0 && peak.intensity > 0.0 {
                    observe_peak(MatchedPeak::new(MsLevel::Ms1, mz, peak));
                }
            });
        });
}

fn ms1_to_ms2_cycle_range(
    cycle_range: &OptionallyRestricted<TupleRange<MS1CycleIndex>>,
) -> OptionallyRestricted<TupleRange<WindowCycleIndex>> {
    // FOR NOW we are assuming that the cycle for MS1 will be the same as MS2 ...
    // This is not true in some acquisition schemes but we can fix it later ...
    // This expression is pretty verbose ...
    match cycle_range {
        Restricted(x) => Restricted(
            TupleRange::try_new(
                WindowCycleIndex::from(x.start()),
                WindowCycleIndex::from(x.end()),
            )
            .unwrap(),
        ),
        Unrestricted => Unrestricted,
    }
}

#[cfg(test)]
mod mobility_gate_tests {
    use timscentroid::{
        MobilityAxis,
        UnreadAxis,
    };

    #[test]
    fn only_a_run_with_mobility_filters_on_it() {
        use crate::PeakTolerance;
        use crate::models::aggregators::PointIntensityAggregator;
        use crate::models::indexed_data::query_ranges;
        use crate::models::target::OwnedTarget;
        use timscentroid::rt_mapping::{
            MS1CycleIndex,
            RTIndex,
        };
        use timscentroid::utils::OptionallyRestricted;
        use tinyvec::tiny_vec;

        let eg = OwnedTarget::<usize>::builder()
            .id(1)
            .mobility_ook0(0.8)
            .rt_value(100.0)
            .precursor(400.0, 1u8)
            .precursor_labels(tiny_vec!(0))
            .fragment_mzs(vec![600.0])
            .fragment_labels(tiny_vec!(0usize))
            .try_build()
            .unwrap();
        let agg = PointIntensityAggregator::new(&crate::ExtractionQuery::new(
            &eg,
            crate::ResolvedRt::resolve(
                crate::RtSelection::FullRun,
                &crate::models::tolerance::RtTolerance::Unrestricted,
                crate::TupleRange::try_new(
                    crate::ObservedRTSeconds(0.009),
                    crate::ObservedRTSeconds(0.020),
                )
                .unwrap(),
            )
            .unwrap(),
            crate::ResolvedMobility::from_library(&eg, &crate::Tolerance::default().mobility),
        ));
        let tol = PeakTolerance::default();

        let r = query_ranges(&agg, &tol, MobilityAxis::Ook0, |_| MS1CycleIndex::new(0));
        assert!(matches!(r.im_range, OptionallyRestricted::Restricted(_)));

        for run in [
            MobilityAxis::Absent,
            MobilityAxis::Unread(UnreadAxis::FaimsVoltage),
        ] {
            let r = query_ranges(&agg, &tol, run, |_| MS1CycleIndex::new(0));
            assert!(matches!(r.im_range, OptionallyRestricted::Unrestricted));
        }
    }
    #[test]
    fn index_uses_resolved_bounds_even_when_source_seconds_differ() {
        use super::query_ranges;
        use crate::models::aggregators::SpectralCollector;
        use crate::models::tolerance::RtTolerance;
        use crate::{
            ExtractionQuery,
            ObservedRTSeconds,
            OwnedTarget,
            PeakTolerance,
            ResolvedRt,
            RtSelection,
            TupleRange,
        };
        use timscentroid::rt_mapping::{
            MS1CycleIndex,
            RTIndex,
        };
        let rt = ResolvedRt::resolve(
            RtSelection::Centered(ObservedRTSeconds(100.0)),
            &RtTolerance::Minutes((0.5, 0.5)),
            TupleRange::try_new(ObservedRTSeconds(0.0), ObservedRTSeconds(200.0)).unwrap(),
        )
        .unwrap();
        let source = OwnedTarget::<usize>::builder()
            .id(1)
            .mobility_ook0(1.0)
            .rt_value(900.0)
            .precursor(500.0, 2)
            .precursor_labels(tinyvec::tiny_vec!(0))
            .fragment_labels(tinyvec::tiny_vec!(0usize))
            .fragment_mzs(vec![300.0])
            .try_build()
            .unwrap();
        let collector: SpectralCollector<usize, f32> =
            SpectralCollector::new(&ExtractionQuery::new(
                &source,
                rt,
                crate::ResolvedMobility::from_library(
                    &source,
                    &crate::Tolerance::default().mobility,
                ),
            ));
        let ranges = query_ranges(
            &collector,
            &PeakTolerance::default(),
            MobilityAxis::Absent,
            // One cycle per second keeps the bounds inside the u16 cycle range.
            |rt_ms| MS1CycleIndex::new(rt_ms / 1000),
        );
        let timscentroid::utils::OptionallyRestricted::Restricted(bounds) = ranges.ms1_cycle_range
        else {
            panic!("resolved RT must constrain index traversal");
        };
        assert_eq!(
            bounds,
            TupleRange::try_new(MS1CycleIndex::new(70), MS1CycleIndex::new(129)).unwrap()
        );
        assert_eq!(source.rt_seconds(), 900.0);
    }
}

#[cfg(test)]
mod mz_tolerance_tests {
    use super::*;
    use crate::models::tolerance::RtTolerance;
    use crate::{
        ExtractionQuery,
        OwnedTarget,
        ResolvedMobility,
        ResolvedRt,
        RtSelection,
    };
    use timscentroid::rt_mapping::CycleToRTMapping;

    fn within_default(source: &OwnedTarget<usize>) -> ResolvedMobility {
        ResolvedMobility::from_library(source, &crate::Tolerance::default().mobility)
    }

    fn peak<T: RTIndex>(mz: f32, intensity: f32) -> IndexedPeak<T> {
        IndexedPeak {
            mz,
            intensity,
            mobility_ook0: f16::from_f32(1.0),
            cycle_index: T::new(1),
        }
    }

    #[test]
    fn triplet_keeps_adjacent_cycles_even_when_times_repeat() {
        let centers = vec![0, 110, 110, 2800, 3010];
        let (ms1, _) = IndexedPeakGroup::testing_new(
            vec![peak::<MS1CycleIndex>(500., 7.)],
            CycleToRTMapping::new(centers.clone()),
            4,
        );
        let peaks = [1., 2., 4., 8., 16.]
            .into_iter()
            .enumerate()
            .map(|(i, area)| IndexedPeak {
                cycle_index: WindowCycleIndex::new(i as u32),
                ..peak(300., area)
            })
            .collect();
        let (ms2, _) = IndexedPeakGroup::testing_new(peaks, CycleToRTMapping::new(centers), 4);
        let window = QuadrupoleIsolationScheme::from_xxyy([(499., 501., 0.5, 1.5)].into_iter());
        let index = IndexedTimstofPeaks::from_parts(ms1, vec![(window, ms2)]);
        let source = OwnedTarget::<usize>::builder()
            .id(1)
            .mobility_ook0(1.)
            .rt_value(0.2)
            .precursor(500., 2)
            .precursor_labels(tinyvec::tiny_vec!(0))
            .fragment_labels(tinyvec::tiny_vec!(0usize))
            .fragment_mzs(vec![300.])
            .try_build()
            .unwrap();
        // Cycles 1 and 2 share an RT. Mapping the left edge back through
        // time would silently discard cycle 1.
        let rt = ResolvedRt::apex_triplet(index.ms1_cycle_mapping(), MS1CycleIndex::new(2));
        let query = ExtractionQuery::new(&source, rt, within_default(&source));
        let tolerance = PeakTolerance::default();
        let mut trace =
            ChromatogramCollector::<usize, f32>::new(&query, index.ms1_cycle_mapping()).unwrap();
        index.add_query(&mut trace, &tolerance);
        assert_eq!(trace.cycle_offset(), 1);
        assert_eq!(trace.fragments.iter_mzs().next().unwrap().1, &[2., 4., 8.]);
        let mut spectrum = SpectralCollector::<usize, MzMobilityStatsCollector>::new(&query);
        index.add_query(&mut spectrum, &tolerance);
        assert_eq!(spectrum.iter_fragments().next().unwrap().1.weight(), 14.);
        assert_eq!(spectrum.iter_precursors().next().unwrap().1.weight(), 7.);
    }

    #[test]
    fn profile_keeps_the_apex_cycle_and_respects_both_mobility_projections() {
        struct Rows {
            quad_mz: TupleRange<f32>,
            values: Vec<[f64; 1]>,
        }
        impl WindowProfile for Rows {
            fn quadrupole_mz_range(&self) -> TupleRange<f32> {
                self.quad_mz
            }

            fn fragment_sums(&mut self, _: &QuadrupoleIsolationScheme) -> Option<&mut [f64]> {
                self.values.push([0.0]);
                Some(self.values.last_mut().unwrap())
            }
        }
        let (ms1, _) = IndexedPeakGroup::testing_new(
            vec![peak::<MS1CycleIndex>(500.0, 1.0)],
            CycleToRTMapping::new(vec![0, 1000, 2000]),
            4,
        );
        let group = |peaks| {
            IndexedPeakGroup::testing_new(peaks, CycleToRTMapping::new(vec![0, 1000, 2000]), 4).0
        };
        let stepped = QuadrupoleIsolationScheme::from_xxyy(
            [(499.9, 500.1, 0.98, 1.01), (501.9, 502.1, 1.01, 1.03)].into_iter(),
        );
        let adjacent =
            QuadrupoleIsolationScheme::from_xxyy([(502.0, 503.0, 0.98, 1.03)].into_iter());
        let empty = QuadrupoleIsolationScheme::from_xxyy([(498.0, 499.0, 0.98, 1.03)].into_iter());
        let absent = QuadrupoleIsolationScheme::from_xxyy([(497.0, 498.0, 0.98, 1.03)].into_iter());
        let mut upper = peak(300.0, 4.0);
        upper.mobility_ook0 = f16::from_f32(1.02);
        let mut earlier = peak(300.0, 8.0);
        earlier.cycle_index = WindowCycleIndex::new(0);
        let index = IndexedTimstofPeaks::from_parts(
            ms1,
            vec![
                (stepped, group(vec![peak(300.0, 2.0), upper, earlier])),
                (adjacent, group(vec![peak(300.0, 16.0), earlier])),
                (empty, group(vec![earlier])),
                (
                    absent,
                    group(vec![earlier]).with_frame_presence(vec![true, false, false]),
                ),
            ],
        );
        let source = OwnedTarget::<usize>::builder()
            .id(1)
            .mobility_ook0(1.0)
            .rt_value(1.0)
            .precursor(500.0, 2)
            .precursor_labels(tinyvec::tiny_vec!(0))
            .fragment_labels(tinyvec::tiny_vec!(0usize))
            .fragment_mzs(vec![300.0])
            .try_build()
            .unwrap();
        let rt = ResolvedRt::from_mapping(
            RtSelection::FullRun,
            &RtTolerance::Unrestricted,
            index.ms1_cycle_mapping(),
        )
        .unwrap();
        let query = ExtractionQuery::new(&source, rt, within_default(&source));
        let tolerance = PeakTolerance::default();
        let mut original = SpectralCollector::<usize, MzMobilityStatsCollector>::new(&query);
        index.add_query(&mut original, &tolerance);
        assert_eq!(original.iter_fragments().next().unwrap().1.weight(), 10.0);
        let mut dual = SpectralCollector::new(&query);
        let mut rows = Rows {
            quad_mz: TupleRange::try_new(497.0, 503.0).unwrap(),
            values: Vec::new(),
        };
        index.add_query(
            &mut ProfiledSpectrum {
                spectrum: &mut dual,
                apex_cycle: WindowCycleIndex::new(1),
                profile: &mut rows,
            },
            &tolerance,
        );
        // The acquired empty window contributes zero. The unacquired one
        // must not dilute the profile's background estimate.
        assert_eq!(rows.values, [[6.0], [16.0], [0.0]]);
        assert_eq!(
            serde_json::to_value(&original).unwrap(),
            serde_json::to_value(&dual).unwrap()
        );

        // Disjoint windows without mobility exercise the ordinary spectrum
        // path and the profile's direct frame lookup in the same query.
        let index = index.with_mobility_axis(MobilityAxis::Absent);
        rows.quad_mz = TupleRange::try_new(502.4, 502.6).unwrap();
        rows.values.clear();
        let mut disjoint = SpectralCollector::new(&query);
        index.add_query(
            &mut ProfiledSpectrum {
                spectrum: &mut disjoint,
                apex_cycle: WindowCycleIndex::new(1),
                profile: &mut rows,
            },
            &tolerance,
        );
        assert_eq!(rows.values, [[16.0]]);
        assert_eq!(disjoint.iter_fragments().next().unwrap().1.weight(), 14.0);
    }

    /// One group steps over two isolation boxes. Only the lower one holds the
    /// precursor, so a query without a mobility window reads that one alone.
    #[test]
    fn a_query_over_every_mobility_reads_only_where_its_precursor_was_isolated() {
        let rts = || vec![0, 1000, 2000];
        let precursors = vec![peak::<MS1CycleIndex>(500.0, 1.0)];
        let (ms1, _) = IndexedPeakGroup::testing_new(precursors, CycleToRTMapping::new(rts()), 4);
        let mut other_box = peak::<WindowCycleIndex>(300.0, 4.0);
        other_box.mobility_ook0 = f16::from_f32(1.2);
        let (ms2, _) = IndexedPeakGroup::testing_new(
            vec![peak(300.0, 2.0), other_box],
            CycleToRTMapping::new(rts()),
            4,
        );
        let boxes = [(490.0, 510.0, 0.9, 1.1), (700.0, 720.0, 1.1, 1.3)];
        let window = QuadrupoleIsolationScheme::from_xxyy(boxes.into_iter());
        let index = IndexedTimstofPeaks::from_parts(ms1, vec![(window, ms2)]);
        let source = OwnedTarget::<usize>::builder()
            .id(1)
            .rt_value(1.0)
            .precursor(500.0, 2)
            .precursor_labels(tinyvec::tiny_vec!(0))
            .fragment_labels(tinyvec::tiny_vec!(0usize))
            .fragment_mzs(vec![300.0])
            .try_build()
            .unwrap();
        let rt = ResolvedRt::from_mapping(
            RtSelection::FullRun,
            &RtTolerance::Unrestricted,
            index.ms1_cycle_mapping(),
        )
        .unwrap();
        let every_mobility = ResolvedMobility::resolve(
            None,
            &crate::models::tolerance::MobilityTolerance::Unrestricted,
        );
        let query = ExtractionQuery::new(&source, rt, every_mobility);
        let read = |index: &IndexedTimstofPeaks| {
            let mut spectrum = SpectralCollector::<usize, MzMobilityStatsCollector>::new(&query);
            index.add_query(&mut spectrum, &PeakTolerance::default());
            spectrum.iter_fragments().next().unwrap().1.weight()
        };
        assert_eq!(read(&index), 2.0);
        // Without a mobility axis there is nothing to tell the boxes apart by.
        assert_eq!(read(&index.with_mobility_axis(MobilityAxis::Absent)), 6.0);
    }

    #[test]
    fn overlapping_windows_count_once_each_even_without_matching_fragments() {
        let (ms1, _) = IndexedPeakGroup::testing_new(
            vec![peak::<MS1CycleIndex>(500.0, 1.0)],
            CycleToRTMapping::new(vec![0, 1000, 2000]),
            4,
        );
        let group = |low: f64, mz: f32, intensity: f32| {
            let scheme =
                QuadrupoleIsolationScheme::from_xxyy([(low, low + 10.0, 0.99, 1.01)].into_iter());
            // Inside the target mobility tolerance but outside the isolation window.
            let mut outside = peak::<WindowCycleIndex>(300.0, 128.0);
            outside.mobility_ook0 = f16::from_f32(1.02);
            let (peaks, _) = IndexedPeakGroup::testing_new(
                vec![peak(mz, intensity), outside],
                CycleToRTMapping::new(vec![0, 1000, 2000]),
                4,
            );
            (scheme, peaks)
        };
        let index = IndexedTimstofPeaks::from_parts(
            ms1,
            vec![
                group(495.0, 300.0, 2.0),
                group(520.0, 300.0, 4.0), // outside the precursor window
                group(496.0, 350.0, 8.0), // no matching fragment
                group(497.0, 300.0, 16.0),
            ],
        );
        let source = OwnedTarget::<usize>::builder()
            .id(1)
            .mobility_ook0(1.0)
            .rt_value(1.0)
            .precursor(500.0, 2)
            .precursor_labels(tinyvec::tiny_vec!(0))
            .fragment_labels(tinyvec::tiny_vec!(0usize, 1usize))
            .fragment_mzs(vec![300.0, 400.0])
            .try_build()
            .unwrap();
        let rt = ResolvedRt::from_mapping(
            RtSelection::FullRun,
            &RtTolerance::Unrestricted,
            index.ms1_cycle_mapping(),
        )
        .unwrap();
        let query = ExtractionQuery::new(&source, rt, within_default(&source));
        let tolerance = PeakTolerance::default();
        let mut chrom =
            ChromatogramCollector::<usize, f32>::new(&query, index.ms1_cycle_mapping()).unwrap();
        index.add_query(&mut chrom, &tolerance);
        assert_eq!(chrom.n_quad_windows_matched, 3);
        assert_eq!(chrom.n_fragment_peaks_added, 2);
        let mut rows = chrom.fragments.iter_mzs();
        assert_eq!(rows.next().unwrap().1, &[0.0, 18.0, 0.0]);
        assert_eq!(rows.next().unwrap().1, &[0.0, 0.0, 0.0]);

        // The same trace reduced by geometry must retain the empty middle group.
        let ranges = query_ranges(&chrom, &tolerance, index.mobility_axis(), |rt| {
            index.rt_ms_to_cycle_index(rt)
        });
        let mut windows = Vec::new();
        ranges.for_each_ms2_window(&index, |geometry, scan| {
            let mut intensity = 0.0;
            for (_, mz) in chrom.iter_fragments() {
                scan.for_each_peak(mz, |peak| intensity += peak.intensity);
            }
            windows.push((geometry.fragmented_range().unwrap(), intensity));
        });
        assert_eq!(
            windows,
            [
                ((495.0, 505.0), 2.0),
                ((496.0, 506.0), 0.0),
                ((497.0, 507.0), 16.0)
            ]
        );
    }

    #[test]
    fn fragments_come_from_the_windows_that_hold_the_lightest_isotope() {
        // Isotopes at 500, 500.5 and 501. Window `i` has a fragment peak of
        // height `1 << i`.
        for (windows, read) in [
            // The second holds the two heavier isotopes only.
            ([(490.0, 500.3), (500.3, 510.0)], 0b01),
            // Both hold it: they overlap, or their edge is within the tolerance.
            ([(490.0, 502.0), (498.0, 510.0)], 0b11),
            ([(490.0, 500.05), (500.05, 510.0)], 0b11),
            ([(500.3, 510.0), (510.0, 520.0)], 0b00),
        ] {
            let rts = || vec![0, 1000, 2000];
            let ms1 = vec![peak::<MS1CycleIndex>(500.0, 1.0)];
            let (ms1, _) = IndexedPeakGroup::testing_new(ms1, CycleToRTMapping::new(rts()), 4);
            let groups = windows.iter().enumerate().map(|(i, &(low, high))| {
                let window =
                    QuadrupoleIsolationScheme::from_xxyy([(low, high, 0.5, 1.5)].into_iter());
                let peaks = vec![peak::<WindowCycleIndex>(300.0, (1 << i) as f32)];
                let (peaks, _) =
                    IndexedPeakGroup::testing_new(peaks, CycleToRTMapping::new(rts()), 4);
                (window, peaks)
            });
            let index = IndexedTimstofPeaks::from_parts(ms1, groups.collect());
            let source = OwnedTarget::<usize>::builder()
                .id(1)
                .mobility_ook0(1.0)
                .rt_value(1.0)
                .precursor(500.0, 2)
                .precursor_labels(tinyvec::tiny_vec!(0, 1, 2))
                .fragment_labels(tinyvec::tiny_vec!(0usize))
                .fragment_mzs(vec![300.0])
                .try_build()
                .unwrap();
            let rt = ResolvedRt::from_mapping(
                RtSelection::FullRun,
                &RtTolerance::Unrestricted,
                index.ms1_cycle_mapping(),
            )
            .unwrap();
            let query = ExtractionQuery::new(&source, rt, within_default(&source));
            let mut spectrum = SpectralCollector::<usize, f32>::new(&query);
            index.add_query(&mut spectrum, &PeakTolerance::default());
            let (_, height) = spectrum.iter_fragments().next().unwrap();
            assert_eq!(*height as u32, read, "{windows:?}");
        }
    }

    /// Two m/z, 1 apart, over windows of 0.2 and a wide one that holds both.
    #[test]
    fn a_window_between_two_mz_is_not_read_and_one_with_both_is_read_once() {
        let rts = || vec![0, 1000];
        let narrow = (0..8).map(|i| (499.9 + 0.2 * f64::from(i), 500.1 + 0.2 * f64::from(i)));
        let groups = narrow.chain([(490.0, 510.0)]).map(|(low, high)| {
            let window = QuadrupoleIsolationScheme::from_xxyy([(low, high, 0.5, 1.5)].into_iter());
            let peaks = vec![peak::<WindowCycleIndex>(300.0, 1.0)];
            let (peaks, _) = IndexedPeakGroup::testing_new(peaks, CycleToRTMapping::new(rts()), 4);
            (window, peaks)
        });
        let ms1 = vec![peak::<MS1CycleIndex>(500.0, 1.0)];
        let (ms1, _) = IndexedPeakGroup::testing_new(ms1, CycleToRTMapping::new(rts()), 4);
        let index = IndexedTimstofPeaks::from_parts(ms1, groups.collect());
        let mzs = [500.0, 501.0].map(|mz| TupleRange::try_new(mz - 0.05, mz + 0.05).unwrap());
        let read: Vec<_> = index
            .filter_precursor_ranges(mzs.into_iter(), Unrestricted)
            .map(|(window, _)| window.fragmented_range().unwrap().0.round_ties_even())
            .collect();
        assert_eq!(read, [500.0, 501.0, 490.0]);
    }

    #[test]
    fn precursor_and_fragment_queries_use_their_own_mz_windows() {
        let (ms1, _) = IndexedPeakGroup::testing_new(
            vec![peak::<MS1CycleIndex>(500.0, 1.0), peak(500.03, 2.0)],
            CycleToRTMapping::new(vec![0, 1000, 2000]),
            4,
        );
        let (ms2, _) = IndexedPeakGroup::testing_new(
            vec![
                peak::<WindowCycleIndex>(300.0, 4.0),
                peak(300.03, 8.0),
                peak(300.1, 16.0),
            ],
            CycleToRTMapping::new(vec![0, 1000, 2000]),
            4,
        );
        let isolation =
            QuadrupoleIsolationScheme::from_xxyy([(450.0, 550.0, 0.5, 1.5)].into_iter());
        let built = IndexedTimstofPeaks::from_parts(ms1, vec![(isolation, ms2)]);
        let source = OwnedTarget::<usize>::builder()
            .id(1)
            .mobility_ook0(1.0)
            .rt_value(1.0)
            .precursor(500.0, 2)
            .precursor_labels(tinyvec::tiny_vec!(0))
            .fragment_labels(tinyvec::tiny_vec!(0usize))
            .fragment_mzs(vec![300.0])
            .try_build()
            .unwrap();
        let rt = ResolvedRt::from_mapping(
            RtSelection::FullRun,
            &RtTolerance::Unrestricted,
            built.ms1_cycle_mapping(),
        )
        .unwrap();
        let query = ExtractionQuery::new(&source, rt, within_default(&source));
        let tolerance = PeakTolerance {
            ms1: MzTolerance::Absolute((0.01, 0.01)),
            ms2: MzTolerance::Absolute((0.05, 0.05)),
            ..PeakTolerance::default()
        };

        let cache = tempfile::tempdir().unwrap();
        let path = cache.path().join("index");
        built.save_to_directory(&path).unwrap();
        let (cached, origin) = crate::serde::load_index_auto(path.to_str().unwrap(), None).unwrap();
        assert_eq!(origin, crate::serde::IndexSource::CachedIdx);
        // No subsequent query should need the backing files.
        cache.close().unwrap();
        for index in [&built, &cached] {
            let mut point = PointIntensityAggregator::new(&query);
            index.add_query(&mut point, &tolerance);
            assert_eq!(point.intensity, 13.0);

            let mut chrom =
                ChromatogramCollector::<usize, f32>::new(&query, index.ms1_cycle_mapping())
                    .unwrap();
            index.add_query(&mut chrom, &tolerance);
            assert_eq!(chrom.n_precursor_peaks_added, 1);
            assert_eq!(chrom.n_fragment_peaks_added, 2);

            let mut spectrum = SpectralCollector::<usize, f32>::new(&query);
            index.add_query(&mut spectrum, &tolerance);
            assert_eq!(*spectrum.iter_precursors().next().unwrap().1, 1.0);
            assert_eq!(*spectrum.iter_fragments().next().unwrap().1, 12.0);

            let mut stats = SpectralCollector::<usize, MzMobilityStatsCollector>::new(&query);
            let mut observed = Vec::with_capacity(3);
            index.add_query(
                &mut ObservedSpectrum {
                    spectrum: &mut stats,
                    observe_peak: &mut |peak| {
                        observed.push((peak.level, peak.reference_mz, peak.mz))
                    },
                },
                &tolerance,
            );
            assert_eq!(stats.iter_precursors().next().unwrap().1.weight(), 1.0);
            assert_eq!(stats.iter_fragments().next().unwrap().1.weight(), 12.0);
            assert_eq!(observed.len(), 3);
            assert_eq!(observed[0], (MsLevel::Ms1, 500.0, 500.0));
            assert!(observed.contains(&(MsLevel::Ms2, 300.0, 300.0)));
            assert!(observed.contains(&(MsLevel::Ms2, 300.0, 300.03)));
        }
    }
}
