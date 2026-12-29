//! What the spectrum at the apex says: one owned re-extraction chain.
//!
//! [`measure_spectrum`] runs three queries in the at-apex window
//! ([`ResolvedRt::apex_triplet`]) into one worker-owned [`SpectrumScratch`]:
//!
//! 1. the spectral pass (effective tolerance) supplies the recentering
//!    mobility and, for fine sweeps, the apex-cycle transmission profile;
//! 2. the refined pass (refined tolerance, same collector, recentered)
//!    supplies the m/z and mobility offsets, the relative intensities and the
//!    unshifted lazyscore;
//! 3. the isotope pass (refined tolerance, fragments shifted +1 isotope), when
//!    the library enables fragment isotopes, supplies the shifted lazyscore.
//!
//! The blocks are built from the collectors at their readers. Any other
//! re-query is its own measurement, called by the kernel.

use timscentroid::rt_mapping::{
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
};
use timsquery::models::indexed_data::ProfiledSpectrum;
use timsquery::{
    ExtractionQuery,
    IonLimits,
    MzMobilityStatsCollector,
    ResolvedMobility,
    ResolvedRt,
    SpectralCollector,
    Target,
};

use super::apex_finding::Located;
use super::blocks::ion_errors::IonErrors;
use super::blocks::lazy::SecondaryLazyScores;
use super::blocks::mobility::MobilityScores;
use super::blocks::relative_intensities::RelativeIntensities;
use super::blocks::transmission::{
    Profile,
    Sweep,
    Transmission,
};
use super::offsets::MzMobilityOffsets;
use super::query_bounds::QueryBounds;
use crate::data_sources::reference_library::RefQuery;
use crate::traits::{
    BatchIndex,
    MappableRTCycles,
};
use crate::{
    IonAnnot,
    ScorerQueriable,
};

/// The score blocks of the spectrum at the apex.
#[derive(Debug, Clone, Copy)]
pub struct SpectralBlocks {
    /// `None` when the run does not measure it.
    pub mobility: Option<MobilityScores>,
    pub ion_errors: IonErrors,
    pub rel_intensities: RelativeIntensities,
    pub secondary_lazy: SecondaryLazyScores,
}

/// The collectors of [`measure_spectrum`], owned by a main worker and reused
/// across candidates.
#[derive(Debug)]
pub struct SpectrumScratch {
    /// The spectral, then the refined pass.
    refined: SpectralCollector<IonAnnot, MzMobilityStatsCollector>,
    /// The isotope pass; stale when the library disables fragment isotopes.
    isotope: SpectralCollector<IonAnnot, f32>,
}

/// The spectral blocks of `query` in the at-apex window `rt`.
#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
pub fn measure_spectrum<I: ScorerQueriable>(
    index: &I,
    query: &RefQuery<'_>,
    rt: ResolvedRt,
    bounds: &QueryBounds,
    scratch: &mut SpectrumScratch,
) -> SpectralBlocks {
    let primary = bounds.primary_mobility(query);
    scratch.requery(index, query, rt, primary, bounds, |spectrum| {
        index.add_query(spectrum, bounds.peak())
    });
    scratch.blocks(index, query, primary)
}

impl SpectrumScratch {
    /// Collectors for queries of up to `limits` ions.
    pub fn new(limits: IonLimits) -> Self {
        Self {
            refined: SpectralCollector::with_capacity(limits),
            isotope: SpectralCollector::with_capacity(limits),
        }
    }

    /// Measure the ordinary spectrum and, on a sweep, collect transmission
    /// using the primary tolerance. The pick is relative to the extraction.
    pub(crate) fn measure_at_apex(
        &mut self,
        index: &impl BatchIndex,
        query: &RefQuery<'_>,
        located: &Located<'_, IonAnnot>,
        bounds: &QueryBounds,
        sweep: Option<&Sweep>,
        profile: &mut Option<Profile>,
    ) -> (SpectralBlocks, Transmission) {
        let pick = located.pick();
        let cycle = located.extraction().chromatograms.cycle_offset() + pick.cycle();
        let apex = MS1CycleIndex::new(u32::try_from(cycle).expect("bounded apex cycle"));
        let rt = ResolvedRt::apex_triplet(index.ms1_cycle_mapping(), apex);
        let Some(sweep) = sweep else {
            return (
                measure_spectrum(index, query, rt, bounds, self),
                Transmission::MISSING,
            );
        };
        let profile = profile.get_or_insert_with(Profile::new);
        profile.reset(sweep, query.mono_precursor_mz(), query.fragment_count());
        let apex_cycle = WindowCycleIndex::from(apex);
        let primary = bounds.primary_mobility(query);
        let transmission = self.requery(index, query, rt, primary, bounds, |spectrum| {
            index.add_query(
                &mut ProfiledSpectrum {
                    spectrum,
                    apex_cycle,
                    profile,
                },
                bounds.peak(),
            );
            profile.measure_grid(sweep, index, apex_cycle, bounds.peak(), query)
        });
        (self.blocks(index, query, primary), transmission)
    }

    /// The recenter → refine → isotope chain, into the collectors.
    /// `extract_primary` fills the spectral pass; its result is returned.
    fn requery<I: ScorerQueriable, R>(
        &mut self,
        index: &I,
        query: &RefQuery<'_>,
        rt: ResolvedRt,
        primary: ResolvedMobility,
        bounds: &QueryBounds,
        extract_primary: impl FnOnce(&mut SpectralCollector<IonAnnot, MzMobilityStatsCollector>) -> R,
    ) -> R {
        let Self { refined, isotope } = self;
        refined.reset_with(&ExtractionQuery::new(query, rt, primary));
        let result = extract_primary(refined);
        let observed = match recentering_mobility(refined) {
            Some(ook0) => bounds.refined_mobility(Some(ook0 as f32)),
            None => primary,
        };
        let refined_query = ExtractionQuery::new(query, rt, observed);
        refined.reset_with(&refined_query);
        index.add_query(refined, bounds.peak());
        if !isotopes_enabled(query) {
            return result;
        }
        isotope.reset_with(&refined_query);
        crate::utils::elution_group_ops::shift_fragment_isotopes(isotope, 1);
        index.add_query(isotope, bounds.peak());
        result
    }

    /// The blocks of the last [`Self::requery`] of `query`, with the `primary` it
    /// was given: mobility errors are relative to where it searched. With
    /// fragment isotopes disabled, the isotope score and log difference are NaN.
    fn blocks(
        &self,
        index: &impl MappableRTCycles,
        query: &RefQuery<'_>,
        primary: ResolvedMobility,
    ) -> SpectralBlocks {
        let Self { refined, isotope } = self;
        let isotope = isotopes_enabled(query).then_some(isotope);
        let offsets = MzMobilityOffsets::new(refined);
        SpectralBlocks {
            mobility: index
                .mobility_kind()
                .is_scoreable()
                .then(|| MobilityScores::compute(query, &offsets, primary.expected())),
            ion_errors: IonErrors::compute(&offsets),
            rel_intensities: RelativeIntensities::measure(refined),
            secondary_lazy: SecondaryLazyScores::measure(refined, isotope),
        }
    }
}

fn isotopes_enabled(query: &RefQuery<'_>) -> bool {
    query.scoring_plan().fragment_isotopes().enabled
}

/// The weighted mean ion mobility across fragments and precursors, weights
/// `log2(intensity)`.
fn recentering_mobility(
    item: &SpectralCollector<IonAnnot, MzMobilityStatsCollector>,
) -> Option<f64> {
    let (sum_weights, sum_mobilities) = item
        .iter_fragments()
        .filter_map(|((_k, _mz), v)| {
            v.mean_mobility().ok().map(|mobility| {
                let weight = v.weight().log2();
                (weight, mobility * weight)
            })
        })
        .fold((0.0, 0.0), |(other_w, other_m), (this_w, this_m)| {
            (this_w + other_w, this_m + other_m)
        });

    let (p_sum_weights, p_sum_mobilities) = item
        .iter_precursors()
        .filter_map(|((_k, _mz), v)| {
            v.mean_mobility().ok().map(|mobility| {
                let weight = v.weight().log2();
                (weight, mobility * weight)
            })
        })
        .fold((0.0, 0.0), |(other_w, other_m), (this_w, this_m)| {
            (this_w + other_w, this_m + other_m)
        });

    let total_weight = sum_weights + p_sum_weights;
    if total_weight == 0.0 {
        return None;
    }
    let out = (sum_mobilities + p_sum_mobilities) / total_weight;

    assert!(out >= 0.0);
    assert!(out <= 2.0, "Mobility {} outside expected range [0, 2]", out);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calibration::MobilityFit;
    use crate::data_sources::reference_library::ReferenceLibrary;
    use crate::scoring::hyperscore::single_lazyscore;
    use timscentroid::IndexedTimstofPeaks;
    use timscentroid::geometry::QuadrupoleIsolationScheme;
    use timscentroid::indexing::{
        IndexedPeak,
        IndexedPeakGroup,
    };
    use timscentroid::rt_mapping::{
        CycleToRTMapping,
        MS1CycleIndex,
        RTIndex,
        WindowCycleIndex,
    };
    use timsquery::Tolerance;
    use timsquery::models::capabilities::TargetCapabilities;
    use timsquery::models::tolerance::{
        MobilityTolerance,
        MzTolerance,
        QuadTolerance,
        RtTolerance,
    };
    use timsquery::models::{
        Row,
        TargetColumnsBuilder,
    };

    /// Every ion of the query at this mobility and intensity, so the refined
    /// pass (±3% around the recentered mobility) keeps it.
    const KEPT: (f64, f32) = (1.0, 1000.0);
    /// Every fragment again at this mobility and intensity: the spectral pass
    /// sees it and moves the recentering mobility up, the refined pass drops it.
    const DROPPED: (f64, f32) = (1.1, 300.0);

    /// One target, two fragments; `isotopes: false` relabels one fragment as an
    /// unknown ion, which disables fragment isotopes library-wide.
    fn library(isotopes: bool) -> ReferenceLibrary {
        let label = |text| IonAnnot::try_from(text).unwrap();
        let first = if isotopes { label("y3") } else { label("?1") };
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        geom.push_row(Row {
            precursor_mz: 900.4,
            charge: 2,
            mobility: Some(KEPT.0 as f32),
            frags: &[(first, 300.0), (label("y8"), 800.0)],
            analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEPTIDEK").as_input(),
            ..Default::default()
        });
        let geom = geom
            .seal(crate::models::DecoyPolicy::Never)
            .expect("fixture ids are usable");
        let library = ReferenceLibrary::from_sealed_arena(timsquery::serde::TargetTable::Mzpaf {
            geom,
            frag_intens: Some(vec![1.0, 0.5]),
        })
        .expect("fixture is a valid reference library");
        assert_eq!(library.scoring_plan().fragment_isotopes().enabled, isotopes);
        library
    }

    fn peak<T: RTIndex>(
        mz: f64,
        (mobility, intensity): (f64, f32),
        cycle_index: T,
    ) -> IndexedPeak<T> {
        IndexedPeak {
            mz: mz as f32,
            intensity,
            mobility_ook0: half::f16::from_f64(mobility),
            cycle_index,
        }
    }

    /// One cycle: the query's precursors at [`KEPT`], its fragments at both
    /// [`KEPT`] and [`DROPPED`].
    fn index(query: &RefQuery<'_>) -> IndexedTimstofPeaks {
        let mut ms2 = Vec::with_capacity(4);
        for (_, mz) in query.iter_fragments_refs() {
            ms2.push(peak(mz, KEPT, WindowCycleIndex::new(0)));
            ms2.push(peak(mz, DROPPED, WindowCycleIndex::new(0)));
        }
        let ms1 = query
            .iter_precursors()
            .map(|(_, mz)| peak(mz, KEPT, MS1CycleIndex::new(0)))
            .collect();
        let (ms2, _) = IndexedPeakGroup::testing_new(ms2, CycleToRTMapping::new(vec![0]), 4);
        let (ms1, _) = IndexedPeakGroup::testing_new(ms1, CycleToRTMapping::new(vec![0]), 4);
        let window = QuadrupoleIsolationScheme::from_xxyy([(850.0, 950.0, 0.6, 1.4)].into_iter());
        IndexedTimstofPeaks::from_parts(ms1, vec![(window, ms2)])
    }

    /// Spectral pass unrestricted in mobility; refined pass ±3%.
    fn measure(library: &ReferenceLibrary) -> SpectralBlocks {
        let query = library.item_at(library.geometry().flats().next().unwrap());
        let index = index(&query);
        let tolerance = Tolerance {
            ms1: MzTolerance::Ppm((15.0, 15.0)),
            ms2: MzTolerance::Ppm((15.0, 15.0)),
            rt: RtTolerance::Unrestricted,
            mobility: MobilityTolerance::Unrestricted,
            quad: QuadTolerance::Absolute((0.1, 0.1)),
        };
        let cycles = index.ms1_cycle_mapping();
        let measured = MobilityFit::RunWide {
            window: MobilityTolerance::Unrestricted,
        };
        let bounds = QueryBounds::whole_run(measured, &tolerance, cycles);
        let rt = ResolvedRt::apex_triplet(index.ms1_cycle_mapping(), MS1CycleIndex::new(0));
        let mut scratch = SpectrumScratch::new(library.ion_limits());
        measure_spectrum(&index, &query, rt, &bounds, &mut scratch)
    }

    #[test]
    fn fitted_mobility_centers_the_apex_query_and_its_errors() {
        let library = library(true);
        let query = library.item_at(library.geometry().flats().next().unwrap());
        let index = index(&query);
        let predicted = MobilityFit::at(DROPPED.0);
        let bounds =
            QueryBounds::whole_run(predicted, &Tolerance::default(), index.ms1_cycle_mapping());
        let primary = bounds.primary_mobility(&query);
        assert!((f64::from(primary.expected().unwrap()) - DROPPED.0).abs() < 1e-5);
        let window = primary.window().unwrap();
        assert!((window.end() - window.start() - 0.002).abs() < 1e-5);
        let rt = ResolvedRt::apex_triplet(index.ms1_cycle_mapping(), MS1CycleIndex::new(0));
        let mut scratch = SpectrumScratch::new(library.ion_limits());
        let blocks = measure_spectrum(&index, &query, rt, &bounds, &mut scratch);
        assert_eq!(
            blocks.secondary_lazy.ms2_lazyscore,
            single_lazyscore([DROPPED.1; 2])
        );
        // Errors are from the searched mobility, not 10% off from the library one.
        for error in &blocks.mobility.unwrap().ms2_mobility_errors[..2] {
            assert!(error.abs() < 0.1, "{blocks:?}");
        }
        assert_eq!(query.mobility_ook0(), Some(KEPT.0 as f32));
    }

    #[test]
    fn the_refined_pass_supplies_the_blocks_not_the_spectral_pass() {
        let blocks = measure(&library(true));
        let (kept, dropped) = (KEPT.1, KEPT.1 + DROPPED.1);

        // Offsets: only the kept ions, at the reference mobility.
        assert!(
            (blocks.mobility.unwrap().obs_mobility - 1.0).abs() < 1e-4,
            "{blocks:?}"
        );
        // Relative intensities: two equal fragments of the kept intensity.
        let ratio = (f64::from(kept).ln_1p() - f64::from(2.0 * kept).ln_1p()) as f32;
        assert_eq!(
            blocks.rel_intensities.ms2_intensity_ratios[..2],
            [ratio, ratio]
        );
        // Unshifted lazyscore: the kept intensities, not the spectral sum.
        let lazyscore = single_lazyscore([kept, kept]);
        assert_ne!(lazyscore, single_lazyscore([dropped, dropped]));
        assert_eq!(blocks.secondary_lazy.ms2_lazyscore, lazyscore);
        // The isotope pass ran and found no shifted signal.
        let isotopes = blocks.secondary_lazy.isotopes;
        assert!(isotopes.ms2_isotope_lazyscore.is_finite(), "{isotopes:?}");
        assert!(isotopes.ms2_isotope_lazyscore_log_diff.is_finite());
    }

    #[test]
    fn disabled_fragment_isotopes_leave_only_the_isotope_scores_nan() {
        let enabled = measure(&library(true));
        let disabled = measure(&library(false));
        let isotopes = disabled.secondary_lazy.isotopes;
        assert!(isotopes.ms2_isotope_lazyscore.is_nan());
        assert!(isotopes.ms2_isotope_lazyscore_log_diff.is_nan());
        assert_eq!(
            disabled.secondary_lazy.ms2_lazyscore,
            enabled.secondary_lazy.ms2_lazyscore
        );
        assert_eq!(
            disabled.mobility.unwrap().obs_mobility,
            enabled.mobility.unwrap().obs_mobility
        );
        assert_eq!(
            disabled.rel_intensities.ms2_intensity_ratios,
            enabled.rel_intensities.ms2_intensity_ratios
        );
    }
}
