//! Where the apex is and what the traces say there.
//!
//! A finder is a plain function over the filled series ([`profile_argmax`]
//! is the only one). [`Located::new`] runs a finder on a [`Filled`] view and
//! binds the [`Pick`] to that fill, so a pick cannot be paired with another
//! fill. [`measure_apex`] measures the apex-stage blocks at a [`Located`]:
//! window evidence, apex features, primary scores, counts, intensities and
//! the apex lazyscores, plus the FWHM of the cosine profile.

use std::ops::Range;

use crate::data_sources::reference_library::RowHandles;
use timsquery::models::OwnedSourceId;

use super::traces::{
    ElutionTraces,
    Filled,
};
use super::{
    NUM_MS1_IONS,
    NUM_MS2_IONS,
};
use crate::IonAnnot;
use crate::errors::DataProcessingError;
use crate::models::ExpectedIntensities;
use crate::scoring::blocks::apex_evidence::{
    ApexEvidence,
    CoelutionScratch,
    compute_apex_evidence,
};
use crate::scoring::blocks::apex_features::{
    ApexFeatureScratch,
    ApexFeatures,
    compute_apex_features,
    compute_weighted_score,
};
use crate::scoring::blocks::counts::ApexCounts;
use crate::scoring::blocks::intensities::Intensities;
use crate::scoring::blocks::lazy::ApexLazyScores;
use crate::scoring::blocks::primary::PrimaryScores;
use crate::utils::top_n_array::TopNArray;
use timsquery::models::aggregators::ChromatogramCollector;
use timsquery::traits::KeyLike;
use timsquery::{
    MzMobilityStatsCollector,
    SpectralCollector,
};

/// Reference values and library handles carried through candidate scoring.
/// Chemistry stays in the owning library, resolved through `handles.row`.
#[derive(Debug, Clone)]
pub struct CandidateMetadata {
    /// Whether this scored variant is a target rather than a decoy.
    pub is_target: bool,

    pub charge: u8,

    /// The arena row scored and the group it competes in. The ids a reader
    /// wants are resolved from these at the writer.
    pub handles: RowHandles,

    /// Stable library identity, independent of arena storage order.
    pub source_id: OwnedSourceId,

    /// Retention time from spectral library (unit-agnostic: iRT, minutes, or seconds).
    pub library_rt: f32,

    /// Calibrated retention time in seconds (predicted observed RT for this run).
    /// NaN when no prediction is available.
    pub calibrated_rt_seconds: f32,

    /// Reference ion mobility (ook0) from library.
    pub ref_mobility_ook0: f32,

    /// Reference precursor m/z from library.
    pub ref_precursor_mz: f64,
}

/// The expected intensities of one query and the chromatograms extracted for
/// it, on one cycle axis.
#[derive(Debug)]
pub struct Extraction<T: KeyLike> {
    /// The expected theoretical intensities of precursor and fragment ions.
    pub expected_intensities: ExpectedIntensities<T>,

    /// The observed chromatogram data collected from the instrument.
    pub chromatograms: ChromatogramCollector<T, f32>,
}

/// A finder's answer: a local cycle and the value it picked there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FinderHit {
    pub cycle: usize,
    pub value: f32,
}

/// The finder: the first maximum of `apex_profile`, skipping NaN. An empty,
/// all-NaN or all −∞ profile has no maximum, and a zero maximum is no signal;
/// both are [`DataProcessingError::ExpectedNonEmptyData`].
pub fn profile_argmax(traces: &ElutionTraces) -> Result<FinderHit, DataProcessingError> {
    let Some((value, cycle)) = masked_argmax(traces.apex_profile(), &[]) else {
        return Err(DataProcessingError::ExpectedNonEmptyData {
            context: Some("No main score found".into()),
        });
    };
    if value == 0.0 {
        return Err(DataProcessingError::ExpectedNonEmptyData {
            context: Some("No non-0 main score".into()),
        });
    }
    Ok(FinderHit { cycle, value })
}

/// Where the finder put the apex of one fill: cycle, RT and the lazyscore
/// rise/fall around it.
#[derive(Debug, Clone, Copy)]
pub struct Pick {
    cycle: usize,
    retention_time_ms: u32,
    rising_cycles: u8,
    falling_cycles: u8,
    profile_value: f32,
}

impl Pick {
    /// Local cycle index of the apex within the extraction.
    #[must_use]
    pub fn cycle(&self) -> usize {
        self.cycle
    }

    /// Retention time at the apex (ms).
    #[must_use]
    pub fn retention_time_ms(&self) -> u32 {
        self.retention_time_ms
    }

    #[must_use]
    pub fn rising_cycles(&self) -> u8 {
        self.rising_cycles
    }

    #[must_use]
    pub fn falling_cycles(&self) -> u8 {
        self.falling_cycles
    }

    /// The finder's value at the apex. For [`profile_argmax`] it is
    /// window-normalized: comparable between cycles of ONE extraction, never
    /// between extractions.
    #[must_use]
    pub fn profile_value(&self) -> f32 {
        self.profile_value
    }
}

/// A [`Pick`] bound to the fill it was found on.
pub struct Located<'a, K: KeyLike> {
    filled: Filled<'a, K>,
    pick: Pick,
}

impl<'a, K: KeyLike> Located<'a, K> {
    /// Runs `finder` on `filled` and maps its cycle to RT once.
    /// `rt_mapper` maps a run-global cycle to RT in ms.
    ///
    /// # Errors
    /// The finder's error: no usable apex in this fill.
    pub fn new(
        filled: Filled<'a, K>,
        finder: impl FnOnce(&ElutionTraces) -> Result<FinderHit, DataProcessingError>,
        rt_mapper: &dyn Fn(usize) -> u32,
    ) -> Result<Self, DataProcessingError> {
        let traces = filled.traces();
        let FinderHit { cycle, value } = finder(traces)?;
        assert!(
            cycle < traces.len(),
            "cycle={cycle} cycles={}",
            traces.len()
        );
        let (rising_cycles, falling_cycles) = rise_and_fall(traces.ms2_lazyscore(), cycle);
        let cycle_offset = filled.extraction().chromatograms.cycle_offset();
        let pick = Pick {
            cycle,
            retention_time_ms: rt_mapper(cycle + cycle_offset),
            rising_cycles,
            falling_cycles,
            profile_value: value,
        };
        Ok(Self { filled, pick })
    }

    #[must_use]
    pub fn pick(&self) -> &Pick {
        &self.pick
    }

    /// The raw series of the fill.
    #[must_use]
    pub fn traces(&self) -> &'a ElutionTraces {
        self.filled.traces()
    }

    #[must_use]
    pub fn extraction(&self) -> &'a Extraction<K> {
        self.filled.extraction()
    }

    #[must_use]
    pub fn filled(&self) -> &Filled<'a, K> {
        &self.filled
    }
}

/// The apex-stage score blocks at one [`Located`], plus the RT the finalize
/// stage reads and the FWHM shadows and the calibrant dump read.
#[derive(Debug, Clone, Copy)]
pub struct ApexBlocks {
    /// Full width at half maximum of the raw cosine profile at the apex, in
    /// cycles.
    pub(super) peak_width_cycles: f32,
    /// Retention time at the apex (ms), the pick's.
    pub retention_time_ms: u32,

    pub evidence: ApexEvidence,
    pub features: ApexFeatures,
    pub primary: PrimaryScores,
    pub counts: ApexCounts,
    pub intensities: Intensities,
    pub apex_lazy: ApexLazyScores,
}

impl ApexBlocks {
    /// The main-scoring rank of these blocks; see [`PrimaryScores::rank`].
    pub fn rank(&self) -> f32 {
        self.primary.rank()
    }

    /// Full width at half maximum of the raw cosine profile, in cycles.
    pub fn peak_width_cycles(&self) -> f32 {
        self.peak_width_cycles
    }
}

/// Scratch of [`measure_apex`], owned by a worker that measures and reused
/// across candidates.
#[derive(Debug)]
pub struct ApexScratch {
    coelution: CoelutionScratch,
    features: ApexFeatureScratch,
}

impl ApexScratch {
    /// Scratch for extractions of up to `max_frags` fragment rows.
    #[must_use]
    pub fn new(max_frags: usize) -> Self {
        Self {
            coelution: CoelutionScratch::with_frag_capacity(max_frags),
            features: ApexFeatureScratch::new(max_frags),
        }
    }
}

/// The apex-stage blocks at `located`. The window evidence and the shape
/// features read the smoothed view when the fill has one; the FWHM,
/// intensities and lazyscores read the raw series.
///
/// # Errors
/// [`DataProcessingError::ExpectedFiniteNonNanData`] when the lazyscore z is
/// NaN.
#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
pub fn measure_apex<K: KeyLike + Default>(
    located: &Located<'_, K>,
    scratch: &mut ApexScratch,
) -> Result<ApexBlocks, DataProcessingError> {
    let traces = located.traces();
    let extraction = located.extraction();
    let smoothed = located.filled().smoothed();
    let pick = located.pick();
    let apex = pick.cycle;
    let fragments = &extraction.chromatograms.fragments;
    assert!(apex < traces.len(), "apex={apex} cycles={}", traces.len());

    let evidence = compute_apex_evidence(
        traces.cosine_profile(),
        traces.scribe_profile(),
        fragments,
        smoothed.map_or(&fragments.arr, |view| view.fragments),
        extraction
            .expected_intensities
            .fragment_intensities
            .as_slice(),
        &mut scratch.coelution,
    );
    let peak_width_cycles = super::apex_dsp::estimate_fwhm(traces.cosine_profile(), apex);
    let features = compute_apex_features(
        fragments,
        &extraction.chromatograms.precursors,
        &extraction.expected_intensities,
        (traces.cosine_profile(), traces.ms1_precursor_trace()),
        apex,
        peak_width_cycles,
        smoothed,
        &mut scratch.features,
    );
    let (next_val, second_next_val) = rival_values(traces, pick);
    let cycle_val = traces.apex_profile()[apex];
    let primary = PrimaryScores {
        main_score: compute_weighted_score(evidence.apex_evidence, &features),
        delta_next: cycle_val - next_val,
        delta_second_next: cycle_val - second_next_val,
    };

    let (ms1_summed_intensity, _) = sum_intensities_at(&extraction.chromatograms.precursors, apex);
    let (ms2_summed_intensity, ms2_npeaks) = sum_intensities_at(fragments, apex);

    // The baseline window is the pick's rise/fall.
    let lazyscore = traces.ms2_lazyscore();
    let lambda = baseline_lambda(lazyscore, apex, pick.rising_cycles, pick.falling_cycles);
    let norm_lazy_std = lambda.sqrt().max(1.0) as f32;
    let lazyscore_at = lazyscore[apex];
    let lazyscore_z = lazyscore_at / norm_lazy_std;
    if lazyscore_z.is_nan() {
        return Err(DataProcessingError::ExpectedFiniteNonNanData {
            context: format!("Lazy score is NaN {} and {}", lazyscore_at, norm_lazy_std),
        });
    }

    Ok(ApexBlocks {
        peak_width_cycles,
        retention_time_ms: pick.retention_time_ms,
        evidence,
        features,
        primary,
        counts: ApexCounts {
            rising_cycles: pick.rising_cycles,
            falling_cycles: pick.falling_cycles,
            npeaks: ms2_npeaks as u8,
        },
        intensities: Intensities {
            ms2_summed_intensity,
            ms1_summed_intensity,
        },
        apex_lazy: ApexLazyScores {
            apex_lazyscore: lazyscore_at,
            lazyscore_z,
            lazyscore_vs_baseline: (lazyscore_at as f64 / lambda) as f32,
        },
    })
}

/// `apex_profile` at the two strongest rivals of the pick: the maximum
/// outside the pick's region (twice its rise/fall), then the maximum outside
/// that rival's region (once its rise/fall) as well. A missing rival is 0.0.
fn rival_values(traces: &ElutionTraces, pick: &Pick) -> (f32, f32) {
    let profile = traces.apex_profile();
    let mut mask: [Range<usize>; 2] = [
        peak_region(
            profile.len(),
            pick.cycle,
            pick.rising_cycles,
            pick.falling_cycles,
            2,
        ),
        0..0,
    ];
    let (next_val, next_loc) = masked_argmax(profile, &mask[..1]).unwrap_or((0.0, pick.cycle));
    let (next_rise, next_fall) = rise_and_fall(traces.ms2_lazyscore(), next_loc);
    mask[1] = peak_region(profile.len(), next_loc, next_rise, next_fall, 1);
    let (second_next_val, _) = masked_argmax(profile, &mask).unwrap_or((0.0, pick.cycle));
    (next_val, second_next_val)
}

/// The first maximum of `scores` outside every range of `mask`, skipping NaN.
/// `None` when no cycle beats −∞.
fn masked_argmax(scores: &[f32], mask: &[Range<usize>]) -> Option<(f32, usize)> {
    let mut best_val = f32::NEG_INFINITY;
    let mut best_idx = None;
    for (i, &val) in scores.iter().enumerate() {
        if val.is_nan() || mask.iter().any(|range| range.contains(&i)) {
            continue;
        }
        if val > best_val {
            best_val = val;
            best_idx = Some(i);
        }
    }
    best_idx.map(|i| (best_val, i))
}

/// `[apex - rise * factor, apex + fall * factor]`, clamped to `len`.
fn peak_region(len: usize, apex: usize, rise: u8, fall: u8, factor: usize) -> Range<usize> {
    let start = apex.saturating_sub(usize::from(rise) * factor);
    let end = (apex + usize::from(fall) * factor + 1).min(len);
    start..end
}

/// Lazyscore rise and fall around `apex`: the non-increasing steps on each
/// side, the apex included, capped at 10.
fn rise_and_fall(lazyscore: &[f32], apex: usize) -> (u8, u8) {
    (
        count_falling_steps(apex, -1, lazyscore),
        count_falling_steps(apex, 1, lazyscore),
    )
}

/// Count non-increasing steps from `start` in direction `step`.
/// Returns at least 1 (the apex itself counts), capped at MAX_WIDTH.
fn count_falling_steps(start: usize, step: i32, slc: &[f32]) -> u8 {
    const MAX_WIDTH: u8 = 10;
    let mut count = 0;
    let edge = slc.len() as i32;
    let mut last = slc[start];
    while count < MAX_WIDTH {
        let next = start as i32 + (step * count as i32);
        if next < 0 || next >= edge {
            break;
        }
        let next = next as usize;
        let score = slc[next];
        if score > last {
            break;
        }
        last = score;
        count += 1;
    }
    count
}

/// Mean lazyscore over the baseline window (four times the rise/fall) minus
/// the peak window (twice), NaN cells counted as zero; at least 1.0.
fn baseline_lambda(lazyscore: &[f32], apex: usize, raise: u8, fall: u8) -> f64 {
    let max_width = lazyscore.len();

    let peak_start = apex.saturating_sub((raise as usize) * 2);
    let peak_end = (apex + (fall as usize) * 2 + 1).min(max_width);

    let base_start = apex.saturating_sub((raise as usize) * 4);
    let base_end = (apex + (fall as usize) * 4 + 1).min(max_width);

    let mut sum = 0.0;
    let mut count = 0;

    let baseline = &lazyscore[base_start..base_end];
    for (offset, &val) in baseline.iter().enumerate() {
        let i = base_start + offset;
        if i >= peak_start && i < peak_end {
            continue;
        }
        if !val.is_nan() {
            sum += val as f64;
        }
        count += 1;
    }

    if count == 0 {
        1.0
    } else {
        (sum / count as f64).max(1.0)
    }
}

/// Positive intensity summed over every ion at cycle `idx`, and how many ions
/// had any.
fn sum_intensities_at<K: KeyLike>(
    mz_array: &timsquery::models::MzMajorIntensityArray<K, f32>,
    idx: usize,
) -> (f32, usize) {
    let mut sum = 0.0;
    let mut count = 0;
    for (_, chrom) in mz_array.iter_mzs() {
        if idx < chrom.len() {
            let val = chrom[idx];
            if val > 0.0 {
                sum += val;
                count += 1;
            }
        }
    }
    (sum, count)
}

/// Raw collector of the relative intensities of the MS1 and MS2 ions
/// (relative to total intensity of the respective MS level). Projected into
/// the [`crate::scoring::blocks::relative_intensities::RelativeIntensities`]
/// block via `from_collector`.
#[derive(Debug, Clone, Copy)]
pub struct RelativeIntensityCollector {
    pub ms1: TopNArray<NUM_MS1_IONS, f32>,
    pub ms2: TopNArray<NUM_MS2_IONS, f32>,
}

impl RelativeIntensityCollector {
    pub fn new(agg: &SpectralCollector<IonAnnot, MzMobilityStatsCollector>) -> Self {
        let mut ms1: TopNArray<NUM_MS1_IONS, f32> = TopNArray::new();
        let mut ms2: TopNArray<NUM_MS2_IONS, f32> = TopNArray::new();

        let tot_l1p_ms1: f64 = agg
            .iter_precursors()
            .map(|(_k, v)| v.weight())
            .sum::<f64>()
            .ln_1p();
        let tot_l1p_ms2: f64 = agg
            .iter_fragments()
            .map(|(_k, v)| v.weight())
            .sum::<f64>()
            .ln_1p();

        agg.iter_precursors().for_each(|((k, _mz), v)| {
            // Note isotope keys < 0 mean 'decoy' isotopes
            let weight = v.weight();
            if k >= 0i8 && weight > 0.0 {
                ms1.push((weight.ln_1p() - tot_l1p_ms1) as f32);
            }
        });

        agg.iter_fragments().for_each(|(_k, v)| {
            let weight = v.weight();
            if weight > 0.0 {
                ms2.push((weight.ln_1p() - tot_l1p_ms2) as f32);
            }
        });
        Self { ms1, ms2 }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::scoring::apex_dsp::argmax;
    use crate::scoring::rank::calibrant_rank;
    use crate::scoring::traces::{
        Smoothing,
        TraceBuffers,
        TraceSpec,
    };
    use timscentroid::rt_mapping::CycleToRTMapping;
    use timsquery::models::tolerance::RtTolerance;
    use timsquery::models::{
        Array2D,
        MzMajorIntensityArray,
    };
    use timsquery::{
        ResolvedRt,
        RtSelection,
    };

    pub(crate) fn extraction(fragment: &[f32], precursor: &[f32]) -> Extraction<u8> {
        let cycles = fragment.len();
        assert_eq!(precursor.len(), cycles);
        let rt = CycleToRTMapping::new((0..cycles).map(rt_ms).collect());
        let window =
            ResolvedRt::from_mapping(RtSelection::FullRun, &RtTolerance::Unrestricted, &rt)
                .unwrap();
        Extraction {
            expected_intensities: ExpectedIntensities::try_from_pairs([(0_u8, 1.0)], [(0, 1.0)])
                .unwrap(),
            chromatograms: ChromatogramCollector {
                mobility_ook0: 1.0,
                rt: window,
                precursor_mono_mz: 500.0,
                precursor_charge: 2,
                precursor_mz_limits: (500.0, 500.0),
                precursors: MzMajorIntensityArray {
                    arr: Array2D::from_flat_vector(precursor.to_vec(), 1, cycles).unwrap(),
                    mz_order: vec![(0, 500.0)],
                    cycle_offset: 0,
                },
                fragments: MzMajorIntensityArray {
                    arr: Array2D::from_flat_vector(fragment.to_vec(), 1, cycles).unwrap(),
                    mz_order: vec![(0_u8, 250.0)],
                    cycle_offset: 0,
                },
                n_precursor_peaks_added: u64::try_from(cycles).unwrap(),
                n_fragment_peaks_added: u64::try_from(cycles).unwrap(),
                n_quad_windows_matched: 1,
            },
        }
    }

    pub(crate) fn rt_ms(cycle: usize) -> u32 {
        u32::try_from(cycle).unwrap() * 1000
    }

    fn buffers(smoothing: Smoothing, cycles: usize) -> TraceBuffers {
        TraceBuffers::new(TraceSpec::new(smoothing), cycles, 1)
    }

    fn measure(
        buffers: &mut TraceBuffers,
        candidate: &Extraction<u8>,
    ) -> Result<(Pick, ApexBlocks), DataProcessingError> {
        let located = Located::new(buffers.fill(candidate), profile_argmax, &rt_ms)?;
        let blocks = measure_apex(&located, &mut ApexScratch::new(1))?;
        Ok((*located.pick(), blocks))
    }

    fn assert_raw_apex_fields_equal(smoothed: &ApexBlocks, raw: &ApexBlocks) {
        assert_eq!(smoothed.retention_time_ms, raw.retention_time_ms);
        assert_eq!(smoothed.peak_width_cycles, raw.peak_width_cycles);
        assert_eq!(smoothed.evidence.cosine_au, raw.evidence.cosine_au);
        assert_eq!(smoothed.evidence.scribe_au, raw.evidence.scribe_au);
        assert_eq!(
            smoothed.intensities.ms1_summed_intensity,
            raw.intensities.ms1_summed_intensity
        );
        assert_eq!(
            smoothed.intensities.ms2_summed_intensity,
            raw.intensities.ms2_summed_intensity
        );
        assert_eq!(smoothed.apex_lazy.lazyscore_z, raw.apex_lazy.lazyscore_z);
    }

    #[test]
    fn calibrant_rank_is_the_lazyscore_main_scoring_measures_at_the_same_apex() {
        let candidate = extraction(
            &[0.0, 1.0, 4.0, 21.0, 7.0, 1.0, 0.0],
            &[0.0, 1.0, 1.0, 8.0, 2.0, 0.0, 0.0],
        );
        let mut calibrant = buffers(Smoothing::Off, 7);
        let located = Located::new(calibrant.fill(&candidate), profile_argmax, &rt_ms).unwrap();
        let rank = calibrant_rank(&located).unwrap();
        let mut main = buffers(Smoothing::SavGol7, 7);
        let (pick, full) = measure(&mut main, &candidate).unwrap();

        assert_eq!(located.pick().cycle(), 3);
        assert_eq!(pick.cycle(), 3);
        assert!(rank.get() > 0.0);
        assert_eq!(
            rank.get().to_bits(),
            full.apex_lazy.apex_lazyscore.to_bits()
        );
    }

    #[test]
    fn smoothing_changes_precursor_match_without_moving_the_pick() {
        let candidate = extraction(
            &[0.0, 0.0, 0.0, 21.0, 0.0, 0.0, 0.0],
            &[7.0, 0.0, 0.0, 8.0, 0.0, 0.0, 0.0],
        );
        let mut smoothing = buffers(Smoothing::SavGol7, 7);
        let mut raw_buffers = buffers(Smoothing::Off, 7);
        let (raw_pick, raw) = measure(&mut raw_buffers, &candidate).unwrap();
        let (pick, smoothed) = measure(&mut smoothing, &candidate).unwrap();
        let filled = smoothing.fill(&candidate);
        let view = filled.smoothed().expect("seven finite cycles smooth");

        assert_eq!(raw_pick.cycle(), 3);
        assert_eq!(pick.cycle(), 3);
        assert_eq!(argmax(filled.traces().ms1_precursor_trace()), 3);
        assert_eq!(argmax(view.precursor), 0);
        assert_raw_apex_fields_equal(&smoothed, &raw);
        assert!((raw.features.precursor_apex_match - 23.0 / 30.0).abs() < 1e-6);
        assert!((smoothed.features.precursor_apex_match - 4.0 / 15.0).abs() < 1e-6);
    }

    #[test]
    fn a_fill_without_a_smoothed_view_measures_like_a_raw_worker() {
        let long = extraction(
            &[0.0, 0.0, 2.0, 0.0, 21.0, 0.0, 2.0, 0.0, 0.0],
            &[7.0, 0.0, 0.0, 0.0, 8.0, 0.0, 0.0, 0.0, 0.0],
        );
        let short = extraction(&[0.0, 17.0, 2.0, 0.0], &[0.0, 10.0, 0.0, 1.0]);
        let mut smoothing = buffers(Smoothing::SavGol7, 9);
        let mut raw_buffers = buffers(Smoothing::Off, 9);
        assert!(smoothing.smooths());
        assert!(!raw_buffers.smooths());

        let (_, smoothed) = measure(&mut smoothing, &long).unwrap();
        let (_, raw) = measure(&mut raw_buffers, &long).unwrap();
        assert_raw_apex_fields_equal(&smoothed, &raw);
        assert!(raw_buffers.fill(&long).smoothed().is_none());

        // Under seven cycles the smoothed view is absent, so every block
        // equals the raw worker's.
        let (_, bypassed) = measure(&mut smoothing, &short).unwrap();
        let (_, raw) = measure(&mut raw_buffers, &short).unwrap();
        assert!(smoothing.fill(&short).smoothed().is_none());
        assert_raw_apex_fields_equal(&bypassed, &raw);
        assert_eq!(
            bypassed.features.nonlinear_feature_array(),
            raw.features.nonlinear_feature_array()
        );
        assert_eq!(
            bypassed.evidence.nonlinear_feature_array(),
            raw.evidence.nonlinear_feature_array()
        );
        assert_eq!(bypassed.primary.main_score, raw.primary.main_score);
    }

    #[test]
    fn masked_argmax_keeps_the_first_of_tied_maxima_and_skips_nan() {
        let scores = [1.0, f32::NAN, 5.0, 2.0, 5.0, f32::NAN];
        assert_eq!(masked_argmax(&scores, &[]), Some((5.0, 2)));
        assert_eq!(
            masked_argmax(&scores, std::slice::from_ref(&(1..3))),
            Some((5.0, 4))
        );
        assert_eq!(masked_argmax(&scores, &[1..3, 4..5]), Some((2.0, 3)));
        assert_eq!(masked_argmax(&[f32::NAN; 3], &[]), None);
        assert_eq!(masked_argmax(&[f32::NEG_INFINITY; 3], &[]), None);
        assert_eq!(masked_argmax(&[], &[]), None);
    }

    #[test]
    fn a_fully_masked_profile_has_no_rival_and_scores_deltas_against_zero() {
        assert_eq!(
            masked_argmax(&[3.0, 4.0, 3.0], std::slice::from_ref(&(0..3))),
            None
        );
        assert_eq!(peak_region(3, 1, 10, 10, 2), 0..3);
        assert_eq!(peak_region(9, 4, 1, 2, 1), 3..7);
        assert_eq!(peak_region(9, 4, 1, 2, 2), 2..9);

        // One cycle: the pick masks the whole window, so both rivals are
        // missing and both deltas equal the profile value at the pick.
        let candidate = extraction(&[9.0], &[1.0]);
        let mut raw = buffers(Smoothing::Off, 1);
        let filled = raw.fill(&candidate);
        let at_pick = filled.traces().apex_profile()[0];
        let located = Located::new(filled, profile_argmax, &rt_ms).unwrap();
        assert_eq!(rival_values(located.traces(), located.pick()), (0.0, 0.0));
        let blocks = measure_apex(&located, &mut ApexScratch::new(1)).unwrap();
        assert_eq!(blocks.primary.delta_next, at_pick);
        assert_eq!(blocks.primary.delta_second_next, at_pick);
    }

    #[test]
    fn rivals_are_the_first_maxima_outside_each_masked_region() {
        // Pick at 4 (rise 1, fall 1 on the lazyscore): its doubled region is
        // 2..7, so the first rival is 6.0 at 0. That rival rises 1 and falls 5,
        // masking 0..6 too, so the second rival is 5.0 at 8.
        let profile = [6.0, 1.0, 0.0, 0.0, 9.0, 0.0, 0.0, 2.0, 5.0];
        let lazyscore = [9.0, 9.0, 9.0, 9.0, 5.0, 9.0, 9.0, 9.0, 9.0];
        let traces = ElutionTraces::for_tests(&profile, &lazyscore);
        let (rise, fall) = rise_and_fall(&lazyscore, 4);
        let pick = Pick {
            cycle: 4,
            retention_time_ms: 0,
            rising_cycles: rise,
            falling_cycles: fall,
            profile_value: 9.0,
        };
        assert_eq!((rise, fall), (1, 1));
        assert_eq!(rise_and_fall(&lazyscore, 0), (1, 5));
        assert_eq!(rival_values(&traces, &pick), (6.0, 5.0));
    }

    #[test]
    fn profiles_without_a_positive_maximum_have_no_pick() {
        let empty_data = |profile: &[f32]| {
            let lazyscore = vec![0.0; profile.len()];
            matches!(
                profile_argmax(&ElutionTraces::for_tests(profile, &lazyscore)),
                Err(DataProcessingError::ExpectedNonEmptyData { .. })
            )
        };
        assert!(empty_data(&[]));
        assert!(empty_data(&[f32::NAN; 4]));
        assert!(empty_data(&[f32::NEG_INFINITY; 4]));
        assert!(empty_data(&[0.0; 4]));
        assert!(empty_data(&[0.0, f32::NAN, -1.0, 0.0]));

        let lazyscore = [0.0; 4];
        let hit = profile_argmax(&ElutionTraces::for_tests(
            &[1.0, 3.0, f32::NAN, 3.0],
            &lazyscore,
        ));
        assert_eq!(
            hit.unwrap(),
            FinderHit {
                cycle: 1,
                value: 3.0
            }
        );

        // Through a real fill: no fragment signal gives an all-zero profile.
        let silent = extraction(&[0.0; 8], &[0.0; 8]);
        let mut raw = buffers(Smoothing::Off, 8);
        assert!(Located::new(raw.fill(&silent), profile_argmax, &rt_ms).is_err());
    }
}
