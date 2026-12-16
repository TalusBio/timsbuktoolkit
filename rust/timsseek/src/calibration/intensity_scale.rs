//! Estimate MS2 intensity per effective count from calibrant chromatograms.

use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex,
};
use timsquery::models::tolerance::RtTolerance;
use timsquery::models::{
    FlatIdx,
    MzMajorIntensityArray,
};
use timsquery::{
    ChromatogramCollector,
    ExtractionQuery,
    IonAnnot,
    PeakTolerance,
    ResolvedRt,
    RtSelection,
};
use tracing::{
    info,
    warn,
};

use crate::ScorerQueriable;
use crate::data_sources::reference_library::{
    MAX_FRAGMENTS,
    MAX_PRECURSORS,
    ReferenceLibrary,
};
use crate::scoring::timings::TimedStep;

pub(super) fn measure_ms2_intensity_per_count<I: ScorerQueriable>(
    index: &I,
    library: &ReferenceLibrary,
    accepted: &[(FlatIdx, ResolvedRt)],
    tolerance: &PeakTolerance,
) -> Option<f64> {
    let &(first_row, _) = accepted.first()?;
    let step = TimedStep::begin_deferred("  Poisson gain");
    let mapping = index.ms1_cycle_mapping();
    assert!(u32::try_from(mapping.len()).is_ok());
    let windows: Vec<_> = accepted
        .iter()
        .map(|&(_, rt)| intensity_scale_window(mapping, rt))
        .collect();
    let max_cycles = windows
        .iter()
        .map(|window| ChromatogramCollector::<IonAnnot, f32>::query_cycles(window.rt, mapping).1)
        .max()
        .expect("accepted calibrants are nonempty");
    assert!((1..=mapping.len()).contains(&max_cycles));

    let first_item = library.item_at(first_row);
    let mut chromatograms = ChromatogramCollector::<IonAnnot, f32>::new_with_capacity(
        &ExtractionQuery::new(&first_item, windows[0].rt),
        mapping,
        MAX_PRECURSORS,
        MAX_FRAGMENTS,
        max_cycles,
    )
    .expect("validated calibrant geometry");
    let mut samples = Vec::with_capacity(accepted.len());
    for (&(row, _), window) in accepted.iter().zip(&windows) {
        let item = library.item_at(row);
        let query = ExtractionQuery::new(&item, window.rt);
        chromatograms
            .try_reset_with(&query, mapping)
            .expect("validated calibrant geometry");
        assert!(chromatograms.num_cycles() <= max_cycles);
        index.add_query(&mut chromatograms, tolerance);
        let apex_local = window
            .apex_cycle
            .checked_sub(chromatograms.cycle_offset())
            .expect("extraction window starts at or before the apex");
        if let Some(sample) = intensity_scale_sample(&chromatograms.fragments, apex_local) {
            samples.push(sample);
        }
    }
    assert!(samples.len() <= accepted.len());
    let n_samples = samples.len();
    let ms2_intensity_per_count = median_ms2_intensity_per_count(&mut samples);
    step.finish_with(format_args!("{n_samples} gain samples"));
    match ms2_intensity_per_count {
        Some(scale) => info!(gain = scale, n = n_samples, "Poisson intensity gain"),
        None => warn!(
            n = n_samples,
            calibrants = accepted.len(),
            "Poisson intensity gain unmeasured; ms2_poisson_* features will be NaN"
        ),
    }
    ms2_intensity_per_count
}

struct IntensityScaleWindow {
    /// RT window to extract. Holds `apex_cycle +- STENCIL_HALF_CYCLES`
    /// unless the acquisition edge clips it.
    rt: ResolvedRt,
    /// Absolute MS1 cycle nearest the calibrant's observed apex. Subtract the
    /// extraction's `cycle_offset()` to index into the chromatogram.
    apex_cycle: usize,
}

/// The calibrant RT window for the intensity scale, and the apex cycle. A window in
/// seconds can hold fewer cycles than the stencil reads (+-5 s is three
/// 3.64 s cycles), which leaves every calibrant without a sample. Widen it to
/// `apex +- STENCIL_HALF_CYCLES` cycles, clipped to the acquisition, when
/// it falls short; a window that already holds the stencil is kept as is.
fn intensity_scale_window(
    mapping: &CycleToRTMapping<MS1CycleIndex>,
    rt: ResolvedRt,
) -> IntensityScaleWindow {
    assert!(mapping.len() > 0);
    let apex_rt = rt.center().expect("calibrant query has an observed center");
    let apex = mapping
        .ms_to_closest_index((apex_rt.0 * 1000.0).round() as u32)
        .index();
    let first = apex.saturating_sub(STENCIL_HALF_CYCLES);
    let last = (apex + STENCIL_HALF_CYCLES).min(mapping.len() - 1);
    let holds_stencil = |window: ResolvedRt| {
        let (start, cycles) = ChromatogramCollector::<IonAnnot, f32>::query_cycles(window, mapping);
        start <= first && last < start + cycles
    };
    if holds_stencil(rt) {
        return IntensityScaleWindow {
            rt,
            apex_cycle: apex,
        };
    }
    let seconds = |cycle: usize| {
        let cycle = u32::try_from(cycle).expect("cycle index fits u32");
        let millis = mapping
            .rt_milis_for_index(&MS1CycleIndex::new(cycle))
            .expect("cycle inside the mapping");
        millis as f32 / 1000.0
    };
    let bounds = rt.bounds();
    let left_seconds = (apex_rt.0 - bounds.start().0).max(apex_rt.0 - seconds(first));
    let right_seconds = (bounds.end().0 - apex_rt.0).max(seconds(last) - apex_rt.0);
    let widened = ResolvedRt::from_mapping(
        RtSelection::Centered(apex_rt),
        &RtTolerance::Minutes((left_seconds.max(0.0) / 60.0, right_seconds.max(0.0) / 60.0)),
        mapping,
    )
    .expect("calibrant apex inside acquisition");
    assert!(
        holds_stencil(widened),
        "apex={apex} first={first} last={last}"
    );
    IntensityScaleWindow {
        rt: widened,
        apex_cycle: apex,
    }
}

const STENCIL_HALF_CYCLES: usize = 2;
const STENCIL_CYCLES: usize = 2 * STENCIL_HALF_CYCLES + 1;
const _: () = assert!(STENCIL_CYCLES == 5);

/// Pool squared fourth differences and their mean-intensity weights across
/// fragments. The contrast removes locally cubic mean profiles.
fn intensity_scale_sample(
    fragments: &MzMajorIntensityArray<IonAnnot, f32>,
    apex: usize,
) -> Option<f64> {
    let start = apex.checked_sub(STENCIL_HALF_CYCLES)?;
    let end = start.checked_add(STENCIL_CYCLES)?;
    if end > fragments.num_cycles() {
        return None;
    }
    assert!(fragments.num_ions() <= MAX_FRAGMENTS);

    let mut squared_difference = 0.0;
    let mut weighted_intensity = 0.0;
    for (_, row) in fragments.iter_mzs() {
        let window: &[f32; STENCIL_CYCLES] =
            row[start..end].try_into().expect("five-cycle stencil");
        if !window
            .iter()
            .all(|&value| value.is_finite() && value >= 0.0)
        {
            return None;
        }
        let [first, second, center, fourth, fifth] = window.map(f64::from);
        let difference = (first + fifth) - 4.0 * (second + fourth) + 6.0 * center;
        squared_difference += difference * difference;
        weighted_intensity += (first + fifth) + 16.0 * (second + fourth) + 36.0 * center;
    }
    let sample = squared_difference / weighted_intensity;
    (sample.is_finite() && sample >= 0.0).then_some(sample)
}

fn median_ms2_intensity_per_count(samples: &mut [f64]) -> Option<f64> {
    const MIN_CALIBRANTS: usize = 16;
    if samples.len() < MIN_CALIBRANTS {
        return None;
    }
    debug_assert!(
        samples
            .iter()
            .all(|&sample| sample.is_finite() && sample >= 0.0)
    );
    let (_, &mut median, _) = samples.select_nth_unstable_by(samples.len() / 2, f64::total_cmp);
    (median > 0.0).then_some(median)
}

#[cfg(test)]
mod tests;
