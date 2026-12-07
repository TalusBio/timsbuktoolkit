//! Calibration from the selected calibrants: the RT fit, m/z and mobility
//! errors measured at each calibrant's apex, and the Poisson intensity gain.

use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex,
};
use timsquery::models::FlatIdx;
use timsquery::models::aggregators::spectrum_agg::ObservedSpectrum;
use timsquery::models::tolerance::RtTolerance;
use timsquery::traits::Target;
use timsquery::{
    ChromatogramCollector,
    ExtractionQuery,
    MzMobilityStatsCollector,
    PeakTolerance,
    ResolvedRt,
    RtSelection,
    SpectralCollector,
    Tolerance,
};
use tracing::{
    info,
    warn,
};

use super::link::MIN_SHARED_FRAGMENTS;
use super::selection::CalibrantInputs;
use super::top_n::CalibrantPick;
use crate::data_sources::reference_library::{
    MAX_FRAGMENTS,
    MAX_PRECURSORS,
    ReferenceLibrary,
};
use crate::rt_calibration::{
    CalibRtError,
    CalibratedGrid,
    CalibrationResult,
    DerivationParams,
    ErrorStats,
    MzErrorSamples,
    RidgePlacement,
    RidgeSummary,
    ridge_placement,
};
use crate::scoring::blocks::poisson::{
    CalibrantGainScratch,
    GAIN_STENCIL_HALF_CYCLES,
};
use crate::scoring::offsets::MzMobilityOffsets;
use crate::scoring::pipeline::Scorer;
use crate::scoring::timings::TimedStep;
use crate::{
    IonAnnot,
    ScorerQueriable,
};

/// Calibrates from `picks`, calibrants of `inputs.library` with their linked
/// RTs: fits the RT curve on the linked RTs, measures m/z and mobility errors
/// at each apex the ridge keeps (every apex without a fit), and the Poisson
/// gain. A failed RT fit keeps the m/z and mobility measurements; a grid that
/// cannot be built (`grid_size = 0`) gives [`CalibrationResult::fallback`]
/// over `configured`.
pub fn calibrate<I>(
    scorer: &Scorer<I>,
    inputs: &CalibrantInputs<'_>,
    picks: &[CalibrantPick],
    configured: &Tolerance,
) -> CalibrationResult
where
    I: ScorerQueriable + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>,
{
    match try_calibrate(scorer, inputs, picks, configured) {
        Ok(calibration) => {
            info!("Calibration succeeded");
            calibration
        }
        Err(error) => {
            tracing::error!("Calibration failed: {:?}. Using fallback.", error);
            CalibrationResult::fallback(configured, scorer.index.ms1_cycle_mapping())
        }
    }
}

fn try_calibrate<I>(
    scorer: &Scorer<I>,
    inputs: &CalibrantInputs<'_>,
    picks: &[CalibrantPick],
    configured: &Tolerance,
) -> Result<CalibrationResult, CalibRtError>
where
    I: ScorerQueriable + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>,
{
    let config = inputs.config;
    // The curve's x-axis is each calibrant's linked RT, the axis the ridge
    // filter and the residuals below read too.
    let points: Vec<(f64, f64)> = picks
        .iter()
        .filter_map(|pick| Some((pick.linked_rt?, f64::from(pick.apex_rt.0))))
        .collect();
    if inputs.link.matches_main() {
        report_match_rate(points.len(), picks.len());
    }

    let mut grid = CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?;
    if let Err(error) = grid.refit(config.grid_size, points.iter().copied()) {
        info!(
            ?error,
            "No RT fit; measuring m/z and mobility without a ridge filter"
        );
        grid = CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?;
    }
    if let Some(s) = RidgeSummary::of(grid.ridge_widths()) {
        info!(
            "Ridge width: weighted avg {:.1}s across {} columns (min {:.1}s, max {:.1}s)",
            s.weighted_half_width, s.n_columns, s.min_half_width, s.max_half_width,
        );
    }

    let query_tolerance = configured.clone().with_rt_tolerance(RtTolerance::Minutes((
        config.calibration_query_rt_window_minutes,
        config.calibration_query_rt_window_minutes,
    )));
    let measured = measure_at_apexes(scorer, inputs.library, &grid, picks, &query_tolerance);

    let mut derivation = DerivationParams::default();
    derivation.sigma.mobility = config.mobility_sigma;
    derivation.sigma.rt = config.rt_sigma_factor;
    derivation.floors.rt_minutes = config.min_rt_tolerance_minutes;

    let peak_tolerance = query_tolerance.peak_tolerance();
    let [ms1_samples, ms2_samples] = measured.mz_samples.samples();
    let poisson_gain = measure_poisson_gain(
        &scorer.index,
        inputs.library,
        &measured.accepted,
        &peak_tolerance,
    );
    info!(
        "Calibration measurements: MS1 m/z={}, MS2 m/z={}, mobility={}, RT={}; off-ridge={}",
        ms1_samples.len(),
        ms2_samples.len(),
        measured.mobility_errors_pct.len(),
        measured.rt_residuals_seconds.len(),
        measured.n_off_ridge,
    );
    Ok(CalibrationResult::from_measurements(
        grid,
        configured,
        scorer.index.ms1_cycle_mapping(),
        [ms1_samples, ms2_samples],
        ErrorStats::from_slice(&measured.mobility_errors_pct),
        ErrorStats::from_slice(&measured.rt_residuals_seconds),
        derivation,
    )
    .with_poisson_gain(poisson_gain))
}

fn report_match_rate(matched: usize, total: usize) {
    let rate = if total > 0 {
        matched as f64 / total as f64
    } else {
        0.0
    };
    // Cross-library matching determines whether an RT fit can be attempted.
    if matched < 2 || rate < 0.10 {
        warn!(
            "Calibration: only {}/{} calibrants ({:.1}%) matched the main speclib (>= {} shared fragments). \
             RT fitting may fail; m/z and mobility calibration still run. Common causes: main speclib \
             entries carry < {} usable fragments (e.g. over-aggressive fragment filtering on load), or the \
             calib lib and main speclib m/z scales don't align.",
            matched,
            total,
            rate * 100.0,
            MIN_SHARED_FRAGMENTS,
            MIN_SHARED_FRAGMENTS,
        );
    } else {
        info!(
            "Calibration: {} of {} calibrants matched in main speclib (>={} shared fragments)",
            matched, total, MIN_SHARED_FRAGMENTS,
        );
    }
}

/// What [`measure_at_apexes`] collects.
struct ApexMeasurements {
    mz_samples: MzErrorSamples,
    mobility_errors_pct: Vec<f32>,
    rt_residuals_seconds: Vec<f32>,
    /// The calibrants the ridge kept, with their query windows.
    accepted: Vec<(FlatIdx, ResolvedRt)>,
    n_off_ridge: usize,
}

/// Queries each calibrant the ridge keeps at its apex and records the m/z
/// and mobility errors there. Without a fitted ridge every calibrant is kept;
/// with one, a calibrant without a linked RT is not.
fn measure_at_apexes<I>(
    scorer: &Scorer<I>,
    library: &ReferenceLibrary,
    grid: &CalibratedGrid,
    picks: &[CalibrantPick],
    query_tolerance: &Tolerance,
) -> ApexMeasurements
where
    I: ScorerQueriable + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>,
{
    let curve = grid.curve();
    let ridge_widths = grid.ridge_widths();
    let cycle_mapping = scorer.index.ms1_cycle_mapping();
    let peak_tolerance = query_tolerance.peak_tolerance();
    let mobility_scoreable = scorer.index.mobility_kind().is_scoreable();
    let mut out = ApexMeasurements {
        mz_samples: MzErrorSamples::default(),
        mobility_errors_pct: Vec::with_capacity(picks.len()),
        rt_residuals_seconds: Vec::with_capacity(picks.len()),
        accepted: Vec::with_capacity(picks.len()),
        n_off_ridge: 0,
    };
    for pick in picks {
        let apex_rt = f64::from(pick.apex_rt.0);
        let rt_residual = match (curve, pick.linked_rt) {
            (Some(curve), Some(library_rt)) => {
                match ridge_placement(curve, ridge_widths, library_rt, apex_rt) {
                    RidgePlacement::Inside { residual_seconds } => Some(residual_seconds as f32),
                    RidgePlacement::Outside => {
                        out.n_off_ridge += 1;
                        continue;
                    }
                    RidgePlacement::Unpredictable => continue,
                }
            }
            // A fitted ridge is only applicable to matched RT coordinates.
            (Some(_), None) if !ridge_widths.is_empty() => continue,
            _ => None,
        };
        if let Some(residual) = rt_residual {
            out.rt_residuals_seconds.push(residual);
        }

        let item = library.item_at(pick.flat);
        let rt = ResolvedRt::from_mapping(
            RtSelection::Centered(pick.apex_rt),
            &query_tolerance.rt,
            cycle_mapping,
        )
        .expect("calibrant apex inside acquisition");
        out.accepted.push((pick.flat, rt));
        let mut spectrum: SpectralCollector<IonAnnot, MzMobilityStatsCollector> =
            SpectralCollector::new(&ExtractionQuery::new(&item, rt));
        let mz_samples = &mut out.mz_samples;
        scorer.index.add_query(
            &mut ObservedSpectrum {
                spectrum: &mut spectrum,
                observe_peak: &mut |level, reference, observed| {
                    mz_samples.observe_peak(level, reference, observed);
                },
            },
            &peak_tolerance,
        );
        mz_samples.finish_calibrant();

        let offsets = MzMobilityOffsets::new(&spectrum, f64::from(item.mobility_ook0()));
        let Some((_, mobility_error_pct)) = offsets.weighted_ms1() else {
            continue;
        };
        // Mobility is NaN for a non-searchable-axis run (mzML/no-IM lib); don't
        // let it poison the MAD-based mobility tolerance (unused there anyway).
        if mobility_scoreable && mobility_error_pct.is_finite() {
            out.mobility_errors_pct.push(mobility_error_pct);
        }
    }
    out
}

fn measure_poisson_gain<I: ScorerQueriable>(
    index: &I,
    library: &ReferenceLibrary,
    accepted: &[(FlatIdx, ResolvedRt)],
    tolerance: &PeakTolerance,
) -> Option<f64> {
    let &(first_row, _) = accepted.first()?;
    let step = TimedStep::begin_deferred("  Poisson gain");
    let mapping = index.ms1_cycle_mapping();
    assert!(u32::try_from(mapping.len()).is_ok());
    let mut windows: Vec<GainWindow> = Vec::with_capacity(accepted.len());
    windows.extend(accepted.iter().map(|&(_, rt)| gain_window(mapping, rt)));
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
    let mut scratch = CalibrantGainScratch::new();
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
            .expect("gain window starts at or before the apex");
        if let Some(gain) = scratch.measure(&chromatograms.fragments, apex_local) {
            samples.push(gain);
        }
    }
    assert!(samples.len() <= accepted.len());
    let n_samples = samples.len();
    let gain = median_poisson_gain(&mut samples);
    step.finish_with(format_args!("{n_samples} gain samples"));
    match gain {
        Some(gain) => info!(gain, n = n_samples, "Poisson intensity gain"),
        None => warn!(
            n = n_samples,
            calibrants = accepted.len(),
            "Poisson intensity gain unmeasured; ms2_poisson_* features will be NaN"
        ),
    }
    gain
}

/// A calibrant's extraction window for the gain measurement.
#[derive(Debug, Clone, Copy)]
struct GainWindow {
    /// RT window to extract. Holds `apex_cycle +- GAIN_STENCIL_HALF_CYCLES`
    /// unless the acquisition edge clips it.
    rt: ResolvedRt,
    /// Absolute MS1 cycle nearest the calibrant's observed apex. Subtract the
    /// extraction's `cycle_offset()` to index into the chromatogram.
    apex_cycle: usize,
}

/// The calibrant RT window for the gain, and the apex cycle. A window in
/// seconds can hold fewer cycles than the gain stencil reads (+-5 s is three
/// 3.64 s cycles), which leaves every calibrant without a sample. Widen it to
/// `apex +- GAIN_STENCIL_HALF_CYCLES` cycles, clipped to the acquisition, when
/// it falls short; a window that already holds the stencil is kept as is.
fn gain_window(mapping: &CycleToRTMapping<MS1CycleIndex>, rt: ResolvedRt) -> GainWindow {
    assert!(mapping.len() > 0);
    let apex_rt = rt.center().expect("calibrant query has an observed center");
    let apex = mapping
        .ms_to_closest_index((apex_rt.0 * 1000.0).round() as u32)
        .index();
    let first = apex.saturating_sub(GAIN_STENCIL_HALF_CYCLES);
    let last = (apex + GAIN_STENCIL_HALF_CYCLES).min(mapping.len() - 1);
    let holds_stencil = |window: ResolvedRt| {
        let (start, cycles) = ChromatogramCollector::<IonAnnot, f32>::query_cycles(window, mapping);
        start <= first && last < start + cycles
    };
    if holds_stencil(rt) {
        return GainWindow {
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
    GainWindow {
        rt: widened,
        apex_cycle: apex,
    }
}

fn median_poisson_gain(samples: &mut [f64]) -> Option<f64> {
    const MIN_GAIN_CALIBRANTS: usize = 16;
    if samples.len() < MIN_GAIN_CALIBRANTS {
        return None;
    }
    debug_assert!(samples.iter().all(|&gain| gain.is_finite() && gain >= 0.0));
    let (_, &mut median, _) = samples.select_nth_unstable_by(samples.len() / 2, f64::total_cmp);
    (median > 0.0).then_some(median)
}

#[cfg(test)]
mod tests;
