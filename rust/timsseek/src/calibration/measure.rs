//! Calibration from the selected calibrants: the RT fit, m/z and mobility
//! errors measured at each calibrant's apex, and the MS2 intensity per count.

use timsquery::models::FlatIdx;
use timsquery::models::aggregators::spectrum_agg::ObservedSpectrum;
use timsquery::models::tolerance::RtTolerance;
use timsquery::traits::Target;
use timsquery::{
    ExtractionQuery,
    MzMobilityStatsCollector,
    ResolvedRt,
    RtSelection,
    SpectralCollector,
    Tolerance,
};
use tracing::{
    info,
    warn,
};

use super::convergence::CalibrantFit;
use super::intensity_scale::measure_ms2_intensity_per_count;
use super::link::MIN_SHARED_FRAGMENTS;
use super::selection::CalibrantInputs;
use super::top_n::CalibrantPick;
use crate::data_sources::reference_library::ReferenceLibrary;
use crate::mobility_fit::FragmentConsensus;
use crate::rt_calibration::{
    CalibRtError,
    CalibratedGrid,
    CalibrationResult,
    DerivationParams,
    ErrorStats,
    MzErrorSamples,
    ObservedMz,
    RidgePlacement,
    RidgeSummary,
    ridge_placement,
    unobserved_mz,
};
use crate::scoring::offsets::MzMobilityOffsets;
use crate::scoring::pipeline::Scorer;
use crate::{
    IonAnnot,
    ScorerQueriable,
};

/// Calibrates from `picks`, calibrants of `inputs.library` with their linked
/// RTs. Takes `fit`'s curve, else fits a grid path on the linked RTs, then
/// measures twice at the apexes the ridge keeps (every apex without a fit):
/// first the m/z errors of all of them within `configured`, which set the m/z
/// windows, then mobility errors and MS2 intensity per count of the likely real
/// ones within those windows. A failed RT fit keeps the m/z and mobility
/// measurements. A grid that cannot be built (`grid_size = 0`) gives
/// [`CalibrationResult::fallback`] over `configured` with the fallback m/z
/// windows.
pub fn calibrate<I>(
    scorer: &Scorer<I>,
    inputs: &CalibrantInputs<'_>,
    picks: &[CalibrantPick],
    fit: Option<CalibrantFit>,
    configured: &Tolerance,
) -> CalibrationResult
where
    I: ScorerQueriable + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>,
{
    match try_calibrate(scorer, inputs, picks, fit, configured) {
        Ok(calibration) => {
            info!("Calibration succeeded");
            calibration
        }
        Err(error) => {
            tracing::error!("Calibration failed: {:?}. Using fallback.", error);
            CalibrationResult::fallback(
                &unobserved_mz(configured, inputs.config.fallback_mz_ppm),
                scorer.index.ms1_cycle_mapping(),
            )
        }
    }
}

fn try_calibrate<I>(
    scorer: &Scorer<I>,
    inputs: &CalibrantInputs<'_>,
    picks: &[CalibrantPick],
    fit: Option<CalibrantFit>,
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
    let likely_real = match fit {
        Some(CalibrantFit { curve, likely_real }) => {
            grid.adopt(curve)?;
            Some(likely_real)
        }
        None => None,
    };
    // Without the smooth fit nothing says which are real, and all are measured.
    let is_likely_real =
        |flat: FlatIdx| likely_real.as_ref().is_none_or(|real| real.contains(&flat));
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
    // Set the m/z windows from every pick on the ridge, searched at the wide
    // first-pass tolerance. Chance matches are needed here: they show where the
    // real ones stop.
    let searched = measure_at_apexes(
        scorer,
        inputs.library,
        &grid,
        picks,
        &|_| true,
        &query_tolerance,
    );
    let mz = ObservedMz::from_samples(
        searched.mz_samples.samples(),
        configured,
        config.fallback_mz_ppm,
    );
    // Measure mobility and intensity within those windows, on the likely real picks.
    let query_tolerance = mz.narrow(&query_tolerance);
    let measured = measure_at_apexes(
        scorer,
        inputs.library,
        &grid,
        picks,
        &is_likely_real,
        &query_tolerance,
    );

    let mut derivation = DerivationParams::default();
    derivation.sigma.mobility = config.mobility_sigma;
    derivation.sigma.rt = config.rt_sigma_factor;
    derivation.floors.rt_minutes = config.min_rt_tolerance_minutes;

    let peak_tolerance = query_tolerance.peak_tolerance();
    let [n_ms1_mz, n_ms2_mz] = searched.mz_samples.samples().map(<[f32]>::len);
    let ms2_intensity_per_count = measure_ms2_intensity_per_count(
        &scorer.index,
        inputs.library,
        &measured.accepted,
        &peak_tolerance,
    );
    info!(
        "Calibration measurements: MS1 m/z={}, MS2 m/z={}, MS2 mobility={}, MS1 mobility (fallback)={}, RT={}; off-ridge={}, likely noise={}",
        n_ms1_mz,
        n_ms2_mz,
        measured
            .mobility_samples
            .iter()
            .filter(|sample| sample.ms2.is_some())
            .count(),
        measured.mobility_errors_pct.len(),
        measured.rt_residuals_seconds.len(),
        measured.n_off_ridge,
        measured.n_likely_noise,
    );
    Ok(CalibrationResult::from_measurements(
        grid,
        configured,
        scorer.index.ms1_cycle_mapping(),
        mz,
        ErrorStats::from_slice(&measured.mobility_errors_pct),
        ErrorStats::from_slice(&measured.rt_residuals_seconds),
        derivation,
        ms2_intensity_per_count,
    )
    .with_ms2_mobility(measured.mobility_samples, config.mobility_sigma))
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
    mobility_samples: Vec<crate::mobility_fit::Sample>,
    rt_residuals_seconds: Vec<f32>,
    /// The calibrants measured, with their query windows.
    accepted: Vec<(FlatIdx, ResolvedRt)>,
    n_off_ridge: usize,
    /// On the ridge, but more likely noise than real.
    n_likely_noise: usize,
}

/// Queries each likely real calibrant the ridge keeps at its apex and records the
/// m/z and mobility errors there. RT residuals cover every calibrant the ridge
/// keeps. Without a fitted ridge it keeps all; with one, a calibrant without a
/// linked RT is not kept.
fn measure_at_apexes<I>(
    scorer: &Scorer<I>,
    library: &ReferenceLibrary,
    grid: &CalibratedGrid,
    picks: &[CalibrantPick],
    is_likely_real: &dyn Fn(FlatIdx) -> bool,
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
    let mut fragments = FragmentConsensus::new();
    let mut out = ApexMeasurements {
        mz_samples: MzErrorSamples::default(),
        mobility_errors_pct: Vec::with_capacity(picks.len()),
        mobility_samples: Vec::with_capacity(picks.len()),
        rt_residuals_seconds: Vec::with_capacity(picks.len()),
        accepted: Vec::with_capacity(picks.len()),
        n_off_ridge: 0,
        n_likely_noise: 0,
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
        if !is_likely_real(pick.flat) {
            out.n_likely_noise += 1;
            continue;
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

        if mobility_scoreable && item.mobility_ook0().is_finite() && item.mobility_ook0() > 0. {
            let offsets = MzMobilityOffsets::new(&spectrum, f64::from(item.mobility_ook0()));
            let ms1 = offsets
                .weighted_ms1()
                .map(|(_, pct)| pct)
                .filter(|pct| pct.is_finite());
            if let Some(pct) = ms1 {
                out.mobility_errors_pct.push(pct);
            }
            // MS2 is measured independently of precursor visibility.
            let ms2 = fragments.consensus(
                spectrum
                    .iter_fragments()
                    .filter_map(|(_, v)| Some((v.mean_mobility().ok()?, v.weight()))),
            );
            out.mobility_samples.push(crate::mobility_fit::Sample {
                mz: item.mono_precursor_mz(),
                charge: item.precursor_charge(),
                ms1: ms1.map(|pct| f64::from(item.mobility_ook0()) * (1. + f64::from(pct) / 100.)),
                ms2,
            });
        }
    }
    out
}

#[cfg(test)]
pub(super) mod tests;
