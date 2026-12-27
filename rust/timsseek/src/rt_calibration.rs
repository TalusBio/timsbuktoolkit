use crate::scoring::query_bounds::{
    QueryBounds,
    RtCurve,
};
pub use calibrt::{
    CALIBRANT_WEIGHT,
    CalibRtError,
    CalibrationCurve as RTCalibration,
    CalibrationSnapshot,
    CalibrationState as CalibratedGrid,
    LibraryRT,
    ObservedRTSeconds,
    Point,
    RidgeMeasurement,
    RidgePlacement,
    RidgeSummary,
    ridge_half_width_interp,
    ridge_placement,
};
use rand::rngs::StdRng;
use rand::{
    Rng,
    SeedableRng,
};
use serde::{
    Deserialize,
    Serialize,
};
use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
};
use timsquery::models::aggregators::spectrum_agg::MsLevel;
use timsquery::models::tolerance::{
    MobilityTolerance,
    MzTolerance,
    QuadTolerance,
    RtTolerance,
};
use timsquery::{
    PeakTolerance,
    Tolerance,
};

mod calibration_file;
mod mz_fit;
pub use crate::mobility_fit::{
    Fit as MobilityFit,
    Sample as MobilitySample,
};
pub use calibration_file::{
    CALIBRATION_FORMAT_VERSION,
    CalibrationFileError,
    CalibrationRecord,
    SavedCalibration,
};
use mz_fit::{
    MZ_SIGMA_MULTIPLIER,
    fit_mixture,
};
pub use mz_fit::{
    MzFit,
    MzFitFailure,
    MzFitOutcome,
};

/// RT tolerance floor used when nothing configured one. Keeps a window from
/// closing to nothing where the ridge is narrow.
const DEFAULT_RT_FLOOR_MINUTES: f32 = 0.5;
const MZ_SAMPLES_PER_CALIBRANT: usize = 128;
const MZ_SAMPLES_PER_RUN: usize = 100_000;

struct MzReservoir {
    values: Vec<f32>,
    seen: usize,
    limit: usize,
}

impl MzReservoir {
    fn new(limit: usize) -> Self {
        Self {
            values: Vec::with_capacity(limit),
            seen: 0,
            limit,
        }
    }

    fn add(&mut self, value: f32, rng: &mut StdRng) {
        self.seen += 1;
        if self.values.len() < self.limit {
            self.values.push(value);
        } else {
            let index = rng.random_range(0..self.seen);
            if let Some(slot) = self.values.get_mut(index) {
                *slot = value;
            }
        }
    }
}

/// Bounded, reproducible sampling at two scales. The first reservoir keeps
/// dense calibrants from dominating and the second covers the whole run even
/// when candidates arrive in score or RT order.
pub(crate) struct MzErrorSamples {
    calibrant: [MzReservoir; 2],
    run: [MzReservoir; 2],
    rng: StdRng,
}

impl Default for MzErrorSamples {
    fn default() -> Self {
        Self {
            calibrant: std::array::from_fn(|_| MzReservoir::new(MZ_SAMPLES_PER_CALIBRANT)),
            run: std::array::from_fn(|_| MzReservoir::new(MZ_SAMPLES_PER_RUN)),
            rng: StdRng::seed_from_u64(0),
        }
    }
}

impl MzErrorSamples {
    pub(crate) fn observe_peak(&mut self, level: MsLevel, reference_mz: f64, observed_mz: f32) {
        let ppm = ((f64::from(observed_mz) - reference_mz) / reference_mz * 1e6) as f32;
        if ppm.is_finite() {
            let index = match level {
                MsLevel::Ms1 => 0,
                MsLevel::Ms2 => 1,
            };
            self.calibrant[index].add(ppm, &mut self.rng);
        }
    }

    pub(crate) fn finish_calibrant(&mut self) {
        for (calibrant, run) in self.calibrant.iter_mut().zip(&mut self.run) {
            for ppm in calibrant.values.drain(..) {
                run.add(ppm, &mut self.rng);
            }
            calibrant.seen = 0;
        }
    }

    pub(crate) fn samples(&self) -> [&[f32]; 2] {
        [&self.run[0].values, &self.run[1].values]
    }
}

/// Per-dimension residual statistics. `1.4826 * mad` is a robust stdev
/// estimator (equals stdev for Gaussian data, resists outliers otherwise).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ErrorStats {
    pub mean: f32,
    pub stdev: f32,
    pub median: f32,
    pub mad: f32,
    pub n: usize,
}

impl ErrorStats {
    pub fn from_slice(xs: &[f32]) -> Self {
        if xs.is_empty() {
            return Self::default();
        }
        let n = xs.len();
        let mean = xs.iter().sum::<f32>() / n as f32;
        let var = xs.iter().map(|x| (x - mean).powi(2)).sum::<f32>() / n as f32;
        let stdev = var.sqrt();

        // Reuse the sorted buffer for the median, then the MAD computation.
        let mut buf: Vec<f32> = xs.to_vec();
        buf.sort_by(f32::total_cmp);
        let median = buf[n / 2];

        for v in buf.iter_mut() {
            *v = (*v - median).abs();
        }
        buf.sort_by(f32::total_cmp);
        let mad = buf[n / 2];

        Self {
            mean,
            stdev,
            median,
            mad,
            n,
        }
    }
}

/// Residual statistics per measurement dimension.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DimensionErrors {
    pub ms1_mz_ppm: ErrorStats,
    pub ms2_mz_ppm: ErrorStats,
    pub mobility_pct: ErrorStats,
    pub rt_seconds: ErrorStats,
}

impl DimensionErrors {
    /// The tolerance windows these residuals imply under `params`.
    fn derive_windows(&self, params: &DerivationParams) -> DerivedWindows {
        DerivedWindows {
            // RT takes the half-width alone: these residuals are what is left
            // after the curve, so they carry no offset for the median to preserve.
            rt_minutes: (params.sigma.rt * 1.4826 * self.rt_seconds.mad / 60.0)
                .max(params.floors.rt_minutes),
            mobility_pct: mad_symmetric_bounds(
                &self.mobility_pct,
                params.sigma.mobility,
                params.floors.mobility_pct,
            ),
        }
    }
}

/// The tolerance windows [`DimensionErrors::derive_windows`] produces.
#[derive(Debug, Clone, Copy, PartialEq)]
struct DerivedWindows {
    rt_minutes: f32,
    mobility_pct: (f32, f32),
}

/// `median ± n_sigma * 1.4826 * MAD`, floored. Robust to tails:
/// equal to `mean ± n_sigma * stdev`
/// for a Gaussian population, and it resists the outlier inflation that would
/// widen a window around a handful of bad matches.
fn mad_symmetric_bounds(stats: &ErrorStats, n_sigma: f32, min_val: f32) -> (f32, f32) {
    if stats.n == 0 {
        return (min_val, min_val);
    }
    let sigma = 1.4826 * stats.mad;
    let left = (-(stats.median - n_sigma * sigma)).max(min_val);
    let right = (stats.median + n_sigma * sigma).max(min_val);
    (left, right)
}

/// The m/z errors measured at each MS level and the extraction windows set
/// from them.
#[derive(Debug, Clone)]
pub struct ObservedMz {
    ms1: MzTolerance,
    ms2: MzTolerance,
    errors: [ErrorStats; 2],
    histograms: MzErrorHistograms,
    fits: MzFits,
}

impl ObservedMz {
    /// Sets each level's window from errors measured within `searched`. A level
    /// whose errors show no clear peak gets ± `fallback_ppm`, or `searched` if
    /// that is narrower.
    pub(crate) fn from_samples(
        [ms1_samples, ms2_samples]: [&[f32]; 2],
        searched: &Tolerance,
        fallback_ppm: f64,
    ) -> Self {
        let errors = [ms1_samples, ms2_samples].map(ErrorStats::from_slice);
        let (ms1, ms1_fit) = mz_window(ms1_samples, &errors[0], searched.ms1, fallback_ppm);
        let (ms2, ms2_fit) = mz_window(ms2_samples, &errors[1], searched.ms2, fallback_ppm);
        let histograms = MzErrorHistograms {
            ms1: MzErrorHistogram::from_samples(ms1_samples, searched.ms1),
            ms2: MzErrorHistogram::from_samples(ms2_samples, searched.ms2),
        };
        warn_mz_fallback("MS1", ms1_fit, ms1, &histograms.ms1);
        warn_mz_fallback("MS2", ms2_fit, ms2, &histograms.ms2);
        Self {
            ms1,
            ms2,
            errors,
            histograms,
            fits: MzFits {
                ms1: ms1_fit,
                ms2: ms2_fit,
            },
        }
    }

    /// Replaces the m/z windows of `searched` with the ones set here.
    #[must_use]
    pub fn narrow(&self, searched: &Tolerance) -> Tolerance {
        Tolerance {
            ms1: self.ms1,
            ms2: self.ms2,
            ..searched.clone()
        }
    }
}

/// Limits the ppm windows of `searched` to ± `fallback_ppm`, for runs whose m/z
/// errors were not measured.
#[must_use]
pub fn unobserved_mz(searched: &Tolerance, fallback_ppm: f64) -> Tolerance {
    Tolerance {
        ms1: unobserved_level(searched.ms1, fallback_ppm),
        ms2: unobserved_level(searched.ms2, fallback_ppm),
        ..searched.clone()
    }
}

fn unobserved_level(searched: MzTolerance, fallback_ppm: f64) -> MzTolerance {
    let MzTolerance::Ppm((left, right)) = searched else {
        return searched;
    };
    let (narrow_left, narrow_right) = (left.min(fallback_ppm), right.min(fallback_ppm));
    // A window entirely on one side of zero may not overlap the fallback.
    if narrow_left + narrow_right <= 0.0 {
        return searched;
    }
    MzTolerance::Ppm((narrow_left, narrow_right))
}

fn mz_window(
    samples: &[f32],
    stats: &ErrorStats,
    searched: MzTolerance,
    fallback_ppm: f64,
) -> (MzTolerance, MzFitOutcome) {
    let MzTolerance::Ppm((left, right)) = searched else {
        return (
            searched,
            MzFitOutcome::fallback(MzFitFailure::NoSharedPpmWindow, 0, None),
        );
    };
    let unobserved = unobserved_level(searched, fallback_ppm);
    let (lo, hi) = (-left, right);
    let width = hi - lo;
    if !width.is_finite() || width <= 0.0 {
        return (
            unobserved,
            MzFitOutcome::fallback(MzFitFailure::InvalidWindow, 0, None),
        );
    }
    // Index windows use f32 m/z endpoints, which can admit peaks just outside
    // the searched ppm bounds. Keep those in the stats and histogram only.
    let in_window = |x: &f32| (lo..=hi).contains(&f64::from(*x));
    let inside: Vec<f32> = samples.iter().copied().filter(in_window).collect();
    let outcome = if inside.len() == samples.len() {
        fit_mixture(samples, stats, (lo, hi))
    } else {
        fit_mixture(&inside, &ErrorStats::from_slice(&inside), (lo, hi))
    };
    let MzFitOutcome::Fitted(fit) = outcome else {
        return (unobserved, outcome);
    };
    if !(lo..=hi).contains(&fit.mu) {
        return (
            unobserved,
            MzFitOutcome::fallback(MzFitFailure::WindowDoesNotOverlap, fit.n, Some(fit)),
        );
    }
    let Some(bounds) = signal_window(&inside, (lo, hi), fit.mu) else {
        return (
            unobserved,
            MzFitOutcome::fallback(MzFitFailure::BackgroundDominated, fit.n, Some(fit)),
        );
    };
    (MzTolerance::Ppm(bounds), outcome)
}

/// Finds the window around `center` where an error more likely comes from a
/// real match than from a chance one. Returns it as `(-lower, upper)`, the form
/// [`MzTolerance::Ppm`] takes; one of them is negative if zero is outside.
///
/// The errors in `(lo, hi)` are binned, and the mean of the bins furthest from
/// `center` is the chance level. The window extends from `center` while the
/// smoothed count stays at or above twice that level, where real and chance
/// matches are equally common. Returns `None` if `center` is already below it.
fn signal_window(errors: &[f32], (lo, hi): (f64, f64), center: f64) -> Option<(f64, f64)> {
    const MIN_BINS: usize = 20;
    /// Bins further from `center` than this fraction of the half-width set the
    /// chance level.
    const BACKGROUND_FROM: f64 = 0.7;
    assert!(lo < hi && (lo..=hi).contains(&center));
    let n_bins = ((hi - lo).round() as usize).max(MIN_BINS);
    let bin_width = (hi - lo) / n_bins as f64;
    let bin_of = |ppm: f64| (((ppm - lo) / bin_width) as usize).min(n_bins - 1);
    let mut counts = vec![0_u32; n_bins];
    for &ppm in errors {
        counts[bin_of(f64::from(ppm))] += 1;
    }

    let background_from = BACKGROUND_FROM * 0.5 * (hi - lo);
    let outer: Vec<u32> = (0..n_bins)
        .filter(|&bin| (lo + (bin as f64 + 0.5) * bin_width - center).abs() > background_from)
        .map(|bin| counts[bin])
        .collect();
    // `center` is inside the window, so one side always extends this far.
    assert!(!outer.is_empty());
    let background = f64::from(outer.iter().sum::<u32>()) / outer.len() as f64;

    let stands_out = |bin: usize| {
        let around = &counts[bin.saturating_sub(1)..(bin + 2).min(n_bins)];
        let mean = f64::from(around.iter().sum::<u32>()) / around.len() as f64;
        mean > 0.0 && mean >= 2.0 * background
    };
    let peak = bin_of(center);
    let first = (0..=peak).rev().take_while(|&bin| stands_out(bin)).last()?;
    let last = (peak..n_bins).take_while(|&bin| stands_out(bin)).last()?;
    let lower = lo + first as f64 * bin_width;
    let upper = lo + (last + 1) as f64 * bin_width;
    Some((-lower, upper))
}

fn warn_mz_fallback(
    level: &str,
    outcome: MzFitOutcome,
    tolerance: MzTolerance,
    histogram: &MzErrorHistogram,
) {
    let MzFitOutcome::Fallback { reason, n, .. } = outcome else {
        return;
    };
    let cause = mz_fallback_cause(reason);
    tracing::warn!(
        level,
        ?reason,
        n,
        ?tolerance,
        "no m/z window could be set from the errors, using a fixed one: {cause}\n{}",
        histogram.sketch()
    );
}

fn mz_fallback_cause(reason: MzFitFailure) -> &'static str {
    match reason {
        MzFitFailure::NoSharedPpmWindow => "an absolute tolerance has no single ppm window to fit",
        MzFitFailure::InvalidWindow => "the searched window is empty or not finite",
        MzFitFailure::TooFewSamples => "too few calibrant peaks to fit",
        MzFitFailure::CollapsedSigma => "the calibrant errors have no spread",
        MzFitFailure::BackgroundDominated | MzFitFailure::NoEvidenceAgainstUniform => {
            "no peak stands out from the background; the errors may lie outside the window"
        }
        MzFitFailure::GaussianSpansWindow => {
            "the error distribution is wider than the window, which cuts its tails"
        }
        MzFitFailure::NotConverged => {
            "the fit did not settle: the window cuts the distribution or its peak is too faint"
        }
        MzFitFailure::WindowDoesNotOverlap => {
            "the fitted center lies outside the window; the instrument may be off by more than it"
        }
    }
}

/// Uniform signed ppm bins. The final bin includes its upper edge.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MzErrorHistogram {
    pub start_ppm: f64,
    pub bin_width_ppm: f64,
    pub counts: Vec<u32>,
    pub underflow: u32,
    pub overflow: u32,
}

impl MzErrorHistogram {
    fn from_samples(samples: &[f32], tolerance: MzTolerance) -> Self {
        const MAX_BINS: usize = 200;
        let (lower, upper) = match tolerance {
            MzTolerance::Ppm((left, right)) => (-left, right),
            // An absolute window's ppm extent varies by reference m/z.
            MzTolerance::Absolute(_) => samples.iter().fold((-1.0f64, 1.0f64), |(lo, hi), &ppm| {
                (lo.min(f64::from(ppm)), hi.max(f64::from(ppm)))
            }),
        };
        let start_ppm = lower.floor();
        let span = (upper.ceil() - start_ppm).max(1.0);
        let bin_width_ppm = (span / MAX_BINS as f64).ceil().max(1.0);
        let n_bins = ((span / bin_width_ppm).ceil() as usize).clamp(1, MAX_BINS);
        let mut hist = Self {
            start_ppm,
            bin_width_ppm,
            counts: vec![0; n_bins],
            underflow: 0,
            overflow: 0,
        };
        let end_ppm = start_ppm + n_bins as f64 * bin_width_ppm;
        for &ppm in samples {
            let ppm = f64::from(ppm);
            if ppm < start_ppm {
                hist.underflow += 1;
            } else if ppm > end_ppm {
                hist.overflow += 1;
            } else {
                let bin = ((ppm - start_ppm) / bin_width_ppm) as usize;
                hist.counts[bin.min(n_bins - 1)] += 1;
            }
        }
        hist
    }

    /// Text plot of the counts for the log: one column per bin (or per few
    /// bins, at most 60 columns), scaled to the tallest.
    fn sketch(&self) -> String {
        const ROWS: u32 = 6;
        const MAX_COLUMNS: usize = 60;
        assert!(!self.counts.is_empty());
        let per_column = self.counts.len().div_ceil(MAX_COLUMNS);
        let columns: Vec<f64> = self
            .counts
            .chunks(per_column)
            .map(|bins| bins.iter().map(|&c| f64::from(c)).sum::<f64>() / bins.len() as f64)
            .collect();
        let peak = columns.iter().copied().fold(1.0, f64::max);
        let mut out = String::with_capacity((ROWS as usize + 1) * (columns.len() * 3 + 4));
        for row in (0..ROWS).rev() {
            let level = (f64::from(row) + 0.5) / f64::from(ROWS);
            out.push_str("  |");
            out.extend(
                columns
                    .iter()
                    .map(|c| if c / peak >= level { '█' } else { ' ' }),
            );
            out.push_str("|\n");
        }
        let end_ppm = self.start_ppm + self.counts.len() as f64 * self.bin_width_ppm;
        out.push_str(&format!("   {:+.0} to {end_ppm:+.0} ppm", self.start_ppm));
        out
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MzErrorHistograms {
    pub ms1: MzErrorHistogram,
    pub ms2: MzErrorHistogram,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MzFits {
    pub ms1: MzFitOutcome,
    pub ms2: MzFitOutcome,
}

/// How tolerances are derived from `DimensionErrors`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DerivationParams {
    /// Model used for m/z. Mobility and RT use MAD.
    pub method: String,
    pub sigma: SigmaTriplet,
    pub floors: FloorsTriplet,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SigmaTriplet {
    pub mz: f32,
    pub mobility: f32,
    pub rt: f32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FloorsTriplet {
    pub mobility_pct: f32,
    pub rt_minutes: f32,
}

impl Default for DerivationParams {
    fn default() -> Self {
        Self {
            method: "gaussian_uniform".to_string(),
            sigma: SigmaTriplet {
                mz: MZ_SIGMA_MULTIPLIER as f32,
                mobility: 3.0,
                rt: 3.0,
            },
            floors: FloorsTriplet {
                mobility_pct: 0.1,
                rt_minutes: DEFAULT_RT_FLOOR_MINUTES,
            },
        }
    }
}

/// Effective extraction bounds and the intensity scale for those bounds.
pub struct ScoringCalibration {
    bounds: QueryBounds,
    ms2_intensity_per_count: Option<f64>,
}

impl ScoringCalibration {
    pub fn broad(tolerance: &Tolerance, cycles: &CycleToRTMapping<MS1CycleIndex>) -> Self {
        Self {
            bounds: QueryBounds::broad(tolerance, cycles),
            ms2_intensity_per_count: None,
        }
    }

    pub fn bounds(&self) -> &QueryBounds {
        &self.bounds
    }

    pub(crate) fn ms2_intensity_per_count(&self) -> Option<f64> {
        self.ms2_intensity_per_count
    }
}

/// Fragment mobility diagnostics, including observations when fitting failed.
#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MobilityRecord {
    #[serde(deserialize_with = "Option::deserialize")]
    pub fit: Option<MobilityFit>,
    pub samples: Vec<MobilitySample>,
}

/// Scoring calibration and the diagnostics recorded in `calibration.json`.
pub struct CalibrationResult {
    mobility: Option<MobilityRecord>,
    scoring: ScoringCalibration,
    /// `Some` exactly when the bounds hold no curve.
    unfit: Option<UnfitRt>,
    errors: DimensionErrors,
    mz_error_histograms: Option<MzErrorHistograms>,
    mz_fits: Option<MzFits>,
    derivation: Option<DerivationParams>,
    library_rt_axis: timsquery::RtAxis,
}

/// The RT record of a calibration whose grid holds no curve, kept only to be
/// written: the reset grid and the uniform RT width the residuals gave.
struct UnfitRt {
    grid: CalibratedGrid,
    uniform_minutes: f32,
}

/// Build scoring inputs and keep an unfitted grid only for diagnostics.
fn scoring_over(
    mut grid: CalibratedGrid,
    rt_tolerance_minutes: f32,
    rt_floor_minutes: f32,
    peak: PeakTolerance,
    mobility_measured: bool,
    cycles: &CycleToRTMapping<MS1CycleIndex>,
    ms2_intensity_per_count: Option<f64>,
) -> (ScoringCalibration, Option<UnfitRt>) {
    let (curve, unfit) = if grid.curve().is_some() {
        let curve = RtCurve {
            grid,
            uniform_minutes: rt_tolerance_minutes,
            floor_minutes: rt_floor_minutes,
        };
        (Some(curve), None)
    } else {
        grid.reset();
        let unfit = UnfitRt {
            grid,
            uniform_minutes: rt_tolerance_minutes,
        };
        (None, Some(unfit))
    };
    let scoring = ScoringCalibration {
        bounds: QueryBounds::measured(curve, peak, mobility_measured, cycles),
        ms2_intensity_per_count: ms2_intensity_per_count
            .filter(|&scale| scale.is_finite() && scale > 0.0),
    };
    (scoring, unfit)
}

impl CalibrationResult {
    /// Wrap a fitted grid. `Err` when the grid has no curve.
    pub fn new(
        state: CalibratedGrid,
        rt_tolerance_minutes: f32,
        mz_tolerance_ppm: (f64, f64),
        mobility_tolerance_pct: (f32, f32),
        errors: DimensionErrors,
        cycles: &CycleToRTMapping<MS1CycleIndex>,
    ) -> Result<Self, CalibRtError> {
        if state.curve().is_none() {
            return Err(CalibRtError::NoPoints);
        }
        let peak = PeakTolerance {
            ms1: MzTolerance::Ppm(mz_tolerance_ppm),
            ms2: MzTolerance::Ppm(mz_tolerance_ppm),
            mobility: MobilityTolerance::Pct(mobility_tolerance_pct),
            quad: QuadTolerance::Absolute((0.1, 0.1)),
        };
        let mobility_measured = errors.mobility_pct.n > 0;
        let (scoring, unfit) = scoring_over(
            state,
            rt_tolerance_minutes,
            DEFAULT_RT_FLOOR_MINUTES,
            peak,
            mobility_measured,
            cycles,
            None,
        );
        assert!(unfit.is_none());
        Ok(Self {
            mobility: None,
            scoring,
            unfit,
            errors,
            mz_error_histograms: None,
            mz_fits: None,
            derivation: None,
            library_rt_axis: timsquery::RtAxis::Unspecified,
        })
    }

    /// Record the coordinate domain used when fitting this calibration.
    pub fn with_rt_axis(mut self, axis: &timsquery::RtAxis) -> Self {
        self.library_rt_axis = axis.clone();
        self
    }

    pub fn has_rt_calibration(&self) -> bool {
        self.scoring.bounds.rt_curve().is_some()
    }

    /// Mobility keeps its configured window when not measured.
    #[expect(clippy::too_many_arguments)]
    pub(crate) fn from_measurements(
        state: CalibratedGrid,
        configured: &Tolerance,
        cycles: &CycleToRTMapping<MS1CycleIndex>,
        mz: ObservedMz,
        mobility_pct: ErrorStats,
        rt_seconds: ErrorStats,
        derivation: DerivationParams,
        ms2_intensity_per_count: Option<f64>,
    ) -> Self {
        let mut peak = mz.narrow(configured).peak_tolerance();
        let ObservedMz {
            ms1: _,
            ms2: _,
            errors: [ms1_mz_ppm, ms2_mz_ppm],
            histograms,
            fits,
        } = mz;
        let errors = DimensionErrors {
            ms1_mz_ppm,
            ms2_mz_ppm,
            mobility_pct,
            rt_seconds,
        };
        let windows = errors.derive_windows(&derivation);
        let mobility_measured = errors.mobility_pct.n > 0;
        if mobility_measured {
            peak.mobility = MobilityTolerance::Pct(windows.mobility_pct);
        }
        let (scoring, unfit) = scoring_over(
            state,
            windows.rt_minutes,
            derivation.floors.rt_minutes,
            peak,
            mobility_measured,
            cycles,
            ms2_intensity_per_count,
        );
        Self {
            mobility: None,
            scoring,
            unfit,
            errors,
            mz_error_histograms: Some(histograms),
            mz_fits: Some(fits),
            derivation: Some(derivation),
            library_rt_axis: timsquery::RtAxis::Unspecified,
        }
    }

    pub(crate) fn with_ms2_mobility(
        mut self,
        samples: Vec<crate::mobility_fit::Sample>,
        sigma: f32,
    ) -> Self {
        if let Some(model) = crate::mobility_fit::Fit::learn(&samples, sigma) {
            tracing::info!(
                ?model,
                "Applying MS2 mobility model to primary extraction, spectra and the scan fit"
            );
            self.scoring.bounds.install_mobility(model);
        } else if !samples.is_empty() {
            tracing::warn!("Unable to fit MS2 mobility, keeping run-wide bounds");
        }
        if !samples.is_empty() {
            self.mobility = Some(MobilityRecord {
                fit: self.scoring.bounds.mobility_fit().cloned(),
                samples,
            });
        }
        self
    }

    pub fn into_scoring(self) -> ScoringCalibration {
        self.scoring
    }

    /// The grid this was fit on -- the source for the curve, the ridge widths and
    /// the calibrant points.
    pub fn state(&self) -> &CalibratedGrid {
        self.rt_record().0
    }

    /// The grid and the uniform RT width, from whichever of the bounds and
    /// the result holds them.
    fn rt_record(&self) -> (&CalibratedGrid, f32) {
        match (self.scoring.bounds.rt_curve(), &self.unfit) {
            (Some(curve), None) => (&curve.grid, curve.uniform_minutes),
            (None, Some(unfit)) => (&unfit.grid, unfit.uniform_minutes),
            _ => unreachable!("exactly one of the bounds and the result holds the RT record"),
        }
    }

    pub fn errors(&self) -> &DimensionErrors {
        &self.errors
    }

    pub fn mz_fits(&self) -> Option<MzFits> {
        self.mz_fits
    }

    /// Derived uniform RT tolerance in minutes: the window half-width where
    /// the grid measured no ridge.
    pub fn rt_tolerance_minutes(&self) -> f32 {
        self.rt_record().1
    }

    /// Run-wide tolerance including the fallback for unfitted mobility rows.
    pub fn peak_tolerance(&self) -> &PeakTolerance {
        self.scoring.bounds.peak()
    }

    /// Charge, predicted absolute 1/K0 half-width and observation count
    /// for each charge seen during successful MS2 calibration.
    pub fn mobility_summary(&self) -> Option<Vec<(u8, f32, usize)>> {
        self.scoring
            .bounds
            .mobility_fit()
            .map(crate::mobility_fit::Fit::summary)
    }

    /// Summary of ridge width measurements for reporting.
    pub fn ridge_width_summary(&self) -> Option<RidgeSummary> {
        RidgeSummary::of(self.state().ridge_widths())
    }

    /// Write the calibration where a viewer can read it.
    ///
    /// The grid is the record of the fit: the file holds its snapshot, which a
    /// reader rebuilds into the same grid, and the fit it holds. The
    /// [`ResidualBlock`] retains the run-wide mobility fallback. The top-level
    /// mobility record holds the MS2 fit and apex measurements.
    pub fn save_json(
        &self,
        rt_range_seconds: [f64; 2],
        n_scored: usize,
        path: &std::path::Path,
    ) -> Result<(), String> {
        let peak = self.peak_tolerance().clone();
        let residuals = ResidualBlock {
            errors: self.errors.clone(),
            mz_error_histograms: self.mz_error_histograms.clone(),
            mz_fits: self.mz_fits,
            poisson_gain: self.scoring.ms2_intensity_per_count(),
            derivation: self.derivation.clone().unwrap_or_default(),
            tolerance: Tolerance {
                ms1: peak.ms1,
                ms2: peak.ms2,
                rt: RtTolerance::Unrestricted,
                mobility: peak.mobility,
                quad: peak.quad,
            },
        };
        CalibrationRecord {
            state: self.state(),
            rt_range_seconds,
            library_rt_axis: &self.library_rt_axis,
            rt_tolerance_minutes: self.rt_tolerance_minutes(),
            windows: self.scoring.bounds.rt_curve().map(RtCurve::windows),
            residuals: Some(&residuals),
            mobility: self.mobility.as_ref(),
            n_scored,
        }
        .write(path)
        .map_err(|error| error.to_string())
    }

    /// No measured dimensions: preserve configured windows and search all RT.
    pub fn fallback(configured: &Tolerance, cycles: &CycleToRTMapping<MS1CycleIndex>) -> Self {
        Self::from_measurements(
            CalibratedGrid::deferred(10, 10).expect("valid default grid geometry"),
            configured,
            cycles,
            ObservedMz::from_samples([&[], &[]], configured, f64::INFINITY),
            ErrorStats::default(),
            ErrorStats::default(),
            DerivationParams::default(),
            None,
        )
    }
}

/// The residual statistics a search measures at its calibrant apexes, and the
/// m/z and mobility windows derived from them.
///
/// Serializes as the `residuals` block of `calibration.json`, so a change here
/// changes the file; the golden test in `calibration_file` pins its layout.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResidualBlock {
    pub errors: DimensionErrors,
    // `Option::deserialize` makes each nullable key required, even for `null`.
    #[serde(deserialize_with = "Option::deserialize")]
    pub mz_error_histograms: Option<MzErrorHistograms>,
    #[serde(deserialize_with = "Option::deserialize")]
    pub mz_fits: Option<MzFits>,
    #[serde(deserialize_with = "Option::deserialize")]
    pub poisson_gain: Option<f64>,
    pub derivation: DerivationParams,
    pub tolerance: Tolerance,
}

#[cfg(test)]
mod tests {
    use super::*;
    use mz_fit::synthetic_samples;
    use tempfile::TempDir;

    #[test]
    fn dimensions_calibrate_independently_and_unobserved_mz_uses_the_fallback() {
        let configured = Tolerance {
            ms1: MzTolerance::Ppm((15.0, 15.0)),
            ms2: MzTolerance::Ppm((20.0, 25.0)),
            mobility: MobilityTolerance::Unrestricted,
            rt: RtTolerance::Minutes((1.0, 2.0)),
            quad: QuadTolerance::Absolute((0.3, 0.4)),
        };
        let ms1_samples = synthetic_samples(1024, 1.0, 0.6, 0.15, (-15.0, 15.0), 5);
        let ms2_samples = synthetic_samples(1024, -1.0, 1.5, 0.35, (-20.0, 25.0), 6);
        for (ms1, ms2, mob) in [
            (false, false, false),
            (true, false, false),
            (false, true, true),
            (true, true, true),
        ] {
            let result = CalibrationResult::from_measurements(
                CalibratedGrid::deferred(10, 3).unwrap(),
                &configured,
                &test_cycles(),
                ObservedMz::from_samples(
                    [
                        if ms1 { &ms1_samples } else { &[] },
                        if ms2 { &ms2_samples } else { &[] },
                    ],
                    &configured,
                    18.0,
                ),
                ErrorStats::from_slice(if mob { &[0.2, 0.3, 0.4] } else { &[] }),
                ErrorStats::default(),
                DerivationParams::default(),
                Some(2.5),
            );
            assert!(!result.has_rt_calibration());
            let scoring = &result.scoring;
            assert_eq!(scoring.ms2_intensity_per_count(), Some(2.5));
            let bounds = scoring.bounds();
            assert!(
                bounds
                    .primary(Some(LibraryRT(20.0)))
                    .unwrap()
                    .center()
                    .is_none()
            );
            let primary = bounds.peak();
            assert_eq!(primary.quad, configured.quad);
            // The fallback is 18 ppm, so it only narrows MS2.
            assert_eq!(primary.ms1 != MzTolerance::Ppm((15.0, 15.0)), ms1);
            assert_eq!(primary.ms2 != MzTolerance::Ppm((18.0, 18.0)), ms2);
            if mob {
                assert!(matches!(primary.mobility, MobilityTolerance::Pct(_)));
                assert_eq!(
                    bounds.refined().mobility,
                    MobilityTolerance::Pct((3.0, 3.0))
                );
            } else {
                assert_eq!(primary.mobility, configured.mobility);
                assert_eq!(bounds.refined(), primary);
            }
            let dir = TempDir::new().unwrap();
            let path = dir.path().join("calibration.json");
            result.save_json([0.0, 600.0], 10, &path).unwrap();
            let (saved, _) = SavedCalibration::read(&path, None).unwrap();
            assert!(saved.calibration().points.is_empty());
            let residuals = saved.residuals.unwrap();
            assert_eq!(residuals.poisson_gain, Some(2.5));
            assert_eq!(residuals.tolerance.ms1, primary.ms1);
            assert_eq!(residuals.tolerance.ms2, primary.ms2);
            assert_eq!(residuals.tolerance.mobility, primary.mobility);
            let ms1_stats = residuals.errors.ms1_mz_ppm;
            let ms2_stats = residuals.errors.ms2_mz_ppm;
            assert_eq!(ms1_stats.n, ms1_samples.len() * usize::from(ms1));
            assert_eq!(ms2_stats.n, ms2_samples.len() * usize::from(ms2));
            assert_eq!(ms1_stats.median, result.errors().ms1_mz_ppm.median);
            assert_eq!(ms2_stats.mad, result.errors().ms2_mz_ppm.mad);
            let hist = residuals.mz_error_histograms.unwrap();
            assert_eq!(hist.ms1.counts.iter().sum::<u32>(), ms1_stats.n as u32);
            assert_eq!(hist.ms2.counts.iter().sum::<u32>(), ms2_stats.n as u32);
            assert_eq!(hist.ms2.start_ppm, -20.0);
            assert_eq!(hist.ms2.bin_width_ppm, 1.0);
            let fits = residuals.mz_fits.unwrap();
            let original_fits = result.mz_fits().unwrap();
            for (expected, saved, fitted) in [
                (original_fits.ms1, fits.ms1, ms1),
                (original_fits.ms2, fits.ms2, ms2),
            ] {
                match (expected, saved) {
                    (MzFitOutcome::Fitted(a), MzFitOutcome::Fitted(b)) => {
                        assert!(fitted);
                        assert!((a.mu - b.mu).abs() < 1e-12);
                        assert!((a.sigma - b.sigma).abs() < 1e-12);
                        assert!((a.background_fraction - b.background_fraction).abs() < 1e-12);
                        assert_eq!(a.iterations, b.iterations);
                        assert_eq!(a.converged, b.converged);
                        assert_eq!(a.n, b.n);
                    }
                    (_, other) => {
                        assert!(!fitted);
                        assert_eq!(
                            other,
                            MzFitOutcome::fallback(MzFitFailure::TooFewSamples, 0, None)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn histogram_sketch_scales_to_its_tallest_column() {
        let histogram = MzErrorHistogram {
            start_ppm: -2.0,
            bin_width_ppm: 1.0,
            counts: vec![0, 6, 12, 3],
            underflow: 0,
            overflow: 0,
        };
        let sketch = histogram.sketch();
        let rows: Vec<&str> = sketch.lines().collect();
        assert_eq!(rows.len(), 7);
        assert_eq!(rows[0], "  |  █ |");
        assert_eq!(rows[5], "  | ███|");
        assert_eq!(rows[6], "   -2 to +2 ppm");
    }

    /// `background` errors in every 1 ppm bin of `[lo, hi)`, plus `peak` more in
    /// each bin of `[from, to)`.
    fn stepped_errors(
        (lo, hi): (i32, i32),
        background: usize,
        peak: usize,
        (from, to): (i32, i32),
    ) -> Vec<f32> {
        (lo..hi)
            .flat_map(|ppm| {
                let n = background + if (from..to).contains(&ppm) { peak } else { 0 };
                std::iter::repeat_n(ppm as f32 + 0.5, n)
            })
            .collect()
    }

    #[test]
    fn the_signal_window_ends_where_the_background_begins() {
        let errors = stepped_errors((-50, 50), 10, 200, (-8, 20));
        let (left, right) = signal_window(&errors, (-50.0, 50.0), 4.0).unwrap();
        // Smoothing over three bins can move each edge out by one bin.
        assert!((8.0..=9.0).contains(&left), "left={left}");
        assert!((20.0..=21.0).contains(&right), "right={right}");
    }

    #[test]
    fn a_signal_window_off_zero_keeps_its_signed_left_bound() {
        let errors = stepped_errors((-50, 50), 10, 200, (5, 12));
        let (left, right) = signal_window(&errors, (-50.0, 50.0), 8.0).unwrap();
        assert!((-5.0..=-4.0).contains(&left), "left={left}");
        assert!((12.0..=13.0).contains(&right), "right={right}");
    }

    #[test]
    fn no_signal_window_without_a_peak_or_errors() {
        let flat = stepped_errors((-50, 50), 10, 0, (0, 0));
        assert_eq!(signal_window(&flat, (-50.0, 50.0), 0.0), None);
        assert_eq!(signal_window(&[], (-50.0, 50.0), 0.0), None);
        // This peak is below twice the background.
        let faint = stepped_errors((-50, 50), 10, 8, (-5, 5));
        assert_eq!(signal_window(&faint, (-50.0, 50.0), 0.0), None);
    }

    #[test]
    fn unobserved_windows_stay_inside_the_search_and_never_invert() {
        let ppm = |left, right| MzTolerance::Ppm((left, right));
        assert_eq!(unobserved_level(ppm(50.0, 50.0), 15.0), ppm(15.0, 15.0));
        assert_eq!(unobserved_level(ppm(10.0, 50.0), 15.0), ppm(10.0, 15.0));
        assert_eq!(unobserved_level(ppm(-5.0, 50.0), 15.0), ppm(-5.0, 15.0));
        assert_eq!(unobserved_level(ppm(-20.0, 50.0), 15.0), ppm(-20.0, 50.0));
        let absolute = MzTolerance::Absolute((0.4, 0.4));
        assert_eq!(unobserved_level(absolute, 15.0), absolute);
    }

    #[test]
    fn a_narrow_search_still_yields_a_window_inside_it() {
        let errors = synthetic_samples(4000, 0.5, 0.8, 0.2, (-5.0, 5.0), 8);
        let (left, right) = signal_window(&errors, (-5.0, 5.0), 0.5).unwrap();
        assert!(left > 0.0 && left < 5.0 && right > 0.5 && right < 5.0);
    }

    #[test]
    fn absolute_window_keeps_configured_tolerance_and_ppm_edges_filter_fit_samples() {
        let samples = synthetic_samples(1000, 1.0, 1.0, 0.25, (-10.0, 15.0), 7);
        let absolute = MzTolerance::Absolute((0.01, 0.02));
        assert_eq!(
            mz_window(&samples, &ErrorStats::from_slice(&samples), absolute, 15.0),
            (
                absolute,
                MzFitOutcome::fallback(MzFitFailure::NoSharedPpmWindow, 0, None)
            )
        );

        let broad = MzTolerance::Ppm((10.0, 15.0));
        let mut with_rounded_edges = samples.clone();
        with_rounded_edges.extend([-10.001, 15.001]);
        let result = mz_window(
            &with_rounded_edges,
            &ErrorStats::from_slice(&with_rounded_edges),
            broad,
            15.0,
        );
        let MzFitOutcome::Fitted(fit) = result.1 else {
            panic!("{result:?}");
        };
        assert_eq!(fit.n, samples.len());
        assert_eq!(
            result,
            mz_window(&samples, &ErrorStats::from_slice(&samples), broad, 15.0)
        );
    }

    /// A curve with enough spread that the grid fit is non-degenerate, plus ridge
    /// widths and tolerances distinct from every default, so a field silently
    /// dropped by the round-trip shows up as a mismatch.
    fn sample_calibration() -> CalibrationResult {
        let (grid_size, lookback) = (16, 4);
        let points: Vec<Point> = (0..40)
            .map(|i| {
                let library = i as f64 * 10.0;
                Point {
                    library,
                    observed: 30.0 + library * 1.7,
                    weight: CALIBRANT_WEIGHT,
                }
            })
            .collect();
        let mut state = CalibratedGrid::deferred(grid_size, lookback).unwrap();
        state
            .refit(grid_size, points.iter().map(|p| (p.library, p.observed)))
            .unwrap();
        assert!(
            !state.ridge_widths().is_empty(),
            "test fixture must produce ridge widths for the round-trip to be meaningful"
        );

        let errors = DimensionErrors {
            ms1_mz_ppm: ErrorStats::from_slice(&[1.0, 2.0, 3.0]),
            ms2_mz_ppm: ErrorStats::from_slice(&[-4.0, -2.0, 0.0]),
            mobility_pct: ErrorStats::from_slice(&[0.5, 1.5]),
            rt_seconds: ErrorStats::from_slice(&[4.0, 6.0, 8.0]),
        };
        CalibrationResult::new(state, 1.25, (7.5, 8.5), (2.5, 3.5), errors, &test_cycles()).unwrap()
    }

    fn test_cycles() -> CycleToRTMapping<MS1CycleIndex> {
        CycleToRTMapping::new(vec![0, 600_000, 1_200_000])
    }

    fn no_curve_calibration(ms2_intensity_per_count: Option<f64>) -> CalibrationResult {
        CalibrationResult::from_measurements(
            CalibratedGrid::deferred(10, 3).unwrap(),
            &Tolerance::default(),
            &test_cycles(),
            ObservedMz::from_samples([&[], &[]], &Tolerance::default(), 15.0),
            ErrorStats::default(),
            ErrorStats::default(),
            DerivationParams::default(),
            ms2_intensity_per_count,
        )
    }

    fn save_fixture(calibration: &CalibrationResult) -> TempDir {
        let dir = tempfile::tempdir().unwrap();
        calibration
            .save_json([0.0, 1200.0], 999, &dir.path().join("calibration.json"))
            .unwrap();
        dir
    }

    #[test]
    fn ms2_only_fit_preserves_the_fallback_record_and_reports_the_actual_widths() {
        let samples = [2, 3]
            .into_iter()
            .flat_map(|charge| {
                (0..64).map(move |i| crate::mobility_fit::Sample {
                    charge,
                    mz: 400. + 5. * f64::from(i),
                    ms1: None,
                    ms2: Some(0.85 + 0.002 * f64::from(i) + 0.01 * f64::from(i % 3)),
                })
            })
            .collect();
        let calibration = no_curve_calibration(None).with_ms2_mobility(samples, 3.);
        let summary = calibration.mobility_summary().unwrap();
        let fit = calibration.scoring.bounds.mobility_fit().unwrap();
        let half = |charge| fit.window(600., charge).unwrap().1;
        assert!(half(2) > 0.02);
        assert_eq!(summary, [(2, half(2), 64), (3, half(3), 64)]);
        let dir = save_fixture(&calibration);
        let path = dir.path().join("calibration.json");
        let (saved, _) = SavedCalibration::read(&path, None).unwrap();
        assert_eq!(
            saved.residuals.unwrap().tolerance.mobility,
            Tolerance::default().mobility
        );
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
        let json: serde_json::Value =
            serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
        assert_eq!(json["version"], "v8");
        let model = &json["mobility"];
        assert_eq!(model["fit"]["counts"], serde_json::json!({"2":64, "3":64}));
        assert_eq!(model["samples"].as_array().unwrap().len(), 128);
        let width = &model["fit"]["width"];
        let a = width["log_intercept"].as_f64().unwrap();
        let b = width["inverse_charge_slope"].as_f64().unwrap();
        assert_eq!((a + b / 5.).exp() as f32, half(5));
        let mobility = saved.mobility.unwrap();
        assert_eq!(mobility.samples.len(), 128);
        assert_eq!(mobility.fit.unwrap().window(600., 5).unwrap().1, half(5));
    }

    #[test]
    fn mobility_observations_survive_an_unsupported_fit() {
        let sample = MobilitySample {
            mz: 600.,
            charge: 2,
            ms1: None,
            ms2: Some(1.1),
        };
        let calibration = no_curve_calibration(None).with_ms2_mobility(vec![sample], 3.);
        let dir = save_fixture(&calibration);
        let (saved, _) =
            SavedCalibration::read(&dir.path().join("calibration.json"), None).unwrap();
        let mobility = saved.mobility.unwrap();
        assert!(mobility.fit.is_none());
        assert_eq!(mobility.samples.len(), 1);
        assert_eq!(mobility.samples[0].ms1, None);
        assert_eq!(mobility.samples[0].ms2, Some(1.1));
    }

    #[test]
    fn calibration_without_mobility_writes_only_the_main_record() {
        let calibration = no_curve_calibration(None);
        assert!(calibration.mobility_summary().is_none());
        let dir = save_fixture(&calibration);
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    /// The snapshot is the whole record of the fit, so refitting it must reproduce
    /// the curve and the ridge widths. Walks a reader's real path:
    /// `read` -> `from_snapshot` -> `new`.
    #[test]
    fn unavailable_calibration_never_reinterprets_the_input_as_seconds() {
        let calibration = no_curve_calibration(None).into_scoring();
        let bounds = calibration.bounds();
        for library_rt in [LibraryRT(-20.0), LibraryRT(0.0)] {
            let rt = bounds.primary(Some(library_rt)).unwrap();
            assert!(rt.center().is_none(), "{library_rt:?}");
        }
    }

    #[test]
    fn invalid_intensity_scales_are_unmeasured() {
        for scale in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let scoring = no_curve_calibration(Some(scale)).into_scoring();
            assert_eq!(scoring.ms2_intensity_per_count(), None, "{scale}");
        }
    }

    /// The engine writes the fit its own state holds: the file's record
    /// equals what the search fit, and flags the calibrants Phase 2 drops.
    /// Outliers far off the line make both flags occur.
    #[test]
    fn a_search_writes_the_fit_it_ran() {
        let (grid_size, lookback) = (16, 4);
        let line = (0..40).map(|i| (f64::from(i) * 10.0, 30.0 + f64::from(i) * 17.0));
        let outliers = [(50.0, 600.0), (300.0, 40.0)];
        let points: Vec<(f64, f64)> = line.chain(outliers).collect();
        let mut state = CalibratedGrid::deferred(grid_size, lookback).unwrap();
        state.refit(grid_size, points.iter().copied()).unwrap();
        let original = CalibrationResult::new(
            state,
            1.25,
            (7.5, 8.5),
            (2.5, 3.5),
            DimensionErrors::default(),
            &test_cycles(),
        )
        .unwrap();
        let dir = save_fixture(&original);

        let written: serde_json::Value =
            serde_json::from_slice(&std::fs::read(dir.path().join("calibration.json")).unwrap())
                .unwrap();
        let fit = original
            .state()
            .saved_fit()
            .expect("the fixture fits a curve");
        let mut recorded = serde_json::to_value(&fit).unwrap();
        recorded["status"] = serde_json::json!("fitted");
        let windows = original.scoring.bounds.rt_curve().map(RtCurve::windows);
        assert!(windows.is_some());
        recorded["windows"] = serde_json::to_value(windows).unwrap();
        assert_eq!(written["fit"], recorded);
        // Reports read these columns by name.
        for column in ["library_rt", "center_seconds", "half_width_seconds"] {
            let values = written["fit"]["windows"][column].as_array().unwrap();
            assert_eq!(values.len(), fit.path.len(), "{column}");
        }

        let curve = original.state().curve().unwrap();
        let widths = original.state().ridge_widths();
        for (point, &on_ridge) in points.iter().zip(&fit.on_ridge) {
            let placement = ridge_placement(curve, widths, point.0, point.1);
            let inside = match placement {
                RidgePlacement::Inside { .. } => true,
                RidgePlacement::Outside | RidgePlacement::Unpredictable => false,
            };
            assert_eq!(on_ridge, inside, "{point:?}");
        }
        assert_eq!(fit.on_ridge[points.len() - 2..], [false, false], "outliers");
        for column in &fit.ridge {
            assert!(
                column.library_rt_bounds[0] <= column.library_rt,
                "{column:?}"
            );
            assert!(
                column.library_rt < column.library_rt_bounds[1],
                "{column:?}"
            );
        }
    }

    #[test]
    fn a_calibration_without_a_curve_records_no_curve() {
        let dir = save_fixture(&no_curve_calibration(None));
        let written: serde_json::Value =
            serde_json::from_slice(&std::fs::read(dir.path().join("calibration.json")).unwrap())
                .unwrap();
        assert_eq!(written["fit"], serde_json::json!({"status": "no_curve"}));
    }

    /// A named edit of a written file.
    type Edit = (&'static str, fn(&mut serde_json::Value));

    /// Residuals require every key and refuse keys the format does not define,
    /// including v4's `errors.mz_ppm`. The tolerance block goes through
    /// `timsquery::Tolerance`'s own, more lenient, deserializer.
    #[test]
    fn v7_residuals_require_every_key_and_refuse_unknown_ones() {
        let dir = save_fixture(&sample_calibration());
        let path = dir.path().join("calibration.json");
        let written: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        assert!(SavedCalibration::from_json_str(&written.to_string()).is_ok());

        let edits: [Edit; 5] = [
            ("v4 mz_ppm errors", |json| {
                let errors = json["residuals"]["errors"].as_object_mut().unwrap();
                let stats = errors.remove("ms1_mz_ppm").unwrap();
                errors.insert("mz_ppm".to_string(), stats);
            }),
            ("missing ms2 errors", |json| {
                json["residuals"]["errors"]
                    .as_object_mut()
                    .unwrap()
                    .remove("ms2_mz_ppm");
            }),
            ("mz_ppm floor", |json| {
                json["residuals"]["derivation"]["floors"]["mz_ppm"] = serde_json::json!(5.0);
            }),
            ("missing nullable key", |json| {
                json["residuals"]
                    .as_object_mut()
                    .unwrap()
                    .remove("poisson_gain");
            }),
            ("unknown stats key", |json| {
                json["residuals"]["errors"]["rt_seconds"]["extra"] = serde_json::json!(1);
            }),
        ];
        for (what, edit) in edits {
            let mut json = written.clone();
            edit(&mut json);
            assert!(
                matches!(
                    SavedCalibration::from_json_str(&json.to_string()),
                    Err(CalibrationFileError::Shape { .. })
                ),
                "{what}"
            );
        }
    }

    #[test]
    fn a_saved_snapshot_refits_to_the_same_calibration() {
        let axis = timsquery::RtAxis::NormalizedIndex {
            scale: Some("test-reference".into()),
        };
        let original = sample_calibration().with_rt_axis(&axis);
        let dir = save_fixture(&original);
        let path = dir.path().join("calibration.json");

        let (saved, warning) = SavedCalibration::read(&path, Some([0.0, 1200.0])).unwrap();
        assert!(
            warning.is_none(),
            "the fixture's RT range is the one it claims: {warning:?}"
        );

        assert_eq!(saved.library_rt_axis, axis);

        let residuals = saved
            .residuals
            .as_ref()
            .expect("a search's calibration carries its residuals");
        assert_eq!(residuals.tolerance.ms1, MzTolerance::Ppm((7.5, 8.5)));
        assert_eq!(residuals.tolerance.ms2, residuals.tolerance.ms1);
        assert_eq!(
            residuals.tolerance.mobility,
            MobilityTolerance::Pct((2.5, 3.5))
        );
        assert_eq!(
            residuals.errors.rt_seconds.n,
            original.errors().rt_seconds.n
        );

        let refit = CalibratedGrid::from_snapshot(saved.calibration()).unwrap();
        assert_eq!(refit.fit_points(), original.state().fit_points());

        let reloaded = CalibrationResult::new(
            refit,
            saved.rt_tolerance_minutes,
            (7.5, 8.5),
            (2.5, 3.5),
            DimensionErrors::default(),
            &test_cycles(),
        )
        .unwrap();

        // The ridge was refit, not read back, so matching it is the claim that the
        // persisted points and geometry reproduce the grid they came from.
        let (new_ridge, orig_ridge) = (
            reloaded.state().ridge_widths(),
            original.state().ridge_widths(),
        );
        assert_eq!(new_ridge.len(), orig_ridge.len(), "ridge width count");
        for (a, b) in new_ridge.iter().zip(orig_ridge.iter()) {
            assert_eq!(a.library.0, b.library.0);
            assert_eq!(a.half_width, b.half_width);
            assert_eq!(a.ridge_weight, b.ridge_weight);
        }

        // The primary window folds the curve, the ridge widths and the floors
        // together, so matching it across the library RT range covers all three.
        let original = original.into_scoring();
        let reloaded = reloaded.into_scoring();
        let window = |calibration: &ScoringCalibration, rt| {
            let window = calibration.bounds().primary(Some(rt)).unwrap();
            let bounds = window.bounds();
            (
                window.center().map(|c| c.0),
                bounds.start().0,
                bounds.end().0,
            )
        };
        for i in 0..=40 {
            let rt = LibraryRT(i as f32 * 10.0);
            assert_eq!(
                window(&reloaded, rt),
                window(&original, rt),
                "window mismatch at library RT {}",
                rt.0
            );
        }
    }

    /// Pins the MAD-based mobility and RT rules.
    #[test]
    fn derive_windows_applies_each_dimensions_rule() {
        let params = DerivationParams {
            method: "gaussian_uniform".to_string(),
            sigma: SigmaTriplet {
                mz: 3.0,
                mobility: 2.0,
                rt: 3.0,
            },
            floors: FloorsTriplet {
                mobility_pct: 0.1,
                rt_minutes: 0.25,
            },
        };

        // Symmetric about zero: median 0, MAD 1.
        let symmetric = ErrorStats::from_slice(&[-2.0, -1.0, 0.0, 1.0, 2.0]);
        assert_eq!((symmetric.median, symmetric.mad), (0.0, 1.0));

        let rt_seconds = ErrorStats::from_slice(&[-60.0, 0.0, 60.0]);
        assert_eq!(rt_seconds.mad, 60.0);

        let w = DimensionErrors {
            mobility_pct: symmetric,
            rt_seconds,
            ..Default::default()
        }
        .derive_windows(&params);

        // Expectations are literals, not the implementation's own expression: at
        // MAD 1 and 2 sigma the half-spread is 2 * 1.4826 = 2.9652.
        //
        assert!(
            (w.mobility_pct.0 - 2.9652).abs() < 1e-4,
            "{:?}",
            w.mobility_pct
        );
        assert!(
            (w.mobility_pct.1 - 2.9652).abs() < 1e-4,
            "{:?}",
            w.mobility_pct
        );
        // RT ignores the median: 3 sigma over a 60s MAD, reported in minutes.
        assert!((w.rt_minutes - 4.4478).abs() < 1e-4, "{}", w.rt_minutes);

        // A dimension with nothing measured falls to its floor rather than zero,
        // which would be a window no query could match inside.
        let nothing = DimensionErrors::default().derive_windows(&params);
        assert_eq!(
            nothing.mobility_pct,
            (params.floors.mobility_pct, params.floors.mobility_pct)
        );
        assert_eq!(nothing.rt_minutes, params.floors.rt_minutes);
    }

    /// A file with `residuals: null`, as a tool that measures none writes it.
    /// Spelled out rather than round-tripped through our own writer, so the test
    /// pins the layout a reader must accept. Its `fit` record is skipped: readers
    /// refit the snapshot.
    fn foreign_file(version: &str) -> String {
        format!(
            r#"{{
              "version": "{version}",
              "rt_range_seconds": [0.0, 1200.0],
              "library_rt_axis": {{"kind": "seconds"}},
              "calibration": {{
                "points": [[0.0, 30.0, 1.0], [100.0, 200.0, 1.0],
                           [200.0, 370.0, 1.0], [300.0, 540.0, 1.0]],
                "grid_size": 16,
                "x_range": [0.0, 300.0],
                "y_range": [30.0, 540.0],
                "lookback": 4
              }},
              "rt_tolerance_minutes": 1.25,
              "residuals": null,
              "mobility": null,
              "n_scored": 999,
              "fit": {{"status": "no_curve"}}
            }}"#
        )
    }

    fn write_foreign(version: &str) -> TempDir {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("calibration.json"), foreign_file(version)).unwrap();
        dir
    }

    #[test]
    fn read_accepts_a_calibration_with_no_residuals() {
        let dir = write_foreign(CALIBRATION_FORMAT_VERSION);
        let (saved, _) =
            SavedCalibration::read(&dir.path().join("calibration.json"), Some([0.0, 1200.0]))
                .unwrap();

        assert!(saved.residuals.is_none());
        assert_eq!(saved.calibration().points.len(), 4);
        assert!(CalibratedGrid::from_snapshot(saved.calibration()).is_ok());
    }

    /// A foreign version must be refused rather than reinterpreted: the reader
    /// refits the snapshot, so a layout whose fields mean something else would be
    /// silently taken for this one.
    #[test]
    fn read_refuses_a_foreign_version() {
        let dir = write_foreign("v2");
        let err = SavedCalibration::read(&dir.path().join("calibration.json"), Some([0.0, 1200.0]))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("v2") && err.contains(CALIBRATION_FORMAT_VERSION),
            "{err}"
        );
    }

    #[test]
    fn mass_sampling_caps_each_calibrant_and_the_run() {
        let mut sampler = MzErrorSamples::default();
        for _ in 0..MZ_SAMPLES_PER_CALIBRANT * 2 {
            sampler.observe_peak(MsLevel::Ms1, 500.0, 500.0);
        }
        sampler.observe_peak(MsLevel::Ms2, 300.0, 301.0);
        sampler.observe_peak(MsLevel::Ms2, 300.0, f32::NAN);
        sampler.finish_calibrant();
        assert_eq!(sampler.samples()[0], &[0.0; MZ_SAMPLES_PER_CALIBRANT]);
        assert_eq!(sampler.samples()[1].len(), 1);

        for _ in 0..=MZ_SAMPLES_PER_RUN / MZ_SAMPLES_PER_CALIBRANT {
            for _ in 0..MZ_SAMPLES_PER_CALIBRANT {
                sampler.observe_peak(MsLevel::Ms1, 500.0, 501.0);
                sampler.observe_peak(MsLevel::Ms2, 300.0, 300.0);
            }
            sampler.finish_calibrant();
        }
        assert_eq!(sampler.samples()[0].len(), MZ_SAMPLES_PER_RUN);
        assert_eq!(sampler.samples()[1].len(), MZ_SAMPLES_PER_RUN);
        assert!(sampler.samples()[0].contains(&2000.0));
        assert!(sampler.samples()[1].contains(&0.0));
    }
}
