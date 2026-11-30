use crate::ScorerQueriable;
use crate::scoring::pipeline::Scorer;
pub use calibrt::{
    CALIBRANT_WEIGHT,
    CALIBRATION_FORMAT_VERSION,
    CalibRtError,
    CalibrationCurve as RTCalibration,
    CalibrationSnapshot,
    CalibrationState as CalibratedGrid,
    LibraryRT,
    ObservedRTSeconds,
    Point,
    RidgeMeasurement,
    RidgeSummary,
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
use timsquery::Tolerance;
use timsquery::models::aggregators::spectrum_agg::MsLevel;
use timsquery::models::tolerance::{
    MobilityTolerance,
    MzTolerance,
    QuadTolerance,
    RtTolerance,
};

mod mz_fit;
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
pub struct MzErrorSamples {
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
    pub fn observe_peak(&mut self, level: MsLevel, reference_mz: f64, observed_mz: f32) {
        let ppm = ((f64::from(observed_mz) - reference_mz) / reference_mz * 1e6) as f32;
        if ppm.is_finite() {
            let index = match level {
                MsLevel::Ms1 => 0,
                MsLevel::Ms2 => 1,
            };
            self.calibrant[index].add(ppm, &mut self.rng);
        }
    }

    pub fn finish_calibrant(&mut self) {
        for (calibrant, run) in self.calibrant.iter_mut().zip(&mut self.run) {
            for ppm in calibrant.values.drain(..) {
                run.add(ppm, &mut self.rng);
            }
            calibrant.seen = 0;
        }
    }

    pub fn samples(&self) -> [&[f32]; 2] {
        [&self.run[0].values, &self.run[1].values]
    }
}

/// The RT tolerance a ridge half-width implies, in minutes, floored at
/// `floor_minutes` -- the same [`FloorsTriplet::rt_minutes`] that
/// `DimensionErrors::derive_windows` applies to the uniform fallback. The
/// per-query search path and a single-number UI must both come through here, or
/// the window a user is shown is not the window the search would open.
pub fn rt_tolerance_from_ridge(half_width_seconds: f64, floor_minutes: f32) -> f32 {
    ((half_width_seconds / 60.0) as f32).max(floor_minutes)
}

/// Per-dimension residual statistics. `1.4826 * mad` is a robust stdev
/// estimator (equals stdev for Gaussian data, resists outliers otherwise).
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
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
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct DimensionErrors {
    #[serde(alias = "mz_ppm")]
    pub ms1_mz_ppm: ErrorStats,
    #[serde(default)]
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

fn mz_spread(
    samples: &[f32],
    stats: &ErrorStats,
    configured: MzTolerance,
) -> (MzTolerance, MzFitOutcome) {
    let MzTolerance::Ppm((left, right)) = configured else {
        return (
            configured,
            MzFitOutcome::fallback(MzFitFailure::NoSharedPpmWindow, 0, None),
        );
    };
    let (lo, hi) = (-left, right);
    let width = hi - lo;
    if !width.is_finite() || width <= 0.0 {
        return (
            configured,
            MzFitOutcome::fallback(MzFitFailure::InvalidWindow, 0, None),
        );
    }
    // Index windows use f32 m/z endpoints, which can admit peaks just outside
    // the configured ppm bounds. Keep those in the stats and histogram only.
    let in_window = |x: &f32| (lo..=hi).contains(&f64::from(*x));
    let outcome = if samples.iter().all(in_window) {
        fit_mixture(samples, stats, width)
    } else {
        let inside: Vec<_> = samples.iter().copied().filter(in_window).collect();
        fit_mixture(&inside, &ErrorStats::from_slice(&inside), width)
    };
    let MzFitOutcome::Fitted(fit) = outcome else {
        return (configured, outcome);
    };
    let Some(bounds) = calibrated_mz_window((left, right), &fit) else {
        return (
            configured,
            MzFitOutcome::fallback(MzFitFailure::WindowDoesNotOverlap, fit.n, Some(fit)),
        );
    };
    (MzTolerance::Ppm(bounds), outcome)
}

fn calibrated_mz_window(broad: (f64, f64), fit: &MzFit) -> Option<(f64, f64)> {
    let half_width = MZ_SIGMA_MULTIPLIER * fit.sigma;
    let left = (half_width - fit.mu).min(broad.0);
    let right = (half_width + fit.mu).min(broad.1);
    (left + right >= 0.0).then_some((left, right))
}

fn warn_mz_fallback(level: &str, outcome: MzFitOutcome, tolerance: MzTolerance) {
    if let MzFitOutcome::Fallback { reason, n, .. } = outcome {
        tracing::warn!(
            level,
            ?reason,
            n,
            ?tolerance,
            "m/z fit fell back to the broad tolerance"
        );
    }
}

/// Uniform signed ppm bins. The final bin includes its upper edge.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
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
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct MzErrorHistograms {
    pub ms1: MzErrorHistogram,
    pub ms2: MzErrorHistogram,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct MzFits {
    pub ms1: MzFitOutcome,
    pub ms2: MzFitOutcome,
}

/// How tolerances are derived from `DimensionErrors`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DerivationParams {
    /// Model used for m/z. Mobility and RT use MAD.
    pub method: String,
    pub sigma: SigmaTriplet,
    pub floors: FloorsTriplet,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SigmaTriplet {
    pub mz: f32,
    pub mobility: f32,
    pub rt: f32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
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

/// Independently calibrated dimensions, with an optional RT fit.
///
/// The grid is the source of truth for the curve, the ridge widths and the points
/// they came from. Taken by `&` on every scoring thread; nothing here refits.
pub struct CalibrationResult {
    state: CalibratedGrid,
    /// Fallback uniform RT tolerance, used where the grid measured no ridge.
    rt_tolerance_minutes: f32,
    tolerance: Tolerance,
    errors: DimensionErrors,
    mz_error_histograms: Option<MzErrorHistograms>,
    mz_fits: Option<MzFits>,
    derivation: Option<DerivationParams>,
    library_rt_axis: timsquery::RtAxis,
    poisson_gain: Option<f64>,
}

impl CalibrationResult {
    /// Wrap a fitted grid. `Err` when the grid has no curve.
    pub fn new(
        state: CalibratedGrid,
        rt_tolerance_minutes: f32,
        mz_tolerance_ppm: (f64, f64),
        mobility_tolerance_pct: (f32, f32),
    ) -> Result<Self, CalibRtError> {
        if state.curve().is_none() {
            return Err(CalibRtError::NoPoints);
        }
        Ok(Self {
            state,
            rt_tolerance_minutes,
            tolerance: Tolerance {
                ms1: MzTolerance::Ppm(mz_tolerance_ppm),
                ms2: MzTolerance::Ppm(mz_tolerance_ppm),
                rt: RtTolerance::Unrestricted,
                mobility: MobilityTolerance::Pct(mobility_tolerance_pct),
                quad: QuadTolerance::Absolute((0.1, 0.1)),
            },
            errors: DimensionErrors::default(),
            mz_error_histograms: None,
            mz_fits: None,
            derivation: None,
            library_rt_axis: timsquery::RtAxis::Unspecified,
            poisson_gain: None,
        })
    }

    /// Record the coordinate domain used when fitting this calibration.
    pub fn with_rt_axis(mut self, axis: &timsquery::RtAxis) -> Self {
        self.library_rt_axis = axis.clone();
        self
    }

    pub fn with_poisson_gain(mut self, gain: Option<f64>) -> Self {
        self.poisson_gain = gain.filter(|&g| g.is_finite() && g > 0.0);
        self
    }

    pub fn poisson_gain(&self) -> Option<f64> {
        self.poisson_gain
    }

    pub fn has_rt_calibration(&self) -> bool {
        self.state.curve().is_some()
    }

    /// Each axis with no measurements retains its configured extraction window.
    pub fn from_measurements(
        mut state: CalibratedGrid,
        configured: &Tolerance,
        mz_samples: [&[f32]; 2],
        mobility_pct: ErrorStats,
        rt_seconds: ErrorStats,
        derivation: DerivationParams,
    ) -> Self {
        if state.curve().is_none() {
            state.reset();
        }
        let [ms1_samples, ms2_samples] = mz_samples;
        let ms1_mz_ppm = ErrorStats::from_slice(ms1_samples);
        let ms2_mz_ppm = ErrorStats::from_slice(ms2_samples);
        let (ms1, ms1_fit) = mz_spread(ms1_samples, &ms1_mz_ppm, configured.ms1);
        let (ms2, ms2_fit) = mz_spread(ms2_samples, &ms2_mz_ppm, configured.ms2);
        warn_mz_fallback("MS1", ms1_fit, ms1);
        warn_mz_fallback("MS2", ms2_fit, ms2);
        let mut tolerance = configured
            .clone()
            .with_rt_tolerance(RtTolerance::Unrestricted);
        tolerance.ms1 = ms1;
        tolerance.ms2 = ms2;
        let errors = DimensionErrors {
            ms1_mz_ppm,
            ms2_mz_ppm,
            mobility_pct,
            rt_seconds,
        };
        let windows = errors.derive_windows(&derivation);
        if errors.mobility_pct.n > 0 {
            tolerance.mobility = MobilityTolerance::Pct(windows.mobility_pct);
        }
        Self {
            state,
            tolerance,
            rt_tolerance_minutes: windows.rt_minutes,
            errors,
            mz_error_histograms: Some(MzErrorHistograms {
                ms1: MzErrorHistogram::from_samples(ms1_samples, configured.ms1),
                ms2: MzErrorHistogram::from_samples(ms2_samples, configured.ms2),
            }),
            mz_fits: Some(MzFits {
                ms1: ms1_fit,
                ms2: ms2_fit,
            }),
            derivation: Some(derivation),
            library_rt_axis: timsquery::RtAxis::Unspecified,
            poisson_gain: None,
        }
    }

    /// The grid this was fit on -- the source for the curve, the ridge widths and
    /// the calibrant points.
    pub fn state(&self) -> &CalibratedGrid {
        &self.state
    }

    pub fn with_error_stats(mut self, errors: DimensionErrors) -> Self {
        self.errors = errors;
        self
    }

    pub fn with_derivation(mut self, derivation: DerivationParams) -> Self {
        self.derivation = Some(derivation);
        self
    }

    pub fn errors(&self) -> &DimensionErrors {
        &self.errors
    }

    pub fn mz_fits(&self) -> Option<MzFits> {
        self.mz_fits
    }

    /// Interpolate ridge half-width at a given library RT (seconds).
    /// Returns the half-width in seconds, or None if no ridge data.
    fn ridge_half_width_at(&self, library_rt: LibraryRT<f64>) -> Option<f64> {
        ridge_half_width_interp(self.state.ridge_widths(), library_rt.0)
    }

    /// Convert indexed RT to calibrated absolute RT (seconds).
    pub fn convert_irt(&self, irt: LibraryRT<f32>) -> Result<ObservedRTSeconds<f32>, CalibRtError> {
        match self
            .state
            .curve()
            .ok_or(CalibRtError::NoPoints)?
            .predict(LibraryRT(irt.0 as f64))
        {
            Ok(rt) => Ok(ObservedRTSeconds(rt.0 as f32)),
            // calibrt reports its extrapolated observed value in this variant.
            Err(CalibRtError::OutOfBounds(seconds)) => Ok(ObservedRTSeconds(seconds as f32)),
            Err(err) => Err(err),
        }
    }

    /// Keep calibrated m/z and mobility windows without imposing an RT constraint.
    pub fn unrestricted_rt_tolerance(&self) -> Tolerance {
        self.tolerance.clone()
    }

    /// Derived RT tolerance in minutes.
    pub fn rt_tolerance_minutes(&self) -> f32 {
        self.rt_tolerance_minutes
    }

    /// The configured RT floor. `rt_tolerance_minutes` was already floored at it
    /// by [`DimensionErrors::derive_windows`]; the ridge path has to apply it
    /// itself.
    fn rt_floor_minutes(&self) -> f32 {
        self.derivation
            .as_ref()
            .map_or(DEFAULT_RT_FLOOR_MINUTES, |d| d.floors.rt_minutes)
    }

    /// Get per-query tolerance. Uses position-dependent ridge width when available,
    /// falls back to uniform `rt_tolerance_minutes` otherwise.
    /// `rt` is a coordinate on the original library axis.
    pub fn get_tolerance(&self, _mz: f64, _mobility: f32, rt: LibraryRT<f32>) -> Tolerance {
        let rt_tol_minutes = match self.ridge_half_width_at(LibraryRT(rt.0 as f64)) {
            Some(half_width) => rt_tolerance_from_ridge(half_width, self.rt_floor_minutes()),
            None => self.rt_tolerance_minutes,
        };

        if !self.has_rt_calibration() {
            return self.unrestricted_rt_tolerance();
        }
        self.tolerance
            .clone()
            .with_rt_tolerance(RtTolerance::Minutes((rt_tol_minutes, rt_tol_minutes)))
    }

    pub fn ms1_mz_tolerance(&self) -> &MzTolerance {
        &self.tolerance.ms1
    }

    pub fn ms2_mz_tolerance(&self) -> &MzTolerance {
        &self.tolerance.ms2
    }

    pub fn mobility_tolerance(&self) -> &MobilityTolerance {
        &self.tolerance.mobility
    }

    /// Summary of ridge width measurements for reporting.
    pub fn ridge_width_summary(&self) -> Option<RidgeSummary> {
        RidgeSummary::of(self.state.ridge_widths())
    }

    /// Tolerance for the secondary spectral query at a detected apex.
    pub fn get_spectral_tolerance(&self) -> Tolerance {
        self.tolerance
            .clone()
            .with_rt_tolerance(RtTolerance::Minutes((0.5 / 60.0, 0.5 / 60.0)))
    }

    /// Tight mobility refinement only when mobility calibration succeeded.
    pub fn get_isotope_tolerance(&self) -> Tolerance {
        let tolerance = self.get_spectral_tolerance();
        if self.errors.mobility_pct.n > 0 {
            tolerance.with_mobility_tolerance(MobilityTolerance::Pct((3.0, 3.0)))
        } else {
            tolerance
        }
    }

    /// Write the calibration where a viewer or the dashboard can read it.
    ///
    /// The grid's snapshot is the record of the fit -- a reader refits it to get
    /// the curve and the ridge widths back. Everything a search measured that the
    /// grid does not know goes in [`ResidualBlock`].
    pub fn save_json(
        &self,
        rt_range_seconds: [f64; 2],
        n_scored: usize,
        path: &std::path::Path,
    ) -> Result<(), String> {
        SavedCalibration::new(
            rt_range_seconds,
            self.state.snapshot(),
            self.rt_tolerance_minutes,
            Some(ResidualBlock {
                errors: self.errors.clone(),
                mz_error_histograms: self.mz_error_histograms.clone(),
                mz_fits: self.mz_fits,
                poisson_gain: self.poisson_gain,
                derivation: self.derivation.clone().unwrap_or_default(),
                tolerance: self.unrestricted_rt_tolerance(),
            }),
            n_scored,
        )
        .with_library_rt_axis(self.library_rt_axis.clone())
        .with_fit(self.saved_fit())
        .write(path)
    }

    /// The fit in file form, with each fit point placed by [`ridge_placement`].
    fn saved_fit(&self) -> Option<calibrt::SavedFit> {
        let curve = self.state.curve()?;
        let widths = self.state.ridge_widths();
        let on_ridge = self
            .state
            .fit_points()
            .iter()
            .map(
                |point| match ridge_placement(curve, widths, point.library, point.observed) {
                    RidgePlacement::Inside { .. } => true,
                    RidgePlacement::Outside | RidgePlacement::Unpredictable => false,
                },
            )
            .collect();
        self.state.saved_fit(on_ridge)
    }

    /// No measured dimensions: preserve configured windows and search all RT.
    pub fn fallback<I: ScorerQueriable>(pipeline: &Scorer<I>) -> Self {
        Self::from_measurements(
            CalibratedGrid::deferred(10, 10).expect("valid default grid geometry"),
            &pipeline.broad_tolerance,
            [&[], &[]],
            ErrorStats::default(),
            ErrorStats::default(),
            DerivationParams::default(),
        )
    }
}

/// The calibration file format, carrying the residual block a search measures.
pub type SavedCalibration = calibrt::SavedCalibration<ResidualBlock>;

/// The residual statistics a search measures at its calibrant apexes, and the
/// m/z and mobility windows derived from them.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResidualBlock {
    pub errors: DimensionErrors,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mz_error_histograms: Option<MzErrorHistograms>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mz_fits: Option<MzFits>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub poisson_gain: Option<f64>,
    pub derivation: DerivationParams,
    pub tolerance: Tolerance,
}

/// Where a calibrant sits relative to a fitted RT ridge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RidgePlacement {
    /// Within the interpolated ridge half-width, or no ridge was measured.
    Inside { residual_seconds: f64 },
    /// Further from the curve than the interpolated ridge half-width.
    Outside,
    /// The curve cannot predict this library RT.
    Unpredictable,
}

/// The one off-ridge predicate: Phase 2 drops `Outside` calibrants before
/// measuring residuals, and the saved file marks the same ones. The curve
/// extrapolates past its ends.
pub fn ridge_placement(
    curve: &RTCalibration,
    widths: &[RidgeMeasurement],
    library_rt: f64,
    observed_seconds: f64,
) -> RidgePlacement {
    let predicted = match curve.predict(LibraryRT(library_rt)) {
        Ok(rt) => rt.0,
        Err(CalibRtError::OutOfBounds(seconds)) => seconds,
        Err(_) => return RidgePlacement::Unpredictable,
    };
    let residual_seconds = observed_seconds - predicted;
    match ridge_half_width_interp(widths, library_rt) {
        Some(half_width) if residual_seconds.abs() > half_width => RidgePlacement::Outside,
        Some(_) | None => RidgePlacement::Inside { residual_seconds },
    }
}

/// Linearly interpolate the ridge half-width at a given library RT (seconds).
/// Endpoints clamp; empty input returns None.
pub fn ridge_half_width_interp(widths: &[RidgeMeasurement], library_rt_s: f64) -> Option<f64> {
    if widths.is_empty() {
        return None;
    }
    if library_rt_s <= widths[0].library.0 {
        return Some(widths[0].half_width);
    }
    if library_rt_s >= widths[widths.len() - 1].library.0 {
        return Some(widths[widths.len() - 1].half_width);
    }
    let pos = widths.partition_point(|m| m.library.0 < library_rt_s);
    if pos == 0 {
        return Some(widths[0].half_width);
    }
    let left = &widths[pos - 1];
    let right = &widths[pos];
    let t = (library_rt_s - left.library.0) / (right.library.0 - left.library.0).max(1e-9);
    Some(left.half_width + t * (right.half_width - left.half_width))
}

#[cfg(test)]
mod tests {
    use super::*;
    use mz_fit::synthetic_samples;
    use tempfile::TempDir;

    #[test]
    fn dimensions_calibrate_independently_and_missing_axes_keep_configuration() {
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
                [
                    if ms1 { &ms1_samples } else { &[] },
                    if ms2 { &ms2_samples } else { &[] },
                ],
                ErrorStats::from_slice(if mob { &[0.2, 0.3, 0.4] } else { &[] }),
                ErrorStats::default(),
                DerivationParams::default(),
            );
            assert!(!result.has_rt_calibration());
            assert!(result.convert_irt(LibraryRT(20.0)).is_err());
            let primary = result.get_tolerance(500.0, 1.0, LibraryRT(20.0));
            assert_eq!(primary.rt, RtTolerance::Unrestricted);
            assert_eq!(primary.quad, configured.quad);
            assert_eq!(primary.ms1 != configured.ms1, ms1);
            assert_eq!(primary.ms2 != configured.ms2, ms2);
            if mob {
                assert!(matches!(primary.mobility, MobilityTolerance::Pct(_)));
            } else {
                assert_eq!(primary.mobility, configured.mobility);
            }
            let secondary = result.get_spectral_tolerance();
            assert_eq!(secondary.ms1, primary.ms1);
            assert_eq!(secondary.ms2, primary.ms2);
            assert_eq!(secondary.mobility, primary.mobility);
            assert_eq!(secondary.quad, primary.quad);
            if !mob {
                assert_eq!(result.get_isotope_tolerance().mobility, configured.mobility);
            }
            let dir = TempDir::new().unwrap();
            let path = dir.path().join("calibration.json");
            result.save_json([0.0, 600.0], 10, &path).unwrap();
            let (saved, _) = SavedCalibration::read(&path, None).unwrap();
            assert_eq!(saved.version, "v5");
            assert!(saved.calibration.points.is_empty());
            let residuals = saved.residuals.unwrap();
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
    fn measured_mz_window_clips_and_preserves_signed_left_bound() {
        let fit = MzFit {
            mu: 14.0,
            sigma: 2.0,
            background_fraction: 0.0,
            iterations: 1,
            converged: true,
            n: 64,
        };
        assert_eq!(calibrated_mz_window((8.0, 15.0), &fit), Some((-8.0, 15.0)));
        assert_eq!(calibrated_mz_window((-2.0, 3.0), &fit), None);
    }

    #[test]
    fn absolute_window_keeps_configured_tolerance_and_ppm_edges_filter_fit_samples() {
        let samples = synthetic_samples(1000, 1.0, 1.0, 0.25, (-10.0, 15.0), 7);
        let absolute = MzTolerance::Absolute((0.01, 0.02));
        assert_eq!(
            mz_spread(&samples, &ErrorStats::from_slice(&samples), absolute),
            (
                absolute,
                MzFitOutcome::fallback(MzFitFailure::NoSharedPpmWindow, 0, None)
            )
        );

        let broad = MzTolerance::Ppm((10.0, 15.0));
        let mut with_rounded_edges = samples.clone();
        with_rounded_edges.extend([-10.001, 15.001]);
        let result = mz_spread(
            &with_rounded_edges,
            &ErrorStats::from_slice(&with_rounded_edges),
            broad,
        );
        let MzFitOutcome::Fitted(fit) = result.1 else {
            panic!("{result:?}");
        };
        assert_eq!(fit.n, samples.len());
        assert_eq!(
            result,
            mz_spread(&samples, &ErrorStats::from_slice(&samples), broad)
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
        CalibrationResult::new(state, 1.25, (7.5, 8.5), (2.5, 3.5))
            .unwrap()
            .with_error_stats(errors)
            .with_derivation(DerivationParams::default())
    }

    fn save_fixture(calibration: &CalibrationResult) -> TempDir {
        let dir = tempfile::tempdir().unwrap();
        calibration
            .save_json([0.0, 1200.0], 999, &dir.path().join("calibration.json"))
            .unwrap();
        dir
    }

    /// The snapshot is the whole record of the fit, so refitting it must reproduce
    /// the curve and the ridge widths. Walks a reader's real path:
    /// `read` -> `from_snapshot` -> `new`.
    #[test]
    fn unavailable_calibration_never_reinterprets_the_input_as_seconds() {
        let mut calibration = sample_calibration();
        calibration.state = CalibratedGrid::deferred(10, 3).unwrap();
        assert!(matches!(
            calibration.convert_irt(LibraryRT(-20.0)),
            Err(CalibRtError::NoPoints)
        ));
        assert!(matches!(
            calibration.convert_irt(LibraryRT(0.0)),
            Err(CalibRtError::NoPoints)
        ));
    }

    /// `fit` is the path a reader takes without refitting, so it must survive the
    /// file, equal what a refit of the saved snapshot derives, and flag the same
    /// calibrants Phase 2 drops. Outliers far off the line make both flags occur.
    #[test]
    fn the_saved_fit_round_trips_and_matches_a_refit_of_the_snapshot() {
        let (grid_size, lookback) = (16, 4);
        let line = (0..40).map(|i| (f64::from(i) * 10.0, 30.0 + f64::from(i) * 17.0));
        let outliers = [(50.0, 600.0), (300.0, 40.0)];
        let points: Vec<(f64, f64)> = line.chain(outliers).collect();
        let mut state = CalibratedGrid::deferred(grid_size, lookback).unwrap();
        state.refit(grid_size, points.iter().copied()).unwrap();
        let original = CalibrationResult::new(state, 1.25, (7.5, 8.5), (2.5, 3.5)).unwrap();
        let dir = save_fixture(&original);

        let (saved, _) =
            SavedCalibration::read(&dir.path().join("calibration.json"), None).unwrap();
        let fit = saved
            .fit
            .as_ref()
            .expect("a fitted calibration records its path");
        assert_eq!(Some(fit), original.saved_fit().as_ref());

        let refit = CalibratedGrid::from_snapshot(&saved.calibration).unwrap();
        let refit = CalibrationResult::new(refit, 1.25, (7.5, 8.5), (2.5, 3.5)).unwrap();
        assert_eq!(Some(fit), refit.saved_fit().as_ref());

        let curve = original.state().curve().unwrap();
        assert_eq!(fit.path.len(), curve.points().len());
        assert_eq!(fit.ridge.len(), original.state().ridge_widths().len());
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
        assert_eq!(fit.on_ridge.len(), points.len());
        assert_eq!(fit.on_ridge[points.len() - 2..], [false, false], "outliers");
        assert!(fit.on_ridge[..40].iter().all(|&on| on), "the line itself");
    }

    #[test]
    fn a_calibration_without_a_curve_writes_no_fit() {
        let mut calibration = sample_calibration();
        calibration.state = CalibratedGrid::deferred(10, 3).unwrap();
        let dir = save_fixture(&calibration);
        let json = std::fs::read_to_string(dir.path().join("calibration.json")).unwrap();
        assert!(!json.contains("\"fit\""), "no curve, no fit block");
        let (saved, _) =
            SavedCalibration::read(&dir.path().join("calibration.json"), None).unwrap();
        assert!(saved.fit.is_none());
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

        let refit = CalibratedGrid::from_snapshot(&saved.calibration).unwrap();
        assert_eq!(refit.fit_points(), original.state().fit_points());

        let reloaded =
            CalibrationResult::new(refit, saved.rt_tolerance_minutes, (7.5, 8.5), (2.5, 3.5))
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

        // The tolerance getter folds the curve, the ridge widths and the floors
        // together, so matching it across the library RT range covers all three.
        for i in 0..=40 {
            let rt = LibraryRT(i as f32 * 10.0);
            assert_eq!(
                reloaded.get_tolerance(500.0, 1.0, rt),
                original.get_tolerance(500.0, 1.0, rt),
                "tolerance mismatch at library RT {}",
                rt.0
            );
            assert_eq!(
                reloaded
                    .convert_irt(rt)
                    .map(|v| v.0)
                    .map_err(|e| format!("{e:?}")),
                original
                    .convert_irt(rt)
                    .map(|v| v.0)
                    .map_err(|e| format!("{e:?}")),
                "RT conversion mismatch at library RT {}",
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

    /// A file with no `residuals` block, as a tool that measures none writes it.
    /// Spelled out rather than round-tripped through our own writer, so the test
    /// pins the layout a reader must accept.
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
                "lookback": 4
              }},
              "rt_tolerance_minutes": 1.25,
              "n_scored": 999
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
        assert_eq!(saved.n_calibrants(), 4);
        assert!(CalibratedGrid::from_snapshot(&saved.calibration).is_ok());
    }

    /// A foreign version must be refused rather than reinterpreted: the reader
    /// refits the snapshot, so a layout whose fields mean something else would be
    /// silently taken for this one.
    #[test]
    fn read_refuses_a_foreign_version() {
        let dir = write_foreign("v2");
        let err = SavedCalibration::read(&dir.path().join("calibration.json"), Some([0.0, 1200.0]))
            .unwrap_err();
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

    #[test]
    fn v4_shared_tolerance_loads_for_both_levels() {
        let dir = save_fixture(&sample_calibration());
        let path = dir.path().join("calibration.json");
        let mut json: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        json["version"] = serde_json::json!("v4");
        let tolerance = json["residuals"]["tolerance"].as_object_mut().unwrap();
        let shared = tolerance.remove("ms1").unwrap();
        tolerance.remove("ms2").unwrap();
        tolerance.insert("ms".to_string(), shared);
        let errors = json["residuals"]["errors"].as_object_mut().unwrap();
        let legacy_stats = errors.remove("ms1_mz_ppm").unwrap();
        errors.remove("ms2_mz_ppm").unwrap();
        errors.insert("mz_ppm".to_string(), legacy_stats);
        std::fs::write(&path, serde_json::to_vec(&json).unwrap()).unwrap();
        let (saved, _) = SavedCalibration::read(&path, None).unwrap();
        assert_eq!(saved.version, "v4");
        let residuals = saved.residuals.unwrap();
        assert_eq!(residuals.tolerance.ms1, MzTolerance::Ppm((7.5, 8.5)));
        assert_eq!(residuals.tolerance.ms2, residuals.tolerance.ms1);
        assert_eq!(residuals.errors.ms1_mz_ppm.n, 3);
        assert_eq!(residuals.errors.ms2_mz_ppm.n, 0);
        assert!(residuals.mz_error_histograms.is_none());
    }
}
