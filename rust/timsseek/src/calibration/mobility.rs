//! The mobility window of each query, set from the mobility of the calibrants.
//!
//! [`MobilityModel`] corrects the library's 1/K0 to the run's:
//!
//! ```text
//! 1/K0 = curve(m/z, charge) + c × library
//! ```
//!
//! c is near 1 for a good library, which leaves the curve a small correction, and
//! near 0 for a poor one, which leaves it the prediction. A query whose library
//! gives no 1/K0 uses a curve fitted alone.
//!
//! The curve is linear in [1, x, x², q, xq] for x = (m/z − 600)/200 and
//! q = charge − 2. The window reflects the scatter of calibrant centers.
//! Fit log(half-width) = a + b / charge to the log of the scaled residual
//! MADs, weighted by their sample counts. Two supported charges determine
//! the curve exactly. Sparse and unseen charges use the same curve.

use std::collections::BTreeMap;

use serde::Serialize;
use timscentroid::MobilityAxis;
use timsquery::ResolvedMobility;
use timsquery::models::tolerance::MobilityTolerance;

use super::error_stats::ErrorStats;
use super::table::CalibrantTable;
use crate::utils::math::NormalEquations;

const MIN_PER_CHARGE: usize = 32;
const MIN_SCALE: f64 = 0.001;
/// Least run-wide half-width on either side, in percent.
const MIN_RUN_WIDE_PCT: f32 = 0.1;

#[derive(Debug, Clone, Serialize)]
pub struct MobilityCalibration {
    pub fit: MobilityFit,
}

/// How a query's window is set.
#[derive(Debug, Clone, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum MobilityFit {
    /// The run's peaks carry no 1/K0: every query is searched, and no candidate
    /// is scored, without it.
    Absent,
    /// The library's mobility corrected to that of the calibrants' fragments.
    Fitted {
        #[serde(flatten)]
        model: MobilityModel,
        /// Around the library's mobility, where the model gives none.
        window: MobilityTolerance,
    },
    /// One window around the library's mobility, from the calibrants' MS1 errors.
    RunWide { window: MobilityTolerance },
    /// Around the library's mobility: nothing was measured yet, or at all.
    Configured { window: MobilityTolerance },
}

impl MobilityCalibration {
    /// `ms1_errors_pct` are relative to the library's mobility.
    pub(crate) fn from_calibrants(
        calibrants: &CalibrantTable,
        ms1_errors_pct: &[f32],
        searched: &MobilityFit,
        sigma: f32,
    ) -> Self {
        if !searched.run_has_mobility() {
            return Self {
                fit: MobilityFit::Absent,
            };
        }
        let configured = searched.window();
        let run_wide = (!ms1_errors_pct.is_empty())
            .then(|| run_wide_window(&ErrorStats::from_slice(ms1_errors_pct), sigma));
        let model = MobilityModel::learn(calibrants, sigma);
        let fit = match (model, run_wide) {
            (Some(model), run_wide) => MobilityFit::Fitted {
                model,
                window: run_wide.unwrap_or_else(|| configured.clone()),
            },
            (None, Some(window)) => MobilityFit::RunWide { window },
            (None, None) => MobilityFit::Configured {
                window: configured.clone(),
            },
        };
        Self { fit }
    }
}

impl MobilityFit {
    /// Before anything is calibrated. The one place that decides whether a search
    /// uses mobility: on a run that measured 1/K0, whatever the library has.
    pub fn before_calibration(run: MobilityAxis, configured: &MobilityTolerance) -> Self {
        match run {
            MobilityAxis::Ook0 => Self::Configured {
                window: configured.clone(),
            },
            MobilityAxis::Absent | MobilityAxis::Unread(_) => Self::Absent,
        }
    }

    pub(crate) fn run_has_mobility(&self) -> bool {
        match self {
            Self::Absent => false,
            Self::Fitted {
                model: _,
                window: _,
            }
            | Self::RunWide { window: _ }
            | Self::Configured { window: _ } => true,
        }
    }

    /// The window around a library mobility the fit does not replace.
    pub fn window(&self) -> &MobilityTolerance {
        match self {
            Self::Absent => &MobilityTolerance::Unrestricted,
            Self::Fitted { model: _, window }
            | Self::RunWide { window }
            | Self::Configured { window } => window,
        }
    }

    /// Whether it rests on measurements of this run.
    pub(crate) fn is_measured(&self) -> bool {
        match self {
            Self::Fitted {
                model: _,
                window: _,
            }
            | Self::RunWide { window: _ } => true,
            Self::Absent | Self::Configured { window: _ } => false,
        }
    }

    /// Where `query` is searched: around the model's prediction where it has one,
    /// else around the library's mobility, and everywhere when it has none.
    pub(crate) fn primary(&self, query: &impl timsquery::Target) -> ResolvedMobility {
        let predicted = match self {
            Self::Fitted { model, window: _ } => model.window(
                query.mono_precursor_mz(),
                query.precursor_charge(),
                query.mobility_ook0(),
            ),
            Self::Absent | Self::RunWide { window: _ } | Self::Configured { window: _ } => None,
        };
        match predicted {
            Some((center, half)) => {
                ResolvedMobility::resolve(Some(center), &MobilityTolerance::Absolute((half, half)))
            }
            None => ResolvedMobility::from_library(query, self.window()),
        }
    }
}

/// `median ± sigma` robust standard deviations, at least [`MIN_RUN_WIDE_PCT`] on
/// either side. A few bad matches do not widen it.
fn run_wide_window(errors_pct: &ErrorStats, sigma: f32) -> MobilityTolerance {
    let half = sigma * (1.4826 * errors_pct.mad);
    let left = (-(errors_pct.median - half)).max(MIN_RUN_WIDE_PCT);
    let right = (errors_pct.median + half).max(MIN_RUN_WIDE_PCT);
    MobilityTolerance::Pct((left, right))
}

/// Predicts a query's 1/K0. With a library that reads 0.01 too high everywhere,
/// `corrected` is 1 × library − 0.01, and `curve` does not depend on it.
#[derive(Debug, Clone, Serialize)]
pub struct MobilityModel {
    /// `None` when too few calibrants have a library 1/K0.
    corrected: Option<LinearModel<CORRECTED_INPUTS>>,
    curve: LinearModel<CURVE_INPUTS>,
}

const CURVE_INPUTS: usize = 5;
const CORRECTED_INPUTS: usize = CURVE_INPUTS + 1;

/// A robust linear fit and the scatter around it.
#[derive(Debug, Clone, Serialize)]
struct LinearModel<const N: usize> {
    #[serde(serialize_with = "as_slice")]
    coefficients: [f64; N],
    counts: BTreeMap<u8, usize>,
    width: Width,
}

fn as_slice<const N: usize, S: serde::Serializer>(
    values: &[f64; N],
    serializer: S,
) -> Result<S::Ok, S::Error> {
    values.as_slice().serialize(serializer)
}

/// One calibrant as a fit reads it.
struct Observation<const N: usize> {
    inputs: [f64; N],
    charge: u8,
    measured: f64,
}

#[derive(Debug, Clone, Serialize)]
struct Width {
    log_intercept: f64,
    inverse_charge_slope: f64,
}

impl Width {
    fn learn(anchors: impl Iterator<Item = (u8, usize, f64)>) -> Option<Self> {
        let mut gram = [0.; 4];
        let mut rhs = [0.; 2];
        for (charge, count, half) in anchors {
            if !half.is_finite() {
                return None;
            }
            let x = 1. / f64::from(charge);
            let y = half.max(MIN_SCALE).ln();
            let n = count as f64;
            gram[0] += n;
            gram[1] += n * x;
            gram[2] += n * x;
            gram[3] += n * x * x;
            rhs[0] += n * y;
            rhs[1] += n * x * y;
        }
        let beta = crate::utils::math::solve_gauss(gram.to_vec(), rhs.to_vec(), 2)?;
        if !beta.iter().all(|x| x.is_finite()) {
            return None;
        }
        let width = Self {
            log_intercept: beta[0],
            inverse_charge_slope: beta[1],
        };
        // Monotone in charge. Check both endpoints before accepting the fit.
        (width.at(1).is_finite() && width.at(u8::MAX).is_finite()).then_some(width)
    }

    fn at(&self, charge: u8) -> f32 {
        debug_assert_ne!(charge, 0);
        let log_half = self.log_intercept + self.inverse_charge_slope / f64::from(charge);
        log_half.exp().max(MIN_SCALE) as f32
    }
}

// Center the axes before forming the normal equations. Charge changes
// the intercept and slope, with one shared curvature.
fn curve_inputs(mz: f64, charge: u8) -> [f64; CURVE_INPUTS] {
    let x = (mz - 600.) / 200.;
    let q = f64::from(charge) - 2.;
    [1., x, x * x, q, x * q]
}

fn corrected_inputs(mz: f64, charge: u8, library: f32) -> [f64; CORRECTED_INPUTS] {
    let [one, x, x2, q, xq] = curve_inputs(mz, charge);
    [one, x, x2, q, xq, f64::from(library) - 1.]
}

fn predict<const N: usize>(beta: [f64; N], x: [f64; N]) -> f64 {
    beta.into_iter().zip(x).map(|(a, b)| a * b).sum()
}

fn scatter(errors: &mut [f64]) -> f64 {
    errors.sort_unstable_by(f64::total_cmp);
    let median = errors[errors.len() / 2];
    for v in errors.iter_mut() {
        *v = (*v - median).abs();
    }
    errors.sort_unstable_by(f64::total_cmp);
    1.4826 * errors[errors.len() / 2]
}

impl MobilityModel {
    /// `None` without enough calibrants whose fragment mobility was measured.
    fn learn(calibrants: &CalibrantTable, sigma: f32) -> Option<Self> {
        let n = calibrants.len();
        let mut curve = Vec::with_capacity(n);
        let mut corrected = Vec::with_capacity(n);
        for row in 0..n {
            let mz = calibrants.precursor_mz[row];
            let charge = calibrants.charge[row];
            let Some(measured) = calibrants.ms2_mobility[row] else {
                continue;
            };
            if charge == 0 || !is_positive(mz) || !is_positive(measured) {
                continue;
            }
            curve.push(Observation {
                inputs: curve_inputs(mz, charge),
                charge,
                measured,
            });
            if let Some(library) = calibrants.library_mobility[row] {
                corrected.push(Observation {
                    inputs: corrected_inputs(mz, charge, library),
                    charge,
                    measured,
                });
            }
        }
        Some(Self {
            curve: LinearModel::learn(&curve, sigma)?,
            corrected: LinearModel::learn(&corrected, sigma),
        })
    }

    /// The predicted 1/K0 and its half-width.
    fn window(&self, mz: f64, charge: u8, library: Option<f32>) -> Option<(f32, f32)> {
        if charge == 0 || !is_positive(mz) {
            return None;
        }
        match (&self.corrected, library) {
            (Some(model), Some(library)) => {
                model.window(corrected_inputs(mz, charge, library), charge)
            }
            (None, _) | (Some(_), None) => self.curve.window(curve_inputs(mz, charge), charge),
        }
    }

    /// The weight of the library's 1/K0, if it has one: 1 trusts it fully.
    pub fn library_weight(&self) -> Option<f64> {
        self.corrected
            .as_ref()
            .map(|model| model.coefficients[CORRECTED_INPUTS - 1])
    }

    /// Charge, 1/K0 half-width and calibrant count of each charge measured.
    pub fn summary(&self) -> Vec<(u8, f32, usize)> {
        match &self.corrected {
            Some(model) => model.summary(),
            None => self.curve.summary(),
        }
    }
}

fn is_positive(value: f64) -> bool {
    value.is_finite() && value > 0.
}

impl<const N: usize> LinearModel<N> {
    fn learn(rows: &[Observation<N>], sigma: f32) -> Option<Self> {
        let mut counts = BTreeMap::new();
        for row in rows {
            *counts.entry(row.charge).or_default() += 1;
        }
        // At least two well-sampled charge states anchor the charge terms.
        if counts.values().filter(|&&n| n >= MIN_PER_CHARGE).count() < 2
            || !sigma.is_finite()
            || sigma <= 0.
        {
            return None;
        }
        let mut coefficients = [0.; N];
        let mut cutoff = f64::INFINITY;
        let mut errors = Vec::with_capacity(rows.len());
        // Initial least squares, then bounded Huber reweighting.
        for _ in 0..8 {
            let mut sums = NormalEquations::new();
            for row in rows {
                let err = row.error(coefficients).abs();
                let w = if err > cutoff { cutoff / err } else { 1. };
                sums.add(&row.inputs, row.measured, w);
            }
            coefficients = sums.solve()?;
            if !coefficients.iter().all(|b| b.is_finite()) {
                return None;
            }
            errors.clear();
            errors.extend(rows.iter().map(|row| row.error(coefficients)));
            cutoff = 1.345 * scatter(&mut errors).max(MIN_SCALE);
        }
        let anchors = counts
            .iter()
            .filter(|&(_, &n)| n >= MIN_PER_CHARGE)
            .map(|(&charge, &n)| {
                errors.clear();
                errors.extend(
                    rows.iter()
                        .filter(|row| row.charge == charge)
                        .map(|row| row.error(coefficients)),
                );
                (charge, n, f64::from(sigma) * scatter(&mut errors))
            });
        let width = Width::learn(anchors)?;
        Some(Self {
            coefficients,
            counts,
            width,
        })
    }

    fn window(&self, inputs: [f64; N], charge: u8) -> Option<(f32, f32)> {
        let center = predict(self.coefficients, inputs) as f32;
        (center.is_finite() && center > 0.).then_some((center, self.width.at(charge)))
    }

    fn summary(&self) -> Vec<(u8, f32, usize)> {
        self.counts
            .iter()
            .map(|(&z, &n)| (z, self.width.at(z), n))
            .collect()
    }
}

impl<const N: usize> Observation<N> {
    fn error(&self, coefficients: [f64; N]) -> f64 {
        self.measured - predict(coefficients, self.inputs)
    }
}

#[cfg(test)]
impl MobilityFit {
    /// A model that predicts `center` for every query.
    pub(crate) fn at(center: f64) -> Self {
        let rows: Vec<Observation<CURVE_INPUTS>> = (0..128_u8)
            .map(|i| {
                let charge = 2 + i % 2;
                Observation {
                    inputs: curve_inputs(400. + 9. * f64::from(i / 2), charge),
                    charge,
                    measured: center,
                }
            })
            .collect();
        Self::Fitted {
            model: MobilityModel {
                corrected: None,
                curve: LinearModel::learn(&rows, 3.).unwrap(),
            },
            window: MobilityTolerance::Unrestricted,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Sample {
        mz: f64,
        charge: u8,
        ms2: Option<f64>,
    }

    fn table(samples: &[Sample]) -> CalibrantTable {
        let n = samples.len();
        CalibrantTable {
            precursor_mz: samples.iter().map(|s| s.mz).collect(),
            charge: samples.iter().map(|s| s.charge).collect(),
            library_rt: vec![None; n],
            library_mobility: vec![None; n],
            apex_seconds: vec![0.; n],
            ms1_mz_error_ppm: vec![None; n],
            ms2_mz_error_ppm: vec![None; n],
            ms1_mobility: vec![None; n],
            ms2_mobility: samples.iter().map(|s| s.ms2).collect(),
            in_rt_window: vec![true; n],
            likely_real: vec![true; n],
        }
    }

    fn learn(samples: &[Sample]) -> Option<LinearModel<CURVE_INPUTS>> {
        MobilityModel::learn(&table(samples), 3.).map(|model| model.curve)
    }

    impl LinearModel<CURVE_INPUTS> {
        fn at(&self, mz: f64, charge: u8) -> Option<(f32, f32)> {
            self.window(curve_inputs(mz, charge), charge)
        }
    }

    /// 1/K0 of peptides that differ at one m/z and charge, as real ones do.
    fn varied_peptides() -> CalibrantTable {
        let samples: Vec<Sample> = (0..200_u8)
            .map(|i| {
                let charge = 2 + i % 2;
                let mz = 400. + 2. * f64::from(i);
                let own = 0.03 * (f64::from(i) * 1.7).sin();
                Sample {
                    mz,
                    charge,
                    ms2: Some(0.6 + mz * 0.0006 - 0.05 * f64::from(charge) + own),
                }
            })
            .collect();
        table(&samples)
    }

    #[test]
    fn a_good_library_is_corrected_and_a_useless_one_ignored() {
        let mut good = varied_peptides();
        good.library_mobility = good
            .ms2_mobility
            .iter()
            .map(|measured| measured.map(|value| (value / 1.05 + 0.02) as f32))
            .collect();
        let mut useless = varied_peptides();
        useless.library_mobility = (0..200_u8)
            .map(|i| Some(1.2 + 0.03 * (f32::from(i) * 2.9).cos()))
            .collect();

        let corrected = MobilityModel::learn(&good, 3.).unwrap();
        let ignored = MobilityModel::learn(&useless, 3.).unwrap();
        assert!((corrected.library_weight().unwrap() - 1.05).abs() < 1e-3);
        assert!(ignored.library_weight().unwrap().abs() < 0.1);

        // Halfway between calibrants, a peptide 0.03 above its m/z and charge.
        let (mz, charge) = (601., 2);
        let actual = 0.6 + mz * 0.0006 - 0.1 + 0.03;
        let library = (actual / 1.05 + 0.02) as f32;
        let (center, half) = corrected.window(mz, charge, Some(library)).unwrap();
        assert!((f64::from(center) - actual).abs() < 1e-3);
        let (_, curve_half) = ignored.window(mz, charge, Some(1.2)).unwrap();
        assert!(
            half < curve_half / 5.,
            "half={half} curve_half={curve_half}"
        );

        // Without a library value the curve answers, the same for both.
        assert_eq!(
            corrected.window(mz, charge, None),
            ignored.window(mz, charge, None)
        );
    }

    #[test]
    fn the_run_wide_window_follows_the_errors_and_never_closes() {
        // Median 0 and MAD 1: 2 sigma is 2 * 1.4826.
        let errors = ErrorStats::from_slice(&[-2.0, -1.0, 0.0, 1.0, 2.0]);
        let MobilityTolerance::Pct((left, right)) = run_wide_window(&errors, 2.0) else {
            panic!("percent errors give a percent window");
        };
        assert!((left - 2.9652).abs() < 1e-4 && (right - 2.9652).abs() < 1e-4);
        let exact = ErrorStats::from_slice(&[0.0; 5]);
        assert_eq!(
            run_wide_window(&exact, 2.0),
            MobilityTolerance::Pct((0.1, 0.1))
        );
    }

    #[test]
    fn predicts_unseen_charge_even_with_outliers() {
        let mut samples = Vec::with_capacity(200);
        for z in [2, 3] {
            for i in 0..100 {
                let mz = 400. + 4. * f64::from(i);
                let x = (mz - 600.) / 200.;
                let q = f64::from(z) - 2.;
                let im = 0.95 + 0.14 * x - 0.01 * x * x + q * (-0.05 + 0.01 * x);
                samples.push(Sample {
                    mz,
                    charge: z,
                    ms2: Some(if i % 9 == 0 { 1.6 } else { im }),
                });
            }
        }
        let model = learn(&samples).unwrap();
        let (center, half) = model.at(600., 4).unwrap();
        assert!((center - 0.85).abs() < 0.001);
        assert!(half > 0. && half < 0.05);
        for (z, expected) in [(1, 1.0), (5, 0.8), (6, 0.75)] {
            let (predicted, width) = model.at(600., z).unwrap();
            assert!((predicted - expected).abs() < 0.001);
            assert!(width >= MIN_SCALE as f32 && width.is_finite());
        }
        let model = MobilityModel::learn(&table(&samples), 3.).unwrap();
        assert!(model.window(600., 0, None).is_none());
        assert!(model.window(f64::NAN, 2, None).is_none());
        assert!(learn(&samples[..100]).is_none());
        for sample in &mut samples {
            sample.mz = 600.;
        }
        assert!(learn(&samples).is_none());
    }

    #[test]
    fn width_extrapolates_in_inverse_charge_from_measured_scatter() {
        let mut samples = Vec::new();
        for (charge, scale) in [(2, 0.01), (3, 0.02), (4, 0.06)] {
            // Replicate symmetric residuals at each m/z. The sparse group
            // contributes to the center, but cannot anchor the width.
            let n = if charge == 4 { 4 } else { 24 };
            for i in 0..n {
                for residual in [-scale, 0., scale] {
                    samples.push(Sample {
                        charge,
                        mz: 400. + 10. * f64::from(i),
                        ms2: Some(1. + residual),
                    });
                }
            }
        }
        let fit = learn(&samples).unwrap();
        for z in [1, 2, 3, 4, 5, 8, 255] {
            let expected = 3. * 1.4826 * 0.01 * 2_f64.powf(3. - 6. / f64::from(z));
            let half = fit.at(600., z).unwrap().1;
            assert!(
                (f64::from(half) - expected).abs() < 1e-6,
                "z={z}, half={half}"
            );
        }
    }

    #[test]
    fn the_fit_accepts_any_two_supported_charges() {
        let mut samples = Vec::new();
        for charge in [3, 5] {
            for i in 0..64 {
                let mz = 400. + f64::from(i) * 6.;
                let noise = if charge == 5 {
                    0.01 * (f64::from(i % 3) - 1.)
                } else {
                    0.
                };
                samples.push(Sample {
                    mz,
                    charge,
                    ms2: Some(1.1 + mz * 0.0002 - f64::from(charge) * 0.04 + noise),
                });
            }
        }
        let model = learn(&samples).unwrap();
        let (center, interpolated) = model.at(600., 4).unwrap();
        assert!((center - 1.06).abs() < 0.001);
        let narrow = model.at(600., 3).unwrap().1;
        let wide = model.at(600., 5).unwrap().1;
        assert!(narrow < interpolated && interpolated < wide);
        assert_eq!(model.at(600., 1).unwrap().1, MIN_SCALE as f32);
    }
}
