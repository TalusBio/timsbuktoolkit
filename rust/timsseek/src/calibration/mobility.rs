//! The mobility window of each query, set from the mobility of the calibrants.
//!
//! [`MzAndChargeModel`] predicts absolute 1/K0 from precursor m/z and continuous
//! charge. Coefficients multiply [1, x, x², q, xq] for x = (m/z − 600)/200 and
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
    /// Predicted from the MS2 mobility of the calibrants.
    MzAndCharge {
        #[serde(flatten)]
        model: MzAndChargeModel,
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
        let model = MzAndChargeModel::learn(
            &calibrants.precursor_mz,
            &calibrants.charge,
            &calibrants.ms2_mobility,
            sigma,
        );
        let fit = match (model, run_wide) {
            (Some(model), run_wide) => MobilityFit::MzAndCharge {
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
            Self::MzAndCharge {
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
            Self::MzAndCharge { model: _, window }
            | Self::RunWide { window }
            | Self::Configured { window } => window,
        }
    }

    /// Whether it rests on measurements of this run.
    pub(crate) fn is_measured(&self) -> bool {
        match self {
            Self::MzAndCharge {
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
            Self::MzAndCharge { model, window: _ } => {
                model.window(query.mono_precursor_mz(), query.precursor_charge())
            }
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

/// Reuse one fragment buffer across all calibrants in a sample.
pub(crate) struct FragmentConsensus {
    ions: Vec<(f64, f64)>,
}

impl FragmentConsensus {
    pub(crate) fn new() -> Self {
        Self {
            ions: Vec::with_capacity(crate::data_sources::reference_library::MAX_FRAGMENTS),
        }
    }

    /// Weighted median of fragment centroids. Cap at the lower median intensity
    /// to limit the influence of a single intense contaminant.
    pub(crate) fn consensus(&mut self, ions: impl Iterator<Item = (f64, f64)>) -> Option<f64> {
        self.ions.clear();
        self.ions
            .extend(ions.filter(|&(m, w)| m.is_finite() && m > 0. && w.is_finite() && w > 0.));
        let ions = &mut self.ions;
        if ions.len() < 3 {
            return None;
        }
        ions.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
        let cap = ions[(ions.len() - 1) / 2].1;
        ions.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let half = ions.iter().map(|i| i.1.min(cap)).sum::<f64>() / 2.;
        let mut cumulative = 0.;
        for &(m, w) in ions.iter() {
            cumulative += w.min(cap);
            if cumulative >= half {
                return Some(m);
            }
        }
        None
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct MzAndChargeModel {
    coefficients: [f64; 5],
    counts: BTreeMap<u8, usize>,
    width: Width,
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

// Center both axes before forming the normal equations. Charge changes
// the intercept and slope, with one shared curvature.
fn features(mz: f64, charge: u8) -> [f64; 5] {
    let x = (mz - 600.) / 200.;
    let q = f64::from(charge) - 2.;
    [1., x, x * x, q, x * q]
}

fn predict(beta: [f64; 5], x: [f64; 5]) -> f64 {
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

impl MzAndChargeModel {
    /// `mobility` holds each calibrant's fragment mobility, if measured.
    fn learn(mz: &[f64], charge: &[u8], mobility: &[Option<f64>], sigma: f32) -> Option<Self> {
        assert!(mz.len() == charge.len() && mz.len() == mobility.len());
        let mut counts = BTreeMap::new();
        let mut rows = Vec::with_capacity(mz.len());
        for ((&mz, &charge), &mobility) in mz.iter().zip(charge).zip(mobility) {
            if let Some(y) = mobility
                && charge > 0
                && mz.is_finite()
                && mz > 0.
                && y.is_finite()
                && y > 0.
            {
                *counts.entry(charge).or_default() += 1;
                rows.push((features(mz, charge), y, charge));
            }
        }
        // At least two well-sampled charge states anchor the charge terms.
        if counts.values().filter(|&&n| n >= MIN_PER_CHARGE).count() < 2
            || !sigma.is_finite()
            || sigma <= 0.
        {
            return None;
        }
        let mut coefficients = [0.; 5];
        let mut cutoff = f64::INFINITY;
        let mut errors = Vec::with_capacity(rows.len());
        // Initial least squares, then bounded Huber reweighting.
        for _ in 0..8 {
            let mut gram = [0.; 25];
            let mut rhs = [0.; 5];
            for &(x, y, _) in &rows {
                let err = (y - predict(coefficients, x)).abs();
                let w = if err > cutoff { cutoff / err } else { 1. };
                for i in 0..5 {
                    rhs[i] += w * x[i] * y;
                    for j in 0..5 {
                        gram[5 * i + j] += w * x[i] * x[j];
                    }
                }
            }
            coefficients = crate::utils::math::solve_gauss(gram.to_vec(), rhs.to_vec(), 5)?
                .try_into()
                .ok()?;
            if !coefficients.iter().all(|b| b.is_finite()) {
                return None;
            }
            errors.clear();
            errors.extend(rows.iter().map(|&(x, y, _)| y - predict(coefficients, x)));
            cutoff = 1.345 * scatter(&mut errors).max(MIN_SCALE);
        }
        let anchors = counts
            .iter()
            .filter(|&(_, &n)| n >= MIN_PER_CHARGE)
            .map(|(&charge, &n)| {
                errors.clear();
                errors.extend(
                    rows.iter()
                        .filter(|r| r.2 == charge)
                        .map(|&(x, y, _)| y - predict(coefficients, x)),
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

    /// Charge, 1/K0 half-width and calibrant count of each charge measured.
    pub fn summary(&self) -> Vec<(u8, f32, usize)> {
        self.counts
            .iter()
            .map(|(&z, &n)| (z, self.width.at(z), n))
            .collect()
    }

    /// The predicted 1/K0 and its half-width.
    fn window(&self, mz: f64, charge: u8) -> Option<(f32, f32)> {
        if charge == 0 || !mz.is_finite() || mz <= 0. {
            return None;
        }
        let center = predict(self.coefficients, features(mz, charge)) as f32;
        (center.is_finite() && center > 0.).then_some((center, self.width.at(charge)))
    }
}

#[cfg(test)]
impl MobilityFit {
    /// A model that predicts `center` for every query.
    pub(crate) fn at(center: f64) -> Self {
        let mz: Vec<f64> = (0..128).map(|i| 400. + 9. * f64::from(i / 2)).collect();
        let charge: Vec<u8> = (0..128).map(|i| 2 + i % 2).collect();
        Self::MzAndCharge {
            model: MzAndChargeModel::learn(&mz, &charge, &[Some(center); 128], 3.).unwrap(),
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

    fn learn(samples: &[Sample]) -> Option<MzAndChargeModel> {
        let mz: Vec<f64> = samples.iter().map(|s| s.mz).collect();
        let charge: Vec<u8> = samples.iter().map(|s| s.charge).collect();
        let ms2: Vec<Option<f64>> = samples.iter().map(|s| s.ms2).collect();
        MzAndChargeModel::learn(&mz, &charge, &ms2, 3.)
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
    fn consensus_resists_one_dominant_interfering_fragment() {
        let ions = [(0.91, 11.), (0.92, 22.), (0.93, 13.), (1.4, 1e6)];
        let mut fragments = FragmentConsensus::new();
        let center = fragments.consensus(ions.into_iter()).unwrap();
        assert!((0.91..=0.93).contains(&center));
    }

    #[test]
    fn consensus_starts_fresh_even_after_insufficient_support() {
        let mut fragments = FragmentConsensus::new();
        let first = [(0.8, 5.), (0.9, 5.), (1., 5.)];
        assert_eq!(fragments.consensus(first.into_iter()), Some(0.9));
        assert_eq!(fragments.consensus(first.into_iter().take(2)), None);
        let next = [(1.2, 3.), (1.3, 3.), (1.4, 3.), (f64::NAN, 5.)];
        assert_eq!(fragments.consensus(next.into_iter()), Some(1.3));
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
        let (center, half) = model.window(600., 4).unwrap();
        assert!((center - 0.85).abs() < 0.001);
        assert!(half > 0. && half < 0.05);
        for (z, expected) in [(1, 1.0), (5, 0.8), (6, 0.75)] {
            let (predicted, width) = model.window(600., z).unwrap();
            assert!((predicted - expected).abs() < 0.001);
            assert!(width >= MIN_SCALE as f32 && width.is_finite());
        }
        assert!(model.window(600., 0).is_none());
        assert!(model.window(f64::NAN, 2).is_none());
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
            let half = fit.window(600., z).unwrap().1;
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
        let (center, interpolated) = model.window(600., 4).unwrap();
        assert!((center - 1.06).abs() < 0.001);
        let narrow = model.window(600., 3).unwrap().1;
        let wide = model.window(600., 5).unwrap().1;
        assert!(narrow < interpolated && interpolated < wide);
        assert_eq!(model.window(600., 1).unwrap().1, MIN_SCALE as f32);
    }
}
