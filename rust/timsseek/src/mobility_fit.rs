//! Predict absolute 1/K0 from precursor m/z and continuous charge.
//! Coefficients multiply [1, x, x², q, xq] for x = (m/z − 600)/200 and
//! q = charge − 2. The window reflects the scatter of calibrant centers.
//! Fit log(half-width) = a + b / charge to the log of the scaled residual
//! MADs, weighted by their sample counts. Two supported charges determine
//! the curve exactly. Sparse and unseen charges use the same curve.

use std::collections::BTreeMap;

const MIN_PER_CHARGE: usize = 32;
const MIN_SCALE: f64 = 0.001;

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

#[derive(Debug, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sample {
    pub mz: f64,
    pub charge: u8,
    /// Diagnostic only. A missing precursor does not exclude a fragment observation.
    #[serde(deserialize_with = "serde::Deserialize::deserialize")]
    pub ms1: Option<f64>,
    #[serde(deserialize_with = "serde::Deserialize::deserialize")]
    pub ms2: Option<f64>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Fit {
    coefficients: [f64; 5],
    counts: BTreeMap<u8, usize>,
    width: Width,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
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

impl Fit {
    pub(crate) fn learn(samples: &[Sample], sigma: f32) -> Option<Self> {
        let mut counts = BTreeMap::new();
        let mut rows = Vec::with_capacity(samples.len());
        for sample in samples {
            if let Some(y) = sample.ms2
                && sample.charge > 0
                && sample.mz.is_finite()
                && sample.mz > 0.
                && y.is_finite()
                && y > 0.
            {
                *counts.entry(sample.charge).or_default() += 1;
                rows.push((features(sample.mz, sample.charge), y, sample.charge));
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

    pub(crate) fn summary(&self) -> Vec<(u8, f32, usize)> {
        self.counts
            .iter()
            .map(|(&z, &n)| (z, self.width.at(z), n))
            .collect()
    }

    pub(crate) fn window(&self, mz: f64, charge: u8) -> Option<(f32, f32)> {
        if charge == 0 || !mz.is_finite() || mz <= 0. {
            return None;
        }
        let center = predict(self.coefficients, features(mz, charge)) as f32;
        (center.is_finite() && center > 0.).then_some((center, self.width.at(charge)))
    }
}

/// Shared by trace extraction, the at-apex query and rival geometry.
/// Retain library coordinates on the source for reporting and score features.
pub(crate) fn primary(
    fit: Option<&Fit>,
    fallback: &timsquery::PeakTolerance,
    query: &impl timsquery::Target,
) -> (f32, timsquery::PeakTolerance) {
    let mut peak = fallback.clone();
    if let Some(model) = fit
        && query.mobility_ook0().is_finite()
        && query.mobility_ook0() > 0.
        && let Some((center, half)) =
            model.window(query.mono_precursor_mz(), query.precursor_charge())
    {
        peak.mobility = timsquery::models::tolerance::MobilityTolerance::Absolute((half, half));
        (center, peak)
    } else {
        (query.mobility_ook0(), peak)
    }
}

#[cfg(test)]
pub(crate) fn constant_fit(center: f64) -> Fit {
    let samples: Vec<_> = [2, 3]
        .into_iter()
        .flat_map(|charge| {
            (0..64).map(move |i| Sample {
                charge,
                mz: 400. + 9. * f64::from(i),
                ms1: None,
                ms2: Some(center),
            })
        })
        .collect();
    Fit::learn(&samples, 3.).unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;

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
                    ms1: Some(1.2),
                    ms2: Some(if i % 9 == 0 { 1.6 } else { im }),
                });
            }
        }
        let model = Fit::learn(&samples, 3.).unwrap();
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
        assert!(Fit::learn(&samples[..100], 3.).is_none());
        for sample in &mut samples {
            sample.mz = 600.;
        }
        assert!(Fit::learn(&samples, 3.).is_none());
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
                        ms1: None,
                        ms2: Some(1. + residual),
                    });
                }
            }
        }
        let fit = Fit::learn(&samples, 3.).unwrap();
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
                    ms1: None,
                    ms2: Some(1.1 + mz * 0.0002 - f64::from(charge) * 0.04 + noise),
                });
            }
        }
        let model = Fit::learn(&samples, 3.).unwrap();
        let (center, interpolated) = model.window(600., 4).unwrap();
        assert!((center - 1.06).abs() < 0.001);
        let narrow = model.window(600., 3).unwrap().1;
        let wide = model.window(600., 5).unwrap().1;
        assert!(narrow < interpolated && interpolated < wide);
        assert_eq!(model.window(600., 1).unwrap().1, MIN_SCALE as f32);
    }
}
