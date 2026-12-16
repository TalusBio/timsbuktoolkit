//! Absolute 1/K0 at calibrant apexes. The primary window covers the
//! scatter of the estimated centers, not a measured peak width.

const MIN_PER_CHARGE: usize = 32;
const MIN_SCALE: f64 = 0.001;

/// Weighted median of fragment centroids. Cap at the lower median intensity
/// to limit the influence of a single intense contaminant.
pub(crate) fn consensus(ions: impl Iterator<Item = (f64, f64)>) -> Option<f64> {
    let mut ions: Vec<_> = ions
        .filter(|&(m, w)| m.is_finite() && m > 0. && w.is_finite() && w > 0.)
        .collect();
    if ions.len() < 3 {
        return None;
    }
    ions.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
    let cap = ions[(ions.len() - 1) / 2].1;
    ions.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let half = ions.iter().map(|i| i.1.min(cap)).sum::<f64>() / 2.;
    let mut cumulative = 0.;
    for (m, w) in ions {
        cumulative += w.min(cap);
        if cumulative >= half {
            return Some(m);
        }
    }
    None
}

#[derive(serde::Serialize)]
pub(crate) struct Sample {
    pub mz: f64,
    pub charge: u8,
    /// Diagnostic only. A missing precursor does not exclude a fragment observation.
    pub ms1: Option<f64>,
    pub ms2: Option<f64>,
}

#[derive(Debug, Clone, Copy, serde::Serialize)]
pub(crate) struct Fit {
    coefficients: [f64; 5],
    counts: [usize; 3],
    pub(crate) half_widths: [f32; 3],
}

// Center both axes before forming the normal equations. Charge changes
// the intercept and slope, with one shared curvature even for sparse 4+.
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
        let mut counts = [0; 3];
        let mut rows = Vec::with_capacity(samples.len());
        for sample in samples {
            if let Some(y) = sample.ms2
                && (2..=4).contains(&sample.charge)
                && sample.mz.is_finite()
                && sample.mz > 0.
                && y.is_finite()
                && y > 0.
            {
                let slot = usize::from(sample.charge - 2);
                counts[slot] += 1;
                rows.push((features(sample.mz, sample.charge), y, slot));
            }
        }
        // Require support for both slopes and share the wider band with sparse 4+.
        if counts[0] < MIN_PER_CHARGE
            || counts[1] < MIN_PER_CHARGE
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
        let mut half_widths = [0_f32; 3];
        for slot in 0..3 {
            if counts[slot] < MIN_PER_CHARGE {
                half_widths[slot] = half_widths[0].max(half_widths[1]);
                continue;
            }
            errors.clear();
            errors.extend(
                rows.iter()
                    .filter(|r| r.2 == slot)
                    .map(|&(x, y, _)| y - predict(coefficients, x)),
            );
            let width = sigma * scatter(&mut errors) as f32;
            if !width.is_finite() {
                return None;
            }
            half_widths[slot] = width.max(MIN_SCALE as f32);
        }
        Some(Self {
            coefficients,
            counts,
            half_widths,
        })
    }

    pub(crate) fn window(&self, mz: f64, charge: u8) -> Option<(f32, f32)> {
        if !mz.is_finite() || mz <= 0. {
            return None;
        }
        let half = *self.half_widths.get(usize::from(charge.checked_sub(2)?))?;
        let center = predict(self.coefficients, features(mz, charge)) as f32;
        (center.is_finite() && center > 0.).then_some((center, half))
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
        let center = consensus(ions.into_iter()).unwrap();
        assert!((0.91..=0.93).contains(&center));
        assert_eq!(consensus(ions[..2].iter().copied()), None);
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
        assert_eq!(half, model.half_widths[0].max(model.half_widths[1]));
        for z in [0, 1, 5, u8::MAX] {
            assert!(model.window(600., z).is_none());
        }
        assert!(model.window(f64::NAN, 2).is_none());
        assert!(Fit::learn(&samples[..100], 3.).is_none());
        for sample in &mut samples {
            sample.mz = 600.;
        }
        assert!(Fit::learn(&samples, 3.).is_none());
    }
}
