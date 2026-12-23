use super::ErrorStats;
use serde::{
    Deserialize,
    Serialize,
};

pub(super) const MZ_SIGMA_MULTIPLIER: f64 = 3.0;
const MAX_ITERATIONS: u16 = 200;
const MIN_SAMPLES: usize = 32;
const CONVERGENCE_TOLERANCE: f64 = 1e-5;
const MAX_BACKGROUND_FRACTION: f64 = 0.98;
const SQRT_TWO_PI: f64 = 2.506_628_274_631_000_2;

/// Gaussian center and standard deviation, both in ppm.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MzFit {
    pub mu: f64,
    pub sigma: f64,
    pub background_fraction: f64,
    pub iterations: u16,
    pub converged: bool,
    pub n: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MzFitFailure {
    NoSharedPpmWindow,
    InvalidWindow,
    TooFewSamples,
    CollapsedSigma,
    BackgroundDominated,
    GaussianSpansWindow,
    NotConverged,
    NoEvidenceAgainstUniform,
    WindowDoesNotOverlap,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
pub enum MzFitOutcome {
    Fitted(MzFit),
    Fallback {
        reason: MzFitFailure,
        n: usize,
        #[serde(deserialize_with = "Option::deserialize")]
        estimate: Option<MzFit>,
    },
}

impl MzFitOutcome {
    pub(super) fn fallback(reason: MzFitFailure, n: usize, estimate: Option<MzFit>) -> Self {
        Self::Fallback {
            reason,
            n,
            estimate,
        }
    }
}

/// Fits a Gaussian plus a uniform background to errors observed only inside
/// `window` (signed ppm). The Gaussian is normalized over the window, so its
/// sigma does not shrink with a window that cuts its tails.
pub(super) fn fit_mixture(samples: &[f32], stats: &ErrorStats, window: (f64, f64)) -> MzFitOutcome {
    let width = window.1 - window.0;
    assert!(width.is_finite() && width > 0.0);
    let n = samples.len();
    if n < MIN_SAMPLES {
        return MzFitOutcome::fallback(MzFitFailure::TooFewSamples, n, None);
    }
    if samples.iter().all(|x| *x == samples[0]) {
        return MzFitOutcome::fallback(MzFitFailure::CollapsedSigma, n, None);
    }

    // Scale densities by the window width so the uniform density is one.
    // The sigma bound only guards the Gaussian density calculation.
    let min_sigma = (width * 1e-9).max(f64::MIN_POSITIVE);
    let mut fit = MzFit {
        mu: f64::from(stats.median),
        sigma: (1.4826 * f64::from(stats.mad)).max(min_sigma),
        background_fraction: 0.5,
        iterations: 0,
        converged: false,
        n,
    };
    assert!(fit.mu.is_finite());
    assert!(fit.sigma.is_finite());
    for iteration in 1..=MAX_ITERATIONS {
        let Some(cut) = Truncation::of(&fit, window) else {
            return MzFitOutcome::fallback(MzFitFailure::WindowDoesNotOverlap, n, Some(fit));
        };
        let (signal_scale, background) = scaled_densities(&fit, width, cut.visible);
        let inverse_sigma = fit.sigma.recip();
        let mut signal_weight = 0.0;
        let mut background_weight = 0.0;
        let mut weighted_delta = 0.0;
        let mut weighted_delta_sq = 0.0;
        for &sample in samples {
            let delta = f64::from(sample) - fit.mu;
            let signal = scaled_gaussian(delta, inverse_sigma, signal_scale);
            let density = signal + background;
            let weight = signal / density;
            signal_weight += weight;
            background_weight += background / density;
            weighted_delta += weight * delta;
            weighted_delta_sq += weight * delta * delta;
        }
        if signal_weight <= f64::EPSILON {
            return MzFitOutcome::fallback(MzFitFailure::BackgroundDominated, n, Some(fit));
        }
        // EM for truncated data: add the moments of the signal expected
        // outside the window. The background has none there.
        let unseen_scale = signal_weight / cut.visible;
        let total_signal = signal_weight + unseen_scale * cut.unseen;
        let shift = (weighted_delta + unseen_scale * cut.unseen_delta) / total_signal;
        let sigma = ((weighted_delta_sq + unseen_scale * cut.unseen_delta_sq) / total_signal
            - shift * shift)
            .max(0.0)
            .sqrt()
            .max(min_sigma);
        let mu = fit.mu + shift;
        let background_fraction = background_weight / (signal_weight + background_weight);
        assert!(mu.is_finite());
        assert!(sigma.is_finite());
        assert!(background_fraction.is_finite());
        let converged = shift.abs() <= CONVERGENCE_TOLERANCE * fit.sigma
            && (sigma - fit.sigma).abs() <= CONVERGENCE_TOLERANCE * fit.sigma
            && (background_fraction - fit.background_fraction).abs() <= CONVERGENCE_TOLERANCE;
        fit = MzFit {
            mu,
            sigma,
            background_fraction,
            iterations: iteration,
            converged,
            n,
        };
        if converged {
            break;
        }
    }

    let reason = if fit.background_fraction >= MAX_BACKGROUND_FRACTION {
        MzFitFailure::BackgroundDominated
    } else if fit.sigma <= min_sigma {
        MzFitFailure::CollapsedSigma
    } else if !beats_uniform(samples, &fit, window) {
        // Before the width check: a flat distribution also fits as a very wide
        // Gaussian, and a wider window would not help it.
        MzFitFailure::NoEvidenceAgainstUniform
    } else if 2.0 * MZ_SIGMA_MULTIPLIER * fit.sigma >= width {
        MzFitFailure::GaussianSpansWindow
    } else if !fit.converged {
        // Sigma still grows toward the cut tail, so this estimate is too narrow.
        MzFitFailure::NotConverged
    } else {
        return MzFitOutcome::Fitted(fit);
    };
    MzFitOutcome::fallback(reason, n, Some(fit))
}

/// Zeroth to second moments about `mu` of the unit Gaussian's part outside the
/// window, and the mass inside it.
struct Truncation {
    visible: f64,
    unseen: f64,
    unseen_delta: f64,
    unseen_delta_sq: f64,
}

impl Truncation {
    /// `None` when the window holds too little of the Gaussian to weigh it.
    fn of(fit: &MzFit, window: (f64, f64)) -> Option<Self> {
        const MIN_VISIBLE: f64 = 1e-6;
        let low = (window.0 - fit.mu) / fit.sigma;
        let high = (window.1 - fit.mu) / fit.sigma;
        let density = |z: f64| (-0.5 * z * z).exp() / SQRT_TWO_PI;
        let below = 0.5 * libm::erfc(-low / std::f64::consts::SQRT_2);
        let above = 0.5 * libm::erfc(high / std::f64::consts::SQRT_2);
        let unseen = below + above;
        let visible = 1.0 - unseen;
        (visible >= MIN_VISIBLE).then(|| Self {
            visible,
            unseen,
            unseen_delta: fit.sigma * (density(high) - density(low)),
            unseen_delta_sq: fit.sigma.powi(2)
                * (unseen + high * density(high) - low * density(low)),
        })
    }
}

fn scaled_densities(fit: &MzFit, width: f64, visible: f64) -> (f64, f64) {
    let background = fit
        .background_fraction
        .clamp(f64::EPSILON, 1.0 - f64::EPSILON);
    (
        (1.0 - background) * (width / fit.sigma) / (SQRT_TWO_PI * visible),
        background,
    )
}

fn scaled_gaussian(delta: f64, inverse_sigma: f64, scale: f64) -> f64 {
    scale * (-0.5 * (delta * inverse_sigma).powi(2)).exp()
}

fn beats_uniform(samples: &[f32], fit: &MzFit, window: (f64, f64)) -> bool {
    let Some(cut) = Truncation::of(fit, window) else {
        return false;
    };
    let (signal_scale, background) = scaled_densities(fit, window.1 - window.0, cut.visible);
    let inverse_sigma = fit.sigma.recip();
    let log_likelihood_gain = samples
        .iter()
        .map(|&x| {
            (scaled_gaussian(f64::from(x) - fit.mu, inverse_sigma, signal_scale) + background).ln()
        })
        .sum::<f64>();
    // Require a BIC improvement over the known uniform: the mixture has three
    // free parameters and can otherwise fit a chance bump in uniform noise.
    2.0 * log_likelihood_gain > 3.0 * (fit.n as f64).ln()
}

#[cfg(test)]
pub(super) fn synthetic_samples(
    n: usize,
    mu: f64,
    sigma: f64,
    background: f64,
    window: (f64, f64),
    seed: u64,
) -> Vec<f32> {
    use rand::rngs::StdRng;
    use rand::{
        Rng,
        SeedableRng,
    };

    let mut rng = StdRng::seed_from_u64(seed);
    let mut samples = Vec::with_capacity(n);
    for _ in 0..n {
        let x = if rng.random::<f64>() < background {
            rng.random_range(window.0..window.1)
        } else {
            let r = (-2.0 * (1.0 - rng.random::<f64>()).ln()).sqrt();
            let angle = rng.random_range(0.0..std::f64::consts::TAU);
            mu + sigma * r * angle.cos()
        };
        assert!((window.0..=window.1).contains(&x));
        samples.push(x as f32);
    }
    samples
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recovers_gaussian_center_spread_and_background() {
        let (mu, sigma) = (1.25, 1.6);
        let window = (-12.0, 18.0);
        for (seed, background) in [0.0, 0.25, 0.5, 0.8].into_iter().enumerate() {
            let samples = synthetic_samples(30_000, mu, sigma, background, window, seed as u64);
            let result = fit_mixture(&samples, &ErrorStats::from_slice(&samples), window);
            let MzFitOutcome::Fitted(fit) = result else {
                panic!("background {background}: {result:?}");
            };
            assert!((fit.mu - mu).abs() < 0.12, "{fit:?}");
            assert!((fit.sigma - sigma).abs() < 0.12, "{fit:?}");
            assert!(
                (fit.background_fraction - background).abs() < 0.025,
                "{fit:?}"
            );
            assert_eq!(fit.n, samples.len());
            assert!(fit.converged, "{fit:?}");
            assert!(fit.iterations < MAX_ITERATIONS);
        }
    }

    /// Cutting the same errors at different windows must not move the fit.
    #[test]
    fn sigma_does_not_depend_on_the_window_that_cuts_it() {
        let (mu, sigma) = (-2.4, 8.0);
        let all = synthetic_samples(200_000, mu, sigma, 0.5, (-50.0, 50.0), 11);
        for half_width in [25.0, 30.0, 50.0] {
            let window = (-half_width, half_width);
            let cut: Vec<f32> = all
                .iter()
                .copied()
                .filter(|x| f64::from(x.abs()) <= half_width)
                .collect();
            let result = fit_mixture(&cut, &ErrorStats::from_slice(&cut), window);
            let MzFitOutcome::Fitted(fit) = result else {
                panic!("±{half_width}: {result:?}");
            };
            assert!((fit.sigma - sigma).abs() < 0.4, "±{half_width}: {fit:?}");
            assert!((fit.mu - mu).abs() < 0.3, "±{half_width}: {fit:?}");
        }
    }

    #[test]
    fn a_window_inside_three_sigma_is_reported_as_spanned() {
        let all = synthetic_samples(200_000, -2.4, 10.0, 0.5, (-60.0, 60.0), 12);
        let cut: Vec<f32> = all.into_iter().filter(|x| x.abs() <= 15.0).collect();
        let result = fit_mixture(&cut, &ErrorStats::from_slice(&cut), (-15.0, 15.0));
        let MzFitOutcome::Fallback {
            reason: MzFitFailure::GaussianSpansWindow,
            estimate: Some(fit),
            ..
        } = result
        else {
            panic!("{result:?}");
        };
        assert!((fit.mu + 2.4).abs() < 1.0, "{fit:?}");
    }

    /// Only one tail is inside the window: EM is slow and its sigma low.
    #[test]
    fn an_unfinished_fit_does_not_narrow_the_window() {
        let all = synthetic_samples(400_000, 18.0, 5.5, 0.0, (-40.0, 80.0), 13);
        let mut cut: Vec<f32> = all.into_iter().filter(|x| x.abs() <= 15.0).collect();
        cut.extend(synthetic_samples(
            cut.len(),
            0.0,
            1.0,
            1.0,
            (-15.0, 15.0),
            14,
        ));
        let result = fit_mixture(&cut, &ErrorStats::from_slice(&cut), (-15.0, 15.0));
        let MzFitOutcome::Fallback {
            reason: MzFitFailure::NotConverged,
            estimate: Some(fit),
            ..
        } = result
        else {
            panic!("{result:?}");
        };
        assert_eq!(fit.iterations, MAX_ITERATIONS);
    }

    #[test]
    fn rejects_too_few_samples_and_a_collapsed_core() {
        for (samples, expected) in [
            (&[1.0; MIN_SAMPLES - 1][..], MzFitFailure::TooFewSamples),
            (&[1.0; MIN_SAMPLES][..], MzFitFailure::CollapsedSigma),
        ] {
            let result = fit_mixture(samples, &ErrorStats::from_slice(samples), (-15.0, 15.0));
            assert_eq!(
                result,
                MzFitOutcome::fallback(expected, samples.len(), None)
            );
        }
    }

    #[test]
    fn uniform_background_falls_back() {
        let samples = synthetic_samples(20_000, 0.0, 1.0, 1.0, (-15.0, 15.0), 4);
        let result = fit_mixture(&samples, &ErrorStats::from_slice(&samples), (-15.0, 15.0));
        let MzFitOutcome::Fallback {
            reason,
            estimate: Some(_),
            ..
        } = result
        else {
            panic!("{result:?}");
        };
        assert!(
            matches!(
                reason,
                MzFitFailure::BackgroundDominated | MzFitFailure::NoEvidenceAgainstUniform
            ),
            "{reason:?}"
        );
    }
}
