//! The m/z window of each MS level, set from the calibrants' peak errors.

use rand::rngs::StdRng;
use rand::{
    Rng,
    SeedableRng,
};
use serde::Serialize;
use timsquery::Tolerance;
use timsquery::models::aggregators::spectrum_agg::MsLevel;
use timsquery::models::tolerance::MzTolerance;

use super::error_stats::ErrorStats;
use super::gaussian_uniform::{
    GaussianUniform,
    GaussianUniformFailure,
    fit_mixture,
};

const MZ_SAMPLES_PER_CALIBRANT: usize = 128;
const MZ_SAMPLES_PER_RUN: usize = 100_000;

/// The m/z errors measured at one MS level and the window they give.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MzCalibration {
    pub fit: MzFit,
    /// Of single peaks, a bounded sample per calibrant and per run.
    pub errors: ErrorStats,
    pub histogram: MzErrorHistogram,
}

/// How a window was set.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum MzFit {
    /// From a Gaussian over a uniform background.
    GaussianUniform {
        window: MzTolerance,
        estimate: GaussianUniform,
    },
    /// No fit gave one, so it is a fixed width inside the searched window.
    Fallback {
        window: MzTolerance,
        tried: FailedMzFit,
    },
    /// The searched window, which no fit applies to.
    Configured {
        window: MzTolerance,
        reason: NotFitted,
    },
}

/// A method that gave no window, and why.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum FailedMzFit {
    GaussianUniform {
        failure: GaussianUniformFailure,
        n: usize,
        estimate: Option<GaussianUniform>,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum NotFitted {
    /// Its width in ppm varies with m/z.
    AbsoluteTolerance,
    /// Empty or not finite.
    InvalidWindow,
}

impl MzFit {
    pub fn window(&self) -> MzTolerance {
        match *self {
            Self::GaussianUniform {
                window,
                estimate: _,
            }
            | Self::Fallback { window, tried: _ }
            | Self::Configured { window, reason: _ } => window,
        }
    }
}

impl MzCalibration {
    /// Sets the window from errors measured within `searched`. Errors without a
    /// clear peak give ± `fallback_ppm`, or `searched` if that is narrower.
    pub(crate) fn from_errors(
        level: MsLevel,
        ppm: &[f32],
        searched: MzTolerance,
        fallback_ppm: f64,
    ) -> Self {
        let errors = ErrorStats::from_slice(ppm);
        let calibration = Self {
            fit: fit_window(ppm, &errors, searched, fallback_ppm),
            errors,
            histogram: MzErrorHistogram::from_samples(ppm, searched),
        };
        if let MzFit::Fallback { window, tried } = calibration.fit {
            let FailedMzFit::GaussianUniform {
                failure,
                n,
                estimate: _,
            } = tried;
            tracing::warn!(
                ?level,
                ?failure,
                n,
                ?window,
                "no m/z window could be set from the errors, using a fixed one: {failure}\n{}",
                calibration.histogram.sketch()
            );
        }
        calibration
    }
}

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

fn fit_window(
    samples: &[f32],
    stats: &ErrorStats,
    searched: MzTolerance,
    fallback_ppm: f64,
) -> MzFit {
    let configured = |reason| MzFit::Configured {
        window: searched,
        reason,
    };
    let MzTolerance::Ppm((left, right)) = searched else {
        return configured(NotFitted::AbsoluteTolerance);
    };
    let (lo, hi) = (-left, right);
    let width = hi - lo;
    if !width.is_finite() || width <= 0.0 {
        return configured(NotFitted::InvalidWindow);
    }
    let fallback = |failure, n, estimate| MzFit::Fallback {
        window: unobserved_level(searched, fallback_ppm),
        tried: FailedMzFit::GaussianUniform {
            failure,
            n,
            estimate,
        },
    };
    // Index windows use f32 m/z endpoints, which can admit peaks just outside
    // the searched ppm bounds. Keep those in the stats and histogram only.
    let in_window = |x: &f32| (lo..=hi).contains(&f64::from(*x));
    let inside: Vec<f32> = samples.iter().copied().filter(in_window).collect();
    let outcome = if inside.len() == samples.len() {
        fit_mixture(samples, stats, (lo, hi))
    } else {
        fit_mixture(&inside, &ErrorStats::from_slice(&inside), (lo, hi))
    };
    let estimate = match outcome {
        Ok(estimate) => estimate,
        Err((failure, estimate)) => return fallback(failure, inside.len(), estimate),
    };
    if !(lo..=hi).contains(&estimate.mu) {
        let failure = GaussianUniformFailure::WindowDoesNotOverlap;
        return fallback(failure, estimate.n, Some(estimate));
    }
    match signal_window(&inside, (lo, hi), estimate.mu) {
        Some(bounds) => MzFit::GaussianUniform {
            window: MzTolerance::Ppm(bounds),
            estimate,
        },
        None => {
            let failure = GaussianUniformFailure::BackgroundDominated;
            fallback(failure, estimate.n, Some(estimate))
        }
    }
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

/// Uniform signed ppm bins. The final bin includes its upper edge.
#[derive(Debug, Clone, PartialEq, Serialize)]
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calibration::gaussian_uniform::synthetic_samples;

    fn from_errors(ppm: &[f32], searched: MzTolerance, fallback_ppm: f64) -> MzCalibration {
        MzCalibration::from_errors(MsLevel::Ms1, ppm, searched, fallback_ppm)
    }

    #[test]
    fn a_clear_peak_sets_the_window_and_too_few_errors_the_fallback() {
        let searched = MzTolerance::Ppm((20.0, 25.0));
        let samples = synthetic_samples(1024, -1.0, 1.5, 0.35, (-20.0, 25.0), 6);
        let measured = from_errors(&samples, searched, 18.0);
        let MzFit::GaussianUniform { window, estimate } = measured.fit else {
            panic!("{measured:?}");
        };
        let MzTolerance::Ppm((left, right)) = window else {
            panic!("{window:?}");
        };
        assert!(left > 0.0 && left < 20.0 && right > 0.0 && right < 25.0);
        assert_eq!(estimate.n, samples.len());
        assert_eq!(measured.errors.n, samples.len());
        let histogram = &measured.histogram;
        assert_eq!(histogram.counts.iter().sum::<u32>(), samples.len() as u32);
        assert_eq!((histogram.start_ppm, histogram.bin_width_ppm), (-20.0, 1.0));

        let unmeasured = from_errors(&[], searched, 18.0);
        let fallback = MzFit::Fallback {
            window: MzTolerance::Ppm((18.0, 18.0)),
            tried: FailedMzFit::GaussianUniform {
                failure: GaussianUniformFailure::TooFewSamples,
                n: 0,
                estimate: None,
            },
        };
        assert_eq!(unmeasured.fit, fallback);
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
            from_errors(&samples, absolute, 15.0).fit,
            MzFit::Configured {
                window: absolute,
                reason: NotFitted::AbsoluteTolerance,
            }
        );

        let broad = MzTolerance::Ppm((10.0, 15.0));
        let mut with_rounded_edges = samples.clone();
        with_rounded_edges.extend([-10.001, 15.001]);
        let fit = from_errors(&with_rounded_edges, broad, 15.0).fit;
        assert!(matches!(fit, MzFit::GaussianUniform { .. }), "{fit:?}");
        assert_eq!(fit, from_errors(&samples, broad, 15.0).fit);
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
