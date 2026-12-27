//! A stiff RT curve through scored calibrants, some of which are noise.
//!
//! Each calibrant is either real, scattered around one smooth curve with one
//! spread for the whole run, or noise, spread over observed RT as the
//! off-curve calibrants are. How likely it is to be real is learned from its
//! score, ranked among calibrants of similar library RT. Expectation
//! maximization alternates between those odds and the curve. The curve pays for
//! bending, so the well-supported middle of a run carries its sparse ends,
//! where noise would otherwise pull it flat.

use crate::RtCurve;
use crate::curve::is_rising;
use crate::start::StartPath;

/// Nodes of the curve, evenly spaced in library RT.
pub(crate) const NODES: usize = 40;
/// Weight of the squared second difference of the curve, in units of the spread.
const STIFFNESS: f64 = 3e4;
/// Library-RT kernel that counts the calibrants near a node, as a fraction of the curve's range.
const SUPPORT_BANDWIDTH: f64 = 0.06;
/// Half-width of the search window, in spreads.
pub(crate) const WINDOW_SPREADS: f64 = 3.0;
/// Bins of observed RT for the noise density.
const NOISE_BINS: usize = 20;
/// Iterations that compare starting curves, and the most that finish the best one.
const TRIAL_ITERATIONS: usize = 12;
const FINAL_ITERATIONS: usize = 1000;
/// A fit is done once an iteration changes its spread by less than this share
/// and its log likelihood by less than this much per calibrant. A weak fit
/// crosses long plateaus on its way, so looser values end it several times too wide.
const SPREAD_TOLERANCE: f64 = 1e-4;
const LIKELIHOOD_TOLERANCE: f64 = 1e-7;

/// One calibrant and the score that ranked it, as the fit sorts them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ScoredPoint<Id> {
    pub(crate) calibrant: Id,
    pub(crate) library: f64,
    pub(crate) observed: f64,
    pub(crate) score: f64,
}

/// The library-RT range a curve covers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct NodeAxis {
    low: f64,
    step: f64,
}

impl NodeAxis {
    /// `None` for an empty or non-finite range.
    fn new(low: f64, high: f64) -> Option<Self> {
        let step = (high - low) / (NODES - 1) as f64;
        (step.is_finite() && step > 0.0).then_some(Self { low, step })
    }

    pub(crate) fn at(self, node: usize) -> f64 {
        self.low + self.step * node as f64
    }

    /// The median ends of `starts`, so one stray path does not set the range.
    pub(crate) fn spanning(starts: &[StartPath]) -> Option<Self> {
        let median = |mut ends: Vec<f64>| {
            ends.sort_unstable_by(f64::total_cmp);
            let mid = ends.len() / 2;
            (ends.len() % 2 == 1)
                .then(|| ends[mid])
                .or_else(|| Some((ends.get(mid.checked_sub(1)?)? + ends[mid]) / 2.0))
        };
        let low = median(starts.iter().map(|path| path.library_ends().0).collect())?;
        let high = median(starts.iter().map(|path| path.library_ends().1).collect())?;
        Self::new(low, high)
    }

    fn covers(self, library: f64) -> bool {
        let margin = 0.02 * self.step * (NODES - 1) as f64;
        library >= self.low - margin && library <= self.at(NODES - 1) + margin
    }

    fn locate(self, library: f64) -> BetweenNodes {
        let position = ((library - self.low) / self.step).clamp(0.0, (NODES - 1) as f64);
        let left_node = (position as usize).min(NODES - 2);
        BetweenNodes {
            left_node,
            fraction_to_right: position - left_node as f64,
        }
    }
}

/// Where a library RT falls between two neighboring nodes of the curve.
///
/// ```text
/// node:   7 ─────●─────────────── 8
///                ▲
///            library RT
///
/// left_node = 7, fraction_to_right = 0.25
/// ```
#[derive(Debug, Clone, Copy)]
struct BetweenNodes {
    left_node: usize,
    fraction_to_right: f64,
}

/// A fit before it is accepted: it may still fall somewhere, or be unsettled.
/// Its columns hold one value per node.
#[derive(Debug, Clone)]
pub struct CurveEstimate<Id> {
    pub(crate) axis: NodeAxis,
    pub(crate) center_seconds: [f64; NODES],
    pub(crate) real_nearby: [f64; NODES],
    pub(crate) all_nearby: [f64; NODES],
    pub(crate) spread_seconds: f64,
    pub(crate) real_total: f64,
    likely_real: Vec<Id>,
    log_likelihood: f64,
    n_points: usize,
}

impl<Id> CurveEstimate<Id> {
    /// The library RT of each node, evenly spaced and rising.
    pub fn library_rt(&self) -> [f64; NODES] {
        std::array::from_fn(|node| self.axis.at(node))
    }

    /// The observed RT at each node.
    pub fn center_seconds(&self) -> &[f64] {
        &self.center_seconds
    }

    /// The expected number of real calibrants near each node. A calibrant counts
    /// less the further its library RT is.
    pub fn real_nearby(&self) -> &[f64] {
        &self.real_nearby
    }

    /// The number of calibrants near each node, counted the same way.
    pub fn all_nearby(&self) -> &[f64] {
        &self.all_nearby
    }

    /// Standard deviation of the real calibrants around the curve.
    pub fn spread_seconds(&self) -> f64 {
        self.spread_seconds
    }

    /// Expected number of real calibrants.
    pub fn real_total(&self) -> f64 {
        self.real_total
    }

    /// The calibrants more likely real than noise.
    pub fn likely_real(&self) -> &[Id] {
        &self.likely_real
    }

    /// Negative log likelihood per calibrant. Each batch changes the calibrants,
    /// so a lower value need not mean a better fit.
    pub fn loss(&self) -> f64 {
        -self.log_likelihood / self.n_points as f64
    }

    /// The observed RT at `library`; the end values outside the range.
    pub(crate) fn at(&self, library: f64) -> f64 {
        interpolate(&self.center_seconds, self.axis.locate(library))
    }

    pub(crate) fn covers(&self, library: f64) -> bool {
        library >= self.axis.low && library <= self.axis.at(NODES - 1)
    }

    /// Later in the library is later in the run. A curve that is not rising
    /// follows noise there.
    pub(crate) fn is_rising(&self) -> bool {
        is_rising(&self.center_seconds)
    }

    /// The curve with a window of [`WINDOW_SPREADS`] spreads on either side, or
    /// `min_half_width_seconds` if that is wider. The estimate must rise.
    pub(crate) fn curve(&self, min_half_width_seconds: f64) -> RtCurve {
        let half_width = (WINDOW_SPREADS * self.spread_seconds).max(min_half_width_seconds);
        RtCurve::new(
            self.library_rt().to_vec(),
            self.center_seconds.to_vec(),
            vec![half_width; NODES],
        )
        .expect("a finite, rising fit with a positive spread")
    }
}

impl<Id: Copy> CurveEstimate<Id> {
    /// Fits `points` from whichever start explains them best. `run_seconds` is
    /// the observed-RT span the spread is floored against. `None` with too few
    /// points on `axis`, or no start.
    pub(crate) fn new(
        points: &[ScoredPoint<Id>],
        axis: NodeAxis,
        run_seconds: f64,
        starts: impl Iterator<Item = [f64; NODES]>,
    ) -> Option<Self> {
        let calibrants = Calibrants::new(points, axis, run_seconds)?;
        let best = starts
            .map(|start| {
                let spread = calibrants.spread_of_best(&start);
                calibrants.maximize(start, spread, TRIAL_ITERATIONS)
            })
            .max_by(|a, b| a.log_likelihood.total_cmp(&b.log_likelihood))?;
        let fit = calibrants.maximize(best.center_seconds, best.spread_seconds, FINAL_ITERATIONS);
        fit.center_seconds
            .iter()
            .all(|rt| rt.is_finite())
            .then_some(fit)
    }
}

/// The path at the nodes of `axis`.
pub(crate) fn sample(path: &StartPath, axis: NodeAxis) -> [f64; NODES] {
    std::array::from_fn(|node| path.at(axis.at(node)))
}

fn interpolate(curve: &[f64; NODES], at: BetweenNodes) -> f64 {
    let (left, right) = (curve[at.left_node], curve[at.left_node + 1]);
    left + at.fraction_to_right * (right - left)
}

struct Calibrant<Id> {
    id: Id,
    library: f64,
    observed: f64,
    library_position: BetweenNodes,
    noise_bin: usize,
}

/// Points on the axis, best local score first.
struct Calibrants<Id> {
    points: Vec<Calibrant<Id>>,
    axis: NodeAxis,
    noise_bin_seconds: f64,
    spread_floor: f64,
}

impl<Id: Copy> Calibrants<Id> {
    fn new(points: &[ScoredPoint<Id>], axis: NodeAxis, run_seconds: f64) -> Option<Self> {
        let mut points: Vec<ScoredPoint<Id>> = points
            .iter()
            .filter(|p| axis.covers(p.library))
            .copied()
            .collect();
        if points.len() < NODES {
            return None;
        }
        points.sort_unstable_by(|a, b| a.library.total_cmp(&b.library));
        let low = points.iter().map(|p| p.observed).fold(f64::MAX, f64::min);
        let high = points.iter().map(|p| p.observed).fold(f64::MIN, f64::max);
        let noise_bin_seconds = (high - low) / NOISE_BINS as f64;
        if !(noise_bin_seconds > 0.0 && run_seconds > 0.0) {
            return None;
        }
        let reach = (points.len() / 20).max(10);
        let mut ranked: Vec<(f64, f64, usize)> = (0..points.len())
            .map(|i| {
                let near = &points[i.saturating_sub(reach)..(i + reach + 1).min(points.len())];
                let beaten = near.iter().filter(|p| p.score < points[i].score).count();
                (beaten as f64 / near.len() as f64, points[i].score, i)
            })
            .collect();
        ranked.sort_unstable_by(|a, b| {
            b.0.total_cmp(&a.0)
                .then(b.1.total_cmp(&a.1))
                .then(a.2.cmp(&b.2))
        });
        let points = ranked
            .into_iter()
            .map(|(_, _, i)| Calibrant {
                id: points[i].calibrant,
                library: points[i].library,
                observed: points[i].observed,
                library_position: axis.locate(points[i].library),
                noise_bin: (((points[i].observed - low) / noise_bin_seconds) as usize)
                    .min(NOISE_BINS - 1),
            })
            .collect();
        Some(Self {
            points,
            axis,
            noise_bin_seconds,
            spread_floor: run_seconds / 2000.0,
        })
    }

    /// Robust spread of the best-scoring fifth around `curve`.
    fn spread_of_best(&self, curve: &[f64; NODES]) -> f64 {
        let mut errors: Vec<f64> = self.points[..self.points.len().div_ceil(5)]
            .iter()
            .map(|p| (p.observed - interpolate(curve, p.library_position)).abs())
            .collect();
        let mid = errors.len() / 2;
        let (_, median, _) = errors.select_nth_unstable_by(mid, f64::total_cmp);
        1.4826 * *median + self.spread_floor
    }

    fn maximize(
        &self,
        mut curve: [f64; NODES],
        mut spread: f64,
        iterations: usize,
    ) -> CurveEstimate<Id> {
        let n = self.points.len();
        let mut prior: Vec<f64> = (0..n)
            .map(|i| 0.95 - 0.9 * i as f64 / (n - 1) as f64)
            .collect();
        let mut real = prior.clone();
        let mut log_likelihood = f64::NEG_INFINITY;
        for _ in 0..iterations {
            let noise = self.noise_density(&real);
            let previous_log_likelihood = log_likelihood;
            log_likelihood = 0.0;
            for ((p, real), prior) in self.points.iter().zip(&mut real).zip(&prior) {
                let z = (p.observed - interpolate(&curve, p.library_position)) / spread;
                let on_curve =
                    prior * (-0.5 * z * z).exp() / (spread * std::f64::consts::TAU.sqrt());
                let total = on_curve + (1.0 - prior) * noise[p.noise_bin] + 1e-300;
                *real = on_curve / total;
                log_likelihood += total.ln();
            }
            curve = self.stiff_curve(&real);
            let (mut squares, mut weight) = (0.0, 1e-300);
            for (p, real) in self.points.iter().zip(&real) {
                squares += real * (p.observed - interpolate(&curve, p.library_position)).powi(2);
                weight += real;
            }
            let previous_spread = spread;
            spread = (squares / weight).sqrt().max(self.spread_floor);
            update_prior(&real, &mut prior);
            let spread_is_still =
                (spread - previous_spread).abs() < SPREAD_TOLERANCE * previous_spread;
            let likelihood_is_still =
                (log_likelihood - previous_log_likelihood).abs() < LIKELIHOOD_TOLERANCE * n as f64;
            if spread_is_still && likelihood_is_still {
                break;
            }
        }
        let (real_nearby, all_nearby) = self.nearby(&real);
        CurveEstimate {
            axis: self.axis,
            center_seconds: curve,
            spread_seconds: spread,
            real_nearby,
            all_nearby,
            real_total: real.iter().sum(),
            likely_real: (self.points.iter().zip(&real))
                .filter_map(|(p, &real)| (real > 0.5).then_some(p.id))
                .collect(),
            log_likelihood,
            n_points: n,
        }
    }

    /// Density of the calibrants off the curve, per second of observed RT.
    fn noise_density(&self, real: &[f64]) -> [f64; NOISE_BINS] {
        let mut counts = [0.5; NOISE_BINS];
        for (p, real) in self.points.iter().zip(real) {
            counts[p.noise_bin] += 1.0 - real;
        }
        let smoothed: [f64; NOISE_BINS] = std::array::from_fn(|i| {
            0.25 * counts[i.saturating_sub(1)]
                + 0.5 * counts[i]
                + 0.25 * counts[(i + 1).min(NOISE_BINS - 1)]
        });
        let total: f64 = smoothed.iter().sum();
        smoothed.map(|count| count / total / self.noise_bin_seconds)
    }

    /// Least squares through the calibrants weighted by `real`, plus the bending
    /// penalty. The spread cancels, so it does not appear.
    fn stiff_curve(&self, real: &[f64]) -> [f64; NODES] {
        // Lower band of the normal matrix: `matrix[i][d]` is entry (i, i - d).
        let mut matrix = [[0.0; 3]; NODES];
        let mut rhs = [0.0; NODES];
        for (p, real) in self.points.iter().zip(real) {
            let BetweenNodes {
                left_node: node,
                fraction_to_right: right,
            } = p.library_position;
            let left = 1.0 - right;
            matrix[node][0] += real * left * left;
            matrix[node + 1][0] += real * right * right;
            matrix[node + 1][1] += real * left * right;
            rhs[node] += real * left * p.observed;
            rhs[node + 1] += real * right * p.observed;
        }
        const BEND: [f64; 3] = [1.0, -2.0, 1.0];
        for start in 0..NODES - 2 {
            for i in 0..3 {
                for d in 0..=i {
                    matrix[start + i][d] += STIFFNESS * BEND[i] * BEND[i - d];
                }
            }
        }
        for row in &mut matrix {
            row[0] += 1e-9;
        }
        solve_banded(&mut matrix, &mut rhs);
        rhs
    }

    /// The real calibrants and all calibrants near each node.
    fn nearby(&self, real: &[f64]) -> ([f64; NODES], [f64; NODES]) {
        let bandwidth = SUPPORT_BANDWIDTH * self.axis.step * (NODES - 1) as f64;
        let (mut real_nearby, mut all_nearby) = ([0.0; NODES], [0.0; NODES]);
        for node in 0..NODES {
            let center = self.axis.at(node);
            for (p, real) in self.points.iter().zip(real) {
                let weight = (-0.5 * ((p.library - center) / bandwidth).powi(2)).exp();
                real_nearby[node] += weight * real;
                all_nearby[node] += weight;
            }
        }
        (real_nearby, all_nearby)
    }
}

/// The odds of being real by score rank: a running mean that never rises as the
/// score falls.
fn update_prior(real: &[f64], prior: &mut [f64]) {
    let n = real.len();
    let reach = (n / 20).max(10);
    let mut cumulative = Vec::with_capacity(n + 1);
    cumulative.push(0.0);
    for real in real {
        cumulative.push(cumulative[cumulative.len() - 1] + real);
    }
    let mut lowest = f64::INFINITY;
    for (i, prior) in prior.iter_mut().enumerate() {
        let (from, to) = (i.saturating_sub(reach), (i + reach + 1).min(n));
        lowest = lowest.min((cumulative[to] - cumulative[from]) / (to - from) as f64);
        *prior = lowest.clamp(0.005, 0.995);
    }
}

/// Cholesky solve of a symmetric positive definite matrix with two bands below
/// the diagonal, in place.
fn solve_banded(matrix: &mut [[f64; 3]; NODES], rhs: &mut [f64; NODES]) {
    for i in 0..NODES {
        for d in (0..=2.min(i)).rev() {
            let j = i - d;
            let mut value = matrix[i][d];
            for k in i.saturating_sub(2)..j {
                value -= matrix[i][i - k] * matrix[j][j - k];
            }
            matrix[i][d] = if d == 0 {
                value.sqrt()
            } else {
                value / matrix[j][0]
            };
        }
    }
    for i in 0..NODES {
        for d in 1..=2.min(i) {
            rhs[i] -= matrix[i][d] * rhs[i - d];
        }
        rhs[i] /= matrix[i][0];
    }
    for i in (0..NODES).rev() {
        for d in 1..=2.min(NODES - 1 - i) {
            rhs[i] -= matrix[i + d][d] * rhs[i + d];
        }
        rhs[i] /= matrix[i][0];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Real calibrants on `observed = 100 + 5 * library`, plus noise that sits
    /// mid-run whatever its library RT.
    #[derive(Debug, Clone, Copy, PartialEq)]
    enum Kind {
        Real,
        Noise,
    }

    fn points(
        real_at: impl Fn(usize) -> f64,
        n_real: usize,
        n_noise: usize,
    ) -> Vec<ScoredPoint<Kind>> {
        let jitter = |i: usize| ((i * 7919) % 1000) as f64 / 1000.0 - 0.5;
        let real = (0..n_real).map(|i| {
            let library = real_at(i);
            ScoredPoint {
                calibrant: Kind::Real,
                library,
                observed: 100.0 + 5.0 * library + 10.0 * jitter(i),
                score: 10.0 + jitter(i + 13),
            }
        });
        let noise = (0..n_noise).map(|i| ScoredPoint {
            calibrant: Kind::Noise,
            library: 100.0 * (jitter(i + 5) + 0.5),
            observed: 350.0 + 200.0 * jitter(i * 31 + 7),
            score: 9.5 + jitter(i + 29),
        });
        real.chain(noise).collect()
    }

    fn fit(points: &[ScoredPoint<Kind>]) -> CurveEstimate<Kind> {
        let axis = NodeAxis::new(0.0, 100.0).unwrap();
        // A flat start: what a path through the noise looks like.
        CurveEstimate::new(points, axis, 500.0, std::iter::once([350.0; NODES])).unwrap()
    }

    #[test]
    fn sparse_ends_follow_the_middle_and_not_the_noise() {
        // Four in five real calibrants are in the middle of the run.
        let real_at = |i: usize| match i % 10 {
            0 => (i % 200) as f64 / 10.0,
            1 => 80.0 + (i % 200) as f64 / 10.0,
            _ => 20.0 + (i % 600) as f64 / 10.0,
        };
        let fit = fit(&points(real_at, 600, 900));
        for library in [2.0, 50.0, 98.0] {
            let error = fit.at(library) - (100.0 + 5.0 * library);
            assert!(error.abs() < 10.0, "library={library} error={error}");
        }
        assert!(fit.spread_seconds < 10.0, "spread={}", fit.spread_seconds);
        assert!(
            (fit.real_total - 600.0).abs() < 120.0,
            "real={}",
            fit.real_total
        );
        let kept = |kind| fit.likely_real.iter().filter(|&&k| k == kind).count();
        let (real, noise) = (kept(Kind::Real), kept(Kind::Noise));
        assert!(real > 500 && noise < 120, "real={real} noise={noise}");
    }

    #[test]
    fn too_few_points_give_no_fit() {
        let axis = NodeAxis::new(0.0, 100.0).unwrap();
        let few = points(|i| i as f64, NODES - 1, 0);
        assert!(CurveEstimate::new(&few, axis, 500.0, std::iter::once([350.0; NODES])).is_none());
    }

    #[test]
    fn banded_solve_matches_the_product() {
        let mut matrix = [[6.0, -2.0, 0.5]; NODES];
        let truth: [f64; NODES] = std::array::from_fn(|i| (i as f64).sin());
        let mut rhs = std::array::from_fn(|i| {
            let below = |d: usize| {
                if i >= d {
                    matrix[i][d] * truth[i - d]
                } else {
                    0.0
                }
            };
            let above = |d: usize| {
                if i + d < NODES {
                    matrix[i + d][d] * truth[i + d]
                } else {
                    0.0
                }
            };
            matrix[i][0] * truth[i] + below(1) + below(2) + above(1) + above(2)
        });
        solve_banded(&mut matrix, &mut rhs);
        for (got, want) in rhs.iter().zip(truth) {
            assert!((got - want).abs() < 1e-9);
        }
    }
}
