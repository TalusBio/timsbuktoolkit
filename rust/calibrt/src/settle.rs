//! When to stop adding calibrants: once the curve is good and has settled.
//!
//! Every test reads the fit alone. Nothing here counts batches, calibrants or
//! library entries.

use crate::smooth::{
    NODES,
    NodeAxis,
    ScoredPoint,
    SmoothFit,
    WINDOW_SPREADS,
    sample,
};
use crate::{
    CalibRtError,
    CalibrationCurve,
    CalibrationState,
};

/// How many standard errors apart two estimates may be and still agree.
const AGREEMENT: f64 = 3.0;
/// Batches in a row that must pass: one look may pass by luck.
const PASSES_IN_A_ROW: u8 = 3;
/// Least share of the nodes where real calibrants outnumber noise.
const MIN_ON_CURVE: f64 = 0.9;
/// Halvings of the calibrant set, best scores first, that propose a start.
const START_HALVINGS: usize = 6;
/// The kernel's sum of squares over its sum, for the calibrants near a node.
const KERNEL_EFFECTIVE: f64 = std::f64::consts::SQRT_2;

/// Fits [`SmoothFit`]s from starts that a grid of this shape proposes.
#[derive(Debug, Clone, Copy)]
pub struct Smoother {
    bins: usize,
    lookback: usize,
}

impl Smoother {
    /// # Errors
    ///
    /// A shape no grid can have.
    pub fn new(bins: usize, lookback: usize) -> Result<Self, CalibRtError> {
        CalibrationState::deferred(bins, lookback)?;
        Ok(Self { bins, lookback })
    }

    /// Grid paths through the best-scoring calibrants, at several set sizes.
    fn paths<Id: Copy>(self, points: &[ScoredPoint<Id>]) -> Vec<CalibrationCurve> {
        let mut grid = CalibrationState::deferred(self.bins, self.lookback)
            .expect("`new` built a grid of this shape");
        let mut best_first = points.to_vec();
        best_first.sort_by(|a, b| b.score.total_cmp(&a.score));
        (0..START_HALVINGS)
            .map(|halving| best_first.len() >> halving)
            .filter(|&len| len >= NODES)
            .filter_map(|len| {
                let set = best_first[..len].iter().map(|p| (p.library, p.observed));
                grid.refit(self.bins, set).ok()?;
                grid.curve().cloned()
            })
            .collect()
    }
}

fn fit_from<Id: Copy>(
    points: &[ScoredPoint<Id>],
    axis: NodeAxis,
    run_seconds: f64,
    paths: &[CalibrationCurve],
    previous: Option<&SmoothFit<Id>>,
) -> Option<SmoothFit<Id>> {
    let previous = previous.map(|fit| std::array::from_fn(|node| fit.at(axis.at(node))));
    let starts = paths.iter().map(|path| sample(path, axis)).chain(previous);
    SmoothFit::new(points, axis, run_seconds, starts)
}

fn observed_span<Id>(points: &[ScoredPoint<Id>]) -> f64 {
    let low = points.iter().map(|p| p.observed).fold(f64::MAX, f64::min);
    let high = points.iter().map(|p| p.observed).fold(f64::MIN, f64::max);
    high - low
}

/// The union's fit after one batch.
struct Checkpoint<Id> {
    batch: usize,
    fit: SmoothFit<Id>,
}

/// What the stopping rule read off one batch's fits. Gaps are the largest over
/// curve and spread, in standard errors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Look {
    /// Share of the nodes where real calibrants outnumber noise on the curve.
    pub on_curve: f64,
    /// Whether the fit and both halves' rise everywhere. `false` when a half has
    /// no fit.
    pub rising: bool,
    /// Between the halves. `None` when one has no fit.
    pub halves_gap: Option<f64>,
    /// Whether both halves lie within the fit's window. `false` when one has no
    /// fit.
    pub same_ridge: bool,
    /// To the earlier fits, back to the newest one whose calibrants have since
    /// been mostly replaced. `None` when there is none that old.
    pub moved: Option<f64>,
}

impl Look {
    fn passes(&self) -> bool {
        let agrees = |gap: Option<f64>| gap.is_some_and(|gap| gap <= AGREEMENT);
        self.on_curve >= MIN_ON_CURVE
            && self.rising
            && self.same_ridge
            && agrees(self.halves_gap)
            && agrees(self.moved)
    }
}

/// Watches the fit as calibrants arrive.
pub struct Settling<Id> {
    smoother: Smoother,
    halves: [Option<SmoothFit<Id>>; 2],
    history: Vec<Checkpoint<Id>>,
    /// The calibrants last observed.
    seen: [Vec<ScoredPoint<Id>>; 2],
    /// Whether they gave the last fit in `history`.
    fitted: bool,
    look: Option<Look>,
    passes: u8,
}

impl<Id: Copy + PartialEq + Send + Sync> Settling<Id> {
    pub fn new(smoother: Smoother) -> Self {
        Self {
            smoother,
            halves: [None, None],
            history: Vec::new(),
            seen: [Vec::new(), Vec::new()],
            fitted: false,
            look: None,
            passes: 0,
        }
    }

    /// What the rule read off the last batch. `None` when its calibrants had not
    /// changed or gave no fit.
    pub fn look(&self) -> Option<Look> {
        self.look
    }

    /// Batches in a row that have passed.
    pub fn passes(&self) -> u8 {
        self.passes
    }

    pub fn latest(&self) -> Option<&SmoothFit<Id>> {
        self.history.last().map(|checkpoint| &checkpoint.fit)
    }

    /// The latest calibrants' fit, over the two halves chained. `None` without
    /// one, or when it does not rise.
    pub fn usable(&self) -> Option<&SmoothFit<Id>> {
        self.latest().filter(|fit| self.fitted && is_rising(fit))
    }

    /// Refits after `batch` on the calibrants kept so far, split into two
    /// independent `halves`. `entered` holds the batch each kept calibrant
    /// arrived in. `true` once the fit has been good and settled for
    /// several batches in a row.
    pub fn observe(
        &mut self,
        batch: usize,
        halves: [&[ScoredPoint<Id>]; 2],
        entered: &[usize],
    ) -> bool {
        self.look = None;
        // The same calibrants give the same fit, which is not another pass.
        if halves == [&self.seen[0][..], &self.seen[1][..]] {
            return false;
        }
        self.seen = halves.map(<[ScoredPoint<Id>]>::to_vec);
        self.look = self.look_at(batch, halves, entered);
        self.passes = if self.look.is_some_and(|look| look.passes()) {
            self.passes.saturating_add(1)
        } else {
            0
        };
        self.passes >= PASSES_IN_A_ROW
    }

    fn look_at(
        &mut self,
        batch: usize,
        halves: [&[ScoredPoint<Id>]; 2],
        entered: &[usize],
    ) -> Option<Look> {
        self.fitted = false;
        let union = halves.concat();
        let run_seconds = observed_span(&union);
        let paths = self.smoother.paths(&union);
        let axis = NodeAxis::spanning(&paths)?;
        let smoother = self.smoother;
        let latest = self.history.last().map(|checkpoint| &checkpoint.fit);
        let fit = std::thread::scope(|scope| {
            for (points, half) in halves.into_iter().zip(&mut self.halves) {
                // Its own paths and its own previous fit: a start shared with
                // the other half would make them agree on a wrong curve.
                scope.spawn(move || {
                    let paths = smoother.paths(points);
                    *half = fit_from(points, axis, run_seconds, &paths, half.as_ref());
                });
            }
            fit_from(&union, axis, run_seconds, &paths, latest)
        });
        let fit = fit?;
        let both = |holds: &dyn Fn(&SmoothFit<Id>) -> bool| {
            self.halves
                .iter()
                .all(|half| half.as_ref().is_some_and(holds))
        };
        let look = Look {
            on_curve: on_curve(&fit, run_seconds),
            rising: is_rising(&fit) && both(&is_rising),
            halves_gap: match &self.halves {
                [Some(a), Some(b)] => Some(halves_gap(a, b, &fit)),
                [None, _] | [_, None] => None,
            },
            same_ridge: both(&|half| is_same_ridge(half, &fit)),
            moved: self.moved(&fit, entered),
        };
        self.history.push(Checkpoint { batch, fit });
        self.fitted = true;
        Some(look)
    }

    /// The largest gap from `fit` to an earlier one, back to the newest one whose
    /// calibrants have since been mostly replaced.
    fn moved(&self, fit: &SmoothFit<Id>, entered: &[usize]) -> Option<f64> {
        let replaced = |batch: usize| {
            let newer = entered.iter().filter(|&&entry| entry > batch).count();
            2 * newer >= entered.len()
        };
        let oldest = self.history.iter().rposition(|c| replaced(c.batch))?;
        let gaps = self.history[oldest..]
            .iter()
            .map(|earlier| gap_to_earlier(fit, &earlier.fit));
        Some(largest(gaps))
    }
}

/// `NaN` if any is, so it agrees with nothing.
fn largest(gaps: impl Iterator<Item = f64>) -> f64 {
    gaps.fold(0.0, |largest, gap| {
        if gap > largest || gap.is_nan() {
            gap
        } else {
            largest
        }
    })
}

/// Share of the nodes where real calibrants outnumber noise on the curve.
fn on_curve<Id: Copy>(fit: &SmoothFit<Id>, run_seconds: f64) -> f64 {
    let peak = 1.0 / (fit.spread * std::f64::consts::TAU.sqrt());
    let drowned = fit
        .support
        .iter()
        .filter(|near| near.real * peak <= (near.all - near.real) / run_seconds)
        .count();
    (NODES - drowned) as f64 / NODES as f64
}

/// Later in the library is later in the run. A curve that is not rising follows
/// noise there.
fn is_rising<Id: Copy>(fit: &SmoothFit<Id>) -> bool {
    fit.curve.windows(2).all(|pair| pair[1] > pair[0])
}

fn standard_error(spread: f64, near: f64) -> f64 {
    spread / (KERNEL_EFFECTIVE * near.max(1e-3)).sqrt()
}

fn halves_gap<Id: Copy>(a: &SmoothFit<Id>, b: &SmoothFit<Id>, union: &SmoothFit<Id>) -> f64 {
    // Each half holds half the union's calibrants, so the difference of the two
    // has four times the union's variance.
    let curves = (0..NODES).map(|node| {
        let error = 2.0 * standard_error(union.spread, union.support[node].real);
        (a.curve[node] - b.curve[node]).abs() / error
    });
    let spread_error = union.spread * (2.0 / union.real.max(2.0)).sqrt();
    let spreads = (a.spread - b.spread).abs() / spread_error;
    largest(curves.chain(std::iter::once(spreads)))
}

/// The union bends more than a half, which has half its calibrants against the
/// same stiffness, so standard errors do not bound their gap. Another ridge is
/// outside the window.
fn is_same_ridge<Id: Copy>(half: &SmoothFit<Id>, union: &SmoothFit<Id>) -> bool {
    let window = WINDOW_SPREADS * union.spread;
    (0..NODES).all(|node| (half.curve[node] - union.curve[node]).abs() <= window)
}

fn gap_to_earlier<Id: Copy>(fit: &SmoothFit<Id>, earlier: &SmoothFit<Id>) -> f64 {
    let covered = (0..NODES).filter(|&node| earlier.covers(fit.axis.at(node)));
    let curves = covered.map(|node| {
        let error = std::f64::consts::SQRT_2 * standard_error(fit.spread, fit.support[node].real);
        (fit.curve[node] - earlier.at(fit.axis.at(node))).abs() / error
    });
    let spread_error = fit.spread / fit.real.max(2.0).sqrt();
    let spreads = (fit.spread - earlier.spread).abs() / spread_error;
    largest(curves.chain(std::iter::once(spreads)))
}

#[cfg(test)]
mod tests {
    use super::*;

    const KEPT_PER_HALF: usize = 1000;
    const BATCHES: usize = 60;

    /// Uniform in 0..1, from a counter.
    fn uniform(seed: usize) -> f64 {
        let mixed = (seed as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let mixed = (mixed ^ (mixed >> 31)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        (mixed >> 11) as f64 / (1u64 << 53) as f64
    }

    fn observed_at(library: f64) -> f64 {
        100.0 + 8.0 * library
    }

    /// Streams batches with `real` calibrants on a line among noise, keeping the
    /// best scores of each half as a search does. The batch that stopped it.
    fn stop_batch(real: usize) -> (Option<usize>, Settling<usize>) {
        let mut settling = Settling::new(Smoother::new(100, 30).unwrap());
        let mut halves: [Vec<(ScoredPoint<usize>, usize)>; 2] = [Vec::new(), Vec::new()];
        for batch in 1..=BATCHES {
            for i in 0..400 {
                let draw = |k: usize| uniform((batch * 400 + i) * 4 + k);
                let library = 100.0 * draw(0);
                let (observed, score) = if i < real {
                    (observed_at(library) + 20.0 * (draw(1) - 0.5), 0.6 + draw(2))
                } else {
                    (1000.0 * draw(1), draw(2))
                };
                let point = ScoredPoint {
                    calibrant: batch * 400 + i,
                    library,
                    observed,
                    score,
                };
                halves[i % 2].push((point, batch));
            }
            for half in &mut halves {
                half.sort_by(|a, b| b.0.score.total_cmp(&a.0.score));
                half.truncate(KEPT_PER_HALF);
            }
            let entered: Vec<usize> = halves.iter().flatten().map(|kept| kept.1).collect();
            let points = halves
                .each_ref()
                .map(|half| half.iter().map(|kept| kept.0).collect::<Vec<_>>());
            if settling.observe(batch, [&points[0], &points[1]], &entered) {
                return (Some(batch), settling);
            }
        }
        (None, settling)
    }

    #[test]
    fn a_settled_curve_stops_the_search_early_and_on_the_line() {
        let (batch, settling) = stop_batch(40);
        let batch = batch.expect("a clear line settles");
        assert!(batch < BATCHES / 2, "batch={batch}");
        let fit = settling.latest().unwrap();
        for library in [5.0, 50.0, 95.0] {
            let error = fit.at(library) - observed_at(library);
            assert!(error.abs() < 5.0, "library={library} error={error}");
        }
    }

    #[test]
    fn noise_never_stops_the_search() {
        assert_eq!(stop_batch(0).0, None);
    }

    /// Looking again at the same calibrants is not another pass, and losing them
    /// drops their curve.
    #[test]
    fn only_changed_calibrants_are_another_look() {
        let (_, mut settling) = stop_batch(40);
        let curve = settling.usable().map(SmoothFit::curve);
        assert!(curve.is_some());
        let seen = settling.seen.clone();
        assert!(!settling.observe(BATCHES, [&seen[0], &seen[1]], &[BATCHES]));
        assert_eq!(settling.usable().map(SmoothFit::curve), curve);
        assert!(!settling.observe(BATCHES + 1, [&[], &[]], &[]));
        assert_eq!(settling.usable().map(SmoothFit::curve), None);
    }

    /// A weak run after selection: `real` calibrants 77 s around a line. The rest of
    /// the 2,700 match by chance, mostly in the middle of the run, and score almost
    /// as well.
    fn weak_run(real: usize, seed: usize) -> Vec<ScoredPoint<usize>> {
        let point = |i: usize| {
            let draw = |k: usize| uniform((seed * 10_000 + i) * 5 + k);
            let normal = |k: usize| {
                let radius = (-2.0 * (1.0 - draw(k)).ln()).sqrt();
                radius * (std::f64::consts::TAU * draw(k + 1)).cos()
            };
            let (library, observed, lift) = if i < real {
                let library = 100.0 * draw(0);
                (library, 500.0 + 20.0 * library + 77.0 * normal(1), 0.6)
            } else {
                let observed = 1600.0 + 400.0 * normal(1);
                (100.0 * draw(0).sqrt(), observed.clamp(500.0, 2500.0), 0.0)
            };
            ScoredPoint {
                calibrant: i,
                library,
                observed,
                score: lift + normal(3),
            }
        };
        (0..2700).map(point).collect()
    }

    /// Both runs cross plateaus far from the end. In the first the spread stands
    /// still while the likelihood moves; in the second both barely move.
    #[test]
    fn weak_runs_are_fitted_past_their_plateaus() {
        let smoother = Smoother::new(100, 30).unwrap();
        for (real, seed) in [(300, 8), (200, 241)] {
            let points = weak_run(real, seed);
            let paths = smoother.paths(&points);
            let axis = NodeAxis::spanning(&paths).unwrap();
            let fit = fit_from(&points, axis, observed_span(&points), &paths, None).unwrap();
            let spread = fit.spread;
            assert!(
                (50.0..85.0).contains(&spread),
                "real={real} spread={spread}"
            );
            for library in [10.0, 50.0, 90.0] {
                let error = fit.at(library) - (500.0 + 20.0 * library);
                assert!(
                    error.abs() < 77.0,
                    "real={real} library={library} error={error}"
                );
            }
        }
    }
}
