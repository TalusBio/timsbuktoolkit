//! When to stop adding calibrants: once the curve is good and has settled.
//!
//! Every test reads the fit alone. Nothing here counts batches, calibrants or
//! library entries.

use std::collections::HashMap;
use std::hash::Hash;

use crate::estimate::{
    CurveEstimate,
    NODES,
    NodeAxis,
    ScoredPoint,
    WINDOW_SPREADS,
    sample,
};
use crate::start::{
    StartFinder,
    StartPath,
};
use crate::{
    NoCurve,
    RtCalibrationError,
    RtCurve,
};

/// How many standard errors apart two estimates may be and still agree.
const AGREEMENT: f64 = 3.0;
/// Batches in a row that must pass: one look may pass by luck.
pub const PASSES_TO_SETTLE: u8 = 3;
/// Least share of the nodes where real calibrants outnumber noise.
const MIN_ON_CURVE: f64 = 0.9;
/// Halvings of the calibrant set, best scores first, that propose a start.
const START_HALVINGS: usize = 6;
/// The kernel's sum of squares over its sum, for the calibrants near a node.
const KERNEL_EFFECTIVE: f64 = std::f64::consts::SQRT_2;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RtCalibratorConfig {
    /// Side of the grid that proposes starting curves.
    pub grid_bins: usize,
    /// How many grid nodes back a starting curve may jump.
    pub lookback: usize,
    /// No search window is narrower.
    pub min_half_width_seconds: f64,
}

/// Calibrants as columns of equal length. `Id` is the caller's handle to one:
/// the fit only hands it back.
#[derive(Debug, Clone, PartialEq)]
pub struct CalibrantColumns<Id> {
    id: Vec<Id>,
    library_rt: Vec<f64>,
    apex_seconds: Vec<f64>,
    score: Vec<f64>,
}

impl<Id> Default for CalibrantColumns<Id> {
    fn default() -> Self {
        Self {
            id: Vec::new(),
            library_rt: Vec::new(),
            apex_seconds: Vec::new(),
            score: Vec::new(),
        }
    }
}

impl<Id> CalibrantColumns<Id> {
    pub fn push(&mut self, id: Id, library_rt: f64, apex_seconds: f64, score: f64) {
        self.id.push(id);
        self.library_rt.push(library_rt);
        self.apex_seconds.push(apex_seconds);
        self.score.push(score);
    }

    pub fn len(&self) -> usize {
        self.id.len()
    }

    pub fn is_empty(&self) -> bool {
        self.id.is_empty()
    }

    pub fn id(&self) -> &[Id] {
        &self.id
    }

    pub fn library_rt(&self) -> &[f64] {
        &self.library_rt
    }

    pub fn apex_seconds(&self) -> &[f64] {
        &self.apex_seconds
    }

    pub fn score(&self) -> &[f64] {
        &self.score
    }
}

impl<Id: Copy> CalibrantColumns<Id> {
    fn points(&self) -> Vec<ScoredPoint<Id>> {
        (0..self.len())
            .map(|i| ScoredPoint {
                calibrant: self.id[i],
                library: self.library_rt[i],
                observed: self.apex_seconds[i],
                score: self.score[i],
            })
            .collect()
    }
}

/// Two independent sets of calibrants, which may differ in length. Each is also
/// fitted without the other, to check that they agree.
#[derive(Debug, Clone, PartialEq)]
pub struct CalibrantHalves<Id> {
    pub first: CalibrantColumns<Id>,
    pub second: CalibrantColumns<Id>,
}

/// One half of the calibrants last observed.
#[derive(Debug, Clone)]
pub struct Half<Id> {
    calibrants: CalibrantColumns<Id>,
    arrived_in: Vec<usize>,
    /// The last fit of this half alone, where the next one starts from.
    estimate: Option<CurveEstimate<Id>>,
}

impl<Id> Half<Id> {
    fn empty() -> Self {
        Self {
            calibrants: CalibrantColumns::default(),
            arrived_in: Vec::new(),
            estimate: None,
        }
    }

    pub fn calibrants(&self) -> &CalibrantColumns<Id> {
        &self.calibrants
    }

    /// The batch each calibrant was first kept in.
    pub fn arrived_in(&self) -> &[usize] {
        &self.arrived_in
    }
}

impl<Id: Copy + Eq + Hash> Half<Id> {
    /// Takes the calibrants kept after `batch`. One that was already here keeps
    /// its arrival.
    fn replace(&mut self, kept: &CalibrantColumns<Id>, batch: usize) {
        let known: HashMap<Id, usize> = std::iter::zip(
            self.calibrants.id.iter().copied(),
            self.arrived_in.iter().copied(),
        )
        .collect();
        self.arrived_in.clear();
        self.arrived_in
            .extend(kept.id.iter().map(|id| *known.get(id).unwrap_or(&batch)));
        self.calibrants.clone_from(kept);
        assert_eq!(self.arrived_in.len(), self.calibrants.len());
    }
}

/// The fit of both halves together after one batch.
#[derive(Debug, Clone)]
pub struct Checkpoint<Id> {
    batch: usize,
    estimate: CurveEstimate<Id>,
}

impl<Id> Checkpoint<Id> {
    pub fn batch(&self) -> usize {
        self.batch
    }

    pub fn estimate(&self) -> &CurveEstimate<Id> {
        &self.estimate
    }
}

/// What the stopping rule read off one batch's fits. Gaps are the largest over
/// curve and spread, in standard errors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Checks {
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

impl Checks {
    fn pass(&self) -> bool {
        let agrees = |gap: Option<f64>| gap.is_some_and(|gap| gap <= AGREEMENT);
        self.on_curve >= MIN_ON_CURVE
            && self.rising
            && self.same_ridge
            && agrees(self.halves_gap)
            && agrees(self.moved)
    }
}

/// What a batch did to the curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurveStatus {
    /// It kept the same calibrants, so nothing was fitted again.
    Unchanged,
    /// Its calibrants give no curve.
    NoFit,
    /// The curve may still move. `checks` tells which test failed, if one did:
    /// passing takes several batches in a row.
    Unsettled { checks: Checks, passes_in_a_row: u8 },
    /// More calibrants would not change the curve.
    Settled(Checks),
}

/// The accepted curve.
#[derive(Debug, Clone, PartialEq)]
pub struct CalibrantFit<Id> {
    pub curve: RtCurve,
    /// The calibrants more likely real than noise. Many others lie within the
    /// curve's window by chance.
    pub likely_real: Vec<Id>,
}

/// A read-only view of an [`RtCalibrator`].
#[derive(Debug)]
pub struct RtCalibratorState<'a, Id> {
    /// Batches observed so far.
    pub batch: usize,
    pub halves: &'a [Half<Id>; 2],
    /// The fits so far, oldest first. The last one is of the current calibrants
    /// only if [`Self::current`] gives it.
    pub history: &'a [Checkpoint<Id>],
    /// What the last batch did. `None` before the first.
    pub status: Option<CurveStatus>,
    fitted: bool,
}

impl<'a, Id> RtCalibratorState<'a, Id> {
    /// The estimate from the calibrants last observed.
    pub fn current(&self) -> Option<&'a CurveEstimate<Id>> {
        let latest = self.history.last()?;
        self.fitted.then_some(&latest.estimate)
    }
}

/// Fits the RT curve as calibrants arrive, and tells when it has settled.
///
/// ```
/// use rt_calibration::{CalibrantColumns, CalibrantHalves, CurveStatus, LibraryRT};
/// use rt_calibration::{RtCalibrator, RtCalibratorConfig};
///
/// let mut calibrator = RtCalibrator::new(RtCalibratorConfig {
///     grid_bins: 100,
///     lookback: 30,
///     min_half_width_seconds: 30.0,
/// })?;
/// let half = |offset: u32| {
///     let mut calibrants = CalibrantColumns::default();
///     for i in 0..200 {
///         let library_rt = f64::from(2 * i + offset);
///         calibrants.push(2 * i + offset, library_rt, 60.0 + 3.0 * library_rt, 1.0);
///     }
///     calibrants
/// };
/// let kept = CalibrantHalves { first: half(0), second: half(1) };
/// // One batch cannot show that the curve holds still.
/// assert!(matches!(calibrator.observe(&kept), CurveStatus::Unsettled { .. }));
/// let fit = calibrator.fit().expect("a clean line");
/// let window = fit.curve.window(LibraryRT(100.0)).expect("inside the curve");
/// assert!((window.center_seconds - 360.0).abs() < 1.0);
/// assert_eq!(window.half_width_seconds, 30.0);
/// # Ok::<(), rt_calibration::RtCalibrationError>(())
/// ```
pub struct RtCalibrator<Id> {
    config: RtCalibratorConfig,
    batch: usize,
    halves: [Half<Id>; 2],
    history: Vec<Checkpoint<Id>>,
    /// Whether the last of `history` is of the calibrants last observed.
    fitted: bool,
    passes_in_a_row: u8,
    status: Option<CurveStatus>,
}

impl<Id> RtCalibrator<Id> {
    /// # Errors
    ///
    /// A grid without bins, no lookback, or a minimum width that is negative or not finite.
    pub fn new(config: RtCalibratorConfig) -> Result<Self, RtCalibrationError> {
        if config.grid_bins == 0 {
            return Err(RtCalibrationError::EmptyGrid);
        }
        if config.lookback == 0 {
            return Err(RtCalibrationError::NoLookback);
        }
        let min = config.min_half_width_seconds;
        if !(min.is_finite() && min >= 0.0) {
            return Err(RtCalibrationError::MinHalfWidth(min));
        }
        Ok(Self {
            config,
            batch: 0,
            halves: [Half::empty(), Half::empty()],
            history: Vec::new(),
            fitted: false,
            passes_in_a_row: 0,
            status: None,
        })
    }

    pub fn state(&self) -> RtCalibratorState<'_, Id> {
        RtCalibratorState {
            batch: self.batch,
            halves: &self.halves,
            history: &self.history,
            status: self.status,
            fitted: self.fitted,
        }
    }
}

impl<Id: Copy + Eq + Hash + Send + Sync> RtCalibrator<Id> {
    /// Fits again after a batch. `kept` holds every calibrant kept so far.
    pub fn observe(&mut self, kept: &CalibrantHalves<Id>) -> CurveStatus {
        self.batch += 1;
        let [first, second] = &mut self.halves;
        // The same calibrants give the same fit, which is not another pass.
        let status = if kept.first == first.calibrants && kept.second == second.calibrants {
            CurveStatus::Unchanged
        } else {
            first.replace(&kept.first, self.batch);
            second.replace(&kept.second, self.batch);
            self.refit()
        };
        self.status = Some(status);
        status
    }

    /// The curve of the calibrants last observed, settled or not.
    ///
    /// # Errors
    ///
    /// Why there is none.
    pub fn fit(&self) -> Result<CalibrantFit<Id>, NoCurve> {
        let estimate = self.state().current().ok_or(NoCurve::NoFit)?;
        if !estimate.is_rising() {
            return Err(NoCurve::NotRising);
        }
        Ok(CalibrantFit {
            curve: estimate.curve(self.config.min_half_width_seconds),
            likely_real: estimate.likely_real().to_vec(),
        })
    }

    fn refit(&mut self) -> CurveStatus {
        let Some(checks) = self.checks() else {
            self.fitted = false;
            self.passes_in_a_row = 0;
            return CurveStatus::NoFit;
        };
        self.fitted = true;
        self.passes_in_a_row = if checks.pass() {
            self.passes_in_a_row.saturating_add(1)
        } else {
            0
        };
        if self.passes_in_a_row >= PASSES_TO_SETTLE {
            CurveStatus::Settled(checks)
        } else {
            CurveStatus::Unsettled {
                checks,
                passes_in_a_row: self.passes_in_a_row,
            }
        }
    }

    /// Fits both halves apart and together, adds the latter to the history and
    /// compares them. `None` without a fit.
    fn checks(&mut self) -> Option<Checks> {
        let config = self.config;
        let points = self.halves.each_ref().map(|half| half.calibrants.points());
        let union = points.concat();
        let run_seconds = observed_span(&union);
        let paths = starting_paths(config, &union);
        let axis = NodeAxis::spanning(&paths)?;
        let latest = self.history.last().map(|checkpoint| &checkpoint.estimate);
        let fit = std::thread::scope(|scope| {
            for (points, half) in points.iter().zip(&mut self.halves) {
                // Its own paths and its own previous fit: a start shared with
                // the other half would make them agree on a wrong curve.
                scope.spawn(move || {
                    let paths = starting_paths(config, points);
                    half.estimate =
                        fit_from(points, axis, run_seconds, &paths, half.estimate.as_ref());
                });
            }
            fit_from(&union, axis, run_seconds, &paths, latest)
        })?;
        let [first, second] = self.halves.each_ref().map(|half| half.estimate.as_ref());
        let both = |holds: &dyn Fn(&CurveEstimate<Id>) -> bool| {
            first.is_some_and(holds) && second.is_some_and(holds)
        };
        let checks = Checks {
            on_curve: on_curve(&fit, run_seconds),
            rising: fit.is_rising() && both(&CurveEstimate::is_rising),
            halves_gap: first
                .zip(second)
                .map(|(first, second)| halves_gap(first, second, &fit)),
            same_ridge: both(&|half| is_same_ridge(half, &fit)),
            moved: self.moved(&fit),
        };
        self.history.push(Checkpoint {
            batch: self.batch,
            estimate: fit,
        });
        Some(checks)
    }

    /// The largest gap from `fit` to an earlier one, back to the newest one whose
    /// calibrants have since been mostly replaced.
    fn moved(&self, fit: &CurveEstimate<Id>) -> Option<f64> {
        let arrivals = || self.halves.iter().flat_map(|half| &half.arrived_in);
        let n = arrivals().count();
        let replaced = |batch: usize| 2 * arrivals().filter(|&&b| b > batch).count() >= n;
        let oldest = self.history.iter().rposition(|c| replaced(c.batch))?;
        let gaps = self.history[oldest..]
            .iter()
            .map(|earlier| gap_to_earlier(fit, &earlier.estimate));
        Some(largest(gaps))
    }
}

/// Grid paths through the best-scoring calibrants, at several set sizes.
fn starting_paths<Id: Copy>(
    config: RtCalibratorConfig,
    points: &[ScoredPoint<Id>],
) -> Vec<StartPath> {
    let mut finder = StartFinder::new(config.grid_bins, config.lookback);
    let mut best_first = points.to_vec();
    best_first.sort_by(|a, b| b.score.total_cmp(&a.score));
    (0..START_HALVINGS)
        .map(|halving| best_first.len() >> halving)
        .filter(|&len| len >= NODES)
        .filter_map(|len| finder.path(best_first[..len].iter().map(|p| (p.library, p.observed))))
        .collect()
}

fn fit_from<Id: Copy>(
    points: &[ScoredPoint<Id>],
    axis: NodeAxis,
    run_seconds: f64,
    paths: &[StartPath],
    previous: Option<&CurveEstimate<Id>>,
) -> Option<CurveEstimate<Id>> {
    let previous = previous.map(|fit| std::array::from_fn(|node| fit.at(axis.at(node))));
    let starts = paths.iter().map(|path| sample(path, axis)).chain(previous);
    CurveEstimate::new(points, axis, run_seconds, starts)
}

fn observed_span<Id>(points: &[ScoredPoint<Id>]) -> f64 {
    let low = points.iter().map(|p| p.observed).fold(f64::MAX, f64::min);
    let high = points.iter().map(|p| p.observed).fold(f64::MIN, f64::max);
    high - low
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
fn on_curve<Id>(fit: &CurveEstimate<Id>, run_seconds: f64) -> f64 {
    let peak = 1.0 / (fit.spread_seconds * std::f64::consts::TAU.sqrt());
    let drowned = std::iter::zip(&fit.real_nearby, &fit.all_nearby)
        .filter(|&(real, all)| real * peak <= (all - real) / run_seconds)
        .count();
    (NODES - drowned) as f64 / NODES as f64
}

fn standard_error(spread: f64, near: f64) -> f64 {
    spread / (KERNEL_EFFECTIVE * near.max(1e-3)).sqrt()
}

fn halves_gap<Id>(a: &CurveEstimate<Id>, b: &CurveEstimate<Id>, union: &CurveEstimate<Id>) -> f64 {
    // Each half holds half the union's calibrants, so the difference of the two
    // has four times the union's variance.
    let curves = (0..NODES).map(|node| {
        let error = 2.0 * standard_error(union.spread_seconds, union.real_nearby[node]);
        (a.center_seconds[node] - b.center_seconds[node]).abs() / error
    });
    let spread_error = union.spread_seconds * (2.0 / union.real_total.max(2.0)).sqrt();
    let spreads = (a.spread_seconds - b.spread_seconds).abs() / spread_error;
    largest(curves.chain(std::iter::once(spreads)))
}

/// The union bends more than a half, which has half its calibrants against the
/// same stiffness, so standard errors do not bound their gap. Another ridge is
/// outside the window.
fn is_same_ridge<Id>(half: &CurveEstimate<Id>, union: &CurveEstimate<Id>) -> bool {
    let window = WINDOW_SPREADS * union.spread_seconds;
    std::iter::zip(&half.center_seconds, &union.center_seconds)
        .all(|(half, union)| (half - union).abs() <= window)
}

fn gap_to_earlier<Id>(fit: &CurveEstimate<Id>, earlier: &CurveEstimate<Id>) -> f64 {
    let covered = (0..NODES).filter(|&node| earlier.covers(fit.axis.at(node)));
    let curves = covered.map(|node| {
        let error =
            std::f64::consts::SQRT_2 * standard_error(fit.spread_seconds, fit.real_nearby[node]);
        (fit.center_seconds[node] - earlier.at(fit.axis.at(node))).abs() / error
    });
    let spread_error = fit.spread_seconds / fit.real_total.max(2.0).sqrt();
    let spreads = (fit.spread_seconds - earlier.spread_seconds).abs() / spread_error;
    largest(curves.chain(std::iter::once(spreads)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::LibraryRT;

    const KEPT_PER_HALF: usize = 1000;
    const BATCHES: usize = 60;
    const CONFIG: RtCalibratorConfig = RtCalibratorConfig {
        grid_bins: 100,
        lookback: 30,
        min_half_width_seconds: 0.0,
    };

    /// Uniform in 0..1, from a counter.
    fn uniform(seed: usize) -> f64 {
        let mixed = (seed as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let mixed = (mixed ^ (mixed >> 31)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        (mixed >> 11) as f64 / (1u64 << 53) as f64
    }

    fn observed_at(library: f64) -> f64 {
        100.0 + 8.0 * library
    }

    type Row = (usize, f64, f64, f64);

    fn columns(rows: &[Row]) -> CalibrantColumns<usize> {
        let mut columns = CalibrantColumns::default();
        for &(id, library, observed, score) in rows {
            columns.push(id, library, observed, score);
        }
        columns
    }

    fn center(fit: &CalibrantFit<usize>, library: f64) -> f64 {
        match fit.curve.window(LibraryRT(library)) {
            Ok(window) => window.center_seconds,
            Err(outside) => outside.window.center_seconds,
        }
    }

    /// Streams batches with `real` calibrants on a line among noise, keeping the
    /// best scores of each half as a search does. The batch that settled it.
    fn settled_batch(real: usize) -> (Option<usize>, RtCalibrator<usize>) {
        let mut calibrator = RtCalibrator::new(CONFIG).unwrap();
        let mut halves: [Vec<Row>; 2] = [Vec::new(), Vec::new()];
        for batch in 1..=BATCHES {
            for i in 0..400 {
                let draw = |k: usize| uniform((batch * 400 + i) * 4 + k);
                let library = 100.0 * draw(0);
                let (observed, score) = if i < real {
                    (observed_at(library) + 20.0 * (draw(1) - 0.5), 0.6 + draw(2))
                } else {
                    (1000.0 * draw(1), draw(2))
                };
                halves[i % 2].push((batch * 400 + i, library, observed, score));
            }
            for half in &mut halves {
                half.sort_by(|a, b| b.3.total_cmp(&a.3));
                half.truncate(KEPT_PER_HALF);
            }
            let kept = CalibrantHalves {
                first: columns(&halves[0]),
                second: columns(&halves[1]),
            };
            match calibrator.observe(&kept) {
                CurveStatus::Settled(_) => return (Some(batch), calibrator),
                CurveStatus::Unchanged
                | CurveStatus::NoFit
                | CurveStatus::Unsettled {
                    checks: _,
                    passes_in_a_row: _,
                } => {}
            }
        }
        (None, calibrator)
    }

    #[test]
    fn a_settled_curve_stops_the_search_early_and_on_the_line() {
        let (batch, calibrator) = settled_batch(40);
        let batch = batch.expect("a clear line settles");
        assert!(batch < BATCHES / 2, "batch={batch}");
        let fit = calibrator.fit().unwrap();
        for library in [5.0, 50.0, 95.0] {
            let error = center(&fit, library) - observed_at(library);
            assert!(error.abs() < 5.0, "library={library} error={error}");
        }
    }

    #[test]
    fn noise_never_settles() {
        assert_eq!(settled_batch(0).0, None);
    }

    /// Looking again at the same calibrants is not another pass, and losing them
    /// drops their curve.
    #[test]
    fn only_changed_calibrants_are_another_look() {
        let (batch, mut calibrator) = settled_batch(40);
        let batch = batch.unwrap();
        let fit = calibrator.fit().unwrap();
        let state = calibrator.state();
        assert_eq!(
            (state.batch, state.history.last().unwrap().batch()),
            (batch, batch)
        );
        let [first, second] = state.halves;
        // Some of the first batch is left, and nothing arrived later than now.
        for half in [first, second] {
            assert_eq!(half.arrived_in().len(), half.calibrants().len());
            assert_eq!(half.arrived_in().iter().max(), Some(&batch));
            for (id, arrived_in) in std::iter::zip(half.calibrants().id(), half.arrived_in()) {
                assert_eq!(id / 400, *arrived_in);
            }
        }
        let kept = CalibrantHalves {
            first: first.calibrants().clone(),
            second: second.calibrants().clone(),
        };
        assert_eq!(calibrator.observe(&kept), CurveStatus::Unchanged);
        assert_eq!(calibrator.fit(), Ok(fit));

        let none = CalibrantHalves {
            first: CalibrantColumns::default(),
            second: CalibrantColumns::default(),
        };
        assert_eq!(calibrator.observe(&none), CurveStatus::NoFit);
        assert_eq!(calibrator.fit(), Err(NoCurve::NoFit));
        assert!(calibrator.state().current().is_none());
        assert_eq!(calibrator.state().batch, batch + 2);
    }

    #[test]
    fn a_config_that_cannot_give_a_curve_is_refused() {
        let new = |config| RtCalibrator::<usize>::new(config).err();
        assert_eq!(new(CONFIG), None);
        let no_grid = RtCalibratorConfig {
            grid_bins: 0,
            ..CONFIG
        };
        assert_eq!(new(no_grid), Some(RtCalibrationError::EmptyGrid));
        let no_lookback = RtCalibratorConfig {
            lookback: 0,
            ..CONFIG
        };
        assert_eq!(new(no_lookback), Some(RtCalibrationError::NoLookback));
        let negative = RtCalibratorConfig {
            min_half_width_seconds: -1.0,
            ..CONFIG
        };
        assert_eq!(new(negative), Some(RtCalibrationError::MinHalfWidth(-1.0)));
    }

    /// A weak run after selection: `real` calibrants 77 s around a line. The rest of
    /// the 2,700 match by chance, mostly in the middle of the run, and score almost
    /// as well.
    fn weak_run(real: usize, seed: usize) -> CalibrantHalves<usize> {
        let row = |i: usize| {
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
            (i, library, observed, lift + normal(3))
        };
        let half = |from: usize| columns(&(from..2700).step_by(2).map(row).collect::<Vec<_>>());
        CalibrantHalves {
            first: half(0),
            second: half(1),
        }
    }

    /// Both runs cross plateaus far from the end. In the first the spread stands
    /// still while the likelihood moves; in the second both barely move.
    #[test]
    fn weak_runs_are_fitted_past_their_plateaus() {
        for (real, seed) in [(300, 8), (200, 241)] {
            let mut calibrator = RtCalibrator::new(CONFIG).unwrap();
            calibrator.observe(&weak_run(real, seed));
            let spread = calibrator.state().current().unwrap().spread_seconds();
            assert!(
                (50.0..85.0).contains(&spread),
                "real={real} spread={spread}"
            );
            let fit = calibrator.fit().unwrap();
            for library in [10.0, 50.0, 90.0] {
                let error = center(&fit, library) - (500.0 + 20.0 * library);
                assert!(
                    error.abs() < 77.0,
                    "real={real} library={library} error={error}"
                );
            }
        }
    }
}
