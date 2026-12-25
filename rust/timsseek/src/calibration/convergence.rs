//! The convergence stop: calibrant search ends early once the RT curve is good
//! and has settled. The tests are [`Settling`]'s; this feeds it the kept picks.

use std::collections::{
    HashMap,
    HashSet,
};

use calibrt::settle::{
    Settling,
    Smoother,
};
use calibrt::smooth::{
    ScoredPoint,
    SmoothCurve,
};
use timsquery::models::FlatIdx;
use tracing::{
    debug,
    info,
};

use super::CalibrationConfig;
use super::top_n::{
    CalibrantPick,
    StratifiedTopN,
};
use crate::rt_calibration::CalibRtError;

pub(super) struct Convergence {
    settling: Settling<FlatIdx>,
    /// The batch each kept calibrant arrived in.
    entered: HashMap<FlatIdx, usize>,
    batch: usize,
}

/// The smooth RT fit of a search's calibrants.
pub struct CalibrantFit {
    pub curve: SmoothCurve,
    /// The calibrants more likely real than noise. Many others lie within the
    /// curve's window by chance.
    pub likely_real: HashSet<FlatIdx>,
}

/// The picks with a linked RT, as the smooth fit reads them.
fn scored_points<'a>(picks: impl Iterator<Item = &'a CalibrantPick>) -> Vec<ScoredPoint<FlatIdx>> {
    picks
        .filter_map(|pick| {
            Some(ScoredPoint {
                calibrant: pick.flat,
                library: pick.linked_rt?,
                observed: f64::from(pick.apex_rt.0),
                score: f64::from(pick.rank.get()),
            })
        })
        .collect()
}

/// Rounded to three decimals, for the log.
fn readable(value: f64) -> f64 {
    (value * 1e3).round() / 1e3
}

impl Convergence {
    pub(super) fn new(config: &CalibrationConfig) -> Result<Self, CalibRtError> {
        let smoother = Smoother::new(config.grid_size, config.dp_lookback)?;
        Ok(Self {
            settling: Settling::new(smoother),
            entered: HashMap::new(),
            batch: 0,
        })
    }

    /// The fit of the calibrants last observed.
    pub(super) fn fit(&self) -> Option<CalibrantFit> {
        let fit = self.settling.usable()?;
        Some(CalibrantFit {
            curve: fit.curve(),
            likely_real: fit.likely_real.iter().copied().collect(),
        })
    }

    /// Records the calibrants kept after another batch, `visited` of the `total`
    /// library slots in; `true` once the search can stop.
    pub(super) fn observe(
        &mut self,
        heaps: &StratifiedTopN<Option<f64>>,
        visited: usize,
        total: usize,
    ) -> bool {
        self.batch += 1;
        self.entered = heaps
            .iter()
            .filter(|pick| pick.linked_rt.is_some())
            .map(|pick| {
                let batch = self.entered.get(&pick.flat).copied();
                (pick.flat, batch.unwrap_or(self.batch))
            })
            .collect();
        let entered: Vec<usize> = self.entered.values().copied().collect();
        let halves = [0, 1].map(|half| scored_points(heaps.group_iter(half)));
        let stop = self
            .settling
            .observe(self.batch, [&halves[0], &halves[1]], &entered);
        self.log_batch(visited, total, entered.len());
        if stop && let Some(fit) = self.settling.latest() {
            info!(
                visited,
                spread_seconds = fit.spread,
                real_calibrants = fit.real,
                "Phase 1 calibration converged"
            );
        }
        stop
    }

    fn log_batch(&self, visited: usize, total: usize, calibrants: usize) {
        let batch = self.batch;
        let (Some(look), Some(fit)) = (self.settling.look(), self.settling.latest()) else {
            debug!(
                batch,
                visited,
                total,
                calibrants,
                passes = self.settling.passes(),
                "Phase 1 calibration: calibrants unchanged, or no fit"
            );
            return;
        };
        debug!(
            batch,
            visited,
            total,
            calibrants,
            real = readable(fit.real),
            spread_seconds = readable(fit.spread),
            on_curve = look.on_curve,
            rising = look.rising,
            same_ridge = look.same_ridge,
            halves_gap = look.halves_gap.map(readable),
            moved = look.moved.map(readable),
            passes = self.settling.passes(),
            loss = readable(fit.loss()),
            "Phase 1 calibration fit"
        );
    }
}
