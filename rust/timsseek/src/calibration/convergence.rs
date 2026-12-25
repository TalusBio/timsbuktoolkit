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
use tracing::info;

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

    /// Records the calibrants kept after another batch; `true` once the search
    /// can stop.
    pub(super) fn observe(&mut self, heaps: &StratifiedTopN<Option<f64>>, visited: usize) -> bool {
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
}
