//! What calibrant search tells the RT fit after each batch, and what it logs.

use rt_calibration::{
    CalibrantColumns,
    CalibrantHalves,
    CurveStatus,
    PASSES_TO_SETTLE,
    RtCalibratorState,
};
use timsquery::models::FlatIdx;
use tracing::debug;

use super::top_n::StratifiedTopN;

/// The kept calibrants that have an RT on the main library's axis.
pub(super) fn linked_halves(kept: &StratifiedTopN<Option<f64>>) -> CalibrantHalves<FlatIdx> {
    let half = |group| {
        let mut columns = CalibrantColumns::default();
        for pick in kept.group_iter(group) {
            if let Some(library_rt) = pick.linked_rt {
                let score = f64::from(pick.rank.get());
                columns.push(pick.flat, library_rt, f64::from(pick.apex_rt.0), score);
            }
        }
        columns
    };
    CalibrantHalves {
        first: half(0),
        second: half(1),
    }
}

/// Rounded to three decimals, for the log.
fn readable(value: f64) -> f64 {
    (value * 1e3).round() / 1e3
}

/// Logs what the last batch, `visited` of the `total` library slots in, did to
/// the curve.
pub(super) fn log_batch(
    state: &RtCalibratorState<'_, FlatIdx>,
    status: CurveStatus,
    visited: usize,
    total: usize,
) {
    let batch = state.batch;
    let calibrants: usize = state.halves.iter().map(|h| h.calibrants().len()).sum();
    let (checks, passes) = match status {
        CurveStatus::Unchanged => {
            debug!(
                batch,
                visited, total, calibrants, "Phase 1 calibration: calibrants unchanged"
            );
            return;
        }
        CurveStatus::NoFit => {
            debug!(
                batch,
                visited, total, calibrants, "Phase 1 calibration: no fit"
            );
            return;
        }
        CurveStatus::Unsettled {
            checks,
            passes_in_a_row,
        } => (checks, passes_in_a_row),
        CurveStatus::Settled(checks) => (checks, PASSES_TO_SETTLE),
    };
    let fit = state.current().expect("a fit was checked");
    debug!(
        batch,
        visited,
        total,
        calibrants,
        real = readable(fit.real_total()),
        spread_seconds = readable(fit.spread_seconds()),
        on_curve = checks.on_curve,
        rising = checks.rising,
        same_ridge = checks.same_ridge,
        halves_gap = checks.halves_gap.map(readable),
        moved = checks.moved.map(readable),
        passes,
        loss = readable(fit.loss()),
        "Phase 1 calibration fit"
    );
}
