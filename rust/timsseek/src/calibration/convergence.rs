//! The convergence stop: calibrant search ends early once the two folds'
//! curves agree with each other and with the curves of earlier checkpoints.

use tracing::info;

use super::CalibrationConfig;
use super::heaps::{
    CALIBRANT_HEAP_GROUPS,
    CalibrantPick,
    StratifiedCalibrantHeaps,
};
use crate::rt_calibration::{
    CalibRtError,
    CalibratedGrid,
    LibraryRT,
    RTCalibration,
    RidgeSummary,
};

const CURVE_SAMPLES: usize = 64;
const MAX_MEAN_CURVE_DELTA_FRACTION: f32 = 0.01;
const MAX_P95_CURVE_DELTA_FRACTION: f32 = 0.03;
const MAX_POINT_CURVE_DELTA_FRACTION: f32 = 0.10;
const MAX_RIDGE_WIDTH_FRACTION: f32 = 0.25;
const REQUIRED_CONVERGENCE_PASSES: u8 = 3;

struct CurveSummary {
    visited: usize,
    predictions: [f32; CURVE_SAMPLES],
    ridge_width_fraction: f32,
}

#[derive(Debug, Clone, Copy)]
struct CurveDistance {
    mean: f32,
    p95: f32,
    max: f32,
    compared: usize,
}

impl CurveDistance {
    fn between(left: &CurveSummary, right: &CurveSummary) -> Self {
        let mut errors = [0.0; CURVE_SAMPLES];
        let mut compared = 0;
        for (left, right) in left.predictions.iter().zip(right.predictions) {
            if left.is_finite() && right.is_finite() {
                errors[compared] = (left - right).abs();
                compared += 1;
            }
        }
        if compared == 0 {
            return Self {
                mean: f32::INFINITY,
                p95: f32::INFINITY,
                max: f32::INFINITY,
                compared: 0,
            };
        }
        let errors = &mut errors[..compared];
        errors.sort_unstable_by(f32::total_cmp);
        Self {
            mean: errors.iter().sum::<f32>() / compared as f32,
            p95: errors[((compared - 1) as f32 * 0.95).round() as usize],
            max: errors[compared - 1],
            compared,
        }
    }

    fn passes(self, acquisition_duration: f32) -> bool {
        self.compared >= CURVE_SAMPLES / 2
            && self.mean <= acquisition_duration * MAX_MEAN_CURVE_DELTA_FRACTION
            && self.p95 <= acquisition_duration * MAX_P95_CURVE_DELTA_FRACTION
            && self.max <= acquisition_duration * MAX_POINT_CURVE_DELTA_FRACTION
    }
}

/// Fold and union curves refit after each batch, and the union's history.
/// Curves are fit on each calibrant's linked (main-library) RT.
pub(super) struct Convergence {
    states: [CalibratedGrid; CALIBRANT_HEAP_GROUPS + 1],
    history: Vec<CurveSummary>,
    consecutive_passes: u8,
    library_rt_range: (f32, f32),
    acquisition_duration: f32,
    grid_size: usize,
}

impl Convergence {
    pub(super) fn new(
        config: &CalibrationConfig,
        library_rt_range: (f32, f32),
        acquisition_rt_range: (f64, f64),
    ) -> Result<Self, CalibRtError> {
        let states = [
            CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?,
            CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?,
            CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?,
        ];
        Ok(Self {
            states,
            history: Vec::new(),
            consecutive_passes: 0,
            library_rt_range,
            acquisition_duration: (acquisition_rt_range.1 - acquisition_rt_range.0) as f32,
            grid_size: config.grid_size,
        })
    }

    fn summarize<'a>(
        state: &mut CalibratedGrid,
        picks: impl Iterator<Item = &'a CalibrantPick> + Clone,
        visited: usize,
        library_rt_range: (f32, f32),
        acquisition_duration: f32,
        grid_size: usize,
    ) -> Option<CurveSummary> {
        state
            .refit(
                grid_size,
                picks.filter_map(|pick| {
                    pick.linked_rt
                        .map(|library_rt| (library_rt, f64::from(pick.apex_rt.0)))
                }),
            )
            .ok()?;
        let curve = state.curve()?;
        let predictions = sample_curve(curve, library_rt_range);
        let ridge = RidgeSummary::of(state.ridge_widths())?;
        let ridge_width_fraction = (2.0 * ridge.weighted_half_width as f32) / acquisition_duration;
        Some(CurveSummary {
            visited,
            predictions,
            ridge_width_fraction,
        })
    }

    fn closest(&self, target: usize) -> Option<&CurveSummary> {
        self.history
            .iter()
            .min_by_key(|checkpoint| checkpoint.visited.abs_diff(target))
    }

    /// Records the checkpoint after `visited` slots; `true` once the curves
    /// have passed [`REQUIRED_CONVERGENCE_PASSES`] checkpoints in a row.
    pub(super) fn observe(
        &mut self,
        heaps: &StratifiedCalibrantHeaps<Option<f64>>,
        visited: usize,
    ) -> bool {
        let range = self.library_rt_range;
        let duration = self.acquisition_duration;
        let grid_size = self.grid_size;
        let [state_a, state_b, state_union] = &mut self.states;
        let curves = Self::summarize(
            state_a,
            heaps.group_iter(0),
            visited,
            range,
            duration,
            grid_size,
        )
        .and_then(|a| {
            let b = Self::summarize(
                state_b,
                heaps.group_iter(1),
                visited,
                range,
                duration,
                grid_size,
            )?;
            Some((a, b))
        })
        .and_then(|(a, b)| {
            let union = Self::summarize(
                state_union,
                heaps.iter(),
                visited,
                range,
                duration,
                grid_size,
            )?;
            Some((a, b, union))
        });
        let Some((curve_a, curve_b, curve_union)) = curves else {
            self.consecutive_passes = 0;
            return false;
        };

        let cross_group = CurveDistance::between(&curve_a, &curve_b);
        let half = self.closest(visited / 2);
        let quarter = self.closest(visited / 4);
        let multiscale = half.zip(quarter).filter(|(half, quarter)| {
            half.visited != quarter.visited && half.visited != curve_union.visited
        });
        let passes = multiscale.is_some_and(|(half, quarter)| {
            cross_group.passes(duration)
                && CurveDistance::between(&curve_union, half).passes(duration)
                && CurveDistance::between(half, quarter).passes(duration)
                && curve_a.ridge_width_fraction <= MAX_RIDGE_WIDTH_FRACTION
                && curve_b.ridge_width_fraction <= MAX_RIDGE_WIDTH_FRACTION
                && curve_union.ridge_width_fraction <= MAX_RIDGE_WIDTH_FRACTION
        });

        self.history.push(curve_union);
        self.consecutive_passes = if passes {
            self.consecutive_passes.saturating_add(1)
        } else {
            0
        };
        if self.consecutive_passes < REQUIRED_CONVERGENCE_PASSES {
            return false;
        }
        info!(
            visited,
            mean_delta_seconds = cross_group.mean,
            p95_delta_seconds = cross_group.p95,
            max_delta_seconds = cross_group.max,
            "Phase 1 calibration converged"
        );
        true
    }
}

fn sample_curve(curve: &RTCalibration, library_rt_range: (f32, f32)) -> [f32; CURVE_SAMPLES] {
    std::array::from_fn(|index| {
        let fraction = index as f64 / (CURVE_SAMPLES - 1) as f64;
        let library_rt =
            library_rt_range.0 as f64 + fraction * (library_rt_range.1 - library_rt_range.0) as f64;
        curve
            .predict(LibraryRT(library_rt))
            .map(|observed| observed.0 as f32)
            .unwrap_or(f32::NAN)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve_summary(visited: usize, value: f32) -> CurveSummary {
        CurveSummary {
            visited,
            predictions: [value; CURVE_SAMPLES],
            ridge_width_fraction: 0.1,
        }
    }

    #[test]
    fn curve_distance_uses_classic_error_metrics() {
        let left = curve_summary(20, 10.0);
        let mut right = curve_summary(40, 11.0);
        right.predictions[CURVE_SAMPLES - 1] = 20.0;

        let distance = CurveDistance::between(&left, &right);
        assert_eq!(distance.compared, CURVE_SAMPLES);
        assert!((distance.mean - 1.140625).abs() < f32::EPSILON);
        assert_eq!(distance.p95, 1.0);
        assert_eq!(distance.max, 10.0);
    }

    #[test]
    fn curve_distance_requires_half_the_sampling_domain() {
        let left = curve_summary(20, 10.0);
        let mut right = curve_summary(40, f32::NAN);
        right.predictions[..CURVE_SAMPLES / 2 - 1].fill(10.0);

        assert!(!CurveDistance::between(&left, &right).passes(1_000.0));
    }
}
