//! Retention-time family, set when the row is assembled: the library RT, the
//! calibrated RT (the center of the primary window) and the observed apex RT.

use timsseek_macros::ScoreBlock;

/// Stage: row assembly (library RT, primary window, pick).
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct Rt {
    pub library_rt: f32,
    #[feat(round, linear = false, optional)]
    pub calibrated_rt_seconds: f32,
    pub obs_rt_seconds: f32,
    /// `obs_rt_seconds` on the library's RT axis; NaN in a run without an RT
    /// curve.
    pub obs_library_rt: f32,
    #[feat(raw, abs, isna, linear = true)]
    pub calibrated_delta_rt: f32,
}

impl Rt {
    /// `calibrated_rt_seconds` is NaN when the primary window is the full run.
    #[must_use]
    pub fn new(
        library_rt: f32,
        calibrated_rt_seconds: f32,
        obs_rt_seconds: f32,
        obs_library_rt: f32,
    ) -> Self {
        Self {
            library_rt,
            calibrated_rt_seconds,
            obs_rt_seconds,
            obs_library_rt,
            calibrated_delta_rt: obs_rt_seconds - calibrated_rt_seconds,
        }
    }
}
