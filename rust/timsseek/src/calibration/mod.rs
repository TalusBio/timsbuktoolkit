//! Calibrant selection and calibration.
//!
//! Calibrant search walks a library (the main one, or `--calib-lib`) within
//! [`QueryBounds::broad`](crate::scoring::QueryBounds::broad). Per slot the
//! seam yields three values: the pick (apex value and location, read by the
//! dump), the rank ([`calibrant_rank`](crate::scoring::rank::calibrant_rank)),
//! and the grid weight, [`calibrt::CALIBRANT_WEIGHT`] for every calibrant.
//!
//! [`CalibrantSearch`] gates the library once (the range gate), visits slots
//! in a stable hashed order, and keeps the best [`CalibrantPick`]s per fold (2)
//! and RT band (3). Bands and dashboard frames use the calibration library's
//! RT; each entry entering the run-level set is linked to the main library's
//! RT axis by [`RtLink`], and convergence, the fit and the ridge filter read
//! that linked RT. After each batch a borrowed observer sees the set and may
//! abort; then the convergence stop is checked. Selection is decoy-blind.
//!
//! [`calibrate`] reads the m/z windows from the calibrants' errors, rescores a
//! longer shortlist of candidates within them, and from the best of those fits the RT
//! curve on the linked RTs and measures mobility errors and MS2 intensity per
//! count, returning a [`CalibrationResult`](crate::rt_calibration::CalibrationResult).

mod convergence;
mod intensity_scale;
mod link;
mod measure;
mod selection;
mod top_n;

pub use link::RtLink;
pub use measure::calibrate;
pub use selection::{
    Aborted,
    CalibrantInputs,
    CalibrantSearch,
    CalibrantView,
    Calibrants,
};
pub use top_n::CalibrantPick;
pub(crate) use top_n::CalibrantSplitHasher;

/// Calibration configuration (`[calibration]`): every tunable parameter, with
/// defaults.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CalibrationConfig {
    pub n_calibrants: usize,
    pub grid_size: usize,
    /// Accepted for older configs. The m/z window is read from the errors.
    pub mz_sigma: f32,
    /// m/z extraction half-width, in ppm, of an MS level whose error
    /// distribution cannot be observed.
    #[serde(default = "default_fallback_mz_ppm")]
    pub fallback_mz_ppm: f64,
    pub mobility_sigma: f32,
    pub rt_sigma_factor: f32,
    pub min_rt_tolerance_minutes: f32,
    pub calibration_query_rt_window_minutes: f32,
    pub dp_lookback: usize,
}

/// Per-calibrant RT aggregation window of the m/z and mobility measurement.
/// Narrow enough to isolate the apex scan's neighborhood (roughly a handful of
/// cycles) while still averaging across peak width; wider admits neighbor-RT
/// contamination into the stats.
const DEFAULT_CALIBRATION_RT_WINDOW_SECONDS: f32 = 5.0;

const fn default_fallback_mz_ppm() -> f64 {
    15.0
}

impl Default for CalibrationConfig {
    fn default() -> Self {
        Self {
            n_calibrants: 2000,
            grid_size: 100,
            // Keep in sync with `timsseek_cli/assets/default_config.toml`
            // ([calibration]) -- that file carries the rationale for these
            // sigmas, and `config::tests::default_template_parses`
            // fails if the two drift apart.
            mz_sigma: 3.0,
            fallback_mz_ppm: default_fallback_mz_ppm(),
            mobility_sigma: 3.0,
            rt_sigma_factor: 3.0,
            min_rt_tolerance_minutes: 0.5,
            calibration_query_rt_window_minutes: DEFAULT_CALIBRATION_RT_WINDOW_SECONDS / 60.0,
            dp_lookback: 30,
        }
    }
}
