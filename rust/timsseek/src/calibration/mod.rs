//! Calibrant selection and calibration.
//!
//! [`CalibrantSearch`] walks a library (the main one, or `--calib-lib`) within
//! [`QueryBounds::broad`](crate::scoring::QueryBounds::broad). It gates the
//! library once (the range gate), visits slots in a stable hashed order, and keeps
//! the best [`CalibrantPick`]s, ranked by
//! [`calibrant_rank`](crate::scoring::rank::calibrant_rank), per fold (2) and RT
//! band (3). Bands use the calibration library's RT; each entry entering the
//! run-level set is linked to the main library's RT axis by [`RtLink`], the axis of
//! the RT fit. After each batch [`rt_calibration::RtCalibrator`] fits the kept
//! calibrants, one half per fold, and the search stops once the curve has settled.
//! Selection is decoy-blind.
//!
//! [`measure_calibrants`] reads the spectra at the calibrant apexes and returns
//! the [`Calibration`]: the RT curve, an m/z window per MS level, the mobility
//! window, and the MS2 intensity per count. [`Calibration::scoring`] is what the
//! library is then scored with.

mod convergence;
mod error_stats;
mod file;
mod gaussian_uniform;
mod intensity_scale;
mod link;
mod measure;
mod mobility;
mod mobility_peak;
mod mz;
mod selection;
mod table;
mod top_n;

pub use error_stats::ErrorStats;
pub use file::{
    CALIBRATION_FORMAT_VERSION,
    CalibratedLibrary,
    CalibratedRun,
    CalibrationFileError,
    SavedCalibration,
};
pub use gaussian_uniform::{
    GaussianUniform,
    GaussianUniformFailure,
};
pub use link::RtLink;
pub use measure::{
    Calibration,
    RtCalibration,
    ScoringCalibration,
    measure_calibrants,
};
pub use mobility::{
    MobilityCalibration,
    MobilityFit,
    MobilityModel,
};
pub use mz::{
    FailedMzFit,
    MzCalibration,
    MzErrorHistogram,
    MzFit,
    NotFitted,
    unobserved_mz,
};
pub use selection::{
    CalibrantInputs,
    CalibrantSearch,
    Calibrants,
};
pub use table::CalibrantTable;
pub use top_n::CalibrantPick;
pub(crate) use top_n::CalibrantSplitHasher;

/// Calibration configuration (`[calibration]`): every tunable parameter, with
/// defaults.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CalibrationConfig {
    pub n_calibrants: usize,
    pub grid_size: usize,
    /// Unused. Kept so that older configs still parse.
    pub mz_sigma: f32,
    /// Half-width in ppm of the m/z window of an MS level whose errors show no
    /// clear peak.
    #[serde(default = "default_fallback_mz_ppm")]
    pub fallback_mz_ppm: f64,
    pub mobility_sigma: f32,
    /// Unused. Kept so that older configs still parse.
    pub rt_sigma_factor: f32,
    /// No RT window is narrower than this on either side.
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
