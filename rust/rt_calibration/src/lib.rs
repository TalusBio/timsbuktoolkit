#![doc = include_str!("../README.md")]
//! [`RtCalibrator`] watches the calibrants a search keeps and says when their
//! curve has settled. Its [`RtCurve`] gives the [`RtWindow`] to search.
//!
//! ```text
//! kept calibrants ─▶ grid paths ─▶ stiff curve, real or noise ─▶ settled? ─▶ RtCurve
//!   (two halves)      (starts)       (estimate)                  (calibrator)
//! ```

mod calibrator;
mod curve;
mod estimate;
mod grid;
mod path;
mod start;
mod types;

pub use calibrator::{
    CalibrantColumns,
    CalibrantFit,
    CalibrantHalves,
    Checkpoint,
    Checks,
    CurveStatus,
    Half,
    PASSES_TO_SETTLE,
    RtCalibrator,
    RtCalibratorConfig,
    RtCalibratorState,
};
pub use curve::{
    NoCurve,
    OutsideCurve,
    RtCurve,
    RtFit,
    RtWindow,
};
pub use estimate::CurveEstimate;
pub use types::{
    LibraryRT,
    ObservedRTSeconds,
    RtAxis,
};

#[derive(Debug, Clone, PartialEq)]
pub enum RtCalibrationError {
    /// The grid that proposes starting curves has no cells.
    EmptyGrid,
    /// Starting curves cannot step from one grid node to another.
    NoLookback,
    /// The least half-width of a window is negative or not finite.
    MinHalfWidth(f64),
    /// No fit gives such a curve; the text says why.
    InvalidCurve(&'static str),
}

impl std::fmt::Display for RtCalibrationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptyGrid => f.write_str("the retention time grid needs at least one bin"),
            Self::NoLookback => {
                f.write_str("a starting curve must look back at least one grid node")
            }
            Self::MinHalfWidth(seconds) => {
                write!(f, "a retention time window cannot be {seconds} s wide")
            }
            Self::InvalidCurve(why) => write!(f, "invalid retention time curve: {why}"),
        }
    }
}

impl std::error::Error for RtCalibrationError {}

/// A weighted position in the library and observed RT plane.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
struct Point {
    library: f64,
    observed: f64,
    weight: f64,
}
