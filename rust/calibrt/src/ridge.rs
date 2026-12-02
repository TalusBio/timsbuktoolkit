//! Where calibrants sit relative to a fitted RT ridge.
use crate::{
    CalibRtError,
    CalibrationCurve,
    LibraryRT,
    RidgeMeasurement,
};

/// Where a calibrant sits relative to a fitted RT ridge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RidgePlacement {
    /// Within the interpolated ridge half-width, or no ridge was measured.
    Inside { residual_seconds: f64 },
    /// Further from the curve than the interpolated ridge half-width.
    Outside,
    /// The curve cannot predict this library RT.
    Unpredictable,
}

/// The one off-ridge predicate: Phase 2 drops `Outside` calibrants before
/// measuring residuals, and the saved file marks the same ones. The curve
/// extrapolates past its ends.
pub fn ridge_placement(
    curve: &CalibrationCurve,
    widths: &[RidgeMeasurement],
    library_rt: f64,
    observed_seconds: f64,
) -> RidgePlacement {
    let predicted = match curve.predict(LibraryRT(library_rt)) {
        Ok(rt) => rt.0,
        Err(CalibRtError::OutOfBounds(seconds)) => seconds,
        Err(_) => return RidgePlacement::Unpredictable,
    };
    let residual_seconds = observed_seconds - predicted;
    match ridge_half_width_interp(widths, library_rt) {
        Some(half_width) if residual_seconds.abs() > half_width => RidgePlacement::Outside,
        Some(_) | None => RidgePlacement::Inside { residual_seconds },
    }
}

/// Linearly interpolate the ridge half-width at a given library RT (seconds).
/// Endpoints clamp; empty input returns None.
pub fn ridge_half_width_interp(widths: &[RidgeMeasurement], library_rt_s: f64) -> Option<f64> {
    if widths.is_empty() {
        return None;
    }
    if library_rt_s <= widths[0].library.0 {
        return Some(widths[0].half_width);
    }
    if library_rt_s >= widths[widths.len() - 1].library.0 {
        return Some(widths[widths.len() - 1].half_width);
    }
    let pos = widths.partition_point(|m| m.library.0 < library_rt_s);
    if pos == 0 {
        return Some(widths[0].half_width);
    }
    let left = &widths[pos - 1];
    let right = &widths[pos];
    let t = (library_rt_s - left.library.0) / (right.library.0 - left.library.0).max(1e-9);
    Some(left.half_width + t * (right.half_width - left.half_width))
}
