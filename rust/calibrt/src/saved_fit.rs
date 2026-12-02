//! The fit a calibration file records alongside its snapshot. Written for
//! reports only: readers refit the snapshot.

/// A fitted RT path. See [`crate::CalibrationState::saved_fit`].
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct SavedFit {
    /// The curve's nodes, `[library_rt, observed_rt_seconds]`, sorted by
    /// library RT. The curve interpolates linearly between them and extrapolates
    /// the end segments.
    pub path: Vec<[f64; 2]>,
    /// One entry per measured path cell, sorted by library RT: normally one per
    /// grid column; a column holds more only when cells tie exactly on weight.
    pub ridge: Vec<SavedRidgeColumn>,
    /// One flag per snapshot point, in its order: whether that calibrant's
    /// residual fell within the interpolated ridge half-width.
    pub on_ridge: Vec<bool>,
}

/// One grid column's ridge measurement.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct SavedRidgeColumn {
    /// The path cell's centroid on the library axis.
    pub library_rt: f64,
    /// The grid column's `[low, high)` span on the library axis; the last
    /// column also holds `high` (the library RT maximum).
    pub library_rt_bounds: [f64; 2],
    /// Half-width of the ridge (FW@10%max) around the path cell, in seconds.
    pub half_width_seconds: f64,
    pub ridge_weight: f64,
    pub column_weight: f64,
}
