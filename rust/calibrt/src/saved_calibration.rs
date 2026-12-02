//! Saved calibration format: one wire tree per version, one conversion from
//! each into the in-memory [`SavedCalibration`], and file I/O.
//!
//! The `version` key decides the schema. A reader matches it to a
//! [`CalibrationVersion`] first and only then deserializes the rest with that
//! version's wire types, so a file cannot borrow fields from another version's
//! layout and an unknown version is a typed error. The v6 wire types are their
//! own: an in-memory type can change without changing what v6 accepts. Adding a
//! version means one wire tree, one [`CalibrationVersion`] variant, and one arm
//! in [`SavedCalibration::from_json_value`].
use crate::residuals_v6::{
    self,
    ResidualsV6,
};
use crate::{
    CalibrationSnapshot,
    CalibrationState,
    RtAxis,
};

/// The calibration format written by [`SavedCalibration::write`].
pub const CALIBRATION_FORMAT_VERSION: &str = CalibrationVersion::V6.tag();

/// Every calibration format a reader accepts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CalibrationVersion {
    /// One m/z tolerance for both levels, inside the residual block.
    V4,
    /// Separate MS1 and MS2 m/z tolerances. No fit record.
    V5,
    /// Strict layout throughout, plus the required `fit` record.
    V6,
}

impl CalibrationVersion {
    pub const fn tag(self) -> &'static str {
        match self {
            Self::V4 => "v4",
            Self::V5 => "v5",
            Self::V6 => "v6",
        }
    }

    fn parse(tag: &str) -> Option<Self> {
        match tag {
            "v4" => Some(Self::V4),
            "v5" => Some(Self::V5),
            "v6" => Some(Self::V6),
            _ => None,
        }
    }
}

impl std::fmt::Display for CalibrationVersion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.tag())
    }
}

/// Why a calibration file could not be read or written.
#[derive(Debug)]
pub enum CalibrationFileError {
    Io(std::io::Error),
    /// Not JSON, not a JSON object, or not serializable.
    Json(serde_json::Error),
    /// The object has no string `version` key.
    MissingVersion,
    /// A `version` no reader here knows.
    UnsupportedVersion(String),
    /// The body does not have the shape its `version` specifies.
    Shape {
        version: CalibrationVersion,
        source: serde_json::Error,
    },
    /// The body parses but contradicts itself.
    Inconsistent {
        version: CalibrationVersion,
        reason: String,
    },
}

impl std::fmt::Display for CalibrationFileError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Io(error) => write!(f, "calibration file I/O: {error}"),
            Self::Json(error) => write!(f, "calibration file is not a JSON object: {error}"),
            Self::MissingVersion => f.write_str("calibration file has no string \"version\""),
            Self::UnsupportedVersion(version) => write!(
                f,
                "Unsupported calibration version: {version} (expected v4, v5 or v6)"
            ),
            Self::Shape { version, source } => {
                write!(
                    f,
                    "calibration file does not match the {version} layout: {source}"
                )
            }
            Self::Inconsistent { version, reason } => {
                write!(f, "{version} calibration file is inconsistent: {reason}")
            }
        }
    }
}

impl std::error::Error for CalibrationFileError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            Self::Json(error) | Self::Shape { source: error, .. } => Some(error),
            Self::MissingVersion | Self::UnsupportedVersion(_) | Self::Inconsistent { .. } => None,
        }
    }
}

/// How a reader decodes a residual block. This crate owns the one strict v6
/// layout, [`ResidualsV6`]; the crate that measures residuals owns their
/// in-memory form and the lenient v4/v5 decoding.
pub trait ResidualCodec: Sized {
    /// The v4/v5 residual layout, decoded as leniently as those readers always
    /// did. [`Self::from_legacy`] normalizes it.
    type Legacy: serde::de::DeserializeOwned;

    fn from_legacy(legacy: Self::Legacy) -> Self;
    fn from_v6(wire: ResidualsV6) -> Self;
}

/// How a writer encodes its residual block. Separate from [`ResidualCodec`] so
/// a reader that drops residuals cannot write a file.
pub trait ResidualEncode {
    fn to_v6(&self) -> ResidualsV6;
}

/// Residuals a reader validates and then drops: v6 residuals must still parse
/// as [`ResidualsV6`]; v4/v5 ones are skipped, as their readers always allowed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnreadResiduals;

impl ResidualCodec for UnreadResiduals {
    type Legacy = serde::de::IgnoredAny;

    fn from_legacy(_: serde::de::IgnoredAny) -> Self {
        Self
    }

    fn from_v6(_: ResidualsV6) -> Self {
        Self
    }
}

/// A calibration file, in memory, whatever version it was read from.
///
/// The snapshot is the grid's own record and the authoritative record of the
/// fit: loaders recompute the curve and the ridge widths by refitting it, so no
/// search can use a curve that disagrees with the points that produced it. Both
/// it and the fit record are read-only; [`Self::write`] derives the fit from the
/// snapshot every time, so neither a caller nor a stale file can put a fit on
/// disk that its points do not produce.
///
/// `R` is the residual block a writer measures beyond the curve.
#[derive(Debug)]
pub struct SavedCalibration<R> {
    version: CalibrationVersion,
    pub rt_range_seconds: [f64; 2],
    /// Input-axis descriptor supplied by the library consumer. The fitter maps
    /// numerical library coordinates to observed seconds without interpreting units.
    pub library_rt_axis: RtAxis,
    calibration: CalibrationSnapshot,
    /// The uniform RT tolerance. Every writer has one -- it is what a query falls
    /// back to where the grid measured no ridge.
    pub rt_tolerance_minutes: f32,
    /// What a search measured beyond the curve. `None` for a writer that measures
    /// no residuals -- zeros there would read as "measured, and tight".
    pub residuals: Option<R>,
    pub n_scored: usize,
    fit: RecordedFit,
}

/// What a record holds about the fit of its snapshot.
#[derive(Debug, Clone, PartialEq)]
pub enum RecordedFit {
    /// Read from a version that predates the fit record (v4, v5).
    NotRecorded,
    /// The snapshot refits to this curve and ridge.
    Fitted(SavedFit),
    /// The snapshot does not refit to a curve: too few points, or none.
    NoCurve,
}

/// A fitted RT path. See [`crate::CalibrationState::saved_fit`].
#[derive(Debug, Clone, PartialEq)]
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
#[derive(Debug, Clone, PartialEq)]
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

/// Serde makes `Option` fields implicitly optional; going through a
/// `deserialize_with` makes the key required while still accepting `null`.
///
/// # Errors
///
/// Whatever `Option<T>`'s own deserialization returns.
pub(crate) fn required_nullable<'de, D, T>(deserializer: D) -> Result<Option<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: serde::Deserialize<'de>,
{
    <Option<T> as serde::Deserialize>::deserialize(deserializer)
}

/// The v4 and v5 body: v4 differs from v5 only inside the residual block, which
/// `L` reads. Lenient about unknown keys, as these readers always were.
#[derive(serde::Deserialize)]
struct FileLegacy<L> {
    rt_range_seconds: [f64; 2],
    library_rt_axis: RtAxis,
    calibration: CalibrationSnapshot,
    rt_tolerance_minutes: f32,
    // The path is named because a bare `default` would demand `L: Default`.
    #[serde(default = "Option::default")]
    residuals: Option<L>,
    n_scored: usize,
}

/// The v6 body. Every key is required (`residuals` may be `null`), no other key
/// is allowed, and every nested type is a v6 wire type with the same rules.
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct FileV6 {
    rt_range_seconds: [f64; 2],
    library_rt_axis: AxisV6,
    calibration: SnapshotV6,
    rt_tolerance_minutes: f32,
    #[serde(deserialize_with = "required_nullable")]
    residuals: Option<ResidualsV6>,
    n_scored: usize,
    fit: FitV6,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct SnapshotV6 {
    points: Vec<[f64; 3]>,
    grid_size: usize,
    lookback: usize,
}

/// Struct variants, not unit ones, so that `deny_unknown_fields` applies to each.
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum AxisV6 {
    Absent {},
    Seconds {},
    NormalizedIndex {
        #[serde(deserialize_with = "required_nullable")]
        scale: Option<String>,
    },
    Unspecified {},
}

/// `{"status": "fitted", "path", "ridge", "on_ridge"}`, or
/// `{"status": "no_curve"}` when the snapshot does not refit to a curve.
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
enum FitV6 {
    Fitted {
        path: Vec<[f64; 2]>,
        ridge: Vec<RidgeColumnV6>,
        on_ridge: Vec<bool>,
    },
    NoCurve {},
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct RidgeColumnV6 {
    library_rt: f64,
    library_rt_bounds: [f64; 2],
    half_width_seconds: f64,
    ridge_weight: f64,
    column_weight: f64,
}

/// The wire form [`SavedCalibration::write`] emits: `version` first, then the
/// current version's body.
#[derive(serde::Serialize)]
struct Tagged<'a, B> {
    version: &'static str,
    #[serde(flatten)]
    body: &'a B,
}

impl<R> SavedCalibration<R> {
    /// Assemble a record in the current version, with its fit derived from
    /// `calibration` exactly as a loader would refit it.
    pub fn new(
        rt_range_seconds: [f64; 2],
        calibration: CalibrationSnapshot,
        rt_tolerance_minutes: f32,
        residuals: Option<R>,
        n_scored: usize,
    ) -> Self {
        let fit = match derive_fit(&calibration) {
            Some(fit) => RecordedFit::Fitted(fit),
            None => RecordedFit::NoCurve,
        };
        Self {
            version: CalibrationVersion::V6,
            library_rt_axis: RtAxis::Unspecified,
            rt_range_seconds,
            calibration,
            rt_tolerance_minutes,
            residuals,
            n_scored,
            fit,
        }
    }

    pub fn with_library_rt_axis(mut self, axis: RtAxis) -> Self {
        self.library_rt_axis = axis;
        self
    }

    /// The format this was read from; [`CalibrationVersion::V6`] for a record
    /// built by [`Self::new`].
    pub fn version(&self) -> CalibrationVersion {
        self.version
    }

    pub fn calibration(&self) -> &CalibrationSnapshot {
        &self.calibration
    }

    /// The fit the file recorded, or the one [`Self::new`] derived.
    pub fn fit(&self) -> &RecordedFit {
        &self.fit
    }

    /// Number of calibrant points the curve was fit on.
    pub fn n_calibrants(&self) -> usize {
        self.calibration.points.len()
    }
}

impl<R: ResidualEncode> SavedCalibration<R> {
    /// Serialize in the current version, whatever version `self` was read from.
    /// The fit is re-derived from the snapshot, never copied from `self`.
    ///
    /// # Errors
    ///
    /// [`CalibrationFileError::Json`] if the residuals do not serialize.
    pub fn to_json_string(&self) -> Result<String, CalibrationFileError> {
        let body = FileV6 {
            rt_range_seconds: self.rt_range_seconds,
            library_rt_axis: AxisV6::from(&self.library_rt_axis),
            calibration: SnapshotV6 {
                points: self.calibration.points.clone(),
                grid_size: self.calibration.grid_size,
                lookback: self.calibration.lookback,
            },
            rt_tolerance_minutes: self.rt_tolerance_minutes,
            residuals: self.residuals.as_ref().map(ResidualEncode::to_v6),
            n_scored: self.n_scored,
            fit: FitV6::from(derive_fit(&self.calibration)),
        };
        let tagged = Tagged {
            version: CalibrationVersion::V6.tag(),
            body: &body,
        };
        serde_json::to_string_pretty(&tagged).map_err(CalibrationFileError::Json)
    }

    /// Serialize to `path` in the layout [`Self::read`] expects.
    ///
    /// # Errors
    ///
    /// Serialization or I/O failure.
    pub fn write(&self, path: &std::path::Path) -> Result<(), CalibrationFileError> {
        let json = self.to_json_string()?;
        std::fs::write(path, json).map_err(CalibrationFileError::Io)
    }
}

impl<R: ResidualCodec> SavedCalibration<R> {
    /// Parse a calibration file and check its provenance. The `Option<String>`
    /// is a reason to distrust the file, not an error: a calibration is only
    /// valid for the run it was fit on, and `raw_rt_range` -- the RT span of the
    /// run it is about to be used on -- is the one cheap way to catch the wrong
    /// file. `None` there means nothing verifies it, which also warns.
    ///
    /// # Errors
    ///
    /// I/O failure, or any [`Self::from_json_value`] error.
    pub fn read(
        path: &std::path::Path,
        raw_rt_range: Option<[f64; 2]>,
    ) -> Result<(Self, Option<String>), CalibrationFileError> {
        let json = std::fs::read_to_string(path).map_err(CalibrationFileError::Io)?;
        let saved = Self::from_json_str(&json)?;
        let warning = saved.provenance_warning(raw_rt_range);
        Ok((saved, warning))
    }

    /// # Errors
    ///
    /// Invalid JSON, or any [`Self::from_json_value`] error.
    pub fn from_json_str(json: &str) -> Result<Self, CalibrationFileError> {
        let value = serde_json::from_str(json).map_err(CalibrationFileError::Json)?;
        Self::from_json_value(value)
    }

    /// The one conversion from every supported version into the in-memory type.
    ///
    /// # Errors
    ///
    /// A missing or unknown version, a body that does not match its version's
    /// layout, or a v6 fit that contradicts its snapshot.
    pub fn from_json_value(value: serde_json::Value) -> Result<Self, CalibrationFileError> {
        let serde_json::Value::Object(mut object) = value else {
            return Err(CalibrationFileError::MissingVersion);
        };
        let version = match object.remove("version") {
            Some(serde_json::Value::String(tag)) => CalibrationVersion::parse(&tag)
                .ok_or(CalibrationFileError::UnsupportedVersion(tag))?,
            Some(_) | None => return Err(CalibrationFileError::MissingVersion),
        };
        let body = serde_json::Value::Object(object);
        let shape = |source| CalibrationFileError::Shape { version, source };
        match version {
            CalibrationVersion::V4 | CalibrationVersion::V5 => {
                let file: FileLegacy<R::Legacy> = serde_json::from_value(body).map_err(shape)?;
                Ok(Self {
                    version,
                    rt_range_seconds: file.rt_range_seconds,
                    library_rt_axis: file.library_rt_axis,
                    calibration: file.calibration,
                    rt_tolerance_minutes: file.rt_tolerance_minutes,
                    residuals: file.residuals.map(R::from_legacy),
                    n_scored: file.n_scored,
                    fit: RecordedFit::NotRecorded,
                })
            }
            CalibrationVersion::V6 => {
                check_arrays(&body).map_err(shape)?;
                let file: FileV6 = serde_json::from_value(body).map_err(shape)?;
                let calibration = CalibrationSnapshot {
                    points: file.calibration.points,
                    grid_size: file.calibration.grid_size,
                    lookback: file.calibration.lookback,
                };
                let fit = match file.fit {
                    FitV6::Fitted {
                        path,
                        ridge,
                        on_ridge,
                    } => {
                        let fit = saved_fit(path, ridge, on_ridge);
                        check_fit(&fit, &calibration, version)?;
                        RecordedFit::Fitted(fit)
                    }
                    FitV6::NoCurve {} => RecordedFit::NoCurve,
                };
                Ok(Self {
                    version,
                    rt_range_seconds: file.rt_range_seconds,
                    library_rt_axis: RtAxis::from(file.library_rt_axis),
                    calibration,
                    rt_tolerance_minutes: file.rt_tolerance_minutes,
                    residuals: file.residuals.map(R::from_v6),
                    n_scored: file.n_scored,
                    fit,
                })
            }
        }
    }

    fn provenance_warning(&self, raw_rt_range: Option<[f64; 2]>) -> Option<String> {
        let Some(raw) = raw_rt_range else {
            return Some(
                "No raw RT range to check the calibration against -- nothing verifies it was \
                 fit on this run"
                    .to_string(),
            );
        };
        let overlap_lo = self.rt_range_seconds[0].max(raw[0]);
        let overlap_hi = self.rt_range_seconds[1].min(raw[1]);
        let overlap = (overlap_hi - overlap_lo).max(0.0);
        let span = self.rt_range_seconds[1] - self.rt_range_seconds[0];
        if span <= 0.0 || overlap / span >= 0.5 {
            return None;
        }
        Some(format!(
            "Calibration RT range [{:.1}, {:.1}]s overlaps the raw file's [{:.1}, {:.1}]s by \
             {:.0}% -- it may have been fit on a different run",
            self.rt_range_seconds[0],
            self.rt_range_seconds[1],
            raw[0],
            raw[1],
            (overlap / span) * 100.0,
        ))
    }
}

/// Refit `snapshot` the way a loader does. `None` when it yields no curve.
fn derive_fit(snapshot: &CalibrationSnapshot) -> Option<SavedFit> {
    CalibrationState::from_snapshot(snapshot)
        .ok()
        .and_then(|state| state.saved_fit())
}

fn saved_fit(path: Vec<[f64; 2]>, ridge: Vec<RidgeColumnV6>, on_ridge: Vec<bool>) -> SavedFit {
    SavedFit {
        path,
        ridge: ridge
            .into_iter()
            .map(|column| SavedRidgeColumn {
                library_rt: column.library_rt,
                library_rt_bounds: column.library_rt_bounds,
                half_width_seconds: column.half_width_seconds,
                ridge_weight: column.ridge_weight,
                column_weight: column.column_weight,
            })
            .collect(),
        on_ridge,
    }
}

impl From<Option<SavedFit>> for FitV6 {
    fn from(fit: Option<SavedFit>) -> Self {
        let Some(SavedFit {
            path,
            ridge,
            on_ridge,
        }) = fit
        else {
            return Self::NoCurve {};
        };
        Self::Fitted {
            path,
            ridge: ridge
                .into_iter()
                .map(|column| RidgeColumnV6 {
                    library_rt: column.library_rt,
                    library_rt_bounds: column.library_rt_bounds,
                    half_width_seconds: column.half_width_seconds,
                    ridge_weight: column.ridge_weight,
                    column_weight: column.column_weight,
                })
                .collect(),
            on_ridge,
        }
    }
}

impl From<&RtAxis> for AxisV6 {
    fn from(axis: &RtAxis) -> Self {
        match axis {
            RtAxis::Absent => Self::Absent {},
            RtAxis::Seconds => Self::Seconds {},
            RtAxis::NormalizedIndex { scale } => Self::NormalizedIndex {
                scale: scale.clone(),
            },
            RtAxis::Unspecified => Self::Unspecified {},
        }
    }
}

impl From<AxisV6> for RtAxis {
    fn from(axis: AxisV6) -> Self {
        match axis {
            AxisV6::Absent {} => Self::Absent,
            AxisV6::Seconds {} => Self::Seconds,
            AxisV6::NormalizedIndex { scale } => Self::NormalizedIndex { scale },
            AxisV6::Unspecified {} => Self::Unspecified,
        }
    }
}

/// The structural checks a reader can make without refitting.
fn check_fit(
    fit: &SavedFit,
    snapshot: &CalibrationSnapshot,
    version: CalibrationVersion,
) -> Result<(), CalibrationFileError> {
    let inconsistent = |reason: String| CalibrationFileError::Inconsistent { version, reason };
    if fit.on_ridge.len() != snapshot.points.len() {
        return Err(inconsistent(format!(
            "fit.on_ridge has {} flags for {} calibration points",
            fit.on_ridge.len(),
            snapshot.points.len()
        )));
    }
    if fit.path.len() < 2 {
        return Err(inconsistent(format!(
            "a fitted path needs at least 2 nodes, got {}",
            fit.path.len()
        )));
    }
    Ok(())
}

/// Where a v6 body may hold a JSON array (`*` matches any key or index), besides
/// [`residuals_v6::ARRAY_PATHS`] under `residuals`.
const ARRAY_PATHS: &[&[&str]] = &[
    &["rt_range_seconds"],
    &["calibration", "points"],
    &["calibration", "points", "*"],
    &["fit", "path"],
    &["fit", "path", "*"],
    &["fit", "ridge"],
    &["fit", "ridge", "*", "library_rt_bounds"],
    &["fit", "on_ridge"],
];

/// Serde accepts a struct written as a positional array. v6 names every field,
/// so an array anywhere [`ARRAY_PATHS`] does not list is a shape error. One walk
/// over the whole tree covers every v6 struct, nested ones included.
fn check_arrays(body: &serde_json::Value) -> Result<(), serde_json::Error> {
    let allowed = |path: &[String]| {
        let residual = path.split_first().is_some_and(|(head, rest)| {
            head == "residuals"
                && residuals_v6::ARRAY_PATHS
                    .iter()
                    .any(|pattern| matches_at(pattern, rest))
        });
        residual || ARRAY_PATHS.iter().any(|pattern| matches_at(pattern, path))
    };
    let mut pending: Vec<(&serde_json::Value, Vec<String>)> = vec![(body, Vec::new())];
    while let Some((value, path)) = pending.pop() {
        match value {
            serde_json::Value::Array(items) => {
                if !allowed(&path) {
                    return Err(serde::de::Error::custom(format!(
                        "/{} is an array; v6 expects an object or a scalar there",
                        path.join("/")
                    )));
                }
                for (index, item) in items.iter().enumerate() {
                    let mut child = path.clone();
                    child.push(index.to_string());
                    pending.push((item, child));
                }
            }
            serde_json::Value::Object(map) => {
                for (key, item) in map {
                    let mut child = path.clone();
                    child.push(key.clone());
                    pending.push((item, child));
                }
            }
            serde_json::Value::Null
            | serde_json::Value::Bool(_)
            | serde_json::Value::Number(_)
            | serde_json::Value::String(_) => {}
        }
    }
    Ok(())
}

/// Whether `path` matches `pattern` segment for segment.
fn matches_at(pattern: &[&str], path: &[String]) -> bool {
    pattern.len() == path.len()
        && pattern
            .iter()
            .zip(path)
            .all(|(want, have)| *want == "*" || want == have)
}

#[cfg(test)]
mod tests {
    use super::*;

    type Opaque = SavedCalibration<UnreadResiduals>;

    /// Every fixture here writes `residuals: None`, so this is never called.
    impl ResidualEncode for UnreadResiduals {
        fn to_v6(&self) -> ResidualsV6 {
            unreachable!("calibrt tests write no residuals")
        }
    }

    fn fixture() -> serde_json::Value {
        serde_json::json!({
            "version": "v4",
            "rt_range_seconds": [0.0, 1200.0],
            "library_rt_axis": {"kind": "normalized_index", "scale": "anchors"},
            "calibration": {"points": [], "grid_size": 16, "lookback": 4},
            "rt_tolerance_minutes": 1.25,
            "n_scored": 0
        })
    }

    /// A line of calibrants plus two far outliers, so a v6 `fit` carries both
    /// on-ridge flags.
    fn fitted() -> Opaque {
        let line = (0..40).map(|i| [f64::from(i) * 10.0, 30.0 + f64::from(i) * 17.0, 1.0]);
        let points = line
            .chain([[50.0, 600.0, 1.0], [300.0, 40.0, 1.0]])
            .collect();
        let snapshot = CalibrationSnapshot {
            points,
            grid_size: 16,
            lookback: 4,
        };
        SavedCalibration::new([0.0, 1200.0], snapshot, 1.25, None, 7)
    }

    fn v6_json() -> serde_json::Value {
        serde_json::from_str(&fitted().to_json_string().unwrap()).unwrap()
    }

    fn assert_shape_error(json: serde_json::Value, what: &str) {
        match Opaque::from_json_value(json) {
            Err(CalibrationFileError::Shape { version, .. }) => {
                assert_eq!(version, CalibrationVersion::V6, "{what}");
            }
            other => panic!("{what}: {other:?}"),
        }
    }

    #[test]
    fn typed_axis_preserves_the_v4_wire_format() {
        let json = fixture();
        let saved = Opaque::from_json_value(json.clone()).unwrap();
        assert_eq!(saved.version(), CalibrationVersion::V4);
        assert_eq!(
            saved.library_rt_axis,
            RtAxis::NormalizedIndex {
                scale: Some("anchors".into())
            }
        );
        let written: serde_json::Value =
            serde_json::from_str(&saved.to_json_string().unwrap()).unwrap();
        assert_eq!(written["library_rt_axis"], json["library_rt_axis"]);
        assert_eq!(written["version"], "v6", "rewrites in the current version");
        assert_eq!(written["fit"]["status"], "no_curve", "no points, no curve");
    }

    #[test]
    fn every_axis_round_trips_through_v6() {
        for axis in [
            RtAxis::Absent,
            RtAxis::Seconds,
            RtAxis::NormalizedIndex { scale: None },
            RtAxis::NormalizedIndex {
                scale: Some("anchors".into()),
            },
            RtAxis::Unspecified,
        ] {
            let saved = fitted().with_library_rt_axis(axis.clone());
            let read = Opaque::from_json_str(&saved.to_json_string().unwrap()).unwrap();
            assert_eq!(read.library_rt_axis, axis);
        }
    }

    #[test]
    fn a_v5_file_loads_without_a_fit_record() {
        let mut json = fixture();
        json["version"] = serde_json::json!("v5");
        json["legacy_extra"] = serde_json::json!(1);
        let saved = Opaque::from_json_value(json).unwrap();
        assert_eq!(saved.version(), CalibrationVersion::V5);
        assert_eq!(saved.fit(), &RecordedFit::NotRecorded);
    }

    #[test]
    fn a_v6_file_round_trips() {
        let original = fitted();
        let RecordedFit::Fitted(fit) = original.fit() else {
            panic!("the fixture fits a curve: {:?}", original.fit());
        };
        assert_eq!(fit.on_ridge.len(), 42);
        assert_eq!(fit.on_ridge[40..], [false, false], "outliers");
        assert!(fit.on_ridge[..40].iter().all(|&on| on), "the line itself");

        let json = original.to_json_string().unwrap();
        let read = Opaque::from_json_str(&json).unwrap();
        assert_eq!(read.version(), CalibrationVersion::V6);
        assert_eq!(read.fit(), original.fit());
        assert_eq!(read.calibration().points, original.calibration().points);
        assert_eq!(read.n_scored, original.n_scored);
        assert_eq!(read.to_json_string().unwrap(), json, "byte-stable rewrite");
    }

    /// Coordinates survive a write and a read bit for bit; without serde_json's
    /// `float_roundtrip` the parser may land one ulp away.
    #[test]
    fn coordinates_round_trip_exactly() {
        let value = 123.456_789_012_345_67_f64;
        let mut saved = fitted();
        saved.calibration.points[0] = [value, value + 1.0, 1.0];
        let read = Opaque::from_json_str(&saved.to_json_string().unwrap()).unwrap();
        assert_eq!(read.calibration().points[0][0].to_bits(), value.to_bits());
        assert_eq!(
            read.calibration().points[0][1].to_bits(),
            (value + 1.0).to_bits()
        );
    }

    /// A file's recorded fit is never copied back out: an edited (stale) one is
    /// replaced by what the snapshot refits to.
    #[test]
    fn writing_a_loaded_record_regenerates_its_fit() {
        let mut json = v6_json();
        let original = json["fit"].clone();
        json["fit"]["on_ridge"][0] = serde_json::json!(false);
        json["fit"]["path"][0][1] = serde_json::json!(-1.0);
        let read = Opaque::from_json_value(json).unwrap();
        assert_ne!(read.fit(), fitted().fit(), "the stale record was read");
        let rewritten: serde_json::Value =
            serde_json::from_str(&read.to_json_string().unwrap()).unwrap();
        assert_eq!(rewritten["fit"], original);
    }

    #[test]
    fn a_v6_file_without_a_curve_says_so() {
        let saved = Opaque::new(
            [0.0, 1200.0],
            CalibrationSnapshot {
                points: Vec::new(),
                grid_size: 16,
                lookback: 4,
            },
            1.25,
            None,
            0,
        );
        assert_eq!(saved.fit(), &RecordedFit::NoCurve);
        let json: serde_json::Value =
            serde_json::from_str(&saved.to_json_string().unwrap()).unwrap();
        assert_eq!(json["fit"], serde_json::json!({"status": "no_curve"}));
        assert_eq!(json["residuals"], serde_json::Value::Null, "present, null");
    }

    #[test]
    fn unknown_and_missing_versions_are_typed_errors() {
        for (version, expected) in [("v3", "v3"), ("v7", "v7"), ("6", "6")] {
            let mut json = fixture();
            json["version"] = serde_json::json!(version);
            match Opaque::from_json_value(json) {
                Err(CalibrationFileError::UnsupportedVersion(tag)) => assert_eq!(tag, expected),
                other => panic!("{version}: {other:?}"),
            }
        }
        // Checked before any other key, so a body of another shape still names
        // the version as the problem.
        let error =
            Opaque::from_json_str(r#"{"rt_range_seconds":[0,1200],"version":"v3"}"#).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("Unsupported calibration version: v3"),
            "{error}"
        );
        let mut json = fixture();
        json.as_object_mut().unwrap().remove("version");
        assert!(matches!(
            Opaque::from_json_value(json),
            Err(CalibrationFileError::MissingVersion)
        ));
    }

    #[test]
    fn a_v6_file_must_have_the_v6_shape() {
        for key in ["fit", "residuals", "n_scored", "library_rt_axis"] {
            let mut json = v6_json();
            json.as_object_mut().unwrap().remove(key);
            assert_shape_error(json, &format!("missing {key}"));
        }
        let mut json = v6_json();
        json["fit"].as_object_mut().unwrap().remove("on_ridge");
        assert_shape_error(json, "missing fit.on_ridge");

        // Unknown keys anywhere in the v6 tree.
        let mut json = v6_json();
        json["unexpected"] = serde_json::json!(1);
        assert_shape_error(json, "top-level extra key");
        let mut json = v6_json();
        json["calibration"]["extra"] = serde_json::json!(1);
        assert_shape_error(json, "snapshot extra key");
        let mut json = v6_json();
        json["library_rt_axis"]["extra"] = serde_json::json!(1);
        assert_shape_error(json, "axis extra key");
        let mut json = v6_json();
        json["library_rt_axis"] = serde_json::json!({"kind": "seconds", "scale": "x"});
        assert_shape_error(json, "unit axis with a payload");
        let mut json = v6_json();
        json["fit"]["ridge"][0]["extra"] = serde_json::json!(1);
        assert_shape_error(json, "ridge column extra key");
        let mut json = v6_json();
        json["fit"]["extra"] = serde_json::json!(1);
        assert_shape_error(json, "fitted extra key");
        let mut json = v6_json();
        json["fit"] = serde_json::json!({"status": "no_curve", "path": []});
        assert_shape_error(json, "no_curve with a path");

        let mut json = v6_json();
        json["residuals"] = serde_json::json!({"anything": 1});
        assert_shape_error(json, "residuals not in the v6 layout");

        let mut json = v6_json();
        json["fit"]["on_ridge"].as_array_mut().unwrap().pop();
        assert!(matches!(
            Opaque::from_json_value(json),
            Err(CalibrationFileError::Inconsistent { .. })
        ));
        // A v5 body labelled v6 is not a v6 file.
        let mut json = fixture();
        json["version"] = serde_json::json!("v6");
        assert_shape_error(json, "v5 body labelled v6");
    }

    /// Serde reads a struct from a positional array; v6 refuses that for every
    /// named struct, while the arrays v6 does define still parse.
    #[test]
    fn v6_structs_must_be_json_objects() {
        assert!(Opaque::from_json_value(v6_json()).is_ok());
        let mut json = v6_json();
        let snapshot = json["calibration"].clone();
        json["calibration"] = serde_json::json!([snapshot["points"], 16, 4]);
        assert_shape_error(json, "positional snapshot");
        let mut json = v6_json();
        let column = json["fit"]["ridge"][0].clone();
        // In declaration order, so only the array form itself is wrong.
        let fields = [
            "library_rt",
            "library_rt_bounds",
            "half_width_seconds",
            "ridge_weight",
            "column_weight",
        ];
        json["fit"]["ridge"][0] = fields.iter().map(|field| column[field].clone()).collect();
        assert_shape_error(json, "positional ridge column");
    }

    #[test]
    fn malformed_axis_is_rejected_at_deserialization() {
        for axis in [
            serde_json::json!({"kind": "unknown"}),
            serde_json::json!({"kind": "normalized_index", "scale": 42}),
        ] {
            let mut json = fixture();
            json["library_rt_axis"] = axis;
            assert!(matches!(
                Opaque::from_json_value(json),
                Err(CalibrationFileError::Shape { .. })
            ));
        }
    }
}
