//! Saved calibration format: one wire struct per version, one conversion from
//! each into the in-memory [`SavedCalibration`], and file I/O.
//!
//! The `version` key decides the schema. A reader matches it to a
//! [`CalibrationVersion`] first and only then deserializes the rest with that
//! version's struct, so a file cannot borrow fields from another version's
//! layout and an unknown version is a typed error. Adding a version means one
//! wire struct, one [`CalibrationVersion`] variant, and one arm in
//! [`SavedCalibration::from_json_value`].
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
    /// v5 plus the required `fit` record.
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

/// A calibration file, in memory, whatever version it was read from.
///
/// `calibration` is the grid's own snapshot and the authoritative record of the
/// fit: loaders recompute the curve and the ridge widths by refitting it, so no
/// search can use a curve that disagrees with the points that produced it.
/// `fit` is the derived copy of that refit that v6 files carry for readers that
/// only draw or audit it; the writer derives it from the snapshot, never from a
/// caller.
///
/// `R` is the residual block a writer measures beyond the curve. This crate does
/// not interpret it; a reader that has no use for it can leave it opaque.
#[derive(Debug)]
pub struct SavedCalibration<R = serde_json::Value> {
    /// The format this was read from; [`CalibrationVersion::V6`] for one built
    /// by [`Self::new`].
    pub version: CalibrationVersion,
    pub rt_range_seconds: [f64; 2],
    /// Input-axis descriptor supplied by the library consumer. The fitter maps
    /// numerical library coordinates to observed seconds without interpreting units.
    pub library_rt_axis: RtAxis,
    pub calibration: CalibrationSnapshot,
    /// The uniform RT tolerance. Every writer has one -- it is what a query falls
    /// back to where the grid measured no ridge.
    pub rt_tolerance_minutes: f32,
    /// What a search measured beyond the curve. `None` for a writer that measures
    /// no residuals -- zeros there would read as "measured, and tight".
    pub residuals: Option<R>,
    pub n_scored: usize,
    pub fit: RecordedFit,
}

/// What a file records about the fit of its snapshot.
#[derive(Debug, Clone, PartialEq)]
pub enum RecordedFit {
    /// The file's version predates the fit record (v4, v5).
    NotRecorded,
    /// The snapshot refits to this curve and ridge.
    Fitted(SavedFit),
    /// The snapshot does not refit to a curve: too few points, or none.
    NoCurve,
}

/// A fitted RT path in file form. See [`crate::CalibrationState::saved_fit`].
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SavedFit {
    /// The curve's nodes, `[library_rt, observed_rt_seconds]`, sorted by
    /// library RT. The curve interpolates linearly between them and extrapolates
    /// the end segments.
    pub path: Vec<[f64; 2]>,
    /// One entry per ridge column, sorted by library RT.
    pub ridge: Vec<SavedRidgeColumn>,
    /// One flag per `calibration.points` entry, in its order: whether that
    /// calibrant's residual fell within the interpolated ridge half-width.
    pub on_ridge: Vec<bool>,
}

/// One grid column's ridge measurement.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SavedRidgeColumn {
    /// The path cell's centroid on the library axis.
    pub library_rt: f64,
    /// The grid column's `[low, high)` span on the library axis.
    pub library_rt_bounds: [f64; 2],
    /// Half-width of the ridge (FW@10%max) around the path cell, in seconds.
    pub half_width_seconds: f64,
    pub ridge_weight: f64,
    pub column_weight: f64,
}

/// The v4 and v5 body: v4 differs from v5 only inside the residual block, which
/// `R` reads. Lenient about unknown keys, as these readers always were.
#[derive(serde::Deserialize)]
struct FileV5<R> {
    rt_range_seconds: [f64; 2],
    library_rt_axis: RtAxis,
    calibration: CalibrationSnapshot,
    rt_tolerance_minutes: f32,
    // The path is named because a bare `default` would demand `R: Default`.
    #[serde(default = "Option::default")]
    residuals: Option<R>,
    n_scored: usize,
}

/// The v6 body. Every key is required (`residuals` may be `null`) and no other
/// key is allowed.
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
#[serde(bound(deserialize = "R: serde::Deserialize<'de>"))]
struct FileV6<R> {
    rt_range_seconds: [f64; 2],
    library_rt_axis: RtAxis,
    calibration: CalibrationSnapshot,
    rt_tolerance_minutes: f32,
    #[serde(deserialize_with = "required_nullable")]
    residuals: Option<R>,
    n_scored: usize,
    fit: FitV6,
}

/// v6's `fit`: `{"status": "fitted", "path", "ridge", "on_ridge"}`, or
/// `{"status": "no_curve"}` when the snapshot does not refit to a curve.
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
enum FitV6 {
    Fitted(SavedFit),
    NoCurve,
}

/// The wire form [`SavedCalibration::write`] emits: `version` first, then the
/// current version's body.
#[derive(serde::Serialize)]
struct Tagged<'a, B> {
    version: &'static str,
    #[serde(flatten)]
    body: &'a B,
}

/// `Option` fields are implicitly optional in serde; going through a
/// `deserialize_with` makes the key required while still accepting `null`.
fn required_nullable<'de, D, T>(deserializer: D) -> Result<Option<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: serde::Deserialize<'de>,
{
    <Option<T> as serde::Deserialize>::deserialize(deserializer)
}

impl<R> SavedCalibration<R> {
    /// Assemble a record in the current version. The fit record is derived here
    /// by refitting `calibration`, exactly as a loader would, so it cannot
    /// disagree with the points the file carries.
    pub fn new(
        rt_range_seconds: [f64; 2],
        calibration: CalibrationSnapshot,
        rt_tolerance_minutes: f32,
        residuals: Option<R>,
        n_scored: usize,
    ) -> Self {
        let fit = derive_fit(&calibration);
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

    /// Serialize in the current version, whatever version `self` was read from.
    pub fn to_json_string(&self) -> Result<String, CalibrationFileError>
    where
        R: serde::Serialize,
    {
        let fit = match &self.fit {
            RecordedFit::Fitted(fit) => FitV6::Fitted(fit.clone()),
            RecordedFit::NoCurve => FitV6::NoCurve,
            // Read from a version without a fit record: derive it now.
            RecordedFit::NotRecorded => match derive_fit(&self.calibration) {
                RecordedFit::Fitted(fit) => FitV6::Fitted(fit),
                RecordedFit::NoCurve | RecordedFit::NotRecorded => FitV6::NoCurve,
            },
        };
        let body = FileV6 {
            rt_range_seconds: self.rt_range_seconds,
            library_rt_axis: self.library_rt_axis.clone(),
            calibration: self.calibration.clone(),
            rt_tolerance_minutes: self.rt_tolerance_minutes,
            residuals: self.residuals.as_ref(),
            n_scored: self.n_scored,
            fit,
        };
        let tagged = Tagged {
            version: CalibrationVersion::V6.tag(),
            body: &body,
        };
        serde_json::to_string_pretty(&tagged).map_err(CalibrationFileError::Json)
    }

    /// Serialize to `path` in the layout [`Self::read`] expects.
    pub fn write(&self, path: &std::path::Path) -> Result<(), CalibrationFileError>
    where
        R: serde::Serialize,
    {
        let json = self.to_json_string()?;
        std::fs::write(path, json).map_err(CalibrationFileError::Io)
    }

    /// Parse a calibration file and check its provenance. The `Option<String>`
    /// is a reason to distrust the file, not an error: a calibration is only
    /// valid for the run it was fit on, and `raw_rt_range` -- the RT span of the
    /// run it is about to be used on -- is the one cheap way to catch the wrong
    /// file. `None` there means nothing verifies it, which also warns.
    pub fn read(
        path: &std::path::Path,
        raw_rt_range: Option<[f64; 2]>,
    ) -> Result<(Self, Option<String>), CalibrationFileError>
    where
        R: serde::de::DeserializeOwned,
    {
        let json = std::fs::read_to_string(path).map_err(CalibrationFileError::Io)?;
        let saved = Self::from_json_str(&json)?;
        let warning = saved.provenance_warning(raw_rt_range);
        Ok((saved, warning))
    }

    pub fn from_json_str(json: &str) -> Result<Self, CalibrationFileError>
    where
        R: serde::de::DeserializeOwned,
    {
        let value = serde_json::from_str(json).map_err(CalibrationFileError::Json)?;
        Self::from_json_value(value)
    }

    /// The one conversion from every supported version into the in-memory type.
    pub fn from_json_value(value: serde_json::Value) -> Result<Self, CalibrationFileError>
    where
        R: serde::de::DeserializeOwned,
    {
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
                let file: FileV5<R> = serde_json::from_value(body).map_err(shape)?;
                Ok(Self {
                    version,
                    rt_range_seconds: file.rt_range_seconds,
                    library_rt_axis: file.library_rt_axis,
                    calibration: file.calibration,
                    rt_tolerance_minutes: file.rt_tolerance_minutes,
                    residuals: file.residuals,
                    n_scored: file.n_scored,
                    fit: RecordedFit::NotRecorded,
                })
            }
            CalibrationVersion::V6 => {
                let file: FileV6<R> = serde_json::from_value(body).map_err(shape)?;
                let fit = match file.fit {
                    FitV6::Fitted(fit) => {
                        check_fit(&fit, &file.calibration, version)?;
                        RecordedFit::Fitted(fit)
                    }
                    FitV6::NoCurve => RecordedFit::NoCurve,
                };
                Ok(Self {
                    version,
                    rt_range_seconds: file.rt_range_seconds,
                    library_rt_axis: file.library_rt_axis,
                    calibration: file.calibration,
                    rt_tolerance_minutes: file.rt_tolerance_minutes,
                    residuals: file.residuals,
                    n_scored: file.n_scored,
                    fit,
                })
            }
        }
    }

    /// Number of calibrant points the curve was fit on.
    pub fn n_calibrants(&self) -> usize {
        self.calibration.points.len()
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

/// Refit `snapshot` the way a loader does and record the result.
fn derive_fit(snapshot: &CalibrationSnapshot) -> RecordedFit {
    let saved_fit = CalibrationState::from_snapshot(snapshot)
        .ok()
        .and_then(|state| state.saved_fit());
    match saved_fit {
        Some(fit) => RecordedFit::Fitted(fit),
        None => RecordedFit::NoCurve,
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

#[cfg(test)]
mod tests {
    use super::*;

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
    fn fitted() -> SavedCalibration {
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

    #[test]
    fn typed_axis_preserves_the_v4_wire_format() {
        let json = fixture();
        let saved = SavedCalibration::<serde_json::Value>::from_json_value(json.clone()).unwrap();
        assert_eq!(saved.version, CalibrationVersion::V4);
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
    fn a_v5_file_loads_without_a_fit_record() {
        let mut json = fixture();
        json["version"] = serde_json::json!("v5");
        let saved = SavedCalibration::<serde_json::Value>::from_json_value(json).unwrap();
        assert_eq!(saved.version, CalibrationVersion::V5);
        assert_eq!(saved.fit, RecordedFit::NotRecorded);
    }

    #[test]
    fn a_v6_file_round_trips() {
        let original = fitted();
        let RecordedFit::Fitted(fit) = &original.fit else {
            panic!("the fixture fits a curve: {:?}", original.fit);
        };
        assert_eq!(fit.on_ridge.len(), 42);
        assert_eq!(fit.on_ridge[40..], [false, false], "outliers");
        assert!(fit.on_ridge[..40].iter().all(|&on| on), "the line itself");

        let json = original.to_json_string().unwrap();
        let read = SavedCalibration::<serde_json::Value>::from_json_str(&json).unwrap();
        assert_eq!(read.version, CalibrationVersion::V6);
        assert_eq!(read.fit, original.fit);
        assert_eq!(read.calibration.points, original.calibration.points);
        assert_eq!(read.n_scored, original.n_scored);
        assert_eq!(read.to_json_string().unwrap(), json, "byte-stable rewrite");
    }

    #[test]
    fn a_v6_file_without_a_curve_says_so() {
        let saved = SavedCalibration::<serde_json::Value>::new(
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
        assert_eq!(saved.fit, RecordedFit::NoCurve);
        let json: serde_json::Value =
            serde_json::from_str(&saved.to_json_string().unwrap()).unwrap();
        assert_eq!(json["fit"], serde_json::json!({"status": "no_curve"}));
    }

    #[test]
    fn unknown_and_missing_versions_are_typed_errors() {
        for (version, expected) in [("v3", "v3"), ("v7", "v7"), ("6", "6")] {
            let mut json = fixture();
            json["version"] = serde_json::json!(version);
            match SavedCalibration::<serde_json::Value>::from_json_value(json) {
                Err(CalibrationFileError::UnsupportedVersion(tag)) => assert_eq!(tag, expected),
                other => panic!("{version}: {other:?}"),
            }
        }
        // Checked before any other key, so a body of another shape still names
        // the version as the problem.
        let error = SavedCalibration::<serde_json::Value>::from_json_str(
            r#"{"rt_range_seconds":[0,1200],"version":"v3"}"#,
        )
        .unwrap_err();
        assert!(
            error
                .to_string()
                .contains("Unsupported calibration version: v3"),
            "{error}"
        );
        let mut json = fixture();
        json.as_object_mut().unwrap().remove("version");
        assert!(matches!(
            SavedCalibration::<serde_json::Value>::from_json_value(json),
            Err(CalibrationFileError::MissingVersion)
        ));
    }

    #[test]
    fn a_v6_file_must_have_the_v6_shape() {
        for key in ["fit", "residuals", "n_scored"] {
            let mut json = v6_json();
            json.as_object_mut().unwrap().remove(key);
            match SavedCalibration::<serde_json::Value>::from_json_value(json) {
                Err(CalibrationFileError::Shape { version, .. }) => {
                    assert_eq!(version, CalibrationVersion::V6, "{key}");
                }
                other => panic!("missing {key}: {other:?}"),
            }
        }
        let mut json = v6_json();
        json["fit"].as_object_mut().unwrap().remove("on_ridge");
        assert!(matches!(
            SavedCalibration::<serde_json::Value>::from_json_value(json),
            Err(CalibrationFileError::Shape { .. })
        ));
        let mut json = v6_json();
        json["unexpected"] = serde_json::json!(1);
        assert!(matches!(
            SavedCalibration::<serde_json::Value>::from_json_value(json),
            Err(CalibrationFileError::Shape { .. })
        ));
        let mut json = v6_json();
        json["fit"]["on_ridge"].as_array_mut().unwrap().pop();
        assert!(matches!(
            SavedCalibration::<serde_json::Value>::from_json_value(json),
            Err(CalibrationFileError::Inconsistent { .. })
        ));
        // A v5 body labelled v6 is not a v6 file.
        let mut json = fixture();
        json["version"] = serde_json::json!("v6");
        assert!(matches!(
            SavedCalibration::<serde_json::Value>::from_json_value(json),
            Err(CalibrationFileError::Shape { .. })
        ));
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
                SavedCalibration::<serde_json::Value>::from_json_value(json),
                Err(CalibrationFileError::Shape { .. })
            ));
        }
    }
}
