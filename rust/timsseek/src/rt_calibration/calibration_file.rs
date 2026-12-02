//! `calibration.json`: the in-memory [`SavedCalibration`] and its file I/O.
//!
//! A reader parses the `version` key into a [`VersionedFile`] variant, whose one
//! conversion builds the [`SavedCalibration`]; an unknown version is a typed
//! error. Writers emit [`Current`], so code that writes a file does not change
//! when the format does. The nested types (snapshot, axis, residuals) serialize
//! through their own serde; only the top-level layout has a versioned struct.
//! The golden test below pins the bytes, so a change to any of them that would
//! change the file fails it.
use super::ResidualBlock;
use calibrt::{
    CalibrationSnapshot,
    CalibrationState,
    RtAxis,
    SavedFit,
};
use serde::Deserialize;
use serde::de::IgnoredAny;

/// The `version` tag [`SavedCalibration::write`] emits.
pub const CALIBRATION_FORMAT_VERSION: &str = Current::TAG;

/// The layout writers emit. A version bump points this at the new layout.
type Current = FileV6<FitV6>;

/// Why a calibration file could not be read or written.
#[derive(Debug)]
pub enum CalibrationFileError {
    Io(std::io::Error),
    /// Not JSON, not a JSON object, or not serializable.
    Json(serde_json::Error),
    /// The object has no string `version` key.
    MissingVersion,
    /// A `version` no reader here knows, older ones included.
    UnsupportedVersion(String),
    /// The body does not have the shape its `version` specifies.
    Shape {
        version: &'static str,
        source: serde_json::Error,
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
                "Unsupported calibration version: {version} (expected \
                 {CALIBRATION_FORMAT_VERSION})"
            ),
            Self::Shape { version, source } => {
                write!(
                    f,
                    "calibration file does not match the {version} layout: {source}"
                )
            }
        }
    }
}

impl std::error::Error for CalibrationFileError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            Self::Json(error) | Self::Shape { source: error, .. } => Some(error),
            Self::MissingVersion | Self::UnsupportedVersion(_) => None,
        }
    }
}

/// A calibration file, in memory.
///
/// The snapshot is the grid's own record and the only record of the fit:
/// loaders recompute the curve and the ridge widths by refitting it, so no
/// search can use a curve that disagrees with the points that produced it. The
/// file's `fit` record is written for reports, derived from the snapshot on
/// every write, and never read back.
#[derive(Debug)]
pub struct SavedCalibration {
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
    pub residuals: Option<ResidualBlock>,
    pub n_scored: usize,
}

impl SavedCalibration {
    pub fn new(
        rt_range_seconds: [f64; 2],
        calibration: CalibrationSnapshot,
        rt_tolerance_minutes: f32,
        residuals: Option<ResidualBlock>,
        n_scored: usize,
    ) -> Self {
        Self {
            library_rt_axis: RtAxis::Unspecified,
            rt_range_seconds,
            calibration,
            rt_tolerance_minutes,
            residuals,
            n_scored,
        }
    }

    pub fn with_library_rt_axis(mut self, axis: RtAxis) -> Self {
        self.library_rt_axis = axis;
        self
    }

    pub fn calibration(&self) -> &CalibrationSnapshot {
        &self.calibration
    }

    /// Number of calibrant points the curve was fit on.
    pub fn n_calibrants(&self) -> usize {
        self.calibration.points.len()
    }

    /// Parse a calibration file and check its provenance. The `Option<String>`
    /// is a reason to distrust the file, not an error: a calibration is only
    /// valid for the run it was fit on, and `raw_rt_range` -- the RT span of the
    /// run it is about to be used on -- is the one cheap way to catch the wrong
    /// file. `None` there means nothing verifies it, which also warns.
    ///
    /// # Errors
    ///
    /// I/O failure, or any [`Self::from_json_str`] error.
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
    /// Invalid JSON, a missing or unknown version, or a body that does not match
    /// its version's layout.
    pub fn from_json_str(json: &str) -> Result<Self, CalibrationFileError> {
        let value: serde_json::Value =
            serde_json::from_str(json).map_err(CalibrationFileError::Json)?;
        Ok(VersionedFile::try_from(value)?.into_saved())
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

    /// Serialize in the current version, with the fit derived from the snapshot.
    ///
    /// # Errors
    ///
    /// [`CalibrationFileError::Json`] if serialization fails.
    pub fn to_json_string(&self) -> Result<String, CalibrationFileError> {
        let tagged = Tagged {
            version: Current::TAG,
            body: &Current::from(self),
        };
        serde_json::to_string_pretty(&tagged).map_err(CalibrationFileError::Json)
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

/// Every version a reader accepts, each holding that version's body. A reader
/// skips the `fit` record, so it parses it as [`IgnoredAny`].
enum VersionedFile {
    V6(FileV6<IgnoredAny>),
}

impl TryFrom<serde_json::Value> for VersionedFile {
    type Error = CalibrationFileError;

    /// Reads `version` first, so a body of another version's shape still names
    /// the version as the problem.
    fn try_from(value: serde_json::Value) -> Result<Self, Self::Error> {
        let serde_json::Value::Object(mut object) = value else {
            return Err(CalibrationFileError::MissingVersion);
        };
        let tag = match object.remove("version") {
            Some(serde_json::Value::String(tag)) => tag,
            Some(_) | None => return Err(CalibrationFileError::MissingVersion),
        };
        const V6: &str = FileV6::<IgnoredAny>::TAG;
        let body = serde_json::Value::Object(object);
        match tag.as_str() {
            V6 => serde_json::from_value(body)
                .map(Self::V6)
                .map_err(|source| CalibrationFileError::Shape {
                    version: V6,
                    source,
                }),
            _ => Err(CalibrationFileError::UnsupportedVersion(tag)),
        }
    }
}

impl VersionedFile {
    fn into_saved(self) -> SavedCalibration {
        match self {
            Self::V6(file) => file.into_saved(),
        }
    }
}

/// The wire form [`SavedCalibration::write`] emits: `version` first, then the
/// body.
#[derive(serde::Serialize)]
struct Tagged<'a, B> {
    version: &'static str,
    #[serde(flatten)]
    body: &'a B,
}

/// The v6 body. Every key is required (`residuals` may be `null`) and no other
/// key is allowed. `Fit` is [`FitV6`] when writing and [`IgnoredAny`] when
/// reading.
#[derive(serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct FileV6<Fit> {
    rt_range_seconds: [f64; 2],
    library_rt_axis: RtAxis,
    calibration: CalibrationSnapshot,
    rt_tolerance_minutes: f32,
    #[serde(deserialize_with = "Option::deserialize")]
    residuals: Option<ResidualBlock>,
    n_scored: usize,
    fit: Fit,
}

impl<Fit> FileV6<Fit> {
    const TAG: &'static str = "v6";

    fn into_saved(self) -> SavedCalibration {
        let Self {
            rt_range_seconds,
            library_rt_axis,
            calibration,
            rt_tolerance_minutes,
            residuals,
            n_scored,
            fit: _,
        } = self;
        SavedCalibration {
            rt_range_seconds,
            library_rt_axis,
            calibration,
            rt_tolerance_minutes,
            residuals,
            n_scored,
        }
    }
}

impl From<&SavedCalibration> for FileV6<FitV6> {
    fn from(saved: &SavedCalibration) -> Self {
        let SavedCalibration {
            rt_range_seconds,
            library_rt_axis,
            calibration,
            rt_tolerance_minutes,
            residuals,
            n_scored,
        } = saved;
        // Refit the snapshot the way a loader does.
        let fit = CalibrationState::from_snapshot(calibration)
            .ok()
            .and_then(|state| state.saved_fit());
        Self {
            rt_range_seconds: *rt_range_seconds,
            library_rt_axis: library_rt_axis.clone(),
            calibration: calibration.clone(),
            rt_tolerance_minutes: *rt_tolerance_minutes,
            residuals: residuals.clone(),
            n_scored: *n_scored,
            fit: match fit {
                Some(fit) => FitV6::Fitted(fit),
                None => FitV6::NoCurve,
            },
        }
    }
}

/// `{"status": "fitted", "path", "ridge", "on_ridge"}`, or
/// `{"status": "no_curve"}` when the snapshot does not refit to a curve.
#[derive(serde::Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
enum FitV6 {
    Fitted(SavedFit),
    NoCurve,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rt_calibration::{
        DerivationParams,
        DimensionErrors,
        ErrorStats,
        MzErrorHistogram,
        MzErrorHistograms,
        MzFit,
        MzFitFailure,
        MzFitOutcome,
        MzFits,
    };
    use timsquery::Tolerance;
    use timsquery::models::tolerance::{
        MobilityTolerance,
        MzTolerance,
        QuadTolerance,
        RtTolerance,
    };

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

    fn read(json: &serde_json::Value) -> Result<SavedCalibration, CalibrationFileError> {
        SavedCalibration::from_json_str(&json.to_string())
    }

    fn assert_shape_error(json: &serde_json::Value, what: &str) {
        match read(json) {
            Err(CalibrationFileError::Shape { version, .. }) => {
                assert_eq!(version, "v6", "{what}");
            }
            other => panic!("{what}: {other:?}"),
        }
    }

    /// The file as v6 writes it, whitespace removed. Every residual type appears
    /// once, so a change to any internal type that would change the file fails
    /// here.
    const GOLDEN_V6: &str = concat!(
        r#"{"version":"v6","rt_range_seconds":[0.0,1200.0],"#,
        r#""library_rt_axis":{"kind":"normalized_index","scale":"anchors"},"#,
        r#""calibration":{"points":[],"grid_size":16,"lookback":4},"rt_tolerance_minutes":1.25,"#,
        r#""residuals":{"errors":{"#,
        r#""ms1_mz_ppm":{"mean":0.5,"stdev":1.0,"median":0.25,"mad":0.75,"n":3},"#,
        r#""ms2_mz_ppm":{"mean":0.0,"stdev":0.0,"median":0.0,"mad":0.0,"n":0},"#,
        r#""mobility_pct":{"mean":0.0,"stdev":0.0,"median":0.0,"mad":0.0,"n":0},"#,
        r#""rt_seconds":{"mean":0.0,"stdev":0.0,"median":0.0,"mad":0.0,"n":0}},"#,
        r#""mz_error_histograms":{"#,
        r#""ms1":{"start_ppm":-2.0,"bin_width_ppm":1.0,"counts":[1,2],"underflow":0,"overflow":1},"#,
        r#""ms2":{"start_ppm":-2.0,"bin_width_ppm":1.0,"counts":[1,2],"underflow":0,"overflow":1}},"#,
        r#""mz_fits":{"ms1":{"status":"fitted","mu":0.5,"sigma":1.5,"background_fraction":0.125,"#,
        r#""iterations":7,"converged":true,"n":64},"#,
        r#""ms2":{"status":"fallback","reason":"too_few_samples","n":3,"estimate":null}},"#,
        r#""poisson_gain":2.5,"derivation":{"method":"gaussian_uniform","#,
        r#""sigma":{"mz":3.0,"mobility":3.0,"rt":3.0},"floors":{"mobility_pct":0.1,"rt_minutes":0.5}},"#,
        r#""tolerance":{"ms1":{"Ppm":[7.5,8.5]},"ms2":{"Absolute":[0.01,0.02]},"#,
        r#""rt":{"Minutes":[1.0,2.0]},"mobility":{"Pct":[2.5,3.5]},"quad":{"Absolute":[0.5,0.5]}}},"#,
        r#""n_scored":7,"fit":{"status":"no_curve"}}"#,
    );

    fn golden() -> SavedCalibration {
        let histogram = MzErrorHistogram {
            start_ppm: -2.0,
            bin_width_ppm: 1.0,
            counts: vec![1, 2],
            underflow: 0,
            overflow: 1,
        };
        let fit = MzFit {
            mu: 0.5,
            sigma: 1.5,
            background_fraction: 0.125,
            iterations: 7,
            converged: true,
            n: 64,
        };
        let residuals = ResidualBlock {
            errors: DimensionErrors {
                ms1_mz_ppm: ErrorStats {
                    mean: 0.5,
                    stdev: 1.0,
                    median: 0.25,
                    mad: 0.75,
                    n: 3,
                },
                ..Default::default()
            },
            mz_error_histograms: Some(MzErrorHistograms {
                ms1: histogram.clone(),
                ms2: histogram,
            }),
            mz_fits: Some(MzFits {
                ms1: MzFitOutcome::Fitted(fit),
                ms2: MzFitOutcome::fallback(MzFitFailure::TooFewSamples, 3, None),
            }),
            poisson_gain: Some(2.5),
            derivation: DerivationParams::default(),
            tolerance: Tolerance {
                ms1: MzTolerance::Ppm((7.5, 8.5)),
                ms2: MzTolerance::Absolute((0.01, 0.02)),
                rt: RtTolerance::Minutes((1.0, 2.0)),
                mobility: MobilityTolerance::Pct((2.5, 3.5)),
                quad: QuadTolerance::Absolute((0.5, 0.5)),
            },
        };
        let snapshot = CalibrationSnapshot {
            points: Vec::new(),
            grid_size: 16,
            lookback: 4,
        };
        SavedCalibration::new([0.0, 1200.0], snapshot, 1.25, Some(residuals), 7)
            .with_library_rt_axis(RtAxis::NormalizedIndex {
                scale: Some("anchors".into()),
            })
    }

    fn without_whitespace(json: &str) -> String {
        json.split_whitespace().collect()
    }

    #[test]
    fn v6_writes_and_reads_the_golden_file() {
        let written = golden().to_json_string().unwrap();
        assert_eq!(without_whitespace(&written), GOLDEN_V6);
        let read = SavedCalibration::from_json_str(GOLDEN_V6).unwrap();
        let rewritten = read.to_json_string().unwrap();
        assert_eq!(rewritten, written);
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
            let read = SavedCalibration::from_json_str(&saved.to_json_string().unwrap()).unwrap();
            assert_eq!(read.library_rt_axis, axis);
        }
    }

    #[test]
    fn a_v6_file_round_trips() {
        let original = fitted();
        let json = original.to_json_string().unwrap();
        let written: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert_eq!(written["fit"]["status"], "fitted");
        let keys = |value: &serde_json::Value| -> Vec<String> {
            value.as_object().unwrap().keys().cloned().collect()
        };
        assert_eq!(
            keys(&written["fit"]),
            ["on_ridge", "path", "ridge", "status"]
        );
        assert_eq!(
            keys(&written["fit"]["ridge"][0]),
            [
                "column_weight",
                "half_width_seconds",
                "library_rt",
                "library_rt_bounds",
                "ridge_weight"
            ]
        );
        let on_ridge = written["fit"]["on_ridge"].as_array().unwrap();
        assert_eq!(on_ridge.len(), 42);
        assert_eq!(on_ridge[40..], [false, false], "outliers");
        assert!(
            on_ridge[..40].iter().all(|on| on == true),
            "the line itself"
        );

        let read = SavedCalibration::from_json_str(&json).unwrap();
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
        let read = SavedCalibration::from_json_str(&saved.to_json_string().unwrap()).unwrap();
        assert_eq!(read.calibration().points[0][0].to_bits(), value.to_bits());
        assert_eq!(
            read.calibration().points[0][1].to_bits(),
            (value + 1.0).to_bits()
        );
    }

    /// A reader skips the `fit` record, whatever it holds; a write replaces it
    /// with what the snapshot refits to.
    #[test]
    fn the_fit_record_is_written_never_read() {
        let mut json = v6_json();
        let original = json["fit"].clone();
        json["fit"] = serde_json::json!({"stale": [1, 2, 3]});
        let read = read(&json).unwrap();
        let rewritten: serde_json::Value =
            serde_json::from_str(&read.to_json_string().unwrap()).unwrap();
        assert_eq!(rewritten["fit"], original);
    }

    /// Older versions included: v4 and v5 are no longer read.
    #[test]
    fn unknown_and_missing_versions_are_typed_errors() {
        for version in ["v3", "v4", "v5", "v7", "6"] {
            let mut json = v6_json();
            json["version"] = serde_json::json!(version);
            match read(&json) {
                Err(CalibrationFileError::UnsupportedVersion(tag)) => assert_eq!(tag, version),
                other => panic!("{version}: {other:?}"),
            }
        }
        // Checked before any other key, so a body of another shape still names
        // the version as the problem.
        let error =
            SavedCalibration::from_json_str(r#"{"rt_range_seconds":[0,1200],"version":"v3"}"#)
                .unwrap_err();
        assert!(
            error
                .to_string()
                .contains("Unsupported calibration version: v3"),
            "{error}"
        );
        let mut json = v6_json();
        json.as_object_mut().unwrap().remove("version");
        assert!(matches!(
            read(&json),
            Err(CalibrationFileError::MissingVersion)
        ));
    }

    #[test]
    fn a_v6_file_must_have_the_v6_shape() {
        for key in ["fit", "residuals", "n_scored", "library_rt_axis"] {
            let mut json = v6_json();
            json.as_object_mut().unwrap().remove(key);
            assert_shape_error(&json, &format!("missing {key}"));
        }
        let mut json = v6_json();
        json["unexpected"] = serde_json::json!(1);
        assert_shape_error(&json, "top-level extra key");
        let mut json = v6_json();
        json["residuals"] = serde_json::json!({"anything": 1});
        assert_shape_error(&json, "residuals not in the v6 layout");
        for axis in [
            serde_json::json!({"kind": "unknown"}),
            serde_json::json!({"kind": "normalized_index", "scale": 42}),
        ] {
            let mut json = v6_json();
            json["library_rt_axis"] = axis;
            assert_shape_error(&json, "malformed axis");
        }
    }
}
