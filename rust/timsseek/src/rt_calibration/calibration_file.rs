//! `calibration.json`: what a reader gets ([`SavedCalibration`]), what a writer
//! gives ([`CalibrationRecord`]), and the file I/O between them.
//!
//! A writer records a fitted [`CalibrationState`]: its snapshot and its fit,
//! both taken from the state, so the file never holds a refit of its own. A
//! reader parses the `version` key into a [`VersionedFile`] variant, whose one
//! conversion builds the [`SavedCalibration`]; an unknown version is a typed
//! error. Writers emit [`Current`], so code that writes a file does not change
//! when the format does. The nested types (snapshot, axis, residuals) serialize
//! through their own serde; only the top-level layout has a versioned struct.
//! The golden test below pins the bytes, so a change to any of them that would
//! change the file fails it.
use super::{
    MobilityRecord,
    ResidualBlock,
};
use crate::scoring::query_bounds::RtWindows;
use calibrt::{
    CalibrationSnapshot,
    CalibrationState,
    RtAxis,
    SavedFit,
};
use serde::Deserialize;
use serde::de::IgnoredAny;

/// The `version` tag [`CalibrationRecord::write`] emits.
pub const CALIBRATION_FORMAT_VERSION: &str = V8;

/// v8 has v7's keys; its snapshot also holds the smooth curve, if there is one.
const V8: &str = "v8";

/// The layout writers emit. A version bump points this at the new layout.
type Current<'a> = FileV7<FitV6, &'a MobilityRecord>;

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

/// A fitted calibration on its way to disk: the state it was fit on and what
/// the writer measured beside it. The file's snapshot and its `fit` record both
/// come from `state`, so the recorded fit is the one that ran.
pub struct CalibrationRecord<'a> {
    pub state: &'a CalibrationState,
    pub rt_range_seconds: [f64; 2],
    /// Input-axis descriptor supplied by the library consumer.
    pub library_rt_axis: &'a RtAxis,
    /// The uniform RT tolerance a query falls back to where the grid measured
    /// no ridge.
    pub rt_tolerance_minutes: f32,
    /// The RT windows the search used. `None` without a curve, and for a writer
    /// that does not search.
    pub windows: Option<RtWindows>,
    /// What a search measured beyond the curve. `None` for a writer that
    /// measures no residuals -- zeros there would read as "measured, and tight".
    pub residuals: Option<&'a ResidualBlock>,
    /// Observed mobility centroids and model, if measured.
    pub mobility: Option<&'a MobilityRecord>,
    pub n_scored: usize,
}

impl CalibrationRecord<'_> {
    /// Serialize to `path` in the layout [`SavedCalibration::read`] expects.
    ///
    /// # Errors
    ///
    /// Serialization or I/O failure.
    pub fn write(&self, path: &std::path::Path) -> Result<(), CalibrationFileError> {
        let json = self.to_json_string()?;
        std::fs::write(path, json).map_err(CalibrationFileError::Io)
    }

    /// Serialize in the current version.
    ///
    /// # Errors
    ///
    /// [`CalibrationFileError::Json`] if serialization fails.
    pub fn to_json_string(&self) -> Result<String, CalibrationFileError> {
        let tagged = Tagged {
            version: CALIBRATION_FORMAT_VERSION,
            body: &Current::from(self),
        };
        serde_json::to_string_pretty(&tagged).map_err(CalibrationFileError::Json)
    }
}

/// A calibration file, as read.
///
/// The snapshot is the only record of the fit a reader uses:
/// [`CalibrationState::from_snapshot`] rebuilds the state that was written, so
/// no search can use a curve that disagrees with the points that produced it.
/// The file's `fit` record is for reports and is not read.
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
    /// Absent for v6 and for acquisitions without mobility measurements.
    pub mobility: Option<MobilityRecord>,
}

impl SavedCalibration {
    pub fn calibration(&self) -> &CalibrationSnapshot {
        &self.calibration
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
    V7(FileV7<IgnoredAny, MobilityRecord>),
    V8(FileV7<IgnoredAny, MobilityRecord>),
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
        const V7: &str = FileV7::<IgnoredAny, MobilityRecord>::TAG;
        let body = serde_json::Value::Object(object);
        match tag.as_str() {
            V6 => serde_json::from_value(body)
                .map(Self::V6)
                .map_err(|source| CalibrationFileError::Shape {
                    version: V6,
                    source,
                }),
            V7 => serde_json::from_value(body)
                .map(Self::V7)
                .map_err(|source| CalibrationFileError::Shape {
                    version: V7,
                    source,
                }),
            V8 => serde_json::from_value(body)
                .map(Self::V8)
                .map_err(|source| CalibrationFileError::Shape {
                    version: V8,
                    source,
                }),
            _ => Err(CalibrationFileError::UnsupportedVersion(tag)),
        }
    }
}

impl VersionedFile {
    fn into_saved(self) -> SavedCalibration {
        match self {
            Self::V6(file) => file.into_saved(None),
            Self::V7(file) | Self::V8(file) => file.base.into_saved(file.mobility),
        }
    }
}

/// The wire form [`CalibrationRecord::write`] emits: `version` first, then the
/// body.
#[derive(serde::Serialize)]
struct Tagged<'a, B> {
    version: &'static str,
    #[serde(flatten)]
    body: &'a B,
}

/// v7 extends the strict v6 body with one required, nullable key. Borrow
/// the observations on write and own them on read.
#[derive(serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct FileV7<Fit, M> {
    #[serde(flatten)]
    base: FileV6<Fit>,
    #[serde(
        deserialize_with = "Option::deserialize",
        bound(deserialize = "M: Deserialize<'de>")
    )]
    mobility: Option<M>,
}

impl<Fit, M> FileV7<Fit, M> {
    const TAG: &'static str = "v7";
}

impl<'a> From<&CalibrationRecord<'a>> for Current<'a> {
    fn from(record: &CalibrationRecord<'a>) -> Self {
        Self {
            base: record.into(),
            mobility: record.mobility,
        }
    }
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

    fn into_saved(self, mobility: Option<MobilityRecord>) -> SavedCalibration {
        let Self {
            rt_range_seconds,
            library_rt_axis,
            calibration,
            rt_tolerance_minutes,
            residuals,
            n_scored: _,
            fit: _,
        } = self;
        SavedCalibration {
            rt_range_seconds,
            library_rt_axis,
            calibration,
            rt_tolerance_minutes,
            residuals,
            mobility,
        }
    }
}

impl From<&CalibrationRecord<'_>> for FileV6<FitV6> {
    fn from(record: &CalibrationRecord<'_>) -> Self {
        let CalibrationRecord {
            state,
            rt_range_seconds,
            library_rt_axis,
            rt_tolerance_minutes,
            windows,
            residuals,
            mobility: _,
            n_scored,
        } = record;
        Self {
            rt_range_seconds: *rt_range_seconds,
            library_rt_axis: (*library_rt_axis).clone(),
            calibration: state.snapshot(),
            rt_tolerance_minutes: *rt_tolerance_minutes,
            residuals: residuals.cloned(),
            n_scored: *n_scored,
            fit: match state.saved_fit() {
                Some(fit) => FitV6::Fitted {
                    fit,
                    windows: windows.clone(),
                },
                None => FitV6::NoCurve,
            },
        }
    }
}

/// `{"status": "fitted", "path", "ridge", "on_ridge", "windows"}`, or
/// `{"status": "no_curve"}` when the state holds no curve.
#[derive(serde::Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
enum FitV6 {
    Fitted {
        #[serde(flatten)]
        fit: SavedFit,
        windows: Option<RtWindows>,
    },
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
    use calibrt::smooth::SmoothCurve;
    use calibrt::{
        LibraryRT,
        ObservedRTSeconds,
    };
    use timsquery::Tolerance;
    use timsquery::models::tolerance::{
        MobilityTolerance,
        MzTolerance,
        QuadTolerance,
        RtTolerance,
    };

    /// A line of calibrants plus two far outliers, so the `fit` record carries
    /// both on-ridge flags, fit on a grid whose bounds are wider than the
    /// points: refitting on the points' own extent would bin them differently.
    fn fitted_state() -> CalibrationState {
        let line = (0..40).map(|i| (f64::from(i) * 10.0, 30.0 + f64::from(i) * 17.0));
        let points: Vec<(f64, f64)> = line.chain([(50.0, 600.0), (300.0, 40.0)]).collect();
        let mut state = CalibrationState::new(16, (-25.0, 425.0), (0.0, 750.0), 4).unwrap();
        state
            .update(
                points
                    .iter()
                    .map(|&(lib, obs)| (LibraryRT(lib), ObservedRTSeconds(obs), 1.0)),
            )
            .unwrap();
        state.fit();
        assert!(state.curve().is_some());
        state
    }

    fn record<'a>(state: &'a CalibrationState, axis: &'a RtAxis) -> CalibrationRecord<'a> {
        CalibrationRecord {
            state,
            rt_range_seconds: [0.0, 1200.0],
            library_rt_axis: axis,
            rt_tolerance_minutes: 1.25,
            windows: None,
            residuals: None,
            mobility: None,
            n_scored: 7,
        }
    }

    fn v8_json() -> serde_json::Value {
        let state = fitted_state();
        let json = record(&state, &RtAxis::Unspecified)
            .to_json_string()
            .unwrap();
        serde_json::from_str(&json).unwrap()
    }

    fn read(json: &serde_json::Value) -> Result<SavedCalibration, CalibrationFileError> {
        SavedCalibration::from_json_str(&json.to_string())
    }

    fn assert_shape_error(json: &serde_json::Value, what: &str) {
        match read(json) {
            Err(CalibrationFileError::Shape { version, .. }) => {
                assert_eq!(version, "v8", "{what}");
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
        r#""calibration":{"points":[],"grid_size":16,"x_range":[0.0,1.0],"y_range":[0.0,1.0],"#,
        r#""lookback":4},"rt_tolerance_minutes":1.25,"#,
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

    fn golden_residuals() -> ResidualBlock {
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
        ResidualBlock {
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
        }
    }

    #[test]
    fn v8_preserves_the_v6_fields_and_reads_every_version() {
        let state = CalibrationState::deferred(16, 4).unwrap();
        let axis = RtAxis::NormalizedIndex {
            scale: Some("anchors".into()),
        };
        let residuals = golden_residuals();
        let written = CalibrationRecord {
            residuals: Some(&residuals),
            ..record(&state, &axis)
        }
        .to_json_string()
        .unwrap();
        let compact: String = written.split_whitespace().collect();
        let v7 = GOLDEN_V6.replace(r#""v6""#, r#""v7""#);
        let v7 = format!(r#"{},"mobility":null}}"#, v7.strip_suffix('}').unwrap());
        let v8 = v7
            .replace(r#""v7""#, r#""v8""#)
            .replace(r#""lookback":4}"#, r#""lookback":4,"smooth":null}"#);
        assert_eq!(compact, v8);
        assert_eq!(
            SavedCalibration::from_json_str(&v7).unwrap().calibration(),
            &state.snapshot()
        );
        let current = SavedCalibration::from_json_str(&written).unwrap();
        assert!(current.mobility.is_none());

        let read = SavedCalibration::from_json_str(GOLDEN_V6).unwrap();
        assert!(read.mobility.is_none());
        assert_eq!(read.calibration(), current.calibration());
        assert_eq!(read.calibration(), &state.snapshot());
        assert_eq!(read.library_rt_axis, axis);
        assert_eq!(
            serde_json::to_value(&read.residuals).unwrap(),
            serde_json::to_value(Some(&residuals)).unwrap()
        );
    }

    /// The state a reader rebuilds from the file is the state that was written:
    /// the same grid, the same fit, and so the same file when written again.
    #[test]
    fn a_written_state_reads_back_as_the_same_state() {
        let original = fitted_state();
        let json = record(&original, &RtAxis::Unspecified)
            .to_json_string()
            .unwrap();
        let read = SavedCalibration::from_json_str(&json).unwrap();
        let rebuilt = CalibrationState::from_snapshot(read.calibration()).unwrap();
        assert_eq!(rebuilt.grid_x_range(), (-25.0, 425.0));
        assert_eq!(rebuilt.saved_fit(), original.saved_fit());
        let rewritten = record(&rebuilt, &RtAxis::Unspecified)
            .to_json_string()
            .unwrap();
        assert_eq!(rewritten, json);
    }

    /// A smooth curve is not refit on load, so a search from the file uses the
    /// window of the search that wrote it.
    #[test]
    fn a_smooth_curve_reads_back_exactly() {
        let mut original = fitted_state();
        let path = original.saved_fit();
        let nodes = (0..5)
            .map(|i| [f64::from(i) * 97.3, 30.1 + f64::from(i) * 171.7, 8.0, 9.0])
            .collect();
        original
            .adopt(SmoothCurve {
                spread_seconds: 7.3,
                nodes,
            })
            .unwrap();
        assert_ne!(original.saved_fit(), path);
        let json = record(&original, &RtAxis::Unspecified)
            .to_json_string()
            .unwrap();
        let read = SavedCalibration::from_json_str(&json).unwrap();
        let rebuilt = CalibrationState::from_snapshot(read.calibration()).unwrap();
        assert_eq!(rebuilt.saved_fit(), original.saved_fit());
        assert_eq!(rebuilt.snapshot(), original.snapshot());
    }

    #[test]
    fn every_axis_round_trips_through_v8() {
        let state = fitted_state();
        for axis in [
            RtAxis::Absent,
            RtAxis::Seconds,
            RtAxis::NormalizedIndex { scale: None },
            RtAxis::NormalizedIndex {
                scale: Some("anchors".into()),
            },
            RtAxis::Unspecified,
        ] {
            let json = record(&state, &axis).to_json_string().unwrap();
            let read = SavedCalibration::from_json_str(&json).unwrap();
            assert_eq!(read.library_rt_axis, axis);
        }
    }

    #[test]
    fn the_fit_record_has_its_v6_shape() {
        let written = v8_json();
        assert_eq!(written["fit"]["status"], "fitted");
        let keys = |value: &serde_json::Value| -> Vec<String> {
            value.as_object().unwrap().keys().cloned().collect()
        };
        assert_eq!(
            keys(&written["fit"]),
            ["on_ridge", "path", "ridge", "status", "windows"]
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
    }

    /// Coordinates survive a write and a read bit for bit; without serde_json's
    /// `float_roundtrip` the parser may land one ulp away.
    #[test]
    fn coordinates_round_trip_exactly() {
        let value = 123.456_789_012_345_67_f64;
        let mut state = CalibrationState::new(4, (100.0, 200.0), (100.0, 200.0), 2).unwrap();
        let point = (LibraryRT(value), ObservedRTSeconds(value + 1.0), 1.0);
        state.update(std::iter::once(point)).unwrap();
        let json = record(&state, &RtAxis::Unspecified)
            .to_json_string()
            .unwrap();
        let read = SavedCalibration::from_json_str(&json).unwrap();
        assert_eq!(read.calibration().points[0][0].to_bits(), value.to_bits());
        assert_eq!(
            read.calibration().points[0][1].to_bits(),
            (value + 1.0).to_bits()
        );
    }

    /// A reader requires the `fit` key and skips its value, whatever it holds.
    #[test]
    fn the_fit_record_is_never_read() {
        let mut json = v8_json();
        json["fit"] = serde_json::json!({"stale": [1, 2, 3]});
        assert!(read(&json).is_ok());
    }

    /// Older versions included: v4 and v5 are no longer read.
    #[test]
    fn unknown_and_missing_versions_are_typed_errors() {
        for version in ["v3", "v4", "v5", "v9", "6"] {
            let mut json = v8_json();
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
        let mut json = v8_json();
        json.as_object_mut().unwrap().remove("version");
        assert!(matches!(
            read(&json),
            Err(CalibrationFileError::MissingVersion)
        ));
    }

    #[test]
    fn a_v8_file_must_have_the_v8_shape() {
        for key in [
            "fit",
            "residuals",
            "n_scored",
            "library_rt_axis",
            "mobility",
        ] {
            let mut json = v8_json();
            json.as_object_mut().unwrap().remove(key);
            assert_shape_error(&json, &format!("missing {key}"));
        }
        let mut json = v8_json();
        json["mobility"] = serde_json::json!({"samples":[]});
        assert_shape_error(&json, "mobility missing the fit key");
        let mut json = v8_json();
        json["mobility"] =
            serde_json::json!({"fit":null, "samples":[{"mz":600.,"charge":2,"ms1":null}]});
        assert_shape_error(&json, "sample missing the ms2 key");
        let mut json = v8_json();
        json["unexpected"] = serde_json::json!(1);
        assert_shape_error(&json, "top-level extra key");
        let mut json = v8_json();
        json["calibration"]["extra"] = serde_json::json!(1);
        assert_shape_error(&json, "snapshot extra key");
        let mut json = v8_json();
        json["calibration"]
            .as_object_mut()
            .unwrap()
            .remove("x_range");
        assert_shape_error(&json, "snapshot without its grid bounds");
        let mut json = v8_json();
        json["residuals"] = serde_json::json!({"anything": 1});
        assert_shape_error(&json, "residuals not in the v6 layout");
        for axis in [
            serde_json::json!({"kind": "unknown"}),
            serde_json::json!({"kind": "normalized_index", "scale": 42}),
        ] {
            let mut json = v8_json();
            json["library_rt_axis"] = axis;
            assert_shape_error(&json, "malformed axis");
        }
    }
}
