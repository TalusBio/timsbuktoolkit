//! `calibration.json`: the in-memory [`SavedCalibration`] and its file I/O.
//!
//! Every wire type here is private and named for its version. A reader parses
//! the `version` key into a [`VersionedFile`] variant, whose one conversion
//! builds the [`SavedCalibration`]; an unknown version is a typed error. Writers
//! emit [`Current`], so code that writes a file does not change when the format
//! does. A new version is one more wire tree, one [`VersionedFile`] variant that
//! converts into [`SavedCalibration`], and a new [`Current`].
use super::{
    DerivationParams,
    DimensionErrors,
    ErrorStats,
    FloorsTriplet,
    MzErrorHistogram,
    MzErrorHistograms,
    MzFit,
    MzFitFailure,
    MzFitOutcome,
    MzFits,
    ResidualBlock,
    SigmaTriplet,
};
use calibrt::{
    CalibrationSnapshot,
    CalibrationState,
    RtAxis,
    SavedFit,
    SavedRidgeColumn,
};
use timsquery::Tolerance;
use timsquery::models::tolerance::{
    MobilityTolerance,
    MzTolerance,
    QuadTolerance,
    RtTolerance,
};

/// The `version` tag [`SavedCalibration::write`] emits.
pub const CALIBRATION_FORMAT_VERSION: &str = Current::TAG;

/// The layout writers emit. A version bump points this at the new layout.
type Current = FileV6;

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
    /// The body parses but contradicts itself.
    Inconsistent {
        version: &'static str,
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
                "Unsupported calibration version: {version} (expected \
                 {CALIBRATION_FORMAT_VERSION})"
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

/// A calibration file, in memory.
///
/// The snapshot is the grid's own record and the authoritative record of the
/// fit: loaders recompute the curve and the ridge widths by refitting it, so no
/// search can use a curve that disagrees with the points that produced it. Both
/// it and the fit record are read-only; [`Self::write`] derives the fit from the
/// snapshot every time, so neither a caller nor a stale file can put a fit on
/// disk that its points do not produce.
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
    /// `None` when the snapshot does not refit to a curve: too few points, or none.
    fit: Option<SavedFit>,
}

impl SavedCalibration {
    /// Assemble a record with its fit derived from `calibration` exactly as a
    /// loader would refit it.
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
            fit: derive_fit(&calibration),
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

    /// The fit the file recorded, or the one [`Self::new`] derived. `None` when
    /// the snapshot does not refit to a curve.
    pub fn fit(&self) -> Option<&SavedFit> {
        self.fit.as_ref()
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
    /// Invalid JSON, a missing or unknown version, a body that does not match
    /// its version's layout, or a fit that contradicts its snapshot.
    pub fn from_json_str(json: &str) -> Result<Self, CalibrationFileError> {
        let value: serde_json::Value =
            serde_json::from_str(json).map_err(CalibrationFileError::Json)?;
        VersionedFile::try_from(value)?.into_saved()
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

    /// Serialize in the current version. The fit is re-derived from the
    /// snapshot, never copied from `self`.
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

/// Refit `snapshot` the way a loader does. `None` when it yields no curve.
fn derive_fit(snapshot: &CalibrationSnapshot) -> Option<SavedFit> {
    CalibrationState::from_snapshot(snapshot)
        .ok()
        .and_then(|state| state.saved_fit())
}

/// Every version a reader accepts, each holding that version's body.
enum VersionedFile {
    V6(FileV6),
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
        let body = serde_json::Value::Object(object);
        match tag.as_str() {
            FileV6::TAG => FileV6::from_body(body).map(Self::V6).map_err(|source| {
                CalibrationFileError::Shape {
                    version: FileV6::TAG,
                    source,
                }
            }),
            _ => Err(CalibrationFileError::UnsupportedVersion(tag)),
        }
    }
}

impl VersionedFile {
    fn into_saved(self) -> Result<SavedCalibration, CalibrationFileError> {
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

/// Serde makes `Option` fields implicitly optional; going through a
/// `deserialize_with` makes the key required while still accepting `null`.
fn required_nullable<'de, D, T>(deserializer: D) -> Result<Option<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: serde::Deserialize<'de>,
{
    <Option<T> as serde::Deserialize>::deserialize(deserializer)
}

// v6. Every key is required (nullable ones are written as `null`), no other key
// is allowed, every struct is a JSON object, and the tolerance enums accept only
// their canonical tags.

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

impl FileV6 {
    /// Where a v6 body may hold a JSON array (`*` matches any key or index).
    /// Everywhere else an array would be a struct written positionally, which
    /// serde would otherwise accept.
    const ARRAY_PATHS: &[&[&str]] = &[
        &["rt_range_seconds"],
        &["calibration", "points"],
        &["calibration", "points", "*"],
        &["fit", "path"],
        &["fit", "path", "*"],
        &["fit", "ridge"],
        &["fit", "ridge", "*", "library_rt_bounds"],
        &["fit", "on_ridge"],
        &["residuals", "mz_error_histograms", "*", "counts"],
        &["residuals", "tolerance", "*", "*"],
    ];
    const TAG: &'static str = "v6";

    fn from_body(body: serde_json::Value) -> Result<Self, serde_json::Error> {
        check_arrays(&body, Self::ARRAY_PATHS)?;
        serde_json::from_value(body)
    }

    fn into_saved(self) -> Result<SavedCalibration, CalibrationFileError> {
        let Self {
            rt_range_seconds,
            library_rt_axis,
            calibration,
            rt_tolerance_minutes,
            residuals,
            n_scored,
            fit,
        } = self;
        let calibration = CalibrationSnapshot {
            points: calibration.points,
            grid_size: calibration.grid_size,
            lookback: calibration.lookback,
        };
        let fit = match fit {
            FitV6::Fitted {
                path,
                ridge,
                on_ridge,
            } => {
                let fit = SavedFit {
                    path,
                    ridge: ridge.into_iter().map(SavedRidgeColumn::from).collect(),
                    on_ridge,
                };
                check_fit(&fit, &calibration).map_err(|reason| {
                    CalibrationFileError::Inconsistent {
                        version: Self::TAG,
                        reason,
                    }
                })?;
                Some(fit)
            }
            FitV6::NoCurve {} => None,
        };
        Ok(SavedCalibration {
            rt_range_seconds,
            library_rt_axis: RtAxis::from(library_rt_axis),
            calibration,
            rt_tolerance_minutes,
            residuals: residuals.map(ResidualBlock::from),
            n_scored,
            fit,
        })
    }
}

impl From<&SavedCalibration> for FileV6 {
    fn from(saved: &SavedCalibration) -> Self {
        let SavedCalibration {
            rt_range_seconds,
            library_rt_axis,
            calibration,
            rt_tolerance_minutes,
            residuals,
            n_scored,
            fit: _,
        } = saved;
        Self {
            rt_range_seconds: *rt_range_seconds,
            library_rt_axis: AxisV6::from(library_rt_axis),
            calibration: SnapshotV6 {
                points: calibration.points.clone(),
                grid_size: calibration.grid_size,
                lookback: calibration.lookback,
            },
            rt_tolerance_minutes: *rt_tolerance_minutes,
            residuals: residuals.as_ref().map(ResidualsV6::from),
            n_scored: *n_scored,
            fit: FitV6::from(derive_fit(calibration)),
        }
    }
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
            ridge: ridge.into_iter().map(RidgeColumnV6::from).collect(),
            on_ridge,
        }
    }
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

impl From<RidgeColumnV6> for SavedRidgeColumn {
    fn from(column: RidgeColumnV6) -> Self {
        let RidgeColumnV6 {
            library_rt,
            library_rt_bounds,
            half_width_seconds,
            ridge_weight,
            column_weight,
        } = column;
        Self {
            library_rt,
            library_rt_bounds,
            half_width_seconds,
            ridge_weight,
            column_weight,
        }
    }
}

impl From<SavedRidgeColumn> for RidgeColumnV6 {
    fn from(column: SavedRidgeColumn) -> Self {
        let SavedRidgeColumn {
            library_rt,
            library_rt_bounds,
            half_width_seconds,
            ridge_weight,
            column_weight,
        } = column;
        Self {
            library_rt,
            library_rt_bounds,
            half_width_seconds,
            ridge_weight,
            column_weight,
        }
    }
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct ResidualsV6 {
    errors: ErrorsV6,
    #[serde(deserialize_with = "required_nullable")]
    mz_error_histograms: Option<HistogramsV6>,
    #[serde(deserialize_with = "required_nullable")]
    mz_fits: Option<MzFitsV6>,
    #[serde(deserialize_with = "required_nullable")]
    poisson_gain: Option<f64>,
    derivation: DerivationV6,
    tolerance: ToleranceV6,
}

impl From<ResidualsV6> for ResidualBlock {
    fn from(wire: ResidualsV6) -> Self {
        let ResidualsV6 {
            errors,
            mz_error_histograms,
            mz_fits,
            poisson_gain,
            derivation,
            tolerance,
        } = wire;
        Self {
            errors: DimensionErrors {
                ms1_mz_ppm: stats(&errors.ms1_mz_ppm),
                ms2_mz_ppm: stats(&errors.ms2_mz_ppm),
                mobility_pct: stats(&errors.mobility_pct),
                rt_seconds: stats(&errors.rt_seconds),
            },
            mz_error_histograms: mz_error_histograms.map(|histograms| MzErrorHistograms {
                ms1: histogram(histograms.ms1),
                ms2: histogram(histograms.ms2),
            }),
            mz_fits: mz_fits.map(|fits| MzFits {
                ms1: fit_outcome(fits.ms1),
                ms2: fit_outcome(fits.ms2),
            }),
            poisson_gain,
            derivation: DerivationParams {
                method: derivation.method,
                sigma: SigmaTriplet {
                    mz: derivation.sigma.mz,
                    mobility: derivation.sigma.mobility,
                    rt: derivation.sigma.rt,
                },
                floors: FloorsTriplet {
                    mobility_pct: derivation.floors.mobility_pct,
                    rt_minutes: derivation.floors.rt_minutes,
                },
            },
            tolerance: Tolerance {
                ms1: mz_tolerance(tolerance.ms1),
                ms2: mz_tolerance(tolerance.ms2),
                rt: match tolerance.rt {
                    RtToleranceV6::Minutes(window) => RtTolerance::Minutes(window),
                    RtToleranceV6::Pct(window) => RtTolerance::Pct(window),
                    RtToleranceV6::Unrestricted => RtTolerance::Unrestricted,
                },
                mobility: match tolerance.mobility {
                    MobilityToleranceV6::Absolute(window) => MobilityTolerance::Absolute(window),
                    MobilityToleranceV6::Pct(window) => MobilityTolerance::Pct(window),
                    MobilityToleranceV6::Unrestricted => MobilityTolerance::Unrestricted,
                },
                quad: match tolerance.quad {
                    QuadToleranceV6::Absolute(window) => QuadTolerance::Absolute(window),
                },
            },
        }
    }
}

impl From<&ResidualBlock> for ResidualsV6 {
    fn from(block: &ResidualBlock) -> Self {
        let ResidualBlock {
            errors,
            mz_error_histograms,
            mz_fits,
            poisson_gain,
            derivation,
            tolerance,
        } = block;
        Self {
            errors: ErrorsV6 {
                ms1_mz_ppm: stats_v6(&errors.ms1_mz_ppm),
                ms2_mz_ppm: stats_v6(&errors.ms2_mz_ppm),
                mobility_pct: stats_v6(&errors.mobility_pct),
                rt_seconds: stats_v6(&errors.rt_seconds),
            },
            mz_error_histograms: mz_error_histograms.as_ref().map(|histograms| HistogramsV6 {
                ms1: histogram_v6(&histograms.ms1),
                ms2: histogram_v6(&histograms.ms2),
            }),
            mz_fits: mz_fits.map(|fits| MzFitsV6 {
                ms1: fit_outcome_v6(fits.ms1),
                ms2: fit_outcome_v6(fits.ms2),
            }),
            poisson_gain: *poisson_gain,
            derivation: DerivationV6 {
                method: derivation.method.clone(),
                sigma: SigmaV6 {
                    mz: derivation.sigma.mz,
                    mobility: derivation.sigma.mobility,
                    rt: derivation.sigma.rt,
                },
                floors: FloorsV6 {
                    mobility_pct: derivation.floors.mobility_pct,
                    rt_minutes: derivation.floors.rt_minutes,
                },
            },
            tolerance: ToleranceV6 {
                ms1: mz_tolerance_v6(tolerance.ms1),
                ms2: mz_tolerance_v6(tolerance.ms2),
                rt: match tolerance.rt {
                    RtTolerance::Minutes(window) => RtToleranceV6::Minutes(window),
                    RtTolerance::Pct(window) => RtToleranceV6::Pct(window),
                    RtTolerance::Unrestricted => RtToleranceV6::Unrestricted,
                },
                mobility: match tolerance.mobility {
                    MobilityTolerance::Absolute(window) => MobilityToleranceV6::Absolute(window),
                    MobilityTolerance::Pct(window) => MobilityToleranceV6::Pct(window),
                    MobilityTolerance::Unrestricted => MobilityToleranceV6::Unrestricted,
                },
                quad: match tolerance.quad {
                    QuadTolerance::Absolute(window) => QuadToleranceV6::Absolute(window),
                },
            },
        }
    }
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct ErrorsV6 {
    ms1_mz_ppm: StatsV6,
    ms2_mz_ppm: StatsV6,
    mobility_pct: StatsV6,
    rt_seconds: StatsV6,
}

#[derive(Clone, Copy, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct StatsV6 {
    mean: f32,
    stdev: f32,
    median: f32,
    mad: f32,
    n: usize,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct HistogramsV6 {
    ms1: HistogramV6,
    ms2: HistogramV6,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct HistogramV6 {
    start_ppm: f64,
    bin_width_ppm: f64,
    counts: Vec<u32>,
    underflow: u32,
    overflow: u32,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct MzFitsV6 {
    ms1: MzFitOutcomeV6,
    ms2: MzFitOutcomeV6,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
enum MzFitOutcomeV6 {
    Fitted(MzFitV6),
    Fallback {
        reason: MzFitFailureV6,
        n: usize,
        #[serde(deserialize_with = "required_nullable")]
        estimate: Option<MzFitV6>,
    },
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct MzFitV6 {
    mu: f64,
    sigma: f64,
    background_fraction: f64,
    iterations: u16,
    converged: bool,
    n: usize,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
enum MzFitFailureV6 {
    NoSharedPpmWindow,
    InvalidWindow,
    TooFewSamples,
    CollapsedSigma,
    BackgroundDominated,
    GaussianSpansWindow,
    NoEvidenceAgainstUniform,
    WindowDoesNotOverlap,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct DerivationV6 {
    method: String,
    sigma: SigmaV6,
    floors: FloorsV6,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct SigmaV6 {
    mz: f32,
    mobility: f32,
    rt: f32,
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct FloorsV6 {
    mobility_pct: f32,
    rt_minutes: f32,
}

/// Separate `ms1` and `ms2`, all five keys required.
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct ToleranceV6 {
    ms1: MzToleranceV6,
    ms2: MzToleranceV6,
    rt: RtToleranceV6,
    mobility: MobilityToleranceV6,
    quad: QuadToleranceV6,
}

#[derive(serde::Serialize, serde::Deserialize)]
enum MzToleranceV6 {
    Absolute((f64, f64)),
    Ppm((f64, f64)),
}

#[derive(serde::Serialize, serde::Deserialize)]
enum RtToleranceV6 {
    Minutes((f32, f32)),
    Pct((f32, f32)),
    Unrestricted,
}

#[derive(serde::Serialize, serde::Deserialize)]
enum MobilityToleranceV6 {
    Absolute((f32, f32)),
    Pct((f32, f32)),
    Unrestricted,
}

#[derive(serde::Serialize, serde::Deserialize)]
enum QuadToleranceV6 {
    Absolute((f32, f32)),
}

fn stats(wire: &StatsV6) -> ErrorStats {
    let StatsV6 {
        mean,
        stdev,
        median,
        mad,
        n,
    } = *wire;
    ErrorStats {
        mean,
        stdev,
        median,
        mad,
        n,
    }
}

fn stats_v6(stats: &ErrorStats) -> StatsV6 {
    let ErrorStats {
        mean,
        stdev,
        median,
        mad,
        n,
    } = *stats;
    StatsV6 {
        mean,
        stdev,
        median,
        mad,
        n,
    }
}

fn histogram(wire: HistogramV6) -> MzErrorHistogram {
    let HistogramV6 {
        start_ppm,
        bin_width_ppm,
        counts,
        underflow,
        overflow,
    } = wire;
    MzErrorHistogram {
        start_ppm,
        bin_width_ppm,
        counts,
        underflow,
        overflow,
    }
}

fn histogram_v6(histogram: &MzErrorHistogram) -> HistogramV6 {
    let MzErrorHistogram {
        start_ppm,
        bin_width_ppm,
        counts,
        underflow,
        overflow,
    } = histogram;
    HistogramV6 {
        start_ppm: *start_ppm,
        bin_width_ppm: *bin_width_ppm,
        counts: counts.clone(),
        underflow: *underflow,
        overflow: *overflow,
    }
}

fn mz_fit(wire: MzFitV6) -> MzFit {
    let MzFitV6 {
        mu,
        sigma,
        background_fraction,
        iterations,
        converged,
        n,
    } = wire;
    MzFit {
        mu,
        sigma,
        background_fraction,
        iterations,
        converged,
        n,
    }
}

fn mz_fit_v6(fit: MzFit) -> MzFitV6 {
    let MzFit {
        mu,
        sigma,
        background_fraction,
        iterations,
        converged,
        n,
    } = fit;
    MzFitV6 {
        mu,
        sigma,
        background_fraction,
        iterations,
        converged,
        n,
    }
}

fn fit_outcome(wire: MzFitOutcomeV6) -> MzFitOutcome {
    match wire {
        MzFitOutcomeV6::Fitted(fit) => MzFitOutcome::Fitted(mz_fit(fit)),
        MzFitOutcomeV6::Fallback {
            reason,
            n,
            estimate,
        } => MzFitOutcome::Fallback {
            reason: match reason {
                MzFitFailureV6::NoSharedPpmWindow => MzFitFailure::NoSharedPpmWindow,
                MzFitFailureV6::InvalidWindow => MzFitFailure::InvalidWindow,
                MzFitFailureV6::TooFewSamples => MzFitFailure::TooFewSamples,
                MzFitFailureV6::CollapsedSigma => MzFitFailure::CollapsedSigma,
                MzFitFailureV6::BackgroundDominated => MzFitFailure::BackgroundDominated,
                MzFitFailureV6::GaussianSpansWindow => MzFitFailure::GaussianSpansWindow,
                MzFitFailureV6::NoEvidenceAgainstUniform => MzFitFailure::NoEvidenceAgainstUniform,
                MzFitFailureV6::WindowDoesNotOverlap => MzFitFailure::WindowDoesNotOverlap,
            },
            n,
            estimate: estimate.map(mz_fit),
        },
    }
}

fn fit_outcome_v6(outcome: MzFitOutcome) -> MzFitOutcomeV6 {
    match outcome {
        MzFitOutcome::Fitted(fit) => MzFitOutcomeV6::Fitted(mz_fit_v6(fit)),
        MzFitOutcome::Fallback {
            reason,
            n,
            estimate,
        } => MzFitOutcomeV6::Fallback {
            reason: match reason {
                MzFitFailure::NoSharedPpmWindow => MzFitFailureV6::NoSharedPpmWindow,
                MzFitFailure::InvalidWindow => MzFitFailureV6::InvalidWindow,
                MzFitFailure::TooFewSamples => MzFitFailureV6::TooFewSamples,
                MzFitFailure::CollapsedSigma => MzFitFailureV6::CollapsedSigma,
                MzFitFailure::BackgroundDominated => MzFitFailureV6::BackgroundDominated,
                MzFitFailure::GaussianSpansWindow => MzFitFailureV6::GaussianSpansWindow,
                MzFitFailure::NoEvidenceAgainstUniform => MzFitFailureV6::NoEvidenceAgainstUniform,
                MzFitFailure::WindowDoesNotOverlap => MzFitFailureV6::WindowDoesNotOverlap,
            },
            n,
            estimate: estimate.map(mz_fit_v6),
        },
    }
}

fn mz_tolerance(wire: MzToleranceV6) -> MzTolerance {
    match wire {
        MzToleranceV6::Absolute(window) => MzTolerance::Absolute(window),
        MzToleranceV6::Ppm(window) => MzTolerance::Ppm(window),
    }
}

fn mz_tolerance_v6(tolerance: MzTolerance) -> MzToleranceV6 {
    match tolerance {
        MzTolerance::Absolute(window) => MzToleranceV6::Absolute(window),
        MzTolerance::Ppm(window) => MzToleranceV6::Ppm(window),
    }
}

/// The structural checks a reader can make on a recorded fit without refitting.
fn check_fit(fit: &SavedFit, snapshot: &CalibrationSnapshot) -> Result<(), String> {
    if fit.on_ridge.len() != snapshot.points.len() {
        return Err(format!(
            "fit.on_ridge has {} flags for {} calibration points",
            fit.on_ridge.len(),
            snapshot.points.len()
        ));
    }
    if fit.path.len() < 2 {
        return Err(format!(
            "a fitted path needs at least 2 nodes, got {}",
            fit.path.len()
        ));
    }
    Ok(())
}

/// Serde accepts a struct written as a positional array. Rejects an array
/// anywhere `allowed` does not list; one walk covers every nested struct.
fn check_arrays(body: &serde_json::Value, allowed: &[&[&str]]) -> Result<(), serde_json::Error> {
    let is_allowed = |path: &[String]| allowed.iter().any(|pattern| matches_at(pattern, path));
    let mut pending: Vec<(&serde_json::Value, Vec<String>)> = vec![(body, Vec::new())];
    while let Some((value, path)) = pending.pop() {
        match value {
            serde_json::Value::Array(items) => {
                if !is_allowed(&path) {
                    return Err(serde::de::Error::custom(format!(
                        "/{} is an array; expected an object or a scalar there",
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
        let json: serde_json::Value = serde_json::from_str(
            &fitted()
                .with_library_rt_axis(RtAxis::NormalizedIndex {
                    scale: Some("anchors".into()),
                })
                .to_json_string()
                .unwrap(),
        )
        .unwrap();
        assert_eq!(
            json["library_rt_axis"],
            serde_json::json!({"kind": "normalized_index", "scale": "anchors"})
        );
    }

    #[test]
    fn a_v6_file_round_trips() {
        let original = fitted();
        let fit = original.fit().expect("the fixture fits a curve");
        assert_eq!(fit.on_ridge.len(), 42);
        assert_eq!(fit.on_ridge[40..], [false, false], "outliers");
        assert!(fit.on_ridge[..40].iter().all(|&on| on), "the line itself");

        let json = original.to_json_string().unwrap();
        let written: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert_eq!(written["version"], CALIBRATION_FORMAT_VERSION);
        let read = SavedCalibration::from_json_str(&json).unwrap();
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
        let read = SavedCalibration::from_json_str(&saved.to_json_string().unwrap()).unwrap();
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
        let read = read(&json).unwrap();
        assert_ne!(read.fit(), fitted().fit(), "the stale record was read");
        let rewritten: serde_json::Value =
            serde_json::from_str(&read.to_json_string().unwrap()).unwrap();
        assert_eq!(rewritten["fit"], original);
    }

    #[test]
    fn a_v6_file_without_a_curve_says_so() {
        let saved = SavedCalibration::new(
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
        assert_eq!(saved.fit(), None);
        let json: serde_json::Value =
            serde_json::from_str(&saved.to_json_string().unwrap()).unwrap();
        assert_eq!(json["fit"], serde_json::json!({"status": "no_curve"}));
        assert_eq!(json["residuals"], serde_json::Value::Null, "present, null");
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
        json["fit"].as_object_mut().unwrap().remove("on_ridge");
        assert_shape_error(&json, "missing fit.on_ridge");

        // Unknown keys anywhere in the v6 tree.
        let mut json = v6_json();
        json["unexpected"] = serde_json::json!(1);
        assert_shape_error(&json, "top-level extra key");
        let mut json = v6_json();
        json["calibration"]["extra"] = serde_json::json!(1);
        assert_shape_error(&json, "snapshot extra key");
        let mut json = v6_json();
        json["library_rt_axis"]["extra"] = serde_json::json!(1);
        assert_shape_error(&json, "axis extra key");
        let mut json = v6_json();
        json["library_rt_axis"] = serde_json::json!({"kind": "seconds", "scale": "x"});
        assert_shape_error(&json, "unit axis with a payload");
        let mut json = v6_json();
        json["fit"]["ridge"][0]["extra"] = serde_json::json!(1);
        assert_shape_error(&json, "ridge column extra key");
        let mut json = v6_json();
        json["fit"]["extra"] = serde_json::json!(1);
        assert_shape_error(&json, "fitted extra key");
        let mut json = v6_json();
        json["fit"] = serde_json::json!({"status": "no_curve", "path": []});
        assert_shape_error(&json, "no_curve with a path");

        let mut json = v6_json();
        json["residuals"] = serde_json::json!({"anything": 1});
        assert_shape_error(&json, "residuals not in the v6 layout");

        let mut json = v6_json();
        json["fit"]["on_ridge"].as_array_mut().unwrap().pop();
        assert!(matches!(
            read(&json),
            Err(CalibrationFileError::Inconsistent { .. })
        ));
    }

    /// Serde reads a struct from a positional array; v6 refuses that for every
    /// named struct, while the arrays v6 does define still parse.
    #[test]
    fn v6_structs_must_be_json_objects() {
        assert!(read(&v6_json()).is_ok());
        let mut json = v6_json();
        let snapshot = json["calibration"].clone();
        json["calibration"] = serde_json::json!([snapshot["points"], 16, 4]);
        assert_shape_error(&json, "positional snapshot");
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
        assert_shape_error(&json, "positional ridge column");
    }

    #[test]
    fn malformed_axis_is_rejected_at_deserialization() {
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
