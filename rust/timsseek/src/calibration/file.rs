//! `calibration.json`: the record of a run's calibration. A reader gets the part
//! that places library RT in the run, [`SavedCalibration`].

use serde::{
    Deserialize,
    Serialize,
};
use timsquery::RtAxis;

use super::{
    Calibration,
    RtCalibration,
};
use crate::data_sources::reference_library::ReferenceLibrary;

/// The `version` this build writes, and the only one it reads.
pub const CALIBRATION_FORMAT_VERSION: &str = "v9";

/// Why a calibration file could not be read or written.
#[derive(Debug)]
pub enum CalibrationFileError {
    Io(std::io::Error),
    /// Not JSON, or not the layout its version has.
    Json(serde_json::Error),
    /// Another version, or none.
    UnsupportedVersion(Option<String>),
}

impl std::fmt::Display for CalibrationFileError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Io(error) => write!(f, "calibration file I/O: {error}"),
            Self::Json(error) => write!(f, "calibration file: {error}"),
            Self::UnsupportedVersion(version) => write!(
                f,
                "calibration file version {} cannot be read, only {CALIBRATION_FORMAT_VERSION}; \
                 run the search again",
                version.as_deref().unwrap_or("(none)")
            ),
        }
    }
}

impl std::error::Error for CalibrationFileError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            Self::Json(error) => Some(error),
            Self::UnsupportedVersion(_) => None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalibratedRun {
    pub rt_range_seconds: [f64; 2],
}

/// The library that was searched.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalibratedLibrary {
    pub n_entries: usize,
    /// What its retention times mean; the curve maps them to seconds.
    pub rt_axis: RtAxis,
}

#[derive(Serialize)]
struct CalibrationFile<'a> {
    version: &'static str,
    run: CalibratedRun,
    library: CalibratedLibrary,
    #[serde(flatten)]
    calibration: &'a Calibration,
}

impl Calibration {
    /// Writes `calibration.json`.
    ///
    /// # Errors
    ///
    /// Serialization or I/O failure.
    pub fn write(
        &self,
        rt_range_seconds: [f64; 2],
        library: &ReferenceLibrary,
        path: &std::path::Path,
    ) -> Result<(), CalibrationFileError> {
        let file = CalibrationFile {
            version: CALIBRATION_FORMAT_VERSION,
            run: CalibratedRun { rt_range_seconds },
            library: CalibratedLibrary {
                n_entries: library.len(),
                rt_axis: library.geometry().rt_axis().clone(),
            },
            calibration: self,
        };
        let json = serde_json::to_string_pretty(&file).map_err(CalibrationFileError::Json)?;
        std::fs::write(path, json).map_err(CalibrationFileError::Io)
    }
}

/// What a calibration file says about retention time.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct SavedCalibration {
    pub run: CalibratedRun,
    pub library: CalibratedLibrary,
    pub rt: RtCalibration,
}

impl SavedCalibration {
    /// Reads a calibration file and checks its provenance. The `Option<String>`
    /// is a reason to distrust the file, not an error: a calibration is only
    /// valid for the run it was fit on, and `raw_rt_range` (the RT span of the
    /// run it is about to be used on) is the one cheap way to catch the wrong
    /// file. `None` there means nothing verifies it, which also warns.
    ///
    /// # Errors
    ///
    /// I/O failure, another version, or a file that does not have this layout.
    pub fn read(
        path: &std::path::Path,
        raw_rt_range: Option<[f64; 2]>,
    ) -> Result<(Self, Option<String>), CalibrationFileError> {
        #[derive(Deserialize)]
        struct Version {
            version: Option<String>,
        }
        let json = std::fs::read_to_string(path).map_err(CalibrationFileError::Io)?;
        let Version { version } =
            serde_json::from_str(&json).map_err(CalibrationFileError::Json)?;
        if version.as_deref() != Some(CALIBRATION_FORMAT_VERSION) {
            return Err(CalibrationFileError::UnsupportedVersion(version));
        }
        let saved: Self = serde_json::from_str(&json).map_err(CalibrationFileError::Json)?;
        let warning = saved.run.provenance_warning(raw_rt_range);
        Ok((saved, warning))
    }
}

impl CalibratedRun {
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

#[cfg(test)]
mod tests {
    use serde_json::json;
    use timsquery::models::tolerance::{
        MobilityTolerance,
        MzTolerance,
    };

    use rt_calibration::{
        NoCurve,
        RtCurve,
        RtFit,
    };

    use super::*;
    use crate::calibration::{
        CalibrantTable,
        ErrorStats,
        FailedMzFit,
        GaussianUniform,
        GaussianUniformFailure,
        MobilityCalibration,
        MobilityFit,
        MzCalibration,
        MzErrorHistogram,
        MzFit,
    };

    fn calibration() -> Calibration {
        let errors = ErrorStats {
            mean: 0.5,
            stdev: 1.5,
            median: 0.25,
            mad: 1.0,
            n: 40,
        };
        let histogram = MzErrorHistogram {
            start_ppm: -2.0,
            bin_width_ppm: 2.0,
            counts: vec![15, 25],
            underflow: 0,
            overflow: 1,
        };
        let estimate = GaussianUniform {
            mu: 0.25,
            sigma: 1.5,
            background_fraction: 0.125,
            iterations: 12,
            converged: true,
            n: 40,
        };
        Calibration {
            calibrants: CalibrantTable {
                precursor_mz: vec![500.25, 612.5],
                charge: vec![2, 3],
                library_rt: vec![Some(-3.5), None],
                library_mobility: vec![Some(0.875), None],
                apex_seconds: vec![61.5, 90.25],
                ms1_mz_error_ppm: vec![Some(1.5), None],
                ms2_mz_error_ppm: vec![Some(-0.5), None],
                ms1_mobility: vec![Some(0.8125), None],
                ms2_mobility: vec![Some(0.84375), None],
                in_rt_window: vec![true, false],
                likely_real: vec![true, false],
            },
            rt: RtCalibration {
                fit: RtFit::Curve(
                    RtCurve::new(vec![-5.0, 5.0], vec![60.0, 160.0], vec![30.0, 40.0]).unwrap(),
                ),
            },
            ms1_mz: MzCalibration {
                fit: MzFit::GaussianUniform {
                    window: MzTolerance::Ppm((4.0, 5.0)),
                    estimate,
                },
                errors: errors.clone(),
                histogram: histogram.clone(),
            },
            ms2_mz: MzCalibration {
                fit: MzFit::Fallback {
                    window: MzTolerance::Ppm((15.0, 15.0)),
                    tried: FailedMzFit::GaussianUniform {
                        failure: GaussianUniformFailure::NotConverged,
                        n: 40,
                        estimate: None,
                    },
                },
                errors,
                histogram,
            },
            mobility: MobilityCalibration {
                fit: MobilityFit::at(1.0),
            },
            ms2_intensity_per_count: None,
        }
    }

    fn library() -> ReferenceLibrary {
        let builder = timsquery::models::TargetColumnsBuilder::with_capabilities(
            timsquery::models::TargetCapabilities::default_diann(),
        );
        ReferenceLibrary::try_from(timsquery::serde::TargetTable::Mzpaf {
            geom: builder
                .seal(timsquery::models::capabilities::DecoyPolicy::Never)
                .unwrap(),
            frag_intens: Some(Vec::new()),
        })
        .unwrap()
    }

    fn written(calibration: &Calibration) -> (tempfile::TempDir, std::path::PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("calibration.json");
        calibration.write([0.0, 1200.0], &library(), &path).unwrap();
        (dir, path)
    }

    /// Pins the layout: tools outside this repository read it.
    #[test]
    fn the_file_is_organized_by_what_was_calibrated() {
        let (_dir, path) = written(&calibration());
        let mut json: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        // The model's numbers come from a solver.
        let mobility = json["mobility"]["fit"].as_object_mut().unwrap();
        assert!(mobility.remove("corrected").unwrap().is_null());
        let curve = mobility.remove("curve").unwrap();
        for (key, fields) in [("coefficients", 5), ("counts", 2), ("width", 2)] {
            let value = &curve[key];
            let len = value
                .as_array()
                .map_or_else(|| value.as_object().unwrap().len(), Vec::len);
            assert_eq!(len, fields, "{key}");
        }
        let errors = json!({"mean": 0.5, "stdev": 1.5, "median": 0.25, "mad": 1.0, "n": 40});
        let histogram = json!({
            "start_ppm": -2.0, "bin_width_ppm": 2.0, "counts": [15, 25],
            "underflow": 0, "overflow": 1,
        });
        assert_eq!(
            json,
            json!({
                "version": "v9",
                "run": {"rt_range_seconds": [0.0, 1200.0]},
                "library": {
                    "n_entries": 0,
                    "rt_axis": serde_json::to_value(library().geometry().rt_axis()).unwrap(),
                },
                "calibrants": {
                    "precursor_mz": [500.25, 612.5],
                    "charge": [2, 3],
                    "library_rt": [-3.5, null],
                    "library_mobility": [0.875, null],
                    "apex_seconds": [61.5, 90.25],
                    "ms1_mz_error_ppm": [1.5, null],
                    "ms2_mz_error_ppm": [-0.5, null],
                    "ms1_mobility": [0.8125, null],
                    "ms2_mobility": [0.84375, null],
                    "in_rt_window": [true, false],
                    "likely_real": [true, false],
                },
                "rt": {"fit": {
                    "kind": "curve",
                    "library_rt": [-5.0, 5.0],
                    "center_seconds": [60.0, 160.0],
                    "half_width_seconds": [30.0, 40.0],
                }},
                "ms1_mz": {
                    "fit": {
                        "kind": "gaussian_uniform",
                        "window": {"Ppm": [4.0, 5.0]},
                        "estimate": {
                            "mu": 0.25, "sigma": 1.5, "background_fraction": 0.125,
                            "iterations": 12, "converged": true, "n": 40,
                        },
                    },
                    "errors": errors.clone(),
                    "histogram": histogram.clone(),
                },
                "ms2_mz": {
                    "fit": {
                        "kind": "fallback",
                        "window": {"Ppm": [15.0, 15.0]},
                        "tried": {
                            "kind": "gaussian_uniform", "failure": "not_converged",
                            "n": 40, "estimate": null,
                        },
                    },
                    "errors": errors,
                    "histogram": histogram,
                },
                "mobility": {"fit": {"kind": "fitted", "window": "Unrestricted"}},
                "ms2_intensity_per_count": null,
            })
        );
    }

    #[test]
    fn a_reader_gets_the_curve_that_was_written() {
        let whole_run = Calibration {
            rt: RtCalibration {
                fit: RtFit::WholeRun {
                    reason: NoCurve::NotRising,
                },
            },
            mobility: MobilityCalibration {
                fit: MobilityFit::Configured {
                    window: MobilityTolerance::Unrestricted,
                },
            },
            ..calibration()
        };
        for calibration in [calibration(), whole_run] {
            let (_dir, path) = written(&calibration);
            let (saved, warning) = SavedCalibration::read(&path, Some([0.0, 1200.0])).unwrap();
            assert_eq!(warning, None);
            assert_eq!(saved.rt, calibration.rt);
            assert_eq!(saved.run.rt_range_seconds, [0.0, 1200.0]);
            let (_, warning) = SavedCalibration::read(&path, Some([5000.0, 6000.0])).unwrap();
            assert!(warning.unwrap().contains("different run"));
        }
    }

    #[test]
    fn another_version_and_a_curve_no_fit_gives_are_refused() {
        let (_dir, path) = written(&calibration());
        let edited = |from: &str, to: &str| {
            let json = std::fs::read_to_string(&path).unwrap();
            assert!(json.contains(from));
            let edited = path.with_extension("edited");
            std::fs::write(&edited, json.replacen(from, to, 1)).unwrap();
            SavedCalibration::read(&edited, None).unwrap_err()
        };
        let old = edited("\"v9\"", "\"v8\"");
        assert!(old.to_string().contains("run the search again"), "{old}");
        let falling = edited("160.0", "10.0");
        assert!(
            matches!(falling, CalibrationFileError::Json(_)),
            "{falling}"
        );
    }
}
