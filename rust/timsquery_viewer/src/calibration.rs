//! The RT calibration the viewer projects library RT with.
//!
//! The viewer fits nothing: it loads a search's `calibration.json`, or restores
//! the snapshot its session store kept, and maps a precursor's library RT to
//! acquisition seconds for extraction and the "Calibrated RT" reference line.

use eframe::egui;

use calibrt::{
    CalibrationState,
    LibraryRT,
};
use timsseek::rt_calibration::SavedCalibration;

/// A loaded RT calibration and the library RT axis it was fit on.
pub struct ViewerCalibration {
    pub library_rt_axis: timsquery::RtAxis,
    /// `None` when nothing is loaded, or the file holds no RT fit (an m/z-only
    /// calibration).
    pub calibration_state: Option<CalibrationState>,
}

impl Default for ViewerCalibration {
    fn default() -> Self {
        Self {
            library_rt_axis: timsquery::RtAxis::Unspecified,
            calibration_state: None,
        }
    }
}

impl ViewerCalibration {
    /// Reconstruct from a persisted snapshot (app state restore).
    pub fn from_snapshot(
        snapshot: Option<calibrt::CalibrationSnapshot>,
        axis: Option<timsquery::RtAxis>,
    ) -> Self {
        let (Some(snapshot), Some(axis)) = (snapshot, axis) else {
            return Self::default();
        };
        match CalibrationState::from_snapshot(&snapshot) {
            Ok(state) => Self {
                library_rt_axis: axis,
                calibration_state: Some(state),
            },
            Err(error) => {
                tracing::warn!("Dropping the saved calibration: it does not rebuild: {error:?}");
                Self::default()
            }
        }
    }

    /// The fitted state's snapshot, for the session store. `None` without
    /// calibrant points: there is nothing to restore.
    pub fn snapshot_for_persistence(&self) -> Option<calibrt::CalibrationSnapshot> {
        let state = self.calibration_state.as_ref()?;
        if state.fit_points().is_empty() {
            return None;
        }
        Some(state.snapshot())
    }

    /// Acquisition seconds for `library_rt` on `axis`, or `None` without a
    /// fitted curve on that axis. Out-of-range library RT extrapolates.
    pub fn project(&self, library_rt: f32, axis: &timsquery::RtAxis) -> Option<f64> {
        if &self.library_rt_axis != axis {
            return None;
        }
        let curve = self.calibration_state.as_ref()?.curve()?;
        match curve.predict(LibraryRT(f64::from(library_rt))) {
            Ok(seconds) => Some(seconds.0),
            Err(calibrt::CalibRtError::OutOfBounds(seconds)) => Some(seconds),
            Err(_) => None,
        }
    }

    /// Load a saved calibration, returning the provenance warning if the file
    /// may not belong to the loaded raw run.
    pub fn load_from_file(
        &mut self,
        path: &std::path::Path,
        raw_rt_range: Option<[f64; 2]>,
    ) -> Result<Option<String>, String> {
        let (saved, warning) =
            SavedCalibration::read(path, raw_rt_range).map_err(|error| error.to_string())?;
        self.calibration_state = match CalibrationState::from_snapshot(saved.calibration()) {
            Ok(state) => Some(state),
            // An m/z-only calibration: no RT fit to rebuild.
            Err(calibrt::CalibRtError::NoPoints) => None,
            Err(error) => return Err(format!("calibration grid does not rebuild: {error:?}")),
        };
        self.library_rt_axis = saved.library_rt_axis;
        Ok(warning)
    }

    /// Load button and a one-line status of what is loaded.
    pub fn render_panel(&mut self, ui: &mut egui::Ui, indexed_data: &crate::app::IndexedDataState) {
        if ui.button("Load calibration.json").clicked()
            && let Some(path) = rfd::FileDialog::new()
                .add_filter("JSON", &["json"])
                .pick_file()
        {
            let raw_rt_range = match indexed_data {
                crate::app::IndexedDataState::Loaded { index, .. } => {
                    let (rt_min_ms, rt_max_ms) = index.ms1_cycle_mapping().range_milis();
                    Some([rt_min_ms as f64 / 1000.0, rt_max_ms as f64 / 1000.0])
                }
                _ => None,
            };
            match self.load_from_file(&path, raw_rt_range) {
                Ok(Some(warning)) => tracing::warn!("{}", warning),
                Ok(None) => tracing::info!("Calibration loaded from {:?}", path),
                Err(e) => tracing::error!("Failed to load calibration: {}", e),
            }
        }
        ui.label(match &self.calibration_state {
            Some(state) if state.curve().is_some() => format!(
                "RT curve on {} calibrants, library axis {}",
                state.fit_points().len(),
                self.library_rt_axis
            ),
            Some(_) => "Loaded calibration has no RT curve".to_owned(),
            None => "No RT calibration loaded: library RT is not projected".to_owned(),
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use calibrt::ObservedRTSeconds;
    use timsquery::Tolerance;
    use timsseek::rt_calibration::{
        CalibrationRecord,
        CalibrationResult,
        DerivationParams,
        ErrorStats,
    };

    fn temp_path(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("tbtk-viewer-{name}-{}.json", std::process::id()))
    }

    #[test]
    fn loading_mass_only_calibration_clears_previous_rt_fit() {
        let mut grid = CalibrationState::deferred(10, 3).unwrap();
        grid.refit(10, [(0.0, 30.0), (100.0, 180.0)].into_iter())
            .unwrap();
        assert!(grid.curve().is_some());
        let mut viewer = ViewerCalibration {
            library_rt_axis: timsquery::RtAxis::Unspecified,
            calibration_state: Some(grid),
        };
        let calibration = CalibrationResult::from_measurements(
            CalibrationState::deferred(10, 3).unwrap(),
            &Tolerance::default(),
            &timscentroid::rt_mapping::CycleToRTMapping::new(vec![0, 600_000]),
            [&[2.0, 3.0], &[-4.0, -2.0]],
            ErrorStats::default(),
            ErrorStats::default(),
            DerivationParams::default(),
        )
        .with_rt_axis(&timsquery::RtAxis::Absent);
        let path = temp_path("mass-calibration");
        calibration.save_json([0.0, 600.0], 2, &path).unwrap();
        let loaded = viewer.load_from_file(&path, None);
        std::fs::remove_file(&path).unwrap();
        loaded.unwrap();
        assert!(viewer.calibration_state.is_none());
        assert_eq!(viewer.library_rt_axis, timsquery::RtAxis::Absent);
        assert_eq!(viewer.project(50.0, &timsquery::RtAxis::Absent), None);
    }

    /// A search's file and a session restore both rebuild the written grid --
    /// on its own bounds, not the points' -- and project library RT through it.
    #[test]
    fn file_load_and_session_restore_rebuild_the_written_grid() {
        let mut grid = CalibrationState::new(10, (-50.0, 150.0), (0.0, 300.0), 3).unwrap();
        let points = (0..10).map(|i| {
            let library = f64::from(i) * 10.0;
            (
                LibraryRT(library),
                ObservedRTSeconds(30.0 + library * 1.5),
                1.0,
            )
        });
        grid.update(points).unwrap();
        grid.fit();
        let (snapshot, fit) = (grid.snapshot(), grid.saved_fit());
        assert!(fit.is_some());
        let axis = timsquery::RtAxis::Seconds;

        let path = temp_path("calibration-round-trip");
        CalibrationRecord {
            state: &grid,
            rt_range_seconds: [0.0, 600.0],
            library_rt_axis: &axis,
            rt_tolerance_minutes: 1.0,
            residuals: None,
            n_scored: 10,
        }
        .write(&path)
        .unwrap();
        let mut loaded = ViewerCalibration::default();
        let result = loaded.load_from_file(&path, None);
        std::fs::remove_file(&path).unwrap();
        result.unwrap();
        let rebuilt = loaded.calibration_state.as_ref().unwrap();
        assert_eq!(rebuilt.snapshot(), snapshot);
        assert_eq!(rebuilt.saved_fit(), fit);

        let expected = grid.curve().unwrap().predict(LibraryRT(45.0)).unwrap().0;
        assert_eq!(loaded.project(45.0, &axis), Some(expected));
        assert_eq!(loaded.project(45.0, &timsquery::RtAxis::Unspecified), None);

        let restored =
            ViewerCalibration::from_snapshot(loaded.snapshot_for_persistence(), Some(axis.clone()));
        let rebuilt = restored.calibration_state.as_ref().unwrap();
        assert_eq!(rebuilt.snapshot(), snapshot);
        assert_eq!(rebuilt.saved_fit(), fit);
        assert_eq!(restored.project(45.0, &axis), Some(expected));
    }
}
