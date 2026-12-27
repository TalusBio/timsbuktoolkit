//! The RT calibration the viewer projects library RT with.
//!
//! The viewer fits nothing: it loads the curve in a search's `calibration.json`,
//! or restores the one its session store kept, and maps a precursor's library RT
//! to acquisition seconds for extraction and the "Calibrated RT" reference line.

use eframe::egui;

use rt_calibration::{
    LibraryRT,
    RtCurve,
    RtFit,
};
use timsseek::calibration::SavedCalibration;

/// A loaded RT curve and the library RT axis it was fit on.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ViewerCalibration {
    pub library_rt_axis: timsquery::RtAxis,
    /// `None` when nothing is loaded, or the search had no curve.
    pub rt_curve: Option<RtCurve>,
}

impl Default for ViewerCalibration {
    fn default() -> Self {
        Self {
            library_rt_axis: timsquery::RtAxis::Unspecified,
            rt_curve: None,
        }
    }
}

impl ViewerCalibration {
    /// Acquisition seconds for `library_rt` on `axis`, or `None` without a curve
    /// on that axis. Past the curve's ends it extrapolates.
    pub fn project(&self, library_rt: f32, axis: &timsquery::RtAxis) -> Option<f64> {
        if &self.library_rt_axis != axis {
            return None;
        }
        let window = match self
            .rt_curve
            .as_ref()?
            .window(LibraryRT(f64::from(library_rt)))
        {
            Ok(window) => window,
            Err(outside) => outside.window,
        };
        Some(window.center_seconds)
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
        self.rt_curve = match saved.rt.fit {
            RtFit::Curve(curve) => Some(curve),
            RtFit::WholeRun { reason } => {
                tracing::warn!("The loaded calibration has no RT curve: {reason}");
                None
            }
        };
        self.library_rt_axis = saved.library.rt_axis;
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
        ui.label(match &self.rt_curve {
            Some(_) => format!("RT curve loaded, library axis {}", self.library_rt_axis),
            None => "No RT curve loaded: library RT is not projected".to_owned(),
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The parts of a search's file the viewer reads.
    fn load(viewer: &mut ViewerCalibration, name: &str, axis: &timsquery::RtAxis, rt: &str) {
        let path =
            std::env::temp_dir().join(format!("tbtk-viewer-{name}-{}.json", std::process::id()));
        let axis = serde_json::to_string(axis).unwrap();
        let json = format!(
            r#"{{"version": "v9", "run": {{"rt_range_seconds": [0.0, 600.0]}},
                 "library": {{"n_entries": 2, "rt_axis": {axis}}}, "rt": {{"fit": {rt}}}}}"#
        );
        std::fs::write(&path, json).unwrap();
        let loaded = viewer.load_from_file(&path, None);
        std::fs::remove_file(&path).unwrap();
        loaded.unwrap();
    }

    #[test]
    fn library_rt_is_projected_with_the_loaded_curve_on_its_axis() {
        let mut viewer = ViewerCalibration::default();
        let seconds = timsquery::RtAxis::Seconds;
        load(
            &mut viewer,
            "curve",
            &seconds,
            r#"{"kind": "curve", "library_rt": [0.0, 100.0], "center_seconds": [30.0, 180.0],
                "half_width_seconds": [30.0, 30.0]}"#,
        );
        assert_eq!(viewer.project(50.0, &seconds), Some(105.0));
        assert_eq!(viewer.project(120.0, &seconds), Some(210.0));
        assert_eq!(viewer.project(50.0, &timsquery::RtAxis::Unspecified), None);

        // A search without a curve clears the previous one.
        load(
            &mut viewer,
            "whole-run",
            &timsquery::RtAxis::Absent,
            r#"{"kind": "whole_run", "reason": "no_fit"}"#,
        );
        assert_eq!(viewer.rt_curve, None);
        assert_eq!(viewer.library_rt_axis, timsquery::RtAxis::Absent);
    }

    #[test]
    fn a_session_restores_the_curve() {
        let viewer = ViewerCalibration {
            library_rt_axis: timsquery::RtAxis::Seconds,
            rt_curve: Some(
                RtCurve::new(vec![0.0, 100.0], vec![30.0, 180.0], vec![30.0, 30.0]).unwrap(),
            ),
        };
        let stored = ron::to_string(&viewer).unwrap();
        assert_eq!(ron::from_str::<ViewerCalibration>(&stored).unwrap(), viewer);
    }
}
