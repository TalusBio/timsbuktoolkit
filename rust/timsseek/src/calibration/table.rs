use std::collections::HashSet;

use serde::Serialize;
use timsquery::models::FlatIdx;
use timsquery::traits::Target;

use super::link::RtLink;
use super::top_n::CalibrantPick;
use crate::data_sources::reference_library::ReferenceLibrary;
use rt_calibration::{
    CalibrantFit,
    LibraryRT,
};

/// Every calibrant a search kept, as columns of equal length. `None` marks what
/// the library lacks or calibration did not measure.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CalibrantTable {
    pub precursor_mz: Vec<f64>,
    pub charge: Vec<u8>,
    /// On the main library's axis.
    pub library_rt: Vec<Option<f64>>,
    /// Of the main library. `None` with a separate calibration library, whose 1/K0
    /// says nothing about the main one's.
    pub library_mobility: Vec<Option<f32>>,
    pub apex_seconds: Vec<f32>,
    /// Intensity-weighted means over the ions, within the first-pass tolerance.
    pub ms1_mz_error_ppm: Vec<Option<f32>>,
    pub ms2_mz_error_ppm: Vec<Option<f32>>,
    pub ms1_mobility: Vec<Option<f64>>,
    pub ms2_mobility: Vec<Option<f64>>,
    /// Whether the apex lies in the window the RT curve predicts. All do when
    /// the window is the whole run.
    pub in_rt_window: Vec<bool>,
    /// Whether the RT fit found it more likely real than noise. None are without
    /// a curve.
    pub likely_real: Vec<bool>,
}

impl CalibrantTable {
    /// `picks` in order, with nothing measured yet.
    pub(crate) fn new(
        library: &ReferenceLibrary,
        link: &RtLink,
        picks: &[CalibrantPick],
        fit: Option<&CalibrantFit<FlatIdx>>,
    ) -> Self {
        let likely_real: HashSet<FlatIdx> = fit
            .map(|fit| fit.likely_real.iter().copied().collect())
            .unwrap_or_default();
        let in_window = |pick: &CalibrantPick| match (fit, pick.linked_rt) {
            (None, _) => true,
            (Some(_), None) => false,
            (Some(fit), Some(library_rt)) => {
                let window = match fit.curve.window(LibraryRT(library_rt)) {
                    Ok(window) => window,
                    Err(outside) => outside.window,
                };
                let error = f64::from(pick.apex_rt.0) - window.center_seconds;
                error.abs() <= window.half_width_seconds
            }
        };
        let rows = || picks.iter();
        let n = picks.len();
        Self {
            precursor_mz: rows()
                .map(|pick| library.item_at(pick.flat).mono_precursor_mz())
                .collect(),
            charge: rows()
                .map(|pick| library.item_at(pick.flat).precursor_charge())
                .collect(),
            library_rt: rows().map(|pick| pick.linked_rt).collect(),
            library_mobility: rows()
                .map(|pick| library.item_at(pick.flat).mobility_ook0())
                .map(|mobility| mobility.filter(|_| link.is_identity()))
                .collect(),
            apex_seconds: rows().map(|pick| pick.apex_rt.0).collect(),
            ms1_mz_error_ppm: vec![None; n],
            ms2_mz_error_ppm: vec![None; n],
            ms1_mobility: vec![None; n],
            ms2_mobility: vec![None; n],
            in_rt_window: rows().map(in_window).collect(),
            likely_real: rows()
                .map(|pick| likely_real.contains(&pick.flat))
                .collect(),
        }
    }

    pub fn len(&self) -> usize {
        self.precursor_mz.len()
    }

    pub fn is_empty(&self) -> bool {
        self.precursor_mz.is_empty()
    }
}
