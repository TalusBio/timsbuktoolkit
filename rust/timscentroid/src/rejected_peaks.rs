//! Peaks a reader leaves out of the index.

use serde::{
    Deserialize,
    Serialize,
};

/// How many peaks of a run were left out, by reason. A peak is counted once, for
/// the first reason that applies.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct RejectedPeaks {
    pub mz_not_finite: u64,
    pub intensity_not_finite: u64,
    pub intensity_negative: u64,
    pub intensity_zero: u64,
}

impl RejectedPeaks {
    /// Whether a peak can be indexed. Counts it when it cannot.
    #[cfg(feature = "mzdata")]
    pub(crate) fn admits(&mut self, mz: f32, intensity: f32) -> bool {
        let reason = if !mz.is_finite() {
            &mut self.mz_not_finite
        } else if !intensity.is_finite() {
            &mut self.intensity_not_finite
        } else if intensity < 0.0 {
            &mut self.intensity_negative
        } else if intensity == 0.0 {
            &mut self.intensity_zero
        } else {
            return true;
        };
        *reason += 1;
        false
    }

    pub fn total(&self) -> u64 {
        let Self {
            mz_not_finite,
            intensity_not_finite,
            intensity_negative,
            intensity_zero,
        } = self;
        mz_not_finite + intensity_not_finite + intensity_negative + intensity_zero
    }
}

impl std::fmt::Display for RejectedPeaks {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Self {
            mz_not_finite,
            intensity_not_finite,
            intensity_negative,
            intensity_zero,
        } = self;
        write!(
            f,
            "{mz_not_finite} with a non-finite m/z, {intensity_not_finite} with a non-finite, \
             {intensity_negative} with a negative and {intensity_zero} with a zero intensity"
        )
    }
}
