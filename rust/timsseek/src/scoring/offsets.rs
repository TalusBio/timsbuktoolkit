use timsquery::{
    MzMobilityStatsCollector,
    SpectralCollector,
};

use crate::IonAnnot;
use crate::utils::top_n_array::TopNArray;

/// Number of top precursor isotopes to track for error calculation.
/// Typically captures M+0, M+1, M+2 isotopes for calibration purposes.
const PRECURSOR_TOP_N: usize = 3;

/// Number of top fragment ions to track for error calculation.
/// Balances statistical power with outlier resistance.
const FRAGMENT_TOP_N: usize = 7;

/// Number of top fragments contributing to the obs-mobility estimate.
/// Subset of FRAGMENT_TOP_N to bias toward the highest-confidence ions.
const FRAGMENT_OBS_MOB_TOP_N: usize = 3;

/// Container for measured m/z and mobility offsets from top ions.
///
/// Tracks the highest-intensity precursors and fragments to calculate
/// systematic measurement errors for calibration and quality assessment.
#[derive(Debug)]
pub struct MzMobilityOffsets {
    /// Top precursor measurements (highest intensity first).
    pub(crate) ms1: TopNArray<PRECURSOR_TOP_N, ObsIonWithError>,

    /// Top fragment measurements (highest intensity first).
    pub(crate) ms2: TopNArray<FRAGMENT_TOP_N, ObsIonWithError>,

    /// Reference mobility used for error calculation.
    pub(crate) ref_mobility: f64,
}

/// Intensity-weighted mean errors over an MS level's ions; `None` where no ion
/// with signal has one. The two are independent: a run without mobility still
/// has m/z errors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct MeanErrors {
    pub(crate) mz_ppm: Option<f32>,
    pub(crate) mobility_pct: Option<f32>,
}

impl MeanErrors {
    fn of(ions: &[ObsIonWithError]) -> Self {
        let mean = |error: fn(&ObsIonWithError) -> f32| {
            let (mut weight, mut sum) = (0.0f64, 0.0f64);
            for ion in ions.iter().filter(|ion| ion.intensity > 0.0) {
                let error = error(ion);
                if !error.is_nan() {
                    weight += ion.intensity;
                    sum += ion.intensity * f64::from(error);
                }
            }
            (weight > 0.0)
                .then_some((sum / weight) as f32)
                .filter(|mean| mean.is_finite())
        };
        Self {
            mz_ppm: mean(|ion| ion.mz_error_ppm),
            mobility_pct: mean(|ion| ion.mobility_error_pct),
        }
    }
}

/// Observed ion measurement with deviations from theoretical values.
///
/// Represents a single ion measurement including its observed intensity and
/// the calculated errors relative to theoretical m/z and mobility predictions.
/// Sorted by intensity to prioritize high-quality measurements.
#[derive(Debug, Copy, Clone, PartialEq)]
pub struct ObsIonWithError {
    /// Observed ion intensity (weight from aggregator).
    pub(crate) intensity: f64,

    /// Mass-to-charge ratio error in parts per million (ppm).
    /// Positive means observed m/z is higher than theoretical.
    pub(crate) mz_error_ppm: f32,

    /// Ion mobility error as percentage of reference mobility.
    /// Positive means observed mobility is higher than theoretical.
    pub(crate) mobility_error_pct: f32,
}

impl PartialOrd for ObsIonWithError {
    fn partial_cmp(&self, other: &ObsIonWithError) -> Option<std::cmp::Ordering> {
        self.intensity.partial_cmp(&other.intensity)
    }
}

impl Default for ObsIonWithError {
    fn default() -> Self {
        Self {
            intensity: 0.0,
            mz_error_ppm: f32::NAN,
            mobility_error_pct: f32::NAN,
        }
    }
}

impl MzMobilityOffsets {
    pub fn new(
        item: &SpectralCollector<IonAnnot, MzMobilityStatsCollector>,
        ref_mobility: f64,
    ) -> Self {
        let mut ms1 = TopNArray::new();
        let mut ms2 = TopNArray::new();

        // Guard the percent-error divide: a zero/absent reference mobility
        // (no-IM library, or a 0 or -1 placeholder) would yield `inf`, which slips
        // past the `is_nan()`-only accumulator guards in `MeanErrors::of`. NaN is the correct "no information" sentinel.
        let ref_mob_f32 = ref_mobility as f32;
        let ref_mob_valid = ref_mob_f32.is_finite() && ref_mob_f32 > 0.0;

        for ((key, ref_mz), val) in item.iter_precursors() {
            if key < 0i8 {
                continue;
            }
            let intensity = val.weight();
            let mz_error_ppm = (val.mean_mz().unwrap_or(f64::NAN) - ref_mz) as f32;
            // Convert to PPM
            let mz_error_ppm = mz_error_ppm / (ref_mz as f32) * 1e6;
            let mobility_error_pct =
                (val.mean_mobility().unwrap_or(f64::NAN) - ref_mobility) as f32;
            // Convert to percentage
            let mobility_error_pct = if ref_mob_valid {
                mobility_error_pct / ref_mob_f32 * 1e2
            } else {
                f32::NAN
            };
            ms1.push(ObsIonWithError {
                intensity,
                mz_error_ppm,
                mobility_error_pct,
            });
        }

        for ((_key, ref_mz), val) in item.iter_fragments() {
            let intensity = val.weight();
            let mz_error_ppm = (val.mean_mz().unwrap_or(f64::NAN) - ref_mz) as f32;
            let mz_error_ppm = mz_error_ppm / (*ref_mz as f32) * 1e6;
            let mobility_error_pct =
                (val.mean_mobility().unwrap_or(f64::NAN) - ref_mobility) as f32;
            let mobility_error_pct = if ref_mob_valid {
                mobility_error_pct / ref_mob_f32 * 1e2
            } else {
                f32::NAN
            };
            ms2.push(ObsIonWithError {
                intensity,
                mz_error_ppm,
                mobility_error_pct,
            });
        }

        Self {
            ms1,
            ms2,
            ref_mobility,
        }
    }

    /// Precursor errors, over the top channels with label >= 0.
    pub(crate) fn mean_ms1(&self) -> MeanErrors {
        MeanErrors::of(&self.ms1.get_values_sorted())
    }

    /// Fragment errors, over the top channels.
    pub(crate) fn mean_ms2(&self) -> MeanErrors {
        MeanErrors::of(&self.ms2.get_values_sorted())
    }

    pub fn ms1_mz_errors(&self) -> [f32; PRECURSOR_TOP_N] {
        let mut out = [0.0; PRECURSOR_TOP_N];
        let vals = self.ms1.get_values_sorted();
        for i in 0..PRECURSOR_TOP_N {
            out[i] = vals[i].mz_error_ppm;
        }
        out
    }

    pub fn ms2_mz_errors(&self) -> [f32; FRAGMENT_TOP_N] {
        let mut out = [0.0; FRAGMENT_TOP_N];
        let vals = self.ms2.get_values_sorted();
        for i in 0..FRAGMENT_TOP_N {
            out[i] = vals[i].mz_error_ppm;
        }
        out
    }

    pub fn ms1_mobility_errors(&self) -> [f32; PRECURSOR_TOP_N] {
        let mut out = [0.0; PRECURSOR_TOP_N];
        let vals = self.ms1.get_values_sorted();
        for i in 0..PRECURSOR_TOP_N {
            out[i] = vals[i].mobility_error_pct;
        }
        out
    }

    pub fn ms2_mobility_errors(&self) -> [f32; FRAGMENT_TOP_N] {
        let mut out = [0.0; FRAGMENT_TOP_N];
        let vals = self.ms2.get_values_sorted();
        for i in 0..FRAGMENT_TOP_N {
            out[i] = vals[i].mobility_error_pct;
        }
        out
    }

    /// Intensity-weighted absolute mobility deltas (1/k0 units) for MS1 and MS2.
    /// Converts the stored percent error back to absolute via `ref_mobility`.
    /// The collector's "mz" slot carries the ppm error (unused by current
    /// consumers); only `mean_mobility()` is meaningful here.
    pub fn avg_delta_mobs(&self) -> (MzMobilityStatsCollector, MzMobilityStatsCollector) {
        let mut ms1 = MzMobilityStatsCollector::default();
        let mut ms2 = MzMobilityStatsCollector::default();
        let pct_to_abs = self.ref_mobility / 100.0;

        for v in self
            .ms2
            .get_values_sorted()
            .iter()
            .take(FRAGMENT_OBS_MOB_TOP_N)
        {
            if v.mobility_error_pct.is_nan() {
                continue;
            }
            ms2.add(
                v.intensity,
                v.mz_error_ppm as f64,
                v.mobility_error_pct as f64 * pct_to_abs,
            );
        }

        for v in self.ms1.get_values_sorted().iter() {
            if v.mobility_error_pct.is_nan() {
                continue;
            }
            ms1.add(
                v.intensity,
                v.mz_error_ppm as f64,
                v.mobility_error_pct as f64 * pct_to_abs,
            );
        }

        (ms1, ms2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ion(intensity: f64, mz_err: f32, mob_err: f32) -> ObsIonWithError {
        ObsIonWithError {
            intensity,
            mz_error_ppm: mz_err,
            mobility_error_pct: mob_err,
        }
    }

    #[test]
    fn mz_and_mobility_errors_are_averaged_independently() {
        let mean = |mz_ppm, mobility_pct| MeanErrors {
            mz_ppm,
            mobility_pct,
        };
        // A run without mobility must still calibrate m/z.
        let no_mobility = [ion(10.0, 5.0, f32::NAN), ion(30.0, 7.0, f32::NAN)];
        assert_eq!(MeanErrors::of(&no_mobility), mean(Some(6.5), None));
        let no_mz = [ion(10.0, f32::NAN, 2.0), ion(0.0, 5.0, 9.0)];
        assert_eq!(MeanErrors::of(&no_mz), mean(None, Some(2.0)));
        assert_eq!(MeanErrors::of(&[]), mean(None, None));
    }
}
