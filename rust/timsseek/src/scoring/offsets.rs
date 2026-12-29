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
}

/// Intensity-weighted means over an MS level's ions; `None` where no ion with
/// signal has one. The two are independent: a run without mobility still has
/// m/z errors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct IonMeans {
    pub(crate) mz_error_ppm: Option<f32>,
    pub(crate) mobility: Option<f32>,
}

impl IonMeans {
    fn of(ions: &[ObsIonWithError]) -> Self {
        let mean = |value: fn(&ObsIonWithError) -> f32| {
            let (mut weight, mut sum) = (0.0f64, 0.0f64);
            for ion in ions.iter().filter(|ion| ion.intensity > 0.0) {
                let value = value(ion);
                if !value.is_nan() {
                    weight += ion.intensity;
                    sum += ion.intensity * f64::from(value);
                }
            }
            (weight > 0.0)
                .then_some((sum / weight) as f32)
                .filter(|mean| mean.is_finite())
        };
        Self {
            mz_error_ppm: mean(|ion| ion.mz_error_ppm),
            mobility: mean(|ion| ion.mobility),
        }
    }
}

/// One ion as it was observed.
///
/// Sorted by intensity to prioritize high-quality measurements.
#[derive(Debug, Copy, Clone, PartialEq)]
pub struct ObsIonWithError {
    /// Observed ion intensity (weight from aggregator).
    pub(crate) intensity: f64,

    /// Mass-to-charge ratio error in parts per million (ppm).
    /// Positive means observed m/z is higher than theoretical.
    pub(crate) mz_error_ppm: f32,

    /// 1/K0; NaN where the ion was not seen.
    pub(crate) mobility: f32,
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
            mobility: f32::NAN,
        }
    }
}

impl MzMobilityOffsets {
    pub fn new(item: &SpectralCollector<IonAnnot, MzMobilityStatsCollector>) -> Self {
        let mut ms1 = TopNArray::new();
        let mut ms2 = TopNArray::new();

        for ((key, ref_mz), val) in item.iter_precursors() {
            if key < 0i8 {
                continue;
            }
            let intensity = val.weight();
            let mz_error_ppm = (val.mean_mz().unwrap_or(f64::NAN) - ref_mz) as f32;
            // Convert to PPM
            let mz_error_ppm = mz_error_ppm / (ref_mz as f32) * 1e6;
            ms1.push(ObsIonWithError {
                intensity,
                mz_error_ppm,
                mobility: val.mean_mobility().unwrap_or(f64::NAN) as f32,
            });
        }

        for ((_key, ref_mz), val) in item.iter_fragments() {
            let intensity = val.weight();
            let mz_error_ppm = (val.mean_mz().unwrap_or(f64::NAN) - ref_mz) as f32;
            let mz_error_ppm = mz_error_ppm / (*ref_mz as f32) * 1e6;
            ms2.push(ObsIonWithError {
                intensity,
                mz_error_ppm,
                mobility: val.mean_mobility().unwrap_or(f64::NAN) as f32,
            });
        }

        Self { ms1, ms2 }
    }

    /// Over the top precursor channels with label >= 0.
    pub(crate) fn mean_ms1(&self) -> IonMeans {
        IonMeans::of(&self.ms1.get_values_sorted())
    }

    /// Over the top fragment channels.
    pub(crate) fn mean_ms2(&self) -> IonMeans {
        IonMeans::of(&self.ms2.get_values_sorted())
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

    /// In percent of `reference`; NaN without one.
    pub fn ms1_mobility_errors(&self, reference: Option<f32>) -> [f32; PRECURSOR_TOP_N] {
        let ions = self.ms1.get_values_sorted();
        std::array::from_fn(|i| error_pct(ions[i].mobility, reference))
    }

    /// In percent of `reference`; NaN without one.
    pub fn ms2_mobility_errors(&self, reference: Option<f32>) -> [f32; FRAGMENT_TOP_N] {
        let ions = self.ms2.get_values_sorted();
        std::array::from_fn(|i| error_pct(ions[i].mobility, reference))
    }

    /// Where the precursors and the top fragments were seen.
    pub(crate) fn mobility(&self) -> ObservedMobility {
        let precursors = self.ms1.get_values_sorted();
        let fragments = self.ms2.get_values_sorted();
        let fragments = &fragments[..FRAGMENT_OBS_MOB_TOP_N];
        ObservedMobility {
            ms1: mean_mobility(precursors.iter()),
            ms2: mean_mobility(fragments.iter()),
            all: mean_mobility(precursors.iter().chain(fragments)),
        }
    }
}

/// Intensity-weighted mean 1/K0 of the ions of each level, and of both together;
/// NaN where none was seen.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ObservedMobility {
    pub(crate) ms1: f64,
    pub(crate) ms2: f64,
    pub(crate) all: f64,
}

fn mean_mobility<'a>(ions: impl Iterator<Item = &'a ObsIonWithError>) -> f64 {
    let (mut weight, mut sum) = (0.0f64, 0.0f64);
    for ion in ions.filter(|ion| !ion.mobility.is_nan()) {
        weight += ion.intensity;
        sum += ion.intensity * f64::from(ion.mobility);
    }
    sum / weight
}

fn error_pct(observed: f32, reference: Option<f32>) -> f32 {
    reference.map_or(f32::NAN, |ook0| (observed - ook0) / ook0 * 1e2)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ion(intensity: f64, mz_error_ppm: f32, mobility: f32) -> ObsIonWithError {
        ObsIonWithError {
            intensity,
            mz_error_ppm,
            mobility,
        }
    }

    #[test]
    fn mz_errors_and_mobility_are_averaged_independently() {
        let mean = |mz_error_ppm, mobility| IonMeans {
            mz_error_ppm,
            mobility,
        };
        // A run without mobility must still calibrate m/z.
        let no_mobility = [ion(10.0, 5.0, f32::NAN), ion(30.0, 7.0, f32::NAN)];
        assert_eq!(IonMeans::of(&no_mobility), mean(Some(6.5), None));
        let no_mz = [ion(10.0, f32::NAN, 2.0), ion(0.0, 5.0, 9.0)];
        assert_eq!(IonMeans::of(&no_mz), mean(None, Some(2.0)));
        assert_eq!(IonMeans::of(&[]), mean(None, None));
    }

    /// A library without mobility gives no reference, and the run still shows
    /// where the ions are.
    #[test]
    fn mobility_is_observed_without_a_reference() {
        let mut offsets = MzMobilityOffsets {
            ms1: TopNArray::new(),
            ms2: TopNArray::new(),
        };
        offsets.ms1.push(ion(10.0, 0.0, 1.0));
        offsets.ms2.push(ion(30.0, 0.0, 0.5));
        let observed = offsets.mobility();
        assert_eq!(
            (observed.ms1, observed.ms2, observed.all),
            (1.0, 0.5, 0.625)
        );
        assert!(offsets.ms1_mobility_errors(None)[0].is_nan());
        assert_eq!(offsets.ms1_mobility_errors(Some(0.8))[0].round(), 25.0);
    }
}
