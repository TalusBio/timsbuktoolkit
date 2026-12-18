//! Lazyscore families. Split by data-death: `ApexLazyScores` is computed from
//! the chromatogram traces (apex stage); `SecondaryLazyScores` is measured on the
//! at-apex spectrum ([`crate::scoring::spectrum`]).
//!
//! Both structs are ordinary `#[derive(ScoreBlock)]` blocks (see
//! `timsseek_macros`): the derive generates every projection
//! (`column_schema`/`columns` plus both feature lanes' value arrays and names)
//! from the field list. Every field here is `#[feat(..)]`-annotated without
//! `linear = false`, so they all land in the LINEAR lane -- the live path the
//! ML consumer reads.

use timsseek_macros::ScoreBlock;

use timsquery::{
    MzMobilityStatsCollector,
    SpectralCollector,
};

use crate::IonAnnot;
use crate::scoring::hyperscore::single_lazyscore;

/// Stage: apex (traces are dead by finalize).
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct ApexLazyScores {
    #[feat(ln1p)]
    pub apex_lazyscore: f32,
    #[feat(raw)]
    pub lazyscore_z: f32,
    #[feat(ln1p)]
    pub lazyscore_vs_baseline: f32,
}

/// Stage: spectrum (the refined and isotope passes).
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct SecondaryLazyScores {
    #[feat(ln1p)]
    pub ms2_lazyscore: f32,
    #[block]
    pub isotopes: FragmentIsotopeScores,
}

/// Requires a usable fragment charge and representable +1 isotope for every peak.
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct FragmentIsotopeScores {
    #[feat(ln1p, optional)]
    pub ms2_isotope_lazyscore: f32,
    #[feat(raw, optional)]
    pub ms2_isotope_lazyscore_log_diff: f32,
}

impl SecondaryLazyScores {
    /// The unshifted lazyscore of the refined pass and, when the isotope pass
    /// ran, its shifted lazyscore and their log difference (NaN otherwise).
    pub fn measure(
        refined: &SpectralCollector<IonAnnot, MzMobilityStatsCollector>,
        isotope: Option<&SpectralCollector<IonAnnot, f32>>,
    ) -> Self {
        let lazyscore = single_lazyscore(
            refined
                .iter_fragments()
                .map(|((_k, _mz), v)| v.weight() as f32),
        );
        let iso_lazyscore = isotope.map_or(f32::NAN, |isotope| {
            single_lazyscore(isotope.iter_fragments().map(|((_k, _mz), v)| *v))
        });
        Self {
            ms2_lazyscore: lazyscore,
            isotopes: FragmentIsotopeScores {
                ms2_isotope_lazyscore: iso_lazyscore,
                ms2_isotope_lazyscore_log_diff: lazyscore.ln_1p() - iso_lazyscore.ln_1p(),
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scoring::blocks::ScoreBlock;

    #[test]
    fn isotope_log_difference_is_not_transformed_twice() {
        let log_diff = 2.0f32.ln_1p() - 100.0f32.ln_1p();
        let scores = SecondaryLazyScores {
            ms2_lazyscore: 2.0,
            isotopes: FragmentIsotopeScores {
                ms2_isotope_lazyscore: 100.0,
                ms2_isotope_lazyscore_log_diff: log_diff,
            },
        };
        let expected = log_diff as f64;
        assert!(expected < -1.0, "fixture must expose ln1p's invalid domain");

        let values = scores.linear_feature_array();
        assert_eq!(values[2], expected);
        assert!(values[2].is_finite());

        let mut names = crate::scoring::blocks::NameSink::new();
        SecondaryLazyScores::linear_feature_names(&mut names);
        assert_eq!(&*names.into_names()[2], "ms2_isotope_lazyscore_log_diff");
    }
}
