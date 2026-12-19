//! Cross-field / cross-block ML features. These reference more than one field,
//! so they are NOT `#[feat]` attrs (which are strictly unary) -- instead a
//! hand-written [`Derived::compute`] reads a view of the finalized
//! [`ScoringFields`] and fills a normal `#[derive(ScoreBlock)]` struct. The
//! block emits ML features/names through the same lane walks as every other
//! block (so value and name can't desync), but is NOT one of
//! [`ScoringFields`]'s `#[block]` fields, so `columns()` is never called and
//! these stay ML-only (no parquet column). Emitted after the per-block
//! features, before the sequence block.

mod mobility_pairs;
use mobility_pairs::MobilityPairs;
use timsseek_macros::ScoreBlock;

use crate::scoring::results::ScoringFields;

/// Cross-field interaction features (ML-only). Field names ARE the feature
/// names; order is the emission order.
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct Derived {
    /// Keep the ratio defined even for a tied rival (zero margin).
    #[feat(log2)]
    pub one_plus_main_over_one_plus_delta_next: f64,
    #[feat(raw, abs)]
    pub ms2_intensity_ratios_max: f64,
    #[feat(ln1p)]
    pub main_times_delta_next: f64,
    #[feat(ln1p)]
    pub apex_evidence_x_coverage: f64,
    #[feat(raw, optional)]
    pub ms2_mz_mean_abs_error: f64,
    #[feat(raw, optional)]
    pub ms2_mob_mean_abs_error: f64,
    #[feat(raw, optional)]
    pub ms1_mz_mean_abs_error: f64,
    #[feat(raw, optional)]
    pub ms1_mob_mean_abs_error: f64,
    #[block]
    pub mobility_pairs: MobilityPairs,
}

impl Derived {
    /// Derive the cross-field features from a finalized [`ScoringFields`].
    pub fn compute(s: &ScoringFields) -> Self {
        // Widen before arithmetic: two finite f32 factors can overflow f32.
        let main = f64::from(s.primary.main_score);
        let delta = f64::from(s.primary.delta_next);
        Self {
            one_plus_main_over_one_plus_delta_next: (1.0 + main) / (1.0 + delta),
            ms2_intensity_ratios_max: s
                .rel_intensities
                .ms2_intensity_ratios
                .iter()
                .filter(|r| r.is_finite())
                .fold(f32::NEG_INFINITY, |a, &b| a.max(b))
                as f64,
            main_times_delta_next: main * delta,
            apex_evidence_x_coverage: f64::from(s.evidence.apex_evidence)
                * f64::from(s.features.fragment_coverage),
            ms2_mz_mean_abs_error: mean_abs_error(&s.ion_errors.ms2_mz_errors),
            ms2_mob_mean_abs_error: mean_abs_error(&s.ion_errors.ms2_mobility_errors),
            ms1_mz_mean_abs_error: mean_abs_error(&s.ion_errors.ms1_mz_errors),
            ms1_mob_mean_abs_error: mean_abs_error(&s.ion_errors.ms1_mobility_errors),
            mobility_pairs: MobilityPairs::compute(&s.ion_errors),
        }
    }
}

/// Mean of the absolute, finite, non-zero errors (NaN if none qualify).
fn mean_abs_error(errs: &[f32]) -> f64 {
    let (sum, n) = errs
        .iter()
        .filter(|e| e.is_finite() && **e != 0.0)
        .fold((0.0f64, 0u32), |(s, n), &e| (s + (e as f64).abs(), n + 1));
    if n > 0 { sum / n as f64 } else { f64::NAN }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn valid_zeros_and_ties_have_finite_projections() {
        let mut row = ScoringFields::sample_default();
        for (main, delta) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (f32::MAX, f32::MAX)] {
            row.primary.main_score = main;
            row.primary.delta_next = delta;
            row.primary.delta_second_next = delta;
            row.features.fragment_coverage = 0.0;
            assert!(
                row.primary
                    .linear_feature_array()
                    .iter()
                    .all(|x| x.is_finite())
            );
            let features = Derived::compute(&row);
            assert!(
                features
                    .linear_feature_array()
                    .iter()
                    .all(|x| x.is_finite())
            );
            assert_eq!(features.apex_evidence_x_coverage, 0.0);
        }
    }
}
