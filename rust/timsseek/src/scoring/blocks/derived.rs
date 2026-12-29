//! Cross-field / cross-block ML features. These reference more than one field,
//! so they are NOT `#[feat]` attrs (which are strictly unary) -- instead a
//! hand-written `compute` reads the finalized row and fills a normal
//! `#[derive(ScoreBlock)]` struct: [`Derived`], and [`DerivedMobility`] in a run
//! with mobility. A block emits ML features/names through the same lane walks as every other
//! block (so value and name can't desync), but is NOT one of
//! [`ScoringFields`]' `#[block]` fields, so `columns()` is never called and
//! these stay ML-only (no parquet column). Emitted after the per-block
//! features, before the sequence block.

mod mobility;
pub use mobility::DerivedMobility;
use timsseek_macros::ScoreBlock;

use crate::scoring::results::{
    ScoredCandidate,
    ScoringFields,
};

/// The derived values of one row, read by both lanes.
#[derive(Debug, Clone, Copy)]
pub(crate) struct DerivedRow {
    pub(crate) scoring: Derived,
    pub(crate) mobility: Option<DerivedMobility>,
}

impl DerivedRow {
    pub(crate) fn of(candidate: &ScoredCandidate) -> Self {
        Self {
            scoring: Derived::compute(&candidate.scoring),
            mobility: candidate.mobility.as_ref().map(DerivedMobility::compute),
        }
    }
}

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
    pub ms1_mz_mean_abs_error: f64,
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
            ms1_mz_mean_abs_error: mean_abs_error(&s.ion_errors.ms1_mz_errors),
        }
    }
}

/// Mean size of the measured errors, NaN if there are none.
fn mean_abs_error(errs: &[f32]) -> f64 {
    let (sum, n) = errs
        .iter()
        .filter(|e| e.is_finite())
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
