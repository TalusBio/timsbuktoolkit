//! Ion mobility agreement relative to the other ions in the same peak.
//! Subtracting signed percentage errors cancels the common reference offset.
//! Gaps are in percentage points of the reference mobility.

use timsseek_macros::ScoreBlock;

use super::mean_abs_error;
use crate::scoring::blocks::mobility::MobilityScores;

/// Dispersion is the mean absolute gap. Agreement sums 1 / (1 + gap²)
/// over unordered pairs, so more co-migrating ions give stronger evidence.
/// Both are missing when no pair was measured.
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct DerivedMobility {
    #[feat(raw, optional)]
    pub ms2_mob_mean_abs_error: f64,
    #[feat(raw, optional)]
    pub ms1_mob_mean_abs_error: f64,
    #[feat(raw, linear = false, optional)]
    pub ms1_mob_dispersion: f64,
    #[feat(raw, linear = false, optional)]
    pub ms1_mob_agreement: f64,
    #[feat(raw, linear = false, optional)]
    pub ms2_mob_dispersion: f64,
    #[feat(raw, linear = false, optional)]
    pub ms2_mob_agreement: f64,
    #[feat(raw, linear = false, optional)]
    pub ms2_mob_top_dispersion: f64,
    #[feat(raw, linear = false, optional)]
    pub ms1_ms2_mob_dispersion: f64,
}

impl DerivedMobility {
    pub(super) fn compute(scores: &MobilityScores) -> Self {
        let ms1 = &scores.ms1_mobility_errors;
        let ms2 = &scores.ms2_mobility_errors;
        assert!(ms1.iter().chain(ms2).all(|e| !e.is_infinite()));

        // Select by intensity rank before skipping missing measurements.
        let top_precursors = &ms1[..2];
        let top_fragments = &ms2[..3];
        let (ms1_mob_dispersion, ms1_mob_agreement) = summarize(within(ms1));
        let (ms2_mob_dispersion, ms2_mob_agreement) = summarize(within(ms2));
        let (ms2_mob_top_dispersion, _) = summarize(within(top_fragments));
        let (ms1_ms2_mob_dispersion, _) = summarize(
            top_precursors
                .iter()
                .flat_map(|&ion| gaps(ion, top_fragments)),
        );
        Self {
            ms2_mob_mean_abs_error: mean_abs_error(ms2),
            ms1_mob_mean_abs_error: mean_abs_error(ms1),
            ms1_mob_dispersion,
            ms1_mob_agreement,
            ms2_mob_dispersion,
            ms2_mob_agreement,
            ms2_mob_top_dispersion,
            ms1_ms2_mob_dispersion,
        }
    }
}

fn within(ions: &[f32]) -> impl Iterator<Item = f64> {
    ions.iter()
        .enumerate()
        .flat_map(|(i, &ion)| gaps(ion, &ions[..i]))
}

fn gaps(ion: f32, others: &[f32]) -> impl Iterator<Item = f64> {
    others.iter().filter_map(move |&other| {
        if ion.is_nan() || other.is_nan() {
            return None;
        }
        Some((f64::from(ion) - f64::from(other)).abs())
    })
}

fn summarize(gaps: impl Iterator<Item = f64>) -> (f64, f64) {
    let mut count = 0_u32;
    let mut sum = 0.0;
    let mut agreement = 0.0;
    for gap in gaps {
        count += 1;
        sum += gap;
        agreement += 1.0 / (1.0 + gap * gap);
    }
    if count == 0 {
        return (f64::NAN, f64::NAN);
    }
    (sum / f64::from(count), agreement)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unmeasured() -> MobilityScores {
        let mut ions = MobilityScores::sample_default();
        ions.ms1_mobility_errors.fill(f32::NAN);
        ions.ms2_mobility_errors.fill(f32::NAN);
        ions
    }

    #[test]
    fn a_row_without_a_measured_ion_has_no_value() {
        let pairs = DerivedMobility::compute(&unmeasured());
        assert!(pairs.nonlinear_feature_array().iter().all(|x| x.is_nan()));
        assert!(pairs.linear_feature_array().iter().all(|x| x.is_nan()));
    }

    #[test]
    fn one_ion_per_level_only_supports_the_between_level_gap() {
        let mut ions = unmeasured();
        ions.ms1_mobility_errors[0] = f32::MIN;
        ions.ms2_mobility_errors[0] = f32::MAX;
        let pairs = DerivedMobility::compute(&ions);
        assert!(pairs.ms1_mob_agreement.is_nan());
        assert!(pairs.ms2_mob_dispersion.is_nan());
        assert_eq!(pairs.ms1_ms2_mob_dispersion, 2.0 * f64::from(f32::MAX));
    }

    #[test]
    fn counts_each_unordered_pair_once_including_zero_errors() {
        let mut ions = MobilityScores::sample_default();
        for shift in [0.0, -3.0] {
            ions.ms1_mobility_errors.fill(shift);
            ions.ms2_mobility_errors.fill(shift + 1.0);
            let pairs = DerivedMobility::compute(&ions);
            assert_eq!(
                pairs.nonlinear_feature_array(),
                [0.0, 3.0, 0.0, 21.0, 0.0, 1.0]
            );
        }
    }

    #[test]
    fn missing_ions_do_not_promote_lower_ranked_ions() {
        let mut ions = unmeasured();
        ions.ms1_mobility_errors = [0.0, f32::NAN, 1.0];
        ions.ms2_mobility_errors[..4].copy_from_slice(&[1.0, f32::NAN, 3.0, 5.0]);
        let pairs = DerivedMobility::compute(&ions);
        assert_eq!(pairs.ms1_mob_dispersion, 1.0);
        assert_eq!(pairs.ms1_mob_agreement, 0.5);
        assert_eq!(pairs.ms2_mob_dispersion, 8.0 / 3.0);
        assert_eq!(pairs.ms2_mob_agreement, 0.2 + 1.0 / 17.0 + 0.2);
        assert_eq!(pairs.ms2_mob_top_dispersion, 2.0);
        assert_eq!(pairs.ms1_ms2_mob_dispersion, 2.0);
    }
}
