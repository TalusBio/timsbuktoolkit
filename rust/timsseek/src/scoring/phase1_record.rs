//! Scalars of one Phase-1 candidate at its picked apex.
//!
//! One definition serves the real-data dump (feature `phase1-dump`) and the
//! simulator that is fitted against it (`apex_sim`), so the two describe a
//! candidate the same way. Not used by the search itself.

use timsquery::traits::KeyLike;

use super::apex_finding::{
    ApexLocation,
    Extraction,
    TraceScorer,
};
use super::stage::RankScore;

/// What the apex finder and the scorer say about one candidate at the
/// Phase-1 apex, on the Phase-1 (raw) traces.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Phase1Record {
    pub apex_rt_s: f32,
    /// The finder's window-normalized profile value.
    pub profile_value: f32,
    /// What Phase 1 ranks calibrants by.
    pub calibrant_rank: f32,
    /// The final-stage rank evaluated at the Phase-1 apex and traces. NaN
    /// when the full score fails.
    pub final_rank: f32,
    /// Fragment rows with signal at the apex.
    pub npeaks: f32,
    pub ms2_summed_intensity: f32,
    pub ms1_summed_intensity: f32,
    /// Full width at half maximum of the apex-local cosine profile, cycles.
    pub peak_width_cycles: f32,
    pub rising_cycles: f32,
    pub falling_cycles: f32,
}

impl Phase1Record {
    /// Column names, in [`Self::values`] order.
    pub const COLUMNS: [&str; 10] = [
        "apex_rt_s",
        "profile_value",
        "calibrant_rank",
        "final_rank",
        "npeaks",
        "ms2_summed_intensity",
        "ms1_summed_intensity",
        "peak_width_cycles",
        "rising_cycles",
        "falling_cycles",
    ];
    /// A candidate without a Phase-1 apex.
    pub const MISSING: Self = Self {
        apex_rt_s: f32::NAN,
        profile_value: f32::NAN,
        calibrant_rank: f32::NAN,
        final_rank: f32::NAN,
        npeaks: f32::NAN,
        ms2_summed_intensity: f32::NAN,
        ms1_summed_intensity: f32::NAN,
        peak_width_cycles: f32::NAN,
        rising_cycles: f32::NAN,
        falling_cycles: f32::NAN,
    };

    pub fn values(&self) -> [f32; 10] {
        [
            self.apex_rt_s,
            self.profile_value,
            self.calibrant_rank,
            self.final_rank,
            self.npeaks,
            self.ms2_summed_intensity,
            self.ms1_summed_intensity,
            self.peak_width_cycles,
            self.rising_cycles,
            self.falling_cycles,
        ]
    }

    pub fn from_values(values: [f32; 10]) -> Self {
        let [
            apex_rt_s,
            profile_value,
            calibrant_rank,
            final_rank,
            npeaks,
            ms2_summed_intensity,
            ms1_summed_intensity,
            peak_width_cycles,
            rising_cycles,
            falling_cycles,
        ] = values;
        Self {
            apex_rt_s,
            profile_value,
            calibrant_rank,
            final_rank,
            npeaks,
            ms2_summed_intensity,
            ms1_summed_intensity,
            peak_width_cycles,
            rising_cycles,
            falling_cycles,
        }
    }
}

impl TraceScorer {
    /// The [`Phase1Record`] of the extraction last prepared for
    /// [`Stage::Calibrant`](super::Stage::Calibrant), at `location` with its
    /// calibrant `rank` (both from [`Self::find_apex_location`]).
    pub fn phase1_record<T: KeyLike>(
        &mut self,
        scoring_ctx: &Extraction<T>,
        location: &ApexLocation,
        rank: RankScore,
        rt_mapper: &dyn Fn(usize) -> u32,
    ) -> Phase1Record {
        let evidence = self.apex_evidence(scoring_ctx);
        let full = self
            .score_at(
                scoring_ctx,
                &evidence,
                location.apex_cycle,
                location,
                rt_mapper,
            )
            .ok();
        Phase1Record {
            apex_rt_s: location.retention_time_ms as f32 / 1000.0,
            profile_value: location.profile_value,
            calibrant_rank: rank.get(),
            final_rank: full.map_or(f32::NAN, |blocks| blocks.rank()),
            npeaks: full.map_or(f32::NAN, |blocks| f32::from(blocks.counts.npeaks)),
            ms2_summed_intensity: full
                .map_or(f32::NAN, |blocks| blocks.intensities.ms2_summed_intensity),
            ms1_summed_intensity: full
                .map_or(f32::NAN, |blocks| blocks.intensities.ms1_summed_intensity),
            peak_width_cycles: full.map_or(f32::NAN, |blocks| blocks.peak_width_cycles),
            rising_cycles: f32::from(location.rising_cycles),
            falling_cycles: f32::from(location.falling_cycles),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_round_trip_in_column_order() {
        let values = std::array::from_fn(|index| index as f32);
        let record = Phase1Record::from_values(values);
        assert_eq!(record.values(), values);
        assert_eq!(record.npeaks, 4.0);
        assert_eq!(Phase1Record::COLUMNS[4], "npeaks");
    }
}
