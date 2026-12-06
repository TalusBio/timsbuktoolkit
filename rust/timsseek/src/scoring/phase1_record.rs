//! Scalars of one Phase-1 candidate at its picked apex.
//!
//! The row of the Phase-1 dump ([`super::phase1_dump`]). Not used by the
//! search itself.

use timsquery::traits::KeyLike;

use super::apex_finding::{
    ApexScratch,
    Located,
    measure_apex,
};
use super::rank::RankScore;

/// What the apex finder and the scorer say about one candidate at the
/// Phase-1 apex, on the Phase-1 (raw) fill.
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
}

impl Phase1Record {
    /// The record of a calibrant at its pick: the finder's and the calibrant
    /// rank's values, and the main-scoring blocks measured on the same raw
    /// fill (NaN where that measurement fails).
    pub(super) fn measure<K: KeyLike + Default>(
        located: &Located<'_, K>,
        rank: RankScore,
        scratch: &mut ApexScratch,
    ) -> Self {
        let pick = located.pick();
        let full = measure_apex(located, scratch).ok();
        Self {
            apex_rt_s: pick.retention_time_ms() as f32 / 1000.0,
            profile_value: pick.profile_value(),
            calibrant_rank: rank.get(),
            final_rank: full.map_or(f32::NAN, |blocks| blocks.rank()),
            npeaks: full.map_or(f32::NAN, |blocks| f32::from(blocks.counts.npeaks)),
            ms2_summed_intensity: full
                .map_or(f32::NAN, |blocks| blocks.intensities.ms2_summed_intensity),
            ms1_summed_intensity: full
                .map_or(f32::NAN, |blocks| blocks.intensities.ms1_summed_intensity),
            peak_width_cycles: full.map_or(f32::NAN, |blocks| blocks.peak_width_cycles),
            rising_cycles: f32::from(pick.rising_cycles()),
            falling_cycles: f32::from(pick.falling_cycles()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_follow_the_column_order() {
        let record = Phase1Record {
            npeaks: 4.0,
            ..Phase1Record::MISSING
        };
        let values = record.values();
        assert_eq!(values.len(), Phase1Record::COLUMNS.len());
        assert_eq!(Phase1Record::COLUMNS[4], "npeaks");
        assert_eq!(values[4], 4.0);
        assert!(values[3].is_nan());
    }

    #[test]
    fn a_calibrant_record_reads_the_pick_the_rank_and_the_raw_measurement() {
        use crate::scoring::apex_finding::profile_argmax;
        use crate::scoring::apex_finding::tests::{
            extraction,
            rt_ms,
        };
        use crate::scoring::rank::calibrant_rank;
        use crate::scoring::traces::{
            Smoothing,
            TraceBuffers,
            TraceSpec,
        };

        let candidate = extraction(
            &[0.0, 1.0, 4.0, 21.0, 7.0, 1.0, 0.0],
            &[0.0, 1.0, 1.0, 8.0, 2.0, 0.0, 0.0],
        );
        let mut traces = TraceBuffers::new(TraceSpec::new(Smoothing::Off), 7, 1);
        let located = Located::new(traces.fill(&candidate), profile_argmax, &rt_ms).unwrap();
        let rank = calibrant_rank(&located).unwrap();
        let record = Phase1Record::measure(&located, rank, &mut ApexScratch::new(1));
        let blocks = measure_apex(&located, &mut ApexScratch::new(1)).unwrap();
        let pick = located.pick();

        assert_eq!(record.apex_rt_s, 3.0);
        assert_eq!(record.profile_value, pick.profile_value());
        assert_eq!(record.calibrant_rank, rank.get());
        assert_eq!(record.final_rank, blocks.rank());
        assert_eq!(record.npeaks, 1.0);
        assert_eq!(record.ms2_summed_intensity, 21.0);
        assert_eq!(record.ms1_summed_intensity, 8.0);
        assert_eq!(record.peak_width_cycles, blocks.peak_width_cycles());
        assert_eq!(record.rising_cycles, f32::from(pick.rising_cycles()));
        assert_eq!(record.falling_cycles, f32::from(pick.falling_cycles()));
    }
}
