//! What mobility says about a candidate. A run that does not measure it has no
//! such block: no values, no model inputs and no result columns.

use timsquery::Target;
use timsseek_macros::ScoreBlock;

use crate::data_sources::reference_library::RefQuery;
use crate::scoring::offsets::{
    MzMobilityOffsets,
    ObservedMobility,
};
use crate::scoring::{
    NUM_MS1_IONS,
    NUM_MS2_IONS,
};

/// Stage: spectrum (from the refined pass's offsets).
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct MobilityScores {
    /// The library's 1/K0; NaN when it has none.
    #[feat(raw, linear = false, optional)]
    pub precursor_mobility: f32,
    #[feat(raw, linear = false, optional)]
    pub obs_mobility: f32,
    #[feat(raw, isna)]
    pub delta_ms1_ms2_mobility: f32,
    #[feat(raw, optional)]
    pub sq_delta_ms1_ms2_mobility: f32,
    /// In percent of where the ions were expected, most intense ion first.
    #[feat(raw, optional)]
    pub ms2_mobility_errors: [f32; NUM_MS2_IONS],
    #[feat(raw, optional)]
    pub ms1_mobility_errors: [f32; NUM_MS1_IONS],
}

impl MobilityScores {
    /// Mobility errors are relative to `expected`.
    pub fn compute(
        query: &RefQuery<'_>,
        offsets: &MzMobilityOffsets,
        expected: Option<f32>,
    ) -> Self {
        let ObservedMobility { ms1, ms2, all } = offsets.mobility();
        let delta = (ms1 - ms2) as f32;
        Self {
            precursor_mobility: query.mobility_ook0().unwrap_or(f32::NAN),
            obs_mobility: all as f32,
            delta_ms1_ms2_mobility: delta,
            sq_delta_ms1_ms2_mobility: delta * delta,
            ms2_mobility_errors: offsets.ms2_mobility_errors(expected),
            ms1_mobility_errors: offsets.ms1_mobility_errors(expected),
        }
    }
}
