//! Count families. `ApexCounts` are peak-shape counts at the apex; the single
//! `FinalizeCounts` field is the number of scored fragment ions, set when the
//! row is assembled.

use timsseek_macros::ScoreBlock;

/// Stage: apex (peak-shape counts).
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct ApexCounts {
    #[feat(raw)]
    pub rising_cycles: u8,
    #[feat(raw)]
    pub falling_cycles: u8,
    #[feat(raw)]
    pub npeaks: u8,
}

/// Stage: row assembly (number of scored fragment ions).
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct FinalizeCounts {
    #[feat(raw)]
    pub n_scored_fragments: u8,
}
