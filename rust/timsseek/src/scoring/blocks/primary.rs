//! Primary-scores family: main ranking score and peak-separation deltas.

use timsseek_macros::ScoreBlock;

/// Stage: apex (main_score is the weighted product at the joint apex;
/// deltas compare against the 2nd/3rd global peaks).
/// A zero score and tied peaks are legitimate. ln(1+x) maps both to zero.
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct PrimaryScores {
    #[feat(ln1p)]
    pub main_score: f32,
    #[feat(ln1p)]
    pub delta_next: f32,
    #[feat(ln1p)]
    pub delta_second_next: f32,
}

impl PrimaryScores {
    /// What main scoring ranks candidates by. Every later sort reads it here,
    /// so no two can disagree. May be non-finite.
    pub fn rank(&self) -> f32 {
        self.main_score
    }
}
