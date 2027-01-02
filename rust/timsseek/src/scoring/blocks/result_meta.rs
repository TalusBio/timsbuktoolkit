//! Result metadata written to Parquet after rescoring.

use timsseek_macros::ScoreBlock;

/// Stage: post-model (output-only).
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct ResultMeta {
    pub discriminant_score: f32,
    /// The one to filter on: the worse of this run's and the one the library
    /// carries from an experiment.
    pub qvalue: f32,
    /// Against the decoys of this run alone.
    pub run_qvalue: f32,
}
