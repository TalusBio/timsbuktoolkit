mod accumulator;
pub(crate) mod apex_dsp;
pub mod apex_finding;
pub mod blocks;
mod denoise;
pub mod extraction;
pub mod offsets;
pub mod params;
pub mod parquet_writer;
pub mod phase1_dump;
pub mod phase1_record;
pub mod pipeline;
pub mod plan;
pub mod query_bounds;
pub mod rank;
pub mod results;
mod scores;
mod shadow;
pub mod skip;
pub mod spectrum;
pub mod timings;
pub mod traces;
mod window_map;

pub use scores::hyperscore;

pub use pipeline::{
    CALIBRANT_HEAP_GROUPS,
    CALIBRANT_RT_BANDS,
    CalibrantCandidate,
    CalibrantHeap,
    CalibrantWorker,
    CalibrationConfig,
    GatedBatch,
    GatedSlots,
    MainWorker,
    Scorer,
    StratifiedCalibrantHeaps,
};
pub use query_bounds::QueryBounds;
pub use rank::RankScore;
pub use results::{
    CompetedCandidate,
    FinalResult,
    ScoredCandidate,
    ScoringFields,
};
pub use skip::{
    SkipCounts,
    SkipReason,
};
pub use timings::{
    FileReport,
    PipelineReport,
    PrescoreTimings,
    RunReport,
    RunStatus,
    ScoreTimings,
    TargetDecoyCounts,
};

pub const NUM_MS2_IONS: usize = 7;
pub const NUM_MS1_IONS: usize = 3;
