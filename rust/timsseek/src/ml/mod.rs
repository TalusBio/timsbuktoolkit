pub mod cv;
mod feature_table;
pub mod lda;
mod mlp;
mod mlp_fold;
pub mod qvalues;
pub use cv::RescoreFeatureStats;
pub use qvalues::{
    RescoreError,
    RescoreResult,
    rescore_with,
};

use serde::{
    Deserialize,
    Serialize,
};

/// Fold count shared by GBM, LDA and hybrid rescoring.
///
/// Must be >= 3: `CrossValidatedScorer` asserts its `MIN_CV_FOLDS` floor at
/// construction. Each fold model fits on the other folds and scores its own
/// fold once, so there is no averaging over folds.
pub const N_RESCORE_FOLDS: u8 = 3;

/// Five folds give each MLP about 64% of the rows for fitting after the
/// early-stopping split. Only the ensemble for the held-out fold scores a row.
const N_MLP_FOLDS: u8 = 5;

/// Which rescorer produces the final discriminant score.
///
/// Selected via the `rescore_model` config field / the `--rescore-model` CLI
/// flag (CLI wins). Dispatch through [`rescore_with`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum RescoreModel {
    /// Gradient-boosted trees over all linear and nonlinear features.
    Gbm,
    /// Sage-style shrinkage LDA on the linear features only.
    Lda,
    /// Cross-fit LDA followed by GBM on nonlinear features plus the LDA score.
    Hybrid,
    /// MLP over all linear and nonlinear features.
    #[default]
    Mlp,
}

/// Salt XORed into every rescorer seed: the fold shuffle (all models), the
/// booster's row/column sampling (GBM, hybrid) and the weight init (MLP).
///
/// Rescoring is deterministic, so a single run says nothing about how much of
/// a metric difference is seed noise. Rerunning one build under a few salts
/// measures that spread. The default, 0, is the identity under XOR, so an
/// unsalted run keeps the compiled seeds and its scores bit for bit.
///
/// Scope is the rescorer only. Phase-1 calibrant sampling has its own seeds;
/// salting those too would change the calibration and the candidate set, and
/// the measured spread would no longer be the rescorer's.
///
/// Selected via the `rescore_seed_salt` config field / the
/// `--rescore-seed-salt` CLI flag (CLI wins).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(transparent)]
pub struct RescoreSeedSalt(pub u64);

impl RescoreSeedSalt {
    /// The seed a component uses under this salt.
    ///
    /// ```
    /// use timsseek::ml::RescoreSeedSalt;
    /// assert_eq!(RescoreSeedSalt::default().apply(42), 42);
    /// assert_ne!(RescoreSeedSalt(1).apply(42), 42);
    /// ```
    #[must_use]
    pub const fn apply(self, seed: u64) -> u64 {
        seed ^ self.0
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TargetDecoy {
    Target,
    Decoy,
}

pub trait LabelledScore {
    fn get_label(&self) -> TargetDecoy;
    fn assign_qval(&mut self, q: f32);
    fn get_qval(&self) -> f32;
}

impl LabelledScore for (f64, TargetDecoy, f32) {
    fn get_label(&self) -> TargetDecoy {
        self.1
    }

    fn assign_qval(&mut self, q: f32) {
        self.2 = q
    }

    fn get_qval(&self) -> f32 {
        self.2
    }
}
