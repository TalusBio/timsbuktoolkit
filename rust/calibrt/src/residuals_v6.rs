//! The v6 residual block, the one strict layout every v6 reader decodes.
//!
//! These are wire types only: every struct denies unknown keys, every key is
//! required (nullable ones are written as `null`), and the tolerance enums
//! accept only their canonical tags. The crate that measures residuals converts
//! them to and from its own types.
use crate::saved_calibration::required_nullable;

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResidualsV6 {
    pub errors: ErrorsV6,
    #[serde(deserialize_with = "required_nullable")]
    pub mz_error_histograms: Option<HistogramsV6>,
    #[serde(deserialize_with = "required_nullable")]
    pub mz_fits: Option<MzFitsV6>,
    #[serde(deserialize_with = "required_nullable")]
    pub poisson_gain: Option<f64>,
    pub derivation: DerivationV6,
    pub tolerance: ToleranceV6,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ErrorsV6 {
    pub ms1_mz_ppm: StatsV6,
    pub ms2_mz_ppm: StatsV6,
    pub mobility_pct: StatsV6,
    pub rt_seconds: StatsV6,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StatsV6 {
    pub mean: f32,
    pub stdev: f32,
    pub median: f32,
    pub mad: f32,
    pub n: usize,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HistogramsV6 {
    pub ms1: HistogramV6,
    pub ms2: HistogramV6,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HistogramV6 {
    pub start_ppm: f64,
    pub bin_width_ppm: f64,
    pub counts: Vec<u32>,
    pub underflow: u32,
    pub overflow: u32,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MzFitsV6 {
    pub ms1: MzFitOutcomeV6,
    pub ms2: MzFitOutcomeV6,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
pub enum MzFitOutcomeV6 {
    Fitted(MzFitV6),
    Fallback {
        reason: MzFitFailureV6,
        n: usize,
        #[serde(deserialize_with = "required_nullable")]
        estimate: Option<MzFitV6>,
    },
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MzFitV6 {
    pub mu: f64,
    pub sigma: f64,
    pub background_fraction: f64,
    pub iterations: u16,
    pub converged: bool,
    pub n: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MzFitFailureV6 {
    NoSharedPpmWindow,
    InvalidWindow,
    TooFewSamples,
    CollapsedSigma,
    BackgroundDominated,
    GaussianSpansWindow,
    NoEvidenceAgainstUniform,
    WindowDoesNotOverlap,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DerivationV6 {
    pub method: String,
    pub sigma: SigmaV6,
    pub floors: FloorsV6,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SigmaV6 {
    pub mz: f32,
    pub mobility: f32,
    pub rt: f32,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FloorsV6 {
    pub mobility_pct: f32,
    pub rt_minutes: f32,
}

/// Separate `ms1` and `ms2`, all five keys required: v4's shared `ms` is not v6.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ToleranceV6 {
    pub ms1: MzToleranceV6,
    pub ms2: MzToleranceV6,
    pub rt: RtToleranceV6,
    pub mobility: MobilityToleranceV6,
    pub quad: QuadToleranceV6,
}

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum MzToleranceV6 {
    Absolute((f64, f64)),
    Ppm((f64, f64)),
}

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum RtToleranceV6 {
    Minutes((f32, f32)),
    Pct((f32, f32)),
    Unrestricted,
}

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum MobilityToleranceV6 {
    Absolute((f32, f32)),
    Pct((f32, f32)),
    Unrestricted,
}

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum QuadToleranceV6 {
    Absolute((f32, f32)),
}

/// Where a v6 residual block may hold a JSON array, as paths relative to
/// `residuals` (`*` matches any key or index). Everywhere else an array would be
/// a struct written positionally, which serde would otherwise accept.
pub(crate) const ARRAY_PATHS: &[&[&str]] = &[
    &["mz_error_histograms", "*", "counts"],
    &["tolerance", "*", "*"],
];
