//! The residual block's wire forms in `calibration.json`.
//!
//! v4 and v5 decode leniently, through the in-memory types' own serde (aliases
//! and the shared `ms` tolerance included), and normalize into
//! [`ResidualBlock`]. v6 has a strict tree of its own: every struct denies
//! unknown keys, every key is required, and no v4 spelling is accepted. The two
//! never share a struct, so loosening a legacy decoder cannot loosen v6.
use super::{
    DerivationParams,
    DimensionErrors,
    ErrorStats,
    FloorsTriplet,
    MzErrorHistogram,
    MzErrorHistograms,
    MzFit,
    MzFitFailure,
    MzFitOutcome,
    MzFits,
    ResidualBlock,
    SigmaTriplet,
};
use calibrt::required_nullable;
use serde::{
    Deserialize,
    Serialize,
};
use timsquery::Tolerance;
use timsquery::models::tolerance::{
    MobilityTolerance,
    MzTolerance,
    QuadTolerance,
    RtTolerance,
};

impl calibrt::ResidualCodec for ResidualBlock {
    type Legacy = ResidualsLegacy;
    type V6 = ResidualsV6;

    fn from_legacy(legacy: ResidualsLegacy) -> Self {
        let ResidualsLegacy {
            errors,
            mz_error_histograms,
            mz_fits,
            poisson_gain,
            derivation,
            tolerance,
        } = legacy;
        Self {
            errors,
            mz_error_histograms,
            mz_fits,
            poisson_gain,
            derivation,
            tolerance,
        }
    }

    fn from_v6(wire: ResidualsV6) -> Self {
        let ResidualsV6 {
            errors,
            mz_error_histograms,
            mz_fits,
            poisson_gain,
            derivation,
            tolerance,
        } = wire;
        Self {
            errors: DimensionErrors {
                ms1_mz_ppm: errors.ms1_mz_ppm.into(),
                ms2_mz_ppm: errors.ms2_mz_ppm.into(),
                mobility_pct: errors.mobility_pct.into(),
                rt_seconds: errors.rt_seconds.into(),
            },
            mz_error_histograms: mz_error_histograms.map(|h| MzErrorHistograms {
                ms1: h.ms1.into(),
                ms2: h.ms2.into(),
            }),
            mz_fits: mz_fits.map(|fits| MzFits {
                ms1: fits.ms1.into(),
                ms2: fits.ms2.into(),
            }),
            poisson_gain,
            derivation: DerivationParams {
                method: derivation.method,
                sigma: SigmaTriplet {
                    mz: derivation.sigma.mz,
                    mobility: derivation.sigma.mobility,
                    rt: derivation.sigma.rt,
                },
                floors: FloorsTriplet {
                    mobility_pct: derivation.floors.mobility_pct,
                    rt_minutes: derivation.floors.rt_minutes,
                },
            },
            tolerance: Tolerance {
                ms1: tolerance.ms1,
                ms2: tolerance.ms2,
                rt: tolerance.rt,
                mobility: tolerance.mobility,
                quad: tolerance.quad,
            },
        }
    }

    fn to_v6(&self) -> ResidualsV6 {
        let Self {
            errors,
            mz_error_histograms,
            mz_fits,
            poisson_gain,
            derivation,
            tolerance,
        } = self;
        ResidualsV6 {
            errors: ErrorsV6 {
                ms1_mz_ppm: (&errors.ms1_mz_ppm).into(),
                ms2_mz_ppm: (&errors.ms2_mz_ppm).into(),
                mobility_pct: (&errors.mobility_pct).into(),
                rt_seconds: (&errors.rt_seconds).into(),
            },
            mz_error_histograms: mz_error_histograms.as_ref().map(|h| HistogramsV6 {
                ms1: (&h.ms1).into(),
                ms2: (&h.ms2).into(),
            }),
            mz_fits: mz_fits.map(|fits| MzFitsV6 {
                ms1: fits.ms1.into(),
                ms2: fits.ms2.into(),
            }),
            poisson_gain: *poisson_gain,
            derivation: DerivationV6 {
                method: derivation.method.clone(),
                sigma: SigmaV6 {
                    mz: derivation.sigma.mz,
                    mobility: derivation.sigma.mobility,
                    rt: derivation.sigma.rt,
                },
                floors: FloorsV6 {
                    mobility_pct: derivation.floors.mobility_pct,
                    rt_minutes: derivation.floors.rt_minutes,
                },
            },
            tolerance: ToleranceV6 {
                ms1: tolerance.ms1,
                ms2: tolerance.ms2,
                rt: tolerance.rt.clone(),
                mobility: tolerance.mobility.clone(),
                quad: tolerance.quad.clone(),
            },
        }
    }
}

/// The v4/v5 residual block, decoded as those readers always did: `errors`
/// accepts v4's `mz_ppm`, `tolerance` v4's shared `ms`, and unknown keys pass.
#[derive(Deserialize)]
pub struct ResidualsLegacy {
    errors: DimensionErrors,
    #[serde(default)]
    mz_error_histograms: Option<MzErrorHistograms>,
    #[serde(default)]
    mz_fits: Option<MzFits>,
    #[serde(default)]
    poisson_gain: Option<f64>,
    derivation: DerivationParams,
    tolerance: Tolerance,
}

/// The v6 residual block.
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResidualsV6 {
    errors: ErrorsV6,
    #[serde(deserialize_with = "required_nullable")]
    mz_error_histograms: Option<HistogramsV6>,
    #[serde(deserialize_with = "required_nullable")]
    mz_fits: Option<MzFitsV6>,
    #[serde(deserialize_with = "required_nullable")]
    poisson_gain: Option<f64>,
    derivation: DerivationV6,
    tolerance: ToleranceV6,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ErrorsV6 {
    ms1_mz_ppm: StatsV6,
    ms2_mz_ppm: StatsV6,
    mobility_pct: StatsV6,
    rt_seconds: StatsV6,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct StatsV6 {
    mean: f32,
    stdev: f32,
    median: f32,
    mad: f32,
    n: usize,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct HistogramsV6 {
    ms1: HistogramV6,
    ms2: HistogramV6,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct HistogramV6 {
    start_ppm: f64,
    bin_width_ppm: f64,
    counts: Vec<u32>,
    underflow: u32,
    overflow: u32,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct MzFitsV6 {
    ms1: MzFitOutcomeV6,
    ms2: MzFitOutcomeV6,
}

#[derive(Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
enum MzFitOutcomeV6 {
    Fitted {
        mu: f64,
        sigma: f64,
        background_fraction: f64,
        iterations: u16,
        converged: bool,
        n: usize,
    },
    Fallback {
        reason: MzFitFailure,
        n: usize,
        #[serde(deserialize_with = "required_nullable")]
        estimate: Option<MzFitV6>,
    },
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct MzFitV6 {
    mu: f64,
    sigma: f64,
    background_fraction: f64,
    iterations: u16,
    converged: bool,
    n: usize,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct DerivationV6 {
    method: String,
    sigma: SigmaV6,
    floors: FloorsV6,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SigmaV6 {
    mz: f32,
    mobility: f32,
    rt: f32,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct FloorsV6 {
    mobility_pct: f32,
    rt_minutes: f32,
}

/// Separate `ms1` and `ms2`, all five keys required: v4's shared `ms` is not v6.
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ToleranceV6 {
    ms1: MzTolerance,
    ms2: MzTolerance,
    rt: RtTolerance,
    mobility: MobilityTolerance,
    quad: QuadTolerance,
}

impl From<&ErrorStats> for StatsV6 {
    fn from(stats: &ErrorStats) -> Self {
        let ErrorStats {
            mean,
            stdev,
            median,
            mad,
            n,
        } = *stats;
        Self {
            mean,
            stdev,
            median,
            mad,
            n,
        }
    }
}

impl From<StatsV6> for ErrorStats {
    fn from(stats: StatsV6) -> Self {
        let StatsV6 {
            mean,
            stdev,
            median,
            mad,
            n,
        } = stats;
        Self {
            mean,
            stdev,
            median,
            mad,
            n,
        }
    }
}

impl From<&MzErrorHistogram> for HistogramV6 {
    fn from(histogram: &MzErrorHistogram) -> Self {
        let MzErrorHistogram {
            start_ppm,
            bin_width_ppm,
            counts,
            underflow,
            overflow,
        } = histogram;
        Self {
            start_ppm: *start_ppm,
            bin_width_ppm: *bin_width_ppm,
            counts: counts.clone(),
            underflow: *underflow,
            overflow: *overflow,
        }
    }
}

impl From<HistogramV6> for MzErrorHistogram {
    fn from(histogram: HistogramV6) -> Self {
        let HistogramV6 {
            start_ppm,
            bin_width_ppm,
            counts,
            underflow,
            overflow,
        } = histogram;
        Self {
            start_ppm,
            bin_width_ppm,
            counts,
            underflow,
            overflow,
        }
    }
}

impl From<MzFit> for MzFitV6 {
    fn from(fit: MzFit) -> Self {
        let MzFit {
            mu,
            sigma,
            background_fraction,
            iterations,
            converged,
            n,
        } = fit;
        Self {
            mu,
            sigma,
            background_fraction,
            iterations,
            converged,
            n,
        }
    }
}

impl From<MzFitV6> for MzFit {
    fn from(fit: MzFitV6) -> Self {
        let MzFitV6 {
            mu,
            sigma,
            background_fraction,
            iterations,
            converged,
            n,
        } = fit;
        Self {
            mu,
            sigma,
            background_fraction,
            iterations,
            converged,
            n,
        }
    }
}

impl From<MzFitOutcome> for MzFitOutcomeV6 {
    fn from(outcome: MzFitOutcome) -> Self {
        match outcome {
            MzFitOutcome::Fitted(MzFit {
                mu,
                sigma,
                background_fraction,
                iterations,
                converged,
                n,
            }) => Self::Fitted {
                mu,
                sigma,
                background_fraction,
                iterations,
                converged,
                n,
            },
            MzFitOutcome::Fallback {
                reason,
                n,
                estimate,
            } => Self::Fallback {
                reason,
                n,
                estimate: estimate.map(MzFitV6::from),
            },
        }
    }
}

impl From<MzFitOutcomeV6> for MzFitOutcome {
    fn from(outcome: MzFitOutcomeV6) -> Self {
        match outcome {
            MzFitOutcomeV6::Fitted {
                mu,
                sigma,
                background_fraction,
                iterations,
                converged,
                n,
            } => Self::Fitted(MzFit {
                mu,
                sigma,
                background_fraction,
                iterations,
                converged,
                n,
            }),
            MzFitOutcomeV6::Fallback {
                reason,
                n,
                estimate,
            } => Self::Fallback {
                reason,
                n,
                estimate: estimate.map(MzFit::from),
            },
        }
    }
}
