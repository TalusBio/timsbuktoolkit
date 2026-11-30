//! How [`ResidualBlock`] reads and writes in `calibration.json`.
//!
//! v4 and v5 decode leniently, through the in-memory types' own serde (aliases
//! and the shared `ms` tolerance included), and normalize into
//! [`ResidualBlock`]. v6 goes through calibrt's strict [`ResidualsV6`], the one
//! layout every v6 reader decodes.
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
use calibrt::{
    DerivationV6,
    ErrorsV6,
    FloorsV6,
    HistogramV6,
    HistogramsV6,
    MobilityToleranceV6,
    MzFitFailureV6,
    MzFitOutcomeV6,
    MzFitV6,
    MzFitsV6,
    MzToleranceV6,
    QuadToleranceV6,
    ResidualsV6,
    RtToleranceV6,
    SigmaV6,
    StatsV6,
    ToleranceV6,
};
use serde::Deserialize;
use timsquery::Tolerance;
use timsquery::models::tolerance::{
    MobilityTolerance,
    MzTolerance,
    QuadTolerance,
    RtTolerance,
};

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

impl calibrt::ResidualCodec for ResidualBlock {
    type Legacy = ResidualsLegacy;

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
                ms1_mz_ppm: stats(&errors.ms1_mz_ppm),
                ms2_mz_ppm: stats(&errors.ms2_mz_ppm),
                mobility_pct: stats(&errors.mobility_pct),
                rt_seconds: stats(&errors.rt_seconds),
            },
            mz_error_histograms: mz_error_histograms.map(|h| MzErrorHistograms {
                ms1: histogram(h.ms1),
                ms2: histogram(h.ms2),
            }),
            mz_fits: mz_fits.map(|fits| MzFits {
                ms1: fit_outcome(fits.ms1),
                ms2: fit_outcome(fits.ms2),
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
                ms1: mz_tolerance(tolerance.ms1),
                ms2: mz_tolerance(tolerance.ms2),
                rt: match tolerance.rt {
                    RtToleranceV6::Minutes(window) => RtTolerance::Minutes(window),
                    RtToleranceV6::Pct(window) => RtTolerance::Pct(window),
                    RtToleranceV6::Unrestricted => RtTolerance::Unrestricted,
                },
                mobility: match tolerance.mobility {
                    MobilityToleranceV6::Absolute(window) => MobilityTolerance::Absolute(window),
                    MobilityToleranceV6::Pct(window) => MobilityTolerance::Pct(window),
                    MobilityToleranceV6::Unrestricted => MobilityTolerance::Unrestricted,
                },
                quad: match tolerance.quad {
                    QuadToleranceV6::Absolute(window) => QuadTolerance::Absolute(window),
                },
            },
        }
    }
}

impl calibrt::ResidualEncode for ResidualBlock {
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
                ms1_mz_ppm: stats_v6(&errors.ms1_mz_ppm),
                ms2_mz_ppm: stats_v6(&errors.ms2_mz_ppm),
                mobility_pct: stats_v6(&errors.mobility_pct),
                rt_seconds: stats_v6(&errors.rt_seconds),
            },
            mz_error_histograms: mz_error_histograms.as_ref().map(|h| HistogramsV6 {
                ms1: histogram_v6(&h.ms1),
                ms2: histogram_v6(&h.ms2),
            }),
            mz_fits: mz_fits.map(|fits| MzFitsV6 {
                ms1: fit_outcome_v6(fits.ms1),
                ms2: fit_outcome_v6(fits.ms2),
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
                ms1: mz_tolerance_v6(tolerance.ms1),
                ms2: mz_tolerance_v6(tolerance.ms2),
                rt: match tolerance.rt {
                    RtTolerance::Minutes(window) => RtToleranceV6::Minutes(window),
                    RtTolerance::Pct(window) => RtToleranceV6::Pct(window),
                    RtTolerance::Unrestricted => RtToleranceV6::Unrestricted,
                },
                mobility: match tolerance.mobility {
                    MobilityTolerance::Absolute(window) => MobilityToleranceV6::Absolute(window),
                    MobilityTolerance::Pct(window) => MobilityToleranceV6::Pct(window),
                    MobilityTolerance::Unrestricted => MobilityToleranceV6::Unrestricted,
                },
                quad: match tolerance.quad {
                    QuadTolerance::Absolute(window) => QuadToleranceV6::Absolute(window),
                },
            },
        }
    }
}

fn stats(wire: &StatsV6) -> ErrorStats {
    let StatsV6 {
        mean,
        stdev,
        median,
        mad,
        n,
    } = *wire;
    ErrorStats {
        mean,
        stdev,
        median,
        mad,
        n,
    }
}

fn stats_v6(stats: &ErrorStats) -> StatsV6 {
    let ErrorStats {
        mean,
        stdev,
        median,
        mad,
        n,
    } = *stats;
    StatsV6 {
        mean,
        stdev,
        median,
        mad,
        n,
    }
}

fn histogram(wire: HistogramV6) -> MzErrorHistogram {
    let HistogramV6 {
        start_ppm,
        bin_width_ppm,
        counts,
        underflow,
        overflow,
    } = wire;
    MzErrorHistogram {
        start_ppm,
        bin_width_ppm,
        counts,
        underflow,
        overflow,
    }
}

fn histogram_v6(histogram: &MzErrorHistogram) -> HistogramV6 {
    let MzErrorHistogram {
        start_ppm,
        bin_width_ppm,
        counts,
        underflow,
        overflow,
    } = histogram;
    HistogramV6 {
        start_ppm: *start_ppm,
        bin_width_ppm: *bin_width_ppm,
        counts: counts.clone(),
        underflow: *underflow,
        overflow: *overflow,
    }
}

fn mz_fit(wire: MzFitV6) -> MzFit {
    let MzFitV6 {
        mu,
        sigma,
        background_fraction,
        iterations,
        converged,
        n,
    } = wire;
    MzFit {
        mu,
        sigma,
        background_fraction,
        iterations,
        converged,
        n,
    }
}

fn mz_fit_v6(fit: MzFit) -> MzFitV6 {
    let MzFit {
        mu,
        sigma,
        background_fraction,
        iterations,
        converged,
        n,
    } = fit;
    MzFitV6 {
        mu,
        sigma,
        background_fraction,
        iterations,
        converged,
        n,
    }
}

fn fit_outcome(wire: MzFitOutcomeV6) -> MzFitOutcome {
    match wire {
        MzFitOutcomeV6::Fitted(fit) => MzFitOutcome::Fitted(mz_fit(fit)),
        MzFitOutcomeV6::Fallback {
            reason,
            n,
            estimate,
        } => MzFitOutcome::Fallback {
            reason: match reason {
                MzFitFailureV6::NoSharedPpmWindow => MzFitFailure::NoSharedPpmWindow,
                MzFitFailureV6::InvalidWindow => MzFitFailure::InvalidWindow,
                MzFitFailureV6::TooFewSamples => MzFitFailure::TooFewSamples,
                MzFitFailureV6::CollapsedSigma => MzFitFailure::CollapsedSigma,
                MzFitFailureV6::BackgroundDominated => MzFitFailure::BackgroundDominated,
                MzFitFailureV6::GaussianSpansWindow => MzFitFailure::GaussianSpansWindow,
                MzFitFailureV6::NoEvidenceAgainstUniform => MzFitFailure::NoEvidenceAgainstUniform,
                MzFitFailureV6::WindowDoesNotOverlap => MzFitFailure::WindowDoesNotOverlap,
            },
            n,
            estimate: estimate.map(mz_fit),
        },
    }
}

fn fit_outcome_v6(outcome: MzFitOutcome) -> MzFitOutcomeV6 {
    match outcome {
        MzFitOutcome::Fitted(fit) => MzFitOutcomeV6::Fitted(mz_fit_v6(fit)),
        MzFitOutcome::Fallback {
            reason,
            n,
            estimate,
        } => MzFitOutcomeV6::Fallback {
            reason: match reason {
                MzFitFailure::NoSharedPpmWindow => MzFitFailureV6::NoSharedPpmWindow,
                MzFitFailure::InvalidWindow => MzFitFailureV6::InvalidWindow,
                MzFitFailure::TooFewSamples => MzFitFailureV6::TooFewSamples,
                MzFitFailure::CollapsedSigma => MzFitFailureV6::CollapsedSigma,
                MzFitFailure::BackgroundDominated => MzFitFailureV6::BackgroundDominated,
                MzFitFailure::GaussianSpansWindow => MzFitFailureV6::GaussianSpansWindow,
                MzFitFailure::NoEvidenceAgainstUniform => MzFitFailureV6::NoEvidenceAgainstUniform,
                MzFitFailure::WindowDoesNotOverlap => MzFitFailureV6::WindowDoesNotOverlap,
            },
            n,
            estimate: estimate.map(mz_fit_v6),
        },
    }
}

fn mz_tolerance(wire: MzToleranceV6) -> MzTolerance {
    match wire {
        MzToleranceV6::Absolute(window) => MzTolerance::Absolute(window),
        MzToleranceV6::Ppm(window) => MzTolerance::Ppm(window),
    }
}

fn mz_tolerance_v6(tolerance: MzTolerance) -> MzToleranceV6 {
    match tolerance {
        MzTolerance::Absolute(window) => MzToleranceV6::Absolute(window),
        MzTolerance::Ppm(window) => MzToleranceV6::Ppm(window),
    }
}
