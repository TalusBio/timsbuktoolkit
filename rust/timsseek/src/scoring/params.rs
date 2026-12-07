//! Scoring parameters: the `[scoring]` configuration section.
//!
//! [`ScoringParams`] holds `[scoring.main]`, the [`TraceSpec`] main scoring
//! fills its traces with: `smoothing` and the apex-profile knobs
//! ([`ProfileParams`]). Calibrant search is not configurable (raw fill,
//! default profile). Every field is validated where it is deserialized, by
//! its type, so a loaded value is always one the kernels accept; unknown keys
//! fail the load. The same struct is what the kernels read and what a run
//! records.

use std::fmt;

use serde::{
    Deserialize,
    Serialize,
};

use super::traces::{
    MAIN_SMOOTHING,
    TraceSpec,
};

/// Every scoring knob a run can set. `Default` reproduces the shipped
/// behavior.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ScoringParams {
    /// `[scoring.main]`: how main scoring fills and profiles its traces.
    pub main: TraceSpec,
}

impl Default for ScoringParams {
    fn default() -> Self {
        Self {
            main: TraceSpec::new(MAIN_SMOOTHING),
        }
    }
}

/// The apex-profile knobs:
/// `apex = cos^cos_pow * I^i_exp * (s_ratio + s_norm)`, then `blur_passes`
/// Gaussian blurs. `Default` holds the bench-validated shipping values.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ProfileParams {
    /// Cosine exponent in the base profile: `cos^cos_pow`.
    pub cos_pow: NonNegative,
    /// Log-intensity exponent in the base profile: `I^i_exp`.
    pub i_exp: NonNegative,
    /// Additive Scribe floor: `apex = C * (s_ratio + s_norm)`.
    pub s_ratio: NonNegative,
    /// Gaussian-blur passes applied to the base profile (0 = none).
    pub blur_passes: BlurPasses,
}

impl Default for ProfileParams {
    fn default() -> Self {
        // Optuna-tuned on the apex_sim canonical+broad+narrow recovery suites
        // (summed pass2%), rounded to robust non-degenerate values.
        Self {
            cos_pow: NonNegative::new_const(0.25),
            i_exp: NonNegative::new_const(1.0),
            s_ratio: NonNegative::new_const(0.25),
            blur_passes: BlurPasses::new_const(2),
        }
    }
}

/// Why a parameter value was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ParamError {
    /// NaN or infinite.
    NotFinite(f32),
    /// Below zero.
    Negative(f32),
    /// Above [`NonNegative::MAX`].
    TooLarge(f32),
    /// More than [`BlurPasses::MAX`].
    TooManyBlurPasses(u32),
}

impl fmt::Display for ParamError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite(value) => write!(f, "{value} is not finite"),
            Self::Negative(value) => write!(f, "{value} is negative; the minimum is 0"),
            Self::TooLarge(value) => {
                write!(
                    f,
                    "{value} is too large; the maximum is {}",
                    NonNegative::MAX
                )
            }
            Self::TooManyBlurPasses(passes) => {
                write!(
                    f,
                    "{passes} blur passes; the maximum is {}",
                    BlurPasses::MAX
                )
            }
        }
    }
}

impl std::error::Error for ParamError {}

/// A finite `f32` in `0..=MAX`. A negative exponent sends a zero cosine or
/// intensity to infinity; a negative floor can flip the profile's sign; NaN or
/// infinity poisons the argmax. The cap keeps the profile finite: the log
/// intensity of any finite `f32` is at most 88.7, and `88.7^8 * (8 + 1)` is
/// about 3e16, far below `f32::MAX`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "f32", into = "f32")]
pub struct NonNegative(f32);

impl NonNegative {
    /// Largest accepted value.
    pub const MAX: f32 = 8.0;

    /// `value` when finite and in `0..=MAX`.
    pub fn new(value: f32) -> Result<Self, ParamError> {
        if !value.is_finite() {
            return Err(ParamError::NotFinite(value));
        }
        if value < 0.0 {
            return Err(ParamError::Negative(value));
        }
        if value > Self::MAX {
            return Err(ParamError::TooLarge(value));
        }
        Ok(Self(value))
    }

    /// For compile-time constants; panics on a value [`Self::new`] refuses.
    const fn new_const(value: f32) -> Self {
        assert!(value.is_finite());
        assert!(value >= 0.0);
        assert!(value <= Self::MAX);
        Self(value)
    }

    #[must_use]
    pub const fn get(self) -> f32 {
        self.0
    }
}

impl TryFrom<f32> for NonNegative {
    type Error = ParamError;

    fn try_from(value: f32) -> Result<Self, ParamError> {
        Self::new(value)
    }
}

impl From<NonNegative> for f32 {
    fn from(value: NonNegative) -> Self {
        value.0
    }
}

/// Gaussian-blur passes over the apex profile, at most [`Self::MAX`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "u32", into = "u32")]
pub struct BlurPasses(u32);

impl BlurPasses {
    /// Each pass is a `[0.25, 0.5, 0.25]` kernel, so `n` passes blur with a
    /// standard deviation of `sqrt(n / 2)` cycles: 16 passes is about 2.8
    /// cycles, already wider than the seven-cycle smoothing window.
    pub const MAX: u32 = 16;

    /// `passes` when at most [`Self::MAX`].
    pub fn new(passes: u32) -> Result<Self, ParamError> {
        if passes > Self::MAX {
            return Err(ParamError::TooManyBlurPasses(passes));
        }
        Ok(Self(passes))
    }

    /// For compile-time constants; panics on a value [`Self::new`] refuses.
    const fn new_const(passes: u32) -> Self {
        assert!(passes <= Self::MAX);
        Self(passes)
    }

    #[must_use]
    pub const fn get(self) -> u32 {
        self.0
    }
}

impl TryFrom<u32> for BlurPasses {
    type Error = ParamError;

    fn try_from(passes: u32) -> Result<Self, ParamError> {
        Self::new(passes)
    }
}

impl From<BlurPasses> for u32 {
    fn from(passes: BlurPasses) -> Self {
        passes.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scoring::traces::Smoothing;

    #[test]
    fn defaults_are_the_shipping_values() {
        let params = ScoringParams::default();
        assert_eq!(params.main.smoothing, Smoothing::SavGol7);
        let profile = params.main.profile;
        assert_eq!(profile.cos_pow.get(), 0.25);
        assert_eq!(profile.i_exp.get(), 1.0);
        assert_eq!(profile.s_ratio.get(), 0.25);
        assert_eq!(profile.blur_passes.get(), 2);
    }

    #[test]
    fn non_negative_accepts_zero_through_max_and_refuses_the_rest() {
        assert_eq!(NonNegative::new(0.0).map(NonNegative::get), Ok(0.0));
        assert_eq!(
            NonNegative::new(NonNegative::MAX).map(NonNegative::get),
            Ok(NonNegative::MAX)
        );
        assert_eq!(NonNegative::new(8.001), Err(ParamError::TooLarge(8.001)));
        assert_eq!(NonNegative::new(50.0), Err(ParamError::TooLarge(50.0)));
        assert_eq!(NonNegative::new(-1e-6), Err(ParamError::Negative(-1e-6)));
        assert_eq!(
            NonNegative::new(f32::INFINITY),
            Err(ParamError::NotFinite(f32::INFINITY))
        );
        assert!(matches!(
            NonNegative::new(f32::NAN),
            Err(ParamError::NotFinite(value)) if value.is_nan()
        ));
    }

    #[test]
    fn blur_passes_accepts_up_to_the_maximum() {
        assert_eq!(BlurPasses::new(0).map(BlurPasses::get), Ok(0));
        assert_eq!(
            BlurPasses::new(BlurPasses::MAX).map(BlurPasses::get),
            Ok(BlurPasses::MAX)
        );
        assert_eq!(
            BlurPasses::new(BlurPasses::MAX + 1),
            Err(ParamError::TooManyBlurPasses(BlurPasses::MAX + 1))
        );
    }
}
