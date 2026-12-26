use OptionallyRestricted::{
    Restricted,
    Unrestricted,
};
use half::f16;
use serde::{
    Deserialize,
    Serialize,
};
use timscentroid::utils::{
    OptionallyRestricted,
    TupleRange,
};

/// Tolerance settings for the search.
///
/// This is meant to encapsulate the different tolerances needed
/// for all the dimensions in a search.
///
/// Example:
/// ```
/// use timsquery::Tolerance;
///
/// let tolerance = Tolerance::default();
/// ```
///
/// Since every dimenion has a different way of defining its tolerance
/// every dimension has its own type (highly encourage you to thech the options
/// for each dimension).
///
/// Convention:
/// In contrast with how some software defines tolerance, here we define the ranges
/// in terms of positive values. For instance, here a tolerance of (1,1) on a value
/// of 10 means a range of (9,11) while in some software the same range would be defined
/// as (-1,1).
#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct Tolerance {
    pub ms1: MzTolerance,
    pub ms2: MzTolerance,
    pub rt: RtTolerance,
    pub mobility: MobilityTolerance,
    pub quad: QuadTolerance,
}

impl<'de> Deserialize<'de> for Tolerance {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        struct Input {
            ms: Option<MzTolerance>,
            ms1: Option<MzTolerance>,
            ms2: Option<MzTolerance>,
            #[serde(default)]
            rt: RtTolerance,
            mobility: MobilityTolerance,
            quad: QuadTolerance,
        }

        let input = Input::deserialize(deserializer)?;
        Ok(Self {
            ms1: input
                .ms1
                .or(input.ms)
                .ok_or_else(|| serde::de::Error::missing_field("ms1 (or shared ms)"))?,
            ms2: input
                .ms2
                .or(input.ms)
                .ok_or_else(|| serde::de::Error::missing_field("ms2 (or shared ms)"))?,
            rt: input.rt,
            mobility: input.mobility,
            quad: input.quad,
        })
    }
}

#[derive(Debug, Copy, Clone, Serialize, Deserialize, PartialEq)]
pub enum MzTolerance {
    #[serde(alias = "da")]
    Absolute((f64, f64)),
    #[serde(alias = "ppm")]
    Ppm((f64, f64)),
}

#[derive(Debug, Clone, Serialize, Deserialize, Default, PartialEq)]
pub enum RtTolerance {
    #[serde(alias = "minutes")]
    Minutes((f32, f32)),
    #[serde(alias = "percent")]
    Pct((f32, f32)),
    #[default]
    Unrestricted,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub enum MobilityTolerance {
    #[serde(alias = "absolute")]
    Absolute((f32, f32)),
    #[serde(alias = "percent")]
    #[serde(alias = "pct")]
    Pct((f32, f32)),
    Unrestricted,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub enum QuadTolerance {
    #[serde(alias = "absolute")]
    #[serde(alias = "da")]
    Absolute((f32, f32)),
}

impl Default for Tolerance {
    fn default() -> Self {
        Tolerance {
            ms1: MzTolerance::Ppm((20.0, 20.0)),
            ms2: MzTolerance::Ppm((20.0, 20.0)),
            rt: RtTolerance::Unrestricted,
            mobility: MobilityTolerance::Pct((3.0, 3.0)),
            quad: QuadTolerance::Absolute((0.1, 0.1)),
        }
    }
}

impl Tolerance {
    // ============================================================================
    // M/Z Tolerance Methods
    // ============================================================================

    /// The range is `(mz - low, mz + high)`, so it is well-formed whenever
    /// `low + high >= 0`, not only when both are positive. Carafe sends a
    /// negative `low` to encode a calibration offset; see
    /// `rust/timsquery/tests/carafe_contract/README.md`.
    const MZ_RANGE_INVARIANT: &str =
        "m/z tolerance produced an inverted range: low + high must be >= 0";

    /// Calculate the MS1 m/z tolerance range (returns f64).
    ///
    /// # Arguments
    ///
    /// * `mz` - Target m/z value in daltons
    ///
    /// # Returns
    ///
    /// A `TupleRange<f64>` representing `[mz - tolerance_low, mz + tolerance_high]`.
    /// The range is always restricted (m/z must have bounds).
    ///
    /// # Tolerance Types
    ///
    /// - `MzTolerance::Absolute((low, high))`: Fixed dalton range
    /// - `MzTolerance::Ppm((low, high))`: Parts-per-million range
    ///
    /// # Example
    ///
    /// ```
    /// use timsquery::Tolerance;
    ///
    /// let tol = Tolerance::default();  // 20 ppm default
    /// let range = tol.mz_range(500.0);
    ///
    /// // For 500 Da at 20 ppm: ±0.01 Da
    /// assert!((range.start() - 499.99).abs() < 0.001);
    /// assert!((range.end() - 500.01).abs() < 0.001);
    ///
    /// // Range is always bounded for m/z
    /// assert!(range.start() < range.end());
    /// ```
    pub fn mz_range(&self, mz: f64) -> TupleRange<f64> {
        self.ms1.mz_range(mz)
    }

    /// Calculate the MS1 m/z tolerance range (convenience method, returns f32).
    ///
    /// Same as [`mz_range`](Self::mz_range) but accepts and returns `f32`.
    pub fn mz_range_f32(&self, mz: f32) -> TupleRange<f32> {
        self.ms1.mz_range_f32(mz)
    }

    // ============================================================================
    // Retention Time Tolerance Methods
    // ============================================================================
    //
    // Note: RT methods return OptionallyRestricted because RT can be Unrestricted
    // (match all retention times), unlike m/z which must always have bounds.

    /// Calculate RT tolerance range in seconds as f16 (convenience method).
    ///
    /// Accepts RT in **seconds**, returns range in **seconds** as half-precision floats.
    ///
    /// Delegates to [`rt_range_minutes`](Self::rt_range_minutes) internally.
    pub fn rt_range_seconds_f16(&self, rt_seconds: f32) -> OptionallyRestricted<TupleRange<f16>> {
        let minutes = rt_seconds / 60.0;
        let tmp = self.rt_range_minutes(minutes);
        let sixty = f16::from_f32(60.0);
        // TODO: make this significantly more efficient

        match tmp {
            Restricted(x) => Restricted(
                (
                    f16::from_f32(x.start()) * sixty,
                    f16::from_f32(x.end()) * sixty,
                )
                    .try_into()
                    .unwrap(),
            ),
            Unrestricted => Unrestricted,
        }
    }

    /// Calculate RT tolerance range in minutes (primary method, returns f32).
    ///
    /// This is the canonical RT range method. All other RT methods delegate to this.
    ///
    /// # Arguments
    ///
    /// * `rt_minutes` - Target retention time in **minutes**
    ///
    /// # Returns
    ///
    /// - `Restricted(range)` - RT tolerance window in minutes
    /// - `Unrestricted` - No RT filtering (match all retention times)
    ///
    /// # Tolerance Types
    ///
    /// - `RtTolerance::Minutes((low, high))`: Fixed minute range
    /// - `RtTolerance::Pct((low, high))`: Percentage of RT value
    /// - `RtTolerance::Unrestricted`: No RT bounds
    pub fn rt_range_minutes(&self, rt_minutes: f32) -> OptionallyRestricted<TupleRange<f32>> {
        match self.rt {
            RtTolerance::Minutes((low, high)) => {
                Restricted((rt_minutes - low, rt_minutes + high).try_into().unwrap())
            }
            RtTolerance::Pct((low, high)) => {
                let low = rt_minutes * low / 100.0;
                let high = rt_minutes * high / 100.0;
                Restricted((rt_minutes - low, rt_minutes + high).try_into().unwrap())
            }
            RtTolerance::Unrestricted => Unrestricted,
        }
    }

    /// Calculate RT tolerance range in milliseconds as u32 (convenience method).
    ///
    /// Accepts RT in **seconds**, returns range in **milliseconds** as unsigned integers.
    /// Useful when working with frame/cycle indices that are stored as millisecond timestamps.
    ///
    /// **Unit conversions**: seconds → minutes → tolerance calc → seconds → milliseconds
    pub fn rt_range_as_milis(&self, rt_seconds: f32) -> OptionallyRestricted<TupleRange<u32>> {
        let minutes = rt_seconds / 60.0;
        let tmp = self.rt_range_minutes(minutes);
        match tmp {
            Restricted(x) => {
                let start_seconds = x.start() * 60.0;
                let end_seconds = x.end() * 60.0;
                Restricted(
                    (
                        (start_seconds * 1000.0) as u32,
                        (end_seconds * 1000.0) as u32,
                    )
                        .try_into()
                        .unwrap(),
                )
            }
            Unrestricted => Unrestricted,
        }
    }

    // ============================================================================
    // Ion Mobility Tolerance Methods
    // ============================================================================
    //
    // Note: Mobility methods return OptionallyRestricted because mobility can be
    // Unrestricted (match all mobilities).

    /// Calculate ion mobility tolerance range (primary method, returns f32).
    ///
    /// This is the canonical mobility range method.
    ///
    /// # Arguments
    ///
    /// * `mobility` - Target ion mobility value (1/K0 in V*s/cm^2)
    ///
    /// # Returns
    ///
    /// - `Restricted(range)` - Mobility tolerance window
    /// - `Unrestricted` - No mobility filtering
    ///
    /// # Tolerance Types
    ///
    /// - `MobilityTolerance::Absolute((low, high))`: Fixed mobility range
    /// - `MobilityTolerance::Pct((low, high))`: Percentage of mobility value
    /// - `MobilityTolerance::Unrestricted`: No mobility bounds
    pub fn mobility_range(&self, mobility: f32) -> OptionallyRestricted<TupleRange<f32>> {
        self.peak_tolerance().mobility_range(mobility)
    }

    /// Calculate ion mobility tolerance range (convenience method, returns f16).
    ///
    /// Same as [`mobility_range`](Self::mobility_range) but returns half-precision floats.
    /// Useful for memory-efficient storage of mobility ranges.
    pub fn mobility_range_f16(&self, mobility: f32) -> OptionallyRestricted<TupleRange<f16>> {
        self.peak_tolerance().mobility_range_f16(mobility)
    }

    // ============================================================================
    // Quadrupole Isolation Tolerance Methods
    // ============================================================================
    //
    // Quadrupole methods expand precursor isolation windows by the quad tolerance.
    // Always returns restricted ranges (quad isolation must have bounds).

    /// Calculate quadrupole isolation range (convenience method, returns f32).
    ///
    /// Accepts precursor m/z range as `(f32, f32)`, delegates to [`quad_range`](Self::quad_range).
    pub fn quad_range_f32(&self, precursor_mz_range: (f32, f32)) -> TupleRange<f32> {
        self.peak_tolerance().quad_range_f32(precursor_mz_range)
    }

    /// Calculate quadrupole isolation range (primary method, returns f64).
    ///
    /// Expands the precursor m/z isolation window by the quad tolerance.
    ///
    /// # Arguments
    ///
    /// * `precursor_mz_range` - Tuple of `(min_mz, max_mz)` for precursor isolation window
    ///
    /// # Returns
    ///
    /// Expanded quadrupole range: `[(min - tol_low), (max + tol_high)]`
    ///
    /// # Tolerance Types
    ///
    /// - `QuadTolerance::Absolute((low, high))`: Fixed dalton expansion
    ///
    /// # Usage
    ///
    /// In dia PASEF, the quadrupole isolates a precursor m/z window.
    /// This method expands that window by the tolerance to account for
    /// quad isolation inaccuracy.
    pub fn quad_range(&self, precursor_mz_range: (f64, f64)) -> TupleRange<f64> {
        self.peak_tolerance().quad_range(precursor_mz_range)
    }

    // ============================================================================
    // Indexed Domain Conversion Methods
    // ============================================================================
    //
    // These methods convert tolerance ranges from physical units (Da, 1/K0)
    // to instrument-specific integer indices (TOF, scan number).

    // ============================================================================
    // Builder Methods
    // ============================================================================

    /// Create a new `Tolerance` with modified RT tolerance (builder pattern).
    ///
    /// # Example
    ///
    /// ```
    /// use timsquery::Tolerance;
    /// use timsquery::models::tolerance::RtTolerance;
    /// use timscentroid::utils::OptionallyRestricted;
    ///
    /// let tol = Tolerance::default()
    ///     .with_rt_tolerance(RtTolerance::Unrestricted);
    ///
    /// // Verify RT is now unrestricted
    /// let rt_range = tol.rt_range_minutes(10.0);
    /// assert!(matches!(rt_range, OptionallyRestricted::Unrestricted));
    /// ```
    pub fn with_rt_tolerance(self, rt: RtTolerance) -> Self {
        Self { rt, ..self }
    }

    /// Create a new `Tolerance` with modified mobility tolerance (builder pattern).
    ///
    /// # Example
    ///
    /// ```
    /// use timsquery::Tolerance;
    /// use timsquery::models::tolerance::MobilityTolerance;
    /// use timscentroid::utils::OptionallyRestricted;
    ///
    /// let tol = Tolerance::default()
    ///     .with_mobility_tolerance(MobilityTolerance::Absolute((0.05, 0.05)));
    ///
    /// // Verify mobility tolerance is applied
    /// let mob_range = tol.mobility_range(1.0);
    /// match mob_range {
    ///     OptionallyRestricted::Restricted(range) => {
    ///         assert_eq!(range.start(), 0.95);
    ///         assert_eq!(range.end(), 1.05);
    ///     }
    ///     OptionallyRestricted::Unrestricted => panic!("Expected restricted range"),
    /// }
    /// ```
    pub fn with_mobility_tolerance(self, tol: MobilityTolerance) -> Self {
        Self {
            mobility: tol,
            ..self
        }
    }

    /// Scale the mobility tolerance by `factor` (e.g. 2.0 to double the window).
    pub fn with_wider_mobility(self, factor: f32) -> Self {
        let wider = match self.mobility {
            MobilityTolerance::Absolute((low, high)) => {
                MobilityTolerance::Absolute((low * factor, high * factor))
            }
            MobilityTolerance::Pct((low, high)) => {
                MobilityTolerance::Pct((low * factor, high * factor))
            }
            MobilityTolerance::Unrestricted => MobilityTolerance::Unrestricted,
        };
        Self {
            mobility: wider,
            ..self
        }
    }
}

/// The precursor m/z whose isolation windows are read: the lightest isotope. A
/// window that holds only heavier isotopes adds little of the precursor, whose
/// fragments are listed at their lightest mass, and all of its other precursors.
pub fn isolation_mzs(mono_mz: f64) -> impl Iterator<Item = f64> + Clone {
    std::iter::once(mono_mz)
}

/// Peak-domain tolerances. RT is already resolved on the extraction query.
#[derive(Debug, Clone, PartialEq)]
pub struct PeakTolerance {
    pub ms1: MzTolerance,
    pub ms2: MzTolerance,
    pub mobility: MobilityTolerance,
    pub quad: QuadTolerance,
}
impl Tolerance {
    pub fn peak_tolerance(&self) -> PeakTolerance {
        PeakTolerance {
            ms1: self.ms1,
            ms2: self.ms2,
            mobility: self.mobility.clone(),
            quad: self.quad.clone(),
        }
    }
}
impl Default for PeakTolerance {
    fn default() -> Self {
        Tolerance::default().peak_tolerance()
    }
}
impl MzTolerance {
    pub fn mz_range(&self, mz: f64) -> TupleRange<f64> {
        match *self {
            MzTolerance::Absolute((low, high)) => (mz - low, mz + high)
                .try_into()
                .expect(Tolerance::MZ_RANGE_INVARIANT),
            MzTolerance::Ppm((low, high)) => {
                let low = mz * low / 1e6;
                let high = mz * high / 1e6;
                (mz - low, mz + high)
                    .try_into()
                    .expect(Tolerance::MZ_RANGE_INVARIANT)
            }
        }
    }

    pub fn mz_range_f32(&self, mz: f32) -> TupleRange<f32> {
        let tmp = self.mz_range(mz as f64);
        (tmp.start() as f32, tmp.end() as f32).try_into().unwrap()
    }
}

impl PeakTolerance {
    /// Starts at zero at the lowest: a window can be wider than its center.
    pub fn mobility_range(&self, mobility: f32) -> OptionallyRestricted<TupleRange<f32>> {
        let window = |low: f32, high: f32| {
            Restricted(
                ((mobility - low).max(0.0), mobility + high)
                    .try_into()
                    .unwrap(),
            )
        };
        match self.mobility {
            MobilityTolerance::Absolute((low, high)) => window(low, high),
            MobilityTolerance::Pct((low, high)) => {
                window(mobility * (low / 100.0), mobility * (high / 100.0))
            }
            MobilityTolerance::Unrestricted => Unrestricted,
        }
    }

    pub fn mobility_range_f16(&self, mobility: f32) -> OptionallyRestricted<TupleRange<f16>> {
        let tmp = self.mobility_range(mobility);
        match tmp {
            Restricted(x) => Restricted(
                (f16::from_f32(x.start()), f16::from_f32(x.end()))
                    .try_into()
                    .unwrap(),
            ),
            Unrestricted => Unrestricted,
        }
    }

    /// Each of `mzs` widened by the quadrupole tolerance.
    pub fn isolation_ranges<M: Iterator<Item = f64> + Clone>(
        &self,
        mzs: M,
    ) -> impl Iterator<Item = TupleRange<f32>> + Clone + use<M> {
        let tolerance = self.clone();
        mzs.map(move |mz| tolerance.quad_range_f32((mz as f32, mz as f32)))
    }

    pub fn quad_range_f32(&self, precursor_mz_range: (f32, f32)) -> TupleRange<f32> {
        let tmp = self.quad_range((precursor_mz_range.0 as f64, precursor_mz_range.1 as f64));
        (tmp.start() as f32, tmp.end() as f32).try_into().unwrap()
    }

    pub fn quad_range(&self, precursor_mz_range: (f64, f64)) -> TupleRange<f64> {
        match self.quad {
            QuadTolerance::Absolute((low, high)) => {
                let mz_low = precursor_mz_range.0.min(precursor_mz_range.1) - (low as f64);
                let mz_high = precursor_mz_range.1.max(precursor_mz_range.0) + (high as f64);
                assert!(mz_low <= mz_high);
                assert!(
                    mz_low > 0.0,
                    "Precursor mz is 0 or less, inputs: self: {:?}, precursor_mz_range: {:?}",
                    self,
                    precursor_mz_range,
                );
                (mz_low, mz_high).try_into().unwrap()
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_mobility_window_wider_than_its_center_starts_at_zero() {
        for mobility in [
            MobilityTolerance::Absolute((1.2, 1.2)),
            MobilityTolerance::Pct((150.0, 150.0)),
        ] {
            let tolerance = PeakTolerance {
                ms1: MzTolerance::Ppm((10.0, 10.0)),
                ms2: MzTolerance::Ppm((10.0, 10.0)),
                mobility,
                quad: QuadTolerance::Absolute((0.1, 0.1)),
            };
            let Restricted(range) = tolerance.mobility_range_f16(0.8) else {
                panic!("the window is restricted");
            };
            assert_eq!(range.start(), f16::ZERO);
            assert!(range.end() > f16::from_f32(1.9));
        }
    }
}
