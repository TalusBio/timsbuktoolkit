//! Which library rows a load keeps, by precursor m/z.
//!
//! The search scores a library entry only when its precursor m/z limits overlap
//! the acquisition's fragmented range ([`precursor_in_fragmented_range`]). A
//! load that knows that range up front can skip the rows the search would skip,
//! so they are never parsed into the arena. [`PrecursorFilter`] is that skip,
//! and it keeps a superset of what the search scores:
//!
//! - the range it holds is the probed range widened by a padding, never
//!   narrower than the range the search gates on;
//! - a row is tested by [`variant_precursor_mz_bound`], which spans the limits
//!   of every scored variant of the row (target and both mass-shift decoys,
//!   every isotope), so a row whose decoy overlaps survives with its target;
//! - both tests are [`precursor_in_fragmented_range`], the same predicate.
//!
//! So an entry the search would score is never dropped at load. The converse
//! does not hold: the load keeps rows (padding, decoy reach) that the search
//! still gates out, which is why the search keeps its own unpadded gate.

use crate::utils::TupleRange;
use crate::utils::constants::C13_C12_MASS_DIFF;

use super::capabilities::DECOY_CH2_OFFSET_DA;

/// The precursor-range gate: an entry is scored only when its precursor m/z
/// limits overlap the fragmented range (closed intervals, so touching counts).
///
/// The one definition. The search's Phase 1 and Phase 3 gate calls it with an
/// entry's limits; [`PrecursorFilter::admits`] calls it with a row's
/// all-variant bound. Two predicates could disagree at an edge; one cannot.
///
/// # Panics
/// When `limits` is not ordered.
pub fn precursor_in_fragmented_range(fragmented: TupleRange<f64>, limits: (f64, f64)) -> bool {
    let (lower, upper) = limits;
    let limits = TupleRange::try_new(lower, upper).expect("precursor limits are ordered");
    fragmented.intersects(limits)
}

/// The m/z span covering `Query::precursor_mz_limits` of every variant a row
/// can be scored as: the target, the `±DECOY_CH2_OFFSET_DA / charge` mass-shift
/// decoys, each with `n_isotopes` isotopes above its mono.
///
/// Decoy variants are included whatever the decoy policy, because the strategy
/// is resolved at seal, after the rows are read. A charge of zero (a format
/// that names none) is bounded as charge 1, the widest envelope.
pub fn variant_precursor_mz_bound(mono_mz: f64, charge: u8, n_isotopes: u8) -> (f64, f64) {
    assert!(mono_mz.is_finite(), "mono_mz={mono_mz}");
    let charge = f64::from(charge.max(1));
    let shift = DECOY_CH2_OFFSET_DA / charge;
    let top_isotope = f64::from(n_isotopes.saturating_sub(1)) * C13_C12_MASS_DIFF / charge;
    let bound = (mono_mz - shift, mono_mz + shift + top_isotope);
    assert!(bound.0 <= mono_mz, "bound={bound:?} mono_mz={mono_mz}");
    assert!(mono_mz <= bound.1, "bound={bound:?} mono_mz={mono_mz}");
    bound
}

/// What a library load keeps by precursor m/z.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum PrecursorFilter {
    /// Keep every row. The default, and what a load does when the acquisition's
    /// range is not known before the library is read.
    #[default]
    Unrestricted,
    /// Keep a row only when its all-variant bound overlaps this range: the
    /// acquisition's fragmented range, already padded.
    Within(TupleRange<f64>),
}

impl PrecursorFilter {
    /// The filter for an acquisition whose fragmented range is `fragmented`,
    /// padded by `pad_lower_mz` below and `pad_upper_mz` above.
    ///
    /// # Panics
    /// When a padding is negative or not finite: a padding below zero would
    /// make the load drop entries the search scores.
    pub fn padded(fragmented: TupleRange<f64>, pad_lower_mz: f64, pad_upper_mz: f64) -> Self {
        assert!(pad_lower_mz.is_finite(), "pad_lower_mz={pad_lower_mz}");
        assert!(pad_upper_mz.is_finite(), "pad_upper_mz={pad_upper_mz}");
        assert!(pad_lower_mz >= 0.0, "pad_lower_mz={pad_lower_mz}");
        assert!(pad_upper_mz >= 0.0, "pad_upper_mz={pad_upper_mz}");
        let range = TupleRange::try_new(
            fragmented.start() - pad_lower_mz,
            fragmented.end() + pad_upper_mz,
        )
        .expect("padding an ordered range keeps it ordered");
        assert!(range.encloses(fragmented));
        Self::Within(range)
    }

    /// Whether a row with this precursor is kept. `n_isotopes` is the arena's
    /// isotope count (`IsotopeStrategy::FromComposition`).
    pub fn admits(&self, precursor_mz: f64, charge: u8, n_isotopes: u8) -> bool {
        match self {
            Self::Unrestricted => true,
            Self::Within(range) => precursor_in_fragmented_range(
                *range,
                variant_precursor_mz_bound(precursor_mz, charge, n_isotopes),
            ),
        }
    }
}

/// What a load kept of its library, and what the whole library spans.
///
/// Carried by the sealed arena. `library_rt_range` covers every row the load
/// saw, kept or dropped, so anything sized by the library's RT extent (Phase 1
/// calibrant bands, convergence sampling) is the same whichever filter the rows
/// were read through.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct LibraryScope {
    pub filter: PrecursorFilter,
    /// Rows the filter rejected. Zero under [`PrecursorFilter::Unrestricted`].
    pub rows_dropped: u64,
    /// Finite library-RT extent over every row seen, admitted or dropped,
    /// widened by any range the file recorded for the library it was cut
    /// from. `None` when no row carried a library RT.
    pub library_rt_range: Option<(f32, f32)>,
}

impl LibraryScope {
    /// Widen the RT extent to cover `rt`. Non-finite values are skipped: the
    /// arena rejects them at seal, and they bound nothing.
    pub fn cover_rt(&mut self, rt: f32) {
        if !rt.is_finite() {
            return;
        }
        self.cover_rt_range((rt, rt));
    }

    /// Widen the RT extent to cover an ordered range.
    pub fn cover_rt_range(&mut self, (lower, upper): (f32, f32)) {
        assert!(lower <= upper, "lower={lower} upper={upper}");
        self.library_rt_range = Some(match self.library_rt_range {
            Some((lo, hi)) => (lo.min(lower), hi.max(upper)),
            None => (lower, upper),
        });
    }

    /// Fold a shard read through the same filter into this one.
    pub fn merge(&mut self, other: Self) {
        assert_eq!(self.filter, other.filter);
        self.rows_dropped += other.rows_dropped;
        if let Some(range) = other.library_rt_range {
            self.cover_rt_range(range);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn range(lower: f64, upper: f64) -> TupleRange<f64> {
        TupleRange::try_new(lower, upper).unwrap()
    }

    #[test]
    fn the_gate_counts_touching_limits_as_overlap() {
        let fragmented = range(400.0, 1200.0);
        assert!(precursor_in_fragmented_range(fragmented, (1200.0, 1201.0)));
        assert!(precursor_in_fragmented_range(fragmented, (399.0, 400.0)));
        assert!(!precursor_in_fragmented_range(
            fragmented,
            (1200.001, 1201.0)
        ));
        assert!(!precursor_in_fragmented_range(fragmented, (398.0, 399.999)));
    }

    #[test]
    fn the_bound_spans_both_decoys_and_every_isotope() {
        let (lower, upper) = variant_precursor_mz_bound(500.0, 2, 3);
        assert!((lower - (500.0 - DECOY_CH2_OFFSET_DA / 2.0)).abs() < 1e-12);
        let top = 500.0 + DECOY_CH2_OFFSET_DA / 2.0 + C13_C12_MASS_DIFF;
        assert!((upper - top).abs() < 1e-12);
        // Charge zero is bounded as the widest envelope, charge one.
        assert_eq!(
            variant_precursor_mz_bound(500.0, 0, 3),
            variant_precursor_mz_bound(500.0, 1, 3)
        );
    }

    #[test]
    fn padding_keeps_rows_just_outside_the_range() {
        let fragmented = range(400.0, 1200.0);
        let filter = PrecursorFilter::padded(fragmented, 5.0, 5.0);
        assert_eq!(filter, PrecursorFilter::Within(range(395.0, 1205.0)));
        // Charge 4 reaches 3.5 m/z past the mono either side, so monos at 398
        // and 1208 overlap the padded range and not the unpadded one.
        assert!(filter.admits(398.0, 4, 3));
        assert!(filter.admits(1208.0, 4, 3));
        assert!(!filter.admits(1300.0, 4, 3));
        assert!(!filter.admits(380.0, 4, 3));
        let unpadded = PrecursorFilter::padded(fragmented, 0.0, 0.0);
        assert!(!unpadded.admits(1208.0, 4, 3));
        assert!(PrecursorFilter::Unrestricted.admits(10_000.0, 1, 3));
    }

    #[test]
    #[should_panic(expected = "pad_lower_mz")]
    fn negative_padding_is_a_programmer_error() {
        let _ = PrecursorFilter::padded(range(400.0, 1200.0), -1.0, 0.0);
    }
}
