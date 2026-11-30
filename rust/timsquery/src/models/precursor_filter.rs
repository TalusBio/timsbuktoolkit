//! Which library rows a load keeps, by precursor m/z.
//!
//! The search scores a library entry only when its precursor m/z limits overlap
//! the acquisition's fragmented range ([`precursor_in_fragmented_range`]). A
//! load that knows that range up front can skip the rows the search would skip,
//! so they are never parsed into the arena. [`PrecursorFilter`] is that skip: a
//! row is kept when its monoisotopic precursor m/z lies in one inclusive range.
//! A plain range is one rule for every source, including a predictor that
//! applies it before predicting. It keeps a superset of what the search scores:
//!
//! - the range is the probed range padded, never narrower than the range the
//!   search gates on, then widened by [`PrecursorFilter::padded`] by the
//!   farthest a scored variant can reach from its row's mono, at charge 1
//!   (a higher charge reaches less): the plus decoy's top isotope sits
//!   [`DECOY_CH2_OFFSET_DA`] plus `n_isotopes - 1` C13 steps above the mono,
//!   the minus decoy's mono [`DECOY_CH2_OFFSET_DA`] below it;
//! - a variant overlaps the fragmented range only if its top reaches the
//!   range's start and its bottom the range's end, so the lower edge widens
//!   by the upward reach and the upper edge by the downward one, and a row
//!   with any scored variant has its mono inside the widened range.
//!
//! So an entry the search would score is never dropped at load. The converse
//! does not hold: the load keeps rows (padding, the charge-1 reach) that the
//! search still gates out, which is why the search keeps its own unpadded gate.

use crate::utils::TupleRange;
use crate::utils::constants::C13_C12_MASS_DIFF;

use super::capabilities::DECOY_CH2_OFFSET_DA;

/// The precursor-range gate: an entry is scored only when its precursor m/z
/// limits overlap the fragmented range (closed intervals, so touching counts).
/// The search's Phase 1 and Phase 3 gate call it with an entry's limits.
///
/// # Panics
/// When `limits` is not ordered.
pub fn precursor_in_fragmented_range(fragmented: TupleRange<f64>, limits: (f64, f64)) -> bool {
    let (lower, upper) = limits;
    let limits = TupleRange::try_new(lower, upper).expect("precursor limits are ordered");
    fragmented.intersects(limits)
}

/// What a library load keeps by precursor m/z.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum PrecursorFilter {
    /// Keep every row. The default, and what a load does when the acquisition's
    /// range is not known before the library is read.
    #[default]
    Unrestricted,
    /// Keep a row only when its monoisotopic precursor m/z lies in this
    /// inclusive range, built by [`Self::padded`].
    Within(TupleRange<f64>),
}

impl PrecursorFilter {
    /// The filter for an acquisition whose fragmented range is `fragmented`:
    /// padded by `pad_lower_mz` below and `pad_upper_mz` above, then widened by
    /// the charge-1 reach of a row scored with `n_isotopes` isotopes (the
    /// arena's `IsotopeStrategy::FromComposition`) and both mass-shift decoys:
    /// below by the decoy shift plus the top isotope, above by the decoy shift.
    ///
    /// # Panics
    /// When a padding is negative or not finite, or `n_isotopes` is zero: either
    /// would make the load drop entries the search scores.
    pub fn padded(
        fragmented: TupleRange<f64>,
        pad_lower_mz: f64,
        pad_upper_mz: f64,
        n_isotopes: u8,
    ) -> Self {
        assert!(pad_lower_mz.is_finite(), "pad_lower_mz={pad_lower_mz}");
        assert!(pad_upper_mz.is_finite(), "pad_upper_mz={pad_upper_mz}");
        assert!(pad_lower_mz >= 0.0, "pad_lower_mz={pad_lower_mz}");
        assert!(pad_upper_mz >= 0.0, "pad_upper_mz={pad_upper_mz}");
        assert!(n_isotopes > 0, "n_isotopes={n_isotopes}");
        let top_isotope = f64::from(n_isotopes - 1) * C13_C12_MASS_DIFF;
        let range = TupleRange::try_new(
            fragmented.start() - pad_lower_mz - DECOY_CH2_OFFSET_DA - top_isotope,
            fragmented.end() + pad_upper_mz + DECOY_CH2_OFFSET_DA,
        )
        .expect("widening an ordered range keeps it ordered");
        assert!(range.encloses(fragmented));
        Self::Within(range)
    }

    /// Whether a row with this monoisotopic precursor m/z is kept.
    pub fn admits(&self, precursor_mz: f64) -> bool {
        match self {
            Self::Unrestricted => true,
            Self::Within(range) => range.start() <= precursor_mz && precursor_mz <= range.end(),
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
    /// A scope that reads rows through `filter`, with nothing seen yet.
    pub fn new(filter: PrecursorFilter) -> Self {
        Self {
            filter,
            ..Self::default()
        }
    }

    /// Whether a row with this monoisotopic precursor m/z passes the filter:
    /// the one place a load decides on a row. Every row's library RT widens
    /// the RT extent here, whatever the filter or a later decoy policy does
    /// with the row, so the extent is the full library's. A rejected row is
    /// counted as dropped. A reader calls it once per row, before building any
    /// of the row, and keeps the row only on `true`.
    pub fn admits_precursor(
        &mut self,
        precursor_mz: f64,
        rt: Option<crate::models::RtCoordinate<'_>>,
    ) -> bool {
        if let Some(rt) = rt {
            self.cover_rt(rt.value.0);
        }
        let admitted = self.filter.admits(precursor_mz);
        if !admitted {
            assert_ne!(self.filter, PrecursorFilter::Unrestricted);
            self.rows_dropped += 1;
        }
        admitted
    }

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
    fn the_range_is_padded_then_widened_by_the_charge_one_reach() {
        let filter = PrecursorFilter::padded(range(400.0, 1200.0), 5.0, 5.0, 3);
        let lower = 395.0 - DECOY_CH2_OFFSET_DA - 2.0 * C13_C12_MASS_DIFF;
        let upper = 1205.0 + DECOY_CH2_OFFSET_DA;
        assert_eq!(filter, PrecursorFilter::Within(range(lower, upper)));
        // Inclusive at both ends.
        assert!(filter.admits(lower));
        assert!(filter.admits(upper));
        assert!(!filter.admits(lower - 1e-9));
        assert!(!filter.admits(upper + 1e-9));
        assert!(PrecursorFilter::Unrestricted.admits(10_000.0));
    }

    #[test]
    #[should_panic(expected = "pad_lower_mz")]
    fn negative_padding_is_a_programmer_error() {
        let _ = PrecursorFilter::padded(range(400.0, 1200.0), -1.0, 0.0, 3);
    }
}
