//! What calibrant search ranks its candidates by.
//!
//! The finder says where an apex is ([`super::apex_finding::Pick`]); a rank
//! says how candidates compare across precursors. The two are kept apart in
//! the types: only [`calibrant_rank`] makes a [`RankScore`], so the calibrant
//! heaps cannot be fed a value that was never meant to be compared across
//! extractions.

use std::cmp::Ordering;

use timsquery::KeyLike;

use super::apex_finding::Located;
use crate::errors::DataProcessingError;

/// THE definition of what calibrant search ranks by: the MS2 lazyscore at the
/// pick. A non-finite value is an error, which the prescore counts as a skip.
pub fn calibrant_rank<K: KeyLike>(
    located: &Located<'_, K>,
) -> Result<RankScore, DataProcessingError> {
    let lazyscore = located.traces().ms2_lazyscore();
    let cycle = located.pick().cycle();
    assert!(
        cycle < lazyscore.len(),
        "cycle={cycle} cycles={}",
        lazyscore.len()
    );
    RankScore::new(lazyscore[cycle])
}

/// The scalar calibrant search ranks by. Finite, and ordered across the
/// candidates of one run. Built only by [`calibrant_rank`].
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub struct RankScore(f32);

impl RankScore {
    fn new(value: f32) -> Result<Self, DataProcessingError> {
        if value.is_finite() {
            Ok(Self(value))
        } else {
            Err(DataProcessingError::ExpectedFiniteNonNanData {
                context: format!("rank score is not finite: {value}"),
            })
        }
    }

    pub fn get(self) -> f32 {
        self.0
    }

    /// Total order; equal to `partial_cmp` because the value is finite.
    pub fn total_cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0)
    }

    /// A fixed score for tests that need a candidate but not a scorer.
    ///
    /// # Panics
    ///
    /// Panics if `value` is not finite.
    #[cfg(any(test, feature = "test-support"))]
    pub fn for_tests(value: f32) -> Self {
        Self::new(value).expect("test rank score is finite")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rank_score_rejects_non_finite_values() {
        assert!(RankScore::new(f32::NAN).is_err());
        assert!(RankScore::new(f32::INFINITY).is_err());
        assert!(RankScore::new(f32::NEG_INFINITY).is_err());
        assert_eq!(RankScore::new(-2.5).unwrap().get(), -2.5);
    }
}
