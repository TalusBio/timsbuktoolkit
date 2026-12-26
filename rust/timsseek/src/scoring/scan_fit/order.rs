//! Rows of a run by window group and apex cycle, best main score first.

use super::ScanContext;
use super::one_scan::predicted;
use crate::data_sources::reference_library::{
    RefQuery,
    ReferenceLibrary,
};
use crate::scoring::results::ScoredCandidate;
use std::cmp::Ordering;
use std::fmt::Write;
use timsquery::Target;
use timsquery::chemistry::analyte::PropertyRef;

/// Rows by bucket: `rows[offsets[b]..offsets[b + 1]]` are those of bucket `b`.
pub(super) struct Csr {
    pub(super) offsets: Vec<u32>,
    pub(super) rows: Vec<u32>,
}

impl Csr {
    pub(super) fn bucket(&self, bucket: usize) -> &[u32] {
        &self.rows[self.offsets[bucket] as usize..self.offsets[bucket + 1] as usize]
    }
}

pub(super) struct RowOrder<'a> {
    pub(super) candidates: &'a [ScoredCandidate],
    pub(super) library: &'a ReferenceLibrary,
}

impl RowOrder<'_> {
    pub(super) fn context(&self, row: u32) -> ScanContext {
        self.candidates[row as usize]
            .scan_context
            .expect("only rows with a scan context enter the CSR")
    }

    // Ascending ordering places the highest score first.
    pub(super) fn compare(&self, left: u32, right: u32) -> Ordering {
        let left_score = self.candidates[left as usize].scoring.primary.rank();
        let right_score = self.candidates[right as usize].scoring.primary.rank();
        right_score.total_cmp(&left_score).then_with(|| {
            let left = self.library.item_at(self.context(left).flat);
            let right = self.library.item_at(self.context(right).flat);
            compare_ties(&left, &right)
        })
    }
}

#[derive(Default)]
struct SequenceHash {
    value: u64,
    tail: [u8; 8],
    used: u8,
}

impl Write for SequenceHash {
    fn write_str(&mut self, value: &str) -> std::fmt::Result {
        for byte in value.bytes() {
            self.tail[usize::from(self.used)] = byte;
            self.used += 1;
            if self.used == 8 {
                self.value = splitmix64(self.value ^ u64::from_le_bytes(self.tail));
                self.used = 0;
                self.tail = [0; 8];
            }
        }
        Ok(())
    }
}

fn splitmix64(input: u64) -> u64 {
    let mut z = input.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

impl SequenceHash {
    fn finish(self, charge: u8) -> u64 {
        let hash = if self.used == 0 {
            self.value
        } else {
            splitmix64(self.value ^ u64::from_le_bytes(self.tail))
        };
        splitmix64(hash ^ u64::from(charge))
    }
}

fn sequence_key(query: &RefQuery<'_>) -> (u64, u64) {
    let geom = query.geom();
    let mut hash = SequenceHash::default();
    let annotation = match geom.geom().analyte(geom.row()).peptide {
        PropertyRef::Known(peptide) => match peptide.modifications {
            PropertyRef::Known(_) => {
                assert!(u32::try_from(peptide.residues.len()).is_ok());
                peptide
                    .write_sequence(&mut hash)
                    .expect("known modified sequence");
                None
            }
            PropertyRef::Unresolved { annotation, .. } => Some(annotation),
            PropertyRef::Missing | PropertyRef::NotApplicable => None,
        },
        PropertyRef::Unresolved { annotation, .. } => Some(annotation),
        PropertyRef::Missing | PropertyRef::NotApplicable => None,
    };
    if let Some(annotation) = annotation {
        hash.write_str(annotation).expect("hash sink is infallible");
    }
    (
        hash.finish(query.precursor_charge()),
        query.mono_precursor_mz().to_bits(),
    )
}

fn compare_ties(left: &RefQuery<'_>, right: &RefQuery<'_>) -> Ordering {
    sequence_key(left).cmp(&sequence_key(right)).then_with(|| {
        let bits = |(mz, weight): (f32, f64)| (mz.to_bits(), weight.to_bits());
        let [left, right] = [predicted(left), predicted(right)];
        left.into_iter().map(bits).cmp(right.into_iter().map(bits))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequence_hash_ignores_write_boundaries_and_separates_sequences() {
        let hash = |parts: &[&str], charge: u8| {
            let mut hash = SequenceHash::default();
            for part in parts {
                hash.write_str(part).unwrap();
            }
            hash.finish(charge)
        };
        assert_eq!(hash(&["ABCDE", "FGHI"], 3), hash(&["ABCDEFGHI"], 3));
        assert_eq!(hash(&["ABCDEFGH", "I"], 3), hash(&["ABCDEFGHI"], 3));
        // The partial final chunk still counts.
        assert_ne!(hash(&["ABCDEFGHI"], 3), hash(&["ABCDEFGH"], 3));
        assert_ne!(hash(&["ABCDEFGHI"], 3), hash(&["ABCDEFGHI"], 2));
    }
}
