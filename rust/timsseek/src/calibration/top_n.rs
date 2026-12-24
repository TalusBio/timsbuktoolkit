//! The calibrant entry and the bounded, banded top-N sets that hold the best.

use std::collections::BTreeSet;
use std::hash::{
    Hash,
    Hasher,
};

use timsquery::models::FlatIdx;

use crate::rt_calibration::{
    LibraryRT,
    ObservedRTSeconds,
};
use crate::scoring::RankScore;

/// Independent calibration folds.
pub(crate) const CALIBRANT_FOLDS: usize = 2;
/// Equal-width RT bands per fold.
pub(crate) const CALIBRANT_RT_BANDS: usize = 3;

/// One calibrant: where calibrant search picked its apex and how it ranks.
/// Ordered by `rank`, then `flat`; `flat` is unique within a run, so the order
/// is total and the other fields never decide it.
///
/// `Link` is `Option<f64>` (the main-library RT, see
/// [`RtLink`](super::RtLink)) once the entry is in the run-level set, and `()`
/// in the per-batch sets before it is linked. The calibrant's grid weight is
/// [`calibrt::CALIBRANT_WEIGHT`], applied by the fit.
#[derive(Debug, Clone)]
pub struct CalibrantPick<Link = Option<f64>> {
    pub flat: FlatIdx,
    /// The calibration library's RT; NaN when the library has none.
    pub library_rt: LibraryRT<f32>,
    pub apex_rt: ObservedRTSeconds<f32>,
    /// The calibrant rank at the pick ([`crate::scoring::rank::calibrant_rank`]).
    pub rank: RankScore,
    /// The main-library RT the fit and convergence read; `None` when the
    /// calibrant has no RT on that axis.
    pub linked_rt: Link,
}

impl CalibrantPick<()> {
    pub(crate) fn link(self, linked_rt: Option<f64>) -> CalibrantPick {
        let Self {
            flat,
            library_rt,
            apex_rt,
            rank,
            linked_rt: (),
        } = self;
        CalibrantPick {
            flat,
            library_rt,
            apex_rt,
            rank,
            linked_rt,
        }
    }
}

impl<Link> PartialEq for CalibrantPick<Link> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl<Link> Eq for CalibrantPick<Link> {}

impl<Link> PartialOrd for CalibrantPick<Link> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<Link> Ord for CalibrantPick<Link> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.rank
            .total_cmp(&other.rank)
            .then_with(|| self.flat.cmp(&other.flat))
    }
}

/// FNV-1a hash for assigning opaque library handles to calibration folds and
/// for ordering calibrant-search slots
/// ([`ReferenceLibrary::flats_in_stable_order`](crate::data_sources::reference_library::ReferenceLibrary::flats_in_stable_order)).
///
/// Repeatable within a build: the hash of a value depends only on the bytes its
/// `Hash` impl feeds in. Those bytes are fixed across platforms only where this
/// hasher fixes them (`write_u32`, used by `FlatIdx`, is little-endian); a
/// derived `Hash` over other types may feed different bytes in another Rust
/// version. `FlatIdx` remains responsible for exposing only its `Hash`
/// behavior; this code neither constructs nor decodes one.
pub(crate) struct CalibrantSplitHasher(u64);

impl Default for CalibrantSplitHasher {
    fn default() -> Self {
        Self(0xcbf2_9ce4_8422_2325)
    }
}

impl Hasher for CalibrantSplitHasher {
    fn write(&mut self, bytes: &[u8]) {
        // FNV-1a followed by an avalanche in `finish`. The split needs stable,
        // well-mixed bits, not adversarial collision resistance.
        let mut hash = self.0;
        for byte in bytes {
            hash ^= u64::from(*byte);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
        self.0 = hash;
    }

    fn write_u32(&mut self, value: u32) {
        self.write(&value.to_le_bytes());
    }

    fn finish(&self) -> u64 {
        let mut value = self.0;
        value ^= value >> 33;
        value = value.wrapping_mul(0xff51_afd7_ed55_8ccd);
        value ^= value >> 33;
        value = value.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
        value ^ (value >> 33)
    }
}

fn calibrant_fold(index: FlatIdx) -> usize {
    let mut hasher = CalibrantSplitHasher::default();
    index.hash(&mut hasher);
    (hasher.finish() as usize) % CALIBRANT_FOLDS
}

/// Two independent calibration folds, each split into equal-width library-RT
/// bands (observed RT when library RT is absent). Bounded and mergeable: the
/// per-batch sets are reduced in parallel, then linked into the run-level set.
pub(crate) struct StratifiedTopN<Link> {
    heaps: [[CalibrantTopN<Link>; CALIBRANT_RT_BANDS]; CALIBRANT_FOLDS],
    rt_min: f32,
    band_scale: f32,
    observed_rt_bands: bool,
    /// Best entries per set that [`Self::iter`] yields; the sets may hold more.
    leading: usize,
}

impl<Link> StratifiedTopN<Link> {
    fn new(capacity_per_band: usize, rt_range: (f32, f32)) -> Self {
        let (rt_min, rt_max) = rt_range;
        let band_scale = if rt_max > rt_min {
            CALIBRANT_RT_BANDS as f32 / (rt_max - rt_min)
        } else {
            0.0
        };
        Self {
            heaps: std::array::from_fn(|_| {
                std::array::from_fn(|_| CalibrantTopN::new(capacity_per_band))
            }),
            rt_min,
            band_scale,
            observed_rt_bands: false,
            leading: capacity_per_band,
        }
    }

    /// Yields only the best `leading` entries of each set.
    pub(crate) fn leading(mut self, leading: usize) -> Self {
        self.leading = leading;
        self
    }

    /// Bands over `library_range`, or over `observed_range` (observed apex RT)
    /// when the library has no RT.
    pub(crate) fn for_library(
        capacity: usize,
        library_range: Option<(f32, f32)>,
        observed_range: (f64, f64),
    ) -> Self {
        let mut heaps = Self::new(
            capacity,
            library_range.unwrap_or((observed_range.0 as f32, observed_range.1 as f32)),
        );
        heaps.observed_rt_bands = library_range.is_none();
        heaps
    }

    fn band_of(&self, rt: f32) -> usize {
        if self.band_scale == 0.0 {
            return 0;
        }
        (((rt - self.rt_min) * self.band_scale) as usize).min(CALIBRANT_RT_BANDS - 1)
    }

    fn slot_of(&self, pick: &CalibrantPick<impl Sized>) -> (usize, usize) {
        let band = self.band_of(if self.observed_rt_bands {
            pick.apex_rt.0
        } else {
            pick.library_rt.0
        });
        (calibrant_fold(pick.flat), band)
    }

    pub(crate) fn push(&mut self, pick: CalibrantPick<Link>) {
        let (group, band) = self.slot_of(&pick);
        self.heaps[group][band].push(pick);
    }

    pub(crate) fn merge_in_place(&mut self, other: Self) {
        for (left_group, right_group) in self.heaps.iter_mut().zip(other.heaps) {
            for (left, right) in left_group.iter_mut().zip(right_group) {
                for pick in right.best {
                    left.push(pick);
                }
            }
        }
    }

    /// One fold's entries, each band best first.
    pub(crate) fn group_iter(
        &self,
        group: usize,
    ) -> impl Iterator<Item = &CalibrantPick<Link>> + Clone {
        self.heaps[group]
            .iter()
            .flat_map(|set| set.iter().take(self.leading))
    }

    /// Fold by fold, band by band, each band best first.
    pub(crate) fn iter(&self) -> impl Iterator<Item = &CalibrantPick<Link>> + Clone {
        self.heaps
            .iter()
            .flat_map(|group| group.iter().flat_map(|set| set.iter().take(self.leading)))
    }

    /// Every entry held, fold by fold, band by band, each band best first.
    pub(crate) fn into_vec(self) -> Vec<CalibrantPick<Link>> {
        self.heaps
            .into_iter()
            .flatten()
            .flat_map(CalibrantTopN::into_vec)
            .collect()
    }
}

impl StratifiedTopN<Option<f64>> {
    /// Merges a batch's sets into this run-level set, linking each entry with
    /// `link` just before it is inserted: an entry this set would reject is
    /// never linked, and a set entry is never touched again.
    pub(crate) fn merge_linked(
        &mut self,
        batch: StratifiedTopN<()>,
        mut link: impl FnMut(&CalibrantPick<()>) -> Option<f64>,
    ) {
        assert_eq!(self.observed_rt_bands, batch.observed_rt_bands);
        for (run_group, batch_group) in self.heaps.iter_mut().zip(batch.heaps) {
            for (run, batch) in run_group.iter_mut().zip(batch_group) {
                for pick in batch.best {
                    if run.admits(&pick) {
                        let linked_rt = link(&pick);
                        run.push(pick.link(linked_rt));
                    }
                }
            }
        }
    }
}

/// Bounded top-N set: keeps only the best `capacity` entries. The entry order
/// is total (rank, then library index), so the set is always sorted and its
/// contents and order do not depend on insertion or merge order.
pub(crate) struct CalibrantTopN<Link> {
    best: BTreeSet<CalibrantPick<Link>>,
    capacity: usize,
}

impl<Link> CalibrantTopN<Link> {
    pub(crate) fn new(capacity: usize) -> Self {
        Self {
            best: BTreeSet::new(),
            capacity,
        }
    }

    /// Whether [`Self::push`] would keep `pick`. A rank `<= 0.0` means no
    /// usable signal and is never kept; ranks are finite by construction.
    fn admits(&self, pick: &CalibrantPick<impl Sized>) -> bool {
        if pick.rank.get() <= 0.0 {
            return false;
        }
        if self.best.len() < self.capacity {
            return true;
        }
        self.best.first().is_some_and(|min| {
            pick.rank
                .total_cmp(&min.rank)
                .then_with(|| pick.flat.cmp(&min.flat))
                .is_gt()
        })
    }

    pub(crate) fn push(&mut self, pick: CalibrantPick<Link>) {
        if !self.admits(&pick) {
            return;
        }
        if self.best.len() == self.capacity {
            self.best.pop_first();
        }
        self.best.insert(pick);
        assert!(
            self.best.len() <= self.capacity,
            "len={} capacity={}",
            self.best.len(),
            self.capacity
        );
    }

    /// Best first.
    pub(crate) fn into_vec(self) -> Vec<CalibrantPick<Link>> {
        self.best.into_iter().rev().collect()
    }

    /// Best first, like [`Self::into_vec`].
    pub(crate) fn iter(&self) -> impl Iterator<Item = &CalibrantPick<Link>> + Clone {
        self.best.iter().rev()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data_sources::reference_library::ReferenceLibrary;

    fn flats(n: usize) -> Vec<FlatIdx> {
        use crate::IonAnnot;
        use timsquery::models::capabilities::TargetCapabilities;
        use timsquery::models::{
            Row,
            TargetColumnsBuilder,
        };
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        for i in 0..n {
            geom.push_row(Row {
                precursor_mz: 500.0 + i as f64,
                charge: 2,
                mobility: 1.0,
                frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
                ..Default::default()
            });
        }
        let geom = geom.seal(crate::models::DecoyPolicy::Never).unwrap();
        let library = ReferenceLibrary::from_sealed_arena(timsquery::serde::TargetTable::Mzpaf {
            geom,
            frag_intens: Some(vec![1.0; n]),
        })
        .unwrap();
        library.geometry().flats().collect()
    }

    fn pick(flat: FlatIdx, rank: f32, library_rt: f32, apex_rt: f32) -> CalibrantPick<()> {
        CalibrantPick {
            flat,
            library_rt: LibraryRT(library_rt),
            apex_rt: ObservedRTSeconds(apex_rt),
            rank: RankScore::for_tests(rank),
            linked_rt: (),
        }
    }

    #[test]
    fn heap_ties_are_reduction_order_independent() {
        let flats = flats(2);
        let mut forward = CalibrantTopN::new(1);
        forward.push(pick(flats[0], 10.0, 10.0, 20.0));
        forward.push(pick(flats[1], 10.0, 10.0, 20.0));
        let mut reverse = CalibrantTopN::new(1);
        reverse.push(pick(flats[1], 10.0, 10.0, 20.0));
        reverse.push(pick(flats[0], 10.0, 10.0, 20.0));

        assert_eq!(
            forward.iter().next().unwrap().flat,
            reverse.iter().next().unwrap().flat
        );
    }

    #[test]
    fn heap_order_is_independent_of_insertion_order() {
        let flats = flats(6);
        let candidate = |rank: usize| pick(flats[rank], 1.0 + rank as f32, 10.0, 20.0);
        let filled = |order: &[usize]| {
            let mut heap = CalibrantTopN::new(4);
            for &rank in order {
                heap.push(candidate(rank));
            }
            heap
        };
        let forward = filled(&[0, 1, 2, 3, 4, 5]);
        let shuffled = filled(&[3, 5, 0, 4, 1, 2]);
        let expected: Vec<_> = [5, 4, 3, 2].map(candidate).to_vec();

        assert!(forward.iter().eq(&expected));
        assert!(shuffled.iter().eq(&expected));
        assert_eq!(forward.into_vec(), expected);
        assert_eq!(shuffled.into_vec(), expected);
    }

    #[test]
    fn non_positive_ranks_are_never_kept() {
        let flats = flats(2);
        let mut heap = CalibrantTopN::new(4);
        heap.push(pick(flats[0], 0.0, 10.0, 20.0));
        heap.push(pick(flats[1], -1.0, 10.0, 20.0));
        assert_eq!(heap.iter().count(), 0);
    }

    #[test]
    fn rt_free_candidates_are_bounded_by_observed_rt_bands() {
        let flats = flats(30);
        let make = || StratifiedTopN::<()>::for_library(1, None, (0.0, 300.0));
        let mut direct = make();
        let mut left = make();
        let mut right = make();
        for (i, &flat) in flats.iter().enumerate() {
            let candidate = pick(flat, i as f32 + 1.0, f32::NAN, i as f32 * 10.0);
            direct.push(candidate.clone());
            if i % 2 == 0 {
                left.push(candidate);
            } else {
                right.push(candidate);
            }
        }
        left.merge_in_place(right);
        let ranks = |heap: StratifiedTopN<()>| {
            let mut ranks: Vec<_> = heap.into_vec().into_iter().map(|c| c.rank.get()).collect();
            ranks.sort_by(f32::total_cmp);
            ranks
        };
        let retained = ranks(direct);
        assert!(retained.len() <= CALIBRANT_RT_BANDS * CALIBRANT_FOLDS);
        assert!(retained.len() >= CALIBRANT_RT_BANDS);
        assert_eq!(retained, ranks(left));
    }

    /// Linking into the run-level set keeps exactly what an unlinked merge
    /// keeps, links each kept entry once, and never links a rejected one.
    #[test]
    fn linked_merge_keeps_the_unlinked_set_and_links_only_admitted_entries() {
        let flats = flats(12);
        let candidates: Vec<_> = (0..12)
            .map(|i| {
                pick(
                    flats[i],
                    12.0 - i as f32,
                    (i % 3) as f32 * 10.0 + 1.0,
                    i as f32,
                )
            })
            .collect();
        let mut unlinked = StratifiedTopN::<()>::new(1, (0.0, 30.0));
        let mut run = StratifiedTopN::<Option<f64>>::new(1, (0.0, 30.0));
        let mut linked = Vec::with_capacity(candidates.len());
        for half in candidates.chunks(6) {
            let mut batch = StratifiedTopN::<()>::new(1, (0.0, 30.0));
            for candidate in half {
                batch.push(candidate.clone());
                unlinked.push(candidate.clone());
            }
            run.merge_linked(batch, |pick| {
                linked.push(pick.flat);
                Some(f64::from(pick.rank.get()))
            });
        }
        let kept: Vec<_> = run.iter().map(|pick| pick.flat).collect();
        assert_eq!(
            kept,
            unlinked.iter().map(|pick| pick.flat).collect::<Vec<_>>()
        );
        for pick in run.iter() {
            assert_eq!(pick.linked_rt, Some(f64::from(pick.rank.get())));
        }
        assert!(kept.iter().all(|flat| linked.contains(flat)));
        let mut unique = linked.clone();
        unique.sort_unstable();
        unique.dedup();
        assert_eq!(
            unique.len(),
            linked.len(),
            "each entry is linked at most once"
        );
        assert!(
            linked.len() < candidates.len(),
            "some entries were rejected unlinked"
        );
    }
}
