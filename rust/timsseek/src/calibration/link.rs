//! [`RtLink`]: a calibrant's RT on the main library's axis.

use std::collections::HashMap;
use timsquery::traits::Target;

use tracing::info;

use super::heaps::CalibrantPick;
use crate::data_sources::reference_library::ReferenceLibrary;

/// A calibrant shares at least this many fragment m/z values with the main
/// library entry it links to.
pub(crate) const MIN_SHARED_FRAGMENTS: usize = 5;

/// Maps a calibrant to the main library's RT axis, the axis the RT fit,
/// convergence and the ridge filter read.
///
/// With one library a calibrant's own library RT is on that axis. A separate
/// calibration library (`--calib-lib`) is re-anchored by fragment matching: a
/// calibrant links to the main-library entry in its `(precursor m/z, charge)`
/// bucket that shares the most fragment m/z values (at least
/// five, ties to the lowest RT).
pub struct RtLink(Link);

/// `(precursor m/z * 100, charge)` to the main library's entries in that
/// bucket: `(library RT seconds, sorted fragment m/z * 100)`.
type Buckets = HashMap<(i64, u8), Vec<(f32, Vec<i64>)>>;

enum Link {
    Identity,
    Main {
        buckets: Buckets,
        /// The main library's RT range: the domain convergence samples.
        rt_range: Option<(f32, f32)>,
    },
}

impl RtLink {
    /// One library: a calibrant's own library RT, when finite.
    #[must_use]
    pub fn identity() -> Self {
        Self(Link::Identity)
    }

    /// A separate calibration library, linked to `main` by shared fragments.
    #[must_use]
    pub fn to_main(main: &ReferenceLibrary) -> Self {
        let mut buckets = Buckets::new();
        for item in main.iter().filter(|q| q.library_rt().is_some()) {
            let key = (mz_key(item.mono_precursor_mz()), item.precursor_charge());
            let fragments = sorted_fragment_keys(item.iter_fragments_refs().map(|(_, mz)| mz));
            buckets
                .entry(key)
                .or_default()
                .push((item.library_rt().map_or(f32::NAN, |r| r.0), fragments));
        }
        info!(
            "Built precursor+fragment lookup with {} unique (mz, charge) buckets from main speclib",
            buckets.len()
        );
        Self(Link::Main {
            buckets,
            rt_range: main.rt_range(),
        })
    }

    /// The main-library RT of `pick`, a slot of `library` (the library
    /// calibrant search walks); `None` when it has none.
    pub(crate) fn linked_rt(
        &self,
        library: &ReferenceLibrary,
        pick: &CalibrantPick<()>,
    ) -> Option<f64> {
        let Link::Main { buckets, .. } = &self.0 else {
            let library_rt = pick.library_rt.0;
            return library_rt.is_finite().then_some(f64::from(library_rt));
        };
        let item = library.item_at(pick.flat);
        let bucket = buckets.get(&(mz_key(item.mono_precursor_mz()), item.precursor_charge()))?;
        let fragments = sorted_fragment_keys(item.iter_fragments_refs().map(|(_, mz)| mz));
        bucket
            .iter()
            .filter_map(|(main_rt, main_fragments)| {
                let shared = count_shared_fragments(&fragments, main_fragments);
                (shared >= MIN_SHARED_FRAGMENTS).then_some((shared, *main_rt))
            })
            .min_by(|a, b| b.0.cmp(&a.0).then(a.1.total_cmp(&b.1)))
            .map(|(_, rt)| f64::from(rt))
    }

    /// The library-RT range convergence samples its curves over: the main
    /// library's under `--calib-lib`, else `library`'s own.
    pub(crate) fn convergence_rt_range(&self, library: &ReferenceLibrary) -> Option<(f32, f32)> {
        match &self.0 {
            Link::Identity => library.rt_range(),
            Link::Main { rt_range, .. } => *rt_range,
        }
    }

    /// Whether calibrants are matched against a non-empty main library, so a
    /// match rate is worth reporting.
    pub(crate) fn matches_main(&self) -> bool {
        matches!(&self.0, Link::Main { buckets, .. } if !buckets.is_empty())
    }
}

fn mz_key(mz: f64) -> i64 {
    (mz * 100.0).round() as i64
}

fn sorted_fragment_keys(mzs: impl Iterator<Item = f64>) -> Vec<i64> {
    let mut keys: Vec<i64> = mzs.map(mz_key).collect();
    keys.sort_unstable();
    keys
}

/// Count shared fragment m/z values between two sorted lists (within 0.01 Da
/// = 1 unit of quantized m/z).
fn count_shared_fragments(a: &[i64], b: &[i64]) -> usize {
    let mut i = 0;
    let mut j = 0;
    let mut count = 0;
    while i < a.len() && j < b.len() {
        let diff = a[i] - b[j];
        if diff.abs() <= 1 {
            count += 1;
            i += 1;
            j += 1;
        } else if diff < 0 {
            i += 1;
        } else {
            j += 1;
        }
    }
    count
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::IonAnnot;
    use crate::rt_calibration::{
        LibraryRT,
        ObservedRTSeconds,
    };
    use crate::scoring::RankScore;

    /// A link with no main-library entries.
    pub(crate) fn empty_main_link() -> RtLink {
        RtLink(Link::Main {
            buckets: HashMap::new(),
            rt_range: None,
        })
    }

    #[test]
    fn calibration_matches_fragments_without_subtracting_unrelated_rt_axes() {
        use timsquery::models::{
            Row,
            TargetCapabilities,
            TargetColumnsBuilder,
        };
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        let frags: Vec<_> = (1..=MIN_SHARED_FRAGMENTS)
            .map(|i| {
                (
                    IonAnnot::try_from(format!("y{i}").as_str()).unwrap(),
                    300.0 + i as f64,
                )
            })
            .collect();
        builder.push_row(Row {
            precursor_mz: 500.0,
            charge: 2,
            frags: &frags,
            rt: Some(timsquery::RtCoordinate::seconds(9000.0)),
            ..Default::default()
        });
        let calibration = ReferenceLibrary::try_from(timsquery::serde::TargetTable::Mzpaf {
            geom: builder
                .seal(timsquery::models::capabilities::DecoyPolicy::Never)
                .unwrap(),
            frag_intens: Some(vec![1.0; frags.len()]),
        })
        .unwrap();
        let fingerprint: Vec<_> = frags.iter().map(|(_, mz)| mz_key(*mz)).collect();
        let mut buckets = HashMap::new();
        buckets.insert(
            (50000, 2),
            vec![(0.0, fingerprint.clone()), (-20.0, fingerprint)],
        );
        let link = RtLink(Link::Main {
            buckets,
            rt_range: None,
        });
        let pick = CalibrantPick {
            flat: calibration.geometry().flats().next().unwrap(),
            library_rt: LibraryRT(9000.0),
            apex_rt: ObservedRTSeconds(120.0),
            rank: RankScore::for_tests(1.0),
            linked_rt: (),
        };
        assert_eq!(link.linked_rt(&calibration, &pick), Some(-20.0));
        assert_eq!(
            RtLink::identity().linked_rt(&calibration, &pick),
            Some(9000.0)
        );
        let rt_free = CalibrantPick {
            library_rt: LibraryRT(f32::NAN),
            ..pick
        };
        assert_eq!(RtLink::identity().linked_rt(&calibration, &rt_free), None);
    }
}
