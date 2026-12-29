//! Every candidate's features, prepared once for the network and read by all folds.
//!
//! ```text
//! candidates ── scan ──> mean and std of each feature
//!            ── fill ──> f32 table: scaled values, 0 where missing
//!                          fold 0 | fold 1 | ... rows of a fold are adjacent
//! ```
//!
//! The means and stds come from every row, including the rows a fold holds out.
//! They use no labels, so they cannot tell a fold's model what it is scored on.
//!
//! A feature that can be missing declares its own `_isna` flag, see
//! `timsseek_macros::ScoreBlock`. The table adds none.

use crate::ml::cv::{
    FeatureLike,
    FeatureStat,
    FoldDataset,
    fold_index,
};
use crate::utils::maybe_par;
use std::sync::Arc;

/// At or below this, a feature counts as constant and is dropped.
const MIN_STD: f64 = 1e-12;

/// Rows one parallel job writes with one scratch row.
const FILL_ROWS: usize = 1024;

/// Rows summarized into one partial [`Moments`] set. Larger than [`FILL_ROWS`]
/// because every partial is held until the merge.
const SCAN_ROWS: usize = 16 * FILL_ROWS;

/// Running mean and spread of one feature, by Welford's method.
#[derive(Debug, Clone, Copy, Default)]
struct Moments {
    observed: u64,
    missing: u64,
    mean: f64,
    /// Sum of squared deviations from `mean`.
    m2: f64,
    /// Observed values that are neither 0 nor 1.
    not_binary: u64,
}

impl Moments {
    /// NaN is a missing observation. The caller rejects infinities.
    fn push(&mut self, value: f64) {
        if value.is_nan() {
            self.missing += 1;
            return;
        }
        self.observed += 1;
        self.not_binary += u64::from(value != 0.0 && value != 1.0);
        let delta = value - self.mean;
        self.mean += delta / self.observed as f64;
        self.m2 += delta * (value - self.mean);
    }

    fn merge(&mut self, other: &Self) {
        let missing = self.missing + other.missing;
        let not_binary = self.not_binary + other.not_binary;
        if self.observed == 0 {
            *self = *other;
        } else if other.observed > 0 {
            let observed = self.observed + other.observed;
            let delta = other.mean - self.mean;
            let share = other.observed as f64 / observed as f64;
            self.m2 += other.m2 + delta * delta * share * self.observed as f64;
            self.mean += delta * share;
            self.observed = observed;
        }
        self.missing = missing;
        self.not_binary = not_binary;
    }

    /// A 0/1 feature is not standardized: a flag that is set in few rows would
    /// become an outlier in each of them.
    fn scaling(&self) -> Scaling {
        if self.observed == 0 {
            return Scaling::NeverObserved;
        }
        let std = (self.m2 / self.observed as f64).sqrt();
        assert!(std.is_finite(), "feature spread is not finite: {self:?}");
        if std <= MIN_STD {
            Scaling::Constant
        } else if self.not_binary == 0 {
            Scaling::Flag
        } else {
            Scaling::Standardize {
                mean: self.mean,
                inv_std: 1.0 / std,
            }
        }
    }
}

/// What the table does with one feature.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Scaling {
    /// Missing in every row: gets no column.
    NeverObserved,
    /// The same value in every row that has one: gets no column.
    Constant,
    /// Only 0 and 1: stored as it is.
    Flag,
    /// Stored as `(value - mean) * inv_std`.
    Standardize { mean: f64, inv_std: f64 },
}

impl Scaling {
    fn has_column(self) -> bool {
        match self {
            Self::NeverObserved | Self::Constant => false,
            Self::Flag | Self::Standardize { .. } => true,
        }
    }
}

/// Where each candidate's row sits in the table: the rows of a fold are adjacent.
///
/// 8 candidates in 3 folds. The folds are the slots `0..3`, `3..6` and `6..8`:
///
/// ```text
/// fold        0       1       2
/// slot        0 1 2 | 3 4 5 | 6 7
/// candidate   0 3 6 | 1 4 7 | 2 5
/// ```
#[derive(Debug, Clone, Copy)]
struct FoldLayout {
    candidates: usize,
    n_folds: usize,
}

impl FoldLayout {
    /// First slot of `fold`. When the split is uneven, the first folds hold one
    /// extra candidate each.
    fn start(self, fold: usize) -> usize {
        fold * (self.candidates / self.n_folds) + fold.min(self.candidates % self.n_folds)
    }

    fn slot(self, candidate: usize) -> usize {
        self.start(fold_index(candidate, self.n_folds)) + candidate / self.n_folds
    }

    /// The inverse of [`Self::slot`].
    fn candidate(self, slot: usize) -> usize {
        let fold = (1..self.n_folds)
            .take_while(|&fold| self.start(fold) <= slot)
            .count();
        fold + (slot - self.start(fold)) * self.n_folds
    }
}

/// No feature varied across the rows, so there is nothing to train on.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct NoUsableFeatures {
    features: usize,
    rows: usize,
}

impl std::fmt::Display for NoUsableFeatures {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "all {} features are missing or constant across the {} rows",
            self.features, self.rows
        )
    }
}

/// Features `a`, `b`, `c` where `b` is constant: `features`, `moments` and
/// `scalings` have 3 entries, `columns` is `[a, c]`, and every slot holds 2 values.
///
/// ```text
/// values   a c | a c | a c | ...
/// slot      0     1     2
/// ```
pub(crate) struct FeatureTable {
    features: Vec<Arc<str>>,
    moments: Vec<Moments>,
    scalings: Vec<Scaling>,
    columns: Vec<Arc<str>>,
    layout: FoldLayout,
    values: Vec<f32>,
    /// By slot.
    decoys: Vec<bool>,
}

impl FeatureTable {
    /// `write_row` fills one row of `features.len()` values. It runs twice per
    /// row: once for the means and stds, once for the values.
    ///
    /// # Panics
    /// If a feature is infinite.
    pub(crate) fn build<T: FeatureLike + Sync>(
        data: &[T],
        features: Vec<Arc<str>>,
        n_folds: usize,
        write_row: &(dyn Fn(&T, &mut [f64]) + Sync),
    ) -> Result<Self, NoUsableFeatures> {
        assert!(n_folds > 0, "n_folds must be positive");
        let moments = scan(data, &features, write_row);
        let scalings: Vec<Scaling> = moments.iter().map(Moments::scaling).collect();
        warn_dropped(&features, &scalings, data.len());
        let columns: Vec<Arc<str>> = features
            .iter()
            .zip(&scalings)
            .filter(|(_, scaling)| scaling.has_column())
            .map(|(name, _)| name.clone())
            .collect();
        if columns.is_empty() {
            return Err(NoUsableFeatures {
                features: features.len(),
                rows: data.len(),
            });
        }

        let layout = FoldLayout {
            candidates: data.len(),
            n_folds,
        };
        let mut table = Self {
            features,
            moments,
            scalings,
            columns,
            layout,
            values: Vec::new(),
            decoys: (0..data.len())
                .map(|slot| data[layout.candidate(slot)].get_y() <= 0.5)
                .collect(),
        };
        table.values = table.fill(data, write_row);
        Ok(table)
    }

    fn fill<T: Sync>(&self, data: &[T], write_row: &(dyn Fn(&T, &mut [f64]) + Sync)) -> Vec<f32> {
        let width = self.columns.len();
        let len = data
            .len()
            .checked_mul(width)
            .expect("feature table size overflows usize");
        let mut values = vec![0.0f32; len];
        let mut jobs: Vec<(usize, &mut [f32])> = values
            .chunks_mut(FILL_ROWS * width)
            .enumerate()
            .map(|(job, rows)| (job * FILL_ROWS, rows))
            .collect();
        maybe_par::for_each_mut(&mut jobs, |(first_slot, rows)| {
            let mut raw = vec![0.0f64; self.features.len()];
            for (slot, out) in (*first_slot..).zip(rows.chunks_exact_mut(width)) {
                write_row(&data[self.layout.candidate(slot)], &mut raw);
                self.scale_row(&raw, out);
            }
        });
        drop(jobs);
        values
    }

    /// A missing value becomes 0, which is the feature's mean after scaling.
    fn scale_row(&self, raw: &[f64], out: &mut [f32]) {
        let mut out = out.iter_mut();
        for (&value, scaling) in raw.iter().zip(&self.scalings) {
            let scaled = match scaling {
                Scaling::NeverObserved | Scaling::Constant => continue,
                Scaling::Flag => value,
                Scaling::Standardize { mean, inv_std } => (value - mean) * inv_std,
            };
            #[allow(clippy::cast_possible_truncation)]
            let stored = if scaled.is_nan() { 0.0 } else { scaled as f32 };
            *out.next().expect("one column per kept feature") = stored;
        }
    }

    pub(crate) fn row(&self, row: usize) -> &[f32] {
        let width = self.columns.len();
        let start = self.layout.slot(row) * width;
        &self.values[start..start + width]
    }
}

fn warn_dropped(features: &[Arc<str>], scalings: &[Scaling], rows: usize) {
    let named = |dropped: Scaling| -> Vec<&str> {
        features
            .iter()
            .zip(scalings)
            .filter(|&(_, &scaling)| scaling == dropped)
            .map(|(name, _)| &**name)
            .collect()
    };
    let missing = named(Scaling::NeverObserved);
    let constant = named(Scaling::Constant);
    if missing.is_empty() && constant.is_empty() {
        return;
    }
    tracing::warn!(
        "Rescoring dropped {}/{} features over {rows} rows. Missing in every row: {missing:?}. \
         Constant: {constant:?}",
        missing.len() + constant.len(),
        features.len(),
    );
}

/// By feature. The partition and merge order depend only on the row count, so
/// the result does not depend on the thread count.
fn scan<T: Sync>(
    data: &[T],
    features: &[Arc<str>],
    write_row: &(dyn Fn(&T, &mut [f64]) + Sync),
) -> Vec<Moments> {
    maybe_par::chunked_fold_reduce(
        data,
        SCAN_ROWS,
        || vec![Moments::default(); features.len()],
        |moments, chunk, rows| {
            let mut raw = vec![0.0f64; features.len()];
            for (row, item) in (chunk * SCAN_ROWS..).zip(rows) {
                write_row(item, &mut raw);
                for ((moments, &value), name) in moments.iter_mut().zip(&raw).zip(features) {
                    assert!(!value.is_infinite(), "{name} is infinite at row {row}");
                    moments.push(value);
                }
            }
        },
        |total, part| {
            for (total, part) in total.iter_mut().zip(&part) {
                total.merge(part);
            }
        },
    )
}

impl FoldDataset for FeatureTable {
    fn nrows(&self) -> usize {
        self.decoys.len()
    }

    fn column_names(&self) -> &[Arc<str>] {
        &self.columns
    }

    fn get_fold(&self, i: usize) -> usize {
        fold_index(i, self.layout.n_folds)
    }

    fn is_decoy(&self, i: usize) -> bool {
        self.decoys[self.layout.slot(i)]
    }

    /// The means are the ones before scaling.
    fn feature_stats(&self) -> Vec<FeatureStat> {
        self.features
            .iter()
            .zip(&self.moments)
            .map(|(name, moments)| FeatureStat {
                name: name.clone(),
                mean: if moments.observed > 0 {
                    moments.mean as f32
                } else {
                    f32::NAN
                },
                nan_ratio: moments.missing as f32 / self.nrows() as f32,
            })
            .collect()
    }

    /// A dropped feature weighs 0.
    fn importance_by_feature(&self, by_column: &[f32]) -> Vec<(Arc<str>, f32)> {
        assert_eq!(by_column.len(), self.columns.len());
        let mut weights = by_column.iter();
        self.features
            .iter()
            .zip(&self.scalings)
            .map(|(name, scaling)| {
                let weight = if scaling.has_column() {
                    *weights.next().expect("one weight per column")
                } else {
                    0.0
                };
                (name.clone(), weight)
            })
            .collect()
    }
}

#[cfg(test)]
pub(crate) mod test {
    use super::*;

    pub(crate) struct TestRow {
        pub(crate) values: Vec<f64>,
        pub(crate) y: f64,
        pub(crate) score: f64,
    }

    impl FeatureLike for TestRow {
        fn get_y(&self) -> f64 {
            self.y
        }

        fn assign_score(&mut self, score: f64) {
            self.score = score;
        }

        fn get_score(&self) -> f64 {
            self.score
        }
    }

    pub(crate) fn write_test_row(row: &TestRow, out: &mut [f64]) {
        out.copy_from_slice(&row.values);
    }

    pub(crate) fn test_names(ncols: usize) -> Vec<Arc<str>> {
        (0..ncols).map(|j| format!("feature_{j}").into()).collect()
    }

    pub(crate) fn test_rows(feat: &[f64], ncols: usize, y: &[f64]) -> Vec<TestRow> {
        assert_eq!(feat.len(), ncols * y.len());
        feat.chunks_exact(ncols)
            .zip(y)
            .map(|(values, &y)| TestRow {
                values: values.to_vec(),
                y,
                score: 0.0,
            })
            .collect()
    }

    /// A table holding `feat` as given, so that no row depends on another.
    pub(crate) fn unscaled_table(feat: &[f64], ncols: usize, y: &[f64]) -> FeatureTable {
        let rows = test_rows(feat, ncols, y);
        let mut table = FeatureTable::build(&rows, test_names(ncols), 2, &write_test_row).unwrap();
        assert_eq!(table.columns.len(), ncols, "a feature was dropped");
        for (row, raw) in feat.chunks_exact(ncols).enumerate() {
            let start = table.layout.slot(row) * ncols;
            for (out, &value) in table.values[start..start + ncols].iter_mut().zip(raw) {
                *out = value as f32;
            }
        }
        table
    }

    fn table(feat: &[f64], ncols: usize, n_folds: usize) -> FeatureTable {
        let y: Vec<f64> = (0..feat.len() / ncols)
            .map(|i| f64::from(u8::from(i.is_multiple_of(3))))
            .collect();
        let rows = test_rows(feat, ncols, &y);
        FeatureTable::build(&rows, test_names(ncols), n_folds, &write_test_row).unwrap()
    }

    /// The example on [`FoldLayout`].
    #[test]
    fn folds_are_adjacent_slots() {
        let layout = FoldLayout {
            candidates: 8,
            n_folds: 3,
        };
        assert_eq!([0, 1, 2, 3].map(|fold| layout.start(fold)), [0, 3, 6, 8]);
        let candidates: Vec<usize> = (0..8).map(|slot| layout.candidate(slot)).collect();
        assert_eq!(candidates, [0, 3, 6, 1, 4, 7, 2, 5]);
    }

    /// Slots are grouped by fold, but row `i` still reads as row `i`.
    #[test]
    fn rows_keep_their_values_and_labels_when_folds_are_uneven() {
        for nrows in [2, 4, 5, 13] {
            let feat: Vec<f64> = (0..nrows).map(|i| 10.0 + i as f64).collect();
            let table = table(&feat, 1, 5);
            let mean = 10.0 + (nrows - 1) as f64 / 2.0;
            let std = (((nrows * nrows - 1) as f64) / 12.0).sqrt();
            for (row, value) in feat.iter().enumerate() {
                let expected = ((value - mean) / std) as f32;
                assert!((table.row(row)[0] - expected).abs() < 1e-6, "nrows={nrows}");
                assert_eq!(table.is_decoy(row), !row.is_multiple_of(3));
            }
        }
    }

    #[test]
    fn a_missing_value_becomes_the_mean_and_a_constant_feature_is_dropped() {
        let feat = [1.0, 5.0, f64::NAN, 2.0, 5.0, 8.0, 3.0, 5.0, 10.0];
        let table = table(&feat, 3, 1);
        let columns: Vec<&str> = table.column_names().iter().map(|name| &**name).collect();
        assert_eq!(columns, ["feature_0", "feature_2"]);
        assert_eq!([0, 1, 2].map(|row| table.row(row)[1]), [0.0, -1.0, 1.0]);
        let weights = table.importance_by_feature(&[1.0, 2.0]);
        let weights: Vec<f32> = weights.iter().map(|&(_, weight)| weight).collect();
        assert_eq!(weights, [1.0, 0.0, 2.0]);
    }

    #[test]
    fn a_rare_flag_stays_zero_or_one() {
        let feat: Vec<f64> = (0..5000).map(|i| f64::from(u8::from(i == 7))).collect();
        let table = table(&feat, 1, 5);
        assert_eq!([6, 7].map(|row| table.row(row)[0]), [0.0, 1.0]);
    }

    #[test]
    fn a_table_without_a_varying_feature_is_an_error() {
        let nrows = SCAN_ROWS + 7;
        let feat: Vec<f64> = (0..nrows).flat_map(|_| [1.0e12, f64::NAN]).collect();
        let rows = test_rows(&feat, 2, &vec![1.0; nrows]);
        let err = FeatureTable::build(&rows, test_names(2), 5, &write_test_row).err();
        assert_eq!(
            err,
            Some(NoUsableFeatures {
                features: 2,
                rows: nrows
            })
        );
    }

    #[test]
    #[should_panic(expected = "feature_0 is infinite at row 1")]
    fn an_infinite_value_is_a_bug_not_a_missing_one() {
        table(&[0.0, f64::NEG_INFINITY, 1.0], 1, 1);
    }

    /// The scan merges partial means.
    #[test]
    fn reported_means_are_the_ones_before_scaling() {
        let nrows = 2 * SCAN_ROWS + 11;
        let value = |i: usize| (i % 97) as f64 + 1000.0 * (i % 5) as f64;
        let feat: Vec<f64> = (0..nrows)
            .map(|i| if i % 7 == 0 { f64::NAN } else { value(i) })
            .collect();
        let seen: Vec<f64> = feat.iter().copied().filter(|v| !v.is_nan()).collect();
        let mean = seen.iter().sum::<f64>() / seen.len() as f64;
        let missing = 1.0 - seen.len() as f64 / nrows as f64;
        let stat = &table(&feat, 1, 5).feature_stats()[0];
        assert!((f64::from(stat.mean) - mean).abs() < 1e-3);
        assert!((f64::from(stat.nan_ratio) - missing).abs() < 1e-6);
    }
}
