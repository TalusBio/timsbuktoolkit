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
    FoldStats,
    RescoreFeatureStats,
    fold_index,
    ranked_importance,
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

    fn rows(&self) -> u64 {
        self.observed + self.missing
    }

    /// `None` for a feature that was never observed or never varied.
    fn usable_std(&self) -> Option<f64> {
        if self.observed == 0 {
            return None;
        }
        let std = (self.m2 / self.observed as f64).sqrt();
        assert!(std.is_finite(), "feature spread is not finite: {self:?}");
        (std > MIN_STD).then_some(std)
    }

    /// `None` for a feature with no [`Self::usable_std`]. A 0/1 feature keeps its
    /// values: scaling a flag that is set in few rows would make it an outlier
    /// in each of them.
    fn scale(&self, feature: usize) -> Option<Scale> {
        let std = self.usable_std()?;
        let (mean, inv_std) = if self.not_binary == 0 {
            (0.0, 1.0)
        } else {
            (self.mean, 1.0 / std)
        };
        Some(Scale {
            feature,
            mean,
            inv_std,
        })
    }
}

/// How one kept feature becomes a column of the table.
struct Scale {
    /// Position in [`FeatureTable::features`].
    feature: usize,
    mean: f64,
    inv_std: f64,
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

pub(crate) struct FeatureTable {
    /// Every feature offered, dropped ones included.
    features: Vec<Arc<str>>,
    /// The kept ones, by column.
    columns: Vec<Arc<str>>,
    /// By column.
    scales: Vec<Scale>,
    /// `[fold][feature]`, before scaling.
    moments: Vec<Vec<Moments>>,
    /// Row-major. Row `i` sits in slot [`Self::slot`].
    values: Vec<f32>,
    /// By slot, so that training does not have to read the candidates.
    decoys: Vec<bool>,
    /// First slot of each fold, then the row count.
    fold_starts: Vec<usize>,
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
        let moments = scan(data, &features, n_folds, write_row);
        let mut scales = Vec::with_capacity(features.len());
        let mut dropped = Vec::with_capacity(features.len());
        for (feature, name) in features.iter().enumerate() {
            let mut all = Moments::default();
            for fold in &moments {
                all.merge(&fold[feature]);
            }
            match all.scale(feature) {
                Some(scale) => scales.push(scale),
                None => dropped.push(&**name),
            }
        }
        if !dropped.is_empty() {
            tracing::warn!(
                "Rescoring dropped {}/{} features (missing or constant in all {} rows): {:?}",
                dropped.len(),
                features.len(),
                data.len(),
                dropped,
            );
        }
        if scales.is_empty() {
            return Err(NoUsableFeatures {
                features: features.len(),
                rows: data.len(),
            });
        }

        let columns = scales
            .iter()
            .map(|scale| features[scale.feature].clone())
            .collect();

        let mut fold_starts = Vec::with_capacity(n_folds + 1);
        fold_starts.push(0);
        for fold in 0..n_folds {
            let rows = data.len().saturating_sub(fold).div_ceil(n_folds);
            fold_starts.push(fold_starts[fold] + rows);
        }
        assert_eq!(fold_starts[n_folds], data.len());

        let mut table = Self {
            values: Vec::new(),
            decoys: (0..n_folds)
                .flat_map(|fold| data.iter().skip(fold).step_by(n_folds))
                .map(|row| row.get_y() <= 0.5)
                .collect(),
            features,
            columns,
            scales,
            moments,
            fold_starts,
        };
        table.values = table.fill(data, write_row);
        Ok(table)
    }

    fn fill<T: Sync>(&self, data: &[T], write_row: &(dyn Fn(&T, &mut [f64]) + Sync)) -> Vec<f32> {
        let width = self.columns.len();
        let n_folds = self.moments.len();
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
                let fold = self.fold_starts.partition_point(|&start| start <= slot) - 1;
                let row = fold + (slot - self.fold_starts[fold]) * n_folds;
                write_row(&data[row], &mut raw);
                self.scale_row(&raw, out);
            }
        });
        drop(jobs);
        values
    }

    /// A missing value becomes 0, which is the feature's mean after scaling.
    fn scale_row(&self, raw: &[f64], out: &mut [f32]) {
        for (out, scale) in out.iter_mut().zip(&self.scales) {
            let value = raw[scale.feature];
            *out = if value.is_nan() {
                0.0
            } else {
                #[allow(clippy::cast_possible_truncation)]
                let z = ((value - scale.mean) * scale.inv_std) as f32;
                z
            };
        }
    }

    fn slot(&self, row: usize) -> usize {
        let n_folds = self.moments.len();
        self.fold_starts[fold_index(row, n_folds)] + row / n_folds
    }

    pub(crate) fn row(&self, row: usize) -> &[f32] {
        let width = self.columns.len();
        let start = self.slot(row) * width;
        &self.values[start..start + width]
    }

    fn by_feature(&self, by_column: &[f32]) -> Vec<f32> {
        assert_eq!(by_column.len(), self.columns.len());
        let mut out = vec![0.0f32; self.features.len()];
        for (scale, &value) in self.scales.iter().zip(by_column) {
            out[scale.feature] = value;
        }
        out
    }
}

/// `[fold][feature]`. The partition and merge order depend only on the row
/// count, so the result does not depend on the thread count.
fn scan<T: Sync>(
    data: &[T],
    features: &[Arc<str>],
    n_folds: usize,
    write_row: &(dyn Fn(&T, &mut [f64]) + Sync),
) -> Vec<Vec<Moments>> {
    maybe_par::chunked_fold_reduce(
        data,
        SCAN_ROWS,
        || vec![vec![Moments::default(); features.len()]; n_folds],
        |moments, chunk, rows| {
            let mut raw = vec![0.0f64; features.len()];
            for (row, item) in (chunk * SCAN_ROWS..).zip(rows) {
                write_row(item, &mut raw);
                let fold = &mut moments[fold_index(row, n_folds)];
                for ((moments, &value), name) in fold.iter_mut().zip(&raw).zip(features) {
                    assert!(!value.is_infinite(), "{name} is infinite at row {row}");
                    moments.push(value);
                }
            }
        },
        |total, part| {
            for (total, part) in total.iter_mut().flatten().zip(part.iter().flatten()) {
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
        fold_index(i, self.moments.len())
    }

    fn is_decoy(&self, i: usize) -> bool {
        self.decoys[self.slot(i)]
    }

    /// The means are the ones before scaling. A dropped feature weighs 0.
    fn feature_stats(
        &self,
        fold_rows: &[Vec<usize>],
        importance: &[Option<Vec<f32>>],
    ) -> RescoreFeatureStats {
        assert_eq!(fold_rows.len(), self.moments.len());
        assert_eq!(importance.len(), self.moments.len());
        self.moments
            .iter()
            .zip(fold_rows)
            .zip(importance)
            .enumerate()
            .map(|(fold, ((moments, rows), importance))| {
                let feature_stats = self
                    .features
                    .iter()
                    .zip(moments)
                    .filter(|_| !rows.is_empty())
                    .map(|(name, moments)| {
                        assert_eq!(moments.rows(), rows.len() as u64, "fold {fold}");
                        FeatureStat {
                            name: name.clone(),
                            mean: if moments.observed > 0 {
                                moments.mean as f32
                            } else {
                                f32::NAN
                            },
                            nan_ratio: moments.missing as f32 / moments.rows() as f32,
                        }
                    })
                    .collect();
                FoldStats {
                    fold: fold as u8,
                    feature_stats,
                    feature_importance: importance.as_ref().map_or_else(Vec::new, |weights| {
                        ranked_importance(&self.features, &self.by_feature(weights))
                    }),
                }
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
            let start = table.slot(row) * ncols;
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
        assert_eq!(table.by_feature(&[1.0, 2.0]), [1.0, 0.0, 2.0]);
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

    /// The scan merges partial means; the reported ones are per fold and raw.
    #[test]
    fn reported_means_are_the_raw_ones_of_each_fold() {
        let nrows = 2 * SCAN_ROWS + 11;
        let value = |i: usize| (i % 97) as f64 + 1000.0 * (i % 5) as f64;
        let feat: Vec<f64> = (0..nrows)
            .map(|i| if i % 7 == 0 { f64::NAN } else { value(i) })
            .collect();
        let table = table(&feat, 1, 5);
        let fold_rows: Vec<Vec<usize>> = (0..5)
            .map(|fold| (fold..nrows).step_by(5).collect())
            .collect();
        let stats = table.feature_stats(&fold_rows, &[const { None }; 5]);
        for (fold, (stats, rows)) in stats.iter().zip(&fold_rows).enumerate() {
            let seen: Vec<f64> = rows
                .iter()
                .map(|&i| feat[i])
                .filter(|v| !v.is_nan())
                .collect();
            let mean = seen.iter().sum::<f64>() / seen.len() as f64;
            let missing = 1.0 - seen.len() as f64 / rows.len() as f64;
            let stat = &stats.feature_stats[0];
            assert!((f64::from(stat.mean) - mean).abs() < 1e-3, "fold {fold}");
            assert!((f64::from(stat.nan_ratio) - missing).abs() < 1e-6);
        }
    }
}
