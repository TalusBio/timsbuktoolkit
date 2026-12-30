//! The tables `merge` reads and writes.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry as MapEntry;
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

use anyhow::{
    Context,
    Result,
    ensure,
};
use arrow::array::{
    Array,
    ArrayRef,
    BooleanArray,
    Float32Array,
    Float64Array,
    StringArray,
    UInt8Array,
    UInt32Array,
};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::{
    ArrowWriter,
    ProjectionMask,
};
use parquet::basic::Compression;
use parquet::file::properties::WriterProperties;
use serde::Deserialize;
use tracing::warn;

use super::pool::{
    Best,
    Entry,
    Key,
    Moments,
    Pool,
    RUN_QVALUE,
    Ranked,
    Run,
};
use crate::artifacts::{
    RESULTS_PARQUET,
    SUMMARY_JSON,
};

const BATCH_ROWS: usize = 8192;

/// The part of a run's `summary.json` a merge reads.
#[derive(Deserialize)]
struct SearchSummary {
    run_name: String,
    timsseek_version: String,
    timsseek_git_sha: Option<String>,
}

/// One finished search.
pub(super) fn read_search(directory: &Path) -> Result<Pool> {
    let summary = directory.join(SUMMARY_JSON);
    let summary: SearchSummary = serde_json::from_slice(
        &std::fs::read(&summary).with_context(|| summary.display().to_string())?,
    )
    .with_context(|| summary.display().to_string())?;
    let path = directory.join(RESULTS_PARQUET);
    let run_id: Arc<str> = summary.run_name.as_str().into();
    let mut entries = BTreeMap::new();
    let mut unnamed = 0usize;
    let library_rt_axis = read(
        &path,
        &[
            "sequence",
            "precursor_charge",
            "is_target",
            "obs_library_rt",
            "discriminant_score",
            "qvalue",
        ],
        |metadata| {
            ensure!(
                metadata
                    .get("result_mode")
                    .is_none_or(|mode| *mode != "raw"),
                "{} was searched without decoys, so it has no q-values to merge",
                directory.display()
            );
            Ok(metadata
                .get("library_rt_axis")
                .context("no library_rt_axis in the metadata")?
                .to_string())
        },
        |batch| {
            let sequence = column::<StringArray>(batch, "sequence")?;
            let charge = column::<UInt8Array>(batch, "precursor_charge")?;
            let is_target = column::<BooleanArray>(batch, "is_target")?;
            let library_rt = column::<Float32Array>(batch, "obs_library_rt")?;
            let score = column::<Float32Array>(batch, "discriminant_score")?;
            let qvalue = column::<Float32Array>(batch, "qvalue")?;
            for row in 0..batch.num_rows() {
                if sequence.is_null(row) {
                    unnamed += 1;
                    continue;
                }
                let key = Key {
                    sequence: sequence.value(row).into(),
                    charge: charge.value(row),
                    is_target: is_target.value(row),
                };
                let library_rt = Some(library_rt.value(row)).filter(|rt| rt.is_finite());
                let passed = qvalue.value(row) <= RUN_QVALUE;
                let entry = Entry {
                    best: Best {
                        score: score.value(row),
                        run_id: run_id.clone(),
                        library_rt,
                    },
                    n_runs_scored: 1,
                    n_runs_passed: u32::from(passed),
                    rt: library_rt
                        .filter(|_| passed)
                        .map_or_else(Moments::default, Moments::of),
                };
                // A library may list a peptide twice; the run counts once.
                match entries.entry(key) {
                    MapEntry::Vacant(slot) => {
                        slot.insert(entry);
                    }
                    MapEntry::Occupied(mut slot) => {
                        if entry.best.beats(&slot.get().best) {
                            slot.insert(entry);
                        }
                    }
                }
            }
            Ok(())
        },
    )?;
    if unnamed > 0 {
        warn!(
            "{}: left out {unnamed} results without a readable sequence",
            directory.display()
        );
    }
    let SearchSummary {
        run_name,
        timsseek_version,
        timsseek_git_sha,
    } = summary;
    Ok(Pool {
        entries,
        runs: vec![Run {
            run_id: run_name,
            path: std::path::absolute(directory)?,
            timsseek_version,
            timsseek_git_sha,
            library_rt_axis,
        }],
    })
}

/// The table of an earlier merge.
pub(super) fn read_precursors(path: &Path, runs: Vec<Run>) -> Result<Pool> {
    let run_ids: BTreeMap<&str, Arc<str>> = runs
        .iter()
        .map(|run| (run.run_id.as_str(), run.run_id.as_str().into()))
        .collect();
    let mut entries = BTreeMap::new();
    read(
        path,
        &[],
        |_| Ok(()),
        |batch| {
            let sequence = column::<StringArray>(batch, "sequence")?;
            let charge = column::<UInt8Array>(batch, "charge")?;
            let is_target = column::<BooleanArray>(batch, "is_target")?;
            let score = column::<Float32Array>(batch, "score")?;
            let best_run = column::<StringArray>(batch, "best_run")?;
            let best_rt = column::<Float32Array>(batch, "best_rt")?;
            let n_runs_scored = column::<UInt32Array>(batch, "n_runs_scored")?;
            let n_runs_passed = column::<UInt32Array>(batch, "n_runs_passed")?;
            let rt_mean = column::<Float64Array>(batch, "rt_mean")?;
            let rt_sd = column::<Float64Array>(batch, "rt_sd")?;
            let rt_n = column::<UInt32Array>(batch, "rt_n")?;
            for row in 0..batch.num_rows() {
                let count = rt_n.value(row);
                let squares = if rt_sd.is_null(row) {
                    0.0
                } else {
                    rt_sd.value(row).powi(2) * f64::from(count - 1)
                };
                let run_id = run_ids
                    .get(best_run.value(row))
                    .with_context(|| format!("unlisted run {}", best_run.value(row)))?;
                entries.insert(
                    Key {
                        sequence: sequence.value(row).into(),
                        charge: charge.value(row),
                        is_target: is_target.value(row),
                    },
                    Entry {
                        best: Best {
                            score: score.value(row),
                            run_id: run_id.clone(),
                            library_rt: best_rt.is_valid(row).then(|| best_rt.value(row)),
                        },
                        n_runs_scored: n_runs_scored.value(row),
                        n_runs_passed: n_runs_passed.value(row),
                        rt: Moments {
                            count,
                            mean: if count > 0 { rt_mean.value(row) } else { 0.0 },
                            squares,
                        },
                    },
                );
            }
            Ok(())
        },
    )?;
    Ok(Pool { entries, runs })
}

pub(super) fn write_precursors(path: &Path, ranked: &[Ranked<'_>]) -> Result<()> {
    let properties = WriterProperties::builder()
        .set_compression(Compression::SNAPPY)
        .build();
    let file = File::create_new(path).with_context(|| path.display().to_string())?;
    let mut writer = ArrowWriter::try_new(file, precursor_batch(&[])?.schema(), Some(properties))?;
    for rows in ranked.chunks(BATCH_ROWS) {
        writer.write(&precursor_batch(rows)?)?;
    }
    writer.close()?;
    Ok(())
}

fn precursor_batch(rows: &[Ranked<'_>]) -> Result<RecordBatch> {
    fn array<A: Array + 'static>(array: A) -> ArrayRef {
        Arc::new(array)
    }
    fn strings<'a>(values: impl Iterator<Item = &'a str>) -> ArrayRef {
        array(StringArray::from_iter_values(values))
    }
    fn counts(values: impl Iterator<Item = u32>) -> ArrayRef {
        array(UInt32Array::from_iter_values(values))
    }
    let required = false;
    let nullable = true;
    Ok(RecordBatch::try_from_iter_with_nullable([
        (
            "sequence",
            strings(rows.iter().map(|row| row.key.sequence.as_ref())),
            required,
        ),
        (
            "charge",
            array(UInt8Array::from_iter_values(
                rows.iter().map(|row| row.key.charge),
            )),
            required,
        ),
        (
            "is_target",
            array(BooleanArray::from_iter(
                rows.iter().map(|row| Some(row.key.is_target)),
            )),
            required,
        ),
        (
            "score",
            array(Float32Array::from_iter_values(
                rows.iter().map(|row| row.entry.best.score),
            )),
            required,
        ),
        (
            "best_run",
            strings(rows.iter().map(|row| row.entry.best.run_id.as_ref())),
            required,
        ),
        (
            "best_rt",
            array(Float32Array::from_iter(
                rows.iter().map(|row| row.entry.best.library_rt),
            )),
            nullable,
        ),
        (
            "experiment_qvalue",
            array(Float32Array::from_iter_values(
                rows.iter().map(|row| row.experiment_qvalue),
            )),
            required,
        ),
        (
            "n_runs_scored",
            counts(rows.iter().map(|row| row.entry.n_runs_scored)),
            required,
        ),
        (
            "n_runs_passed",
            counts(rows.iter().map(|row| row.entry.n_runs_passed)),
            required,
        ),
        (
            "rt_mean",
            array(Float64Array::from_iter(
                rows.iter().map(|row| row.entry.rt.mean()),
            )),
            nullable,
        ),
        (
            "rt_sd",
            array(Float64Array::from_iter(
                rows.iter().map(|row| row.entry.rt.deviation()),
            )),
            nullable,
        ),
        (
            "rt_n",
            counts(rows.iter().map(|row| row.entry.rt.count)),
            required,
        ),
    ])?)
}

/// Read `columns` (all when empty) of a Parquet file batch by batch, after
/// `check` has seen its metadata. Returns what `check` did.
fn read<T>(
    path: &Path,
    columns: &[&str],
    check: impl FnOnce(&BTreeMap<&str, &str>) -> Result<T>,
    mut visit: impl FnMut(&RecordBatch) -> Result<()>,
) -> Result<T> {
    let context = || path.display().to_string();
    let file = File::open(path).with_context(context)?;
    let mut builder = ParquetRecordBatchReaderBuilder::try_new(file).with_context(context)?;
    let metadata = builder
        .metadata()
        .file_metadata()
        .key_value_metadata()
        .into_iter()
        .flatten()
        .filter_map(|pair| Some((pair.key.as_str(), pair.value.as_deref()?)))
        .collect();
    let checked = check(&metadata)?;
    if !columns.is_empty() {
        for name in columns {
            builder
                .schema()
                .field_with_name(name)
                .with_context(|| format!("{}: searched by an older timsseek", path.display()))?;
        }
        let projection = ProjectionMask::columns(builder.parquet_schema(), columns.iter().copied());
        builder = builder.with_projection(projection);
    }
    for batch in builder.with_batch_size(BATCH_ROWS).build()? {
        visit(&batch?).with_context(context)?;
    }
    Ok(checked)
}

fn column<'a, A: Array + 'static>(batch: &'a RecordBatch, name: &str) -> Result<&'a A> {
    batch
        .column_by_name(name)
        .and_then(|array| array.as_any().downcast_ref())
        .with_context(|| format!("missing or incorrectly typed column {name}"))
}
