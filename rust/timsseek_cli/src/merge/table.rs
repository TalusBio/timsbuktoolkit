//! The tables `merge` reads and writes.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry as MapEntry;
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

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
use arrow::error::ArrowError;
use arrow::record_batch::RecordBatch;
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::properties::WriterProperties;
use timsseek::scoring::results_table::ResultsReader;
use timsseek::utils::parquet_table::TableReader;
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
use super::{
    MergeError,
    ReadError,
    WriteError,
};
use crate::artifacts::{
    RESULTS_PARQUET,
    SUMMARY_JSON,
};
use crate::run_summary::SearchedRun;

const BATCH_ROWS: usize = 8192;

/// The columns of `precursors.parquet`.
mod columns {
    pub const SEQUENCE: &str = "sequence";
    pub const CHARGE: &str = "charge";
    pub const IS_TARGET: &str = "is_target";
    pub const SCORE: &str = "score";
    pub const BEST_RUN: &str = "best_run";
    pub const BEST_RT: &str = "best_rt";
    pub const EXPERIMENT_QVALUE: &str = "experiment_qvalue";
    pub const N_RUNS_SCORED: &str = "n_runs_scored";
    pub const N_RUNS_PASSED: &str = "n_runs_passed";
    pub const RT_MEAN: &str = "rt_mean";
    pub const RT_SD: &str = "rt_sd";
    pub const RT_N: &str = "rt_n";
}

/// One finished search.
pub(super) fn read_search(directory: &Path) -> Result<Pool, MergeError> {
    let SearchedRun {
        run_name,
        timsseek_version,
        timsseek_git_sha,
    } = SearchedRun::read(directory)
        .map_err(|error| MergeError::read(&directory.join(SUMMARY_JSON), error))?;
    let path = directory.join(RESULTS_PARQUET);
    let failed = |error| MergeError::read(&path, ReadError::Results(error));
    let results = ResultsReader::open(&path).map_err(failed)?;
    let library_rt_axis = results.library_rt_axis().to_owned();
    let run_id: Arc<str> = run_name.as_str().into();
    let mut entries = BTreeMap::new();
    let mut unnamed = 0usize;
    results
        .for_each(|row| {
            let Some(sequence) = row.sequence else {
                unnamed += 1;
                return;
            };
            let key = Key {
                sequence: sequence.into(),
                charge: row.charge,
                is_target: row.is_target,
            };
            let passed = row.qvalue <= RUN_QVALUE;
            let entry = Entry {
                best: Best {
                    score: row.score,
                    run_id: run_id.clone(),
                    library_rt: row.library_rt,
                },
                n_runs_scored: 1,
                n_runs_passed: u32::from(passed),
                rt: row
                    .library_rt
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
        })
        .map_err(failed)?;
    if unnamed > 0 {
        warn!(
            "{}: left out {unnamed} results without a readable sequence",
            directory.display()
        );
    }
    let absolute =
        std::path::absolute(directory).map_err(|error| MergeError::read(directory, error))?;
    Ok(Pool {
        entries,
        runs: vec![Run {
            run_id: run_name,
            path: absolute,
            timsseek_version,
            timsseek_git_sha,
            library_rt_axis,
        }],
    })
}

/// The table of an earlier merge.
pub(super) fn read_precursors(path: &Path, runs: Vec<Run>) -> Result<Pool, ReadError> {
    use columns::*;
    let run_ids: BTreeMap<&str, Arc<str>> = runs
        .iter()
        .map(|run| (run.run_id.as_str(), run.run_id.as_str().into()))
        .collect();
    let mut entries = BTreeMap::new();
    let names = [
        SEQUENCE,
        CHARGE,
        IS_TARGET,
        SCORE,
        BEST_RUN,
        BEST_RT,
        N_RUNS_SCORED,
        N_RUNS_PASSED,
        RT_MEAN,
        RT_SD,
        RT_N,
    ];
    TableReader::open(path)?.for_each_batch(&names, |batch| {
        let sequence = batch.get::<StringArray>(SEQUENCE)?;
        let charge = batch.get::<UInt8Array>(CHARGE)?;
        let is_target = batch.get::<BooleanArray>(IS_TARGET)?;
        let score = batch.get::<Float32Array>(SCORE)?;
        let best_run = batch.get::<StringArray>(BEST_RUN)?;
        let best_rt = batch.get::<Float32Array>(BEST_RT)?;
        let n_runs_scored = batch.get::<UInt32Array>(N_RUNS_SCORED)?;
        let n_runs_passed = batch.get::<UInt32Array>(N_RUNS_PASSED)?;
        let rt_mean = batch.get::<Float64Array>(RT_MEAN)?;
        let rt_sd = batch.get::<Float64Array>(RT_SD)?;
        let rt_n = batch.get::<UInt32Array>(RT_N)?;
        for row in 0..batch.n_rows() {
            let count = rt_n.value(row);
            let squares = if rt_sd.is_null(row) {
                0.0
            } else {
                rt_sd.value(row).powi(2) * f64::from(count - 1)
            };
            let run_id = best_run.value(row);
            let run_id = run_ids.get(run_id).ok_or_else(|| ReadError::UnlistedRun {
                run_id: run_id.into(),
            })?;
            let key = Key {
                sequence: sequence.value(row).into(),
                charge: charge.value(row),
                is_target: is_target.value(row),
            };
            let entry = Entry {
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
            };
            entries.insert(key, entry);
        }
        Ok::<_, ReadError>(())
    })?;
    Ok(Pool { entries, runs })
}

pub(super) fn write_precursors(path: &Path, ranked: &[Ranked<'_>]) -> Result<(), WriteError> {
    let properties = WriterProperties::builder()
        .set_compression(Compression::SNAPPY)
        .build();
    let file = File::create_new(path)?;
    let mut writer = ArrowWriter::try_new(file, precursor_batch(&[])?.schema(), Some(properties))?;
    for rows in ranked.chunks(BATCH_ROWS) {
        writer.write(&precursor_batch(rows)?)?;
    }
    writer.close()?;
    Ok(())
}

fn precursor_batch(rows: &[Ranked<'_>]) -> Result<RecordBatch, ArrowError> {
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
    RecordBatch::try_from_iter_with_nullable([
        (
            columns::SEQUENCE,
            strings(rows.iter().map(|row| row.key.sequence.as_ref())),
            required,
        ),
        (
            columns::CHARGE,
            array(UInt8Array::from_iter_values(
                rows.iter().map(|row| row.key.charge),
            )),
            required,
        ),
        (
            columns::IS_TARGET,
            array(BooleanArray::from_iter(
                rows.iter().map(|row| Some(row.key.is_target)),
            )),
            required,
        ),
        (
            columns::SCORE,
            array(Float32Array::from_iter_values(
                rows.iter().map(|row| row.entry.best.score),
            )),
            required,
        ),
        (
            columns::BEST_RUN,
            strings(rows.iter().map(|row| row.entry.best.run_id.as_ref())),
            required,
        ),
        (
            columns::BEST_RT,
            array(Float32Array::from_iter(
                rows.iter().map(|row| row.entry.best.library_rt),
            )),
            nullable,
        ),
        (
            columns::EXPERIMENT_QVALUE,
            array(Float32Array::from_iter_values(
                rows.iter().map(|row| row.experiment_qvalue),
            )),
            required,
        ),
        (
            columns::N_RUNS_SCORED,
            counts(rows.iter().map(|row| row.entry.n_runs_scored)),
            required,
        ),
        (
            columns::N_RUNS_PASSED,
            counts(rows.iter().map(|row| row.entry.n_runs_passed)),
            required,
        ),
        (
            columns::RT_MEAN,
            array(Float64Array::from_iter(
                rows.iter().map(|row| row.entry.rt.mean()),
            )),
            nullable,
        ),
        (
            columns::RT_SD,
            array(Float64Array::from_iter(
                rows.iter().map(|row| row.entry.rt.deviation()),
            )),
            nullable,
        ),
        (
            columns::RT_N,
            counts(rows.iter().map(|row| row.entry.rt.count)),
            required,
        ),
    ])
}

#[cfg(test)]
mod tests {
    use super::super::pool::rank;
    use super::*;

    #[test]
    fn a_merge_reads_back_as_it_was() {
        let run = |run_id: &str| Run {
            run_id: run_id.into(),
            path: run_id.into(),
            timsseek_version: "0".into(),
            timsseek_git_sha: None,
            library_rt_axis: "null".into(),
        };
        let entry = |run_id: &str, library_rt, rt: Moments| Entry {
            best: Best {
                score: 5.0,
                run_id: run_id.into(),
                library_rt,
            },
            n_runs_scored: 4,
            n_runs_passed: rt.count,
            rt,
        };
        let key = |sequence: &str, is_target| Key {
            sequence: sequence.into(),
            charge: 2,
            is_target,
        };
        let moments = Moments {
            count: 3,
            mean: 13.0,
            squares: 18.0,
        };
        let entries: BTreeMap<_, _> = [
            (key("AK", true), entry("b", Some(16.0), moments)),
            (key("AK", false), entry("a", Some(10.0), Moments::of(10.0))),
            (key("CK", true), entry("a", None, Moments::default())),
        ]
        .into();

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("precursors.parquet");
        write_precursors(&path, &rank(&entries)).unwrap();
        let read = read_precursors(&path, vec![run("a"), run("b")]).unwrap();
        assert_eq!(read.entries, entries);

        let unlisted = read_precursors(&path, vec![run("a")]).unwrap_err();
        assert!(matches!(unlisted, ReadError::UnlistedRun { run_id } if run_id == "b"));
    }
}
