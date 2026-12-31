//! `timsseek merge`: pool finished searches into one experiment.
//!
//! ```text
//! A01/results.parquet ─┐            ┌─ precursors.parquet           one row per peptide
//! A02/results.parquet ─┼─ pool ─────┼─ experiment_library.mzspeclib.txt.gz   to search again
//! earlier merge/ ──────┘            └─ merge_summary.json           what was pooled
//! ```
//!
//! Runs are read one at a time and add to one entry per peptide, so memory
//! follows the number of peptides. Pooling merges gives what pooling their runs
//! would.

mod library;
mod pool;
mod table;

use std::path::{
    Path,
    PathBuf,
};

use serde::{
    Deserialize,
    Serialize,
};
use thiserror::Error;
use timsseek::scoring::results_table::ResultsReadError;
use timsseek::utils::parquet_table::TableReadError;
use tracing::info;

use crate::artifacts::RESULTS_PARQUET;
use crate::errors::{
    CliError,
    JsonReadError,
    read_json,
};
use crate::{
    build_library,
    config,
};
use library::LibraryCounts;
use pool::{
    Pool,
    Run,
};

const PRECURSORS: &str = "precursors.parquet";
const EXPERIMENT_LIBRARY: &str = "experiment_library.mzspeclib.txt.gz";
/// Written last: a folder without it is no finished merge.
const MERGE_SUMMARY: &str = "merge_summary.json";

#[derive(clap::Args, Debug)]
pub struct MergeArgs {
    /// Output folders of finished searches, or of earlier merges. Plain files
    /// are skipped, so `out/first/*` works.
    #[arg(required = true, value_name = "DIR")]
    inputs: Vec<PathBuf>,

    /// Path to the output directory
    #[arg(long = "output-uri", short = 'o', value_name = "DIR")]
    output: PathBuf,

    /// Peptides at or below this experiment q-value go into the library.
    #[arg(long, default_value = "0.05", value_name = "Q", value_parser = parse_qvalue)]
    library_qvalue: f32,

    /// Configuration file whose `[library.prediction]` section sets the model and the
    /// fragments to predict.
    #[arg(short, long)]
    config: Option<PathBuf>,

    /// Overwrite an earlier merge in the output directory
    #[arg(short = 'O', long)]
    overwrite: bool,
}

fn parse_qvalue(value: &str) -> Result<f32, String> {
    match value.parse::<f32>() {
        Ok(q) if q > 0.0 && q <= 1.0 => Ok(q),
        _ => Err("expected a number above 0 and up to 1".into()),
    }
}

/// `merge_summary.json`.
#[derive(Serialize, Deserialize)]
struct MergeSummary {
    timsseek_version: String,
    timsseek_git_sha: Option<String>,
    library_qvalue: f32,
    library: LibraryCounts,
    runs: Vec<Run>,
}

#[derive(Debug, Error)]
pub enum MergeError {
    #[error("{} exists; pass --overwrite", .path.display())]
    OutputExists { path: PathBuf },
    #[error("no search results in the inputs")]
    NoRuns,
    #[error("{} holds neither a finished search nor a finished merge", .path.display())]
    NotAResult { path: PathBuf },
    #[error("two inputs hold run {run_id:?}: {} and {}", .first.display(), .second.display())]
    DuplicateRun {
        run_id: String,
        first: PathBuf,
        second: PathBuf,
    },
    #[error("cannot read {}", .path.display())]
    Read { path: PathBuf, source: ReadError },
    #[error("cannot write {}", .path.display())]
    Write { path: PathBuf, source: WriteError },
}

#[derive(Debug, Error)]
pub enum ReadError {
    #[error(transparent)]
    Io(#[from] std::io::Error),
    #[error(transparent)]
    Json(#[from] JsonReadError),
    #[error(transparent)]
    Results(#[from] ResultsReadError),
    #[error(transparent)]
    Table(#[from] TableReadError),
    #[error("it names the run {run_id:?}, which the merge summary does not list")]
    UnlistedRun { run_id: String },
}

#[derive(Debug, Error)]
pub enum WriteError {
    #[error(transparent)]
    Io(#[from] std::io::Error),
    #[error(transparent)]
    Json(#[from] serde_json::Error),
    #[error(transparent)]
    Batch(#[from] arrow::error::ArrowError),
    #[error(transparent)]
    Parquet(#[from] parquet::errors::ParquetError),
}

impl MergeError {
    fn read(path: &Path, source: impl Into<ReadError>) -> Self {
        Self::Read {
            path: path.to_owned(),
            source: source.into(),
        }
    }

    fn write(path: &Path, source: impl Into<WriteError>) -> Self {
        Self::Write {
            path: path.to_owned(),
            source: source.into(),
        }
    }
}

pub fn run(args: &MergeArgs) -> Result<(), CliError> {
    let outputs =
        [MERGE_SUMMARY, PRECURSORS, EXPERIMENT_LIBRARY].map(|name| args.output.join(name));
    if !args.overwrite
        && let Some(path) = outputs.iter().find(|path| path.exists())
    {
        return Err(MergeError::OutputExists { path: path.clone() }.into());
    }
    let config = match &args.config {
        Some(path) => config::parse_config_file::<config::BuildConfig>(path)?,
        None => config::BuildConfig::default(),
    };
    let settings =
        build_library::resolve_prediction(config.library.unwrap_or_default().prediction)?;

    let mut pool = Pool::default();
    for input in args.inputs.iter().filter(|input| !input.is_file()) {
        pool.combine(read_input(input)?)?;
        info!("Pooled {}", input.display());
    }
    if pool.runs.is_empty() {
        return Err(MergeError::NoRuns.into());
    }
    pool.warn_about_mixed_runs();
    let Pool { entries, runs } = pool;
    let ranked = pool::rank(&entries);

    std::fs::create_dir_all(&args.output)
        .map_err(|error| MergeError::write(&args.output, error))?;
    // An interrupted overwrite must not leave the old summary on new tables.
    for path in outputs.iter().filter(|path| path.exists()) {
        std::fs::remove_file(path).map_err(|error| MergeError::write(path, error))?;
    }
    let path = args.output.join(PRECURSORS);
    table::write_precursors(&path, &ranked).map_err(|error| MergeError::write(&path, error))?;
    let library = library::write(
        &args.output.join(EXPERIMENT_LIBRARY),
        &ranked,
        args.library_qvalue,
        &settings,
        &runs,
    )?;

    let summary = MergeSummary {
        timsseek_version: env!("CARGO_PKG_VERSION").into(),
        timsseek_git_sha: option_env!("TIMSSEEK_GIT_SHA").map(Into::into),
        library_qvalue: args.library_qvalue,
        library,
        runs,
    };
    let path = args.output.join(MERGE_SUMMARY);
    write_json(&path, &summary).map_err(|error| MergeError::write(&path, error))?;
    println!(
        "{} runs -> {} peptides at 1% experiment FDR, {} at {}% in the library -> {}",
        summary.runs.len(),
        pool::count_targets(&ranked, 0.01),
        summary.library.targets,
        args.library_qvalue * 100.0,
        args.output.display()
    );
    Ok(())
}

fn write_json(path: &Path, summary: &MergeSummary) -> Result<(), WriteError> {
    Ok(std::fs::write(path, serde_json::to_vec_pretty(summary)?)?)
}

fn read_input(input: &Path) -> Result<Pool, MergeError> {
    let summary = input.join(MERGE_SUMMARY);
    if summary.is_file() {
        let MergeSummary {
            timsseek_version: _,
            timsseek_git_sha: _,
            library_qvalue: _,
            library: _,
            runs,
        } = read_json(&summary).map_err(|error| MergeError::read(&summary, error))?;
        let table = input.join(PRECURSORS);
        return table::read_precursors(&table, runs)
            .map_err(|error| MergeError::read(&table, error));
    }
    if !input.join(RESULTS_PARQUET).is_file() {
        return Err(MergeError::NotAResult { path: input.into() });
    }
    table::read_search(input)
}
