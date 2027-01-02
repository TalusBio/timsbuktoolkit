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

use serde::Serialize;
use thiserror::Error;
use tims_stage::{
    LocalPath,
    Location,
    StageError,
    StagingBackend,
};
use timsseek::scoring::results_table::{
    RESULTS_FORMAT_VERSION,
    ResultsReadError,
};
use timsseek::utils::parquet_table::TableReadError;
use tracing::info;

use crate::artifacts::{
    RESULTS_PARQUET,
    SUMMARY_JSON,
};
use crate::errors::{
    CliError,
    JsonReadError,
};
use crate::output_sink::exists;
use crate::publish::StagedFolder;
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
const MERGE_SUMMARY: &str = "merge_summary.json";
/// The summary is last: with it, the others are complete.
const OUTPUTS: [&str; 3] = [PRECURSORS, EXPERIMENT_LIBRARY, MERGE_SUMMARY];

#[derive(clap::Args, Debug)]
pub struct MergeArgs {
    /// Output folders of finished searches, or of earlier merges, local or
    /// remote. Plain files are skipped, so `out/first/*` works.
    #[arg(required = true, value_name = "URI")]
    inputs: Vec<Location>,

    /// The output folder, local or remote.
    #[arg(long = "output-uri", short = 'o', value_name = "URI")]
    output: Location,

    /// Peptides at or below this experiment q-value go into the library.
    #[arg(long, default_value = "0.05", value_name = "Q", value_parser = parse_qvalue)]
    library_qvalue: f32,

    /// Configuration file. Its `[library.prediction]` section sets the model and
    /// the fragments to predict, and `[staging]` where files wait on their way
    /// from or to a store.
    #[arg(short, long)]
    config: Option<LocalPath>,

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
#[derive(Serialize)]
struct MergeSummary {
    timsseek_version: String,
    timsseek_git_sha: Option<String>,
    library_qvalue: f32,
    library: LibraryCounts,
    runs: Vec<Run>,
}

#[derive(Debug, Error)]
pub enum MergeError {
    #[error("{file} exists; pass --overwrite")]
    OutputExists { file: Location },
    #[error("no search results in the inputs")]
    NoRuns,
    #[error("{folder} holds neither a finished search nor a finished merge")]
    NotAResult { folder: Location },
    #[error("two inputs hold run {run_id:?}: {first} and {second}")]
    DuplicateRun {
        run_id: String,
        first: Location,
        second: Location,
    },
    #[error("cannot read {location}")]
    Read {
        location: Location,
        source: ReadError,
    },
    #[error("cannot write {}", .path.display())]
    Write { path: PathBuf, source: WriteError },
}

#[derive(Debug, Error)]
pub enum ReadError {
    #[error(transparent)]
    Io(#[from] std::io::Error),
    #[error(transparent)]
    Stage(Box<StageError>),
    #[error(transparent)]
    Json(#[from] JsonReadError),
    #[error(transparent)]
    Results(#[from] ResultsReadError),
    #[error(transparent)]
    Table(#[from] TableReadError),
    #[error("its metadata has no {key:?}; another version may have written the file")]
    MissingMetadata { key: &'static str },
    #[error(
        "its sequences have format {found}, and this timsseek reads {RESULTS_FORMAT_VERSION}; merge the searches again"
    )]
    Format { found: String },
    #[error("it names the run {run_id:?}, which it does not list")]
    UnlistedRun { run_id: String },
}

impl From<StageError> for ReadError {
    fn from(error: StageError) -> Self {
        Self::Stage(error.into())
    }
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
    fn read(location: &Location, source: impl Into<ReadError>) -> Self {
        Self::Read {
            location: location.clone(),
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
    let config = match &args.config {
        Some(path) => config::parse_config_file::<config::MergeConfig>(path)?,
        None => config::MergeConfig::default(),
    };
    let settings =
        build_library::resolve_prediction(config.library.unwrap_or_default().prediction)?;

    let backend = config.staging.unwrap_or_default().backend()?;

    let staged = StagedFolder::new(&args.output, &backend)?;
    if !args.overwrite {
        for name in OUTPUTS {
            let file = args.output.join(name);
            if exists(&file)? {
                return Err(MergeError::OutputExists { file }.into());
            }
        }
    }

    let mut pool = Pool::default();
    for folder in args.inputs.iter().filter(|input| !is_plain_file(input)) {
        pool.combine(read_input(folder, &backend)?)?;
        info!("Pooled {folder}");
    }
    if pool.runs.is_empty() {
        return Err(MergeError::NoRuns.into());
    }
    pool.warn_about_mixed_runs();
    let Pool { entries, runs } = pool;
    let ranked = pool::rank(&entries);

    let path = staged.path(PRECURSORS);
    table::write_precursors(&path, &ranked, &runs)
        .map_err(|error| MergeError::write(&path, error))?;
    let library = library::write(
        &staged.path(EXPERIMENT_LIBRARY),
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
    let path = staged.path(MERGE_SUMMARY);
    write_json(&path, &summary).map_err(|error| MergeError::write(&path, error))?;
    staged.publish(&OUTPUTS, EXPERIMENT_LIBRARY, args.overwrite)?;
    println!(
        "{} runs -> {} peptides at 1% experiment FDR, {} at {}% in the library -> {}",
        summary.runs.len(),
        pool::count_targets(&ranked, 0.01),
        summary.library.targets,
        args.library_qvalue * 100.0,
        args.output
    );
    Ok(())
}

fn write_json(path: &Path, summary: &MergeSummary) -> Result<(), WriteError> {
    Ok(std::fs::write(path, serde_json::to_vec_pretty(summary)?)?)
}

fn is_plain_file(input: &Location) -> bool {
    match input {
        Location::Local(path) => path.is_file(),
        Location::Remote(_) => false,
    }
}

fn read_input(folder: &Location, backend: &dyn StagingBackend) -> Result<Pool, MergeError> {
    let has = |name| {
        let file = folder.join(name);
        file.exists()
            .map_err(|error| MergeError::read(&file, error))
    };
    if has(PRECURSORS)? {
        let files = InputFiles::open(folder, backend, &[PRECURSORS])?;
        return table::read_precursors(&files.path(PRECURSORS))
            .map_err(|error| MergeError::read(&folder.join(PRECURSORS), error));
    }
    if has(RESULTS_PARQUET)? {
        let files = InputFiles::open(folder, backend, &[SUMMARY_JSON, RESULTS_PARQUET])?;
        return table::read_search(folder, &files);
    }
    Err(MergeError::NotAResult {
        folder: folder.clone(),
    })
}

/// Files of an input by local path: where they are, or downloaded for as long
/// as this lives.
enum InputFiles {
    InPlace(PathBuf),
    Downloaded(tempfile::TempDir),
}

impl InputFiles {
    fn open(
        folder: &Location,
        backend: &dyn StagingBackend,
        names: &[&str],
    ) -> Result<Self, MergeError> {
        match folder {
            Location::Local(folder) => Ok(Self::InPlace(folder.clone())),
            Location::Remote(_) => {
                let copies = backend
                    .new_run_tempdir()
                    .map_err(|error| MergeError::read(folder, error))?;
                for name in names {
                    let file = folder.join(name);
                    tims_stage::download_to_file(&file, &copies.path().join(name))
                        .map_err(|error| MergeError::read(&file, error))?;
                }
                Ok(Self::Downloaded(copies))
            }
        }
    }

    fn path(&self, name: &str) -> PathBuf {
        match self {
            Self::InPlace(folder) => folder.join(name),
            Self::Downloaded(copies) => copies.path().join(name),
        }
    }
}
