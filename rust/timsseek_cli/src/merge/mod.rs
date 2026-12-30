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

use anyhow::{
    Context,
    Result,
    bail,
    ensure,
};
use serde::{
    Deserialize,
    Serialize,
};
use tracing::info;

use crate::artifacts::RESULTS_PARQUET;
use crate::errors::CliError;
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

    /// Configuration file whose `[library]` section sets the model and the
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

pub fn run(args: &MergeArgs) -> Result<(), CliError> {
    merge(args).map_err(|error| CliError::DataReading {
        source: format!("{error:#}"),
    })
}

fn merge(args: &MergeArgs) -> Result<()> {
    let outputs =
        [MERGE_SUMMARY, PRECURSORS, EXPERIMENT_LIBRARY].map(|name| args.output.join(name));
    if !args.overwrite
        && let Some(existing) = outputs.iter().find(|path| path.exists())
    {
        bail!("{} exists; pass --overwrite", existing.display());
    }
    let prediction = match &args.config {
        Some(path) => {
            let config = config::parse_config_file::<config::BuildConfig>(path)
                .map_err(|error| anyhow::anyhow!("{error}"))?;
            build_library::resolve_search_prediction(PathBuf::new(), config.library.as_ref())
        }
        None => build_library::resolve_search_prediction(PathBuf::new(), None),
    };

    let mut pool = Pool::default();
    for input in args.inputs.iter().filter(|input| !input.is_file()) {
        pool.combine(read_input(input)?)?;
        info!("Pooled {}", input.display());
    }
    ensure!(!pool.runs.is_empty(), "no search results in the inputs");
    pool.warn_about_mixed_runs();
    let Pool { entries, runs } = pool;
    let ranked = pool::rank(&entries);

    std::fs::create_dir_all(&args.output)
        .with_context(|| format!("creating {}", args.output.display()))?;
    // An interrupted overwrite must not leave the old summary on new tables.
    for path in outputs.iter().filter(|path| path.exists()) {
        std::fs::remove_file(path).with_context(|| format!("removing {}", path.display()))?;
    }
    table::write_precursors(&args.output.join(PRECURSORS), &ranked)?;
    let library = library::write(
        &args.output.join(EXPERIMENT_LIBRARY),
        &ranked,
        args.library_qvalue,
        &prediction,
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
    std::fs::write(&path, serde_json::to_vec_pretty(&summary)?)
        .with_context(|| format!("writing {}", path.display()))?;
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

fn read_input(input: &Path) -> Result<Pool> {
    let summary = input.join(MERGE_SUMMARY);
    if summary.is_file() {
        let MergeSummary { runs, .. } = serde_json::from_slice(&std::fs::read(&summary)?)
            .with_context(|| summary.display().to_string())?;
        return table::read_precursors(&input.join(PRECURSORS), runs);
    }
    ensure!(
        input.join(RESULTS_PARQUET).is_file(),
        "{} holds neither a finished search nor a finished merge",
        input.display()
    );
    table::read_search(input)
}
