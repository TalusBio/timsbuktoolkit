use clap::Args;
use tims_stage::LocalPath;
use timsquery::serde::{
    FilterCounts,
    PrecursorMzRange,
    filter_mzspeclib,
};

use crate::errors::CliError;

#[derive(Args, Debug)]
pub struct FilterLibraryArgs {
    /// Input mzSpecLib text file, optionally gzipped.
    #[arg(long)]
    input: LocalPath,
    /// Output path. The input determines the compression.
    #[arg(long)]
    output: LocalPath,
    /// Inclusive precursor m/z range (LO:HI).
    #[arg(long, value_name = "LO:HI", allow_hyphen_values = true)]
    precursor_mz: PrecursorMzRange,
}

pub(crate) fn run(args: &FilterLibraryArgs) -> Result<(), CliError> {
    let counts = filter_mzspeclib(&args.input, &args.output, args.precursor_mz, |counts| {
        report("progress", counts);
    })
    .map_err(CliError::LibraryFilter)?;
    report("done", counts);
    Ok(())
}

fn report(event: &str, FilterCounts { kept, total }: FilterCounts) {
    eprintln!(
        "{}",
        serde_json::json!({ "event": event, "kept": kept, "total": total })
    );
}
