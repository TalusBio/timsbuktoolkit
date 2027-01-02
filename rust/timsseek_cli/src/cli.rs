use clap::{
    Parser,
    ValueEnum,
};
use msspeculator_inference::{
    LibrarySettings,
    PredictionOptions,
};
use tims_stage::{
    LocalPath,
    Location,
    NamedRun,
};
use timsseek::ml::RescoreModel;
use timsseek::{
    DecoyPolicy,
    UnannotatedPeaks,
};

/// Clap mirror of [`timsseek::ml::RescoreModel`]: `ValueEnum` is a foreign
/// trait, so it cannot be implemented for the lib-owned type from this crate.
///
/// `rename_all` matches `RescoreModel`'s serde spelling so model names are
/// identical on the command line and in configuration files.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
#[clap(rename_all = "snake_case")]
pub enum CliRescoreModel {
    Gbm,
    Lda,
    Hybrid,
    Mlp,
}

impl From<CliRescoreModel> for RescoreModel {
    fn from(v: CliRescoreModel) -> Self {
        match v {
            CliRescoreModel::Gbm => RescoreModel::Gbm,
            CliRescoreModel::Lda => RescoreModel::Lda,
            CliRescoreModel::Hybrid => RescoreModel::Hybrid,
            CliRescoreModel::Mlp => RescoreModel::Mlp,
        }
    }
}

#[cfg(test)]
impl From<RescoreModel> for CliRescoreModel {
    fn from(v: RescoreModel) -> Self {
        match v {
            RescoreModel::Gbm => CliRescoreModel::Gbm,
            RescoreModel::Lda => CliRescoreModel::Lda,
            RescoreModel::Hybrid => CliRescoreModel::Hybrid,
            RescoreModel::Mlp => CliRescoreModel::Mlp,
        }
    }
}

#[derive(Parser, Debug)]
#[command(name = "timsseek", author, about, long_about = None)]
#[command(version = env!("TIMSSEEK_DISPLAY_VERSION"))]
#[command(before_help = concat!("timsseek ", env!("TIMSSEEK_DISPLAY_VERSION")))]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(clap::Subcommand, Debug)]
pub enum Command {
    /// Search raw files with a spectral library.
    Search(Box<SearchArgs>),
    /// Pool finished searches: experiment q-values, and a library to search
    /// the same files again with.
    Merge(crate::merge::MergeArgs),
    /// Make a spectral library.
    #[command(subcommand)]
    Library(LibraryCommand),
}

#[derive(clap::Subcommand, Debug)]
pub enum LibraryCommand {
    /// Predict a library and write it.
    #[command(subcommand)]
    Predict(PredictCommand),
    /// Keep the spectra of an mzSpecLib library in a precursor m/z range.
    Filter(crate::filter_library::FilterLibraryArgs),
}

#[derive(clap::Args, Debug)]
pub struct SearchArgs {
    /// Path to the log file.
    /// Defaults to {output_dir}/timsseek.log.
    /// Use "-" to send logs to stderr instead of a file.
    #[arg(long, value_name = "PATH")]
    pub log_path: Option<LocalPath>,

    /// Log level for the log file (default: info)
    #[arg(long, value_name = "LEVEL", default_value = "info")]
    pub log_level: String,

    /// Path to the configuration file, TOML or JSON (sniffed by extension). Optional; defaults are used if omitted. Use `--write-default-config` to scaffold one.
    #[arg(short, long)]
    pub config: Option<LocalPath>,

    /// Path to the .d file(s) (will over-write the config file)
    /// Can be specified multiple times for batch processing.
    /// `NAME::URI` names the run and its output folder; the default is the file's name.
    #[arg(long = "raw-inputs", value_name = "[NAME::]URI")]
    pub raw_inputs: Option<Vec<NamedRun>>,

    /// Path to the speclib file (will over-write the config file)
    #[arg(long = "speclib-uri")]
    pub speclib_uri: Option<Location>,

    /// URI of a calibration library (optional).
    /// If provided, Phase 1 prescore uses this library for calibrant selection,
    /// while Phase 3 scoring uses the main speclib.
    /// If not provided, the main speclib is used for both phases.
    /// Accepts local paths or s3:// URIs.
    #[arg(long, value_name = "URI")]
    pub calib_lib: Option<Location>,

    /// Sequence database for this run, overriding `[sequences]` in the
    /// configuration file. Local paths only.
    ///
    /// Independent of `--speclib-uri`: without a library this predicts one;
    /// with a library it compares the recorded build provenance against the
    /// requested prediction settings and warns on differences.
    #[arg(long, value_name = "PATH")]
    pub fasta: Option<LocalPath>,

    /// Predict the library named by `--speclib-uri` when it is not there yet,
    /// write it, and search it. With no library named, it is written to
    /// `<output>/<FASTA stem>.mzspeclib.txt.gz`. Requires `--fasta`.
    ///
    /// A library that is already there is opened and the flag does nothing, so
    /// a script can carry it every run and pay for the prediction once.
    ///
    /// No configuration counterpart, for the reason `--overwrite` has none:
    /// whether to spend minutes predicting a library is a decision about this
    /// invocation rather than about how to search.
    #[arg(long)]
    pub build_if_missing: bool,

    /// Path to the output directory
    #[arg(long = "output-uri", short = 'o')]
    pub output_uri: Option<Location>,

    /// Overwrite existing output directory if it exists
    #[arg(short = 'O', long)]
    pub overwrite: bool,

    /// Maximum q-value for output. Only results at or below this
    /// threshold are written to the Parquet file.
    /// Default: 0.5
    #[arg(long, default_value = "0.5")]
    pub max_qvalue: f32,

    /// Decoy generation strategy
    /// Options: if-missing (default), force, never
    /// - if-missing: Generate mass-shift decoys only if library has none
    /// - force: Drop library decoys and regenerate mass-shift decoys
    /// - never: Use library as-is without decoy generation
    #[arg(long, value_name = "STRATEGY")]
    pub decoy_strategy: Option<DecoyPolicy>,

    /// What to do with a library peak that carries no annotation.
    /// Options: keep (default), skip, fail, keep-all
    /// - keep: store it at the m/z the file measured, under a `?N` label
    /// - skip: drop it, leaving the entry only its annotated peaks
    /// - fail: refuse the library at the first one
    /// - keep-all: store every peak that way, annotated or not
    ///
    /// Read only for a library that annotates nothing at all, keep-all aside:
    /// a peak with no annotation beside peaks that have one is mzPAF's `?`,
    /// which is the writer calling it noise.
    #[arg(long, value_name = "POLICY")]
    pub unannotated_peaks: Option<UnannotatedPeaks>,

    /// Rescore model; overrides the config file.
    #[arg(long, value_enum)]
    pub rescore_model: Option<CliRescoreModel>,

    /// Salt XORed into every rescorer seed (fold shuffle, GBM sampling, MLP
    /// init); overrides the config file. 0, the default, keeps the compiled
    /// seeds. Rerun one build under a few salts to measure seed-to-seed noise.
    #[arg(long, value_name = "SALT")]
    pub rescore_seed_salt: Option<u64>,

    /// Print the default TOML configuration to stdout and exit.
    #[arg(long, conflicts_with = "write_default_config")]
    pub print_default_config: bool,

    /// Write the default TOML configuration to the given path and exit.
    #[arg(long, value_name = "PATH")]
    pub write_default_config: Option<LocalPath>,

    /// Skip writing the post-rescore sidecars (results.feature_stats.tsv and
    /// results.feature_importance.tsv).
    #[arg(long)]
    pub no_feature_stats: bool,

    /// Disable writing each run's confident targets as a library to search with
    /// (empirical.mzspeclib.txt.gz): b/y ions and their water and ammonia losses
    /// as measured, observed mobility, and RT on the searched library's axis.
    #[arg(long)]
    pub no_empirical_library: bool,
}

// No acquisition or chromatography context: every prediction here uses one.
#[derive(clap::Subcommand, Debug)]
pub enum PredictCommand {
    /// Digest a FASTA and predict its peptides.
    Fasta(Box<PredictFastaArgs>),
    /// Predict exactly the peptides and charges of a TSV.
    Peptides(Box<PredictPeptidesArgs>),
}

impl PredictCommand {
    pub fn output(&self) -> &PredictOutputArgs {
        match self {
            Self::Fasta(args) => &args.output,
            Self::Peptides(args) => &args.output,
        }
    }
}

#[derive(clap::Args, Debug)]
#[command(mut_args(|arg| crate::build_library::our_defaults().show_default(arg)))]
pub struct PredictFastaArgs {
    /// FASTA to digest.
    #[arg(value_name = "PATH")]
    pub path: LocalPath,
    #[command(flatten)]
    pub settings: LibrarySettings,
    #[command(flatten)]
    pub output: PredictOutputArgs,
}

#[derive(clap::Args, Debug)]
#[command(mut_args(|arg| crate::build_library::our_defaults().show_default(arg)))]
pub struct PredictPeptidesArgs {
    /// TSV with columns `proforma`, which includes the charge
    /// (`PEPC[UNIMOD:4]IDEK/2`), and `protein_ids`; optionally `decoy` and
    /// `decoy_group`.
    #[arg(value_name = "PATH")]
    pub path: LocalPath,
    #[command(flatten)]
    pub settings: PredictionOptions,
    #[command(flatten)]
    pub output: PredictOutputArgs,
}

#[derive(clap::Args, Debug)]
pub struct PredictOutputArgs {
    /// Where to write the library. The suffix picks the format:
    /// `.mzspeclib.txt` writes mzSpecLib, anything else writes DIA-NN TSV, and
    /// a trailing `.gz` compresses either. `.mzspeclib.txt.gz` is the
    /// recommended spelling. Peptide TSV input requires mzSpecLib output.
    #[arg(long, short = 'o', value_name = "PATH")]
    pub out: LocalPath,

    /// Path to the configuration file, TOML or JSON. Its `[library]` section
    /// supplies anything not given as a flag.
    #[arg(long, short = 'c', value_name = "PATH")]
    pub config: Option<LocalPath>,

    /// Replace the library if it already exists.
    ///
    /// Predicting a proteome takes minutes, so overwriting one by accident is
    /// expensive in both directions: the old library is gone and the new one
    /// costs the same wait again.
    #[arg(short = 'O', long)]
    pub overwrite: bool,

    /// Where to write the resolved-configuration sidecar. Defaults to
    /// `<out>.config.json`.
    #[arg(long, value_name = "PATH", conflicts_with = "no_config_out")]
    pub config_out: Option<LocalPath>,
    /// Skip the resolved-configuration sidecar.
    #[arg(long)]
    pub no_config_out: bool,
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `--version` and the `--help` header name the commit the binary was built
    /// from, the same one `summary.json` records.
    #[test]
    fn version_and_help_name_the_build_commit() {
        use clap::CommandFactory;
        let mut command = Cli::command();
        let version = command.get_version().expect("version is set").to_owned();
        assert!(version.starts_with(env!("CARGO_PKG_VERSION")), "{version}");
        if let Some(sha) = option_env!("TIMSSEEK_GIT_SHA") {
            assert!(version.contains(sha), "{version} lacks {sha}");
        }
        let help = command.render_help().to_string();
        assert!(help.starts_with(&format!("timsseek {version}")), "{help}");
    }
}
