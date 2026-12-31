//! `timsseek library predict`, which predicts a library locally and writes it.
//!
//! The settings, their flags and their defaults are msspeculator's; this crate
//! says only which defaults it wants different. A flag beats the configuration
//! file, which beats a default. `[library.digest]` is for a FASTA only,
//! `[library.prediction]` for a list of peptides too.

use std::path::{
    Path,
    PathBuf,
};
use std::sync::LazyLock;

use msspeculator_inference::{
    DecoyGroup,
    Difference,
    LibraryCheck,
    LibraryFile,
    LibraryProvenance,
    LibraryRequest,
    LibrarySettings,
    MsContext,
    PrecursorMzRange,
    PredictionOptions,
    PredictionSettings,
    ProgressFn,
    ResolvedDigest,
    ResolvedPrediction,
    Source,
    check_against,
    check_library,
    stream_library,
    write_library,
};
use timsquery::models::PrecursorFilter;
use timsseek::DecoyPolicy;
use tracing::info;

use crate::build_progress::BuildProgress;
use crate::cli::{
    PredictCommand,
    PredictOutputArgs,
};
use crate::config::BuildConfig;
use crate::errors::CliError;
use crate::predicted_library::{
    self,
    PredictedLibrary,
};

/// A FASTA, and which precursors to make of it.
#[derive(Debug, Clone, PartialEq)]
pub struct Fasta {
    pub path: PathBuf,
    pub digest: ResolvedDigest,
}

impl Fasta {
    fn source(&self) -> Source<'_> {
        self.digest.fasta(&self.path)
    }
}

/// What a search predicts when it is given a FASTA.
#[derive(Debug, Clone, PartialEq)]
pub struct FastaPrediction {
    pub fasta: Fasta,
    pub settings: ResolvedPrediction,
}

/// What `library predict` predicts, and where it puts it.
#[derive(Debug, Clone, PartialEq)]
pub struct ResolvedBuild {
    pub input: BuildInput,
    pub settings: ResolvedPrediction,
    pub out: PathBuf,
    pub config_out: Option<PathBuf>,
    pub overwrite: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub enum BuildInput {
    Fasta(Fasta),
    Peptides(PathBuf),
}

impl BuildInput {
    fn path(&self) -> &Path {
        match self {
            Self::Fasta(fasta) => &fasta.path,
            Self::Peptides(path) => path,
        }
    }

    fn source(&self) -> Source<'_> {
        match self {
            Self::Fasta(fasta) => fasta.source(),
            Self::Peptides(path) => Source::Table(path),
        }
    }
}

/// Fold the command line over the configuration file's `[library]` section.
pub fn resolve_build(
    command: &PredictCommand,
    config: &BuildConfig,
) -> Result<ResolvedBuild, CliError> {
    let configured = config.library.clone().unwrap_or_default();
    let (input, settings) = match command {
        PredictCommand::Fasta(args) => {
            let chosen = args.settings.clone().or(configured);
            let FastaPrediction { fasta, settings } = resolve_fasta(args.path.clone(), chosen)?;
            (BuildInput::Fasta(fasta), settings)
        }
        PredictCommand::Peptides(args) => {
            let chosen = args.settings.clone().or(configured.prediction);
            (
                BuildInput::Peptides(args.path.clone()),
                resolve_prediction(chosen)?,
            )
        }
    };
    let output = command.output();
    Ok(ResolvedBuild {
        input,
        settings,
        out: output.out.clone(),
        config_out: sidecar_path(output),
        // No configuration counterpart: replacing a file is a decision about
        // this invocation, not about how to predict.
        overwrite: output.overwrite,
    })
}

/// The defaults that are not msspeculator's.
pub(crate) fn our_defaults() -> LibrarySettings {
    LibrarySettings {
        prediction: PredictionOptions {
            // A library built here is there to be searched, and without decoys
            // of its own it gets ±CH2 mass shifts, a far weaker null.
            decoys: Some(true),
            max_fragments: Some(12),
            ..Default::default()
        },
        ..Default::default()
    }
}

fn settings_error(error: anyhow::Error) -> CliError {
    CliError::Config {
        message: format!("library settings: {error:#}"),
    }
}

fn resolve_fasta(path: PathBuf, chosen: LibrarySettings) -> Result<FastaPrediction, CliError> {
    let LibrarySettings { digest, prediction } = chosen.or(our_defaults());
    let digest = digest.resolve().map_err(settings_error)?;
    Ok(FastaPrediction {
        fasta: Fasta { path, digest },
        settings: prediction.resolve().map_err(settings_error)?,
    })
}

pub(crate) fn resolve_prediction(
    chosen: PredictionOptions,
) -> Result<ResolvedPrediction, CliError> {
    let chosen = chosen.or(our_defaults().prediction);
    chosen.resolve().map_err(settings_error)
}

/// The prediction settings for a search that named no library, resolved from the
/// same `[library]` section a `library predict` run reads.
///
/// The decoy policy does not enter here. `decoys` decides what the library carries and the policy decides what happens to it at seal, exactly as
/// for a library on disk. Predicting them is the default, so the usual run seals
/// with real decoys and derives nothing; a `decoys = false` gets mass-shift
/// decoys under `if-missing` and none at all under `never`, which
/// `ReferenceLibrary::try_from` warns about. Reading the policy here
/// instead would override a `decoys = false` the user wrote down.
pub fn resolve_search_prediction(
    fasta: PathBuf,
    library: Option<&LibrarySettings>,
) -> Result<FastaPrediction, CliError> {
    resolve_fasta(fasta, library.cloned().unwrap_or_default())
}

/// The build a `--build-if-missing` search performs before it opens the library
/// it just wrote.
///
/// The sidecar is written here as it is for `library predict`: a library on disk
/// and no record of the settings that produced it is a library nobody can
/// reproduce, and the two routes writing the same pair of files means a library
/// is the same artifact whichever command made it.
pub(crate) fn resolve_search_build(
    out: PathBuf,
    fasta: PathBuf,
    library: Option<&LibrarySettings>,
    overwrite: bool,
) -> Result<ResolvedBuild, CliError> {
    let FastaPrediction { fasta, settings } = resolve_search_prediction(fasta, library)?;
    Ok(ResolvedBuild {
        input: BuildInput::Fasta(fasta),
        settings,
        config_out: Some(default_sidecar(&out)),
        out,
        overwrite,
    })
}

/// A build reads and writes the filesystem directly, so a remote URI is
/// rejected by name rather than reaching `File::open` and surfacing as "No such
/// file or directory".
///
/// The staging machinery a search uses is right here in this crate, so wiring it
/// through is a small change rather than an impossible one; until then the
/// limitation is stated instead of discovered.
fn reject_remote_paths(resolved: &ResolvedBuild) -> Result<(), CliError> {
    for (name, path) in [
        ("the input", resolved.input.path()),
        ("--out", &resolved.out),
    ] {
        let uri = path.to_string_lossy();
        if tims_stage::is_remote_uri(&uri) {
            return Err(CliError::Config {
                message: format!(
                    "{name} {uri} is a remote URI, and library predict reads and writes local \
                     paths only. Build locally and copy, or run a search with --speclib-uri, \
                     which does stage remote inputs."
                ),
            });
        }
    }
    Ok(())
}

/// Refuse to replace an existing library unless asked.
///
/// Checked before the model loads, so a mistyped `--out` costs a second rather
/// than the minutes a proteome takes to predict and then discard.
fn reject_existing_output(resolved: &ResolvedBuild) -> Result<(), CliError> {
    if resolved.overwrite {
        return Ok(());
    }
    let existing: Vec<_> = std::iter::once(&resolved.out)
        .chain(resolved.config_out.as_ref())
        .filter(|path| path.exists())
        .collect();
    if existing.is_empty() {
        Ok(())
    } else {
        Err(CliError::Config {
            message: format!(
                "artifact(s) already exist: {}; pass --overwrite/-O to replace them",
                existing
                    .iter()
                    .map(|path| path.display().to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        })
    }
}

/// `--config-out <path>`, `<out>.config.json` by default, `None` when
/// `--no-config-out` was given. A dedicated negative flag rather than an empty
/// string, so "skip the sidecar" cannot be confused with a path.
fn sidecar_path(args: &PredictOutputArgs) -> Option<PathBuf> {
    if args.no_config_out {
        return None;
    }
    args.config_out
        .clone()
        .or_else(|| Some(default_sidecar(&args.out)))
}

/// The sidecar that belongs to a library, named after the file rather than a
/// stem, because the suffix is what picks the format.
pub(crate) fn default_sidecar(out: &Path) -> PathBuf {
    let mut path = out.to_path_buf().into_os_string();
    path.push(".config.json");
    PathBuf::from(path)
}

/// The part of `chosen` that the acquisition fragmented.
fn fragmented_mz_range(
    chosen: Option<PrecursorMzRange>,
    acquired: PrecursorFilter,
) -> Result<Option<PrecursorMzRange>, CliError> {
    let PrecursorFilter::Within(acquired) = acquired else {
        return Ok(chosen);
    };
    let (min, max) = chosen.map_or((f64::MIN_POSITIVE, f64::INFINITY), |range| {
        (range.mz_min(), range.mz_max())
    });
    PrecursorMzRange::new(acquired.start().max(min), acquired.end().min(max))
        .map(Some)
        .map_err(|error| CliError::Config {
            message: format!("no fragmented precursor is in the library's m/z range: {error:#}"),
        })
}

/// Used for every instrument. Omitting it skips an offset the model learned.
/// Energy is normalized collision energy.
static ACQUISITION: LazyLock<MsContext> = LazyLock::new(|| MsContext::Factors {
    // The only instrument the model learned, Lumos, suits the others less.
    instrument: String::new(),
    detector: "FTMS".into(),
    fragmentation: "HCD".into(),
    energy: Some(27.0),
});

/// `source`, predicted with this project's acquisition setting.
fn library_request<'a>(
    settings: &ResolvedPrediction,
    source: Source<'a>,
    report: &'a ProgressFn<'a>,
) -> LibraryRequest<'a> {
    let request = settings.request(source);
    LibraryRequest {
        prediction: PredictionSettings {
            ms_context: Some(&*ACQUISITION),
            ..request.prediction
        },
        progress: Some(report),
        ..request
    }
}

fn differences_text(differences: &[Difference]) -> String {
    differences
        .iter()
        .map(|difference| format!("\n  {difference}"))
        .collect::<Vec<_>>()
        .join("")
}

/// Compare a file-backed search library with the prediction settings supplied
/// alongside it. Advisory: a difference is visible, but never prevents search.
fn search_library_check(
    library: &Path,
    prediction: &FastaPrediction,
) -> Result<LibraryCheck, CliError> {
    let no_progress = |_progress| {};
    // A library file is always predicted whole; only an in-memory prediction
    // is cut to an acquisition.
    let FastaPrediction { fasta, settings } = prediction;
    let request = library_request(settings, fasta.source(), &no_progress);
    check_library(library, None, &request).map_err(|error| CliError::Config {
        message: format!("checking how {} was built: {error:#}", library.display()),
    })
}

pub(crate) fn check_search_library(
    library: &Path,
    display_name: &str,
    prediction: &FastaPrediction,
) -> Result<(), CliError> {
    match search_library_check(library, prediction)? {
        LibraryCheck::Same => {
            info!("Library {display_name} was built with the supplied prediction settings")
        }
        LibraryCheck::Different(differences) => tracing::warn!(
            "Library {display_name} was built with different prediction settings:{}",
            differences_text(&differences),
        ),
        LibraryCheck::Unknown => {
            info!("Library {display_name} carries no comparable msspeculator provenance")
        }
    }
    Ok(())
}

fn report_rebuild_check(library: &Path, sidecar: Option<&Path>, provenance: &LibraryProvenance) {
    match check_against(library, sidecar, &provenance.settings) {
        LibraryCheck::Same => info!(
            "Rebuilding {}; it was built with these settings",
            library.display()
        ),
        LibraryCheck::Different(differences) => tracing::warn!(
            "Overwriting {}, which was built with different settings:{}",
            library.display(),
            differences_text(&differences),
        ),
        LibraryCheck::Unknown => tracing::warn!(
            "Overwriting {}, which carries no comparable msspeculator provenance",
            library.display()
        ),
    }
}

/// Predict a library straight into the arena a search scores, writing nothing.
///
/// As [`run`] predicts it, but only the precursors `precursor` admits.
pub(crate) fn predict_in_memory(
    prediction: &FastaPrediction,
    decoys: DecoyPolicy,
    precursor: PrecursorFilter,
) -> Result<PredictedLibrary, CliError> {
    info!(
        "Predicting a library from {} with {}",
        prediction.fasta.path.display(),
        prediction.settings.model.spec()
    );
    // Held in a binding: the callback borrows it, so a temporary would be
    // dropped before `stream_library` is called.
    let progress = BuildProgress::new();
    let report = progress.callback();
    let (handle, sink) = predicted_library::sink(decoys, precursor);
    let mut fasta = prediction.fasta.clone();
    let mz_range = &mut fasta.digest.precursors.mz_range;
    *mz_range = fragmented_mz_range(*mz_range, precursor)?;
    let request = library_request(&prediction.settings, fasta.source(), &report);
    let stats = stream_library(&request, sink).map_err(|e| CliError::LibraryBuild {
        message: format!("predicting from {}: {e:#}", fasta.path.display()),
    })?;
    // Before anything else writes: an open bar is a line the next line out would
    // land on the end of.
    progress.finish();

    // The digestion counts exist nowhere else on this path -- there is no
    // sidecar and no library file to inspect afterwards.
    info!(
        "{} proteins -> {} peptides -> {} precursors ({} decoys) -> {} fragments",
        stats.proteins, stats.peptides, stats.precursors, stats.decoys, stats.fragments,
    );
    if let Some(range) = fasta.digest.precursors.mz_range {
        info!(
            "{} precursors outside {:.3}-{:.3} m/z were never predicted",
            stats.precursors_outside_mz_range,
            range.mz_min(),
            range.mz_max(),
        );
    }
    info!("Finalizing predicted library");
    handle.into_library(&stats)
}

/// Predict a library and write it, with no network and no server.
pub fn run(resolved: &ResolvedBuild) -> Result<(), CliError> {
    reject_remote_paths(resolved)?;
    reject_existing_output(resolved)?;
    info!(
        "Predicting a library from {} with {}",
        resolved.input.path().display(),
        resolved.settings.model.spec()
    );
    // Held in a binding: the callback borrows it, so a temporary would be
    // dropped before `write_library` is called.
    let progress = BuildProgress::new();
    let report = progress.callback();
    let pending_out = pending_path(&resolved.out);
    let pending_config = resolved.config_out.as_deref().map(pending_path);
    let mut cleanup = PendingArtifacts::new(
        std::iter::once(pending_out.clone())
            .chain(pending_config.iter().cloned())
            .collect(),
    );
    let report_rebuild = |provenance: &LibraryProvenance| {
        if resolved.out.exists()
            || resolved
                .config_out
                .as_ref()
                .is_some_and(|path| path.exists())
        {
            report_rebuild_check(&resolved.out, resolved.config_out.as_deref(), provenance);
        }
    };
    let stats = write_library(
        &library_request(&resolved.settings, resolved.input.source(), &report),
        &LibraryFile {
            out: &pending_out,
            config_out: pending_config.as_deref(),
            before_writing: Some(&report_rebuild),
        },
    )
    .map_err(|e| CliError::LibraryBuild {
        message: format!("{}: {e:#}", resolved.out.display()),
    })?;
    // Before anything else writes: an open bar is a line the summary below
    // would land on the end of.
    progress.finish();

    if let Some(path) = pending_config.as_deref() {
        rewrite_sidecar_output(path, &resolved.out)?;
    }
    let mut artifacts = vec![(pending_out.as_path(), resolved.out.as_path())];
    if let (Some(pending), Some(final_path)) =
        (pending_config.as_deref(), resolved.config_out.as_deref())
    {
        artifacts.push((pending, final_path));
    }
    publish_artifacts(&artifacts, resolved.overwrite)?;
    cleanup.disarm();

    println!(
        "{} proteins -> {} peptides -> {} precursors ({} decoys) -> {} fragments -> {}",
        stats.proteins,
        stats.peptides,
        stats.precursors,
        stats.decoys,
        stats.fragments,
        resolved.out.display()
    );
    Ok(())
}

/// Predict exactly `peptides`, plus the decoys `settings` asks for.
pub(crate) fn predict_peptides(
    peptides: &[DecoyGroup<'_>],
    settings: &ResolvedPrediction,
) -> Result<PredictedLibrary, CliError> {
    let progress = BuildProgress::new();
    let report = progress.callback();
    let (handle, sink) = predicted_library::sink(DecoyPolicy::Never, PrecursorFilter::Unrestricted);
    let request = library_request(settings, Source::Peptides(peptides), &report);
    let stats = stream_library(&request, sink).map_err(|error| CliError::LibraryBuild {
        message: format!("{error:#}"),
    })?;
    progress.finish();
    handle.into_library(&stats)
}

/// The lengths and charges the model takes.
pub(crate) fn model_limits(
    settings: &ResolvedPrediction,
) -> Result<msspeculator_core::artifact::Config, CliError> {
    let model = msspeculator_core::load_source(settings.model.clone()).map_err(|error| {
        CliError::LibraryBuild {
            message: format!("{error:#}"),
        }
    })?;
    Ok(model.artifact.meta.config)
}

fn pending_path(final_path: &Path) -> PathBuf {
    use std::sync::atomic::{
        AtomicU64,
        Ordering,
    };
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let name = final_path.file_name().unwrap_or_default().to_string_lossy();
    final_path.with_file_name(format!(
        ".timsseek-{}-{}-{name}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed),
    ))
}

/// Remove unpublished artifacts on every error path.
struct PendingArtifacts(Vec<PathBuf>);

impl PendingArtifacts {
    fn new(paths: Vec<PathBuf>) -> Self {
        Self(paths)
    }

    fn disarm(&mut self) {
        self.0.clear();
    }
}

impl Drop for PendingArtifacts {
    fn drop(&mut self) {
        for path in self.0.drain(..) {
            let _ = std::fs::remove_file(path);
        }
    }
}

/// Publish all generated files together. Existing artifacts are first moved to
/// same-directory backups, so any failed rename restores the previous pair.
fn publish_artifacts(artifacts: &[(&Path, &Path)], overwrite: bool) -> Result<(), CliError> {
    if !overwrite && let Some((_, path)) = artifacts.iter().find(|(_, path)| path.exists()) {
        return Err(CliError::Config {
            message: format!(
                "{} appeared while the library was building; refusing to overwrite it",
                path.display()
            ),
        });
    }

    let mut backups: Vec<(PathBuf, PathBuf)> = Vec::new();
    if overwrite {
        for (_, final_path) in artifacts {
            if final_path.exists() {
                let backup = pending_path(final_path);
                if let Err(error) = std::fs::rename(final_path, &backup) {
                    restore_backups(&backups);
                    return Err(io_error(final_path, error));
                }
                backups.push((final_path.to_path_buf(), backup));
            }
        }
    }

    let mut published: Vec<PathBuf> = Vec::new();
    for (pending, final_path) in artifacts {
        if let Err(error) = std::fs::rename(pending, final_path) {
            for path in published.iter().rev() {
                let _ = std::fs::remove_file(path);
            }
            restore_backups(&backups);
            return Err(io_error(final_path, error));
        }
        published.push(final_path.to_path_buf());
    }
    for (_, backup) in backups {
        if let Err(error) = std::fs::remove_file(&backup) {
            tracing::warn!(
                "failed to remove replaced-artifact backup {}: {error}",
                backup.display()
            );
        }
    }
    Ok(())
}

fn restore_backups(backups: &[(PathBuf, PathBuf)]) {
    for (final_path, backup) in backups.iter().rev() {
        let _ = std::fs::rename(backup, final_path);
    }
}

fn io_error(path: &Path, error: std::io::Error) -> CliError {
    CliError::Io {
        message: error.to_string(),
        path: Some(path.display().to_string()),
    }
}

fn rewrite_sidecar_output(path: &Path, final_out: &Path) -> Result<(), CliError> {
    let bytes = std::fs::read(path).map_err(|e| CliError::Io {
        message: e.to_string(),
        path: Some(path.display().to_string()),
    })?;
    let mut sidecar: serde_json::Value =
        serde_json::from_slice(&bytes).map_err(|e| CliError::LibraryBuild {
            message: format!("invalid generated sidecar {}: {e}", path.display()),
        })?;
    if let Some(output) = sidecar
        .get_mut("output")
        .and_then(serde_json::Value::as_object_mut)
    {
        output.insert(
            "path".to_string(),
            serde_json::Value::String(final_out.display().to_string()),
        );
    }
    let bytes = serde_json::to_vec_pretty(&sidecar).map_err(|e| CliError::LibraryBuild {
        message: format!("serializing generated sidecar {}: {e}", path.display()),
    })?;
    std::fs::write(path, bytes).map_err(|e| CliError::Io {
        message: e.to_string(),
        path: Some(path.display().to_string()),
    })
}

#[cfg(test)]
mod tests {
    use msspeculator_inference::{
        Decoys,
        ModelSource,
    };

    use super::*;
    use clap::Parser;

    fn args(argv: &[&str]) -> PredictCommand {
        #[derive(Parser)]
        struct Wrapper {
            #[command(subcommand)]
            command: PredictCommand,
        }
        Wrapper::parse_from(
            [
                "predict",
                "fasta",
                "p.fasta",
                "--out",
                "lib.mzspeclib.txt.gz",
            ]
            .into_iter()
            .chain(argv.iter().copied()),
        )
        .command
    }

    /// A library-only configuration file, with no search sections at all. That
    /// it parses is half of what these tests cover.
    fn build_config(toml: &str) -> BuildConfig {
        toml::from_str(toml).expect("a library-only configuration must parse")
    }

    fn settings(argv: &[&str], config: &BuildConfig) -> (ResolvedDigest, ResolvedPrediction) {
        let resolved = resolve_build(&args(argv), config).unwrap();
        let BuildInput::Fasta(fasta) = resolved.input else {
            panic!("not a FASTA");
        };
        (fasta.digest, resolved.settings)
    }

    fn tiny_without_decoys() -> FastaPrediction {
        let fasta = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/test_data/tiny.fasta");
        resolve_search_prediction(fasta, Some(&with_decoys(false))).unwrap()
    }

    fn with_decoys(decoys: bool) -> LibrarySettings {
        LibrarySettings {
            prediction: PredictionOptions {
                decoys: Some(decoys),
                ..Default::default()
            },
            ..Default::default()
        }
    }

    /// As literals, so that a new msspeculator cannot change them unseen.
    #[test]
    fn an_absent_setting_uses_prediction_defaults() {
        let defaults = settings(&[], &BuildConfig::default());
        let written_out = build_config(
            r#"
[library.digest]
missed_cleavages = 2
min_length = 7
max_length = 30
min_charge = 2
max_charge = 4
fixed_mods = ["C[UNIMOD:4]"]
variable_mods = ["M[UNIMOD:35]"]
max_variable_mods = 1

[library.prediction]
model = "builtin:small-v0"
min_intensity = 0.01
max_fragments = 12
decoys = true
decoy_method = "pseudo-reverse"
"#,
        );
        assert_eq!(written_out.library, Some(our_defaults().filled()));
        assert_eq!(settings(&[], &written_out), defaults);
    }

    #[test]
    fn prediction_streams_directly_into_a_search_library() {
        let prediction = tiny_without_decoys();

        let predicted = predict_in_memory(
            &prediction,
            DecoyPolicy::IfMissing,
            PrecursorFilter::Unrestricted,
        )
        .expect("builtin model predicts directly into the arena");
        assert!(!predicted.library.is_empty());
        assert!(
            predicted.library.geometry().rows().all(|row| predicted
                .library
                .geometry()
                .frag_range(row)
                .len()
                <= 12)
        );
        assert!(predicted.provenance.to_json().is_object());

        let dir = tempfile::tempdir().unwrap();
        let library = dir.path().join("library.tsv");
        std::fs::write(&library, "PrecursorMz\tProductMz\n100.0\t200.0\n").unwrap();
        std::fs::write(
            default_sidecar(&library),
            serde_json::to_vec(&predicted.provenance.to_json()).unwrap(),
        )
        .unwrap();
        assert_eq!(
            search_library_check(&library, &prediction).unwrap(),
            LibraryCheck::Same
        );

        let mut changed = prediction;
        changed.settings.max_fragments = Some(3);
        let LibraryCheck::Different(differences) =
            search_library_check(&library, &changed).unwrap()
        else {
            panic!("changed prediction settings must be reported");
        };
        assert_eq!(
            differences
                .iter()
                .map(|difference| difference.key.as_str())
                .collect::<Vec<_>>(),
            ["fragments.max_fragments"]
        );
    }

    /// A search's precursor filter reaches msspeculator, so only precursors
    /// inside it are predicted, and the arena records which filter that was.
    #[test]
    fn prediction_keeps_only_precursors_inside_the_filter() {
        let prediction = tiny_without_decoys();
        let full = predict_in_memory(
            &prediction,
            DecoyPolicy::Never,
            PrecursorFilter::Unrestricted,
        )
        .unwrap();
        let geom = full.library.geometry();
        let mut mzs: Vec<f64> = geom.rows().map(|row| geom.precursor_mz(row)).collect();
        mzs.sort_by(f64::total_cmp);
        let range = timsquery::utils::TupleRange::try_new(mzs[0], mzs[mzs.len() / 2]).unwrap();
        let filter = PrecursorFilter::Within(range);

        let filtered = predict_in_memory(&prediction, DecoyPolicy::Never, filter).unwrap();

        let kept = filtered.library.geometry();
        assert!(kept.n_rows() > 0 && kept.n_rows() < geom.n_rows());
        assert!(kept.rows().all(|row| filter.admits(kept.precursor_mz(row))));
        assert_eq!(filtered.library.scope().filter, filter);
        assert!(
            filtered.provenance.to_json()["digestion"]["precursor_mz_range"].is_object(),
            "the provenance records the range"
        );

        let mut narrower = prediction;
        narrower.fasta.digest.precursors.mz_range =
            Some(PrecursorMzRange::new(mzs[1], 2e4).unwrap());
        let both = predict_in_memory(&narrower, DecoyPolicy::Never, filter).unwrap();
        assert_eq!(both.library.geometry().n_rows(), kept.n_rows() - 1);
    }

    /// One file serves the build and the searches that read what it built, so a
    /// configuration carrying search sections has to be accepted here and its
    /// search half ignored.
    #[test]
    fn search_sections_are_ignored_rather_than_rejected() {
        let config = build_config(
            r#"
[input]
type = "speclib"
uri = "lib.mzspeclib.txt.gz"

[analysis]
chunk_size = 20000

[library.digest]
missed_cleavages = 3
"#,
        );
        assert_eq!(settings(&[], &config).0.digestion.missed_cleavages, 3);
    }

    /// Unknown *top-level* keys are tolerated, but a typo inside `[library]` is
    /// still an error -- that is the half worth keeping strict.
    #[test]
    fn a_typo_inside_the_library_section_is_rejected() {
        // The second is where a setting was before the section was split.
        for wrong in [
            "[library.digest]\nmissed_cleavges = 3",
            "[library]\nmissed_cleavages = 3",
        ] {
            let error = toml::from_str::<BuildConfig>(wrong).expect_err("not silently ignored");
            assert!(error.to_string().contains("unknown field"), "{error}");
        }
    }

    #[test]
    fn a_flag_beats_the_configuration_which_beats_the_default() {
        let config = build_config(
            r#"
[library.digest]
missed_cleavages = 3

[library.prediction]
max_fragments = 6
model = "from-config.safetensors"
"#,
        );
        let (digest, resolved) = settings(
            &["--missed-cleavages", "1", "--model", "flag", "--no-decoys"],
            &config,
        );
        assert_eq!(digest.digestion.missed_cleavages, 1);
        assert_eq!(resolved.model, ModelSource::File("flag".into()));
        assert_eq!(resolved.decoys, Decoys::None);
        assert_eq!(resolved.max_fragments, Some(6));
    }

    /// The suffix decides the format, so the sidecar is named after the file
    /// rather than after a stem the suffix rules would have to agree with.
    #[test]
    fn the_sidecar_is_named_after_the_library() {
        let resolved = resolve_build(&args(&[]), &BuildConfig::default()).unwrap();
        assert_eq!(
            resolved.config_out.as_deref(),
            Some(std::path::Path::new("lib.mzspeclib.txt.gz.config.json"))
        );
    }

    #[test]
    fn no_config_out_skips_the_sidecar() {
        let resolved = resolve_build(&args(&["--no-config-out"]), &BuildConfig::default()).unwrap();
        assert_eq!(resolved.config_out, None);
    }

    /// `ResolvedBuild` for the guards, which read only the two paths.
    fn paths(input: &str, out: &str) -> ResolvedBuild {
        let mut resolved = resolve_build(&args(&[]), &BuildConfig::default()).unwrap();
        resolved.input = BuildInput::Peptides(PathBuf::from(input));
        resolved.out = PathBuf::from(out);
        resolved
    }

    /// A remote URI is named, not left to surface as a missing file. A search
    /// stages these; a build does not.
    #[test]
    fn a_remote_path_is_rejected_by_name() {
        for (flag, resolved) in [
            ("the input", paths("s3://bkt/p.fasta", "lib.mzspeclib.txt")),
            ("--out", paths("p.fasta", "s3://bkt/lib.mzspeclib.txt")),
        ] {
            let err = reject_remote_paths(&resolved).expect_err("a remote URI must be rejected");
            let msg = err.to_string();
            assert!(msg.contains("remote URI"), "{flag}: {msg}");
            assert!(msg.contains(flag), "names the flag: {msg}");
        }
    }

    /// Predicting a proteome takes minutes, so replacing one by accident costs
    /// the old library and the wait to rebuild it.
    #[test]
    fn an_existing_library_is_not_replaced_without_asking() {
        let dir = tempfile::tempdir().expect("tempdir");
        let out = dir.path().join("lib.mzspeclib.txt.gz");
        std::fs::write(&out, b"existing").expect("write fixture");

        let mut resolved = paths("p.fasta", &out.to_string_lossy());
        let err = reject_existing_output(&resolved)
            .expect_err("an existing library must not be clobbered");
        assert!(err.to_string().contains("--overwrite"), "{err}");

        resolved.overwrite = true;
        assert!(reject_existing_output(&resolved).is_ok());

        // A path that does not exist needs no flag.
        let fresh = paths(
            "p.fasta",
            &dir.path().join("new.mzspeclib.txt.gz").to_string_lossy(),
        );
        assert!(reject_existing_output(&fresh).is_ok());
    }

    #[test]
    fn an_existing_sidecar_is_not_replaced_without_asking() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("lib.mzspeclib.txt.gz");
        let sidecar = default_sidecar(&out);
        std::fs::write(&sidecar, b"existing").unwrap();
        let mut resolved = paths("p.fasta", &out.to_string_lossy());
        resolved.config_out = Some(sidecar);

        assert!(reject_existing_output(&resolved).is_err());
        resolved.overwrite = true;
        assert!(reject_existing_output(&resolved).is_ok());
    }

    #[test]
    fn publishing_one_failed_artifact_restores_the_previous_pair() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("library");
        let sidecar = dir.path().join("sidecar");
        let pending_out = dir.path().join("pending-library");
        let missing_pending_sidecar = dir.path().join("missing-pending-sidecar");
        std::fs::write(&out, b"old library").unwrap();
        std::fs::write(&sidecar, b"old sidecar").unwrap();
        std::fs::write(&pending_out, b"new library").unwrap();

        assert!(
            publish_artifacts(
                &[(&pending_out, &out), (&missing_pending_sidecar, &sidecar),],
                true,
            )
            .is_err()
        );
        assert_eq!(std::fs::read(out).unwrap(), b"old library");
        assert_eq!(std::fs::read(sidecar).unwrap(), b"old sidecar");
    }

    /// A library a search built and one `library predict` wrote are the same pair
    /// of files, produced from the same settings.
    #[test]
    fn a_search_that_builds_a_library_writes_what_library_predict_would() {
        let built = resolve_build(&args(&[]), &BuildConfig::default()).unwrap();
        let searched =
            resolve_search_build(built.out.clone(), "p.fasta".into(), None, false).unwrap();
        assert_eq!(searched, built);
    }

    /// What a predicted library carries is `decoys` and nothing else.
    /// Reading the policy here as well would mean a search predicted a different
    /// library than the `library predict` run it is supposed to match, and would
    /// override a `decoys = false` the user wrote down.
    #[test]
    fn the_decoy_policy_does_not_change_what_a_prediction_generates() {
        for configured in [false, true] {
            let library = with_decoys(configured);
            let prediction = resolve_search_prediction("p.fasta".into(), Some(&library)).unwrap();
            assert_eq!(prediction.settings.decoys != Decoys::None, configured);
        }
    }

    /// A search flag under `library predict` is an error, not an argument that is
    /// accepted and then ignored.
    #[test]
    fn a_search_flag_is_not_accepted_by_library_predict() {
        use crate::cli::Cli;
        let err = Cli::try_parse_from([
            "timsseek",
            "library",
            "predict",
            "fasta",
            "--raw-inputs",
            "a.d",
        ])
        .expect_err("--raw-inputs is a search flag");
        assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument);
    }
}
