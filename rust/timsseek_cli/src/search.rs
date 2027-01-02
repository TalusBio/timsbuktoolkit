//! The search command: validate, stage, and search each raw
//! input, writing one subdirectory per sample plus the run-level artifacts.

use tims_stage::{
    Location,
    NamedRun,
    StagingBackend,
};
use timscentroid::MobilityAxis;
use timsquery::models::PrecursorFilter;
use timsquery::utils::TupleRange;
use timsquery::{
    IndexedTimstofPeaks,
    load_index,
    load_resolved,
};
use timsseek::data_sources::reference_library::ReferenceLibrary;
use timsseek::scoring::Scorer;
use timsseek::scoring::timings::TimedStep;
use tracing::{
    error,
    info,
    info_span,
};

use crate::cli::SearchArgs;
use crate::config::{
    self,
    Config,
    load_config,
};
use crate::logging::init_tracing;
use crate::output_sink::OutputSink;
use crate::processing::precursor_trace::TraceSelection;
use crate::run_inputs::{
    LibrarySource,
    ResolvedInputs,
    resolve_run_inputs,
};
use crate::run_summary::{
    Acquisition,
    LibraryProvenance,
    RunInput,
};
use crate::{
    artifacts,
    build_library,
    errors,
    library_filter,
    run_summary,
};

/// A library that is not there, and the two ways out of it: point at one that
/// exists, or ask for it to be predicted.
///
/// Naming the flag here is what keeps a run from being a guessing game -- the
/// alternative is a bare "does not exist" and a second failed run to find out
/// there was a way to fix it.
fn missing_library_error(library: &Location) -> errors::CliError {
    errors::CliError::Io {
        message: "Speclib file does not exist; pass --build-if-missing with --fasta to predict it \
                 and write it there"
            .to_string(),
        path: Some(library.to_string()),
    }
}

/// The sequence database a run predicts from, probed here rather than left to
/// msspeculator, which opens the FASTA after the model has loaded.
fn validate_fasta(fasta: &std::path::Path) -> std::result::Result<(), errors::CliError> {
    if !fasta.exists() {
        return Err(errors::CliError::Io {
            message: "Sequence database does not exist".to_string(),
            path: Some(fasta.to_string_lossy().to_string()),
        });
    }
    Ok(())
}

/// Probe the filesystem for everything the run is about to touch, so a missing
/// input or a colliding artifact fails before the heavy analysis rather than
/// after it. Every value it reads was resolved by [`resolve_run_inputs`].
fn validate_inputs(resolved: &ResolvedInputs) -> std::result::Result<(), errors::CliError> {
    info!("Validating inputs and outputs before processing...");

    let ResolvedInputs {
        raw_inputs,
        library,
        calib_lib,
        output,
        overwrite,
    } = resolved;

    match library {
        LibrarySource::File(library) => {
            if is_missing_locally(library) {
                return Err(missing_library_error(library));
            }
            info!("✓ Speclib: {library}");
        }
        LibrarySource::Fasta(fasta) => {
            validate_fasta(fasta)?;
            info!("✓ FASTA to predict a library from: {}", fasta.display());
        }
        LibrarySource::Build { out, fasta } => {
            validate_fasta(fasta)?;
            info!(
                "✓ FASTA to build {} from: {}",
                out.display(),
                fasta.display()
            );
        }
    }

    if let Some(library) = calib_lib {
        if is_missing_locally(library) {
            return Err(errors::CliError::Io {
                message: "Calibration library file does not exist".to_string(),
                path: Some(library.to_string()),
            });
        }
        info!("✓ Calibration library: {library}");
    }

    for NamedRun { location, .. } in raw_inputs {
        if is_missing_locally(location) {
            return Err(errors::CliError::Io {
                message: "Raw file does not exist".to_string(),
                path: Some(location.to_string()),
            });
        }
    }
    info!("✓ All {} raw input(s) validated", raw_inputs.len());

    // Remote outputs skip the writability probe -- the upload is the write test.
    if let Location::Local(output_dir_path) = output {
        match std::fs::create_dir_all(output_dir_path) {
            Ok(_) => {
                info!("✓ Output directory ready");
            }
            Err(e) => {
                return Err(errors::CliError::Io {
                    message: format!("Failed to create output directory: {}", e),
                    path: Some(output.to_string()),
                });
            }
        };

        let test_file = output_dir_path.join(".write_test");
        match std::fs::write(&test_file, "test") {
            Ok(_) => {
                let _ = std::fs::remove_file(&test_file);
                info!("✓ Output directory is writable");
            }
            Err(e) => {
                return Err(errors::CliError::Io {
                    message: format!("Output directory is not writable: {}", e),
                    path: Some(output.to_string()),
                });
            }
        }
    }

    // Probe every artifact up-front so a collision fails before the heavy
    // analysis rather than after it.
    if !overwrite {
        let built_library = match library {
            LibrarySource::Build { out, .. } => Some(out),
            LibrarySource::File(_) | LibrarySource::Fasta(_) => None,
        };
        let collisions = artifacts::probe_collisions(output, raw_inputs, built_library)?;
        if !collisions.is_empty() {
            let list = collisions
                .iter()
                .take(8)
                .map(|s| format!("  - {s}"))
                .collect::<Vec<_>>()
                .join("\n");
            let more = if collisions.len() > 8 {
                format!("\n  ... and {} more", collisions.len() - 8)
            } else {
                String::new()
            };
            return Err(errors::CliError::Config {
                message: format!(
                    "{} output artifact(s) already exist; pass --overwrite/-O to replace or remove them:\n{list}{more}",
                    collisions.len()
                ),
            });
        }
        info!("✓ No output collisions (checked local + remote artifacts)");
    } else {
        info!("✓ --overwrite set; existing output artifacts will be replaced");
    }

    info!("All validations passed! Starting processing...");

    Ok(())
}

/// Remote files are looked for when they are opened.
fn is_missing_locally(location: &Location) -> bool {
    match location {
        Location::Local(path) => !path.exists(),
        Location::Remote(_) => false,
    }
}

/// Record what the run resolved to, at the path the collision probe reserved.
fn write_config_used(
    config: &Config,
    path: &std::path::Path,
) -> std::result::Result<(), errors::CliError> {
    assert_eq!(
        config.analysis.denoise_traces,
        Some(config.scoring.main.smoothing == timsseek::scoring::traces::Smoothing::SavGol7),
        "both smoothing spellings are written from the one resolved value (Config::parse)"
    );
    let json = serde_json::to_string_pretty(config).map_err(|e| errors::CliError::ParseError {
        msg: format!("Failed to serialize config: {}", e),
    })?;
    std::fs::write(path, json).map_err(|e| errors::CliError::Io {
        message: e.to_string(),
        path: Some(path.to_string_lossy().to_string()),
    })?;
    info!("Wrote final configuration to {:?}", path);
    Ok(())
}

fn get_frag_range_from_index(
    index: &IndexedTimstofPeaks,
) -> Result<TupleRange<f64>, errors::CliError> {
    index
        .fragmented_range()
        .ok_or_else(|| errors::CliError::DataReading {
            message: if index.n_ms2_window_groups() == 0 {
                "Index has no MS2 window groups -- is this a DIA run?".to_owned()
            } else {
                "Index contains an MS2 window group with empty or invalid m/z coverage".to_owned()
            },
        })
}

pub(super) struct SearchSetup<'a> {
    backend: &'a tims_stage::PerRunTempdir,
    save_sidecar: bool,
    pub(super) library: &'a ReferenceLibrary,
    pub(super) calib_lib: Option<&'a ReferenceLibrary>,
    pub(super) config: &'a Config,
    library_provenance: &'a LibraryProvenance,
    config_hash: &'a str,
    pub(super) trace_selection: Option<&'a TraceSelection>,
    sink: &'a OutputSink,
    overwrite: bool,
    pub(super) max_qvalue: f32,
    pub(super) no_feature_stats: bool,
    pub(super) no_empirical_library: bool,
}

impl SearchSetup<'_> {
    /// Search one raw input. `probed` is the input as the library filter
    /// resolved it, when it did: loading it reuses what that probe staged.
    fn process_file(
        &self,
        raw: &Location,
        sample_name: &str,
        probed: Option<tims_stage::Resolved>,
    ) -> std::result::Result<timsseek::scoring::PipelineReport, errors::CliError> {
        let file_name = raw.file_name().unwrap_or_default().to_string_lossy();
        let _file_span = info_span!("file", name = %file_name).entered();
        info!("Processing raw input: {raw}");

        let step = TimedStep::begin("Loading index");
        let centroiding = self
            .config
            .indexing
            .as_ref()
            .map(|c| c.resolve())
            .unwrap_or_default();
        let loaded = match probed {
            Some(resolved) => load_resolved(resolved, self.backend, self.save_sidecar, centroiding),
            None => load_index(raw, self.backend, self.save_sidecar, centroiding),
        };
        let timsquery::LoadedIndex {
            index,
            source: index_source,
            checksum: input_checksum,
        } = loaded.map_err(|e| errors::CliError::Io {
            message: format!("load_index({raw}): {e}"),
            path: Some(raw.to_string()),
        })?;
        // Cache reuse vs raw build is otherwise invisible to the user.
        let load_index_ms = step.finish_with(format_args!("{index_source}")).as_millis() as u64;
        let run_mobility = index.mobility_axis();
        info!(
            "Mobility: run {run_mobility}; library {}; {}",
            if self.library.geometry().has_mobility() {
                "1/K0"
            } else {
                "none"
            },
            match run_mobility {
                MobilityAxis::Ook0 => "searched and scored",
                MobilityAxis::Absent | MobilityAxis::Unread(_) => "not used",
            }
        );
        // Printed, not only logged: a user who never opens the log or the report
        // should still learn the run had acquisition gaps.
        if let Some(first) = index.dropped_cycles().first() {
            println!(
                "WARNING: dropped {} incomplete acquisition cycle(s); first at frame {}, {:.2} s \
                 (details in summary.json / run_report.json)",
                index.dropped_cycles().len(),
                first.first_frame,
                first.rt_seconds,
            );
        }
        alloc_track::snap!("Loading index");

        let fragmented_range = get_frag_range_from_index(&index)?;

        // On-disk caches use `bucket_size=4096`, too large for the tight mz
        // tolerances of Phase 1 / Phase 3 (measured: ~−24% wall at 256).
        const REBUCKET_LEN: usize = 256;
        let step = TimedStep::begin(format_args!("Rebucket at {}", REBUCKET_LEN));
        let index = index.rebucket(REBUCKET_LEN);
        step.finish();

        let scorer = Scorer {
            index,
            fragmented_range,
            scoring: self.config.scoring,
        };

        let file_output_dir = self.sink.sample_dir(sample_name);

        std::fs::create_dir_all(&file_output_dir).map_err(|e| errors::CliError::Io {
            message: format!("Failed to create output subdirectory: {}", e),
            path: Some(file_output_dir.to_string_lossy().to_string()),
        })?;

        if self.overwrite {
            self.sink.clear_existing(sample_name)?;
        }

        let input_uri = absolute(raw)?;
        let input = RunInput {
            run_name: sample_name,
            input_uri: &input_uri,
            input_checksum: &input_checksum,
            library_provenance: self.library_provenance,
            config_hash: self.config_hash,
            // Read off the index now: the search consumes it.
            acquisition: Acquisition::of(&scorer.index),
        };
        let dropped_cycles = scorer.index.dropped_cycles().to_vec();
        let rejected_peaks = scorer.index.rejected_peaks();
        let report = self
            .search_sample(scorer, &input, &file_output_dir)
            .and_then(|mut report| {
                report.load_index_ms = load_index_ms;
                report.dropped_cycles = dropped_cycles;
                report.rejected_peaks = rejected_peaks;
                input.write(&report, &file_output_dir)?;
                Ok(report)
            })
            .map_err(|error| errors::CliError::DataReading {
                message: error.to_string(),
            })?;

        info!("Successfully processed {raw}");
        Ok(report)
    }
}

/// Load a library, local or remote.
///
/// Remote ones are streamed (not buffered -- speclibs can be multi-GB) to a
/// tempfile keeping the original basename, because `ReferenceLibrary::from_file`
/// sniffs the format by extension.
struct LoadedSpeclib {
    library: timsseek::data_sources::reference_library::ReferenceLibrary,
    local_path: std::path::PathBuf,
    tempdir: Option<tempfile::TempDir>,
}

fn load_speclib(
    location: &Location,
    backend: &dyn StagingBackend,
    policy: timsseek::LoadPolicy,
    stage_provenance: bool,
) -> Result<LoadedSpeclib, errors::CliError> {
    if let Location::Local(path) = location {
        let lib =
            timsseek::data_sources::reference_library::ReferenceLibrary::from_file(path, policy)
                .map_err(|e| errors::CliError::Config {
                    message: format!("Failed to load speclib {location}: {:?}", e),
                })?;
        return Ok(LoadedSpeclib {
            library: lib,
            local_path: path.clone(),
            tempdir: None,
        });
    }

    let fname = location
        .file_name()
        .ok_or_else(|| errors::CliError::Config {
            message: format!("{location} names a bucket, not a library"),
        })?;
    let td = backend
        .new_run_tempdir()
        .map_err(|e| errors::CliError::Io {
            message: format!("speclib tempdir: {e}"),
            path: None,
        })?;
    let local = td.path().join(fname);
    tims_stage::download_to_file(location, &local).map_err(|e| errors::CliError::Io {
        message: format!("download speclib {location}: {e}"),
        path: Some(location.to_string()),
    })?;
    if stage_provenance {
        let sidecar = location.with_suffix(build_library::SIDECAR_SUFFIX);
        if crate::output_sink::exists(&sidecar)? {
            let local_sidecar = build_library::default_sidecar(&local.clone().into());
            tims_stage::download_to_file(&sidecar, &local_sidecar).map_err(|e| {
                errors::CliError::Io {
                    message: format!("download library provenance {sidecar}: {e}"),
                    path: Some(sidecar.to_string()),
                }
            })?;
        }
    }
    let lib =
        timsseek::data_sources::reference_library::ReferenceLibrary::from_file(&local, policy)
            .map_err(|e| errors::CliError::Config {
                message: format!("Failed to load speclib {location}: {:?}", e),
            })?;
    Ok(LoadedSpeclib {
        library: lib,
        local_path: local,
        tempdir: Some(td),
    })
}

/// How the main library is read again when a later input needs a wider
/// precursor filter.
enum LibraryReload<'a> {
    /// From the local file it was first read from.
    File(std::path::PathBuf),
    /// By running the prediction that produced it again.
    Predict(&'a build_library::FastaPrediction),
}

/// Read a library again from the local copy the run already holds, under a
/// wider precursor filter. Remote libraries were downloaded once; this reads
/// that download, not the remote.
fn reload_library(
    path: &std::path::Path,
    policy: timsseek::LoadPolicy,
) -> Result<timsseek::data_sources::reference_library::ReferenceLibrary, errors::CliError> {
    let step = TimedStep::begin("Reloading speclib");
    let library =
        timsseek::data_sources::reference_library::ReferenceLibrary::from_file(path, policy)
            .map_err(|e| errors::CliError::Config {
                message: format!("Failed to reload speclib {}: {:?}", path.display(), e),
            })?;
    step.finish_with(format_args!("{} entries", library.len()));
    Ok(library)
}

/// Fingerprint the library as loaded, for every run searched against it.
fn fingerprint_library(
    library_uri: Option<String>,
    policy: timsseek::LoadPolicy,
    library: &timsseek::data_sources::reference_library::ReferenceLibrary,
) -> Result<LibraryProvenance, errors::CliError> {
    let step = TimedStep::begin("Fingerprinting speclib");
    let provenance = LibraryProvenance::new(library_uri, policy, library).map_err(|error| {
        errors::CliError::DataReading {
            message: format!("fingerprint the library: {error}"),
        }
    })?;
    step.finish();
    Ok(provenance)
}

/// So that `summary.json` names the file wherever it is read from.
fn absolute(location: &Location) -> Result<String, errors::CliError> {
    match location.absolute() {
        Ok(location) => Ok(location.to_string()),
        Err(error) => Err(errors::CliError::Io {
            message: format!("resolve an absolute path: {error}"),
            path: Some(location.to_string()),
        }),
    }
}

/// The traced precursors, resolved against the library they will be traced in.
fn read_trace_selection(
    config: &Config,
    speclib: &timsseek::data_sources::reference_library::ReferenceLibrary,
) -> Result<Option<TraceSelection>, errors::CliError> {
    config
        .diagnostics
        .as_ref()
        .and_then(|diagnostics| diagnostics.trace_precursors.as_deref())
        .map(|path| {
            TraceSelection::read(path, speclib).map_err(|source| errors::CliError::Io {
                message: source.to_string(),
                path: Some(path.display().to_string()),
            })
        })
        .transpose()
}

pub(crate) fn search(args: &SearchArgs) -> std::result::Result<(), errors::CliError> {
    if args.print_default_config {
        print!("{}", config::DEFAULT_CONFIG_TOML);
        return Ok(());
    }
    if let Some(ref path) = args.write_default_config {
        std::fs::write(path, config::DEFAULT_CONFIG_TOML).map_err(|e| errors::CliError::Io {
            message: e.to_string(),
            path: Some(path.to_string_lossy().to_string()),
        })?;
        eprintln!("Wrote default config to {}", path.display());
        return Ok(());
    }

    let config = load_config(args.config.as_deref())?;
    let (mut config, validated) = resolve_run_inputs(args, config)?;
    // Record effective prediction defaults before the first log and config_used
    // write, including on a run that fails before prediction completes.
    let resolved_prediction = match &validated.library {
        LibrarySource::Fasta(fasta) | LibrarySource::Build { fasta, .. } => Some(
            build_library::resolve_search_prediction(fasta.clone(), config.library.as_ref())?,
        ),
        LibrarySource::File(_) => None,
    };
    if resolved_prediction.is_some() {
        let chosen = config.library.unwrap_or_default();
        config.library = Some(chosen.or(build_library::our_defaults()).filled());
    }

    // Held in `search()`'s scope so the instrumentation flush guard drops after
    // all work completes.
    let _tracing = init_tracing(args, &validated);

    info!("Resolved configuration: {config:#?}");
    alloc_track::snap!("start");

    validate_inputs(&validated)?;

    // The stale-tempdir sweep runs inside `PerRunTempdir::new`.
    let staging_cfg = config.staging.clone().unwrap_or_default();
    let save_sidecar_flag = staging_cfg.save_sidecar;
    let backend = staging_cfg.backend()?;

    let sink = OutputSink::new(&validated.output, &backend)?;

    let config_output_path = sink.root().join(artifacts::CONFIG_USED);

    // Local-only; a remote destination just overwrites on upload.
    if validated.overwrite && config_output_path.exists() {
        std::fs::remove_file(&config_output_path).map_err(|e| errors::CliError::Io {
            message: format!("Failed to remove existing config file: {}", e),
            path: Some(config_output_path.to_string_lossy().to_string()),
        })?;
    }

    // Written before the library is touched, so a run that dies loading or
    // predicting one still says what it was asked to do. Predicting fills in the
    // provenance and writes it again; there is nothing to record until then.
    write_config_used(&config, &config_output_path)?;

    let mut run_report = timsseek::scoring::RunReport {
        overwrite: validated.overwrite,
        ..Default::default()
    };
    let mut failed_files: Vec<(String, errors::CliError)> = Vec::new();
    let mut successful_files: Vec<String> = Vec::new();

    // Obtained once, shared across all files.
    info!(
        "Decoy generation strategy: {}",
        config.analysis.decoy_strategy
    );
    info!("Unannotated peaks: {}", config.analysis.unannotated_peaks);
    // The first input decides the precursor filter every library is read
    // through, predicted or from a file; later inputs are checked against it
    // in the loop below.
    let padding = library_filter::Padding::from_quad_tolerance(&config.analysis.tolerance.quad);
    // The probed first input is loaded as resolved, so a file the probe had
    // to stage whole (a remote mzML) is not fetched again.
    let (precursor, mut first_input) = match validated.raw_inputs.first() {
        Some(first) => {
            let probed = library_filter::probe_input(&first.location, &backend);
            (
                library_filter::initial_filter(probed.range, padding),
                probed.input,
            )
        }
        None => (PrecursorFilter::Unrestricted, None),
    };
    let mut load_policy = timsseek::LoadPolicy {
        decoys: config.analysis.decoy_strategy,
        unannotated: config.analysis.unannotated_peaks,
        precursor,
    };
    // Predicting draws its own progress bars, and a bar cannot share a line with
    // an open `TimedStep` label, so those routes hold the label back to the end.
    let step = match &validated.library {
        LibrarySource::File(_) => TimedStep::begin("Loading speclib"),
        LibrarySource::Fasta(_) => TimedStep::begin_deferred("Predicting speclib"),
        LibrarySource::Build { .. } => TimedStep::begin_deferred("Building speclib"),
    };
    let (mut speclib, _speclib_td, provenance, speclib_reload) = match &validated.library {
        LibrarySource::File(library) => {
            info!("Building database from speclib {library}");
            let loaded = load_speclib(library, &backend, load_policy, config.sequences.is_some())?;
            if let Some(sequences) = config.sequences.as_ref() {
                let prediction = build_library::resolve_search_prediction(
                    sequences.fasta.clone(),
                    config.library.as_ref(),
                )?;
                build_library::check_search_library(&loaded.local_path, library, &prediction)?;
            }
            (
                loaded.library,
                loaded.tempdir,
                None,
                LibraryReload::File(loaded.local_path),
            )
        }
        LibrarySource::Fasta(_) => {
            let prediction = resolved_prediction
                .as_ref()
                .expect("FASTA source has resolved prediction settings");
            let predicted = build_library::predict_in_memory(
                prediction,
                load_policy.decoys,
                load_policy.precursor,
            )?;
            let provenance = predicted.provenance.to_json();
            (
                predicted.library,
                None,
                Some(provenance),
                LibraryReload::Predict(prediction),
            )
        }
        // Written whole and then read back through the filter rather than kept
        // in the arena, so the file serves later runs whatever their inputs, and
        // the library the next run opens is the one this run searched.
        LibrarySource::Build { out, fasta } => {
            build_library::run(&build_library::resolve_search_build(
                out.clone(),
                fasta.clone(),
                config.library.as_ref(),
                validated.overwrite,
            )?)?;
            let loaded = load_speclib(&out.clone().into(), &backend, load_policy, false)?;
            (
                loaded.library,
                loaded.tempdir,
                None,
                LibraryReload::File(loaded.local_path),
            )
        }
    };
    let load_speclib_ms = step
        .finish_with(format_args!(
            "{} entries, {:.1} frags/entry",
            speclib.len(),
            speclib.avg_fragments()
        ))
        .as_millis() as u64;
    alloc_track::snap!("Loading speclib");
    let library_uri = match &validated.library {
        LibrarySource::File(library) => Some(absolute(library)?),
        LibrarySource::Build { out, .. } => Some(absolute(&out.clone().into())?),
        LibrarySource::Fasta(_) => None,
    };
    let mut library_provenance = fingerprint_library(library_uri.clone(), load_policy, &speclib)?;

    let (mut calib_lib, _calib_td, load_calib_lib_ms, calib_lib_path) = match &validated.calib_lib {
        Some(library) => {
            let step = TimedStep::begin("Loading calib lib");
            info!("Loading calibration library from {library}");
            let loaded = load_speclib(library, &backend, load_policy, false)?;
            let ms = step
                .finish_with(format_args!(
                    "{} entries, {:.1} frags/entry",
                    loaded.library.len(),
                    loaded.library.avg_fragments()
                ))
                .as_millis() as u64;
            alloc_track::snap!("Loading calib lib");
            (
                Some(loaded.library),
                loaded.tempdir,
                ms,
                Some(loaded.local_path),
            )
        }
        None => (None, None, 0, None),
    };

    run_report.load_speclib_ms = load_speclib_ms;
    run_report.load_calib_lib_ms = load_calib_lib_ms;

    // A run with no library file is traceable only through the provenance of
    // what it predicted, so the record is rewritten once there is one to add.
    if provenance.is_some() {
        config.library_provenance = provenance;
        write_config_used(&config, &config_output_path)?;
    }

    let mut trace_selection = read_trace_selection(&config, &speclib)?;

    let total_files = validated.raw_inputs.len();
    info!("Processing {} raw input(s)", total_files);
    for (idx, input) in validated.raw_inputs.iter().enumerate() {
        let NamedRun {
            run_id: sample_name,
            location: raw,
            ..
        } = input;
        info!("Processing input {} of {}: {}", idx + 1, total_files, raw);

        // The first input set the filter. A later one is probed before its
        // index loads, and the libraries are read again only when the filter
        // misses part of its range. An unfiltered library serves every input.
        // A probed input is loaded as resolved, reusing what the probe staged.
        let (wider, probed_input) = match (idx, load_policy.precursor) {
            (0, _) => (None, first_input.take()),
            (_, PrecursorFilter::Unrestricted) => (None, None),
            (_, current @ PrecursorFilter::Within(_)) => {
                let probed = library_filter::probe_input(raw, &backend);
                let wider = match library_filter::coverage(current, probed.range, padding) {
                    library_filter::Coverage::Covered => {
                        info!("Library precursor filter covers {raw}; reusing the library");
                        None
                    }
                    library_filter::Coverage::Reload(wider) => Some(wider),
                };
                (wider, probed.input)
            }
        };
        if let Some(wider) = wider {
            info!(
                "Library precursor filter misses part of {raw}; reloading the library under \
                 {wider:?}"
            );
            load_policy.precursor = wider;
            // Dropped first: holding the old arena while the wider one loads
            // would need both in memory at once.
            drop(speclib);
            speclib = match &speclib_reload {
                LibraryReload::File(path) => reload_library(path, load_policy)?,
                LibraryReload::Predict(prediction) => {
                    let predicted = build_library::predict_in_memory(
                        prediction,
                        load_policy.decoys,
                        load_policy.precursor,
                    )?;
                    config.library_provenance = Some(predicted.provenance.to_json());
                    write_config_used(&config, &config_output_path)?;
                    predicted.library
                }
            };
            if let Some(calib_path) = calib_lib_path.as_deref() {
                drop(calib_lib.take());
                calib_lib = Some(reload_library(calib_path, load_policy)?);
            }
            trace_selection = read_trace_selection(&config, &speclib)?;
            library_provenance = fingerprint_library(library_uri.clone(), load_policy, &speclib)?;
        }
        let config_hash = run_summary::config_hash(&config, args.max_qvalue).map_err(|error| {
            errors::CliError::ParseError {
                msg: format!("serialize the resolved config: {error}"),
            }
        })?;
        let search_setup = SearchSetup {
            backend: &backend,
            save_sidecar: save_sidecar_flag,
            library: &speclib,
            calib_lib: calib_lib.as_ref(),
            config: &config,
            library_provenance: &library_provenance,
            config_hash: &config_hash,
            trace_selection: trace_selection.as_ref(),
            sink: &sink,
            overwrite: validated.overwrite,
            max_qvalue: args.max_qvalue,
            no_feature_stats: args.no_feature_stats,
            no_empirical_library: args.no_empirical_library,
        };

        // Bracket the search phases so each input shows its own wall time.
        println!("=== [{}/{}] {} ===", idx + 1, total_files, sample_name);
        let file_start = std::time::Instant::now();
        let sample_dest = sink.destination_of(sample_name);

        match search_setup.process_file(raw, sample_name, probed_input) {
            Ok(report) => {
                if let Err(e) = sink.finalize_sample(sample_name) {
                    error!("Failed to finalize sample {}: {}", sample_name, e);
                    println!(
                        "=== [{}/{}] {} failed upload after {:?} ===",
                        idx + 1,
                        total_files,
                        sample_name,
                        file_start.elapsed()
                    );
                    run_report.status = timsseek::scoring::timings::RunStatus::Aborted;
                    run_report.abort_reason =
                        Some(format!("upload failure on sample {sample_name}: {e}"));
                    failed_files.push((raw.to_string(), e));
                    error!("Aborting batch due to upload failure");
                    break;
                }
                println!("Output: {sample_dest}");
                println!(
                    "=== [{}/{}] {} done in {:?} ===",
                    idx + 1,
                    total_files,
                    sample_name,
                    file_start.elapsed()
                );
                successful_files.push(raw.to_string());
                let mut outputs = vec![
                    sample_dest.join(artifacts::RESULTS_PARQUET).to_string(),
                    sample_dest.join(artifacts::SUMMARY_JSON).to_string(),
                ];
                if !args.no_feature_stats {
                    outputs.push(sample_dest.join(artifacts::FEATURE_STATS_TSV).to_string());
                    outputs.push(
                        sample_dest
                            .join(artifacts::FEATURE_IMPORTANCE_TSV)
                            .to_string(),
                    );
                }
                if report.empirical_library_entries.is_some() {
                    outputs.push(sample_dest.join(artifacts::EMPIRICAL_LIBRARY).to_string());
                }
                run_report.files.push(timsseek::scoring::FileReport {
                    file_name: raw.to_string(),
                    pipeline: report,
                    outputs,
                });
            }
            Err(e) => {
                error!("Failed to process {raw}: {e}");
                println!(
                    "=== [{}/{}] {} FAILED after {:?}: {} ===",
                    idx + 1,
                    total_files,
                    sample_name,
                    file_start.elapsed(),
                    e
                );
                // I/O errors are likely systemic (disk full, permissions) --
                // abort the batch instead of failing every remaining file.
                if matches!(e, errors::CliError::Io { .. }) {
                    run_report.status = timsseek::scoring::timings::RunStatus::Aborted;
                    run_report.abort_reason = Some(format!("I/O error on {raw}: {e}"));
                    failed_files.push((raw.to_string(), e));
                    error!("Aborting batch due to I/O error");
                    break;
                }
                failed_files.push((raw.to_string(), e));
            }
        }
    }

    // Read off the library the last input searched: a reload under a wider
    // precursor filter changes its rows and can change library-wide decisions.
    run_report.scoring_plan = Some(speclib.scoring_plan());
    run_report.speclib_entries = speclib.len();
    run_report.calib_lib_entries = calib_lib.as_ref().map_or(0, |l| l.len());
    run_report.speclib_precursor_mz_range = match speclib.scope().filter {
        PrecursorFilter::Unrestricted => None,
        PrecursorFilter::Within(range) => Some([range.start(), range.end()]),
    };
    run_report.calibration_scoring_plan = calib_lib.as_ref().map(|library| library.scoring_plan());
    let finalize_step = TimedStep::begin("Finalize run");
    // Must happen before serialization so the report self-describes where to
    // fetch everything.
    run_report.artifacts = artifacts::RUN_ARTIFACTS
        .iter()
        .map(|artifact| sink.destination_of(artifact).to_string())
        .collect();
    let run_report_path = sink.root().join(artifacts::RUN_REPORT);
    if let Ok(json) = serde_json::to_string_pretty(&run_report) {
        let _ = std::fs::write(&run_report_path, json);
        info!("Wrote run report to {:?}", run_report_path);
    }

    sink.finalize_run(artifacts::RUN_ARTIFACTS)?;
    finalize_step.finish();

    info!("Successfully processed {} file(s)", successful_files.len());
    if !failed_files.is_empty() {
        error!("Failed to process {} file(s):", failed_files.len());
        for (file, err) in &failed_files {
            error!("  {}: {}", file, err);
        }
        return Err(errors::CliError::Config {
            message: format!("Failed to process {} file(s)", failed_files.len()),
        });
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first run of a script that names a library it has not built yet, and
    /// what it is told: the file is missing, and here is what would produce it.
    #[test]
    fn a_missing_library_names_the_flag_that_would_have_built_it() {
        let dir = tempfile::tempdir().expect("tempdir");
        let missing = dir.path().join("absent.mzspeclib.txt.gz");
        let resolved = ResolvedInputs {
            raw_inputs: Vec::new(),
            library: LibrarySource::File(Location::Local(missing)),
            calib_lib: None,
            output: Location::Local(dir.path().into()),
            overwrite: false,
        };

        let err = validate_inputs(&resolved)
            .expect_err("a library that is not there stops the run")
            .to_string();
        assert!(err.contains("--build-if-missing"), "got: {err}");
        assert!(err.contains("--fasta"), "got: {err}");
        assert!(err.contains("absent.mzspeclib.txt.gz"), "got: {err}");
    }
}
