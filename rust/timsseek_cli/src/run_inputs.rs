//! Where a run's inputs come from.
//!
//! A run names its raw files, its library, its sequence database and its output
//! directory either on the command line or in a configuration file. The command
//! line wins, and the merge happens once, before anything reads a value, so
//! there is one resolved value per input rather than two sources consulted at
//! different points.

use std::collections::HashMap;

use crate::artifacts::built_library_path;
use crate::cli::SearchArgs;
use crate::config::{
    Config,
    InputConfig,
    LibraryInputConfig,
    OutputConfig,
    SequencesConfig,
};
use crate::errors::CliError;
use tims_stage::{
    LocalPath,
    Location,
    NamedRun,
};

/// A run's inputs after the merge.
///
/// Holds what the pipeline opens. An input a run records without opening is read
/// from the merged [`Config`], which is what `config_used.json` is written from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResolvedInputs {
    pub raw_inputs: Vec<NamedRun>,
    pub library: LibrarySource,
    pub calib_lib: Option<Location>,
    pub output: Location,
    pub overwrite: bool,
}

/// Where the library a run scores against comes from.
///
/// Not an `Option<Location>` with the FASTA read from elsewhere, because the two
/// are one decision: a run has exactly one library and either opens it or
/// predicts it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LibrarySource {
    /// A library file, named by `--speclib-uri` or `[input]`. May be remote.
    File(Location),
    /// No library was named, so one is predicted from this sequence database and
    /// never written down.
    Fasta(LocalPath),
    /// The library to search is not on disk yet, so `--build-if-missing`
    /// predicts one from this sequence database, writes it to `out`, and opens
    /// what it wrote. Local only: writing is done through the filesystem.
    Build { out: LocalPath, fasta: LocalPath },
}

/// Whether the library a run named is already there.
///
/// Injected so the routing table can be exercised without touching a filesystem
/// or making a network round trip; the run itself passes
/// [`exists`](crate::output_sink::exists), which is the same
/// probe the collision check uses and answers for a store too.
type ExistsFn<'a> = &'a dyn Fn(&Location) -> Result<bool, CliError>;

/// Which of the three supplies the library.
///
/// A named library is used whether or not a FASTA was also given. Naming a
/// library is what asks for it, and the FASTA is an input in its own right --
/// the sequences a run reports against are not a substitute for its library --
/// so one arriving does not reinterpret the other.
///
/// `build_if_missing` is what turns a FASTA into a library on disk. Without it a
/// library that is not there is an error, because inferring "predict it" from a
/// missing file would turn a mistyped path into minutes of prediction; with it,
/// the library named is the library written, and a run that finds one already
/// there just opens it.
fn library_source(
    input: Option<&InputConfig>,
    sequences: Option<&SequencesConfig>,
    build_if_missing: bool,
    output: &Location,
    exists: ExistsFn<'_>,
) -> Result<LibrarySource, CliError> {
    let fasta = sequences.map(|SequencesConfig { fasta }| fasta.clone());
    match (input, fasta) {
        (Some(InputConfig::Speclib { uri }), fasta) => {
            // The probe is skipped without the flag: the library is opened
            // either way, and `validate_inputs` is where a missing one is
            // reported.
            if !build_if_missing || exists(uri)? {
                return Ok(LibrarySource::File(uri.clone()));
            }
            let Some(fasta) = fasta else {
                return Err(CliError::Config {
                    message: format!(
                        "{uri} does not exist, and --build-if-missing has nothing to predict it \
                         from; name a sequence database with --fasta, in the config file or on \
                         the command line"
                    ),
                });
            };
            Ok(LibrarySource::Build {
                out: build_path(uri)?,
                fasta,
            })
        }
        // A derived library is an output of the run rather than an input it was
        // pointed at, so it is not probed here: the collision check reports one
        // an earlier run left behind, alongside every other artifact in the way.
        (None, Some(fasta)) if build_if_missing => Ok(LibrarySource::Build {
            out: built_library_path(&build_path(output)?, &fasta),
            fasta,
        }),
        (None, Some(fasta)) => Ok(LibrarySource::Fasta(fasta)),
        (None, None) => Err(CliError::Config {
            message: "No library and no sequences provided; either name a library with \
                     --speclib-uri or name a sequence database to predict one from with --fasta, \
                     in the config file or on the command line"
                .to_string(),
        }),
    }
}

/// A library is written through the filesystem, so a remote destination is
/// named rather than left to fail at open.
///
/// The same limitation `library predict` states for `--out`, reached the same way:
/// a search stages the remote inputs it *reads*, and staging a write back is a
/// separate piece of machinery.
fn build_path(destination: &Location) -> Result<LocalPath, CliError> {
    LocalPath::try_from(destination.clone()).map_err(|error| CliError::Config {
        message: format!(
            "{error}: --build-if-missing writes a library through the filesystem. Build it \
             locally with `timsseek library predict`, upload it, and name it with --speclib-uri."
        ),
    })
}

/// Merge the command line into `config`, then read the run's inputs back out of
/// it. Returns the merged configuration alongside the inputs, because the rest
/// of the run reads tolerances, chunk size and the decoy strategy from it and
/// writes it to `config_used.json`.
///
/// Every input has a configuration home, so `config_used.json` records the whole
/// run. `--overwrite` and `--build-if-missing` are the exceptions and are read
/// straight from argv: each is a decision about one invocation rather than about
/// how to search. `--overwrite` is recorded in `run_report.json` instead, and
/// what `--build-if-missing` builds is recorded by the library it writes.
pub fn resolve_run_inputs(
    args: &SearchArgs,
    mut config: Config,
) -> Result<(Config, ResolvedInputs), CliError> {
    merge_cli_into_config(&mut config, args);
    let resolved = read_inputs(args, &config)?;
    Ok((config, resolved))
}

/// A flag beats the configuration file whenever the flag was given, whatever
/// its value.
fn merge_cli_into_config(config: &mut Config, args: &SearchArgs) {
    if let Some(raw_inputs) = &args.raw_inputs {
        config.analysis.raw_inputs = Some(raw_inputs.clone());
    }
    // The two libraries merge independently: naming one on the command line
    // must not silently drop the other's configured value.
    if let Some(uri) = &args.speclib_uri {
        match &mut config.input {
            Some(InputConfig::Speclib { uri: configured }) => *configured = uri.clone(),
            None => config.input = Some(InputConfig::Speclib { uri: uri.clone() }),
        }
    }
    if let Some(calib) = &args.calib_lib {
        config.calibration_library = Some(LibraryInputConfig { uri: calib.clone() });
    }
    // The sequence database is merged independently of the library, because
    // `[sequences]` and `[input]` describe two inputs that are given together as
    // readily as they are given apart.
    if let Some(fasta) = &args.fasta {
        config.sequences = Some(SequencesConfig {
            fasta: fasta.clone(),
        });
    }
    if let Some(uri) = &args.output_uri {
        config.output = Some(OutputConfig { uri: uri.clone() });
    }
    if let Some(strategy) = args.decoy_strategy {
        config.analysis.decoy_strategy = strategy;
    }
    if let Some(policy) = args.unannotated_peaks {
        config.analysis.unannotated_peaks = policy;
    }
    if let Some(model) = args.rescore_model {
        config.analysis.rescore_model = model.into();
    }
    if let Some(salt) = args.rescore_seed_salt {
        config.analysis.rescore_seed_salt = timsseek::ml::RescoreSeedSalt(salt);
    }
}

/// Each run has an output folder by its name, so no two may share one.
fn reject_shared_names(inputs: &[NamedRun]) -> Result<(), CliError> {
    let mut seen = HashMap::with_capacity(inputs.len());
    for input in inputs {
        if let Some(first) = seen.insert(&input.run_id, &input.location) {
            let message = format!(
                "two raw inputs are named {:?}; tell them apart with NAME::PATH:\n  - {first}\n  - {}",
                input.run_id, input.location
            );
            return Err(CliError::Config { message });
        }
    }
    Ok(())
}

fn read_inputs(args: &SearchArgs, config: &Config) -> Result<ResolvedInputs, CliError> {
    let Some(raw_inputs) = config.analysis.raw_inputs.clone() else {
        return Err(CliError::Config {
                message: "No raw files provided, please provide raw_inputs in either the config file or with the --raw-inputs flag".to_string(),
            });
    };
    reject_shared_names(&raw_inputs)?;

    // Ahead of the library, which is named after the output directory when
    // `--build-if-missing` was given nowhere else to write it.
    let output = match &config.output {
        Some(output) => output.uri.clone(),
        None => {
            return Err(CliError::Config {
                message: "No output directory specified".to_string(),
            });
        }
    };

    let library = library_source(
        config.input.as_ref(),
        config.sequences.as_ref(),
        args.build_if_missing,
        &output,
        &crate::output_sink::exists,
    )?;
    let calib_lib = config
        .calibration_library
        .as_ref()
        .map(|library| library.uri.clone());

    Ok(ResolvedInputs {
        raw_inputs,
        library,
        calib_lib,
        output,
        overwrite: args.overwrite,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::{
        Cli,
        Command,
    };
    use clap::Parser;
    use timsseek::DecoyPolicy;

    /// The library a run resolved to, for the runs that name a file.
    fn file(uri: &str) -> LibrarySource {
        LibrarySource::File(uri.parse().unwrap())
    }

    /// One row of the routing table: what was named, whether the named library
    /// is already there, and whether the flag that builds one was given.
    ///
    /// The output directory is a literal, because every row that reads it reads
    /// it the same way.
    fn route(
        uri: Option<&str>,
        fasta: Option<&str>,
        build_if_missing: bool,
        exists: bool,
    ) -> Result<LibrarySource, CliError> {
        route_into("out", uri, fasta, build_if_missing, exists)
    }

    /// A row of the table for a run whose output directory is worth naming.
    fn route_into(
        output_uri: &str,
        uri: Option<&str>,
        fasta: Option<&str>,
        build_if_missing: bool,
        exists: bool,
    ) -> Result<LibrarySource, CliError> {
        let input = uri.map(|uri| InputConfig::Speclib {
            uri: uri.parse().unwrap(),
        });
        let sequences = fasta.map(|fasta| SequencesConfig {
            fasta: fasta.parse().unwrap(),
        });
        library_source(
            input.as_ref(),
            sequences.as_ref(),
            build_if_missing,
            &output_uri.parse().unwrap(),
            &move |_| Ok(exists),
        )
    }

    /// The library a run builds, for the rows that predict one and write it.
    fn build(out: &str, fasta: &str) -> LibrarySource {
        LibrarySource::Build {
            out: out.parse().unwrap(),
            fasta: fasta.parse().unwrap(),
        }
    }

    fn uris(resolved: &ResolvedInputs) -> Vec<String> {
        resolved
            .raw_inputs
            .iter()
            .map(|input| input.location.to_string())
            .collect()
    }

    #[test]
    fn two_runs_of_one_name_need_telling_apart() {
        let names =
            |inputs: [&str; 2]| reject_shared_names(&inputs.map(|input| input.parse().unwrap()));
        let error = names(["day1/A01.d", "day2/A01.d"]).unwrap_err().to_string();
        assert!(
            error.contains("day1/A01.d") && error.contains("day2/A01.d"),
            "{error}"
        );
        names(["day1/A01.d", "d2::day2/A01.d"]).unwrap();
    }

    /// The arguments of a `timsseek search` command line.
    fn search(argv: &[&str]) -> SearchArgs {
        let cli = Cli::parse_from(["timsseek", "search"].iter().chain(argv));
        let Command::Search(args) = cli.command else {
            panic!("not a search")
        };
        *args
    }

    fn resolve(argv: &[&str], config: Config) -> Result<ResolvedInputs, CliError> {
        resolve_run_inputs(&search(argv), config).map(|(_, resolved)| resolved)
    }

    /// Both halves of the merge: the configuration as it would be written to
    /// `config_used.json`, and the inputs read back out of it.
    fn resolve_pair(argv: &[&str], config: Config) -> (Config, ResolvedInputs) {
        resolve_run_inputs(&search(argv), config).expect("fixture resolves")
    }

    fn config_with(extra: &str) -> Config {
        let base = r#"
[analysis]
chunk_size = 20000

[analysis.tolerance]
ms = { Ppm = [15.0, 15.0] }
mobility = { Pct = [5.0, 5.0] }
quad = { Absolute = [0.1, 0.1] }
rt = "Unrestricted"
"#;
        toml::from_str(&format!("{extra}{base}")).expect("test configuration must parse")
    }

    #[test]
    fn a_flag_beats_the_configuration_file() {
        let config = config_with(
            r#"
[input]
type = "speclib"
uri = "from_config.ndjson"

[output]
uri = "config_results"
"#,
        );
        let resolved = resolve(
            &[
                "--speclib-uri",
                "from_flag.ndjson",
                "--output-uri",
                "flag_results",
                "--raw-inputs",
                "from_flag.d",
            ],
            config,
        )
        .unwrap();

        assert_eq!(resolved.library, file("from_flag.ndjson"));
        assert_eq!(resolved.output, "flag_results".parse().unwrap());
        assert_eq!(uris(&resolved), ["from_flag.d"]);
    }

    #[test]
    fn the_configuration_file_is_used_where_no_flag_was_given() {
        let config = config_with(
            r#"
[input]
type = "speclib"
uri = "from_config.ndjson"

[output]
uri = "config_results"
"#,
        );
        let mut config = config;
        config.analysis.raw_inputs = Some(vec!["from_config.d".parse().unwrap()]);

        let resolved = resolve(&[], config).unwrap();

        assert_eq!(resolved.library, file("from_config.ndjson"));
        assert_eq!(resolved.output, "config_results".parse().unwrap());
        assert_eq!(uris(&resolved), ["from_config.d"]);
    }

    /// `--decoy-strategy` and `--unannotated-peaks` override the same way the
    /// input flags do, and the merged configuration is what the rest of the run
    /// reads. Both halves of the load policy, because the run builds one value
    /// out of the two and a half that never left the config file would be a
    /// half the search cannot see.
    #[test]
    fn a_flag_beats_the_configuration_file_for_non_input_settings() {
        let (merged, _) = resolve_run_inputs(
            &search(&[
                "--speclib-uri",
                "lib.ndjson",
                "--output-uri",
                "out",
                "--raw-inputs",
                "a.d",
                "--decoy-strategy",
                "never",
                "--unannotated-peaks",
                "keep-all",
            ]),
            config_with(""),
        )
        .unwrap();
        assert_eq!(merged.analysis.decoy_strategy, DecoyPolicy::Never);
        assert_eq!(
            merged.analysis.unannotated_peaks,
            timsseek::UnannotatedPeaks::KeepAll
        );
    }

    /// Both flags, because a library file is no longer the only way to supply
    /// one: a FASTA to predict from is the other.
    #[test]
    fn a_run_with_no_library_names_both_flags_that_supply_one() {
        let err = resolve(
            &["--raw-inputs", "a.d", "--output-uri", "out"],
            config_with(""),
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("--speclib-uri"), "got: {err}");
        assert!(err.contains("--fasta"), "got: {err}");
    }

    /// A named library is what a run searches, whether or not a FASTA came with
    /// it, and a lone FASTA is predicted from.
    #[test]
    fn a_named_library_wins_and_a_lone_fasta_is_predicted_from() {
        assert_eq!(
            route(Some("lib.mzspeclib.txt"), None, false, true).expect("a library alone resolves"),
            file("lib.mzspeclib.txt")
        );
        assert_eq!(
            route(
                Some("lib.mzspeclib.txt"),
                Some("proteome.fasta"),
                false,
                true
            )
            .expect("both resolve"),
            file("lib.mzspeclib.txt"),
            "a named library is used, so the FASTA predicts nothing"
        );
        assert_eq!(
            route(None, Some("proteome.fasta"), false, false).expect("a FASTA alone resolves"),
            LibrarySource::Fasta("proteome.fasta".parse().unwrap()),
            "a lone FASTA is predicted into memory and never written down"
        );
    }

    /// Naming neither is the one row no flag rescues, so the message has to name
    /// both of the things that would.
    #[test]
    fn a_run_that_names_no_library_and_no_sequences_says_what_to_name() {
        for build_if_missing in [false, true] {
            let err = route(None, None, build_if_missing, false)
                .expect_err("a run with no library and no sequences has nothing to score against")
                .to_string();
            assert!(err.contains("--speclib-uri"), "got: {err}");
            assert!(err.contains("--fasta"), "got: {err}");
        }
    }

    /// The point of the flag: a library that is already there is opened, so a
    /// script can carry the flag every run and pay for the prediction once.
    #[test]
    fn the_build_flag_is_inert_when_the_library_is_already_there() {
        for fasta in [None, Some("proteome.fasta")] {
            let without = route(Some("lib.mzspeclib.txt.gz"), fasta, false, true)
                .expect("an existing library resolves");
            let with = route(Some("lib.mzspeclib.txt.gz"), fasta, true, true)
                .expect("an existing library resolves with the flag too");
            assert_eq!(with, without, "fasta: {fasta:?}");
            assert_eq!(with, file("lib.mzspeclib.txt.gz"));
        }
    }

    /// The row the flag exists for: the library named is the library written,
    /// and the search reads back what it just predicted.
    #[test]
    fn a_missing_library_with_the_flag_is_built_where_it_was_named() {
        assert_eq!(
            route(
                Some("lib.mzspeclib.txt.gz"),
                Some("proteome.fasta"),
                true,
                false
            )
            .expect("a missing library with a FASTA and the flag is built"),
            build("lib.mzspeclib.txt.gz", "proteome.fasta")
        );
    }

    /// Without the flag a missing library stays a missing library, even with a
    /// FASTA sitting right there: `validate_inputs` is what reports it, and a
    /// mistyped path must not buy minutes of prediction.
    #[test]
    fn a_missing_library_without_the_flag_is_still_opened_rather_than_built() {
        assert_eq!(
            route(
                Some("lib.mzspeclib.txt.gz"),
                Some("proteome.fasta"),
                false,
                false
            )
            .expect("the missing file is reported at validation, not here"),
            file("lib.mzspeclib.txt.gz")
        );
    }

    /// The flag asks for a library to be built and names nothing to build it
    /// from, so the error is about the sequence database rather than about the
    /// file that is missing.
    #[test]
    fn a_missing_library_with_the_flag_and_no_fasta_names_the_flag_that_supplies_one() {
        let err = route(Some("lib.mzspeclib.txt.gz"), None, true, false)
            .expect_err("there is nothing to predict from")
            .to_string();
        assert!(err.contains("--fasta"), "got: {err}");
        assert!(err.contains("lib.mzspeclib.txt.gz"), "got: {err}");
    }

    /// With nowhere named to write it, the library lands in the output
    /// directory under the FASTA's own name -- which is what makes the second
    /// run of the same command find one.
    #[test]
    fn a_fasta_and_the_flag_alone_write_the_library_into_the_output_directory() {
        assert_eq!(
            route_into("results", None, Some("/seq/proteome.fasta"), true, false)
                .expect("a FASTA and the flag resolve"),
            build("results/proteome.mzspeclib.txt.gz", "/seq/proteome.fasta")
        );
    }

    /// A build writes through the filesystem, so a remote destination is named
    /// up front rather than surfacing as a failure to open a bucket as a file.
    /// Both destinations a build can be pointed at get the same treatment.
    #[test]
    fn a_library_that_would_have_to_be_built_remotely_is_rejected_by_name() {
        let named = route(
            Some("s3://bkt/lib.mzspeclib.txt.gz"),
            Some("proteome.fasta"),
            true,
            false,
        )
        .expect_err("a remote library cannot be written")
        .to_string();
        assert!(named.contains("remote URI"), "got: {named}");
        assert!(named.contains("library predict"), "got: {named}");

        let derived = route_into("s3://bkt/out", None, Some("proteome.fasta"), true, false)
            .expect_err("a remote output directory cannot hold a library a search built")
            .to_string();
        assert!(derived.contains("remote URI"), "got: {derived}");

        assert_eq!(
            route(Some("s3://bkt/lib.mzspeclib.txt.gz"), None, true, true)
                .expect("a remote library that is already there is just opened"),
            file("s3://bkt/lib.mzspeclib.txt.gz"),
            "the flag stays inert against a library that exists, remote or not"
        );
    }

    /// A search from a FASTA and nothing else, which is the invocation that
    /// writes no library to disk.
    #[test]
    fn a_run_that_names_only_a_fasta_predicts_its_own_library() {
        let (_, resolved) = resolve_pair(
            &[
                "--fasta",
                "proteome.fasta",
                "--output-uri",
                "out",
                "--raw-inputs",
                "a.d",
            ],
            config_with(""),
        );
        assert_eq!(
            resolved.library,
            LibrarySource::Fasta("proteome.fasta".parse().unwrap())
        );
    }

    /// The flag is read off argv rather than out of the merged configuration,
    /// so the wiring from the command line to the routing is worth one run
    /// through `resolve_run_inputs` -- with a library path that is not there,
    /// which is the whole premise of the flag.
    #[test]
    fn the_build_flag_reaches_the_routing_from_the_command_line() {
        let (_, resolved) = resolve_pair(
            &[
                "--speclib-uri",
                "absent.mzspeclib.txt.gz",
                "--fasta",
                "proteome.fasta",
                "--output-uri",
                "out",
                "--raw-inputs",
                "a.d",
                "--build-if-missing",
            ],
            config_with(""),
        );
        assert_eq!(
            resolved.library,
            build("absent.mzspeclib.txt.gz", "proteome.fasta")
        );
    }

    #[test]
    fn the_calibration_library_comes_from_either_source() {
        let from_flag = resolve(
            &[
                "--speclib-uri",
                "lib.mzspeclib.txt",
                "--output-uri",
                "out",
                "--raw-inputs",
                "a.d",
                "--calib-lib",
                "calib.mzspeclib.txt",
            ],
            config_with(""),
        )
        .unwrap();
        assert_eq!(
            from_flag.calib_lib,
            Some("calib.mzspeclib.txt".parse().unwrap())
        );

        let from_config = resolve(
            &["--output-uri", "out", "--raw-inputs", "a.d"],
            config_with(
                "[input]\ntype = \"speclib\"\nuri = \"lib.mzspeclib.txt\"\n\n\
                 [calibration_library]\nuri = \"calib.mzspeclib.txt\"\n",
            ),
        )
        .unwrap();
        assert_eq!(
            from_config.calib_lib,
            Some("calib.mzspeclib.txt".parse().unwrap())
        );
    }

    /// Naming the searched library must not drop the independently configured
    /// calibration library.
    #[test]
    fn naming_one_library_keeps_the_other() {
        let resolved = resolve(
            &[
                "--output-uri",
                "out",
                "--raw-inputs",
                "a.d",
                "--speclib-uri",
                "flag.mzspeclib.txt",
            ],
            config_with(
                "[input]\ntype = \"speclib\"\nuri = \"config.mzspeclib.txt\"\n\n\
                 [calibration_library]\nuri = \"calib.mzspeclib.txt\"\n",
            ),
        )
        .unwrap();
        assert_eq!(resolved.library, file("flag.mzspeclib.txt"));
        assert_eq!(
            resolved.calib_lib,
            Some("calib.mzspeclib.txt".parse().unwrap()),
            "the flag replaced the library, not the calibration library"
        );
    }

    #[test]
    fn a_calibration_library_is_accepted_with_a_fasta_primary_library() {
        let (merged, resolved) = resolve_pair(
            &[
                "--fasta",
                "proteome.fasta",
                "--calib-lib",
                "calib.mzspeclib.txt",
                "--output-uri",
                "out",
                "--raw-inputs",
                "a.d",
            ],
            config_with(""),
        );

        assert_eq!(
            resolved.library,
            LibrarySource::Fasta("proteome.fasta".parse().unwrap())
        );
        assert_eq!(
            resolved.calib_lib,
            Some("calib.mzspeclib.txt".parse().unwrap())
        );
        assert_eq!(
            merged
                .calibration_library
                .as_ref()
                .map(|input| input.uri.to_string()),
            Some("calib.mzspeclib.txt".to_owned()),
            "config_used.json must retain the independent calibration input"
        );
        let encoded = serde_json::to_string(&merged).unwrap();
        let decoded: Config = serde_json::from_str(&encoded).unwrap();
        assert_eq!(decoded.calibration_library, merged.calibration_library);
    }

    /// A sequence database and a spectral library are independent inputs: one
    /// can be predicted from the other, and neither replaces it, so naming both
    /// is an ordinary invocation rather than a conflict -- and the named library
    /// is the one searched.
    #[test]
    fn a_fasta_and_a_library_are_accepted_together_and_the_library_is_searched() {
        let (merged, resolved) = resolve_pair(
            &[
                "--speclib-uri",
                "lib.mzspeclib.txt",
                "--fasta",
                "proteome.fasta",
                "--output-uri",
                "out",
                "--raw-inputs",
                "a.d",
            ],
            config_with(""),
        );
        assert_eq!(
            resolved.library,
            file("lib.mzspeclib.txt"),
            "the FASTA does not turn a named library into a prediction"
        );
        assert_eq!(
            merged.sequences.map(|sequences| sequences.fasta),
            Some("proteome.fasta".parse().unwrap())
        );
    }

    /// `[sequences]` is a home for the FASTA that does not go through
    /// `[library]`, so a run that predicts nothing can still name one.
    #[test]
    fn a_configured_sequences_section_supplies_the_fasta() {
        let (merged, _) = resolve_pair(
            &["--output-uri", "out", "--raw-inputs", "a.d"],
            config_with(
                "[input]\ntype = \"speclib\"\nuri = \"lib.mzspeclib.txt\"\n\
                 [sequences]\nfasta = \"config.fasta\"\n",
            ),
        );
        assert_eq!(
            merged.sequences.map(|sequences| sequences.fasta),
            Some("config.fasta".parse().unwrap())
        );
    }

    #[test]
    fn the_fasta_flag_beats_the_configured_sequences_section() {
        let (merged, _) = resolve_pair(
            &[
                "--output-uri",
                "out",
                "--raw-inputs",
                "a.d",
                "--speclib-uri",
                "lib.mzspeclib.txt",
                "--fasta",
                "flag.fasta",
            ],
            config_with("[sequences]\nfasta = \"config.fasta\"\n"),
        );
        assert_eq!(
            merged.sequences.map(|sequences| sequences.fasta),
            Some("flag.fasta".parse().unwrap())
        );
    }

    /// A salted run is only reproducible if `config_used.json` records the salt.
    #[test]
    fn the_seed_salt_flag_beats_the_config_and_reaches_config_used() {
        use timsseek::ml::RescoreSeedSalt;

        let argv = [
            "--output-uri",
            "out",
            "--raw-inputs",
            "a.d",
            "--speclib-uri",
            "lib.mzspeclib.txt",
        ];
        let (unsalted, _) = resolve_pair(&argv, config_with(""));
        assert_eq!(unsalted.analysis.rescore_seed_salt, RescoreSeedSalt(0));

        let mut configured = config_with("");
        configured.analysis.rescore_seed_salt = RescoreSeedSalt(3);
        let (kept, _) = resolve_pair(&argv, configured.clone());
        assert_eq!(kept.analysis.rescore_seed_salt, RescoreSeedSalt(3));

        let flagged = [argv.as_slice(), &["--rescore-seed-salt", "7"]].concat();
        let (merged, _) = resolve_pair(&flagged, configured);
        assert_eq!(merged.analysis.rescore_seed_salt, RescoreSeedSalt(7));

        let written = serde_json::to_string(&merged).expect("config serializes");
        let reread: Config = serde_json::from_str(&written).expect("config_used.json is a Config");
        assert_eq!(reread.analysis.rescore_seed_salt, RescoreSeedSalt(7));
    }

    /// `config_used.json` is the artifact a run is reproduced from, and it is
    /// serialized `Config`. So every input has to survive a round trip through
    /// it -- which is what a command-line-only `--calib-lib` could not do.
    #[test]
    fn every_input_survives_the_config_used_round_trip() {
        let argv = [
            "--speclib-uri",
            "lib.mzspeclib.txt",
            "--output-uri",
            "out",
            "--raw-inputs",
            "a.d",
            "--calib-lib",
            "calib.mzspeclib.txt",
            "--fasta",
            "proteome.fasta",
        ];
        let (config, first) = resolve_pair(&argv, config_with(""));

        let written = serde_json::to_string(&config).expect("config serializes");
        let reread: Config = serde_json::from_str(&written).expect("config_used.json is a Config");

        // Re-resolved with no flags at all: whatever the artifact holds is all
        // there is to go on the second time.
        let (rebuilt, second) = resolve_pair(&["--raw-inputs", "a.d"], reread);
        assert_eq!(first, second);
        assert_eq!(rebuilt.sequences, config.sequences);
        assert!(
            rebuilt.sequences.is_some(),
            "the FASTA reached the artifact"
        );
    }

    /// Nothing is swallowed. Every argument is a flag, so no positional can
    /// absorb a stray token, and a near-miss spelling is an error rather than a
    /// prefix match. Adding a positional later would remove that guarantee
    /// without any other test noticing, which is why this one is here.
    #[test]
    fn nothing_is_swallowed() {
        use clap::error::ErrorKind;

        let unknown_flag = |flag| {
            let argv = ["timsseek", "search", flag, "lib.ndjson"];
            Cli::try_parse_from(argv).unwrap_err().kind()
        };
        assert_eq!(
            unknown_flag("--speclib-urk"),
            ErrorKind::UnknownArgument,
            "a misspelled flag"
        );
        assert_eq!(
            unknown_flag("--speclib"),
            ErrorKind::UnknownArgument,
            "a prefix of a real flag is not that flag"
        );

        let stray_word = |argv: [&str; 2]| Cli::try_parse_from(argv).unwrap_err().kind();
        assert_eq!(
            stray_word(["timsseek", "serach"]),
            ErrorKind::InvalidSubcommand,
            "a typo of a real subcommand"
        );
        assert_eq!(
            stray_word(["timsseek", "lib.ndjson"]),
            ErrorKind::InvalidSubcommand,
            "a stray word that is not a subcommand at all"
        );
    }
}
