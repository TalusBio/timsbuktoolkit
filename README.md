# Timsbuktoolkit

A high-performance toolkit for processing and analyzing timsTOF mass spectrometry data.

> ⚠️ **Development Status - Alpha**: This project is currently under active development. APIs and features may change frequently. While functional, it should be considered experimental software.

The main intent of this project is to provide a platform performant
and transparent way to query and analyze timsTOF mass spectrometry data.

## Overview

Timsbuktoolkit is a collection of Rust-based tools designed for efficient processing and analysis of timsTOF
mass spectrometry data. The project consists of several components:

- `timsquery`: Library implementing a series of modular aggregators+queries that can be used to query timsTOF data.
- `timsquery_cli`: Command-line interface for querying timsTOF data using the timsquery library.
- `timsseek`: Implement spectral library reading+build and core logic to score peptide-data matches.
- `timsseek_cli`: Command-line interface for a peptide-centric search engine.
- `timscentroid`: Internal library for indexing and centroiding timsTOF data.
- `rt_calibration`: Internal library for retention time calibration.
- `alloc_track`: Dev-only tracking global allocator. Opt-in via `--features track-alloc` on `timsseek_cli`; emits per-phase allocation deltas on stderr.

## Installation

### Prerequisites

- Rust (latest stable version)
- UV (for all python-related tasks)

### Building from Source

1. Clone the repository:
```bash
git clone https://github.com/TalusBio/timsbuktoolkit.git
cd timsbuktoolkit
```

2. Build the Rust components:
```bash
cargo build --release
```

## Usage

Each component has a different usage pattern.

### Command Line Interface

#### Timsseek

To run timsseek we need a spectral library and a configuration file and a raw
data file.

Libraries are written as mzSpecLib. DIA-NN (`.speclib`, TSV, parquet),
Spectronaut, Skyline and JSON libraries are all read as well.

```bash
DOTD_FILE="$HOME/data/my_data.d"
FASTA_FILE="$HOME/fasta/VIMENTIN.fasta"
SPECLIB_NAME="vimentin.mzspeclib.txt.gz"
RESULTS_DIR="vimentin_search_results"

# Predict the library locally. No network and no server: the model is compiled
# into the binary. The `--out` suffix picks the format, and `.gz` compresses in
# the writer thread, so the uncompressed library never lands on disk.
cargo run --release --bin timsseek -- library predict fasta $FASTA_FILE \
    --fixed-mod "C[UNIMOD:4]" \
    --max-fragments 10 \
    -o $SPECLIB_NAME

# Or predict exact modified peptides and charge states from a TSV.
# protein_ids separates multiple IDs with semicolons; decoy_group is an integer.
cat > peptides.tsv <<'EOF'
proforma	protein_ids	decoy	decoy_group
PEC[UNIMOD:4]TIDEK/2	P1	false	1
PECTIDEK/3	P1	false	2
PEK[UNIMOD:259]TIDEK/2	PRTC	false	3
PECTDIEK/3	P1	true	2
EOF
timsseek library predict peptides peptides.tsv \
    --decoy-method shuffle --decoy-seed 42 \
    -o peptides.mzspeclib.txt.gz

# Run timsseek. Config is optional; defaults work for most runs.
# To tweak tolerances: `timsseek search --write-default-config config.toml`, edit, pass with `-c`.
# TOML and JSON both accepted (sniffed by extension).
cargo run --release --bin timsseek -- search \
    --speclib-uri $SPECLIB_NAME \
    --output-uri $RESULTS_DIR \
    --raw-inputs $DOTD_FILE
```

For a one-off search, skip the library file entirely. `--fasta` with no
`--speclib-uri` predicts the library into memory and searches it, so the only
thing written is the results:

```bash
cargo run --release --bin timsseek -- search \
    --fasta $FASTA_FILE \
    --output-uri $RESULTS_DIR \
    --raw-inputs $DOTD_FILE
```

The `[library.digest]` and `[library.prediction]` sections of the configuration
file supply the settings, exactly as it does for `library predict`, and the model and FASTA digests
land in `config_used.json` so a run with no library file is still traceable.
Naming both a library and a FASTA loads the library and compares its recorded
build settings with the requested prediction settings. Differences are warned
about but do not prevent the search. Remote libraries stage their conventional
`.config.json` sidecar for this comparison when the format has no provenance
header.

To predict the library on the first run and read it on every run after, add
`--build-if-missing`. It writes the library to the path `--speclib-uri` names
and then searches it; a library that is already there is simply opened, so the
same command is safe to leave in a script:

```bash
cargo run --release --bin timsseek -- search \
    --speclib-uri $SPECLIB_NAME \
    --fasta $FASTA_FILE \
    --output-uri $RESULTS_DIR \
    --raw-inputs $DOTD_FILE \
    --build-if-missing
```

With no `--speclib-uri`, the library is written to
`$RESULTS_DIR/<FASTA stem>.mzspeclib.txt.gz`, with the same `.config.json`
sidecar `library predict` writes, and an earlier run's library there is reported
as a collision unless `--overwrite` is passed. Without the flag, a library that
is not there is an error rather than a prediction: a mistyped path should not
cost minutes of prediction. Libraries are written through the filesystem, so a
remote `--speclib-uri` or output directory that would have to be built into is
rejected by name.

An overwrite compares the existing library's provenance with the settings about
to replace it and reports whether they match before publishing the new artifact.

## Several runs

`merge` pools finished searches into one experiment. Searches can run anywhere
and in any grouping, and a merge can itself be merged:

```bash
timsseek search --speclib-uri $SPECLIB_NAME --raw-inputs A01.d --raw-inputs A02.d \
         --max-qvalue 1 -o out/first
timsseek merge out/first/* -o out/experiment
```

It writes:

- `precursors.parquet`: one row per peptide and charge, with its q-value over
  the experiment, the runs that found it and its mean observed retention time.
- `experiment_library.mzspeclib.txt.gz`: the peptides at or below
  `--library-qvalue`, to search the same files again with. Each has a new decoy, and
  the decoys that passed go in too. Everything about all of them is predicted.
- `merge_summary.json`: the runs that went in. It is written last.

A search with that library reports two q-values. `run_qvalue` compares the
peptide with the decoys of that run. `qvalue`, the one to filter on, is the worse
of it and the q-value over the experiment.

The q-values over the experiment come from the rows the searches wrote.
`--max-qvalue 1` writes them all; the default leaves out those above 0.5, which
in a run where little passes can be most of it.

The inputs and the output can be `s3://` folders; the shell does not expand `*` there,
so name each run. A merge replaces an earlier one (`--overwrite`) only once it is complete.
A store takes the files one by one: after a failed upload the folder has no `merge_summary.json`,
but can be merged if it has a `precursors.parquet`.

A merge into a local folder writes to `timsseek-merge-<time>.partial` in it until it is done. If one is
interrupted, the next clears what it left. Do not run two into one folder at once.

Runs are told apart by name: the file's, or one given in front of it, as in
`--raw-inputs plate2_A01::plate2/A01.d`. Two inputs of one name are an error.
A name given this way takes ASCII letters, digits, `-`, `_` and `.`. Text with a
slash before the `::` is a path, not a name; to pass a file called `a::b.d`, write
`file://a::b.d`.

Mass-shifted decoys (from a library that has none) cannot be predicted. `merge`
warns when some passed: the next search will underestimate its error rate. A run
searched without any decoys has no q-values and cannot be merged.

In all results `library_id` is unique within the library, for joining tables. Do not
parse it: a mass-shifted decoy has the id of its target with `|decoy1` or `|decoy2`
added, and its shift is in `sequence`.

## S3 inputs

`search` and `merge` accept `s3://` URIs for their inputs and outputs (AWS / MinIO / R2). `.d` can be a directory, `.tar`, or S3 prefix; `.idx` sidecars short-circuit staging.

```bash
timsseek search --raw-inputs s3://bkt/sample.d.tar \
         --speclib-uri s3://bkt/lib.mzspeclib.txt.gz \
         --output-uri s3://bkt/runs/out
```

A proteome build takes minutes and reports as it goes: a progress bar per phase on a terminal, a log line every 30s when stderr is redirected. Per-phase wall times land in the `.config.json` sidecar.

Not supported by `library predict` right now, having been dropped along with the separate `speclib_build_cli`:

- **Remote paths.** The input and `--out` are filesystem paths; a remote URI is rejected rather than staged. Build locally and copy.
- **Choosing an acquisition or chromatography context.** Spectra use one fixed setting, [`ACQUISITION`](rust/timsseek_cli/src/build_library.rs). Retention times use the model's index.
- **Fragment filters** beyond `--min-intensity` and `--max-fragments`: no minimum transition count and no fragment *m/z* bounds.
- **Decoy generation.** `--decoy-method pseudo-reverse|shuffle` and `--decoy-seed` apply to FASTA and peptide TSV builds. Generated decoys are predicted by default; `--no-decoys` disables generation but retains supplied decoys. A decoy never has the sequence of a target: a reversal that does is left out, a shuffle is tried again. A target can stay without a decoy. Supplied target and decoy rows must share an integer `decoy_group` and charge; each group has one target and at most one supplied decoy. Targets without a group get unique numeric IDs. Peptide TSV builds require an mzSpecLib output suffix so the groups survive serialization.

Auth via AWS default chain. MinIO/R2: set `AWS_ENDPOINT_URL`. See `docs/development.md` for `[staging]` config + env var list.

## Development

See [docs/development.md](docs/development.md) for dev utilities, compile flags, env vars, Taskfile targets, and scripts.

## License

This project is licensed under the Apache License, Version 2.0.

## Authors

- Sebastian Paez


## Contributing

Contributions are welcome and not all of them have to be code!
Some of the forms of contributing to the current state of the project could be:

- Requesting documentation
    - Since we wrote the project, it is very hard to see it from an user perspective
      so having people reminding us to document something is incredibly helpful.
- Docs
    - We are still working on the docs, but we welcome any help to improve them.
      Even suggestions on how to host/serve them would be very welcome!
- Reporting bugs
    - Since we are still in early development, there it little expectation of
    correctness or completeness but there might be several use cases-edge cases
    that have not been considered yet, we appreciate you reporting them.
- Ideas
    - If you have any idea how to improve the project, please let us know!
      We are more than happy to discuss whether it fits the scope of the project
      and evaluate how viable it would be to implement it!
- Code
    - We welcome pull requests! We would really appreciate if an issue is open
      to discuss potential changes before they are merged.
