# Development

Reference for working on timsbuktoolkit. All binaries ship `--help` for CLI flags. Environment variables are NOT listed by `--help`; see the Env vars table below.

## Binaries

| Binary | Crate | Purpose |
|--------|-------|---------|
| `timsseek` | `timsseek_cli` | Peptide-centric search |
| `timsquery_cli` | `timsquery_cli` | Low-level timsTOF query |
| `timsquery_viewer` | `timsquery_viewer` | GUI viewer for query results |

Run any with `--help` for the full flag list.

## Crates

| Crate | Role |
|-------|------|
| `timscentroid` | Raw data: timsTOF `.d` and mzML reading, centroiding, the peak index, cloud reads |
| `timsquery` | Library targets (the arena), tolerances, extraction queries and collectors over the index |
| `rt_calibration` | RT calibration: from calibrants to a curve with a search window, and when it has settled |
| `micromzpaf` | Packed fragment-ion annotations |
| `array2d` | Dense 2D arrays (chromatogram storage) |
| `timsseek` | Search library: reference library, scoring, RT/m/z calibration, rescoring and q-values, Parquet writer |
| `timsseek_macros` | `#[derive(ScoreBlock)]` for the score blocks' Parquet columns and ML lanes |
| `timsseek_cli` | `timsseek` binary: config, inputs, phase orchestration, reports, `library` |
| `tims_stage` | S3 input resolution and staging |
| `timsquery_cli` | `timsquery_cli` binary: low-level queries |
| `timsquery_viewer` | GUI viewer: extraction, traces and scores per precursor; loads a search's `calibration.json` to project library RT, fits nothing |
| `apex_sim` | Synthetic extractions for apex-scoring experiments (GUI and bench) |
| `rescore_dash` | Dev-only terminal dashboard for rescoring (CLI feature below) |
| `alloc_track` | Dev-only counting allocator |
| `timsquery_pyo3` | Python bindings for `timsquery` |

`timsseek` modules: `data_sources` (the scoring view of a loaded library),
`models` (expected intensities, decoy marking, load policy), `scoring`
(`query_bounds`: where a query looks, `QueryBounds` with its RT window and
peak tolerances, calibrated or broad; `extraction`: query extraction and
pruning; `traces`: the per-cycle trace fill into worker-owned buffers and its
optional smoothed view; `apex_finding`: the finder, `Located` and
`measure_apex`; `spectrum`: `measure_spectrum`, the at-apex recenter, refine
and isotope re-queries and their blocks; `rank`: the calibrant rank; score
`blocks`; `pipeline`: the calibrant and main workers, the main kernel with
its row assembly, and batch scorers; `competition`: structural dedup and
one winner per competition group, reporting each outcome to the caller;
`blocks::by_ions`: every theoretical b/y ion at the apex, measured after
competition on the winners only and left NaN in raw output and when decoys are
derived; `empirical`: the b/y ions of the confident targets as the run measured
them, read after rescoring; `ms2_background`: the chance of a peak where each ion is searched;
`params`: `ScoringParams`, the
`[scoring]` section (main smoothing and apex-profile knobs, validated as they
are deserialized); `plan`: the library's `ScoringPlan` (geometry decisions);
`run_plan`: `RunPlan`, the one run-level column/lane selection built at search
setup and read by the Parquet writer, the rescorer and the rescore dashboard;
shadows; Parquet),
`calibration` (calibrant selection: `CalibrantSearch` walks the library in
batches into stratified top-N sets, links each pick to the main library's RT axis
through `RtLink` and stops once `rt_calibration::RtCalibrator` finds that the RT
curve has settled; `measure_calibrants` turns the picks into a `Calibration`,
written as `calibration.json`, whose `scoring` gives the `QueryBounds`),
`ml` (rescoring: `rescore_with` is the one entry, owning the canonical sort
and seeded fold shuffle before the private model bodies; cross-validation,
q-values),
`fragment_mass` and `isotopes` (isotope envelopes).

## Library inputs

`timsquery_cli` uses the shared library reader registry: DIA-NN `.speclib`,
TSV/TXT and Parquet; Spectronaut TSV; Skyline CSV; mzSpecLib (including gzip);
and target JSON. Format detection also inspects contents; the
[reader registry](../rust/timsquery/src/serde/library_file.rs) defines dispatch.

`timsseek` and `timsquery_viewer` use the same registry through `ReferenceLibrary`.
Every loaded scoring library contains geometry usable for query extraction.
Scoring requires retained fragments and aligned reference intensities. mzSpecLib
can supply these without sequence or fragment annotations. Opaque peaks disable
fragment-isotope scores and automatic mass-shift decoy generation library-wide;
supplied decoys remain usable. Without decoys, search scores the full acquisition
RT range and writes raw scores, omitting competition, discriminant-score and
q-value columns (`result_mode=raw` Parquet metadata). It bypasses calibration,
rescoring and q-value filtering. Supplied decoys do not by themselves validate a
decoy strategy for a new analyte class.

Library RT is declared once per library: seconds, normalized index, unspecified
coordinates, or absent. Measured minutes convert to seconds; normalized indices
retain their values, including zero and negative values. Declared normalized-scale
metadata is preserved from mzSpecLib headers and prediction provenance; records
select the actual axis. Mixed RT availability or
axes are rejected. An RT-free library searches unrestricted on RT, omits RT
prediction/residual features, and retains decoy competition, rescoring and q-values
when decoys are available. RT, m/z and mobility calibrate independently. Without
an RT fit, score-selected apexes still supply m/z and mobility measurements,
all of them, since nothing says which are real. RT-free prescoring retains
bounded candidates across observed RT bands. Whether a search uses mobility is decided
once, by the run alone, in
[`MobilityFit::before_calibration`](../rust/timsseek/src/calibration/mobility.rs): a run
whose peaks carry no 1/K0 (none declared, FAIMS, or an axis that is not read)
leaves it out of the calibration, the search, the scores, the model and the
result columns. The calibrants' fragments then correct the library's 1/K0: a
curve in m/z and charge plus the library's value times a fitted weight, so a good
library is adjusted and a poor one ignored. A library without mobility is first
searched at every mobility, then where the curve alone says. Without measurements,
mobility keeps its configured tolerance in primary and secondary extraction. A
failed RT fit never reinterprets an index
as seconds; initial extraction searches unrestricted RT. Secondary queries still
center on detected apex RT and observed mobility.

Results format 7 leaves out the mobility columns of a run without mobility.
Format 6 removed the unused competition-group margin columns. Format 5
added `library_rt_axis` Parquet metadata. Unavailable library
RT, calibrated RT and RT residuals are NaN; observed apex RT remains seconds.

`calibration.json` (v9) records a run's
[`Calibration`](../rust/timsseek/src/calibration/measure.rs), by what was
calibrated; a golden test in
[`file.rs`](../rust/timsseek/src/calibration/file.rs) pins the layout:

- `run` and `library`: the RT range of the run, and the size and RT axis of the
  library.
- `calibrants`: one column per property, one row per calibrant: what the library
  says, what was measured (`null` where it was not), and whether the RT fit placed
  it in the window and found it likely real.
- `rt`, `ms1_mz`, `ms2_mz` and `mobility`: each has a `fit`, whose `kind` says how
  the search window was set and whose other keys belong to that kind. A new kind of
  fit adds a `kind`. These are the windows the search used, so a report does not
  have to derive them.
- `ms2_intensity_per_count`.

A reader gets [`SavedCalibration`](../rust/timsseek/src/calibration/file.rs), the
part about retention time. Other versions are refused. The viewer's unversioned
session store keeps the loaded curve.

Explicit `rt_seconds` JSON/Python inputs remain
seconds. JSON `rt_axis` is preserved whether optional precursor/fragment labels are
supplied or filled in.
Rust source geometry exposes `LibraryRT<f32>` through `Target` and `OwnedTarget`.
`ExtractionQuery` borrows that geometry with a separately resolved acquisition
window. `RtSelection::Centered(ObservedRTSeconds(...))` or `FullRun` resolves
against the acquisition extent once. Collectors copy that window and reuse their
geometry/intensity buffers; they retain no source borrow. Index queries accept
`PeakTolerance` for m/z and quadrupole only. Isotope extraction shifts
collector buffers directly, without an owned target or library-axis clone.
The viewer searches full-run without an RT fit, including libraries measured in
seconds. Direct-query CLI restricted RT inputs explicitly mean acquisition
seconds; normalized library indices require calibration first. Python target
`rt_seconds` likewise specifies an acquisition coordinate.

`run_report.json` records the resolved `scoring_plan` once for the search library,
plus `calibration_scoring_plan` when a separate calibration library is supplied.
Both, with `speclib_entries` and `speclib_precursor_mz_range`, describe the final
load: the library the last input was searched against. A batch input that needs
a wider precursor filter reloads the library, so Parquet files written before a
reload can carry a different plan than the report. Each Parquet file carries the
plan of the library it was scored against, in its metadata: sequence-operation
coverage, precursor-isotope method/reasons, fragment-isotope availability, and
`decoys` (requested policy, resolved strategy, reason, stored-decoy count).
Per-file `pipeline.raw_scores` records whether raw scoring was used.

Each rescored run with an RT curve also writes `empirical.mzspeclib.txt.gz`, a
library of its confident targets that a later search can use
(`--no-empirical-library` turns it off). An entry has the strongest b and y ions of
its sequence, with water and ammonia losses, at their measured intensities; the
observed mobility; and the observed RT mapped back to the searched library's axis,
so libraries from several runs of one search library share an axis. It has no
decoys, so a search of it derives them. Its header says where it comes from and how
it was made: the run and its limits, the parent library, the timsseek build, the
command line and the resolved config, paths included. The peaks stay in memory through rescoring,
because only its q-values tell which targets are confident. Limits and the reasons
to leave a target out are in
[`empirical.rs`](../rust/timsseek/src/scoring/empirical.rs).

Each sample directory holds a `summary.json` describing that one run, against
the library it was actually searched with:

- identity: `run_name` (the sample directory), `input_uri`, `input_checksum`
  and `input_checksum_kind`, `acquisition_kind` (`diaPASEF`, `DIA`,
  `staggered DIA`), `faims_present`, `cycle_count`, `rt_range_seconds`,
  `dropped_cycles`, `timsseek_version`, `timsseek_git_sha` (null outside a git
  checkout) and `config_hash` (SHA-256 of the resolved config and
  `--max-qvalue`);
- library: `library_uri` (null for a library predicted in memory),
  `load_policy`, `precursor_mz_range`, `library_fingerprint`,
  `entry_key_fingerprint` and `key_source`;
- `score_kind` (`raw` or `rescored`), and per kind `counts`, `skips` and
  `timings_ms`. Counts are split by label: `targets_scored`/`decoys_scored`,
  `targets_written`/`decoys_written`, and for rescored runs
  `targets_after_competition`/`decoys_after_competition` and
  `empirical_library_entries` (null when no library was written). Raw scores carry no
  fields for the stages they skip.

`input_checksum` is the SHA-256 of the raw files the reader reads (manifest
members framed by name and length, or the single file); a raw build records it
in the `.idx` it saves, so a cached index reports it as `raw`. An index cached
before that reports a hash of its decoded peaks as `index`, which is not
comparable with a `raw` one.

`library_fingerprint` is a SHA-256 over the library as searched: a header (RT
axis, decoy strategy, isotopes, row count, library RT extent), then every row
and fragment in search order, floats as bits. It identifies what was searched, not the file:
the same entries from another format, decoy policy or precursor filter hash
differently. `entry_key_fingerprint` hashes the rows' entry keys alone, which
are the mzSpecLib `<Spectrum=N>` keys (`key_source.kind = spectrum_keys`) or,
for other formats, row positions (`ordinals`): SHA-256 of the tag
`timsseek-entry-keys-v1\0`, then each key as a little-endian `u64` in search
order.


Programmatic `TargetTable::Str` accepts an optional intensity sidecar. Scoring
assigns unique packed unknown keys (currently at most 255 peaks per entry),
preserving the original opaque labels separately; even a string such as `y3`
is not interpreted as chemistry. The query reader's target-list JSON schemas
(`Target` and `ElutionGroupInput` arrays) still supply geometry without reference
intensities, so those reader routes remain extraction-only.

[Analyte module documentation](../rust/timsquery/src/chemistry/analyte.rs) documents chemistry storage, reader mappings,
library-wide sequence eligibility, and the format 5 changes.

Precursor isotope envelopes retain the three-bin C/S approximation. Scoring
finalization includes known modification C/S deltas or an explicitly based
molecular formula. If any stored target or decoy lacks usable counts, every
entry uses mass-estimated C/S. Generated mass-shift decoys reuse the parent's
envelope. The selected method and unavailable-count reasons appear in the
shared CLI/viewer plan report and Parquet scoring-plan metadata. Other elements
are ignored by this approximation; isotope-labelled C/S and unspecified formula
bases cannot supply its composition counts.

## Cargo features

| Feature | Crate | Effect | Use case | Enable |
|---------|-------|--------|----------|--------|
| `parallel` / `rayon` | `timsseek_cli` / `timsseek` | Rayon parallel scoring | Default; fastest wall-time | On by default |
| `instrumentation` | `timsseek_cli` / `timsseek` | `tracing-profile` perfetto spans | Perf tracing. **Requires `--no-default-features`** -- the perfetto backend captures only the main thread, so rayon worker spans are dropped entirely. Run serial or traces for the hot path are empty. | `--features instrumentation --no-default-features` |
| `track-alloc` | `timsseek_cli` | Global allocator tracking via `alloc_track` | Binary prints per-phase allocation deltas to stderr: `[alloc] <phase> d_bytes=... d_live=... churn=... peak=... hist=...`. Detect churn + memory regressions. Dev-only; do not ship. | `--features track-alloc` |
| `dashboard` | `timsseek_cli` / `rescore_dash` | Ratatui TUI of a rescoring run: score separation, per-feature histograms, FDR and calibration curves | Interactive dev inspection. Dev-only; also needs `TIMSSEEK_RESCORE_DASHBOARD` at runtime (below). | `--features dashboard` |
| `query-instr` | `timscentroid` | Per-peak atomic counters in `IndexedPeakGroup::for_each_peak` | Filter-funnel shape + pass rates. ~10× wall-time inflation -- funnel counts only, not timing. | `-p timscentroid --features query-instr` |
| `aws` / `gcp` / `azure` | `timscentroid` | `object_store` cloud backends | Read `.d` / speclib from cloud | `--features aws` (etc.) |

## Env vars

Not shown by `--help`. Read directly via `std::env::var` / `var_os`.

| Env var | Binaries | Default | Purpose |
|---------|----------|---------|---------|
| `RUST_LOG` | all | `info` (where defaulted) | `tracing-subscriber` EnvFilter. Examples: `RUST_LOG=debug`, `RUST_LOG=timsseek=trace,timscentroid=debug`. `RUST_LOG=info,timsseek::calibration=debug` logs what the calibrant search's stopping rule reads after each batch (`rt_calibration::Checks`). |
| `BUCKET_SIZE` | `timsseek` | `256` | Overrides peak-index rebucket size after load. Raw `.d` files ship with `bucket_size=4096`, too large for tight mz tolerances. Lower → faster Phase 1/3 (~−24% wall at 256). For perf experiments. |
| `TIMSCENTROID_WORKER_THREADS` | any using `timscentroid` (`timsseek`, `timsquery_cli`, `timsquery_viewer`) | `8` | Tokio runtime worker threads for cloud (`object_store` / S3) reads. Bump for higher remote concurrency. |
| `TIMSSEEK_RESCORE_DASHBOARD` | `timsseek`, built with `--features dashboard` | unset (off) | Any value but `0`/`false` opens the rescore dashboard TUI after the Phase 6 write; without `--features dashboard` the check is compiled out entirely. Warns and skips when stdout is not a terminal. Invocation: `cargo run -r --bin timsseek --features dashboard -- ...`. |
| `TIMSSEEK_STDERR_LOG` | `timsseek` | unset | Extra EnvFilter directives for stderr when a log file is written, appended to the default `warn,timscentroid::indexing=info`. `TIMSSEEK_STDERR_LOG=timsseek::mem=debug` prints one line per phase: `mem phase=<name> speclib_gib=.. index_gib=.. results_gib=.. competed_gib=.. rss_gib=.. hwm_gib=..` (RSS and high-water mark from `/proc/self/status`; `na` off Linux). Invalid directives are reported and ignored. With `--log-path -`, use `RUST_LOG` instead. |

## Taskfile

`task --list-all` enumerates everything. Non-obvious ones:

- `task test`, `task fmt`, `task clippy` -- `task fmt` runs nightly rustfmt + ruff. Do not use `cargo fmt` (stable silently drops nightly-only opts).
- `task docker` -- cross-builds linux/amd64 images.
- `task license_check`, `task todos`, `task bumpver`, `task build_python`.

Per-crate: `rust/timsseek/Taskfile.yml` adds a watch loop (`task timsseek`) -- rebuild + test + fmt + clippy on source change.

## S3 staging

`timsseek_cli` config:

```toml
[staging]
tempdir_root = "/scratch/timsseek"   # default: system temp
max_prefix_keys = 256
save_sidecar = false                  # write .idx next to raw input
stale_sweep_age_hours = 24            # 0 disables startup sweep
```

`search` and `merge` keep everything on its way from or to a store under `tempdir_root`.
A merge into a local folder is staged inside that folder instead, so that it can be moved
into place.

Startup sweeps `timsseek-staging-*` subdirs older than threshold that lack a `.lock` sentinel. Reclaims tempdirs from SIGKILL'd/crashed runs.

Env vars (via `object_store` default chain): `AWS_{ACCESS_KEY_ID,SECRET_ACCESS_KEY,SESSION_TOKEN,REGION}`, `AWS_ENDPOINT_URL` (MinIO/R2), `AWS_S3_FORCE_PATH_STYLE` (auto-on with endpoint).

Enable with `--features aws` on `timscentroid` / `tims_stage`. Default build omits AWS SDK.

`task test:s3` runs the tests that need a store, against MinIO on `localhost:9000` with a bucket
`tims-stage-ci`. `ENDPOINT=` and `BUCKET=` after it name others.

## Search diagnostics

Debug outputs for `timsseek_cli`, kept out of the default config template. Add to the run's config:

```toml
[diagnostics]
trace_precursors = "precursors.tsv"  # local TSV, modified sequence and charge columns
phase1_candidates = true             # default false
```

- `trace_precursors` writes `precursor_trace.tsv` and `precursor_trace.elution_groups.json` for
  the listed precursors. The JSON feeds `timsquery_cli query-index` with `"rt": "Unrestricted"`
  (groups without a Phase 3 apex carry RT 0).
- `phase1_candidates` writes every Phase-1 candidate to `phase1_candidates.tsv`. Large.

Both are written to a local output directory; they fail with an S3 `--output-uri`.

## Tracked scripts

| Path | Purpose |
|------|---------|
| `bench/wandb_bench.py` | wandb-logged benchmark runner |
| `scripts/release.sh` | Release cut helper |
| `Dockerfile` | Multi-stage image (used by `task docker`) |
