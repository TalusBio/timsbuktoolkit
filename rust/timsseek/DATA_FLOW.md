# Scoring Pipeline Data Flow

The flow, not the details -- counts, defaults and hyperparameters live in the
code and are expected to drift. Paths are relative to `rust/`.

`search()` in `timsseek_cli/src/search.rs` stages inputs and loads the library.
For each input, `SearchSetup::process_file` loads the index, builds a `Scorer`,
and calls `SearchSetup::search_sample` (`timsseek_cli/src/processing.rs`), the
one flow for both modes. `RunPlan` picks the mode: rescored when the library
has decoys, raw otherwise.

| Stage | Code | Raw | Rescored |
|---|---|---|---|
| 1. Prescore | `search_calibrants` -- `timsseek_cli/src/processing/calibration.rs`, over `CalibrantSearch` -- `timsseek/src/calibration/selection.rs` | Skipped | Broad extraction of the library; keeps the best-scoring peptides as calibrants. |
| 2. Calibrate | `calibrate_sample` -- `timsseek_cli/src/processing/calibration.rs`, over `calibration::calibrate` -- `timsseek/src/calibration/measure.rs` | Skipped (`ScoringCalibration::broad`) | Fits iRT→RT, measures m/z and mobility error, estimates the MS2 intensity scale; returns the `ScoringCalibration`. |
| 3. Score | `score_library` -- `timsseek_cli/src/processing.rs`, driving `BatchScorer` -- `timsseek/src/scoring/pipeline.rs` | Full acquisition RT. Streams rows to Parquet unless shadows need them. | Calibrated bounds. Retains rows in a buffer sized to the admitted entries. |
| 3.5. Shadow scores | `ShadowRun::score` -- `timsseek/src/scoring/shadow.rs` | When shadow data is available. | When shadow data is available. |
| 4. Compete | `scoring::competition::compete` -- `timsseek/src/scoring/competition.rs` | Skipped | Dedups by structure, charge and m/z, keeps the highest-scoring member of each decoy group, and reports duplicates, winners and losers to the precursor trace. |
| 5. Rescore | `ml::rescore_with` -- `timsseek/src/ml/mod.rs` | Skipped | Fits a discriminant over feature projections and assigns q-values. LDA streams raw rows; MLP holds each fitting fold's transformed rows (folds fit concurrently) and, during scoring, one fold's at a time; GBM retains its input frame. |
| 6. Write | `write_rows` / `write_passing_rows` -- `timsseek_cli/src/processing.rs` | Writes any retained rows. | Writes rows passing `--max-qvalue`, then optional feature-statistics sidecars. |

Both modes write the optional precursor trace after closing Parquet.
`process_file` then writes `summary.json`: the input and its checksum, the
library provenance, counts, skips and stage timings.

The library is columnar: the scorer iterates `ReferenceLibrary` through a
borrowed flyweight rather than owning per-peptide structs. `--calib-lib` lets a
second library supply the calibrants, with a warning when the two RT scales
barely overlap.

Parallelism is compile-time gated through `utils/maybe_par.rs`, so
`--no-default-features` (dropping `rayon`) gives the serial path.

## Mobility calibration

On a searchable 1/K0 axis, Phase 2 takes a weighted median of fragment
mobility centroids at each calibrant apex. It caps each fragment's weight
at the median intensity. The precursor can be missing.

`mobility_fit.rs` fits a shared quadratic in precursor m/z. Charge changes
the intercept and slope linearly. The primary window uses the robust
scatter of the center residuals within each charge. Sparse 4+ borrows
the wider 2+ or 3+ window. Without enough 2+ and 3+ calibrants, or for
charges outside 2–4, the primary query keeps the run-wide fallback.

The trace, initial apex spectrum and shadow geometry use the same center
and half-width. The refined query still recenters on the observed signal.
Library coordinates stay intact for feature calculation and reporting.

`calibration.json` retains the run-wide fallback in its v6 layout.
When there are mobility measurements, `calibration.mobility.json` records
the broad observations and the fitted model (`null` if unavailable).
Coefficients multiply `[1, x, x², q, xq]` with `x = (m/z − 600) / 200`
and `q = charge − 2`. Counts and absolute 1/K0 half-widths use 2+, 3+, 4+ order.

## Apex scoring

Prescore and full scoring share one trace fill (`TraceBuffers::fill`,
`scoring/traces.rs`), which produces the per-cycle elution traces and a
composite apex profile; the finder (`profile_argmax`, `scoring/apex_finding.rs`)
takes that profile's argmax, and `Located` binds the pick to the fill. Main
scoring reads its fill spec from `[scoring.main]` (`ScoringParams`,
`scoring/params.rs`: smoothing and the apex-profile knobs; the legacy
`[analysis] denoise_traces` is resolved into it at load); calibrant search
never smooths and always uses the default profile.

* **Phase 1** stops there. The apex comes from the profile, but calibrants are
  ranked by a separate score: the MS2 lazyscore at that apex cycle
  (`calibrant_rank`, `scoring/rank.rs`), *not* the profile peak and not an
  evidence term.
* **Phase 3** additionally runs `measure_apex`: `ApexEvidence`
  (extraction-global) and the apex-local features at the pick.
  `main_score` combines them multiplicatively -- evidence scaled by a product
  over the apex features.

Phase 3 then measures Poisson evidence on the raw pick and the spectrum at
the apex (`measure_spectrum`, `scoring/spectrum.rs`): a query at the apex for
the observed mobility, a tight re-query around it for the offsets, relative
intensities and lazyscore, and an isotope-shifted re-query when the library
enables fragment isotopes. Its kernel (`scoring/pipeline.rs`) assembles the
`ScoringFields` row from these blocks, neutralizing mobility once when the
run has no scoreable mobility axis.

## Rescoring

Four interchangeable rescorers in `ml/qvalues.rs`, selected by the
`rescore_model` config field / `--rescore-model` flag (CLI wins). All share the
same input, the same canonical sort + seeded shuffle, and the same FDR tail
(`q = cummin(decoys / targets)`); only the discriminant differs.

Every rescorer seed (fold shuffle, GBM sampling, MLP init) is XORed with
`rescore_seed_salt` / `--rescore-seed-salt`. The default 0 keeps the compiled
seeds; other values rerun the same build under different seeds to measure
seed-to-seed noise.

| Model | Feature lane | Fit |
|---|---|---|
| `gbm` | all | cross-validated gradient boosting (forust) |
| `lda` | linear | closed-form shrinkage LDA, cross-fit |
| `hybrid` | nonlinear + `lda_score` | per-fold cross-fit LDA feeding the GBM |
| `mlp` (default) | all | cross-validated MLP (`ml/mlp.rs`) |

The cross-validated scorer (`ml/cv.rs`, MLP and GBM) fits one model per fold:
model *f* fits on the other folds minus a 1-in-5 stride of their rows, early-stops
on that stride, and scores fold *f* once. Every row gets exactly one score, from a
model that neither trained nor early-stopped on it.

Each MLP fold model is a seed ensemble (`MlpConfig::ensemble_size`, default 5):
nets that differ only in initial weights and shuffle order, trained on the same
rows through one fold-fitted input transform. A row's score is the members' mean
logit. Member *m* of fold *f* is seeded from (seed, *f*, *m*); member 0 keeps the
single-net seed, and the salt moves every member.

Features are extracted by a **lane walk**, not a per-result method. GBM retains
the resulting flat row-major frame; LDA streams the same row projection through
scratch buffers. The MLP projects each fold model's fit and stopping rows once,
through that fold's transform, into an `f32` matrix its members share for the
fold's fit (rows x inputs x 4 bytes per fold; the folds fit concurrently, so
the costs add), and likewise transforms a fold's scored rows once for all of its
members.
Projection happens over the already-shuffled slice so
row *i* aligns with candidate *i*, because fold assignment and labels are
positional. Each row concatenates the contributing blocks' fixed-size lane
arrays, so the width is a compile-time constant; names come from the same walk
order.

Walk order per lane: scoring blocks (composition order) → `Derived` →
(nonlinear only) `sequence_counts`. `ResultMeta` is the model's output and has
no lane. `sequence_counts` is
unconditional -- an unparsed peptide contributes NaN rather than a shorter row,
so every row is the same width. Those AA counts have no linear lane, so LDA
never sees them.

The hybrid cross-fits its extra column under the same fold ASSIGNMENT the GBM
uses internally, so a candidate's `lda_score` never comes from a
model that saw it. The two train/score SPLITS deliberately differ (the cross-fit
fits on all-but-one fold, the GBM scorer on all-but-one fold minus its stopping
stride) and both are leak-free; what has to agree is only which rows land in
which fold, and both sides read that from `RowMajorDataset::get_fold`.

## The candidate chain

One row type, `ScoredCandidate`, from Phase 3 to the write: competition keeps
the winners in place, rescoring fills its `meta: Option<ResultMeta>`
(discriminant score and q-value; `None` on raw rows, which so emit no meta
columns). It lives in `scoring/results.rs`; `ScoringFields` is composed there
from an ordered block list, and that order is what parquet columns and the ML
lanes both follow.
