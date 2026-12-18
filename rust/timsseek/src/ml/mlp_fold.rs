//! Cross-fitting adapter for the streaming MLP.
//!
//! Each fold fits its transform and weights from training rows only. Prediction
//! always reuses that transform, preserving the cross-fit boundary.

use crate::ml::cv::{
    FoldDataset,
    FoldModel,
    STOPPING_CARVE_STRIDE,
    class_weight,
    split_stopping_carve,
};
use crate::ml::mlp::{
    Adam,
    ColumnTransform,
    Mlp,
    MlpBatch,
    MlpConfig,
    Tensor,
    TrainOutcome,
};
use std::cell::RefCell;

/// The ways fitting or scoring an [`MlpFoldModel`] can fail.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MlpFoldError {
    /// `predict` was handed a dataset whose lane width disagrees with the one
    /// the transform was fitted against. Scoring anyway would silently read
    /// column `j` of a different matrix.
    WidthMismatch { fitted: usize, got: usize },
    /// The cull left nothing to train on: every lane column was entirely
    /// non-finite on the train rows, or measured a std at or below `MIN_STD`
    /// (see [`ColumnTransform`] for what that does and does not guarantee).
    ///
    /// `train_rows == 0` identifies an empty fold; otherwise the feature lane
    /// itself contained no usable columns.
    NoUsableColumns {
        /// The fold index this fit was for.
        fold: usize,
        /// Lane width, i.e. how many columns were offered and therefore culled.
        ncols: usize,
        /// How many rows the cull was fitted over. Zero means the train slice
        /// was empty.
        train_rows: usize,
    },
    /// `predict` produced a non-finite logit.
    ///
    /// The MLP is the ONLY rescorer whose discriminant is not finite by
    /// construction: the LDA rejects a non-finite `coef` at fit time
    /// (`lda::LdaModel` rejects a non-finite solve), and a forust prediction is a sum of leaf
    /// values. Here the score is whatever the net's output layer computes, and
    /// weights that diverged during training (or overflowed an activation) put a
    /// `NaN` or an infinity in it.
    ///
    /// Caught here so rescoring can report a model failure before attempting to
    /// rank a non-finite discriminant.
    NonFiniteScore {
        /// Dataset row index of the FIRST non-finite score, so the caller can
        /// look at that row.
        row: usize,
        /// How many of the scored rows came out non-finite. One is a suspicious
        /// row; all of them is a diverged net.
        n_bad: usize,
        /// How many rows were in this batch.
        scored: usize,
    },
}

impl std::fmt::Display for MlpFoldError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            MlpFoldError::WidthMismatch { fitted, got } => {
                write!(
                    f,
                    "dataset has {got} lane columns, model was fitted on {fitted}"
                )
            }
            MlpFoldError::NoUsableColumns {
                fold,
                ncols,
                train_rows: 0,
            } => write!(
                f,
                "fold {fold}: the train slice is EMPTY, so all {ncols} lane columns are \
                 vacuously dead -- this is a zero-row fold, not a dead feature set"
            ),
            MlpFoldError::NoUsableColumns {
                fold,
                ncols,
                train_rows,
            } => write!(
                f,
                "fold {fold}: all {ncols} lane columns were culled (each one non-finite or \
                 constant across the {train_rows} train rows)"
            ),
            MlpFoldError::NonFiniteScore { row, n_bad, scored } => write!(
                f,
                "the net produced a NON-FINITE logit for {n_bad} of {scored} scored rows (first \
                 at dataset row {row}) -- the weights or an activation diverged during training"
            ),
        }
    }
}

impl std::error::Error for MlpFoldError {}

/// The trained MLP members plus THE input transform they were trained through.
///
/// The two are one unit on purpose: the nets' weights are only meaningful on
/// rows standardized by this exact transform, so they are stored together and
/// `predict` has no way to reach a differently-fitted one.
pub struct MlpFoldModel {
    /// One net per [`MlpConfig::ensemble_size`] member, all trained on the same
    /// rows through `transform`. [`Mlp::forward`] writes into each model's own
    /// activation buffers, so it needs `&mut`, while [`FoldModel::predict`]
    /// takes `&self`. A `RefCell` rather than making the buffers external: `Mlp`
    /// is already `!Sync` (it holds `Box<dyn Layer>`), so this gives up nothing.
    nets: RefCell<Vec<Mlp>>,
    /// Fitted on the TRAIN rows at `fit` time and never refitted. This is the
    /// field the whole leak argument rests on.
    transform: ColumnTransform,
    /// Test diagnostics: rows the optimizer saw (the same for every member).
    #[cfg(test)]
    n_train_rows: usize,
    /// Test diagnostics: what each member's training run did, in member order.
    #[cfg(test)]
    outcomes: Vec<TrainOutcome>,
    /// Bound inference storage to the same row count used for train chunks.
    inference_batch_size: usize,
}

#[cfg(test)]
impl MlpFoldModel {
    /// The transform fitted at `fit` time -- the one `predict` uses.
    pub(crate) fn transform(&self) -> &ColumnTransform {
        &self.transform
    }

    /// Rows the optimizer actually saw.
    pub(crate) fn n_train_rows(&self) -> usize {
        self.n_train_rows
    }

    /// What member 0's training run did.
    pub(crate) fn outcome(&self) -> TrainOutcome {
        self.outcomes[0]
    }

    /// What every member's training run did, in member order.
    pub(crate) fn outcomes(&self) -> &[TrainOutcome] {
        &self.outcomes
    }

    /// Member `member`'s own logits for `rows`, without averaging.
    pub(crate) fn member_logits<D: FoldDataset>(
        &self,
        data: &D,
        rows: &[usize],
        member: usize,
    ) -> Vec<f64> {
        self.mean_logits(data, rows, member..member + 1)
    }
}

/// Map a per-TRANSFORMED-INPUT vector onto lane columns, which is what
/// [`FoldModel::importance`] has to return.
///
/// Shared by both importance metrics on purpose: the two differ in what they
/// measure, never in how a measurement is placed, and a second copy of this loop
/// is how the `_isna` folding rule would come to disagree with itself.
///
/// **Culled lanes come back `0.0`, not `NAN`.** The output starts zeroed and a
/// culled lane is never written, which is the [`FoldModel::importance`] contract's
/// "a culled column genuinely contributed nothing" case: a finite `0.0` reaches
/// the sidecar and tells the operator the column was culled, where `NAN` would be
/// filtered out at the `fold_feature_stats` boundary and delete the cull report.
///
/// **`_isna` companions have no lane of their own**, so each one's value is summed
/// into the column it flags. For either metric the resulting number answers one
/// question -- how much this column matters, through its value AND through its
/// missingness -- which is the only reading that makes the two comparable.
fn fold_inputs_to_lanes(transform: &ColumnTransform, raw: &[f32]) -> Vec<f32> {
    // Every transformed input is either a standardized column or a companion, so
    // with the right length the loop below places all of them; a short/long
    // vector is the only way one could go missing.
    debug_assert_eq!(
        raw.len(),
        transform.width(),
        "an importance vector must report one value per transformed input"
    );
    let mut out = vec![0.0f32; transform.ncols_lane()];
    for (k, &v) in raw.iter().enumerate() {
        let lane = transform
            .lane_of_input(k)
            .or_else(|| transform.isna_lane_of_input(k));
        if let Some(lane) = lane {
            out[lane] += v;
        }
    }
    debug_assert!(
        out.iter().all(|v| v.is_finite()),
        "a non-finite importance would read as the NAN 'unreported' sentinel"
    );
    debug_assert!(
        {
            let (a, b) = (out.iter().sum::<f32>(), raw.iter().sum::<f32>());
            (a - b).abs() <= 1e-3 * b.abs().max(1.0)
        },
        "folding companions into their parent lane must not drop or double any value"
    );
    out
}

/// Below this many train rows, no inner slice is carved and the full epoch
/// budget runs on the `val = &[]` path.
///
/// `160` is `MIN_INNER_VAL_ROWS * STOPPING_CARVE_STRIDE`: the floor is really on the
/// SIZE OF THE VALIDATION SET, 32 rows. A held-out loss averaged over fewer
/// rows than that is dominated by which rows landed in it, and a patience rule
/// reading it stops on sampling noise rather than on the overfitting turn --
/// worse than not stopping at all. The 20% also costs training rows, which a
/// small fold cannot spare.
///
/// This is a floor chosen for the reason above, not a tuned value. Production
/// folds are 10^4-10^5 rows and are nowhere near it; the fixtures in this crate
/// straddle it, so some of them early-stop and some do not.
const MIN_TRAIN_ROWS_FOR_INNER_VAL: usize = MIN_INNER_VAL_ROWS * STOPPING_CARVE_STRIDE;

/// The floor on the number of rows the stopping decision is averaged over.
///
/// It applies to EITHER source of those rows -- the inner carve (via
/// [`MIN_TRAIN_ROWS_FOR_INNER_VAL`], which is this times the stride) and the
/// outer `val` slice a caller passes (via [`usable_val`]). The argument above is
/// about the SIZE of the held-out set and says nothing about where it came from:
/// a 30-row outer slice makes exactly the same noisy stopping decision a 30-row
/// carve would, and an outer slice is not privileged just because the caller
/// chose it. Under the floor the knob goes inert and the full epoch budget runs,
/// which is what the pre-early-stopping behaviour was.
const MIN_INNER_VAL_ROWS: usize = 32;

/// The outer `val` slice if it is big enough to make a stopping decision on,
/// otherwise nothing -- see [`MIN_INNER_VAL_ROWS`].
///
/// Returning an empty slice rather than a flag so the rest of `fit` has ONE
/// notion of "is there a held-out set": an under-floor slice is indistinguishable
/// from the `&[]` the `crossfit` driver passes, and therefore takes the same
/// path (an inner carve if `train` can afford one, no early stopping if it
/// cannot).
fn usable_val(val: &[usize]) -> &[usize] {
    if val.len() < MIN_INNER_VAL_ROWS {
        &[]
    } else {
        val
    }
}

/// Split `0..len` into (rows to TRAIN on, rows to make the stopping decision
/// on), or `(all, none)` when `len` is under [`MIN_TRAIN_ROWS_FOR_INNER_VAL`].
///
/// Positions, not dataset row indices: both halves index the caller's `train`
/// slice, whose position `k` names dataset row `train[k]`. Above the floor the
/// carve is [`split_stopping_carve`], the same stride the cross-validated
/// scorer uses for its stopping rows (see [`STOPPING_CARVE_STRIDE`] for why a
/// stride).
fn inner_val_split(len: usize) -> (Vec<usize>, Vec<usize>) {
    if len < MIN_TRAIN_ROWS_FOR_INNER_VAL {
        return ((0..len).collect(), Vec::new());
    }
    split_stopping_carve(len)
}

fn batch_count(nrows: usize, batch_size: usize) -> usize {
    nrows.div_ceil(batch_size.max(1))
}

/// One fold's rows through the fold's fitted transform, with their labels and
/// class weights, built once and read by every member in every epoch.
///
/// Every member visits the same fixed chunks of these rows (chunk `c` is rows
/// `c * batch_size..`), only in its own order, so the transformed values are a
/// pure function of the fold. Building them once instead of re-projecting each
/// chunk per member per epoch trades `rows * width * 4` bytes, held for the
/// fold's fit only, for the projection work (about half the fit's CPU time
/// when it was streamed). The values are exactly what streaming produced:
/// the same [`ColumnTransform::apply`] on the same rows.
struct FoldMatrix {
    width: usize,
    /// Row-major `[rows][width]`.
    x: Vec<f32>,
    /// Target = 1, decoy = 0.
    y: Vec<f32>,
    /// [`class_weight`] per row.
    w: Vec<f32>,
}

/// Both training and prediction must feed finite f32 values to the MLP.
/// A non-short-circuit reduction lets LLVM check a whole vector at once.
/// Find the offending lane and format a diagnostic only on failure.
fn transform_row(
    transform: &ColumnTransform,
    names: &[std::sync::Arc<str>],
    row: usize,
    raw: &[f64],
    out: &mut [f32],
) {
    transform.apply(raw, out);
    let finite = out.iter().fold(true, |ok, value| ok & value.is_finite());
    assert!(finite, "{}", invalid_input(transform, names, row, raw, out));
}

#[cold]
fn invalid_input(
    transform: &ColumnTransform,
    names: &[std::sync::Arc<str>],
    row: usize,
    raw: &[f64],
    out: &[f32],
) -> String {
    let k = out
        .iter()
        .position(|x| !x.is_finite())
        .expect("invalid MLP input");
    let j = transform
        .lane_of_input(k)
        .expect("indicator bits are always finite");
    format!(
        "non-finite MLP input at row {row}, feature {}: raw={}, transformed={}",
        names[j], raw[j], out[k]
    )
}

impl FoldMatrix {
    fn build<D: FoldDataset>(data: &D, rows: &[usize], transform: &ColumnTransform) -> Self {
        let width = transform.width();
        assert!(width > 0, "a fold with no usable columns has no matrix");
        let len = rows
            .len()
            .checked_mul(width)
            .expect("fold matrix size overflows usize");
        let mut x = vec![0.0f32; len];
        let mut y = Vec::with_capacity(rows.len());
        let mut w = Vec::with_capacity(rows.len());
        let mut raw = vec![0.0f64; data.column_names().len()];
        for (&i, out) in rows.iter().zip(x.chunks_exact_mut(width)) {
            data.get_values(i, &mut raw);
            transform_row(transform, data.column_names(), i, &raw, out);
            let decoy = data.is_decoy(i);
            y.push(if decoy { 0.0 } else { 1.0 });
            w.push(class_weight(decoy));
        }
        assert_eq!(y.len(), rows.len());
        assert_eq!(w.len(), rows.len());
        FoldMatrix { width, x, y, w }
    }

    fn nrows(&self) -> usize {
        self.y.len()
    }

    /// Copy chunks into `batch` in `chunk_order` and hand each to `consume`.
    fn visit_batches(
        &self,
        batch_size: usize,
        chunk_order: &[usize],
        batch: &mut MlpBatch,
        consume: &mut dyn FnMut(&MlpBatch),
    ) {
        assert!(batch_size > 0);
        let nrows = self.nrows();
        for &chunk in chunk_order {
            let start = chunk * batch_size;
            assert!(start < nrows, "chunk={chunk} nrows={nrows}");
            let end = (start + batch_size).min(nrows);
            batch.x.assign(
                end - start,
                self.width,
                &self.x[start * self.width..end * self.width],
            );
            batch.y.clear();
            batch.y.extend_from_slice(&self.y[start..end]);
            batch.w.clear();
            batch.w.extend_from_slice(&self.w[start..end]);
            consume(batch);
        }
    }
}

/// The rows one fold's members fit and early-stop on: the same for every member.
struct MemberRows {
    /// Rows the optimizer sees, in fixed chunks.
    fit: FoldMatrix,
    /// Rows the stopping decision (or the trace) is measured on, if any.
    validation: Option<FoldMatrix>,
}

/// Train member `member` of fold `fold` on `rows`.
///
/// Pure in its inputs: the net, the shuffle order and the optimizer state all
/// come from [`MlpConfig::rng_for_member`], so a member trains to the same
/// weights whichever thread runs it and whatever the other members do.
fn fit_member(
    cfg: &MlpConfig,
    rows: &MemberRows,
    fold: usize,
    member: usize,
    epoch_finished: &(dyn Fn() + Sync),
) -> (Mlp, TrainOutcome) {
    assert!(member < cfg.ensemble_size.get(), "member={member}");
    let width = rows.fit.width;
    assert!(width > 0, "a fold with no usable columns has no members");
    let batch_size = cfg.batch_size.max(1);

    let n_train_batches = batch_count(rows.fit.nrows(), batch_size);
    let mut train_batch = MlpBatch::buffer(batch_size, width);
    let mut visit_train = |order: &[usize], consume: &mut dyn FnMut(&MlpBatch)| {
        rows.fit
            .visit_batches(batch_size, order, &mut train_batch, consume);
    };
    let val_order: Vec<usize> = rows
        .validation
        .as_ref()
        .map(|validation| (0..batch_count(validation.nrows(), batch_size)).collect())
        .unwrap_or_default();
    let mut val_batch = MlpBatch::buffer(batch_size, width);
    let mut visit_val = |consume: &mut dyn FnMut(&MlpBatch)| {
        rows.validation
            .as_ref()
            .expect("validation callback requires rows")
            .visit_batches(batch_size, &val_order, &mut val_batch, consume);
    };

    let mut rng = cfg.rng_for_member(fold, member);
    let mut net = Mlp::feedforward(width, &cfg.hidden, &mut rng);
    let mut opt = Adam::new(cfg.lr).with_weight_decay(cfg.weight_decay);
    let tag = format!("MLP fold {fold} member {member}: ");
    #[allow(clippy::type_complexity)]
    let val_callback: Option<&mut dyn FnMut(&mut dyn FnMut(&MlpBatch))> = rows
        .validation
        .is_some()
        .then_some(&mut visit_val as &mut dyn FnMut(&mut dyn FnMut(&MlpBatch)));
    let outcome = net.train_reporting_streaming(
        cfg,
        n_train_batches,
        &mut visit_train,
        val_callback,
        &mut opt,
        &mut rng,
        &tag,
        epoch_finished,
    );
    assert!(outcome.epochs_run <= cfg.epochs);
    (net, outcome)
}

/// What [`log_member_summary`] reports besides the member's [`TrainOutcome`].
struct MemberSummary {
    fold: usize,
    member: usize,
    epoch_budget: usize,
    train_rows: usize,
    fit_rows: usize,
    inputs: usize,
    lane_columns: usize,
}

/// One `MLP fold summary` line per member.
///
/// Epoch numbers are 1-based, matching the per-epoch trace. `kept_epoch` /
/// `best_held_out_loss` are `none` when there was no held-out set (early
/// stopping off and the trace off) or when every measurement was NaN.
fn log_member_summary(summary: &MemberSummary, outcome: &TrainOutcome) {
    let MemberSummary {
        fold,
        member,
        epoch_budget,
        train_rows,
        fit_rows,
        inputs,
        lane_columns,
    } = summary;
    let kept_epoch = match outcome.best_epoch {
        Some(b) => (b + 1).to_string(),
        None => "none".to_string(),
    };
    let best_held_out = match outcome.best_val_loss {
        Some(v) => format!("{v:.6}"),
        None => "none".to_string(),
    };
    tracing::info!(
        "MLP fold summary: fold={} member={} epochs_run={} epoch_budget={} kept_epoch={} \
         best_held_out_loss={} final_train_loss={:.6} restored={} train_rows={} fit_rows={} \
         inputs={} lane_columns={}",
        fold,
        member,
        outcome.epochs_run,
        epoch_budget,
        kept_epoch,
        best_held_out,
        outcome.final_train_loss,
        outcome.restored,
        train_rows,
        fit_rows,
        inputs,
        lane_columns,
    );
}

impl FoldModel for MlpFoldModel {
    type Config = MlpConfig;
    type Error = MlpFoldError;

    /// Every member reports each of its epochs.
    fn fit_progress_units(cfg: &MlpConfig) -> u64 {
        (cfg.epochs * cfg.ensemble_size.get()) as u64
    }

    fn fit<D: FoldDataset>(
        cfg: &MlpConfig,
        data: &D,
        fold: usize,
        train: &[usize],
        val: &[usize],
    ) -> Result<Self, MlpFoldError> {
        Self::fit_with_progress(cfg, data, fold, train, val, &|| {})
    }

    /// `val` is the EARLY-STOPPING SLICE, and it is used as one whenever
    /// [`MlpConfig::early_stopping_patience`] is set. It reaches
    /// [`ColumnTransform::apply`] and [`Mlp::eval_loss`] and nothing else -- not
    /// the transform FIT, not the optimizer, not the RNG -- so the only thing it
    /// can move is which epoch's weights are kept, which is what early stopping
    /// means.
    ///
    /// # The `val = &[]` callers
    /// A caller that has no fold to spare may pass an empty slice. Rather than
    /// silently training the full budget there, an inner slice is carved out of `train` -- see
    /// [`inner_val_split`] for the rule and [`MIN_TRAIN_ROWS_FOR_INNER_VAL`] for
    /// when it declines to. Those rows are excluded from the optimizer and used
    /// only for the stopping decision.
    ///
    /// An outer `val` slice SHORTER THAN [`MIN_INNER_VAL_ROWS`] takes that same
    /// path, i.e. it is ignored: the floor is on the size of the held-out set,
    /// and a 30-row outer slice makes the same sampling-noise stopping decision a
    /// 30-row carve would. See [`usable_val`].
    ///
    /// **The [`ColumnTransform`] is still fitted over ALL of `train`,
    /// inner-validation rows included.** Deliberate, and the choice worth
    /// stating: those rows are train-fold rows -- the outer partition does not
    /// hold them out from this model, this function does, for a decision that
    /// never leaves it -- so including them breaks no leak property. What it buys
    /// is that the cull set, the standardization moments and the imputation
    /// means do not move when the patience knob does: a config knob that changed
    /// WHICH LANE COLUMNS ARE ALIVE would change the importance sidecar and the
    /// [`MlpFoldError::NoUsableColumns`] failure mode along with it. The cost is
    /// that the inner-validation loss is very slightly optimistic, through
    /// label-free per-column moments that 80% of the same rows already
    /// determine -- second-order next to the epoch it is being used to choose.
    ///
    /// `fold` is NOT ignored: it is the only thing that distinguishes one
    /// fold's initialization from another's, via
    /// [`MlpConfig::rng_for_member`]. Passing the same `fold` for every fold
    /// would give every fold the same weight init and the same shuffle order --
    /// still leak-free, but the folds would be correlated in a way nothing
    /// downstream would notice. The [`MlpConfig::ensemble_size`] members of one
    /// fold share the transform and every row slice; only their RNG differs.
    ///
    /// Everything fitted here -- the cull set, the standardization moments, the
    /// imputation means, the weights -- comes from `train` and only `train`.
    fn fit_with_progress<D: FoldDataset>(
        cfg: &MlpConfig,
        data: &D,
        fold: usize,
        train: &[usize],
        val: &[usize],
        epoch_finished: &(dyn Fn() + Sync),
    ) -> Result<Self, MlpFoldError> {
        let names = data.column_names();
        let ncols = names.len();
        let transform = ColumnTransform::fit_streaming(ncols, train.iter().copied(), |i, out| {
            data.get_values(i, out)
        });

        if !transform.culled().is_empty() {
            let culled: Vec<&str> = transform.culled().iter().map(|&j| &*names[j]).collect();
            tracing::warn!(
                "MLP fold {}: culled {}/{} lane columns (all non-finite or constant on the \
                 {} train rows): {:?}",
                fold,
                culled.len(),
                ncols,
                train.len(),
                culled,
            );
        }

        let width = transform.width();
        if width == 0 {
            return Err(MlpFoldError::NoUsableColumns {
                fold,
                ncols,
                train_rows: train.len(),
            });
        }

        // Where the stopping decision gets measured. A big enough outer `val`
        // slice is preferred whenever there is one -- it costs no training rows --
        // and the inner carve is the fallback for the callers that pass `&[]`
        // (and for an outer slice under [`MIN_INNER_VAL_ROWS`], which is not a
        // set worth stopping on; see [`usable_val`]). With early stopping off
        // there is no decision to make, so every train row trains.
        let early_stopping = cfg.early_stopping_patience.is_some();
        let val_rows = usable_val(val);
        if !val.is_empty() && val_rows.is_empty() {
            tracing::debug!(
                "MLP fold {}: the outer validation slice has {} rows, under the {} a held-out \
                 measurement needs -- ignoring it, so this fit is exactly the `val = &[]` fit. \
                 That falls back to the inner carve ONLY with early stopping on and enough \
                 train rows to carve from (too few rows logs just below); with early stopping \
                 off there is no carve and no stopping decision to make",
                fold,
                val.len(),
                MIN_INNER_VAL_ROWS,
            );
        }
        let (fit_pos, inner_pos) = if early_stopping && val_rows.is_empty() {
            inner_val_split(train.len())
        } else {
            ((0..train.len()).collect(), Vec::new())
        };
        if early_stopping && val_rows.is_empty() && inner_pos.is_empty() {
            tracing::debug!(
                "MLP fold {}: {} train rows is under the {} needed to carve an inner \
                 validation slice -- training the full {} epoch budget with no early stopping",
                fold,
                train.len(),
                MIN_TRAIN_ROWS_FOR_INNER_VAL,
                cfg.epochs,
            );
        }

        // Labels are target=1 / decoy=0 and weights are target=0.5 / decoy=1.0,
        // matching the GBM objective. The fit and held-out rows are transformed once
        // into [`FoldMatrix`]es that every member reads; they live until the fit
        // returns.
        let fit_rows: Vec<usize> = fit_pos.iter().map(|&p| train[p]).collect();

        // The held-out set, transformed through the TRAIN-fitted transform. It
        // reaches `Mlp::eval_loss` and nothing else -- no optimizer step, no
        // transform fit, no RNG draw.
        //
        // Built whenever early stopping is on: it is the stopping decision, not
        // just a log line. With early stopping off it is built only for a trace.
        let want_val = early_stopping || tracing::enabled!(tracing::Level::DEBUG);
        let inner_rows: Vec<usize> = inner_pos.iter().map(|&p| train[p]).collect();
        let validation_rows = if !want_val {
            None
        } else if !val_rows.is_empty() {
            Some(val_rows)
        } else if !inner_pos.is_empty() {
            Some(inner_rows.as_slice())
        } else {
            None
        };

        // Every member trains on the same rows with the same stopping rule; each
        // is seeded from (config seed, fold index, member index) alone, so the
        // members are independent and train on their own threads. Joining in
        // member order keeps `nets` (and the summary log) in member order.
        let ensemble_size = cfg.ensemble_size.get();
        let rows = MemberRows {
            fit: FoldMatrix::build(data, &fit_rows, &transform),
            validation: validation_rows.map(|rows| FoldMatrix::build(data, rows, &transform)),
        };
        let fitted: Vec<(Mlp, TrainOutcome)> = std::thread::scope(|scope| {
            let rows = &rows;
            let handles: Vec<_> = (0..ensemble_size)
                .map(|member| {
                    scope.spawn(move || fit_member(cfg, rows, fold, member, epoch_finished))
                })
                .collect();
            handles
                .into_iter()
                .map(|handle| handle.join().expect("MLP member training thread panicked"))
                .collect()
        });
        assert_eq!(fitted.len(), ensemble_size);

        let mut nets = Vec::with_capacity(ensemble_size);
        #[cfg(test)]
        let mut outcomes = Vec::with_capacity(ensemble_size);
        for (member, (net, outcome)) in fitted.into_iter().enumerate() {
            log_member_summary(
                &MemberSummary {
                    fold,
                    member,
                    epoch_budget: cfg.epochs,
                    train_rows: train.len(),
                    fit_rows: fit_rows.len(),
                    inputs: width,
                    lane_columns: ncols,
                },
                &outcome,
            );
            nets.push(net);
            #[cfg(test)]
            outcomes.push(outcome);
        }
        assert_eq!(nets.len(), ensemble_size);

        Ok(MlpFoldModel {
            nets: RefCell::new(nets),
            transform,
            #[cfg(test)]
            n_train_rows: fit_rows.len(),
            #[cfg(test)]
            outcomes,
            inference_batch_size: cfg.batch_size.max(1),
        })
    }

    /// Score `rows` through the SAME transform that was fitted at `fit` time.
    ///
    /// Nothing is refitted here -- not the cull set, not the moments, not the
    /// imputation means. A refit would make a row's score depend on the other
    /// rows it happened to be batched with, which is both a leak (the batch may
    /// contain rows the caller is holding out) and non-reproducible.
    ///
    /// The returned score is the members' mean raw logit, not a probability:
    /// `assign_qval` needs a monotone ranking and the sigmoid is a monotone no-op on it.
    ///
    /// Every returned value is FINITE, or this is an
    /// [`MlpFoldError::NonFiniteScore`] -- see that variant for why the check lives
    /// here and not downstream. With several members the check runs on their
    /// mean, the score actually returned.
    fn predict<D: FoldDataset>(&self, data: &D, rows: &[usize]) -> Result<Vec<f64>, MlpFoldError> {
        let ncols = data.column_names().len();
        if ncols != self.transform.ncols_lane() {
            return Err(MlpFoldError::WidthMismatch {
                fitted: self.transform.ncols_lane(),
                got: ncols,
            });
        }
        if rows.is_empty() {
            return Ok(Vec::new());
        }

        let ensemble_size = self.nets.borrow().len();
        let scores = self.mean_logits(data, rows, 0..ensemble_size);
        assert_eq!(scores.len(), rows.len());

        // A hard error, not a `debug_assert!`: release is where a diverged net
        // would actually be met, and the alternative is aborting in `assign_qval`
        // with a message about the SORT. See `MlpFoldError::NonFiniteScore`.
        let n_bad = scores.iter().filter(|s| !s.is_finite()).count();
        if n_bad > 0 {
            let first = scores.iter().position(|s| !s.is_finite()).unwrap();
            return Err(MlpFoldError::NonFiniteScore {
                row: rows[first],
                n_bad,
                scored: rows.len(),
            });
        }

        Ok(scores)
    }

    /// Mean of the members' input importance, in lane order.
    fn importance(&self) -> Vec<f32> {
        let nets = self.nets.borrow();
        let mut raw = vec![0.0f32; self.transform.width()];
        for net in nets.iter() {
            let member = net.input_importance();
            assert_eq!(member.len(), raw.len());
            for (sum, value) in raw.iter_mut().zip(member) {
                *sum += value;
            }
        }
        let count = nets.len() as f32;
        for sum in &mut raw {
            *sum /= count;
        }
        fold_inputs_to_lanes(&self.transform, &raw)
    }
}

impl MlpFoldModel {
    /// Per row, the mean logit of the nets in `members`, in member order.
    ///
    /// Rows are transformed once and every member scores the same transformed
    /// rows, in the same `inference_batch_size` chunks, on its own thread, so
    /// the members can differ only by their weights. The logits are then
    /// summed in member order as `f64` and divided by the member count: the
    /// same arithmetic as scoring the members one after another. The caller
    /// has already checked the lane width.
    fn mean_logits<D: FoldDataset>(
        &self,
        data: &D,
        rows: &[usize],
        members: std::ops::Range<usize>,
    ) -> Vec<f64> {
        let names = data.column_names();
        let ncols = names.len();
        assert_eq!(ncols, self.transform.ncols_lane());
        let width = self.transform.width();
        assert!(width > 0, "a fitted fold model has at least one input");

        let x = {
            let len = rows
                .len()
                .checked_mul(width)
                .expect("scored matrix size overflows usize");
            let mut x = vec![0.0f32; len];
            let mut row = vec![0.0f64; ncols];
            for (&i, out) in rows.iter().zip(x.chunks_exact_mut(width)) {
                data.get_values(i, &mut row);
                transform_row(&self.transform, names, i, &row, out);
            }
            x
        };

        let mut nets = self.nets.borrow_mut();
        let nets = &mut nets[members];
        assert!(
            !nets.is_empty(),
            "an MLP fold model has at least one member to score with"
        );
        let batch_size = self.inference_batch_size;
        let member_logits: Vec<Vec<f32>> = std::thread::scope(|scope| {
            let x = &x;
            let handles: Vec<_> = nets
                .iter_mut()
                .map(|net| scope.spawn(move || score_member(net, x, width, batch_size)))
                .collect();
            handles
                .into_iter()
                .map(|handle| handle.join().expect("MLP member scoring thread panicked"))
                .collect()
        });

        let count = member_logits.len() as f64;
        let mut scores: Vec<f64> = member_logits[0].iter().map(|&logit| logit as f64).collect();
        for logits in &member_logits[1..] {
            assert_eq!(logits.len(), scores.len());
            for (score, &logit) in scores.iter_mut().zip(logits) {
                *score += logit as f64;
            }
        }
        // Exact for one member, so `ensemble_size = 1` returns the net's logit.
        for score in &mut scores {
            *score /= count;
        }
        assert_eq!(scores.len(), rows.len());
        scores
    }
}

/// `net`'s logit for every row of the row-major `[rows][width]` matrix `x`,
/// forwarded `batch_size` rows at a time.
fn score_member(net: &mut Mlp, x: &[f32], width: usize, batch_size: usize) -> Vec<f32> {
    assert!(width > 0);
    assert!(batch_size > 0);
    assert_eq!(x.len() % width, 0, "len={} width={width}", x.len());
    let nrows = x.len() / width;
    let mut logits = Vec::with_capacity(nrows);
    let mut batch = Tensor::new(batch_size, width);
    for chunk in x.chunks(batch_size * width) {
        let chunk_rows = chunk.len() / width;
        batch.assign(chunk_rows, width, chunk);
        let out = net.forward(&batch);
        logits.extend((0..chunk_rows).map(|i| out.row(i)[0]));
    }
    assert_eq!(logits.len(), nrows);
    logits
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::ml::cv::{
        PrecomputedFeatures,
        RowMajorDataset,
    };
    use rand::SeedableRng;
    use rand::distr::{
        Distribution,
        Uniform,
    };
    use std::num::NonZeroUsize;
    use std::sync::Arc;

    fn cfg(seed: u64) -> MlpConfig {
        MlpConfig {
            hidden: vec![16, 8],
            lr: 1e-3,
            epochs: 150,
            batch_size: 64,
            seed,
            ..MlpConfig::default()
        }
    }

    /// `cfg(seed)` with one net per fold, for tests about a single net's internals.
    fn single(seed: u64) -> MlpConfig {
        MlpConfig {
            ensemble_size: NonZeroUsize::new(1).unwrap(),
            ..cfg(seed)
        }
    }

    fn dataset(feat: Vec<f64>, ncols: usize, responses: Vec<f64>) -> RowMajorDataset {
        let names: Vec<Arc<str>> = (0..ncols)
            .map(|j| Arc::from(format!("feature_{j}").as_str()))
            .collect();
        RowMajorDataset::new(
            PrecomputedFeatures::from_row_major(feat, ncols, responses),
            names,
            2,
        )
    }

    /// A fold matrix hands out exactly the rows the old per-pass projection
    /// produced: chunk `c` is rows `c * batch_size..`, in the visit order, each
    /// one `transform.apply` of its raw row, with its label and class weight.
    #[test]
    fn fold_matrix_batches_equal_the_streamed_projection_in_chunk_order() {
        let nrows = 10usize;
        let feat: Vec<f64> = (0..nrows)
            .flat_map(|i| [i as f64, (i * i) as f64])
            .collect();
        let responses: Vec<f64> = (0..nrows).map(|i| (i % 3 == 0) as u8 as f64).collect();
        let data = dataset(feat, 2, responses);
        let rows: Vec<usize> = (0..nrows).collect();
        let transform = ColumnTransform::fit_streaming(2, rows.iter().copied(), |i, out| {
            data.get_values(i, out)
        });
        let matrix = FoldMatrix::build(&data, &rows, &transform);
        let order = [2usize, 0, 1];
        let mut seen_x = Vec::new();
        let mut seen_y = Vec::new();
        let mut seen_w = Vec::new();
        let mut seen_sizes = Vec::new();
        let mut batch = MlpBatch::buffer(4, transform.width());
        matrix.visit_batches(4, &order, &mut batch, &mut |batch| {
            seen_sizes.push(batch.x.rows());
            for i in 0..batch.x.rows() {
                seen_x.extend_from_slice(batch.x.row(i));
            }
            seen_y.extend_from_slice(&batch.y);
            seen_w.extend_from_slice(&batch.w);
        });

        // Chunk boundaries are optimizer steps, so they must match too.
        assert_eq!(seen_sizes, [2, 4, 4]);
        let source_order = [8usize, 9, 0, 1, 2, 3, 4, 5, 6, 7];
        let mut expected_x = Vec::new();
        let mut raw = vec![0.0; 2];
        let mut transformed = vec![0.0; transform.width()];
        for i in source_order {
            data.get_values(i, &mut raw);
            transform.apply(&raw, &mut transformed);
            expected_x.extend_from_slice(&transformed);
        }
        let expected_bits: Vec<u32> = expected_x.iter().map(|v| v.to_bits()).collect();
        let seen_bits: Vec<u32> = seen_x.iter().map(|v| v.to_bits()).collect();
        assert_eq!(seen_bits, expected_bits);
        let expected_y: Vec<f32> = source_order
            .iter()
            .map(|&i| if data.is_decoy(i) { 0.0 } else { 1.0 })
            .collect();
        assert_eq!(seen_y, expected_y);
        let expected_w: Vec<f32> = source_order
            .iter()
            .map(|&i| class_weight(data.is_decoy(i)))
            .collect();
        assert_eq!(seen_w, expected_w);
    }

    fn toy(n_each: usize, seed: u64, shift: f64) -> (Vec<f64>, Vec<f64>) {
        let noise = Uniform::try_from(1.0..10.0).unwrap();
        let signal = Uniform::try_from(1.0..20.0).unwrap();
        let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
        let mut feat = Vec::with_capacity(2 * n_each * 3);
        let mut y = Vec::with_capacity(2 * n_each);
        for _ in 0..n_each {
            feat.push(signal.sample(&mut rng) + shift);
            feat.push(signal.sample(&mut rng) + shift);
            feat.push(noise.sample(&mut rng) + shift);
            y.push(1.0);
        }
        for _ in 0..n_each {
            feat.push(noise.sample(&mut rng) + shift);
            feat.push(noise.sample(&mut rng) + shift);
            feat.push(noise.sample(&mut rng) + shift);
            y.push(0.0);
        }
        (feat, y)
    }

    fn pair_auc(scores: &[f64], is_target: &[bool]) -> f64 {
        let t: Vec<f64> = scores
            .iter()
            .zip(is_target)
            .filter(|&(_, &b)| b)
            .map(|(&s, _)| s)
            .collect();
        let d: Vec<f64> = scores
            .iter()
            .zip(is_target)
            .filter(|&(_, &b)| !b)
            .map(|(&s, _)| s)
            .collect();
        let mut ok = 0usize;
        for a in &t {
            for b in &d {
                if a > b {
                    ok += 1;
                }
            }
        }
        ok as f64 / (t.len() * d.len()) as f64
    }

    fn split(nrows: usize) -> (Vec<usize>, Vec<usize>) {
        (
            (0..nrows).step_by(2).collect(),
            (1..nrows).step_by(2).collect(),
        )
    }

    #[test]
    fn fitted_model_separates_a_separable_toy_on_held_out_rows() {
        for seed in [7u64, 13, 42, 1234] {
            let (feat, y) = toy(200, seed, 0.0);
            let data = dataset(feat.clone(), 3, y.clone());
            let (train, held) = split(400);

            let model = MlpFoldModel::fit(&cfg(seed), &data, 0, &train, &[]).unwrap();
            let scores = model.predict(&data, &held).unwrap();
            let is_target: Vec<bool> = held.iter().map(|&i| y[i] > 0.5).collect();

            let auc = pair_auc(&scores, &is_target);
            let best_raw = (0..3)
                .map(|j| {
                    let raw: Vec<f64> = held.iter().map(|&i| feat[i * 3 + j]).collect();
                    pair_auc(&raw, &is_target)
                })
                .fold(0.0f64, f64::max);
            assert!(
                auc > 0.85,
                "seed {seed}: held-out AUC {auc} (final loss {})",
                model.outcome().final_train_loss
            );
            assert!(
                auc > best_raw + 0.05,
                "seed {seed}: held-out AUC {auc} barely beats the best raw column \
                 ({best_raw}) -- the fit added nothing"
            );
        }
    }

    #[test]
    fn fit_ignores_rows_outside_the_train_slice() {
        for seed in [7u64, 13, 42, 1234] {
            let (base, y) = toy(150, seed, 0.0);
            let (train, held) = split(300);

            let build = |extra_shift: f64, extra_scale: f64| {
                let (extra, extra_y) = toy(50, seed ^ 0xABCD, 0.0);
                let mut feat = base.clone();
                feat.extend(extra.iter().map(|v| v * extra_scale + extra_shift));
                let mut resp = y.clone();
                resp.extend(extra_y);
                dataset(feat, 3, resp)
            };
            let a = build(0.0, 1.0);
            let b = build(1.0e6, 1.0e3);

            let sa = MlpFoldModel::fit(&cfg(seed), &a, 0, &train, &[])
                .unwrap()
                .predict(&a, &held)
                .unwrap();
            let sb = MlpFoldModel::fit(&cfg(seed), &b, 0, &train, &[])
                .unwrap()
                .predict(&b, &held)
                .unwrap();
            assert_eq!(
                sa, sb,
                "seed {seed}: rows outside the train slice moved the scores"
            );

            let with_extra: Vec<usize> = train.iter().copied().chain(300..400).collect();
            let sc = MlpFoldModel::fit(&cfg(seed), &b, 0, &with_extra, &[])
                .unwrap()
                .predict(&b, &held)
                .unwrap();
            assert!(
                sc != sa,
                "seed {seed}: the extra rows changed nothing even when trained on, \
                 so the assertion above proves nothing"
            );
        }
    }

    #[test]
    fn predict_scores_a_row_the_same_alone_as_in_a_batch() {
        for seed in [7u64, 13, 42, 1234] {
            let (mut feat, y) = toy(150, seed, 0.0);
            for i in (0..300).filter(|i| i % 2 == 1) {
                for j in 0..3 {
                    feat[i * 3 + j] = feat[i * 3 + j] * 50.0 + 500.0;
                }
            }
            let data = dataset(feat, 3, y);
            let (train, held) = split(300);

            let model = MlpFoldModel::fit(&cfg(seed), &data, 0, &train, &[]).unwrap();
            let batched = model.predict(&data, &held).unwrap();
            for (k, &row) in held.iter().enumerate() {
                let alone = model.predict(&data, &[row]).unwrap();
                assert_eq!(
                    alone[0], batched[k],
                    "seed {seed}: row {row} scored differently alone than in a batch, \
                     so `predict` is refitting from the rows it is given"
                );
            }
        }
    }

    #[test]
    fn predict_rejects_a_non_finite_logit_instead_of_returning_it() {
        let (feat, y) = toy(60, 7, 0.0);
        let data = dataset(feat, 3, y);
        let (train, held) = split(120);

        let model = MlpFoldModel::fit(&single(7), &data, 0, &train, &[]).unwrap();
        assert!(
            model
                .predict(&data, &held)
                .unwrap()
                .iter()
                .all(|s| s.is_finite()),
            "the fixture must score finite before the poison, or the assertion below \
             would pass for the wrong reason"
        );

        for (p, _grad, _decay) in model.nets.borrow_mut()[0].params_and_grads() {
            p.fill(f32::NAN);
        }

        let err = model
            .predict(&data, &held)
            .expect_err("a NaN logit must not be returned as a score");
        assert_eq!(
            err,
            MlpFoldError::NonFiniteScore {
                row: held[0],
                n_bad: held.len(),
                scored: held.len(),
            },
            "the error has to name the first offending DATASET row (not its index in \
             the batch) and how many of the batch went bad"
        );
        let msg = err.to_string();
        assert!(
            msg.contains("NON-FINITE") && msg.contains("diverged"),
            "the message must say what happened and where to look: {msg}"
        );
    }

    #[test]
    fn importance_reports_zero_for_culled_columns() {
        for seed in [7u64, 13, 42, 1234] {
            let (base, y) = toy(150, seed, 0.0);
            let mut feat = Vec::with_capacity(300 * 5);
            for i in 0..300 {
                feat.extend_from_slice(&base[i * 3..i * 3 + 3]);
                feat.push(f64::NAN);
                feat.push(7.0);
            }
            let data = dataset(feat, 5, y);
            let (train, _) = split(300);

            let model = MlpFoldModel::fit(&cfg(seed), &data, 0, &train, &[]).unwrap();
            assert_eq!(model.transform().culled(), &[3, 4]);

            let imp = model.importance();
            assert_eq!(imp.len(), 5, "importance must be lane-indexed, full width");
            assert!(
                imp.iter().all(|v| v.is_finite()),
                "seed {seed}: the NAN sentinel would delete the cull report: {imp:?}"
            );
            assert_eq!(imp[3], 0.0, "an all-NaN culled column reports 0.0");
            assert_eq!(imp[4], 0.0, "a constant culled column reports 0.0");
            assert!(
                imp[0] > 0.0 && imp[1] > 0.0 && imp[2] > 0.0,
                "seed {seed}: surviving columns must carry weight, else the zeros \
                 above are vacuous: {imp:?}"
            );
        }
    }

    #[test]
    fn missable_columns_fold_their_companion_into_the_parent_lane() {
        for seed in [7u64, 13, 42] {
            let (mut feat, y) = toy(150, seed, 0.0);
            for i in (0..300).step_by(7) {
                feat[i * 3 + 2] = f64::NAN;
            }
            let data = dataset(feat, 3, y);
            let (train, held) = split(300);

            let model = MlpFoldModel::fit(&cfg(seed), &data, 0, &train, &[]).unwrap();
            assert!(model.transform().culled().is_empty());
            assert_eq!(
                model.transform().width(),
                4,
                "three survivors + one _isna companion"
            );
            assert_eq!(model.transform().isna_lane_of_input(3), Some(2));
            assert_eq!(
                model.transform().isna_lane_of_input(2),
                None,
                "inputs 0..3 are standardized columns, not companions"
            );

            let imp = model.importance();
            assert_eq!(imp.len(), 3);
            assert!(imp.iter().all(|v| v.is_finite() && *v > 0.0), "{imp:?}");

            let scores = model.predict(&data, &held).unwrap();
            assert!(scores.iter().all(|s| s.is_finite()), "seed {seed}");
        }
    }

    #[test]
    fn predict_rejects_a_dataset_of_a_different_width() {
        let (feat, y) = toy(50, 7, 0.0);
        let narrow = dataset(feat.clone(), 3, y.clone());
        let (train, held) = split(100);
        let model = MlpFoldModel::fit(&cfg(7), &narrow, 0, &train, &[]).unwrap();

        let mut wide_feat = Vec::with_capacity(100 * 4);
        for i in 0..100 {
            wide_feat.extend_from_slice(&feat[i * 3..i * 3 + 3]);
            wide_feat.push(i as f64);
        }
        let wide = dataset(wide_feat, 4, y);

        assert_eq!(
            model.predict(&wide, &held),
            Err(MlpFoldError::WidthMismatch { fitted: 3, got: 4 })
        );
        assert!(model.predict(&narrow, &held).is_ok());
    }

    #[test]
    fn refitting_the_same_fold_reproduces_the_scores_exactly() {
        let (feat, y) = toy(200, 42, 0.0);
        let data = dataset(feat, 3, y);
        let (train, held) = split(400);

        let a = MlpFoldModel::fit(&cfg(42), &data, 0, &train, &[]).unwrap();
        let b = MlpFoldModel::fit(&cfg(42), &data, 0, &train, &[]).unwrap();
        assert_eq!(
            a.predict(&data, &held).unwrap(),
            b.predict(&data, &held).unwrap()
        );
        assert_eq!(a.importance(), b.importance());
        assert_eq!(a.outcome(), b.outcome(), "the stopping decision moved");
        assert!(
            a.outcome().best_epoch.is_some(),
            "this train slice ({} rows) is supposed to carve an inner validation \
             slice and choose a best epoch: {:?}",
            train.len(),
            a.outcome()
        );

        let other = MlpFoldModel::fit(&cfg(42), &data, 1, &train, &[]).unwrap();
        assert!(other.predict(&data, &held).unwrap() != a.predict(&data, &held).unwrap());
    }

    #[test]
    fn fit_rejects_a_fully_culled_matrix() {
        let feat = vec![1.0f64; 20 * 2];
        let y: Vec<f64> = (0..20).map(|i| (i % 2) as f64).collect();
        let data = dataset(feat, 2, y);
        let train: Vec<usize> = (0..20).collect();
        let err = MlpFoldModel::fit(&cfg(7), &data, 0, &train, &[]).err();
        assert_eq!(
            err,
            Some(MlpFoldError::NoUsableColumns {
                fold: 0,
                ncols: 2,
                train_rows: 20,
            })
        );
        let msg = err.unwrap().to_string();
        assert!(
            msg.contains("all 2 lane columns were culled") && msg.contains("20 train rows"),
            "the culled-lane message must name the lane width and the row count: {msg}"
        );
    }

    #[test]
    fn an_empty_train_slice_reports_zero_rows_rather_than_blaming_the_cull() {
        let (feat, y) = toy(20, 7, 2.0);
        let data = dataset(feat, 3, y);

        let err = MlpFoldModel::fit(&cfg(7), &data, 2, &[], &[]).err();
        assert_eq!(
            err,
            Some(MlpFoldError::NoUsableColumns {
                fold: 2,
                ncols: 3,
                train_rows: 0,
            })
        );
        let msg = err.unwrap().to_string();
        assert!(
            msg.contains("train slice is EMPTY") && msg.contains("fold 2"),
            "an empty train slice must be reported as such, not as a culled lane: {msg}"
        );

        let (train, _) = split(40);
        assert!(MlpFoldModel::fit(&cfg(7), &data, 2, &train, &[]).is_ok());
    }

    #[test]
    fn the_inner_validation_carve_is_a_deterministic_partition() {
        for len in [0usize, 1, 31, MIN_TRAIN_ROWS_FOR_INNER_VAL - 1] {
            let (fit, val) = inner_val_split(len);
            assert_eq!(fit, (0..len).collect::<Vec<_>>(), "len {len}");
            assert!(
                val.is_empty(),
                "len {len}: nothing may be carved under the floor"
            );
        }

        for len in [
            MIN_TRAIN_ROWS_FOR_INNER_VAL,
            MIN_TRAIN_ROWS_FOR_INNER_VAL + 1,
            201,
            1000,
            76_543,
        ] {
            let (fit, val) = inner_val_split(len);

            assert_eq!(
                (fit.clone(), val.clone()),
                inner_val_split(len),
                "len {len}"
            );

            let mut all: Vec<usize> = fit.iter().chain(val.iter()).copied().collect();
            all.sort_unstable();
            assert_eq!(all, (0..len).collect::<Vec<_>>(), "len {len}");

            assert!(
                val.iter()
                    .all(|k| k % STOPPING_CARVE_STRIDE == STOPPING_CARVE_STRIDE - 1),
                "len {len}: a carved position is off the stride"
            );
            assert!(
                fit.iter()
                    .all(|k| k % STOPPING_CARVE_STRIDE != STOPPING_CARVE_STRIDE - 1),
                "len {len}: a stride position was left in the training set"
            );
            assert_eq!(
                val.len(),
                len / STOPPING_CARVE_STRIDE,
                "len {len}: 20%, exactly"
            );
            assert!(
                val.len() >= MIN_INNER_VAL_ROWS,
                "len {len}: the floor is on the VALIDATION SIZE, and it was not met"
            );
            assert!(fit.contains(&0), "position 0 must train");
        }
    }

    #[test]
    fn inner_validation_rows_are_withheld_from_the_optimizer() {
        let (feat, y) = toy(200, 7, 0.0);
        let data = dataset(feat, 3, y);

        let (train, _) = split(400);
        assert_eq!(train.len(), 200);
        let m = MlpFoldModel::fit(&cfg(7), &data, 0, &train, &[]).unwrap();
        assert_eq!(m.n_train_rows(), 160, "20% of `train` must be withheld");
        assert!(m.outcome().best_val_loss.is_some());

        let held: Vec<usize> = (1..400).step_by(2).collect();
        let outer = MlpFoldModel::fit(&cfg(7), &data, 0, &train, &held).unwrap();
        assert_eq!(outer.n_train_rows(), 200);
        assert!(outer.outcome().best_val_loss.is_some());

        let small: Vec<usize> = (0..100).step_by(2).collect();
        let tiny = MlpFoldModel::fit(&cfg(7), &data, 0, &small, &[]).unwrap();
        assert_eq!(tiny.n_train_rows(), small.len());
        assert_eq!(tiny.outcome().epochs_run, cfg(7).epochs);
        assert_eq!(tiny.outcome().best_epoch, None);

        let off = MlpConfig {
            early_stopping_patience: None,
            ..cfg(7)
        };
        let m_off = MlpFoldModel::fit(&off, &data, 0, &train, &[]).unwrap();
        assert_eq!(m_off.n_train_rows(), 200);
        assert_eq!(m_off.outcome().epochs_run, off.epochs);
        assert!(!m_off.outcome().restored);
    }

    #[test]
    fn progress_reports_each_completed_epoch_including_early_stopping() {
        use std::sync::atomic::{
            AtomicUsize,
            Ordering,
        };

        let (feat, y) = toy(200, 17, 0.0);
        let data = dataset(feat, 3, y);
        let (train, held) = split(400);
        let ticks = AtomicUsize::new(0);
        let advance = || {
            ticks.fetch_add(1, Ordering::Relaxed);
        };

        let model =
            MlpFoldModel::fit_with_progress(&cfg(17), &data, 0, &train, &held, &advance).unwrap();

        let outcomes = model.outcomes();
        assert_eq!(outcomes.len(), cfg(17).ensemble_size.get());
        let epochs_run: usize = outcomes.iter().map(|outcome| outcome.epochs_run).sum();
        assert_eq!(ticks.load(Ordering::Relaxed), epochs_run);
        let units = MlpFoldModel::fit_progress_units(&cfg(17));
        assert_eq!(units, (cfg(17).epochs * cfg(17).ensemble_size.get()) as u64);
        assert!(epochs_run as u64 <= units);
    }

    /// Member 0 of an ensemble is the single-net fit: a one-member model
    /// scores exactly what member 0 of a three-member model scores.
    #[test]
    fn a_one_member_ensemble_scores_exactly_as_member_zero() {
        let (feat, y) = toy(200, 42, 0.0);
        let data = dataset(feat, 3, y);
        let (train, held) = split(400);
        let three = MlpConfig {
            ensemble_size: NonZeroUsize::new(3).unwrap(),
            ..cfg(42)
        };

        let one = MlpFoldModel::fit(&single(42), &data, 1, &train, &[]).unwrap();
        let ensemble = MlpFoldModel::fit(&three, &data, 1, &train, &[]).unwrap();
        assert_eq!(
            one.predict(&data, &held).unwrap(),
            ensemble.member_logits(&data, &held, 0)
        );
        assert_eq!(one.outcome(), ensemble.outcome());
    }

    /// Members train on their own threads; which one finishes first must not
    /// change any member's weights, the member order, or the mean.
    #[test]
    fn a_parallel_ensemble_fit_is_bit_reproducible() {
        let (feat, y) = toy(200, 29, 0.0);
        let data = dataset(feat, 3, y);
        let (train, held) = split(400);
        let four = MlpConfig {
            ensemble_size: NonZeroUsize::new(4).unwrap(),
            ..cfg(29)
        };

        let first = MlpFoldModel::fit(&four, &data, 2, &train, &[]).unwrap();
        let second = MlpFoldModel::fit(&four, &data, 2, &train, &[]).unwrap();
        assert_eq!(first.outcomes(), second.outcomes());
        for member in 0..4 {
            let a: Vec<u64> = first
                .member_logits(&data, &held, member)
                .iter()
                .map(|logit| logit.to_bits())
                .collect();
            let b: Vec<u64> = second
                .member_logits(&data, &held, member)
                .iter()
                .map(|logit| logit.to_bits())
                .collect();
            assert_eq!(a, b, "member {member}");
        }
    }

    #[test]
    fn an_ensemble_scores_the_mean_of_distinct_member_logits() {
        let (feat, y) = toy(200, 13, 0.0);
        let data = dataset(feat, 3, y);
        let (train, held) = split(400);
        let three = MlpConfig {
            ensemble_size: NonZeroUsize::new(3).unwrap(),
            ..cfg(13)
        };

        let model = MlpFoldModel::fit(&three, &data, 0, &train, &[]).unwrap();
        assert_eq!(model.outcomes().len(), 3);
        let members: Vec<Vec<f64>> = (0..3)
            .map(|member| model.member_logits(&data, &held, member))
            .collect();
        assert_ne!(members[0], members[1], "members 0 and 1 share an init");
        assert_ne!(members[1], members[2], "members 1 and 2 share an init");
        assert_ne!(members[0], members[2], "members 0 and 2 share an init");

        let mean: Vec<f64> = (0..held.len())
            .map(|i| (members[0][i] + members[1][i] + members[2][i]) / 3.0)
            .collect();
        assert_eq!(model.predict(&data, &held).unwrap(), mean);
    }

    #[test]
    fn optional_poisson_measurement_first_missing_at_prediction_is_neutral() {
        use crate::scoring::blocks::poisson::PoissonEvidence;
        let names = [Arc::from("llr"), Arc::from("ratio"), Arc::from("missing")];
        let observed = [1., 2., 3., 4., 5., 6.];
        let transform = ColumnTransform::fit(&observed, 3, &[0, 1]);
        assert_eq!(transform.width(), 3);
        let absent = PoissonEvidence::MISSING.linear_feature_array();
        let mut out = [f32::NAN; 3];
        transform_row(&transform, &names, 2, &absent, &mut out);
        assert_eq!(out, [0.0; 3]);
    }

    #[test]
    #[should_panic(expected = "non-finite MLP input at row 3, feature x")]
    fn an_infinite_observation_cannot_be_imputed_even_with_a_companion() {
        let transform = ColumnTransform::fit(&[0., 1., f64::NAN], 1, &[0, 1, 2]);
        assert_eq!(transform.width(), 2);
        transform_row(
            &transform,
            &[Arc::from("x")],
            3,
            &[f64::INFINITY],
            &mut [0.; 2],
        );
    }

    #[test]
    #[should_panic(expected = "infinite MLP input at training row 0, lane 0")]
    fn infinity_cannot_be_culled_as_an_absent_column() {
        let _ = ColumnTransform::fit(&[f64::NEG_INFINITY], 1, &[0]);
    }

    #[test]
    #[should_panic(expected = "non-finite MLP input at row 2, feature x")]
    fn finite_f64_that_overflows_standardized_f32_fails() {
        let transform = ColumnTransform::fit(&[0., 1.], 1, &[0, 1]);
        transform_row(&transform, &[Arc::from("x")], 2, &[f64::MAX], &mut [0.]);
    }

    #[test]
    fn an_outer_validation_slice_under_the_floor_is_ignored() {
        for seed in [7u64, 13, 42] {
            let (feat, y) = toy(200, seed, 0.0);
            let data = dataset(feat, 3, y);
            let (train, held) = split(400);
            assert_eq!(train.len(), 200);

            let stride = held.len() / MIN_INNER_VAL_ROWS;
            let spread: Vec<usize> = held
                .iter()
                .copied()
                .step_by(stride)
                .take(MIN_INNER_VAL_ROWS)
                .collect();
            assert_eq!(spread.len(), MIN_INNER_VAL_ROWS);
            assert!(
                spread.iter().any(|&i| data.is_decoy(i))
                    && spread.iter().any(|&i| !data.is_decoy(i)),
                "seed {seed}: the validation slice must carry both classes"
            );

            let none = MlpFoldModel::fit(&cfg(seed), &data, 0, &train, &[]).unwrap();
            let under: Vec<usize> = spread
                .iter()
                .copied()
                .take(MIN_INNER_VAL_ROWS - 1)
                .collect();
            let floored = MlpFoldModel::fit(&cfg(seed), &data, 0, &train, &under).unwrap();
            assert_eq!(
                floored.n_train_rows(),
                160,
                "seed {seed}: an under-floor outer slice must fall through to the inner carve"
            );
            assert_eq!(
                floored.predict(&data, &held).unwrap(),
                none.predict(&data, &held).unwrap(),
                "seed {seed}: an ignored outer slice must give the `val = &[]` fit exactly"
            );
            assert_eq!(floored.outcome(), none.outcome(), "seed {seed}");

            let used = MlpFoldModel::fit(&cfg(seed), &data, 0, &train, &spread).unwrap();
            assert_eq!(
                used.n_train_rows(),
                200,
                "seed {seed}: a slice AT the floor is usable, so no carve and every row trains"
            );
            assert!(used.outcome().best_val_loss.is_some(), "seed {seed}");
        }
    }
}
