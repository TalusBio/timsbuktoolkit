//! Per-cycle traces of one extraction: one infallible fill into worker-owned
//! buffers, and the borrowed view of the filled series.
//!
//! [`TraceBuffers::fill`] computes every per-cycle series the consumers read:
//! the fused fragment pass (cosine, Scribe, lazyscore, log-intensity), the MS1
//! precursor trace, the two derived profiles (cos³ × intensity and Scribe ×
//! intensity) and `apex_profile`. The [`TraceSpec`] decides only smoothing:
//! with [`Smoothing::SavGol7`] the fill also smooths the fragment rows,
//! precursor trace and cosine profile into buffers that only such workers
//! own, and the returned [`Filled`] view carries all three or none.

use serde::{
    Deserialize,
    Serialize,
};
use timsquery::traits::KeyLike;

use super::apex_finding::Extraction;
use super::denoise::{
    SmoothedView,
    SmoothingBuffers,
};
use super::params::ProfileParams;
use crate::scoring::apex_dsp::SCRIBE_FLOOR;

/// Main scoring's smoothing when `[scoring.main] smoothing` (or its legacy
/// spelling `[analysis] denoise_traces`) is not given.
pub const MAIN_SMOOTHING: Smoothing = Smoothing::SavGol7;

/// Whether a consumer's fill also produces the smoothed view. Serialized as
/// `"off"` and `"savgol7"`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Smoothing {
    #[serde(rename = "off")]
    Off,
    /// Seven-cycle quadratic Savitzky-Golay over fragment rows and the
    /// precursor trace, and the cosine profile rebuilt from the smoothed rows.
    #[serde(rename = "savgol7")]
    SavGol7,
}

/// The only consumer-dependent part of a fill. Deserialized as
/// `[scoring.main]`, so an omitted `smoothing` is [`MAIN_SMOOTHING`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TraceSpec {
    #[serde(default = "main_smoothing")]
    pub smoothing: Smoothing,
    #[serde(default)]
    pub profile: ProfileParams,
}

fn main_smoothing() -> Smoothing {
    MAIN_SMOOTHING
}

impl TraceSpec {
    /// `smoothing` with the shipping apex-profile knobs.
    #[must_use]
    pub fn new(smoothing: Smoothing) -> Self {
        Self {
            smoothing,
            profile: ProfileParams::default(),
        }
    }
}

/// Every per-cycle series of one fill, on the extraction's cycle axis.
#[derive(Debug, Clone)]
pub struct ElutionTraces {
    /// Cosine similarity with sqrt-transformed expected intensities.
    cosine_trace: Vec<f32>,
    /// Lazyscore; also the series rise/fall and the baseline read.
    ms2_lazyscore: Vec<f32>,
    ms2_scribe: Vec<f32>,
    /// `log1p(sum(fragment intensities))`.
    ms2_log_intensity: Vec<f32>,
    /// Summed precursor intensity over keys >= 0.
    ms1_precursor_trace: Vec<f32>,
    /// Composite profile the finder picks on.
    apex_profile: Vec<f32>,
    /// `cosine³ × log-intensity`.
    cosine_profile: Vec<f32>,
    /// `scribe × log-intensity`.
    scribe_profile: Vec<f32>,
}

impl ElutionTraces {
    fn with_capacity(capacity: usize) -> Self {
        Self {
            cosine_trace: Vec::with_capacity(capacity),
            ms2_lazyscore: Vec::with_capacity(capacity),
            ms2_scribe: Vec::with_capacity(capacity),
            ms2_log_intensity: Vec::with_capacity(capacity),
            ms1_precursor_trace: Vec::with_capacity(capacity),
            apex_profile: Vec::with_capacity(capacity),
            cosine_profile: Vec::with_capacity(capacity),
            scribe_profile: Vec::with_capacity(capacity),
        }
    }

    /// Zeroes every series at `len` cycles; grows only past the capacity.
    fn reset(&mut self, len: usize) {
        for series in [
            &mut self.cosine_trace,
            &mut self.ms2_lazyscore,
            &mut self.ms2_scribe,
            &mut self.ms2_log_intensity,
            &mut self.ms1_precursor_trace,
            &mut self.apex_profile,
            &mut self.cosine_profile,
            &mut self.scribe_profile,
        ] {
            series.clear();
            series.resize(len, 0.0);
        }
    }

    /// Cycles in the fill.
    #[must_use]
    pub fn len(&self) -> usize {
        self.apex_profile.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.apex_profile.is_empty()
    }

    #[must_use]
    pub fn cosine_trace(&self) -> &[f32] {
        &self.cosine_trace
    }

    #[must_use]
    pub fn ms2_lazyscore(&self) -> &[f32] {
        &self.ms2_lazyscore
    }

    #[must_use]
    pub fn ms2_scribe(&self) -> &[f32] {
        &self.ms2_scribe
    }

    #[must_use]
    pub fn ms2_log_intensity(&self) -> &[f32] {
        &self.ms2_log_intensity
    }

    #[must_use]
    pub fn ms1_precursor_trace(&self) -> &[f32] {
        &self.ms1_precursor_trace
    }

    #[must_use]
    pub fn apex_profile(&self) -> &[f32] {
        &self.apex_profile
    }

    #[must_use]
    pub fn cosine_profile(&self) -> &[f32] {
        &self.cosine_profile
    }

    #[must_use]
    pub fn scribe_profile(&self) -> &[f32] {
        &self.scribe_profile
    }

    /// Traces holding only `apex_profile` and `ms2_lazyscore`, for finder and
    /// rival tests.
    #[cfg(test)]
    pub(crate) fn for_tests(apex_profile: &[f32], ms2_lazyscore: &[f32]) -> Self {
        assert_eq!(apex_profile.len(), ms2_lazyscore.len());
        let mut traces = Self::with_capacity(apex_profile.len());
        traces.reset(apex_profile.len());
        traces.apex_profile.copy_from_slice(apex_profile);
        traces.ms2_lazyscore.copy_from_slice(ms2_lazyscore);
        traces
    }

    /// The series a viewer lists, with their serialized labels.
    pub fn iter_scores(&self) -> impl Iterator<Item = (&'static str, &[f32])> + '_ {
        [
            ("cosine_trace", self.cosine_trace.as_slice()),
            ("ms2_lazyscore", self.ms2_lazyscore.as_slice()),
            ("ms2_scribe", self.ms2_scribe.as_slice()),
            ("ms2_log_intensity", self.ms2_log_intensity.as_slice()),
            ("ms1_precursor_trace", self.ms1_precursor_trace.as_slice()),
            ("apex_profile", self.apex_profile.as_slice()),
        ]
        .into_iter()
    }
}

/// Per-cycle accumulators of the fused fragment pass. The smoothing pass
/// reuses three of them and the Scribe weights.
#[derive(Debug)]
struct FillScratch {
    /// Cosine numerator: sum(obs * sqrt(exp)) per cycle.
    dot: Vec<f32>,
    /// Cosine denominator: sum(obs^2) per cycle.
    norm_sq: Vec<f32>,
    /// Scribe: sum(sqrt(obs)) per cycle.
    sqrt_sum: Vec<f32>,
    /// Reciprocal of `sqrt_sum`, or 0.0 where that sum is 0.0 (an empty
    /// cycle). Scribe's row loop walks the cycle axis once per retained
    /// fragment, so the division is folded out into this buffer first.
    inv_sqrt_sum: Vec<f32>,
    /// Log-intensity: sum(obs) per cycle (finalized as log1p).
    raw_sum: Vec<f32>,
    /// Scribe weights `(row, sqrt(expected))`, one per fragment with a
    /// positive prediction, in row order.
    pred_norms: Vec<(u32, f32)>,
}

impl FillScratch {
    fn new(capacity: usize, max_frags: usize) -> Self {
        Self {
            dot: vec![0.0; capacity],
            norm_sq: vec![0.0; capacity],
            sqrt_sum: vec![0.0; capacity],
            inv_sqrt_sum: vec![0.0; capacity],
            raw_sum: vec![0.0; capacity],
            pred_norms: Vec::with_capacity(max_frags),
        }
    }

    fn reset(&mut self, len: usize) {
        for buffer in [
            &mut self.dot,
            &mut self.norm_sq,
            &mut self.sqrt_sum,
            &mut self.inv_sqrt_sum,
            &mut self.raw_sum,
        ] {
            buffer.fill(0.0);
            buffer.resize(len, 0.0);
        }
        self.pred_norms.clear();
    }
}

/// One worker's trace buffers, allocated once for the run's cycle count and
/// reused for every extraction it fills.
#[derive(Debug)]
pub struct TraceBuffers {
    traces: ElutionTraces,
    scratch: FillScratch,
    /// `Some` exactly when the spec smooths.
    smoothing: Option<SmoothingBuffers>,
    profile: ProfileParams,
}

impl TraceBuffers {
    /// Buffers for extractions of up to `cycle_capacity` cycles and
    /// `max_frags` fragment rows. Smoothing buffers are allocated only when
    /// `spec` smooths, and then `max_frags` is at most
    /// [`TOP_N_FRAGMENTS`](super::pipeline::TOP_N_FRAGMENTS).
    #[must_use]
    pub fn new(spec: TraceSpec, cycle_capacity: usize, max_frags: usize) -> Self {
        let smoothing = match spec.smoothing {
            Smoothing::Off => None,
            Smoothing::SavGol7 => Some(SmoothingBuffers::new(cycle_capacity, max_frags)),
        };
        Self {
            traces: ElutionTraces::with_capacity(cycle_capacity),
            scratch: FillScratch::new(cycle_capacity, max_frags),
            smoothing,
            profile: spec.profile,
        }
    }

    /// Whether this worker's fills produce a smoothed view.
    #[must_use]
    pub fn smooths(&self) -> bool {
        self.smoothing.is_some()
    }

    /// Fills every series for `extraction`, O(fragments x cycles), and
    /// returns the view of this fill. The smoothed view is present only when
    /// the spec smooths and smoothing succeeded on this extraction.
    #[cfg_attr(
        feature = "instrumentation",
        tracing::instrument(skip_all, level = "trace")
    )]
    pub fn fill<'a, K: KeyLike>(&'a mut self, extraction: &'a Extraction<K>) -> Filled<'a, K> {
        let Self {
            traces,
            scratch,
            smoothing,
            profile,
        } = self;
        let cycles = extraction.chromatograms.num_cycles();
        traces.reset(cycles);
        scratch.reset(cycles);
        fused_fragment_pass(traces, scratch, extraction);
        fill_profiles(traces, profile);

        let smoothed = smoothing.as_mut().and_then(|buffers| {
            // Asserts that the fragment and precursor axes agree.
            let _ = extraction.chromatograms.cycle_offset();
            buffers.refill(
                &extraction.chromatograms.fragments,
                &traces.ms1_precursor_trace,
                &scratch.pred_norms,
                [&mut scratch.dot, &mut scratch.norm_sq, &mut scratch.raw_sum],
            )
        });
        let traces: &'a ElutionTraces = traces;
        assert_eq!(traces.len(), cycles);
        Filled {
            extraction,
            traces,
            smoothed,
        }
    }
}

/// The series of one fill, bound to the extraction they were filled from.
pub struct Filled<'a, K: KeyLike> {
    extraction: &'a Extraction<K>,
    traces: &'a ElutionTraces,
    smoothed: Option<SmoothedView<'a>>,
}

impl<K: KeyLike> Clone for Filled<'_, K> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<K: KeyLike> Copy for Filled<'_, K> {}

impl<'a, K: KeyLike> Filled<'a, K> {
    #[must_use]
    pub fn extraction(&self) -> &'a Extraction<K> {
        self.extraction
    }

    #[must_use]
    pub fn traces(&self) -> &'a ElutionTraces {
        self.traces
    }

    /// Whether this fill carries the smoothed view.
    #[must_use]
    pub fn is_smoothed(&self) -> bool {
        self.smoothed.is_some()
    }

    pub(crate) fn smoothed(&self) -> Option<SmoothedView<'a>> {
        self.smoothed
    }
}

/// Assert that a slice spans the cycle axis before it is zipped with another.
/// `zip` and the chunked loops truncate to the shortest side instead of
/// complaining, so a mismatch would silently drop cycles from an accumulator.
/// Both sides are checked: the extraction's rows and the trace buffers that
/// receive them.
#[inline]
#[track_caller]
fn assert_cycle_width(width: usize, n_cycles: usize) {
    assert_eq!(
        width, n_cycles,
        "cycle-axis width mismatch: {width} != {n_cycles}"
    );
}

/// Chunk-8 vectorized accumulator for the fused pass's 4 cheap per-cycle
/// accumulators (dot-product, norm-sq, sqrt-sum, raw-sum).
///
/// `v = intensity.max(0.0)` zeroes a non-positive cell's contribution to all
/// four; chromatograms are peak-intensity sums, so negative cells are not
/// expected in the first place.
///
/// Width 8 rather than 16: the micro-bench plateau starts at 8.
///
/// All five slices must span the cycle axis.
#[inline]
fn accumulate_pass1_chunks(
    chrom: &[f32],
    sqrt_exp: f32,
    ms2_dot_prod: &mut [f32],
    ms2_norm_sq_obs: &mut [f32],
    sqrt_sum: &mut [f32],
    raw_sum: &mut [f32],
) {
    assert_cycle_width(ms2_dot_prod.len(), chrom.len());
    assert_cycle_width(ms2_norm_sq_obs.len(), chrom.len());
    assert_cycle_width(sqrt_sum.len(), chrom.len());
    assert_cycle_width(raw_sum.len(), chrom.len());

    let (c_ch, c_tail) = chrom.as_chunks::<8>();
    let (d_ch, d_tail) = ms2_dot_prod.as_chunks_mut::<8>();
    let (n_ch, n_tail) = ms2_norm_sq_obs.as_chunks_mut::<8>();
    let (s_ch, s_tail) = sqrt_sum.as_chunks_mut::<8>();
    let (r_ch, r_tail) = raw_sum.as_chunks_mut::<8>();
    for ((((c, d), n), s), r) in c_ch.iter().zip(d_ch).zip(n_ch).zip(s_ch).zip(r_ch) {
        for k in 0..8 {
            let v = c[k].max(0.0);
            d[k] += v * sqrt_exp;
            n[k] += v * v;
            s[k] += v.sqrt();
            r[k] += v;
        }
    }
    for ((((c, d), n), s), r) in c_tail
        .iter()
        .zip(d_tail)
        .zip(n_tail)
        .zip(s_tail)
        .zip(r_tail)
    {
        let v = c.max(0.0);
        *d += v * sqrt_exp;
        *n += v * v;
        *s += v.sqrt();
        *r += v;
    }
}

/// Single pass over the fragment rows: cosine (sqrt-transformed expected),
/// Scribe, lazyscore and log-intensity, then the precursor trace.
#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
fn fused_fragment_pass<K: KeyLike>(
    traces: &mut ElutionTraces,
    scratch: &mut FillScratch,
    extraction: &Extraction<K>,
) {
    let collector = &extraction.chromatograms;
    let n_cycles = collector.num_cycles();
    assert_cycle_width(traces.len(), n_cycles);

    // Sum of sqrt(expected) for cosine norm: ||sqrt(exp)||^2 = sum(exp)
    let mut ms2_sum_exp = 0.0f32;
    let mut pred_sqrt_sum = 0.0f32;

    for (row_idx, ((key, _mz), chrom)) in collector.fragments.iter_mzs().enumerate() {
        let expected = extraction
            .expected_intensities
            .get_fragment(key)
            .unwrap_or(0.0);

        if expected <= 0.0 {
            continue;
        }

        let sqrt_exp = expected.sqrt();
        ms2_sum_exp += expected;
        let row_idx = u32::try_from(row_idx).expect("fragment row index fits u32");
        scratch.pred_norms.push((row_idx, sqrt_exp));
        pred_sqrt_sum += sqrt_exp;

        // Lazyscore. `max(1.0)` sends every non-positive cell to ln(1) = 0.
        assert_cycle_width(chrom.len(), n_cycles);
        for (dst, &intensity) in traces.ms2_lazyscore.iter_mut().zip(chrom.iter()) {
            *dst += intensity.max(1.0).ln();
        }

        accumulate_pass1_chunks(
            chrom,
            sqrt_exp,
            &mut scratch.dot,
            &mut scratch.norm_sq,
            &mut scratch.sqrt_sum,
            &mut scratch.raw_sum,
        );
    }

    // Finalize cosine, lazyscore, log-intensity
    let norm_sqrt_exp = ms2_sum_exp.sqrt(); // ||sqrt(exp)|| = sqrt(sum(exp))
    for i in 0..n_cycles {
        traces.ms2_lazyscore[i] = crate::utils::math::lnfact_f32(traces.ms2_lazyscore[i]);

        let obs_norm = scratch.norm_sq[i].sqrt();
        traces.cosine_trace[i] = if obs_norm > 0.0 && norm_sqrt_exp > 0.0 {
            (scratch.dot[i] / (obs_norm * norm_sqrt_exp)).clamp(1e-3, 1.0)
        } else {
            1e-3
        };

        traces.ms2_log_intensity[i] = scratch.raw_sum[i].ln_1p();
    }

    finalize_scribe(traces, scratch, extraction, pred_sqrt_sum);

    for ((key, _mz), chrom) in collector.precursors.iter_mzs() {
        if *key < 0 {
            continue; // Skip decoy isotope keys
        }
        // Clamped, so a non-positive cell adds nothing.
        assert_cycle_width(chrom.len(), n_cycles);
        for (dst, &intensity) in traces.ms1_precursor_trace.iter_mut().zip(chrom.iter()) {
            *dst += intensity.max(0.0);
        }
    }
}

/// Scribe: `-ln(sse)` of the normalized sqrt intensities against the
/// normalized sqrt predictions; [`SCRIBE_FLOOR`] on empty cycles.
fn finalize_scribe<K: KeyLike>(
    traces: &mut ElutionTraces,
    scratch: &mut FillScratch,
    extraction: &Extraction<K>,
    pred_sqrt_sum: f32,
) {
    let n_cycles = traces.len();
    if !(pred_sqrt_sum > 0.0 && !scratch.pred_norms.is_empty()) {
        traces.ms2_scribe.fill(SCRIBE_FLOOR);
        return;
    }
    for entry in scratch.pred_norms.iter_mut() {
        entry.1 /= pred_sqrt_sum;
    }

    // One reciprocal per cycle, so the row loop below -- which walks the
    // cycle axis once per retained fragment -- multiplies instead of
    // dividing. Zero stays zero, marking the cycles that finalize floors.
    for (inv, &ss) in scratch.inv_sqrt_sum.iter_mut().zip(scratch.sqrt_sum.iter()) {
        *inv = if ss == 0.0 { 0.0 } else { ss.recip() };
    }

    // Accumulate SSE. A non-positive cell contributes
    // `sqrt(max(0, x)) * inv == 0`, and empty cycles (`inv == 0`) accumulate
    // `pred_norm_i^2` that finalize discards for SCRIBE_FLOOR.
    for &(row_idx, pred_norm_i) in scratch.pred_norms.iter() {
        let row = extraction
            .chromatograms
            .fragments
            .get_row_idx(usize::try_from(row_idx).expect("fragment row index fits usize"))
            .expect("row_idx from enumeration must be valid");
        assert_cycle_width(row.len(), n_cycles);
        for ((dst, &intensity), &inv) in traces
            .ms2_scribe
            .iter_mut()
            .zip(row.iter())
            .zip(scratch.inv_sqrt_sum.iter())
        {
            let diff = intensity.max(0.0).sqrt() * inv - pred_norm_i;
            *dst += diff * diff;
        }
    }

    for (scribe, &inv) in traces
        .ms2_scribe
        .iter_mut()
        .zip(scratch.inv_sqrt_sum.iter())
    {
        if inv == 0.0 {
            *scribe = SCRIBE_FLOOR;
        } else {
            let sse = scribe.max(f32::EPSILON);
            *scribe = -sse.ln();
        }
    }
}

/// The derived profiles and the apex profile.
///
/// apex_profile(t) = C(t) * (s_ratio + S_norm(t)), then optional gaussian blur.
/// where C(t) = cosine(t)^cos_pow * I(t)^i_exp   (see ProfileParams)
///       S(t) = scribe(t) * I(t)                 (the Scribe profile)
///       S_norm = (S - min(S)) / (max(S) - min(S))
#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
fn fill_profiles(traces: &mut ElutionTraces, profile: &ProfileParams) {
    let len = traces.len();
    let mut s_min = f32::INFINITY;
    let mut s_max = f32::NEG_INFINITY;
    for i in 0..len {
        let cos = traces.cosine_trace[i];
        let intensity = traces.ms2_log_intensity[i];
        traces.cosine_profile[i] = cos * cos * cos * intensity;
        let s = traces.ms2_scribe[i] * intensity;
        traces.scribe_profile[i] = s;
        s_min = s_min.min(s);
        s_max = s_max.max(s);
    }

    let s_range = s_max - s_min;
    for i in 0..len {
        let cos = traces.cosine_trace[i];
        let intensity = traces.ms2_log_intensity[i];
        let c = cos.powf(profile.cos_pow.get()) * intensity.powf(profile.i_exp.get());
        let s = traces.scribe_profile[i];
        let s_norm = if s_range > 0.0 {
            (s - s_min) / s_range
        } else {
            0.5 // Degrade to cosine-only when scribe is constant
        };
        traces.apex_profile[i] = c * (profile.s_ratio.get() + s_norm);
    }

    for _ in 0..profile.blur_passes.get() {
        gaussblur_in_place(&mut traces.apex_profile);
    }
}

/// Applies a 1D Gaussian blur in-place.
fn gaussblur_in_place(x: &mut [f32]) {
    let len = x.len();
    if len < 3 {
        return;
    }
    const W_SIDE: f32 = 0.5;
    const W_CENTER: f32 = 1.0;
    const NORM: f32 = 2.0;

    let mut prev_val = x[0];
    x[0] = (x[0] * 1.5 + x[1] * 0.5) / NORM;

    for i in 1..len - 1 {
        let current_val = x[i];
        x[i] = (prev_val * W_SIDE + current_val * W_CENTER + x[i + 1] * W_SIDE) / NORM;
        prev_val = current_val;
    }
    x[len - 1] = (x[len - 1] * 1.5 + prev_val * 0.5) / NORM;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scoring::apex_finding::tests::extraction;

    /// The backing allocations of the smoothing buffers.
    fn smoothing_pointers(buffers: &TraceBuffers) -> (*const f32, *const f32, *const f32) {
        buffers
            .smoothing
            .as_ref()
            .expect("smoothing worker")
            .pointers()
    }

    #[test]
    fn off_specs_allocate_no_smoothing_buffers() {
        assert!(!TraceBuffers::new(TraceSpec::new(Smoothing::Off), 64, 8).smooths());
        assert!(TraceBuffers::new(TraceSpec::new(Smoothing::SavGol7), 64, 8).smooths());
    }

    #[test]
    fn smoothed_view_is_all_or_nothing_and_reuses_its_buffers() {
        let long = extraction(
            &[0.0, 0.0, 2.0, 0.0, 21.0, 0.0, 2.0, 0.0, 0.0],
            &[7.0, 0.0, 0.0, 0.0, 8.0, 0.0, 0.0, 0.0, 0.0],
        );
        let short = extraction(&[0.0, 17.0, 2.0, 0.0, 1.0, 0.0], &[0.0; 6]);
        let non_finite = extraction(&[f32::INFINITY; 9], &[0.0; 9]);
        let non_finite_precursor = extraction(&[1.0; 9], &[f32::INFINITY; 9]);
        let mut buffers = TraceBuffers::new(TraceSpec::new(Smoothing::SavGol7), 9, 1);
        let allocations = smoothing_pointers(&buffers);

        // Valid, then each fallback, then valid again: same backing buffers.
        let valid = buffers.fill(&long);
        assert!(valid.is_smoothed());
        let view = valid.smoothed().unwrap();
        assert_eq!(view.fragments.ncols(), 9);
        assert_eq!(view.precursor.len(), 9);
        assert_eq!(view.cosine.len(), 9);
        assert!(!buffers.fill(&short).is_smoothed(), "under seven cycles");
        assert!(!buffers.fill(&non_finite).is_smoothed(), "non-finite rows");
        assert!(
            !buffers.fill(&non_finite_precursor).is_smoothed(),
            "non-finite precursor"
        );
        assert!(buffers.fill(&long).is_smoothed());
        assert_eq!(smoothing_pointers(&buffers), allocations);

        // A fallback fill still fills every raw series.
        let raw = buffers.fill(&short);
        assert_eq!(raw.traces().len(), 6);
        assert_eq!(argmax_of(raw.traces().ms2_lazyscore()), 1);
    }

    #[test]
    fn a_refill_after_a_longer_one_leaves_no_stale_cycles() {
        let long = extraction(&[1.0, 4.0, 9.0, 4.0, 1.0, 0.0, 0.0, 0.0], &[0.0; 8]);
        let short = extraction(&[2.0, 5.0, 2.0], &[0.0; 3]);
        let mut reused = TraceBuffers::new(TraceSpec::new(Smoothing::Off), 8, 1);
        let mut fresh = TraceBuffers::new(TraceSpec::new(Smoothing::Off), 8, 1);
        let _ = reused.fill(&long);
        let reused = reused.fill(&short).traces().clone();
        let fresh = fresh.fill(&short).traces();
        for ((label, left), (_, right)) in reused.iter_scores().zip(fresh.iter_scores()) {
            assert_eq!(left, right, "{label}");
        }
        assert_eq!(reused.cosine_profile(), fresh.cosine_profile());
        assert_eq!(reused.scribe_profile(), fresh.scribe_profile());
    }

    /// The largest accepted knobs keep the apex profile finite even at the
    /// largest intensity an `f32` holds.
    #[test]
    fn largest_profile_knobs_keep_the_profile_finite() {
        use crate::scoring::params::NonNegative;
        let max = NonNegative::new(NonNegative::MAX).unwrap();
        let spec = TraceSpec {
            smoothing: Smoothing::Off,
            profile: ProfileParams {
                cos_pow: max,
                i_exp: max,
                s_ratio: max,
                ..ProfileParams::default()
            },
        };
        let huge = extraction(&[1.0, f32::MAX, 1.0, f32::MAX / 2.0, 1.0], &[0.0; 5]);
        let mut buffers = TraceBuffers::new(spec, 5, 1);
        let filled = buffers.fill(&huge);
        let profile = filled.traces().apex_profile();
        assert_eq!(profile.len(), 5);
        assert!(profile.iter().all(|v| v.is_finite()), "{profile:?}");
        assert!(profile.iter().any(|v| *v > 0.0), "{profile:?}");
    }

    fn argmax_of(values: &[f32]) -> usize {
        crate::scoring::apex_dsp::argmax(values)
    }
}
