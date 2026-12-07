use indicatif::ProgressIterator;
use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex,
};
use timsquery::models::FlatIdx;
use timsquery::models::aggregators::spectrum_agg::ObservedSpectrum;
use timsquery::models::tolerance::RtTolerance;
use timsquery::traits::Target;
use timsquery::{
    ChromatogramCollector,
    ExtractionQuery,
    MzMobilityStatsCollector,
    PeakTolerance,
    ResolvedRt,
    RtSelection,
    SpectralCollector,
    Tolerance,
};
use timsseek::data_sources::reference_library::{
    MAX_FRAGMENTS,
    MAX_PRECURSORS,
    ReferenceLibrary,
};
use timsseek::rt_calibration::{
    CALIBRANT_WEIGHT,
    CalibRtError,
    CalibratedGrid,
    CalibrationResult,
    DerivationParams,
    ErrorStats,
    LibraryRT,
    MzErrorSamples,
    Point,
    RTCalibration,
    RidgePlacement,
    RidgeSummary,
    ridge_placement,
};
use timsseek::scoring::blocks::poisson::{
    CalibrantGainScratch,
    GAIN_STENCIL_HALF_CYCLES,
};
use timsseek::scoring::offsets::MzMobilityOffsets;
use timsseek::scoring::pipeline::Scorer;
use timsseek::scoring::timings::{
    TimedStep,
    make_progress_bar,
};
use timsseek::scoring::{
    CALIBRANT_HEAP_GROUPS,
    CALIBRANT_RT_BANDS,
    CalibrantCandidate,
    CalibrationConfig,
    QueryBounds,
    StratifiedCalibrantHeaps,
};
use timsseek::{
    IonAnnot,
    ScorerQueriable,
};
use tracing::{
    info,
    warn,
};

/// Lookup from `(precursor m/z * 100, precursor charge)` to the main speclib's
/// entries in that bucket: `(library RT seconds, sorted fragment m/z * 100)`.
/// Used to re-anchor a separate calibration library onto the main library's
/// iRT axis via shared-fragment matching.
pub(super) type PrecursorFragmentLookup =
    std::collections::HashMap<(i64, u8), Vec<(f32, Vec<i64>)>>;

pub(super) fn build_precursor_fragment_lookup(
    speclib: &ReferenceLibrary,
) -> PrecursorFragmentLookup {
    let mut map: PrecursorFragmentLookup = std::collections::HashMap::new();
    for item in speclib.iter().filter(|q| q.library_rt().is_some()) {
        let mz_key = (item.mono_precursor_mz() * 100.0).round() as i64;
        let charge = item.precursor_charge();
        let mut frag_mzs: Vec<i64> = item
            .iter_fragments_refs()
            .map(|(_, mz)| (mz * 100.0).round() as i64)
            .collect();
        frag_mzs.sort_unstable();
        map.entry((mz_key, charge))
            .or_default()
            .push((item.library_rt().map_or(f32::NAN, |r| r.0), frag_mzs));
    }
    info!(
        "Built precursor+fragment lookup with {} unique (mz, charge) buckets from main speclib",
        map.len()
    );
    map
}

fn library_rt_for_candidate(
    candidate: &CalibrantCandidate,
    phase1_lib: &ReferenceLibrary,
    main_lookup: Option<&PrecursorFragmentLookup>,
) -> Option<f64> {
    let Some(lookup) = main_lookup else {
        return candidate
            .library_rt
            .0
            .is_finite()
            .then_some(candidate.library_rt.0 as f64);
    };
    let calib_item = phase1_lib.item_at(candidate.speclib_index);
    let mz_key = (calib_item.mono_precursor_mz() * 100.0).round() as i64;
    let charge = calib_item.precursor_charge();
    let bucket = lookup.get(&(mz_key, charge))?;

    let mut calib_frags: Vec<i64> = calib_item
        .iter_fragments_refs()
        .map(|(_, mz)| (mz * 100.0).round() as i64)
        .collect();
    calib_frags.sort_unstable();

    bucket
        .iter()
        .filter_map(|(main_rt, main_frags)| {
            let shared = count_shared_fragments(&calib_frags, main_frags);
            (shared >= MIN_SHARED_FRAGMENTS).then_some((shared, *main_rt))
        })
        .min_by(|a, b| b.0.cmp(&a.0).then(a.1.total_cmp(&b.1)))
        .map(|(_, rt)| rt as f64)
}

/// Fixed so a run and its Phase-1 heap history can be reproduced exactly.
const PHASE1_ORDER_SEED: u64 = 0x05EE_D130;

fn capacity_per_rt_band(config: &CalibrationConfig) -> usize {
    config.n_calibrants.div_ceil(CALIBRANT_RT_BANDS).max(1)
}

const CURVE_SAMPLES: usize = 64;
const MAX_MEAN_CURVE_DELTA_FRACTION: f32 = 0.01;
const MAX_P95_CURVE_DELTA_FRACTION: f32 = 0.03;
const MAX_POINT_CURVE_DELTA_FRACTION: f32 = 0.10;
const MAX_RIDGE_WIDTH_FRACTION: f32 = 0.25;
const REQUIRED_CONVERGENCE_PASSES: u8 = 3;

struct CurveSummary {
    visited: usize,
    predictions: [f32; CURVE_SAMPLES],
    ridge_width_fraction: f32,
}

#[derive(Debug, Clone, Copy)]
struct CurveDistance {
    mean: f32,
    p95: f32,
    max: f32,
    compared: usize,
}

impl CurveDistance {
    fn between(left: &CurveSummary, right: &CurveSummary) -> Self {
        let mut errors = [0.0; CURVE_SAMPLES];
        let mut compared = 0;
        for (left, right) in left.predictions.iter().zip(right.predictions) {
            if left.is_finite() && right.is_finite() {
                errors[compared] = (left - right).abs();
                compared += 1;
            }
        }
        if compared == 0 {
            return Self {
                mean: f32::INFINITY,
                p95: f32::INFINITY,
                max: f32::INFINITY,
                compared: 0,
            };
        }
        let errors = &mut errors[..compared];
        errors.sort_unstable_by(f32::total_cmp);
        Self {
            mean: errors.iter().sum::<f32>() / compared as f32,
            p95: errors[((compared - 1) as f32 * 0.95).round() as usize],
            max: errors[compared - 1],
            compared,
        }
    }

    fn passes(self, acquisition_duration: f32) -> bool {
        self.compared >= CURVE_SAMPLES / 2
            && self.mean <= acquisition_duration * MAX_MEAN_CURVE_DELTA_FRACTION
            && self.p95 <= acquisition_duration * MAX_P95_CURVE_DELTA_FRACTION
            && self.max <= acquisition_duration * MAX_POINT_CURVE_DELTA_FRACTION
    }
}

struct Phase1Convergence {
    states: [CalibratedGrid; CALIBRANT_HEAP_GROUPS + 1],
    history: Vec<CurveSummary>,
    consecutive_passes: u8,
    library_rt_range: (f32, f32),
    acquisition_duration: f32,
    grid_size: usize,
    mapped_library_rts: std::collections::HashMap<FlatIdx, Option<f64>>,
}

impl Phase1Convergence {
    fn new(
        config: &CalibrationConfig,
        library_rt_range: (f32, f32),
        acquisition_rt_range: (f64, f64),
    ) -> Result<Self, CalibRtError> {
        let states = [
            CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?,
            CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?,
            CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?,
        ];
        Ok(Self {
            states,
            history: Vec::new(),
            consecutive_passes: 0,
            library_rt_range,
            acquisition_duration: (acquisition_rt_range.1 - acquisition_rt_range.0) as f32,
            grid_size: config.grid_size,
            mapped_library_rts: std::collections::HashMap::new(),
        })
    }

    fn summarize<'a>(
        state: &mut CalibratedGrid,
        candidates: impl Iterator<Item = &'a CalibrantCandidate> + Clone,
        visited: usize,
        library_rt_range: (f32, f32),
        acquisition_duration: f32,
        grid_size: usize,
        mapped_library_rts: &std::collections::HashMap<FlatIdx, Option<f64>>,
    ) -> Option<CurveSummary> {
        state
            .refit(
                grid_size,
                candidates.clone().filter_map(|candidate| {
                    mapped_library_rts
                        .get(&candidate.speclib_index)
                        .copied()
                        .flatten()
                        .map(|library_rt| (library_rt, candidate.apex_rt.0 as f64))
                }),
            )
            .ok()?;
        let curve = state.curve()?;
        let predictions = sample_curve(curve, library_rt_range);
        let ridge = RidgeSummary::of(state.ridge_widths())?;
        let ridge_width_fraction = (2.0 * ridge.weighted_half_width as f32) / acquisition_duration;
        Some(CurveSummary {
            visited,
            predictions,
            ridge_width_fraction,
        })
    }

    fn closest(&self, target: usize) -> Option<&CurveSummary> {
        self.history
            .iter()
            .min_by_key(|checkpoint| checkpoint.visited.abs_diff(target))
    }

    fn observe(
        &mut self,
        heaps: &StratifiedCalibrantHeaps,
        visited: usize,
        phase1_lib: &ReferenceLibrary,
        main_lookup: Option<&PrecursorFragmentLookup>,
    ) -> bool {
        for candidate in heaps.iter() {
            self.mapped_library_rts
                .entry(candidate.speclib_index)
                .or_insert_with(|| library_rt_for_candidate(candidate, phase1_lib, main_lookup));
        }
        let [state_a, state_b, state_union] = &mut self.states;
        let Some(curve_a) = Self::summarize(
            state_a,
            heaps.group_iter(0),
            visited,
            self.library_rt_range,
            self.acquisition_duration,
            self.grid_size,
            &self.mapped_library_rts,
        ) else {
            self.consecutive_passes = 0;
            return false;
        };
        let Some(curve_b) = Self::summarize(
            state_b,
            heaps.group_iter(1),
            visited,
            self.library_rt_range,
            self.acquisition_duration,
            self.grid_size,
            &self.mapped_library_rts,
        ) else {
            self.consecutive_passes = 0;
            return false;
        };
        let Some(curve_union) = Self::summarize(
            state_union,
            heaps.iter(),
            visited,
            self.library_rt_range,
            self.acquisition_duration,
            self.grid_size,
            &self.mapped_library_rts,
        ) else {
            self.consecutive_passes = 0;
            return false;
        };

        let cross_group = CurveDistance::between(&curve_a, &curve_b);
        let half = self.closest(visited / 2);
        let quarter = self.closest(visited / 4);
        let multiscale = half.zip(quarter).filter(|(half, quarter)| {
            half.visited != quarter.visited && half.visited != curve_union.visited
        });
        let passes = multiscale.is_some_and(|(half, quarter)| {
            cross_group.passes(self.acquisition_duration)
                && CurveDistance::between(&curve_union, half).passes(self.acquisition_duration)
                && CurveDistance::between(half, quarter).passes(self.acquisition_duration)
                && curve_a.ridge_width_fraction <= MAX_RIDGE_WIDTH_FRACTION
                && curve_b.ridge_width_fraction <= MAX_RIDGE_WIDTH_FRACTION
                && curve_union.ridge_width_fraction <= MAX_RIDGE_WIDTH_FRACTION
        });

        self.history.push(curve_union);
        self.consecutive_passes = if passes {
            self.consecutive_passes.saturating_add(1)
        } else {
            0
        };
        if self.consecutive_passes >= REQUIRED_CONVERGENCE_PASSES {
            info!(
                visited,
                mean_delta_seconds = cross_group.mean,
                p95_delta_seconds = cross_group.p95,
                max_delta_seconds = cross_group.max,
                "Phase 1 calibration converged"
            );
            true
        } else {
            false
        }
    }
}

fn sample_curve(curve: &RTCalibration, library_rt_range: (f32, f32)) -> [f32; CURVE_SAMPLES] {
    std::array::from_fn(|index| {
        let fraction = index as f64 / (CURVE_SAMPLES - 1) as f64;
        let library_rt =
            library_rt_range.0 as f64 + fraction * (library_rt_range.1 - library_rt_range.0) as f64;
        curve
            .predict(LibraryRT(library_rt))
            .map(|observed| observed.0 as f32)
            .unwrap_or(f32::NAN)
    })
}

/// Everything the pipeline below needs from the dev-only calibration fit
/// dashboard. `arm` is the only `#[cfg]`ed part: it has a real and a no-op
/// version, exposing the same items with the same signatures. Every call site
/// therefore calls unconditionally and `#[cfg]` stays off the search path.
pub(super) mod calib_dash_hook {
    use super::{
        CalibrantCandidate,
        CalibrationConfig,
        CalibrationResult,
    };

    pub use arm::*;

    #[cfg(feature = "calib-dashboard")]
    mod arm {
        use super::{
            CalibrantCandidate,
            CalibrationConfig,
            CalibrationResult,
        };
        use std::hash::{
            DefaultHasher,
            Hash,
            Hasher,
        };
        use std::io::IsTerminal;
        use timsquery::models::FlatIdx;

        // Dashboard-private identity for frame-to-frame visualization. Never
        // leaves this optional module or participates in search decisions.
        fn identity_hash(slot: FlatIdx) -> u64 {
            let mut hasher = DefaultHasher::new();
            slot.hash(&mut hasher);
            hasher.finish()
        }

        /// The dashboard for a whole run. Stays `None` inside unless
        /// `TIMSSEEK_CALIB_DASHBOARD` asks for it, so an ordinary run of a
        /// dashboard-enabled binary allocates nothing -- and neither does
        /// anything else in this module that keys off it.
        pub struct Dash {
            inner: Option<calib_dash::CalibDash>,
        }

        fn dashboard_requested() -> bool {
            let Some(raw) = std::env::var_os("TIMSSEEK_CALIB_DASHBOARD") else {
                return false;
            };
            match raw.to_string_lossy().trim().to_ascii_lowercase().as_str() {
                "" => false,
                "1" | "true" | "yes" => true,
                _ => {
                    tracing::warn!(
                        value = ?raw,
                        "TIMSSEEK_CALIB_DASHBOARD is not one of 1/true/yes; leaving the \
                         calibration dashboard off"
                    );
                    false
                }
            }
        }

        /// `n_chunks` is the chunk count of the library Phase 1 actually
        /// walks, which under `--calib-lib` is not the library the rest of the
        /// pipeline scores.
        pub fn attach(n_chunks: usize, config: &CalibrationConfig) -> Dash {
            let inner = dashboard_requested().then(|| {
                if !std::io::stdout().is_terminal() {
                    tracing::warn!(
                        "TIMSSEEK_CALIB_DASHBOARD is set but stdout is not a terminal; the \
                         dashboard will skip every pause and Phase 1 will run unattended"
                    );
                }
                let budget_bytes = match std::env::var_os("CALIB_DASH_FRAME_BUDGET_MB") {
                    None => calib_dash::DEFAULT_RUN_BUDGET_BYTES,
                    Some(raw) => match raw
                        .to_str()
                        .and_then(|v| v.parse::<usize>().ok())
                        .filter(|mb| *mb > 0)
                    {
                        Some(mb) => mb.saturating_mul(1024 * 1024),
                        None => {
                            tracing::warn!(
                                value = ?raw,
                                "CALIB_DASH_FRAME_BUDGET_MB is not a positive whole number \
                                 of megabytes; falling back to the default budget"
                            );
                            calib_dash::DEFAULT_RUN_BUDGET_BYTES
                        }
                    },
                };
                calib_dash::CalibDash::new(
                    n_chunks,
                    config.n_calibrants,
                    config.grid_size,
                    config.dp_lookback,
                    budget_bytes,
                )
            });
            Dash { inner }
        }

        /// Exits the process on `Ctrl-C` at a pause: raw mode swallows `SIGINT`,
        /// and returning to the pipeline would only run Phases 2 and 3 against a
        /// truncated calibrant heap.
        pub fn on_batch<'a>(
            dash: &mut Dash,
            chunk: usize,
            calibrants: impl Iterator<Item = &'a CalibrantCandidate>,
        ) {
            let Some(d) = dash.inner.as_mut() else {
                return;
            };
            let flow = d.on_batch(
                chunk,
                calibrants.filter(|c| c.library_rt.0.is_finite()).map(|c| {
                    calib_dash::CalibrantPoint {
                        library_rt: c.library_rt.0 as f64,
                        observed_rt: c.apex_rt.0 as f64,
                        identity: identity_hash(c.speclib_index),
                    }
                }),
            );
            if matches!(flow, calib_dash::Flow::Abort) {
                tracing::warn!("calibration dashboard aborted Phase 1 at chunk {chunk}; exiting");
                std::process::exit(130);
            }
        }

        pub fn finish(dash: &mut Dash) {
            if let Some(d) = dash.inner.as_mut() {
                d.finish();
            }
        }

        /// Wires the Phase 2 fit into the Tolerances tab, then pauses so the
        /// tabs and the batch scrubber are reachable before Phase 3 starts.
        pub fn show_final(dash: &mut Dash, calibration: &CalibrationResult) {
            let Some(d) = dash.inner.as_mut() else {
                return;
            };
            let (
                timsquery::models::tolerance::MzTolerance::Ppm(ms1_mz),
                timsquery::models::tolerance::MzTolerance::Ppm(ms2_mz),
                timsquery::models::tolerance::MobilityTolerance::Pct(mobility),
            ) = (
                calibration.ms1_mz_tolerance(),
                calibration.ms2_mz_tolerance(),
                calibration.mobility_tolerance(),
            )
            else {
                return;
            };
            if !calibration.has_rt_calibration() {
                return;
            }
            let rt_tolerance_seconds = calibration.rt_tolerance_minutes() as f64 * 60.0;
            d.show_final(
                calib_dash::FitRecording::from_state(calibration.state()),
                calib_dash::ToleranceSummary {
                    ms1_mz_ppm: (-ms1_mz.0, ms1_mz.1),
                    ms2_mz_ppm: (-ms2_mz.0, ms2_mz.1),
                    mobility_pct: (-f64::from(mobility.0), f64::from(mobility.1)),
                    rt_seconds: rt_tolerance_seconds,
                    n_calibrants: calibration.errors().rt_seconds.n,
                },
            );
            d.present();
        }
    }

    #[cfg(not(feature = "calib-dashboard"))]
    mod arm {
        use super::{
            CalibrantCandidate,
            CalibrationConfig,
            CalibrationResult,
        };

        pub struct Dash;

        pub fn attach(_n_chunks: usize, _config: &CalibrationConfig) -> Dash {
            Dash
        }

        pub fn on_batch<'a>(
            _dash: &mut Dash,
            _chunk: usize,
            _calibrants: impl Iterator<Item = &'a CalibrantCandidate>,
        ) {
        }

        pub fn finish(_dash: &mut Dash) {}

        pub fn show_final(_dash: &mut Dash, _calibration: &CalibrationResult) {}
    }
}

/// Test-only record of the frames [`calib_dash_hook::on_batch`] receives: per
/// batch, the merged calibrants with a finite library RT, best first per
/// heap, as `(slot, library RT, observed RT)`.
#[cfg(test)]
pub(super) mod frame_capture {
    use super::CalibrantCandidate;
    use std::cell::RefCell;
    use timsquery::models::FlatIdx;

    pub type Frame = (usize, Vec<(FlatIdx, f64, f64)>);

    thread_local! {
        static FRAMES: RefCell<Vec<Frame>> = const { RefCell::new(Vec::new()) };
    }

    pub fn record<'a>(chunk: usize, calibrants: impl Iterator<Item = &'a CalibrantCandidate>) {
        let points = calibrants
            .filter(|c| c.library_rt.0.is_finite())
            .map(|c| (c.speclib_index, c.library_rt.0 as f64, c.apex_rt.0 as f64))
            .collect();
        FRAMES.with(|frames| frames.borrow_mut().push((chunk, points)));
    }

    pub fn take() -> Vec<Frame> {
        FRAMES.with(|frames| std::mem::take(&mut *frames.borrow_mut()))
    }
}

/// Check that two speclibs are on a compatible RT scale.
/// Warns loudly if the RT ranges don't overlap, which would produce a useless calibration.
pub(super) fn check_rt_scale_compatibility(
    main_lib: &ReferenceLibrary,
    calib_lib: &ReferenceLibrary,
) {
    // Matching re-anchors the calibration library onto the main library axis.
    // Numeric range overlap across unrelated coordinate systems proves nothing.
    if main_lib.geometry().rt_axis() != calib_lib.geometry().rt_axis()
        || !matches!(
            main_lib.geometry().rt_axis(),
            timsquery::RtAxis::NormalizedIndex { scale: Some(_) }
        )
    {
        return;
    }
    fn rt_range(lib: &ReferenceLibrary) -> (f32, f32) {
        lib.rt_range().unwrap_or((0.0, 0.0))
    }

    let (main_min, main_max) = rt_range(main_lib);
    let (calib_min, calib_max) = rt_range(calib_lib);

    info!(
        "RT ranges -- main speclib: [{:.1}, {:.1}]s, calib lib: [{:.1}, {:.1}]s",
        main_min, main_max, calib_min, calib_max
    );

    // Check overlap
    let overlap_start = main_min.max(calib_min);
    let overlap_end = main_max.min(calib_max);

    if overlap_start >= overlap_end {
        warn!("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!");
        warn!("!! RT SCALE MISMATCH: main speclib and calibration library  !!");
        warn!("!! have NO overlapping RT range. The calibration will be    !!");
        warn!("!! meaningless. Ensure both libraries use the same iRT      !!");
        warn!("!! scale (e.g., both from the same prediction model).       !!");
        warn!("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!");
        return;
    }

    let main_span = main_max - main_min;
    let overlap_span = overlap_end - overlap_start;
    let overlap_pct = overlap_span / main_span * 100.0;

    if overlap_pct < 50.0 {
        warn!("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!");
        warn!(
            "!! RT SCALE WARNING: only {:.0}% overlap between main speclib !!",
            overlap_pct
        );
        warn!("!! and calibration library. Calibration may be unreliable.  !!");
        warn!("!! Ensure both libraries use the same iRT scale.            !!");
        warn!("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!");
    } else if overlap_pct < 80.0 {
        warn!(
            "RT overlap between main speclib and calib lib is {:.0}% -- may affect calibration at the extremes",
            overlap_pct
        );
    }
}

#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
#[allow(clippy::too_many_arguments)]
pub(super) fn phase1_prescore<I: ScorerQueriable>(
    speclib: &ReferenceLibrary,
    pipeline: &Scorer<I>,
    broad: &QueryBounds,
    chunk_size: usize,
    config: &CalibrationConfig,
    main_lookup: Option<&PrecursorFragmentLookup>,
    mapped_rt_range: Option<(f32, f32)>,
    dump: Option<&timsseek::scoring::phase1_dump::Phase1Dump>,
) -> (
    Vec<CalibrantCandidate>,
    timsseek::scoring::PrescoreTimings,
    calib_dash_hook::Dash,
) {
    let mut timings = timsseek::scoring::PrescoreTimings::default();
    // Gated before batching, so batches and visit counts (the convergence
    // checkpoints) cover only scorable slots, whatever else the library holds.
    let ordered = pipeline.phase1_gate(
        speclib,
        speclib.flats_in_stable_order(PHASE1_ORDER_SEED),
        &mut timings,
    );
    let total = ordered.len();
    let n_chunks = total.div_ceil(chunk_size);
    let pb = make_progress_bar(n_chunks as u64, "Phase 1");

    let mut dash = calib_dash_hook::attach(n_chunks, config);
    let rt_range = speclib.rt_range();
    let convergence_rt_range = if main_lookup.is_some() {
        mapped_rt_range
    } else {
        rt_range
    };
    let capacity_per_band = capacity_per_rt_band(config);
    let acquisition_rt_range = pipeline.acquisition_rt_range_seconds();
    let mut heaps =
        StratifiedCalibrantHeaps::for_library(capacity_per_band, rt_range, acquisition_rt_range);
    let mut convergence = convergence_rt_range.and_then(|range| {
        match Phase1Convergence::new(config, range, acquisition_rt_range) {
            Ok(convergence) => Some(convergence),
            Err(error) => {
                warn!(
                    ?error,
                    "could not initialize Phase-1 convergence; running exhaustively"
                );
                None
            }
        }
    });
    let mut visited = 0usize;
    let mut batch_scorer =
        pipeline.prescore_batches(speclib, broad, capacity_per_band, rt_range, dump);

    // Order individual flat indices, not source-order chunks: libraries are
    // commonly ordered by RT, sequence, or decoy variant, and a prefix stop
    // must not inherit any of those structures.
    for (batch_idx, batch) in ordered.batches(chunk_size).enumerate().progress_with(pb) {
        visited += batch.len();
        let batch_heaps = batch_scorer.score(batch, &mut timings);
        heaps.merge_in_place(batch_heaps);

        calib_dash_hook::on_batch(&mut dash, batch_idx, heaps.iter());
        #[cfg(test)]
        frame_capture::record(batch_idx, heaps.iter());
        if visited < total
            && convergence
                .as_mut()
                .is_some_and(|tracker| tracker.observe(&heaps, visited, speclib, main_lookup))
        {
            break;
        }
    }
    calib_dash_hook::finish(&mut dash);

    (heaps.into_vec(), timings, dash)
}

#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
/// Count shared fragment m/z values between two sorted lists (within 0.01 Da = 1 unit of quantized m/z).
fn count_shared_fragments(a: &[i64], b: &[i64]) -> usize {
    let mut i = 0;
    let mut j = 0;
    let mut count = 0;
    while i < a.len() && j < b.len() {
        let diff = a[i] - b[j];
        if diff.abs() <= 1 {
            count += 1;
            i += 1;
            j += 1;
        } else if diff < 0 {
            i += 1;
        } else {
            j += 1;
        }
    }
    count
}

const MIN_SHARED_FRAGMENTS: usize = 5;

pub(super) fn calibrate_from_phase1<I>(
    candidates: Vec<CalibrantCandidate>,
    phase1_lib: &ReferenceLibrary,
    main_lookup: Option<&PrecursorFragmentLookup>,
    pipeline: &Scorer<I>,
    configured: &Tolerance,
    config: &CalibrationConfig,
) -> Result<CalibrationResult, CalibRtError>
where
    I: ScorerQueriable + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>,
{
    // === Step A: Fit iRT -> RT curve ===
    // With a separate calib lib, the curve's x-axis is the main speclib's iRT
    // (matched via shared fragments). We keep this per-candidate so later
    // stages (ridge filter, residual stats) use the same x-axis the fit saw.
    let library_rt_for_candidate: Vec<Option<f64>> = candidates
        .iter()
        .map(|candidate| library_rt_for_candidate(candidate, phase1_lib, main_lookup))
        .collect();

    let points: Vec<Point> = candidates
        .iter()
        .zip(library_rt_for_candidate.iter())
        .filter_map(|(c, lib_rt)| {
            let lib_rt = (*lib_rt)?;
            Some(Point {
                library: lib_rt,
                observed: c.apex_rt.0 as f64,
                weight: CALIBRANT_WEIGHT,
            })
        })
        .collect();

    if main_lookup.is_some_and(|lookup| !lookup.is_empty()) {
        let matched = points.len();
        let total = candidates.len();
        let rate = if total > 0 {
            matched as f64 / total as f64
        } else {
            0.0
        };
        // Cross-library matching determines whether an RT fit can be attempted.
        if matched < 2 || rate < 0.10 {
            warn!(
                "Calibration: only {}/{} calibrants ({:.1}%) matched the main speclib (>= {} shared fragments). \
                 RT fitting may fail; m/z and mobility calibration still run. Common causes: main speclib \
                 entries carry < {} usable fragments (e.g. over-aggressive fragment filtering on load), or the \
                 calib lib and main speclib m/z scales don't align.",
                matched,
                total,
                rate * 100.0,
                MIN_SHARED_FRAGMENTS,
                MIN_SHARED_FRAGMENTS,
            );
        } else {
            info!(
                "Calibration: {} of {} calibrants matched in main speclib (>={} shared fragments)",
                matched, total, MIN_SHARED_FRAGMENTS,
            );
        }
    }

    // Use CalibrationState for fitting + ridge width measurement
    let mut cal_state = CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?;
    if let Err(error) = cal_state.refit(
        config.grid_size,
        points.iter().map(|p| (p.library, p.observed)),
    ) {
        info!(
            ?error,
            "No RT fit; measuring m/z and mobility without a ridge filter"
        );
        cal_state = CalibratedGrid::deferred(config.grid_size, config.dp_lookback)?;
    }
    let cal_curve = cal_state.curve();

    // Position-dependent RT tolerance comes from the ridge the fit measured.
    let ridge_widths = cal_state.ridge_widths();
    if let Some(s) = RidgeSummary::of(ridge_widths) {
        info!(
            "Ridge width: weighted avg {:.1}s across {} columns (min {:.1}s, max {:.1}s)",
            s.weighted_half_width, s.n_columns, s.min_half_width, s.max_half_width,
        );
    }

    // === Step B: Measure m/z and mobility errors at calibrant apexes ===
    let query_tolerance = configured.clone().with_rt_tolerance(RtTolerance::Minutes((
        config.calibration_query_rt_window_minutes,
        config.calibration_query_rt_window_minutes,
    )));

    let mut mz_samples = MzErrorSamples::default();
    let mut mobility_errors_pct: Vec<f32> = Vec::with_capacity(candidates.len());
    let mut rt_residuals_seconds: Vec<f32> = Vec::with_capacity(candidates.len());
    let mut accepted = Vec::with_capacity(candidates.len());
    let cycle_mapping = pipeline.index.ms1_cycle_mapping();
    let peak_tolerance = query_tolerance.peak_tolerance();

    let mut n_off_ridge = 0usize;
    for (candidate, library_rt_opt) in candidates.iter().zip(library_rt_for_candidate.iter()) {
        let item = phase1_lib.item_at(candidate.speclib_index);

        let rt_residual = match (cal_curve, *library_rt_opt) {
            (Some(curve), Some(library_rt)) => {
                match ridge_placement(curve, ridge_widths, library_rt, candidate.apex_rt.0 as f64) {
                    RidgePlacement::Inside { residual_seconds } => Some(residual_seconds as f32),
                    RidgePlacement::Outside => {
                        n_off_ridge += 1;
                        continue;
                    }
                    RidgePlacement::Unpredictable => continue,
                }
            }
            // A fitted ridge is only applicable to matched RT coordinates.
            (Some(_), None) if !ridge_widths.is_empty() => continue,
            _ => None,
        };
        if let Some(residual) = rt_residual {
            rt_residuals_seconds.push(residual);
        }

        let rt = ResolvedRt::from_mapping(
            RtSelection::Centered(candidate.apex_rt),
            &query_tolerance.rt,
            cycle_mapping,
        )
        .expect("calibrant apex inside acquisition");
        accepted.push((candidate.speclib_index, rt));
        // No clone: build collector from the flyweight (Target) + rt override.
        let mut agg: SpectralCollector<IonAnnot, MzMobilityStatsCollector> =
            SpectralCollector::new(&ExtractionQuery::new(&item, rt));
        pipeline.index.add_query(
            &mut ObservedSpectrum {
                spectrum: &mut agg,
                observe_peak: &mut |level, reference, observed| {
                    mz_samples.observe_peak(level, reference, observed);
                },
            },
            &peak_tolerance,
        );
        mz_samples.finish_calibrant();

        let expected_mob = item.mobility_ook0() as f64;
        let offsets = MzMobilityOffsets::new(&agg, expected_mob);
        let Some((_, mob_err_pct)) = offsets.weighted_ms1() else {
            continue;
        };

        // Mobility is NaN for a non-searchable-axis run (mzML/no-IM lib); don't
        // let it poison the MAD-based mobility tolerance (unused there anyway).
        if pipeline.index.mobility_kind().is_scoreable() && mob_err_pct.is_finite() {
            mobility_errors_pct.push(mob_err_pct);
        }
    }

    // === Step C: Derive tolerances from error distributions ===
    let mut derivation = DerivationParams::default();
    derivation.sigma.mobility = config.mobility_sigma;
    derivation.sigma.rt = config.rt_sigma_factor;
    derivation.floors.rt_minutes = config.min_rt_tolerance_minutes;

    let [ms1_samples, ms2_samples] = mz_samples.samples();
    let poisson_gain =
        measure_poisson_gain(&pipeline.index, phase1_lib, &accepted, &peak_tolerance);
    info!(
        "Calibration measurements: MS1 m/z={}, MS2 m/z={}, mobility={}, RT={}; off-ridge={}",
        ms1_samples.len(),
        ms2_samples.len(),
        mobility_errors_pct.len(),
        rt_residuals_seconds.len(),
        n_off_ridge,
    );
    Ok(CalibrationResult::from_measurements(
        cal_state,
        configured,
        cycle_mapping,
        [ms1_samples, ms2_samples],
        ErrorStats::from_slice(&mobility_errors_pct),
        ErrorStats::from_slice(&rt_residuals_seconds),
        derivation,
    )
    .with_poisson_gain(poisson_gain))
}

fn measure_poisson_gain<I: ScorerQueriable>(
    index: &I,
    library: &ReferenceLibrary,
    accepted: &[(FlatIdx, ResolvedRt)],
    tolerance: &PeakTolerance,
) -> Option<f64> {
    let &(first_row, _) = accepted.first()?;
    let step = TimedStep::begin_deferred("  Poisson gain");
    let mapping = index.ms1_cycle_mapping();
    assert!(u32::try_from(mapping.len()).is_ok());
    let mut windows: Vec<GainWindow> = Vec::with_capacity(accepted.len());
    windows.extend(accepted.iter().map(|&(_, rt)| gain_window(mapping, rt)));
    let max_cycles = windows
        .iter()
        .map(|window| ChromatogramCollector::<IonAnnot, f32>::query_cycles(window.rt, mapping).1)
        .max()
        .expect("accepted calibrants are nonempty");
    assert!((1..=mapping.len()).contains(&max_cycles));

    let first_item = library.item_at(first_row);
    let mut chromatograms = ChromatogramCollector::<IonAnnot, f32>::new_with_capacity(
        &ExtractionQuery::new(&first_item, windows[0].rt),
        mapping,
        MAX_PRECURSORS,
        MAX_FRAGMENTS,
        max_cycles,
    )
    .expect("validated calibrant geometry");
    let mut scratch = CalibrantGainScratch::new();
    let mut samples = Vec::with_capacity(accepted.len());
    for (&(row, _), window) in accepted.iter().zip(&windows) {
        let item = library.item_at(row);
        let query = ExtractionQuery::new(&item, window.rt);
        chromatograms
            .try_reset_with(&query, mapping)
            .expect("validated calibrant geometry");
        assert!(chromatograms.num_cycles() <= max_cycles);
        index.add_query(&mut chromatograms, tolerance);
        let apex_local = window
            .apex_cycle
            .checked_sub(chromatograms.cycle_offset())
            .expect("gain window starts at or before the apex");
        if let Some(gain) = scratch.measure(&chromatograms.fragments, apex_local) {
            samples.push(gain);
        }
    }
    assert!(samples.len() <= accepted.len());
    let n_samples = samples.len();
    let gain = median_poisson_gain(&mut samples);
    step.finish_with(format_args!("{n_samples} gain samples"));
    match gain {
        Some(gain) => info!(gain, n = n_samples, "Poisson intensity gain"),
        None => warn!(
            n = n_samples,
            calibrants = accepted.len(),
            "Poisson intensity gain unmeasured; ms2_poisson_* features will be NaN"
        ),
    }
    gain
}

/// A calibrant's extraction window for the gain measurement.
#[derive(Debug, Clone, Copy)]
struct GainWindow {
    /// RT window to extract. Holds `apex_cycle +- GAIN_STENCIL_HALF_CYCLES`
    /// unless the acquisition edge clips it.
    rt: ResolvedRt,
    /// Absolute MS1 cycle nearest the calibrant's observed apex. Subtract the
    /// extraction's `cycle_offset()` to index into the chromatogram.
    apex_cycle: usize,
}

/// The calibrant RT window for the gain, and the apex cycle. A window in
/// seconds can hold fewer cycles than the gain stencil reads (+-5 s is three
/// 3.64 s cycles), which leaves every calibrant without a sample. Widen it to
/// `apex +- GAIN_STENCIL_HALF_CYCLES` cycles, clipped to the acquisition, when
/// it falls short; a window that already holds the stencil is kept as is.
fn gain_window(mapping: &CycleToRTMapping<MS1CycleIndex>, rt: ResolvedRt) -> GainWindow {
    assert!(mapping.len() > 0);
    let apex_rt = rt.center().expect("calibrant query has an observed center");
    let apex = mapping
        .ms_to_closest_index((apex_rt.0 * 1000.0).round() as u32)
        .index();
    let first = apex.saturating_sub(GAIN_STENCIL_HALF_CYCLES);
    let last = (apex + GAIN_STENCIL_HALF_CYCLES).min(mapping.len() - 1);
    let holds_stencil = |window: ResolvedRt| {
        let (start, cycles) = ChromatogramCollector::<IonAnnot, f32>::query_cycles(window, mapping);
        start <= first && last < start + cycles
    };
    if holds_stencil(rt) {
        return GainWindow {
            rt,
            apex_cycle: apex,
        };
    }
    let seconds = |cycle: usize| {
        let cycle = u32::try_from(cycle).expect("cycle index fits u32");
        let millis = mapping
            .rt_milis_for_index(&MS1CycleIndex::new(cycle))
            .expect("cycle inside the mapping");
        millis as f32 / 1000.0
    };
    let bounds = rt.bounds();
    let left_seconds = (apex_rt.0 - bounds.start().0).max(apex_rt.0 - seconds(first));
    let right_seconds = (bounds.end().0 - apex_rt.0).max(seconds(last) - apex_rt.0);
    let widened = ResolvedRt::from_mapping(
        RtSelection::Centered(apex_rt),
        &RtTolerance::Minutes((left_seconds.max(0.0) / 60.0, right_seconds.max(0.0) / 60.0)),
        mapping,
    )
    .expect("calibrant apex inside acquisition");
    assert!(
        holds_stencil(widened),
        "apex={apex} first={first} last={last}"
    );
    GainWindow {
        rt: widened,
        apex_cycle: apex,
    }
}

fn median_poisson_gain(samples: &mut [f64]) -> Option<f64> {
    const MIN_GAIN_CALIBRANTS: usize = 16;
    if samples.len() < MIN_GAIN_CALIBRANTS {
        return None;
    }
    debug_assert!(samples.iter().all(|&gain| gain.is_finite() && gain >= 0.0));
    let (_, &mut median, _) = samples.select_nth_unstable_by(samples.len() / 2, f64::total_cmp);
    (median > 0.0).then_some(median)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gain_requires_sixteen_samples_and_uses_positive_upper_median() {
        let mut gains = [0.0; 16];
        gains[..8].fill(2.0);
        assert_eq!(median_poisson_gain(&mut gains[..15]), None);
        assert_eq!(median_poisson_gain(&mut gains), Some(2.0));
        gains.fill(0.0);
        gains[..7].fill(2.0);
        assert_eq!(median_poisson_gain(&mut gains), None);
    }

    struct TestIndex {
        rt: timscentroid::rt_mapping::CycleToRTMapping<timscentroid::rt_mapping::MS1CycleIndex>,
        queries: std::sync::Mutex<Vec<(f32, timsquery::PeakTolerance)>>,
        mobility_kind: timscentroid::MobilityKind,
        /// Intensity by fragment m/z and global MS1 cycle. `None` adds nothing.
        fragment_trace: Option<fn(f64, usize) -> f32>,
    }

    impl timsseek::traits::MappableRTCycles for TestIndex {
        fn ms1_cycle_mapping(
            &self,
        ) -> &timscentroid::rt_mapping::CycleToRTMapping<timscentroid::rt_mapping::MS1CycleIndex>
        {
            &self.rt
        }

        fn mobility_kind(&self) -> &timscentroid::MobilityKind {
            &self.mobility_kind
        }
    }
    impl timsquery::QueriableData<timsquery::ChromatogramCollector<IonAnnot, f32>> for TestIndex {
        fn add_query(
            &self,
            query: &mut timsquery::ChromatogramCollector<IonAnnot, f32>,
            _: &timsquery::PeakTolerance,
        ) {
            let Some(trace) = self.fragment_trace else {
                return;
            };
            let offset = query.cycle_offset();
            let mut fragments_added = 0;
            for ((_, mz), mut chromatogram) in query.iter_mut_fragments() {
                for cycle in offset..offset + chromatogram.len() {
                    let intensity = trace(*mz, cycle);
                    chromatogram.add_at_index(u32::try_from(cycle).unwrap(), intensity);
                    fragments_added += u64::from(intensity > 0.0);
                }
            }
            // Extraction skips a candidate whose query added no fragment peak.
            query.n_fragment_peaks_added += fragments_added;
        }
    }
    impl timsquery::QueriableData<SpectralCollector<IonAnnot, f32>> for TestIndex {
        fn add_query(
            &self,
            _: &mut SpectralCollector<IonAnnot, f32>,
            _: &timsquery::PeakTolerance,
        ) {
        }
    }
    impl timsquery::QueriableData<SpectralCollector<IonAnnot, MzMobilityStatsCollector>> for TestIndex {
        fn add_query(
            &self,
            _: &mut SpectralCollector<IonAnnot, MzMobilityStatsCollector>,
            _: &timsquery::PeakTolerance,
        ) {
        }
    }
    impl timsquery::QueriableData<ObservedSpectrum<'_, IonAnnot>> for TestIndex {
        fn add_query(
            &self,
            query: &mut ObservedSpectrum<'_, IonAnnot>,
            tolerance: &timsquery::PeakTolerance,
        ) {
            use timsquery::models::aggregators::spectrum_agg::MsLevel;

            self.queries
                .lock()
                .unwrap()
                .push((query.spectrum.rt.center().unwrap().0, tolerance.clone()));
            for ((label, mz), values) in query.spectrum.iter_mut_precursors() {
                for ppm in [2.0, 6.0] {
                    let observed = mz * (1.0 + ppm * 1e-6);
                    values.add(100.0, observed, 1.01);
                    if label >= 0 {
                        (query.observe_peak)(MsLevel::Ms1, mz, observed as f32);
                    }
                }
            }
            for ((_, &mz), values) in query.spectrum.iter_mut_fragments() {
                for ppm in [-12.0, 0.0, 6.0] {
                    let observed = mz * (1.0 + ppm * 1e-6);
                    values.add(100.0, observed, 1.01);
                    (query.observe_peak)(MsLevel::Ms2, mz, observed as f32);
                }
            }
        }
    }

    /// Two candidates on one precursor: fragment 300 is flat at every cycle
    /// (the higher apex-profile value), fragment 350 one spike (the higher
    /// lazyscore).
    fn flat_and_spike_candidates() -> (ReferenceLibrary, Scorer<TestIndex>) {
        use timsquery::models::{
            DecoyStrategy,
            FragmentFeatureState,
            IsotopeStrategy,
            Row,
            TargetCapabilities,
            TargetColumnsBuilder,
        };

        // Annotated fragments, three isotopes, decoys as stored.
        let mut builder = TargetColumnsBuilder::with_capabilities(TargetCapabilities {
            fragment_features: FragmentFeatureState::Available,
            isotopes: IsotopeStrategy::FromComposition { n_isotopes: 3 },
            decoys: DecoyStrategy::Stored,
        });
        let ion = IonAnnot::try_from("y1").unwrap();
        for mz in [300.0, 350.0] {
            builder.push_row(Row {
                precursor_mz: 500.0,
                charge: 2,
                mobility: 1.0,
                rt: Some(timsquery::RtCoordinate::seconds(10.0)),
                frags: &[(ion, mz)],
                ..Default::default()
            });
        }
        let library = ReferenceLibrary::try_from(timsquery::serde::TargetTable::Mzpaf {
            geom: builder
                .seal(timsquery::models::capabilities::DecoyPolicy::Never)
                .unwrap(),
            frag_intens: Some(vec![1.0, 1.0]),
        })
        .unwrap();
        let pipeline = Scorer {
            index: TestIndex {
                rt: timscentroid::rt_mapping::CycleToRTMapping::new(
                    (0..=20).map(|cycle| cycle * 1000).collect(),
                ),
                queries: Default::default(),
                mobility_kind: timscentroid::MobilityKind::Absent,
                fragment_trace: Some(|mz, cycle| {
                    if mz < 325.0 {
                        return 100.0;
                    }
                    if cycle == 10 { 150.0 } else { 0.0 }
                }),
            },
            fragmented_range: timsquery::utils::TupleRange::try_new(100.0, 1000.0).unwrap(),
            scoring: timsseek::scoring::params::ScoringParams::default(),
        };
        (library, pipeline)
    }

    fn broad_bounds(pipeline: &Scorer<TestIndex>) -> QueryBounds {
        use timsseek::traits::MappableRTCycles;
        QueryBounds::broad(
            &timsquery::Tolerance::default(),
            pipeline.index.ms1_cycle_mapping(),
        )
    }

    /// Gate `flats` and prescore them as one batch into heaps of two per band.
    fn prescore_slots(
        pipeline: &Scorer<TestIndex>,
        library: &ReferenceLibrary,
        bounds: &QueryBounds,
        flats: Vec<FlatIdx>,
        dump: Option<&timsseek::scoring::phase1_dump::Phase1Dump>,
    ) -> StratifiedCalibrantHeaps {
        let mut timings = timsseek::scoring::PrescoreTimings::default();
        let gated = pipeline.phase1_gate(library, flats, &mut timings);
        let batch = gated.batches(gated.len()).next().expect("gated slots");
        pipeline
            .prescore_batches(library, bounds, 2, library.rt_range(), dump)
            .score(batch, &mut timings)
    }

    #[test]
    fn phase1_heap_prefers_higher_lazyscore_over_higher_apex_profile() {
        use timsseek::scoring::{
            CalibrantHeap,
            CalibrantWorker,
            PrescoreTimings,
        };

        let (library, pipeline) = flat_and_spike_candidates();
        let mut flats = library.geometry().flats();
        let broad = flats.next().unwrap();
        let narrow = flats.next().unwrap();
        let bounds = broad_bounds(&pipeline);
        let mut worker = CalibrantWorker::new(21, false);
        let mut timings = PrescoreTimings::default();
        let (broad_location, _) = pipeline
            .prescore(&library.item_at(broad), &bounds, &mut worker, &mut timings)
            .unwrap();
        let (narrow_location, _) = pipeline
            .prescore(&library.item_at(narrow), &bounds, &mut worker, &mut timings)
            .unwrap();
        assert!(broad_location.profile_value() > narrow_location.profile_value());

        let candidates = prescore_slots(&pipeline, &library, &bounds, vec![broad, narrow], None);
        let mut heap = CalibrantHeap::new(1);
        assert_eq!(candidates.iter().count(), 2);
        for candidate in candidates.into_vec() {
            heap.push(candidate);
        }
        assert_eq!(heap.iter().next().unwrap().speclib_index, narrow);
    }

    #[test]
    fn phase1_dump_writes_one_row_per_candidate() {
        use timsseek::scoring::phase1_dump::{
            IDENTITY_COLUMNS,
            Phase1Dump,
        };
        use timsseek::scoring::phase1_record::Phase1Record;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("phase1.tsv");
        let dump = Phase1Dump::create(&path).unwrap();
        assert!(
            Phase1Dump::create(&path).is_err(),
            "an existing dump is not overwritten"
        );
        let (library, pipeline) = flat_and_spike_candidates();
        let flats: Vec<_> = library.geometry().flats().collect();
        let bounds = broad_bounds(&pipeline);
        let heaps = prescore_slots(&pipeline, &library, &bounds, flats, Some(&dump));
        dump.finish().unwrap();

        let text = std::fs::read_to_string(&path).unwrap();
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
        assert_eq!(header[..IDENTITY_COLUMNS.len()], IDENTITY_COLUMNS);
        assert_eq!(header[IDENTITY_COLUMNS.len()..], Phase1Record::COLUMNS);
        let rows: Vec<Vec<&str>> = lines.map(|line| line.split('\t').collect()).collect();
        assert_eq!(rows.len(), 2);
        let rank = header.iter().position(|&c| c == "calibrant_rank").unwrap();
        let mut dumped: Vec<f32> = rows
            .iter()
            .map(|row| {
                assert_eq!(row.len(), header.len());
                assert_eq!((row[1], row[2], row[5]), ("2", "1", "ok"));
                row[rank].parse().unwrap()
            })
            .collect();
        let mut kept: Vec<f32> = heaps.iter().map(|c| c.score.get()).collect();
        dumped.sort_by(f32::total_cmp);
        kept.sort_by(f32::total_cmp);
        assert_eq!(dumped, kept);
    }

    #[test]
    fn phase2_measures_at_observed_apex_without_library_rt_or_with_failed_rt_fit() {
        use timsquery::models::tolerance::{
            MobilityTolerance,
            MzTolerance,
        };
        use timsquery::models::{
            Row,
            TargetCapabilities,
            TargetColumnsBuilder,
        };
        for (library_rt, mobility_kind) in [
            (None, timscentroid::MobilityKind::Ook0),
            (Some(10.0), timscentroid::MobilityKind::Ook0),
            (None, timscentroid::MobilityKind::Absent),
            (
                Some(10.0),
                timscentroid::MobilityKind::Unsupported("FAIMS".into()),
            ),
        ] {
            let expected_mobility_count = usize::from(mobility_kind.is_scoreable());
            let mut builder =
                TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
            let fragments = [(IonAnnot::try_from("y1").unwrap(), 300.0)];
            builder.push_row(Row {
                precursor_mz: 500.0,
                charge: 2,
                mobility: 1.0,
                rt: library_rt.map(timsquery::RtCoordinate::seconds),
                frags: &fragments,
                ..Default::default()
            });
            let lib = ReferenceLibrary::try_from(timsquery::serde::TargetTable::Mzpaf {
                geom: builder
                    .seal(timsquery::models::capabilities::DecoyPolicy::Never)
                    .unwrap(),
                frag_intens: Some(vec![1.0]),
            })
            .unwrap();
            let configured = timsquery::Tolerance {
                ms1: MzTolerance::Ppm((20.0, 25.0)),
                ms2: MzTolerance::Ppm((30.0, 35.0)),
                mobility: MobilityTolerance::Pct((6.0, 7.0)),
                ..Default::default()
            };
            let pipeline = Scorer {
                index: TestIndex {
                    rt: timscentroid::rt_mapping::CycleToRTMapping::new(vec![0, 30_000, 60_000]),
                    queries: Default::default(),
                    mobility_kind,
                    fragment_trace: None,
                },
                fragmented_range: timsquery::utils::TupleRange::try_new(100.0, 1000.0).unwrap(),
                scoring: timsseek::scoring::params::ScoringParams::default(),
            };
            let candidate = || CalibrantCandidate {
                score: timsseek::scoring::RankScore::for_tests(20.0),
                apex_rt: timsseek::rt_calibration::ObservedRTSeconds(30.0),
                library_rt: LibraryRT(library_rt.unwrap_or(f32::NAN)),
                speclib_index: lib.geometry().flats().next().unwrap(),
            };
            let config = CalibrationConfig::default();
            let calibration = calibrate_from_phase1(
                vec![candidate()],
                &lib,
                None,
                &pipeline,
                &configured,
                &config,
            )
            .unwrap();
            assert!(!calibration.has_rt_calibration());
            assert_eq!(calibration.errors().ms1_mz_ppm.n, 6); // Two peaks per isotope (M+0..M+2).
            assert_eq!(calibration.errors().ms2_mz_ppm.n, 3);
            assert_eq!(calibration.errors().mobility_pct.n, expected_mobility_count);
            assert_eq!(calibration.errors().rt_seconds.n, 0);
            assert!((calibration.errors().ms1_mz_ppm.mean - 4.0).abs() < 0.1);
            assert!((calibration.errors().ms2_mz_ppm.mad - 6.0).abs() < 0.1);
            if expected_mobility_count > 0 {
                assert!((calibration.errors().mobility_pct.mean - 1.0).abs() < 0.01);
            } else {
                assert_eq!(calibration.mobility_tolerance(), &configured.mobility);
            }
            let queries = pipeline.index.queries.lock().unwrap();
            assert_eq!(queries.len(), 1);
            assert_eq!(queries[0].0, 30.0);
            assert_eq!(queries[0].1, configured.peak_tolerance());
            drop(queries);
            // Empty main-library lookup must not suppress auxiliary-library mass calibration.
            let calibration = calibrate_from_phase1(
                vec![candidate()],
                &lib,
                Some(&Default::default()),
                &pipeline,
                &configured,
                &config,
            )
            .unwrap();
            assert_eq!(calibration.errors().ms1_mz_ppm.n, 6);
            assert_eq!(calibration.errors().ms2_mz_ppm.n, 3);
            assert!(!calibration.has_rt_calibration());
            // Prescore actually visits RT-free rows rather than returning early.
            if library_rt.is_none() {
                use timsseek::traits::MappableRTCycles;
                let broad = QueryBounds::broad(&configured, pipeline.index.ms1_cycle_mapping());
                let (_, timings, _) =
                    phase1_prescore(&lib, &pipeline, &broad, 10, &config, None, None, None);
                assert_eq!(timings.n_passed_filter, 1);
                assert_eq!(pipeline.index.queries.lock().unwrap().len(), 2);
            }
        }
    }

    /// A spike at cycle 10 on a flat background. The 5-cycle stencil centred
    /// on it reads [100, 100, 200, 100, 100]: fourth difference 600, weight
    /// 10600. A window off by one cycle gives 160000 / 8600 instead.
    const SPIKE_CYCLE: usize = 10;
    const SPIKE_GAIN: f64 = 600.0 * 600.0 / 10600.0;

    fn spike_index(cycle_ms: u32) -> TestIndex {
        TestIndex {
            rt: timscentroid::rt_mapping::CycleToRTMapping::new(
                (0..20).map(|cycle| cycle * cycle_ms).collect(),
            ),
            queries: Default::default(),
            mobility_kind: timscentroid::MobilityKind::Ook0,
            fragment_trace: Some(|_, cycle| if cycle == SPIKE_CYCLE { 200.0 } else { 100.0 }),
        }
    }

    /// The calibration query window: +-5 s around `apex_seconds`.
    fn five_second_window(index: &TestIndex, apex_seconds: f32) -> ResolvedRt {
        ResolvedRt::from_mapping(
            RtSelection::Centered(timsseek::rt_calibration::ObservedRTSeconds(apex_seconds)),
            &RtTolerance::Minutes((5.0 / 60.0, 5.0 / 60.0)),
            &index.rt,
        )
        .unwrap()
    }

    #[test]
    fn poisson_gain_reads_the_window_centred_on_the_calibrant_apex() {
        let index = spike_index(1000);
        let lib = single_fragment_library();
        let row = lib.geometry().flats().next().unwrap();
        // +-5 s around the apex: the extraction starts at cycle 5, so the
        // apex must be shifted into collector-local coordinates.
        let rt = five_second_window(&index, 10.0);
        let tolerance = PeakTolerance::default();

        let accepted = vec![(row, rt); 16];
        let gain = measure_poisson_gain(&index, &lib, &accepted, &tolerance).unwrap();
        assert!((gain - SPIKE_GAIN).abs() < 1e-9, "{gain}");
        // One calibrant short of the minimum: no gain.
        assert_eq!(
            measure_poisson_gain(&index, &lib, &accepted[..15], &tolerance),
            None
        );
    }

    #[test]
    fn poisson_gain_survives_a_slow_cycle() {
        // 3.64 s cycles, as on an Orbitrap DIA method. The +-5 s calibration
        // window holds three cycles, short of the five-cycle stencil.
        const CYCLE_MS: u32 = 3640;
        let index = spike_index(CYCLE_MS);
        let apex_seconds = 10.0 * CYCLE_MS as f32 / 1000.0;
        let rt = five_second_window(&index, apex_seconds);
        assert_eq!(
            ChromatogramCollector::<IonAnnot, f32>::query_cycles(rt, &index.rt),
            (9, 3)
        );
        let lib = single_fragment_library();
        let row = lib.geometry().flats().next().unwrap();
        let tolerance = PeakTolerance::default();

        let accepted = vec![(row, rt); 16];
        let gain = measure_poisson_gain(&index, &lib, &accepted, &tolerance).unwrap();
        assert!((gain - SPIKE_GAIN).abs() < 1e-9, "{gain}");
    }

    #[test]
    fn gain_window_is_floored_at_the_stencil() {
        let cycles = |index: &TestIndex, window: ResolvedRt| {
            ChromatogramCollector::<IonAnnot, f32>::query_cycles(window, &index.rt)
        };
        // Slow cycle: widened to exactly apex +- 2 cycles.
        let slow = spike_index(3640);
        let GainWindow {
            rt: window,
            apex_cycle: apex,
        } = gain_window(&slow.rt, five_second_window(&slow, 36.4));
        assert_eq!(apex, SPIKE_CYCLE);
        assert_eq!(cycles(&slow, window), (8, 5));

        // Fast cycle: +-5 s already holds the stencil and is kept unchanged.
        let fast = spike_index(1000);
        let rt = five_second_window(&fast, 10.0);
        let GainWindow {
            rt: window,
            apex_cycle: apex,
        } = gain_window(&fast.rt, rt);
        assert_eq!(apex, SPIKE_CYCLE);
        assert_eq!(window.bounds(), rt.bounds());
        assert_eq!(cycles(&fast, window), (5, 11));

        // Near the acquisition start the window is clipped, never shifted, so
        // the apex keeps its own cycle and the stencil reports no sample.
        let GainWindow {
            rt: window,
            apex_cycle: apex,
        } = gain_window(&slow.rt, five_second_window(&slow, 3.64));
        assert_eq!(apex, 1);
        assert_eq!(cycles(&slow, window), (0, 4));
    }

    fn single_fragment_library() -> ReferenceLibrary {
        use timsquery::models::{
            Row,
            TargetCapabilities,
            TargetColumnsBuilder,
        };
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        let fragments = [(IonAnnot::try_from("y1").unwrap(), 300.0)];
        builder.push_row(Row {
            precursor_mz: 500.0,
            charge: 2,
            mobility: 1.0,
            frags: &fragments,
            ..Default::default()
        });
        ReferenceLibrary::try_from(timsquery::serde::TargetTable::Mzpaf {
            geom: builder
                .seal(timsquery::models::capabilities::DecoyPolicy::Never)
                .unwrap(),
            frag_intens: Some(vec![1.0]),
        })
        .unwrap()
    }

    #[test]
    fn calibration_matches_fragments_without_subtracting_unrelated_rt_axes() {
        use timsquery::models::{
            Row,
            TargetCapabilities,
            TargetColumnsBuilder,
        };
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        let frags: Vec<_> = (1..=MIN_SHARED_FRAGMENTS)
            .map(|i| {
                (
                    IonAnnot::try_from(format!("y{i}").as_str()).unwrap(),
                    300.0 + i as f64,
                )
            })
            .collect();
        builder.push_row(Row {
            precursor_mz: 500.0,
            charge: 2,
            frags: &frags,
            rt: Some(timsquery::RtCoordinate::seconds(9000.0)),
            ..Default::default()
        });
        let calibration = ReferenceLibrary::try_from(timsquery::serde::TargetTable::Mzpaf {
            geom: builder
                .seal(timsquery::models::capabilities::DecoyPolicy::Never)
                .unwrap(),
            frag_intens: Some(vec![1.0; frags.len()]),
        })
        .unwrap();
        let fingerprint: Vec<_> = frags
            .iter()
            .map(|(_, mz)| (mz * 100.0).round() as i64)
            .collect();
        let mut lookup = PrecursorFragmentLookup::new();
        lookup.insert(
            (50000, 2),
            vec![(0.0, fingerprint.clone()), (-20.0, fingerprint)],
        );
        let candidate = CalibrantCandidate {
            score: timsseek::scoring::RankScore::for_tests(1.0),
            apex_rt: timsseek::rt_calibration::ObservedRTSeconds(120.0),
            library_rt: LibraryRT(9000.0),
            speclib_index: calibration.geometry().flats().next().unwrap(),
        };
        assert_eq!(
            library_rt_for_candidate(&candidate, &calibration, Some(&lookup)),
            Some(-20.0)
        );
    }

    fn curve_summary(visited: usize, value: f32) -> CurveSummary {
        CurveSummary {
            visited,
            predictions: [value; CURVE_SAMPLES],
            ridge_width_fraction: 0.1,
        }
    }

    #[test]
    fn curve_distance_uses_classic_error_metrics() {
        let left = curve_summary(20, 10.0);
        let mut right = curve_summary(40, 11.0);
        right.predictions[CURVE_SAMPLES - 1] = 20.0;

        let distance = CurveDistance::between(&left, &right);
        assert_eq!(distance.compared, CURVE_SAMPLES);
        assert!((distance.mean - 1.140625).abs() < f32::EPSILON);
        assert_eq!(distance.p95, 1.0);
        assert_eq!(distance.max, 10.0);
    }

    #[test]
    fn curve_distance_requires_half_the_sampling_domain() {
        let left = curve_summary(20, 10.0);
        let mut right = curve_summary(40, f32::NAN);
        right.predictions[..CURVE_SAMPLES / 2 - 1].fill(10.0);

        assert!(!CurveDistance::between(&left, &right).passes(1_000.0));
    }
}
