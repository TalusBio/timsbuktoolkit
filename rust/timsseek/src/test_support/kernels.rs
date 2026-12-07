//! Kernel seams for the parity benches and the allocation baseline.
//!
//! Each method is one invocation of one per-candidate kernel, on one fixed
//! extraction of the synthetic run. The names are the stage-split plan's
//! (`fill`, finder, `measure_apex`, `measure_spectrum`, lane projection); the
//! bodies call today's code. A later checkpoint that moves a kernel re-points
//! its seam here and keeps the name, so the 0a baseline stays comparable.
//!
//! | seam | today |
//! |---|---|
//! | `fill_calibrant` | `TraceBuffers::fill` of a calibrant worker (raw) on the broad extraction |
//! | `fill_main` | `TraceBuffers::fill` of a main worker on the calibrated extraction, smoothing on |
//! | `find_calibrant`, `find_main` | `Located::new` with `profile_argmax` on a held fill |
//! | `measure_apex` | `measure_apex` on the held main `Located` |
//! | `spectral_requery` | `QueryBounds::at_apex` + `SpectrumScratch::requery`, the re-query chain of `measure_spectrum` (recenter, refine, isotope) |
//! | `spectral_blocks` | `SpectrumScratch::blocks`, the blocks of `measure_spectrum` off the held collectors |
//! | `project_lanes` | `RunPlan::write_all_row` (the MLP's all-lane row), full lanes |
//! | `project_lanes_filtered` | the same row through the plan of an RT-absent, isotope-disabled library |
//!
//! The finder and `measure_apex` seams time a held fill, as the 0a seams timed
//! held traces. A fill view borrows its worker's buffers and extraction, so
//! those two come from a second pair of workers leaked for the process: one
//! fixture per bench or test process. The run and the filtered library are
//! leaked too, so the run plans can borrow them.

use super::synthetic::{
    LibraryOptions,
    SyntheticRun,
};
use crate::ml::{
    N_RESCORE_FOLDS,
    RescoreSeedSalt,
};
use crate::rt_calibration::{
    CalibrationResult,
    ObservedRTSeconds,
};
use crate::scoring::QueryBounds;
use crate::scoring::apex_finding::{
    ApexBlocks,
    ApexScratch,
    Extraction,
    Located,
    Pick,
    measure_apex,
    profile_argmax,
};
use crate::scoring::extraction::build_extraction_into;
use crate::scoring::pipeline::{
    CalibrantWorker,
    MainWorker,
    TOP_N_FRAGMENTS,
};
use crate::scoring::results::ScoredCandidate;
use crate::scoring::run_plan::RunPlan;
use crate::scoring::spectrum::SpectralBlocks;
use crate::scoring::traces::{
    Filled,
    Smoothing,
    TraceSpec,
};
use crate::{
    IonAnnot,
    ReferenceLibrary,
};
use timscentroid::rt_mapping::{
    MS1CycleIndex,
    RTIndex,
};
use timsquery::models::FlatIdx;
use timsquery::{
    ExtractionQuery,
    ResolvedRt,
    Target,
};

/// Which per-thread scoring worker to build.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WorkerKind {
    /// Calibrant search: raw traces only, no dump.
    Calibrant,
    /// Main scoring with smoothing on (the default `[scoring.main]`).
    MainSmoothed,
    /// Main scoring with `[scoring.main] smoothing = "off"`.
    MainRaw,
}

/// A worker of either consumer.
///
/// Not boxed: a fixture builds a handful of workers once, and a box would add
/// a heap allocation to the worker-init bytes `parity_alloc` counts.
#[allow(clippy::large_enum_variant)]
pub enum Worker {
    Calibrant(CalibrantWorker),
    Main(MainWorker),
}

/// A worker as the batch scorers build one, sized for `num_cycles`.
#[must_use]
pub fn new_worker(kind: WorkerKind, num_cycles: usize) -> Worker {
    match kind {
        WorkerKind::Calibrant => Worker::Calibrant(CalibrantWorker::new(num_cycles, false)),
        WorkerKind::MainSmoothed => Worker::Main(MainWorker::new(
            num_cycles,
            TraceSpec::new(Smoothing::SavGol7),
        )),
        WorkerKind::MainRaw => {
            Worker::Main(MainWorker::new(num_cycles, TraceSpec::new(Smoothing::Off)))
        }
    }
}

/// The rescore fold of each row of `data`, after the canonical sort and the
/// seeded shuffle `rescore_with` applies first. `data` is left in that order.
pub fn fold_assignment(
    data: &mut [ScoredCandidate],
    library: &ReferenceLibrary,
    salt: RescoreSeedSalt,
) -> Vec<u8> {
    crate::ml::qvalues::canonicalize_and_shuffle(data, library, salt);
    let folds = usize::from(N_RESCORE_FOLDS);
    (0..data.len())
        .map(|row| u8::try_from(crate::ml::cv::fold_index(row, folds)).expect("fold fits u8"))
        .collect()
}

/// One candidate's all-lane row (linear then nonlinear), as the MLP projects it.
#[must_use]
pub fn all_lane_row(plan: &RunPlan<'_>, candidate: &ScoredCandidate) -> Vec<f64> {
    let mut row = vec![0.0; plan.width()];
    plan.write_all_row(candidate, &mut row);
    row
}

/// One fixed candidate of the synthetic run, extracted once and held ready for
/// each kernel.
pub struct KernelFixture {
    run: &'static SyntheticRun,
    calibration: CalibrationResult,
    flat: FlatIdx,
    /// Refilled by `fill_calibrant`.
    calibrant: CalibrantWorker,
    /// Refilled by `fill_main`; its collectors hold the spectral re-query.
    main: MainWorker,
    /// Held fills of the leaked workers, for the finder seams.
    held_calibrant: Filled<'static, IonAnnot>,
    held_main: Filled<'static, IonAnnot>,
    /// The held main fill's pick, for `measure_apex`.
    located_main: Located<'static, IonAnnot>,
    apex_scratch: ApexScratch,
    pick: Pick,
    competed: ScoredCandidate,
    /// Full lanes: the run library has RT and fragment isotopes.
    plan: RunPlan<'static>,
    lane_row: Vec<f64>,
    /// The RT and fragment-isotope ranges dropped.
    filtered_plan: RunPlan<'static>,
    filtered_lane_row: Vec<f64>,
}

impl KernelFixture {
    /// # Panics
    ///
    /// Panics if the fixed candidate does not extract or score; a fixture bug.
    #[must_use]
    pub fn new() -> Self {
        let run: &'static SyntheticRun = Box::leak(Box::new(SyntheticRun::build()));
        let calibration = run.truth_calibration();
        let flat = fixed_flat(run);
        let num_cycles = run.scorer.index.ms1_cycle_mapping().len();
        let mut calibrant = CalibrantWorker::new(num_cycles, false);
        let mut main = MainWorker::new(num_cycles, TraceSpec::new(Smoothing::SavGol7));
        extract_broad(run, flat, &mut calibrant.extraction);
        extract_calibrated(run, &calibration, flat, &mut main.extraction);

        let held: &'static mut CalibrantWorker =
            Box::leak(Box::new(CalibrantWorker::new(num_cycles, false)));
        extract_broad(run, flat, &mut held.extraction);
        let held_calibrant = held
            .traces
            .fill(held.extraction.as_ref().expect("extracted"));
        let held: &'static mut MainWorker = Box::leak(Box::new(MainWorker::new(
            num_cycles,
            TraceSpec::new(Smoothing::SavGol7),
        )));
        extract_calibrated(run, &calibration, flat, &mut held.extraction);
        let held_main = held
            .traces
            .fill(held.extraction.as_ref().expect("extracted"));
        assert!(held_main.is_smoothed(), "the fixed main fill smooths");
        let mapping = run.scorer.index.ms1_cycle_mapping();
        let located_main = Located::new(held_main, profile_argmax, &|cycle| rt_ms(mapping, cycle))
            .expect("fixed traces have an apex");
        let pick = *located_main.pick();

        let (scored, _, _) = run
            .scorer
            .batch_scorer(
                &run.library,
                calibration.bounds(),
                calibration.poisson_gain(),
                None,
                None,
            )
            .score(&[flat]);
        let competed = scored
            .into_iter()
            .next()
            .expect("the fixed candidate scores");
        let plan = RunPlan::new(&run.library);
        let lane_row = all_lane_row(&plan, &competed);
        let filtered: &'static ReferenceLibrary =
            Box::leak(Box::new(run.library_with(LibraryOptions {
                rt: false,
                fragment_isotopes: false,
                ..LibraryOptions::DEFAULT
            })));
        let filtered_plan = RunPlan::new(filtered);
        assert!(
            filtered_plan.width() < plan.width(),
            "the filtered plan drops lanes"
        );
        let filtered_lane_row = all_lane_row(&filtered_plan, &competed);
        let mut fixture = Self {
            run,
            calibration,
            flat,
            calibrant,
            main,
            held_calibrant,
            held_main,
            located_main,
            apex_scratch: ApexScratch::new(TOP_N_FRAGMENTS),
            pick,
            competed,
            plan,
            lane_row,
            filtered_plan,
            filtered_lane_row,
        };
        fixture.fill_calibrant();
        fixture.fill_main();
        fixture.spectral_requery();
        fixture
    }

    /// Cycles in the calibrated (main) extraction.
    #[must_use]
    pub fn main_cycles(&self) -> usize {
        self.held_main.traces().len()
    }

    /// Cycles in the broad (calibrant) extraction.
    #[must_use]
    pub fn calibrant_cycles(&self) -> usize {
        self.held_calibrant.traces().len()
    }

    pub fn fill_calibrant(&mut self) {
        let extraction = self.calibrant.extraction.as_ref().expect("extracted");
        let filled = self.calibrant.traces.fill(extraction);
        assert!(!filled.is_smoothed());
    }

    pub fn fill_main(&mut self) {
        let extraction = self.main.extraction.as_ref().expect("extracted");
        let filled = self.main.traces.fill(extraction);
        assert!(filled.is_smoothed());
    }

    /// # Panics
    ///
    /// Panics if the fixed traces have no apex; a fixture bug.
    #[must_use]
    pub fn find_calibrant(&self) -> Pick {
        self.find(self.held_calibrant)
    }

    /// # Panics
    ///
    /// Panics if the fixed traces have no apex; a fixture bug.
    #[must_use]
    pub fn find_main(&self) -> Pick {
        self.find(self.held_main)
    }

    fn find(&self, filled: Filled<'static, IonAnnot>) -> Pick {
        let mapping = self.run.scorer.index.ms1_cycle_mapping();
        let located = Located::new(filled, profile_argmax, &|cycle| rt_ms(mapping, cycle))
            .expect("fixed traces have an apex");
        *located.pick()
    }

    /// # Panics
    ///
    /// Panics if the fixed apex does not measure; a fixture bug.
    pub fn measure_apex(&mut self) -> ApexBlocks {
        measure_apex(&self.located_main, &mut self.apex_scratch).expect("fixed apex measures")
    }

    /// Fills the worker's refined (and isotope) collectors.
    pub fn spectral_requery(&mut self) {
        let query = self.run.library.item_at(self.flat);
        let bounds = self.calibration.bounds();
        let rt = bounds.at_apex(ObservedRTSeconds(
            self.pick.retention_time_ms() as f32 / 1000.0,
        ));
        self.main
            .spectrum
            .requery(&self.run.scorer.index, &query, rt, bounds);
    }

    /// # Panics
    ///
    /// Panics if `spectral_requery` has not run; it runs in `new`.
    #[must_use]
    pub fn spectral_blocks(&self) -> SpectralBlocks {
        self.main
            .spectrum
            .blocks(&self.run.library.item_at(self.flat))
    }

    /// Projects the fixed competed row into reused scratch; returns its sum so
    /// the projection cannot be optimized out.
    pub fn project_lanes(&mut self) -> f64 {
        self.plan.write_all_row(&self.competed, &mut self.lane_row);
        self.lane_row.iter().sum()
    }

    /// [`Self::project_lanes`] through the filtered plan: RT and
    /// fragment-isotope ranges dropped, so each row copies several ranges.
    pub fn project_lanes_filtered(&mut self) -> f64 {
        self.filtered_plan
            .write_all_row(&self.competed, &mut self.filtered_lane_row);
        self.filtered_lane_row.iter().sum()
    }
}

impl Default for KernelFixture {
    fn default() -> Self {
        Self::new()
    }
}

fn rt_ms(mapping: &timscentroid::rt_mapping::CycleToRTMapping<MS1CycleIndex>, cycle: usize) -> u32 {
    mapping
        .rt_milis_for_index(&MS1CycleIndex::new(
            u32::try_from(cycle).expect("cycle fits u32"),
        ))
        .expect("cycle inside the run")
}

/// The strongest planted target elution: a clean, representative extraction.
fn fixed_flat(run: &SyntheticRun) -> FlatIdx {
    let geom = run.library.geometry();
    run.planted
        .iter()
        .filter(|planted| geom.is_target(planted.flat))
        .max_by(|a, b| a.amplitude.total_cmp(&b.amplitude))
        .expect("the fixture plants targets")
        .flat
}

fn extract_broad(run: &SyntheticRun, flat: FlatIdx, slot: &mut Option<Extraction<IonAnnot>>) {
    extract_within(run, &run.broad_bounds(), flat, slot);
}

/// The calibrated extraction main scoring builds for `flat`.
fn extract_calibrated(
    run: &SyntheticRun,
    calibration: &CalibrationResult,
    flat: FlatIdx,
    slot: &mut Option<Extraction<IonAnnot>>,
) {
    let rt = extract_within(run, calibration.bounds(), flat, slot);
    assert!(
        rt.center().is_some(),
        "a calibrated extraction restricts RT"
    );
}

/// The primary extraction for `flat` within `bounds`; returns its window.
fn extract_within(
    run: &SyntheticRun,
    bounds: &QueryBounds,
    flat: FlatIdx,
    slot: &mut Option<Extraction<IonAnnot>>,
) -> ResolvedRt {
    let query = run.library.item_at(flat);
    let rt = bounds
        .primary(query.library_rt())
        .expect("fixed candidate's window resolves");
    build_extraction_into(
        slot,
        &ExtractionQuery::new(&query, rt),
        &run.scorer.index,
        bounds.peak(),
    )
    .expect("fixed candidate extracts");
    rt
}

/// Calibrant search's batch scoring over every gated slot of a library as
/// one batch, reusable so a test can warm its workers and then measure one
/// pass. Gating counts into the timings passed to [`Self::new`].
pub struct CalibrantBatch<'a, I: crate::ScorerQueriable>(crate::calibration::GatedBatch<'a, I>);

impl<'a, I: crate::ScorerQueriable> CalibrantBatch<'a, I> {
    #[must_use]
    pub fn new(
        scorer: &'a crate::Scorer<I>,
        library: &'a ReferenceLibrary,
        bounds: &'a QueryBounds,
        config: &crate::calibration::CalibrationConfig,
        timings: &mut crate::scoring::PrescoreTimings,
    ) -> Self {
        Self(crate::calibration::GatedBatch::new(
            scorer, library, bounds, config, timings,
        ))
    }

    /// Slots that passed the range gate.
    #[must_use]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.len() == 0
    }

    /// Scores every gated slot; returns how many calibrants the batch kept.
    pub fn score(&mut self, timings: &mut crate::scoring::PrescoreTimings) -> usize {
        self.0.score(timings)
    }
}
