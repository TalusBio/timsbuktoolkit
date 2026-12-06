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
//! | `fill_calibrant` | `TraceScorer::prepare(Stage::Calibrant)` on the broad extraction |
//! | `fill_main` | `TraceScorer::prepare(Stage::Final)` on the calibrated extraction, smoothing on |
//! | `find_calibrant`, `find_main` | `TraceScorer::suggest_apex` |
//! | `measure_apex` | `TraceScorer::apex_evidence` + `TraceScorer::score_at` |
//! | `spectral_requery` | `Scorer::execute_secondary_query` (recenter, refine, isotope) |
//! | `spectral_blocks` | offsets, relative intensities and secondary lazyscores off the refined collector |
//! | `project_lanes` | `write_competed_all_row` (the MLP's all-lane row) |

use super::synthetic::SyntheticRun;
use crate::ReferenceLibrary;
use crate::ml::{
    N_RESCORE_FOLDS,
    RescoreSeedSalt,
};
use crate::rt_calibration::CalibrationResult;
use crate::scoring::apex_finding::{
    ApexBlocks,
    ApexLocation,
    RelativeIntensityCollector,
};
use crate::scoring::extraction::build_extraction_into;
use crate::scoring::offsets::MzMobilityOffsets;
use crate::scoring::pipeline::{
    ScoringWorker,
    SecondaryLazyScoresRaw,
    TOP_N_FRAGMENTS,
};
use crate::scoring::results::CompetedCandidate;
use crate::scoring::stage::Stage;
use timscentroid::rt_mapping::{
    MS1CycleIndex,
    RTIndex,
};
use timsquery::models::FlatIdx;
use timsquery::models::tolerance::RtTolerance;
use timsquery::{
    ExtractionQuery,
    ResolvedRt,
    RtSelection,
    Target,
};

/// Which per-thread scoring worker to build.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WorkerKind {
    /// Phase 1 (calibrant search): raw traces only.
    Calibrant,
    /// Phase 3 with `denoise_traces = true` (the default).
    MainSmoothed,
    /// Phase 3 with `denoise_traces = false`.
    MainRaw,
}

/// A worker as the batch scorers build one, sized for `num_cycles`.
#[must_use]
pub fn new_worker(kind: WorkerKind, num_cycles: usize) -> ScoringWorker {
    match kind {
        WorkerKind::Calibrant => ScoringWorker::new(num_cycles, TOP_N_FRAGMENTS),
        WorkerKind::MainSmoothed => {
            ScoringWorker::with_denoising(num_cycles, TOP_N_FRAGMENTS, true)
        }
        WorkerKind::MainRaw => ScoringWorker::with_denoising(num_cycles, TOP_N_FRAGMENTS, false),
    }
}

/// The rescore fold of each row of `data`, after the canonical sort and the
/// seeded shuffle every rescorer applies first. `data` is left in that order.
pub fn fold_assignment(data: &mut [CompetedCandidate], salt: RescoreSeedSalt) -> Vec<u8> {
    crate::ml::qvalues::canonicalize_and_shuffle(data, salt);
    let folds = usize::from(N_RESCORE_FOLDS);
    (0..data.len())
        .map(|row| u8::try_from(crate::ml::cv::fold_index(row, folds)).expect("fold fits u8"))
        .collect()
}

/// One candidate's all-lane row (linear then nonlinear), as the MLP projects it.
#[must_use]
pub fn all_lane_row(library: &ReferenceLibrary, candidate: &CompetedCandidate) -> Vec<f64> {
    let mut row = vec![0.0; crate::ml::qvalues::all_ncols(library)];
    crate::ml::qvalues::write_competed_all_row(library, candidate, &mut row);
    row
}

/// One fixed candidate of the synthetic run, extracted once and held ready for
/// each kernel.
pub struct KernelFixture {
    run: SyntheticRun,
    calibration: CalibrationResult,
    flat: FlatIdx,
    calibrant: ScoringWorker,
    main: ScoringWorker,
    location: Option<ApexLocation>,
    apex: Option<ApexBlocks>,
    competed: CompetedCandidate,
    lane_row: Vec<f64>,
}

impl KernelFixture {
    /// # Panics
    ///
    /// Panics if the fixed candidate does not extract or score; a fixture bug.
    #[must_use]
    pub fn new() -> Self {
        let run = SyntheticRun::build();
        let calibration = run.truth_calibration();
        let flat = fixed_flat(&run);
        let num_cycles = run.scorer.index.ms1_cycle_mapping().len();
        let mut calibrant = new_worker(WorkerKind::Calibrant, num_cycles);
        let mut main = new_worker(WorkerKind::MainSmoothed, num_cycles);
        extract_broad(&run, flat, &mut calibrant);
        extract_calibrated(&run, &calibration, flat, &mut main);
        let (scored, _, _) = run
            .scorer
            .batch_scorer(&run.library, Some(&calibration), None, None)
            .score(&[flat]);
        let competed = scored
            .into_iter()
            .next()
            .expect("the fixed candidate scores")
            .into_competed();
        let lane_row = all_lane_row(&run.library, &competed);
        let mut fixture = Self {
            run,
            calibration,
            flat,
            calibrant,
            main,
            location: None,
            apex: None,
            competed,
            lane_row,
        };
        fixture.fill_calibrant();
        fixture.fill_main();
        fixture.location = Some(fixture.find_main());
        fixture.apex = Some(fixture.measure_apex());
        fixture.spectral_requery();
        fixture
    }

    /// Cycles in the calibrated (main) extraction.
    #[must_use]
    pub fn main_cycles(&self) -> usize {
        self.main_extraction().chromatograms.num_cycles()
    }

    /// Cycles in the broad (calibrant) extraction.
    #[must_use]
    pub fn calibrant_cycles(&self) -> usize {
        self.calibrant_extraction().chromatograms.num_cycles()
    }

    /// # Panics
    ///
    /// Panics if the fixed extraction cannot be traced; a fixture bug.
    pub fn fill_calibrant(&mut self) {
        let extraction = self.calibrant.extraction.as_ref().expect("extracted");
        self.calibrant
            .scorer
            .prepare(Stage::Calibrant, extraction)
            .expect("fixed extraction traces");
    }

    /// # Panics
    ///
    /// Panics if the fixed extraction cannot be traced; a fixture bug.
    pub fn fill_main(&mut self) {
        let extraction = self.main.extraction.as_ref().expect("extracted");
        self.main
            .scorer
            .prepare(Stage::Final, extraction)
            .expect("fixed extraction traces");
    }

    /// # Panics
    ///
    /// Panics if the fixed traces have no apex; a fixture bug.
    #[must_use]
    pub fn find_calibrant(&self) -> ApexLocation {
        let offset = self.calibrant_extraction().chromatograms.cycle_offset();
        self.calibrant
            .scorer
            .suggest_apex(&|cycle| self.rt_ms(cycle), offset)
            .expect("fixed traces have an apex")
    }

    /// # Panics
    ///
    /// Panics if the fixed traces have no apex; a fixture bug.
    #[must_use]
    pub fn find_main(&self) -> ApexLocation {
        let offset = self.main_extraction().chromatograms.cycle_offset();
        self.main
            .scorer
            .suggest_apex(&|cycle| self.rt_ms(cycle), offset)
            .expect("fixed traces have an apex")
    }

    /// # Panics
    ///
    /// Panics if the fixed apex does not measure; a fixture bug.
    pub fn measure_apex(&mut self) -> ApexBlocks {
        let location = self.location.expect("located in new");
        let mapping = self.run.scorer.index.ms1_cycle_mapping();
        let rt_ms = |cycle: usize| {
            mapping
                .rt_milis_for_index(&MS1CycleIndex::new(
                    u32::try_from(cycle).expect("cycle fits u32"),
                ))
                .expect("cycle inside the run")
        };
        let extraction = self.main.extraction.as_ref().expect("extracted");
        let evidence = self.main.scorer.apex_evidence(extraction);
        self.main
            .scorer
            .score_at(
                extraction,
                &evidence,
                location.apex_cycle,
                &location,
                &rt_ms,
            )
            .expect("fixed apex measures")
    }

    /// Fills the worker's refined (and isotope) collectors.
    pub fn spectral_requery(&mut self) {
        let query = self.run.library.item_at(self.flat);
        let spectral = self.calibration.get_spectral_tolerance();
        let isotope = self.calibration.get_isotope_tolerance();
        self.run.scorer.execute_secondary_query(
            &query,
            self.apex.as_ref().expect("measured in new"),
            &spectral,
            &isotope,
            &mut self.main,
        );
    }

    /// # Panics
    ///
    /// Panics if `spectral_requery` has not run; it runs in `new`.
    #[must_use]
    pub fn spectral_blocks(
        &self,
    ) -> (
        MzMobilityOffsets,
        RelativeIntensityCollector,
        SecondaryLazyScoresRaw,
    ) {
        let inner = self.main.inner_collector.as_ref().expect("requeried");
        let isotope = self.main.isotope_collector.as_ref();
        let reference_mobility = f64::from(self.run.library.item_at(self.flat).mobility_ook0());
        (
            MzMobilityOffsets::new(inner, reference_mobility),
            RelativeIntensityCollector::new(inner),
            crate::scoring::pipeline::compute_secondary_lazyscores(inner, isotope),
        )
    }

    /// Projects the fixed competed row into reused scratch; returns its sum so
    /// the projection cannot be optimized out.
    pub fn project_lanes(&mut self) -> f64 {
        crate::ml::qvalues::write_competed_all_row(
            &self.run.library,
            &self.competed,
            &mut self.lane_row,
        );
        self.lane_row.iter().sum()
    }

    fn main_extraction(&self) -> &crate::scoring::apex_finding::Extraction<crate::IonAnnot> {
        self.main.extraction.as_ref().expect("extracted")
    }

    fn calibrant_extraction(&self) -> &crate::scoring::apex_finding::Extraction<crate::IonAnnot> {
        self.calibrant.extraction.as_ref().expect("extracted")
    }

    fn rt_ms(&self, cycle: usize) -> u32 {
        self.run
            .scorer
            .index
            .ms1_cycle_mapping()
            .rt_milis_for_index(&MS1CycleIndex::new(
                u32::try_from(cycle).expect("cycle fits u32"),
            ))
            .expect("cycle inside the run")
    }
}

impl Default for KernelFixture {
    fn default() -> Self {
        Self::new()
    }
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

fn extract_broad(run: &SyntheticRun, flat: FlatIdx, worker: &mut ScoringWorker) {
    let query = run.library.item_at(flat);
    let index = &run.scorer.index;
    let tolerance = &run.scorer.broad_tolerance;
    let rt = ResolvedRt::from_mapping(
        RtSelection::FullRun,
        &tolerance.rt,
        index.ms1_cycle_mapping(),
    )
    .expect("full run resolves");
    build_extraction_into(
        &mut worker.extraction,
        &ExtractionQuery::new(&query, rt),
        index,
        &tolerance.peak_tolerance(),
        Some(TOP_N_FRAGMENTS),
    )
    .expect("fixed candidate extracts");
}

/// The calibrated extraction Phase 3 builds for `flat`.
fn extract_calibrated(
    run: &SyntheticRun,
    calibration: &CalibrationResult,
    flat: FlatIdx,
    worker: &mut ScoringWorker,
) {
    let query = run.library.item_at(flat);
    let index = &run.scorer.index;
    let library_rt = query.library_rt().expect("fixture rows carry RT");
    let observed = calibration
        .convert_irt(library_rt)
        .expect("fixed candidate is on the curve");
    let tolerance =
        calibration.get_tolerance(query.mono_precursor_mz(), query.mobility_ook0(), library_rt);
    assert!(
        !matches!(tolerance.rt, RtTolerance::Unrestricted),
        "a calibrated extraction restricts RT"
    );
    let rt = ResolvedRt::from_mapping(
        RtSelection::Centered(observed),
        &tolerance.rt,
        index.ms1_cycle_mapping(),
    )
    .expect("calibrated window resolves");
    build_extraction_into(
        &mut worker.extraction,
        &ExtractionQuery::new(&query, rt),
        index,
        &tolerance.peak_tolerance(),
        Some(TOP_N_FRAGMENTS),
    )
    .expect("fixed candidate extracts");
}
