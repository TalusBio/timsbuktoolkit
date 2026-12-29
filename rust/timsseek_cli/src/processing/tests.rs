use super::*;
use parquet::file::reader::{
    FileReader,
    SerializedFileReader,
};
use std::fs::File;
use timscentroid::indexing::{
    IndexedPeak,
    IndexedPeakGroup,
};
use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
};
use timscentroid::{
    MobilityAxis,
    QuadrupoleIsolationScheme,
};
use timsquery::chemistry::analyte::Analyte;
use timsquery::models::capabilities::TargetCapabilities;
use timsquery::models::{
    Row,
    TargetColumnsBuilder,
};
use timsquery::serde::TargetTable;
use timsquery::{
    IndexedTimstofPeaks,
    Tolerance,
};
use timsseek::data_sources::reference_library::ReferenceLibrary;
use timsseek::models::DecoyPolicy;
use timsseek::scoring::RunMeasures;

pub(super) fn scorer_with_window(
    window: QuadrupoleIsolationScheme,
    end_ms: u32,
) -> Scorer<IndexedTimstofPeaks> {
    let ms1 = [IndexedPeak {
        mz: 500.0,
        intensity: 100.0,
        mobility_ook0: Default::default(),
        cycle_index: MS1CycleIndex::new(1),
    }];
    let ms2 =
        [(300.0, 100.0), (350.0, 25.0), (400.0, 25.0), (450.0, 25.0)].map(|(mz, intensity)| {
            IndexedPeak {
                mz,
                intensity,
                mobility_ook0: Default::default(),
                cycle_index: WindowCycleIndex::new(1),
            }
        });
    let (ms1, _) =
        IndexedPeakGroup::testing_new(ms1.into(), CycleToRTMapping::new(vec![0, end_ms]), 4);
    let (ms2, _) =
        IndexedPeakGroup::testing_new(ms2.into(), CycleToRTMapping::new(vec![0, end_ms]), 4);
    let index = IndexedTimstofPeaks::from_parts(ms1, vec![(window, ms2)])
        .with_mobility_axis(MobilityAxis::Absent);
    Scorer {
        fragmented_range: index.fragmented_range().unwrap(),
        index,
        scoring: Default::default(),
    }
}

fn library(mode: ResultMode) -> ReferenceLibrary {
    let mut builder = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
    // The first two entries share a window and fragments. The third is admitted
    // but has no signal, and the fourth is rejected by the range gate.
    let mut intensities = Vec::with_capacity(16);
    for (sequence, mz, first_fragment, reference) in [
        ("PEPTIDEK", 500.0, 300.0, [1.0, 0.25, 0.25, 0.25]),
        ("PEPTIDER", 501.0, 300.0, [0.25, 1.0, 0.25, 0.25]),
        ("PEPTIDDK", 502.0, 310.0, [1.0, 0.25, 0.25, 0.25]),
        ("PEPTIDAK", 600.0, 300.0, [1.0, 0.25, 0.25, 0.25]),
    ] {
        builder.push_row(Row {
            precursor_mz: mz,
            charge: 2,
            frags: &[
                (IonAnnot::try_from("b3").unwrap(), first_fragment),
                (IonAnnot::try_from("y3").unwrap(), first_fragment + 50.0),
                (IonAnnot::try_from("y4").unwrap(), first_fragment + 100.0),
                (IonAnnot::try_from("y5").unwrap(), first_fragment + 150.0),
            ],
            analyte: Analyte::from_sequence(sequence).as_input(),
            is_decoy: mode == ResultMode::Rescored && mz == 501.0,
            ..Default::default()
        });
        intensities.extend(reference);
    }
    ReferenceLibrary::try_from(TargetTable::Mzpaf {
        geom: builder.seal(DecoyPolicy::Never).unwrap(),
        frag_intens: Some(intensities),
    })
    .unwrap()
}

#[test]
fn run_wide_passes_retain_rows_across_batches() {
    let window = QuadrupoleIsolationScheme::from_xxyy(
        [(490.0, 495.0, 0.0, 0.5), (499.0, 510.0, 1.0, 2.0)].into_iter(),
    );
    let scorer = scorer_with_window(window, 100);
    let calibration = ScoringCalibration::broad(
        &Tolerance::default(),
        scorer.index.mobility_axis(),
        scorer.index.ms1_cycle_mapping(),
    );

    for mode in [ResultMode::Raw, ResultMode::Rescored] {
        let library = library(mode);
        assert_eq!(RunPlan::new(&library, RunMeasures::default()).mode(), mode);
        let mut report = PipelineReport {
            raw_scores: mode == ResultMode::Raw,
            ..Default::default()
        };
        let mut batches = scorer.batch_scorer(&library, &calibration, None).unwrap();
        let mut rows = score_library(&mut batches, 1, &mut report);
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].scoring.identity.precursor_mz, 500.0);
        assert_eq!(rows[1].scoring.identity.precursor_mz, 501.0);
        assert_eq!(report.total_scored, 2);
        assert_eq!(report.phase3_skips.no_observed_signal, 1);
        assert_eq!(report.phase3_skips.precursor_out_of_fragmented_range, 1);
        assert_eq!(rows.capacity(), 2, "release the unscored entry's slot");
        batches.fit_scans(&mut rows).unwrap();
        assert!(rows[1].scoring.shadow.shadow_retained < 0.01);
        if mode == ResultMode::Raw {
            let plan = RunPlan::new(&library, RunMeasures::default());
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join(RESULTS_PARQUET);
            let mut writer = ResultParquetWriter::new(&path, 1, &plan).unwrap();
            write_rows(&mut writer, rows).unwrap();
            writer.close().unwrap();
            let reader = SerializedFileReader::new(File::open(path).unwrap()).unwrap();
            assert_eq!(reader.metadata().file_metadata().num_rows(), 2);
        }
    }
}
