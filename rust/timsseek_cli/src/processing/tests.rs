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
    MobilityKind,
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
use timsseek::models::DecoyPolicy;

fn scorer() -> Scorer<IndexedTimstofPeaks> {
    let ms1 = [IndexedPeak {
        mz: 500.0,
        intensity: 100.0,
        mobility_ook0: Default::default(),
        cycle_index: MS1CycleIndex::new(1),
    }];
    let ms2 = [
        IndexedPeak {
            mz: 300.0,
            intensity: 100.0,
            mobility_ook0: Default::default(),
            cycle_index: WindowCycleIndex::new(1),
        },
        IndexedPeak {
            mz: 350.0,
            intensity: 25.0,
            mobility_ook0: Default::default(),
            cycle_index: WindowCycleIndex::new(1),
        },
    ];
    let (ms1, _) =
        IndexedPeakGroup::testing_new(ms1.into(), CycleToRTMapping::new(vec![0, 100]), 4);
    let (ms2, _) =
        IndexedPeakGroup::testing_new(ms2.into(), CycleToRTMapping::new(vec![0, 100]), 4);
    let window = QuadrupoleIsolationScheme::from_xxyy([(490.0, 510.0, 0.0, 2.0)].into_iter());
    Scorer {
        index: IndexedTimstofPeaks::from_parts(ms1, vec![(window, ms2)])
            .with_mobility_kind(MobilityKind::Absent),
        fragmented_range: (490.0, 510.0).try_into().unwrap(),
        scoring: Default::default(),
    }
}

fn library(mode: ResultMode) -> ReferenceLibrary {
    let mut builder = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
    // The first two entries share a window and fragments. The third is admitted
    // but has no signal, and the fourth is rejected by the range gate.
    let mut intensities = Vec::with_capacity(8);
    for (sequence, mz, fragments, reference) in [
        ("PEPTIDEK", 500.0, [300.0, 350.0], [1.0, 0.25]),
        ("PEPTIDER", 501.0, [300.0, 350.0], [0.25, 1.0]),
        ("PEPTIDDK", 502.0, [310.0, 360.0], [1.0, 0.25]),
        ("PEPTIDAK", 600.0, [300.0, 350.0], [1.0, 0.25]),
    ] {
        builder.push_row(Row {
            precursor_mz: mz,
            charge: 2,
            frags: &[
                (IonAnnot::try_from("b2").unwrap(), fragments[0]),
                (IonAnnot::try_from("y3").unwrap(), fragments[1]),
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
fn raw_streaming_retains_no_rows() {
    let scorer = scorer();
    let calibration =
        ScoringCalibration::broad(&Tolerance::default(), scorer.index.ms1_cycle_mapping());
    let library = library(ResultMode::Raw);
    let plan = RunPlan::new(&library);
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join(RESULTS_PARQUET);
    let mut writer = ResultParquetWriter::new(&path, 1, &plan).unwrap();
    let mut report = PipelineReport {
        raw_scores: true,
        ..Default::default()
    };
    let batches = scorer.batch_scorer(&library, &calibration, None, None);
    let rows = score_library(
        batches,
        &library,
        1,
        RowSink::Stream(&mut writer),
        &mut report,
    )
    .unwrap();
    assert!(rows.is_empty());
    assert_eq!(rows.capacity(), 0);
    assert_eq!(report.total_scored, 2);
    writer.close().unwrap();
    let reader = SerializedFileReader::new(File::open(path).unwrap()).unwrap();
    assert_eq!(reader.metadata().file_metadata().num_rows(), 2);
}

#[test]
fn run_wide_passes_retain_rows_across_batches() {
    let scorer = scorer();
    let calibration =
        ScoringCalibration::broad(&Tolerance::default(), scorer.index.ms1_cycle_mapping());
    let shadow = scorer
        .prepare_shadows(calibration.bounds())
        .unwrap()
        .unwrap();

    for (mode, shadow) in [
        (ResultMode::Raw, Some(&shadow)),
        (ResultMode::Rescored, None),
        (ResultMode::Rescored, Some(&shadow)),
    ] {
        let library = library(mode);
        assert_eq!(RunPlan::new(&library).mode(), mode);
        let mut report = PipelineReport {
            raw_scores: mode == ResultMode::Raw,
            ..Default::default()
        };
        let sink = match mode {
            ResultMode::Raw => RowSink::Grow,
            ResultMode::Rescored => RowSink::Bounded(scorer.count_in_fragmented_range(&library)),
        };
        let batches = scorer.batch_scorer(&library, &calibration, None, shadow);
        let mut rows = score_library(batches, &library, 1, sink, &mut report).unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].scoring.identity.precursor_mz, 500.0);
        assert_eq!(rows[1].scoring.identity.precursor_mz, 501.0);
        assert_eq!(report.total_scored, 2);
        assert_eq!(report.phase3_skips.no_observed_signal, 1);
        assert_eq!(report.phase3_skips.precursor_out_of_fragmented_range, 1);
        if mode == ResultMode::Rescored {
            assert_eq!(rows.capacity(), 2, "release the unscored entry's slot");
        }
        if let Some(shadow) = shadow {
            shadow.score(&mut rows, &library).unwrap();
            assert!(rows[1].scoring.shadow.shadow_retained < 1.0);
        }
    }
}
