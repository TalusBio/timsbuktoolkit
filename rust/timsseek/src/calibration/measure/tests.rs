use std::ops::ControlFlow;

use super::*;
use crate::calibration::link::tests::empty_main_link;
use crate::calibration::selection::tests::score_slots;
use crate::calibration::top_n::{
    CalibrantPick,
    CalibrantTopN,
};
use crate::calibration::{
    Aborted,
    CalibrantInputs,
    CalibrantSearch,
    CalibrationConfig,
    RtLink,
};
use crate::rt_calibration::LibraryRT;
use crate::scoring::QueryBounds;
use crate::scoring::pipeline::CalibrantWorker;
use crate::scoring::timings::PrescoreTimings;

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

impl crate::traits::MappableRTCycles for TestIndex {
    fn ms1_cycle_mapping(
        &self,
    ) -> &timscentroid::rt_mapping::CycleToRTMapping<timscentroid::rt_mapping::MS1CycleIndex> {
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
    fn add_query(&self, _: &mut SpectralCollector<IonAnnot, f32>, _: &timsquery::PeakTolerance) {}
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
        scoring: crate::scoring::params::ScoringParams::default(),
    };
    (library, pipeline)
}

fn broad_bounds(pipeline: &Scorer<TestIndex>) -> QueryBounds {
    use crate::traits::MappableRTCycles;
    QueryBounds::broad(
        &timsquery::Tolerance::default(),
        pipeline.index.ms1_cycle_mapping(),
    )
}

#[test]
fn calibrant_top_n_prefers_higher_lazyscore_over_higher_apex_profile() {
    let (library, pipeline) = flat_and_spike_candidates();
    let mut flats = library.geometry().flats();
    let broad = flats.next().unwrap();
    let narrow = flats.next().unwrap();
    let bounds = broad_bounds(&pipeline);
    let mut worker = CalibrantWorker::new(21, false);
    let mut timings = PrescoreTimings::default();
    let mut pick = |flat| {
        pipeline
            .prescore_within(
                &library.item_at(flat),
                &bounds,
                &mut worker,
                &mut timings,
                None,
            )
            .unwrap()
            .0
    };
    assert!(pick(broad).profile_value() > pick(narrow).profile_value());

    let candidates = score_slots(&pipeline, &library, &bounds, vec![broad, narrow], None);
    assert_eq!(candidates.len(), 2);
    let mut heap = CalibrantTopN::new(1);
    for candidate in candidates {
        heap.push(candidate);
    }
    assert_eq!(heap.iter().next().unwrap().flat, narrow);
}

#[test]
fn calibrant_dump_writes_one_row_per_candidate() {
    use crate::scoring::phase1_dump::{
        IDENTITY_COLUMNS,
        Phase1Dump,
    };
    use crate::scoring::phase1_record::Phase1Record;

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
    let kept = score_slots(&pipeline, &library, &bounds, flats, Some(&dump));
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
    let mut kept: Vec<f32> = kept.iter().map(|c| c.rank.get()).collect();
    dumped.sort_by(f32::total_cmp);
    kept.sort_by(f32::total_cmp);
    assert_eq!(dumped, kept);
}

#[test]
fn calibration_measures_at_observed_apex_without_library_rt_or_with_failed_rt_fit() {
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
            scoring: crate::scoring::params::ScoringParams::default(),
        };
        let pick = |linked_rt: Option<f64>| CalibrantPick {
            flat: lib.geometry().flats().next().unwrap(),
            library_rt: LibraryRT(library_rt.unwrap_or(f32::NAN)),
            apex_rt: crate::rt_calibration::ObservedRTSeconds(30.0),
            rank: crate::scoring::RankScore::for_tests(20.0),
            linked_rt,
        };
        let config = CalibrationConfig::default();
        let broad = {
            use crate::traits::MappableRTCycles;
            QueryBounds::broad(&configured, pipeline.index.ms1_cycle_mapping())
        };
        let identity = RtLink::identity();
        let inputs = CalibrantInputs {
            library: &lib,
            link: &identity,
            config: &config,
            bounds: &broad,
            batch_size: 10,
        };
        let calibration = calibrate(
            &pipeline,
            &inputs,
            &[pick(library_rt.map(f64::from))],
            &configured,
        );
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
        // An empty main-library link must not suppress auxiliary-library mass
        // calibration; its calibrants link to nothing.
        let empty = empty_main_link();
        let calibration = calibrate(
            &pipeline,
            &CalibrantInputs {
                link: &empty,
                ..inputs
            },
            &[pick(None)],
            &configured,
        );
        assert_eq!(calibration.errors().ms1_mz_ppm.n, 6);
        assert_eq!(calibration.errors().ms2_mz_ppm.n, 3);
        assert!(!calibration.has_rt_calibration());
        // Calibrant search actually visits RT-free rows rather than returning early.
        if library_rt.is_none() {
            let calibrants = CalibrantSearch::new(&pipeline, &inputs, None)
                .run(&mut |_, _| ControlFlow::Continue(()))
                .unwrap();
            assert_eq!(calibrants.timings.n_passed_filter, 1);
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
        RtSelection::Centered(crate::rt_calibration::ObservedRTSeconds(apex_seconds)),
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
    let mut builder = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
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

/// The observer sees the merged calibrants after every batch, and the
/// selection returns the last view it saw; breaking stops the search right
/// after that batch's frame.
#[test]
fn the_observer_sees_every_batch_and_can_abort() {
    let (library, pipeline) = flat_and_spike_candidates();
    let bounds = broad_bounds(&pipeline);
    let config = CalibrationConfig::default();
    let link = RtLink::identity();
    let inputs = CalibrantInputs {
        library: &library,
        link: &link,
        config: &config,
        bounds: &bounds,
        batch_size: 1,
    };
    let search = CalibrantSearch::new(&pipeline, &inputs, None);
    assert_eq!(search.n_batches(), 2);
    let mut frames = Vec::with_capacity(2);
    let calibrants = search
        .run(&mut |batch, view| {
            frames.push((batch, view.iter().map(|pick| pick.flat).collect::<Vec<_>>()));
            ControlFlow::Continue(())
        })
        .unwrap();
    assert_eq!(frames.len(), 2);
    assert_eq!(frames[0].0, 0);
    assert_eq!(frames[1].0, 1);
    assert_eq!(frames[0].1.len(), 1);
    let kept: Vec<_> = calibrants.picks.iter().map(|pick| pick.flat).collect();
    assert_eq!(frames[1].1, kept);
    assert_eq!(calibrants.timings.n_scored, 2);

    let mut seen = 0;
    let aborted = CalibrantSearch::new(&pipeline, &inputs, None).run(&mut |_, _| {
        seen += 1;
        ControlFlow::Break(())
    });
    assert_eq!(aborted.err(), Some(Aborted { batch: 0 }));
    assert_eq!(seen, 1);
}
