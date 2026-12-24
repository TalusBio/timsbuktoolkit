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

pub(in crate::calibration) struct TestIndex {
    pub(in crate::calibration) rt:
        timscentroid::rt_mapping::CycleToRTMapping<timscentroid::rt_mapping::MS1CycleIndex>,
    pub(in crate::calibration) queries: std::sync::Mutex<Vec<(f32, timsquery::PeakTolerance)>>,
    pub(in crate::calibration) mobility_kind: timscentroid::MobilityKind,
    /// Intensity by fragment m/z, global MS1 cycle and searched tolerance.
    /// `None` adds nothing.
    pub(in crate::calibration) fragment_trace:
        Option<fn(f64, usize, &timsquery::PeakTolerance) -> f32>,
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
        tolerance: &timsquery::PeakTolerance,
    ) {
        let Some(trace) = self.fragment_trace else {
            return;
        };
        let offset = query.cycle_offset();
        let mut fragments_added = 0;
        for ((_, mz), mut chromatogram) in query.iter_mut_fragments() {
            for cycle in offset..offset + chromatogram.len() {
                let intensity = trace(*mz, cycle, tolerance);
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
    let scorer = Scorer {
        index: TestIndex {
            rt: timscentroid::rt_mapping::CycleToRTMapping::new(
                (0..=20).map(|cycle| cycle * 1000).collect(),
            ),
            queries: Default::default(),
            mobility_kind: timscentroid::MobilityKind::Absent,
            fragment_trace: Some(|mz, cycle, _| {
                if mz < 325.0 {
                    return 100.0;
                }
                if cycle == 10 { 150.0 } else { 0.0 }
            }),
        },
        fragmented_range: timsquery::utils::TupleRange::try_new(100.0, 1000.0).unwrap(),
        scoring: crate::scoring::params::ScoringParams::default(),
    };
    (library, scorer)
}

fn broad_bounds(scorer: &Scorer<TestIndex>) -> QueryBounds {
    use crate::traits::MappableRTCycles;
    QueryBounds::broad(
        &timsquery::Tolerance::default(),
        scorer.index.ms1_cycle_mapping(),
    )
}

#[test]
fn calibrant_top_n_prefers_higher_lazyscore_over_higher_apex_profile() {
    let (library, scorer) = flat_and_spike_candidates();
    let mut flats = library.geometry().flats();
    let broad = flats.next().unwrap();
    let narrow = flats.next().unwrap();
    let bounds = broad_bounds(&scorer);
    let mut worker = CalibrantWorker::new(21, false);
    let mut timings = PrescoreTimings::default();
    let mut pick = |flat| {
        scorer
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

    let candidates = score_slots(&scorer, &library, &bounds, vec![broad, narrow], None);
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
    let (library, scorer) = flat_and_spike_candidates();
    let flats: Vec<_> = library.geometry().flats().collect();
    let bounds = broad_bounds(&scorer);
    let kept = score_slots(&scorer, &library, &bounds, flats, Some(&dump));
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
        let scorer = Scorer {
            index: TestIndex {
                rt: timscentroid::rt_mapping::CycleToRTMapping::new(vec![0, 30_000, 60_000]),
                queries: Default::default(),
                mobility_kind,
                fragment_trace: Some(|_, cycle, _| if cycle == 1 { 100.0 } else { 0.0 }),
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
            QueryBounds::broad(&configured, scorer.index.ms1_cycle_mapping())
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
            &scorer,
            &inputs,
            &[pick(library_rt.map(f64::from))],
            &[pick(library_rt.map(f64::from))],
            &configured,
        );
        assert!(!calibration.has_rt_calibration());
        assert_eq!(calibration.errors().ms1_mz_ppm.n, 6); // Two peaks per isotope (M+0..M+2).
        assert_eq!(calibration.errors().ms2_mz_ppm.n, 3);
        assert_eq!(calibration.errors().mobility_pct.n, expected_mobility_count);
        // One calibrant cannot support an MS2 fit, even on a searchable axis.
        assert!(calibration.mobility_summary().is_none());
        assert_eq!(calibration.errors().rt_seconds.n, 0);
        assert!((calibration.errors().ms1_mz_ppm.mean - 4.0).abs() < 0.1);
        assert!((calibration.errors().ms2_mz_ppm.mad - 6.0).abs() < 0.1);
        if expected_mobility_count > 0 {
            assert!((calibration.errors().mobility_pct.mean - 1.0).abs() < 0.01);
        } else {
            assert_eq!(&calibration.peak_tolerance().mobility, &configured.mobility);
        }
        let queries = scorer.index.queries.lock().unwrap();
        // The m/z errors are observed within the configured tolerance, the rest
        // within the windows read from them, here the fallback.
        let narrowed = crate::rt_calibration::unobserved_mz(&configured, config.fallback_mz_ppm);
        assert_eq!(
            *queries,
            [
                (30.0, configured.peak_tolerance()),
                (30.0, narrowed.peak_tolerance())
            ]
        );
        drop(queries);
        // An empty main-library link must not suppress auxiliary-library mass
        // calibration; its calibrants link to nothing.
        let empty = empty_main_link();
        let calibration = calibrate(
            &scorer,
            &CalibrantInputs {
                link: &empty,
                ..inputs
            },
            &[pick(None)],
            &[pick(None)],
            &configured,
        );
        assert_eq!(calibration.errors().ms1_mz_ppm.n, 6);
        assert_eq!(calibration.errors().ms2_mz_ppm.n, 3);
        assert!(!calibration.has_rt_calibration());
        // Calibrant search actually visits RT-free rows rather than returning early.
        if library_rt.is_none() {
            let calibrants = CalibrantSearch::new(&scorer, &inputs, None)
                .run(&mut |_, _| ControlFlow::Continue(()))
                .unwrap();
            assert_eq!(calibrants.timings.n_passed_filter, 1);
            assert_eq!(scorer.index.queries.lock().unwrap().len(), 4);
        }
    }
}

/// A candidate whose peaks lie outside the observed m/z windows ranks high in
/// the wide search only, and is not a calibrant for the other fits.
#[test]
fn rescoring_drops_a_candidate_that_needs_the_wide_window() {
    use timsquery::models::tolerance::MzTolerance;

    use crate::traits::MappableRTCycles;

    let (library, mut scorer) = flat_and_spike_candidates();
    scorer.index.fragment_trace = Some(|mz, cycle, tolerance| {
        let in_reach =
            mz < 325.0 || matches!(tolerance.ms2, MzTolerance::Ppm((low, _)) if low > 20.0);
        if in_reach && cycle == 10 { 150.0 } else { 0.0 }
    });
    let within = |ppm| {
        let tolerance = timsquery::Tolerance {
            ms2: MzTolerance::Ppm((ppm, ppm)),
            ..Default::default()
        };
        QueryBounds::broad(&tolerance, scorer.index.ms1_cycle_mapping())
    };
    let (wide, observed) = (within(50.0), within(10.0));
    let config = CalibrationConfig::default();
    let link = RtLink::identity();
    let inputs = CalibrantInputs {
        library: &library,
        link: &link,
        config: &config,
        bounds: &wide,
        batch_size: 2,
    };
    let found = CalibrantSearch::new(&scorer, &inputs, None)
        .run(&mut |_, _| ControlFlow::Continue(()))
        .unwrap();
    assert_eq!(found.shortlist.len(), 2);

    let kept = rescore(&scorer, &inputs, &found.shortlist, &observed);
    let real = library.geometry().flats().next().unwrap();
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].flat, real);
    assert_eq!(kept[0].linked_rt, Some(10.0));
}

/// The observer sees the merged calibrants after every batch, and the
/// selection returns the last view it saw; breaking stops the search right
/// after that batch's frame.
#[test]
fn the_observer_sees_every_batch_and_can_abort() {
    let (library, scorer) = flat_and_spike_candidates();
    let bounds = broad_bounds(&scorer);
    let config = CalibrationConfig::default();
    let link = RtLink::identity();
    let inputs = CalibrantInputs {
        library: &library,
        link: &link,
        config: &config,
        bounds: &bounds,
        batch_size: 1,
    };
    let search = CalibrantSearch::new(&scorer, &inputs, None);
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
    let aborted = CalibrantSearch::new(&scorer, &inputs, None).run(&mut |_, _| {
        seen += 1;
        ControlFlow::Break(())
    });
    assert_eq!(aborted.err(), Some(Aborted { batch: 0 }));
    assert_eq!(seen, 1);
}
