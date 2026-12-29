use super::*;
use crate::calibration::selection::tests::score_slots;
use crate::calibration::top_n::{
    CalibrantPick,
    CalibrantTopN,
};
use crate::calibration::{
    CalibrantInputs,
    CalibrantSearch,
    CalibrationConfig,
    RtLink,
};
use crate::scoring::QueryBounds;
use crate::scoring::pipeline::{
    CalibrantWorker,
    Scorer,
};
use crate::scoring::timings::PrescoreTimings;
use rt_calibration::{
    LibraryRT,
    NoCurve,
    ObservedRTSeconds,
};

pub(in crate::calibration) struct TestIndex {
    pub(in crate::calibration) rt:
        timscentroid::rt_mapping::CycleToRTMapping<timscentroid::rt_mapping::MS1CycleIndex>,
    pub(in crate::calibration) queries: std::sync::Mutex<Vec<(f32, timsquery::PeakTolerance)>>,
    pub(in crate::calibration) mobility_axis: timscentroid::MobilityAxis,
    /// Intensity by fragment m/z and global MS1 cycle. `None` adds nothing.
    pub(in crate::calibration) fragment_trace: Option<fn(f64, usize) -> f32>,
}

impl crate::traits::MappableRTCycles for TestIndex {
    fn ms1_cycle_mapping(
        &self,
    ) -> &timscentroid::rt_mapping::CycleToRTMapping<timscentroid::rt_mapping::MS1CycleIndex> {
        &self.rt
    }

    fn mobility_axis(&self) -> timscentroid::MobilityAxis {
        self.mobility_axis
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
        use timsquery::models::aggregators::spectrum_agg::{
            MatchedPeak,
            MsLevel,
        };
        let matched = |level, reference_mz, observed: f64| MatchedPeak {
            level,
            reference_mz,
            mz: observed as f32,
            mobility_ook0: 1.01,
            intensity: 100.0,
        };

        self.queries
            .lock()
            .unwrap()
            .push((query.spectrum.rt.center().unwrap().0, tolerance.clone()));
        for ((label, mz), values) in query.spectrum.iter_mut_precursors() {
            for ppm in [2.0, 6.0] {
                let observed = mz * (1.0 + ppm * 1e-6);
                values.add(100.0, observed, 1.01);
                if label >= 0 {
                    (query.observe_peak)(matched(MsLevel::Ms1, mz, observed));
                }
            }
        }
        for ((_, &mz), values) in query.spectrum.iter_mut_fragments() {
            for ppm in [-12.0, 0.0, 6.0] {
                let observed = mz * (1.0 + ppm * 1e-6);
                values.add(100.0, observed, 1.01);
                (query.observe_peak)(matched(MsLevel::Ms2, mz, observed));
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
            mobility: Some(1.0),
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
            mobility_axis: timscentroid::MobilityAxis::Absent,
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
    (library, scorer)
}

fn broad_bounds(scorer: &Scorer<TestIndex>) -> QueryBounds {
    use crate::traits::MappableRTCycles;
    QueryBounds::broad(
        &timsquery::Tolerance::default(),
        scorer.index.mobility_axis(),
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
    let mut worker = CalibrantWorker::new(library.ion_limits(), 21, false);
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
    for (library_rt, mobility_axis) in [
        (None, timscentroid::MobilityAxis::Ook0),
        (Some(10.0), timscentroid::MobilityAxis::Ook0),
        (None, timscentroid::MobilityAxis::Absent),
        (
            Some(10.0),
            timscentroid::MobilityAxis::Unread(timscentroid::UnreadAxis::FaimsVoltage),
        ),
    ] {
        let has_mobility = mobility_axis == timscentroid::MobilityAxis::Ook0;
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        let fragments = [(IonAnnot::try_from("y1").unwrap(), 300.0)];
        builder.push_row(Row {
            precursor_mz: 500.0,
            charge: 2,
            mobility: Some(1.0),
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
                mobility_axis,
                fragment_trace: None,
            },
            fragmented_range: timsquery::utils::TupleRange::try_new(100.0, 1000.0).unwrap(),
            scoring: crate::scoring::params::ScoringParams::default(),
        };
        let pick = |linked_rt: Option<f64>| CalibrantPick {
            flat: lib.geometry().flats().next().unwrap(),
            library_rt: LibraryRT(library_rt.unwrap_or(f32::NAN)),
            apex_rt: ObservedRTSeconds(30.0),
            rank: crate::scoring::RankScore::for_tests(20.0),
            linked_rt,
        };
        let config = CalibrationConfig::default();
        let broad = {
            use crate::traits::MappableRTCycles;
            QueryBounds::broad(
                &configured,
                scorer.index.mobility_axis(),
                scorer.index.ms1_cycle_mapping(),
            )
        };
        let identity = RtLink::identity();
        let inputs = CalibrantInputs {
            library: &lib,
            link: &identity,
            config: &config,
            bounds: &broad,
            batch_size: 10,
        };
        let calibrants = Calibrants {
            picks: vec![pick(library_rt.map(f64::from))],
            fit: Err(NoCurve::NoFit),
            timings: PrescoreTimings::default(),
        };
        let measured =
            measure_calibrants(&scorer.index, &lib, &identity, &calibrants, &broad, &config);
        assert_eq!(
            measured.rt.fit,
            RtFit::WholeRun {
                reason: NoCurve::NoFit
            }
        );
        assert_eq!(measured.ms1_mz.errors.n, 6); // Two peaks per isotope (M+0..M+2).
        assert_eq!(measured.ms2_mz.errors.n, 3);
        assert!((measured.ms1_mz.errors.mean - 4.0).abs() < 0.1);
        assert!((measured.ms2_mz.errors.mad - 6.0).abs() < 0.1);
        let table = &measured.calibrants;
        assert_eq!(table.library_rt, [library_rt.map(f64::from)]);
        assert_eq!(
            (&table.in_rt_window[..], &table.likely_real[..]),
            (&[true][..], &[false][..])
        );
        assert!((table.ms1_mz_error_ppm[0].unwrap() - 4.0).abs() < 0.1);
        assert!((table.ms2_mz_error_ppm[0].unwrap() + 2.0).abs() < 0.1);
        // One calibrant cannot support an MS2 fit, even on a searchable axis.
        assert_eq!(table.ms2_mobility, [None]);
        match measured.mobility.fit {
            MobilityFit::RunWide { window } => {
                assert!(has_mobility);
                assert!((table.ms1_mobility[0].unwrap() - 1.01).abs() < 1e-4);
                let MobilityTolerance::Pct((left, right)) = window else {
                    panic!("{window:?}");
                };
                assert_eq!(left, 0.1);
                assert!((right - 1.0).abs() < 0.01);
            }
            MobilityFit::Absent => {
                assert!(!has_mobility);
                assert_eq!(table.ms1_mobility, [None]);
            }
            MobilityFit::Configured { .. } => panic!("the calibrant's mobility was seen"),
            MobilityFit::Fitted { .. } => panic!("one calibrant gives no model"),
        }
        let queries = scorer.index.queries.lock().unwrap();
        // The first query measures m/z errors at the configured tolerance. They
        // are too few for a fit, so the one for mobility uses the m/z fallback.
        let narrowed = crate::calibration::unobserved_mz(&configured, config.fallback_mz_ppm);
        let expected = [
            (30.0, configured.peak_tolerance()),
            (30.0, narrowed.peak_tolerance()),
        ];
        assert_eq!(queries[..], expected[..1 + usize::from(has_mobility)]);
        drop(queries);
        // Calibrant search actually visits RT-free rows rather than returning early.
        if library_rt.is_none() {
            let calibrants = CalibrantSearch::new(&scorer, &inputs, None)
                .unwrap()
                .run(&mut || ());
            assert_eq!(calibrants.fit.unwrap_err(), NoCurve::NoFit);
            assert_eq!(calibrants.timings.n_passed_filter, 1);
            assert_eq!(
                scorer.index.queries.lock().unwrap().len(),
                1 + usize::from(has_mobility)
            );
        }
        // Another library's 1/K0 cannot correct the main one's.
        let to_main = RtLink::to_main(&lib);
        let separate =
            measure_calibrants(&scorer.index, &lib, &to_main, &calibrants, &broad, &config);
        assert_eq!(separate.calibrants.library_mobility, [None]);
    }
}

/// The run has mobility and the library has none: the calibrants show where the
/// peptides are, so scoring does not search every mobility.
#[test]
fn a_library_without_mobility_is_searched_where_the_calibrants_were_seen() {
    use crate::traits::MappableRTCycles;
    use timsquery::models::tolerance::MobilityTolerance;
    use timsquery::models::{
        Row,
        TargetCapabilities,
        TargetColumnsBuilder,
    };

    let fragments = [("y3", 300.0), ("y4", 350.0), ("y5", 400.0)]
        .map(|(label, mz)| (IonAnnot::try_from(label).unwrap(), mz));
    let mut builder = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
    for i in 0..80 {
        builder.push_row(Row {
            precursor_mz: 400.0 + 5.0 * f64::from(i),
            charge: 2 + (i % 2) as u8,
            frags: &fragments,
            ..Default::default()
        });
    }
    let library = ReferenceLibrary::try_from(timsquery::serde::TargetTable::Mzpaf {
        geom: builder
            .seal(timsquery::models::capabilities::DecoyPolicy::Never)
            .unwrap(),
        frag_intens: Some(vec![1.0; 240]),
    })
    .unwrap();
    let index = TestIndex {
        rt: timscentroid::rt_mapping::CycleToRTMapping::new(vec![0, 30_000, 60_000]),
        queries: Default::default(),
        mobility_axis: timscentroid::MobilityAxis::Ook0,
        fragment_trace: None,
    };
    let searched = timsquery::Tolerance {
        mobility: MobilityTolerance::Pct((5.0, 5.0)),
        ..Default::default()
    };
    let calibrants = Calibrants {
        picks: library
            .geometry()
            .flats()
            .map(|flat| CalibrantPick {
                flat,
                library_rt: LibraryRT(f32::NAN),
                apex_rt: ObservedRTSeconds(30.0),
                rank: crate::scoring::RankScore::for_tests(20.0),
                linked_rt: None,
            })
            .collect(),
        fit: Err(NoCurve::NoFit),
        timings: PrescoreTimings::default(),
    };
    let config = CalibrationConfig::default();
    let broad = QueryBounds::broad(&searched, index.mobility_axis(), index.ms1_cycle_mapping());
    let link = RtLink::identity();
    let calibration = measure_calibrants(&index, &library, &link, &calibrants, &broad, &config);
    let scoring = calibration.scoring(&searched, index.ms1_cycle_mapping());
    for query in library.iter() {
        let mobility = scoring.bounds().primary_mobility(&query);
        // `TestIndex` puts every peak at 1.01.
        assert!((mobility.expected().unwrap() - 1.01).abs() < 1e-3);
        assert!(mobility.window().to_option().is_some());
    }
}

#[test]
fn every_batch_is_scored_and_reported() {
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
    let search = CalibrantSearch::new(&scorer, &inputs, None).unwrap();
    assert_eq!(search.n_batches(), 2);
    let mut batches = 0;
    let calibrants = search.run(&mut || batches += 1);
    assert_eq!(batches, 2);
    assert_eq!(calibrants.timings.n_scored, 2);
}
