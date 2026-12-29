use super::*;
use crate::calibration::measure::tests::TestIndex;
use timsquery::ResolvedMobility;
use timsquery::models::FlatIdx;
use timsquery::models::tolerance::MobilityTolerance;

#[test]
fn intensity_scale_requires_sixteen_samples_and_uses_positive_upper_median() {
    let mut samples = [0.0; 16];
    samples[..8].fill(2.0);
    assert_eq!(median_ms2_intensity_per_count(&mut samples[..15]), None);
    assert_eq!(median_ms2_intensity_per_count(&mut samples), Some(2.0));
    samples.fill(0.0);
    samples[..7].fill(2.0);
    assert_eq!(median_ms2_intensity_per_count(&mut samples), None);
}

#[test]
fn intensity_scale_pools_five_cycle_contrasts() {
    let keys = vec![
        (IonAnnot::try_from("y1").unwrap(), 300.0),
        (IonAnnot::try_from("y2").unwrap(), 350.0),
    ];
    let mut traces = MzMajorIntensityArray::try_new_empty(keys, 5, 0).unwrap();
    traces
        .arr
        .try_replace_row_with(0, &[3.0, 3.0, 5.0, 3.0, 3.0])
        .unwrap();
    traces.arr.try_replace_row_with(1, &[2.0; 5]).unwrap();
    assert_eq!(intensity_scale_sample(&traces, 2), Some(144.0 / 422.0));
    assert_eq!(intensity_scale_sample(&traces, 1), None);
    assert_eq!(intensity_scale_sample(&traces, 3), None);
}

#[test]
fn intensity_scale_preserves_fragment_summation_order() {
    let keys = vec![
        (IonAnnot::try_from("y1").unwrap(), 300.0),
        (IonAnnot::try_from("y2").unwrap(), 350.0),
        (IonAnnot::try_from("y3").unwrap(), 400.0),
    ];
    let mut traces = MzMajorIntensityArray::try_new_empty(keys, 5, 0).unwrap();
    for (index, height) in [67_108_864.0, 0.5, 0.5].into_iter().enumerate() {
        traces
            .arr
            .try_replace_row_with(index, &[0.0, 0.0, height, 0.0, 0.0])
            .unwrap();
    }
    // Adding each small squared contrast separately rounds it away.
    // Adding the small contrasts first would change the scale's bits.
    let expected = 162_129_586_585_337_856.0_f64 / 2_415_919_140.0;
    assert_eq!(
        intensity_scale_sample(&traces, 2).map(f64::to_bits),
        Some(expected.to_bits())
    );
}

/// A spike at cycle 10 on a flat background. The 5-cycle stencil centred
/// on it reads [100, 100, 200, 100, 100]: fourth difference 600, weight
/// 10600. A window off by one cycle gives 160000 / 8600 instead.
const SPIKE_CYCLE: usize = 10;
const SPIKE_INTENSITY_PER_COUNT: f64 = 600.0 * 600.0 / 10600.0;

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
        RtSelection::Centered(rt_calibration::ObservedRTSeconds(apex_seconds)),
        &RtTolerance::Minutes((5.0 / 60.0, 5.0 / 60.0)),
        &index.rt,
    )
    .unwrap()
}

fn calibrant(flat: FlatIdx, rt: ResolvedRt) -> CalibrantApex {
    CalibrantApex {
        flat,
        rt,
        mobility: ResolvedMobility::resolve(Some(1.0), &MobilityTolerance::Unrestricted),
    }
}

#[test]
fn intensity_scale_reads_the_window_centred_on_the_calibrant_apex() {
    let index = spike_index(1000);
    let lib = single_fragment_library();
    let row = lib.geometry().flats().next().unwrap();
    // +-5 s around the apex: the extraction starts at cycle 5, so the
    // apex must be shifted into collector-local coordinates.
    let rt = five_second_window(&index, 10.0);
    let tolerance = PeakTolerance::default();

    let accepted = vec![calibrant(row, rt); 16];
    let scale = measure_ms2_intensity_per_count(&index, &lib, &accepted, &tolerance).unwrap();
    assert_eq!(scale.to_bits(), SPIKE_INTENSITY_PER_COUNT.to_bits());
    // One calibrant short of the minimum: no scale.
    assert_eq!(
        measure_ms2_intensity_per_count(&index, &lib, &accepted[..15], &tolerance),
        None
    );
}

#[test]
fn intensity_scale_survives_a_slow_cycle() {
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

    let accepted = vec![calibrant(row, rt); 16];
    let scale = measure_ms2_intensity_per_count(&index, &lib, &accepted, &tolerance).unwrap();
    assert_eq!(scale.to_bits(), SPIKE_INTENSITY_PER_COUNT.to_bits());
}

#[test]
fn intensity_scale_window_is_floored_at_the_stencil() {
    let cycles = |index: &TestIndex, window: ResolvedRt| {
        ChromatogramCollector::<IonAnnot, f32>::query_cycles(window, &index.rt)
    };
    // Slow cycle: widened to exactly apex +- 2 cycles.
    let slow = spike_index(3640);
    let IntensityScaleWindow {
        rt: window,
        apex_cycle: apex,
    } = intensity_scale_window(&slow.rt, five_second_window(&slow, 36.4));
    assert_eq!(apex, SPIKE_CYCLE);
    assert_eq!(cycles(&slow, window), (8, 5));

    // Fast cycle: +-5 s already holds the stencil and is kept unchanged.
    let fast = spike_index(1000);
    let rt = five_second_window(&fast, 10.0);
    let IntensityScaleWindow {
        rt: window,
        apex_cycle: apex,
    } = intensity_scale_window(&fast.rt, rt);
    assert_eq!(apex, SPIKE_CYCLE);
    assert_eq!(window.bounds(), rt.bounds());
    assert_eq!(cycles(&fast, window), (5, 11));

    // Near the acquisition start the window is clipped, never shifted, so
    // the apex keeps its own cycle and the stencil reports no sample.
    let IntensityScaleWindow {
        rt: window,
        apex_cycle: apex,
    } = intensity_scale_window(&slow.rt, five_second_window(&slow, 3.64));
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
        mobility: Some(1.0),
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
