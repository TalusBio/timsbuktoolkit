//! CI coverage for the mzML ingest happy path, without a checked-in binary
//! fixture: build a tiny centroided DIA mzML in-process (2 cycles × 2 windows,
//! no ion mobility), then run it through `from_mzml_file` and assert the derived
//! structure (cycles, windows, mobility kind, RT).

#![cfg(feature = "mzdata")]

use timscentroid::MobilityKind;
use timscentroid::reader::mzdata::from_mzml_file;
use timscentroid::rt_mapping::{
    RTIndex,
    WindowCycleIndex,
};

mod support;

use support::synthetic_mzml::{
    spectrum,
    synthetic_dia_mzml,
};

#[test]
fn ingests_synthetic_dia_mzml() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("synthetic.mzML");
    std::fs::write(&path, synthetic_dia_mzml()).unwrap();

    let cfg = timscentroid::IndexingCentroidingConfig::default();
    let idx = from_mzml_file(&path, &cfg).expect("synthetic DIA mzML should ingest");

    // No ion-mobility axis declared → Absent.
    assert_eq!(idx.mobility_kind(), &MobilityKind::Absent);
    // Two distinct isolation windows, two MS1 cycles.
    assert_eq!(idx.n_ms2_window_groups(), 2, "expected 2 windows");
    assert_eq!(idx.ms1_cycle_mapping().len(), 2, "expected 2 cycles");
    let groups = idx.ms2_window_groups();
    assert!(groups[0].1.has_frame(WindowCycleIndex::new(0)));
    assert!(!groups[1].1.has_frame(WindowCycleIndex::new(0)));
    assert!(groups[1].1.has_frame(WindowCycleIndex::new(1)));
    // RT stored in ms, monotonic (0.10 min → 6000 ms, 0.13 min → 7800 ms).
    let rts = idx.ms1_cycle_mapping().clone().unpack();
    assert!(
        rts.windows(2).all(|w| w[0] < w[1]),
        "cycle RTs must increase: {rts:?}"
    );
    assert_eq!(rts[0], 6000);
}

/// The metadata-only probe reports the hull the built index reports, so a
/// library trimmed by it before the index exists keeps every entry the search
/// would score. Then a window only an MS2 before the first MS1 declares: the
/// index skips that spectrum, the probe still counts it (a superset, never a
/// subset).
#[test]
fn metadata_probe_matches_the_index_hull() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("synthetic.mzML");
    std::fs::write(&path, synthetic_dia_mzml()).unwrap();

    let probed = timscentroid::reader::mzdata::read_mzml_fragmented_range(&path).unwrap();
    let cfg = timscentroid::IndexingCentroidingConfig::default();
    let index = from_mzml_file(&path, &cfg).unwrap();
    assert_eq!(probed, index.fragmented_range());
    assert_eq!(probed.as_tuple(), (400.0, 404.0));

    let warm_up = spectrum(
        0,
        "scan=warmup",
        2,
        0.05,
        Some((380.0, 382.0)),
        &[(300.0, 10.0)],
    );
    // The warm-up takes index 0, so every later spectrum shifts by one: the
    // index is read back through the mzML offset index, which must match.
    let mut shifted =
        synthetic_dia_mzml().replace(r#"<spectrumList count="5">"#, r#"<spectrumList count="6">"#);
    for index in (0..5).rev() {
        shifted = shifted.replace(
            &format!(r#"<spectrum index="{index}""#),
            &format!(r#"<spectrum index="{}""#, index + 1),
        );
    }
    let with_warm_up = shifted.replacen("<spectrum ", &format!("{warm_up}<spectrum "), 1);
    std::fs::write(&path, with_warm_up).unwrap();
    let probed = timscentroid::reader::mzdata::read_mzml_fragmented_range(&path).unwrap();
    let index = from_mzml_file(&path, &cfg).unwrap();
    assert_eq!(index.fragmented_range().as_tuple(), (400.0, 404.0));
    assert_eq!(probed.as_tuple(), (380.0, 404.0));
}

/// An mzML with no MS2 window has no range to probe.
#[test]
fn metadata_probe_without_ms2_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("ms1_only.mzML");
    let ms1 = spectrum(0, "scan=1", 1, 0.1, None, &[(500.0, 1.0)]);
    std::fs::write(
        &path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="synthetic"><spectrumList count="1">{ms1}</spectrumList></run>
</mzML>"#
        ),
    )
    .unwrap();
    assert!(timscentroid::reader::mzdata::read_mzml_fragmented_range(&path).is_err());
}
