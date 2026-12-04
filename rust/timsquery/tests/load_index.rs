use std::path::PathBuf;
use tempfile::TempDir;
use tims_stage::{
    PerRunTempdir,
    StagingConfig,
};
use timscentroid::IndexingCentroidingConfig;
use timsquery::serde::IndexSource;
use timsquery::{
    InputChecksum,
    load_index,
};

fn fixture_dotd() -> PathBuf {
    // Adjust this path to a real fixture if available. The tests are
    // #[ignore]'d so CI does not require the fixture.
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../test_data/sample.d")
}

#[test]
#[ignore = "requires local .d fixture"]
fn load_index_from_local_dotd() {
    let backend = PerRunTempdir::new(StagingConfig::default()).unwrap();
    let uri = fixture_dotd().to_string_lossy().to_string();
    load_index(&uri, &backend, false, IndexingCentroidingConfig::default())
        .expect("load_index should succeed");
}

#[test]
#[ignore = "requires local .d fixture"]
fn sidecar_roundtrip() {
    let backend = PerRunTempdir::new(StagingConfig::default()).unwrap();
    let dotd = fixture_dotd();
    let work = TempDir::new().unwrap();
    let dotd_copy = work.path().join("sample.d");
    copy_dir_recursive(&dotd, &dotd_copy).unwrap();
    let uri = dotd_copy.to_string_lossy().to_string();
    load_index(&uri, &backend, true, IndexingCentroidingConfig::default()).unwrap();
    assert!(
        work.path().join("sample.d.idx/metadata.json").is_file(),
        "sidecar .idx should contain metadata.json after build"
    );
    load_index(&uri, &backend, false, IndexingCentroidingConfig::default()).unwrap();
}
/// A saved index answers for the raw files it was built from without them: its
/// recorded checksum comes back as `Raw`. One saved before checksums were
/// recorded gets a checksum of its decoded peaks instead, the same on every
/// load and different for different peaks.
#[test]
fn a_saved_index_reports_its_checksum_without_the_raw_files() {
    use timscentroid::StorageLocation;
    use timscentroid::indexing::{
        IndexedPeak,
        IndexedPeakGroup,
        IndexedTimstofPeaks,
    };
    use timscentroid::rt_mapping::{
        CycleToRTMapping,
        MS1CycleIndex,
        RTIndex,
    };
    use timscentroid::serialization::SerializationConfig;

    let work = TempDir::new().unwrap();
    let backend = PerRunTempdir::new(StagingConfig::default()).unwrap();
    let index = |mz| {
        let (group, _) = IndexedPeakGroup::testing_new(
            vec![IndexedPeak {
                mz,
                intensity: 2.0,
                mobility_ook0: Default::default(),
                cycle_index: MS1CycleIndex::new(0),
            }],
            CycleToRTMapping::new(vec![1000]),
            4,
        );
        IndexedTimstofPeaks::from_parts(group, Vec::with_capacity(0))
    };
    let save = |index: &IndexedTimstofPeaks, raw_name: &str| {
        let location = StorageLocation::from_path(work.path().join(format!("{raw_name}.idx")));
        index
            .save_to_storage(location, SerializationConfig::default())
            .unwrap();
    };
    let checksum = |raw_name: &str| {
        let path = work.path().join(raw_name);
        assert!(!path.exists());
        let loaded = load_index(
            path.to_str().unwrap(),
            &backend,
            false,
            IndexingCentroidingConfig::default(),
        )
        .unwrap();
        assert_eq!(loaded.source, IndexSource::CachedIdx);
        loaded.checksum
    };

    // SHA-256 of "abc".
    let raw = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
    let mut recorded = index(500.0);
    recorded.record_raw_checksum(raw.to_owned());
    save(&recorded, "recorded.d");
    assert_eq!(checksum("recorded.d"), InputChecksum::Raw(raw.to_owned()));

    save(&index(500.0), "legacy-a.d");
    save(&index(501.0), "legacy-b.d");
    let InputChecksum::Index(first) = checksum("legacy-a.d") else {
        panic!("a cache without a raw checksum is identified by its peaks");
    };
    assert_eq!(first.len(), 64);
    assert_eq!(checksum("legacy-a.d"), InputChecksum::Index(first.clone()));
    assert_ne!(checksum("legacy-b.d"), InputChecksum::Index(first));
}

fn copy_dir_recursive(src: &std::path::Path, dst: &std::path::Path) -> std::io::Result<()> {
    std::fs::create_dir_all(dst)?;
    for entry in std::fs::read_dir(src)? {
        let entry = entry?;
        let ft = entry.file_type()?;
        let dst_child = dst.join(entry.file_name());
        if ft.is_dir() {
            copy_dir_recursive(&entry.path(), &dst_child)?;
        } else {
            std::fs::copy(entry.path(), &dst_child)?;
        }
    }
    Ok(())
}
