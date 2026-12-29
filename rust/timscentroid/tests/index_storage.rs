use half::f16;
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
use timscentroid::utils::OptionallyRestricted::*;
use timscentroid::utils::TupleRange;

fn index_with_peaks() -> IndexedTimstofPeaks {
    let peaks = (0..10)
        .map(|i| IndexedPeak {
            mz: 400.0 + (i as f32) * 10.0,
            intensity: (i + 1) as f32,
            mobility_ook0: f16::from_f32(1.0),
            cycle_index: MS1CycleIndex::new(i % 2),
        })
        .collect();
    let (group, stats) =
        IndexedPeakGroup::testing_new(peaks, CycleToRTMapping::new(vec![0, 100]), 4);
    assert_eq!(stats.num_buckets, 3);
    assert_eq!(stats.num_peaks, 10);
    IndexedTimstofPeaks::from_parts(group, vec![])
}

#[test]
fn mobility_axis_survives_serialization_roundtrip() {
    use timscentroid::{
        MobilityAxis,
        UnreadAxis,
    };

    for axis in [
        MobilityAxis::Absent,
        MobilityAxis::Unread(UnreadAxis::FaimsVoltage),
    ] {
        let index = index_with_peaks().with_mobility_axis(axis);
        let dir = tempfile::tempdir().unwrap();
        index.save_to_directory(dir.path()).unwrap();
        let loaded =
            IndexedTimstofPeaks::load_from_storage(StorageLocation::from_path(dir.path())).unwrap();
        assert_eq!(loaded.mobility_axis(), axis);
        // Saved indices name it this way since before `Unread` existed.
        let metadata = std::fs::read_to_string(dir.path().join("metadata.json")).unwrap();
        let metadata: serde_json::Value = serde_json::from_str(&metadata).unwrap();
        let saved = match axis {
            MobilityAxis::Unread(_) => {
                serde_json::json!({ "Unsupported": "FAIMS compensation voltage" })
            }
            MobilityAxis::Absent | MobilityAxis::Ook0 => serde_json::json!("Absent"),
        };
        assert_eq!(metadata["mobility_kind"], saved);
    }
}

#[tokio::test(flavor = "multi_thread")]
async fn nested_cache_preserves_peaks_across_bucket_boundaries() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("level1/level2/data");
    let location = StorageLocation::from_path(&path);
    let index = index_with_peaks();
    index
        .save_to_storage_async(location.clone(), Default::default())
        .await
        .unwrap();
    assert!(path.join("metadata.json").exists());
    assert!(path.join("ms1.parquet").exists());
    let loaded = IndexedTimstofPeaks::load_from_storage_async(location)
        .await
        .unwrap();
    // Include the end of bucket 0, all of bucket 1 and the first peak of the short last bucket.
    let range = TupleRange::try_new(430.0, 480.0).unwrap();
    let expected: Vec<_> = index
        .query_peaks_ms1(range, Unrestricted, Unrestricted)
        .collect();
    assert_eq!(expected.len(), 6);
    assert!(
        loaded
            .query_peaks_ms1(range, Unrestricted, Unrestricted)
            .eq(expected)
    );
}

#[test]
fn test_url_parsing() {
    // Test file:// URL parsing
    let location = StorageLocation::from_url("file:///tmp/test").unwrap();
    assert!(matches!(location, StorageLocation::Local(_)));

    // Test that invalid URLs are rejected
    assert!(StorageLocation::from_url("not-a-url").is_err());
}

#[test]
fn dropped_cycles_survive_roundtrip_and_default_to_empty_for_older_indices() {
    // The `.idx` cache skips cycle validation on reload, so the record of what
    // was dropped must travel with the index or a cached run would report none.
    let dropped = vec![timscentroid::cycles::DroppedCycle {
        first_frame: 11519,
        rt_seconds: 664.109,
        has_ms1: true,
        window_groups_present: 0,
        window_groups_expected: 12,
    }];
    let index = index_with_peaks().with_dropped_cycles(dropped.clone());
    let dir = tempfile::tempdir().unwrap();
    let temp_dir = dir.path();
    index.save_to_directory(temp_dir).unwrap();
    let reloaded =
        IndexedTimstofPeaks::load_from_storage(StorageLocation::from_path(temp_dir)).unwrap();
    assert_eq!(reloaded.dropped_cycles(), dropped.as_slice());

    // An index written before the field existed has no `dropped_cycles` key.
    let metadata_path = temp_dir.join("metadata.json");
    let mut metadata: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&metadata_path).unwrap()).unwrap();
    assert!(
        metadata
            .as_object_mut()
            .unwrap()
            .remove("dropped_cycles")
            .is_some()
    );
    std::fs::write(&metadata_path, metadata.to_string()).unwrap();
    let older =
        IndexedTimstofPeaks::load_from_storage(StorageLocation::from_path(temp_dir)).unwrap();
    assert!(older.dropped_cycles().is_empty());
}
