//! The acquisition's fragmented m/z range, read before its index is loaded.
//!
//! Resolves a URI the way [`crate::load_raw`] and `timsquery::load_index` do,
//! then reads only metadata: `metadata.json` of a saved `.idx`, the DIA window
//! table in `analysis.tdf` (in place, or the one file pulled out of a `.d.tar`),
//! or the spectrum headers of an mzML. A caller uses it to trim a library
//! before either the library or the index is in memory.

use timscentroid::IndexedTimstofPeaks;
use timscentroid::reader::{
    BrukerTdfReader,
    RawReader,
    ReadError,
    ReaderRegistry,
    ResolvedSource,
    local_uri,
};
use timscentroid::serialization::SerializationError;
use timscentroid::utils::TupleRange;

use crate::backend::StagingBackend;
use crate::error::StageError;
use crate::resolve::{
    Resolved,
    resolve,
};
use crate::uri::{
    canonical_uri,
    is_remote_uri,
};

/// Why no range could be read without loading the index.
#[derive(Debug, thiserror::Error)]
pub enum ProbeError {
    /// The input has no metadata a probe can reach without fetching all of it,
    /// or its reader does not offer the capability.
    #[error("no metadata-only read for {0}")]
    Unsupported(String),
    #[error(transparent)]
    Stage(#[from] StageError),
    #[error(transparent)]
    Read(#[from] ReadError),
    #[error("index metadata: {0}")]
    Index(SerializationError),
    #[error("saved index {0} has no MS2 window group")]
    NoWindows(String),
}

/// The fragmented m/z range of the acquisition at `uri`: the hull
/// [`IndexedTimstofPeaks::fragmented_range`] reports once the index is loaded,
/// or a superset of it.
///
/// # Errors
/// [`ProbeError::Unsupported`] for a remote raw file (staging it would fetch
/// the whole acquisition); otherwise whatever resolving, staging or reading the
/// metadata failed with.
pub fn probe_fragmented_range(
    uri: &str,
    backend: &dyn StagingBackend,
) -> Result<TupleRange<f64>, ProbeError> {
    let canon = canonical_uri(uri);
    let range = match resolve(&canon)? {
        Resolved::Idx { loc } => IndexedTimstofPeaks::read_fragmented_range(loc)
            .map_err(ProbeError::Index)?
            .ok_or_else(|| ProbeError::NoWindows(canon.clone()))?,
        Resolved::Raw { uri } => {
            if is_remote_uri(&uri) {
                return Err(ProbeError::Unsupported(format!("remote raw input {uri}")));
            }
            probe_local_raw(&uri)?
        }
        Resolved::Tar { spec } => {
            let staged = crate::tar::stage_tar_metadata(backend.new_run_tempdir()?, &spec)?;
            let src = ResolvedSource::local_in_place(staged.as_ref())?;
            BrukerTdfReader
                .read_fragmented_range(&src)?
                .ok_or_else(|| ProbeError::Unsupported(format!("tarred .d {canon}")))?
            // `staged` drops here: the tempdir holding analysis.tdf goes with it.
        }
    };
    assert!(
        range.start() <= range.end(),
        "start={} end={}",
        range.start(),
        range.end()
    );
    Ok(range)
}

/// A local raw artifact, dispatched through the reader registry exactly as
/// [`crate::load_raw`] dispatches it.
fn probe_local_raw(uri: &str) -> Result<TupleRange<f64>, ProbeError> {
    assert!(!is_remote_uri(uri), "uri={uri}");
    let abs = std::fs::canonicalize(uri)
        .map_err(|e| ReadError::Build(format!("cannot resolve local raw path {uri:?}: {e}")))?;
    let parsed = local_uri(&abs)?;
    let registry = ReaderRegistry::with_builtins();
    let reader = registry.pick(&parsed, || None)?;
    let src = ResolvedSource::local_in_place(&abs)?;
    reader
        .read_fragmented_range(&src)?
        .ok_or_else(|| ProbeError::Unsupported(format!("{} input {uri}", reader.name())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        PerRunTempdir,
        StagingConfig,
    };

    fn backend() -> PerRunTempdir {
        PerRunTempdir::new(StagingConfig {
            stale_sweep_age_hours: 0,
            ..Default::default()
        })
        .unwrap()
    }

    /// A real run's `metadata.json` (8 static-DIA window groups) with no peak
    /// shard beside it: the probe must not need one.
    #[test]
    fn a_saved_index_is_probed_from_its_metadata_alone() {
        const METADATA: &str =
            include_str!("../../timscentroid/tests/data/v1_metadata_trimmed.json");
        let dir = tempfile::tempdir().unwrap();
        let idx = dir.path().join("run.d.idx");
        std::fs::create_dir(&idx).unwrap();
        std::fs::write(idx.join("metadata.json"), METADATA).unwrap();

        let meta: timscentroid::serialization::TimscentroidMetadata =
            serde_json::from_str(METADATA).unwrap();
        let expected = timscentroid::geometry::fragmented_range_of(
            meta.ms2_window_groups
                .iter()
                .map(|group| &group.quadrupole_isolation),
        )
        .unwrap();

        let range = probe_fragmented_range(idx.to_str().unwrap(), &backend()).unwrap();
        assert_eq!(range, expected);
        assert!(range.start() < range.end());
    }

    /// A `.d` inside a tar is probed from `analysis.tdf` alone; the tar's
    /// `analysis.tdf_bin` is never copied out. A tdf that is not SQLite fails the
    /// read, which is the caller's cue to load unfiltered.
    #[test]
    fn a_tarred_dotd_stages_only_its_metadata() {
        let dir = tempfile::tempdir().unwrap();
        let tar = dir.path().join("run.d.tar");
        std::fs::write(
            &tar,
            crate::tar::test_support::minimal_tar(&[
                ("run.d/analysis.tdf", b"not sqlite".to_vec(), b'0'),
                ("run.d/analysis.tdf_bin", vec![7u8; 4096], b'0'),
            ]),
        )
        .unwrap();
        let spec = crate::resolve::SourceSpec::LocalTar { path: tar.clone() };
        let staged = crate::tar::stage_tar_metadata(tempfile::tempdir().unwrap(), &spec).unwrap();
        let dotd: &std::path::Path = staged.as_ref();
        assert_eq!(
            std::fs::read(dotd.join("analysis.tdf")).unwrap(),
            b"not sqlite"
        );
        assert_eq!(
            std::fs::metadata(dotd.join("analysis.tdf_bin"))
                .unwrap()
                .len(),
            0
        );

        let err = probe_fragmented_range(tar.to_str().unwrap(), &backend()).unwrap_err();
        assert!(matches!(err, ProbeError::Read(_)), "{err:?}");
    }

    #[test]
    fn a_remote_raw_file_is_not_fetched_to_probe_it() {
        let err = probe_fragmented_range("s3://bucket/run.mzML", &backend()).unwrap_err();
        assert!(matches!(err, ProbeError::Unsupported(_)), "{err:?}");
    }

    #[test]
    fn a_missing_local_file_is_an_error_not_a_range() {
        let dir = tempfile::tempdir().unwrap();
        let missing = dir.path().join("absent.mzML");
        assert!(probe_fragmented_range(missing.to_str().unwrap(), &backend()).is_err());
    }
}
