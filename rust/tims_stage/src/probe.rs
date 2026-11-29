//! The acquisition's fragmented m/z range, read before its index is loaded.
//!
//! A [`Resolved`] input answers it from what is cheapest to reach:
//! `metadata.json` of a saved `.idx`, or the files the raw reader declares in
//! its [`RangeInputs`](timscentroid::reader::RangeInputs), staged out of
//! wherever the artifact lives. A caller uses it to trim a library before
//! either the library or the index is in memory, then loads the same
//! `Resolved` input, which reuses any whole-artifact staging the probe did.

use timscentroid::IndexedTimstofPeaks;
use timscentroid::reader::ReadError;
use timscentroid::serialization::SerializationError;
use timscentroid::utils::TupleRange;

use crate::backend::StagingBackend;
use crate::error::StageError;
use crate::resolve::Resolved;

/// Why no range could be read without loading the index.
#[derive(Debug, thiserror::Error)]
pub enum ProbeError {
    /// The input's reader does not offer a metadata-only read.
    #[error("no metadata-only read for {0}")]
    Unsupported(String),
    #[error(transparent)]
    Stage(#[from] StageError),
    #[error(transparent)]
    Read(#[from] ReadError),
    #[error("index metadata: {0}")]
    Index(SerializationError),
    #[error("saved index has no MS2 window group")]
    NoWindows,
}

impl Resolved {
    /// The fragmented m/z range of the acquisition: the hull
    /// [`IndexedTimstofPeaks::fragmented_range`] reports once the index is
    /// loaded, or a superset of it.
    ///
    /// # Errors
    /// Whatever staging or reading the metadata failed with.
    pub fn fragmented_range(
        &mut self,
        backend: &dyn StagingBackend,
    ) -> Result<TupleRange<f64>, ProbeError> {
        let range = match self {
            Resolved::Idx { loc } => IndexedTimstofPeaks::read_fragmented_range(loc.clone())
                .map_err(ProbeError::Index)?
                .ok_or(ProbeError::NoWindows)?,
            Resolved::Raw(input) => input.fragmented_range(backend)?,
        };
        assert!(
            range.start() <= range.end(),
            "start={} end={}",
            range.start(),
            range.end()
        );
        Ok(range)
    }
}

#[cfg(test)]
mod tests {
    use timscentroid::reader::{
        BrukerTdfReader,
        RangeInputs,
        RawReader,
    };

    use super::*;
    use crate::resolve::resolve;
    use crate::source::{
        RawSource,
        stage,
    };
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

        let mut resolved = resolve(idx.to_str().unwrap()).unwrap();
        let range = resolved.fragmented_range(&backend()).unwrap();
        assert_eq!(range, expected);
        assert!(range.start() < range.end());
    }

    /// A `.d` inside a tar is probed from `analysis.tdf` alone: the range
    /// manifest copies the tdf out and leaves an empty stand-in for the tar's
    /// `analysis.tdf_bin`. A tdf that is not SQLite fails the read, which is
    /// the caller's cue to load unfiltered.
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

        let source = RawSource::LocalTar { path: tar.clone() };
        let entry = source.entry().unwrap();
        let RangeInputs::Metadata(manifest) = BrukerTdfReader.range_inputs(&entry) else {
            panic!("bruker reads its range from metadata");
        };
        let staged = stage(&backend(), &source, &manifest).unwrap();
        let dotd = staged.source().entry_path();
        assert_eq!(dotd.file_name().unwrap(), "run.d");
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

        let mut resolved = resolve(tar.to_str().unwrap()).unwrap();
        let err = resolved.fragmented_range(&backend()).unwrap_err();
        assert!(matches!(err, ProbeError::Read(_)), "{err:?}");
    }
}
