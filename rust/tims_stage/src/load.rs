//! The single raw-input composition: a resolved raw artifact, its reader, and
//! the files staged for it.
//!
//! [`RawInput`] is the one place raw dispatch happens. It picks the reader by
//! sniffing its name, asks the reader what it needs -- its [`Manifest`](timscentroid::reader::Manifest) for an
//! index, its [`RangeInputs`] for the fragmented range -- and stages exactly
//! that out of the [`RawSource`] with [`stage`]. Transport never guesses vendor
//! shape, and no step branches on the format.
//!
//! When the range read needs the whole artifact (mzML), that staging is kept
//! on the input and the index load reuses it, so the file is fetched once.
//!
//! Lives in `tims_stage` (one crate above `timscentroid`, where the registry
//! lives) so it can compose `pick` + `manifest` + `read` with the fetch engine
//! without a dependency cycle.

use std::path::{
    Path,
    PathBuf,
};
use std::sync::LazyLock;

use http::Uri;
use timscentroid::reader::{
    RangeInputs,
    RawReader,
    ReadError,
    ReaderRegistry,
};
use timscentroid::utils::TupleRange;
use timscentroid::{
    IndexedTimstofPeaks,
    IndexingCentroidingConfig,
};

use crate::backend::StagingBackend;
use crate::error::StageError;
use crate::location::Location;
use crate::probe::ProbeError;
use crate::resolve::ArtifactKind;
use crate::source::{
    RawSource,
    StagedBundle,
    stage,
};

/// The built-in readers, built once. Readers are stateless, so one registry
/// serves every input and a picked reader is `'static`.
static READERS: LazyLock<ReaderRegistry> = LazyLock::new(ReaderRegistry::with_builtins);

/// A built index plus provenance: which reader built it, and whether that reader
/// caches to `.idx` (so callers can decide whether to persist a sidecar). The
/// index carries the SHA-256 of the files it was read from
/// ([`IndexedTimstofPeaks::raw_checksum`]).
pub struct RawRead {
    pub index: IndexedTimstofPeaks,
    pub reader_name: &'static str,
    pub caches_to_idx: bool,
}

#[derive(Debug, thiserror::Error)]
pub enum LoadRawError {
    #[error(transparent)]
    Read(#[from] ReadError),
    #[error(transparent)]
    Stage(#[from] StageError),
}

/// Build an index from a raw artifact (or a `.tar` of a `.d`), dispatching through the reader registry.
///
/// # Errors
/// A location that names no raw artifact, an unclaimed format, or a staging or
/// read failure.
pub fn load_raw(
    location: &Location,
    backend: &dyn StagingBackend,
    cfg: &IndexingCentroidingConfig,
) -> Result<RawRead, LoadRawError> {
    RawInput::new(location)?.read(backend, cfg)
}

/// A raw artifact: where it is, where its files come from, and the whole-artifact
/// staging a range read already did, if any.
#[derive(Debug)]
pub struct RawInput {
    location: Location,
    source: RawSource,
    /// The reader's full [`Manifest`](timscentroid::reader::Manifest), staged
    /// by a range read that needed all of it. [`Self::read`] reuses it.
    artifact: Option<StagedBundle>,
}

impl RawInput {
    /// Classify a location by its name: an artifact, or a tar of one.
    /// A local path is made absolute here, so relative inputs work everywhere.
    pub(crate) fn new(location: &Location) -> Result<Self, StageError> {
        let source = match (location, ArtifactKind::of(location)) {
            (Location::Local(path), ArtifactKind::Raw) => RawSource::Local {
                path: absolute(path)?,
            },
            (Location::Local(path), ArtifactKind::Tar) => RawSource::LocalTar {
                path: absolute(path)?,
            },
            (Location::Remote(uri), ArtifactKind::Raw) => RawSource::Remote { uri: uri.clone() },
            (Location::Remote(uri), ArtifactKind::Tar) => RawSource::RemoteTar { uri: uri.clone() },
            (Location::Local(_) | Location::Remote(_), ArtifactKind::Idx) => {
                return Err(StageError::ShapeMismatch(format!(
                    "{location} is a saved index, not a raw input"
                )));
            }
        };
        Ok(Self {
            location: location.clone(),
            source,
            artifact: None,
        })
    }

    /// The location this input was resolved from.
    pub fn location(&self) -> &Location {
        &self.location
    }

    /// Where this input's files come from.
    pub fn source(&self) -> &RawSource {
        &self.source
    }

    /// The acquisition's fragmented m/z range, staging only what the reader's
    /// [`RangeInputs`] declares. Whole-artifact staging is kept for
    /// [`Self::read`]; metadata staging is dropped here.
    ///
    /// # Errors
    /// An unclaimed format, a staging failure, or a failed read.
    pub fn fragmented_range(
        &mut self,
        backend: &dyn StagingBackend,
    ) -> Result<TupleRange<f64>, ProbeError> {
        let (reader, entry) = self.reader()?;
        let range = match reader.range_inputs(&entry) {
            RangeInputs::Metadata(manifest) => {
                let staged = stage(backend, &self.source, &manifest)?;
                reader.read_fragmented_range(staged.source())?
                // `staged` drops here, and its tempdir with it.
            }
            RangeInputs::Artifact => {
                if self.artifact.is_none() {
                    let manifest = reader.manifest(&entry);
                    self.artifact = Some(stage(backend, &self.source, &manifest)?);
                }
                let staged = self.artifact.as_ref().expect("staged just above");
                reader.read_fragmented_range(staged.source())?
            }
        };
        Ok(range)
    }

    /// Build the index, reusing a whole-artifact staging from
    /// [`Self::fragmented_range`] when there is one.
    ///
    /// # Errors
    /// An unclaimed format, a staging failure, or a failed read.
    ///
    /// # Panics
    /// If the reused staging holds a different manifest than the reader now
    /// declares (a programmer error: both come from the same reader and input).
    pub fn read(
        self,
        backend: &dyn StagingBackend,
        cfg: &IndexingCentroidingConfig,
    ) -> Result<RawRead, LoadRawError> {
        let (reader, entry) = self.reader()?;
        let Self {
            location,
            source,
            artifact,
        } = self;
        let manifest = reader.manifest(&entry);
        let staged = match artifact {
            Some(staged) => {
                assert_eq!(staged.manifest(), &manifest, "location={location}");
                staged
            }
            None => stage(backend, &source, &manifest)?,
        };
        let raw_checksum = staged.sha256()?;
        let mut index = reader.read(staged.source(), cfg)?;
        index.record_raw_checksum(raw_checksum);
        Ok(RawRead {
            index,
            reader_name: reader.name(),
            caches_to_idx: reader.caches_to_idx(),
        })
    }

    /// The reader that claims this input, and the entry URI it reads.
    fn reader(&self) -> Result<(&'static dyn RawReader, Uri), ReadError> {
        let entry = self.source.entry()?;
        // No reader returns `Maybe` yet, so the magic-byte peek is never
        // needed; remote byte-sniffing (a range-GET here) is future work.
        let reader = READERS.pick(&entry, || None)?;
        Ok((reader, entry))
    }
}

/// The synthetic DIA mzML `timscentroid`'s own mzML tests use.
#[cfg(test)]
#[path = "../../timscentroid/tests/support/synthetic_mzml.rs"]
mod synthetic_mzml;

fn absolute(path: &Path) -> Result<PathBuf, StageError> {
    std::fs::canonicalize(path)
        .map_err(|e| StageError::InvalidUri(format!("cannot resolve local path {path:?}: {e}")))
}

#[cfg(test)]
mod tests {
    use super::{
        synthetic_mzml,
        *,
    };
    use crate::backend::{
        PerRunTempdir,
        StagingConfig,
    };
    use crate::location::RemoteUri;

    fn backend() -> PerRunTempdir {
        PerRunTempdir::new(StagingConfig {
            stale_sweep_age_hours: 0,
            ..Default::default()
        })
        .unwrap()
    }

    /// An object-store input, played by a local directory: `Remote` fetches
    /// each member by URI through the same storage provider either way.
    fn remote(path: &Path) -> RawInput {
        let uri = RemoteUri::stand_in(path);
        RawInput {
            location: Location::Remote(uri.clone()),
            source: RawSource::Remote { uri },
            artifact: None,
        }
    }

    /// The probe of a remote `.d` fetches `analysis.tdf` alone. This source has
    /// no `analysis.tdf_bin`, so fetching it would fail the staging; instead
    /// the staging succeeds and the tdf (not SQLite) fails the read.
    #[test]
    fn a_remote_dotd_probe_fetches_only_analysis_tdf() {
        let dir = tempfile::tempdir().unwrap();
        let dotd = dir.path().join("run.d");
        std::fs::create_dir(&dotd).unwrap();
        std::fs::write(dotd.join("analysis.tdf"), b"not sqlite").unwrap();

        let mut input = remote(&dotd);
        let err = input.fragmented_range(&backend()).unwrap_err();
        assert!(matches!(err, ProbeError::Read(_)), "{err:?}");
        assert!(input.artifact.is_none());

        let err = remote(&dotd)
            .read(&backend(), &IndexingCentroidingConfig::default())
            .err()
            .unwrap();
        assert!(matches!(err, LoadRawError::Stage(_)), "{err:?}");
    }

    /// A remote mzML is staged once: the probe stages the whole file and the
    /// index load reads that copy. The source is deleted between the two, so
    /// a second fetch would fail.
    #[test]
    fn a_remote_mzml_is_staged_once_for_the_probe_and_the_load() {
        let dir = tempfile::tempdir().unwrap();
        let mzml = dir.path().join("run.mzML");
        std::fs::write(&mzml, synthetic_mzml::synthetic_dia_mzml()).unwrap();

        let mut input = remote(&mzml);
        let range = input.fragmented_range(&backend()).unwrap();
        assert_eq!(range.as_tuple(), (400.0, 404.0));
        assert!(input.artifact.is_some());
        std::fs::remove_file(&mzml).unwrap();

        // The range read again reuses the staging too.
        assert_eq!(input.fragmented_range(&backend()).unwrap(), range);
        let read = input
            .read(&backend(), &IndexingCentroidingConfig::default())
            .unwrap();
        assert_eq!(read.reader_name, "mzdata");
        assert_eq!(read.index.fragmented_range(), Some(range));
    }

    /// The checksum names the bytes read, not where they were read from: a
    /// file read in place and the same file fetched from a store hash alike,
    /// to the SHA-256 of the file.
    #[test]
    fn a_raw_read_records_the_checksum_of_the_file_it_read() {
        use sha2::{
            Digest,
            Sha256,
        };
        let dir = tempfile::tempdir().unwrap();
        let mzml = dir.path().join("run.mzML");
        let bytes = synthetic_mzml::synthetic_dia_mzml();
        std::fs::write(&mzml, &bytes).unwrap();
        let expected = format!("{:x}", Sha256::digest(&bytes));

        let cfg = IndexingCentroidingConfig::default();
        let in_place = RawInput::new(&Location::Local(mzml.clone()))
            .unwrap()
            .read(&backend(), &cfg)
            .unwrap();
        let fetched = remote(&mzml).read(&backend(), &cfg).unwrap();
        assert_eq!(in_place.index.raw_checksum(), Some(expected.as_str()));
        assert_eq!(fetched.index.raw_checksum(), Some(expected.as_str()));
    }

    /// A `.d` hashes its manifest members by name, so the same bytes under a
    /// different member name, or a member the reader never reads, change it
    /// or leave it alone accordingly.
    #[test]
    fn a_directory_checksum_covers_the_members_by_name() {
        let checksum = |files: &[(&str, &[u8])]| {
            let dir = tempfile::tempdir().unwrap();
            let dotd = dir.path().join("run.d");
            std::fs::create_dir(&dotd).unwrap();
            for (name, bytes) in files {
                std::fs::write(dotd.join(name), bytes).unwrap();
            }
            let input = RawInput::new(&Location::Local(dotd.clone())).unwrap();
            let (reader, entry) = input.reader().unwrap();
            let manifest = reader.manifest(&entry);
            stage(&backend(), &input.source, &manifest)
                .unwrap()
                .sha256()
                .unwrap()
        };
        let base = checksum(&[("analysis.tdf", b"a"), ("analysis.tdf_bin", b"b")]);
        let unread = checksum(&[
            ("analysis.tdf", b"a"),
            ("analysis.tdf_bin", b"b"),
            ("notes.txt", b"c"),
        ]);
        let swapped = checksum(&[("analysis.tdf", b"b"), ("analysis.tdf_bin", b"a")]);
        assert_eq!(base, unread);
        assert_ne!(base, swapped);
    }

    #[test]
    fn a_saved_index_is_not_a_raw_input() {
        let err = RawInput::new(&"s3://bkt/run.d.idx".parse().unwrap()).unwrap_err();
        assert!(matches!(err, StageError::ShapeMismatch(_)), "{err:?}");
    }

    #[test]
    fn a_missing_local_path_does_not_resolve() {
        let dir = tempfile::tempdir().unwrap();
        let missing = dir.path().join("absent.mzML");
        let err = RawInput::new(&Location::Local(missing.clone())).unwrap_err();
        assert!(matches!(err, StageError::InvalidUri(_)), "{err:?}");
    }
}
