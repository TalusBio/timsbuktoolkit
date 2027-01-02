//! Decision-tree resolution from a [`Location`] to a [`Resolved`] branch.
//!
//! See `docs/superpowers/specs/2026-04-21-s3-staging-design.md` §"Resolution
//! decision tree".

use crate::common::transport_err;
use crate::error::StageError;
use crate::load::RawInput;
use crate::location::Location;
use std::ffi::OsStr;

use timscentroid::{
    StorageLocation,
    StorageProvider,
};

#[derive(Debug)]
pub enum Resolved {
    /// A prebuilt `.idx` (local or remote) -- load directly, no reader dispatch.
    Idx { loc: StorageLocation },
    /// A raw artifact: a local or remote `.d`/`.mzML`/…, or a tar of a `.d`.
    /// The reader is picked from the URI when its files are staged.
    Raw(Box<RawInput>),
}

/// Resolve a location to a concrete [`Resolved`] variant. May perform at most one
/// remote round-trip: a HEAD for `<sidecar_uri>/metadata.json`. No staging
/// or downloading happens here.
pub fn resolve(location: &Location) -> Result<Resolved, StageError> {
    // If user already pointed at an .idx, no sidecar hunt.
    if ArtifactKind::of(location) == ArtifactKind::Idx {
        return Ok(Resolved::Idx {
            loc: location.as_storage()?,
        });
    }

    // Check for an .idx sidecar. The `.idx` is a DIRECTORY containing
    // `metadata.json` + parquet shards; probe by existence of that metadata
    // file inside the directory.
    let sidecar = sidecar_of(location);
    if sidecar_ready(&sidecar)? {
        return Ok(Resolved::Idx {
            loc: sidecar.as_storage()?,
        });
    }

    // No sidecar: a raw artifact. Its source (in place, object store, tar)
    // follows from its name; which reader opens it is the registry's
    // call, not this one.
    Ok(Resolved::Raw(Box::new(RawInput::new(location)?)))
}

/// Where the saved index of a raw artifact goes: `sample.d.idx`, next to it.
pub fn sidecar_of(raw: &Location) -> Location {
    raw.with_suffix(".idx")
}

/// What kind of artifact a location names, by suffix.
///
/// Only two categories matter to staging/resolution: a prebuilt `.idx`, a
/// `.tar` container, or `Raw` -- any vendor artifact. Vendor SHAPE (`.d`,
/// `.mzML`, `.wiff`) is NOT classified here; that lives in each reader's
/// `sniff`, which rejects genuinely unknown formats at dispatch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ArtifactKind {
    Idx,
    Raw,
    Tar,
}

impl ArtifactKind {
    pub(crate) fn of(location: &Location) -> Self {
        let name = location.file_name().map(OsStr::to_string_lossy);
        let name = name.as_deref().unwrap_or_default();
        if name.ends_with(".idx") {
            Self::Idx
        } else if name.ends_with(".tar") {
            Self::Tar
        } else {
            Self::Raw
        }
    }
}

/// Probe whether an `.idx` directory is ready by checking for its
/// `metadata.json`. Uses the non-creating `StorageProvider::open` so we
/// don't inadvertently materialize local directories during resolution.
fn sidecar_ready(sidecar: &Location) -> Result<bool, StageError> {
    let Ok(provider) = StorageProvider::open(sidecar.as_storage()?) else {
        return Ok(false);
    };
    provider
        .exists("metadata.json")
        .map_err(transport_err(&sidecar.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::source::RawSource;
    use tempfile::TempDir;

    /// Build a fake `.idx` directory that passes the sidecar probe: it must
    /// contain a `metadata.json` file. Content doesn't matter for resolve().
    fn fake_idx_dir(root: &std::path::Path, name: &str) -> std::path::PathBuf {
        let p = root.join(name);
        std::fs::create_dir(&p).unwrap();
        std::fs::write(p.join("metadata.json"), b"{}").unwrap();
        p
    }

    #[test]
    fn the_suffix_says_what_an_artifact_is() {
        for (text, kind) in [
            ("/tmp/sample.d", ArtifactKind::Raw),
            ("/tmp/sample.d/", ArtifactKind::Raw),
            ("/data/foo.mzML", ArtifactKind::Raw),
            ("/tmp/some.txt", ArtifactKind::Raw),
            ("s3://bkt/sample.d.tar", ArtifactKind::Tar),
            ("s3://bkt/sample.d.idx/", ArtifactKind::Idx),
        ] {
            assert_eq!(ArtifactKind::of(&text.parse().unwrap()), kind, "{text}");
        }
    }

    #[test]
    fn local_idx_resolves_directly() {
        let dir = TempDir::new().unwrap();
        let idx = fake_idx_dir(dir.path(), "sample.d.idx");
        let r = resolve(&Location::Local(idx)).unwrap();
        assert!(matches!(r, Resolved::Idx { .. }));
    }

    #[test]
    fn local_raw_with_sidecar_becomes_idx() {
        let dir = TempDir::new().unwrap();
        let dotd = dir.path().join("sample.d");
        std::fs::create_dir(&dotd).unwrap();
        fake_idx_dir(dir.path(), "sample.d.idx");
        let r = resolve(&Location::Local(dotd)).unwrap();
        assert!(matches!(r, Resolved::Idx { .. }));
    }

    #[test]
    fn local_raw_without_sidecar_becomes_raw() {
        let dir = TempDir::new().unwrap();
        let dotd = dir.path().join("sample.d");
        std::fs::create_dir(&dotd).unwrap();
        let r = resolve(&Location::Local(dotd)).unwrap();
        assert!(matches!(r, Resolved::Raw(_)));
    }

    #[test]
    fn local_tar_without_sidecar_becomes_a_tarred_raw_input() {
        let dir = TempDir::new().unwrap();
        let tar = dir.path().join("sample.d.tar");
        std::fs::write(&tar, b"fake").unwrap();
        let r = resolve(&Location::Local(tar)).unwrap();
        let Resolved::Raw(input) = r else {
            panic!("a tar resolves to a raw input");
        };
        assert!(matches!(input.source(), RawSource::LocalTar { .. }));
    }

    #[test]
    fn local_dotd_with_empty_idx_dir_does_not_shortcut() {
        // An .idx dir with no metadata.json is NOT a valid sidecar.
        let dir = TempDir::new().unwrap();
        let dotd = dir.path().join("sample.d");
        std::fs::create_dir(&dotd).unwrap();
        std::fs::create_dir(dir.path().join("sample.d.idx")).unwrap();
        let r = resolve(&Location::Local(dotd)).unwrap();
        assert!(
            matches!(r, Resolved::Raw(_)),
            "empty .idx dir should not shortcut; got {:?}",
            r
        );
    }
}
