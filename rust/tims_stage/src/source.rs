//! Where a raw artifact's files come from, and the one operation that stages a
//! reader's [`Manifest`] out of any of those places.
//!
//! The reader declares which files it opens (the whole read set, or just the
//! metadata a range read needs); [`stage`] fetches exactly those, by name,
//! whatever the transport. It never guesses vendor shape.

use std::path::{
    Path,
    PathBuf,
};

use http::Uri;
use sha2::{
    Digest,
    Sha256,
};
use timscentroid::StorageProvider;
use timscentroid::reader::{
    Manifest,
    ReadError,
    ResolvedSource,
    local_uri,
};

use crate::backend::StagingBackend;
use crate::common::{
    make_bar,
    transport_err,
};
use crate::error::StageError;
use crate::location::{
    Location,
    RemoteUri,
};
use crate::tar::{
    LocalTarReader,
    S3TarReader,
};

/// Where a raw artifact's files are read from.
#[derive(Debug, Clone)]
pub enum RawSource {
    /// A local artifact (a `.d` directory or a single file), read in place.
    /// The path is absolute.
    Local { path: PathBuf },
    /// An artifact in an object store. Each member is fetched by its own key.
    Remote { uri: RemoteUri },
    /// A `.d` packed into a local `.tar`. Members are copied out by name.
    LocalTar { path: PathBuf },
    /// A `.d` packed into a `.tar` in an object store. Members are range-read
    /// out by name, so a member the manifest leaves out is never downloaded.
    RemoteTar { uri: RemoteUri },
}

impl RawSource {
    /// The URI readers sniff and build manifests from. For a tar it names the
    /// `.d` inside it.
    ///
    /// # Errors
    /// A URI that does not parse, or a local path that is not absolute.
    pub fn entry(&self) -> Result<Uri, ReadError> {
        match self {
            RawSource::Local { path } => local_uri(path),
            RawSource::LocalTar { path } => {
                local_uri(Path::new(&tarred_entry(&path.to_string_lossy())))
            }
            RawSource::Remote { uri } => parse_uri(uri.as_str()),
            RawSource::RemoteTar { uri } => parse_uri(&tarred_entry(uri.as_str())),
        }
    }
}

/// The `.d` a tar carries, named after the tar: `run.d.tar` holds `run.d`.
/// Tars carry a Bruker `.d` and nothing else, so a tar not named `*.d.tar` is
/// still read as one; the `.d` name lets the registry pick its reader exactly
/// as for an unpacked `.d`.
fn tarred_entry(tar: &str) -> String {
    let stem = tar.strip_suffix(".tar").unwrap_or(tar);
    assert!(!stem.is_empty(), "tar={tar:?}");
    if stem.ends_with(".d") {
        stem.to_string()
    } else {
        format!("{stem}.d")
    }
}

fn parse_uri(uri: &str) -> Result<Uri, ReadError> {
    uri.parse::<Uri>().map_err(|source| ReadError::UriParse {
        uri: uri.to_string(),
        source,
    })
}

/// The files a reader opens, staged into one local directory (or borrowed in
/// place for a local source), with the manifest they were staged for.
///
/// Callers keep the bundle alive while they read: a staged tempdir is
/// deleted on drop.
#[derive(Debug)]
pub struct StagedBundle {
    /// `None` when the source is local and read in place.
    _tempdir: Option<tempfile::TempDir>,
    src: ResolvedSource,
    manifest: Manifest,
}

impl StagedBundle {
    /// The staged files, as a reader opens them.
    pub fn source(&self) -> &ResolvedSource {
        &self.src
    }

    /// The manifest these files were staged for.
    pub fn manifest(&self) -> &Manifest {
        &self.manifest
    }

    /// SHA-256 (hex) of the files the reader reads. For a directory entry,
    /// every required and present optional member in path order, each framed
    /// by its relative name and byte length; for a file entry, its bytes.
    /// Placeholders are left out: they are empty when staged and real when
    /// read in place, and the reader never reads them either way.
    ///
    /// # Errors
    /// A required member that cannot be read, or a member outside the entry.
    pub fn sha256(&self) -> Result<String, StageError> {
        let entry = self.src.entry_path();
        let mut digest = Sha256::new();
        if !entry.is_dir() {
            let file = std::fs::File::open(&entry)?;
            std::io::copy(&mut std::io::BufReader::new(file), &mut digest)?;
            return Ok(format!("{:x}", digest.finalize()));
        }
        let Manifest {
            entry: manifest_entry,
            required,
            optional,
            placeholders: _,
        } = &self.manifest;
        let root = Path::new(manifest_entry.path());
        let mut members: Vec<(&Uri, Presence)> =
            Vec::with_capacity(required.len() + optional.len());
        members.extend(required.iter().map(|uri| (uri, Presence::Required)));
        members.extend(optional.iter().map(|uri| (uri, Presence::Optional)));
        members.sort_unstable_by(|(first, _), (second, _)| first.path().cmp(second.path()));
        for (uri, presence) in members {
            let name = Path::new(uri.path()).strip_prefix(root).map_err(|_| {
                StageError::ShapeMismatch(format!("manifest member {uri} is outside {root:?}"))
            })?;
            let file = match (std::fs::File::open(entry.join(name)), presence) {
                (Ok(file), Presence::Required | Presence::Optional) => file,
                (Err(error), Presence::Optional)
                    if error.kind() == std::io::ErrorKind::NotFound =>
                {
                    continue;
                }
                (Err(error), Presence::Required | Presence::Optional) => {
                    return Err(StageError::Io(error));
                }
            };
            let name = name.as_os_str().as_encoded_bytes();
            let name_len = u64::try_from(name.len()).expect("a file name length fits u64");
            digest.update(name_len.to_le_bytes());
            digest.update(name);
            digest.update(file.metadata()?.len().to_le_bytes());
            std::io::copy(&mut std::io::BufReader::new(file), &mut digest)?;
        }
        Ok(format!("{:x}", digest.finalize()))
    }
}

/// Whether a manifest member must be there.
#[derive(Clone, Copy)]
enum Presence {
    Required,
    Optional,
}

/// Stage the files `manifest` declares out of `source`.
///
/// A local source is read in place: nothing is copied, and its real files
/// stand in for any placeholder. Every other source is copied into a fresh
/// tempdir from `backend`, laid out relative to the entry's parent, so the
/// reader opens the entry and finds its members beside it. Only the declared
/// files are fetched; placeholders are created empty.
///
/// # Errors
/// A required member that is absent, a transport or I/O failure, or a manifest
/// whose members do not live under its entry's parent.
pub fn stage(
    backend: &dyn StagingBackend,
    source: &RawSource,
    manifest: &Manifest,
) -> Result<StagedBundle, StageError> {
    let layout = Layout::of(manifest)?;
    match source {
        RawSource::Local { path } => {
            let src = ResolvedSource::local_in_place(path)
                .map_err(|e| StageError::InvalidUri(format!("{path:?}: {e}")))?;
            Ok(StagedBundle {
                _tempdir: None,
                src,
                manifest: manifest.clone(),
            })
        }
        RawSource::Remote { uri: _ } => stage_copies(backend, manifest, &layout, |dir| {
            for member in layout.copies() {
                fetch_member(member, dir)?;
            }
            Ok(())
        }),
        RawSource::LocalTar { path } => stage_copies(backend, manifest, &layout, |dir| {
            crate::tar::copy_members(&mut LocalTarReader::new(path)?, layout.copies(), dir)
        }),
        RawSource::RemoteTar { uri } => stage_copies(backend, manifest, &layout, |dir| {
            let (loc, key) = Location::Remote(uri.clone()).in_store()?;
            crate::tar::copy_members(&mut S3TarReader::new(&loc, &key)?, layout.copies(), dir)
        }),
    }
}

/// A fresh tempdir, the declared copies (by `copy`), then the placeholders.
fn stage_copies(
    backend: &dyn StagingBackend,
    manifest: &Manifest,
    layout: &Layout<'_>,
    copy: impl FnOnce(&Path) -> Result<(), StageError>,
) -> Result<StagedBundle, StageError> {
    let step = timscentroid::TimedStep::begin(format_args!("Staging {}", layout.entry_name));
    let tempdir = backend.new_run_tempdir()?;
    copy(tempdir.path())?;
    for member in layout.placeholders() {
        let dest = tempdir.path().join(&member.relative);
        if let Some(parent) = dest.parent() {
            std::fs::create_dir_all(parent).map_err(StageError::Io)?;
        }
        std::fs::File::create(&dest).map_err(StageError::Io)?;
    }
    step.finish();
    let src = ResolvedSource::new(tempdir.path().to_path_buf(), layout.entry_name.into());
    Ok(StagedBundle {
        _tempdir: Some(tempdir),
        src,
        manifest: manifest.clone(),
    })
}

/// Where each manifest member lands, relative to the entry's parent.
///
/// Derived from URI paths alone (transport-agnostic): a `.d` reconstructs as
/// `<tempdir>/run.d/analysis.tdf`, a single file as `<tempdir>/run.mzML`.
struct Layout<'m> {
    entry_name: &'m str,
    members: Vec<Member<'m>>,
}

/// One declared file and its place in the staged layout.
pub(crate) struct Member<'m> {
    pub(crate) uri: &'m Uri,
    /// Path below the staging dir, `/`-separated, never escaping it.
    pub(crate) relative: String,
    pub(crate) kind: MemberKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum MemberKind {
    /// Copied; staging fails if it is absent.
    Required,
    /// Copied when present.
    Optional,
    /// Created empty, never copied.
    Placeholder,
}

impl<'m> Layout<'m> {
    fn of(manifest: &'m Manifest) -> Result<Self, StageError> {
        let entry_path = manifest.entry.path().trim_end_matches('/');
        let (parent_path, entry_name) = entry_path.rsplit_once('/').unwrap_or(("", entry_path));
        if entry_name.is_empty() {
            return Err(StageError::ShapeMismatch(format!(
                "manifest entry has no file name: {entry_path:?}"
            )));
        }
        let count = manifest.required.len() + manifest.optional.len() + manifest.placeholders.len();
        let mut members = Vec::with_capacity(count);
        let kinds = [
            (&manifest.required, MemberKind::Required),
            (&manifest.optional, MemberKind::Optional),
            (&manifest.placeholders, MemberKind::Placeholder),
        ];
        for (uris, kind) in kinds {
            for uri in uris {
                let relative = relative_to(uri, parent_path)?;
                members.push(Member {
                    uri,
                    relative,
                    kind,
                });
            }
        }
        assert_eq!(members.len(), count);
        Ok(Self {
            entry_name,
            members,
        })
    }

    /// The members that are copied from the source.
    fn copies(&self) -> impl Iterator<Item = &Member<'m>> + Clone {
        self.members.iter().filter(|member| match member.kind {
            MemberKind::Required | MemberKind::Optional => true,
            MemberKind::Placeholder => false,
        })
    }

    fn placeholders(&self) -> impl Iterator<Item = &Member<'m>> {
        self.members.iter().filter(|member| match member.kind {
            MemberKind::Required | MemberKind::Optional => false,
            MemberKind::Placeholder => true,
        })
    }
}

/// A member's path below the entry's parent. The member must live under that
/// parent and must not escape the staging dir (cheap defense in depth;
/// manifests are reader-built and trusted).
fn relative_to(member: &Uri, parent_path: &str) -> Result<String, StageError> {
    let relative = member
        .path()
        .strip_prefix(parent_path)
        // A component boundary, so `/data/run` does not match `/data/run123`.
        .filter(|rest| parent_path.is_empty() || rest.starts_with('/'))
        .map(|rest| rest.trim_start_matches('/'))
        .filter(|rest| !rest.is_empty())
        .ok_or_else(|| {
            StageError::ShapeMismatch(format!(
                "manifest member {:?} is not under the entry parent {parent_path:?}",
                member.path()
            ))
        })?;
    if relative.split('/').any(|component| component == "..") {
        return Err(StageError::ShapeMismatch(format!(
            "unsafe manifest member path: {relative:?}"
        )));
    }
    Ok(relative.to_string())
}

/// Fetch one member from its own store and key into `dir`.
fn fetch_member(member: &Member<'_>, dir: &Path) -> Result<(), StageError> {
    assert_ne!(member.kind, MemberKind::Placeholder);
    let dest = dir.join(&member.relative);
    let member_uri = member.uri.to_string();
    let (loc, key) = member_uri.parse::<Location>()?.in_store()?;
    let provider = StorageProvider::open(loc).map_err(transport_err(&member_uri))?;
    match member.kind {
        MemberKind::Required => {}
        MemberKind::Optional => {
            if !matches!(provider.exists(&key), Ok(true)) {
                return Ok(());
            }
        }
        MemberKind::Placeholder => unreachable!("asserted above"),
    }
    if let Some(parent) = dest.parent() {
        std::fs::create_dir_all(parent).map_err(StageError::Io)?;
    }
    let bar = make_bar(0, &member.relative);
    provider
        .get_to_file(&key, &dest, &bar)
        .map_err(transport_err(&member_uri))?;
    bar.finish_and_clear();
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::backend::{
        PerRunTempdir,
        StagingConfig,
    };

    fn uri(path: &Path) -> Uri {
        // Tempdir paths are space-free, so no percent-encoding.
        path.to_str().unwrap().parse::<Uri>().unwrap()
    }

    fn backend() -> PerRunTempdir {
        PerRunTempdir::new(StagingConfig {
            stale_sweep_age_hours: 0,
            ..Default::default()
        })
        .unwrap()
    }

    fn dotd_manifest(dotd: &Path) -> Manifest {
        Manifest {
            entry: uri(dotd),
            required: vec![
                uri(&dotd.join("analysis.tdf")),
                uri(&dotd.join("analysis.tdf_bin")),
            ],
            optional: vec![],
            placeholders: vec![],
        }
    }

    #[test]
    fn a_remote_source_is_staged_by_layout() {
        let source = tempfile::tempdir().unwrap();
        let dotd = source.path().join("sample.d");
        std::fs::create_dir(&dotd).unwrap();
        std::fs::write(dotd.join("analysis.tdf"), b"tdf").unwrap();
        std::fs::write(dotd.join("analysis.tdf_bin"), b"bin").unwrap();

        let remote = RawSource::Remote {
            uri: RemoteUri::stand_in(&dotd),
        };
        let staged = stage(&backend(), &remote, &dotd_manifest(&dotd)).unwrap();
        let entry = staged.source().entry_path();
        assert_eq!(entry.file_name().unwrap(), "sample.d");
        assert_ne!(entry, dotd);
        assert_eq!(std::fs::read(entry.join("analysis.tdf")).unwrap(), b"tdf");
        assert_eq!(
            std::fs::read(entry.join("analysis.tdf_bin")).unwrap(),
            b"bin"
        );
        assert_eq!(staged.manifest(), &dotd_manifest(&dotd));
    }

    #[test]
    fn a_missing_required_member_fails_the_staging() {
        let source = tempfile::tempdir().unwrap();
        let dotd = source.path().join("sample.d");
        std::fs::create_dir(&dotd).unwrap();
        std::fs::write(dotd.join("analysis.tdf"), b"tdf").unwrap();

        let remote = RawSource::Remote {
            uri: RemoteUri::stand_in(&dotd),
        };
        let err = stage(&backend(), &remote, &dotd_manifest(&dotd)).unwrap_err();
        assert!(
            matches!(err, StageError::Transport { .. } | StageError::Io(_)),
            "{err:?}"
        );
    }

    /// Placeholders are created empty and never fetched: the source here has
    /// no `analysis.tdf_bin` at all.
    #[test]
    fn a_placeholder_is_created_empty_not_fetched() {
        let source = tempfile::tempdir().unwrap();
        let dotd = source.path().join("sample.d");
        std::fs::create_dir(&dotd).unwrap();
        std::fs::write(dotd.join("analysis.tdf"), b"tdf").unwrap();
        let manifest = Manifest {
            entry: uri(&dotd),
            required: vec![uri(&dotd.join("analysis.tdf"))],
            optional: vec![],
            placeholders: vec![uri(&dotd.join("analysis.tdf_bin"))],
        };

        let remote = RawSource::Remote {
            uri: RemoteUri::stand_in(&dotd),
        };
        let staged = stage(&backend(), &remote, &manifest).unwrap();
        let entry = staged.source().entry_path();
        assert_eq!(std::fs::read(entry.join("analysis.tdf")).unwrap(), b"tdf");
        let blob = std::fs::metadata(entry.join("analysis.tdf_bin")).unwrap();
        assert_eq!(blob.len(), 0);
    }

    /// A local source is borrowed in place: no copy, no placeholder written
    /// into the user's directory.
    #[test]
    fn a_local_source_is_read_in_place() {
        let source = tempfile::tempdir().unwrap();
        let dotd = source.path().join("sample.d");
        std::fs::create_dir(&dotd).unwrap();
        std::fs::write(dotd.join("analysis.tdf"), b"tdf").unwrap();
        let manifest = Manifest {
            placeholders: vec![uri(&dotd.join("analysis.tdf_bin"))],
            ..dotd_manifest(&dotd)
        };

        let local = RawSource::Local { path: dotd.clone() };
        let staged = stage(&backend(), &local, &manifest).unwrap();
        assert_eq!(staged.source().entry_path(), dotd);
        assert!(!dotd.join("analysis.tdf_bin").exists());
    }

    #[test]
    fn a_tar_names_the_dotd_it_carries() {
        assert_eq!(tarred_entry("/data/run.d.tar"), "/data/run.d");
        assert_eq!(tarred_entry("/data/run.tar"), "/data/run.d");
        let remote = RawSource::RemoteTar {
            uri: RemoteUri::stand_in(Path::new("s3://bkt/runs/run.d.tar")),
        };
        assert_eq!(remote.entry().unwrap(), "s3://bkt/runs/run.d");
    }
}
