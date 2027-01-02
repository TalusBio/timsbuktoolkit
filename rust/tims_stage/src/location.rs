//! Where a file or folder is, parsed once from what the user wrote.

use std::ffi::OsStr;
use std::fmt;
use std::ops::Deref;
use std::path::{
    Path,
    PathBuf,
};
use std::str::FromStr;

use serde::{
    Deserialize,
    Serialize,
};
use thiserror::Error;
use timscentroid::{
    StorageLocation,
    StorageProvider,
};

use crate::common::transport_err;
use crate::error::StageError;

/// The object stores a [`RemoteUri`] can name.
const REMOTE_SCHEMES: [&str; 3] = ["s3://", "gs://", "az://"];

/// A local path or an object in a store.
///
/// ```
/// use tims_stage::Location;
///
/// let run: Location = "s3://bucket/runs/A01/".parse()?;
/// assert_eq!(run.join("results.parquet").to_string(), "s3://bucket/runs/A01/results.parquet");
///
/// let run: Location = "file://runs/A01".parse()?;
/// assert_eq!(run, Location::Local("runs/A01".into()));
///
/// assert!("https://host/A01.d".parse::<Location>().is_err());
/// # Ok::<_, tims_stage::LocationError>(())
/// ```
///
/// Parsing expands a leading `~` and drops a `file://` prefix.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "String", into = "String")]
pub enum Location {
    Local(PathBuf),
    Remote(RemoteUri),
}

/// An `s3://`, `gs://` or `az://` URI that names a bucket, without a trailing `/`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RemoteUri(String);

/// A [`Location`] that is on this machine, for what reads or writes through
/// the filesystem only.
///
/// ```
/// use tims_stage::LocalPath;
///
/// let library: LocalPath = "out/library.mzspeclib.txt".parse()?;
/// assert_eq!(library.file_name().unwrap(), "library.mzspeclib.txt");
/// assert!("s3://bucket/library.mzspeclib.txt".parse::<LocalPath>().is_err());
/// # Ok::<_, tims_stage::LocationError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "Location", into = "Location")]
pub struct LocalPath(PathBuf);

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum LocationError {
    #[error("the path is empty")]
    Empty,
    #[error("{uri} names no bucket")]
    NoBucket { uri: String },
    #[error("{uri}: only s3://, gs://, az:// and file:// URIs are supported")]
    Scheme { uri: String },
    #[error("{uri} is a remote URI, and only a local path works here")]
    NotLocal { uri: RemoteUri },
}

impl FromStr for Location {
    type Err = LocationError;

    fn from_str(text: &str) -> Result<Self, LocationError> {
        if let Some(scheme) = REMOTE_SCHEMES
            .iter()
            .find(|scheme| text.starts_with(**scheme))
        {
            let uri = text.trim_end_matches('/');
            // `s3:///key` has no bucket either.
            let bucket = uri.strip_prefix(scheme).unwrap_or_default();
            if bucket.is_empty() || bucket.starts_with('/') {
                return Err(LocationError::NoBucket { uri: text.into() });
            }
            return Ok(Self::Remote(RemoteUri(uri.into())));
        }
        let path = match text.strip_prefix("file://") {
            Some(path) => path,
            None if has_scheme(text) => return Err(LocationError::Scheme { uri: text.into() }),
            None => text,
        };
        if path.is_empty() {
            return Err(LocationError::Empty);
        }
        Ok(Self::Local(expand_home(path)))
    }
}

/// Whether `text` starts as `scheme://` does. A path may hold `://` further in.
fn has_scheme(text: &str) -> bool {
    text.split_once("://").is_some_and(|(scheme, _)| {
        scheme.starts_with(|c: char| c.is_ascii_alphabetic())
            && scheme
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || matches!(c, '+' | '-' | '.'))
    })
}

fn expand_home(path: &str) -> PathBuf {
    let below_home = match path.strip_prefix('~') {
        Some("") => Some(""),
        Some(rest) => rest.strip_prefix('/'),
        None => None,
    };
    match (below_home, std::env::var_os("HOME")) {
        (Some(""), Some(home)) => home.into(),
        (Some(rest), Some(home)) => Path::new(&home).join(rest),
        (Some(_), None) | (None, _) => path.into(),
    }
}

impl fmt::Display for Location {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Local(path) => path.display().fmt(f),
            Self::Remote(uri) => uri.fmt(f),
        }
    }
}

impl TryFrom<String> for Location {
    type Error = LocationError;

    fn try_from(text: String) -> Result<Self, LocationError> {
        text.parse()
    }
}

impl From<Location> for String {
    fn from(location: Location) -> Self {
        location.to_string()
    }
}

impl From<LocalPath> for Location {
    fn from(path: LocalPath) -> Self {
        Self::Local(path.0)
    }
}

impl Location {
    /// The file or folder `name` inside this folder.
    pub fn join(&self, name: &str) -> Self {
        match self {
            Self::Local(path) => Self::Local(path.join(name)),
            Self::Remote(RemoteUri(uri)) => Self::Remote(RemoteUri(format!("{uri}/{name}"))),
        }
    }

    /// The neighbour whose name is this one's plus `suffix`.
    pub fn with_suffix(&self, suffix: &str) -> Self {
        match self {
            Self::Local(path) => Self::Local(with_suffix(path, suffix)),
            Self::Remote(RemoteUri(uri)) => Self::Remote(RemoteUri(format!("{uri}{suffix}"))),
        }
    }

    /// The last part of the path; a bucket has none.
    pub fn file_name(&self) -> Option<&OsStr> {
        match self {
            Self::Local(path) => path.file_name(),
            Self::Remote(uri) => {
                let (_, key) = uri.bucket_and_key();
                key.rsplit('/')
                    .next()
                    .filter(|name| !name.is_empty())
                    .map(OsStr::new)
            }
        }
    }

    /// A local path made absolute; a remote URI as it is.
    ///
    /// # Errors
    /// If the current directory cannot be read.
    pub fn absolute(&self) -> std::io::Result<Self> {
        Ok(match self {
            Self::Local(path) => Self::Local(std::path::absolute(path)?),
            Self::Remote(uri) => Self::Remote(uri.clone()),
        })
    }

    /// The one spelling of a local path that exists, links followed.
    pub fn canonical(&self) -> Self {
        match self {
            Self::Local(path) => {
                Self::Local(std::fs::canonicalize(path).unwrap_or_else(|_| path.clone()))
            }
            Self::Remote(uri) => Self::Remote(uri.clone()),
        }
    }

    /// Whether a file is there. A remote folder is not a file, and is never there.
    ///
    /// # Errors
    /// A store that cannot be asked; an object it does not have is `Ok(false)`.
    pub fn exists(&self) -> Result<bool, StageError> {
        match self {
            Self::Local(path) => Ok(path.exists()),
            Self::Remote(uri) => {
                let (store, key) = self.in_store()?;
                StorageProvider::open(store)
                    .and_then(|store| store.exists(&key))
                    .map_err(transport_err(uri.as_str()))
            }
        }
    }

    /// Delete a file, if it is there.
    ///
    /// # Errors
    /// A file that cannot be deleted.
    pub fn remove(&self) -> Result<(), StageError> {
        match self {
            Self::Local(path) => match std::fs::remove_file(path) {
                Ok(()) => Ok(()),
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
                Err(error) => Err(error.into()),
            },
            Self::Remote(uri) => {
                let (store, key) = self.in_store()?;
                StorageProvider::open(store)
                    .and_then(|store| store.delete(&key))
                    .map_err(transport_err(uri.as_str()))
            }
        }
    }

    /// This folder as the root of a store.
    ///
    /// # Errors
    /// A remote URI that does not parse.
    pub fn as_storage(&self) -> Result<StorageLocation, StageError> {
        match self {
            Self::Local(path) => Ok(StorageLocation::from_path(path)),
            Self::Remote(uri) => uri.storage(uri.as_str()),
        }
    }

    /// The store that holds this file, and its key there.
    pub(crate) fn in_store(&self) -> Result<(StorageLocation, String), StageError> {
        match self {
            Self::Local(path) => {
                let name = path
                    .file_name()
                    .ok_or_else(|| StageError::InvalidUri(format!("no file name in {self}")))?;
                let parent = match path.parent() {
                    Some(parent) if parent != Path::new("") => parent,
                    Some(_) | None => Path::new("."),
                };
                Ok((
                    StorageLocation::from_path(parent),
                    name.to_string_lossy().into_owned(),
                ))
            }
            Self::Remote(uri) => {
                let (bucket, key) = uri.bucket_and_key();
                Ok((uri.storage(bucket)?, key.to_owned()))
            }
        }
    }
}

/// `path` with `suffix` after its name, and no separator between them.
fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    // `components` drops a trailing separator.
    let mut text = path.components().as_path().as_os_str().to_owned();
    text.push(suffix);
    text.into()
}

impl RemoteUri {
    pub fn as_str(&self) -> &str {
        &self.0
    }

    /// `s3://bucket` and `key`, which is empty for a bucket.
    fn bucket_and_key(&self) -> (&str, &str) {
        let bucket_start = self.0.find("://").map_or(0, |at| at + "://".len());
        match self.0[bucket_start..].find('/') {
            Some(slash) => {
                let (bucket, key) = self.0.split_at(bucket_start + slash);
                (bucket, &key[1..])
            }
            None => (&self.0, ""),
        }
    }

    fn storage(&self, root: &str) -> Result<StorageLocation, StageError> {
        StorageLocation::from_url(root)
            .map_err(|error| StageError::InvalidUri(format!("{self}: {error}")))
    }

    /// A local path in an object's place, so staging is tested without a store.
    #[cfg(test)]
    pub(crate) fn stand_in(path: &Path) -> Self {
        Self(path.to_str().unwrap().into())
    }
}

impl fmt::Display for RemoteUri {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

impl LocalPath {
    /// The neighbour whose name is this one's plus `suffix`.
    pub fn with_suffix(&self, suffix: &str) -> Self {
        Self(with_suffix(&self.0, suffix))
    }
}

impl TryFrom<Location> for LocalPath {
    type Error = LocationError;

    fn try_from(location: Location) -> Result<Self, LocationError> {
        match location {
            Location::Local(path) => Ok(Self(path)),
            Location::Remote(uri) => Err(LocationError::NotLocal { uri }),
        }
    }
}

impl FromStr for LocalPath {
    type Err = LocationError;

    fn from_str(text: &str) -> Result<Self, LocationError> {
        text.parse::<Location>()?.try_into()
    }
}

impl From<PathBuf> for LocalPath {
    fn from(path: PathBuf) -> Self {
        Self(path)
    }
}

impl AsRef<Path> for LocalPath {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Deref for LocalPath {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn location(text: &str) -> Location {
        text.parse().unwrap()
    }

    #[test]
    fn a_store_and_a_path_are_told_apart() {
        for uri in ["s3://bkt/a.d", "gs://bkt/a.d", "az://bkt/a.d", "s3://bkt"] {
            assert!(matches!(location(uri), Location::Remote(_)), "{uri}");
            assert_eq!(location(uri).to_string(), uri);
        }
        for path in ["/data/a.d", "a.d", "a::b.d", "dir/s3://x", "s3:/bkt/a.d"] {
            assert_eq!(location(path), Location::Local(path.into()), "{path}");
        }
    }

    #[test]
    fn what_is_neither_is_refused() {
        let refused = |text: &str| text.parse::<Location>().unwrap_err();
        assert_eq!(refused(""), LocationError::Empty);
        assert_eq!(refused("file://"), LocationError::Empty);
        for uri in ["s3://", "s3:///", "s3:///key"] {
            assert_eq!(refused(uri), LocationError::NoBucket { uri: uri.into() });
        }
        for uri in ["https://host/a.d", "S3://bkt/a.d"] {
            assert_eq!(refused(uri), LocationError::Scheme { uri: uri.into() });
        }
    }

    #[test]
    fn a_leading_tilde_is_the_home_folder() {
        let home = PathBuf::from(std::env::var_os("HOME").unwrap());
        for (text, path) in [
            ("~", home.clone()),
            ("~/a.d", home.join("a.d")),
            ("file://~/a.d", home.join("a.d")),
            ("~user/a.d", "~user/a.d".into()),
            ("file:///abs/a::b.d", "/abs/a::b.d".into()),
        ] {
            assert_eq!(location(text), Location::Local(path), "{text}");
        }
    }

    #[test]
    fn names_are_added_past_a_trailing_slash() {
        for (folder, file, sidecar) in [
            ("/tmp/a.d/", "/tmp/a.d/b", "/tmp/a.d.idx"),
            ("/tmp/a.d", "/tmp/a.d/b", "/tmp/a.d.idx"),
            ("s3://bkt/a.d/", "s3://bkt/a.d/b", "s3://bkt/a.d.idx"),
        ] {
            assert_eq!(location(folder).join("b").to_string(), file);
            assert_eq!(location(folder).with_suffix(".idx").to_string(), sidecar);
            assert_eq!(location(folder).file_name().unwrap(), "a.d");
        }
        assert_eq!(location("s3://bkt").file_name(), None);
    }

    #[test]
    fn a_file_is_found_by_its_key() {
        for (text, key) in [
            ("s3://bkt/prefix/a.bin", "prefix/a.bin"),
            ("s3://bkt/a.bin", "a.bin"),
            ("/tmp/a.bin", "a.bin"),
        ] {
            assert_eq!(location(text).in_store().unwrap().1, key);
        }
    }

    #[test]
    fn a_path_has_one_canonical_spelling() {
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("x");
        std::fs::write(&file, b"").unwrap();
        let indirect = Location::Local(dir.path().join(".").join("x"));
        assert_eq!(
            indirect.canonical(),
            Location::Local(file.canonicalize().unwrap())
        );
        let missing = Location::Local(dir.path().join("missing"));
        assert_eq!(missing.canonical(), missing);
    }

    #[test]
    fn it_is_written_as_the_text_it_is_read_from() {
        for text in ["\"s3://bkt/a\"", "\"/data/a\""] {
            let read: Location = serde_json::from_str(text).unwrap();
            assert_eq!(serde_json::to_string(&read).unwrap(), text);
        }
        assert!(serde_json::from_str::<Location>("\"https://host/a\"").is_err());
    }
}
