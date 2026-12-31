//! A raw file to search and the name of its run.

use std::str::FromStr;

use thiserror::Error;

use crate::uri::expand_local_uri;

/// One raw file and the name its results go under, read from `[NAME::]URI`.
///
/// Without a name, the run takes the file's:
///
/// ```
/// use tims_stage::NamedRun;
///
/// for uri in ["day1/A01.d", "day1/A01.d/", "s3://bucket/A01.d.tar", "A01.d.idx"] {
///     let input: NamedRun = uri.parse()?;
///     assert_eq!(input.run_id, "A01");
///     assert_eq!(input.uri, uri);
/// }
///
/// let input: NamedRun = "day2_A01::s3://bucket/day2/A01.d".parse()?;
/// assert_eq!(input.run_id, "day2_A01");
/// assert_eq!(input.uri, "s3://bucket/day2/A01.d");
/// # Ok::<_, tims_stage::NamedRunError>(())
/// ```
///
/// `::` is legal in a path, so text with a slash before it is one:
///
/// ```
/// # use tims_stage::NamedRun;
/// for (text, uri) in [
///     ("/data/a::b.d", "/data/a::b.d"),
///     ("s3://bucket/a::b.d", "s3://bucket/a::b.d"),
///     ("file://a::b.d", "a::b.d"),
/// ] {
///     let input: NamedRun = text.parse()?;
///     assert_eq!(input.uri, uri);
/// }
/// # Ok::<_, tims_stage::NamedRunError>(())
/// ```
///
/// The name is that of a folder, and takes ASCII letters, digits, `-`, `_` and
/// `.` when it is given:
///
/// ```
/// # use tims_stage::NamedRun;
/// for text in ["my run::A01.d", "..::A01.d", "::A01.d", "A01::", ".d"] {
///     assert!(text.parse::<NamedRun>().is_err(), "{text}");
/// }
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NamedRun {
    pub run_id: String,
    /// With `~` expanded.
    pub uri: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum NamedRunError {
    #[error(
        "raw input {input:?}: a run name takes ASCII letters, digits, '-', '_' and '.'; if it is \
         all one path, pass file://{input}"
    )]
    NameCharacters { input: String },
    #[error("raw input {input:?}: the run name {run_id:?} cannot name a folder")]
    NotAFolder { input: String, run_id: String },
    #[error("cannot name a run after {uri:?}; pass NAME::{uri}")]
    Unnamed { uri: String },
    #[error("raw input {input:?} has no path")]
    NoPath { input: String },
}

impl FromStr for NamedRun {
    type Err = NamedRunError;

    fn from_str(input: &str) -> Result<Self, NamedRunError> {
        let (run_id, uri) = match input.split_once("::") {
            Some((name, uri)) if !name.contains(['/', '\\']) => {
                let allowed = |c: char| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.');
                if !name.chars().all(allowed) {
                    return Err(NamedRunError::NameCharacters {
                        input: input.into(),
                    });
                }
                (name.to_owned(), expand_local_uri(uri))
            }
            Some(_) | None => {
                let uri = expand_local_uri(input);
                let Some(name) = file_name(&uri) else {
                    return Err(NamedRunError::Unnamed { uri });
                };
                (name.to_owned(), uri)
            }
        };
        if matches!(run_id.as_str(), "" | "." | "..") {
            return Err(NamedRunError::NotAFolder {
                input: input.into(),
                run_id,
            });
        }
        if uri.is_empty() {
            return Err(NamedRunError::NoPath {
                input: input.into(),
            });
        }
        Ok(Self { run_id, uri })
    }
}

/// `sample.d.tar`, `sample.d/`, `sample.d.idx/` all collapse to `sample`.
fn file_name(uri: &str) -> Option<&str> {
    let mut stem = uri.trim_end_matches('/').rsplit('/').next()?;
    // Loop so chained suffixes collapse fully. Order matters: `.idx`/`.tar`
    // come off before `.d` so they can't leave a bare `.d` behind.
    loop {
        let before = stem;
        for suffix in [".idx", ".tar", ".d"] {
            stem = stem.strip_suffix(suffix).unwrap_or(stem);
        }
        if stem == before {
            break;
        }
    }
    (!stem.is_empty()).then_some(stem)
}
