//! A raw file to search and the name of its run.

use std::str::FromStr;

use serde::{
    Deserialize,
    Serialize,
};
use thiserror::Error;

use crate::location::{
    Location,
    LocationError,
};

/// One raw file and the name its results go under, read from `[NAME::]LOCATION`.
///
/// Without a name, the run takes the file's:
///
/// ```
/// use tims_stage::NamedRun;
///
/// for uri in ["day1/A01.d", "day1/A01.d/", "s3://bucket/A01.d.tar", "A01.d.idx"] {
///     let input: NamedRun = uri.parse()?;
///     assert_eq!(input.run_id, "A01");
///     assert_eq!(input.location, uri.parse()?);
/// }
///
/// let input: NamedRun = "day2_A01::s3://bucket/day2/A01.d".parse()?;
/// assert_eq!(input.run_id, "day2_A01");
/// assert_eq!(input.location, "s3://bucket/day2/A01.d".parse()?);
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
///
/// `::` is legal in a path, so text with a slash before it is one:
///
/// ```
/// # use tims_stage::{Location, NamedRun};
/// for (text, path) in [
///     ("/data/a::b.d", "/data/a::b.d"),
///     ("file://a::b.d", "a::b.d"),
/// ] {
///     let input: NamedRun = text.parse()?;
///     assert_eq!(input.location, Location::Local(path.into()));
/// }
/// # Ok::<_, Box<dyn std::error::Error>>(())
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
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "String", into = "String")]
pub struct NamedRun {
    pub run_id: String,
    pub location: Location,
    /// As it was given: whether the name was is not in the fields.
    text: String,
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
    #[error("cannot name a run after {input:?}; pass NAME::{input}")]
    Unnamed { input: String },
    #[error("raw input {input:?}: {reason}")]
    Location {
        input: String,
        reason: LocationError,
    },
}

impl FromStr for NamedRun {
    type Err = NamedRunError;

    fn from_str(input: &str) -> Result<Self, NamedRunError> {
        let locate = |text: &str| {
            text.parse::<Location>()
                .map_err(|reason| NamedRunError::Location {
                    input: input.into(),
                    reason,
                })
        };
        let (run_id, location) = match input.split_once("::") {
            Some((name, text)) if !name.contains(['/', '\\']) => {
                let allowed = |c: char| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.');
                if !name.chars().all(allowed) {
                    return Err(NamedRunError::NameCharacters {
                        input: input.into(),
                    });
                }
                (name.to_owned(), locate(text)?)
            }
            Some(_) | None => {
                let location = locate(input)?;
                let Some(name) = artifact_name(&location) else {
                    return Err(NamedRunError::Unnamed {
                        input: input.into(),
                    });
                };
                (name, location)
            }
        };
        if matches!(run_id.as_str(), "" | "." | "..") {
            return Err(NamedRunError::NotAFolder {
                input: input.into(),
                run_id,
            });
        }
        Ok(Self {
            run_id,
            location,
            text: input.into(),
        })
    }
}

impl TryFrom<String> for NamedRun {
    type Error = NamedRunError;

    fn try_from(text: String) -> Result<Self, NamedRunError> {
        text.parse()
    }
}

impl From<NamedRun> for String {
    fn from(run: NamedRun) -> Self {
        run.text
    }
}

/// `sample.d.tar`, `sample.d/`, `sample.d.idx/` all collapse to `sample`.
fn artifact_name(location: &Location) -> Option<String> {
    let name = location.file_name()?.to_string_lossy();
    let mut stem = name.as_ref();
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
    (!stem.is_empty()).then(|| stem.to_owned())
}
