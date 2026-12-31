use std::path::Path;

use serde::de::DeserializeOwned;
use thiserror::Error;

use crate::merge::MergeError;

#[derive(Debug, Error)]
pub enum CliError {
    #[error("Error interpreting the config: {message}")]
    Config { message: String },
    #[error(transparent)]
    RawInput(#[from] tims_stage::NamedRunError),
    #[error("Error parsing config: {msg}")]
    ParseError { msg: String },
    #[error("Error reading file{}: {message}", .path.as_ref().map(|path| format!(" {path}")).unwrap_or_default())]
    Io {
        message: String,
        path: Option<String>,
    },
    #[error("Error reading data: {message}")]
    DataReading { message: String },
    /// Library prediction failed. Distinct from [`Self::DataReading`], which is
    /// about reading an input: a build has no input to have misread.
    #[error("Error building library: {message}")]
    LibraryBuild { message: String },
    #[error("Error filtering library: {0}")]
    LibraryFilter(timsquery::serde::FilterLibraryError),
    #[error("Error merging")]
    Merge(#[from] MergeError),
}

impl From<timsquery::DataReadingError> for CliError {
    fn from(e: timsquery::DataReadingError) -> Self {
        CliError::DataReading {
            message: format!("{:?}", e),
        }
    }
}

/// An error and what caused it, on one line.
pub fn chain(error: &dyn std::error::Error) -> String {
    let causes = std::iter::successors(error.source(), |error| error.source());
    causes.fold(error.to_string(), |text, cause| format!("{text}: {cause}"))
}

#[derive(Debug, Error)]
pub enum JsonReadError {
    #[error("the file cannot be read")]
    Io(#[from] std::io::Error),
    #[error("its content is not what timsseek writes")]
    Content(#[from] serde_json::Error),
}

pub fn read_json<T: DeserializeOwned>(path: &Path) -> Result<T, JsonReadError> {
    Ok(serde_json::from_slice(&std::fs::read(path)?)?)
}
