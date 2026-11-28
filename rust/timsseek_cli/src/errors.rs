#[derive(Debug)]
pub enum CliError {
    Config {
        source: String,
    },
    ParseError {
        msg: String,
    },
    Io {
        source: String,
        path: Option<String>,
    },
    DataReading {
        source: String,
    },
    /// Library prediction failed. Distinct from [`Self::DataReading`], which is
    /// about reading an input: a build has no input to have misread.
    LibraryBuild {
        source: String,
    },
    LibraryFilter(timsquery::serde::FilterLibraryError),
}

impl std::fmt::Display for CliError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            CliError::Config { source } => write!(f, "Error interpreting the config: {}", source),
            CliError::ParseError { msg } => write!(f, "Error parsing config: {}", msg),
            CliError::Io { source, path } => {
                if let Some(path) = path {
                    write!(f, "Error reading file {}: {}", path, source)
                } else {
                    write!(f, "Error reading file: {}", source)
                }
            }
            CliError::DataReading { source } => write!(f, "Error reading data: {}", source),
            CliError::LibraryBuild { source } => write!(f, "Error building library: {}", source),
            CliError::LibraryFilter(source) => write!(f, "Error filtering library: {source}"),
        }
    }
}

impl From<timsquery::DataReadingError> for CliError {
    fn from(e: timsquery::DataReadingError) -> Self {
        CliError::DataReading {
            source: format!("{:?}", e),
        }
    }
}
