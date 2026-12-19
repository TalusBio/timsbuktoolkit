//! File loading service

use std::path::Path;
use std::sync::Arc;
use timsquery::IndexedTimstofPeaks;
use timsquery::models::tolerance::Tolerance;
use timsquery::serde::load_index_auto;
use tracing::info;

use crate::error::ViewerError;
use crate::file_loader::ElutionGroupData;

/// Stateless namespace for file-loading entry points. Could be free functions;
/// kept as a unit struct so call sites read `FileService::load_*`.
pub struct FileService;

impl FileService {
    /// Load a scoring library through the same reader and validation path as
    /// timsseek. Requires ion-annotated fragments and reference intensities;
    /// the query reader's `Target`/`ElutionGroupInput` JSON-array paths currently
    /// load geometry without the reference-intensity sidecar required here.
    pub fn load_elution_groups(path: &Path) -> Result<ElutionGroupData, ViewerError> {
        let lib = timsseek::ReferenceLibrary::from_file(path, timsseek::LoadPolicy::default())
            .map_err(|e| ViewerError::General(format!("Failed to load library: {e:?}")))?;
        info!(
            "Loaded {} library entries from {}",
            lib.len(),
            path.display()
        );
        Ok(ElutionGroupData::new(lib))
    }

    /// Load and index raw timsTOF data from a location (path or URL)
    ///
    /// Supports both local paths and cloud URLs (s3://, gs://, az://).
    /// Automatically detects input type and loads appropriately.
    ///
    /// A cached index is read into memory before the first query.
    ///
    /// # Arguments
    /// * `location` - Path or URL to the .d directory or .idx cache
    ///
    /// # Returns
    /// Indexed peaks loaded into memory
    pub fn load_raw_data_from_location(
        location: &str,
    ) -> Result<Arc<IndexedTimstofPeaks>, ViewerError> {
        let (index, index_source) = load_index_auto(location, None)
            .map_err(|e| ViewerError::General(format!("Failed to load index: {:?}", e)))?;
        // Surface the load mechanism (cache reuse vs raw build + reader).
        tracing::info!("Index source: {index_source}");

        Ok(Arc::new(index))
    }

    /// Load tolerance settings from a JSON file
    ///
    /// # Arguments
    /// * `path` - Path to the tolerance JSON file
    ///
    /// # Returns
    /// Parsed tolerance settings
    pub fn load_tolerance(path: &Path) -> Result<Tolerance, ViewerError> {
        let file_content = std::fs::read_to_string(path)?;
        let tolerance: Tolerance = serde_json::from_str(&file_content)?;
        Ok(tolerance)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_file_service_structure() {
        let _service = FileService;
    }
}
