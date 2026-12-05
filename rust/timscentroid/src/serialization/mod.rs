//! High-performance serialization for indexed timsTOF peaks.
//!
//! The only struct here that actually matters is [`IndexedTimstofPeaks`]
//!
//! # Examples
//!
//! ```no_run
//! use timscentroid::{IndexedTimstofPeaks, IndexingCentroidingConfig, StorageLocation};
//! use timscentroid::serialization::SerializationConfig;
//! use timsrust::TimsTofPath;
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! // Index peaks from raw data (per-level MS1/MS2 config; `::default()` is tuned)
//! let file = TimsTofPath::new("data.d")?;
//! let config = IndexingCentroidingConfig::default();
//! let (index, _) = IndexedTimstofPeaks::from_timstof_file(&file, config).expect("complete cycles");
//!
//! // Save with default settings (balanced speed/size)
//! index.save_to_directory("indexed_peaks/")?;
//!
//! // Load from disk (much faster than re-indexing)
//! let location = StorageLocation::from_path("indexed_peaks/");
//! let loaded = IndexedTimstofPeaks::load_from_storage(location)?;
//!
//! # Ok(())
//! # }
//! ```

use crate::geometry::QuadrupoleIsolationScheme;
use crate::indexing::{
    IndexedPeakGroup,
    IndexedTimstofPeaks,
    MobilityLayout,
    PeakColumns,
    PeakColumnsView,
};
use crate::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
    fill_missing_cycle_rts,
};
use crate::storage::{
    StorageLocation,
    StorageProvider,
};
use arrow::array::{
    Array,
    Float16Array,
    Float32Array,
    UInt32Array,
};
use arrow::datatypes::{
    DataType,
    Field,
    Schema,
};
use arrow::record_batch::RecordBatch;
use parquet::arrow::ArrowWriter;
use parquet::basic::{
    Compression,
    Encoding,
    // ZstdLevel, // Sometimes I want to use zstd level 1.
};
use parquet::file::properties::{
    EnabledStatistics,
    WriterProperties,
};
use parquet::schema::types::ColumnPath;
use rayon::prelude::*;
use serde::{
    Deserialize,
    Serialize,
};
use std::fmt;
use std::path::{
    Path,
    PathBuf,
};
use std::sync::Arc;

/// Errors that can occur during serialization/deserialization and storage
/// access.
///
/// Callers tell storage failures apart by variant, or through
/// [`SerializationError::is_not_found`] and
/// [`SerializationError::is_access_denied`], never by message text.
#[derive(Debug)]
pub enum SerializationError {
    /// An operating-system I/O error (local files, directories).
    Io(std::io::Error),
    Parquet(parquet::errors::ParquetError),
    Arrow(arrow::error::ArrowError),
    Json(serde_json::Error),
    /// An object store failure not tied to a caller key, or one that is not
    /// a missing object.
    ObjectStore(object_store::Error),
    UrlParse(url::ParseError),
    /// The object store has no object under `key`.
    KeyNotFound {
        key: String,
        /// `key` with its percent-escapes (`%20`) decoded, when that differs
        /// from `key`. Keys are used as written, so an escaped spelling names
        /// a different object; this is probably the name the caller meant.
        /// `None` when the key holds no escapes.
        decoded_key: Option<String>,
        /// Boxed to keep `SerializationError` small: it travels in many
        /// `Result`s.
        source: Box<object_store::Error>,
    },
    /// A storage key that cannot name an object. Raised before any I/O.
    InvalidKey {
        key: String,
        reason: InvalidKeyReason,
    },
    /// A range read returned fewer bytes than requested: the range runs past
    /// the end of the object.
    ShortRead {
        key: String,
        bytes_expected: u64,
        bytes_read: u64,
    },
    /// Writing an object through the buffered (multipart) writer failed.
    BufferedWrite {
        key: String,
        stage: BufferedWriteStage,
        source: std::io::Error,
    },
    /// An object read as text is not UTF-8.
    NotUtf8 {
        key: String,
        source: std::string::FromUtf8Error,
    },
    /// A cloud URL without a bucket (S3, GCS) or container (Azure).
    MissingBucket {
        url: String,
    },
    /// A URL scheme this build has no object store for.
    UnsupportedScheme {
        scheme: String,
    },
    /// The AWS configuration has no credentials provider.
    NoCredentialsProvider,
    /// The AWS credentials provider failed to resolve credentials. Boxed so
    /// the variant exists whether or not the `aws` feature is on.
    Credentials {
        source: Box<dyn std::error::Error + Send + Sync + 'static>,
    },
    MissingColumn {
        name: String,
        available: Vec<String>,
    },
    WrongColumnType {
        column: String,
        expected: &'static str,
        got: String,
    },
    SchemaVersionMismatch {
        expected: &'static str,
        found: String,
    },
    PrefixCapExceeded {
        prefix: String,
        cap: usize,
    },
}

// `SerializationError` rides in most `Result`s of this crate and its callers
// (and inside their error enums), so keep it small: box large payloads. 80 is
// `object_store::Error` (72) plus the tag.
const _: () = assert!(size_of::<SerializationError>() <= 80);

/// Why a storage key cannot name an object.
#[derive(Debug)]
pub enum InvalidKeyReason {
    /// An empty segment (`a//b`).
    EmptySegment,
    /// A `.` or `..` segment.
    DotSegment,
    /// An ASCII control character.
    ControlCharacter,
    /// A file name ending in `#` and digits, which object_store's local
    /// filesystem reserves for its staging files.
    StagingSuffix { name: String },
    /// The provider's URL path prefix does not decode to a valid object path.
    InvalidPrefix {
        source: Box<object_store::path::Error>,
    },
}

/// The step of a buffered write that failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BufferedWriteStage {
    /// Handing bytes to the writer (may upload multipart parts).
    Write,
    /// Flushing and completing the upload.
    Shutdown,
}

impl SerializationError {
    /// Whether the store reported the object as missing.
    pub fn is_not_found(&self) -> bool {
        match self.store_error() {
            Some(object_store::Error::NotFound { .. }) => true,
            Some(_) | None => false,
        }
    }

    /// Whether the store refused the request for its credentials: HTTP 403
    /// (`PermissionDenied`) or 401 (`Unauthenticated`). object_store maps
    /// these statuses to typed variants (`RetryError::error`), so no message
    /// text is read. Errors S3 reports with another status (an expired
    /// session token is a 400) are not access denials here.
    pub fn is_access_denied(&self) -> bool {
        match self.store_error() {
            Some(object_store::Error::PermissionDenied { .. })
            | Some(object_store::Error::Unauthenticated { .. }) => true,
            Some(_) | None => false,
        }
    }

    /// The object store error this error carries, if any.
    fn store_error(&self) -> Option<&object_store::Error> {
        match self {
            Self::ObjectStore(error) => Some(error),
            Self::KeyNotFound { source, .. } => Some(source.as_ref()),
            Self::Io(_)
            | Self::Parquet(_)
            | Self::Arrow(_)
            | Self::Json(_)
            | Self::UrlParse(_)
            | Self::InvalidKey { .. }
            | Self::ShortRead { .. }
            | Self::BufferedWrite { .. }
            | Self::NotUtf8 { .. }
            | Self::MissingBucket { .. }
            | Self::UnsupportedScheme { .. }
            | Self::NoCredentialsProvider
            | Self::Credentials { .. }
            | Self::MissingColumn { .. }
            | Self::WrongColumnType { .. }
            | Self::SchemaVersionMismatch { .. }
            | Self::PrefixCapExceeded { .. } => None,
        }
    }
}

impl fmt::Display for SerializationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => write!(f, "I/O error: {}", e),
            Self::Parquet(e) => write!(f, "Parquet error: {}", e),
            Self::Arrow(e) => write!(f, "Arrow error: {}", e),
            Self::Json(e) => write!(f, "JSON error: {}", e),
            Self::ObjectStore(e) => write!(f, "Object store error: {}", e),
            Self::UrlParse(e) => write!(f, "URL parse error: {}", e),
            Self::KeyNotFound {
                key: _,
                decoded_key,
                source,
            } => {
                write!(f, "Object store error: {source}")?;
                match decoded_key {
                    Some(decoded_key) => write!(
                        f,
                        "; the key contains percent-escapes, and keys are used as written, \
                         not URL-decoded; if the object is named `{decoded_key}`, pass that name"
                    ),
                    None => Ok(()),
                }
            }
            Self::InvalidKey { key, reason } => write!(f, "storage key `{key}`: {reason}"),
            Self::ShortRead {
                key,
                bytes_expected,
                bytes_read,
            } => write!(
                f,
                "short read of `{key}`: expected {bytes_expected} bytes, got {bytes_read}"
            ),
            Self::BufferedWrite { key, stage, source } => {
                let step = match stage {
                    BufferedWriteStage::Write => "write",
                    BufferedWriteStage::Shutdown => "write shutdown",
                };
                write!(f, "buffered {step} of `{key}` failed: {source}")
            }
            Self::NotUtf8 { key, source } => write!(f, "object `{key}` is not UTF-8: {source}"),
            Self::MissingBucket { url } => {
                write!(f, "URL `{url}` names no bucket or container")
            }
            Self::UnsupportedScheme { scheme } => write!(
                f,
                "Unsupported URL scheme: '{scheme}'. Available schemes: {}",
                available_schemes().join(", ")
            ),
            Self::NoCredentialsProvider => write!(f, "no AWS credentials provider found"),
            Self::Credentials { source } => {
                write!(f, "failed to resolve AWS credentials: {source}")
            }
            Self::MissingColumn { name, available } => {
                write!(
                    f,
                    "Missing column '{}'. Available columns: {:?}",
                    name, available
                )
            }
            Self::WrongColumnType {
                column,
                expected,
                got,
            } => {
                write!(
                    f,
                    "Column '{}' has wrong type. Expected {}, got {}",
                    column, expected, got
                )
            }
            Self::SchemaVersionMismatch { expected, found } => {
                write!(
                    f,
                    "Schema version mismatch. Expected {}, found {}",
                    expected, found
                )
            }
            Self::PrefixCapExceeded { prefix, cap } => {
                write!(
                    f,
                    "prefix yields more than {} entries; refusing to list (prefix={})",
                    cap, prefix
                )
            }
        }
    }
}

impl std::error::Error for SerializationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::Parquet(e) => Some(e),
            Self::Arrow(e) => Some(e),
            Self::Json(e) => Some(e),
            Self::ObjectStore(e) => Some(e),
            Self::UrlParse(e) => Some(e),
            Self::KeyNotFound { source, .. } => Some(source.as_ref()),
            Self::InvalidKey { key: _, reason } => match reason {
                InvalidKeyReason::InvalidPrefix { source } => Some(source.as_ref()),
                InvalidKeyReason::EmptySegment
                | InvalidKeyReason::DotSegment
                | InvalidKeyReason::ControlCharacter
                | InvalidKeyReason::StagingSuffix { .. } => None,
            },
            Self::BufferedWrite { source, .. } => Some(source),
            Self::NotUtf8 { source, .. } => Some(source),
            Self::Credentials { source } => Some(source.as_ref()),
            Self::ShortRead { .. }
            | Self::MissingBucket { .. }
            | Self::UnsupportedScheme { .. }
            | Self::NoCredentialsProvider
            | Self::MissingColumn { .. }
            | Self::WrongColumnType { .. }
            | Self::SchemaVersionMismatch { .. }
            | Self::PrefixCapExceeded { .. } => None,
        }
    }
}

impl fmt::Display for InvalidKeyReason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptySegment => write!(f, "a key may not contain an empty segment (`//`)"),
            Self::DotSegment => write!(f, "a key may not contain a `.` or `..` segment"),
            Self::ControlCharacter => write!(f, "a key may not contain a control character"),
            Self::StagingSuffix { name } => write!(
                f,
                "the file name `{name}` ends in `#` followed by digits, which object_store's \
                 local filesystem reserves for its temporary files; rename the file"
            ),
            Self::InvalidPrefix { source } => {
                write!(f, "cannot decode the URL prefix: {source}")
            }
        }
    }
}

/// URL schemes this build has an object store for.
fn available_schemes() -> &'static [&'static str] {
    &[
        "file",
        #[cfg(feature = "aws")]
        "s3",
        #[cfg(feature = "gcp")]
        "gs",
        #[cfg(feature = "azure")]
        "az/azure",
    ]
}

impl From<std::io::Error> for SerializationError {
    fn from(e: std::io::Error) -> Self {
        Self::Io(e)
    }
}

impl From<parquet::errors::ParquetError> for SerializationError {
    fn from(e: parquet::errors::ParquetError) -> Self {
        Self::Parquet(e)
    }
}

impl From<arrow::error::ArrowError> for SerializationError {
    fn from(e: arrow::error::ArrowError) -> Self {
        Self::Arrow(e)
    }
}

impl From<serde_json::Error> for SerializationError {
    fn from(e: serde_json::Error) -> Self {
        Self::Json(e)
    }
}

impl From<object_store::Error> for SerializationError {
    fn from(e: object_store::Error) -> Self {
        Self::ObjectStore(e)
    }
}

impl From<url::ParseError> for SerializationError {
    fn from(e: url::ParseError) -> Self {
        Self::UrlParse(e)
    }
}

/// Current on-disk schema version. Writes always emit this.
pub(crate) const SCHEMA_VERSION: &str = "2.0";

/// Schema versions the loader accepts. Older entries are upgraded in memory
/// via the `QuadrupoleIsolationScheme` `QuadWire` deserializer, which emits
/// its own `tracing::warn!` on the upgrade path.
pub(crate) const ACCEPTED_VERSIONS: &[&str] = &["1.0", "2.0"];

/// Normalize a path to always use forward slashes (for object_store compatibility)
///
/// object_store's ObjectPath expects forward slashes regardless of platform.
/// This handles paths that may have been serialized on Windows with backslashes.
pub(crate) fn normalize_storage_path(path: &Path) -> String {
    path.to_str()
        .map(|s| s.replace('\\', "/"))
        .unwrap_or_else(|| path.to_string_lossy().replace('\\', "/"))
}

/// Configuration for parquet serialization
#[derive(Debug, Clone, Copy)]
pub struct SerializationConfig {
    /// Compression algorithm and level
    pub compression: Compression,
    // Number of rows per row group (affects memory usage and parallelism)
    pub row_group_size: usize,
    /// Write batch size for internal buffering, the square of this is the row group size
    pub write_batch_size: usize,
}

impl Default for SerializationConfig {
    fn default() -> Self {
        // Optimized through extensive benchmarking across compression algorithms,
        // levels, and row group sizes. This configuration provides the best balance
        // of read/write speed and disk space for typical MS data (100M+ peaks).
        Self {
            // compression: Compression::ZSTD(ZstdLevel::try_new(1).expect("ZSTD level 1 is valid")),
            compression: Compression::SNAPPY,
            row_group_size: 100_000,
            write_batch_size: 8192,
        }
    }
}

#[derive(Serialize, Deserialize)]
pub struct TimscentroidMetadata {
    pub version: String,
    pub created_at: String,
    pub ms1_peaks: PeakGroupMetadata<MS1CycleIndex>,
    pub ms2_window_groups: Vec<Ms2GroupMetadata>,
    /// The run's mobility axis kind. `#[serde(default)]` → indices serialized
    /// before this field existed load as `Ook0` (the historical TDF behavior).
    /// Persisting it means a non-`Ook0` (mzML) index survives a save/reload
    /// round-trip instead of silently reverting to a searchable TIMS axis.
    #[serde(default)]
    pub mobility_kind: crate::dimension::MobilityKind,
    /// See [`crate::indexing::IndexedTimstofPeaks::dropped_cycles`].
    #[serde(default)]
    pub dropped_cycles: Vec<crate::cycles::DroppedCycle>,
    /// See [`crate::indexing::IndexedTimstofPeaks::raw_checksum`]. Absent in
    /// indices saved before it was recorded.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_checksum: Option<String>,
}

#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct PeakGroupMetadata<T: RTIndex> {
    pub relative_path: PathBuf,
    pub cycle_to_rt_ms: CycleToRTMapping<T>,
    pub bucket_size: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frame_present: Option<Vec<bool>>,
}

#[derive(Serialize, Deserialize)]
pub struct Ms2GroupMetadata {
    pub id: usize,
    pub quadrupole_isolation: QuadrupoleIsolationScheme,
    #[serde(deserialize_with = "deserialize_ms2_group_info")]
    pub group_info: PeakGroupMetadata<WindowCycleIndex>,
}

fn deserialize_ms2_group_info<'de, D>(
    deserializer: D,
) -> Result<PeakGroupMetadata<WindowCycleIndex>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    let mut group = PeakGroupMetadata::deserialize(deserializer)?;
    if let Some(present) = &group.frame_present {
        if present.len() != group.cycle_to_rt_ms.len() {
            return Err(serde::de::Error::custom(
                "MS2 frame presence and RT lengths differ",
            ));
        }
    } else {
        // Recover caches written when missing frames were encoded in the RT map.
        let mut rts = group.cycle_to_rt_ms.unpack();
        const LEGACY_MISSING_RT: u32 = u32::MAX;
        if rts.contains(&LEGACY_MISSING_RT) {
            let present: Vec<_> = rts.iter().map(|&rt| rt != LEGACY_MISSING_RT).collect();
            if !rts
                .iter()
                .copied()
                .filter(|&rt| rt != LEGACY_MISSING_RT)
                .is_sorted()
            {
                return Err(serde::de::Error::custom("MS2 frame RTs are out of order"));
            }
            fill_missing_cycle_rts(&mut rts, &present);
            group.frame_present = Some(present);
        } else {
            // Pre-presence caches cannot say which cycles were acquired; every
            // cycle is treated as present (the old behaviour). Rebuild the
            // index for exact frame presence.
            tracing::warn!("MS2 group cache has no frame presence; assuming every cycle present");
        }
        group.cycle_to_rt_ms = CycleToRTMapping::new(rts);
    }
    Ok(group)
}

/// Expected schema for IndexedPeak parquet files
pub(crate) struct PeakSchema {
    mz_idx: usize,
    intensity_idx: usize,
    mobility_idx: usize,
    cycle_idx: usize,
}

impl PeakSchema {
    pub(crate) fn mz_idx(&self) -> usize {
        self.mz_idx
    }

    #[allow(dead_code)]
    pub(crate) fn intensity_idx(&self) -> usize {
        self.intensity_idx
    }

    pub(crate) fn mobility_idx(&self) -> usize {
        self.mobility_idx
    }

    #[allow(dead_code)]
    pub(crate) fn cycle_idx(&self) -> usize {
        self.cycle_idx
    }

    /// Create the canonical Arrow schema for IndexedPeak data
    pub(crate) fn canonical() -> Schema {
        Schema::new(vec![
            Field::new("mz", DataType::Float32, false),
            Field::new("intensity", DataType::Float32, false),
            Field::new("mobility_ook0", DataType::Float16, false),
            Field::new("cycle_index", DataType::UInt32, false),
        ])
    }

    /// Validate that a schema matches our expected format and return column indices
    pub(crate) fn validate(schema: &Schema) -> Result<Self, SerializationError> {
        let field_names: Vec<String> = schema.fields().iter().map(|f| f.name().clone()).collect();

        let find_col =
            |name: &str, expected_type: &DataType| -> Result<usize, SerializationError> {
                let idx = schema
                    .fields()
                    .iter()
                    .position(|f| f.name() == name)
                    .ok_or_else(|| SerializationError::MissingColumn {
                        name: name.to_string(),
                        available: field_names.clone(),
                    })?;

                let field = &schema.fields()[idx];
                if field.data_type() != expected_type {
                    return Err(SerializationError::WrongColumnType {
                        column: name.to_string(),
                        expected: format!("{:?}", expected_type).leak(),
                        got: format!("{:?}", field.data_type()),
                    });
                }

                Ok(idx)
            };

        Ok(Self {
            mz_idx: find_col("mz", &DataType::Float32)?,
            intensity_idx: find_col("intensity", &DataType::Float32)?,
            mobility_idx: find_col("mobility_ook0", &DataType::Float16)?,
            cycle_idx: find_col("cycle_index", &DataType::UInt32)?,
        })
    }
}

impl IndexedTimstofPeaks {
    /// Save indexed peaks to a directory (async version)
    pub async fn save_to_directory_async(
        &self,
        directory: impl AsRef<Path>,
    ) -> Result<(), SerializationError> {
        let location = StorageLocation::from_path(directory);
        self.save_to_storage_async(location, SerializationConfig::default())
            .await
    }

    /// Save indexed peaks to a directory (blocking version)
    ///
    /// This blocks the current thread. If you're in an async context,
    /// prefer `save_to_directory_async`.
    pub fn save_to_directory(&self, directory: impl AsRef<Path>) -> Result<(), SerializationError> {
        let location = StorageLocation::from_path(directory);
        self.save_to_storage(location, SerializationConfig::default())
    }

    /// Save indexed peaks with custom config (async version)
    pub async fn save_to_directory_with_config_async(
        &self,
        directory: impl AsRef<Path>,
        config: SerializationConfig,
    ) -> Result<(), SerializationError> {
        let location = StorageLocation::from_path(directory);
        self.save_to_storage_async(location, config).await
    }

    /// Save indexed peaks with custom config (blocking version)
    ///
    /// This blocks the current thread. If you're in an async context,
    /// prefer `save_to_directory_with_config_async`.
    pub fn save_to_directory_with_config(
        &self,
        directory: impl AsRef<Path>,
        config: SerializationConfig,
    ) -> Result<(), SerializationError> {
        let location = StorageLocation::from_path(directory);
        self.save_to_storage(location, config)
    }

    /// Save to cloud storage URL (async version)
    pub async fn save_to_url_async(&self, url: impl AsRef<str>) -> Result<(), SerializationError> {
        let location = StorageLocation::from_url(url)?;
        self.save_to_storage_async(location, SerializationConfig::default())
            .await
    }

    /// Save to cloud storage URL (blocking version)
    ///
    /// This blocks the current thread. If you're in an async context,
    /// prefer `save_to_url_async`.
    pub fn save_to_url(&self, url: impl AsRef<str>) -> Result<(), SerializationError> {
        let location = StorageLocation::from_url(url)?;
        self.save_to_storage(location, SerializationConfig::default())
    }

    /// Save to any storage location (async version)
    pub async fn save_to_storage_async(
        &self,
        location: StorageLocation,
        config: SerializationConfig,
    ) -> Result<(), SerializationError> {
        // Note: Currently this is not truly async - it uses blocking I/O internally.
        // This wrapper exists for API consistency and future optimization.
        self.save_to_storage_impl(location, config)
    }

    /// Save to any storage location (blocking version)
    ///
    /// This blocks the current thread. If you're in an async context,
    /// prefer `save_to_storage_async`.
    pub fn save_to_storage(
        &self,
        location: StorageLocation,
        config: SerializationConfig,
    ) -> Result<(), SerializationError> {
        self.save_to_storage_impl(location, config)
    }

    /// Internal implementation of save_to_storage
    fn save_to_storage_impl(
        &self,
        location: StorageLocation,
        config: SerializationConfig,
    ) -> Result<(), SerializationError> {
        let storage = StorageProvider::new(location)?;

        // Ensure directories exist (no-op for cloud, creates dirs for local)
        storage.ensure_directory("")?;
        storage.ensure_directory("ms2")?;

        // Parallel write: MS1 and all MS2 groups written concurrently
        let (ms1_result, ms2_results): (
            Result<_, SerializationError>,
            Vec<Result<_, SerializationError>>,
        ) = rayon::join(
            // Write MS1 in parallel thread
            || {
                let ms1_bytes = write_peaks_to_parquet_bytes(self.ms1_peaks.columns(), config)?;
                storage.write_bytes("ms1.parquet", ms1_bytes)?;

                Ok(PeakGroupMetadata {
                    relative_path: PathBuf::from("ms1.parquet"),
                    cycle_to_rt_ms: self.ms1_peaks.cycle_to_rt_ms.clone(),
                    bucket_size: self.ms1_peaks.bucket_size,
                    frame_present: None,
                })
            },
            // Write all MS2 groups in parallel
            || {
                self.ms2_window_groups
                    .par_iter()
                    .enumerate()
                    .map(|(i, (quad, group))| {
                        let filename = format!("group_{}.parquet", i);
                        // Always use forward slashes for storage paths (object_store requirement)
                        let path = format!("ms2/{}", filename);

                        let bytes = write_peaks_to_parquet_bytes(group.columns(), config)?;
                        storage.write_bytes(&path, bytes)?;

                        Ok(Ms2GroupMetadata {
                            id: i,
                            quadrupole_isolation: quad.clone(),
                            group_info: PeakGroupMetadata {
                                // Use the same forward-slash path for metadata (not PathBuf::join
                                // which uses OS-specific separators and breaks on Windows)
                                relative_path: PathBuf::from(&path),
                                cycle_to_rt_ms: group.cycle_to_rt_ms.clone(),
                                bucket_size: group.bucket_size,
                                frame_present: group.frame_present.clone(),
                            },
                        })
                    })
                    .collect()
            },
        );

        let ms1_meta = ms1_result?;
        let ms2_metas: Vec<_> = ms2_results.into_iter().collect::<Result<_, _>>()?;

        // Write metadata.json
        let meta = TimscentroidMetadata {
            version: SCHEMA_VERSION.to_string(),
            created_at: chrono::Utc::now().to_rfc3339(),
            ms1_peaks: ms1_meta,
            ms2_window_groups: ms2_metas,
            mobility_kind: self.mobility_kind.clone(),
            dropped_cycles: self.dropped_cycles.clone(),
            raw_checksum: self.raw_checksum.clone(),
        };

        let metadata_json = serde_json::to_string_pretty(&meta)?;
        storage.write_bytes("metadata.json", metadata_json.into_bytes())?;

        Ok(())
    }

    /// Load indexed peaks from cloud storage (async version)
    pub async fn load_from_storage_async(
        location: StorageLocation,
    ) -> Result<Self, SerializationError> {
        let storage = StorageProvider::new(location)?;

        // Read metadata.json
        let metadata_json = storage.read_to_string_async("metadata.json").await?;
        let meta: TimscentroidMetadata = serde_json::from_str(&metadata_json)?;

        // Validate schema version
        if !ACCEPTED_VERSIONS.contains(&meta.version.as_str()) {
            return Err(SerializationError::SchemaVersionMismatch {
                expected: SCHEMA_VERSION,
                found: meta.version,
            });
        }

        // Use storage-aware loading strategy
        Self::load_from_storage_impl(storage, meta)
    }

    /// Load indexed peaks from cloud storage (blocking version)
    pub fn load_from_storage(location: StorageLocation) -> Result<Self, SerializationError> {
        let storage = StorageProvider::new(location)?;

        // Read metadata.json
        let metadata_json = storage.read_to_string("metadata.json")?;
        let meta: TimscentroidMetadata = serde_json::from_str(&metadata_json)?;

        // Validate schema version
        if !ACCEPTED_VERSIONS.contains(&meta.version.as_str()) {
            return Err(SerializationError::SchemaVersionMismatch {
                expected: SCHEMA_VERSION,
                found: meta.version,
            });
        }

        // Use storage-aware loading strategy (serial for cloud, parallel for local)
        Self::load_from_storage_impl(storage, meta)
    }

    /// The fragmented m/z range of a saved index, from `metadata.json` alone.
    ///
    /// Reads no peak shard, so a caller can learn the acquisition's isolation
    /// scheme before deciding what else to load. Same hull as
    /// [`IndexedTimstofPeaks::fragmented_range`] on the loaded index; `None`
    /// when the index has no MS2 window group.
    pub fn read_fragmented_range(
        location: StorageLocation,
    ) -> Result<Option<crate::utils::TupleRange<f64>>, SerializationError> {
        let storage = StorageProvider::new(location)?;
        let metadata_json = storage.read_to_string("metadata.json")?;
        let meta: TimscentroidMetadata = serde_json::from_str(&metadata_json)?;
        if !ACCEPTED_VERSIONS.contains(&meta.version.as_str()) {
            return Err(SerializationError::SchemaVersionMismatch {
                expected: SCHEMA_VERSION,
                found: meta.version,
            });
        }
        Ok(crate::geometry::fragmented_range_of(
            meta.ms2_window_groups
                .iter()
                .map(|group| &group.quadrupole_isolation),
        ))
    }

    fn load_from_storage_impl(
        storage: StorageProvider,
        meta: TimscentroidMetadata,
    ) -> Result<Self, SerializationError> {
        // Always parallel -- measured 144s serial vs <expected ~20s parallel on
        // a 1.1 GB / 9-shard index from S3. S3 supports thousands of concurrent
        // GETs per prefix, so the prior serial heuristic was pessimistic. Local
        // stays parallel (CPU-bound decode).
        Self::load_from_storage_parallel(storage, meta)
    }

    /// Parallel loading: optimized for local storage where CPU is the bottleneck
    fn load_from_storage_parallel(
        storage: StorageProvider,
        meta: TimscentroidMetadata,
    ) -> Result<Self, SerializationError> {
        // Indices written before the layout split stored a sentinel mobility
        // column for non-TIMS runs; the run's mobility kind decides whether it
        // is kept, exactly as a fresh build would.
        let layout = MobilityLayout::for_kind(&meta.mobility_kind);
        let (ms1_result, ms2_results): (
            Result<_, SerializationError>,
            Vec<Result<_, SerializationError>>,
        ) = rayon::join(
            // Load MS1 in parallel thread
            || {
                // Normalize path separators for cross-platform compatibility
                let ms1_path = normalize_storage_path(&meta.ms1_peaks.relative_path);
                let ms1_cols = storage.read_parquet_peaks(&ms1_path, layout)?;

                let (ms1_peaks, _stats) = IndexedPeakGroup::new_from_soa(
                    ms1_cols,
                    meta.ms1_peaks.cycle_to_rt_ms.clone(),
                    meta.ms1_peaks.bucket_size,
                );
                Ok(ms1_peaks)
            },
            // Load all MS2 groups in parallel
            || {
                meta.ms2_window_groups
                    .par_iter()
                    .map(|group_meta| {
                        // Normalize path separators for cross-platform compatibility
                        let path = normalize_storage_path(&group_meta.group_info.relative_path);
                        let cols = storage.read_parquet_peaks(&path, layout)?;

                        let (group, _stats) = IndexedPeakGroup::new_from_soa(
                            cols,
                            group_meta.group_info.cycle_to_rt_ms.clone(),
                            group_meta.group_info.bucket_size,
                        );
                        let group = match &group_meta.group_info.frame_present {
                            Some(present) => group.with_frame_presence(present.clone()),
                            None => group,
                        };
                        Ok((group_meta.quadrupole_isolation.clone(), group))
                    })
                    .collect()
            },
        );

        let ms1_peaks = ms1_result?;
        let ms2_window_groups: Vec<_> = ms2_results.into_iter().collect::<Result<_, _>>()?;

        Ok(Self {
            ms1_peaks,
            ms2_window_groups,
            // Restored from metadata (defaults to `Ook0` for pre-field indices),
            // so a persisted non-`Ook0` run survives the round-trip.
            mobility_kind: meta.mobility_kind,
            dropped_cycles: meta.dropped_cycles,
            raw_checksum: meta.raw_checksum,
        })
    }
}

// Helper function to write parquet to bytes (used by cloud storage).
//
// All four slices in `cols` share the same length -- enforced by
// `IndexedPeakGroup::columns`.
fn write_peaks_to_parquet_bytes<T: RTIndex>(
    cols: PeakColumnsView<'_, T>,
    config: SerializationConfig,
) -> Result<Vec<u8>, SerializationError> {
    let mut buffer = Vec::new();
    let cursor = std::io::Cursor::new(&mut buffer);

    let props = WriterProperties::builder()
        .set_compression(config.compression)
        .set_max_row_group_row_count(Some(config.row_group_size))
        .set_statistics_enabled(EnabledStatistics::Page)
        .set_column_encoding(ColumnPath::from("mz"), Encoding::RLE)
        .set_column_encoding(ColumnPath::from("intensity"), Encoding::BYTE_STREAM_SPLIT)
        .set_column_encoding(
            ColumnPath::from("cycle_index"),
            Encoding::DELTA_BINARY_PACKED,
        )
        .build();

    let schema = Arc::new(PeakSchema::canonical());
    let mut writer = ArrowWriter::try_new(cursor, schema.clone(), Some(props))?;

    let rgs = config.row_group_size;
    let total = cols.len();
    let mut off = 0;
    while off < total {
        let end = (off + rgs).min(total);
        let chunk = cols.slice(off..end);
        let mz_array = Float32Array::from_iter_values(chunk.mz().iter().copied());
        let intensity_array = Float32Array::from_iter_values(chunk.intensity().iter().copied());
        // Groups without a mobility column write the sentinel, so the file
        // schema is the same for every run.
        let mobility_array =
            Float16Array::from_iter_values((0..chunk.len()).map(|i| chunk.mobility_at(i).to_f16()));
        let cycle_array =
            UInt32Array::from_iter_values(chunk.cycle_index().iter().map(|c| c.as_u32()));

        let batch = RecordBatch::try_new(
            schema.clone(),
            vec![
                Arc::new(mz_array),
                Arc::new(intensity_array),
                Arc::new(mobility_array),
                Arc::new(cycle_array),
            ],
        )?;

        writer.write(&batch)?;
        off = end;
    }

    writer.close()?;
    Ok(buffer)
}

/// Extend SoA column buffers from a single Arrow RecordBatch.
///
/// Validates schema + mobility invariants (non-negative, non-NaN) at the
/// boundary -- the inner scan loop assumes this.
pub(crate) fn extend_soa_from_batch<T: RTIndex>(
    dst: &mut PeakColumns<T>,
    batch: &RecordBatch,
) -> Result<(), SerializationError> {
    let peak_schema = PeakSchema::validate(batch.schema().as_ref())?;

    let mz = batch
        .column(peak_schema.mz_idx)
        .as_any()
        .downcast_ref::<Float32Array>()
        .ok_or_else(|| SerializationError::WrongColumnType {
            column: "mz".to_string(),
            expected: "Float32",
            got: format!("{:?}", batch.column(peak_schema.mz_idx).data_type()),
        })?;

    let intensity = batch
        .column(peak_schema.intensity_idx)
        .as_any()
        .downcast_ref::<Float32Array>()
        .ok_or_else(|| SerializationError::WrongColumnType {
            column: "intensity".to_string(),
            expected: "Float32",
            got: format!("{:?}", batch.column(peak_schema.intensity_idx).data_type()),
        })?;

    let mobility = batch
        .column(peak_schema.mobility_idx)
        .as_any()
        .downcast_ref::<Float16Array>()
        .ok_or_else(|| SerializationError::WrongColumnType {
            column: "mobility_ook0".to_string(),
            expected: "Float16",
            got: format!("{:?}", batch.column(peak_schema.mobility_idx).data_type()),
        })?;

    let cycle = batch
        .column(peak_schema.cycle_idx)
        .as_any()
        .downcast_ref::<UInt32Array>()
        .ok_or_else(|| SerializationError::WrongColumnType {
            column: "cycle_index".to_string(),
            expected: "UInt32",
            got: format!("{:?}", batch.column(peak_schema.cycle_idx).data_type()),
        })?;

    let n = batch.num_rows();
    dst.reserve(n);

    // Files store cycle indices as u32; the index holds u16 (see
    // `MAX_CYCLE_COUNT`). Narrow with a check, never a wrap.
    let cycle_at = |i: usize| {
        T::try_new(cycle.value(i)).ok_or_else(|| SerializationError::WrongColumnType {
            column: "cycle_index".to_string(),
            expected: "cycle index below MAX_CYCLE_COUNT (65536)",
            got: cycle.value(i).to_string(),
        })
    };
    match dst.mobility_layout() {
        MobilityLayout::PerPeak => {
            for i in 0..n {
                let mob = crate::utils::MobInt::from_f16(mobility.value(i)).map_err(|e| {
                    SerializationError::WrongColumnType {
                        column: "mobility_ook0".to_string(),
                        expected: "non-negative non-NaN f16",
                        got: format!("{e}"),
                    }
                })?;
                dst.push(mz.value(i), intensity.value(i), mob, cycle_at(i)?);
            }
        }
        // Non-TIMS runs only ever wrote the sentinel here; it is not kept.
        MobilityLayout::Absent => {
            for i in 0..n {
                dst.push_without_mobility(mz.value(i), intensity.value(i), cycle_at(i)?);
            }
        }
    }

    Ok(())
}
