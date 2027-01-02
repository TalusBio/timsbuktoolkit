//! Storage abstraction for local and cloud object stores
//!
//! This module provides a unified interface for accessing files from local
//! filesystem or cloud object storage (S3, GCS, Azure).
//!
//! # Features
//!
//! - **Unified API**: Same code works for local files and cloud storage
//! - **Lazy Runtime**: Tokio runtime created only when needed
//! - **Feature Flags**: Enable cloud providers via Cargo features
//! - **Sync API**: All async operations hidden behind synchronous interface
//!
//! # Examples
//!
//! ## Local Filesystem
//!
//! ```no_run
//! use timscentroid::{StorageLocation, StorageProvider};
//!
//! // Create from local path
//! let location = StorageLocation::from_path("/path/to/data");
//! let storage = StorageProvider::new(location)?;
//!
//! // Read and write files
//! let data = storage.read_bytes("file.txt")?;
//! storage.write_bytes("output.txt", vec![1, 2, 3])?;
//! # Ok::<(), timscentroid::serialization::SerializationError>(())
//! ```
//!
//! ## Cloud Storage (S3)
//!
//! ```no_run
//! use timscentroid::{StorageLocation, StorageProvider};
//!
//! // Requires "aws" feature flag
//! let location = StorageLocation::from_url("s3://my-bucket/prefix")?;
//! let storage = StorageProvider::new(location)?;
//!
//! // Same API as local filesystem
//! let data = storage.read_bytes("data.parquet")?;
//! # Ok::<(), timscentroid::serialization::SerializationError>(())
//! ```
//!
//! # Authentication
//!
//! Cloud providers use default credential chains:
//! - **AWS**: `~/.aws/credentials`, IAM roles, or environment variables
//! - **GCP**: `GOOGLE_APPLICATION_CREDENTIALS` environment variable
//! - **Azure**: `AZURE_STORAGE_ACCOUNT` and `AZURE_STORAGE_KEY` environment variables

use bytes::Bytes;
use object_store::local::LocalFileSystem;
use object_store::path::Path as ObjectPath;
use object_store::{
    ObjectStore,
    ObjectStoreExt,
};
use once_cell::sync::Lazy;
use std::path::Path;
use std::sync::Arc;
use tokio::runtime::Runtime;

use crate::instrumentation::{
    InstrumentedStore,
    StorageMetrics,
};
use crate::serialization::{
    BufferedWriteStage,
    InvalidKeyReason,
    SerializationError,
};
use tracing::{
    debug,
    instrument,
    trace,
};

/// Global tokio runtime for all async operations (created lazily)
///
/// By default, uses 8 worker threads to enable high concurrency for cloud storage I/O.
/// This is critical for performance when querying multiple parquet files concurrently
/// from S3 or other cloud providers.
///
/// Can be configured via the `TIMSCENTROID_WORKER_THREADS` environment variable.
pub(crate) static RUNTIME: Lazy<Runtime> = Lazy::new(|| {
    let worker_threads = std::env::var("TIMSCENTROID_WORKER_THREADS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(8); // Increased from 2 to 8 for better S3 concurrency

    tokio::runtime::Builder::new_multi_thread()
        .worker_threads(worker_threads)
        .enable_all()
        .build()
        .expect("Failed to create Tokio runtime")
});

/// Helper to run async code from sync context, handling nested runtime calls
fn block_on_or_in_place<F: std::future::Future>(future: F) -> F::Output {
    match tokio::runtime::Handle::try_current() {
        Ok(handle) => {
            // We're already in a runtime, use block_in_place to avoid panic
            tokio::task::block_in_place(|| handle.block_on(future))
        }
        Err(_) => {
            // Not in a runtime, use our global runtime
            RUNTIME.block_on(future)
        }
    }
}

/// Storage location - either a local path or a cloud URL
#[derive(Debug, Clone)]
pub enum StorageLocation {
    Local(std::path::PathBuf),
    Url(url::Url),
}

impl StorageLocation {
    /// Create from a local filesystem path
    pub fn from_path(path: impl AsRef<Path>) -> Self {
        Self::Local(path.as_ref().to_path_buf())
    }

    /// Create from a URL (s3://, gs://, az://, or file://)
    pub fn from_url(url: impl AsRef<str>) -> Result<Self, url::ParseError> {
        let parsed = url::Url::parse(url.as_ref())?;

        // Handle file:// URLs as local paths
        if parsed.scheme() == "file"
            && let Ok(path) = parsed.to_file_path()
        {
            return Ok(Self::Local(path));
        }

        Ok(Self::Url(parsed))
    }
}

/// Storage provider wrapping an ObjectStore
#[derive(Clone, Debug)]
pub struct StorageProvider {
    store: Arc<dyn ObjectStore>,
    is_local: bool,
    /// Path prefix to prepend to all file accesses (for cloud URLs with paths)
    prefix: String,
    /// Optional metrics if instrumentation is enabled
    metrics: Option<Arc<StorageMetrics>>,
}

impl StorageProvider {
    /// Create a new storage provider from a location
    pub fn new(location: StorageLocation) -> Result<Self, SerializationError> {
        let (store, is_local, prefix): (Arc<dyn ObjectStore>, bool, String) = match location {
            StorageLocation::Local(path) => {
                // Create directory if it doesn't exist
                std::fs::create_dir_all(&path)?;
                (
                    Arc::new(LocalFileSystem::new_with_prefix(path)?),
                    true,
                    String::new(),
                )
            }
            StorageLocation::Url(url) => {
                // Extract path prefix from URL (e.g., s3://bucket/prefix/path -> "prefix/path")
                let prefix = url.path().trim_start_matches('/').to_string();
                (block_on_or_in_place(parse_url(&url))?, false, prefix)
            }
        };

        Ok(Self {
            store,
            is_local,
            prefix,
            metrics: None,
        })
    }

    /// Non-creating constructor for read-only callers. Does NOT `create_dir_all`
    /// on a local path -- use `new` when you want writes (which may implicitly
    /// create the parent directory).
    pub fn open(location: StorageLocation) -> Result<Self, SerializationError> {
        let (store, is_local, prefix): (Arc<dyn ObjectStore>, bool, String) = match location {
            StorageLocation::Local(path) => (
                Arc::new(LocalFileSystem::new_with_prefix(path)?),
                true,
                String::new(),
            ),
            StorageLocation::Url(url) => {
                let prefix = url.path().trim_start_matches('/').to_string();
                (block_on_or_in_place(parse_url(&url))?, false, prefix)
            }
        };
        Ok(Self {
            store,
            is_local,
            prefix,
            metrics: None,
        })
    }

    /// HEAD an object. Returns its metadata.
    pub fn head(&self, key: &str) -> Result<object_store::ObjectMeta, SerializationError> {
        let full = self.qualified_path(key)?;
        let store = self.store.clone();
        block_on_or_in_place(
            async move { store.head(&full).await.map_err(SerializationError::from) },
        )
        .map_err(|error| with_key(error, key))
    }

    /// Check whether an object exists. Returns `Ok(false)` for NotFound,
    /// `Err(..)` for other transport errors.
    pub fn exists(&self, key: &str) -> Result<bool, SerializationError> {
        match self.head(key) {
            Ok(_) => Ok(true),
            Err(error) => {
                if error.is_not_found() {
                    Ok(false)
                } else {
                    Err(error)
                }
            }
        }
    }

    /// Fetch the whole object into memory.
    pub fn get_bytes(&self, key: &str) -> Result<Bytes, SerializationError> {
        let full = self.qualified_path(key)?;
        let store = self.store.clone();
        block_on_or_in_place(async move {
            let got = store.get(&full).await.map_err(SerializationError::from)?;
            let bytes = got.bytes().await.map_err(SerializationError::from)?;
            Ok(bytes)
        })
        .map_err(|error| with_key(error, key))
    }

    /// Fetch a specific byte range. Errors on short read -- S3 returns 416 on
    /// out-of-bounds, but `LocalFileSystem` silently truncates to EOF, so we
    /// post-check the returned length against the requested length. No
    /// pre-HEAD; the tar walker issues many small range GETs and doubling
    /// the request count is expensive.
    pub fn range_get(
        &self,
        key: &str,
        range: std::ops::Range<u64>,
    ) -> Result<Bytes, SerializationError> {
        use object_store::GetRange;
        let full = self.qualified_path(key)?;
        let store = self.store.clone();
        let expected = range.end.saturating_sub(range.start);
        block_on_or_in_place(async move {
            let opts = object_store::GetOptions {
                range: Some(GetRange::Bounded(range)),
                ..Default::default()
            };
            let got = store
                .get_opts(&full, opts)
                .await
                .map_err(SerializationError::from)?;
            let bytes = got.bytes().await.map_err(SerializationError::from)?;
            let bytes_read = u64::try_from(bytes.len()).expect("usize fits u64");
            if bytes_read < expected {
                return Err(SerializationError::ShortRead {
                    key: key.to_string(),
                    bytes_expected: expected,
                    bytes_read,
                });
            }
            Ok(bytes)
        })
        .map_err(|error| with_key(error, key))
    }

    /// Stream a specific byte range directly to a local file, ticking the
    /// progress bar per chunk. One HTTP GET with a Range header; the
    /// response body streams to disk without buffering the whole range in
    /// memory. Use this for large tar payloads; prefer `get_to_file` when
    /// you want the whole object.
    pub fn range_get_to_file(
        &self,
        key: &str,
        range: std::ops::Range<u64>,
        dst: &Path,
        bar: &indicatif::ProgressBar,
    ) -> Result<(), SerializationError> {
        use futures::StreamExt;
        use object_store::GetRange;
        let full = self.qualified_path(key)?;
        let store = self.store.clone();
        let dst = dst.to_path_buf();
        let expected = range.end.saturating_sub(range.start);
        block_on_or_in_place(async move {
            if let Some(parent) = dst.parent() {
                std::fs::create_dir_all(parent)?;
            }
            let mut file = std::fs::File::create(&dst)?;
            let opts = object_store::GetOptions {
                range: Some(GetRange::Bounded(range)),
                ..Default::default()
            };
            let got = store
                .get_opts(&full, opts)
                .await
                .map_err(SerializationError::from)?;
            let mut stream = got.into_stream();
            let mut written: u64 = 0;
            while let Some(chunk) = stream.next().await {
                let chunk = chunk.map_err(SerializationError::from)?;
                use std::io::Write;
                file.write_all(&chunk)?;
                let chunk_bytes = u64::try_from(chunk.len()).expect("usize fits u64");
                bar.inc(chunk_bytes);
                written += chunk_bytes;
            }
            if written < expected {
                return Err(SerializationError::ShortRead {
                    key: key.to_string(),
                    bytes_expected: expected,
                    bytes_read: written,
                });
            }
            Ok(())
        })
        .map_err(|error| with_key(error, key))
    }

    /// Build a fully-qualified `ObjectPath` from a caller-provided key, applying
    /// the provider's URL-path prefix when present.
    ///
    /// The key is taken as written (`ObjectPath::parse`), not escaped
    /// (`ObjectPath::from`): an escaped key holds `%23` for `#`, which
    /// `LocalFileSystem` maps to a file literally named `%23` and S3 stores as
    /// a different key. The prefix comes from `Url::path`, so it is decoded.
    /// `LocalFileSystem` still rejects a file name ending in `#<digits>` (its
    /// staging-file suffix).
    pub(crate) fn qualified_path(&self, key: &str) -> Result<ObjectPath, SerializationError> {
        let key_path = ObjectPath::parse(key).map_err(|error| SerializationError::InvalidKey {
            key: key.to_string(),
            reason: invalid_key_reason(key, &error),
        })?;
        if self.is_local
            && let Some(name) = key_path.filename()
            && has_staging_suffix(name)
        {
            return Err(SerializationError::InvalidKey {
                key: key.to_string(),
                reason: InvalidKeyReason::StagingSuffix {
                    name: name.to_string(),
                },
            });
        }
        if self.prefix.is_empty() {
            Ok(key_path)
        } else {
            let prefix = ObjectPath::from_url_path(&self.prefix).map_err(|source| {
                SerializationError::InvalidKey {
                    key: self.prefix.clone(),
                    reason: InvalidKeyReason::InvalidPrefix {
                        source: Box::new(source),
                    },
                }
            })?;
            Ok(prefix.parts().chain(key_path.parts()).collect())
        }
    }

    /// Enable instrumentation for this storage provider
    ///
    /// This wraps the underlying ObjectStore with an InstrumentedStore that tracks:
    /// - Number of GET/PUT/HEAD operations
    /// - Bytes transferred
    /// - Time spent in each operation
    ///
    /// Returns a new StorageProvider with instrumentation enabled.
    pub fn with_instrumentation(self, label: impl Into<String>) -> Self {
        let metrics = Arc::new(StorageMetrics::new());
        let instrumented = Arc::new(InstrumentedStore::new(
            self.store.clone(),
            metrics.clone(),
            label.into(),
        ));

        Self {
            store: instrumented,
            is_local: self.is_local,
            prefix: self.prefix,
            metrics: Some(metrics),
        }
    }

    /// Add fake latency to simulate network delays
    ///
    /// This method must be called AFTER `with_instrumentation()`.
    ///
    /// Creates a new metrics tracker for the outer layer (with latency), while
    /// the inner layer continues tracking without latency. This allows you to
    /// measure latency overhead: outer_time - inner_time = latency.
    ///
    /// # Panics
    /// Panics if called before `with_instrumentation()`.
    pub fn with_fake_latency(self, latency: std::time::Duration) -> Self {
        // Ensure instrumentation is enabled
        self.metrics
            .as_ref()
            .expect("with_fake_latency() must be called after with_instrumentation()");

        // Create NEW metrics for the outer wrapper (with latency)
        // The inner wrapper keeps its own metrics (without latency)
        // This is a feature: outer_time - inner_time = latency overhead
        let outer_metrics = Arc::new(StorageMetrics::new());

        let new_instrumented = Arc::new(
            InstrumentedStore::new(
                self.store.clone(), // Inner instrumented store (has its own metrics)
                outer_metrics.clone(),
                "with_latency",
            )
            .with_fake_latency(latency),
        );

        Self {
            store: new_instrumented,
            is_local: self.is_local,
            prefix: self.prefix,
            metrics: Some(outer_metrics), // Return outer metrics (includes latency)
        }
    }

    /// Get metrics if instrumentation is enabled
    pub fn metrics(&self) -> Option<&StorageMetrics> {
        self.metrics.as_ref().map(|m| m.as_ref())
    }

    /// Print metrics report if instrumentation is enabled
    pub fn print_metrics(&self, label: &str) {
        if let Some(metrics) = &self.metrics {
            metrics.snapshot().print_report(label);
        }
    }

    /// Check if this storage provider is backed by local filesystem
    ///
    /// Returns true for local paths, false for cloud storage (S3, GCS, Azure)
    pub fn is_local(&self) -> bool {
        self.is_local
    }

    /// Build full path by prepending prefix (for cloud storage)
    pub fn build_path(&self, path: &str) -> String {
        if self.prefix.is_empty() {
            path.to_string()
        } else {
            format!("{}/{}", self.prefix, path)
        }
    }

    /// Read a file as bytes (async version)
    #[instrument(skip(self), fields(path = %path))]
    pub async fn read_bytes_async(&self, path: &str) -> Result<Vec<u8>, SerializationError> {
        let object_path = self.qualified_path(path)?;
        trace!("Object path: {:?}", object_path);
        let read = async {
            let result = self.store.get(&object_path).await?;
            result.bytes().await
        };
        match read.await {
            Ok(bytes) => Ok(bytes.to_vec()),
            Err(error) => {
                debug!("Error getting object: {:?}", error);
                Err(with_key(SerializationError::ObjectStore(error), path))
            }
        }
    }

    /// Read a file as bytes (blocking version)
    pub fn read_bytes(&self, path: &str) -> Result<Vec<u8>, SerializationError> {
        block_on_or_in_place(self.read_bytes_async(path))
    }

    /// Read a file as string (async version)
    pub async fn read_to_string_async(&self, path: &str) -> Result<String, SerializationError> {
        let bytes = self.read_bytes_async(path).await?;
        String::from_utf8(bytes).map_err(|source| SerializationError::NotUtf8 {
            key: path.to_string(),
            source,
        })
    }

    /// Read a file as string (blocking version)
    pub fn read_to_string(&self, path: &str) -> Result<String, SerializationError> {
        block_on_or_in_place(self.read_to_string_async(path))
    }

    /// Write bytes to a file
    pub fn write_bytes(&self, path: &str, data: Vec<u8>) -> Result<(), SerializationError> {
        use object_store::buffered::BufWriter;
        use tokio::io::AsyncWriteExt;
        let full = self.qualified_path(path)?;
        let store = self.store.clone();
        block_on_or_in_place(async move {
            let mut w = BufWriter::new(store, full);
            w.write_all(&data)
                .await
                .map_err(|source| SerializationError::BufferedWrite {
                    key: path.to_string(),
                    stage: BufferedWriteStage::Write,
                    source,
                })?;
            w.shutdown()
                .await
                .map_err(|source| SerializationError::BufferedWrite {
                    key: path.to_string(),
                    stage: BufferedWriteStage::Shutdown,
                    source,
                })?;
            Ok(())
        })
    }

    /// Delete an object. One that is not there is no error.
    pub fn delete(&self, key: &str) -> Result<(), SerializationError> {
        let full = self.qualified_path(key)?;
        let store = self.store.clone();
        let deleted = block_on_or_in_place(async move {
            store.delete(&full).await.map_err(SerializationError::from)
        });
        match deleted {
            Ok(()) => Ok(()),
            Err(error) if error.is_not_found() => Ok(()),
            Err(error) => Err(with_key(error, key)),
        }
    }

    /// Stream an object into a local file, ticking the progress bar per chunk.
    pub fn get_to_file(
        &self,
        key: &str,
        dst: &Path,
        bar: &indicatif::ProgressBar,
    ) -> Result<(), SerializationError> {
        use futures::StreamExt;
        let full = self.qualified_path(key)?;
        let store = self.store.clone();
        let dst = dst.to_path_buf();
        block_on_or_in_place(async move {
            if let Some(parent) = dst.parent() {
                std::fs::create_dir_all(parent)?;
            }
            let mut file = std::fs::File::create(&dst)?;
            let got = store.get(&full).await.map_err(SerializationError::from)?;
            let mut stream = got.into_stream();
            while let Some(chunk) = stream.next().await {
                let chunk = chunk.map_err(SerializationError::from)?;
                use std::io::Write;
                file.write_all(&chunk)?;
                bar.inc(chunk.len() as u64);
            }
            Ok(())
        })
        .map_err(|error| with_key(error, key))
    }

    /// Ensure directory exists (no-op for object stores, but kept for API consistency)
    pub fn ensure_directory(&self, _path: &str) -> Result<(), SerializationError> {
        // Object stores don't have directories, so this is a no-op
        // Local filesystem handles this via put() creating parent "directories" as needed
        Ok(())
    }

    /// List up to `cap` entries under `prefix`. Errors with
    /// `SerializationError::PrefixCapExceeded` as soon as the listing yields
    /// more than `cap` items. This is a fail-fast mechanism to prevent callers
    /// from accidentally listing a whole bucket.
    pub fn list_capped(
        &self,
        prefix: &str,
        cap: usize,
    ) -> Result<Vec<object_store::ObjectMeta>, SerializationError> {
        use futures::StreamExt;
        let full = self.qualified_path(prefix)?;
        let store = self.store.clone();
        let prefix_display = full.to_string();
        block_on_or_in_place(async move {
            let mut stream = store.list(Some(&full));
            let mut out = Vec::with_capacity(cap);
            while let Some(item) = stream.next().await {
                let meta = item.map_err(SerializationError::from)?;
                out.push(meta);
                if out.len() > cap {
                    return Err(SerializationError::PrefixCapExceeded {
                        prefix: prefix_display.clone(),
                        cap,
                    });
                }
            }
            Ok(out)
        })
    }

    /// Read indexed peaks from a parquet file into SoA columns.
    ///
    /// Uses `ParquetObjectReader` with async streaming for both local and cloud storage.
    /// Validates mobility invariants (non-negative, non-NaN) at the boundary.
    #[instrument(skip(self), fields(path = %path))]
    #[allow(deprecated)]
    pub(crate) fn read_parquet_peaks<T: crate::rt_mapping::RTIndex>(
        &self,
        path: &str,
        layout: crate::indexing::MobilityLayout,
    ) -> Result<crate::indexing::PeakColumns<T>, SerializationError> {
        use futures::stream::StreamExt;
        use parquet::arrow::ParquetRecordBatchStreamBuilder;
        // Deprecated upstream in favour of a hand-written `AsyncFileReader`;
        // see https://github.com/apache/arrow-rs/issues/10308.
        #[allow(deprecated)]
        use parquet::arrow::async_reader::ParquetObjectReader;

        let object_path = self.qualified_path(path)?;

        block_on_or_in_place(async {
            let reader = ParquetObjectReader::new(self.store.clone(), object_path);
            let builder = ParquetRecordBatchStreamBuilder::new(reader).await?;
            // Pre-size the SoA buffers using the file's row count so the
            // per-batch extends don't re-grow log2(n) times.
            let total_rows: usize = builder
                .metadata()
                .file_metadata()
                .num_rows()
                .try_into()
                .unwrap_or(0);
            let mut columns = crate::indexing::PeakColumns::<T>::with_capacity(total_rows, layout);

            let mut stream = builder.build()?;
            while let Some(batch_result) = stream.next().await {
                let batch = batch_result?;
                crate::serialization::extend_soa_from_batch::<T>(&mut columns, &batch)?;
            }

            Ok(columns)
        })
    }
}

/// The reason `ObjectPath::parse` rejected `key`. object_store hides which
/// character a bad segment holds (`InvalidPart` has private fields), so the
/// key's segments are checked here: a bad segment is either `.`/`..` or holds
/// a control character.
fn invalid_key_reason(key: &str, error: &object_store::path::Error) -> InvalidKeyReason {
    match error {
        object_store::path::Error::EmptySegment { .. } => InvalidKeyReason::EmptySegment,
        object_store::path::Error::BadSegment { .. } => {
            let has_dot_segment = key
                .split('/')
                .any(|segment| segment == "." || segment == "..");
            if has_dot_segment {
                InvalidKeyReason::DotSegment
            } else {
                assert!(
                    key.chars().any(|character| character.is_ascii_control()),
                    "object_store rejected a segment of `{key}` that is neither `.`/`..` nor \
                     holds a control character: {error}"
                );
                InvalidKeyReason::ControlCharacter
            }
        }
        // `path::Error` is `#[non_exhaustive]`, so a wildcard is required.
        // `Path::parse` returns only the two variants above.
        other => panic!("ObjectPath::parse returned an unexpected error for `{key}`: {other}"),
    }
}

/// Whether `LocalFileSystem` rejects `name`: the text after its first `#` is
/// all digits, the suffix it gives its staging files (mirrors object_store's
/// `is_valid_file_path`).
fn has_staging_suffix(name: &str) -> bool {
    match name.split_once('#') {
        Some((_, suffix)) => !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()),
        None => false,
    }
}

/// `key` with its percent-escapes decoded, when that differs from `key`:
/// keys are used as written, so an escaped spelling names a different object.
fn decoded_key(key: &str) -> Option<String> {
    let decoded = percent_decode(key)?;
    (decoded != key).then_some(decoded)
}

/// Decode `%XX` escapes; `None` when the result is not UTF-8.
fn percent_decode(text: &str) -> Option<String> {
    let bytes = text.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        let escaped = (bytes[i] == b'%')
            .then(|| bytes.get(i + 1..i + 3))
            .flatten()
            .and_then(|hex| std::str::from_utf8(hex).ok())
            .and_then(|hex| u8::from_str_radix(hex, 16).ok());
        match escaped {
            Some(byte) => {
                out.push(byte);
                i += 3;
            }
            None => {
                out.push(bytes[i]);
                i += 1;
            }
        }
    }
    String::from_utf8(out).ok()
}

/// Tie an object store not-found error to the caller's `key`, as
/// [`SerializationError::KeyNotFound`], with the decoded spelling when the
/// key holds percent-escapes. Other errors pass through unchanged.
fn with_key(error: SerializationError, key: &str) -> SerializationError {
    match error {
        SerializationError::ObjectStore(source @ object_store::Error::NotFound { .. }) => {
            SerializationError::KeyNotFound {
                key: key.to_string(),
                decoded_key: decoded_key(key),
                source: Box::new(source),
            }
        }
        other => other,
    }
}

/// Parse a URL into an ObjectStore
///
/// Supports:
/// - s3://bucket/prefix (requires "aws" feature)
/// - gs://bucket/prefix (requires "gcp" feature)
/// - az://container/prefix or azure://container/prefix (requires "azure" feature)
async fn parse_url(url: &url::Url) -> Result<Arc<dyn ObjectStore>, SerializationError> {
    match url.scheme() {
        #[cfg(feature = "aws")]
        "s3" => {
            use aws_config::BehaviorVersion;
            use aws_credential_types::provider::ProvideCredentials;
            use object_store::aws::AmazonS3Builder;

            let bucket = url
                .host_str()
                .ok_or_else(|| SerializationError::MissingBucket {
                    url: url.to_string(),
                })?;
            debug!("Creating S3 ObjectStore for bucket: {}", bucket);

            // 1. Load the AWS configuration from the environment (handles Profile, MFA, SSO, etc.)
            let sdk_config = aws_config::load_defaults(BehaviorVersion::latest()).await;

            // 2. Extract the credentials from the resolved config
            //    (This executes the chain: Env Vars -> Profile -> Web Identity -> IMDS)
            let credentials_provider = sdk_config
                .credentials_provider()
                .ok_or(SerializationError::NoCredentialsProvider)?;
            let credentials =
                credentials_provider
                    .provide_credentials()
                    .await
                    .map_err(|source| SerializationError::Credentials {
                        source: Box::new(source),
                    })?;

            // 3. Initialize the builder using the resolved credentials
            let mut builder = AmazonS3Builder::new()
                .with_bucket_name(bucket)
                .with_region(
                    sdk_config
                        .region()
                        .map(|r| r.as_ref())
                        .unwrap_or("us-west-2"),
                )
                .with_access_key_id(credentials.access_key_id())
                .with_secret_access_key(credentials.secret_access_key());

            // 4. Important: Attach the session token if it exists (Critical for MFA/SSO)
            if let Some(token) = credentials.session_token() {
                builder = builder.with_token(token);
            }

            // AWS_ENDPOINT_URL: MinIO, R2 and the like, with the bucket in the path.
            if let Some(endpoint) = sdk_config.endpoint_url() {
                builder = builder
                    .with_endpoint(endpoint)
                    .with_virtual_hosted_style_request(false)
                    .with_allow_http(endpoint.starts_with("http://"));
            }

            Ok(Arc::new(builder.build()?))
        }

        #[cfg(feature = "gcp")]
        "gs" => {
            use object_store::gcp::GoogleCloudStorageBuilder;

            let bucket = url
                .host_str()
                .ok_or_else(|| SerializationError::MissingBucket {
                    url: url.to_string(),
                })?;

            Ok(Arc::new(
                GoogleCloudStorageBuilder::from_env()
                    .with_bucket_name(bucket)
                    .build()?,
            ))
        }

        #[cfg(feature = "azure")]
        "az" | "azure" => {
            use object_store::azure::MicrosoftAzureBuilder;

            let container = url
                .host_str()
                .ok_or_else(|| SerializationError::MissingBucket {
                    url: url.to_string(),
                })?;

            Ok(Arc::new(
                MicrosoftAzureBuilder::from_env()
                    .with_container_name(container)
                    .build()?,
            ))
        }

        scheme => Err(SerializationError::UnsupportedScheme {
            scheme: scheme.to_string(),
        }),
    }
}

#[cfg(test)]
mod s3_layer0_tests {
    use super::*;
    use tempfile::TempDir;

    fn local_provider() -> (TempDir, StorageProvider) {
        let dir = TempDir::new().unwrap();
        let loc = StorageLocation::from_path(dir.path());
        let p = StorageProvider::new(loc).unwrap();
        (dir, p)
    }

    #[test]
    fn head_reports_size_for_existing_file() {
        let (_dir, p) = local_provider();
        p.write_bytes("a.bin", vec![1u8; 17]).unwrap();
        let meta = p.head("a.bin").unwrap();
        assert_eq!(meta.size, 17u64);
    }

    #[test]
    fn head_errors_for_missing_file() {
        let (_dir, p) = local_provider();
        assert!(p.head("missing.bin").is_err());
    }

    #[test]
    fn exists_returns_true_for_existing_file() {
        let (_dir, p) = local_provider();
        p.write_bytes("a.bin", vec![1u8; 3]).unwrap();
        assert!(p.exists("a.bin").unwrap());
    }

    #[test]
    fn exists_returns_false_for_missing_file() {
        let (_dir, p) = local_provider();
        assert!(!p.exists("missing.bin").unwrap());
    }

    #[test]
    fn get_bytes_roundtrips() {
        let (_dir, p) = local_provider();
        let payload = b"hello world".to_vec();
        p.write_bytes("a.bin", payload.clone()).unwrap();
        let out = p.get_bytes("a.bin").unwrap();
        assert_eq!(out.as_ref(), payload.as_slice());
    }

    #[test]
    fn range_get_returns_exact_slice() {
        let (_dir, p) = local_provider();
        let payload: Vec<u8> = (0..100u8).collect();
        p.write_bytes("a.bin", payload.clone()).unwrap();
        let slice = p.range_get("a.bin", 10..50).unwrap();
        assert_eq!(slice.as_ref(), &payload[10..50]);
    }

    #[test]
    fn range_get_errors_on_out_of_bounds() {
        let (_dir, p) = local_provider();
        p.write_bytes("a.bin", vec![0u8; 10]).unwrap();
        let error = p.range_get("a.bin", 0..100).unwrap_err();
        let SerializationError::ShortRead {
            key,
            bytes_expected,
            bytes_read,
        } = error
        else {
            panic!("expected ShortRead, got {error}");
        };
        assert_eq!(key, "a.bin");
        assert_eq!(bytes_expected, 100);
        assert_eq!(bytes_read, 10);
    }

    #[test]
    fn list_capped_returns_all_below_cap() {
        let (_dir, p) = local_provider();
        p.write_bytes("sample.d/analysis.tdf", vec![0u8; 3])
            .unwrap();
        p.write_bytes("sample.d/analysis.tdf_bin", vec![0u8; 3])
            .unwrap();
        let list = p.list_capped("sample.d", 10).unwrap();
        assert_eq!(list.len(), 2);
        let names: Vec<String> = list.iter().map(|m| m.location.to_string()).collect();
        assert!(names.iter().any(|n| n.ends_with("/analysis.tdf")));
        assert!(names.iter().any(|n| n.ends_with("/analysis.tdf_bin")));
    }

    #[test]
    fn list_capped_errors_on_cap_exceeded() {
        let (_dir, p) = local_provider();
        for i in 0..5 {
            p.write_bytes(&format!("many/f{i}.bin"), vec![0u8; 1])
                .unwrap();
        }
        let err = p.list_capped("many", 3).unwrap_err();
        assert!(matches!(
            err,
            SerializationError::PrefixCapExceeded { cap: 3, .. }
        ));
    }

    #[test]
    fn get_to_file_copies_object_to_local_path() {
        let (_dir, p) = local_provider();
        p.write_bytes("a.bin", vec![7u8; 100]).unwrap();
        let out_dir = TempDir::new().unwrap();
        let dst = out_dir.path().join("a_copy.bin");
        let bar = indicatif::ProgressBar::hidden();
        p.get_to_file("a.bin", &dst, &bar).unwrap();
        let got = std::fs::read(&dst).unwrap();
        assert_eq!(got, vec![7u8; 100]);
    }

    #[test]
    fn write_bytes_uses_multipart_for_large_buffers() {
        // Local filesystem doesn't care; exercise the path.
        let (_dir, p) = local_provider();
        let big = vec![9u8; 16 * 1024 * 1024];
        p.write_bytes("big.bin", big.clone()).unwrap();
        let got = p.get_bytes("big.bin").unwrap();
        assert_eq!(got.as_ref(), big.as_slice());
    }

    /// Keys are taken as written: a name with characters a URL escapes is the
    /// same file on disk, not its escaped spelling.
    #[test]
    fn key_with_url_reserved_characters_is_the_literal_file_name() {
        let (dir, p) = local_provider();
        let name = "hela lib #1 [a] 100%.bin";
        std::fs::write(dir.path().join(name), [7u8; 5]).unwrap();
        assert_eq!(p.head(name).unwrap().size, 5u64);
        assert_eq!(p.range_get(name, 1..3).unwrap().as_ref(), &[7u8, 7]);
        p.write_bytes("out #2.bin", vec![1u8; 3]).unwrap();
        assert!(dir.path().join("out #2.bin").is_file());
    }

    /// A URL prefix arrives percent-encoded (`Url::path`) and is decoded once;
    /// the key is not decoded.
    #[test]
    fn url_prefix_is_decoded_and_key_is_not() {
        let dir = TempDir::new().unwrap();
        let sub = dir.path().join("my dir");
        std::fs::create_dir(&sub).unwrap();
        std::fs::write(sub.join("lib #1 %41.bin"), [3u8; 4]).unwrap();
        // What `StorageProvider::new` builds for `s3://bucket/my%20dir`, with a
        // local store standing in for the bucket.
        let p = StorageProvider {
            store: Arc::new(LocalFileSystem::new_with_prefix(dir.path()).unwrap()),
            is_local: false,
            prefix: "my%20dir".to_string(),
            metrics: None,
        };
        assert_eq!(p.head("lib #1 %41.bin").unwrap().size, 4u64);
    }

    /// Keys that cannot name an object fail with the reason, before any I/O.
    #[test]
    fn invalid_keys_say_why() {
        let (dir, p) = local_provider();
        std::fs::write(dir.path().join("lib#1"), [0u8; 2]).unwrap();
        let error = p.head("lib#1").unwrap_err();
        let SerializationError::InvalidKey {
            key,
            reason: InvalidKeyReason::StagingSuffix { name },
        } = &error
        else {
            panic!("expected a staging-suffix InvalidKey, got {error}");
        };
        assert_eq!(key, "lib#1");
        assert_eq!(name, "lib#1");
        assert!(
            error
                .to_string()
                .contains("reserves for its temporary files"),
            "{error}"
        );
        let cases = [
            ("a//b.bin", "EmptySegment"),
            ("a/../b.bin", "DotSegment"),
            ("a/./b.bin", "DotSegment"),
            ("a/b\u{7}.bin", "ControlCharacter"),
        ];
        for (key, expected) in cases {
            let error = p.head(key).unwrap_err();
            let SerializationError::InvalidKey { reason, .. } = &error else {
                panic!("expected InvalidKey for {key:?}, got {error}");
            };
            let got = match reason {
                InvalidKeyReason::EmptySegment => "EmptySegment",
                InvalidKeyReason::DotSegment => "DotSegment",
                InvalidKeyReason::ControlCharacter => "ControlCharacter",
                InvalidKeyReason::StagingSuffix { .. } => "StagingSuffix",
                InvalidKeyReason::InvalidPrefix { .. } => "InvalidPrefix",
            };
            assert_eq!(got, expected, "{key:?}: {error}");
        }
        // `#` before a non-digit suffix is a normal name.
        std::fs::write(dir.path().join("lib#1a"), [0u8; 2]).unwrap();
        assert_eq!(p.head("lib#1a").unwrap().size, 2u64);
    }

    /// A missing key spelled with percent-escapes carries the decoded name,
    /// and `exists` still reads it as absent.
    #[test]
    fn missing_escaped_key_suggests_the_decoded_name() {
        let (dir, p) = local_provider();
        std::fs::write(dir.path().join("hela lib.bin"), [0u8; 2]).unwrap();
        let error = p.head("hela%20lib.bin").unwrap_err();
        let SerializationError::KeyNotFound {
            key, decoded_key, ..
        } = &error
        else {
            panic!("expected KeyNotFound, got {error}");
        };
        assert_eq!(key, "hela%20lib.bin");
        assert_eq!(decoded_key.as_deref(), Some("hela lib.bin"));
        assert!(error.to_string().contains("pass that name"), "{error}");
        assert!(!p.exists("hela%20lib.bin").unwrap());
        let error = p.read_bytes("hela%20lib.bin").unwrap_err();
        let SerializationError::KeyNotFound { decoded_key, .. } = &error else {
            panic!("expected KeyNotFound, got {error}");
        };
        assert_eq!(decoded_key.as_deref(), Some("hela lib.bin"));
        let error = p.head("absent.bin").unwrap_err();
        let SerializationError::KeyNotFound { decoded_key, .. } = &error else {
            panic!("expected KeyNotFound, got {error}");
        };
        assert_eq!(decoded_key.as_deref(), None);
    }

    /// `read_bytes` classifies by error type, not message: a missing key whose
    /// name holds a permission word is still not found.
    #[test]
    fn read_bytes_missing_key_is_not_found_whatever_its_name() {
        let (_dir, p) = local_provider();
        for key in ["Forbidden status: 403.bin", "Access%20Denied.bin"] {
            let error = p.read_bytes(key).unwrap_err();
            assert!(error.is_not_found(), "{error}");
            assert!(!error.is_access_denied(), "{error}");
        }
    }

    /// Access denial is read from object_store's typed variants (S3 maps HTTP
    /// 403 to `PermissionDenied` and 401 to `Unauthenticated`), never from a
    /// message: a `Generic` error whose text reads like a denial is not one.
    #[test]
    fn access_denied_is_classified_by_variant() {
        let source = || -> Box<dyn std::error::Error + Send + Sync> { "boom".into() };
        let denied = SerializationError::ObjectStore(object_store::Error::PermissionDenied {
            path: "bucket/metadata.json".to_string(),
            source: source(),
        });
        assert!(denied.is_access_denied());
        assert!(!denied.is_not_found());
        let unauthenticated =
            SerializationError::ObjectStore(object_store::Error::Unauthenticated {
                path: "bucket/metadata.json".to_string(),
                source: source(),
            });
        assert!(unauthenticated.is_access_denied());
        let generic = SerializationError::ObjectStore(object_store::Error::Generic {
            store: "S3",
            source: "Access Denied, status: 403, ExpiredToken".into(),
        });
        assert!(!generic.is_access_denied());
        assert!(!generic.is_not_found());
        let missing = SerializationError::KeyNotFound {
            key: "metadata.json".to_string(),
            decoded_key: None,
            source: Box::new(object_store::Error::NotFound {
                path: "bucket/metadata.json".to_string(),
                source: source(),
            }),
        };
        assert!(missing.is_not_found());
        assert!(!missing.is_access_denied());
        let io = SerializationError::Io(std::io::Error::from(std::io::ErrorKind::PermissionDenied));
        assert!(!io.is_access_denied());
        assert!(std::error::Error::source(&denied).is_some());
    }
}
