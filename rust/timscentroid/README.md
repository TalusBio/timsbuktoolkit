# timscentroid

Build an in-memory peak index and reuse it across queries. A saved `.idx`
directory contains metadata and Parquet peak columns. Opening the index
reads all peak columns, including when the cache lives in object storage.

## Local indexes

```rust
use timscentroid::{IndexedTimstofPeaks, IndexingCentroidingConfig, StorageLocation, TimsTofPath};
use timscentroid::utils::{TupleRange, OptionallyRestricted::Unrestricted};

let file = TimsTofPath::new("experiment.d")?;
let (index, _) = IndexedTimstofPeaks::from_timstof_file(&file, IndexingCentroidingConfig::default())?;
index.save_to_directory("experiment.d.idx")?;
drop(index);

let location = StorageLocation::from_path("experiment.d.idx");
let index = IndexedTimstofPeaks::load_from_storage(location)?;
let mz = TupleRange::try_new(400.0, 500.0)?;
for peak in index.query_peaks_ms1(mz, Unrestricted, Unrestricted) {
    println!("{} {}", peak.mz, peak.intensity);
}
```

To inspect the fragmented m/z range without loading the peak columns, use
`IndexedTimstofPeaks::read_fragmented_range(location)`.

## Cloud indexes

Enable `aws` for S3, `gcp` for Google Cloud Storage or `azure` for Azure
Blob Storage. For example, with an index in memory and the AWS feature enabled,

```rust
let url = "s3://my-bucket/experiment.d.idx";
index.save_to_url(url)?;
let loaded = IndexedTimstofPeaks::load_from_storage(StorageLocation::from_url(url)?)?;
```

In async code use `save_to_storage_async` and `load_from_storage_async`.
The sync and async APIs share a cache format.

## Migration

Replace `LazyIndexedTimstofPeaks` with `IndexedTimstofPeaks`. Existing
indexes need no conversion. In `timsquery`, `load_index_auto` returns
`(IndexedTimstofPeaks, IndexSource)` directly. Remove `prefer_lazy` and
`into_eager()` from callers.

### Authentication

Cloud storage uses default credential chains:

**AWS S3:**
```bash
# Option 1: AWS credentials file
cat ~/.aws/credentials
#[default]
#aws_access_key_id = YOUR_KEY
#aws_secret_access_key = YOUR_SECRET

# Option 2: Environment variables
export AWS_ACCESS_KEY_ID=YOUR_KEY
export AWS_SECRET_ACCESS_KEY=YOUR_SECRET

# Option 3: IAM role (when running on EC2)
```

**Google Cloud Storage:**
```bash
# Option 1: Service account key
export GOOGLE_APPLICATION_CREDENTIALS=/path/to/service-account-key.json

# Option 2: gcloud auth
gcloud auth application-default login
```

**Azure Blob Storage:**
```bash
# Option 1: Connection string
export AZURE_STORAGE_CONNECTION_STRING="DefaultEndpointsProtocol=https;..."

# Option 2: Account key
export AZURE_STORAGE_ACCOUNT=myaccount
export AZURE_STORAGE_KEY=mykey
```

## Configuration

### Serialization Settings

Control parquet file characteristics:

```rust
use timscentroid::serialization::SerializationConfig;
use parquet::basic::{Compression, ZstdLevel};

let config = SerializationConfig {
    row_group_size: 100_000,  // Peaks per row group
    compression: Compression::ZSTD(ZstdLevel::try_new(3)?),
    ..Default::default()
};

index.save_to_directory_with_config("./indexed_peaks", config)?;
```

### Centroiding Settings

```rust
use timscentroid::{CentroidingConfig, IndexingCentroidingConfig};
use timscentroid::centroiding::WindowCap;

// MS1 and MS2 are centroided independently. Override per level:
let config = IndexingCentroidingConfig {
    ms1: CentroidingConfig { im_pct_tol: 2.0, ..Default::default() },
    ms2: CentroidingConfig {
        im_pct_tol: 3.0,
        max_peaks: 50_000,
        early_stop_iterations: 0, // disable early-stop
        // 500 most intense centroids per 50 Da per frame.
        window_cap: Some(WindowCap { max_peaks: 500, window_da: 50.0 }),
        ..Default::default()
    },
};

let (index, _) = IndexedTimstofPeaks::from_timstof_file(&file, config)?;
```

## Working with S3-Compatible Services

Digital Ocean Spaces, MinIO, Wasabi, and other S3-compatible services work via environment variables:

```bash
# Set the custom endpoint
export AWS_ENDPOINT_URL="https://nyc3.digitaloceanspaces.com"
export AWS_ACCESS_KEY_ID="your-spaces-key"
export AWS_SECRET_ACCESS_KEY="your-spaces-secret"
export AWS_REGION="nyc3"
```

```rust
// Use s3:// URL - will connect to custom endpoint
let location = StorageLocation::from_url("s3://my-space/data/")?;
let index = IndexedTimstofPeaks::load_from_storage(location)?;
```

## Troubleshooting

### "Unsupported URL scheme" Error

Enable the appropriate feature flag in `Cargo.toml`:

```toml
timscentroid = { version = "0.36", features = ["aws"] }
```

### Authentication Errors

Verify credentials are configured:

```bash
# AWS
aws s3 ls s3://my-bucket/

# GCP
gcloud auth application-default login

# Azure
az storage blob list --account-name myaccount --container-name mycontainer
```

### Slow Cloud Performance

- Ensure you're in the same region as your data
- Check row group size configuration
- Monitor cloud provider logs for rate limiting
- Consider using a cloud VM near your data
