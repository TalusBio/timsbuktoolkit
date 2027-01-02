//! S3-aware input resolution and staging for TimsTOF pipelines.
//!
//! This crate implements Layers 1 (resolution) and 2 (staging policy) of the
//! design at `docs/superpowers/specs/2026-04-21-s3-staging-design.md`. Layer 0
//! primitives live in `timscentroid::storage`. Layer 3 orchestration lives in
//! `timsquery`.

pub mod backend;
pub(crate) mod common;
pub mod download;
pub mod error;
pub mod load;
pub mod location;
pub mod named_run;
pub mod probe;
pub mod resolve;
pub mod source;
pub mod tar;
pub mod upload;

pub use backend::{
    PerRunTempdir,
    StagingBackend,
    StagingConfig,
};
pub use download::download_to_file;
pub use error::StageError;
pub use load::{
    LoadRawError,
    RawInput,
    RawRead,
    load_raw,
};
pub use location::{
    LocalPath,
    Location,
    LocationError,
    RemoteUri,
};
pub use named_run::{
    NamedRun,
    NamedRunError,
};
pub use probe::ProbeError;
pub use resolve::{
    Resolved,
    resolve,
    sidecar_of,
};
pub use source::{
    RawSource,
    StagedBundle,
    stage,
};
pub use upload::{
    DEFAULT_UPLOAD_CAP,
    upload_file,
    upload_file_with_cap,
};
