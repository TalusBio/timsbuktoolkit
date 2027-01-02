//! Benchmark index loading through each `tims_stage::resolve()` branch
//! without the full search pipeline.
//!
//! Reads one URI from the `LOAD_BENCH_URI` env var. Resolves, stages (if
//! needed), loads/builds the index, prints explicit timings for each
//! phase, and exits. No scoring, no output writes.
//!
//! Use this to measure:
//! - S3 tar staging time vs prefix staging time vs local-idx load vs
//!   remote-idx load.
//! - Per-phase breakdown (resolve probe, then stage + build/load).
//!
//! Build + run:
//!   cargo build --release --features aws -p timsseek_cli --example load_bench
//!   LOAD_BENCH_URI='s3://bkt/sample.d.tar' \
//!     ./target/release/examples/load_bench
//!
//! Env:
//!   LOAD_BENCH_URI (required) -- URI of the raw input to resolve+load.
//!   RUST_LOG (optional)       -- default "info,tims_stage=info,timscentroid=info".

use std::time::Instant;

use tims_stage::{
    Location,
    PerRunTempdir,
    RawSource,
    Resolved,
    StagingConfig,
};
use timscentroid::{
    IndexedTimstofPeaks,
    IndexingCentroidingConfig,
    StorageLocation,
};
use tracing::info;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let filter = std::env::var("RUST_LOG")
        .unwrap_or_else(|_| "info,tims_stage=info,timscentroid=info".to_string());
    tracing_subscriber::fmt()
        .with_env_filter(filter)
        .with_target(true)
        .with_writer(std::io::stderr)
        .init();

    let input: Location = std::env::var("LOAD_BENCH_URI")
        .map_err(|_| "LOAD_BENCH_URI env var required")?
        .parse()?;

    info!(%input, "load_bench start");
    let t_total = Instant::now();

    // Phase 1: resolve (pure + one HEAD for sidecar on non-.idx inputs).
    let t = Instant::now();
    let resolved = tims_stage::resolve(&input)?;
    let resolve_ms = t.elapsed().as_millis();
    info!(
        elapsed_ms = resolve_ms,
        kind = kind_of(&resolved),
        "resolve done"
    );

    // Phase 2 + 3: load directly (idx) or build via the unified raw core.
    let cfg = IndexingCentroidingConfig::default();
    match resolved {
        Resolved::Idx { loc } => {
            let t = Instant::now();
            let _idx = IndexedTimstofPeaks::load_from_storage(loc)?;
            info!(
                elapsed_ms = t.elapsed().as_millis(),
                "load_from_storage done"
            );
        }
        Resolved::Raw(input) => {
            let backend = PerRunTempdir::new(StagingConfig::default())?;
            let t = Instant::now();
            let raw = input.read(&backend, &cfg)?;
            info!(
                elapsed_ms = t.elapsed().as_millis(),
                reader = raw.reader_name,
                "stage + read done"
            );
        }
    };

    info!(total_ms = t_total.elapsed().as_millis(), "load_bench end");
    Ok(())
}

fn kind_of(r: &Resolved) -> &'static str {
    match r {
        Resolved::Idx { .. } => "Idx",
        Resolved::Raw(input) => match input.source() {
            RawSource::Local { .. } => "Raw(Local)",
            RawSource::Remote { .. } => "Raw(Remote)",
            RawSource::LocalTar { .. } => "Tar(Local)",
            RawSource::RemoteTar { .. } => "Tar(Remote)",
        },
    }
}

// Silence unused import if StorageLocation is re-exported only when feature is on.
#[allow(dead_code)]
fn _unused(_: Option<StorageLocation>) {}
