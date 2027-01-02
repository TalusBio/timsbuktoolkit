//! Stream a [`Location`] to a local file.
//!
//! For files that may exceed RAM (speclib parquet, large FASTAs), this is the
//! right primitive -- it streams via `StorageProvider::get_to_file` for remote
//! and is a plain file copy for local. It does
//! not buffer the whole payload in memory, so no size cap is imposed.

use crate::common::transport_err;
use crate::error::StageError;
use crate::location::Location;
use std::path::Path;
use timscentroid::StorageProvider;

pub fn download_to_file(from: &Location, dst: &Path) -> Result<(), StageError> {
    if let Some(parent) = dst.parent() {
        std::fs::create_dir_all(parent).map_err(StageError::Io)?;
    }
    match from {
        Location::Local(path) => {
            std::fs::copy(path, dst).map_err(StageError::Io)?;
        }
        Location::Remote(uri) => {
            let (store, key) = from.in_store()?;
            let bar = indicatif::ProgressBar::hidden();
            StorageProvider::open(store)
                .and_then(|store| store.get_to_file(&key, dst, &bar))
                .map_err(transport_err(uri.as_str()))?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::TempDir;

    #[test]
    fn copies_local() {
        let dir = TempDir::new().unwrap();
        let src = dir.path().join("src.bin");
        let dst = dir.path().join("nested/dst.bin");
        std::fs::write(&src, b"payload").unwrap();
        download_to_file(&Location::Local(src), &dst).unwrap();
        assert_eq!(std::fs::read(&dst).unwrap(), b"payload");
    }
}
