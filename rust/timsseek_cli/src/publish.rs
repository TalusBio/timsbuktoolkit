//! An output folder that gets its files once all of them are finished.

use std::path::{
    Path,
    PathBuf,
};

use chrono::{
    Local,
    NaiveDateTime,
};
use tims_stage::{
    Location,
    StageError,
    StagingBackend,
};

use crate::errors::CliError;
use crate::output_sink::upload;

/// The name of a folder with unfinished files: the time the run started.
const PARTIAL: &str = "timsseek-merge-%Y%m%dT%H%M%S.partial";

/// A new folder in `folder` to write its files in. An interrupted run leaves its
/// own there, and the next one clears it.
fn partial_folder(folder: &Path) -> std::io::Result<tempfile::TempDir> {
    std::fs::create_dir_all(folder)?;
    for entry in std::fs::read_dir(folder)? {
        let entry = entry?;
        let name = entry.file_name();
        let is_partial = NaiveDateTime::parse_from_str(&name.to_string_lossy(), PARTIAL).is_ok();
        if is_partial && entry.file_type()?.is_dir() {
            std::fs::remove_dir_all(entry.path())?;
        }
    }
    tempfile::Builder::new()
        .prefix(&Local::now().format(PARTIAL).to_string())
        .rand_bytes(0)
        .tempdir_in(folder)
}

/// Files for one folder, local or remote, kept aside until they are published.
/// Dropped before that, they are deleted and the folder is as it was.
pub(crate) struct StagedFolder {
    destination: Location,
    staging: tempfile::TempDir,
}

impl StagedFolder {
    /// # Errors
    /// A folder that cannot be created or cleared.
    pub(crate) fn new(
        destination: &Location,
        backend: &dyn StagingBackend,
    ) -> Result<Self, CliError> {
        let staging = match destination {
            Location::Local(folder) => partial_folder(folder).map_err(StageError::Io),
            Location::Remote(_) => backend.new_run_tempdir(),
        };
        Ok(Self {
            staging: staging.map_err(|error| io_error(destination, &error))?,
            destination: destination.clone(),
        })
    }

    /// Where to write the file that is published as `name`.
    pub(crate) fn path(&self, name: &str) -> PathBuf {
        self.staging.path().join(name)
    }

    /// Put `names` in the folder, in order. With `overwrite`, the last one is
    /// taken away first, so while it is there the others belong to it. Only
    /// `optional` may be missing from this run; an earlier one goes all the same.
    ///
    /// # Errors
    /// A file that cannot be moved, uploaded or removed.
    pub(crate) fn publish(
        self,
        names: &[&str],
        optional: &str,
        overwrite: bool,
    ) -> Result<(), CliError> {
        let remove = |file: &Location| file.remove().map_err(|error| io_error(file, &error));
        if overwrite && let Some(last) = names.last() {
            remove(&self.destination.join(last))?;
        }
        for &name in names {
            let staged = self.path(name);
            let file = self.destination.join(name);
            if name == optional && !staged.exists() {
                if overwrite {
                    remove(&file)?;
                }
                continue;
            }
            match &file {
                Location::Local(path) => std::fs::rename(&staged, path)
                    .map_err(|error| io_error(&file, &error.into()))?,
                Location::Remote(_) => upload(&staged, &file)?,
            }
        }
        Ok(())
    }
}

fn io_error(location: &Location, error: &StageError) -> CliError {
    CliError::Io {
        message: error.to_string(),
        path: Some(location.to_string()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::StagingConfig;

    fn staged(folder: &Path) -> Result<StagedFolder, CliError> {
        let backend = StagingConfig::default().backend().unwrap();
        StagedFolder::new(&Location::Local(folder.into()), &backend)
    }

    #[test]
    fn only_what_an_interrupted_run_left_is_cleared_by_the_next() {
        let dir = tempfile::tempdir().unwrap();
        let left = dir.path().join("timsseek-merge-20270101T120000.partial");
        let other = dir.path().join("timsseek-merge-backup.partial");
        for folder in [&left, &other] {
            std::fs::create_dir(folder).unwrap();
            std::fs::write(folder.join("library"), "").unwrap();
        }
        let next = staged(dir.path()).unwrap();
        assert!(!left.exists());
        drop(next);
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
        assert!(other.join("library").exists());
    }

    #[test]
    fn a_required_file_that_is_gone_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let new = staged(dir.path()).unwrap();
        std::fs::write(new.path("summary"), "new").unwrap();
        assert!(
            new.publish(&["table", "summary"], "library", false)
                .is_err()
        );
        assert!(!dir.path().join("summary").exists());
    }

    #[test]
    fn a_file_the_new_run_does_not_have_goes_with_the_old_ones() {
        let dir = tempfile::tempdir().unwrap();
        let names = ["table", "library", "summary"];
        for name in names {
            std::fs::write(dir.path().join(name), "old").unwrap();
        }
        let new = staged(dir.path()).unwrap();
        for name in ["table", "summary"] {
            std::fs::write(new.path(name), "new").unwrap();
        }
        new.publish(&names, "library", true).unwrap();
        let read = |name| std::fs::read_to_string(dir.path().join(name)).ok();
        assert_eq!(
            names.map(read),
            [Some("new".into()), None, Some("new".into())]
        );
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 2);
    }
}
