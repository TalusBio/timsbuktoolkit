//! Where a run's artifacts land.
//!
//! A destination is either a local directory or a remote bucket prefix, and the
//! rest of the run should not have to care which: it writes into a working
//! directory and asks the sink to finalize. Remote destinations write into a
//! tempdir and upload; local ones write in place.

use tims_stage::{
    Location,
    StagingBackend,
};

use crate::errors;

/// The tempdir is owned by the `Remote` variant so it outlives the uploads and
/// so a local destination has no tempdir to accidentally consult.
enum Destination {
    Local(std::path::PathBuf),
    Remote {
        folder: Location,
        tempdir: tempfile::TempDir,
    },
}

/// Local-vs-remote output routing: a remote destination (s3://, gs://, az://)
/// writes into a tempdir and uploads per-sample; a local one writes directly.
pub(crate) struct OutputSink {
    dest: Destination,
}

impl OutputSink {
    pub(crate) fn new(
        destination: &Location,
        backend: &dyn StagingBackend,
    ) -> Result<Self, errors::CliError> {
        let dest = match destination {
            Location::Remote(_) => Destination::Remote {
                folder: destination.clone(),
                tempdir: backend
                    .new_run_tempdir()
                    .map_err(|e| errors::CliError::Io {
                        message: format!("output tempdir: {e}"),
                        path: None,
                    })?,
            },
            Location::Local(folder) => {
                std::fs::create_dir_all(folder).map_err(|e| errors::CliError::Io {
                    message: format!("create output dir: {e}"),
                    path: Some(destination.to_string()),
                })?;
                Destination::Local(folder.clone())
            }
        };
        Ok(Self { dest })
    }

    pub(crate) fn sample_dir(&self, sample: &str) -> std::path::PathBuf {
        self.root().join(sample)
    }

    /// Where the run writes: the destination itself when it is local, the
    /// staging tempdir when it is remote.
    pub(crate) fn root(&self) -> &std::path::Path {
        match &self.dest {
            Destination::Local(dir) => dir,
            Destination::Remote { tempdir, .. } => tempdir.path(),
        }
    }

    /// Where an artifact *ends up*, not where it is written. Use for
    /// user-facing output so users don't see a tempdir that will be wiped.
    pub(crate) fn destination_of(&self, name: &str) -> Location {
        match &self.dest {
            Destination::Local(folder) => Location::Local(folder.join(name)),
            Destination::Remote { folder, .. } => folder.join(name),
        }
    }

    /// Remove whatever an earlier run left in a sample's directory, so fresh
    /// results are never mixed with older ones.
    ///
    /// Effectively a no-op for remote destinations: it clears the staging
    /// tempdir, which is empty. A remote artifact this run rewrites is
    /// overwritten on upload, but a stale one it does not rewrite survives.
    pub(crate) fn clear_existing(&self, sample: &str) -> Result<(), errors::CliError> {
        let dir = self.sample_dir(sample);
        for artifact in crate::artifacts::PER_SAMPLE_ARTIFACTS {
            let path = dir.join(artifact);
            if !path.exists() {
                continue;
            }
            std::fs::remove_file(&path).map_err(|e| errors::CliError::Io {
                message: format!("Failed to remove existing {artifact}: {e}"),
                path: Some(path.to_string_lossy().to_string()),
            })?;
        }
        Ok(())
    }

    /// Upload and remove a per-sample subdir after the sample has finished
    /// writing; no-op for local destinations, which wrote in place.
    pub(crate) fn finalize_sample(&self, sample: &str) -> Result<(), errors::CliError> {
        match &self.dest {
            Destination::Local(_) => Ok(()),
            Destination::Remote { .. } => {
                let local = self.sample_dir(sample);
                for entry in std::fs::read_dir(&local).map_err(|e| errors::CliError::Io {
                    message: format!("read sample dir: {e}"),
                    path: Some(local.to_string_lossy().to_string()),
                })? {
                    let entry = entry.map_err(|e| errors::CliError::Io {
                        message: format!("read dir entry: {e}"),
                        path: None,
                    })?;
                    let name = entry.file_name().to_string_lossy().to_string();
                    upload(&entry.path(), &self.destination_of(sample).join(&name))?;
                }
                std::fs::remove_dir_all(&local).map_err(|e| errors::CliError::Io {
                    message: format!("cleanup sample dir: {e}"),
                    path: Some(local.to_string_lossy().to_string()),
                })?;
                Ok(())
            }
        }
    }

    /// Upload the named run-level artifacts that exist in the working dir;
    /// no-op for local destinations.
    pub(crate) fn finalize_run(&self, files: &[&str]) -> Result<(), errors::CliError> {
        match &self.dest {
            Destination::Local(_) => Ok(()),
            Destination::Remote { .. } => {
                for name in files {
                    let local = self.root().join(name);
                    if !local.exists() {
                        continue;
                    }
                    upload(&local, &self.destination_of(name))?;
                }
                Ok(())
            }
        }
    }
}

/// Whether a file is there, locally or in a store.
pub(crate) fn exists(location: &Location) -> Result<bool, errors::CliError> {
    location.exists().map_err(|e| errors::CliError::Io {
        message: format!("existence probe: {e}"),
        path: Some(location.to_string()),
    })
}

pub(crate) fn upload(file: &std::path::Path, to: &Location) -> Result<(), errors::CliError> {
    tims_stage::upload_file(file, to).map_err(|e| errors::CliError::Io {
        message: format!("upload {to}: {e}"),
        path: None,
    })
}

#[cfg(test)]
mod destination_tests {
    use super::OutputSink;
    use crate::config::StagingConfig;

    #[test]
    fn a_remote_sink_reports_the_remote_uri_rather_than_its_tempdir() {
        let sink = OutputSink::new(
            &"s3://bkt/out/".parse().unwrap(),
            &StagingConfig::default().backend().unwrap(),
        )
        .unwrap();

        assert_eq!(sink.destination_of("run").to_string(), "s3://bkt/out/run");
        assert!(
            sink.root().is_dir() && !sink.root().starts_with("s3:"),
            "a remote run stages locally first: {:?}",
            sink.root()
        );
    }
}

#[cfg(test)]
mod cleanup_tests {
    use tims_stage::Location;

    use super::OutputSink;
    use crate::artifacts::FEATURE_STATS_TSV;
    use crate::config::StagingConfig;

    #[test]
    fn clearing_a_sample_removes_a_sidecar_this_run_would_not_have_written() {
        let dir = tempfile::tempdir().unwrap();
        let sink = OutputSink::new(
            &Location::Local(dir.path().into()),
            &StagingConfig::default().backend().unwrap(),
        )
        .unwrap();
        let sample_dir = sink.sample_dir("run");
        std::fs::create_dir_all(&sample_dir).unwrap();
        let sidecar = sample_dir.join(FEATURE_STATS_TSV);
        std::fs::write(&sidecar, "name\tmean\n").unwrap();

        sink.clear_existing("run").unwrap();

        assert!(
            !sidecar.exists(),
            "a stale sidecar next to fresh results reads as though it described them"
        );
    }
}
