//! Reads a Bruker run's stored m/z and mobility calibration.

use std::path::Path;

use rusqlite::{
    Connection,
    OpenFlags,
};
use timsrust_calibration::{
    CalibrationError,
    RunCalibration,
};

use crate::cycles::CycleError;

/// Why a Bruker run could not be indexed.
#[derive(Debug, thiserror::Error)]
pub enum TimstofReadError {
    #[error(transparent)]
    Cycles(#[from] CycleError),
    #[error("cannot use the run's calibration: {0}")]
    Calibration(#[from] CalibrationError),
}

/// Reads the calibration of the `.d` directory `run`, with the SQLite library
/// this workspace already builds.
pub fn read_calibration(run: impl AsRef<str>) -> Result<RunCalibration, CalibrationError> {
    let tdf = Path::new(run.as_ref()).join("analysis.tdf");
    let tdf = Connection::open_with_flags(&tdf, OpenFlags::SQLITE_OPEN_READ_ONLY)
        .map_err(|e| CalibrationError::Open(format!("{}: {e}", tdf.display())))?;
    RunCalibration::from_query(|sql, on_row| {
        let mut statement = tdf.prepare(sql)?;
        let mut rows = statement.query([])?;
        while let Some(row) = rows.next()? {
            on_row(&|column| row.get(column).ok());
        }
        Ok::<_, rusqlite::Error>(())
    })
}
