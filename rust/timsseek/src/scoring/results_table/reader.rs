use std::path::Path;

use arrow::array::{
    Array,
    BooleanArray,
    Float32Array,
    StringArray,
    UInt8Array,
};
use thiserror::Error;

use super::{
    AnalyteText,
    RESULTS_FORMAT_VERSION,
    metadata,
};
use crate::scoring::blocks::identity::Identity;
use crate::scoring::blocks::result_meta::ResultMeta;
use crate::scoring::blocks::rt::Rt;
use crate::scoring::run_plan::ResultMode;
use crate::utils::parquet_table::{
    TableReadError,
    TableReader,
};

#[derive(Debug, Error)]
pub enum ResultsReadError {
    #[error(transparent)]
    Table(#[from] TableReadError),
    #[error("it was searched without decoys, so it has no q-values")]
    NoQvalues,
    #[error("its metadata has no {key:?}; another version may have written the file")]
    MissingMetadata { key: &'static str },
    #[error(
        "it has format {found}, and this timsseek reads {RESULTS_FORMAT_VERSION}; search the file again"
    )]
    Format { found: String },
}

/// What a search found for one precursor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResultRow<'a> {
    /// `None` when the library had none, or one it could not resolve.
    pub sequence: Option<&'a str>,
    pub charge: u8,
    pub is_target: bool,
    /// The discriminant score, higher is better.
    pub score: f32,
    pub qvalue: f32,
    /// The observed apex on the library's axis; `None` in a run without an RT
    /// curve.
    pub library_rt: Option<f32>,
}

/// The results of a search that had decoys.
pub struct ResultsReader {
    table: TableReader,
    library_rt_axis: String,
}

impl ResultsReader {
    /// # Errors
    /// If the file is no such table.
    pub fn open(path: &Path) -> Result<Self, ResultsReadError> {
        let table = TableReader::open(path)?;
        let value = |key| {
            let value = table.metadata(key);
            value.ok_or(ResultsReadError::MissingMetadata { key })
        };
        let format = value(metadata::FORMAT_VERSION)?;
        if format != RESULTS_FORMAT_VERSION.to_string() {
            return Err(ResultsReadError::Format {
                found: format.to_owned(),
            });
        }
        if value(metadata::RESULT_MODE)? != ResultMode::Rescored.as_str() {
            return Err(ResultsReadError::NoQvalues);
        }
        let library_rt_axis = value(metadata::LIBRARY_RT_AXIS)?.to_owned();
        Ok(Self {
            table,
            library_rt_axis,
        })
    }

    /// The retention time axis of the library that was searched, as JSON.
    pub fn library_rt_axis(&self) -> &str {
        &self.library_rt_axis
    }

    /// Rows are read in batches: a results table can exceed the memory.
    ///
    /// # Errors
    /// If a column is missing or a part of the file is unreadable.
    pub fn for_each(self, mut visit: impl FnMut(ResultRow<'_>)) -> Result<(), ResultsReadError> {
        let sequence = AnalyteText::COLUMNS.sequence;
        let charge = Identity::COLUMNS.precursor_charge;
        let is_target = Identity::COLUMNS.is_target;
        let score = ResultMeta::COLUMNS.discriminant_score;
        let qvalue = ResultMeta::COLUMNS.qvalue;
        let library_rt = Rt::COLUMNS.obs_library_rt;
        let columns = [sequence, charge, is_target, score, qvalue, library_rt];
        self.table.for_each_batch(&columns, |batch| {
            let sequence = batch.get::<StringArray>(sequence)?;
            let charge = batch.get::<UInt8Array>(charge)?;
            let is_target = batch.get::<BooleanArray>(is_target)?;
            let score = batch.get::<Float32Array>(score)?;
            let qvalue = batch.get::<Float32Array>(qvalue)?;
            let library_rt = batch.get::<Float32Array>(library_rt)?;
            for row in 0..batch.n_rows() {
                visit(ResultRow {
                    sequence: sequence.is_valid(row).then(|| sequence.value(row)),
                    charge: charge.value(row),
                    is_target: is_target.value(row),
                    score: score.value(row),
                    qvalue: qvalue.value(row),
                    library_rt: Some(library_rt.value(row)).filter(|rt| rt.is_finite()),
                });
            }
            Ok(())
        })
    }
}
