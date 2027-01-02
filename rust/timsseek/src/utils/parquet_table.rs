//! Reading a Parquet file by typed columns, a batch at a time.

use std::collections::BTreeMap;
use std::fs::File;
use std::path::Path;

use arrow::array::Array;
use arrow::record_batch::RecordBatch;
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use thiserror::Error;

const BATCH_ROWS: usize = 8192;

#[derive(Debug, Error)]
pub enum TableReadError {
    #[error("the file cannot be opened")]
    Open(#[source] std::io::Error),
    #[error("the file is not readable Parquet")]
    Parquet(#[from] parquet::errors::ParquetError),
    #[error("a batch of rows is not readable")]
    Batch(#[from] arrow::error::ArrowError),
    #[error("there is no column {column:?}; another version may have written the file")]
    MissingColumn { column: &'static str },
    #[error("column {column:?} is {found}; another version may have written the file")]
    ColumnType {
        column: &'static str,
        found: arrow::datatypes::DataType,
    },
}

/// An open file, of which nothing but the footer is read yet.
pub struct TableReader {
    builder: ParquetRecordBatchReaderBuilder<File>,
    metadata: BTreeMap<String, String>,
}

/// Some rows of a table.
pub struct Columns(RecordBatch);

impl TableReader {
    /// # Errors
    /// If the file does not open as Parquet.
    pub fn open(path: &Path) -> Result<Self, TableReadError> {
        let file = File::open(path).map_err(TableReadError::Open)?;
        let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        let pairs = builder.metadata().file_metadata().key_value_metadata();
        let metadata = pairs
            .into_iter()
            .flatten()
            .filter_map(|pair| Some((pair.key.clone(), pair.value.clone()?)))
            .collect();
        Ok(Self { builder, metadata })
    }

    pub fn metadata(&self, key: &str) -> Option<&str> {
        self.metadata.get(key).map(String::as_str)
    }

    /// Hand every batch to `visit`, with only `columns` read.
    ///
    /// # Errors
    /// If a column is missing or a batch unreadable, or what `visit` returns.
    pub fn for_each_batch<E: From<TableReadError>>(
        self,
        columns: &[&'static str],
        mut visit: impl FnMut(&Columns) -> Result<(), E>,
    ) -> Result<(), E> {
        for &column in columns {
            if self.builder.schema().field_with_name(column).is_err() {
                return Err(TableReadError::MissingColumn { column }.into());
            }
        }
        let mask = ProjectionMask::columns(self.builder.parquet_schema(), columns.iter().copied());
        let batches = self
            .builder
            .with_projection(mask)
            .with_batch_size(BATCH_ROWS)
            .build()
            .map_err(TableReadError::from)?;
        for batch in batches {
            visit(&Columns(batch.map_err(TableReadError::from)?))?;
        }
        Ok(())
    }
}

impl Columns {
    pub fn n_rows(&self) -> usize {
        self.0.num_rows()
    }

    /// # Errors
    /// If the column is not of type `A`, or was not asked for.
    pub fn get<A: Array + 'static>(&self, column: &'static str) -> Result<&A, TableReadError> {
        let array = self
            .0
            .column_by_name(column)
            .ok_or(TableReadError::MissingColumn { column })?;
        array
            .as_any()
            .downcast_ref()
            .ok_or_else(|| TableReadError::ColumnType {
                column,
                found: array.data_type().clone(),
            })
    }
}
