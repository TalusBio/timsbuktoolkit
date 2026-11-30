pub mod chromatogram_output;
mod diann_io;
pub mod diann_speclib_io;
mod elution_group_inputs;
pub mod index_serde;
mod library_file;
mod mzspeclib_io;
mod precursor_extras;
mod psims_origin_type;
mod skyline_io;
mod spectronaut_io;

pub use chromatogram_output::*;
pub use index_serde::*;
pub use library_file::{
    ElutionGroupCollection,
    TargetReadingError,
    TargetTable,
    read_targets,
    read_targets_with,
};
pub use mzspeclib_io::{
    FilterCounts,
    FilterLibraryError,
    PrecursorMzRange,
    filter_mzspeclib,
};
pub use precursor_extras::PrecursorExtras;
pub use spectronaut_io::LibrarySniffError;

/// What a text reader made of one precursor group.
pub(crate) enum ParsedGroup<T> {
    /// Built; takes the next minted id.
    Kept(T),
    /// Outside the precursor filter: never built, but takes its minted id, so
    /// the rows kept carry the ids an unfiltered read gives them.
    Dropped,
    /// Not a target (no usable fragment): takes no id.
    Skipped,
}
