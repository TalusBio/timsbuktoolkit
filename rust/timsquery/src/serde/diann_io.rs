use super::ParsedGroup;
use super::precursor_extras::PrecursorExtras;
use crate::OwnedTarget;
use crate::ion::{
    IonAnnot,
    IonParsingError,
    UnknownIonCounter,
};
use crate::models::{
    LibraryScope,
    OwnedSourceId,
    RtCoordinate,
};
use arrow::array::{
    Float32Array,
    Float64Array,
    Int32Array,
    Int64Array,
    LargeStringArray,
    StringArray,
};
use serde::Deserialize;
use std::path::Path;
use tinyvec::tiny_vec;
use tracing::{
    debug,
    error,
    info,
    warn,
};

#[derive(Debug)]
pub enum DiannReadingError {
    Io,
    Csv,
    PrecursorParsing(DiannPrecursorParsingError),
    Parquet(String),
    Arrow(String),
}

impl std::fmt::Display for DiannReadingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DiannReadingError::Io => write!(f, "IO error"),
            DiannReadingError::Csv => write!(f, "CSV parsing error"),
            DiannReadingError::PrecursorParsing(err) => {
                write!(f, "DIA-NN precursor parsing error: {}", err)
            }
            DiannReadingError::Parquet(msg) => write!(f, "Parquet error: {}", msg),
            DiannReadingError::Arrow(msg) => write!(f, "Arrow error: {}", msg),
        }
    }
}

impl std::error::Error for DiannReadingError {}

#[derive(Debug)]
pub enum DiannPrecursorParsingError {
    Chemistry(String),
    /// Ion parsing failed at this fragment row.
    IonParsing {
        row: usize,
        source: IonParsingError,
    },
    /// A library that names its other precursors left this one blank. See
    /// [`Naming`].
    UnnamedPrecursor,
    IonOverCapacity,
    EmptyIonString,
    Other,
}

impl std::fmt::Display for DiannPrecursorParsingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::IonParsing { row, source } => {
                write!(f, "fragment row {}: {}", row, source)
            }
            Self::UnnamedPrecursor => write!(
                f,
                "a library that names its other precursors left this one blank"
            ),
            Self::IonOverCapacity => write!(f, "fragment ordinal or charge out of range"),
            Self::EmptyIonString => write!(f, "empty FragmentType"),
            Self::Other => write!(f, "malformed precursor group"),
            Self::Chemistry(e) => e.fmt(f),
        }
    }
}

impl DiannPrecursorParsingError {
    fn ion(row: usize) -> impl Fn(IonParsingError) -> Self {
        move |source| Self::IonParsing { row, source }
    }
}

impl From<DiannPrecursorParsingError> for DiannReadingError {
    fn from(err: DiannPrecursorParsingError) -> Self {
        DiannReadingError::PrecursorParsing(err)
    }
}

impl From<csv::Error> for DiannReadingError {
    fn from(err: csv::Error) -> Self {
        error!("CSV reading error: {:?}", err);
        DiannReadingError::Csv
    }
}

impl From<std::io::Error> for DiannReadingError {
    fn from(err: std::io::Error) -> Self {
        error!("IO error: {:?}", err);
        DiannReadingError::Io
    }
}

/// Represents a single row from a DIA-NN library TSV file
#[derive(Debug, Clone, Deserialize)]
struct DiannLibraryRow {
    #[serde(rename = "ModifiedPeptide")]
    modified_peptide: String,
    #[serde(rename = "StrippedPeptide")]
    #[serde(alias = "PeptideSequence")]
    stripped_peptide: String,
    #[serde(rename = "PrecursorMz")]
    precursor_mz: f64,
    #[serde(rename = "PrecursorCharge")]
    precursor_charge: i32,
    #[serde(rename = "Tr_recalibrated")]
    tr_recalibrated: f64,
    #[serde(rename = "IonMobility")]
    ion_mobility: f64,
    #[serde(rename = "ProteinID")]
    #[serde(alias = "ProteinGroup")]
    protein_id: String,
    #[serde(rename = "Decoy")]
    #[serde(alias = "decoy")]
    decoy: i32,
    #[serde(rename = "FragmentMz")]
    #[serde(alias = "ProductMz")]
    fragment_mz: f64,
    #[serde(rename = "FragmentType")]
    fragment_type: String,
    #[serde(rename = "FragmentNumber")]
    #[serde(alias = "FragmentSeriesNumber")]
    fragment_number: i32,
    #[serde(rename = "FragmentCharge")]
    fragment_charge: i32,
    #[serde(rename = "FragmentLossType")]
    fragment_loss_type: String,
    #[serde(rename = "RelativeIntensity")]
    #[serde(alias = "LibraryIntensity")]
    relative_intensity: f32,
    /// DIA-NN's own name for the precursor. Optional: the column is absent
    /// from some DIA-NN variants, and those rows fall back to a minted id.
    #[serde(rename = "transition_group_id")]
    #[serde(default)]
    transition_group_id: Option<String>,
}

impl DiannLibraryRow {
    /// Check if this row belongs to the same precursor as another row
    /// This is much faster than generating the string key
    fn is_same_precursor(&self, other: &DiannLibraryRow) -> bool {
        self.modified_peptide == other.modified_peptide
            && self.precursor_mz == other.precursor_mz
            && self.precursor_charge == other.precursor_charge
            && self.tr_recalibrated == other.tr_recalibrated
            && self.ion_mobility == other.ion_mobility
            && self.protein_id == other.protein_id
            && self.decoy == other.decoy
    }
}

/// Check if a file is a DIA-NN parquet library
pub fn sniff_diann_parquet_library_file<T: AsRef<Path>>(file: T) -> bool {
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    let file_handle = match std::fs::File::open(file.as_ref()) {
        Ok(f) => f,
        Err(err) => {
            debug!(
                "Failed to open file {} for DIA-NN parquet sniffing: {:?}",
                file.as_ref().display(),
                err
            );
            return false;
        }
    };

    let builder = match ParquetRecordBatchReaderBuilder::try_new(file_handle) {
        Ok(b) => b,
        Err(_) => return false,
    };

    let schema = builder.schema();
    let field_names: Vec<String> = schema
        .fields()
        .iter()
        .map(|f| f.name().to_string())
        .collect();

    // Required columns for DiaNN 2.2 parquet format
    let required_columns = vec![
        "Modified.Sequence",
        "Stripped.Sequence",
        "Precursor.Charge",
        "RT",
        "IM",
        "Precursor.Mz",
        "Product.Mz",
        "Relative.Intensity",
        "Fragment.Type",
        "Fragment.Charge",
        "Fragment.Series.Number",
        "Fragment.Loss.Type",
        "Protein.Group",
        "Decoy",
    ];

    required_columns
        .iter()
        .all(|col| field_names.contains(&col.to_string()))
}

pub fn sniff_diann_library_file<T: AsRef<Path>>(file: T) -> bool {
    let file_result = std::fs::File::open(file.as_ref());
    let file = match file_result {
        Ok(f) => f,
        Err(err) => {
            debug!(
                "Failed to open file {} for DIA-NN sniffing: {:?}",
                file.as_ref().display(),
                err
            );
            return false;
        }
    };

    let mut rdr = csv::ReaderBuilder::new().delimiter(b'\t').from_reader(file);

    // Get headers
    let headers = match rdr.headers() {
        Ok(h) => h,
        Err(_) => return false,
    };

    let columns: Vec<String> = headers.iter().map(|s| s.to_string()).collect();

    // Define required columns with their aliases
    let required_with_aliases = vec![
        vec!["ModifiedPeptide"],
        vec!["StrippedPeptide", "PeptideSequence"],
        vec!["PrecursorMz"],
        vec!["PrecursorCharge"],
        vec!["Tr_recalibrated"],
        vec!["IonMobility"],
        vec!["ProteinID", "ProteinGroup"],
        vec!["Decoy", "decoy"],
        vec!["FragmentMz", "ProductMz"],
        vec!["FragmentType"],
        vec!["FragmentNumber", "FragmentSeriesNumber"],
        vec!["FragmentCharge"],
        vec!["FragmentLossType"],
        vec!["RelativeIntensity", "LibraryIntensity"],
    ];

    // Check if all required columns (or their aliases) are present
    required_with_aliases
        .iter()
        .all(|aliases| aliases.iter().any(|col| columns.contains(&col.to_string())))
}

struct ParsingBuffers {
    fragment_labels: Vec<IonAnnot>,
}

/// Holds all the extracted column data from a parquet file
struct ParquetColumnData<'a> {
    modified_sequences: &'a [String],
    stripped_sequences: &'a [String],
    precursor_charges: &'a [i64],
    rts: &'a [f32],
    ims: &'a [f32],
    precursor_mzs: &'a [f32],
    product_mzs: &'a [f32],
    relative_intensities: &'a [f32],
    fragment_types: &'a [String],
    fragment_charges: &'a [i64],
    fragment_numbers: &'a [i64],
    fragment_loss_types: &'a [String],
    protein_groups: &'a [String],
    decoys: &'a [i64],
    /// DIA-NN 2.2 names the precursor in `Precursor.Id`. `None` when the file
    /// has no such column, which is the minted-id fallback.
    precursor_ids: Option<&'a [String]>,
}

/// Rows outside `scope`'s filter are dropped before their fragments are parsed.
pub fn read_targets<T: AsRef<Path>>(
    file: T,
    scope: &mut LibraryScope,
) -> Result<Vec<(OwnedTarget<IonAnnot>, PrecursorExtras)>, DiannReadingError> {
    let file_handle = std::fs::File::open(file.as_ref())?;

    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(file_handle);

    info!("Reading file content from {}", file.as_ref().display());

    // Whether the file names its precursors is a property of the file, so read
    // it once from the header. `headers()` caches and consumes no record, so
    // the streaming loop below is unaffected. Asking per row cannot answer this:
    // csv maps an empty cell to `visit_none`, so a `None` there means "blank
    // cell" and "column absent" alike.
    let naming = if rdr.headers()?.iter().any(|h| h == "transition_group_id") {
        Naming::Present
    } else {
        Naming::Absent
    };

    // Optimization: Stream rows and group adjacent ones instead of loading everything into memory
    let mut elution_groups = Vec::new();
    let mut current_group: Vec<DiannLibraryRow> = Vec::with_capacity(20);
    // Reuse buffer for fragment labels to avoid allocation per group
    let mut buffers = ParsingBuffers {
        fragment_labels: Vec::with_capacity(20),
    };

    let mut group_id = 0;

    for result in rdr.deserialize() {
        let row: DiannLibraryRow = result?;

        if let Some(last_row) = current_group.first()
            && !row.is_same_precursor(last_row)
        {
            // New group found, parse the collected group
            if let ParsedGroup::Kept(eg) =
                parse_precursor_group(group_id, naming, &current_group, &mut buffers, scope)?
            {
                elution_groups.push(eg);
            }

            // Start new group
            group_id += 1;
            current_group.clear();
        }

        current_group.push(row);
    }

    // Process the last group
    if !current_group.is_empty()
        && let ParsedGroup::Kept(eg) =
            parse_precursor_group(group_id, naming, &current_group, &mut buffers, scope)?
    {
        elution_groups.push(eg);
    }

    info!("Parsed {} elution groups", elution_groups.len());
    Ok(elution_groups)
}

/// Whether a DIA-NN file names its precursors at all, and what to do with a row
/// that breaks the promise.
///
/// The column is per *file*, not per row: absent means the whole library is
/// unnamed and every row is keyed by a minted counter. Present means every row
/// must have a name -- a blank cell is an error, not a row to quietly downgrade,
/// because a half-named library cannot be stored (the arena holds one id shape)
/// and silently renumbering the named rows loses information the file had.
///
/// Deciding per file is also what keeps "unnamed" from being inferred from an
/// id's *shape*. Inferring it works only as long as DIA-NN spells
/// `transition_group_id` as text; the day one writes integers, a named row would
/// read as unnamed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Naming {
    /// No `transition_group_id` / `Precursor.Id` column at all.
    Absent,
    Present,
}

impl Naming {
    /// The id for one precursor, given the cell the file had for it.
    fn id_for(
        self,
        counter: u64,
        cell: Option<&str>,
        modified_peptide: &str,
    ) -> Result<OwnedSourceId, DiannPrecursorParsingError> {
        match self {
            Self::Absent => Ok(OwnedSourceId::Numeric(counter)),
            Self::Present => match cell.filter(|name| !name.is_empty()) {
                Some(name) => Ok(OwnedSourceId::from(name)),
                None => {
                    error!(
                        "precursor {counter} ({modified_peptide:?}) has an empty \
                         `transition_group_id` / `Precursor.Id` in a library that names its \
                         other precursors; a library names all its rows or none"
                    );
                    Err(DiannPrecursorParsingError::UnnamedPrecursor)
                }
            },
        }
    }
}

fn parse_precursor_group(
    id: u64,
    naming: Naming,
    rows: &[DiannLibraryRow],
    buffers: &mut ParsingBuffers,
    scope: &mut LibraryScope,
) -> Result<ParsedGroup<(OwnedTarget<IonAnnot>, PrecursorExtras)>, DiannPrecursorParsingError> {
    if rows.is_empty() {
        error!("Empty precursor group encountered on {id}");
        return Err(DiannPrecursorParsingError::Other);
    }

    // All rows in this group share the same precursor info, so take first row
    let first_row = &rows[0];
    let mobility = first_row.ion_mobility as f32;

    // In diann retention times are usually in either biognosys-iRT times (which is loosely minutes)
    // or actual minutes - either way we convert to seconds here
    let rt_seconds = first_row.tr_recalibrated as f32 * 60.0;
    let precursor_mz = first_row.precursor_mz;
    if !scope.admits_precursor(precursor_mz, Some(RtCoordinate::seconds(rt_seconds))) {
        return Ok(ParsedGroup::Dropped);
    }
    let precursor_charge: u8 =
        first_row
            .precursor_charge
            .try_into()
            .map_err(|e: std::num::TryFromIntError| {
                error!("Failed to convert PrecursorCharge to u8: {:?}", e);
                DiannPrecursorParsingError::IonOverCapacity
            })?;

    // Extract fragment information from all rows
    let mut fragment_mzs = Vec::with_capacity(rows.len());
    buffers.fragment_labels.clear();
    let mut relative_intensities = Vec::with_capacity(rows.len());
    let mut unknown_ions = UnknownIonCounter::default();

    for (i, row) in rows.iter().enumerate() {
        let fragment_mz = row.fragment_mz;
        let frag_charge: u8 =
            row.fragment_charge
                .try_into()
                .map_err(|e: std::num::TryFromIntError| {
                    error!("Failed to convert FragmentCharge to u8: {:?}", e);
                    DiannPrecursorParsingError::IonOverCapacity
                })?;
        let rel_intensity = row.relative_intensity;

        // Check for loss type - warn if not "noloss"
        if row.fragment_loss_type != "noloss" {
            warn!(
                "Unsupported fragment loss type '{}' at row {}; falling back to calling it an unknown ion",
                row.fragment_loss_type, i
            );

            let ion_annot = unknown_ions
                .next_unknown(frag_charge as i8)
                .map_err(DiannPrecursorParsingError::ion(i))?;
            buffers.fragment_labels.push(ion_annot);
            fragment_mzs.push(fragment_mz);
            relative_intensities.push((ion_annot, rel_intensity));
            continue;
        }

        let frag_char = row.fragment_type.chars().next().ok_or_else(|| {
            error!(
                "Empty FragmentType at row {}; cannot parse ion annotation",
                i
            );
            DiannPrecursorParsingError::EmptyIonString
        })?;

        let frag_num = row.fragment_number.try_into().map_err(|_| {
            error!(
                "Invalid fragment number (I expect all of then < 255): {}",
                row.fragment_number
            );
            DiannPrecursorParsingError::IonOverCapacity
        })?;

        let ion_annot = IonAnnot::try_new(frag_char, Some(frag_num), frag_charge as i8, 0)
            .map_err(DiannPrecursorParsingError::ion(i))?;

        buffers.fragment_labels.push(ion_annot);
        fragment_mzs.push(fragment_mz);
        relative_intensities.push((ion_annot, rel_intensity));
    }

    let is_decoy = match first_row.decoy {
        0 => false,
        1 => true,
        other => {
            error!("Unexpected Decoy value: {}", other);
            return Err(DiannPrecursorParsingError::Other);
        }
    };

    let precursor_extras = PrecursorExtras {
        analyte: crate::chemistry::analyte::Analyte::from_sequence_fields(
            &first_row.modified_peptide,
            &first_row.stripped_peptide,
        )
        .map_err(DiannPrecursorParsingError::Chemistry)?,
        entry_name: first_row.transition_group_id.clone(),
        protein_id: first_row.protein_id.clone(),
        is_decoy,
        relative_intensities,
    };

    let eg = OwnedTarget::builder()
        .id(naming.id_for(
            id,
            first_row.transition_group_id.as_deref(),
            &first_row.modified_peptide,
        )?)
        .mobility_ook0(mobility)
        .rt_value(rt_seconds)
        .fragment_labels(buffers.fragment_labels.as_slice().into())
        .fragment_mzs(fragment_mzs)
        .precursor_labels(tiny_vec![0]) // Single monoisotopic precursor
        .precursor(precursor_mz, precursor_charge)
        .try_build()
        .unwrap();

    Ok(ParsedGroup::Kept((eg, precursor_extras)))
}

/// Read a DIA-NN spectral library from a parquet file (DiaNN 2.2+ format)
///
/// Rows outside `scope`'s filter are dropped before their fragments are parsed.
pub fn read_parquet_library_file<T: AsRef<Path>>(
    file: T,
    scope: &mut LibraryScope,
) -> Result<Vec<(OwnedTarget<IonAnnot>, PrecursorExtras)>, DiannReadingError> {
    use arrow::record_batch::RecordBatch;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    let file_handle = std::fs::File::open(file.as_ref())?;

    let builder = ParquetRecordBatchReaderBuilder::try_new(file_handle).map_err(|e| {
        DiannReadingError::Parquet(format!("Failed to create parquet reader: {}", e))
    })?;

    let reader = builder.build().map_err(|e| {
        DiannReadingError::Parquet(format!("Failed to build parquet reader: {}", e))
    })?;

    info!(
        "Reading parquet file content from {}",
        file.as_ref().display()
    );

    // Read all batches
    let mut all_batches: Vec<RecordBatch> = Vec::new();
    for batch_result in reader {
        let batch = batch_result
            .map_err(|e| DiannReadingError::Parquet(format!("Failed to read batch: {}", e)))?;
        all_batches.push(batch);
    }

    if all_batches.is_empty() {
        return Ok(Vec::new());
    }

    // Helper function to extract columns from batches
    fn get_string_column(
        batches: &[RecordBatch],
        column_name: &str,
    ) -> Result<Vec<String>, DiannReadingError> {
        let mut result = Vec::new();
        for batch in batches {
            let column = batch.column_by_name(column_name).ok_or_else(|| {
                DiannReadingError::Arrow(format!("Column {} not found", column_name))
            })?;

            // Try LargeStringArray first (common in parquet files)
            if let Some(large_string_array) = column.as_any().downcast_ref::<LargeStringArray>() {
                result.extend(
                    large_string_array
                        .iter()
                        .map(|s| s.unwrap_or("").to_string()),
                );
            } else if let Some(string_array) = column.as_any().downcast_ref::<StringArray>() {
                result.extend(string_array.iter().map(|s| s.unwrap_or("").to_string()));
            } else {
                return Err(DiannReadingError::Arrow(format!(
                    "Column {} is not a string array",
                    column_name
                )));
            }
        }
        Ok(result)
    }

    fn get_float_column(
        batches: &[RecordBatch],
        column_name: &str,
    ) -> Result<Vec<f32>, DiannReadingError> {
        let mut result = Vec::new();
        for batch in batches {
            let column = batch.column_by_name(column_name).ok_or_else(|| {
                DiannReadingError::Arrow(format!("Column {} not found", column_name))
            })?;
            // Carafe/pandas emit float32; DIA-NN sometimes float64. Accept both.
            if let Some(float_array) = column.as_any().downcast_ref::<Float32Array>() {
                result.extend(float_array.iter().map(|v| v.unwrap_or(0.0)));
            } else if let Some(float_array) = column.as_any().downcast_ref::<Float64Array>() {
                result.extend(float_array.iter().map(|v| v.unwrap_or(0.0) as f32));
            } else {
                return Err(DiannReadingError::Arrow(format!(
                    "Column {} is not a float array",
                    column_name
                )));
            }
        }
        Ok(result)
    }

    fn get_int_column(
        batches: &[RecordBatch],
        column_name: &str,
    ) -> Result<Vec<i64>, DiannReadingError> {
        let mut result = Vec::new();
        for batch in batches {
            let column = batch.column_by_name(column_name).ok_or_else(|| {
                DiannReadingError::Arrow(format!("Column {} not found", column_name))
            })?;
            // Carafe/pandas emit int32; DIA-NN sometimes int64. Accept both.
            if let Some(int_array) = column.as_any().downcast_ref::<Int64Array>() {
                result.extend(int_array.iter().map(|v| v.unwrap_or(0)));
            } else if let Some(int_array) = column.as_any().downcast_ref::<Int32Array>() {
                result.extend(int_array.iter().map(|v| v.unwrap_or(0) as i64));
            } else {
                return Err(DiannReadingError::Arrow(format!(
                    "Column {} is not an int array",
                    column_name
                )));
            }
        }
        Ok(result)
    }

    // Extract all columns
    let modified_sequences = get_string_column(&all_batches, "Modified.Sequence")?;
    let stripped_sequences = get_string_column(&all_batches, "Stripped.Sequence")?;
    let precursor_charges = get_int_column(&all_batches, "Precursor.Charge")?;
    let rts = get_float_column(&all_batches, "RT")?;
    let ims = get_float_column(&all_batches, "IM")?;
    let precursor_mzs = get_float_column(&all_batches, "Precursor.Mz")?;
    let product_mzs = get_float_column(&all_batches, "Product.Mz")?;
    let relative_intensities = get_float_column(&all_batches, "Relative.Intensity")?;
    let fragment_types = get_string_column(&all_batches, "Fragment.Type")?;
    let fragment_charges = get_int_column(&all_batches, "Fragment.Charge")?;
    let fragment_numbers = get_int_column(&all_batches, "Fragment.Series.Number")?;
    let fragment_loss_types = get_string_column(&all_batches, "Fragment.Loss.Type")?;
    let protein_groups = get_string_column(&all_batches, "Protein.Group")?;
    // Optional: absent from libraries written by other tools (the Carafe
    // fixture has no such column), which then fall back to minted ids.
    let precursor_ids = get_string_column(&all_batches, "Precursor.Id").ok();
    let naming = if precursor_ids.is_some() {
        Naming::Present
    } else {
        Naming::Absent
    };
    let decoys = get_int_column(&all_batches, "Decoy")?;

    let num_rows = modified_sequences.len();

    // Create column data struct
    let columns = ParquetColumnData {
        modified_sequences: &modified_sequences,
        stripped_sequences: &stripped_sequences,
        precursor_charges: &precursor_charges,
        rts: &rts,
        ims: &ims,
        precursor_mzs: &precursor_mzs,
        product_mzs: &product_mzs,
        relative_intensities: &relative_intensities,
        fragment_types: &fragment_types,
        fragment_charges: &fragment_charges,
        fragment_numbers: &fragment_numbers,
        fragment_loss_types: &fragment_loss_types,
        protein_groups: &protein_groups,
        decoys: &decoys,
        precursor_ids: precursor_ids.as_deref(),
    };

    // Group fragments by precursor (same logic as TSV reader)
    let mut elution_groups = Vec::new();
    let mut current_group_indices = Vec::new();
    let mut buffers = ParsingBuffers {
        fragment_labels: Vec::with_capacity(20),
    };
    let mut group_id = 0;

    for i in 0..num_rows {
        let is_new_precursor = if let Some(&last_idx) = current_group_indices.last() {
            columns.modified_sequences[i] != columns.modified_sequences[last_idx]
                || columns.precursor_mzs[i] != columns.precursor_mzs[last_idx]
                || columns.precursor_charges[i] != columns.precursor_charges[last_idx]
                || columns.rts[i] != columns.rts[last_idx]
                || columns.ims[i] != columns.ims[last_idx]
                || columns.protein_groups[i] != columns.protein_groups[last_idx]
                || columns.decoys[i] != columns.decoys[last_idx]
        } else {
            false
        };

        if is_new_precursor {
            // Parse the collected group
            if let ParsedGroup::Kept(eg) = parse_precursor_group_from_parquet(
                group_id,
                naming,
                &current_group_indices,
                &columns,
                &mut buffers,
                scope,
            )? {
                elution_groups.push(eg);
            }

            group_id += 1;
            current_group_indices.clear();
        }

        current_group_indices.push(i);
    }

    // Process the last group
    if !current_group_indices.is_empty()
        && let ParsedGroup::Kept(eg) = parse_precursor_group_from_parquet(
            group_id,
            naming,
            &current_group_indices,
            &columns,
            &mut buffers,
            scope,
        )?
    {
        elution_groups.push(eg);
    }

    info!(
        "Parsed {} elution groups from parquet file",
        elution_groups.len()
    );
    Ok(elution_groups)
}

fn parse_precursor_group_from_parquet(
    id: u64,
    naming: Naming,
    indices: &[usize],
    columns: &ParquetColumnData,
    buffers: &mut ParsingBuffers,
    scope: &mut LibraryScope,
) -> Result<ParsedGroup<(OwnedTarget<IonAnnot>, PrecursorExtras)>, DiannPrecursorParsingError> {
    if indices.is_empty() {
        error!("Empty precursor group encountered on {id}");
        return Err(DiannPrecursorParsingError::Other);
    }

    let first_idx = indices[0];
    let mobility = columns.ims[first_idx];

    // RT is in minutes in parquet format, convert to seconds
    let rt_seconds = columns.rts[first_idx] * 60.0;
    let precursor_mz = columns.precursor_mzs[first_idx] as f64;
    if !scope.admits_precursor(precursor_mz, Some(RtCoordinate::seconds(rt_seconds))) {
        return Ok(ParsedGroup::Dropped);
    }
    let precursor_charge: u8 = columns.precursor_charges[first_idx].try_into().map_err(
        |e: std::num::TryFromIntError| {
            error!("Failed to convert PrecursorCharge to u8: {:?}", e);
            DiannPrecursorParsingError::IonOverCapacity
        },
    )?;

    // Extract fragment information
    let mut fragment_mzs = Vec::with_capacity(indices.len());
    buffers.fragment_labels.clear();
    let mut rel_intensities = Vec::with_capacity(indices.len());
    let mut unknown_ions = UnknownIonCounter::default();

    for (i, &idx) in indices.iter().enumerate() {
        let fragment_mz = columns.product_mzs[idx] as f64;
        let frag_charge: u8 =
            columns.fragment_charges[idx]
                .try_into()
                .map_err(|e: std::num::TryFromIntError| {
                    error!("Failed to convert FragmentCharge to u8: {:?}", e);
                    DiannPrecursorParsingError::IonOverCapacity
                })?;
        let rel_intensity = columns.relative_intensities[idx];

        // Check for loss type - warn if not "noloss" or "unknown"
        if columns.fragment_loss_types[idx] != "noloss"
            && columns.fragment_loss_types[idx] != "unknown"
        {
            warn!(
                "Unsupported fragment loss type '{}' at row {}; falling back to calling it an unknown ion",
                columns.fragment_loss_types[idx], i
            );

            let ion_annot = unknown_ions
                .next_unknown(frag_charge as i8)
                .map_err(DiannPrecursorParsingError::ion(i))?;
            buffers.fragment_labels.push(ion_annot);
            fragment_mzs.push(fragment_mz);
            rel_intensities.push((ion_annot, rel_intensity));
            continue;
        }

        let frag_char = columns.fragment_types[idx].chars().next().ok_or_else(|| {
            error!(
                "Empty FragmentType at row {}; cannot parse ion annotation",
                i
            );
            DiannPrecursorParsingError::EmptyIonString
        })?;

        let frag_num = columns.fragment_numbers[idx].try_into().map_err(|_| {
            error!(
                "Invalid fragment number (I expect all of then < 255): {}",
                columns.fragment_numbers[idx]
            );
            DiannPrecursorParsingError::IonOverCapacity
        })?;

        let ion_annot = IonAnnot::try_new(frag_char, Some(frag_num), frag_charge as i8, 0)
            .map_err(DiannPrecursorParsingError::ion(i))?;

        buffers.fragment_labels.push(ion_annot);
        fragment_mzs.push(fragment_mz);
        rel_intensities.push((ion_annot, rel_intensity));
    }

    let is_decoy = match columns.decoys[first_idx] {
        0 => false,
        1 => true,
        other => {
            error!("Unexpected Decoy value: {}", other);
            return Err(DiannPrecursorParsingError::Other);
        }
    };

    let precursor_extras = PrecursorExtras {
        analyte: crate::chemistry::analyte::Analyte::from_sequence_fields(
            &columns.modified_sequences[first_idx],
            &columns.stripped_sequences[first_idx],
        )
        .map_err(DiannPrecursorParsingError::Chemistry)?,
        entry_name: columns.precursor_ids.map(|ids| ids[first_idx].clone()),
        protein_id: columns.protein_groups[first_idx].clone(),
        is_decoy,
        relative_intensities: rel_intensities,
    };

    let eg = OwnedTarget::builder()
        .id(naming.id_for(
            id,
            columns.precursor_ids.map(|ids| ids[first_idx].as_str()),
            &columns.modified_sequences[first_idx],
        )?)
        .mobility_ook0(mobility)
        .rt_value(rt_seconds)
        .fragment_labels(buffers.fragment_labels.as_slice().into())
        .fragment_mzs(fragment_mzs)
        .precursor_labels(tiny_vec![0])
        .precursor(precursor_mz, precursor_charge)
        .try_build()
        .unwrap();

    Ok(ParsedGroup::Kept((eg, precursor_extras)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::SourceId;
    use std::path::PathBuf;

    /// The column being present promises every row has a name; a blank cell is
    /// rejected rather than costing the named rows theirs.
    #[test]
    fn a_blank_name_in_a_naming_library_is_an_error() {
        let with_names = "\
ModifiedPeptide\tStrippedPeptide\tPrecursorMz\tPrecursorCharge\tTr_recalibrated\tIonMobility\t\
ProteinID\tDecoy\tFragmentMz\tFragmentType\tFragmentNumber\tFragmentCharge\tFragmentLossType\t\
RelativeIntensity\ttransition_group_id
PEPTIDEK\tPEPTIDEK\t500.0\t2\t10.0\t0.8\tP1\t0\t200.0\ty\t2\t1\tnoloss\t1.0\tPEPTIDEK2
AAAAAAALQAK\tAAAAAAALQAK\t478.7\t2\t11.0\t0.9\tP2\t0\t300.0\ty\t3\t1\tnoloss\t1.0\t{second_id}
";
        let write = |content: &str| {
            let f = tempfile::Builder::new()
                .suffix(".tsv")
                .tempfile()
                .expect("tmpfile");
            std::fs::write(f.path(), content).expect("write");
            f
        };

        // Both named: the file's own names reach the targets.
        let ok = write(&with_names.replace("{second_id}", "AAAAAAALQAK2"));
        let egs = read_targets(ok.path(), &mut LibraryScope::default())
            .expect("a fully named library loads");
        assert_eq!(egs.len(), 2);
        assert_eq!(egs[1].0.id(), SourceId::Text("AAAAAAALQAK2"));

        // One blank: rejected, rather than silently costing row 0 its name.
        let blank = write(&with_names.replace("{second_id}", ""));
        assert!(
            matches!(
                read_targets(blank.path(), &mut LibraryScope::default()),
                Err(DiannReadingError::PrecursorParsing(
                    DiannPrecursorParsingError::UnnamedPrecursor
                ))
            ),
            "a blank name in a naming library must not load"
        );
    }

    /// The column being absent is the other case, and is fine: the library names
    /// nothing, so every row is keyed by a minted counter.
    #[test]
    fn a_library_without_the_name_column_gets_minted_ids() {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("diann_io_files")
            .join("sample_lib.txt");
        let egs = read_targets(path, &mut LibraryScope::default()).expect("reads");
        assert_eq!(egs.len(), 2, "fixture should hold two precursors");
        for (i, (eg, _)) in egs.iter().enumerate() {
            assert_eq!(eg.id(), SourceId::Numeric(i as u64));
        }
    }

    #[test]
    fn test_sniff_diann_library_file() {
        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir)
            .join("tests")
            .join("diann_io_files")
            .join("sample_lib.txt");

        let result = sniff_diann_library_file(file_path);
        assert!(result, "File should be detected as DIA-NN library");

        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir).join("Cargo.toml");
        let result = sniff_diann_library_file(file_path);
        assert!(
            !result,
            "Cargo.toml should not be detected as DIA-NN library"
        );
    }

    #[test]
    fn test_read_targets() {
        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir)
            .join("tests")
            .join("diann_io_files")
            .join("sample_lib.txt");

        let result = read_targets(file_path, &mut LibraryScope::default());
        assert!(
            result.is_ok(),
            "Failed to read library file: {:?}",
            result.err()
        );

        let mut elution_groups = result.unwrap();

        // Sample file has 2 unique precursors: MGRYSGK and HGDTGRR
        assert_eq!(elution_groups.len(), 2, "Expected 2 elution groups");

        // Find the MGRYSGK group (should be first if sorted, but let's be safe)
        // Since we don't have access to peptide sequence in Target,
        // we identify by known properties from the sample data

        // MGRYSGK: PrecursorMz=399.699980472937, IonMobility=0.7825, Tr=3.78, 5 fragments
        // HGDTGRR: PrecursorMz=399.701900228177, IonMobility=0.7709, Tr=3.51, 4 fragments

        // Order is not stable, so lets sort by RT to have a predictable order
        elution_groups.sort_by(|a, b| a.0.rt_seconds().partial_cmp(&b.0.rt_seconds()).unwrap());

        // More specific assertions if we can identify groups by ID or other means:
        let mgrysgk = &elution_groups[1].0;
        assert_eq!(mgrysgk.fragment_count(), 5);
        assert!((mgrysgk.rt_seconds() - 3.78 * 60.).abs() < 0.01);
        assert!((mgrysgk.mobility_ook0() - 0.7825).abs() < 0.001);

        let hgdtgrr = &elution_groups[0].0;
        assert_eq!(hgdtgrr.fragment_count(), 4);
        assert!((hgdtgrr.rt_seconds() - 3.51 * 60.).abs() < 0.01);
        assert!((hgdtgrr.mobility_ook0() - 0.7709).abs() < 0.001);
    }

    #[test]
    fn test_fragment_annotations_parsed_correctly() {
        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir)
            .join("tests")
            .join("diann_io_files")
            .join("sample_lib.txt");

        let mut elution_groups =
            read_targets(file_path, &mut LibraryScope::default()).expect("Failed to read library");
        elution_groups.sort_by(|a, b| a.0.rt_seconds().partial_cmp(&b.0.rt_seconds()).unwrap());

        // More specific assertions if we can identify groups by ID or other means:
        let mgrysgk = &elution_groups[1].0;
        let hgdtgrr = &elution_groups[0].0;

        // Labels as a set: the reader's fragment order is not part of the
        // contract being tested here. Keyed on the mzPAF spelling because
        // `IonAnnot` is deliberately not `Ord`.
        fn label_set(eg: &OwnedTarget<IonAnnot>) -> Vec<String> {
            let mut out: Vec<String> = eg
                .iter_fragments()
                .map(|(label, _mz)| label.to_string())
                .collect();
            out.sort();
            out
        }
        fn expected_set(labels: &[&str]) -> Vec<String> {
            let mut out: Vec<String> = labels.iter().map(|s| s.to_string()).collect();
            out.sort();
            out
        }

        assert_eq!(
            label_set(mgrysgk),
            expected_set(&["y6", "b6", "b3", "b5", "y4"])
        );
        assert_eq!(label_set(hgdtgrr), expected_set(&["y6", "b3", "y4", "y5"]));
    }

    #[test]
    fn test_precursor_properties() {
        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir)
            .join("tests")
            .join("diann_io_files")
            .join("sample_lib.txt");

        let _elution_groups =
            read_targets(file_path, &mut LibraryScope::default()).expect("Failed to read library");
        // TODO ... implement the actual assertions
    }

    #[test]
    fn test_speclib2_tsv_parsing() {
        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir)
            .join("tests")
            .join("diann_io_files")
            .join("sample_lib.tsv");

        // Check that sniff detects it correctly
        let is_diann = sniff_diann_library_file(&file_path);
        assert!(
            is_diann,
            "speclib2 TSV file should be detected as DIA-NN library"
        );

        // This test mainly checks that the name aliases wotk correctly
        let _elution_groups =
            read_targets(file_path, &mut LibraryScope::default()).expect("Failed to read library");
    }

    #[test]
    fn test_sniff_parquet_library_file() {
        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir)
            .join("tests")
            .join("diann_io_files")
            .join("sample_pq_speclib.parquet");

        let result = sniff_diann_parquet_library_file(file_path);
        assert!(result, "File should be detected as DIA-NN parquet library");
    }

    #[test]
    fn test_read_parquet_library_file() {
        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir)
            .join("tests")
            .join("diann_io_files")
            .join("sample_pq_speclib.parquet");

        let result = read_parquet_library_file(file_path, &mut LibraryScope::default());
        assert!(
            result.is_ok(),
            "Failed to read parquet library file: {:?}",
            result.err()
        );

        let elution_groups = result.unwrap();

        // Sample file has 3 unique precursors
        assert_eq!(elution_groups.len(), 3, "Expected 3 elution groups");

        // Verify basic properties of first precursor
        let (first_eg, first_extras) = &elution_groups[0];
        assert_eq!(
            first_extras.analyte.peptide.known().unwrap().residues,
            "GREEWESAALQNANTK"
        );
        assert!(
            first_extras
                .analyte
                .peptide
                .known()
                .unwrap()
                .modifications
                .known()
                .unwrap()
                .is_empty()
        );
        assert!(!first_extras.is_decoy);
        assert_eq!(first_eg.fragment_count(), 4);
    }

    #[test]
    fn test_read_carafe_parquet_library_file() {
        // Carafe emits int32/float32/large_string arrow types (vs DIA-NN's
        // int64). Ensure the widened column getters downcast these correctly.
        let manifest_dir = env!("CARGO_MANIFEST_DIR");
        let file_path = PathBuf::from(manifest_dir)
            .join("tests")
            .join("diann_io_files")
            .join("carafe_pq_speclib.parquet");

        let result = read_parquet_library_file(file_path, &mut LibraryScope::default());
        assert!(
            result.is_ok(),
            "Failed to read Carafe parquet library file: {:?}",
            result.err()
        );

        let elution_groups = result.unwrap();
        assert_eq!(elution_groups.len(), 1, "Expected 1 precursor");

        let (eg, extras) = &elution_groups[0];
        assert_eq!(
            extras.analyte.peptide.known().unwrap().residues,
            "AAAGLYENCFCNALLAK"
        );
        let modifications = extras
            .analyte
            .peptide
            .known()
            .unwrap()
            .modifications
            .known()
            .unwrap();
        assert_eq!(modifications.len(), 2);
        assert!(modifications.iter().all(
            |m| m.definition.kind() == &crate::chemistry::analyte::ModificationKind::Unimod(4)
        ));
        assert!(!extras.is_decoy);
        assert_eq!(eg.fragment_count(), 20);
    }
}
