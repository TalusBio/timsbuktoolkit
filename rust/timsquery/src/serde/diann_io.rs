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
    Array,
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
    #[serde(
        rename = "IonMobility",
        default,
        deserialize_with = "crate::models::target::deserialize_mobility"
    )]
    ion_mobility: Option<f32>,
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
    /// DIA-NN retention times are biognosys-iRT (loosely minutes) or minutes;
    /// either way they are stored in seconds.
    fn rt_seconds(&self) -> f32 {
        self.tr_recalibrated as f32 * 60.0
    }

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

/// A group is decided on its first row; only an admitted group's rows are
/// kept.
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

    // Stream rows and group adjacent ones instead of loading everything into memory
    let mut elution_groups = Vec::new();
    // Reuse buffer for fragment labels to avoid allocation per group
    let mut buffers = ParsingBuffers {
        fragment_labels: Vec::with_capacity(20),
    };
    let mut group_id = 0;
    // The open group: its first row and, when admitted, all its rows.
    let mut open: Option<(DiannLibraryRow, Option<Vec<DiannLibraryRow>>)> = None;
    let mut close = |open: (DiannLibraryRow, Option<Vec<DiannLibraryRow>>),
                     group_id: u64|
     -> Result<(), DiannReadingError> {
        if let (_, Some(rows)) = open {
            elution_groups.push(parse_precursor_group(
                group_id,
                naming,
                &rows,
                &mut buffers,
            )?);
        }
        Ok(())
    };

    for result in rdr.deserialize() {
        let row: DiannLibraryRow = result?;
        if open
            .as_ref()
            .is_some_and(|(first, _)| !row.is_same_precursor(first))
        {
            close(open.take().expect("checked above"), group_id)?;
            group_id += 1;
        }
        match &mut open {
            Some((_, Some(rows))) => rows.push(row),
            Some((_, None)) => {}
            None => {
                let rt = RtCoordinate::seconds(row.rt_seconds());
                let admitted = scope.admits_precursor(row.precursor_mz, Some(rt));
                open = Some((row.clone(), admitted.then(|| vec![row])));
            }
        }
    }
    if let Some(open) = open {
        close(open, group_id)?;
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
) -> Result<(OwnedTarget<IonAnnot>, PrecursorExtras), DiannPrecursorParsingError> {
    if rows.is_empty() {
        error!("Empty precursor group encountered on {id}");
        return Err(DiannPrecursorParsingError::Other);
    }

    // All rows in this group share the same precursor info, so take first row
    let first_row = &rows[0];
    let mobility = first_row.ion_mobility;

    let rt_seconds = first_row.rt_seconds();
    let precursor_mz = first_row.precursor_mz;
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
        .maybe_mobility_ook0(mobility)
        .rt_value(rt_seconds)
        .fragment_labels(buffers.fragment_labels.as_slice().into())
        .fragment_mzs(fragment_mzs)
        .precursor_labels(tiny_vec![0]) // Single monoisotopic precursor
        .precursor(precursor_mz, precursor_charge)
        .try_build()
        .unwrap();

    Ok((eg, precursor_extras))
}

/// Read a DIA-NN spectral library from a parquet file (DiaNN 2.2+ format)
///
/// Batches are streamed and only the current precursor group is carried
/// across them. A group is decided on its first row; only an admitted group's
/// transitions are kept.
pub fn read_parquet_library_file<T: AsRef<Path>>(
    file: T,
    scope: &mut LibraryScope,
) -> Result<Vec<(OwnedTarget<IonAnnot>, PrecursorExtras)>, DiannReadingError> {
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    let file_handle = std::fs::File::open(file.as_ref())?;

    let builder = ParquetRecordBatchReaderBuilder::try_new(file_handle).map_err(|e| {
        DiannReadingError::Parquet(format!("Failed to create parquet reader: {}", e))
    })?;
    // Optional: absent from libraries written by other tools (the Carafe
    // fixture has no such column), which then fall back to minted ids.
    let naming = if builder.schema().column_with_name("Precursor.Id").is_some() {
        Naming::Present
    } else {
        Naming::Absent
    };

    let reader = builder.build().map_err(|e| {
        DiannReadingError::Parquet(format!("Failed to build parquet reader: {}", e))
    })?;

    info!(
        "Reading parquet file content from {}",
        file.as_ref().display()
    );

    let mut elution_groups = Vec::new();
    let mut buffers = ParsingBuffers {
        fragment_labels: Vec::with_capacity(20),
    };
    let mut group_id = 0;
    // The open group: its precursor cells and, when admitted, its transitions.
    let mut open: Option<(ParquetPrecursor, Option<Vec<ParquetTransition>>)> = None;
    let mut close = |open: (ParquetPrecursor, Option<Vec<ParquetTransition>>),
                     group_id: u64|
     -> Result<(), DiannReadingError> {
        if let (precursor, Some(transitions)) = open {
            elution_groups.push(parse_precursor_group_from_parquet(
                group_id,
                naming,
                &precursor,
                &transitions,
                &mut buffers,
            )?);
        }
        Ok(())
    };

    for batch_result in reader {
        let batch = batch_result
            .map_err(|e| DiannReadingError::Parquet(format!("Failed to read batch: {}", e)))?;
        let columns = BatchColumns::of(&batch)?;
        for row in 0..batch.num_rows() {
            let precursor = columns.precursor(row);
            if open
                .as_ref()
                .is_some_and(|(open, _)| !open.is_same_precursor(&precursor))
            {
                close(open.take().expect("checked above"), group_id)?;
                group_id += 1;
            }
            let (_, transitions) = open.get_or_insert_with(|| {
                // RT is in minutes in parquet format, convert to seconds
                let rt = RtCoordinate::seconds(precursor.rt * 60.0);
                let admitted = scope.admits_precursor(f64::from(precursor.mz), Some(rt));
                (precursor, admitted.then(Vec::new))
            });
            if let Some(transitions) = transitions {
                transitions.push(columns.transition(row));
            }
        }
    }
    if let Some(open) = open {
        close(open, group_id)?;
    }

    info!(
        "Parsed {} elution groups from parquet file",
        elution_groups.len()
    );
    Ok(elution_groups)
}

/// The cells of a Parquet row that name its precursor.
struct ParquetPrecursor {
    modified_sequence: String,
    stripped_sequence: String,
    charge: i64,
    rt: f32,
    im: Option<f32>,
    mz: f32,
    protein_group: String,
    decoy: i64,
    /// DIA-NN 2.2 names the precursor in `Precursor.Id`. `None` when the file
    /// has no such column, which is the minted-id fallback.
    id: Option<String>,
}

impl ParquetPrecursor {
    fn is_same_precursor(&self, other: &Self) -> bool {
        self.modified_sequence == other.modified_sequence
            && self.mz == other.mz
            && self.charge == other.charge
            && self.rt == other.rt
            && self.im == other.im
            && self.protein_group == other.protein_group
            && self.decoy == other.decoy
    }
}

/// The cells of a Parquet row that describe one transition.
struct ParquetTransition {
    product_mz: f32,
    relative_intensity: f32,
    fragment_type: String,
    fragment_charge: i64,
    fragment_number: i64,
    loss_type: String,
}

/// A float column; Carafe/pandas emit float32, DIA-NN sometimes float64.
enum FloatColumn<'a> {
    F32(&'a Float32Array),
    F64(&'a Float64Array),
}

/// An int column; Carafe/pandas emit int32, DIA-NN sometimes int64.
enum IntColumn<'a> {
    I32(&'a Int32Array),
    I64(&'a Int64Array),
}

/// A string column, large (common in parquet files) or plain.
enum StringColumn<'a> {
    Large(&'a LargeStringArray),
    Plain(&'a StringArray),
}

fn column<'a>(
    batch: &'a arrow::record_batch::RecordBatch,
    name: &str,
) -> Result<&'a dyn Array, DiannReadingError> {
    batch
        .column_by_name(name)
        .map(|column| column.as_ref())
        .ok_or_else(|| DiannReadingError::Arrow(format!("Column {} not found", name)))
}

impl<'a> FloatColumn<'a> {
    fn of(
        batch: &'a arrow::record_batch::RecordBatch,
        name: &str,
    ) -> Result<Self, DiannReadingError> {
        let column = column(batch, name)?.as_any();
        if let Some(array) = column.downcast_ref::<Float32Array>() {
            Ok(Self::F32(array))
        } else if let Some(array) = column.downcast_ref::<Float64Array>() {
            Ok(Self::F64(array))
        } else {
            Err(DiannReadingError::Arrow(format!(
                "Column {} is not a float array",
                name
            )))
        }
    }

    /// Null reads as zero.
    fn get(&self, row: usize) -> f32 {
        match self {
            Self::F32(array) if array.is_valid(row) => array.value(row),
            Self::F64(array) if array.is_valid(row) => array.value(row) as f32,
            _ => 0.0,
        }
    }
}

impl<'a> IntColumn<'a> {
    fn of(
        batch: &'a arrow::record_batch::RecordBatch,
        name: &str,
    ) -> Result<Self, DiannReadingError> {
        let column = column(batch, name)?.as_any();
        if let Some(array) = column.downcast_ref::<Int64Array>() {
            Ok(Self::I64(array))
        } else if let Some(array) = column.downcast_ref::<Int32Array>() {
            Ok(Self::I32(array))
        } else {
            Err(DiannReadingError::Arrow(format!(
                "Column {} is not an int array",
                name
            )))
        }
    }

    /// Null reads as zero.
    fn get(&self, row: usize) -> i64 {
        match self {
            Self::I32(array) if array.is_valid(row) => i64::from(array.value(row)),
            Self::I64(array) if array.is_valid(row) => array.value(row),
            _ => 0,
        }
    }
}

impl<'a> StringColumn<'a> {
    fn of(
        batch: &'a arrow::record_batch::RecordBatch,
        name: &str,
    ) -> Result<Self, DiannReadingError> {
        let column = column(batch, name)?.as_any();
        if let Some(array) = column.downcast_ref::<LargeStringArray>() {
            Ok(Self::Large(array))
        } else if let Some(array) = column.downcast_ref::<StringArray>() {
            Ok(Self::Plain(array))
        } else {
            Err(DiannReadingError::Arrow(format!(
                "Column {} is not a string array",
                name
            )))
        }
    }

    /// Null reads as empty.
    fn get(&self, row: usize) -> &'a str {
        match self {
            Self::Large(array) if array.is_valid(row) => array.value(row),
            Self::Plain(array) if array.is_valid(row) => array.value(row),
            _ => "",
        }
    }
}

/// One record batch's columns, read row by row without copying them out.
struct BatchColumns<'a> {
    modified_sequences: StringColumn<'a>,
    stripped_sequences: StringColumn<'a>,
    precursor_charges: IntColumn<'a>,
    rts: FloatColumn<'a>,
    /// `None` without the column, or when it is all null.
    ims: Option<FloatColumn<'a>>,
    precursor_mzs: FloatColumn<'a>,
    product_mzs: FloatColumn<'a>,
    relative_intensities: FloatColumn<'a>,
    fragment_types: StringColumn<'a>,
    fragment_charges: IntColumn<'a>,
    fragment_numbers: IntColumn<'a>,
    fragment_loss_types: StringColumn<'a>,
    protein_groups: StringColumn<'a>,
    decoys: IntColumn<'a>,
    precursor_ids: Option<StringColumn<'a>>,
}

impl<'a> BatchColumns<'a> {
    fn of(batch: &'a arrow::record_batch::RecordBatch) -> Result<Self, DiannReadingError> {
        Ok(Self {
            modified_sequences: StringColumn::of(batch, "Modified.Sequence")?,
            stripped_sequences: StringColumn::of(batch, "Stripped.Sequence")?,
            precursor_charges: IntColumn::of(batch, "Precursor.Charge")?,
            rts: FloatColumn::of(batch, "RT")?,
            ims: batch
                .column_by_name("IM")
                .filter(|column| !column.data_type().is_null())
                .map(|_| FloatColumn::of(batch, "IM"))
                .transpose()?,
            precursor_mzs: FloatColumn::of(batch, "Precursor.Mz")?,
            product_mzs: FloatColumn::of(batch, "Product.Mz")?,
            relative_intensities: FloatColumn::of(batch, "Relative.Intensity")?,
            fragment_types: StringColumn::of(batch, "Fragment.Type")?,
            fragment_charges: IntColumn::of(batch, "Fragment.Charge")?,
            fragment_numbers: IntColumn::of(batch, "Fragment.Series.Number")?,
            fragment_loss_types: StringColumn::of(batch, "Fragment.Loss.Type")?,
            protein_groups: StringColumn::of(batch, "Protein.Group")?,
            decoys: IntColumn::of(batch, "Decoy")?,
            precursor_ids: StringColumn::of(batch, "Precursor.Id").ok(),
        })
    }

    fn precursor(&self, row: usize) -> ParquetPrecursor {
        ParquetPrecursor {
            modified_sequence: self.modified_sequences.get(row).to_owned(),
            stripped_sequence: self.stripped_sequences.get(row).to_owned(),
            charge: self.precursor_charges.get(row),
            rt: self.rts.get(row),
            im: self
                .ims
                .as_ref()
                .and_then(|ims| crate::models::target::measured_mobility(ims.get(row))),
            mz: self.precursor_mzs.get(row),
            protein_group: self.protein_groups.get(row).to_owned(),
            decoy: self.decoys.get(row),
            id: self
                .precursor_ids
                .as_ref()
                .map(|ids| ids.get(row).to_owned()),
        }
    }

    fn transition(&self, row: usize) -> ParquetTransition {
        ParquetTransition {
            product_mz: self.product_mzs.get(row),
            relative_intensity: self.relative_intensities.get(row),
            fragment_type: self.fragment_types.get(row).to_owned(),
            fragment_charge: self.fragment_charges.get(row),
            fragment_number: self.fragment_numbers.get(row),
            loss_type: self.fragment_loss_types.get(row).to_owned(),
        }
    }
}

fn parse_precursor_group_from_parquet(
    id: u64,
    naming: Naming,
    precursor: &ParquetPrecursor,
    transitions: &[ParquetTransition],
    buffers: &mut ParsingBuffers,
) -> Result<(OwnedTarget<IonAnnot>, PrecursorExtras), DiannPrecursorParsingError> {
    let mobility = precursor.im;
    // RT is in minutes in parquet format, convert to seconds
    let rt_seconds = precursor.rt * 60.0;
    let precursor_mz = f64::from(precursor.mz);
    let precursor_charge: u8 =
        precursor
            .charge
            .try_into()
            .map_err(|e: std::num::TryFromIntError| {
                error!("Failed to convert PrecursorCharge to u8: {:?}", e);
                DiannPrecursorParsingError::IonOverCapacity
            })?;

    // Extract fragment information
    let mut fragment_mzs = Vec::with_capacity(transitions.len());
    buffers.fragment_labels.clear();
    let mut rel_intensities = Vec::with_capacity(transitions.len());
    let mut unknown_ions = UnknownIonCounter::default();

    for (i, transition) in transitions.iter().enumerate() {
        let fragment_mz = f64::from(transition.product_mz);
        let frag_charge: u8 =
            transition
                .fragment_charge
                .try_into()
                .map_err(|e: std::num::TryFromIntError| {
                    error!("Failed to convert FragmentCharge to u8: {:?}", e);
                    DiannPrecursorParsingError::IonOverCapacity
                })?;
        let rel_intensity = transition.relative_intensity;

        // Check for loss type - warn if not "noloss" or "unknown"
        if transition.loss_type != "noloss" && transition.loss_type != "unknown" {
            warn!(
                "Unsupported fragment loss type '{}' at row {}; falling back to calling it an unknown ion",
                transition.loss_type, i
            );

            let ion_annot = unknown_ions
                .next_unknown(frag_charge as i8)
                .map_err(DiannPrecursorParsingError::ion(i))?;
            buffers.fragment_labels.push(ion_annot);
            fragment_mzs.push(fragment_mz);
            rel_intensities.push((ion_annot, rel_intensity));
            continue;
        }

        let frag_char = transition.fragment_type.chars().next().ok_or_else(|| {
            error!(
                "Empty FragmentType at row {}; cannot parse ion annotation",
                i
            );
            DiannPrecursorParsingError::EmptyIonString
        })?;

        let frag_num = transition.fragment_number.try_into().map_err(|_| {
            error!(
                "Invalid fragment number (I expect all of then < 255): {}",
                transition.fragment_number
            );
            DiannPrecursorParsingError::IonOverCapacity
        })?;

        let ion_annot = IonAnnot::try_new(frag_char, Some(frag_num), frag_charge as i8, 0)
            .map_err(DiannPrecursorParsingError::ion(i))?;

        buffers.fragment_labels.push(ion_annot);
        fragment_mzs.push(fragment_mz);
        rel_intensities.push((ion_annot, rel_intensity));
    }

    let is_decoy = match precursor.decoy {
        0 => false,
        1 => true,
        other => {
            error!("Unexpected Decoy value: {}", other);
            return Err(DiannPrecursorParsingError::Other);
        }
    };

    let precursor_extras = PrecursorExtras {
        analyte: crate::chemistry::analyte::Analyte::from_sequence_fields(
            &precursor.modified_sequence,
            &precursor.stripped_sequence,
        )
        .map_err(DiannPrecursorParsingError::Chemistry)?,
        entry_name: precursor.id.clone(),
        protein_id: precursor.protein_group.clone(),
        is_decoy,
        relative_intensities: rel_intensities,
    };

    let eg = OwnedTarget::builder()
        .id(naming.id_for(id, precursor.id.as_deref(), &precursor.modified_sequence)?)
        .maybe_mobility_ook0(mobility)
        .rt_value(rt_seconds)
        .fragment_labels(buffers.fragment_labels.as_slice().into())
        .fragment_mzs(fragment_mzs)
        .precursor_labels(tiny_vec![0])
        .precursor(precursor_mz, precursor_charge)
        .try_build()
        .unwrap();

    Ok((eg, precursor_extras))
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
        assert!((mgrysgk.mobility_ook0().unwrap() - 0.7825).abs() < 0.001);

        let hgdtgrr = &elution_groups[0].0;
        assert_eq!(hgdtgrr.fragment_count(), 4);
        assert!((hgdtgrr.rt_seconds() - 3.51 * 60.).abs() < 0.01);
        assert!((hgdtgrr.mobility_ook0().unwrap() - 0.7709).abs() < 0.001);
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
