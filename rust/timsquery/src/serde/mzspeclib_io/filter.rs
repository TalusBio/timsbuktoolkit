use std::cell::Cell;
use std::fs::File;
use std::io::{
    self,
    BufRead,
    BufReader,
    BufWriter,
    Read,
    Seek,
    SeekFrom,
    Write,
};
use std::path::Path;
use std::str::FromStr;

use flate2::Compression;
use flate2::bufread::MultiGzDecoder;
use flate2::write::GzEncoder;
use mzannotate::mzspeclib::record::{
    AttributeView,
    RecordError,
    ScopeId,
};
use rusqlite::{
    Connection,
    OptionalExtension,
    params,
};
use sha2::{
    Digest,
    Sha256,
};
use tempfile::NamedTempFile;

use crate::models::RtAxis;

use super::{
    AnalyteTarget,
    AttributeValue,
    EXPERIMENTAL_PRECURSOR_MZ,
    ISOLATION_WINDOW_TARGET_MZ,
    LIBRARY_RT_RANGE,
    MSSPECULATOR_DECOY_GROUP,
    MzSpecLibLibrary,
    ParamValue,
    RELATED_SPECTRUM_KEYS,
    SELECTED_ION_MZ,
    SpectrumRecord,
    Value,
    analyte_precursor_mz,
    explicit_precursor_mz,
    is_gzip,
    ms_accession,
    normalized_rt_axis,
    ontologies,
    record_rt,
    recorded_rt_ranges,
    subsumes_decoy,
};

const BUFFER_BYTES: usize = 1024 * 1024;
const SECTION_BYTES_MAX: usize = 16 * BUFFER_BYTES;
const LIBRARY_TAG: &str = "<mzSpecLib>";
const SPECTRUM_PREFIX: &str = "<Spectrum=";
const PROGRESS_INTERVAL: u64 = 1_000_000;

#[derive(Debug, Clone, Copy)]
pub struct PrecursorMzRange {
    lower: f64,
    upper: f64,
}

impl FromStr for PrecursorMzRange {
    type Err = FilterLibraryError;

    fn from_str(text: &str) -> Result<Self, Self::Err> {
        let (lower, upper) = text.split_once(':').ok_or(FilterLibraryError::Range)?;
        let lower: f64 = lower.parse().map_err(|_| FilterLibraryError::Range)?;
        let upper: f64 = upper.parse().map_err(|_| FilterLibraryError::Range)?;
        if lower.is_finite() && upper.is_finite() && lower <= upper {
            Ok(Self { lower, upper })
        } else {
            Err(FilterLibraryError::Range)
        }
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub struct FilterCounts {
    pub kept: u64,
    pub total: u64,
}

#[derive(Debug, thiserror::Error)]
pub enum FilterLibraryError {
    #[error("expected an inclusive precursor m/z range LO:HI with finite bounds and LO <= HI")]
    Range,
    #[error("unsupported library format: expected mzSpecLib text, plain or .gz")]
    Format,
    #[error("mzSpecLib clusters may refer to removed spectra and cannot be filtered")]
    Cluster,
    #[error("spectrum {key}: {reason}")]
    Spectrum { key: u32, reason: String },
    #[error("precursor m/z filter splits decoy group {0}")]
    SplitGroup(u64),
    #[error("spectrum {key} has a dangling related spectrum key {related_key} after filtering")]
    DanglingRelatedKey { key: u32, related_key: u32 },
    #[error("unsupported spectrum key reference: {0}")]
    UnsupportedKeyReference(&'static str),
    #[error("mzSpecLib header: {0}")]
    Header(String),
    #[error("mzSpecLib parse error: {0}")]
    Parse(#[from] RecordError),
    #[error("decoy group index: {0}")]
    Index(#[from] rusqlite::Error),
    #[error(transparent)]
    Io(#[from] io::Error),
}

/// Stream mzSpecLib text to a temporary file and publish it after all groups pass validation.
/// Provenance hashes the source file's exact bytes, including compression if present.
///
/// The output header records the applied range and the library-RT extent of every spectrum
/// read, kept or not, widened by any extent the input already recorded. That extent is known
/// only after the last spectrum, so the spectra are staged first and the header is written in
/// front of them: as its own gzip member when the input is gzipped.
///
/// # Errors
/// Returns an error for unsupported input, a split group, or a read/write failure.
pub fn filter_mzspeclib(
    input: &Path,
    output: &Path,
    range: PrecursorMzRange,
    progress: impl FnMut(FilterCounts),
) -> Result<FilterCounts, FilterLibraryError> {
    let source = File::open(input)?;
    let mut fingerprint_source = source.try_clone()?;
    let mut raw = BufReader::with_capacity(BUFFER_BYTES, source);
    let gzip = is_gzip(&mut raw)?;
    let mut decoded: Box<dyn BufRead> = if gzip {
        Box::new(BufReader::with_capacity(
            BUFFER_BYTES,
            MultiGzDecoder::new(raw),
        ))
    } else {
        Box::new(raw)
    };
    let prefix = read_header(&mut decoded)?;
    let budget = Cell::new(SECTION_BYTES_MAX);
    let decoded = BoundedReader {
        reader: decoded,
        budget: &budget,
    };

    // The decoder keeps its buffered prefix. Restore the shared file offset
    // before it reads any more from disk.
    let position = fingerprint_source.stream_position()?;
    let mut hasher = Sha256::new();
    fingerprint_source.rewind()?;
    io::copy(
        &mut BufReader::with_capacity(BUFFER_BYTES, &mut fingerprint_source),
        &mut hasher,
    )?;
    fingerprint_source.seek(SeekFrom::Start(position))?;
    let fingerprint = format!("{:x}", hasher.finalize());

    let output_dir = output
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let mut parser = MzSpecLibLibrary::open(
        io::Cursor::new(prefix.text.as_bytes()).chain(decoded),
        Some(input.to_path_buf()),
        ontologies(),
    )?;
    let header = parser.header();
    reject_key_references(header.attributes(), false)?;
    for set in header.attribute_sets() {
        reject_key_references(set.attributes(), false)?;
    }
    // Two new groups: the range, then the RT extent.
    let group = header
        .attributes()
        .iter()
        .filter_map(|attr| attr.group_id())
        .map(|group| group.number())
        .max()
        .unwrap_or(0)
        .checked_add(1)
        .filter(|group| {
            group
                .checked_add(1)
                .is_some_and(|last| u32::try_from(last).is_ok())
        })
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "no free library attribute group",
            )
        })?;
    let recorded = recorded_rt_ranges(header).map_err(FilterLibraryError::Header)?;
    let index_file = NamedTempFile::new_in(output_dir)?;
    let mut spectra = NamedTempFile::new_in(output_dir)?;
    let (counts, seen_rt_range) = encoded(spectra.as_file_mut(), gzip, |writer| {
        filter_records(
            &mut parser,
            writer,
            index_file.path(),
            &budget,
            prefix.text.len() - prefix.header_end,
            range,
            progress,
        )
    })?;
    let library_rt_range = recorded
        .iter()
        .map(|recorded| recorded.range)
        .chain(seen_rt_range)
        .reduce(|(lo, hi), (lower, upper)| (lo.min(lower), hi.max(upper)));
    let replaced: Vec<u64> = recorded.iter().map(|recorded| recorded.group).collect();
    let mut staged = NamedTempFile::new_in(output_dir)?;
    encoded(staged.as_file_mut(), gzip, |writer| {
        prefix.write(
            writer,
            group,
            range,
            &fingerprint,
            library_rt_range,
            &replaced,
        )?;
        Ok(())
    })?;
    spectra.rewind()?;
    io::copy(spectra.as_file_mut(), staged.as_file_mut())?;
    staged.persist(output).map_err(|error| error.error)?;
    Ok(counts)
}

/// Run `write` against `file`, gzip-encoded as one member when `gzip`, then flush.
fn encoded<T>(
    file: &mut File,
    gzip: bool,
    write: impl FnOnce(&mut dyn Write) -> Result<T, FilterLibraryError>,
) -> Result<T, FilterLibraryError> {
    let mut buffered = BufWriter::with_capacity(BUFFER_BYTES, file);
    let written = if gzip {
        let mut writer = GzEncoder::new(&mut buffered, Compression::fast());
        let written = write(&mut writer)?;
        writer.finish()?;
        written
    } else {
        write(&mut buffered)?
    };
    buffered.flush()?;
    Ok(written)
}

struct HeaderPrefix {
    text: String,
    header_end: usize,
    attribute_end: usize,
}

fn read_header(reader: &mut impl BufRead) -> Result<HeaderPrefix, FilterLibraryError> {
    let mut text = String::with_capacity(4096);
    let mut line = String::with_capacity(256);
    let library_tag_bytes_max = u64::try_from(LIBRARY_TAG.len() + 2).expect("tag length fits u64");
    Read::by_ref(reader)
        .take(library_tag_bytes_max)
        .read_line(&mut line)
        .map_err(|error| {
            if error.kind() == io::ErrorKind::InvalidData {
                FilterLibraryError::Format
            } else {
                error.into()
            }
        })?;
    if line.trim_end_matches(['\r', '\n']) != LIBRARY_TAG {
        return Err(FilterLibraryError::Format);
    }
    text.push_str(&line);
    let line_bytes_max = u64::try_from(SECTION_BYTES_MAX + 1).expect("section limit fits u64");
    let mut first_set = None;
    let header_end = loop {
        line.clear();
        let start = text.len();
        if Read::by_ref(reader)
            .take(line_bytes_max)
            .read_line(&mut line)?
            == 0
        {
            break start;
        }
        if line.starts_with(SPECTRUM_PREFIX) {
            check_section_size(line.len())?;
            text.push_str(&line);
            break start;
        }
        check_section_size(start + line.len())?;
        text.push_str(&line);
        if line.starts_with("<Cluster") {
            return Err(FilterLibraryError::Cluster);
        }
        if line.starts_with("<AttributeSet ") {
            first_set.get_or_insert(start);
        }
    };
    Ok(HeaderPrefix {
        text,
        header_end,
        attribute_end: first_set.unwrap_or(header_end),
    })
}

impl HeaderPrefix {
    /// The input header with the range appended as attribute group `group`
    /// and `library_rt_range`, when known, as group `group + 1`. The groups in
    /// `replaced` held the input's recorded RT extents, which the new one
    /// covers, so they are left out.
    fn write(
        &self,
        writer: &mut dyn Write,
        group: u64,
        range: PrecursorMzRange,
        fingerprint: &str,
        library_rt_range: Option<(f32, f32)>,
        replaced: &[u64],
    ) -> io::Result<()> {
        let (library, sets) = self.text[..self.header_end].split_at(self.attribute_end);
        let newline = if library.starts_with("<mzSpecLib>\r\n") {
            "\r\n"
        } else {
            "\n"
        };
        let replaced: Vec<String> = replaced.iter().map(|group| format!("[{group}]")).collect();
        let library: String = library
            .split_inclusive('\n')
            .filter(|line| !replaced.iter().any(|tag| line.starts_with(tag.as_str())))
            .collect();
        writer.write_all(library.as_bytes())?;
        if !library.ends_with('\n') {
            writer.write_all(newline.as_bytes())?;
        }
        write!(
            writer,
            "[{group}]MS:1003275|other attribute name=timsseek:precursor_mz_filter{newline}\
             [{group}]MS:1003276|other attribute value={}:{} source_sha256={fingerprint}{newline}",
            range.lower, range.upper,
        )?;
        if let Some((lower, upper)) = library_rt_range {
            let group = group + 1;
            write!(
                writer,
                "[{group}]MS:1003275|other attribute name={LIBRARY_RT_RANGE}{newline}\
                 [{group}]MS:1003276|other attribute value={lower}:{upper}{newline}",
            )?;
        }
        writer.write_all(sets.as_bytes())
    }
}

fn filter_records(
    parser: &mut MzSpecLibLibrary<'_, impl BufRead>,
    output: &mut dyn Write,
    index_path: &Path,
    budget: &Cell<usize>,
    first_tag_bytes: usize,
    range: PrecursorMzRange,
    mut progress: impl FnMut(FilterCounts),
) -> Result<(FilterCounts, Option<(f32, f32)>), FilterLibraryError> {
    let mut index = Connection::open(index_path)?;
    index.execute_batch(
        "PRAGMA journal_mode=OFF;
         PRAGMA cache_size=-8192;
         CREATE TABLE spectra (
             key INTEGER PRIMARY KEY, kept INTEGER NOT NULL, has_group INTEGER NOT NULL
         );
         CREATE TABLE groups (id INTEGER PRIMARY KEY, kept INTEGER NOT NULL);
         CREATE TABLE links (
             source INTEGER PRIMARY KEY, target INTEGER NOT NULL, supplies_group INTEGER NOT NULL
         );",
    )?;
    let transaction = index.transaction()?;
    let mut spectrum_insert = transaction.prepare("INSERT INTO spectra VALUES (?1, ?2, ?3)")?;
    let mut link_insert = transaction.prepare("INSERT INTO links VALUES (?1, ?2, ?3)")?;
    let mut group_insert = transaction.prepare(
        "INSERT INTO groups VALUES (?1, ?2) ON CONFLICT (id) DO UPDATE SET
         kept = excluded.kept WHERE groups.kept = excluded.kept",
    )?;
    let normalized_axis = normalized_rt_axis(parser.header());
    let mut reader = parser.reader();
    let mut frame = reader.empty_frame();
    let mut counts = FilterCounts::default();
    let mut rt_range: Option<(f32, f32)> = None;
    loop {
        // The parser buffers the full first tag and the prefix of each later tag.
        // Allow a prefix of lookahead, then check the frame without that prefix.
        let buffered = if counts.total == 0 {
            first_tag_bytes
        } else {
            SPECTRUM_PREFIX.len()
        };
        budget.set(SECTION_BYTES_MAX - buffered + SPECTRUM_PREFIX.len());
        if !reader.read_frame_into(&mut frame)? {
            break;
        }
        check_section_size(frame.raw_text().len())?;
        if frame.raw_text().contains("\n<Cluster") {
            return Err(FilterLibraryError::Cluster);
        }
        let record = frame.record()?;
        let key = record
            .key()
            .expect("parsed spectrum frame begins with a spectrum key");
        let SpectrumFields {
            mz,
            direct_group,
            related_key,
            rt,
        } = spectrum_filter_fields(record, key, &normalized_axis)?;
        if let Some(rt) = rt {
            rt_range = Some(rt_range.map_or((rt, rt), |(lo, hi)| (lo.min(rt), hi.max(rt))));
        }
        let kept = (range.lower..=range.upper).contains(&mz);
        let group = direct_group.or_else(|| related_key.map(u64::from));
        spectrum_insert
            .execute(params![key, kept, group.is_some()])
            .map_err(|error| {
                if error.sqlite_error_code() == Some(rusqlite::ErrorCode::ConstraintViolation) {
                    spectrum_error(key, "duplicate spectrum key")
                } else {
                    error.into()
                }
            })?;
        // SQLite integers are signed. Keep all 64 bits for equality.
        if let Some(group) = group
            && group_insert.execute(params![i64::from_ne_bytes(group.to_ne_bytes()), kept])? == 0
        {
            return Err(FilterLibraryError::SplitGroup(group));
        }
        if let Some(related_key) = related_key {
            link_insert.execute(params![key, related_key, direct_group.is_none()])?;
        }
        if kept {
            output.write_all(record.raw_text().as_bytes())?;
            counts.kept += 1;
        }
        counts.total += 1;
        if counts.total.is_multiple_of(PROGRESS_INTERVAL) {
            progress(counts);
        }
    }
    drop(spectrum_insert);
    drop(group_insert);
    drop(link_insert);
    validate_related_groups(&transaction)?;
    transaction.commit()?;
    Ok((counts, rt_range))
}

fn validate_related_groups(index: &Connection) -> Result<(), FilterLibraryError> {
    // A reference supplies the target's group only if the source uses that
    // group and the target has no declared group of its own.
    let split: Option<u32> = index
        .query_row(
            "SELECT links.target FROM links
         JOIN spectra AS source ON source.key = links.source
         JOIN spectra AS target ON target.key = links.target
         WHERE links.supplies_group AND NOT target.has_group
           AND source.kept <> target.kept
         LIMIT 1",
            [],
            |row| row.get(0),
        )
        .optional()?;
    if let Some(key) = split {
        return Err(FilterLibraryError::SplitGroup(u64::from(key)));
    }
    let mismatch = index
        .query_row(
            "SELECT links.source, links.target FROM links
             JOIN spectra AS source ON source.key = links.source
             LEFT JOIN spectra AS target ON target.key = links.target
             WHERE source.kept AND (target.key IS NULL OR NOT target.kept)
         LIMIT 1",
            [],
            |row| Ok((row.get(0)?, row.get(1)?)),
        )
        .optional()?;
    match mismatch {
        Some((key, related_key)) => {
            Err(FilterLibraryError::DanglingRelatedKey { key, related_key })
        }
        None => Ok(()),
    }
}

struct SpectrumFields {
    mz: f64,
    direct_group: Option<u64>,
    related_key: Option<u32>,
    /// The library RT the search reader would store for this spectrum.
    rt: Option<f32>,
}

fn spectrum_filter_fields(
    record: &SpectrumRecord<'_>,
    key: u32,
    normalized_axis: &RtAxis,
) -> Result<SpectrumFields, FilterLibraryError> {
    let attrs = record.attributes()?;
    reject_key_references(attrs, true)?;
    for scope in record
        .scopes()
        .filter(|scope| !matches!(scope.id(), ScopeId::Spectrum(_)))
    {
        reject_key_references(scope.local_attributes(), false)?;
    }
    if let Some(error) = record.resolution_diagnostics()?.next() {
        return Err(spectrum_error(key, error.to_string()));
    }
    let mut selected = None;
    let mut isolation = None;
    for attr in attrs.iter().filter(|attr| attr.group_id().is_none()) {
        match attr.accession() {
            Some(SELECTED_ION_MZ) => {
                let value: AttributeValue = attr
                    .raw_value()
                    .parse()
                    .map_err(|error| spectrum_error(key, format!("selected ion m/z: {error}")))?;
                selected =
                    Some(value.scalar().to_f64().map_err(|error| {
                        spectrum_error(key, format!("selected ion m/z: {error}"))
                    })?);
            }
            Some(EXPERIMENTAL_PRECURSOR_MZ | ISOLATION_WINDOW_TARGET_MZ) => {
                let value: AttributeValue = attr.raw_value().parse().map_err(|error| {
                    spectrum_error(key, format!("isolation window m/z: {error}"))
                })?;
                isolation = Some(value.scalar().to_f32().map_err(|error| {
                    spectrum_error(key, format!("isolation window m/z: {error}"))
                })?);
            }
            _ => {}
        }
    }
    let mz = if let Some(mz) = explicit_precursor_mz(selected, isolation) {
        mz
    } else {
        let peptidoform = match record.analytes()? {
            [analyte] => match &analyte.target {
                AnalyteTarget::PeptidoformIon(ion) => Some(ion),
                AnalyteTarget::MolecularFormula(_) | AnalyteTarget::Unknown(_) => None,
            },
            [] => None,
            _ => return Err(spectrum_error(key, "multiple analytes")),
        };
        analyte_precursor_mz(peptidoform).unwrap_or(0.0)
    };
    if !mz.is_finite() || mz <= 0.0 {
        return Err(spectrum_error(
            key,
            "search reader has no positive finite precursor m/z",
        ));
    }

    let related_key = related_spectrum_key(attrs, key)?;
    let direct_group = direct_spectrum_group(attrs, key)?;
    if direct_group.is_none() && related_key.is_none() {
        for attr in attrs.by_accession(mzcv::curie!(MS:1003072)) {
            if let Some(accession) = ms_accession(attr.raw_value().trim_matches('"')) {
                match subsumes_decoy(accession) {
                    Some(false) => {}
                    Some(true) => {
                        return Err(spectrum_error(key, "shipped decoy has no decoy group"));
                    }
                    None => {
                        return Err(spectrum_error(
                            key,
                            format!("unknown spectrum origin type MS:{accession}"),
                        ));
                    }
                }
            }
        }
    }
    let rt = record_rt(record, normalized_axis)
        .map_err(|error| spectrum_error(key, format!("{error:?}")))?
        .map(|rt| rt.value.0);
    Ok(SpectrumFields {
        mz,
        direct_group,
        related_key,
        rt,
    })
}

fn direct_spectrum_group(
    attrs: AttributeView<'_>,
    key: u32,
) -> Result<Option<u64>, FilterLibraryError> {
    let mut custom = attrs.custom_values(MSSPECULATOR_DECOY_GROUP);
    if let Some(property) = custom.next() {
        let value = property.values().next();
        if property.is_ambiguous()
            || custom.next().is_some()
            || property
                .name()
                .group()
                .is_some_and(|group| group.len() != 2)
        {
            return Err(spectrum_error(key, "ambiguous msspeculator:decoy_group"));
        }
        let value = value.expect("unambiguous custom property has one value");
        let group = match value.raw_value().parse::<AttributeValue>() {
            Ok(AttributeValue::Scalar(Value::Int(number))) => u64::try_from(number).ok(),
            Ok(AttributeValue::Scalar(Value::String(text))) => text.parse().ok(),
            _ => None,
        }
        .ok_or_else(|| spectrum_error(key, "msspeculator:decoy_group must be an integer"))?;
        return Ok(Some(group));
    }
    Ok(None)
}

fn related_spectrum_key(
    attrs: AttributeView<'_>,
    key: u32,
) -> Result<Option<u32>, FilterLibraryError> {
    let mut related = attrs.by_accession(RELATED_SPECTRUM_KEYS);
    let Some(attribute) = related.next() else {
        return Ok(None);
    };
    if related.next().is_some()
        || attribute.group().is_some_and(|group| {
            group.iter().any(|attr| {
                !matches!(
                    attr.accession(),
                    Some(RELATED_SPECTRUM_KEYS) | Some(mzcv::curie!(MS:1003261))
                )
            })
        })
    {
        return Err(spectrum_error(key, "ambiguous related spectrum keys"));
    }
    let related_key = attribute
        .raw_value()
        .trim_matches('"')
        .parse()
        .map_err(|_| {
            spectrum_error(
                key,
                "related spectrum keys must name one numeric spectrum key",
            )
        })?;
    Ok(Some(related_key))
}

fn reject_key_references(
    attrs: AttributeView<'_>,
    allow_related: bool,
) -> Result<(), FilterLibraryError> {
    for attribute in attrs {
        let name = match attribute.accession() {
            Some(RELATED_SPECTRUM_KEYS) if !allow_related => "MS:1003259|related spectrum keys",
            Some(mzcv::curie!(MS:1003263)) => "MS:1003263|similar spectrum keys",
            Some(mzcv::curie!(MS:1003268)) => "MS:1003268|spectrum cluster member spectrum keys",
            Some(mzcv::curie!(MS:1003298)) => "MS:1003298|contributing replicate spectrum keys",
            _ => continue,
        };
        return Err(FilterLibraryError::UnsupportedKeyReference(name));
    }
    Ok(())
}

fn section_size_error() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "mzSpecLib header or spectrum exceeds 16 MiB",
    )
}

fn check_section_size(bytes: usize) -> io::Result<()> {
    if bytes > SECTION_BYTES_MAX {
        return Err(section_size_error());
    }
    Ok(())
}

fn spectrum_error(key: u32, reason: impl Into<String>) -> FilterLibraryError {
    FilterLibraryError::Spectrum {
        key,
        reason: reason.into(),
    }
}

struct BoundedReader<'a, R> {
    reader: R,
    budget: &'a Cell<usize>,
}

impl<R: BufRead> Read for BoundedReader<'_, R> {
    fn read(&mut self, target: &mut [u8]) -> io::Result<usize> {
        let size = self.fill_buf()?.read(target)?;
        self.consume(size);
        Ok(size)
    }
}

impl<R: BufRead> BufRead for BoundedReader<'_, R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let bytes = self.reader.fill_buf()?;
        let budget = self.budget.get();
        if budget == 0 && !bytes.is_empty() {
            return Err(section_size_error());
        }
        Ok(&bytes[..bytes.len().min(budget)])
    }

    fn consume(&mut self, size: usize) {
        self.budget.set(self.budget.get() - size);
        self.reader.consume(size);
    }
}
