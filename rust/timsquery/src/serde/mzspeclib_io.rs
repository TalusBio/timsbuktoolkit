//! mzSpecLib, read through [`mzannotate`].
//!
//! The parse is not ours. What is ours is the mapping onto the arena, and that
//! mapping is where the formats differ: the exports we have seen disagree on
//! which term carries the precursor m/z, whether a retention time is declared
//! at all, and which mobility term they use. Every field below is a ladder over
//! those spellings rather than a single lookup.
//!
//! Peaks split three ways. A peak whose annotation resolves to one representable
//! ion is stored at its theoretical m/z; a peak that resolves but cannot be
//! spelled as an [`IonAnnot`] gets an unknown label at the same theoretical m/z;
//! a peak annotated several ways at once is skipped, having no one theoretical
//! mass to be stored at.
//!
//! An unannotated peak is the case the caller decides, through
//! [`UnannotatedPeaks`]: an arena mixing observed and theoretical masses is
//! invisible downstream, so storing one at its observed m/z is a decision stated
//! before the read rather than a fallback taken during it. The decision is only
//! ever reached for a library that annotates nothing, because mzPAF's `?` -- the
//! writer marking a peak noise -- arrives as the same empty annotation list a
//! file with no annotation column produces. The reader classifies that property
//! in a preflight pass, so spectrum order cannot change library semantics.
//!
//! Finding that theoretical m/z is itself a ladder, because the exports differ
//! again: the composition when the annotation carries one, the mzPAF mass-error
//! suffix when it does not, and the peak's own m/z when the spectrum declares
//! its masses calculated rather than measured. See [`theoretical_mz`].
//!
//! What a library loses on the way in is counted rather than logged per row,
//! and reported once. A field being absent and a field being unreadable are
//! different, and the counts are what tell them apart; see [`Degradation`].

use std::collections::HashSet;
use std::io::{
    self,
    BufRead,
    BufReader,
    Read,
};
use std::path::Path;

use crate::models::{
    RtAxis,
    RtCoordinate,
};
use micromzpaf::{
    IonAnnot,
    IonSeriesOrdinal,
    NeutralLoss,
    UnknownIonCounter,
};
use mzannotate::fragment::{
    Fragment,
    FragmentType,
};
use mzannotate::mzdata::params::{
    ControlledVocabulary,
    ParamValue,
    Value,
};
use mzannotate::mzdata::prelude::PeakCollection;
use mzannotate::mzspeclib::record::{
    HeaderView,
    MzSpecLibLibrary,
    SpectrumRecord,
};
use mzannotate::mzspeclib::{
    AnalyteTarget,
    Attribute,
    AttributeValue,
    EntryType,
    MzSpecLibTextParser,
};
use mzannotate::spectrum::AnnotatedSpectrum;
use mzcore::prelude::IsAminoAcid;

use mzcore::chemistry::{
    AmbiguousMolecule,
    MassMode,
    MolecularCharge,
    Molecule,
};
use tracing::warn;

use super::library_file::{
    TargetReadingError,
    TargetTable,
};
use super::psims_origin_type;
use crate::chemistry::ontologies;
use crate::models::capabilities::{
    LoadPolicy,
    UnannotatedPeaks,
};
use crate::models::{
    OwnedSourceId,
    Row,
    TargetCapabilities,
    TargetColumnsBuilder,
};

/// What the parser yields. `MzSpecLibTextParser`'s `Iterator::Item` fixes the
/// mass-output mode, so nothing downstream of it is generic over one.
type Spectrum = AnnotatedSpectrum<mzcore::chemistry::OutputMolecularFormula>;

/// One peak annotation, in the same fixed mode.
type Annotation = Fragment<mzcore::chemistry::OutputMolecularFormula>;

// ── The controlled vocabulary ────────────────────────────────────────────────
//
// Every bare `u32` accession in this file is a PSI-MS accession, and comparing
// them as integers is only correct because the namespace is established first.
// There are exactly two places that establish it, and every integer downstream
// of them has already passed through one:
//
//   - `is_ms_term`, for values mzannotate flattened into an mzdata `Param`,
//     which splits the CURIE into a number and a namespace.
//   - the `MS:` prefix check in `ms_accession`, for a term arriving as text.
//
// It matters because PSI-MS and the Unit Ontology both allocate 7-digit
// accessions in overlapping ranges: UO already reaches 1010060, above every
// accession named here. No colliding term is allocated today, so this guards a
// range overlap rather than a live bug.
//
// Where the whole `Curie` survives, `mzcv::curie!` compares both halves at once
// and no constant is needed.

/// `MS:1003072|spectrum origin type`.
const SPECTRUM_ORIGIN_TYPE: u32 = 1_003_072;
/// `MS:1003065|spectrum aggregation type`, the term's other parent.
const SPECTRUM_AGGREGATION_TYPE: u32 = 1_003_065;
/// `MS:1002815|inverse reduced ion mobility`, the timsTOF mobility axis.
const INVERSE_REDUCED_MOBILITY: u32 = 1_002_815;
/// `MS:1002476|ion mobility drift time`, the drift-tube spelling.
const ION_MOBILITY_DRIFT_TIME: u32 = 1_002_476;
/// msspeculator's numeric competition group, carried as a project-defined
/// name/value pair because no PSI-MS term identifies it.
const MSSPECULATOR_DECOY_GROUP: &str = "msspeculator:decoy_group";
/// Names the scale of normalized retention times.
const RETENTION_SCALE: &str = "msspeculator:retention.normalized.scale";
/// The q-value `timsseek merge` gives a peptide over its runs.
const EXPERIMENT_QVALUE: &str = "timsseek:experiment_qvalue";
const SELECTED_ION_MZ: mzcv::Curie = mzcv::curie!(MS:1000744);
const EXPERIMENTAL_PRECURSOR_MZ: mzcv::Curie = mzcv::curie!(MS:1003208);
const ISOLATION_WINDOW_TARGET_MZ: mzcv::Curie = mzcv::curie!(MS:1000827);
const RELATED_SPECTRUM_KEYS: mzcv::Curie = mzcv::curie!(MS:1003259);

/// Library attribute (a `MS:1003275|other attribute name` /
/// `MS:1003276|other attribute value` pair) holding `LO:HI`, the library-RT
/// extent of the full library a filtered file was cut from, on the axis this
/// reader stores. [`filter_mzspeclib`] writes it; the reader starts the arena's
/// RT extent from it, so a filtered file spans what the full one does.
const LIBRARY_RT_RANGE: &str = "timsseek:library_rt_range";

/// One recorded [`LIBRARY_RT_RANGE`] and the attribute group holding it.
struct RecordedRtRange {
    group: u64,
    range: (f32, f32),
}

/// Every recorded [`LIBRARY_RT_RANGE`] in the header.
fn recorded_rt_ranges(header: HeaderView<'_>) -> Result<Vec<RecordedRtRange>, String> {
    header
        .attributes()
        .by_accession(mzcv::curie!(MS:1003275))
        .filter(|attr| attr.raw_value() == LIBRARY_RT_RANGE)
        .map(|attr| {
            let group = attr
                .group_id()
                .ok_or_else(|| format!("{LIBRARY_RT_RANGE} has no attribute group"))?;
            let value = attr
                .group()
                .and_then(|group| group.by_accession(mzcv::curie!(MS:1003276)).next())
                .ok_or_else(|| format!("{LIBRARY_RT_RANGE} has no value"))?;
            let range = parse_rt_range(value.raw_value()).ok_or_else(|| {
                format!("{LIBRARY_RT_RANGE} {:?} is not LO:HI", value.raw_value())
            })?;
            Ok(RecordedRtRange {
                group: group.number(),
                range,
            })
        })
        .collect()
}

fn parse_rt_range(text: &str) -> Option<(f32, f32)> {
    let (lower, upper) = text.split_once(':')?;
    let (lower, upper): (f32, f32) = (lower.parse().ok()?, upper.parse().ok()?);
    (lower.is_finite() && upper.is_finite() && lower <= upper).then_some((lower, upper))
}

mod filter;
pub use filter::{
    FilterCounts,
    FilterLibraryError,
    PrecursorMzRange,
    filter_mzspeclib,
};
mod write;
pub use write::{
    Fact,
    LibraryEntry,
    LibraryHeader,
    LibraryPeak,
    LibraryWriter,
    SpectraOrigin,
};

/// Whether `accession` names a decoy spectrum.
///
/// `None` for a term outside [`psims_origin_type::ALL`], which is a term this
/// build has never heard of. The caller reports those rather than reading them
/// as targets: guessing wrong on an unknown decoy subtype yields an FDR that is
/// wrong instead of absent.
///
/// The `is_a` closure was resolved against the published vocabulary by
/// `scripts/gen_psims_origin_type.py`, so this is a lookup rather than a walk.
fn subsumes_decoy(accession: u32) -> Option<bool> {
    psims_origin_type::lookup(accession).map(|term| term.decoy)
}

/// Whether this spectrum's peak m/z values are calculated rather than measured.
///
/// It decides what an annotation with no composition and no mass-error suffix
/// means. On a predicted spectrum the peak m/z already *is* the theoretical
/// mass, so the peak is usable; on an observed one there is no theoretical mass
/// to be had and the peak is skipped rather than mixed in at its observed m/z.
fn declares_theoretical_mz(accession: u32) -> bool {
    psims_origin_type::lookup(accession).is_some_and(|term| term.theoretical_mz)
}

// ── Reading a file ───────────────────────────────────────────────────────────

/// True for a file this reader should try, by extension or by first line.
///
/// The extension is spelled several ways in the wild (`.mzSpecLib.txt` in the
/// specification's own examples, `.mzspeclib.txt` elsewhere) and gzipped
/// libraries add `.gz`, so the header check is what actually decides for
/// anything unusual.
pub fn sniff_mzspeclib_library_file(path: &Path) -> bool {
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or_default()
        .to_ascii_lowercase();
    if name.contains(".mzspeclib.") {
        return true;
    }
    let Ok(reader) = open_reader(path) else {
        return false;
    };
    let mut first = String::with_capacity(64);
    reader.take(64).read_line(&mut first).is_ok() && first.trim_end() == "<mzSpecLib>"
}

/// Open `path`, transparently decompressing a gzipped library.
///
/// `.gz` is the recommended spelling for a stored library, so reading it is not
/// optional. A proteome-scale library is about 1.2 GB gzipped against 6.1 GB
/// plain.
fn open_reader(path: &Path) -> Result<Box<dyn BufRead>, TargetReadingError> {
    let file = std::fs::File::open(path).map_err(TargetReadingError::IoError)?;
    let mut input = BufReader::new(file);
    Ok(
        if is_gzip(&mut input).map_err(TargetReadingError::IoError)? {
            Box::new(BufReader::new(flate2::bufread::MultiGzDecoder::new(input)))
        } else {
            Box::new(input)
        },
    )
}

fn is_gzip(input: &mut impl BufRead) -> io::Result<bool> {
    Ok(input.fill_buf()?.starts_with(&[0x1f, 0x8b]))
}

/// Read a library into a sealed arena.
///
/// Builds the arena directly, so the decoy groups a library declares reach it.
pub fn read_mzspeclib_library_file(
    path: &Path,
    policy: LoadPolicy,
) -> Result<TargetTable, TargetReadingError> {
    read_counting_degradation(path, policy).map(|(table, _)| table)
}

/// The read itself, with the counts still in hand.
///
/// Split out so a test can assert on them: a count that is only ever warned
/// about is a count nothing checks.
fn read_counting_degradation(
    path: &Path,
    policy: LoadPolicy,
) -> Result<(TargetTable, Degradation), TargetReadingError> {
    let unannotated = if policy.unannotated == UnannotatedPeaks::KeepAll {
        UnannotatedPeaks::KeepAll
    } else if library_has_annotations(path)? {
        UnannotatedPeaks::Skip
    } else {
        policy.unannotated
    };
    let reader = open_reader(path)?;
    let mut parser = MzSpecLibLibrary::open(reader, Some(path.to_path_buf()), ontologies())
        .map_err(|e| TargetReadingError::SpeclibParse(format!("mzSpecLib header: {e}")))?;

    let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann())
        .with_precursor_filter(policy.precursor);
    for RecordedRtRange { range, .. } in recorded_rt_ranges(parser.header())
        .map_err(|e| TargetReadingError::SpeclibParse(format!("mzSpecLib header: {e}")))?
    {
        geom = geom.with_recorded_rt_range(range);
    }
    let mut frag_intens: Vec<f32> = Vec::new();
    let mut spectrum_keys = Vec::new();
    let mut source_spectrum_count: u64 = 0;
    let mut related_keys = HashSet::new();
    let mut degradation = Degradation::default();
    // Read off the header before the iterator takes the parser, which is also
    // the only place it can be read: it is what an entry declaring nothing about
    // its mass provenance falls back to.
    let library_theoretical_mz = library_declares_theoretical_mz(parser.header());
    let normalized_axis = normalized_rt_axis(parser.header());
    let spectrum_attribute_sets: HashSet<String> = parser
        .header()
        .attribute_sets()
        .filter(|s| s.entry_type() == EntryType::Spectrum)
        .map(|s| s.name().to_owned())
        .collect();
    let mut reader = parser.reader();
    let mut record = reader.empty_record();
    while reader
        .read_into(&mut record)
        .map_err(|e| TargetReadingError::SpeclibParse(e.to_string()))?
    {
        source_spectrum_count += 1;
        // Outside the acquisition: decided on the record, before its peaks are
        // converted, so a dropped spectrum is never materialized, validated or
        // counted, and its key never reaches the arena.
        let rt = record_rt(&record, &normalized_axis)?;
        let precursor_mz = record_precursor_mz(&record)
            .map_err(|e| {
                TargetReadingError::SpeclibParse(format!("spectrum {:?}: {e}", record.key()))
            })?
            .unwrap_or(0.0);
        if !geom.admits_precursor(precursor_mz, rt) {
            continue;
        }
        let spectrum = record
            .materialize()
            .map_err(|e| TargetReadingError::SpeclibParse(e.to_string()))?;
        let row = SpectrumRow::extract(
            &spectrum,
            library_theoretical_mz,
            unannotated,
            &spectrum_attribute_sets,
            &mut degradation,
        )?;
        // Dropped here, so the decoy's peaks are never pushed and its group
        // never interns.
        if !policy.decoys.accepts(row.is_decoy) {
            continue;
        }
        // Counted past that filter rather than inside the extract, because the
        // warning divides by the sealed row count and a dropped decoy is in
        // neither set. An entry the file gave peaks for and the arena got none
        // of is scored against nothing, which the per-peak counts do not say on
        // their own: they cannot distinguish a library losing a peak here and
        // there from one losing whole entries.
        if row.frags.is_empty() && !spectrum.peaks.is_empty() {
            degradation.rows_without_fragments += 1;
        }

        // SpectraST declares a link only on the decoy. Record the target key
        // so its row can receive the same group after the full file is read.
        let group = match row.declared_group {
            Some(DeclaredGroup::Direct(group)) => Some(OwnedSourceId::Numeric(group)),
            Some(DeclaredGroup::RelatedSpectrum(key)) => {
                related_keys.insert(key);
                Some(OwnedSourceId::Numeric(key as u64))
            }
            None => None,
        };
        spectrum_keys.push(row.key);

        frag_intens.extend_from_slice(&row.intensities);
        geom.push_row(Row {
            precursor_mz,
            charge: row.charge,
            rt,
            mobility: row.mobility,
            experiment_qvalue: row.experiment_qvalue,
            frags: &row.frags,
            analyte: row.analyte.as_input(),
            entry_name: row.entry_name.as_deref(),
            is_decoy: row.is_decoy,
            id: Some(row.id.as_str().into()),
            decoy_group: group,
        });
    }

    if !related_keys.is_empty() {
        for (row, &key) in spectrum_keys.iter().enumerate() {
            if related_keys.contains(&key) && geom.inner.pending_groups[row].is_none() {
                geom.inner.pending_groups[row] = Some(OwnedSourceId::Numeric(key as u64));
            }
        }
    }

    geom.set_spectrum_keys(spectrum_keys, source_spectrum_count)?;
    let geom = geom.seal(policy.decoys)?;
    degradation.report(geom.n_rows());

    Ok((
        TargetTable::Mzpaf {
            geom,
            frag_intens: Some(frag_intens),
        },
        degradation,
    ))
}

/// Determine the library-wide meaning of an empty annotation list before
/// emitting rows. Reopening is intentional: buffering a proteome-scale library
/// merely to make this decision would be substantially more expensive.
fn library_has_annotations(path: &Path) -> Result<bool, TargetReadingError> {
    let parser =
        MzSpecLibTextParser::open(open_reader(path)?, Some(path.to_path_buf()), ontologies())
            .map_err(|e| TargetReadingError::SpeclibParse(format!("mzSpecLib header: {e}")))?;
    for (index, spectrum) in parser.enumerate() {
        let spectrum = spectrum.map_err(|e| {
            TargetReadingError::SpeclibParse(format!("mzSpecLib spectrum {}: {e}", index + 1))
        })?;
        if spectrum
            .peaks
            .iter()
            .any(|peak| !peak.annotations.is_empty())
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What a library lost on the way into the arena, counted rather than logged
/// per row: a library with a million unannotated peaks should produce one line,
/// not a million.
#[derive(Default)]
struct Degradation {
    /// Every peak the file declared, so the peak-level counts below have a
    /// denominator the way the row-level ones have the sealed row count.
    total_peaks: usize,
    unannotated_peaks: usize,
    ambiguous_peaks: usize,
    unrepresentable_labels: usize,
    peaks_without_theoretical_mz: usize,
    /// Peaks stored under a placeholder label at the m/z the file measured,
    /// which is the one way an observed mass reaches the arena.
    peaks_kept_at_observed_mz: usize,
    /// Peaks past the unknown labels an entry has to number them with, dropped
    /// quietest first. See [`loudest_within_the_label_ceiling`].
    peaks_over_the_label_ceiling: usize,
    rows_without_sequence: usize,
    rows_without_fragments: usize,
    // TargetColumnsBuilder checks RT consistency on insertion;
    // seal rejects mixed availability or axes.
}

impl Degradation {
    fn report(&self, rows: usize) {
        if self.unannotated_peaks > 0 || self.ambiguous_peaks > 0 {
            warn!(
                "mzSpecLib: skipped {} unannotated and {} ambiguously annotated peak(s) across {rows} entries; \
                 an arena mixing observed and theoretical m/z would be invisible downstream",
                self.unannotated_peaks, self.ambiguous_peaks
            );
        }
        if self.unrepresentable_labels > 0 {
            warn!(
                "mzSpecLib: {} peak(s) carry an ion this build cannot spell and were labelled unknown",
                self.unrepresentable_labels
            );
        }
        if self.peaks_without_theoretical_mz > 0 {
            warn!(
                "mzSpecLib: {} peak(s) have neither a composition nor a mass-error suffix and were skipped",
                self.peaks_without_theoretical_mz
            );
        }
        // Both reasons land on a `?N` label and are indistinguishable
        // downstream, so the split is stated here or nowhere: one is a peak at
        // its theoretical m/z whose ion this build cannot spell, the other a
        // peak at the m/z the file measured.
        let unknown_labels = self.unrepresentable_labels + self.peaks_kept_at_observed_mz;
        if unknown_labels > 0 {
            warn!(
                "mzSpecLib: {unknown_labels} of {} peak(s) reached the arena under an unknown \
                 (`?N`) label -- {} unannotated, {} carrying an ion this build cannot spell",
                self.total_peaks, self.peaks_kept_at_observed_mz, self.unrepresentable_labels,
            );
        }
        if self.peaks_over_the_label_ceiling > 0 {
            warn!(
                "mzSpecLib: {} of {} peak(s) are past the {UNKNOWN_LABELS_PER_ENTRY} unknown \
                 labels one entry can carry and were dropped, quietest first",
                self.peaks_over_the_label_ceiling, self.total_peaks,
            );
        }
        if self.peaks_kept_at_observed_mz > 0 {
            warn!(
                "mzSpecLib: {} of {} peak(s) are stored at the m/z the file measured rather than \
                 a theoretical one; calibration fits its m/z offsets assuming a library mass is \
                 theoretical, so for these it fits the library's own error along with the run's",
                self.peaks_kept_at_observed_mz, self.total_peaks,
            );
        }
        if self.rows_without_sequence > 0 {
            warn!(
                "mzSpecLib: {} of {rows} entries carry no peptidoform; sequence features are unavailable for them",
                self.rows_without_sequence
            );
        }
        if self.rows_without_fragments > 0 {
            warn!(
                "mzSpecLib: {} of {rows} entries declare peaks none of which could be read; they score against nothing",
                self.rows_without_fragments
            );
        }
    }
}

/// One spectrum, reduced to what the arena stores.
struct SpectrumRow {
    /// The `<Spectrum=N>` key, which is what a declared pair refers to.
    key: u32,
    id: String,
    entry_name: Option<String>,
    charge: u8,
    mobility: Option<f32>,
    experiment_qvalue: Option<f32>,
    is_decoy: bool,
    declared_group: Option<DeclaredGroup>,
    analyte: crate::chemistry::analyte::Analyte,
    /// Parallel to `intensities`, and pushed straight into the arena.
    frags: Vec<(IonAnnot, f64)>,
    /// The reference-intensity sidecar for `frags`, kept separate because the
    /// arena stores the two in different columns.
    intensities: Vec<f32>,
}

impl SpectrumRow {
    fn extract(
        spectrum: &Spectrum,
        library_declares_theoretical_mz: bool,
        unannotated: UnannotatedPeaks,
        spectrum_attribute_sets: &HashSet<String>,
        degradation: &mut Degradation,
    ) -> Result<Self, TargetReadingError> {
        reject_unresolved_attribute_sets(spectrum, spectrum_attribute_sets)?;

        if spectrum.analytes.len() > 1 {
            return Err(TargetReadingError::SpeclibParse(format!(
                "spectrum {} declares multiple analytes; the row model supports one analyte",
                spectrum.key
            )));
        }
        let analyte = spectrum.analytes.first();
        let peptidoform = analyte.and_then(|a| match &a.target {
            AnalyteTarget::PeptidoformIon(ion) => Some(ion),
            _ => None,
        });

        use crate::chemistry::analyte::{
            Analyte,
            FormulaBasis,
        };
        let analyte = match analyte.map(|a| &a.target) {
            Some(AnalyteTarget::PeptidoformIon(ion)) if ion.peptidoforms().len() == 1 => {
                Analyte::from_peptidoform(&ion.peptidoforms()[0])
            }
            Some(AnalyteTarget::PeptidoformIon(ion)) => Analyte {
                peptide: crate::chemistry::analyte::Property::Unresolved {
                    recovered: None,
                    annotation: ion.to_string(),
                },
                ..Default::default()
            },
            Some(AnalyteTarget::MolecularFormula(formula)) => {
                Analyte::from_formula(formula, FormulaBasis::Unspecified)
            }
            _ => Analyte::default(),
        };

        if analyte.peptide.known().is_none() {
            degradation.rows_without_sequence += 1;
        }

        let peak_mz_is_theoretical =
            peak_mz_is_theoretical(spectrum, library_declares_theoretical_mz);
        let mut counter = UnknownIonCounter::default();
        let mut frags = Vec::with_capacity(spectrum.peaks.len());
        let mut intensities = Vec::with_capacity(spectrum.peaks.len());
        degradation.total_peaks += spectrum.peaks.len();
        let under_ceiling = loudest_within_the_label_ceiling(spectrum, unannotated);
        for (index, peak) in spectrum.peaks.iter().enumerate() {
            if under_ceiling.as_ref().is_some_and(|keep| !keep[index]) {
                degradation.peaks_over_the_label_ceiling += 1;
                continue;
            }
            let observed = peak.mz.value;
            // `KeepAll` is uniform by construction: it drops the annotations an
            // entry does carry rather than storing some of its peaks at a
            // theoretical m/z and the rest at a measured one.
            let annotations: &[Annotation] = if unannotated == UnannotatedPeaks::KeepAll {
                &[]
            } else {
                peak.annotations.as_slice()
            };
            match annotations {
                [] => match unannotated {
                    UnannotatedPeaks::Skip => degradation.unannotated_peaks += 1,
                    UnannotatedPeaks::Fail => {
                        return Err(TargetReadingError::SpeclibParse(format!(
                            "spectrum {} ({}) has an unannotated peak at m/z {observed} and this \
                             library annotates none, so nothing in it can be given a theoretical \
                             mass",
                            spectrum.key,
                            source_id(spectrum),
                        )));
                    }
                    UnannotatedPeaks::Keep | UnannotatedPeaks::KeepAll => {
                        degradation.peaks_kept_at_observed_mz += 1;
                        // Charge 1: the charge would have come from the
                        // annotation, and this peak has none to read it off.
                        frags.push((mint_unknown(&mut counter, 1)?, observed));
                        intensities.push(peak.intensity);
                    }
                },
                [annotation] => {
                    let Some(mz) = theoretical_mz(annotation, observed, peak_mz_is_theoretical)
                    else {
                        degradation.peaks_without_theoretical_mz += 1;
                        continue;
                    };
                    let label = match to_ion_annot(annotation) {
                        Some(label) => label,
                        None => {
                            degradation.unrepresentable_labels += 1;
                            mint_unknown(&mut counter, annotation.charge.value.max(1) as i8)?
                        }
                    };
                    frags.push((label, mz));
                    intensities.push(peak.intensity);
                }
                // Several identities for one peak: no single theoretical mass
                // exists, so there is nothing to store.
                _ => degradation.ambiguous_peaks += 1,
            }
        }

        Ok(Self {
            key: spectrum.key,
            id: source_id(spectrum),
            entry_name: (!spectrum.description.id.is_empty())
                .then(|| spectrum.description.id.clone()),
            charge: charge(spectrum, peptidoform),
            mobility: mobility(spectrum),
            experiment_qvalue: experiment_qvalue(spectrum)?,
            is_decoy: is_decoy(spectrum)?,
            declared_group: declared_group(spectrum)?,
            analyte,
            frags,
            intensities,
        })
    }
}

/// A claimed attribute set the header never defined is an error.
///
/// Reading it as a target produces an FDR number that is wrong rather than
/// absent, and the decoy declaration is exactly what such a set usually carries.
/// mzannotate drops an unresolvable claim silently but leaves the claim itself
/// in the spectrum's leftover attributes, which is what this sees.
fn reject_unresolved_attribute_sets(
    spectrum: &Spectrum,
    defined: &HashSet<String>,
) -> Result<(), TargetReadingError> {
    for attribute in spectrum.attributes.iter().flatten() {
        if attribute.name.accession != mzcv::curie!(MS:1003212) {
            continue;
        }
        let claimed = attribute.value.to_string();
        if !defined.contains(&claimed) {
            return Err(TargetReadingError::SpeclibParse(format!(
                "spectrum {} claims attribute set {} which the header does not define; \
                 refusing to read its entries as targets",
                spectrum.key, claimed
            )));
        }
    }
    Ok(())
}

/// What the file called this precursor. `MS:1003061|library spectrum name` when
/// it has one, otherwise the `<Spectrum=N>` key.
fn source_id(spectrum: &Spectrum) -> String {
    if spectrum.description.id.is_empty() {
        spectrum.key.to_string()
    } else {
        spectrum.description.id.clone()
    }
}

/// A spectrum's precursor m/z, read off the unmaterialized record so a reader
/// can decide on a row before converting its peaks: `MS:1000744|selected ion
/// m/z` (DIA-NN), then `MS:1003208|experimental precursor monoisotopic m/z`
/// (Spectronaut) or the isolation window target, then the analyte's own mass.
/// `None` when the record names no m/z and carries no peptidoform to derive
/// one from.
fn record_precursor_mz(record: &SpectrumRecord<'_>) -> Result<Option<f64>, String> {
    let attrs = record.attributes().map_err(|error| error.to_string())?;
    let mut selected = None;
    let mut isolation = None;
    for attr in attrs.iter().filter(|attr| attr.group_id().is_none()) {
        match attr.accession() {
            Some(SELECTED_ION_MZ) => {
                let value: AttributeValue = attr
                    .raw_value()
                    .parse()
                    .map_err(|error| format!("selected ion m/z: {error}"))?;
                selected = Some(
                    value
                        .scalar()
                        .to_f64()
                        .map_err(|error| format!("selected ion m/z: {error}"))?,
                );
            }
            Some(EXPERIMENTAL_PRECURSOR_MZ | ISOLATION_WINDOW_TARGET_MZ) => {
                let value: AttributeValue = attr
                    .raw_value()
                    .parse()
                    .map_err(|error| format!("isolation window m/z: {error}"))?;
                isolation = Some(
                    value
                        .scalar()
                        .to_f32()
                        .map_err(|error| format!("isolation window m/z: {error}"))?,
                );
            }
            _ => {}
        }
    }
    if let Some(mz) = explicit_precursor_mz(selected, isolation) {
        return Ok(Some(mz));
    }
    let peptidoform = match record.analytes().map_err(|error| error.to_string())? {
        [analyte] => match &analyte.target {
            AnalyteTarget::PeptidoformIon(ion) => Some(ion),
            AnalyteTarget::MolecularFormula(_) | AnalyteTarget::Unknown(_) => None,
        },
        [] => None,
        _ => return Err("multiple analytes".to_owned()),
    };
    Ok(analyte_precursor_mz(peptidoform))
}

fn explicit_precursor_mz(selected: Option<f64>, isolation: Option<f32>) -> Option<f64> {
    selected
        .filter(|mz| *mz > 0.0)
        .or_else(|| isolation.map(f64::from).filter(|mz| *mz > 0.0))
}

fn analyte_precursor_mz(peptidoform: Option<&mzcore::sequence::PeptidoformIon>) -> Option<f64> {
    // Last resort: the analyte's own composition, the way mzannotate's writer
    // derives `MS:1003053|theoretical monoisotopic m/z` from it.
    peptidoform.and_then(|ion| {
        let carriers = ion.get_charge_carriers()?;
        let charge = carriers.charge().value as f64;
        if charge == 0.0 {
            return None;
        }
        let formula = (ion.formulas() + carriers.formula()).to_vec().pop()?;
        Some(formula.monoisotopic_mass().value / charge)
    })
}

/// `MS:1000041|charge state`, then the peptidoform's own charge carriers.
fn charge(spectrum: &Spectrum, peptidoform: Option<&mzcore::sequence::PeptidoformIon>) -> u8 {
    spectrum
        .description
        .precursor
        .first()
        .and_then(|p| p.ions.first())
        .and_then(|i| i.charge)
        .or_else(|| {
            peptidoform
                .and_then(|ion| ion.get_charge_carriers().map(MolecularCharge::charge))
                .map(|c| c.value as i32)
        })
        .and_then(|c| u8::try_from(c.abs()).ok())
        .unwrap_or(0)
}

/// Read the raw coordinate with its grouped unit before legacy materialization.
/// Measured time takes precedence; normalized indices never undergo unit scaling.
fn record_rt<'axis>(
    record: &SpectrumRecord<'_>,
    normalized_axis: &'axis RtAxis,
) -> Result<Option<RtCoordinate<'axis>>, TargetReadingError> {
    let error = |message: String| {
        TargetReadingError::SpeclibParse(format!("spectrum {:?} RT: {message}", record.key()))
    };
    let attrs = record.attributes().map_err(|e| error(e.to_string()))?;
    for (accession, normalized) in [
        (mzcv::curie!(MS:1000894), false),
        (mzcv::curie!(MS:1000896), true),
    ] {
        let mut selected = None;
        for attr in attrs.by_accession(accession) {
            let mut value = attr.to_f64().map_err(|e| error(e.to_string()))?;
            let axis = if normalized {
                normalized_axis
            } else {
                let units: Vec<_> = attr
                    .group()
                    .into_iter()
                    .flat_map(|g| g.by_accession(mzcv::curie!(UO:0000000)).collect::<Vec<_>>())
                    .map(|u| u.raw_value())
                    .collect();
                match units.as_slice() {
                    [] => &RtAxis::Unspecified,
                    [unit] if unit.starts_with("UO:0000010|") || *unit == "UO:0000010" => {
                        &RtAxis::Seconds
                    }
                    [unit] if unit.starts_with("UO:0000031|") || *unit == "UO:0000031" => {
                        value *= 60.0;
                        &RtAxis::Seconds
                    }
                    _ => return Err(error("unknown or ambiguous measured RT unit".into())),
                }
            };
            let value = value as f32;
            if !value.is_finite() {
                return Err(error("RT is not finite".into()));
            }
            let next = (value, axis);
            if selected.as_ref().is_some_and(|old| old != &next) {
                return Err(error("conflicting RT declarations".into()));
            }
            selected = Some(next);
        }
        if selected.is_some() {
            return Ok(selected.map(|(value, axis)| RtCoordinate {
                value: rt_calibration::LibraryRT(value),
                axis,
            }));
        }
    }
    Ok(None)
}

/// Header provenance describes a possible normalized scale. Records still
/// select the actual axis; a declaration alone does not make RT present.
fn normalized_rt_axis(header: HeaderView<'_>) -> RtAxis {
    let scale = header
        .attributes()
        .by_accession(mzcv::curie!(MS:1003275))
        .find(|attr| attr.raw_value() == RETENTION_SCALE)
        .and_then(|attr| attr.group())
        .and_then(|group| group.by_accession(mzcv::curie!(MS:1003276)).next())
        .map(|value| value.raw_value().to_owned());
    RtAxis::NormalizedIndex { scale }
}

/// `MS:1002815|inverse reduced ion mobility` first, because that is the axis a
/// timsTOF search filters on. `MS:1002476|ion mobility drift time` is read as
/// 1/K0 too: the `mzspeclib` Python converter writes the 1/K0 of DIA-NN and
/// Spectronaut libraries under that name.
fn mobility(spectrum: &Spectrum) -> Option<f32> {
    let scan = spectrum.description.acquisition.scans.first()?;
    let read = |accession: u32| {
        scan.params
            .iter()
            .flat_map(|p| p.iter())
            .find(|p| is_ms_term(p, accession))
            .and_then(|p| p.value.to_f32().ok())
    };
    read(INVERSE_REDUCED_MOBILITY).or_else(|| read(ION_MOBILITY_DRIFT_TIME))
}

fn experiment_qvalue(spectrum: &Spectrum) -> Result<Option<f32>, TargetReadingError> {
    let params = &spectrum.description.params;
    let Some(param) = params.iter().find(|p| p.name == EXPERIMENT_QVALUE) else {
        return Ok(None);
    };
    match param.value.to_f32() {
        Ok(qvalue) if (0.0..=1.0).contains(&qvalue) => Ok(Some(qvalue)),
        _ => Err(TargetReadingError::SpeclibParse(format!(
            "spectrum {}: {EXPERIMENT_QVALUE} must be between 0 and 1, got {}",
            spectrum.key, param.value
        ))),
    }
}

/// Whether the library shipped this entry as a decoy.
///
/// A library naming `MS:1003195` reads as a decoy whether the writer meant
/// SpectraST's old spelling of shuffle-and-reposition or the current
/// unnatural-peptidoform one, because membership comes from the `is_a` closure
/// rather than from the term's name.
///
/// One decoy subtype anywhere among the entry's origin types is enough, for the
/// reason [`origin_types`] gives: a further origin type naming how the masses
/// were produced does not withdraw the decoy claim.
fn is_decoy(spectrum: &Spectrum) -> Result<bool, TargetReadingError> {
    let mut decoy = false;
    for accession in origin_types(spectrum) {
        match subsumes_decoy(accession) {
            Some(subsumes) => decoy |= subsumes,
            None => {
                return Err(TargetReadingError::SpeclibParse(format!(
                    "spectrum {} ({}) declares unknown spectrum origin type MS:{accession}; \
                 refusing to guess target/decoy status (reader vocabulary psi-ms {})",
                    spectrum.key,
                    source_id(spectrum),
                    psims_origin_type::DATA_VERSION,
                )));
            }
        }
    }
    Ok(decoy)
}

/// The `spectrum origin type` accessions on this entry.
///
/// Several of them are several assertions rather than a contradiction to
/// resolve. mzSpecLib v1.0 §4.1.11 gives the last instance precedence only where
/// the values differ *and cannot be reconciled*, and it permits an attribute to
/// be repeated deliberately to encode multiple values. Here they reconcile:
/// predicted-ness and decoy-ness are orthogonal facts, so an entry naming both
/// `MS:1003074|predicted spectrum` and `MS:1003195` is asserting both and
/// neither instance displaces the other. Both callers read the whole set
/// accordingly -- a decoy subtype anywhere in it makes the entry a decoy, a
/// calculated-m/z term anywhere in it makes the peak m/z theoretical.
fn origin_types(spectrum: &Spectrum) -> impl Iterator<Item = u32> + '_ {
    terms_valued_by(spectrum, SPECTRUM_ORIGIN_TYPE)
}

/// The PSI-MS accessions this entry gives as the value of `accession`.
///
/// Both containers a declaration can land in. mzannotate flattens an ungrouped
/// attribute it recognises into `description.params` but leaves a grouped one it
/// does not special-case in `attributes`, and mzSpecLib v1.0 §4.1.6 writes the
/// aggregation type grouped with its replicate counts. Reading one container
/// would resolve a term for one of its two legal spellings.
fn terms_valued_by(spectrum: &Spectrum, accession: u32) -> impl Iterator<Item = u32> + '_ {
    let ungrouped = spectrum
        .description
        .params
        .iter()
        .filter(move |param| is_ms_term(param, accession))
        .map(|param| param.value.to_string());
    let grouped = spectrum
        .attributes
        .iter()
        .flatten()
        .filter(move |attribute| is_ms_attribute(attribute, accession))
        .map(|attribute| attribute.value.to_string());
    ungrouped
        .chain(grouped)
        .filter_map(|value| ms_accession(&value))
}

/// The accession in a stringified term, `MS:1003195|name`, so only the CURIE
/// half is parsed.
///
/// A value in another namespace yields nothing rather than a bare number: this
/// is one of the two namespace boundaries described at the top of this file.
fn ms_accession(value: &str) -> Option<u32> {
    let (curie, _name) = value.split_once('|')?;
    curie.strip_prefix("MS:")?.parse().ok()
}

/// Whether this entry's peak m/z values are calculated rather than measured.
///
/// `MS:1003074|predicted spectrum` is `is_a` both `MS:1003072|spectrum origin
/// type` and `MS:1003065|spectrum aggregation type`, so both axes are consulted:
/// reading one of a term's two parents and not the other would be arbitrary.
///
/// The origin-type slot carries two orthogonal facts, how the masses were
/// produced and whether the analyte is a decoy, because the decoy subtree the
/// format's own examples use hangs off the spectrum's origin type and
/// `MS:1002217|decoy peptide` is a peptide-identification attribute rather than
/// a library-entry one. Mass provenance is not read off that subtree, which does
/// not determine one: `MS:1003195` is defined as "a decoy spectrum that is
/// either a real spectrum of an unnatural peptidoform (e.g. a synthetic peptide
/// that cannot be found in nature), or an artificial spectrum predicted for such
/// unnatural peptidoform", so the vocabulary itself has the term spanning
/// measured and predicted. An entry whose own origin types are all decoy
/// subtypes -- or that declares none, the empty case the `all` below accepts --
/// has left the question to the library's `Spectrum=all` set. mzSpecLib v1.0
/// §4.1.4 and §4.1.11 resolve attribute sets per accession with the later set
/// replacing the earlier, and §4.1.12 Example 1 shows exactly this override, so
/// the entry is not contradicting the library when it names a decoy subtype.
///
/// Anything else on the origin-type axis is an override meant as one:
/// `MS:1003073|observed spectrum` on an entry of a predicted library is that
/// entry saying its masses were measured, and it is believed.
fn peak_mz_is_theoretical(spectrum: &Spectrum, library_declares_theoretical_mz: bool) -> bool {
    if origin_types(spectrum).any(declares_theoretical_mz)
        || terms_valued_by(spectrum, SPECTRUM_AGGREGATION_TYPE).any(declares_theoretical_mz)
    {
        return true;
    }
    origin_types(spectrum).all(|accession| subsumes_decoy(accession) == Some(true))
        && library_declares_theoretical_mz
}

/// Whether the library's `Spectrum=all` set declares its entries' m/z values
/// calculated, on either axis that can carry the claim.
///
/// The header is parsed by `MzSpecLibTextParser::open`, so this is answerable
/// before the first entry is yielded.
fn library_declares_theoretical_mz(header: HeaderView<'_>) -> bool {
    header.attribute_sets()
        .filter(|s| s.entry_type() == EntryType::Spectrum && s.name() == "all")
        .flat_map(|s| s.attributes().iter())
        .filter(|a| matches!(a.accession(), Some(x) if x == mzcv::curie!(MS:1003072) || x == mzcv::curie!(MS:1003065)))
        .filter_map(|a| ms_accession(a.raw_value()))
        .any(declares_theoretical_mz)
}

/// Whether an mzdata param is the named PSI-MS term.
///
/// mzannotate flattens a recognised attribute into an mzdata `Param`, which
/// splits the CURIE into `Option<u32>` plus `Option<ControlledVocabulary>`, so
/// there is no `Curie` left to compare in one go.
fn is_ms_term(param: &mzannotate::mzdata::params::Param, accession: u32) -> bool {
    param.controlled_vocabulary == Some(ControlledVocabulary::MS)
        && param.accession == Some(accession)
}

/// Whether an mzSpecLib attribute is the named PSI-MS term.
///
/// An attribute mzannotate left grouped still carries its whole `Curie`, so the
/// namespace and the accession are compared in one go rather than separately as
/// [`is_ms_term`] has to.
fn is_ms_attribute(attribute: &Attribute, accession: u32) -> bool {
    attribute.name.accession
        == mzcv::Curie {
            cv: mzcv::ControlledVocabulary::MS,
            accession: mzcv::AccessionCode::Numeric(accession),
        }
}

enum DeclaredGroup {
    Direct(u64),
    RelatedSpectrum(u32),
}

/// Which entries compete. SpectraST names a spectrum key on the decoy, while
/// msspeculator writes the group on every member. Both values are integers.
fn declared_group(spectrum: &Spectrum) -> Result<Option<DeclaredGroup>, TargetReadingError> {
    if let Some(param) = spectrum
        .description
        .params
        .iter()
        .find(|p| p.name == MSSPECULATOR_DECOY_GROUP)
    {
        let group = match &param.value {
            Value::Int(n) => u64::try_from(*n).ok(),
            Value::String(s) => s.parse::<u64>().ok(),
            _ => None,
        }
        .ok_or_else(|| {
            TargetReadingError::SpeclibParse(format!(
                "msspeculator:decoy_group must be an integer, got {}",
                param.value
            ))
        })?;
        return Ok(Some(DeclaredGroup::Direct(group)));
    }
    let related = spectrum
        .attributes
        .iter()
        .flatten()
        .find(|a| a.name.accession == RELATED_SPECTRUM_KEYS);
    let Some(related) = related else {
        return Ok(None);
    };
    let key = match &related.value {
        AttributeValue::Scalar(Value::Int(n)) => u32::try_from(*n).ok(),
        AttributeValue::Scalar(Value::String(s)) => s.parse::<u32>().ok(),
        _ => None,
    }
    .ok_or_else(|| {
        TargetReadingError::SpeclibParse(format!(
            "MS:1003259|related spectrum keys must name one numeric spectrum key, got {}",
            related.value
        ))
    })?;
    Ok(Some(DeclaredGroup::RelatedSpectrum(key)))
}

/// The theoretical m/z for an annotated peak.
///
/// From the composition when the annotation carries one. When it does not, the
/// mzPAF mass-error suffix says how far the observed peak sits from the
/// theoretical mass, so subtracting it recovers the same number. Failing both,
/// a spectrum that declares its m/z values calculated is already reporting the
/// theoretical mass, which is the case for every predicted library including
/// the ones this project writes. An observed spectrum with neither has no
/// theoretical mass to offer and the peak is skipped.
fn theoretical_mz(
    annotation: &Annotation,
    observed: f64,
    peak_mz_is_theoretical: bool,
) -> Option<f64> {
    if let Some(mz) = annotation.mz(MassMode::Monoisotopic) {
        return Some(mz.value);
    }
    if let Some(deviation) = annotation.deviation.as_ref() {
        return Some(match deviation {
            mzcore::quantities::Tolerance::Absolute(offset) => observed - offset.value,
            mzcore::quantities::Tolerance::Relative(ppm) => observed / (1.0 + ppm.value / 1e6),
        });
    }
    peak_mz_is_theoretical.then_some(observed)
}

/// Unknown labels one entry can carry. `UnknownIonCounter` numbers them in a
/// `u8` from 1, so the 256th mint is an error rather than a dropped peak.
const UNKNOWN_LABELS_PER_ENTRY: usize = u8::MAX as usize;

/// Which of this entry's peaks fit under [`UNKNOWN_LABELS_PER_ENTRY`], or `None`
/// when every one of them does.
///
/// Only a plan that mints a label per peak can reach the ceiling, and only on a
/// spectrum with more peaks than there are labels -- nothing in the corpus comes
/// within a hundred of it, but a DDA consensus spectrum read under
/// [`UnannotatedPeaks::KeepAll`] runs to thousands. Which peaks survive is not
/// arbitrary: every score is driven by fragment intensity, so the loudest are
/// the ones worth the labels.
///
/// Sorted rather than kept in a bounded heap. An entry carries peaks in the tens
/// to hundreds, where an `O(k log k)` sort per row costs nothing and a heap is
/// more code to be wrong in.
fn loudest_within_the_label_ceiling(
    spectrum: &Spectrum,
    unannotated: UnannotatedPeaks,
) -> Option<Vec<bool>> {
    let mints_a_label_per_peak = matches!(
        unannotated,
        UnannotatedPeaks::Keep | UnannotatedPeaks::KeepAll
    );
    if !mints_a_label_per_peak || spectrum.peaks.len() <= UNKNOWN_LABELS_PER_ENTRY {
        return None;
    }
    let intensity = |index: usize| spectrum.peaks[index].intensity;
    let mut by_intensity: Vec<usize> = (0..spectrum.peaks.len()).collect();
    by_intensity.sort_unstable_by(|a, b| intensity(*b).total_cmp(&intensity(*a)));

    let mut keep = vec![false; spectrum.peaks.len()];
    for index in by_intensity.into_iter().take(UNKNOWN_LABELS_PER_ENTRY) {
        keep[index] = true;
    }
    Some(keep)
}

/// The next `?N` label for this entry.
///
/// One counter per entry, so `N` numbers the unknowns within a spectrum rather
/// than within the library, and there are 255 of them.
fn mint_unknown(
    counter: &mut UnknownIonCounter,
    charge: i8,
) -> Result<IonAnnot, TargetReadingError> {
    counter.next_unknown(charge).map_err(|e| {
        TargetReadingError::SpeclibParse(format!("ran out of unknown-ion labels: {e}"))
    })
}

/// Map an annotation onto the packed label, or `None` when this build cannot
/// spell it.
///
/// Structural rather than a string round trip: the series letter, ordinal,
/// charge and isotope come off the typed annotation. Only the neutral loss goes
/// through a formula, and that lookup is keyed by composition, so `CH3SOH` and
/// `CH4OS` resolve to one loss rather than two labels for one ion.
fn to_ion_annot(annotation: &Annotation) -> Option<IonAnnot> {
    // The match yields only the kind; the annotation is built once below.
    let backbone = |letter: char, position: &mzcore::sequence::PeptidePosition| {
        IonSeriesOrdinal::from_series_char(letter, Some(u8::try_from(position.series_number).ok()?))
            .ok()
    };
    let series = match &annotation.ion {
        FragmentType::a(pos, 0) => backbone('a', pos)?,
        FragmentType::b(pos, 0) => backbone('b', pos)?,
        FragmentType::c(pos, 0) => backbone('c', pos)?,
        FragmentType::x(pos, 0) => backbone('x', pos)?,
        FragmentType::y(pos, 0) => backbone('y', pos)?,
        FragmentType::z(pos, 0) => backbone('z', pos)?,
        FragmentType::Immonium(_, residue) => {
            IonSeriesOrdinal::try_immonium(residue.aminoacid.aminoacid().one_letter_code()?).ok()?
        }
        FragmentType::Precursor => IonSeriesOrdinal::precursor,
        _ => return None,
    };
    IonAnnot::new(
        series,
        neutral_loss(annotation)?,
        charge_of(annotation)?,
        isotope_of(annotation)?,
    )
    .ok()
}

/// The annotation's loss, or `None` when it carries one this build has no
/// discriminant for. `None` routes the peak to an unknown label rather than
/// silently dropping the loss, which would put a lossy peak's m/z on the
/// unlossy label.
fn neutral_loss(annotation: &Annotation) -> Option<NeutralLoss> {
    match annotation.neutral_loss.as_slice() {
        [] => Some(NeutralLoss::None),
        // A loss, and only a loss. `Gain` and `SideChainLoss` are outside what
        // this build can spell, and are rejected on the variant rather than on
        // their spelling.
        //
        // The multiplier stays in the string: Hill notation renders
        // `Loss(2, H2O)` as `-2H2O`, which the composition lookup resolves to
        // the two-water entry. Matching only `Loss(1, ..)` would drop it.
        [loss @ mzcore::chemistry::NeutralLoss::Loss(..)] => {
            NeutralLoss::lookup_formula(&loss.to_string())
        }
        _ => None,
    }
}

fn charge_of(annotation: &Annotation) -> Option<i8> {
    i8::try_from(annotation.charge.value)
        .ok()
        .filter(|c| *c != 0)
}

fn isotope_of(annotation: &Annotation) -> Option<i8> {
    match annotation.isotope.as_slice() {
        [] => Some(0),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemistry::analyte;
    use crate::models::TargetColumns;
    use crate::models::capabilities::DecoyPolicy;
    use std::path::PathBuf;

    fn rt_library(
        header: &str,
        rows: &[&str],
    ) -> Result<TargetColumns<IonAnnot>, TargetReadingError> {
        let mut text = format!(
            "<mzSpecLib>\nMS:1003186|library format version=1.0\nMS:1003188|library name=rt\n{header}"
        );
        for (i, rt) in rows.iter().enumerate() {
            text.push_str(&format!("<Spectrum={}>\nMS:1003061|library spectrum name=entry{i}\nMS:1000744|selected ion m/z=500\n{rt}MS:1003059|number of peaks=1\n<Analyte=1>\nMS:1000041|charge state=2\n<Peaks>\n100.0\t10.0\n", i + 1));
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("rt.mzspeclib.txt");
        std::fs::write(&path, text).unwrap();
        match read_mzspeclib_library_file(&path, LoadPolicy::default())? {
            TargetTable::Mzpaf { geom, .. } => Ok(geom),
            _ => unreachable!(),
        }
    }

    #[test]
    fn measured_rt_converts_units_and_preserves_zero() {
        let geom = rt_library(
            "",
            &[
                "[1]MS:1000894|retention time=2\n[1]UO:0000000|unit=UO:0000031|minute\n",
                "[1]MS:1000894|retention time=120\n[1]UO:0000000|unit=UO:0000010|second\n",
                "[1]MS:1000894|retention time=0\n[1]UO:0000000|unit=UO:0000010|second\n",
            ],
        )
        .unwrap();
        assert_eq!(geom.rt_axis(), &RtAxis::Seconds);
        assert_eq!(
            geom.rows()
                .map(|r| geom.library_rt(r).map(|rt| rt.0))
                .collect::<Vec<_>>(),
            vec![Some(120.0), Some(120.0), Some(0.0)]
        );
    }

    #[test]
    fn records_select_the_axis_even_when_the_header_declares_a_normalized_scale() {
        let header = "[1]MS:1003275|other attribute name=unrelated\n[1]MS:1003276|other attribute value=wrong scale\n[2]MS:1003275|other attribute name=msspeculator:retention.normalized.scale\n[2]MS:1003276|other attribute value=reference anchors\n";
        let normalized = "MS:1000896|normalized retention time=-20\n";
        let geom = rt_library(header, &[normalized, normalized]).unwrap();
        assert_eq!(
            geom.rt_axis(),
            &RtAxis::NormalizedIndex {
                scale: Some("reference anchors".into())
            }
        );
        assert!(
            geom.rows()
                .all(|r| geom.library_rt(r).map(|rt| rt.0) == Some(-20.0))
        );
        let measured = "[1]MS:1000894|retention time=2\n[1]UO:0000000|unit=UO:0000031|minute\nMS:1000896|normalized retention time=-20\n";
        let geom = rt_library(header, &[measured]).unwrap();
        assert_eq!(geom.rt_axis(), &RtAxis::Seconds);
        assert_eq!(
            geom.library_rt(geom.rows().next().unwrap()).map(|rt| rt.0),
            Some(120.0)
        );
        assert_eq!(
            rt_library(header, &["", ""]).unwrap().rt_axis(),
            &RtAxis::Absent
        );
        assert!(rt_library(header, &["", normalized]).is_err());
        assert!(rt_library(header, &[normalized, measured]).is_err());
    }

    #[test]
    fn normalized_rt_is_not_a_duration() {
        let geom = rt_library("", &[
            "[1]MS:1000896|normalized retention time=-12\n[1]UO:0000000|unit=UO:0000031|minute\n",
            "[1]MS:1000896|normalized retention time=0\n[1]UO:0000000|unit=UO:0000031|minute\n",
        ]).unwrap();
        assert_eq!(geom.rt_axis(), &RtAxis::NormalizedIndex { scale: None });
        assert_eq!(
            geom.rows()
                .map(|r| geom.library_rt(r).map(|rt| rt.0))
                .collect::<Vec<_>>(),
            vec![Some(-12.0), Some(0.0)]
        );
    }

    #[test]
    fn absent_and_unspecified_rt_are_distinct_and_mixtures_are_rejected() {
        let absent = rt_library("", &["", ""]).unwrap();
        assert_eq!(absent.rt_axis(), &RtAxis::Absent);
        assert!(
            absent
                .rows()
                .all(|r| absent.library_rt(r).map(|rt| rt.0).is_none())
        );
        let present = "MS:1000894|retention time=0\n";
        let geom = rt_library("", &[present]).unwrap();
        assert_eq!(geom.rt_axis(), &RtAxis::Unspecified);
        assert_eq!(
            geom.library_rt(geom.rows().next().unwrap()).map(|rt| rt.0),
            Some(0.0)
        );
        for rows in [
            [present, ""],
            ["", present],
            [present, "MS:1000896|normalized retention time=0\n"],
        ] {
            let err = format!("{:?}", rt_library("", &rows).unwrap_err());
            assert!(err.contains("mixed RT"), "{err}");
        }
    }

    #[test]
    fn inherited_grouped_rt_keeps_its_unit() {
        let geom = rt_library("<AttributeSet Spectrum=all>\n[1]MS:1000894|retention time=2\n[1]UO:0000000|unit=UO:0000031|minute\n", &["", ""]).unwrap();
        assert_eq!(geom.rt_axis(), &RtAxis::Seconds);
        assert!(
            geom.rows()
                .all(|r| geom.library_rt(r).map(|rt| rt.0) == Some(120.0))
        );
    }

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/mzspeclib_files")
            .join(name)
    }

    /// A load that decides only about decoys, leaving everything else default.
    fn deciding_decoys(decoys: DecoyPolicy) -> LoadPolicy {
        LoadPolicy {
            decoys,
            ..Default::default()
        }
    }

    /// The other half of the policy, alone.
    fn deciding_unannotated(unannotated: UnannotatedPeaks) -> LoadPolicy {
        LoadPolicy {
            unannotated,
            ..Default::default()
        }
    }

    /// Read through the public funnel, so anything `seal` drops fails here the
    /// way it would for a caller.
    fn arena(name: &str) -> TargetColumns<IonAnnot> {
        match super::super::library_file::read_targets(fixture(name)).expect("fixture loads") {
            TargetTable::Mzpaf { geom, .. } => geom,
            TargetTable::Str { .. } => panic!("mzSpecLib carries ion chemistry"),
        }
    }

    /// A library of small molecules is still a library to this reader: the rows
    /// arrive, and everything peptide-shaped about them is absent rather than
    /// wrong. No peak in it carries an annotation, so under the default every
    /// one is kept at the m/z the file measured under a `?N` label, and an
    /// analyte identified by `MS:1000866|molecular formula` yields no sequence.
    ///
    /// The five m/z values, labels and intensities are the fixture's own,
    /// unaltered: an observed m/z reaching the arena unchanged is the whole
    /// point of keeping the peak.
    #[test]
    fn a_library_that_annotates_nothing_keeps_its_peaks_at_the_observed_mz() {
        let geom = arena("small_molecule.mzspeclib.txt");
        assert_eq!(geom.n_rows(), 1);

        let row = geom.rows().next().expect("one row");
        assert_eq!(geom.library_id(row).to_string(), "JWH-250-5OH");
        assert!(matches!(
            geom.analyte(row).peptide,
            analyte::PropertyRef::Missing
        ));
        assert_eq!(geom.entry_name(row), Some("JWH-250-5OH"));
        let formula = geom.analyte(row).formula.known().expect("formula retained");
        assert_eq!(formula.basis, analyte::FormulaBasis::Unspecified);
        let serialized = serde_json::to_string(&geom.analyte(row)).unwrap();
        let restored: analyte::Analyte = serde_json::from_str(&serialized).unwrap();
        assert_eq!(restored, geom.analyte(row).to_owned());
        assert!(!geom.is_decoy(row), "no origin type is not a decoy claim");

        let labels: Vec<String> = geom
            .frag_labels(row)
            .iter()
            .map(ToString::to_string)
            .collect();
        assert_eq!(labels, ["?1", "?2", "?3", "?4", "?5"]);
        for label in geom.frag_labels(row) {
            assert_eq!(
                label.get_charge(),
                1,
                "an unannotated peak has no charge to read off"
            );
        }
        assert_eq!(
            geom.frag_mzs(row),
            [51.0236, 52.3338, 63.9969, 65.0390, 121.0649]
        );

        let TargetTable::Mzpaf { frag_intens, .. } = read_mzspeclib_library_file(
            &fixture("small_molecule.mzspeclib.txt"),
            LoadPolicy::default(),
        )
        .expect("fixture loads") else {
            panic!("mzSpecLib carries ion chemistry");
        };
        // The sidecar is `f32`, so the fixture's own digits are narrowed rather
        // than rewritten to what an `f32` happens to hold.
        let declared: [f64; 5] = [41921.14, 18399.55, 22028.22, 263790.31, 80814008.00];
        assert_eq!(
            frag_intens.expect("mzSpecLib fills the sidecar"),
            declared.map(|i| i as f32)
        );
    }

    /// `Skip` is the caller saying an arena of observed masses is not what they
    /// want, and it leaves this library with nothing in it. timsseek's
    /// `a_library_with_no_annotated_fragments_is_refused` is what turns that
    /// into a refusal; here it is only the count.
    #[test]
    fn skipping_unannotated_peaks_leaves_that_library_no_fragments() {
        let TargetTable::Mzpaf { geom, .. } = read_mzspeclib_library_file(
            &fixture("small_molecule.mzspeclib.txt"),
            deciding_unannotated(UnannotatedPeaks::Skip),
        )
        .expect("fixture loads") else {
            panic!("mzSpecLib carries ion chemistry");
        };
        assert_eq!(geom.n_rows(), 1, "the row arrives either way");
        assert_eq!(geom.n_fragments(), 0);
    }

    /// `Fail` is for a caller who would rather hear about it than search a
    /// library of observed masses, so the refusal has to say which entry it
    /// found one in.
    #[test]
    fn failing_on_an_unannotated_peak_names_the_entry_it_was_in() {
        let Err(err) = read_mzspeclib_library_file(
            &fixture("small_molecule.mzspeclib.txt"),
            deciding_unannotated(UnannotatedPeaks::Fail),
        ) else {
            panic!("a library of unannotated peaks must not load under Fail");
        };
        let msg = format!("{err:?}");
        assert!(msg.contains("JWH-250-5OH"), "names the entry: {msg}");
    }

    /// The mixed library the specification itself ships: 820 of its 1242 peaks
    /// are annotated and the other 422 are mzPAF `?`. Mixing is what a
    /// consensus library looks like, so the policy must not reach it -- the
    /// annotated peaks have already said the `?` ones are noise, and every
    /// policy but `KeepAll` has to leave the arena exactly as `Skip` does.
    #[test]
    fn a_library_that_annotates_anything_reads_the_same_under_every_policy() {
        let read = |unannotated| {
            let TargetTable::Mzpaf { geom, .. } = read_mzspeclib_library_file(
                &fixture("target_decoy_attribute_set.mzspeclib.txt"),
                deciding_unannotated(unannotated),
            )
            .expect("fixture loads") else {
                panic!("mzSpecLib carries ion chemistry");
            };
            (geom.n_rows(), geom.n_fragments())
        };
        for unannotated in [
            UnannotatedPeaks::Skip,
            UnannotatedPeaks::Fail,
            UnannotatedPeaks::Keep,
        ] {
            assert_eq!(read(unannotated), (10, 736), "under {unannotated:?}");
        }
    }

    /// `KeepAll` is the one policy that asks the library nothing: it discards
    /// the annotations every peak has, so the arena it produces is uniform
    /// whatever the file annotated. The mixed library is 1242 peaks and 1242
    /// fragments under it, against the 736 every other policy comes back with.
    #[test]
    fn keep_all_stores_every_peak_and_discards_the_annotations() {
        let TargetTable::Mzpaf { geom, frag_intens } = read_mzspeclib_library_file(
            &fixture("target_decoy_attribute_set.mzspeclib.txt"),
            deciding_unannotated(UnannotatedPeaks::KeepAll),
        )
        .expect("fixture loads") else {
            panic!("mzSpecLib carries ion chemistry");
        };
        assert_eq!(geom.n_rows(), 10);
        assert_eq!(geom.n_fragments(), 1242, "every peak the file declares");
        assert_eq!(
            frag_intens.expect("mzSpecLib fills the sidecar").len(),
            1242
        );
        for row in geom.rows() {
            for label in geom.frag_labels(row) {
                assert_eq!(
                    label.to_string().chars().next(),
                    Some('?'),
                    "an annotation this policy discarded left a label behind"
                );
            }
        }

        // Nothing consults the library's own annotations under this policy, so
        // the entry-wise contradiction the other policies refuse is not one
        // here: there is no decision left for an entry to contradict.
        let TargetTable::Mzpaf { geom, .. } = read_mzspeclib_library_file(
            &fixture("entry_annotates_after_one_that_does_not.mzspeclib.txt"),
            deciding_unannotated(UnannotatedPeaks::KeepAll),
        )
        .expect("the mixture is not a contradiction under KeepAll") else {
            panic!("mzSpecLib carries ion chemistry");
        };
        assert_eq!(geom.n_fragments(), 4, "both peaks of both entries");
    }

    /// An entry with more peaks than it has unknown labels to number them with.
    /// A DDA consensus spectrum is that shape; no committed fixture is, because
    /// 300 peak lines is not a file anyone reads in a review, so this one is
    /// written here instead.
    ///
    /// Intensity rises with m/z, which makes the 255 survivors the top 255 by
    /// m/z as well and the count assertion a claim about which peaks were kept.
    #[test]
    fn an_entry_over_the_label_ceiling_keeps_only_its_loudest_peaks() {
        const PEAKS: usize = 300;
        let mut library = String::from(
            "<mzSpecLib>\n\
             MS:1003186|library format version=1.0\n\
             MS:1003188|library name=over_the_label_ceiling\n\
             <Spectrum=1>\n\
             MS:1003061|library spectrum name=CONSENSUS\n\
             MS:1000744|selected ion m/z=700.0\n",
        );
        library.push_str(&format!("MS:1003059|number of peaks={PEAKS}\n"));
        library.push_str("<Analyte=1>\nMS:1000041|charge state=1\n<Peaks>\n");
        for peak in 0..PEAKS {
            library.push_str(&format!("{}\t{}.0\n", 100.0 + peak as f64, peak + 1));
        }
        let dir = tempfile::tempdir().expect("a temp dir");
        let path = dir.path().join("over_the_label_ceiling.mzspeclib.txt");
        std::fs::write(&path, library).expect("the generated library is written");

        // The ceiling belongs to the label, not to the policy: `Keep` mints one
        // label per peak for a library that annotates nothing, so a fully
        // unannotated entry reaches it exactly as `KeepAll` does.
        for unannotated in [UnannotatedPeaks::Keep, UnannotatedPeaks::KeepAll] {
            let (table, degradation) =
                read_counting_degradation(&path, deciding_unannotated(unannotated))
                    .expect("an entry over the ceiling loads rather than failing");
            let TargetTable::Mzpaf { geom, frag_intens } = table else {
                panic!("mzSpecLib carries ion chemistry");
            };
            let row = geom.rows().next().expect("one row");
            assert_eq!(
                geom.frag_labels(row).len(),
                UNKNOWN_LABELS_PER_ENTRY,
                "under {unannotated:?}"
            );
            assert_eq!(degradation.total_peaks, PEAKS);
            assert_eq!(
                degradation.peaks_over_the_label_ceiling,
                PEAKS - UNKNOWN_LABELS_PER_ENTRY
            );

            let quietest_kept = 1.0 + (PEAKS - UNKNOWN_LABELS_PER_ENTRY) as f32;
            let intens = frag_intens.expect("mzSpecLib fills the sidecar");
            assert_eq!(
                intens.iter().copied().fold(f32::INFINITY, f32::min),
                quietest_kept,
                "the 45 quietest peaks are the ones dropped"
            );
            assert_eq!(
                geom.frag_mzs(row).first().copied(),
                Some(100.0 + (PEAKS - UNKNOWN_LABELS_PER_ENTRY) as f64),
                "the survivors stay in the order the file wrote them"
            );
        }
    }

    /// The library-level decision waits for an entry that has peaks. This
    /// library's first entry declares none, and its second annotates both of
    /// its own: an entry with nothing to say deciding for the library would
    /// make the second entry a contradiction and refuse the file.
    #[test]
    fn an_entry_with_no_peaks_decides_nothing_about_the_library() {
        let geom = arena("first_entry_declares_no_peaks.mzspeclib.txt");
        assert_eq!(geom.n_rows(), 2);
        let (empty, annotated) = (geom.rows().next().unwrap(), geom.rows().nth(1).unwrap());
        assert_eq!(geom.frag_labels(empty).len(), 0, "it declared no peaks");
        assert_eq!(geom.frag_labels(annotated).len(), 2);
    }

    /// A library-wide preflight makes mixed annotation behavior independent of
    /// entry order: once any entry annotates peaks, empty annotations are noise.
    #[test]
    fn annotated_entry_after_unannotated_entry_uses_library_policy() {
        let geom = arena("entry_annotates_after_one_that_does_not.mzspeclib.txt");
        let (unannotated, annotated) = (geom.rows().next().unwrap(), geom.rows().nth(1).unwrap());
        assert!(geom.frag_labels(unannotated).is_empty());
        assert!(!geom.frag_labels(annotated).is_empty());

        let reversed = arena("entry_annotates_before_one_that_does_not.mzspeclib.txt");
        for id in ["PEPTIDEK/2", "SAMPLERK/2"] {
            let count = |library: &TargetColumns<IonAnnot>| {
                let row = library
                    .rows()
                    .find(|row| library.library_id(*row).to_string() == id)
                    .unwrap();
                library.frag_labels(row).len()
            };
            assert_eq!(count(&geom), count(&reversed), "entry order changed {id}");
        }
    }

    /// Five targets and five decoys, where the only thing marking a decoy is
    /// `MS:1003212|library attribute set name=DECOY` pointing at a header set
    /// that carries the origin type. Before the upstream attribute-set fix this
    /// file read as ten targets, so the count is the assertion that matters.
    #[test]
    fn decoys_declared_only_through_an_attribute_set_are_decoys() {
        let geom = arena("target_decoy_attribute_set.mzspeclib.txt");
        assert_eq!(geom.n_rows(), 10);
        let decoys = geom.rows().filter(|r| geom.is_decoy(*r)).count();
        assert_eq!(decoys, 5, "five shipped decoys, declared only by set name");
    }

    /// `DecoyPolicy::Force` drops shipped decoys at the row level, which is
    /// what makes `--decoy-strategy force` mean anything: with none in the
    /// arena, `seal()` has no reason to rewrite `MassShift` to `Stored`, so the
    /// mass-shift decoys the user asked for are the ones
    /// scored.
    #[test]
    fn skipping_shipped_decoys_leaves_only_targets() {
        let path = fixture("target_decoy_attribute_set.mzspeclib.txt");
        let TargetTable::Mzpaf { geom, .. } =
            read_mzspeclib_library_file(&path, deciding_decoys(DecoyPolicy::Force))
                .expect("fixture loads")
        else {
            panic!("mzSpecLib carries ion chemistry");
        };
        assert_eq!(geom.n_rows(), 5, "the five targets, without their decoys");
        assert_eq!(geom.n_stored_decoys(), 0);

        // The intensity sidecar has to shrink with the rows, or it stops being
        // parallel to the fragment arena.
        let TargetTable::Mzpaf { frag_intens, .. } =
            read_mzspeclib_library_file(&path, deciding_decoys(DecoyPolicy::Force))
                .expect("fixture loads")
        else {
            unreachable!()
        };
        assert_eq!(
            frag_intens.expect("mzSpecLib fills the sidecar").len(),
            geom.n_fragments()
        );
    }

    /// `MS:1003259|related spectrum keys` names the target a decoy came from,
    /// so the two share a group and compete. Five pairs, ten rows.
    #[test]
    fn a_declared_pair_becomes_one_decoy_group() {
        let geom = arena("target_decoy_attribute_set.mzspeclib.txt");
        let groups: std::collections::HashSet<_> =
            geom.rows().map(|r| geom.decoy_group_code(r)).collect();
        assert_eq!(groups.len(), 5, "each decoy competes with its own target");
        let rows: Vec<_> = geom.rows().collect();
        assert_eq!(
            geom.decoy_group(rows[6]),
            crate::models::SourceId::Numeric(7)
        );
        assert_eq!(
            geom.decoy_group(rows[9]),
            crate::models::SourceId::Numeric(7)
        );
        assert_eq!(geom.decoy_group(rows[8]), geom.library_id(rows[8]));
    }

    /// The two exports disagree on nearly every term, so reading both is what
    /// exercises the ladders rather than one file's habits.
    #[test]
    fn the_two_vendor_exports_disagree_and_both_load() {
        // DIA-NN writes `MS:1000744|selected ion m/z` and no retention time.
        let diann = arena("diann_export.mzspeclib.txt");
        assert!(diann.n_rows() > 0);
        assert!(
            diann.decoy_groups.is_none(),
            "unlinked rows store no group column"
        );
        let first = diann.rows().next().unwrap();
        assert!((diann.precursor_mz(first) - 778.412_96).abs() < 1e-4);
        assert_eq!(diann.charge(first), 2);
        assert_eq!(
            diann.library_rt(first).map(|rt| rt.0),
            None,
            "DIA-NN declares no RT"
        );
        assert_eq!(
            diann.library_id(first).to_string(),
            "AAAAAAAAAAAAAAAASAGGK2"
        );

        // Spectronaut writes `MS:1003208|experimental precursor monoisotopic
        // m/z`, which mzannotate routes to the isolation window rather than to
        // the selected ion, so the DIA-NN field reads zero here.
        let spectronaut = arena("spectronaut_export.mzspeclib.txt");
        let first = spectronaut.rows().next().unwrap();
        assert!((spectronaut.precursor_mz(first) - 405.763_44).abs() < 1e-3);
        assert_eq!(spectronaut.charge(first), 2);
        assert!(
            (spectronaut.mobility(first).unwrap() - 0.762_965_5).abs() < 1e-6,
            "ion mobility drift time, the spelling both exports use"
        );
        assert!(
            spectronaut.library_rt(first).map(|rt| rt.0).unwrap() > 0.0,
            "Spectronaut declares RT"
        );
    }

    /// Fragment labels carry ion chemistry rather than an opaque name, and the
    /// m/z stored beside them is theoretical.
    #[test]
    fn fragment_labels_carry_ion_chemistry() {
        let geom = arena("diann_export.mzspeclib.txt");
        let first = geom.rows().next().unwrap();
        let labels: Vec<String> = geom
            .frag_labels(first)
            .iter()
            .map(ToString::to_string)
            .collect();
        assert!(labels.contains(&"b6".to_string()), "got {labels:?}");
        assert!(labels.contains(&"y5".to_string()), "got {labels:?}");

        let b6 = geom
            .frag_labels(first)
            .iter()
            .position(|l| l.to_string() == "b6")
            .unwrap();
        assert!(
            (geom.frag_mzs(first)[b6] - 427.229_95).abs() < 1e-3,
            "b6 at its theoretical m/z"
        );
    }

    /// Compression is the form a stored library is meant to keep, so a gzipped
    /// library has to be indistinguishable from its plain twin.
    #[test]
    fn a_gzipped_library_produces_the_same_arena() {
        let plain = arena("diann_export.mzspeclib.txt");
        let gzipped = arena("diann_export.mzspeclib.txt.gz");
        assert_eq!(plain.n_rows(), gzipped.n_rows());
        for (a, b) in plain.rows().zip(gzipped.rows()) {
            assert_eq!(
                plain.library_id(a).to_string(),
                gzipped.library_id(b).to_string()
            );
            assert_eq!(plain.precursor_mz(a), gzipped.precursor_mz(b));
            assert_eq!(plain.charge(a), gzipped.charge(b));
            assert_eq!(
                plain.library_rt(a).map(|rt| rt.0),
                gzipped.library_rt(b).map(|rt| rt.0)
            );
            assert_eq!(plain.mobility(a), gzipped.mobility(b));
            assert_eq!(plain.frag_mzs(a), gzipped.frag_mzs(b));
            assert_eq!(plain.frag_labels(a), gzipped.frag_labels(b));
        }
    }

    /// Reading an undefined set as all-targets produces an FDR number that is
    /// wrong rather than absent, which is the worse failure.
    #[test]
    fn an_undefined_attribute_set_is_an_error() {
        let Err(err) = super::super::library_file::read_targets(fixture(
            "undefined_attribute_set.mzspeclib.txt",
        )) else {
            panic!("an unresolvable set claim must not load");
        };
        let msg = format!("{err:?}");
        assert!(
            msg.contains("DECOY"),
            "names the set it could not resolve: {msg}"
        );
    }

    /// Two predicted entries, alike but for the second claiming the `Decoy` set.
    /// A decoy declaration replaces the origin type without saying anything
    /// about how the masses were produced, so the decoy has to keep the peaks
    /// its target keeps.
    #[test]
    fn a_decoy_declaration_costs_an_entry_none_of_its_fragments() {
        let geom = arena("minimal_predicted_decoy.mzspeclib.txt");
        assert_eq!(geom.n_rows(), 2);
        let (target, decoy) = (geom.rows().next().unwrap(), geom.rows().nth(1).unwrap());
        assert!(!geom.is_decoy(target) && geom.is_decoy(decoy));

        let labels = |row| {
            geom.frag_labels(row)
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
        };
        assert_eq!(labels(decoy).len(), 2, "both peaks, as the file declares");
        assert_eq!(labels(decoy), labels(target));
    }

    /// The `Spectrum=all` fallback is the library's claim, not an override of the
    /// entry's own: an entry naming `MS:1003073|observed spectrum` has said its
    /// m/z values are measured and its unresolvable peaks are dropped, while the
    /// decoy beside it -- which said nothing about mass provenance -- keeps its.
    #[test]
    fn an_entry_declaring_its_masses_observed_is_taken_at_its_word() {
        let geom = arena("entry_overrides_library_origin_type.mzspeclib.txt");
        assert_eq!(geom.n_rows(), 3);
        let row = |name: &str| {
            geom.rows()
                .find(|r| geom.library_id(*r).to_string() == name)
                .expect("fixture names every entry")
        };
        assert_eq!(geom.frag_labels(row("PEPTIDEK/2")).len(), 2, "predicted");
        assert_eq!(geom.frag_labels(row("PDITPEEK/2")).len(), 2, "the decoy");
        assert_eq!(
            geom.frag_labels(row("SAMPLERK/2")).len(),
            0,
            "an observed spectrum offers no theoretical m/z to store"
        );
    }

    /// A whole entry lost is not the same shape of loss as a peak lost here and
    /// there, so it gets its own count. Both entries in this library declare two
    /// peaks and neither peak can be given a theoretical m/z.
    #[test]
    fn an_entry_whose_every_peak_was_dropped_is_counted() {
        let (table, degradation) = read_counting_degradation(
            &fixture("observed_without_annotation_masses.mzspeclib.txt"),
            deciding_decoys(DecoyPolicy::Never),
        )
        .expect("fixture loads");
        let TargetTable::Mzpaf { geom, .. } = table else {
            panic!("mzSpecLib carries ion chemistry");
        };
        assert_eq!(geom.n_rows(), 2);
        assert_eq!(geom.n_fragments(), 0, "nothing reached the arena");
        assert_eq!(degradation.rows_without_fragments, 2);
        assert_eq!(degradation.peaks_without_theoretical_mz, 4);

        // An entry that declares peaks and keeps them is not counted, and
        // neither is one that declares none.
        let (_, degradation) = read_counting_degradation(
            &fixture("minimal_predicted_decoy.mzspeclib.txt"),
            deciding_decoys(DecoyPolicy::Never),
        )
        .expect("fixture loads");
        assert_eq!(degradation.rows_without_fragments, 0);
    }

    /// mzSpecLib v1.0 §4.1.6 writes `MS:1003065|spectrum aggregation type`
    /// grouped with its replicate count, and mzannotate keeps a group it does
    /// not special-case out of the flattened params. Nothing else in this
    /// library says how the masses were produced -- there is no `MS:1003072`
    /// anywhere in it, so no library fallback either -- which leaves the grouped
    /// declaration as the only thing that can give a bare `b2` a theoretical
    /// m/z.
    #[test]
    fn a_grouped_aggregation_type_declares_an_entry_predicted() {
        let geom = arena("grouped_predicted_aggregation_type.mzspeclib.txt");
        assert_eq!(geom.n_rows(), 2);
        let (target, decoy) = (geom.rows().next().unwrap(), geom.rows().nth(1).unwrap());
        assert!(!geom.is_decoy(target) && geom.is_decoy(decoy));
        assert_eq!(geom.frag_labels(target).len(), 2, "the target's two peaks");
        assert_eq!(geom.frag_labels(decoy).len(), 2, "and the decoy's");
    }

    /// An entry naming a decoy subtype and `MS:1003074|predicted spectrum` is
    /// asserting both, which mzSpecLib v1.0 §4.1.11 leaves room for: repeated
    /// instances whose values reconcile are not a case for last-wins. So it is a
    /// decoy, and its m/z values are calculated -- not whichever of the two the
    /// file happened to write first.
    #[test]
    fn an_entry_naming_two_origin_types_asserts_both_of_them() {
        let geom = arena("entry_declares_predicted_and_decoy.mzspeclib.txt");
        assert_eq!(geom.n_rows(), 2);
        let (target, both) = (geom.rows().next().unwrap(), geom.rows().nth(1).unwrap());
        assert!(!geom.is_decoy(target));
        assert!(
            geom.is_decoy(both),
            "a second origin type does not withdraw the decoy claim"
        );
        assert_eq!(
            geom.frag_labels(both).len(),
            2,
            "and the decoy claim does not withdraw the predicted one"
        );
    }

    /// A shipped decoy that `--decoy-strategy force` drops is not an entry
    /// scoring against nothing, because it does not score. The count and the row
    /// total it is reported against have to measure the same entries, or the
    /// warning asserts a consequence for rows that are not in the arena and can
    /// exceed its own denominator.
    ///
    /// This also pins the library fallback on the library: the `Spectrum=all`
    /// set here declares its entries observed, so the decoy that overrode the
    /// origin type with `MS:1003195` has nothing to fall back to and its bare
    /// annotations reach no theoretical m/z.
    #[test]
    fn a_dropped_decoy_is_not_reported_as_scoring_against_nothing() {
        let path = fixture("shipped_decoy_without_readable_peaks.mzspeclib.txt");

        let (table, degradation) =
            read_counting_degradation(&path, deciding_decoys(DecoyPolicy::Never))
                .expect("fixture loads");
        let TargetTable::Mzpaf { geom, .. } = table else {
            panic!("mzSpecLib carries ion chemistry");
        };
        assert_eq!(geom.n_rows(), 2, "the target and its shipped decoy");
        assert_eq!(geom.rows().filter(|r| geom.is_decoy(*r)).count(), 1);
        assert_eq!(
            geom.n_fragments(),
            0,
            "an observed library offers neither entry a theoretical m/z"
        );
        assert_eq!(degradation.rows_without_fragments, 2);

        let (table, degradation) =
            read_counting_degradation(&path, deciding_decoys(DecoyPolicy::Force))
                .expect("fixture loads");
        let TargetTable::Mzpaf { geom, .. } = table else {
            panic!("mzSpecLib carries ion chemistry");
        };
        assert_eq!(geom.n_rows(), 1, "the decoy never reached the arena");
        assert_eq!(
            degradation.rows_without_fragments, 1,
            "the target lost its peaks; the dropped decoy lost nothing"
        );
        assert!(degradation.rows_without_fragments <= geom.n_rows());
    }

    /// The format this project writes, read back by the reader that has to read
    /// it. It exercises every term msspeculator actually emits rather than the
    /// terms a vendor happens to use: `MS:1002815|inverse reduced ion mobility`
    /// for the timsTOF axis, `MS:1000896` for retention, and the
    /// project-defined `msspeculator:decoy_group` for the target/decoy
    /// pairing.
    ///
    /// Stored as plain text, not gzipped, so it can be read in a review; the
    /// gzip path is covered by `diann_export.mzspeclib.txt.gz`. It was written
    /// by `timsseek library predict` and records how, in its own header: every
    /// `msspeculator:` attribute in the `<mzSpecLib>` block names one setting,
    /// including the FASTA's path and BLAKE2b digest, the model, and the
    /// digestion bounds. Regenerating it means reading those back off the
    /// fixture rather than guessing at flags.
    #[test]
    fn the_format_this_project_writes_reads_back() {
        let geom = arena("msspeculator_built.mzspeclib.txt");
        assert_eq!(geom.n_rows(), 4, "two targets and their two decoys");
        assert_eq!(geom.rows().filter(|r| geom.is_decoy(*r)).count(), 2);
        assert!(
            geom.rows()
                .all(|r| matches!(geom.decoy_group(r), crate::models::SourceId::Numeric(_)))
        );

        let groups: std::collections::HashSet<_> =
            geom.rows().map(|r| geom.decoy_group_code(r)).collect();
        assert_eq!(
            groups.len(),
            2,
            "`decoy_group` puts each decoy in its target's group"
        );

        // Four peaks per entry, decoys included: the writer's `Decoy` set
        // replaces the origin type and leaves the aggregation type alone, and a
        // decoy with no fragments would be an FDR estimated against nothing.
        assert_eq!(geom.n_fragments(), 16);
        for row in geom.rows() {
            assert_eq!(
                geom.frag_labels(row).len(),
                4,
                "{} carries the four peaks it declares",
                geom.library_id(row),
            );
        }

        let first = geom.rows().next().unwrap();
        assert_eq!(geom.library_id(first).to_string(), "VLSAAKPEDR/2");
        assert_eq!(geom.charge(first), 2);
        assert!((geom.precursor_mz(first) - 543.301_11).abs() < 1e-4);
        assert!(
            (geom.mobility(first).unwrap() - 1.182_379_6).abs() < 1e-6,
            "the timsTOF mobility axis, which neither vendor export uses"
        );
        assert_eq!(
            geom.analyte(first)
                .peptide
                .known()
                .map_or("", |p| p.residues),
            "VLSAAKPEDR"
        );
        assert_eq!(geom.frag_labels(first).len(), 4);
        // Normalized RT remains an index, even when the exporter labels it minute.
        assert_eq!(
            geom.rt_axis(),
            &crate::RtAxis::NormalizedIndex { scale: Some("linear interpolation anchored at TFAHTESHISK = 0 and SILDYVSLVEK = 100 (PROCAL standards, PROSPECT convention)".into()) }
        );
        assert!((geom.library_rt(first).map(|rt| rt.0).unwrap() - 1.559414).abs() < 1e-5);
    }

    /// A third-party library carries no `msspeculator:` attributes and no
    /// pairing. It loads, with every row its own group.
    #[test]
    fn a_library_without_provenance_loads() {
        let geom = arena("spectronaut_export.mzspeclib.txt");
        assert!(geom.n_rows() > 0);
        let groups: std::collections::HashSet<_> =
            geom.rows().map(|r| geom.decoy_group_code(r)).collect();
        assert_eq!(
            groups.len(),
            geom.n_rows(),
            "no pairing declared, so a row competes only with its own variants"
        );
    }

    /// Every entry in this fixture declares `MS:1000894|retention time` in
    /// `UO:0000010|second`, so every entry has to come back with the seconds it
    /// declared.
    ///
    /// The declared values, not a distinctness property. Several rows collapsing
    /// onto one value satisfies "more than one distinct value", and that is the
    /// shape a dropped retention time takes: six of these ten are grouped with
    /// `MS:1003174|attribute maximum` and `MS:1003175|attribute minimum`, which
    /// is where a reader is liable to lose them.
    #[test]
    fn every_declared_retention_time_survives_the_load() {
        let geom = arena("target_decoy_attribute_set.mzspeclib.txt");
        let rts: Vec<f32> = geom
            .rows()
            .map(|r| geom.library_rt(r).map(|rt| rt.0).unwrap())
            .collect();

        // Read straight off the fixture, target and decoy of each pair sharing
        // one value.
        let declared = [
            1189.6, 1189.6, 2622.1, 2622.1, 4164.1, 4164.1, 1566.4, 1566.4, 1175.3, 1175.3,
        ];
        assert_eq!(rts.len(), declared.len());
        for (row, (got, want)) in rts.iter().zip(declared).enumerate() {
            assert!(
                (got - want).abs() < 0.1,
                "row {row} declares {want} s, got {got}"
            );
        }
    }

    /// Membership comes from the `is_a` closure the generator resolved, so a
    /// subtype is a decoy without being named here, and a sibling of `decoy
    /// spectrum` is not.
    #[test]
    fn decoy_subtypes_subsume_and_siblings_do_not() {
        assert_eq!(subsumes_decoy(1_003_192), Some(true), "decoy spectrum");
        assert_eq!(subsumes_decoy(1_003_193), Some(true), "a subtype");
        assert_eq!(subsumes_decoy(1_003_195), Some(true), "another subtype");
        assert_eq!(subsumes_decoy(1_003_073), Some(false), "observed");
        assert_eq!(subsumes_decoy(1_003_074), Some(false), "predicted");
        assert_eq!(
            subsumes_decoy(1_003_424),
            Some(false),
            "Spectronaut's origin type"
        );
    }

    /// A term outside the subtree is unrecognised, not a target. The caller
    /// reports it rather than deciding silently.
    #[test]
    fn a_term_outside_the_subtree_does_not_resolve() {
        assert_eq!(subsumes_decoy(9_999_999), None);
        assert_eq!(subsumes_decoy(0), None);
    }

    #[test]
    fn an_unknown_origin_type_is_refused_at_file_boundary() {
        let Err(err) = read_mzspeclib_library_file(
            &fixture("unknown_origin_type.mzspeclib.txt"),
            LoadPolicy::default(),
        ) else {
            panic!("unknown origin must not silently become a target");
        };
        assert!(format!("{err:?}").contains("unknown spectrum origin type"));
    }

    /// Both terms whose definitions state the m/z is calculated, and one whose
    /// definition states the opposite.
    #[test]
    fn only_calculated_mz_origin_types_declare_theoretical_mz() {
        assert!(declares_theoretical_mz(1_003_074), "predicted spectrum");
        assert!(declares_theoretical_mz(1_003_424), "Spectronaut's");
        assert!(!declares_theoretical_mz(1_003_073), "observed spectrum");
    }

    /// The namespace boundary. Comparing accessions as integers is correct only
    /// after the vocabulary is established, so the same number in another
    /// vocabulary must not match. UO reaches 1010060, above every accession
    /// this file names, so the ranges genuinely overlap.
    #[test]
    fn an_accession_in_another_vocabulary_is_not_an_ms_term() {
        use mzannotate::mzdata::params::{
            Param,
            Value,
        };

        let term = |cv: Option<ControlledVocabulary>| Param {
            name: "spectrum origin type".to_string(),
            value: Value::String("MS:1003192|decoy spectrum".to_string()),
            accession: Some(SPECTRUM_ORIGIN_TYPE),
            controlled_vocabulary: cv,
            unit: Default::default(),
        };

        assert!(is_ms_term(
            &term(Some(ControlledVocabulary::MS)),
            SPECTRUM_ORIGIN_TYPE
        ));
        assert!(
            !is_ms_term(&term(Some(ControlledVocabulary::UO)), SPECTRUM_ORIGIN_TYPE),
            "the same number in the Unit Ontology is a different term"
        );
        assert!(
            !is_ms_term(&term(None), SPECTRUM_ORIGIN_TYPE),
            "a param with no vocabulary names no controlled term"
        );
    }

    /// A library of annotated entries at the given `(selected ion m/z, charge)`,
    /// named `p<i>` in order. Annotated, so an unfiltered load derives mass-shift
    /// decoys.
    fn precursor_library(entries: &[(f64, u8)]) -> (tempfile::TempDir, PathBuf) {
        let mut text = String::from(
            "<mzSpecLib>\nMS:1003186|library format version=1.0\nMS:1003188|library name=precursors\n",
        );
        for (i, (mz, charge)) in entries.iter().enumerate() {
            text.push_str(&format!(
                "<Spectrum={}>\nMS:1003061|library spectrum name=p{i}\nMS:1000041|charge state={charge}\n\
                 MS:1000744|selected ion m/z={mz}\nMS:1003059|number of peaks=2\n<Analyte=1>\n\
                 MS:1003270|proforma peptidoform ion notation=PEPTIDEK/{charge}\n<Peaks>\n\
                 227.10\t0.5\tb2\n376.20\t1.0\ty3\n\n",
                i + 1
            ));
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("precursors.mzspeclib.txt");
        std::fs::write(&path, text).unwrap();
        (dir, path)
    }

    fn read_filtered(path: &Path, precursor: crate::models::PrecursorFilter) -> TargetTable {
        read_mzspeclib_library_file(
            path,
            LoadPolicy {
                precursor,
                ..Default::default()
            },
        )
        .unwrap()
    }

    fn ids_and_sidecar(table: &TargetTable) -> (Vec<String>, &TargetColumns<IonAnnot>) {
        let TargetTable::Mzpaf { geom, frag_intens } = table else {
            panic!("mzSpecLib carries ion chemistry");
        };
        assert_eq!(frag_intens.as_ref().unwrap().len(), geom.n_fragments());
        (
            geom.rows()
                .map(|r| geom.library_id(r).to_string())
                .collect(),
            geom,
        )
    }

    fn fragmented(lower: f64, upper: f64) -> crate::utils::TupleRange<f64> {
        crate::utils::TupleRange::try_new(lower, upper).unwrap()
    }

    /// Rows whose mono is outside the widened range are never pushed: their
    /// fragments and intensities are absent, and the arena counts them.
    #[test]
    fn a_fragmented_range_drops_rows_outside_it_while_reading() {
        let (_dir, path) = precursor_library(&[(300.0, 2), (500.0, 2), (900.0, 2), (1300.0, 2)]);
        let filter = crate::models::PrecursorFilter::padded(fragmented(400.0, 1200.0), 0.0, 0.0, 3);
        let table = read_filtered(&path, filter);
        let (ids, geom) = ids_and_sidecar(&table);
        assert_eq!(ids, ["p1", "p2"]);
        assert_eq!(geom.scope().filter, filter);
        assert_eq!(geom.scope().rows_dropped, 2);
    }

    /// A row keeps the `<Spectrum=N>` key it was read under, whatever the
    /// filter dropped around it, and the key source counts the whole file.
    #[test]
    fn rows_keep_their_spectrum_keys_through_the_filter() {
        let (_dir, path) = precursor_library(&[(300.0, 2), (500.0, 2), (900.0, 2), (1300.0, 2)]);
        let filter = crate::models::PrecursorFilter::padded(fragmented(400.0, 1200.0), 0.0, 0.0, 3);
        let table = read_filtered(&path, filter);
        let (_, geom) = ids_and_sidecar(&table);
        let keys: Vec<u64> = geom.rows().map(|row| geom.entry_key(row)).collect();
        assert_eq!(keys, [2, 3]);
        assert_eq!(
            geom.key_source(),
            crate::models::KeySource::SpectrumKeys { count: 4 }
        );
    }

    /// Two entries under one key would join as one entry across runs.
    #[test]
    fn a_repeated_spectrum_key_is_an_error() {
        let (_dir, path) = precursor_library(&[(500.0, 2), (600.0, 2)]);
        let text = std::fs::read_to_string(&path)
            .unwrap()
            .replace("<Spectrum=2>", "<Spectrum=1>");
        std::fs::write(&path, text).unwrap();
        let error = read_mzspeclib_library_file(&path, LoadPolicy::default())
            .err()
            .expect("a repeated key fails the load");
        assert!(
            matches!(
                error,
                TargetReadingError::Build(crate::models::TargetBuildError::DuplicateSpectrumKey {
                    key: 1
                })
            ),
            "{error:?}"
        );
    }

    /// A row just past the edge is dropped by the bare range and kept once the
    /// range is padded.
    #[test]
    fn padding_keeps_rows_just_past_the_edge() {
        // The bare range ends at 1200 + 14.016 (the minus decoy's reach), short
        // of 1217; padded by 5 it reaches past it.
        let (_dir, path) = precursor_library(&[(1217.0, 2), (800.0, 2)]);
        let bare = read_filtered(
            &path,
            crate::models::PrecursorFilter::padded(fragmented(400.0, 1200.0), 0.0, 0.0, 3),
        );
        assert_eq!(ids_and_sidecar(&bare).0, ["p1"]);
        let padded = read_filtered(
            &path,
            crate::models::PrecursorFilter::padded(fragmented(400.0, 1200.0), 5.0, 5.0, 3),
        );
        assert_eq!(ids_and_sidecar(&padded).0, ["p0", "p1"]);
        assert_eq!(ids_and_sidecar(&padded).1.scope().rows_dropped, 0);
    }

    /// No range known (the probe failed): every row is read.
    #[test]
    fn an_unrestricted_load_keeps_every_row() {
        let (_dir, path) = precursor_library(&[(300.0, 2), (500.0, 2), (1300.0, 2)]);
        let table = read_filtered(&path, crate::models::PrecursorFilter::Unrestricted);
        let (ids, geom) = ids_and_sidecar(&table);
        assert_eq!(ids, ["p0", "p1", "p2"]);
        assert_eq!(geom.scope().rows_dropped, 0);
    }

    /// The load keeps a superset of what the search scores: every entry
    /// (target or derived decoy) that passes the search's unpadded gate in an
    /// unfiltered load belongs to a row the filtered load kept. Swept across
    /// both edges at every charge, where decoy reach and isotopes matter.
    #[test]
    fn the_load_filter_never_drops_an_entry_the_search_gate_scores() {
        let range = fragmented(400.0, 1200.0);
        let mut entries = Vec::with_capacity(4 * 2 * 161);
        for charge in 1..=4u8 {
            for edge in [400.0, 1200.0] {
                for step in 0..=160 {
                    entries.push((edge - 20.0 + 0.25 * f64::from(step), charge));
                }
            }
        }
        let (_dir, path) = precursor_library(&entries);
        let unfiltered = read_filtered(&path, crate::models::PrecursorFilter::Unrestricted);
        let filtered = read_filtered(
            &path,
            crate::models::PrecursorFilter::padded(range, 0.0, 0.0, 3),
        );
        let (_, all) = ids_and_sidecar(&unfiltered);
        let (kept, trimmed) = ids_and_sidecar(&filtered);
        assert!(matches!(
            all.capabilities().decoys,
            crate::models::DecoyStrategy::MassShift { .. }
        ));

        let kept: std::collections::HashSet<String> = kept.into_iter().collect();
        let mut scored = 0;
        for flat in all.flats() {
            let query = all.item_at(flat);
            let mono = crate::traits::Target::mono_precursor_mz(&query);
            if crate::models::precursor_in_fragmented_range(range, mono) {
                scored += 1;
                let id = all.library_id(query.row()).to_string();
                assert!(
                    kept.contains(&id),
                    "{id} scored at {mono} but dropped at load"
                );
            }
        }
        assert!(scored > 0);
        let dropped = trimmed.scope().rows_dropped;
        assert!(dropped > 0, "the sweep reaches past the charge-1 reach");
        assert_eq!(kept.len() as u64 + dropped, all.n_rows() as u64);
    }

    /// `filter_mzspeclib` records the full library's RT extent, so the
    /// filtered file reads back with the extent of the file it was cut from,
    /// gzipped or not, and filtering it again keeps that extent.
    #[test]
    fn a_filtered_file_records_the_full_library_rt_range() {
        use std::io::Write;

        let source = fixture("msspeculator_built.mzspeclib.txt");
        let dir = tempfile::tempdir().unwrap();
        let gzipped = dir.path().join("built.mzspeclib.txt.gz");
        let mut encoder = flate2::write::GzEncoder::new(
            std::fs::File::create(&gzipped).unwrap(),
            flate2::Compression::fast(),
        );
        encoder.write_all(&std::fs::read(&source).unwrap()).unwrap();
        encoder.finish().unwrap();
        let unrestricted = crate::models::PrecursorFilter::Unrestricted;
        let full = read_filtered(&source, unrestricted);
        let (all, full_geom) = ids_and_sidecar(&full);
        let full_range = full_geom.scope().library_rt_range;
        assert!(full_range.is_some());
        let range: PrecursorMzRange = "500:600".parse().unwrap();

        for input in [source.clone(), gzipped] {
            let once = dir.path().join("once.mzspeclib.txt");
            let twice = dir.path().join("twice.mzspeclib.txt");
            filter_mzspeclib(&input, &once, range, |_| {}).unwrap();
            filter_mzspeclib(&once, &twice, range, |_| {}).unwrap();
            for output in [&once, &twice] {
                let table = read_filtered(output, unrestricted);
                let (kept, geom) = ids_and_sidecar(&table);
                assert!(!kept.is_empty() && kept.len() < all.len(), "{output:?}");
                assert_eq!(geom.scope().library_rt_range, full_range, "{output:?}");
            }
        }
    }

    /// A spectrum outside the filter is decided on its record, before it is
    /// materialized: its unparseable peak fails the unfiltered load and never
    /// reaches the filtered one.
    #[test]
    fn a_spectrum_outside_the_filter_is_never_materialized() {
        let (_dir, path) = precursor_library(&[(500.0, 2), (1300.0, 2)]);
        let text = std::fs::read_to_string(&path).unwrap();
        let (kept, dropped) = text.split_at(text.find("<Spectrum=2>").unwrap());
        std::fs::write(
            &path,
            format!("{kept}{}", dropped.replace("\ty3\n", "\tnot-an-ion\n")),
        )
        .unwrap();
        assert!(read_mzspeclib_library_file(&path, LoadPolicy::default()).is_err());

        let only_500 = crate::models::PrecursorFilter::Within(fragmented(500.0, 500.0));
        let table = read_filtered(&path, only_500);
        let (ids, geom) = ids_and_sidecar(&table);
        assert_eq!(ids, ["p0"]);
        assert_eq!(geom.scope().rows_dropped, 1);
    }
}
