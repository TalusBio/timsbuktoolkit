use super::diann_io::{
    read_parquet_library_file as read_diann_parquet,
    read_targets as read_diann_tsv,
    sniff_diann_library_file,
    sniff_diann_parquet_library_file,
};
use super::diann_speclib_io::{
    read_diann_speclib_library_file,
    sniff_diann_speclib_library_file,
};
use super::elution_group_inputs::{
    ElutionGroupInput,
    ElutionGroupInputError,
};
use super::mzspeclib_io::{
    read_mzspeclib_library_file,
    sniff_mzspeclib_library_file,
};
use super::precursor_extras::PrecursorExtras;
use super::skyline_io::{
    read_targets as read_skyline_csv,
    sniff_skyline_library_file,
};
use super::spectronaut_io::{
    read_targets as read_spectronaut_tsv,
    sniff_spectronaut_library_file,
};
use crate::OwnedTarget;
use crate::ion::IonAnnot;
use crate::models::capabilities::{
    DecoyPolicy,
    LoadPolicy,
};
use crate::models::{
    LibraryScope,
    Row,
    SourceIdError,
    TargetBuildError,
    TargetCapabilities,
    TargetColumns,
    TargetColumnsBuilder,
};
use std::path::Path;
use std::sync::Arc;
use tracing::{
    debug,
    info,
    warn,
};

#[derive(Debug)]
pub enum TargetReadingError {
    IoError(std::io::Error),
    SerdeJsonError(serde_json::Error),
    ElutionGroupInputError(ElutionGroupInputError),
    UnableToParseElutionGroups,
    /// Caller-supplied ids that cannot serve as a result key.
    SourceId(SourceIdError),
    Build(TargetBuildError),
    /// A `.speclib` whose version is newer (more negative) than this reader
    /// supports.
    UnsupportedSpeclibVersion(i32),
    /// A `.speclib` structural desync / bad byte count / unexpected value, with
    /// context.
    SpeclibParse(String),
}

impl From<serde_json::Error> for TargetReadingError {
    fn from(err: serde_json::Error) -> Self {
        TargetReadingError::SerdeJsonError(err)
    }
}
impl From<TargetBuildError> for TargetReadingError {
    fn from(err: TargetBuildError) -> Self {
        Self::Build(err)
    }
}
impl From<SourceIdError> for TargetReadingError {
    fn from(err: SourceIdError) -> Self {
        TargetReadingError::SourceId(err)
    }
}
impl From<ElutionGroupInputError> for TargetReadingError {
    fn from(err: ElutionGroupInputError) -> Self {
        TargetReadingError::ElutionGroupInputError(err)
    }
}

#[derive(Debug)]
pub enum ElutionGroupCollection {
    StringLabels(Vec<OwnedTarget<String>>, Option<Vec<PrecursorExtras>>),
    MzpafLabels(Vec<OwnedTarget<IonAnnot>>, Option<Vec<PrecursorExtras>>),
}

impl ElutionGroupCollection {
    pub fn len(&self) -> usize {
        match self {
            ElutionGroupCollection::StringLabels(egs, _) => egs.len(),
            ElutionGroupCollection::MzpafLabels(egs, _) => egs.len(),
        }
    }

    /// Keep only the groups `scope` admits. JSON deserializes the whole file
    /// before any group can be decided, so this is as early as its rows can
    /// be dropped. JSON carries no reader extras to keep in step.
    fn retain_admitted(&mut self, scope: &mut LibraryScope) {
        fn retain<T: crate::KeyLike>(
            egs: &mut Vec<OwnedTarget<T>>,
            extras: &Option<Vec<PrecursorExtras>>,
            scope: &mut LibraryScope,
        ) {
            assert!(extras.is_none(), "JSON carries no reader extras");
            egs.retain(|eg| scope.admits_precursor(eg.precursor_mz(), eg.rt()));
        }
        match self {
            Self::StringLabels(egs, extras) => retain(egs, extras, scope),
            Self::MzpafLabels(egs, extras) => retain(egs, extras, scope),
        }
    }

    fn try_read_json(path: &Path) -> Result<Self, TargetReadingError> {
        let file_content = std::fs::read_to_string(path).map_err(TargetReadingError::IoError)?;
        info!("Read file content from {}", path.display());
        // First try direct deserialization
        if let Ok(egs) = Self::try_deser_direct(&file_content) {
            info!("Successfully deserialized elution groups directly");
            return Ok(egs);
        }
        // Next try deserialization via inputed format
        match Self::try_deser_inputed(&file_content) {
            Ok(egs) => {
                info!("Successfully deserialized elution groups via inputed format");
                Ok(egs)
            }
            Err(_) => Err(TargetReadingError::UnableToParseElutionGroups),
        }
    }

    fn try_deser_inputed(content: &str) -> Result<Self, TargetReadingError> {
        debug!("Attempting deserialization of elution group inputs");
        // Fragments with no labels at all. Minted as unknown-ion annotations
        // (`?1`, `?2`, ...) rather than as integers: the arena has no
        // integer-labelled variant, so integer labels were built and then
        // thrown away, which made this input unloadable.
        //
        // Tried first because `fragment_labels: null` deserializes against
        // every label type, so a later arm would claim it and mint the wrong
        // kind.
        if let Ok(eg_inputs) = serde_json::from_str::<Vec<ElutionGroupInput<IonAnnot>>>(content) {
            if eg_inputs.first().is_some_and(|x| x.needs_fragment_labels()) {
                debug!("Filling missing fragment labels with unknown-ion annotations");
                let filled: Result<Vec<_>, _> = eg_inputs
                    .into_iter()
                    .map(|x| x.try_fill_labels_annot())
                    .collect();
                let out: Result<Vec<OwnedTarget<IonAnnot>>, ElutionGroupInputError> =
                    filled?.into_iter().map(|x| x.try_into()).collect();
                return Ok(ElutionGroupCollection::MzpafLabels(out?, None));
            }
            let out: Result<Vec<OwnedTarget<IonAnnot>>, ElutionGroupInputError> =
                eg_inputs.into_iter().map(|x| x.try_into()).collect();
            return Ok(ElutionGroupCollection::MzpafLabels(out?, None));
        }
        debug!("Attempting to deserialize elution group inputs with string labels");
        if let Ok(eg_inputs) = serde_json::from_str::<Vec<ElutionGroupInput<String>>>(content) {
            let out: Result<Vec<OwnedTarget<String>>, ElutionGroupInputError> =
                eg_inputs.into_iter().map(|x| x.try_into()).collect();
            return Ok(ElutionGroupCollection::StringLabels(out?, None));
        }
        Err(TargetReadingError::UnableToParseElutionGroups)
    }

    fn try_deser_direct(content: &str) -> Result<Self, TargetReadingError> {
        // Ion annotations first, then opaque strings. Integer label types are
        // not tried: the arena has no variant for them, so claiming the input
        // here only turned a loadable file into a rejection.
        debug!("Attempting direct deserialization of elution groups");
        debug!("Attempting to deserialize elution groups with mzpaf labels");
        if let Ok(egs) = serde_json::from_str::<Vec<OwnedTarget<IonAnnot>>>(content) {
            return Ok(ElutionGroupCollection::MzpafLabels(egs, None));
        }
        debug!("Attempting to deserialize elution groups with string labels");
        if let Ok(egs) = serde_json::from_str::<Vec<OwnedTarget<String>>>(content) {
            return Ok(ElutionGroupCollection::StringLabels(egs, None));
        }
        Err(TargetReadingError::UnableToParseElutionGroups)
    }
}

/// The label-typed columnar library store returned by [`read_targets`].
///
/// One funnel: every format lands in exactly one variant. DIA-NN family formats
/// (`.speclib`/TSV/parquet) carry ion-chemistry (`IonAnnot`) labels and land in
/// [`TargetTable::Mzpaf`]; string-labelled JSON lands in [`TargetTable::Str`].
///
/// `frag_intens` is the reference-intensity sidecar, parallel to
/// `geom.frag_labels`/`geom.frag_mzs` (same length). The columnar store itself
/// stores query geometry; readers that supply reference intensities populate
/// the sidecar for scoring. Geometry-only `Mzpaf` inputs leave it `None`;
/// both variants can carry the sidecar. Target-list JSON supplies none. Extraction ignores intensities.
pub enum TargetTable {
    Mzpaf {
        geom: TargetColumns<IonAnnot>,
        frag_intens: Option<Vec<f32>>,
    },
    Str {
        geom: TargetColumns<Arc<str>>,
        frag_intens: Option<Vec<f32>>,
    },
}

impl TargetTable {
    /// Build an `Mzpaf` arena WITH the reference-intensity sidecar from
    /// `IonAnnot`-labelled groups plus their reader extras.
    ///
    /// Reference intensities are matched BY LABEL: the extras carry
    /// `(IonAnnot, intensity)` pairs, and for every fragment pushed into the
    /// arena (in `iter_fragments` order, which is the order that lands in
    /// `geom.frag_labels`) the intensity is looked up by that fragment's label.
    /// A fragment with no matching reference intensity fails the whole load
    /// loudly (never a silent zero). The resulting `frag_intens` is parallel to
    /// `geom.frag_labels`. Sequences and the per-row decoy flag are threaded in
    /// too, so `seal()` sees shipped decoys and the timsseek parse gate sees the
    /// modified sequence.
    fn mzpaf_with_intensities(
        policy: LoadPolicy,
        scope: LibraryScope,
        egs: Vec<OwnedTarget<IonAnnot>>,
        rows: Vec<PrecursorExtras>,
    ) -> Result<Self, TargetReadingError> {
        if egs.len() != rows.len() {
            return Err(TargetReadingError::SpeclibParse(format!(
                "elution groups ({}) and reader extras ({}) length mismatch",
                egs.len(),
                rows.len()
            )));
        }

        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann())
            .with_scope(scope);
        let mut frag_intens: Vec<f32> = Vec::new();

        for (eg, row) in egs.iter().zip(rows) {
            // Dropping a shipped decoy here rather than after sealing means
            // the arena's own `MassShift` downgrade never sees it.
            if !policy.decoys.accepts(row.is_decoy) {
                continue;
            }
            // Reference intensities keyed by fragment label (see fn docs).
            let lookup: std::collections::HashMap<IonAnnot, f32> =
                row.relative_intensities.into_iter().collect();
            let frags: Vec<(IonAnnot, f64)> = eg.iter_fragments().map(|(l, mz)| (*l, mz)).collect();
            for (label, _) in &frags {
                let intensity = lookup.get(label).ok_or_else(|| {
                    TargetReadingError::SpeclibParse(format!(
                        "fragment {label:?} of precursor {:?} has no reference intensity",
                        eg.id()
                    ))
                })?;
                frag_intens.push(*intensity);
            }
            geom.push_row(Row {
                precursor_mz: eg.precursor_mz(),
                charge: eg.precursor_charge(),
                rt: eg.rt(),
                mobility: eg.mobility_ook0(),
                frags: &frags,
                analyte: row.analyte.as_input(),
                entry_name: row.entry_name.as_deref(),
                is_decoy: row.is_decoy,
                id: Some(eg.id().to_owned_id()),
                ..Default::default()
            });
        }

        if frag_intens.len() != geom.n_fragments() {
            return Err(TargetReadingError::SpeclibParse(format!(
                "reference-intensity sidecar ({}) must stay parallel to the fragment-label arena ({})",
                frag_intens.len(),
                geom.n_fragments(),
            )));
        }

        let geom = geom.seal(policy.decoys)?;
        Ok(TargetTable::Mzpaf {
            geom,
            frag_intens: Some(frag_intens),
        })
    }

    /// Adapt the legacy [`ElutionGroupCollection`] (produced by the non-speclib
    /// readers) into the arena. `IonAnnot`-labelled groups become
    /// [`TargetTable::Mzpaf`]; string-labelled groups become
    /// [`TargetTable::Str`]. Integer-labelled groups have no arena variant (no
    /// live consumer) and are rejected.
    ///
    /// Every group in `egc` was already admitted by `scope`, which the reader
    /// decided its rows with before building them; the arena takes it over.
    ///
    /// When the reader supplied per-precursor extras (DIA-NN/Skyline/
    /// Spectronaut all carry `relative_intensities`, `modified`/`stripped`
    /// sequences and an `is_decoy` flag), the reference intensities are threaded
    /// into the `frag_intens` sidecar so the timsseek bridge can score against
    /// them; sequences and the decoy flag are threaded into the arena too. When
    /// no extras were supplied (e.g. plain `IonAnnot` JSON, which only exercises
    /// the extraction/geometry path), `frag_intens` stays `None` -- matching the
    /// historical behavior where timsseek rejected that shape.
    fn from_elution_groups(
        egc: ElutionGroupCollection,
        policy: LoadPolicy,
        scope: LibraryScope,
    ) -> Result<Self, TargetReadingError> {
        match egc {
            ElutionGroupCollection::MzpafLabels(egs, Some(extras)) => {
                Self::mzpaf_with_intensities(policy, scope, egs, extras)
            }
            ElutionGroupCollection::MzpafLabels(egs, None) => {
                let mut geom =
                    TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann())
                        .with_scope(scope);
                for eg in &egs {
                    let frags: Vec<(IonAnnot, f64)> =
                        eg.iter_fragments().map(|(l, mz)| (*l, mz)).collect();
                    geom.push_row(Row {
                        precursor_mz: eg.precursor_mz(),
                        charge: eg.precursor_charge(),
                        rt: eg.rt(),
                        mobility: eg.mobility_ook0(),
                        frags: &frags,
                        id: Some(eg.id().to_owned_id()),
                        ..Default::default()
                    });
                }
                let geom = geom.seal(policy.decoys)?;
                Ok(TargetTable::Mzpaf {
                    geom,
                    frag_intens: None,
                })
            }
            ElutionGroupCollection::StringLabels(egs, _) => {
                // String-labelled arenas carry no ion chemistry and ship no
                // decoys: sequence/fragment features unavailable, decoys off.
                // Sealed `Never` regardless of what the caller asked for -- a
                // derived decoy shifts the precursor but leaves an opaque
                // fragment label untouched (`DecoyShift for Arc<str>` is the
                // identity), so the variants would be scored against the
                // target's own fragments.
                let mut geom = TargetColumnsBuilder::with_capabilities(
                    TargetCapabilities::default_unlabeled(),
                )
                .with_scope(scope);
                for eg in &egs {
                    let frags: Vec<(Arc<str>, f64)> = eg
                        .iter_fragments()
                        .map(|(l, mz)| (Arc::<str>::from(l.as_str()), mz))
                        .collect();
                    geom.push_row(Row {
                        precursor_mz: eg.precursor_mz(),
                        charge: eg.precursor_charge(),
                        rt: eg.rt(),
                        mobility: eg.mobility_ook0(),
                        frags: &frags,
                        id: Some(eg.id().to_owned_id()),
                        ..Default::default()
                    });
                }
                let geom = geom.seal(DecoyPolicy::Never)?;
                Ok(TargetTable::Str {
                    geom,
                    frag_intens: None,
                })
            }
        }
    }
}

/// A single spectral-library format reader. Adding a format is one struct and
/// one line in [`registry`], rather than an enum, a method and an ordered
/// try-chain.
///
/// `read` returns the arena, not an intermediate. Formats that declare decoy
/// groups have no way to express them through
/// [`ElutionGroupCollection`], so returning that instead forced two of them to
/// bypass the registry through hardcoded `if sniff(..)` blocks; the ones that
/// do go through it call [`TargetTable::from_elution_groups`] themselves.
pub trait LibraryReader: Send + Sync {
    fn name(&self) -> &'static str;
    /// Cheap probe: header bytes / extension / first data row. Must not read the
    /// whole file.
    fn sniff(&self, path: &Path) -> bool;
    fn read(&self, path: &Path, policy: LoadPolicy) -> Result<TargetTable, TargetReadingError>;
}

struct DiannParquetReader;
struct DiannTsvReader;
struct SpectronautReader;
struct SkylineReader;

impl LibraryReader for DiannParquetReader {
    fn name(&self) -> &'static str {
        "diann-parquet"
    }

    fn sniff(&self, path: &Path) -> bool {
        sniff_diann_parquet_library_file(path)
    }

    fn read(&self, path: &Path, policy: LoadPolicy) -> Result<TargetTable, TargetReadingError> {
        let mut scope = LibraryScope::new(policy.precursor);
        let egs = read_diann_parquet(path, &mut scope).map_err(|e| {
            warn!("Failed to read DIA-NN parquet library file: {:?}", e);
            TargetReadingError::UnableToParseElutionGroups
        })?;
        let (egs, extras): (Vec<_>, Vec<_>) = egs.into_iter().unzip();
        TargetTable::from_elution_groups(
            ElutionGroupCollection::MzpafLabels(egs, Some(extras)),
            policy,
            scope,
        )
    }
}

impl LibraryReader for DiannTsvReader {
    fn name(&self) -> &'static str {
        "diann-tsv"
    }

    fn sniff(&self, path: &Path) -> bool {
        sniff_diann_library_file(path)
    }

    fn read(&self, path: &Path, policy: LoadPolicy) -> Result<TargetTable, TargetReadingError> {
        let mut scope = LibraryScope::new(policy.precursor);
        let egs = read_diann_tsv(path, &mut scope).map_err(|e| {
            warn!("Failed to read DIA-NN TSV library file: {:?}", e);
            TargetReadingError::UnableToParseElutionGroups
        })?;
        let (egs, extras): (Vec<_>, Vec<_>) = egs.into_iter().unzip();
        TargetTable::from_elution_groups(
            ElutionGroupCollection::MzpafLabels(egs, Some(extras)),
            policy,
            scope,
        )
    }
}

impl LibraryReader for SpectronautReader {
    fn name(&self) -> &'static str {
        "spectronaut-tsv"
    }

    fn sniff(&self, path: &Path) -> bool {
        sniff_spectronaut_library_file(path).is_ok()
    }

    fn read(&self, path: &Path, policy: LoadPolicy) -> Result<TargetTable, TargetReadingError> {
        let mut scope = LibraryScope::new(policy.precursor);
        let egs = read_spectronaut_tsv(path, &mut scope).map_err(|e| {
            warn!("Failed to read Spectronaut TSV library file: {:?}", e);
            TargetReadingError::UnableToParseElutionGroups
        })?;
        let (egs, extras): (Vec<_>, Vec<_>) = egs.into_iter().unzip();
        TargetTable::from_elution_groups(
            ElutionGroupCollection::MzpafLabels(egs, Some(extras)),
            policy,
            scope,
        )
    }
}

impl LibraryReader for SkylineReader {
    fn name(&self) -> &'static str {
        "skyline-csv"
    }

    fn sniff(&self, path: &Path) -> bool {
        sniff_skyline_library_file(path).is_ok()
    }

    fn read(&self, path: &Path, policy: LoadPolicy) -> Result<TargetTable, TargetReadingError> {
        let mut scope = LibraryScope::new(policy.precursor);
        let egs = read_skyline_csv(path, &mut scope).map_err(|e| {
            warn!("Failed to read Skyline transition list: {:?}", e);
            TargetReadingError::UnableToParseElutionGroups
        })?;
        let (egs, extras): (Vec<_>, Vec<_>) = egs.into_iter().unzip();
        TargetTable::from_elution_groups(
            ElutionGroupCollection::MzpafLabels(egs, Some(extras)),
            policy,
            scope,
        )
    }
}

struct DiannSpeclibReader;
struct MzSpecLibReader;

impl LibraryReader for DiannSpeclibReader {
    fn name(&self) -> &'static str {
        "diann-speclib"
    }

    fn sniff(&self, path: &Path) -> bool {
        sniff_diann_speclib_library_file(path)
    }

    fn read(&self, path: &Path, policy: LoadPolicy) -> Result<TargetTable, TargetReadingError> {
        read_diann_speclib_library_file(path, policy)
    }
}

impl LibraryReader for MzSpecLibReader {
    fn name(&self) -> &'static str {
        "mzspeclib"
    }

    fn sniff(&self, path: &Path) -> bool {
        sniff_mzspeclib_library_file(path)
    }

    fn read(&self, path: &Path, policy: LoadPolicy) -> Result<TargetTable, TargetReadingError> {
        read_mzspeclib_library_file(path, policy)
    }
}

// JSON is deliberately not in the registry: it has no sniff, being what a file
// that matched nothing else is tried as. It is the terminal arm of
// `read_targets_with`.

/// Every format, in sniff order.
///
/// Order matters where sniffs overlap, and the array is the only thing that
/// states it. `diann-speclib` is first because its `read` is the one that can
/// surface an `UnsupportedSpeclibVersion`, which its sniff cannot; `mzspeclib`
/// precedes nothing in particular but must follow the binary formats, since its
/// fallback probe reads a line of text.
fn registry() -> &'static [&'static dyn LibraryReader] {
    &[
        &DiannSpeclibReader,
        &DiannParquetReader,
        &MzSpecLibReader,
        &DiannTsvReader,
        &SpectronautReader,
        &SkylineReader,
    ]
}

/// Read a library, keeping whatever decoy rows it ships.
///
/// The common case, and the one every caller wanted before decoy handling
/// became a parameter. Use [`read_targets_with`] to drop them at read time.
pub fn read_targets<T: AsRef<Path>>(path: T) -> Result<TargetTable, TargetReadingError> {
    read_targets_with(
        path,
        LoadPolicy {
            decoys: DecoyPolicy::Never,
            ..Default::default()
        },
    )
}

/// Read a library, deciding up front what a load does with what the file ships.
///
/// [`DecoyPolicy::Force`] drops shipped decoys before they reach the arena, so a
/// caller regenerating its own never pays to parse the file's and the arena
/// never sees a shipped decoy to downgrade `MassShift` over.
pub fn read_targets_with<T: AsRef<Path>>(
    path: T,
    policy: LoadPolicy,
) -> Result<TargetTable, TargetReadingError> {
    let path = path.as_ref();
    let mut last_err = None;
    for reader in registry() {
        if reader.sniff(path) {
            info!("Dispatching library read to {}", reader.name());
            match reader.read(path, policy) {
                Ok(arena) => return Ok(arena),
                // A sniff can fire on a file the reader then fails to parse
                // (overlapping sniffs). Fall through to the next candidate
                // instead of committing to the first sniff. Keep the FIRST
                // error: readers run specific -> generic, so the earliest
                // sniff-and-fail carries the most useful diagnostic, such as a
                // `.speclib` desync, which JSON's generic error would clobber.
                Err(e) => {
                    warn!("{} sniffed but failed to read: {:?}", reader.name(), e);
                    last_err.get_or_insert(e);
                }
            }
        }
    }
    // Nothing sniffed, or everything that sniffed failed to parse. Either way
    // JSON is what is left to try; its own error is reported only if no reader
    // got further, since a `.speclib` desync says more than "not valid JSON".
    info!("Dispatching library read to json (terminal)");
    match ElutionGroupCollection::try_read_json(path) {
        Ok(mut egs) => {
            let mut scope = LibraryScope::new(policy.precursor);
            egs.retain_admitted(&mut scope);
            TargetTable::from_elution_groups(egs, policy, scope)
        }
        Err(e) => Err(last_err.unwrap_or(e)),
    }
}

#[cfg(test)]
mod tests {
    use std::path::{
        Path,
        PathBuf,
    };

    /// What a result would actually be keyed by: the ids the sealed arena
    /// holds, read back through the public funnel. Asserting on a `Target`
    /// instead would pass even if sealing dropped the ids.
    fn arena_ids(path: &Path) -> Vec<String> {
        // Both arms read the same way; the label type is what differs.
        fn ids<L: crate::KeyLike>(geom: &crate::models::TargetColumns<L>) -> Vec<String> {
            geom.rows().map(|r| geom.output_id(r).to_string()).collect()
        }
        match super::read_targets(path).expect("fixture loads") {
            super::TargetTable::Mzpaf { geom, .. } => ids(&geom),
            super::TargetTable::Str { geom, .. } => ids(&geom),
        }
    }

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/diann_io_files")
            .join(name)
    }

    #[test]
    fn optional_json_labels_do_not_change_rt_coordinates() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("targets.json");
        for axis in [
            None,
            Some(crate::RtAxis::Absent),
            Some(crate::RtAxis::Seconds),
            Some(crate::RtAxis::Unspecified),
            Some(crate::RtAxis::NormalizedIndex {
                scale: Some("reference".into()),
            }),
        ] {
            for label in ["y3", "opaque"] {
                for omit_precursors in [false, true] {
                    for omit_fragments in [false, true] {
                        let mut entry = serde_json::json!({"id":1, "mobility":1.0, "rt_seconds":20.0,
                            "precursor_mz":500.0, "precursor_charge":2, "fragments":[300.0],
                            "fragment_labels":[label], "precursor_labels":[0]});
                        let fields = entry.as_object_mut().unwrap();
                        if let Some(axis) = &axis {
                            fields.insert("rt_axis".into(), serde_json::to_value(axis).unwrap());
                        }
                        if omit_precursors {
                            fields.remove("precursor_labels");
                        }
                        if omit_fragments {
                            fields.remove("fragment_labels");
                        }
                        std::fs::write(&path, serde_json::to_vec(&vec![entry]).unwrap()).unwrap();
                        let table = super::read_targets(&path).unwrap();
                        let expected = axis.as_ref().unwrap_or(&crate::RtAxis::Seconds);
                        fn check<L: crate::KeyLike>(
                            geom: &crate::models::TargetColumns<L>,
                            expected: &crate::RtAxis,
                        ) {
                            assert_eq!(geom.rt_axis(), expected);
                            let row = geom.rows().next().unwrap();
                            assert_eq!(
                                geom.library_rt(row).map(|rt| rt.0),
                                (expected != &crate::RtAxis::Absent).then_some(20.0)
                            );
                        }
                        match table {
                            super::TargetTable::Mzpaf { geom, .. } => check(&geom, expected),
                            super::TargetTable::Str { geom, .. } => check(&geom, expected),
                        }
                    }
                }
            }
        }
    }

    /// JSON naming no fragment labels loads, with labels minted.
    ///
    /// The arena has no integer-labelled variant, so minting `u8` labels for
    /// this input built something that was then rejected -- and
    /// `try_fill_labels_annot`, which mints the loadable kind, had no callers at
    /// all. Unknown-ion annotations are what a fragment with no stated identity
    /// gets everywhere else in the tree.
    #[test]
    fn json_without_fragment_labels_loads_with_minted_ones() {
        let arena = super::read_targets(fixture("labelless_targets.json"))
            .expect("label-less JSON is a supported input");
        let super::TargetTable::Mzpaf { geom, .. } = arena else {
            panic!("minted labels carry ion chemistry, so this is the Mzpaf arena");
        };
        assert_eq!(geom.n_rows(), 1);
        let row = geom.rows().next().unwrap();
        let labels: Vec<String> = geom
            .frag_labels(row)
            .iter()
            .map(ToString::to_string)
            .collect();
        assert_eq!(labels, ["?1", "?2"], "one unknown ion per fragment");
    }

    /// Every format goes through `registry()`. Two of them used to be
    /// hardcoded `if sniff(..)` blocks ahead of the loop, because the trait
    /// returned an intermediate they could not express decoy groups through.
    /// A third bypass is the failure mode this guards.
    #[test]
    fn every_format_is_in_the_registry() {
        let names: Vec<_> = super::registry().iter().map(|r| r.name()).collect();
        assert_eq!(
            names,
            [
                "diann-speclib",
                "diann-parquet",
                "mzspeclib",
                "diann-tsv",
                "spectronaut-tsv",
                "skyline-csv",
            ],
            "a format outside this list is dispatched somewhere else"
        );
    }

    /// Sniff order is what the array says. `mzspeclib` falls back to reading a
    /// line of text when the name is unfamiliar, so it has to follow the binary
    /// formats or it probes a parquet file as text.
    #[test]
    fn binary_formats_are_sniffed_before_the_text_probe() {
        let position = |name: &str| {
            super::registry()
                .iter()
                .position(|r| r.name() == name)
                .expect("registered")
        };
        assert!(position("diann-parquet") < position("mzspeclib"));
        assert!(position("diann-speclib") < position("mzspeclib"));
    }

    /// `sample_lib.tsv` carries `transition_group_id`; `sample_lib.txt` does
    /// not, so between them they cover propagation and the minted fallback.
    #[test]
    fn a_diann_tsv_name_survives_into_the_arena() {
        assert_eq!(
            arena_ids(&fixture("sample_lib.tsv")),
            ["AAAAAAALQAK2"],
            "DIA-NN's own name for the precursor, not a counter"
        );
        assert_eq!(arena_ids(&fixture("sample_lib.txt")), ["0", "1"]);
    }

    /// Same, for the parquet variant, where DIA-NN 2.2 spells it
    /// `Precursor.Id`. The Carafe-written fixture has no such column.
    #[test]
    fn a_diann_parquet_name_survives_into_the_arena() {
        assert_eq!(
            arena_ids(&fixture("sample_pq_speclib.parquet"))[0],
            "GREEWESAALQNANTK3"
        );
        assert_eq!(arena_ids(&fixture("carafe_pq_speclib.parquet"))[0], "0");
    }

    /// A filter keeping only `mz` (a plain mono range; no padding).
    fn only(mz: f64) -> crate::models::capabilities::LoadPolicy {
        crate::models::capabilities::LoadPolicy {
            precursor: crate::models::PrecursorFilter::Within(
                crate::utils::TupleRange::try_new(mz, mz).unwrap(),
            ),
            ..Default::default()
        }
    }

    /// `fixture` with `charge_column` set to an out-of-range 999 on every row
    /// of every precursor but the first, so those precursors cannot be built.
    /// Returns the copy and the first precursor's m/z.
    fn other_precursors_broken(
        fixture: &Path,
        delimiter: char,
        mz_column: &str,
        charge_column: &str,
    ) -> (tempfile::TempDir, PathBuf, f64) {
        let text = std::fs::read_to_string(fixture).unwrap();
        let mut lines = text.lines();
        let header = lines.next().unwrap();
        let columns: Vec<&str> = header.split(delimiter).collect();
        let at = |name: &str| columns.iter().position(|c| *c == name).unwrap();
        let (mz_at, charge_at) = (at(mz_column), at(charge_column));
        let mut kept_mz = None;
        let mut out = vec![header.to_owned()];
        for line in lines.filter(|line| !line.is_empty()) {
            let mut cells: Vec<String> = line.split(delimiter).map(str::to_owned).collect();
            let mz = cells[mz_at].clone();
            if *kept_mz.get_or_insert_with(|| mz.clone()) != mz {
                cells[charge_at] = "999".to_owned();
            }
            out.push(cells.join(&delimiter.to_string()));
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(fixture.file_name().unwrap());
        std::fs::write(&path, out.join("\n") + "\n").unwrap();
        (dir, path, kept_mz.unwrap().parse().unwrap())
    }

    /// A precursor outside the filter is decided on its m/z before its
    /// fragments are parsed: its invalid fragment charge fails the unfiltered
    /// load and never reaches the filtered one.
    #[test]
    fn text_readers_drop_rows_before_parsing_their_fragments() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
        for (fixture, delimiter, mz_column, charge_column) in [
            (
                "diann_io_files/sample_lib.txt",
                '\t',
                "PrecursorMz",
                "FragmentCharge",
            ),
            (
                "spectronaut_io_files/sample_lib.tsv",
                '\t',
                "PrecursorMz",
                "FragmentCharge",
            ),
            (
                "skyline_io_files/sample_transition_list.csv",
                ',',
                "Precursor Mz",
                "Product Charge",
            ),
        ] {
            let (_dir, path, kept_mz) =
                other_precursors_broken(&root.join(fixture), delimiter, mz_column, charge_column);
            assert!(
                super::read_targets(&path).is_err(),
                "{fixture}: the broken rows fail an unfiltered load"
            );
            let super::TargetTable::Mzpaf { geom, .. } =
                super::read_targets_with(&path, only(kept_mz)).expect(fixture)
            else {
                panic!("{fixture}: ion-annotated");
            };
            assert!(geom.n_rows() > 0, "{fixture}");
            assert!(
                geom.rows().all(|row| geom.precursor_mz(row) == kept_mz),
                "{fixture}"
            );
            assert!(geom.scope().rows_dropped > 0, "{fixture}");
        }
    }

    /// JSON is deserialized whole, so its rows are dropped right after, before
    /// any reaches the arena.
    #[test]
    fn json_rows_outside_the_filter_never_reach_the_arena() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("targets.json");
        let entry = |id: u64, mz: f64| {
            serde_json::json!({"id": id, "mobility": 0.8, "rt_seconds": 120.0,
                "precursor_mz": mz, "precursor_charge": 2, "fragments": [300.0],
                "fragment_labels": ["y3"], "precursor_labels": [0]})
        };
        std::fs::write(
            &path,
            serde_json::to_string(&[entry(1, 500.0), entry(2, 900.0)]).unwrap(),
        )
        .unwrap();
        let super::TargetTable::Mzpaf { geom, .. } =
            super::read_targets_with(&path, only(500.0)).unwrap()
        else {
            panic!("ion-annotated");
        };
        let ids: Vec<String> = geom.rows().map(|r| geom.output_id(r).to_string()).collect();
        assert_eq!(ids, ["1"]);
        assert_eq!(geom.scope().rows_dropped, 1);
    }

    /// The library RT extent spans every row the read decided on, whatever the
    /// filter or the decoy policy then did with it: a shipped decoy that
    /// `Force` discards spans its RT whether or not the filter admitted it.
    #[test]
    fn the_rt_extent_does_not_depend_on_the_filter_or_the_decoy_policy() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("lib.tsv");
        let header = "ModifiedPeptide\tStrippedPeptide\tPrecursorMz\tPrecursorCharge\t\
                      Tr_recalibrated\tIonMobility\tProteinID\tDecoy\tFragmentMz\t\
                      RelativeIntensity\tFragmentType\tFragmentNumber\tFragmentCharge\t\
                      FragmentLossType";
        let target = "_PEPTIDEK_\tPEPTIDEK\t500.0\t2\t1.0\t0.8\tP1\t0\t300.0\t1.0\ty\t3\t1\tnoloss";
        let decoy =
            "_KEDITPEPK_\tKEDITPEPK\t600.0\t2\t10.0\t0.8\tP1\t1\t300.0\t1.0\ty\t3\t1\tnoloss";
        std::fs::write(&path, format!("{header}\n{target}\n{decoy}\n")).unwrap();
        let force = |precursor| crate::models::capabilities::LoadPolicy {
            decoys: super::DecoyPolicy::Force,
            precursor,
            ..Default::default()
        };
        let range = |policy| {
            let super::TargetTable::Mzpaf { geom, .. } =
                super::read_targets_with(&path, policy).unwrap()
            else {
                panic!("ion-annotated");
            };
            assert_eq!(geom.n_rows(), 1, "Force keeps only the target");
            geom.scope().library_rt_range
        };
        let full = Some((60.0, 600.0));
        assert_eq!(
            range(force(crate::models::PrecursorFilter::Unrestricted)),
            full
        );
        assert_eq!(range(force(only(500.0).precursor)), full);
    }
}
