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
    /// Reading the library through a storage provider failed.
    Storage(timscentroid::serialization::SerializationError),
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

/// Pushes the elements of a JSON array of targets into an arena one at a time:
/// each element is converted and decided ([`TargetColumnsBuilder::admits_precursor`])
/// before it is pushed, so an element outside the filter is never kept.
struct TargetArraySeed<'b, E, T: crate::KeyLike, L: crate::KeyLike> {
    geom: &'b mut TargetColumnsBuilder<L>,
    to_target: &'b mut dyn FnMut(E) -> Result<OwnedTarget<T>, ElutionGroupInputError>,
    to_label: fn(&T) -> L,
}

impl<'de, E, T, L> serde::de::DeserializeSeed<'de> for TargetArraySeed<'_, E, T, L>
where
    E: serde::Deserialize<'de>,
    T: crate::KeyLike,
    L: crate::KeyLike,
{
    type Value = ();

    fn deserialize<D: serde::Deserializer<'de>>(self, deserializer: D) -> Result<(), D::Error> {
        deserializer.deserialize_seq(self)
    }
}

impl<'de, E, T, L> serde::de::Visitor<'de> for TargetArraySeed<'_, E, T, L>
where
    E: serde::Deserialize<'de>,
    T: crate::KeyLike,
    L: crate::KeyLike,
{
    type Value = ();

    fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
        formatter.write_str("an array of targets")
    }

    fn visit_seq<A: serde::de::SeqAccess<'de>>(self, mut seq: A) -> Result<(), A::Error> {
        while let Some(element) = seq.next_element::<E>()? {
            let eg = (self.to_target)(element)
                .map_err(|e| serde::de::Error::custom(format!("{e:?}")))?;
            if !self.geom.admits_precursor(eg.precursor_mz(), eg.rt()) {
                continue;
            }
            let frags: Vec<(L, f64)> = eg
                .iter_fragments()
                .map(|(label, mz)| ((self.to_label)(label), mz))
                .collect();
            self.geom.push_row(Row {
                precursor_mz: eg.precursor_mz(),
                charge: eg.precursor_charge(),
                rt: eg.rt(),
                mobility: eg.mobility_ook0(),
                frags: &frags,
                id: Some(eg.id().to_owned_id()),
                ..Default::default()
            });
        }
        Ok(())
    }
}

/// Stream `content`, a JSON array of `E`, into a fresh arena with `caps`.
/// `None` when it is not one: the next schema is tried from scratch.
fn stream_json_targets<'de, E, T, L>(
    content: &'de str,
    caps: TargetCapabilities,
    precursor: crate::models::PrecursorFilter,
    mut to_target: impl FnMut(E) -> Result<OwnedTarget<T>, ElutionGroupInputError>,
    to_label: fn(&T) -> L,
) -> Option<TargetColumnsBuilder<L>>
where
    E: serde::Deserialize<'de>,
    T: crate::KeyLike,
    L: crate::KeyLike,
{
    use serde::de::DeserializeSeed;
    let mut geom = TargetColumnsBuilder::with_capabilities(caps).with_precursor_filter(precursor);
    let mut deserializer = serde_json::Deserializer::from_str(content);
    TargetArraySeed {
        geom: &mut geom,
        to_target: &mut to_target,
        to_label,
    }
    .deserialize(&mut deserializer)
    .ok()?;
    deserializer.end().ok()?;
    Some(geom)
}

/// Read a JSON target list: a direct `OwnedTarget` array, or the input schema
/// ([`ElutionGroupInput`]). Ion annotations are tried before opaque strings.
/// Integer label types are not tried: the arena has no variant for them, so
/// claiming the input here only turned a loadable file into a rejection.
fn read_json_targets(path: &Path, policy: LoadPolicy) -> Result<TargetTable, TargetReadingError> {
    let content = std::fs::read_to_string(path).map_err(TargetReadingError::IoError)?;
    info!("Read file content from {}", path.display());
    let mzpaf = |geom: TargetColumnsBuilder<IonAnnot>| -> Result<TargetTable, TargetReadingError> {
        Ok(TargetTable::Mzpaf {
            geom: geom.seal(policy.decoys)?,
            frag_intens: None,
        })
    };
    // String-labelled arenas carry no ion chemistry and ship no decoys:
    // sequence/fragment features unavailable, decoys off. Sealed `Never`
    // regardless of what the caller asked for -- a derived decoy shifts the
    // precursor but leaves an opaque fragment label untouched (`DecoyShift for
    // Arc<str>` is the identity), so the variants would be scored against the
    // target's own fragments.
    let strings =
        |geom: TargetColumnsBuilder<Arc<str>>| -> Result<TargetTable, TargetReadingError> {
            Ok(TargetTable::Str {
                geom: geom.seal(DecoyPolicy::Never)?,
                frag_intens: None,
            })
        };
    let ion_label = |label: &IonAnnot| *label;
    let opaque_label = |label: &String| Arc::<str>::from(label.as_str());

    debug!("Attempting direct deserialization of elution groups");
    if let Some(geom) = stream_json_targets(
        &content,
        TargetCapabilities::default_diann(),
        policy.precursor,
        Ok::<OwnedTarget<IonAnnot>, _>,
        ion_label,
    ) {
        info!("Successfully deserialized elution groups directly");
        return mzpaf(geom);
    }
    if let Some(geom) = stream_json_targets(
        &content,
        TargetCapabilities::default_unlabeled(),
        policy.precursor,
        Ok::<OwnedTarget<String>, _>,
        opaque_label,
    ) {
        info!("Successfully deserialized elution groups directly");
        return strings(geom);
    }

    debug!("Attempting deserialization of elution group inputs");
    // Fragments with no labels at all are minted unknown-ion annotations
    // (`?1`, `?2`, ...) rather than integers: the arena has no integer-labelled
    // variant. The first element decides whether labels are filled. Tried
    // before string labels because `fragment_labels: null` deserializes against
    // every label type, so a later arm would claim it and mint the wrong kind.
    let mut fill = None;
    let fill_labels = |input: ElutionGroupInput<IonAnnot>| {
        if *fill.get_or_insert(input.needs_fragment_labels()) {
            input.try_fill_labels_annot()?.try_into()
        } else {
            input.try_into()
        }
    };
    if let Some(geom) = stream_json_targets(
        &content,
        TargetCapabilities::default_diann(),
        policy.precursor,
        fill_labels,
        ion_label,
    ) {
        info!("Successfully deserialized elution groups via inputed format");
        return mzpaf(geom);
    }
    if let Some(geom) = stream_json_targets(
        &content,
        TargetCapabilities::default_unlabeled(),
        policy.precursor,
        |input: ElutionGroupInput<String>| input.try_into(),
        opaque_label,
    ) {
        info!("Successfully deserialized elution groups via inputed format");
        return strings(geom);
    }
    Err(TargetReadingError::UnableToParseElutionGroups)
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
}

/// A single spectral-library format reader. Adding a format is one struct and
/// one line in [`registry`], rather than an enum, a method and an ordered
/// try-chain.
///
/// `read` returns the arena, not an intermediate, so a reader decides each row
/// before it keeps anything of it.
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
        TargetTable::mzpaf_with_intensities(policy, scope, egs, extras)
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
        TargetTable::mzpaf_with_intensities(policy, scope, egs, extras)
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
        TargetTable::mzpaf_with_intensities(policy, scope, egs, extras)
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
        TargetTable::mzpaf_with_intensities(policy, scope, egs, extras)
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
    read_json_targets(path, policy).map_err(|e| last_err.unwrap_or(e))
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
            geom.rows()
                .map(|r| geom.library_id(r).to_string())
                .collect()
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

    /// A blank or NaN cell must not split a precursor into one entry per fragment.
    #[test]
    fn a_library_without_mobility_keeps_its_precursors() {
        for name in [
            "diann_io_files/sample_lib.txt",
            "spectronaut_io_files/sample_lib.tsv",
        ] {
            let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("tests")
                .join(name);
            let text = std::fs::read_to_string(&source).unwrap();
            let column = text
                .lines()
                .next()
                .unwrap()
                .split('\t')
                .position(|header| header == "IonMobility")
                .unwrap();
            let ids = arena_ids(&source);
            for cell in [Some(""), Some("NaN"), None] {
                let lines = text.lines().enumerate().map(|(row, line)| {
                    let mut cells: Vec<_> = line.split('\t').collect();
                    match cell {
                        Some(cell) if row > 0 => cells[column] = cell,
                        Some(_) => {}
                        None => {
                            cells.remove(column);
                        }
                    }
                    cells.join("\t") + "\n"
                });
                let file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
                std::fs::write(file.path(), lines.collect::<String>()).unwrap();
                assert_eq!(arena_ids(file.path()), ids, "{name} {cell:?}");
                let super::TargetTable::Mzpaf { geom, .. } =
                    super::read_targets(file.path()).unwrap()
                else {
                    panic!("annotated fragments");
                };
                assert!(geom.rows().all(|row| geom.mobility(row).is_none()));
            }
        }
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
        let ids: Vec<String> = geom
            .rows()
            .map(|r| geom.library_id(r).to_string())
            .collect();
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
