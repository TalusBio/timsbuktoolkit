use smallvec::SmallVec;
use std::collections::HashSet;
use std::hash::{
    Hash,
    Hasher,
};
use std::path::Path;
use timsquery::serde::{
    TargetTable,
    read_targets_with as read_timsquery_library,
};
use timsquery::{
    IonAnnot,
    IonLimits,
};

use crate::errors::TargetReadingError;
use timsquery::models::capabilities::IsotopeStrategy;
use timsquery::models::{
    FlatIdx,
    GroupCode,
    Query,
    RowIdx,
    TargetColumns,
};
use timsquery::traits::Target;
#[cfg(test)]
use timsquery::utils::constants::PROTON_MASS;

#[cfg(test)]
use crate::fragment_mass::isotope_dist_from_mass;
use crate::models::DecoyMarking;
use crate::scoring::plan;

pub const MAX_FRAGMENTS: usize = u8::MAX as usize;
pub const MAX_PRECURSORS: usize = 3;

#[derive(Debug, Clone)]
pub struct ReferenceLibrary {
    geom: TargetColumns<IonAnnot>,
    /// Parallel to `geom.frag_labels` / `geom.frag_mzs`; same `frag_off` ranges.
    frag_intens: Vec<f32>,
    plan: plan::ScoringPlan,
    /// Of the largest entry.
    ion_limits: IonLimits,
    /// Original opaque labels; aligned with packed extraction keys when present.
    opaque_labels: Option<Vec<std::sync::Arc<str>>>,
}

pub trait ExpectedIntensity {
    fn iter_expected_fragments(&self) -> impl Iterator<Item = (IonAnnot, f32)>;
    fn expected_precursor_envelope(&self) -> SmallVec<[(i8, f32); 3]>;
}

/// Flyweight over a `ReferenceLibrary`: `Target` (geometry, delegated to the
/// arena flyweight) + `ExpectedIntensity` (reference intensities + envelope).
#[derive(Clone, Copy)]
pub struct RefQuery<'a> {
    lib: &'a ReferenceLibrary,
    geom: Query<&'a TargetColumns<IonAnnot>, IonAnnot>,
}

impl ReferenceLibrary {
    /// Immutable query geometry; replacing it would invalidate library validation.
    pub fn geometry(&self) -> &TargetColumns<IonAnnot> {
        &self.geom
    }

    /// Source opaque labels in fragment order, when this library used string keys.
    /// Packed geometry keys are internal extraction handles, not chemical annotations.
    pub fn opaque_fragment_labels(&self) -> Option<&[std::sync::Arc<str>]> {
        self.opaque_labels.as_deref()
    }

    /// Reference intensities in the geometry's fragment order.
    pub fn fragment_intensities(&self) -> &[f32] {
        &self.frag_intens
    }

    /// The ions of the largest entry: the room a collector needs to be reused
    /// for any of them.
    pub fn ion_limits(&self) -> IonLimits {
        self.ion_limits
    }

    pub fn len(&self) -> usize {
        self.geom.expanded_len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Whether any scored slot is a decoy: mass-shift variants derived at seal,
    /// or decoy rows the library shipped. A library without decoys has nothing
    /// to compete, calibrate against or estimate an FDR from, so search scores
    /// it raw.
    pub fn has_decoys(&self) -> bool {
        use timsquery::models::capabilities::DecoyStrategy;
        match self.geom.capabilities().decoys {
            DecoyStrategy::MassShift { .. } => true,
            DecoyStrategy::Stored => self.geom.n_stored_decoys() > 0,
        }
    }

    /// Maps a scored slot to its `RefQuery`; the flat->(row, variant) transform
    /// belongs to the arena.
    pub fn item_at(&self, flat: FlatIdx) -> RefQuery<'_> {
        RefQuery::new(self, flat)
    }

    pub fn iter(&self) -> impl Iterator<Item = RefQuery<'_>> {
        self.geom.flats().map(move |f| self.item_at(f))
    }

    /// Scored slots in batches of at most `n`; see `TargetColumns::chunks`.
    pub fn chunks(&self, n: usize) -> impl Iterator<Item = Vec<FlatIdx>> + use<> {
        self.geom.chunks(n)
    }

    /// Every scored slot, ordered by a seeded hash of the slot's identity: its
    /// row's output id and its variant.
    ///
    /// Phase-1 calibration may stop after a prefix, so its traversal cannot
    /// inherit ordering from the source library (RT, sequence, target/decoy
    /// variant, or otherwise). Keying on identity rather than on position means
    /// adding or dropping other rows (a wider precursor filter in a batch)
    /// leaves the relative order of the rest unchanged. Ids are compared on a
    /// hash collision, so the order is total.
    pub fn flats_in_stable_order(&self, seed: u64) -> Vec<FlatIdx> {
        let mut flats: Vec<_> = self.geom.flats().collect();
        flats.sort_by_cached_key(|&flat| {
            let query = self.geom.item_at(flat);
            let id = self.geom.output_id(query.row());
            let mut hasher = crate::calibration::CalibrantSplitHasher::default();
            (seed, id, query.variant()).hash(&mut hasher);
            (hasher.finish(), id, query.variant())
        });
        flats
    }

    /// Finite library-RT extent of the library these rows were read from,
    /// including rows the precursor filter dropped and any extent the file
    /// recorded for the library it was cut from. Phase 1 sizes its calibrant
    /// bands, convergence range and curve samples by it, so they do not move
    /// with the filter. Every variant of a row shares the row's library RT.
    pub fn rt_range(&self) -> Option<(f32, f32)> {
        self.geom.scope().library_rt_range
    }

    /// Validate retained fragments and their aligned reference intensities, then
    /// resolve library-wide operations. String keys are opaque: preserve their
    /// source labels while assigning packed unknown keys for extraction.
    /// Missing/misaligned intensities, duplicate keys, unsupported isotope counts
    /// and nonempty libraries without retained fragments are rejected.
    pub(crate) fn from_arena(arena: TargetTable) -> Result<Self, TargetReadingError> {
        match arena {
            TargetTable::Mzpaf { geom, frag_intens } => {
                let frag_intens =
                    frag_intens.ok_or_else(|| TargetReadingError::UnsupportedFormat {
                        message: "library has no reference fragment intensities".to_string(),
                    })?;
                if frag_intens.len() != geom.n_fragments() {
                    return Err(TargetReadingError::InvalidLibrary {
                        message: format!(
                            "reference-intensity sidecar has {} entries for {} fragments",
                            frag_intens.len(),
                            geom.n_fragments(),
                        ),
                    });
                }
                // The scoring envelope currently supplies exactly three isotope bins.
                let IsotopeStrategy::FromComposition { n_isotopes } = geom.capabilities().isotopes;
                if usize::from(n_isotopes) > MAX_PRECURSORS {
                    return Err(TargetReadingError::InvalidLibrary {
                        message: format!(
                            "requested {n_isotopes} precursor isotopes; scoring supports at most 3"
                        ),
                    });
                }
                let mut ion_limits = IonLimits {
                    precursors: usize::from(n_isotopes),
                    fragments: 0,
                };
                let mut seen = HashSet::new();
                for (row_index, row) in geom.rows().enumerate() {
                    let labels = geom.frag_labels(row);
                    if labels.len() > MAX_FRAGMENTS {
                        return Err(TargetReadingError::InvalidLibrary {
                            message: format!(
                                "source {:?}, row {row_index}: {} fragments exceeds the scoring limit of {MAX_FRAGMENTS}",
                                geom.output_id(row),
                                labels.len(),
                            ),
                        });
                    }
                    ion_limits.fragments = ion_limits.fragments.max(labels.len());
                    seen.clear();
                    for &label in labels {
                        if !seen.insert(label) {
                            return Err(TargetReadingError::InvalidLibrary {
                                message: format!(
                                    "source {:?}, row {row_index}: duplicate fragment key {label:?}",
                                    geom.output_id(row),
                                ),
                            });
                        }
                    }
                }
                // An arena with rows but no fragments is a legitimate arena and
                // an unusable library: every score is driven by fragment
                // intensity, so it would extract nothing for every row and
                // report zero results without ever failing. The likely cause is
                // a file whose peaks carry no annotations at all -- a
                // small-molecule library, say -- read under
                // `UnannotatedPeaks::Skip`, which drops every one of them.
                if geom.n_rows() > 0 && geom.n_fragments() == 0 {
                    return Err(TargetReadingError::UnsupportedFormat {
                        message: format!(
                            "library has {} entries and no retained fragments; there is nothing to score against",
                            geom.n_rows()
                        ),
                    });
                }
                let plan = plan::ScoringPlan::resolve(&geom)
                    .map_err(|message| TargetReadingError::InvalidLibrary { message })?;
                Ok(ReferenceLibrary {
                    geom,
                    frag_intens,
                    plan,
                    ion_limits,
                    opaque_labels: None,
                })
            }
            TargetTable::Str { geom, frag_intens } => {
                use timsquery::models::{
                    Row,
                    TargetColumnsBuilder,
                };
                let mut builder =
                    TargetColumnsBuilder::with_capabilities(geom.capabilities().clone());
                let mut opaque_labels = Vec::with_capacity(geom.n_fragments());
                for row in geom.rows() {
                    let mut seen = HashSet::new();
                    let mut counter = timsquery::ion::UnknownIonCounter::default();
                    let mut fragments = Vec::with_capacity(geom.frag_labels(row).len());
                    for (label, &mz) in geom.frag_labels(row).iter().zip(geom.frag_mzs(row)) {
                        if !seen.insert(label) {
                            return Err(TargetReadingError::InvalidLibrary {
                                message: format!(
                                    "source {:?}: duplicate fragment key {label:?}",
                                    geom.output_id(row)
                                ),
                            });
                        }
                        // Packed unknown keys only identify peaks. Their placeholder
                        // charge is never evidence for a chemistry-dependent operation.
                        let key = counter.next_unknown(1).map_err(|e| TargetReadingError::UnsupportedFormat { message: format!("source {:?}: opaque scoring currently supports at most 255 peaks per entry: {e}", geom.output_id(row)) })?;
                        fragments.push((key, mz));
                        opaque_labels.push(label.clone());
                    }
                    let analyte = geom.analyte(row).to_owned();
                    builder.push_row(Row {
                        precursor_mz: geom.precursor_mz(row),
                        charge: geom.charge(row),
                        rt: geom.rt(row),
                        mobility: geom.mobility(row),
                        experiment_qvalue: geom.experiment_qvalue(row),
                        frags: &fragments,
                        analyte: analyte.as_input(),
                        entry_name: geom.entry_name(row),
                        is_decoy: geom.is_decoy(row),
                        id: Some(geom.output_id(row).to_owned_id()),
                        decoy_group: Some(geom.decoy_group(row).to_owned_id()),
                    });
                }
                let geom = builder
                    .seal(geom.decoy_resolution().requested)
                    .map_err(timsquery::serde::TargetReadingError::from)?;
                let mut library = Self::from_arena(TargetTable::Mzpaf { geom, frag_intens })?;
                library.opaque_labels = Some(opaque_labels);
                Ok(library)
            }
        }
    }
}

/// Public conversion includes invariant validation, plan resolution and reporting.
impl TryFrom<TargetTable> for ReferenceLibrary {
    type Error = TargetReadingError;

    fn try_from(arena: TargetTable) -> Result<Self, Self::Error> {
        Self::from_sealed_arena(arena)
    }
}

impl<'a> RefQuery<'a> {
    pub fn new(lib: &'a ReferenceLibrary, flat: FlatIdx) -> Self {
        Self {
            lib,
            geom: Query::new(&lib.geom, flat),
        }
    }

    pub fn scoring_plan(&self) -> &plan::ScoringPlan {
        &self.lib.plan
    }

    pub fn geom(&self) -> &Query<&'a TargetColumns<IonAnnot>, IonAnnot> {
        &self.geom
    }

    /// Chemistry of the stored row; a derived decoy shares its target's.
    pub(crate) fn analyte(&self) -> timsquery::chemistry::analyte::AnalyteRef<'_> {
        self.lib.geom.analyte(self.geom.row())
    }

    /// Which of the three kinds of row this is.
    ///
    /// Target-or-not is the arena's question and is asked there
    /// ([`TargetColumns::is_target_slot`]); every caller that answered it from
    /// one of the two halves alone -- the decoy column or the variant index --
    /// got it wrong for the other half's rows and left the FDR estimated from
    /// nothing. What stays here is only *which kind* of decoy, which timsquery
    /// has no vocabulary for: a non-target in the variant-0 slot is one the
    /// library shipped, and anything else is a variant derived over a target
    /// row.
    fn decoy_marking(&self) -> DecoyMarking {
        let (row, variant) = (self.geom.row(), self.geom.variant());
        if self.lib.geom.is_target_slot(row, variant) {
            DecoyMarking::Target
        } else if variant == 0 {
            DecoyMarking::ReversedDecoy
        } else {
            DecoyMarking::MassShiftedDecoy
        }
    }
}

impl<'a> ExpectedIntensity for RefQuery<'a> {
    fn iter_expected_fragments(&self) -> impl Iterator<Item = (IonAnnot, f32)> {
        let tgt = self.geom.row();
        let labels = self.lib.geom.frag_labels(tgt);
        let intens = &self.lib.frag_intens[self.lib.geom.frag_range(tgt)];
        debug_assert_eq!(
            labels.len(),
            intens.len(),
            "reference-intensity sidecar desynced from fragment-label arena"
        );
        labels.iter().zip(intens.iter()).map(|(&lab, &i)| (lab, i))
    }

    fn expected_precursor_envelope(&self) -> SmallVec<[(i8, f32); 3]> {
        let tgt = self.geom.row();
        let IsotopeStrategy::FromComposition { n_isotopes } = self.lib.geom.capabilities().isotopes;
        let env = self.lib.plan.isotopes().envelope(tgt, &self.lib.geom);
        (0..n_isotopes as usize)
            .map(|i| (i as i8, env[i]))
            .collect()
    }
}

impl<'a> Target for RefQuery<'a> {
    type Label = IonAnnot;

    fn source_id(&self) -> Option<timsquery::models::SourceId<'_>> {
        self.geom.source_id()
    }

    fn output_id(&self) -> timsquery::models::SourceId<'_> {
        self.geom.output_id()
    }

    fn mono_precursor_mz(&self) -> f64 {
        self.geom.mono_precursor_mz()
    }

    fn precursor_charge(&self) -> u8 {
        self.geom.precursor_charge()
    }

    fn rt(&self) -> Option<timsquery::models::RtCoordinate<'_>> {
        self.geom.rt()
    }

    fn mobility_ook0(&self) -> Option<f32> {
        self.geom.mobility_ook0()
    }

    fn precursor_count(&self) -> usize {
        self.geom.precursor_count()
    }

    fn fragment_count(&self) -> usize {
        self.geom.fragment_count()
    }

    fn iter_precursors(&self) -> impl Iterator<Item = (i8, f64)> {
        self.geom.iter_precursors()
    }

    fn iter_fragments_refs(&self) -> impl Iterator<Item = (&IonAnnot, f64)> {
        self.geom.iter_fragments_refs()
    }
}

/// Which row a scored result came from, and which group it competes in.
///
/// The two travel together because the scorer holds the run's raw-data index,
/// not the library arena, so it cannot derive one from the other. Both are
/// opaque, so neither can reach an output file or be confused with an id -- the
/// writer resolves them against the arena at the end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RowHandles {
    pub row: RowIdx,
    /// 0 for the stored row, else which mass-shifted decoy of it.
    pub variant: u8,
    pub group: GroupCode,
}

/// Identity accessors used by generic scoring loops alongside `Target`
/// and `ExpectedIntensity`. `RefQuery` resolves handles without copying row
/// data. Candidates retain handles; chemistry consumers borrow the owning library.
pub trait ScoredIdentity {
    /// Whether this item is a target (vs a decoy variant).
    fn is_target(&self) -> bool;
    /// The arena handles this result carries onward. See [`RowHandles`].
    fn handles(&self) -> RowHandles;
}

impl<'a> ScoredIdentity for RefQuery<'a> {
    fn handles(&self) -> RowHandles {
        let row = self.geom().row();
        RowHandles {
            row,
            variant: self.geom().variant(),
            group: self.lib.geom.decoy_group_code(row),
        }
    }

    fn is_target(&self) -> bool {
        self.decoy_marking().is_target()
    }
}

/// MessagePack and the native NDJSON format, which nothing reads and nothing
/// writes.
///
/// A user holding one has a file that can only be rebuilt, so it is matched by
/// extension and reported by name. The alternative is a parse error from
/// whichever reader the registry tried last, which says nothing about what to
/// do next.
///
/// Removable once no released version wrote either, which is any release after
/// 0.34.
fn retired_format(path: &Path) -> Option<&'static str> {
    let name = path.to_string_lossy().to_lowercase();
    let stem = name
        .strip_suffix(".zst")
        .or_else(|| name.strip_suffix(".zstd"))
        .unwrap_or(&name);
    if stem.ends_with(".msgpack") {
        Some("MessagePack")
    } else if stem.ends_with(".ndjson") {
        Some("the native NDJSON library format")
    } else {
        None
    }
}

/// Loading: the one path from a path on disk to a scored-against arena.
impl ReferenceLibrary {
    /// Narrow a sealed [`TargetTable`] and finish it: decoy reporting, the
    /// operation and isotope-method report.
    ///
    /// The one definition of a finished library. `TargetTable`'s variants and
    /// fields are public, so a caller outside timsseek can assemble an arena
    /// itself; all public loading routes finish here and report the resolved plan.
    pub(crate) fn from_sealed_arena(arena: TargetTable) -> Result<Self, TargetReadingError> {
        let lib = Self::from_arena(arena)?;
        lib.report_precursor_filter();
        lib.report_decoys();
        lib.report_scoring_plan();
        lib.log_entry_stats();
        Ok(lib)
    }

    /// Read a library of any supported format.
    ///
    /// Every load from disk ends here. The arena arrives from timsquery already
    /// sealed, with the policy's decoy half resolved against the rows the file
    /// turned out to ship, so what is left is the finalize every arena goes
    /// through.
    pub fn from_file(
        path: &Path,
        policy: crate::models::LoadPolicy,
    ) -> Result<Self, TargetReadingError> {
        if let Some(format) = retired_format(path) {
            return Err(TargetReadingError::UnsupportedFormat {
                message: format!(
                    "{} is {format}, which timsseek no longer reads. Nothing writes it either; \
                     rebuild the library with `timsseek build-library --fasta <FASTA> \
                     -o <NAME>.mzspeclib.txt.gz`.",
                    path.display(),
                ),
            });
        }

        // Bridge to the timsquery reader registry (DIA-NN `.speclib`/TSV/parquet,
        // mzSpecLib, Spectronaut, Skyline, JSON), which returns a label-generic
        // `TargetTable`; narrow it to the ion-annotated arena timsseek scores.
        tracing::info!(
            "Loading library via timsquery format detection: {}",
            path.display()
        );
        let arena = read_timsquery_library(path, policy)?;
        Self::from_sealed_arena(arena)
    }

    /// The immutable operation plan resolved for this library's stored rows and variants.
    pub fn scoring_plan(&self) -> &plan::ScoringPlan {
        &self.plan
    }

    /// Whether both residue and modification counts are enabled for the whole library.
    /// Execution uses the individual plan decisions, never this combined flag.
    pub fn all_sequence_counts_enabled(&self) -> bool {
        self.plan
            .operations()
            .iter()
            .all(|operation| operation.enabled)
    }

    /// Mean number of fragments per entry (0.0 for an empty library).
    ///
    /// Every variant of a target shares the same fragment set, so the
    /// per-target arena length is exact, not a sample.
    pub fn avg_fragments(&self) -> f64 {
        let n_rows = self.geom.n_rows();
        if n_rows == 0 {
            return 0.0;
        }
        self.geom.n_fragments() as f64 / n_rows as f64
    }

    /// The precursor filter the rows were read through, what it dropped, and
    /// the library's RT extent.
    pub fn scope(&self) -> timsquery::models::LibraryScope {
        self.geom.scope()
    }

    /// One line per load: how many stored rows the acquisition's fragmented
    /// range kept and dropped, or that no range was applied.
    fn report_precursor_filter(&self) {
        let timsquery::models::LibraryScope {
            filter,
            rows_dropped,
            library_rt_range: _,
        } = self.scope();
        let rows_kept = self.geom.n_rows();
        match filter {
            timsquery::models::PrecursorFilter::Unrestricted => {
                assert_eq!(rows_dropped, 0);
                tracing::info!("Library precursor filter: none; kept all {rows_kept} stored rows");
            }
            timsquery::models::PrecursorFilter::Within(range) => tracing::info!(
                "Library precursor filter: kept {rows_kept} stored rows, dropped {rows_dropped} \
                 outside {:.3}-{:.3} m/z",
                range.start(),
                range.end(),
            ),
        }
    }

    /// What will actually be scored on the decoy side of the FDR estimate.
    ///
    /// Read off the counts rather than off `caps.decoys`: what matters at load
    /// time is whether any decoys will actually be scored.
    fn report_decoys(&self) {
        let n_rows = self.geom.n_rows();
        let n_stored_decoys = self.geom.n_stored_decoys();
        let expanded = self.geom.expanded_len();
        if expanded > n_rows {
            // The arena holds no decoy rows here by construction: `MassShift`
            // survives seal only when nothing was shipped, and `Force` got the
            // reader to drop what was.
            tracing::warn!(
                "Deriving synthetic ±CH2 mass-shift decoys: {n_rows} stored rows -> {expanded} \
                 scored entries",
            );
        } else if n_stored_decoys == 0 {
            tracing::info!(
                "Library ships no decoys and none will be derived; search will write raw \
                 scores for {n_rows} stored rows without FDR estimates",
            );
        } else {
            tracing::info!(
                "Library ships {n_stored_decoys} decoys; scoring {n_rows} stored rows as-is, \
                 deriving none",
            );
        }
    }

    /// Report the same library-wide decisions serialized with result metadata.
    fn report_scoring_plan(&self) {
        tracing::info!("{}", self.plan.summary());
        for operation in self.plan.operations() {
            tracing::info!("{operation}");
        }
    }

    /// Log a one-line summary of the arena's shape at load time.
    fn log_entry_stats(&self) {
        tracing::info!(
            "Library ready: {} stored rows ({} flat scoring entries, {} fragment slots), \
             scoring_plan={:?}",
            self.geom.n_rows(),
            self.len(),
            self.geom.n_fragments(),
            self.plan,
        );
    }
}

impl alloc_track::HeapSize for ReferenceLibrary {
    fn heap_bytes(&self) -> usize {
        let Self {
            geom,
            frag_intens,
            // Per-column decisions: a few KiB.
            plan: _,
            ion_limits: _,
            opaque_labels,
        } = self;
        // A label shared between entries is counted once per entry.
        let labels = opaque_labels.as_ref().map_or(0, |labels| {
            let text: usize = labels.iter().map(|label| label.len()).sum();
            labels.capacity() * size_of::<std::sync::Arc<str>>() + text
        });
        geom.heap_bytes() + alloc_track::flat_vec_bytes(frag_intens) + labels
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use timsquery::IonAnnot;
    use timsquery::models::{
        Row,
        TargetColumnsBuilder,
    };

    /// Indices come from the arena; there is no constructor from an integer.
    fn row(lib: &ReferenceLibrary, i: usize) -> RowIdx {
        lib.geom.rows().nth(i).unwrap()
    }

    fn flat(lib: &ReferenceLibrary, i: usize) -> FlatIdx {
        lib.geom.flats().nth(i).unwrap()
    }

    use timsquery::models::capabilities::*;

    fn tiny_ref_lib() -> ReferenceLibrary {
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        geom.push_row(Row {
            precursor_mz: 900.4,
            charge: 2,
            rt: Some(timsquery::models::RtCoordinate::seconds(1.0)),
            mobility: Some(1.0),
            frags: &[
                (IonAnnot::try_from("y3").unwrap(), 300.0),
                (IonAnnot::try_from("y8").unwrap(), 800.0),
            ],
            analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEPTIDEK").as_input(),
            ..Default::default()
        });
        // `Force` because these tests exercise the decoy variants; timsquery's
        // own readers never derive them.
        let geom = geom
            .seal(crate::models::DecoyPolicy::Force)
            .expect("fixture ids are usable");
        ReferenceLibrary::try_from(TargetTable::Mzpaf {
            geom,
            frag_intens: Some(vec![1.0, 0.5]),
        })
        .unwrap()
    }

    #[test]
    fn the_ion_limits_are_those_of_the_largest_entry() {
        let mut caps = TargetCapabilities::default_diann();
        caps.isotopes = IsotopeStrategy::FromComposition { n_isotopes: 2 };
        let mut geom = TargetColumnsBuilder::with_capabilities(caps);
        let frags: Vec<_> = ["y3", "y4", "y5", "y6"]
            .map(|label| (IonAnnot::try_from(label).unwrap(), 300.0))
            .into();
        for n in [2, 4, 1] {
            geom.push_row(Row {
                precursor_mz: 900.4,
                charge: 2,
                frags: &frags[..n],
                ..Default::default()
            });
        }
        let library = ReferenceLibrary::try_from(TargetTable::Mzpaf {
            geom: geom.seal(crate::models::DecoyPolicy::Never).unwrap(),
            frag_intens: Some(vec![1.0; 7]),
        })
        .unwrap();
        let expected = IonLimits {
            precursors: 2,
            fragments: 4,
        };
        assert_eq!(library.ion_limits(), expected);
    }

    fn validation_arena(labels: &[&str], intensity_count: usize, n_isotopes: u8) -> TargetTable {
        let mut caps = TargetCapabilities::default_diann();
        caps.isotopes = IsotopeStrategy::FromComposition { n_isotopes };
        let mut builder = TargetColumnsBuilder::with_capabilities(caps);
        let frags: Vec<_> = labels
            .iter()
            .enumerate()
            .map(|(i, label)| (IonAnnot::try_from(*label).unwrap(), 300.0 + i as f64))
            .collect();
        for id in ["first", "second"] {
            builder.push_row(Row {
                precursor_mz: 500.0,
                charge: 2,
                frags: &frags,
                analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEPTIDEK")
                    .as_input(),
                id: Some(timsquery::models::OwnedSourceId::Text(id.into())),
                ..Default::default()
            });
        }
        TargetTable::Mzpaf {
            geom: builder.seal(crate::models::DecoyPolicy::Force).unwrap(),
            frag_intens: Some(vec![1.0; intensity_count]),
        }
    }

    #[test]
    fn duplicate_fragment_keys_fail_at_conversion_with_row_context() {
        let err = ReferenceLibrary::try_from(validation_arena(&["y7", "y7"], 4, 3)).unwrap_err();
        let TargetReadingError::InvalidLibrary { message } = err else {
            panic!("{err:?}")
        };
        assert!(
            message.contains("first") && message.contains("row 0"),
            "{message}"
        );
        assert!(
            message.contains(&format!("{:?}", IonAnnot::try_from("y7").unwrap())),
            "{message}"
        );
    }

    #[test]
    fn same_fragment_keys_across_rows_and_variants_are_valid() {
        let lib = ReferenceLibrary::try_from(validation_arena(&["y7", "y8"], 4, 3)).unwrap();
        assert_eq!(lib.len(), 6);
        for query in lib.iter() {
            let expected = crate::ExpectedIntensities::try_from_pairs(
                query.iter_expected_fragments(),
                query.expected_precursor_envelope(),
            )
            .unwrap();
            assert_eq!(expected.fragment_len(), 2);
            assert_eq!(expected.precursor_len(), 3);
        }
    }

    #[test]
    fn misaligned_intensity_sidecars_fail_at_conversion() {
        for count in [3, 5] {
            let err =
                ReferenceLibrary::try_from(validation_arena(&["y7", "y8"], count, 3)).unwrap_err();
            let TargetReadingError::InvalidLibrary { message } = err else {
                panic!("{err:?}")
            };
            assert!(
                message.contains("sidecar") && message.contains("4 fragments"),
                "{message}"
            );
        }
    }

    #[test]
    fn precursor_envelope_count_is_validated_before_scoring() {
        for count in 0..=3 {
            let lib = ReferenceLibrary::try_from(validation_arena(&["y7"], 2, count)).unwrap();
            for query in lib.iter() {
                assert_eq!(query.expected_precursor_envelope().len(), count as usize);
            }
        }
        let err = ReferenceLibrary::try_from(validation_arena(&["y7"], 2, 4)).unwrap_err();
        assert!(matches!(err, TargetReadingError::InvalidLibrary { .. }));
    }

    #[test]
    fn target_table_narrows_to_reference_library() {
        use timsquery::models::capabilities::TargetCapabilities;
        use timsquery::serde::TargetTable;
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        geom.push_row(Row {
            precursor_mz: 900.4,
            charge: 2,
            rt: Some(timsquery::models::RtCoordinate::seconds(1.0)),
            mobility: Some(1.0),
            frags: &[(timsquery::IonAnnot::try_from("y3").unwrap(), 300.0)],
            analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
            ..Default::default()
        });
        let geom = geom
            .seal(crate::models::DecoyPolicy::Never)
            .expect("fixture ids are usable");
        let arena = TargetTable::Mzpaf {
            geom,
            frag_intens: Some(vec![1.0]),
        };
        let lib: ReferenceLibrary = arena.try_into().unwrap();
        assert_eq!(lib.frag_intens.len(), 1);

        let sgeom: TargetColumnsBuilder<std::sync::Arc<str>> =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        let sgeom = sgeom
            .seal(crate::models::DecoyPolicy::Never)
            .expect("an empty arena seals");
        let s = TargetTable::Str {
            geom: sgeom,
            frag_intens: None,
        };
        assert!(ReferenceLibrary::try_from(s).is_err());
    }

    #[test]
    fn opaque_labels_keep_identity_geometry_intensity_and_disable_generation() {
        use std::sync::Arc;
        use timsquery::models::OwnedSourceId;
        let mut builder = TargetColumnsBuilder::<Arc<str>>::with_capabilities(
            TargetCapabilities::default_unlabeled(),
        );
        let labels: [Arc<str>; 2] = [Arc::from("arbitrary product"), Arc::from("y3")];
        builder.push_row(Row {
            id: Some(OwnedSourceId::Text("original-id".into())),
            entry_name: Some("independent name"),
            precursor_mz: 500.0,
            charge: 2,
            frags: &[(labels[0].clone(), 200.0), (labels[1].clone(), 300.0)],
            ..Default::default()
        });
        let geom = builder.seal(crate::models::DecoyPolicy::IfMissing).unwrap();
        assert_eq!(geom.variants_per_row(), 1);
        let lib = ReferenceLibrary::try_from(TargetTable::Str {
            geom,
            frag_intens: Some(vec![1.0, 0.5]),
        })
        .unwrap();
        assert_eq!(lib.opaque_fragment_labels().unwrap(), &labels);
        let calibration_library = tiny_ref_lib();
        let report = crate::scoring::RunReport {
            scoring_plan: Some(lib.scoring_plan()),
            calibration_scoring_plan: Some(calibration_library.scoring_plan()),
            ..Default::default()
        };
        let report = serde_json::to_value(report).unwrap();
        assert_eq!(report["scoring_plan"]["decoys"]["requested"], "if_missing");
        assert_eq!(
            report["scoring_plan"]["decoys"]["strategy"]["method"],
            "stored"
        );
        assert_eq!(
            report["scoring_plan"]["decoys"]["reason"],
            "missing_fragment_chemistry"
        );
        assert_eq!(
            report["calibration_scoring_plan"]["decoys"]["strategy"]["method"],
            "mass_shift"
        );
        assert!(
            report["scoring_plan"]["isotopes"]
                .get("envelopes")
                .is_none()
        );
        assert!(report["scoring_plan"].get("linear_indices").is_none());
        assert!(!lib.scoring_plan().fragment_isotopes().enabled);
        assert_eq!(lib.scoring_plan().width(), 0);
        let q = lib.iter().next().unwrap();
        assert_eq!(q.output_id().to_string(), "original-id");
        let row = q.geom().row();
        assert_eq!(lib.geometry().entry_name(row), Some("independent name"));
        assert_eq!(lib.geometry().frag_mzs(row), &[200.0, 300.0]);
        assert_eq!(lib.fragment_intensities(), &[1.0, 0.5]);
        assert!(lib.geometry().frag_labels(row).iter().all(|label| matches!(
            label.series_ordinal(),
            timsquery::ion::IonSeriesOrdinal::unknown { .. }
        )));
    }

    #[test]
    fn expected_fragments_pair_labels_with_intensities() {
        let lib = tiny_ref_lib();
        let q = RefQuery::new(&lib, lib.geom.flat_for(row(&lib, 0), 0));
        let pairs: Vec<_> = q.iter_expected_fragments().collect();
        assert_eq!(pairs.len(), 2);
        assert_eq!(pairs[0].0, IonAnnot::try_from("y3").unwrap());
        assert!((pairs[0].1 - 1.0).abs() < 1e-6);
        assert!((pairs[1].1 - 0.5).abs() < 1e-6);
    }

    #[test]
    fn blank_modified_sequence_preserves_stripped_residues_without_enabling_sequence_features() {
        use timsquery::chemistry::analyte::PropertyRef;

        let file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        std::fs::write(
            file.path(),
            concat!(
                "ModifiedPeptide\tStrippedPeptide\tPrecursorMz\tPrecursorCharge\tTr_recalibrated\tIonMobility\t",
                "ProteinID\tDecoy\tFragmentMz\tFragmentType\tFragmentNumber\tFragmentCharge\tFragmentLossType\tRelativeIntensity\n",
                "\tPEPTIDE\t500\t2\t1\t1\tP1\t0\t300\ty\t3\t1\tnoloss\t1\n",
            ),
        )
        .unwrap();
        let lib = ReferenceLibrary::try_from(timsquery::serde::read_targets(file.path()).unwrap())
            .unwrap();
        let geom = &lib.geom;
        let row = geom.rows().next().unwrap();
        let peptide = geom.analyte(row).peptide.known().unwrap();
        assert_eq!(peptide.residues, "PEPTIDE");
        assert!(matches!(peptide.modifications, PropertyRef::Missing));
        assert!(peptide.sequence().is_none());
        assert!(!lib.all_sequence_counts_enabled());
        let expected = isotope_dist_from_mass(500.0 * 2.0 - 2.0 * PROTON_MASS);
        for query in lib.iter() {
            for (i, intensity) in query.expected_precursor_envelope() {
                assert_eq!(intensity, expected[i as usize]);
            }
        }
    }

    #[test]
    fn precursor_envelope_is_max_normalized_three_peaks() {
        let lib = tiny_ref_lib();
        let q = RefQuery::new(&lib, lib.geom.flat_for(row(&lib, 0), 0));
        let env = q.expected_precursor_envelope();
        assert_eq!(env.len(), 3);
        // Envelopes are MAX-normalized (base peak = 1.0), matching the
        // composition path (`peptide_isotopes`) so both isotope sources are on
        // one scale. Do NOT assert sum == 1.0.
        let max = env.iter().map(|(_, v)| *v).fold(0.0f32, f32::max);
        assert!(
            (max - 1.0).abs() < 1e-4,
            "base peak must be 1.0, got env {env:?}"
        );
        assert!(env.iter().all(|(_, v)| *v >= 0.0 && *v <= 1.0));
        assert_eq!(env[0].0, 0i8); // isotope indices 0,1,2
    }

    #[test]
    fn decoy_variant_reuses_target_intensities() {
        let lib = tiny_ref_lib();
        let t: Vec<_> = RefQuery::new(&lib, lib.geom.flat_for(row(&lib, 0), 0))
            .iter_expected_fragments()
            .collect();
        let d: Vec<_> = RefQuery::new(&lib, lib.geom.flat_for(row(&lib, 0), 1))
            .iter_expected_fragments()
            .collect();
        assert_eq!(t, d, "intensities are variant-independent");
    }

    #[test]
    fn item_at_scores_reference_library() {
        // Scoring reads `RefQuery` flyweights via `item_at`. Variant 0 is the
        // target.
        let lib = tiny_ref_lib();
        let scored = lib.item_at(flat(&lib, 0));
        assert!(scored.is_target());
        // The id is not on the result; it resolves from the arena via the row
        // the handles carry.
        assert_eq!(
            lib.geom.output_id(scored.handles().row),
            timsquery::models::SourceId::Numeric(0)
        );
        let got_frags: Vec<(IonAnnot, f32)> = scored.iter_expected_fragments().collect();
        assert_eq!(got_frags.len(), 2);
        assert!((got_frags[0].1 - 1.0).abs() < 1e-6);
        assert!((got_frags[1].1 - 0.5).abs() < 1e-6);
    }

    #[test]
    fn flat_index_maps_to_target_and_variant_in_tpm_order() {
        let lib = tiny_ref_lib(); // 1 target, n_decoys=2 -> len 3
        assert_eq!(lib.len(), 3);
        assert_eq!(lib.item_at(flat(&lib, 0)).geom().variant(), 0);
        assert_eq!(lib.item_at(flat(&lib, 1)).geom().variant(), 1);
        assert_eq!(lib.item_at(flat(&lib, 2)).geom().variant(), 2);
        assert_eq!(lib.item_at(flat(&lib, 1)).geom().row(), row(&lib, 0));
        let all: Vec<_> = lib.iter().map(|q| q.geom().variant()).collect();
        assert_eq!(all, vec![0, 1, 2]);
    }

    /// A library with one named row per id, each with mass-shift decoys.
    fn named_lib(ids: &[&str]) -> ReferenceLibrary {
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        let frags = [
            (IonAnnot::try_from("y3").unwrap(), 300.0),
            (IonAnnot::try_from("y8").unwrap(), 800.0),
        ];
        for id in ids {
            geom.push_row(Row {
                precursor_mz: 900.4,
                charge: 2,
                rt: Some(timsquery::models::RtCoordinate::seconds(1.0)),
                mobility: Some(1.0),
                frags: &frags,
                analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEPTIDEK")
                    .as_input(),
                id: Some((*id).into()),
                ..Default::default()
            });
        }
        let geom = geom.seal(crate::models::DecoyPolicy::Force).unwrap();
        ReferenceLibrary::try_from(TargetTable::Mzpaf {
            geom,
            frag_intens: Some([1.0, 0.5].repeat(ids.len())),
        })
        .unwrap()
    }

    /// Phase 1 may stop after a prefix, so a batch reload that adds rows must
    /// not reorder the slots both libraries share.
    #[test]
    fn stable_order_is_unchanged_by_other_rows() {
        let order = |lib: &ReferenceLibrary| -> Vec<(String, u8)> {
            lib.flats_in_stable_order(0x5EED)
                .into_iter()
                .map(|flat| {
                    let query = lib.geometry().item_at(flat);
                    (
                        lib.geometry().output_id(query.row()).to_string(),
                        query.variant(),
                    )
                })
                .collect()
        };
        let small = named_lib(&["a", "b", "c", "d", "e", "f"]);
        let large = named_lib(&["x", "a", "b", "y", "c", "d", "z", "e", "f"]);

        let small_order = order(&small);
        assert_eq!(small_order.len(), small.len());
        let native: Vec<_> = small.geometry().flats().collect();
        assert_ne!(
            small.flats_in_stable_order(0x5EED),
            native,
            "the test seed must exercise reordering"
        );
        let shared: Vec<_> = order(&large)
            .into_iter()
            .filter(|(id, _)| !["x", "y", "z"].contains(&id.as_str()))
            .collect();
        assert_eq!(shared, small_order);
    }

    #[test]
    fn rt_range_covers_every_variant_without_minting_indices() {
        let lib = tiny_ref_lib();
        let expected = lib
            .iter()
            .filter_map(|q| q.library_rt().map(|r| r.0))
            .fold((f32::INFINITY, f32::NEG_INFINITY), |(lo, hi), rt| {
                (lo.min(rt), hi.max(rt))
            });
        assert_eq!(lib.rt_range(), Some(expected));
    }
}

#[cfg(test)]
mod load_tests {
    use super::*;
    use crate::data_sources::reference_library::{
        ExpectedIntensity,
        RefQuery,
    };
    use timsquery::models::{
        Row,
        TargetCapabilities,
        TargetColumnsBuilder,
    };

    /// A retired format is recognised by name and rejected, whichever way its
    /// compression is spelled.
    ///
    /// Asserted on the variant and the format name rather than on the error's
    /// wording, so the sentence stays editable. Note these paths do not exist:
    /// the check runs before any filesystem access, which is what makes the
    /// diagnostic reachable for a file the user has but the test does not.
    /// A fixture under timsquery's `tests/`, which is where every library
    /// fixture lives: the readers are timsquery's, so the files belong beside
    /// them rather than being copied per consumer.
    fn timsquery_fixture(rel: &str) -> std::path::PathBuf {
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .expect("crate dir has a parent")
            .join("timsquery")
            .join("tests")
            .join(rel)
    }

    /// A load that decides only about decoys, leaving everything else default.
    fn deciding_decoys(decoys: crate::models::DecoyPolicy) -> crate::models::LoadPolicy {
        crate::models::LoadPolicy {
            decoys,
            ..Default::default()
        }
    }

    #[test]
    fn a_retired_format_is_rejected_by_name() {
        for (name, expected) in [
            ("lib.msgpack", "MessagePack"),
            ("lib.msgpack.zst", "MessagePack"),
            ("lib.msgpack.zstd", "MessagePack"),
            ("lib.ndjson", "the native NDJSON library format"),
            ("lib.ndjson.zst", "the native NDJSON library format"),
        ] {
            assert_eq!(
                retired_format(std::path::Path::new(name)),
                Some(expected),
                "{name}"
            );
            let err = ReferenceLibrary::from_file(
                std::path::Path::new(name),
                crate::models::LoadPolicy::default(),
            )
            .expect_err("a format nothing writes must not be read");
            assert!(
                matches!(err, TargetReadingError::UnsupportedFormat { .. }),
                "{name}: got {err:?}"
            );
        }
    }

    /// Every format the registry still handles has to reach it, so the check
    /// above cannot grow into a gate on things that do load.
    #[test]
    fn a_live_format_is_not_mistaken_for_a_retired_one() {
        for name in [
            "lib.speclib",
            "lib.tsv",
            "lib.parquet",
            "lib.mzspeclib.txt",
            "lib.mzspeclib.txt.gz",
        ] {
            assert_eq!(retired_format(std::path::Path::new(name)), None, "{name}");
        }
    }
    /// Phase 1 sizes its calibrant bands by `rt_range()`, so a precursor filter
    /// that drops the extreme-RT rows must not shrink it.
    #[test]
    fn a_precursor_filter_does_not_move_the_library_rt_range() {
        let path = timsquery_fixture("mzspeclib_files/msspeculator_built.mzspeclib.txt");
        let full =
            ReferenceLibrary::from_file(&path, crate::models::LoadPolicy::default()).unwrap();
        let geom = full.geometry();
        let earliest = geom
            .rows()
            .min_by(|a, b| {
                geom.library_rt(*a)
                    .unwrap()
                    .0
                    .total_cmp(&geom.library_rt(*b).unwrap().0)
            })
            .unwrap();
        let mz = geom.precursor_mz(earliest);
        let filter = timsquery::models::PrecursorFilter::padded(
            timsquery::utils::TupleRange::try_new(mz, mz).unwrap(),
            0.0,
            0.0,
            3,
        );
        let filtered = ReferenceLibrary::from_file(
            &path,
            crate::models::LoadPolicy {
                precursor: filter,
                ..Default::default()
            },
        )
        .unwrap();

        assert!(filtered.geometry().n_rows() < geom.n_rows());
        let kept_max = filtered
            .geometry()
            .rows()
            .filter_map(|row| filtered.geometry().library_rt(row))
            .map(|rt| rt.0)
            .fold(f32::NEG_INFINITY, f32::max);
        let (_, full_max) = full.rt_range().unwrap();
        assert!(kept_max < full_max, "the filter must drop the latest row");
        assert_eq!(filtered.rt_range(), full.rt_range());
    }

    /// Every format the registry reads, loaded through the one public entry
    /// point, asserting the shape invariant once.
    ///
    /// This replaced seven near-duplicate tests, four of which loaded the same
    /// fixture and asserted the same `len() == 6`. A table makes the differences
    /// between formats the visible part, and a new format one row.
    ///
    /// `flat` is `rows * variants_per_row`, so it also pins the decoy expansion:
    /// a file that ships no decoys resolves to `MassShift` under the default
    /// policy and triples, and one that ships its own stays 1:1.
    #[test]
    fn every_format_loads_to_the_same_shape() {
        use timsquery::traits::Target;

        struct Case {
            fixture: &'static str,
            rows: usize,
            flat: usize,
            frags_first: usize,
            stored_decoys: usize,
        }

        // Measured, not predicted. A changed reader shows up as a diff here.
        let cases = [
            Case {
                fixture: "diann_io_files/sample_lib.txt",
                rows: 2,
                flat: 6,
                frags_first: 5,
                stored_decoys: 0,
            },
            // The fixture a comment used to exclude as "Skyline format, won't
            // load as DIA-NN". Its header is canonical DIA-NN, timsquery reads
            // it as DIA-NN, and it is the only fixture here carrying a
            // per-precursor `transition_group_id`.
            Case {
                fixture: "diann_io_files/sample_lib.tsv",
                rows: 1,
                flat: 3,
                frags_first: 9,
                stored_decoys: 0,
            },
            Case {
                fixture: "diann_io_files/sample_pq_speclib.parquet",
                rows: 3,
                flat: 9,
                frags_first: 4,
                stored_decoys: 0,
            },
            Case {
                fixture: "skyline_io_files/sample_transition_list.csv",
                rows: 14,
                flat: 42,
                frags_first: 4,
                stored_decoys: 0,
            },
            Case {
                fixture: "mzspeclib_files/diann_export.mzspeclib.txt",
                rows: 9,
                flat: 27,
                frags_first: 20,
                stored_decoys: 0,
            },
            // The only fixture that ships its own decoys, so the only one that
            // stays 1:1 rather than tripling.
            Case {
                fixture: "mzspeclib_files/target_decoy_attribute_set.mzspeclib.txt",
                rows: 10,
                flat: 10,
                frags_first: 82,
                stored_decoys: 5,
            },
        ];

        for case in cases {
            let path = timsquery_fixture(case.fixture);
            assert!(path.exists(), "missing fixture {}", case.fixture);
            let lib = ReferenceLibrary::from_file(&path, crate::models::LoadPolicy::default())
                .unwrap_or_else(|e| panic!("{} failed to load: {e:?}", case.fixture));

            let what = case.fixture;
            assert_eq!(lib.geom.n_rows(), case.rows, "{what}: stored rows");
            assert_eq!(lib.len(), case.flat, "{what}: scored slots");
            assert_eq!(
                lib.geom.n_stored_decoys(),
                case.stored_decoys,
                "{what}: shipped decoys"
            );

            let first = lib
                .iter()
                .find(|q| q.geom().variant() == 0)
                .expect("a library with rows has a target");
            assert_eq!(
                first.fragment_count(),
                case.frags_first,
                "{what}: fragments on the first target"
            );
            assert_eq!(
                first.expected_precursor_envelope().len(),
                3,
                "{what}: three precursor isotopes"
            );
            assert!(
                !first
                    .iter_expected_fragments()
                    .collect::<Vec<_>>()
                    .is_empty(),
                "{what}: reference intensities threaded through"
            );
            // Every fixture's sequences parse. The mzSpecLib ones spell their
            // modifications by name (`C[U:Carbamidomethyl]`), which the
            // normalizer used to expand into a form mzcore rejects -- turning
            // sequence features off for the whole library. Libraries that ship
            // no decoys derive them, which withholds the features regardless.
            for operation in lib.scoring_plan().operations() {
                assert_eq!(operation.coverage.known, case.rows, "{what}: {operation}");
            }
            assert_eq!(
                lib.all_sequence_counts_enabled(),
                case.stored_decoys > 0,
                "{what}: sequence features need shipped decoys"
            );
        }
    }

    #[test]
    fn test_mass_shift_decoys() {
        use timsquery::traits::Target;

        let test_file = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .join("timsquery")
            .join("tests")
            .join("diann_io_files")
            .join("sample_lib.txt");

        let speclib = ReferenceLibrary::from_file(&test_file, crate::models::LoadPolicy::default())
            .expect("Failed to load DIA-NN TSV library");

        let lib = &speclib;

        // The offset the arena shifts by, rather than a literal, so this cannot
        // drift from `DecoyPolicy::strategy`.
        use timsquery::models::capabilities::DECOY_CH2_OFFSET_DA;

        for tgt in lib.geom.rows() {
            let target = RefQuery::new(lib, lib.geom.flat_for(tgt, 0));
            let plus = RefQuery::new(lib, lib.geom.flat_for(tgt, 1));
            let minus = RefQuery::new(lib, lib.geom.flat_for(tgt, 2));

            let target_mz = target.mono_precursor_mz();
            let charge = target.precursor_charge();
            let mz_shift = DECOY_CH2_OFFSET_DA / charge as f64;

            assert!(
                (plus.mono_precursor_mz() - (target_mz + mz_shift)).abs() < 0.001,
                "+ decoy should be shifted by +CH2/charge"
            );
            assert!(
                (minus.mono_precursor_mz() - (target_mz - mz_shift)).abs() < 0.001,
                "- decoy should be shifted by -CH2/charge"
            );

            // Verify other properties are preserved
            for decoy in [&plus, &minus] {
                assert_eq!(
                    decoy.library_rt().map(|rt| rt.0),
                    target.library_rt().map(|rt| rt.0),
                    "RT should be preserved"
                );
                assert_eq!(
                    decoy.mobility_ook0(),
                    target.mobility_ook0(),
                    "Mobility should be preserved"
                );
                assert_eq!(
                    decoy.fragment_count(),
                    target.fragment_count(),
                    "Fragment count should be preserved"
                );
            }
        }
    }

    /// End-to-end `ReferenceLibrary::from_file` over the real DIA-NN HeLa `.speclib`
    /// fixture (the actual workload path). Proves: the arena narrows to a lazy
    /// library with targets, variant-0 is a target, and the intensity sidecar
    /// threaded through (`iter_expected_fragments` yields at least one pair).
    #[test]
    fn from_file_loads_lazy_library_from_speclib_fixture() {
        use crate::data_sources::reference_library::ScoredIdentity;

        let path = std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../timsquery/tests/speclib_io_files/diann-hela-diapasef-lib.speclib"
        ));
        assert!(path.exists(), "fixture should exist at {:?}", path);

        let speclib = ReferenceLibrary::from_file(path, crate::models::LoadPolicy::default())
            .expect("from_file should load the .speclib fixture");

        let lib = &speclib;
        assert!(!lib.is_empty(), "library should have entries");

        let first = lib.item_at(lib.geom.flats().next().unwrap());
        assert!(first.is_target(), "flat index 0 must be a target variant");

        let frags: Vec<_> = first.iter_expected_fragments().collect();
        assert!(
            !frags.is_empty(),
            "target 0 must expose at least one (label, intensity) pair \
             (proves the intensity sidecar threaded through)"
        );
    }

    /// One row of a hand-built arena, in the terms a test states it: a sequence,
    /// whether the library shipped it as a decoy, and which competition group it
    /// declares.
    ///
    /// Written as `RowSpec::target(..)` / `RowSpec::decoy(..)` so the decoy side
    /// of a fixture is legible at the call site rather than being a positional
    /// `true`.
    #[derive(Clone, Copy)]
    struct RowSpec {
        sequence: &'static str,
        is_decoy: bool,
        /// `None` leaves the row undeclared, which `decoy_group_code` reads as a
        /// group of one.
        group: Option<&'static str>,
    }

    impl RowSpec {
        fn target(sequence: &'static str) -> Self {
            Self {
                sequence,
                is_decoy: false,
                group: None,
            }
        }

        fn decoy(sequence: &'static str) -> Self {
            Self {
                is_decoy: true,
                ..Self::target(sequence)
            }
        }

        fn in_group(self, group: &'static str) -> Self {
            Self {
                group: Some(group),
                ..self
            }
        }
    }

    /// An arena assembled by hand, one row per spec, two fragments each, sealed
    /// under `policy`.
    ///
    /// This is the shape a caller outside timsseek can build for itself --
    /// `TargetTable`'s variants and fields are public -- so it is what the seam
    /// has to finalize. The policy is a parameter because seal resolves it
    /// against the rows: the same specs under two policies are two different
    /// libraries, which is most of what there is to test here.
    fn hand_assembled_arena(policy: crate::models::DecoyPolicy, rows: &[RowSpec]) -> TargetTable {
        let frags = [
            (IonAnnot::try_from("y1").unwrap(), 300.0),
            (IonAnnot::try_from("y2").unwrap(), 400.0),
        ];
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        for (i, spec) in rows.iter().enumerate() {
            geom.push_row(Row {
                precursor_mz: 500.0 + 100.0 * i as f64,
                charge: 2,
                rt: Some(timsquery::models::RtCoordinate::seconds(120.0)),
                mobility: Some(0.75),
                frags: &frags,
                analyte: timsquery::chemistry::analyte::Analyte::from_sequence(spec.sequence)
                    .as_input(),
                is_decoy: spec.is_decoy,
                decoy_group: spec.group.map(Into::into),
                ..Default::default()
            });
        }

        let geom = geom.seal(policy).expect("fixture ids are usable");
        TargetTable::Mzpaf {
            geom,
            frag_intens: Some(vec![0.8; frags.len() * rows.len()]),
        }
    }

    /// A target and the decoy the library shipped for it, competing.
    fn a_shipped_pair() -> [RowSpec; 2] {
        [
            RowSpec::target("PEPTIDEK").in_group("pair-1"),
            RowSpec::decoy("KEDITPEP").in_group("pair-1"),
        ]
    }

    /// Two targets and nothing else, so a policy that derives decoys has
    /// something to derive them from.
    fn two_targets() -> [RowSpec; 2] {
        [RowSpec::target("PEPTIDEK"), RowSpec::target("PEPTIDER")]
    }

    /// What scoring reads off every slot: the mark and the target flag, which
    /// derive from one another and so must never disagree.
    fn marks_of(lib: &ReferenceLibrary) -> Vec<DecoyMarking> {
        lib.iter()
            .map(|query| {
                let mark = query.decoy_marking();
                assert_eq!(
                    ScoredIdentity::is_target(&query),
                    mark.is_target(),
                    "is_target disagrees with the mark it derives from"
                );
                mark
            })
            .collect()
    }

    /// Every decoy state a hand-built arena can reach, and what scoring sees in
    /// it.
    ///
    /// The whole point of the table is that the two inputs are independent:
    /// neither the policy nor the rows the file shipped decides this alone. A
    /// marking rule that reads only the mass-shift variant index calls every
    /// shipped decoy a target; one that reads only the decoy column calls every
    /// derived decoy a target. Both leave the FDR estimated from nothing while
    /// every row still looks plausible, so the marks are spelled out per slot
    /// rather than counted.
    ///
    /// `Force` over rows that ship decoys is the one state missing here: the
    /// drop is `DecoyPolicy::accepts` applied by a reader at push time, not by
    /// `seal`, so it is only reachable through a file --
    /// `forcing_mass_shift_decoys_replaces_the_ones_a_library_shipped` below.
    #[test]
    fn what_scoring_sees_is_the_policy_and_the_shipped_rows_together() {
        use crate::models::DecoyPolicy;
        use DecoyMarking::{
            MassShiftedDecoy as Shifted,
            ReversedDecoy as Shipped,
            Target,
        };

        struct Case {
            what: &'static str,
            rows: [RowSpec; 2],
            policy: DecoyPolicy,
            variants_per_row: usize,
            stored_decoys: usize,
            marks: Vec<DecoyMarking>,
        }

        // Measured, not predicted.
        let cases = [
            Case {
                what: "no shipped decoys, derive if missing",
                rows: two_targets(),
                policy: DecoyPolicy::IfMissing,
                variants_per_row: 3,
                stored_decoys: 0,
                marks: vec![Target, Shifted, Shifted, Target, Shifted, Shifted],
            },
            Case {
                what: "no shipped decoys, derive regardless",
                rows: two_targets(),
                policy: DecoyPolicy::Force,
                variants_per_row: 3,
                stored_decoys: 0,
                marks: vec![Target, Shifted, Shifted, Target, Shifted, Shifted],
            },
            // The state `report_decoys` warns about: nothing shipped, nothing
            // derived, so the FDR has nothing to estimate itself from. Pinned
            // here so a later change has to be a deliberate one -- the failure
            // mode of "fixing" it quietly is q-values computed off an empty
            // decoy side, which look like results.
            Case {
                what: "no shipped decoys, derive nothing",
                rows: two_targets(),
                policy: DecoyPolicy::Never,
                variants_per_row: 1,
                stored_decoys: 0,
                marks: vec![Target, Target],
            },
            Case {
                what: "shipped decoys, derive if missing",
                rows: a_shipped_pair(),
                policy: DecoyPolicy::IfMissing,
                variants_per_row: 1,
                stored_decoys: 1,
                marks: vec![Target, Shipped],
            },
            Case {
                what: "shipped decoys, derive nothing",
                rows: a_shipped_pair(),
                policy: DecoyPolicy::Never,
                variants_per_row: 1,
                stored_decoys: 1,
                marks: vec![Target, Shipped],
            },
        ];

        for case in cases {
            let lib =
                ReferenceLibrary::from_sealed_arena(hand_assembled_arena(case.policy, &case.rows))
                    .expect("an mzpaf arena carrying intensities narrows");

            let what = case.what;
            assert_eq!(lib.geom.n_rows(), 2, "{what}: stored rows");
            assert_eq!(
                lib.geom.variants_per_row(),
                case.variants_per_row,
                "{what}: variants per row"
            );
            assert_eq!(
                lib.geom.n_stored_decoys(),
                case.stored_decoys,
                "{what}: shipped decoys"
            );
            assert_eq!(marks_of(&lib), case.marks, "{what}: what scoring sees");
        }
    }

    /// A shipped decoy that never competes fails exactly like a shipped decoy
    /// that reached scoring as a target: the group is what pairs it with its
    /// target, and a decoy alone in its group is a decoy the FDR cannot use.
    #[test]
    fn a_shipped_decoy_competes_in_the_group_of_the_target_it_was_built_from() {
        let lib = ReferenceLibrary::from_sealed_arena(hand_assembled_arena(
            crate::models::DecoyPolicy::IfMissing,
            &[
                RowSpec::target("PEPTIDEK").in_group("pair-1"),
                RowSpec::decoy("KEDITPEP").in_group("pair-1"),
                RowSpec::target("SAMPLERK").in_group("pair-2"),
                RowSpec::decoy("KRELPMAS").in_group("pair-2"),
            ],
        ))
        .expect("an mzpaf arena carrying intensities narrows");

        let groups: Vec<GroupCode> = lib.iter().map(|q| q.handles().group).collect();
        assert_eq!(groups.len(), 4, "1:1 with a library that ships its decoys");
        assert_eq!(groups[0], groups[1], "a pair competes");
        assert_eq!(groups[2], groups[3], "a pair competes");
        assert_ne!(groups[0], groups[2], "separate pairs do not");
    }

    /// A derived decoy has to compete with the row it was derived from, or the
    /// mass shift buys nothing: the group comes from the row, so every variant
    /// of a row shares it.
    #[test]
    fn a_mass_shift_decoy_competes_in_the_group_of_the_row_it_came_from() {
        let lib = ReferenceLibrary::from_sealed_arena(hand_assembled_arena(
            crate::models::DecoyPolicy::IfMissing,
            &two_targets(),
        ))
        .expect("an mzpaf arena carrying intensities narrows");

        let groups: Vec<GroupCode> = lib.iter().map(|q| q.handles().group).collect();
        assert_eq!(groups.len(), 6, "two rows, three variants each");
        assert!(
            groups[..3].iter().all(|g| *g == groups[0]),
            "a row's variants compete"
        );
        assert!(
            groups[3..].iter().all(|g| *g == groups[3]),
            "a row's variants compete"
        );
        assert_ne!(groups[0], groups[3], "separate rows do not");
    }

    #[test]
    fn placeholder_fragment_charges_disable_mass_shift_decoys() {
        let path = timsquery_fixture("mzspeclib_files/target_decoy_attribute_set.mzspeclib.txt");
        let library =
            ReferenceLibrary::from_file(&path, deciding_decoys(crate::models::DecoyPolicy::Force))
                .unwrap();
        assert_eq!(library.geom.variants_per_row(), 1);
        assert_eq!(library.geom.n_stored_decoys(), 0);
    }

    /// `has_decoys` reads the derived strategy and the shipped rows together:
    /// either one alone makes a library supervised.
    #[test]
    fn has_decoys_holds_for_derived_or_shipped_decoys_only() {
        use crate::models::DecoyPolicy;
        let has = |policy, rows: &[RowSpec]| {
            ReferenceLibrary::from_sealed_arena(hand_assembled_arena(policy, rows))
                .unwrap()
                .has_decoys()
        };
        assert!(has(DecoyPolicy::IfMissing, &two_targets()), "derived");
        assert!(has(DecoyPolicy::Force, &two_targets()), "derived");
        assert!(has(DecoyPolicy::IfMissing, &a_shipped_pair()), "shipped");
        assert!(has(DecoyPolicy::Never, &a_shipped_pair()), "shipped");
        assert!(!has(DecoyPolicy::Never, &two_targets()), "neither");
        // One shipped decoy is enough.
        let mut one_decoy = two_targets().to_vec();
        one_decoy.push(RowSpec::decoy("KEDITPEP"));
        assert!(has(DecoyPolicy::Never, &one_decoy));
    }

    /// The exclusion `decoy_marking` reads as "variant 0 and not a target means
    /// the library shipped it": a library never has both stored decoys and
    /// mass-shift variants, so no shipped decoy is ever also a derived one.
    ///
    /// Asserted over files rather than hand-built arenas because that is where
    /// the exclusion is actually established -- see
    /// `seal_alone_keeps_shipped_decoys_under_force` below.
    #[test]
    fn a_library_read_from_a_file_never_has_both_stored_decoys_and_derived_ones() {
        use crate::models::DecoyPolicy;

        for fixture in [
            "mzspeclib_files/target_decoy_attribute_set.mzspeclib.txt",
            "mzspeclib_files/diann_export.mzspeclib.txt",
        ] {
            for policy in [
                DecoyPolicy::IfMissing,
                DecoyPolicy::Force,
                DecoyPolicy::Never,
            ] {
                let lib = ReferenceLibrary::from_file(
                    &timsquery_fixture(fixture),
                    deciding_decoys(policy),
                )
                .unwrap_or_else(|e| panic!("{fixture} under {policy}: {e:?}"));
                if lib.geom.variants_per_row() > 1 {
                    assert_eq!(
                        lib.geom.n_stored_decoys(),
                        0,
                        "{fixture} under {policy}: derived decoys over a shipped decoy"
                    );
                }
            }
        }
    }

    /// Where the exclusion above is enforced, stated where it can fail.
    ///
    /// The sealed boundary rejects a reader that forgot to apply `Force` while
    /// its intensity sidecar was still aligned with rows.
    #[test]
    fn seal_rejects_shipped_decoys_under_force() {
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        for spec in a_shipped_pair() {
            geom.push_row(Row {
                precursor_mz: 500.0,
                charge: 2,
                frags: &[(IonAnnot::try_from("y2").unwrap(), 200.0)],
                analyte: timsquery::chemistry::analyte::Analyte::from_sequence(spec.sequence)
                    .as_input(),
                is_decoy: spec.is_decoy,
                decoy_group: spec.group.map(Into::into),
                ..Default::default()
            });
        }
        let err = geom
            .seal(crate::models::DecoyPolicy::Force)
            .expect_err("derived decoys over stored decoys are invalid");
        assert!(matches!(
            err,
            timsquery::models::TargetBuildError::Identity(
                timsquery::models::SourceIdError::ForceWithStoredDecoys { count: 1 }
            )
        ));
    }

    /// One row without recoverable residues disables sequence operations globally,
    /// including for otherwise usable targets and decoys. Exercise the public load seam.
    #[test]
    fn one_unparsable_sequence_disables_sequence_features_library_wide() {
        for sequence in ["GARBAGE!!!", "PEPTN[GNO:G59626AS]IDEK"] {
            let library = ReferenceLibrary::from_sealed_arena(hand_assembled_arena(
                crate::models::DecoyPolicy::Never,
                &[RowSpec::target("PEPTIDEK"), RowSpec::target(sequence)],
            ))
            .expect("an mzpaf arena carrying intensities narrows");

            assert!(
                !library.all_sequence_counts_enabled(),
                "one unparsable row turns the gate off for the whole library"
            );
        }
    }

    /// The ON branch, so the assertion above pins the gate's reading of the rows
    /// and not a constant the seam always writes.
    #[test]
    fn an_arena_whose_sequences_all_parse_keeps_sequence_features_on() {
        let library = ReferenceLibrary::from_sealed_arena(hand_assembled_arena(
            crate::models::DecoyPolicy::Never,
            &two_targets(),
        ))
        .expect("an mzpaf arena carrying intensities narrows");

        assert!(
            library.all_sequence_counts_enabled(),
            "every sequence parses, so the whole library keeps its features"
        );
    }

    /// Internal narrowing also resolves the plan; reader defaults cannot bypass it.
    #[test]
    fn narrowing_an_arena_already_resolves_its_scoring_plan() {
        let library = ReferenceLibrary::from_arena(hand_assembled_arena(
            crate::models::DecoyPolicy::Never,
            &[RowSpec::target("PEPTIDEK"), RowSpec::target("GARBAGE!!!")],
        ))
        .expect("an mzpaf arena carrying intensities narrows");

        assert!(
            !library.all_sequence_counts_enabled(),
            "even internal narrowing resolves coverage from stored facts"
        );
    }

    /// A library nothing can be scored against is refused at load rather than
    /// searched to zero results. The mzSpecLib specification's own small-molecule
    /// example is the shape that gets here: its peaks carry no annotations, so
    /// `UnannotatedPeaks::Skip` drops every one and the rows arrive with no
    /// fragments at all.
    ///
    /// `Skip` is stated rather than left to the default, because it is the only
    /// policy that produces this arena; see the sibling below.
    ///
    /// Distinct from the missing-sidecar rejection below, which is a library that
    /// has fragments and no intensities for them.
    #[test]
    fn a_library_with_no_annotated_fragments_is_refused() {
        let err = ReferenceLibrary::from_file(
            &timsquery_fixture("mzspeclib_files/small_molecule.mzspeclib.txt"),
            crate::models::LoadPolicy {
                decoys: crate::models::DecoyPolicy::IfMissing,
                unannotated: crate::models::UnannotatedPeaks::Skip,
                ..Default::default()
            },
        )
        .expect_err("a library with nothing to score against is not searchable");

        let TargetReadingError::UnsupportedFormat { message } = err else {
            panic!("expected an unsupported-format refusal, got {err:?}");
        };
        assert!(
            message.contains("no retained fragments"),
            "the refusal has to say what is missing: {message}"
        );
    }

    /// Opaque peaks can serve common scoring/viewing without invented chemistry.
    /// A library without suitable decoys cannot use the supervised CLI route.
    #[test]
    fn sequence_free_library_preserves_peaks_and_disables_chemistry_operations() {
        let path = timsquery_fixture("mzspeclib_files/small_molecule.mzspeclib.txt");
        let lib = ReferenceLibrary::from_file(&path, Default::default()).unwrap();
        assert_eq!(lib.geom.variants_per_row(), 1);
        assert_eq!(lib.geom.n_rows(), 1);
        assert_eq!(lib.geom.n_fragments(), 5);
        assert_eq!(lib.frag_intens.len(), 5);
        assert!(!lib.all_sequence_counts_enabled());
        assert!(!lib.scoring_plan().fragment_isotopes().enabled);
        assert_eq!(lib.scoring_plan().fragment_isotopes().usable_fragments, 0);
    }

    /// Geometry-only arenas can serve extraction, but scoring requires the
    /// reference-intensity sidecar. Reject a missing sidecar at narrowing.
    #[test]
    fn reference_library_rejects_mzpaf_without_intensities() {
        use timsquery::serde::TargetTable;

        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        geom.push_row(Row {
            precursor_mz: 900.4,
            charge: 2,
            rt: Some(timsquery::models::RtCoordinate::seconds(1.0)),
            mobility: Some(1.0),
            frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
            analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
            ..Default::default()
        });
        let geom = geom
            .seal(crate::models::DecoyPolicy::Never)
            .expect("fixture ids are usable");
        let arena = TargetTable::Mzpaf {
            geom,
            frag_intens: None,
        };
        assert!(ReferenceLibrary::try_from(arena).is_err());
    }
}
