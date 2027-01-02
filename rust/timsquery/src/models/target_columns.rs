use crate::KeyLike;
use crate::chemistry::analyte::{
    AnalyteColumns,
    AnalyteInput,
    AnalyteRef,
};
use crate::models::capabilities::{
    DecoyPolicy,
    DecoyResolution,
    DecoyResolutionReason,
    DecoyStrategy,
    MASS_SHIFT_VARIANTS,
    TargetCapabilities,
};
use crate::models::precursor_filter::{
    LibraryScope,
    PrecursorFilter,
};
use crate::models::query_handle::QueryRef;
use crate::models::source_id::{
    OwnedSourceId,
    SourceId,
    SourceIdError,
    SourceIds,
};
use crate::traits::DecoyShift;

pub use index::{
    FlatIdx,
    GroupCode,
    RowIdx,
};

/// The handles the arena hands out: two ways of addressing its memory, and one
/// way of naming a competition group.
///
/// All three are opaque: no constructor from an integer, no accessor yielding
/// one, no `Display`, no `Serialize`. So none of them can be invented by a
/// caller, confused with an id, or written to an output file -- a handle can
/// only be obtained from the arena and handed straight back to it.
///
/// Construction is `pub(super)`, i.e. this file, so the arena is the only thing
/// that mints one.
mod index {
    /// A stored row: `0..n_rows()`.
    #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
    pub struct RowIdx(u32);

    /// A scored slot after decoy expansion: `0..expanded_len()`. Distinct from
    /// [`RowIdx`] because `variants_per_row` slots map onto one row, so using
    /// one where the other is meant reads a real but wrong row -- in range, no
    /// panic, plausible data. The type is what stops that.
    #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
    pub struct FlatIdx(u32);

    /// Which competition group a row belongs to, as a handle rather than a
    /// value. Rows that compete share one, and that is all a consumer needs:
    /// grouping sorts by it and compares it, and never reads it. Opaque for the
    /// same reason as the indices above -- a handle that could be printed would
    /// end up in an output file as though it meant something.
    ///
    /// `Ord` because grouping works by sorting competitors adjacent; any total
    /// order does, since only equality carries meaning.
    #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
    pub struct GroupCode(u32);

    impl RowIdx {
        pub(super) fn new(row: u32) -> Self {
            Self(row)
        }

        pub(super) fn get(self) -> usize {
            self.0 as usize
        }
    }

    impl GroupCode {
        pub(super) fn new(code: u32) -> Self {
            Self(code)
        }

        pub(super) fn get(self) -> usize {
            self.0 as usize
        }
    }

    impl FlatIdx {
        pub(super) fn new(flat: u32) -> Self {
            Self(flat)
        }

        pub(super) fn get(self) -> usize {
            self.0 as usize
        }
    }

    /// `u32::MAX`, not 0, because 0 is a valid slot in every non-empty arena: a
    /// placeholder that leaked would read slot 0 and look right, where `u32::MAX`
    /// panics on access. A defaulted group likewise competes with the other
    /// placeholders and with nothing real, rather than folding into the arena's
    /// first group.
    ///
    /// These exist for exactly one caller: `Identity::sample_default()`, which
    /// `#[derive(ScoreBlock)]` deliberately leaves un-gated so other crates'
    /// tests can build a fixture. Nothing in production defaults a handle.
    impl Default for FlatIdx {
        fn default() -> Self {
            Self(u32::MAX)
        }
    }

    impl Default for GroupCode {
        fn default() -> Self {
            Self(u32::MAX)
        }
    }
}

/// Handles for tests in downstream crates, which score against a real arena in
/// production but assemble results directly in tests.
///
/// Feature-gated, and the feature is only ever enabled by a `dev-dependency`,
/// so "only the arena mints a handle" still holds in every shipped build. The
/// values are dense from 0 because the callers need them *distinct* (a sort key,
/// a competition group) and never resolve them against an arena.
#[cfg(feature = "test-support")]
pub mod test_handles {
    use super::index::{
        FlatIdx,
        GroupCode,
    };

    pub fn slot(i: u32) -> FlatIdx {
        FlatIdx::new(i)
    }

    pub fn group(i: u32) -> GroupCode {
        GroupCode::new(i)
    }
}

/// Interned declared groups. Codes below `singleton_limit` identify ungrouped
/// rows directly; larger codes index `labels` after subtracting that limit.
#[derive(Debug, Clone)]
pub struct DecoyGroups {
    codes: Vec<GroupCode>,
    labels: SourceIds,
    singleton_limit: usize,
}

/// One row's worth of input to [`TargetColumnsBuilder::push_row`].
///
/// Carries the row's `id`, so a row cannot be stored apart from the name its
/// file gave it. `Default` covers the optional half, so a caller names only
/// what it has:
///
/// ```ignore
/// geom.push_row(Row {
///     precursor_mz: 900.4,
///     charge: 2,
///     rt: Some(crate::models::RtCoordinate::seconds(1.0)),
///     mobility: Some(0.8),
///     frags: &frags,
///     analyte: Default::default(),
///     ..Default::default()
/// });
/// ```
#[derive(Debug, Clone)]
pub struct Row<'a, L: KeyLike> {
    pub precursor_mz: f64,
    pub charge: u8,
    pub rt: Option<crate::models::RtCoordinate<'a>>,
    pub mobility: Option<f32>,
    /// The q-value a merge of several runs gave this entry.
    pub experiment_qvalue: Option<f32>,
    pub frags: &'a [(L, f64)],
    pub analyte: AnalyteInput<'a>,
    pub entry_name: Option<&'a str>,
    /// A decoy the library shipped, as opposed to one the arena derives.
    pub is_decoy: bool,
    /// What the source file called this row, in the shape it used. `None` for a
    /// format that names nothing; [`TargetColumnsBuilder::seal`] mints ids only when
    /// *every* row arrived `None`.
    pub id: Option<OwnedSourceId>,
    /// Which competition group the file put this row in. Rows sharing one
    /// compete, so a shipped decoy has to name the same group as its target --
    /// which means both halves have to be named in one namespace, and a reader
    /// that has only the decoy's side of the pair has to name the target's group
    /// on the target's row too.
    ///
    /// `None` means "the file did not say", and a row the file did not place
    /// competes alone. [`TargetColumnsBuilder::seal`] stores nothing at all when that
    /// is true of every row, and when the groups it did get are all singletons
    /// -- both cases are what deriving the group from the row already does.
    ///
    /// mzSpecLib's `related spectrum keys` and msspeculator's `decoy_group`
    /// declare competition groups. A DIA-NN/Spectronaut/Skyline
    /// `transition_group_id` names the row it is on, not a partner.
    pub decoy_group: Option<OwnedSourceId>,
}

impl<L: KeyLike> Default for Row<'_, L> {
    fn default() -> Self {
        Self {
            precursor_mz: 0.0,
            charge: 0,
            rt: None,
            mobility: None,
            experiment_qvalue: None,
            frags: &[],
            analyte: AnalyteInput::default(),
            entry_name: None,
            is_decoy: false,
            id: None,
            decoy_group: None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum TargetBuildError {
    #[error(transparent)]
    Identity(#[from] SourceIdError),
    #[error("invalid analyte: {message}")]
    InvalidAnalyte { message: String },
    #[error("invalid library RT: {message}")]
    InvalidRt { message: String },
    #[error("duplicate mzSpecLib spectrum key {key}")]
    DuplicateSpectrumKey { key: u32 },
}

#[derive(Debug, Clone)]
pub struct TargetColumns<L: KeyLike> {
    pub(crate) caps: TargetCapabilities,
    decoy_resolution: Option<DecoyResolution>,
    /// The precursor filter rows were pushed through, how many it rejected,
    /// and the RT extent of every row seen. The filter is set by
    /// [`TargetColumnsBuilder::with_precursor_filter`]; rejected rows are
    /// counted by [`TargetColumnsBuilder::admits_precursor`]. The RT extent
    /// covers every row it decided on (or [`TargetColumnsBuilder::saw_row_rt`]
    /// recorded), plus every row pushed, so an arena built without either
    /// still spans its own rows.
    pub(crate) scope: LibraryScope,
    // per-target scalars, len = n_rows; addressed by `RowIdx`, never by a
    // caller-supplied id (those live in `source_ids`)
    pub(crate) precursor_mz: Vec<f64>,
    pub(crate) charge: Vec<u8>,
    pub(crate) rt_values: Vec<f32>,
    pub(crate) rt_axis: crate::models::RtAxis,
    pub(crate) rt_error: Option<String>,
    /// NaN without one: half the size of an `Option`. Read it through
    /// [`Self::mobility`].
    pub(crate) mobility: Vec<f32>,
    /// NaN without one. Read it through [`Self::experiment_qvalue`].
    pub(crate) experiment_qvalues: Vec<f32>,
    // per-row decoy flag (len = n_rows)
    pub(crate) is_decoy: Vec<bool>,
    /// Each row's id as pushed. Parallel to the row columns, so a shard merge
    /// cannot separate a row from its name. Drained by [`Self::seal`].
    pub(crate) pending_ids: Vec<Option<OwnedSourceId>>,
    /// Each row's declared competition group as pushed, `None` where the file
    /// declared none. Drained by [`Self::seal`], which is where the interned
    /// [`DecoyGroups`] is built or dropped.
    pub(crate) pending_groups: Vec<Option<OwnedSourceId>>,
    /// Built at [`Self::seal`], minted there for formats that carry no ids, so
    /// a sealed arena always has one per row.
    pub(crate) source_ids: SourceIds,
    /// Each row's stable key: what joins a row across runs searched against
    /// the same library. See [`Self::entry_key`].
    entry_keys: EntryKeys,
    /// The competition groups the input declared: a code per row, plus one
    /// label per declared group. Ungrouped rows use their row code and library id.
    ///
    /// `None` when every group is a singleton. A row then competes only with
    /// its own decoy variants, so both code and label are derived from the row.
    pub(crate) decoy_groups: Option<DecoyGroups>,
    // CSR prefix offsets (n+1)
    pub(crate) frag_off: Vec<u32>,
    // fragment arenas (len = total fragments)
    pub(crate) frag_labels: Vec<L>,
    pub(crate) frag_mzs: Vec<f64>,
    pub(crate) analytes: AnalyteColumns,
    pub(crate) entry_names: Vec<Option<String>>,
}

/// The only mutable construction state for a [`TargetColumns`] arena.
///
/// Keeping this distinct from the sealed arena makes ids, competition groups,
/// and the decoy strategy mandatory before query methods become available.
/// Consuming [`Self::seal`] is the sole public transition into a scorable arena.
#[derive(Debug, Clone)]
pub struct TargetColumnsBuilder<L: KeyLike> {
    pub(crate) inner: TargetColumns<L>,
}

/// Where a sealed arena's entry keys come from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum KeySource {
    /// mzSpecLib `<Spectrum=N>` keys, unique within the file; `count` is the
    /// number of spectra in the file, including rows the load dropped.
    SpectrumKeys { count: u64 },
    /// Row positions in the sealed arena, for formats without a stable key:
    /// stable for the same file read under the same load policy.
    Ordinals,
}

#[derive(Debug, Clone)]
enum EntryKeys {
    Ordinals,
    /// Parallel to the rows.
    SpectrumKeys {
        keys: Vec<u32>,
        source_count: u64,
    },
}

impl<L: KeyLike> TargetColumnsBuilder<L> {
    pub fn with_capabilities(caps: TargetCapabilities) -> Self {
        Self {
            inner: TargetColumns::empty(caps),
        }
    }

    /// Push rows through `filter`: a reader asks [`Self::admits_precursor`]
    /// before it pushes a row or any of the row's sidecar values. A source
    /// that applied the filter upstream (a prediction cut to the range) only
    /// records it here.
    pub fn with_precursor_filter(self, filter: PrecursorFilter) -> Self {
        self.with_scope(LibraryScope::new(filter))
    }

    /// Take over `scope`, which a reader already decided its rows with
    /// ([`LibraryScope::admits_precursor`]) before it built any: every row
    /// pushed from here on was admitted by it.
    ///
    /// # Panics
    /// When rows were already pushed: they would have bypassed the filter.
    pub fn with_scope(mut self, scope: LibraryScope) -> Self {
        assert_eq!(self.inner.n_rows(), 0, "set the scope before any row");
        assert_eq!(self.inner.scope, LibraryScope::default());
        self.inner.scope = scope;
        self
    }

    /// Start the library RT extent at `range`: what a file records for the
    /// full library it was filtered from, so the arena spans that library
    /// rather than the rows the file kept.
    pub fn with_recorded_rt_range(mut self, range: (f32, f32)) -> Self {
        self.inner.scope.cover_rt_range(range);
        self
    }

    /// Widen the library RT extent by a row a source already filtered
    /// upstream (a prediction made inside the range), before anything else,
    /// such as the decoy policy, decides on the row. Rows the source dropped
    /// never arrive, so they are not covered. A reader that filters calls
    /// [`Self::admits_precursor`], which does this for every row it decides on.
    pub fn saw_row_rt(&mut self, rt: f32) {
        self.inner.scope.cover_rt(rt);
    }

    /// [`LibraryScope::admits_precursor`] on this arena's scope.
    pub fn admits_precursor(
        &mut self,
        precursor_mz: f64,
        rt: Option<crate::models::RtCoordinate<'_>>,
    ) -> bool {
        self.inner.scope.admits_precursor(precursor_mz, rt)
    }

    pub fn push_row(&mut self, row: Row<'_, L>) {
        self.inner.push_row(row);
    }

    pub fn n_rows(&self) -> usize {
        self.inner.n_rows()
    }

    pub fn n_fragments(&self) -> usize {
        self.inner.n_fragments()
    }

    /// Key the rows by the mzSpecLib `<Spectrum=N>` keys they were read under,
    /// one per pushed row; `source_count` counts every spectrum in the file,
    /// kept or not.
    ///
    /// # Errors
    /// [`TargetBuildError::DuplicateSpectrumKey`] when two rows share a key.
    ///
    /// # Panics
    /// When `keys` is not parallel to the rows, or exceeds `source_count`.
    pub(crate) fn set_spectrum_keys(
        &mut self,
        keys: Vec<u32>,
        source_count: u64,
    ) -> Result<(), TargetBuildError> {
        assert_eq!(keys.len(), self.n_rows());
        assert!(u64::try_from(keys.len()).expect("a row count fits u64") <= source_count);
        assert!(matches!(self.inner.entry_keys, EntryKeys::Ordinals));
        let mut sorted = keys.clone();
        sorted.sort_unstable();
        if let Some(pair) = sorted.windows(2).find(|pair| pair[0] == pair[1]) {
            return Err(TargetBuildError::DuplicateSpectrumKey { key: pair[0] });
        }
        self.inner.entry_keys = EntryKeys::SpectrumKeys { keys, source_count };
        Ok(())
    }

    pub fn seal(self, decoys: DecoyPolicy) -> Result<TargetColumns<L>, TargetBuildError>
    where
        L: DecoyShift,
    {
        self.inner.seal(decoys)
    }
}

impl<L: KeyLike> TargetColumns<L> {
    fn empty(caps: TargetCapabilities) -> Self {
        Self {
            caps,
            decoy_resolution: None,
            scope: LibraryScope::default(),
            precursor_mz: Vec::new(),
            charge: Vec::new(),
            rt_values: Vec::new(),
            rt_axis: crate::models::RtAxis::Absent,
            rt_error: None,
            mobility: Vec::new(),
            experiment_qvalues: Vec::new(),
            is_decoy: Vec::new(),
            pending_ids: Vec::new(),
            pending_groups: Vec::new(),
            source_ids: SourceIds::default(),
            entry_keys: EntryKeys::Ordinals,
            decoy_groups: None,
            frag_off: vec![0],
            analytes: AnalyteColumns::default(),
            entry_names: Vec::new(),
            frag_labels: Vec::new(),
            frag_mzs: Vec::new(),
        }
    }

    /// Append a row, owning its metadata and interning modification definitions.
    #[allow(clippy::too_many_arguments)]
    fn push_row(&mut self, row: Row<'_, L>) {
        let Row {
            precursor_mz,
            charge,
            rt,
            mobility,
            experiment_qvalue,
            frags,
            analyte,
            entry_name,
            is_decoy,
            id,
            decoy_group,
        } = row;
        self.precursor_mz.push(precursor_mz);
        self.charge.push(charge);
        let axis = rt.map_or(&crate::models::RtAxis::Absent, |r| r.axis);
        if self.rt_values.is_empty() {
            self.rt_axis = axis.clone();
        } else if &self.rt_axis != axis {
            self.rt_error = Some("mixed RT availability or incompatible axes; every retained entry must have RT on one axis, or none may have RT".into());
        }
        if rt.is_some_and(|r| !r.value.0.is_finite() || *r.axis == crate::models::RtAxis::Absent) {
            self.rt_error = Some("present RT must be finite and have a non-absent axis".into());
        }
        if let Some(rt) = rt {
            self.scope.cover_rt(rt.value.0);
        }
        self.rt_values.push(rt.map_or(0.0, |r| r.value.0));
        self.mobility.push(
            mobility
                .and_then(crate::models::target::measured_mobility)
                .unwrap_or(f32::NAN),
        );
        self.experiment_qvalues
            .push(experiment_qvalue.unwrap_or(f32::NAN));
        self.pending_ids.push(id);
        self.pending_groups.push(decoy_group);
        for (lab, mz) in frags {
            self.frag_labels.push(lab.clone());
            self.frag_mzs.push(*mz);
        }
        // CSR offsets are u32 (documented ~40x headroom over real arena sizes).
        // If a monster library ever exceeds that, fail loud instead of wrapping
        // an offset and silently corrupting every range past the overflow.
        self.frag_off.push(
            u32::try_from(self.frag_labels.len()).expect("fragment arena exceeds u32 offset range"),
        );
        self.analytes.push(analyte);
        self.entry_names.push(entry_name.map(str::to_owned));
        self.is_decoy.push(is_decoy);
    }

    /// Append one target (defaults `is_decoy = false`).
    /// Number of *physical stored rows*, i.e. how many analytes are held in
    /// memory before decoy expansion. Under `MassShift` every row is a target;
    /// under `Stored` the count includes any decoy rows the file shipped.
    /// This is the base for `expanded_len` (the logical, iterator-length count).
    pub fn n_rows(&self) -> usize {
        self.charge.len()
    }

    /// Build a sidecar addressed by this arena's stored-row handles.
    pub fn map_rows<T>(&self, f: impl FnMut(RowIdx) -> T) -> RowValues<T> {
        RowValues(self.rows().map(f).collect())
    }

    /// The rows of this arena, in storage order.
    pub fn rows(&self) -> impl Iterator<Item = RowIdx> + use<L> {
        (0..self.n_rows() as u32).map(RowIdx::new)
    }

    /// Intern the competition groups the rows declared, or store nothing.
    ///
    /// Rows sharing a group compete, so unlike source ids these are expected to
    /// repeat -- hence a code per row against a deduplicated label set rather
    /// than a label per row.
    ///
    /// Nothing is stored in the two cases where the stored column would say no
    /// more than deriving the group from the row already does: no row declared
    /// one, or every group turned out to be a singleton. A reader can therefore
    /// name a group on every row it pushes without making a library that
    /// contains no pairs pay for a label column.
    ///
    /// A row that declared nothing while others did keeps its own id as its
    /// group, so it competes alone -- the group column has to cover every row
    /// once it exists, since a code indexes it directly.
    ///
    /// Refuses a group that declares two targets at one charge, which is a
    /// group the arena cannot compete: one result survives per group and
    /// charge, so the second target would be dropped. The check belongs here
    /// rather than in each reader because the arena is what holds `is_decoy`
    /// and `charge` beside the labels, so this is the one place that can answer
    /// it for every format at once. It rides the interning loop: one extra hash
    /// probe per target row, and a map bounded by the `(group, charge)` pairs
    /// that carry one.
    fn build_decoy_groups(&mut self) -> Result<(), SourceIdError> {
        let n = self.n_rows();
        debug_assert_eq!(self.pending_groups.len(), n, "a group slot per row");
        if self.pending_groups.iter().all(Option::is_none) {
            self.pending_groups.clear();
            self.pending_groups.shrink_to_fit();
            return Ok(());
        }

        let mut seen: std::collections::HashMap<OwnedSourceId, GroupCode> =
            std::collections::HashMap::new();
        let mut labels: Vec<OwnedSourceId> = Vec::new();
        let mut codes = Vec::with_capacity(n);
        // The target already claiming each `(group, charge)`, so a second one
        // can name the row it collides with.
        let mut claimed: std::collections::HashMap<(GroupCode, u8), usize> =
            std::collections::HashMap::new();
        for (row, group) in self.pending_groups.drain(..).enumerate() {
            let Some(group) = group else {
                codes.push(GroupCode::new(row as u32));
                continue;
            };
            let code = *seen.entry(group.clone()).or_insert_with(|| {
                labels.push(group);
                GroupCode::new(
                    u32::try_from(n + labels.len() - 1).expect("decoy group codes exceed u32"),
                )
            });
            if !self.is_decoy[row] {
                let charge = self.charge[row];
                match claimed.entry((code, charge)) {
                    std::collections::hash_map::Entry::Occupied(first) => {
                        return Err(SourceIdError::GroupHasTwoTargets {
                            group: labels[code.get() - n].to_string(),
                            first_row: *first.get(),
                            row,
                            charge,
                        });
                    }
                    std::collections::hash_map::Entry::Vacant(slot) => {
                        slot.insert(row);
                    }
                }
            }
            codes.push(code);
        }
        self.pending_groups.shrink_to_fit();

        if seen.len() + codes.iter().filter(|code| code.get() < n).count() == n {
            // Every row alone in its own group, which is what `decoy_group_code`
            // derives for a groupless arena.
            return Ok(());
        }

        let n_labels = labels.len();
        self.decoy_groups = Some(DecoyGroups {
            codes,
            labels: SourceIds::owned(labels, n_labels)?,
            singleton_limit: n,
        });
        Ok(())
    }

    /// Which competition group this row is in, as an opaque handle. Rows that
    /// compete share one; nothing else about it is meaningful.
    ///
    /// Derived from the row when the input declared no groups -- a row then
    /// competes only with its own decoy variants, so it is its own group and
    /// there is nothing to store.
    pub fn decoy_group_code(&self, tgt: RowIdx) -> GroupCode {
        match &self.decoy_groups {
            Some(g) => g.codes[tgt.get()],
            None => GroupCode::new(tgt.get() as u32),
        }
    }

    /// The group's id, for output. Resolved here rather than carried alongside
    /// every result, which is the whole point of the code above.
    pub fn decoy_group(&self, tgt: RowIdx) -> SourceId<'_> {
        match &self.decoy_groups {
            Some(g) if g.codes[tgt.get()].get() >= g.singleton_limit => g
                .labels
                .get(g.codes[tgt.get()].get() - g.singleton_limit)
                .expect("every declared code indexes a label"),
            None => self.library_id(tgt),
            Some(_) => self.library_id(tgt),
        }
    }

    /// Row `tgt`'s stable key: its mzSpecLib spectrum key, or its position in
    /// this arena for a format without one ([`KeySource`]).
    pub fn entry_key(&self, tgt: RowIdx) -> u64 {
        assert!(
            tgt.get() < self.n_rows(),
            "row={} rows={}",
            tgt.get(),
            self.n_rows()
        );
        match &self.entry_keys {
            EntryKeys::Ordinals => u64::try_from(tgt.get()).expect("a row index fits u64"),
            EntryKeys::SpectrumKeys {
                keys,
                source_count: _,
            } => u64::from(keys[tgt.get()]),
        }
    }

    /// What [`Self::entry_key`] is drawn from.
    pub fn key_source(&self) -> KeySource {
        match &self.entry_keys {
            EntryKeys::Ordinals => KeySource::Ordinals,
            EntryKeys::SpectrumKeys {
                keys: _,
                source_count,
            } => KeySource::SpectrumKeys {
                count: *source_count,
            },
        }
    }

    /// What the library calls row `tgt`; [`TargetColumnsBuilder::seal`] mints an
    /// id for formats that carry none. A result is named by
    /// [`Target::output_id`](crate::traits::Target::output_id), which also tells a row's decoys apart.
    pub fn library_id(&self, tgt: RowIdx) -> SourceId<'_> {
        self.source_ids
            .get(tgt.get())
            .expect("sealed targets have source ids; seal() mints any that are missing")
    }

    pub fn charge(&self, tgt: RowIdx) -> u8 {
        self.charge[tgt.get()]
    }

    pub fn precursor_mz(&self, tgt: RowIdx) -> f64 {
        self.precursor_mz[tgt.get()]
    }

    pub fn rt_axis(&self) -> &crate::models::RtAxis {
        &self.rt_axis
    }

    pub fn rt(&self, tgt: RowIdx) -> Option<crate::models::RtCoordinate<'_>> {
        (self.rt_axis != crate::models::RtAxis::Absent).then(|| crate::models::RtCoordinate {
            value: rt_calibration::LibraryRT(self.rt_values[tgt.get()]),
            axis: &self.rt_axis,
        })
    }

    pub fn library_rt(&self, tgt: RowIdx) -> Option<rt_calibration::LibraryRT<f32>> {
        self.rt(tgt).map(|r| r.value)
    }

    /// Whether any row has a mobility.
    pub fn has_mobility(&self) -> bool {
        self.mobility.iter().any(|ook0| !ook0.is_nan())
    }

    pub fn mobility(&self, tgt: RowIdx) -> Option<f32> {
        let ook0 = self.mobility[tgt.get()];
        (!ook0.is_nan()).then_some(ook0)
    }

    /// The q-value a merge of several runs gave the entry, in a library that
    /// carries them.
    pub fn experiment_qvalue(&self, tgt: RowIdx) -> Option<f32> {
        let qvalue = self.experiment_qvalues[tgt.get()];
        (!qvalue.is_nan()).then_some(qvalue)
    }

    pub fn is_decoy(&self, tgt: RowIdx) -> bool {
        self.is_decoy[tgt.get()]
    }

    /// This row's fragment labels and m/z values, positionally paired.
    pub fn frag_labels(&self, tgt: RowIdx) -> &[L] {
        &self.frag_labels[self.frag_range(tgt)]
    }

    pub fn frag_mzs(&self, tgt: RowIdx) -> &[f64] {
        &self.frag_mzs[self.frag_range(tgt)]
    }

    /// Independent borrowed analyte facts for this row.
    pub fn analyte(&self, row: RowIdx) -> AnalyteRef<'_> {
        self.analytes.get(row.get())
    }

    pub fn entry_name(&self, row: RowIdx) -> Option<&str> {
        self.entry_names[row.get()].as_deref()
    }

    pub fn n_fragments(&self) -> usize {
        self.frag_labels.len()
    }

    /// Rows the input itself marked as decoys, as opposed to variants this
    /// arena would generate.
    pub fn n_stored_decoys(&self) -> usize {
        self.is_decoy.iter().filter(|&&d| d).count()
    }

    pub fn frag_range(&self, tgt: RowIdx) -> std::ops::Range<usize> {
        let tgt = tgt.get();
        self.frag_off[tgt] as usize..self.frag_off[tgt + 1] as usize
    }

    fn seal(mut self, decoys: DecoyPolicy) -> Result<Self, TargetBuildError>
    where
        L: DecoyShift,
    {
        if let Some(message) = self.rt_error.take() {
            return Err(TargetBuildError::InvalidRt { message });
        }
        // Rows read without RT are banded by observed RT, so an extent taken
        // from dropped rows or a recorded range would describe no row here.
        if self.rt_axis == crate::models::RtAxis::Absent {
            self.scope.library_rt_range = None;
        }
        assert_eq!(self.analytes.len(), self.n_rows());
        assert_eq!(self.entry_names.len(), self.n_rows());
        if let EntryKeys::SpectrumKeys {
            keys,
            source_count: _,
        } = &self.entry_keys
        {
            assert_eq!(keys.len(), self.n_rows());
        }
        self.analytes
            .validate()
            .map_err(|message| TargetBuildError::InvalidAnalyte { message })?;
        let stored_decoys = self.is_decoy.iter().filter(|&&is_decoy| is_decoy).count();
        if decoys == DecoyPolicy::Force && stored_decoys > 0 {
            return Err(SourceIdError::ForceWithStoredDecoys {
                count: stored_decoys,
            }
            .into());
        }
        self.shrink();
        // Groups first. Ungrouped rows retain their row code and use their
        // library id once source ids have been built.
        self.build_decoy_groups()?;
        self.build_source_ids()?;
        let ships_decoys = self.is_decoy.iter().any(|&d| d);
        let resolution = DecoyResolution::resolve(
            decoys,
            stored_decoys,
            self.frag_labels
                .iter()
                .all(|label| label.supports_decoy_shift()),
        );
        if resolution.reason == DecoyResolutionReason::MissingFragmentChemistry {
            tracing::info!(
                "Mass-shift decoy generation disabled library-wide: missing fragment chemistry; using retained rows only"
            );
        }
        match resolution.strategy {
            DecoyStrategy::Stored => {}
            DecoyStrategy::MassShift { offset: _ } => self.source_ids.leave_room_for_decoys()?,
        }
        self.caps.decoys = resolution.strategy;
        self.decoy_resolution = Some(resolution);
        // Nothing to build when no groups were declared: a row is then its own
        // group, which `decoy_group_code` derives. Only the case that actually
        // loses information is worth a word.
        if ships_decoys && self.decoy_groups.is_none() {
            tracing::warn!(
                "library ships its own decoys but declares no competition groups, so each \
                 stored decoy competes alone rather than against its target"
            );
        }
        if ships_decoys && decoys == DecoyPolicy::IfMissing {
            tracing::info!(
                "library ships {} of its own decoys, so none are derived",
                self.n_stored_decoys(),
            );
        }
        Ok(self)
    }

    /// The decision made during sealing, including why generation was disabled.
    pub fn decoy_resolution(&self) -> &DecoyResolution {
        self.decoy_resolution
            .as_ref()
            .expect("sealed arenas have a decoy resolution")
    }

    pub fn capabilities(&self) -> &TargetCapabilities {
        &self.caps
    }

    /// The precursor filter the rows were read through, how many rows it
    /// dropped, and the RT extent of the library they were read from.
    /// [`PrecursorFilter::Unrestricted`] with zero dropped for a load that set
    /// no filter.
    pub fn scope(&self) -> LibraryScope {
        self.scope
    }

    fn build_source_ids(&mut self) -> Result<(), SourceIdError> {
        let n = self.n_rows();
        debug_assert_eq!(self.pending_ids.len(), n, "an id per row, or none");
        let named = self.pending_ids.iter().filter(|id| id.is_some()).count();
        self.source_ids = if named == n {
            SourceIds::owned(self.pending_ids.drain(..).map(Option::unwrap).collect(), n)?
        } else {
            if named > 0 {
                // A library names all its rows or none. One blank cell costs the
                // whole library its names, so say which row did it -- minting
                // overwrites every id, leaving nothing to trace it from.
                let row = self
                    .pending_ids
                    .iter()
                    .position(Option::is_none)
                    .expect("named < n, so some row is unnamed");
                tracing::warn!(
                    "{named} of {n} rows carry an id and {} do not, so the whole library falls \
                     back to minted ids: results will be keyed by row number instead of the \
                     names the file gave. First unnamed row is {row}.",
                    n - named,
                );
            } else {
                tracing::warn!(
                    "input carries no per-target id; minting {n} self-incremental ids (0..{n}). \
                     Result ids are ours, not the input file's."
                );
            }
            self.pending_ids.clear();
            SourceIds::minted(n)
        };
        self.pending_ids.shrink_to_fit();
        Ok(())
    }

    fn shrink(&mut self) {
        self.precursor_mz.shrink_to_fit();
        self.charge.shrink_to_fit();
        self.rt_values.shrink_to_fit();
        self.mobility.shrink_to_fit();
        self.experiment_qvalues.shrink_to_fit();
        self.is_decoy.shrink_to_fit();
        self.frag_off.shrink_to_fit();
        self.frag_labels.shrink_to_fit();
        self.frag_mzs.shrink_to_fit();
        self.analytes.finish();
        self.entry_names.shrink_to_fit();
    }
}

/// Decoys as an index transform: the arena stores only targets (under
/// `MassShift`), and expanded/flat indices fan each row out into its
/// target + decoy variants. Bounded on `DecoyShift` so `item_at` can hand out a
/// `QueryRef` (the flyweight that computes decoy geometry on the fly).
impl<L: KeyLike + DecoyShift> TargetColumns<L> {
    /// Variants each stored row expands into, from the decoy strategy alone:
    /// `MassShift` adds the ± pair (see [`MASS_SHIFT_VARIANTS`]); `Stored` is
    /// 1:1.
    ///
    /// Both values fit the `u8` that [`Self::split_flat`] casts a variant index
    /// to.
    pub fn variants_per_row(&self) -> usize {
        match self.caps.decoys {
            DecoyStrategy::MassShift { .. } => MASS_SHIFT_VARIANTS,
            DecoyStrategy::Stored => 1,
        }
    }

    /// Logical count after decoy expansion: the flat iterator length, i.e. how
    /// many analytes are *scored* (`n_rows` * `variants_per_row`). Distinct from
    /// `n_rows`, which is the physical in-memory row count.
    pub fn expanded_len(&self) -> usize {
        self.n_rows() * self.variants_per_row()
    }

    /// Every scored slot, in flat order.
    pub fn flats(&self) -> impl Iterator<Item = FlatIdx> + use<L> {
        (0..self.expanded_len() as u32).map(FlatIdx::new)
    }

    /// The scored slots in batches of at most `n`. The arena owns the split,
    /// so a caller batches work by stating a size rather than by computing
    /// positions -- no integer names a slot outside this crate.
    pub fn chunks(&self, n: usize) -> impl Iterator<Item = Vec<FlatIdx>> + use<L> {
        assert!(n > 0, "chunk size must be non-zero");
        let len = self.expanded_len();
        (0..len).step_by(n).map(move |start| {
            (start as u32..(start + n).min(len) as u32)
                .map(FlatIdx::new)
                .collect()
        })
    }

    /// Decompose a scored slot into its stored row and decoy variant. The
    /// single authority for the decoy index-transform encoding, and the only
    /// route from a [`FlatIdx`] to a [`RowIdx`] -- which is what keeps the two
    /// index spaces from being used interchangeably.
    pub fn split_flat(&self, flat: FlatIdx) -> (RowIdx, u8) {
        let vpr = self.variants_per_row();
        let flat = flat.get();
        let row = u32::try_from(flat / vpr).expect("row index exceeds u32::MAX");
        (RowIdx::new(row), (flat % vpr) as u8)
    }

    /// The stored row a scored slot is, or is derived from.
    pub fn row_of(&self, flat: FlatIdx) -> RowIdx {
        self.split_flat(flat).0
    }

    /// The inverse of [`Self::split_flat`]: name one of a row's scored slots.
    ///
    /// Both directions live here so the encoding has one owner. This is also the
    /// only way to pair a row with a variant, and it checks the pairing -- a
    /// caller that could build the pair itself could name a variant the library
    /// does not expand into, which would read a real but wrong slot.
    pub fn flat_for(&self, row: RowIdx, variant: u8) -> FlatIdx {
        let vpr = self.variants_per_row();
        assert!(
            (variant as usize) < vpr,
            "variant {variant} does not exist in a library with {vpr} variants per row"
        );
        assert!(row.get() < self.n_rows(), "row is out of range");
        FlatIdx::new((row.get() * vpr + variant as usize) as u32)
    }

    /// Scored slot -> `(row, variant)` flyweight.
    pub fn item_at(&self, flat: FlatIdx) -> QueryRef<'_, L> {
        QueryRef::new(self, flat)
    }

    /// A slot is a target iff its stored row is a target AND it is the
    /// variant-0 (unshifted) slot.
    pub fn is_target(&self, flat: FlatIdx) -> bool {
        let (row, variant) = self.split_flat(flat);
        self.is_target_slot(row, variant)
    }

    /// [`Self::is_target`] for a caller that already holds the pair.
    ///
    /// The flyweights split their [`FlatIdx`] once and keep `(row, variant)`, so
    /// asking them to rebuild a flat index to get this answer would undo that.
    /// Both halves are needed: a stored decoy sits in the variant-0 slot exactly
    /// as a target does, and a mass-shift variant hangs off a row that is itself
    /// a target.
    pub fn is_target_slot(&self, row: RowIdx, variant: u8) -> bool {
        !self.is_decoy[row.get()] && variant == 0
    }
}

/// Dense sidecar for stored rows. Use only with handles from its owning arena.
#[derive(Clone)]
pub struct RowValues<T>(Vec<T>);

impl<T> std::ops::Index<RowIdx> for RowValues<T> {
    type Output = T;

    fn index(&self, row: RowIdx) -> &T {
        &self.0[row.get()]
    }
}

impl<T> std::fmt::Debug for RowValues<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RowValues")
            .field("len", &self.0.len())
            .finish_non_exhaustive()
    }
}

impl alloc_track::HeapSize for DecoyGroups {
    fn heap_bytes(&self) -> usize {
        let Self {
            codes,
            labels,
            singleton_limit: _,
        } = self;
        alloc_track::flat_vec_bytes(codes) + labels.heap_bytes()
    }
}

impl alloc_track::HeapSize for EntryKeys {
    fn heap_bytes(&self) -> usize {
        match self {
            Self::Ordinals => 0,
            Self::SpectrumKeys {
                keys,
                source_count: _,
            } => alloc_track::flat_vec_bytes(keys),
        }
    }
}

/// `L: Copy` keeps fragment labels plain values, so their buffer is counted
/// without a walk.
impl<L: KeyLike + Copy> alloc_track::HeapSize for TargetColumns<L> {
    fn heap_bytes(&self) -> usize {
        use alloc_track::flat_vec_bytes;
        let Self {
            caps: _,
            decoy_resolution: _,
            scope: _,
            precursor_mz,
            charge,
            rt_values,
            // A short scale label at most.
            rt_axis: _,
            rt_error,
            mobility,
            experiment_qvalues,
            is_decoy,
            pending_ids,
            pending_groups,
            source_ids,
            entry_keys,
            decoy_groups,
            frag_off,
            frag_labels,
            frag_mzs,
            analytes,
            entry_names,
        } = self;
        let rows = flat_vec_bytes(precursor_mz)
            + flat_vec_bytes(charge)
            + flat_vec_bytes(rt_values)
            + flat_vec_bytes(mobility)
            + flat_vec_bytes(experiment_qvalues)
            + flat_vec_bytes(is_decoy);
        let ids = pending_ids.heap_bytes()
            + pending_groups.heap_bytes()
            + source_ids.heap_bytes()
            + decoy_groups.heap_bytes()
            + entry_names.heap_bytes()
            + entry_keys.heap_bytes();
        let fragments =
            flat_vec_bytes(frag_off) + flat_vec_bytes(frag_labels) + flat_vec_bytes(frag_mzs);
        rows + ids + fragments + analytes.heap_bytes() + rt_error.heap_bytes()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::IonAnnot;

    /// One row of a test arena in the terms the group checks read it: which
    /// group it declares, whether the library shipped it as a decoy, and its
    /// charge.
    ///
    /// Written as `Spec::target(..)` / `Spec::decoy(..)` so the decoy side of a
    /// fixture is legible at the call site rather than a positional `true`.
    #[derive(Clone, Copy)]
    struct Spec {
        group: Option<&'static str>,
        is_decoy: bool,
        charge: u8,
    }

    impl Spec {
        fn target(group: &'static str) -> Self {
            Self {
                group: Some(group),
                is_decoy: false,
                charge: 2,
            }
        }

        fn decoy(group: &'static str) -> Self {
            Self {
                is_decoy: true,
                ..Self::target(group)
            }
        }

        /// A row the file placed in no group, which is every format but
        /// mzSpecLib.
        fn undeclared() -> Self {
            Self {
                group: None,
                is_decoy: false,
                charge: 2,
            }
        }

        fn at_charge(self, charge: u8) -> Self {
            Self { charge, ..self }
        }
    }

    fn arena_of(specs: &[Spec]) -> TargetColumnsBuilder<IonAnnot> {
        let mut c = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        for spec in specs {
            c.push_row(Row {
                precursor_mz: 500.0,
                charge: spec.charge,
                rt: Some(crate::models::RtCoordinate::seconds(1.0)),
                mobility: Some(0.8),
                frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
                analyte: crate::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
                is_decoy: spec.is_decoy,
                decoy_group: spec.group.map(Into::into),
                ..Default::default()
            });
        }
        c
    }

    fn two_rows() -> TargetColumnsBuilder<IonAnnot> {
        arena_of(&[Spec::undeclared(), Spec::undeclared()])
    }

    /// Declared groups are interned, so a target and the decoy the library
    /// shipped for it share a code and the label is stored once rather than per
    /// row. The ordinary declared pair, which has to keep loading.
    #[test]
    fn rows_in_one_declared_group_share_a_code() {
        let c = arena_of(&[Spec::target("g1"), Spec::decoy("g1")])
            .seal(DecoyPolicy::Never)
            .expect("fixture ids are usable");

        let (a, b) = (c.rows().next().unwrap(), c.rows().nth(1).unwrap());
        assert_eq!(c.decoy_group_code(a), c.decoy_group_code(b));
        assert_eq!(c.decoy_group(a), SourceId::Text("g1"));
    }

    /// One survivor per group *and charge*, so a group naming a target at each
    /// of two charges discards nothing -- that is the ordinary multi-charge
    /// library, and refusing it would reject most of them.
    #[test]
    fn one_group_holds_a_target_at_each_charge() {
        let c = arena_of(&[Spec::target("g1"), Spec::target("g1").at_charge(3)])
            .seal(DecoyPolicy::Never)
            .expect("two charges of one precursor compete separately");

        let (a, b) = (c.rows().next().unwrap(), c.rows().nth(1).unwrap());
        assert_eq!(c.decoy_group_code(a), c.decoy_group_code(b));
    }

    /// A group with two targets at one charge is a group the arena cannot
    /// compete: one of the two would be dropped for the other, and the run would
    /// report a lower target count and nothing else. Sealing refuses it, naming
    /// the group and both rows, since the shared label is all a reader of a
    /// million-row library would otherwise have to go on.
    #[test]
    fn a_group_declaring_two_targets_at_one_charge_does_not_seal() {
        let err = arena_of(&[Spec::target("g1"), Spec::target("g1")])
            .seal(DecoyPolicy::Never)
            .expect_err("a group that cannot be competed is not a sealable arena");

        assert_eq!(
            err,
            SourceIdError::GroupHasTwoTargets {
                group: "g1".to_string(),
                first_row: 0,
                row: 1,
                charge: 2,
            }
            .into()
        );
    }

    /// Declared groups that are all singletons say no more than deriving from
    /// the row does, so the column is dropped rather than stored. This is what
    /// lets a reader name a group on every row without charging a library that
    /// contains no pairs for a label per row.
    #[test]
    fn all_singleton_groups_are_not_stored() {
        let c = arena_of(&[Spec::target("g1"), Spec::target("g2")])
            .seal(DecoyPolicy::Never)
            .expect("fixture ids are usable");

        assert!(c.decoy_groups.is_none());
        let (a, b) = (c.rows().next().unwrap(), c.rows().nth(1).unwrap());
        assert_ne!(c.decoy_group_code(a), c.decoy_group_code(b));
    }

    /// A row the file left out of a group keeps its row code and library id.
    /// It does not need an allocated group label even when other rows link up.
    #[test]
    fn a_row_outside_every_declared_group_competes_alone() {
        let mut c = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        // `b` is the decoy of `a`: a group holds one target per charge, so the
        // pair is the only two-row group there is at a single charge.
        for (id, group, is_decoy) in [
            ("a", Some("pair"), false),
            ("b", Some("pair"), true),
            ("c", None, false),
        ] {
            c.push_row(Row {
                precursor_mz: 500.0,
                charge: 2,
                rt: Some(crate::models::RtCoordinate::seconds(1.0)),
                mobility: Some(0.8),
                frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
                analyte: crate::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
                is_decoy,
                id: Some(id.into()),
                decoy_group: group.map(Into::into),
                ..Default::default()
            });
        }
        let c = c.seal(DecoyPolicy::Never).expect("fixture ids are usable");

        let rows: Vec<_> = c.rows().collect();
        assert_eq!(c.decoy_group_code(rows[0]), c.decoy_group_code(rows[1]));
        assert_ne!(c.decoy_group_code(rows[0]), c.decoy_group_code(rows[2]));
        assert_eq!(c.decoy_group(rows[2]), SourceId::Text("c"));
        let labels = &c.decoy_groups.as_ref().unwrap().labels;
        assert_eq!(labels.get(0), Some(SourceId::Text("pair")));
        assert_eq!(labels.get(1), None);
    }

    /// Without declared groups a row is its own group, derived rather than
    /// stored -- so nothing is allocated and the label is the row's own id.
    #[test]
    fn undeclared_groups_are_derived_not_stored() {
        let c = two_rows();
        let c = c.seal(DecoyPolicy::Never).expect("fixture ids are usable");

        let (a, b) = (c.rows().next().unwrap(), c.rows().nth(1).unwrap());
        assert!(c.decoy_groups.is_none(), "nothing stored for minted groups");
        assert_ne!(
            c.decoy_group_code(a),
            c.decoy_group_code(b),
            "each row competes alone"
        );
        assert_eq!(c.decoy_group(a), SourceId::Numeric(0));
        assert_eq!(c.decoy_group(b), SourceId::Numeric(1));
    }

    /// `library_id` expects a source id on every row; this is what makes that
    /// safe for the formats that carry none.
    #[test]
    fn seal_mints_ids_when_the_input_carried_none() {
        let c = two_rows();
        let c = c.seal(DecoyPolicy::Never).expect("fixture ids are usable");
        assert_eq!(c.library_id(RowIdx::new(0)), SourceId::Numeric(0));
        assert_eq!(c.library_id(RowIdx::new(1)), SourceId::Numeric(1));
    }

    /// A results row is keyed by its id, so none may be another decoy's.
    #[test]
    fn an_id_a_derived_decoy_would_get_is_refused_only_when_deriving() {
        let library = |id: &str| {
            let mut builder =
                TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
            builder.push_row(Row {
                id: Some(id.into()),
                frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
                analyte: crate::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
                ..Default::default()
            });
            builder
        };
        for id in ["PEP2", "PEP2|decoy", "PEP2|decoy0", "decoy1"] {
            library(id).seal(DecoyPolicy::IfMissing).unwrap();
        }
        let taken = "PEP2|decoy1";
        assert_eq!(
            library(taken).seal(DecoyPolicy::IfMissing).unwrap_err(),
            SourceIdError::NamesDerivedDecoy { id: taken.into() }.into()
        );
        library(taken).seal(DecoyPolicy::Never).unwrap();
    }

    #[test]
    fn lazy_massshift_expands_len_and_flags_targets() {
        let mut c = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        c.push_row(Row {
            precursor_mz: 500.0,
            charge: 2,
            rt: Some(crate::models::RtCoordinate::seconds(1.0)),
            mobility: Some(0.8),
            frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
            analyte: crate::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
            ..Default::default()
        });
        let c = c
            .seal(DecoyPolicy::IfMissing)
            .expect("fixture ids are usable");
        assert_eq!(c.variants_per_row(), 3);
        assert_eq!(c.expanded_len(), 3);
        assert!(c.is_target(FlatIdx::new(0))); // variant 0
        assert!(!c.is_target(FlatIdx::new(1))); // +decoy
        assert!(!c.is_target(FlatIdx::new(2))); // -decoy
        assert_eq!(c.decoy_group(RowIdx::new(0)), SourceId::Numeric(0));
    }

    #[test]
    fn stored_is_one_variant_per_row_honoring_is_decoy() {
        let mut c = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        c.push_row(Row {
            precursor_mz: 500.0,
            charge: 2,
            rt: Some(crate::models::RtCoordinate::seconds(1.0)),
            mobility: Some(0.8),
            frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
            analyte: crate::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
            ..Default::default()
        });
        c.push_row(Row {
            precursor_mz: 510.0,
            charge: 2,
            rt: Some(crate::models::RtCoordinate::seconds(1.0)),
            mobility: Some(0.8),
            frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
            analyte: crate::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
            is_decoy: true,
            ..Default::default()
        });
        // A shipped decoy is what makes `IfMissing` resolve to `Stored`.
        let c = c
            .seal(DecoyPolicy::IfMissing)
            .expect("fixture ids are usable");
        assert_eq!(c.variants_per_row(), 1);
        assert_eq!(c.expanded_len(), 2);
        assert!(c.is_target(FlatIdx::new(0)));
        assert!(!c.is_target(FlatIdx::new(1))); // stored decoy row
    }

    #[test]
    fn csr_ranges_recover_per_target_fragments() {
        let mut c = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        // target 0: 2 frags; target 1: 3 frags
        c.push_row(Row {
            precursor_mz: 500.0,
            charge: 2,
            rt: Some(crate::models::RtCoordinate::seconds(1.0)),
            mobility: Some(0.8),
            frags: &[
                (IonAnnot::try_from("y3").unwrap(), 300.0),
                (IonAnnot::try_from("y4").unwrap(), 400.0),
            ],
            analyte: crate::chemistry::analyte::Analyte::from_sequence("PEPTIDEK").as_input(),
            ..Default::default()
        });
        c.push_row(Row {
            precursor_mz: 600.0,
            charge: 3,
            rt: Some(crate::models::RtCoordinate::seconds(2.0)),
            mobility: Some(0.9),
            frags: &[
                (IonAnnot::try_from("y2").unwrap(), 200.0),
                (IonAnnot::try_from("y5").unwrap(), 500.0),
                (IonAnnot::try_from("y6").unwrap(), 600.0),
            ],
            analyte: crate::chemistry::analyte::Analyte::from_sequence("SAMPLERK").as_input(),
            ..Default::default()
        });
        let c = c.seal(DecoyPolicy::Never).expect("fixture ids are usable");
        assert_eq!(c.n_rows(), 2);
        assert_eq!(c.frag_range(RowIdx::new(0)), 0..2);
        assert_eq!(c.frag_range(RowIdx::new(1)), 2..5);
        assert_eq!(c.frag_mzs[c.frag_range(RowIdx::new(1))][2], 600.0);
        assert_eq!(
            c.analyte(RowIdx::new(0))
                .peptide
                .known()
                .map_or("", |p| p.residues),
            "PEPTIDEK"
        );
        assert_eq!(
            c.analyte(RowIdx::new(1))
                .peptide
                .known()
                .map_or("", |p| p.residues),
            "SAMPLERK"
        );
    }

    #[test]
    fn string_labeled_collection_and_is_decoy() {
        use std::sync::Arc;
        let mut c: TargetColumnsBuilder<Arc<str>> =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        c.push_row(Row {
            precursor_mz: 500.0,
            charge: 2,
            rt: Some(crate::models::RtCoordinate::seconds(1.0)),
            mobility: Some(0.8),
            frags: &[(Arc::<str>::from("frag_a"), 300.0)],
            analyte: crate::chemistry::analyte::Analyte::from_sequence("PEP").as_input(),
            ..Default::default()
        });
        c.push_row(Row {
            precursor_mz: 600.0,
            charge: 2,
            rt: Some(crate::models::RtCoordinate::seconds(1.0)),
            mobility: Some(0.8),
            frags: &[(Arc::<str>::from("frag_b"), 400.0)],
            analyte: crate::chemistry::analyte::Analyte::from_sequence("TIDE").as_input(),
            is_decoy: true,
            ..Default::default()
        });
        let c = c.seal(DecoyPolicy::Never).expect("fixture ids are usable");
        assert_eq!(c.n_rows(), 2);
        assert_eq!(c.is_decoy, vec![false, true]);
        assert_eq!(
            c.frag_labels[c.frag_range(RowIdx::new(1))][0],
            Arc::<str>::from("frag_b")
        );
    }
}
