// The derive and the trait share a name but live in different namespaces
// (macro vs type), so both are in scope here unambiguously.
use timsseek_macros::ScoreBlock;

use super::blocks::apex_evidence::ApexEvidence;
use super::blocks::apex_features::ApexFeatures;
use super::blocks::apex_profile::ApexProfile;
use super::blocks::by_ions::ByIons;
use super::blocks::counts::{
    ApexCounts,
    FinalizeCounts,
};
use super::blocks::identity::Identity;
use super::blocks::intensities::Intensities;
use super::blocks::ion_errors::IonErrors;
use super::blocks::lazy::{
    ApexLazyScores,
    SecondaryLazyScores,
};
use super::blocks::mobility::Mobility;
use super::blocks::poisson::PoissonEvidence;
use super::blocks::primary::PrimaryScores;
use super::blocks::relative_intensities::RelativeIntensities;
use super::blocks::result_meta::ResultMeta;
use super::blocks::rt::Rt;
use super::blocks::scan_fit::ScanFitScores;
use super::blocks::shadow::ShadowScores;
use super::blocks::transmission::Transmission;
use super::scan_fit::ScanContext;

/// Shared scoring fields produced by Phase 3, as a composition of typed
/// blocks. Each block owns its parquet/ML projections (`columns`, the lane
/// methods) in one file under [`super::blocks`]. Main scoring measures them
/// at their readers ([`super::apex_finding::measure_apex`], Poisson,
/// [`super::spectrum::measure_spectrum`]) and assembles the row in its kernel
/// (`pipeline::assemble_row`), which moves each block in by name.
///
/// The `#[block]` fields make this a DELEGATING `#[derive(ScoreBlock)]`: the
/// same derive that projects a leaf block's `#[feat(...)]` scalars walks this
/// list to emit the composed struct's Parquet columns/schema, its two lane
/// value arrays and their name walks, and `sample_default`. Field order is
/// load-bearing -- parquet column order and the positional ML value vector both
/// follow it -- so folding every walk out of the one declaration order is what
/// makes them *impossible* to desync.
///
/// The lane widths compose the same way the values do: `LINEAR_LEN` is the sum
/// of the blocks' own inherent `LINEAR_LEN` consts, so the composed lane array
/// is `[f64; N]` with `N` known at compile time and no runtime length
/// bookkeeping anywhere below it.
///
/// [`Self::neutralize_mobility`] (only the mobility-derived blocks
/// participate) stays hand-written below: adding a block is a two-place edit
/// (this list + the row assembly), not five.
#[derive(Debug, Clone, ScoreBlock)]
pub struct ScoringFields {
    #[block]
    pub identity: Identity,
    #[block]
    pub rt: Rt,
    #[block]
    pub mobility: Mobility,
    #[block]
    pub primary: PrimaryScores,
    #[block]
    pub evidence: ApexEvidence,
    #[block]
    pub features: ApexFeatures,
    #[block]
    pub apex_lazy: ApexLazyScores,
    #[block]
    pub secondary_lazy: SecondaryLazyScores,
    #[block]
    pub counts: ApexCounts,
    #[block]
    pub finalize_counts: FinalizeCounts,
    #[block]
    pub intensities: Intensities,
    #[block]
    pub ion_errors: IonErrors,
    #[block]
    pub rel_intensities: RelativeIntensities,
    #[block]
    pub shadow: ShadowScores,
    #[block]
    pub scan_fit: ScanFitScores,
    #[block]
    pub transmission: Transmission,
    #[block]
    pub poisson: PoissonEvidence,
    #[block]
    pub apex_profile: ApexProfile,
    #[block]
    pub by_ions: ByIons,
}

impl ScoringFields {
    /// Zero out (as NaN) every mobility-derived field. Used when the run's
    /// mobility axis is not a searchable TIMS 1/K0 (mzML/FAIMS). Each block
    /// NaNs its own mobility-derived fields (including derived squares), so a
    /// future move of a field cannot desync from its source.
    pub fn neutralize_mobility(&mut self) {
        self.identity.neutralize_mobility();
        self.mobility.neutralize();
        self.ion_errors.neutralize();
    }
}

/// The scored library slot and its apex on the run's cycle axis.
#[derive(Debug, Clone, Copy)]
pub(super) struct ApexLocation {
    pub(super) flat: timsquery::models::FlatIdx,
    pub(super) cycle: u32,
}

/// One scored candidate, from main scoring to the write. Competition keeps or
/// drops rows of this type; rescoring fills `meta`.
#[derive(Debug, Clone)]
pub struct ScoredCandidate {
    pub scoring: ScoringFields,
    /// Run-local apex context, read by the scan fit and kept to the write.
    pub(super) scan_context: Option<ScanContext>,
    /// Where main scoring picked the apex; `None` only for assembled fixtures.
    pub(super) apex: Option<ApexLocation>,
    /// `None` until rescoring assigns the discriminant score and q-value, so a
    /// raw row has no meta columns to emit.
    pub(crate) meta: Option<ResultMeta>,
}

impl ScoredCandidate {
    /// Construct a candidate from scoring fields without run-local apex context.
    pub fn new(scoring: ScoringFields) -> Self {
        Self {
            scoring,
            scan_context: None,
            apex: None,
            meta: None,
        }
    }

    /// The rescored meta block.
    ///
    /// # Panics
    ///
    /// Panics before rescoring: reading a score that was never assigned is a
    /// programmer error.
    pub fn rescored(&self) -> ResultMeta {
        self.meta
            .expect("read before rescoring assigned the result meta")
    }
}

impl alloc_track::HeapSize for ScoringFields {
    fn heap_bytes(&self) -> usize {
        // Every block holds plain values (the source id is resolved from the
        // arena by row). Destructured in full so a block that starts owning
        // heap memory has to be added here.
        let Self {
            identity: _,
            rt: _,
            mobility: _,
            primary: _,
            evidence: _,
            features: _,
            apex_lazy: _,
            secondary_lazy: _,
            counts: _,
            finalize_counts: _,
            intensities: _,
            ion_errors: _,
            rel_intensities: _,
            shadow: _,
            scan_fit: _,
            poisson: _,
            transmission: _,
            apex_profile: _,
            by_ions: _,
        } = self;
        0
    }
}

impl alloc_track::HeapSize for ScoredCandidate {
    fn heap_bytes(&self) -> usize {
        // `ScanContext` and `ResultMeta` are plain values.
        let Self {
            scoring,
            scan_context: _,
            apex: _,
            meta: _,
        } = self;
        scoring.heap_bytes()
    }
}
