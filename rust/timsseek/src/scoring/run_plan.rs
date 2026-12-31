//! The run-level column/lane plan, built once at search setup.
//!
//! One value decides, for the whole run, which columns the Parquet writer
//! emits and which positions of the scoring lanes the rescorer and the
//! rescore dashboard read. It combines the library's
//! [`ScoringPlan`](super::plan::ScoringPlan), [`ReferenceLibrary::has_decoys`]
//! and what the acquisition measures ([`RunMeasures`]).
//!
//! Selections are positional: `#[derive(ScoreBlock)]` emits each `#[block]`
//! field's range in both lanes (`ScoringFields::RT_LINEAR`, ...), and nested
//! blocks compose by offset (`FragmentIsotopeScores` sits inside
//! `SecondaryLazyScores`). The plan gives two selections:
//!
//! - **Parquet**: every scoring column (RT and isotope columns are written as
//!   NaN when unavailable), the mobility columns of a run that measures it, and
//!   result meta on rescored output only. Emission needs no
//!   projection: a row carries no block its run does not write; only the empty
//!   batch reads the schema.
//! - **Lanes**: additionally drop the RT range when the library has no RT and
//!   the fragment-isotope range when the library cannot score isotopes.
//!   Drop transmission unless the acquisition supports a regular sweep. The
//!   mobility features follow the others, in a run that measures mobility.
//!
//! Names and values come from the same ranges, so lane column `j` and name `j`
//! are the same feature by construction. A full lane is one range: one
//! contiguous copy per row.

use std::ops::Range;
use std::sync::Arc;

use super::blocks::by_ions::ByIons;
use super::blocks::derived::{
    Derived,
    DerivedMobility,
    DerivedRow,
};
use super::blocks::lazy::SecondaryLazyScores;
use super::blocks::mobility::MobilityScores;
use super::blocks::{
    NameSink,
    ScoreBlock,
};
use super::results::{
    ScoredCandidate,
    ScoringFields,
};
use crate::data_sources::reference_library::ReferenceLibrary;

/// What the acquisition measures beyond m/z, intensity and RT.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RunMeasures {
    /// Quadrupole transmission, along a regular sweep.
    pub transmission: bool,
    /// Ion mobility, as 1/K0.
    pub mobility: bool,
}

/// The blocks the run writes beside the common scores.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct ResultColumns {
    pub(super) mode: ResultMode,
    pub(super) mobility: bool,
}

/// Whether the output is rescored: raw output has no result meta.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ResultMode {
    /// Decoy-free library: common scores only, no discriminant score or q-value.
    Raw,
    /// Competed and rescored rows with their result meta.
    Rescored,
}

impl ResultMode {
    #[must_use]
    pub fn for_library(library: &ReferenceLibrary) -> Self {
        if library.has_decoys() {
            Self::Rescored
        } else {
            Self::Raw
        }
    }

    /// The `result_mode` Parquet metadata value.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Raw => "raw",
            Self::Rescored => "rescored",
        }
    }
}

/// `FragmentIsotopeScores` inside `ScoringFields`, per lane.
const ISOTOPES_LINEAR: Range<usize> = nested(
    ScoringFields::SECONDARY_LAZY_LINEAR,
    SecondaryLazyScores::ISOTOPES_LINEAR,
);
const ISOTOPES_NONLINEAR: Range<usize> = nested(
    ScoringFields::SECONDARY_LAZY_NONLINEAR,
    SecondaryLazyScores::ISOTOPES_NONLINEAR,
);

/// `inner`, a range of a nested block's lane, offset into its parent's lane.
const fn nested(outer: Range<usize>, inner: Range<usize>) -> Range<usize> {
    assert!(inner.start <= inner.end && inner.end <= outer.end - outer.start);
    outer.start + inner.start..outer.start + inner.end
}

/// The run's column and lane selection, bound to the library it was built
/// from so a plan cannot project another library's rows.
#[derive(Debug, Clone)]
pub struct RunPlan<'a> {
    library: &'a ReferenceLibrary,
    columns: ResultColumns,
    /// Kept positions of `ScoringFields::linear_feature_array`, ascending.
    linear: Vec<Range<usize>>,
    /// Kept positions of `ScoringFields::nonlinear_feature_array`, ascending.
    nonlinear: Vec<Range<usize>>,
    /// Ordered lane names: the linear lane, then the nonlinear lane.
    names: Vec<Arc<str>>,
    linear_width: usize,
}

impl<'a> RunPlan<'a> {
    /// For a search, use [`super::pipeline::Scorer::batch_scorer_with_plan`]
    /// to keep extraction and model inputs in sync.
    #[must_use]
    pub fn new(library: &'a ReferenceLibrary, measures: RunMeasures) -> Self {
        let RunMeasures {
            transmission,
            mobility,
        } = measures;
        let columns = ResultColumns {
            mode: ResultMode::for_library(library),
            mobility,
        };
        let has_rt = library.geometry().rt_axis() != &timsquery::RtAxis::Absent;
        let isotopes = library.scoring_plan().fragment_isotopes().enabled;
        let mut linear_dropped = Vec::with_capacity(4);
        let mut nonlinear_dropped = Vec::with_capacity(4);
        if !transmission {
            linear_dropped.push(ScoringFields::TRANSMISSION_LINEAR);
            nonlinear_dropped.push(ScoringFields::TRANSMISSION_NONLINEAR);
        }
        if !has_rt {
            linear_dropped.push(ScoringFields::RT_LINEAR);
            nonlinear_dropped.push(ScoringFields::RT_NONLINEAR);
        }
        if !isotopes {
            linear_dropped.push(ISOTOPES_LINEAR);
            nonlinear_dropped.push(ISOTOPES_NONLINEAR);
        }
        if !ByIons::measurable(library) {
            linear_dropped.push(ScoringFields::BY_IONS_LINEAR);
            nonlinear_dropped.push(ScoringFields::BY_IONS_NONLINEAR);
        }
        let linear = kept(ScoringFields::LINEAR_LEN, linear_dropped);
        let nonlinear = kept(ScoringFields::NONLINEAR_LEN, nonlinear_dropped);

        let mut sink = NameSink::new();
        ScoringFields::linear_feature_names(&mut sink);
        let scoring_linear = sink.into_names();
        let mut sink = NameSink::new();
        ScoringFields::nonlinear_feature_names(&mut sink);
        let scoring_nonlinear = sink.into_names();
        let mut sink = NameSink::new();
        Derived::linear_feature_names(&mut sink);
        if mobility {
            MobilityScores::linear_feature_names(&mut sink);
            DerivedMobility::linear_feature_names(&mut sink);
        }
        let other_linear = sink.into_names();
        let mut sink = NameSink::new();
        Derived::nonlinear_feature_names(&mut sink);
        if mobility {
            MobilityScores::nonlinear_feature_names(&mut sink);
            DerivedMobility::nonlinear_feature_names(&mut sink);
        }
        let other_nonlinear = sink.into_names();
        assert_eq!(scoring_linear.len(), ScoringFields::LINEAR_LEN);
        assert_eq!(scoring_nonlinear.len(), ScoringFields::NONLINEAR_LEN);

        let mut names = Vec::with_capacity(
            scoring_linear.len()
                + other_linear.len()
                + scoring_nonlinear.len()
                + other_nonlinear.len()
                + library.scoring_plan().width(),
        );
        for range in &linear {
            names.extend_from_slice(&scoring_linear[range.clone()]);
        }
        names.extend(other_linear);
        let linear_width = names.len();
        for range in &nonlinear {
            names.extend_from_slice(&scoring_nonlinear[range.clone()]);
        }
        names.extend(other_nonlinear);
        names.extend(library.scoring_plan().names().cloned());
        Self {
            library,
            columns,
            linear,
            nonlinear,
            names,
            linear_width,
        }
    }

    #[must_use]
    pub fn library(&self) -> &'a ReferenceLibrary {
        self.library
    }

    #[must_use]
    pub fn mode(&self) -> ResultMode {
        self.columns.mode
    }

    pub(super) fn columns(&self) -> ResultColumns {
        self.columns
    }

    /// Every lane name (the GBM/MLP feature set): linear, then nonlinear.
    #[must_use]
    pub fn names(&self) -> &[Arc<str>] {
        &self.names
    }

    /// LINEAR-lane names (LDA).
    #[must_use]
    pub fn linear_names(&self) -> &[Arc<str>] {
        &self.names[..self.linear_width]
    }

    /// NONLINEAR-lane names, ending with the library's sequence operations.
    #[must_use]
    pub fn nonlinear_names(&self) -> &[Arc<str>] {
        &self.names[self.linear_width..]
    }

    #[must_use]
    pub fn width(&self) -> usize {
        self.names.len()
    }

    #[must_use]
    pub fn linear_width(&self) -> usize {
        self.linear_width
    }

    #[must_use]
    pub fn nonlinear_width(&self) -> usize {
        self.names.len() - self.linear_width
    }

    /// One row's linear lane values.
    pub(crate) fn push_linear(
        &self,
        candidate: &ScoredCandidate,
        derived: &DerivedRow,
        out: &mut impl ValueSink,
    ) {
        let values = candidate.scoring.linear_feature_array();
        for range in &self.linear {
            out.push(&values[range.clone()]);
        }
        out.push(&derived.scoring.linear_feature_array());
        if let Some((scores, derived)) = self.mobility(candidate, derived) {
            out.push(&scores.linear_feature_array());
            out.push(&derived.linear_feature_array());
        }
    }

    /// One row's nonlinear lane values. Disabled sequence operations perform
    /// no chemistry access.
    pub(crate) fn push_nonlinear(
        &self,
        candidate: &ScoredCandidate,
        derived: &DerivedRow,
        out: &mut impl ValueSink,
    ) {
        let values = candidate.scoring.nonlinear_feature_array();
        for range in &self.nonlinear {
            out.push(&values[range.clone()]);
        }
        out.push(&derived.scoring.nonlinear_feature_array());
        if let Some((scores, derived)) = self.mobility(candidate, derived) {
            out.push(&scores.nonlinear_feature_array());
            out.push(&derived.nonlinear_feature_array());
        }
        let geometry = self.library.geometry();
        self.library.scoring_plan().project(
            || geometry.analyte(geometry.row_of(candidate.scoring.identity.slot)),
            |values| out.push(values),
        );
    }

    /// The row's mobility values.
    ///
    /// # Panics
    /// If the row has them and the plan does not, or the reverse: they come from
    /// different runs.
    fn mobility<'r>(
        &self,
        candidate: &'r ScoredCandidate,
        derived: &'r DerivedRow,
    ) -> Option<(&'r MobilityScores, &'r DerivedMobility)> {
        assert_eq!(candidate.mobility.is_some(), self.columns.mobility);
        candidate.mobility.as_ref().zip(derived.mobility.as_ref())
    }

    /// One candidate's linear row into caller-owned scratch of
    /// [`Self::linear_width`] values: the LDA boundary.
    pub(crate) fn write_linear_row(&self, candidate: &ScoredCandidate, out: &mut [f64]) {
        assert_eq!(out.len(), self.linear_width);
        let derived = DerivedRow::of(candidate);
        let mut sink = SliceSink::new(out);
        self.push_linear(candidate, &derived, &mut sink);
        sink.finish();
    }

    /// One candidate's all-lane row (linear, then nonlinear) into caller-owned
    /// scratch of [`Self::width`] values: the MLP boundary. Raw values live
    /// for one row only.
    pub(crate) fn write_all_row(&self, candidate: &ScoredCandidate, out: &mut [f64]) {
        assert_eq!(out.len(), self.width());
        let derived = DerivedRow::of(candidate);
        let mut sink = SliceSink::new(out);
        self.push_linear(candidate, &derived, &mut sink);
        self.push_nonlinear(candidate, &derived, &mut sink);
        sink.finish();
    }
}

/// `0..len` without `dropped`, as ascending, non-empty, non-adjacent ranges.
///
/// # Panics
///
/// Panics if dropped ranges overlap or exceed the lane: a block range bug.
fn kept(len: usize, mut dropped: Vec<Range<usize>>) -> Vec<Range<usize>> {
    dropped.retain(|range| !range.is_empty());
    dropped.sort_unstable_by_key(|range| range.start);
    let mut kept = Vec::with_capacity(dropped.len() + 1);
    let mut at = 0;
    for range in dropped {
        assert!(
            at <= range.start && range.end <= len,
            "dropped lane ranges overlap or exceed the lane"
        );
        if at < range.start {
            kept.push(at..range.start);
        }
        at = range.end;
    }
    if at < len {
        kept.push(at..len);
    }
    kept
}

/// Where projected lane values go: a retained matrix or one-row scratch.
pub(crate) trait ValueSink {
    fn push(&mut self, values: &[f64]);
}

impl ValueSink for Vec<f64> {
    fn push(&mut self, values: &[f64]) {
        self.extend_from_slice(values);
    }
}

/// Fills a fixed-width row; [`Self::finish`] asserts it was filled exactly.
struct SliceSink<'a> {
    out: &'a mut [f64],
    written: usize,
}

impl<'a> SliceSink<'a> {
    fn new(out: &'a mut [f64]) -> Self {
        Self { out, written: 0 }
    }

    fn finish(self) {
        assert_eq!(self.written, self.out.len());
    }
}

impl ValueSink for SliceSink<'_> {
    fn push(&mut self, values: &[f64]) {
        let end = self
            .written
            .checked_add(values.len())
            .expect("feature row width overflow");
        assert!(end <= self.out.len(), "feature row exceeds its lane width");
        self.out[self.written..end].copy_from_slice(values);
        self.written = end;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kept_ranges_skip_dropped_and_empty_ranges() {
        assert_eq!(kept(10, Vec::new()), vec![(0..10)]);
        assert_eq!(kept(10, vec![6..8, 2..3]), [0..2, 3..6, 8..10]);
        assert_eq!(kept(10, vec![0..2, 4..4, 8..10]), vec![(2..8)]);
    }

    #[test]
    #[should_panic(expected = "overlap")]
    fn overlapping_dropped_ranges_are_a_block_range_bug() {
        let _ = kept(10, vec![2..5, 4..6]);
    }

    /// The positional ranges name the blocks the old name matching dropped:
    /// every RT feature and every fragment-isotope feature, and nothing else.
    #[test]
    fn block_ranges_cover_exactly_the_rt_and_isotope_names() {
        use crate::scoring::blocks::lazy::FragmentIsotopeScores;
        use crate::scoring::blocks::rt::Rt;
        let names = |walk: fn(&mut NameSink)| {
            let mut sink = NameSink::new();
            walk(&mut sink);
            sink.into_names()
        };
        let linear = names(ScoringFields::linear_feature_names);
        let nonlinear = names(ScoringFields::nonlinear_feature_names);
        assert_eq!(
            linear[ScoringFields::RT_LINEAR],
            names(Rt::linear_feature_names)
        );
        assert_eq!(
            nonlinear[ScoringFields::RT_NONLINEAR],
            names(Rt::nonlinear_feature_names)
        );
        assert_eq!(
            linear[ISOTOPES_LINEAR],
            names(FragmentIsotopeScores::linear_feature_names)
        );
        assert!(ISOTOPES_NONLINEAR.is_empty());
        assert!(!ScoringFields::RT_LINEAR.is_empty() && !ISOTOPES_LINEAR.is_empty());
    }
}
