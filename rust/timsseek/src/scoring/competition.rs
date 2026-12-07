//! Target-decoy competition over a run's scored rows: structural dedup, then
//! one winner per `(competition group, charge)`
//! ([`Identity::competition_key`](super::blocks::identity::Identity::competition_key)).
//!
//! The library seals at most one target per group and charge, so a group's
//! members are one target and its decoys, and nothing here re-counts
//! targets. Callers that record outcomes (the precursor trace) receive them
//! as [`CompetitionEvents`] from the same pass that selects the winners.

use tracing::{
    debug,
    info,
};

use super::results::{
    ScoredCandidate,
    ScoringFields,
};
use crate::data_sources::reference_library::ReferenceLibrary;

/// What competition reports as it decides, in decision order: every
/// structural duplicate first, then per group its winner followed by its
/// losers in group order.
pub trait CompetitionEvents {
    /// `loser` repeats `kept` (same structure, charge and scored m/z) and was
    /// dropped before competition.
    fn duplicate(&mut self, loser: &ScoringFields, kept: &ScoringFields);
    /// `winner` won its group.
    fn won(&mut self, winner: &ScoringFields);
    /// `loser` lost its group to `winner`.
    fn lost(&mut self, loser: &ScoringFields, winner: &ScoringFields);
}

/// No recorder: nothing is reported.
impl CompetitionEvents for () {
    fn duplicate(&mut self, _: &ScoringFields, _: &ScoringFields) {}

    fn won(&mut self, _: &ScoringFields) {}

    fn lost(&mut self, _: &ScoringFields, _: &ScoringFields) {}
}

impl<E: CompetitionEvents> CompetitionEvents for Option<E> {
    fn duplicate(&mut self, loser: &ScoringFields, kept: &ScoringFields) {
        if let Some(events) = self {
            events.duplicate(loser, kept);
        }
    }

    fn won(&mut self, winner: &ScoringFields) {
        if let Some(events) = self {
            events.won(winner);
        }
    }

    fn lost(&mut self, loser: &ScoringFields, winner: &ScoringFields) {
        if let Some(events) = self {
            events.lost(loser, winner);
        }
    }
}

impl<E: CompetitionEvents + ?Sized> CompetitionEvents for &mut E {
    fn duplicate(&mut self, loser: &ScoringFields, kept: &ScoringFields) {
        (**self).duplicate(loser, kept);
    }

    fn won(&mut self, winner: &ScoringFields) {
        (**self).won(winner);
    }

    fn lost(&mut self, loser: &ScoringFields, winner: &ScoringFields) {
        (**self).lost(loser, winner);
    }
}

/// Dedup structural repeats, then keep each competition group's best row.
///
/// Works in the scored rows' own buffer: winners are compacted to its front
/// and the losers' capacity is released, so competition never holds a second
/// full-size buffer.
#[cfg_attr(
    feature = "instrumentation",
    tracing::instrument(skip_all, level = "trace")
)]
pub fn compete(
    mut rows: Vec<ScoredCandidate>,
    library: &ReferenceLibrary,
    mut events: impl CompetitionEvents,
) -> Vec<ScoredCandidate> {
    // Removes instances where reversing a target creates another target.
    debug!(
        "First 10 result before deduplication for seq+charge+mz: {:#?}",
        preview(&rows, library)
    );
    dedup_by_sequence(&mut rows, library, &mut events);
    debug!(
        "First 10 result after deduplication for seq+charge+mz: {:#?}",
        preview(&rows, library)
    );

    // Sort by competition key so each group's members are adjacent. The
    // winner is found by scanning that group; runner-up ordering is unnecessary.
    rows.sort_unstable_by_key(|row| row.scoring.identity.competition_key());
    info!("Number of results before t/d competition: {}", rows.len());
    // Main scoring rejects a NaN rank, so one here is a scoring bug. Every row
    // is checked, a lone group member too, which no comparison reaches.
    for row in &rows {
        assert!(
            !row.scoring.primary.rank().is_nan(),
            "NaN rank should have been filtered during Phase 3 scoring: {:?}",
            row.scoring.identity
        );
    }
    keep_competition_winners(&mut rows, &mut events);
    info!("Number of results after t/d competition: {}", rows.len());
    // The buffer still spans every scored row; return the losers' share.
    rows.shrink_to_fit();
    rows
}

/// The first rows, for the debug log.
fn preview(rows: &[ScoredCandidate], library: &ReferenceLibrary) -> Vec<String> {
    rows[..10.min(rows.len())]
        .iter()
        .map(|row| {
            format!(
                "{} {} {} {}",
                library.geometry().output_id(row.scoring.identity.row),
                row.scoring.identity.precursor_charge,
                row.scoring.identity.precursor_mz,
                row.scoring.primary.main_score
            )
        })
        .collect()
}

/// Group complete peptide structure + charge + m/z, then retain the best score,
/// preferring a target on ties. Incomparable chemistry stays row-specific.
fn dedup_by_sequence(
    rows: &mut Vec<ScoredCandidate>,
    library: &ReferenceLibrary,
    events: &mut impl CompetitionEvents,
) {
    let chemistry_cmp = |a: &ScoredCandidate, b: &ScoredCandidate| {
        let a = &a.scoring.identity;
        let b = &b.scoring.identity;
        let pa = library
            .geometry()
            .analyte(a.row)
            .peptide
            .known()
            .filter(|p| p.modifications.known().is_some());
        let pb = library
            .geometry()
            .analyte(b.row)
            .peptide
            .known()
            .filter(|p| p.modifications.known().is_some());
        match (pa, pb) {
            (Some(pa), Some(pb)) => pa.residues.cmp(pb.residues).then_with(|| {
                pa.modifications
                    .known()
                    .unwrap()
                    .iter()
                    .map(|(site, m)| (site, m.annotation()))
                    .cmp(
                        pb.modifications
                            .known()
                            .unwrap()
                            .iter()
                            .map(|(site, m)| (site, m.annotation())),
                    )
            }),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => a.row.cmp(&b.row),
        }
    };
    // Sort by the entire duplicate key before ranking survivors. Otherwise a
    // different charge/mz can separate equal keys and escape deduplication.
    let key_cmp = |a: &ScoredCandidate, b: &ScoredCandidate| {
        chemistry_cmp(a, b)
            .then(
                a.scoring
                    .identity
                    .precursor_charge
                    .cmp(&b.scoring.identity.precursor_charge),
            )
            .then(
                a.scoring
                    .identity
                    .precursor_mz
                    .total_cmp(&b.scoring.identity.precursor_mz),
            )
    };
    rows.sort_unstable_by(|a, b| {
        key_cmp(a, b)
            .then(
                b.scoring
                    .primary
                    .rank()
                    .total_cmp(&a.scoring.primary.rank()),
            )
            .then(
                b.scoring
                    .identity
                    .is_target
                    .cmp(&a.scoring.identity.is_target),
            )
            .then_with(|| {
                let geom = library.geometry();
                geom.output_id(a.scoring.identity.row)
                    .cmp(&geom.output_id(b.scoring.identity.row))
            })
            .then(a.scoring.identity.row.cmp(&b.scoring.identity.row))
    });
    rows.dedup_by(|later, kept| {
        let duplicate = key_cmp(later, kept).is_eq();
        if duplicate {
            events.duplicate(&later.scoring, &kept.scoring);
        }
        duplicate
    });
}

/// Keep only each competition run's highest-scoring member, in run order, in
/// the front of `sorted`, and drop the rest. Ties keep the last maximum, as
/// [`Iterator::max_by`] does. Reports each run's winner, then its losers in
/// run order.
///
/// Works in place so competition never holds a second full-size buffer next to
/// the scored rows.
fn keep_competition_winners(
    sorted: &mut Vec<ScoredCandidate>,
    events: &mut impl CompetitionEvents,
) {
    let score_cmp = |a: &ScoredCandidate, b: &ScoredCandidate| {
        a.scoring
            .primary
            .rank()
            .partial_cmp(&b.scoring.primary.rank())
            .expect("NaN rank should have been filtered during Phase 3 scoring")
    };
    let len = sorted.len();
    let mut winners = 0;
    let mut start = 0;
    while start < len {
        let mut end = start + 1;
        while end < len
            && sorted[end - 1]
                .scoring
                .identity
                .competes_with(&sorted[end].scoring.identity)
        {
            end += 1;
        }
        let group = &sorted[start..end];
        let (winner, _) = group
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| score_cmp(a, b))
            .expect("runs are non-empty");
        events.won(&group[winner].scoring);
        for (member, loser) in group.iter().enumerate() {
            if member != winner {
                events.lost(&loser.scoring, &group[winner].scoring);
            }
        }
        // `winners <= start`, so the swap only disturbs rows already decided.
        assert!(winners <= start, "winners={winners} start={start}");
        sorted.swap(winners, start + winner);
        winners += 1;
        start = end;
    }
    assert_eq!(start, len);
    sorted.truncate(winners);
}

#[cfg(test)]
mod tests {
    use std::cell::RefCell;

    thread_local! {
        /// The sequence of every candidate this test built, by arena row:
        /// [`candidate`] registers one, [`fixture_library`] seals them all.
        static SEQUENCES: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
    }

    /// One arena row per registered candidate, in registration order, with
    /// minted ids (the row position).
    fn fixture_library() -> ReferenceLibrary {
        use timsquery::models::{
            Row,
            TargetColumnsBuilder,
        };
        use timsquery::serde::TargetTable;
        let mut builder = TargetColumnsBuilder::with_capabilities(
            timsquery::models::TargetCapabilities::default_diann(),
        );
        let frags = [(timsquery::ion::IonAnnot::try_from("y1").unwrap(), 300.0)];
        let n = SEQUENCES.with_borrow(|sequences| {
            for sequence in sequences {
                let analyte = timsquery::chemistry::analyte::Analyte::from_sequence(sequence);
                builder.push_row(Row {
                    analyte: analyte.as_input(),
                    charge: 2,
                    precursor_mz: 500.0,
                    frags: &frags,
                    ..Default::default()
                });
            }
            sequences.len()
        });
        ReferenceLibrary::try_from(TargetTable::Mzpaf {
            geom: builder.seal(Default::default()).unwrap(),
            frag_intens: Some(vec![1.0; n]),
        })
        .unwrap()
    }

    /// The sequence a candidate was registered with, through its row's id.
    fn sequence(library: &ReferenceLibrary, row: &ScoredCandidate) -> String {
        let timsquery::models::SourceId::Numeric(position) =
            library.geometry().output_id(row.scoring.identity.row)
        else {
            panic!("fixture ids are minted");
        };
        let position = usize::try_from(position).unwrap();
        SEQUENCES.with_borrow(|sequences| sequences[position].clone())
    }

    fn compete_rows(results: Vec<ScoredCandidate>) -> Vec<String> {
        let library = fixture_library();
        compete(results, &library, ())
            .iter()
            .map(|row| sequence(&library, row))
            .collect()
    }

    use super::*;
    use timsquery::models::test_handles;

    /// `group` names the competition group: candidates sharing one compete.
    /// Production reads it off the arena as an opaque code; a fixture only needs
    /// the codes to differ where the test wants different groups.
    fn candidate(seq: &str, mz: f64, is_target: bool, group: u32) -> ScoredCandidate {
        let mut scoring = ScoringFields::sample_default();
        scoring.identity.precursor_mz = mz;
        let position = SEQUENCES.with_borrow_mut(|sequences| {
            sequences.push(seq.to_owned());
            sequences.len() - 1
        });
        scoring.identity.row = test_handles::row(u32::try_from(position).unwrap());
        scoring.identity.is_target = is_target;
        scoring.identity.group = test_handles::group(group);
        // All fixtures tie on score so the (seq, score, is_target) tiebreak arm
        // is what orders them.
        scoring.primary.main_score = 5.0;
        ScoredCandidate::new(scoring)
    }

    fn survivors(mut results: Vec<ScoredCandidate>) -> Vec<(String, u64, bool)> {
        let library = fixture_library();
        dedup_by_sequence(&mut results, &library, &mut ());
        results
            .iter()
            .map(|c| {
                (
                    sequence(&library, c),
                    c.scoring.identity.precursor_mz.to_bits(),
                    c.scoring.identity.is_target,
                )
            })
            .collect()
    }

    #[test]
    fn structural_dedup_groups_charge_and_mz_before_ranking() {
        let mut a = candidate("AC(UniMod:4)K", 500.0, false, 0);
        let mut b = candidate("AC[UNIMOD:4]K", 500.0, true, 0);
        let mut different_charge = candidate("AC[UNIMOD:4]K", 500.0, true, 1);
        different_charge.scoring.identity.precursor_charge = 3;
        a.scoring.primary.main_score = 5.0;
        b.scoring.primary.main_score = 5.0;
        different_charge.scoring.primary.main_score = 6.0;
        let mut rows = vec![a, different_charge, b];
        let library = fixture_library();
        dedup_by_sequence(&mut rows, &library, &mut ());
        assert_eq!(rows.len(), 2);
        assert!(rows.iter().all(|r| r.scoring.identity.is_target));
        assert_eq!(rows[0].scoring.identity.precursor_charge, 2);
        assert_eq!(rows[1].scoring.identity.precursor_charge, 3);
    }

    #[test]
    fn missing_and_unresolved_chemistry_do_not_form_one_duplicate_key() {
        let mut rows = vec![
            candidate("", 500.0, true, 0),
            candidate("", 500.0, false, 1),
            candidate("unknown!", 500.0, true, 2),
            candidate("unknown!", 500.0, false, 3),
            candidate("PEPTIDE", 500.0, true, 4),
        ];
        let library = fixture_library();
        dedup_by_sequence(&mut rows, &library, &mut ());
        assert_eq!(rows.len(), 5);
    }

    #[test]
    fn dedup_total_order() {
        // One shared sequence: a target and its ±decoys, all tied on main_score
        // and charge, distinct precursor m/z. Two input orderings differing ONLY
        // in the tie order must produce identical (ordered) survivors.
        let order_a = vec![
            candidate("PEPTIDEK", 501.0, true, 0),
            candidate("PEPTIDEK", 500.0, false, 0),
            candidate("PEPTIDEK", 502.0, false, 0),
        ];
        let order_b = vec![
            candidate("PEPTIDEK", 502.0, false, 0),
            candidate("PEPTIDEK", 500.0, false, 0),
            candidate("PEPTIDEK", 501.0, true, 0),
        ];

        let sa = survivors(order_a);
        let sb = survivors(order_b);
        assert_eq!(sa, sb, "dedup survivors must be order-independent");
        // Duplicate keys are adjacent; distinct m/z values sort ascending.
        assert_eq!(
            sa,
            vec![
                ("PEPTIDEK".to_string(), 500.0f64.to_bits(), false),
                ("PEPTIDEK".to_string(), 501.0f64.to_bits(), true),
                ("PEPTIDEK".to_string(), 502.0f64.to_bits(), false),
            ]
        );
    }

    #[test]
    fn competition_keeps_highest_scoring_member() {
        let mut best = candidate("BEST", 501.0, true, 7);
        best.scoring.primary.main_score = 8.0;
        let mut runner_up = candidate("RUNNER", 502.0, false, 7);
        runner_up.scoring.primary.main_score = 3.0;

        let competed = compete_rows(vec![runner_up, best]);
        assert_eq!(competed.len(), 1);
        assert_eq!(competed[0], "BEST");
    }

    /// `MassShift` makes every group three members; scan the whole group.
    #[test]
    fn a_three_member_group_keeps_its_winner() {
        let mut best = candidate("BEST", 501.0, true, 7);
        best.scoring.primary.main_score = 8.0;
        let mut middle = candidate("MIDDLE", 502.0, false, 7);
        middle.scoring.primary.main_score = 3.0;
        let mut worst = candidate("WORST", 503.0, false, 7);
        worst.scoring.primary.main_score = 1.0;

        let competed = compete_rows(vec![worst, middle, best]);
        assert_eq!(competed.len(), 1, "one group, one survivor");
        assert_eq!(competed[0], "BEST");
    }

    #[test]
    fn a_lone_group_member_survives() {
        let mut only = candidate("ALONE", 501.0, true, 7);
        only.scoring.primary.main_score = 8.0;

        let competed = compete_rows(vec![only]);
        assert_eq!(competed.len(), 1);
        assert_eq!(competed[0], "ALONE");
    }

    /// A NaN rank reaching competition is a scoring bug and fails loudly, even
    /// for a row alone in its group that no comparison would touch.
    #[test]
    #[should_panic(expected = "NaN rank should have been filtered")]
    fn a_nan_rank_fails_competition() {
        let mut alone = candidate("ALONE", 501.0, true, 7);
        alone.scoring.primary.main_score = f32::NAN;
        let mut other = candidate("OTHER", 502.0, true, 8);
        other.scoring.primary.main_score = 1.0;
        compete_rows(vec![other, alone]);
    }

    /// Groups are found by walking runs of the sort order, so a result that
    /// belongs to a different competition must not be folded into its
    /// neighbour's.
    #[test]
    fn separate_groups_do_not_bleed_into_each_other() {
        let mut a = candidate("A", 501.0, true, 1);
        a.scoring.primary.main_score = 8.0;
        let mut b = candidate("B", 502.0, true, 2);
        b.scoring.primary.main_score = 3.0;

        let competed = compete_rows(vec![a, b]);
        assert_eq!(competed.len(), 2, "two groups, two survivors");
        assert!(competed.iter().any(|c| c == "A"));
        assert!(competed.iter().any(|c| c == "B"));
    }

    /// The pre-in-place competition: collect one winner per run into a new
    /// vec. Kept as the reference the in-place path must match bit for bit.
    fn reference_winners(sorted: Vec<ScoredCandidate>) -> Vec<ScoredCandidate> {
        let score_cmp = |a: &ScoredCandidate, b: &ScoredCandidate| {
            a.scoring
                .primary
                .rank()
                .partial_cmp(&b.scoring.primary.rank())
                .unwrap()
        };
        let group_lens: Vec<usize> = sorted
            .chunk_by(|a, b| a.scoring.identity.competes_with(&b.scoring.identity))
            .map(<[_]>::len)
            .collect();
        let mut members = sorted.into_iter();
        group_lens
            .into_iter()
            .map(|len| members.by_ref().take(len).max_by(score_cmp).unwrap())
            .collect()
    }

    type Key = (String, u64);
    type Event = (&'static str, Key, Option<Key>);

    fn key(scoring: &ScoringFields) -> Key {
        (
            format!("{:?}", scoring.identity.group),
            scoring.identity.precursor_mz.to_bits(),
        )
    }

    /// Every event in the order competition reports it.
    #[derive(Default)]
    struct Recorder(Vec<Event>);

    impl CompetitionEvents for Recorder {
        fn duplicate(&mut self, loser: &ScoringFields, kept: &ScoringFields) {
            self.0.push(("duplicate", key(loser), Some(key(kept))));
        }

        fn won(&mut self, winner: &ScoringFields) {
            self.0.push(("won", key(winner), None));
        }

        fn lost(&mut self, loser: &ScoringFields, winner: &ScoringFields) {
            self.0.push(("lost", key(loser), Some(key(winner))));
        }
    }

    /// The tracing scan competition used to run beside the selection: per
    /// group, the last maximum wins and every other member loses to it.
    fn reference_events(sorted: &[ScoredCandidate]) -> Vec<Event> {
        let mut events = Vec::with_capacity(sorted.len());
        for group in sorted.chunk_by(|a, b| a.scoring.identity.competes_with(&b.scoring.identity)) {
            let winner = group
                .iter()
                .max_by(|a, b| {
                    a.scoring
                        .primary
                        .rank()
                        .partial_cmp(&b.scoring.primary.rank())
                        .unwrap()
                })
                .unwrap();
            events.push(("won", key(&winner.scoring), None));
            for loser in group.iter().filter(|&row| !std::ptr::eq(row, winner)) {
                events.push(("lost", key(&loser.scoring), Some(key(&winner.scoring))));
            }
        }
        events
    }

    /// Many groups of 1-4 members with scores from a small set, so ties pick
    /// between distinct rows and a first-max/last-max mix-up would show.
    #[test]
    fn in_place_competition_matches_the_reference_path() {
        let mut state = 0x9e37_79b9_u32;
        let mut next = |bound: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 16) % bound
        };
        let mut rows = Vec::with_capacity(400);
        for group in 0..100 {
            for member in 0..=next(4) {
                let mut row = candidate(
                    &format!("PEP{group}X{member}"),
                    500.0 + f64::from(member),
                    member == 0,
                    group,
                );
                row.scoring.primary.main_score = f32::from(u8::try_from(next(3)).unwrap());
                rows.push(row);
            }
        }
        rows.sort_unstable_by_key(|row| row.scoring.identity.competition_key());

        let expected = reference_winners(rows.clone());
        let expected_events = reference_events(&rows);
        let mut events = Recorder::default();
        keep_competition_winners(&mut rows, &mut events);
        assert_eq!(rows.len(), 100);
        assert_eq!(format!("{rows:?}"), format!("{expected:?}"));
        assert_eq!(events.0, expected_events, "won/lost events, ties included");
        assert!(
            events.0.iter().filter(|event| event.0 == "lost").count() > 0,
            "the fixture has losers"
        );
    }
}
