//! What an experiment remembers of its runs, and how two parts of it add up.

use std::collections::btree_map::Entry as MapEntry;
use std::collections::{
    BTreeMap,
    BTreeSet,
};
use std::sync::Arc;

use serde::{
    Deserialize,
    Serialize,
};
use tims_stage::Location;
use timsseek::ml::TargetDecoy;
use timsseek::ml::qvalues::assign_qval;
use tracing::warn;

use super::MergeError;

/// A peptide counts as found in a run at or below this. It is held against the
/// q-value the run reports: in a search with an experiment's library, also that
/// of the experiment.
const FOUND_QVALUE: f32 = 0.01;

/// A peptide the experiment's runs scored. Runs are matched by it, not by
/// library ids: each run may have searched its own library.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Key {
    pub sequence: Arc<str>,
    pub charge: u8,
    pub is_target: bool,
}

/// One pooled run.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct Run {
    pub run_id: String,
    pub path: Location,
    pub timsseek_version: String,
    pub timsseek_git_sha: Option<String>,
    /// The retention time axis of the library it searched, as JSON.
    pub library_rt_axis: String,
}

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Best {
    pub score: f32,
    pub run_id: Arc<str>,
    /// On the library's axis; `None` in a run without an RT curve.
    pub library_rt: Option<f32>,
}

/// Mean and squared deviations, added without the values (Chan et al.).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Moments {
    pub count: u32,
    pub mean: f64,
    pub squares: f64,
}

impl Moments {
    pub fn of(value: f32) -> Self {
        Self {
            count: 1,
            mean: f64::from(value),
            squares: 0.0,
        }
    }

    fn combine(&mut self, other: Self) {
        let count = self.count + other.count;
        if count == 0 {
            return;
        }
        let [left, right, total] = [self.count, other.count, count].map(f64::from);
        let delta = other.mean - self.mean;
        self.mean += delta * right / total;
        self.squares += other.squares + delta * delta * left * right / total;
        self.count = count;
    }

    pub fn mean(&self) -> Option<f64> {
        (self.count > 0).then_some(self.mean)
    }

    pub fn deviation(&self) -> Option<f64> {
        (self.count > 1).then(|| (self.squares / f64::from(self.count - 1)).sqrt())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Entry {
    pub best: Best,
    pub n_runs_scored: u32,
    pub n_runs_passed: u32,
    /// Observed times on the library's axis, over the runs that passed.
    pub rt: Moments,
}

impl Entry {
    fn combine(&mut self, other: Self) {
        if other.best.beats(&self.best) {
            self.best = other.best;
        }
        self.n_runs_scored += other.n_runs_scored;
        self.n_runs_passed += other.n_runs_passed;
        self.rt.combine(other.rt);
    }
}

impl Best {
    /// Ties go to the first run by name, so the order of inputs is no matter.
    pub fn beats(&self, other: &Self) -> bool {
        self.score
            .total_cmp(&other.score)
            .then_with(|| other.run_id.cmp(&self.run_id))
            .is_gt()
    }
}

/// What a run says of a precursor.
pub(super) struct Observation {
    pub score: f32,
    /// As the run reports it.
    pub qvalue: f32,
    pub library_rt: Option<f32>,
}

/// A run while its results are read.
pub(super) struct OpenRun {
    run_id: Arc<str>,
    entries: BTreeMap<Key, Entry>,
}

impl OpenRun {
    pub fn new(run_id: &str) -> Self {
        Self {
            run_id: run_id.into(),
            entries: BTreeMap::new(),
        }
    }

    /// A library may list a precursor twice. The run counts once, by the better
    /// of the two.
    pub fn observe(&mut self, key: Key, seen: Observation) {
        let Observation {
            score,
            qvalue,
            library_rt,
        } = seen;
        let found = qvalue <= FOUND_QVALUE;
        let entry = Entry {
            best: Best {
                score,
                run_id: self.run_id.clone(),
                library_rt,
            },
            n_runs_scored: 1,
            n_runs_passed: u32::from(found),
            rt: library_rt
                .filter(|_| found)
                .map_or_else(Moments::default, Moments::of),
        };
        match self.entries.entry(key) {
            MapEntry::Vacant(slot) => {
                slot.insert(entry);
            }
            MapEntry::Occupied(mut slot) => {
                if entry.best.beats(&slot.get().best) {
                    slot.insert(entry);
                }
            }
        }
    }

    pub fn finish(self, run: Run) -> Pool {
        assert_eq!(*self.run_id, *run.run_id);
        Pool {
            entries: self.entries,
            runs: vec![run],
        }
    }
}

/// An experiment, or part of one.
#[derive(Debug, Default)]
pub(super) struct Pool {
    pub entries: BTreeMap<Key, Entry>,
    pub runs: Vec<Run>,
}

pub(super) struct Ranked<'a> {
    pub key: &'a Key,
    pub entry: &'a Entry,
    pub experiment_qvalue: f32,
}

impl Pool {
    /// # Errors
    /// If both hold a run of one name: its peptides would count twice.
    pub fn combine(&mut self, other: Self) -> Result<(), MergeError> {
        for run in &other.runs {
            if let Some(first) = self.runs.iter().find(|known| known.run_id == run.run_id) {
                return Err(MergeError::DuplicateRun {
                    run_id: run.run_id.clone(),
                    first: first.path.clone(),
                    second: run.path.clone(),
                });
            }
        }
        self.runs.extend(other.runs);
        for (key, entry) in other.entries {
            match self.entries.entry(key) {
                MapEntry::Vacant(slot) => {
                    slot.insert(entry);
                }
                MapEntry::Occupied(mut slot) => slot.get_mut().combine(entry),
            }
        }
        Ok(())
    }

    pub fn warn_about_mixed_runs(&self) {
        let versions: BTreeSet<_> = self
            .runs
            .iter()
            .map(|run| (&run.timsseek_version, &run.timsseek_git_sha))
            .collect();
        if versions.len() > 1 {
            warn!(
                "The runs were searched by {} timsseek builds",
                versions.len()
            );
        }
        let axes: BTreeSet<_> = self.runs.iter().map(|run| &run.library_rt_axis).collect();
        if axes.len() > 1 {
            warn!(
                "The runs' libraries state {} retention time scales; their times are averaged as if on one",
                axes.len()
            );
        }
    }
}

/// Every entry with its experiment q-value, by descending best score.
/// Decoys first among equal scores.
pub(super) fn rank(entries: &BTreeMap<Key, Entry>) -> Vec<Ranked<'_>> {
    let mut ranked: Vec<_> = entries.iter().collect();
    ranked.sort_by(|(left_key, left), (right_key, right)| {
        right
            .best
            .score
            .total_cmp(&left.best.score)
            .then_with(|| left_key.is_target.cmp(&right_key.is_target))
    });
    let mut scores: Vec<_> = ranked
        .iter()
        .map(|(key, entry)| {
            let label = if key.is_target {
                TargetDecoy::Target
            } else {
                TargetDecoy::Decoy
            };
            (f64::from(entry.best.score), label, 1.0)
        })
        .collect();
    assign_qval(&mut scores, |score| score.0 as f32);
    ranked
        .into_iter()
        .zip(scores)
        .map(|((key, entry), (_, _, experiment_qvalue))| Ranked {
            key,
            entry,
            experiment_qvalue,
        })
        .collect()
}

pub(super) fn count_targets(ranked: &[Ranked<'_>], qvalue: f32) -> usize {
    ranked
        .iter()
        .filter(|row| row.key.is_target && row.experiment_qvalue <= qvalue)
        .count()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn part(run_id: &str, rows: &[(&str, bool, f32, f32)]) -> Pool {
        let run_id: Arc<str> = run_id.into();
        let entries = rows.iter().map(|&(sequence, is_target, score, rt)| {
            (
                Key {
                    sequence: sequence.into(),
                    charge: 2,
                    is_target,
                },
                Entry {
                    best: Best {
                        score,
                        run_id: run_id.clone(),
                        library_rt: Some(rt),
                    },
                    n_runs_scored: 1,
                    n_runs_passed: 1,
                    rt: Moments::of(rt),
                },
            )
        });
        Pool {
            entries: entries.collect(),
            runs: vec![Run {
                run_id: run_id.to_string(),
                path: run_id.parse().unwrap(),
                timsseek_version: "0".into(),
                timsseek_git_sha: None,
                library_rt_axis: "null".into(),
            }],
        }
    }

    fn pooled(parts: impl IntoIterator<Item = Pool>) -> Pool {
        let mut pool = Pool::default();
        for part in parts {
            pool.combine(part).unwrap();
        }
        pool
    }

    #[test]
    fn pooling_merges_equals_pooling_runs() {
        let runs = || {
            [
                part("a", &[("AK", true, 3.0, 10.0), ("CK", true, 1.0, 5.0)]),
                part("b", &[("AK", true, 5.0, 13.0)]),
                part("c", &[("AK", true, 5.0, 16.0), ("CK", true, 2.0, 7.0)]),
            ]
        };
        let flat = pooled(runs());
        let [a, b, c] = runs();
        let nested = pooled([c, pooled([b, a])]);
        assert_eq!(flat.entries, nested.entries);

        let peptide = flat.entries.values().next().unwrap();
        assert_eq!(peptide.best.score, 5.0);
        assert_eq!(peptide.best.run_id.as_ref(), "b", "ties go by name");
        assert_eq!(peptide.rt.mean(), Some(13.0));
        assert_eq!(peptide.rt.deviation(), Some(3.0));
    }

    #[test]
    fn a_precursor_listed_twice_counts_once_by_its_better_score() {
        let key = || Key {
            sequence: "AK".into(),
            charge: 2,
            is_target: true,
        };
        let seen = |score, qvalue, rt| Observation {
            score,
            qvalue,
            library_rt: Some(rt),
        };
        let mut run = OpenRun::new("a");
        run.observe(key(), seen(1.0, 0.02, 5.0));
        run.observe(key(), seen(3.0, 0.01, 7.0));
        run.observe(key(), seen(2.0, 0.01, 9.0));
        let entry = &run.entries[&key()];
        assert_eq!((entry.best.score, entry.best.library_rt), (3.0, Some(7.0)));
        assert_eq!((entry.n_runs_scored, entry.n_runs_passed), (1, 1));
        assert_eq!(entry.rt, Moments::of(7.0));
    }

    #[test]
    fn a_run_given_twice_is_an_error() {
        let mut pool = part("a", &[]);
        let error = pool.combine(part("a", &[])).unwrap_err().to_string();
        assert!(error.contains("\"a\""), "{error}");
    }

    #[test]
    fn experiment_qvalues_count_decoys_over_the_best_scores() {
        let pool = part(
            "a",
            &[
                ("AK", true, 9.0, 1.0),
                ("CK", true, 8.0, 1.0),
                ("DK", false, 7.0, 1.0),
                ("EK", true, 6.0, 1.0),
            ],
        );
        let qvalues: Vec<_> = rank(&pool.entries)
            .iter()
            .map(|row| row.experiment_qvalue)
            .collect();
        // (decoys + 1) / targets, then the lowest from there down.
        assert_eq!(qvalues, [0.5, 0.5, 2.0 / 3.0, 2.0 / 3.0]);
    }
}
