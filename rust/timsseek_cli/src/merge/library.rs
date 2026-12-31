//! The library an experiment is searched again with.
//!
//! | entry | predicted | experiment q-value |
//! |---|---|---|
//! | a peptide that passed | all of it | yes |
//! | a new decoy for it | all of it | |
//! | a decoy that passed | all of it | yes |
//!
//! A new decoy stands in for a real peptide that is not in the run. It cannot
//! stand in for a wrong one: those got here because a run has something that
//! looks like them, and will be found there again. The decoys that passed got
//! here the same way.

use std::collections::BTreeMap;
use std::path::Path;

use msspeculator_core::artifact::Config;
use msspeculator_core::peptide::Peptide;
use msspeculator_inference::{
    DecoyGroup,
    Decoys,
    GroupMembers,
    PeptideEntry,
    ResolvedPrediction,
};
use serde::{
    Deserialize,
    Serialize,
};
use timsquery::LibraryRT;
use timsquery::chemistry::analyte::{
    PeptideRef,
    is_labelled_decoy,
};
use timsquery::models::{
    RowIdx,
    SourceId,
};
use timsquery::serde::{
    Fact,
    LibraryEntry,
    LibraryHeader,
    LibraryPeak,
    LibraryWriter,
    SpectraOrigin,
};
use timsseek::ReferenceLibrary;
use tracing::warn;

use super::MergeError;
use super::pool::{
    Ranked,
    Run,
};
use crate::build_library::{
    model_limits,
    predict_peptides,
};
use crate::errors::CliError;

#[derive(Debug, Default, Serialize, Deserialize)]
pub(super) struct LibraryCounts {
    pub targets: usize,
    pub decoys: usize,
    /// Of `decoys`, those that passed; the others are new.
    pub decoys_passed: usize,
}

struct Hit {
    peptide: Peptide,
    charge: u8,
    experiment_qvalue: f32,
}

/// Spelled by msspeculator: a results file and the predicted library order two
/// modifications of a residue as timsquery does.
#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct Precursor {
    sequence: String,
    charge: u8,
}

impl Precursor {
    fn new(peptide: &Peptide, charge: u8) -> Self {
        Self {
            sequence: peptide.modified_sequence(),
            charge,
        }
    }
}

#[derive(Default)]
struct Passed {
    targets: BTreeMap<Precursor, Hit>,
    decoys: BTreeMap<Precursor, Hit>,
}

/// Predict and write the peptides at or below `cut`, if there are any.
pub(super) fn write(
    path: &Path,
    ranked: &[Ranked<'_>],
    cut: f32,
    settings: &ResolvedPrediction,
    runs: &[Run],
) -> Result<LibraryCounts, CliError> {
    let limits = model_limits(settings)?;
    let Passed {
        targets,
        mut decoys,
    } = passed(ranked, cut, &limits);
    // Nothing to predict, but the runs can still be merged with others.
    if targets.is_empty() {
        warn!(
            "No library: no peptide passes {}% experiment FDR",
            cut * 100.0
        );
        return Ok(LibraryCounts::default());
    }
    decoys.retain(|precursor, _| !targets.contains_key(precursor));
    let groups: Vec<_> = (targets.values().map(|hit| hit.group(GroupMembers::Target)))
        .chain(decoys.values().map(|hit| hit.group(GroupMembers::Decoy)))
        .collect();
    let mut settings = settings.clone();
    if settings.decoys == Decoys::None {
        settings.decoys = Decoys::PseudoReverse;
    }
    let predicted = predict_peptides(&groups, &settings)?.library;
    let geometry = predicted.geometry();

    let mut facts = vec![
        Fact::new("runs", runs.len()),
        Fact::new("library_qvalue", cut),
        Fact::new("model", settings.model.spec()),
        Fact::new("min_intensity", settings.min_intensity),
    ];
    if let Some(max_fragments) = settings.max_fragments {
        facts.push(Fact::new("max_fragments", max_fragments));
    }
    if let Some(sha) = option_env!("TIMSSEEK_GIT_SHA") {
        facts.push(Fact::new("timsseek_git_sha", sha));
    }
    let header = LibraryHeader {
        name: "timsseek experiment",
        description: "Peptides found in an experiment, and their decoys, as predicted",
        software_version: env!("CARGO_PKG_VERSION"),
        spectra: SpectraOrigin::Predicted,
        rt_axis: geometry.rt_axis(),
        facts: &facts,
    };
    let failed = |source: std::io::Error| MergeError::write(path, source);
    let mut writer = LibraryWriter::create(path, &header).map_err(failed)?;
    for row in geometry.rows() {
        let peptide = geometry.analyte(row).peptide.known();
        let sequence = peptide
            .and_then(|peptide| peptide.sequence())
            .expect("only peptides are predicted");
        let peptide = Peptide::parse(&sequence).expect("the model took this peptide");
        let precursor = Precursor::new(&peptide, geometry.charge(row));
        let is_decoy = geometry.is_decoy(row);
        let hit = if is_decoy {
            decoys.get(&precursor)
        } else {
            Some(&targets[&precursor])
        };
        let entry = Entry {
            predicted: &predicted,
            row,
            is_decoy,
            experiment_qvalue: hit.map(|hit| hit.experiment_qvalue),
        };
        writer.write(&entry).map_err(failed)?;
    }
    writer.finish().map_err(failed)?;
    Ok(LibraryCounts {
        targets: targets.len(),
        decoys: geometry.n_rows() - targets.len(),
        decoys_passed: decoys.len(),
    })
}

impl Hit {
    fn group<'a>(&'a self, members: fn(PeptideEntry<'a>) -> GroupMembers<'a>) -> DecoyGroup<'a> {
        DecoyGroup {
            charge: i64::from(self.charge),
            members: members(PeptideEntry {
                peptide: &self.peptide,
                // TODO: proteins, once results carry them.
                proteins: &[""; 0],
            }),
        }
    }
}

fn passed(ranked: &[Ranked<'_>], cut: f32, limits: &Config) -> Passed {
    let mut passed = Passed::default();
    let mut implicit = 0usize;
    let mut unpredictable = 0usize;
    for row in ranked.iter().filter(|row| row.experiment_qvalue <= cut) {
        if is_labelled_decoy(&row.key.sequence) {
            implicit += 1;
            continue;
        }
        let charge = row.key.charge;
        let peptide = Peptide::parse(&row.key.sequence).and_then(|peptide| {
            peptide.residue_masses()?;
            limits.check_precursor(&peptide, i64::from(charge))?;
            Ok(peptide)
        });
        let Ok(peptide) = peptide else {
            unpredictable += 1;
            continue;
        };
        let kind = if row.key.is_target {
            &mut passed.targets
        } else {
            &mut passed.decoys
        };
        // Ranked by score, so the first of two spellings is the better one.
        let precursor = Precursor::new(&peptide, charge);
        kind.entry(precursor).or_insert(Hit {
            peptide,
            charge,
            experiment_qvalue: row.experiment_qvalue,
        });
    }
    if implicit > 0 {
        warn!(
            "{implicit} mass-shifted decoys passed and cannot be predicted; without them the \
             next search underestimates its error rate"
        );
    }
    if unpredictable > 0 {
        warn!("Left out {unpredictable} peptides the model cannot predict");
    }
    passed
}

/// A predicted peptide or decoy.
struct Entry<'a> {
    predicted: &'a ReferenceLibrary,
    row: RowIdx,
    is_decoy: bool,
    /// `None` for a new decoy.
    experiment_qvalue: Option<f32>,
}

impl LibraryEntry for Entry<'_> {
    fn name(&self) -> SourceId<'_> {
        self.predicted.geometry().library_id(self.row)
    }

    fn peptide(&self) -> PeptideRef<'_> {
        let analyte = self.predicted.geometry().analyte(self.row);
        analyte
            .peptide
            .known()
            .expect("only peptides are predicted")
    }

    fn charge(&self) -> u8 {
        self.predicted.geometry().charge(self.row)
    }

    fn precursor_mz(&self) -> f64 {
        self.predicted.geometry().precursor_mz(self.row)
    }

    fn library_rt(&self) -> Option<LibraryRT<f32>> {
        self.predicted.geometry().library_rt(self.row)
    }

    fn mobility_ook0(&self) -> Option<f32> {
        self.predicted.geometry().mobility(self.row)
    }

    fn is_decoy(&self) -> bool {
        self.is_decoy
    }

    fn decoy_group(&self) -> Option<u64> {
        match self.predicted.geometry().decoy_group(self.row) {
            SourceId::Numeric(group) => Some(group),
            // Its name, when no two entries of the library are a pair.
            SourceId::Text(_) => None,
        }
    }

    fn experiment_qvalue(&self) -> Option<f32> {
        self.experiment_qvalue
    }

    fn peaks(&self) -> impl Iterator<Item = LibraryPeak> {
        let geometry = self.predicted.geometry();
        let intensities = &self.predicted.fragment_intensities()[geometry.frag_range(self.row)];
        geometry
            .frag_labels(self.row)
            .iter()
            .zip(geometry.frag_mzs(self.row))
            .zip(intensities)
            .map(|((&ion, &mz), &intensity)| LibraryPeak { ion, mz, intensity })
    }
}

#[cfg(test)]
mod tests {
    use super::super::pool::{
        Best,
        Entry as Pooled,
        Key,
        Moments,
    };
    use super::*;

    #[test]
    fn everything_that_passed_is_predicted_again() {
        // The model's crate and the library order two modifications of a residue differently.
        let peptide = "AAAGEFADDPC[UNIMOD:4][UNIMOD:35]SSVK";
        let rows = [
            (peptide, true, 41.5, 0.01),
            // Reverses the first, which gets no other decoy.
            ("AVSSC[UNIMOD:4][UNIMOD:35]PDDAFEGAAK", false, 12.25, 0.03),
            ("SLHTLFGDK", true, 20.0, 0.04),
            // Its peptide did not pass.
            ("LGEYGFQNALIVR", false, 33.0, 0.02),
            ("[-14.01565|INFO:decoy]?LVNELTEFAK", false, 10.0, 0.02),
            ("YLYEIARR", true, 55.0, 0.3),
            // No mass, and too long for the model.
            ("AAXGEFK", true, 20.0, 0.01),
            (&"A".repeat(80), true, 20.0, 0.01),
        ];
        let pooled: Vec<_> = rows
            .iter()
            .map(|&(sequence, is_target, rt, q)| {
                let key = Key {
                    sequence: sequence.into(),
                    charge: 2,
                    is_target,
                };
                let entry = Pooled {
                    best: Best {
                        score: 1.0 - q,
                        run_id: "a".into(),
                        library_rt: Some(rt),
                    },
                    n_runs_scored: 1,
                    n_runs_passed: 1,
                    rt: Moments::of(rt),
                };
                (key, entry, q)
            })
            .collect();
        let ranked: Vec<_> = pooled
            .iter()
            .map(|(key, entry, q)| Ranked {
                key,
                entry,
                experiment_qvalue: *q,
            })
            .collect();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("experiment.mzspeclib.txt.gz");
        let settings = crate::build_library::resolve_prediction(Default::default()).unwrap();
        let counts = write(&path, &ranked, 0.05, &settings, &[]).unwrap();
        assert_eq!(
            (counts.targets, counts.decoys, counts.decoys_passed),
            (2, 3, 2)
        );

        let written =
            ReferenceLibrary::from_file(&path, timsseek::models::LoadPolicy::default()).unwrap();
        let geometry = written.geometry();
        let kinds: Vec<_> = geometry
            .rows()
            .map(|row| {
                let name = geometry.library_id(row).to_string();
                (
                    name,
                    geometry.is_decoy(row),
                    geometry.experiment_qvalue(row),
                )
            })
            .collect();
        let mut sorted = kinds.clone();
        sorted.sort_by(|a, b| a.0.cmp(&b.0));
        let expected = [
            (peptide, false, Some(0.01)),
            ("AVSSC[UNIMOD:4][UNIMOD:35]PDDAFEGAAK", true, Some(0.03)),
            ("LGEYGFQNALIVR", true, Some(0.02)),
            ("SDGFLTHLK", true, None),
            ("SLHTLFGDK", false, Some(0.04)),
        ];
        let expected = expected.map(|(name, is_decoy, q)| (format!("{name}/2"), is_decoy, q));
        assert_eq!(sorted, expected);
        let rows: Vec<_> = geometry.rows().collect();
        let group = |name: &str| {
            let index = kinds.iter().position(|kind| kind.0 == name).unwrap();
            geometry.decoy_group(rows[index])
        };
        assert_eq!(group("SDGFLTHLK/2"), group("SLHTLFGDK/2"));
        assert_ne!(group(&expected[0].0), group(&expected[1].0));

        // Those two alone: a library without a single pair.
        let unpaired = dir.path().join("unpaired.mzspeclib.txt.gz");
        let counts = write(&unpaired, &ranked[..2], 0.05, &settings, &[]).unwrap();
        assert_eq!((counts.targets, counts.decoys), (1, 1));

        // All else is what the model says.
        let hits = kinds.iter().map(|(name, ..)| Hit {
            peptide: Peptide::parse(name.strip_suffix("/2").unwrap()).unwrap(),
            charge: 2,
            experiment_qvalue: 0.0,
        });
        let hits: Vec<_> = hits.collect();
        let groups: Vec<_> = (hits.iter().map(|hit| hit.group(GroupMembers::Decoy))).collect();
        let model = predict_peptides(&groups, &settings).unwrap().library;
        let predicted = model.geometry();
        let peaks = |library, row| {
            let entry = Entry {
                predicted: library,
                row,
                is_decoy: false,
                experiment_qvalue: None,
            };
            let mut peaks: Vec<_> = entry.peaks().collect();
            peaks.sort_by(|a, b| a.mz.total_cmp(&b.mz));
            peaks
        };
        assert_eq!(geometry.rt_axis(), predicted.rt_axis());
        for row in geometry.rows() {
            let id = geometry.library_id(row);
            let mut rows = predicted.rows();
            let original = rows.find(|&other| predicted.library_id(other) == id);
            let original = original.unwrap();
            assert_eq!(geometry.precursor_mz(row), predicted.precursor_mz(original));
            assert_eq!(geometry.library_rt(row), predicted.library_rt(original));
            assert_eq!(geometry.mobility(row), predicted.mobility(original));
            assert_eq!(peaks(&written, row), peaks(&model, original));
        }
    }
}
