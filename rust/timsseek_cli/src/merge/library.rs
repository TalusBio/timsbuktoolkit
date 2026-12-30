//! The library an experiment is searched again with.
//!
//! | entry | predicted | experiment q-value |
//! |---|---|---|
//! | a peptide that passed | all of it | yes |
//! | a new decoy for it | all of it | |
//! | a decoy that passed | all of it | |
//!
//! A new decoy stands in for a real peptide that is not in the run. It cannot
//! stand in for a wrong one: those got here because a run has something that
//! looks like them, and will be found there again. The decoys that passed got
//! here the same way.

use std::collections::{
    HashMap,
    HashSet,
};
use std::fs::File;
use std::io::{
    BufWriter,
    Write,
};
use std::path::Path;

use anyhow::{
    Context,
    Result,
};
use msspeculator_core::peptide::Peptide;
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
use timsseek::models::{
    DecoyPolicy,
    LoadPolicy,
};
use tracing::warn;

use super::pool::{
    Ranked,
    Run,
};
use crate::build_library::{
    ResolvedPrediction,
    predict_peptides,
};

#[derive(Debug, Default, Serialize, Deserialize)]
pub(super) struct LibraryCounts {
    pub targets: usize,
    pub decoys: usize,
    /// Of `decoys`, those that passed and are no peptide's new decoy.
    pub decoys_passed: usize,
}

/// What passed, by the predictor's notation, `PEPTIDEK/2`.
#[derive(Default)]
struct Passed {
    /// With their experiment q-values.
    targets: HashMap<String, f32>,
    decoys: HashSet<String>,
}

/// Predict and write the peptides at or below `cut`, if there are any.
pub(super) fn write(
    path: &Path,
    ranked: &[Ranked<'_>],
    cut: f32,
    prediction: &ResolvedPrediction,
    runs: &[Run],
) -> Result<LibraryCounts> {
    let Passed {
        targets,
        mut decoys,
    } = passed(ranked, cut);
    // Nothing to predict, but the runs can still be merged with others.
    if targets.is_empty() {
        warn!(
            "No library: no peptide passes {}% experiment FDR",
            cut * 100.0
        );
        return Ok(LibraryCounts::default());
    }
    let predicted = predict(targets.keys(), NewDecoys::Yes, prediction)?;
    let geometry = predicted.geometry();

    let mut facts = vec![
        Fact::new("runs", runs.len()),
        Fact::new("library_qvalue", cut),
        Fact::new("model", &prediction.model),
        Fact::new("min_intensity", prediction.min_intensity),
    ];
    if let Some(max_fragments) = prediction.max_fragments {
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
    let mut writer =
        LibraryWriter::create(path, &header).with_context(|| path.display().to_string())?;
    let mut counts = LibraryCounts::default();
    for row in geometry.rows() {
        let notation = geometry.output_id(row).to_string();
        // Already in the library, under either label.
        decoys.remove(&notation);
        let kind = if geometry.is_decoy(row) {
            counts.decoys += 1;
            Kind::Decoy
        } else {
            counts.targets += 1;
            Kind::Target {
                experiment_qvalue: targets[&notation],
            }
        };
        writer.write(&Entry {
            predicted: &predicted,
            row,
            kind,
        })?;
    }
    if !decoys.is_empty() {
        let predicted = predict(decoys.iter(), NewDecoys::No, prediction)?;
        for row in predicted.geometry().rows() {
            counts.decoys += 1;
            counts.decoys_passed += 1;
            writer.write(&Entry {
                predicted: &predicted,
                row,
                kind: Kind::Decoy,
            })?;
        }
    }
    writer.finish()?;
    Ok(counts)
}

fn passed(ranked: &[Ranked<'_>], cut: f32) -> Passed {
    let mut passed = Passed::default();
    let mut implicit = 0usize;
    let mut unpredictable = 0usize;
    for row in ranked.iter().filter(|row| row.experiment_qvalue <= cut) {
        if is_labelled_decoy(&row.key.sequence) {
            implicit += 1;
            continue;
        }
        let charge = row.key.charge;
        let peptide = Peptide::parse(&row.key.sequence)
            .and_then(|peptide| peptide.validate_mod_specs().map(|()| peptide))
            .and_then(|peptide| peptide.precursor_mz(i64::from(charge)).map(|_| peptide));
        let Ok(peptide) = peptide else {
            unpredictable += 1;
            continue;
        };
        let notation = format!("{}/{charge}", peptide.modified_sequence());
        if row.key.is_target {
            // Ranked by score, so the first of two spellings is the better one.
            let qvalue = row.experiment_qvalue;
            passed.targets.entry(notation).or_insert(qvalue);
        } else {
            passed.decoys.insert(notation);
        }
    }
    if implicit > 0 {
        warn!(
            "{implicit} mass-shifted decoys passed and cannot be predicted; without them the \
             next search underestimates its error rate"
        );
    }
    if unpredictable > 0 {
        warn!("Left out {unpredictable} peptides the model cannot read");
    }
    passed
}

/// Whether each predicted peptide gets a decoy, its interior reversed.
#[derive(Clone, Copy, PartialEq)]
enum NewDecoys {
    Yes,
    No,
}

// TODO: predict into memory, once the predictor can.
fn predict<'a>(
    notations: impl Iterator<Item = &'a String>,
    decoys: NewDecoys,
    prediction: &ResolvedPrediction,
) -> Result<ReferenceLibrary> {
    let scratch = tempfile::tempdir()?;
    let table = scratch.path().join("peptides.tsv");
    let mut notations: Vec<_> = notations.collect();
    notations.sort_unstable();
    let mut out = BufWriter::new(File::create_new(&table)?);
    writeln!(out, "proforma\tprotein_ids")?;
    for notation in notations {
        // TODO: proteins, once results carry them. The predictor needs a name.
        writeln!(out, "{notation}\tunknown")?;
    }
    out.flush()?;
    let library = scratch.path().join("predicted.mzspeclib.txt.gz");
    let prediction = ResolvedPrediction {
        decoys: decoys == NewDecoys::Yes,
        ..prediction.clone()
    };
    predict_peptides(&table, &library, &prediction).map_err(|error| anyhow::anyhow!("{error}"))?;
    let policy = LoadPolicy {
        decoys: DecoyPolicy::Never,
        ..LoadPolicy::default()
    };
    ReferenceLibrary::from_file(&library, policy)
        .map_err(|error| anyhow::anyhow!("read the predicted library: {error:?}"))
}

#[derive(Clone, Copy)]
enum Kind {
    Target { experiment_qvalue: f32 },
    Decoy,
}

/// A predicted peptide or decoy.
struct Entry<'a> {
    predicted: &'a ReferenceLibrary,
    row: RowIdx,
    kind: Kind,
}

impl LibraryEntry for Entry<'_> {
    fn name(&self) -> SourceId<'_> {
        self.predicted.geometry().output_id(self.row)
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
        match self.kind {
            Kind::Target { .. } => false,
            Kind::Decoy => true,
        }
    }

    fn decoy_group(&self) -> Option<u64> {
        match self.predicted.geometry().decoy_group(self.row) {
            SourceId::Numeric(group) => Some(group),
            // Its own id: it was predicted without a partner.
            SourceId::Text(_) => None,
        }
    }

    fn experiment_qvalue(&self) -> Option<f32> {
        match self.kind {
            Kind::Target { experiment_qvalue } => Some(experiment_qvalue),
            Kind::Decoy => None,
        }
    }

    fn peaks(&self) -> impl ExactSizeIterator<Item = LibraryPeak> {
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
        let peptide = "AAAGEFADDPC[UNIMOD:4]SSVK";
        let rows = [
            (peptide, true, 41.5, 0.01),
            // The new decoy of the first; it passed too, and is there once.
            ("AVSSC[UNIMOD:4]PDDAFEGAAK", false, 12.25, 0.03),
            // Its peptide did not pass.
            ("LGEYGFQNALIVR", false, 33.0, 0.02),
            ("[-14.01565|INFO:decoy]?LVNELTEFAK", false, 10.0, 0.02),
            ("YLYEIARR", true, 55.0, 0.3),
            // No mass, so no prediction.
            ("AAXGEFK", true, 20.0, 0.01),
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
        let prediction = crate::build_library::resolve_search_prediction("".into(), None);
        let counts = write(&path, &ranked, 0.05, &prediction, &[]).unwrap();
        assert_eq!(
            (counts.targets, counts.decoys, counts.decoys_passed),
            (1, 2, 1)
        );

        let written = ReferenceLibrary::from_file(&path, LoadPolicy::default()).unwrap();
        let geometry = written.geometry();
        let kinds: Vec<_> = geometry
            .rows()
            .map(|row| {
                let name = geometry.output_id(row).to_string();
                (
                    name,
                    geometry.is_decoy(row),
                    geometry.experiment_qvalue(row),
                )
            })
            .collect();
        let expected = [
            (peptide, false, Some(0.01)),
            ("AVSSC[UNIMOD:4]PDDAFEGAAK", true, None),
            ("LGEYGFQNALIVR", true, None),
        ];
        let expected = expected.map(|(name, is_decoy, q)| (format!("{name}/2"), is_decoy, q));
        assert_eq!(kinds, expected);
        let groups: Vec<_> = geometry
            .rows()
            .map(|row| geometry.decoy_group(row))
            .collect();
        assert_eq!(groups[0], groups[1]);
        assert_ne!(groups[0], groups[2]);

        // All else is what the model says, for each of the three.
        let names = kinds.iter().map(|(name, ..)| name);
        let model = predict(names, NewDecoys::No, &prediction).unwrap();
        let predicted = model.geometry();
        assert_eq!(geometry.rt_axis(), predicted.rt_axis());
        for row in geometry.rows() {
            let id = geometry.output_id(row);
            let mut rows = predicted.rows();
            let original = rows.find(|&other| predicted.output_id(other) == id);
            let original = original.unwrap();
            assert_eq!(geometry.precursor_mz(row), predicted.precursor_mz(original));
            assert_eq!(geometry.library_rt(row), predicted.library_rt(original));
            assert_eq!(geometry.mobility(row), predicted.mobility(original));
            assert_eq!(geometry.frag_labels(row), predicted.frag_labels(original));
            assert_eq!(
                written.fragment_intensities()[geometry.frag_range(row)],
                model.fragment_intensities()[predicted.frag_range(original)]
            );
        }
    }
}
