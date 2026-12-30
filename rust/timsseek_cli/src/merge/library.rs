//! The library an experiment is searched again with.
//!
//! Every peptide that passed is predicted again, with a new decoy: spectrum,
//! retention time and mobility, by the same model for both. From the experiment
//! comes only the peptide's q-value.
//!
//! The two q-values of the next search answer two questions: the experiment's,
//! whether the peptide is real; the run's, against the new decoys, whether it is
//! in that run.

use std::collections::HashMap;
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
use timsquery::chemistry::analyte::PeptideRef;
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
}

/// The experiment q-values of the peptides that passed, by the predictor's
/// notation, `PEPTIDEK/2`.
type Passed = HashMap<String, f32>;

/// Predict and write the peptides at or below `cut`, if there are any.
pub(super) fn write(
    path: &Path,
    ranked: &[Ranked<'_>],
    cut: f32,
    prediction: &ResolvedPrediction,
    runs: &[Run],
) -> Result<LibraryCounts> {
    let passed = passed(ranked, cut);
    // Nothing to predict, but the runs can still be merged with others.
    if passed.is_empty() {
        warn!(
            "No library: no peptide passes {}% experiment FDR",
            cut * 100.0
        );
        return Ok(LibraryCounts::default());
    }
    let predicted = predict(&passed, prediction)?;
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
    let mut counts = LibraryCounts::default();
    let mut writer =
        LibraryWriter::create(path, &header).with_context(|| path.display().to_string())?;
    for row in geometry.rows() {
        let experiment_qvalue = if geometry.is_decoy(row) {
            counts.decoys += 1;
            None
        } else {
            counts.targets += 1;
            let notation = geometry.output_id(row).to_string();
            Some(passed[&notation])
        };
        writer.write(&Entry {
            predicted: &predicted,
            row,
            experiment_qvalue,
        })?;
    }
    writer.finish()?;
    Ok(counts)
}

fn passed(ranked: &[Ranked<'_>], cut: f32) -> Passed {
    let mut passed = Passed::new();
    let mut unpredictable = 0usize;
    for row in ranked {
        if !row.key.is_target || row.experiment_qvalue > cut {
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
        // Ranked by score, so the first of two spellings is the better one.
        passed
            .entry(format!("{}/{charge}", peptide.modified_sequence()))
            .or_insert(row.experiment_qvalue);
    }
    if unpredictable > 0 {
        warn!("Left out {unpredictable} peptides the model cannot read");
    }
    passed
}

/// The peptides and their decoys, as the model predicts them.
// TODO: predict into memory, once the predictor can.
fn predict(passed: &Passed, prediction: &ResolvedPrediction) -> Result<ReferenceLibrary> {
    let scratch = tempfile::tempdir()?;
    let table = scratch.path().join("peptides.tsv");
    let mut notations: Vec<_> = passed.keys().collect();
    notations.sort_unstable();
    let mut out = BufWriter::new(File::create_new(&table)?);
    writeln!(out, "proforma\tprotein_ids")?;
    for notation in notations {
        // TODO: proteins, once results carry them. The predictor needs a name.
        writeln!(out, "{notation}\tunknown")?;
    }
    out.flush()?;
    let library = scratch.path().join("predicted.mzspeclib.txt.gz");
    let with_decoys = ResolvedPrediction {
        decoys: true,
        ..prediction.clone()
    };
    predict_peptides(&table, &library, &with_decoys).map_err(|error| anyhow::anyhow!("{error}"))?;
    let policy = LoadPolicy {
        decoys: DecoyPolicy::Never,
        ..LoadPolicy::default()
    };
    ReferenceLibrary::from_file(&library, policy)
        .map_err(|error| anyhow::anyhow!("read the predicted library: {error:?}"))
}

/// A predicted peptide or decoy.
struct Entry<'a> {
    predicted: &'a ReferenceLibrary,
    row: RowIdx,
    /// `None` for a decoy.
    experiment_qvalue: Option<f32>,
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
        self.predicted.geometry().is_decoy(self.row)
    }

    fn decoy_group(&self) -> Option<u64> {
        match self.predicted.geometry().decoy_group(self.row) {
            SourceId::Numeric(group) => Some(group),
            SourceId::Text(_) => unreachable!("the predictor numbers its decoy groups"),
        }
    }

    fn experiment_qvalue(&self) -> Option<f32> {
        self.experiment_qvalue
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
    fn peptides_that_passed_are_predicted_with_a_new_decoy() {
        let peptide = "AAAGEFADDPC[UNIMOD:4]SSVK";
        let rows = [
            (peptide, true, 41.5, 0.01),
            // Decoys that passed are not carried over, whatever their kind.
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
        assert_eq!((counts.targets, counts.decoys), (1, 1));

        let written = ReferenceLibrary::from_file(&path, LoadPolicy::default()).unwrap();
        let passed = passed(&ranked, 0.05);
        let predicted = predict(&passed, &prediction).unwrap();
        let (geometry, expected) = (written.geometry(), predicted.geometry());
        assert_eq!(geometry.rt_axis(), expected.rt_axis());
        assert_eq!(geometry.n_rows(), 2);
        for (row, original) in geometry.rows().zip(expected.rows()) {
            assert_eq!(geometry.output_id(row), expected.output_id(original));
            assert_eq!(geometry.is_decoy(row), expected.is_decoy(original));
            assert_eq!(geometry.decoy_group(row), expected.decoy_group(original));
            assert_eq!(geometry.mobility(row), expected.mobility(original));
            assert_eq!(geometry.library_rt(row), expected.library_rt(original));
            assert_eq!(geometry.frag_labels(row), expected.frag_labels(original));
            let qvalue = if geometry.is_decoy(row) {
                None
            } else {
                assert_eq!(geometry.output_id(row).to_string(), format!("{peptide}/2"));
                Some(0.01)
            };
            assert_eq!(geometry.experiment_qvalue(row), qvalue);
        }
        assert_eq!(
            written.fragment_intensities(),
            predicted.fragment_intensities()
        );
    }
}
