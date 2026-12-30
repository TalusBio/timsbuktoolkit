//! The library an experiment is searched again with.
//!
//! Every spectrum is predicted. What the experiment adds is where to look and
//! how sure it is:
//!
//! | entry | retention time |
//! |---|---|
//! | peptide that passed | observed |
//! | its decoy | predicted, or observed if the decoy passed by itself |
//! | decoy that passed, its peptide did not | observed |
//!
//! Decoys that passed stand in for the wrong peptides that passed with them.

use std::collections::HashMap;
use std::fs::File;
use std::io::{
    BufRead,
    BufReader,
    BufWriter,
    Write,
};
use std::path::Path;

use anyhow::{
    Context,
    Result,
};
use flate2::Compression;
use flate2::read::GzDecoder;
use flate2::write::GzEncoder;
use msspeculator_core::peptide::Peptide;
use serde::{
    Deserialize,
    Serialize,
};
use timsquery::chemistry::analyte::is_labelled_decoy;
use tracing::{
    info,
    warn,
};

use super::pool::{
    Ranked,
    Run,
};
use crate::build_library::{
    ResolvedPrediction,
    predict_peptides,
};

const NAME: &str = "MS:1003061|library spectrum name=";
const LIBRARY_NAME: &str = "MS:1003188|library name=";
const NORMALIZED_RT: &str = "MS:1000896|normalized retention time=";
const PROTEIN: &str = "MS:1000885|protein accession=";
const DECOY: &str = "MS:1003212|library attribute set name=Decoy";
const ATTRIBUTE_NAME: &str = "MS:1003275|other attribute name=";
const ATTRIBUTE_VALUE: &str = "MS:1003276|other attribute value=";
const DECOY_GROUP: &str = "msspeculator:decoy_group";
/// Predictor facts about the temporary files the prediction went through.
const TEMPORARY: [&str; 4] = [
    "msspeculator:inputs.sequence.path",
    "msspeculator:inputs.sequence.blake2b_256",
    "msspeculator:output.path",
    "msspeculator:output.compressed",
];

#[derive(Debug, Default, Serialize, Deserialize)]
pub(super) struct LibraryCounts {
    pub targets: usize,
    pub decoys: usize,
    /// Of `decoys`, those that passed by themselves.
    pub decoys_passed: usize,
}

/// What the experiment knows about one charged peptide.
#[derive(Clone, Copy)]
struct Observed {
    library_rt: Option<f64>,
    experiment_qvalue: f32,
}

/// Observed peptides by the predictor's notation, `PEPTIDEK/2`.
type Notations = HashMap<String, Observed>;

/// Predict and write the peptides at or below `cut`, if there are any.
pub(super) fn write(
    path: &Path,
    ranked: &[Ranked<'_>],
    cut: f32,
    mut prediction: ResolvedPrediction,
    runs: &[Run],
) -> Result<LibraryCounts> {
    let mut targets = Notations::new();
    let mut decoys = Notations::new();
    let mut implicit = 0usize;
    let mut unpredictable = 0usize;
    for row in ranked.iter().filter(|row| row.experiment_qvalue <= cut) {
        let sequence = row.key.sequence.as_ref();
        if is_labelled_decoy(sequence) {
            implicit += 1;
            continue;
        }
        let peptide = Peptide::parse(sequence)
            .and_then(|peptide| peptide.validate_mod_specs().map(|()| peptide))
            .and_then(|peptide| {
                peptide.precursor_mz(i64::from(row.key.charge))?;
                Ok(peptide)
            });
        let Ok(peptide) = peptide else {
            unpredictable += 1;
            continue;
        };
        let side = if row.key.is_target {
            &mut targets
        } else {
            &mut decoys
        };
        // Ranked by score, so the first of two spellings is the better one.
        side.entry(format!(
            "{}/{}",
            peptide.modified_sequence(),
            row.key.charge
        ))
        .or_insert(Observed {
            library_rt: row.entry.library_rt(),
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
        warn!("Left out {unpredictable} peptides the model cannot read");
    }
    // Nothing to predict, but the runs can still be merged with others.
    if targets.is_empty() {
        warn!(
            "No library: no peptide passes {}% experiment FDR",
            cut * 100.0
        );
        return Ok(LibraryCounts::default());
    }
    // One library may use as a decoy what another has as a peptide.
    decoys.retain(|notation, _| !targets.contains_key(notation));

    let scratch = tempfile::tempdir_in(path.parent().expect("the library lies in the output"))?;
    let file = BufWriter::new(File::create_new(path).with_context(|| path.display().to_string())?);
    let mut writer = LibraryWriter {
        out: GzEncoder::new(file, Compression::default()),
        counts: LibraryCounts::default(),
        last_group: 0,
    };

    prediction.decoys = true;
    let mut paired = predict(scratch.path(), "paired", &targets, &prediction)?;
    let axis = writer.header(&mut paired, runs, cut)?;
    if runs.iter().any(|run| !run.library_rt_axis.contains(&axis)) {
        warn!(
            "The searched library's retention times are on another scale than the predicted \
             ones; the new library's decoys will be looked for at the wrong times"
        );
    }
    writer.entries(&mut paired, |notation, is_decoy| {
        if is_decoy {
            Role::Decoy(decoys.remove(notation))
        } else {
            Role::Target(targets[notation])
        }
    })?;

    if !decoys.is_empty() {
        info!("Predicting {} decoys that passed alone", decoys.len());
        prediction.decoys = false;
        let mut alone = predict(scratch.path(), "alone", &decoys, &prediction)?;
        writer.skip_header(&mut alone)?;
        writer.entries(&mut alone, |notation, _| {
            Role::Decoy(Some(decoys[notation]))
        })?;
    }
    writer.out.finish()?.flush()?;
    Ok(writer.counts)
}

type PredictedLines = std::iter::Peekable<std::io::Lines<BufReader<GzDecoder<File>>>>;

fn predict(
    scratch: &Path,
    name: &str,
    peptides: &Notations,
    prediction: &ResolvedPrediction,
) -> Result<PredictedLines> {
    let table = scratch.join(format!("{name}.tsv"));
    let mut notations: Vec<_> = peptides.keys().collect();
    notations.sort_unstable();
    let mut out = BufWriter::new(File::create_new(&table)?);
    writeln!(out, "proforma\tprotein_ids")?;
    for notation in notations {
        // TODO: proteins, once results carry them. The predictor needs a name.
        writeln!(out, "{notation}\tunknown")?;
    }
    out.flush()?;
    let library = scratch.join(format!("{name}.mzspeclib.txt.gz"));
    predict_peptides(&table, &library, prediction).map_err(|error| anyhow::anyhow!("{error}"))?;
    let reader = BufReader::new(GzDecoder::new(File::open(&library)?));
    Ok(reader.lines().peekable())
}

/// What a predicted spectrum is to the experiment.
#[derive(Clone, Copy)]
enum Role {
    Target(Observed),
    /// Observed if it passed by itself.
    Decoy(Option<Observed>),
}

/// Copies predicted mzSpecLib text, with what the experiment observed.
struct LibraryWriter<W: Write> {
    out: W,
    counts: LibraryCounts,
    last_group: usize,
}

impl<W: Write> LibraryWriter<W> {
    /// Copy the header; returns the scale of the predicted retention times.
    fn header(&mut self, lines: &mut PredictedLines, runs: &[Run], cut: f32) -> Result<String> {
        let mut last_attribute = 0;
        let mut scale = None;
        let mut facts_written = false;
        while let Some(line) = next_before(lines, "<Spectrum=")? {
            if line.starts_with(LIBRARY_NAME) {
                writeln!(self.out, "{LIBRARY_NAME}timsseek experiment")?;
                writeln!(
                    self.out,
                    "MS:1003189|library description=Peptides found in an experiment: predicted \
                     spectra, observed retention times"
                )?;
                continue;
            }
            if line.starts_with("<AttributeSet") && !facts_written {
                facts_written = true;
                for (offset, (name, value)) in [
                    ("timsseek_version", env!("CARGO_PKG_VERSION").to_string()),
                    ("runs", runs.len().to_string()),
                    ("library_qvalue", cut.to_string()),
                ]
                .into_iter()
                .enumerate()
                {
                    let group = last_attribute + 1 + offset;
                    self.attribute(group, &format!("timsseek:{name}"), &value)?;
                }
            }
            if let Some((group, name)) = attribute_name(&line) {
                last_attribute = group;
                let value = lines
                    .next()
                    .transpose()?
                    .with_context(|| format!("{name} has no value"))?;
                if TEMPORARY.contains(&name) {
                    continue;
                }
                if name == "msspeculator:retention.normalized.scale" {
                    scale = value
                        .split_once(ATTRIBUTE_VALUE)
                        .map(|(_, v)| v.to_string());
                }
                writeln!(self.out, "{line}\n{value}")?;
                continue;
            }
            writeln!(self.out, "{line}")?;
        }
        assert!(facts_written, "a predicted library defines its decoys");
        scale.context("the predicted library states no retention time scale")
    }

    fn skip_header(&self, lines: &mut PredictedLines) -> Result<()> {
        while next_before(lines, "<Spectrum=")?.is_some() {}
        Ok(())
    }

    /// Copy every spectrum as `role` says, given its notation and whether it
    /// was predicted as a decoy.
    fn entries(
        &mut self,
        lines: &mut PredictedLines,
        mut role: impl FnMut(&str, bool) -> Role,
    ) -> Result<()> {
        let group_offset = self.last_group;
        let mut block = Vec::with_capacity(64);
        while let Some(first) = lines.next().transpose()? {
            assert!(first.starts_with("<Spectrum="), "{first}");
            block.clear();
            while let Some(line) = next_before(lines, "<Spectrum=")? {
                block.push(line);
            }
            let notation = block
                .iter()
                .find_map(|line| line.strip_prefix(NAME))
                .context("a predicted spectrum has no name")?;
            let was_decoy = block.iter().any(|line| line == DECOY);
            self.entry(&block, role(notation, was_decoy), group_offset)?;
        }
        Ok(())
    }

    fn entry(&mut self, block: &[String], role: Role, group_offset: usize) -> Result<()> {
        let observed = match role {
            Role::Target(observed) => {
                self.counts.targets += 1;
                Some(observed)
            }
            Role::Decoy(observed) => {
                self.counts.decoys += 1;
                self.counts.decoys_passed += usize::from(observed.is_some());
                observed
            }
        };
        let key = self.counts.targets + self.counts.decoys;
        writeln!(self.out, "<Spectrum={key}>")?;
        let mut last_attribute = 0;
        let mut lines = block.iter();
        while let Some(line) = lines.next() {
            last_attribute = last_attribute.max(group_of(line).unwrap_or(0));
            if line.starts_with(NAME) {
                writeln!(self.out, "{line}")?;
                if let Role::Decoy(_) = role {
                    writeln!(self.out, "{DECOY}")?;
                }
            } else if line == DECOY || line.starts_with(PROTEIN) {
                // Written with the name; no protein is known.
            } else if let Some((group, DECOY_GROUP)) = attribute_name(line) {
                let value = lines.next().context("a decoy group has no value")?;
                let (_, value) = value
                    .split_once(ATTRIBUTE_VALUE)
                    .context("a decoy group has no value")?;
                let value = value.parse::<usize>()? + group_offset;
                self.last_group = self.last_group.max(value);
                self.attribute(group, DECOY_GROUP, &value.to_string())?;
            } else if let Some((head, _)) = line.split_once(NORMALIZED_RT)
                && let Some(library_rt) = observed.and_then(|observed| observed.library_rt)
            {
                writeln!(self.out, "{head}{NORMALIZED_RT}{library_rt:.6}")?;
            } else {
                if line.starts_with("<Analyte=")
                    && let Some(Observed {
                        experiment_qvalue, ..
                    }) = observed
                {
                    let value = experiment_qvalue.to_string();
                    self.attribute(last_attribute + 1, "timsseek:experiment_qvalue", &value)?;
                }
                writeln!(self.out, "{line}")?;
            }
        }
        Ok(())
    }

    fn attribute(&mut self, group: usize, name: &str, value: &str) -> std::io::Result<()> {
        writeln!(self.out, "[{group}]{ATTRIBUTE_NAME}{name}")?;
        writeln!(self.out, "[{group}]{ATTRIBUTE_VALUE}{value}")
    }
}

/// The next line, unless it starts with `stop`.
fn next_before(lines: &mut PredictedLines, stop: &str) -> Result<Option<String>> {
    match lines.peek() {
        Some(Ok(line)) if line.starts_with(stop) => Ok(None),
        _ => Ok(lines.next().transpose()?),
    }
}

/// `[7]MS:...` -> 7
fn group_of(line: &str) -> Option<usize> {
    line.strip_prefix('[')?.split_once(']')?.0.parse().ok()
}

/// `[7]MS:1003275|other attribute name=x` -> (7, x)
fn attribute_name(line: &str) -> Option<(usize, &str)> {
    let (_, name) = line.split_once(ATTRIBUTE_NAME)?;
    Some((group_of(line)?, name))
}

#[cfg(test)]
mod tests {
    use super::super::pool::{
        Best,
        Entry,
        Key,
        Moments,
    };
    use super::*;
    use timsseek::ReferenceLibrary;

    /// The entries of a written library: name -> (is decoy, retention time).
    fn read_back(path: &Path) -> HashMap<String, (bool, f32)> {
        let library = ReferenceLibrary::from_file(path, timsseek::LoadPolicy::default()).unwrap();
        let geom = library.geometry();
        geom.rows()
            .map(|row| {
                let rt = geom.library_rt(row).unwrap().0;
                (geom.output_id(row).to_string(), (geom.is_decoy(row), rt))
            })
            .collect()
    }

    #[test]
    fn observed_times_replace_predicted_ones_only_for_what_passed() {
        let rows = [
            ("AAAGEFADDPC[UNIMOD:4]SSVK", true, 41.5, 0.01),
            // Its decoy, the reversed interior, passed too, in another run.
            ("ACSSPDDAFEGAAVK", true, 77.0, 0.04),
            ("AVAAGEFADDPSSCK", false, 12.25, 0.03),
            // A decoy whose peptide did not pass.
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
                let entry = Entry {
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
        let counts = write(&path, &ranked, 0.05, prediction, &[]).unwrap();

        let library = read_back(&path);
        assert_eq!((counts.targets, counts.decoys), (2, 3));
        assert_eq!(counts.decoys_passed, 2);
        assert_eq!(library.len(), 5);
        assert_eq!(library["AAAGEFADDPC[UNIMOD:4]SSVK/2"], (false, 41.5));
        assert_eq!(library["ACSSPDDAFEGAAVK/2"], (false, 77.0));
        assert_eq!(library["LGEYGFQNALIVR/2"], (true, 33.0));
        assert_eq!(library["AVAAGEFADDPSSCK/2"], (true, 12.25));
        // The first peptide's decoy, at its own predicted time.
        let (is_decoy, rt) = library["AVSSC[UNIMOD:4]PDDAFEGAAK/2"];
        assert!(is_decoy);
        assert_ne!(rt, 41.5);
    }
}
