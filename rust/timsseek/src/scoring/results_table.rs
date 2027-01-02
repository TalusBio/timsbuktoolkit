//! `results.parquet`: one row per scored precursor of a search.
//!
//! [`ResultParquetWriter`] and [`ResultsReader`] are its two ends. The names of
//! its columns are those of the score blocks' fields, and only this module
//! looks at them.

mod reader;
mod writer;

use std::sync::Arc;

use arrow::datatypes::{
    Schema,
    SchemaRef,
};
use timsquery::models::{
    OutputId,
    SourceId,
};

pub use reader::{
    ResultRow,
    ResultsReadError,
    ResultsReader,
};
pub use writer::ResultParquetWriter;

use super::blocks::mobility::MobilityScores;
use super::blocks::result_meta::ResultMeta;
use super::blocks::{
    ColSink,
    NameSink,
    SchemaSink,
    ScoreBlock,
};
use super::results::ScoringFields;
use super::run_plan::{
    ResultColumns,
    ResultMode,
};

/// Bumped when a column's meaning or type changes, so a reader can tell a new
/// file from an old one rather than silently misreading it.
///
/// - 2: `library_id` and `decoy_group_id` widened to UInt64. `library_id` was
///   already the caller's id but was truncated to 32 bits; `decoy_group_id`
///   used to be the arena row position and is now an id declared by the input
///   or minted at load.
/// - 3: both became Utf8, because an id keeps the shape its source used and
///   DIA-NN names its precursors with a string (`transition_group_id`). A
///   numeric id is written as its digits.
/// - 4: sequence is canonical and nullable, resolved from stored analyte facts;
///   entry_name, molecular_formula and formula_basis are separate nullable columns.
/// - 6: removed the unused competition-group margin columns.
/// - 7: a run without mobility has no mobility columns; they were NaN.
/// - 8: added `obs_library_rt`; a mass-shifted decoy's `sequence` carries the
///   shift, `[-14.01565|INFO:decoy]?PEPTIDEK`, and its `library_id` a number,
///   `PEPTIDEK2|decoy2`. Added `run_qvalue`; `qvalue` is never below the
///   library's experiment q-value.
///
/// `library_id` is unique in a library and otherwise opaque: do not parse it.
///
/// `decoy_group_id` equals `library_id` on a row whose library declared no
/// competition group: the row competes only with its own mass-shift variants
/// and is its own group. mzSpecLib can declare a group (`related spectrum
/// keys`), and then a target and its shipped decoy share one `decoy_group_id`
/// across two `library_id`s. Other formats declare nothing, so for them the
/// duplication is expected, not a bug.
pub const RESULTS_FORMAT_VERSION: u32 = 8;

/// Keys of the file's metadata.
mod metadata {
    pub const LIBRARY_RT_AXIS: &str = "library_rt_axis";
    pub const RESULT_MODE: &str = "result_mode";
    pub const SCORING_PLAN: &str = "scoring_plan";
    pub const ALL_SEQUENCE_COUNTS_ENABLED: &str = "all_sequence_counts_enabled";
    pub const FORMAT_VERSION: &str = "results_format_version";
}

/// The ids a reader joins on, resolved from the arena.
///
/// Hand-written, like `Identity`, because the derive works on owned scalar
/// fields and these are borrowed from the arena.
struct Ids<'a> {
    library_id: OutputId<'a>,
    decoy_group_id: SourceId<'a>,
}

struct IdsColumns {
    library_id: &'static str,
    decoy_group_id: &'static str,
}

impl Ids<'_> {
    const COLUMNS: IdsColumns = IdsColumns {
        library_id: "library_id",
        decoy_group_id: "decoy_group_id",
    };
}

impl ScoreBlock for Ids<'_> {
    fn columns(&self, o: &mut ColSink) {
        o.display(Self::COLUMNS.library_id, self.library_id);
        o.display(Self::COLUMNS.decoy_group_id, self.decoy_group_id);
    }

    fn column_schema(o: &mut SchemaSink) {
        o.str(Self::COLUMNS.library_id);
        o.str(Self::COLUMNS.decoy_group_id);
    }

    fn nonlinear_feature_names(_: &mut NameSink) {}
}

/// What was scored, as text.
struct AnalyteText<'a> {
    sequence: Option<&'a str>,
    analyte: timsquery::chemistry::analyte::AnalyteRef<'a>,
    entry_name: Option<&'a str>,
}

struct AnalyteTextColumns {
    sequence: &'static str,
    entry_name: &'static str,
    molecular_formula: &'static str,
    formula_basis: &'static str,
}

impl AnalyteText<'_> {
    const COLUMNS: AnalyteTextColumns = AnalyteTextColumns {
        sequence: "sequence",
        entry_name: "entry_name",
        molecular_formula: "molecular_formula",
        formula_basis: "formula_basis",
    };
}

impl ScoreBlock for AnalyteText<'_> {
    fn columns(&self, sink: &mut ColSink) {
        let formula = self.analyte.formula.known().and_then(|f| f.notation());
        sink.optional_str(Self::COLUMNS.sequence, self.sequence);
        sink.optional_str(Self::COLUMNS.entry_name, self.entry_name);
        sink.optional_str(Self::COLUMNS.molecular_formula, formula.as_deref());
        sink.optional_str(
            Self::COLUMNS.formula_basis,
            self.analyte.formula.known().map(|f| f.basis.as_str()),
        );
    }

    fn column_schema(sink: &mut SchemaSink) {
        let AnalyteTextColumns {
            sequence,
            entry_name,
            molecular_formula,
            formula_basis,
        } = Self::COLUMNS;
        for name in [sequence, entry_name, molecular_formula, formula_basis] {
            sink.optional_str(name);
        }
    }

    fn nonlinear_feature_names(_: &mut NameSink) {}
}

/// Value-free Parquet schema of `columns`: identifiers, analyte metadata,
/// scoring blocks, mobility in a run that measures it, then result metadata on
/// rescored output, in the order the writer emits a row.
fn schema(columns: ResultColumns) -> SchemaRef {
    let mut sink = SchemaSink::new();
    let o = &mut sink;
    <Ids<'_> as ScoreBlock>::column_schema(o);
    <AnalyteText<'_> as ScoreBlock>::column_schema(o);
    <ScoringFields as ScoreBlock>::column_schema(o);
    if columns.mobility {
        <MobilityScores as ScoreBlock>::column_schema(o);
    }
    match columns.mode {
        ResultMode::Raw => {}
        ResultMode::Rescored => <ResultMeta as ScoreBlock>::column_schema(o),
    }
    Arc::new(Schema::new(sink.into_fields()))
}

#[cfg(test)]
mod tests {
    use timsquery::IonAnnot;
    use timsquery::chemistry::analyte::Analyte;
    use timsquery::models::capabilities::TargetCapabilities;
    use timsquery::models::{
        Row,
        TargetColumnsBuilder,
    };

    use super::*;
    use crate::scoring::RunMeasures;
    use crate::scoring::results::ScoredCandidate;
    use crate::scoring::run_plan::RunPlan;
    use crate::{
        DecoyPolicy,
        ReferenceLibrary,
    };

    fn library(policy: DecoyPolicy) -> ReferenceLibrary {
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        for sequence in ["PEPTIDEK", "AAC[UNIMOD:4]K", ""] {
            builder.push_row(Row {
                precursor_mz: 450.0,
                charge: 2,
                frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
                analyte: Analyte::from_sequence(sequence).as_input(),
                ..Default::default()
            });
        }
        let geom = builder.seal(policy).unwrap();
        ReferenceLibrary::try_from(timsquery::serde::TargetTable::Mzpaf {
            frag_intens: Some(vec![1.0; geom.n_fragments()]),
            geom,
        })
        .unwrap()
    }

    #[test]
    fn what_was_written_is_read_back() {
        let library = library(DecoyPolicy::Force);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("results.parquet");
        let plan = RunPlan::new(&library, RunMeasures::default());
        // Three rows per group: the table is read across groups.
        let mut writer = ResultParquetWriter::new(&path, 3, &plan).unwrap();
        for (i, slot) in library.geometry().flats().enumerate() {
            let mut row = ScoredCandidate::new(ScoringFields::sample_default());
            let identity = &mut row.scoring.identity;
            identity.slot = slot;
            identity.precursor_charge = 3;
            identity.is_target = library.geometry().is_target(slot);
            row.scoring.rt.obs_library_rt = if i == 1 { f32::NAN } else { i as f32 };
            row.meta = Some(ResultMeta {
                discriminant_score: 10.0 - i as f32,
                qvalue: 0.25,
                run_qvalue: 0.125,
            });
            writer.add(row).unwrap();
        }
        writer.close().unwrap();

        let reader = ResultsReader::open(&path).unwrap();
        assert_eq!(reader.library_rt_axis(), r#"{"kind":"absent"}"#);
        let mut read = Vec::with_capacity(9);
        reader
            .for_each(|row| {
                assert_eq!((row.charge, row.qvalue), (3, 0.25));
                let sequence = row.sequence.map(str::to_owned);
                read.push((sequence, row.is_target, row.score, row.library_rt));
            })
            .unwrap();
        let sequences = [
            Some("PEPTIDEK"),
            Some("[+14.01565|INFO:decoy]?PEPTIDEK"),
            Some("[-14.01565|INFO:decoy]?PEPTIDEK"),
            Some("AAC[UNIMOD:4]K"),
            Some("[+14.01565|INFO:decoy]?AAC[UNIMOD:4]K"),
            Some("[-14.01565|INFO:decoy]?AAC[UNIMOD:4]K"),
            None,
            None,
            None,
        ];
        let expected = sequences.into_iter().enumerate().map(|(i, sequence)| {
            let library_rt = (i != 1).then_some(i as f32);
            let sequence = sequence.map(str::to_owned);
            (sequence, i % 3 == 0, 10.0 - i as f32, library_rt)
        });
        assert_eq!(read, expected.collect::<Vec<_>>());
    }

    #[test]
    fn results_without_qvalues_are_refused() {
        let library = library(DecoyPolicy::Never);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("results.parquet");
        let plan = RunPlan::new(&library, RunMeasures::default());
        let writer = ResultParquetWriter::new(&path, 3, &plan).unwrap();
        writer.close().unwrap();
        assert!(matches!(
            ResultsReader::open(&path),
            Err(ResultsReadError::NoQvalues)
        ));
    }
}
