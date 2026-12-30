use arrow::array::{
    ArrayRef,
    new_empty_array,
};
use arrow::datatypes::*;
use arrow::record_batch::RecordBatch;
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::metadata::KeyValue;
use parquet::file::properties::WriterProperties;
use std::fs::File;
use std::path::Path;
use std::sync::Arc;
use timsquery::IonAnnot;
use timsquery::chemistry::analyte::DECOY_TAG;
use timsquery::models::{
    SourceId,
    TargetColumns,
};
use tracing::debug;

use super::blocks::identity::Identity;
use super::blocks::mobility::MobilityScores;
use super::blocks::result_meta::ResultMeta;
use super::blocks::{
    ColSink,
    NameSink,
    SchemaSink,
    ScoreBlock,
};
use super::results::{
    ScoredCandidate,
    ScoringFields,
};
use super::run_plan::{
    ResultColumns,
    ResultMode,
    RunPlan,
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
/// - 8: added `obs_library_rt`; a mass-shifted decoy's `library_id` and
///   `sequence` carry the shift: `[-14.01565|INFO:decoy]?PEPTIDEK`. Added
///   `run_qvalue`; `qvalue` is never below the library's experiment q-value.
///
/// `decoy_group_id` equals `library_id` on a row whose library declared no
/// competition group: the row competes only with its own mass-shift variants
/// and is its own group. mzSpecLib can declare a group (`related spectrum
/// keys`), and then a target and its shipped decoy share one `decoy_group_id`
/// across two `library_id`s. Other formats declare nothing, so for them the
/// duplication is expected, not a bug.
pub const RESULTS_FORMAT_VERSION: u32 = 8;

// ---------------------------------------------------------------------------
// Build a RecordBatch from a slice of scored rows
// ---------------------------------------------------------------------------

/// Marks a mass-shifted decoy, which has no sequence or id of its own.
///
/// Prefixed to its target's, as a ProForma mass at an unknown position:
///
/// ```text
/// PEPTIDEK  ->  [-14.01565|INFO:decoy]?PEPTIDEK
/// ```
#[derive(Clone, Copy)]
struct DecoyLabel {
    shift: f64,
}

impl DecoyLabel {
    fn of(geom: &TargetColumns<IonAnnot>, identity: &Identity) -> Option<Self> {
        (identity.variant != 0).then(|| Self {
            shift: geom
                .decoy_resolution()
                .strategy
                .variant_shift(identity.variant),
        })
    }

    fn apply(self, name: impl std::fmt::Display) -> String {
        format!("[{:+.5}|{DECOY_TAG}]?{name}", self.shift)
    }
}

/// The ids a reader joins on, resolved from the arena.
///
/// A block rather than two hand-written `o.str` calls in `emit_row` plus two in
/// `column_schema`: that split is exactly the schema/data drift
/// `#[derive(ScoreBlock)]` exists to prevent. A block keeps the pair adjacent,
/// so the two bodies cannot disagree about names, types, or order.
///
/// Hand-written, like `Identity`, because the derive works on owned scalar
/// fields and these are borrowed from the arena.
pub(crate) struct Ids<'a> {
    label: Option<DecoyLabel>,
    library_id: SourceId<'a>,
    decoy_group_id: SourceId<'a>,
}

impl<'a> Ids<'a> {
    fn of(geom: &'a TargetColumns<IonAnnot>, identity: &Identity) -> Self {
        let row = identity.row;
        Self {
            label: DecoyLabel::of(geom, identity),
            library_id: geom.output_id(row),
            decoy_group_id: geom.decoy_group(row),
        }
    }

    /// A text id goes in borrowed; only a numeric one is rendered.
    fn emit(o: &mut ColSink, name: &str, id: SourceId<'_>) {
        match id {
            SourceId::Text(s) => o.str(name, s),
            SourceId::Numeric(n) => o.str(name, &n.to_string()),
        }
    }
}

impl ScoreBlock for Ids<'_> {
    fn columns(&self, o: &mut ColSink) {
        match self.label {
            Some(label) => o.str("library_id", &label.apply(self.library_id)),
            None => Self::emit(o, "library_id", self.library_id),
        }
        Self::emit(o, "decoy_group_id", self.decoy_group_id);
    }

    fn column_schema(o: &mut SchemaSink) {
        o.str("library_id");
        o.str("decoy_group_id");
    }

    fn nonlinear_feature_names(_: &mut NameSink) {}
}

/// Context-dependent metadata; schema and values stay together like score blocks.
pub(crate) struct AnalyteColumns<'a> {
    label: Option<DecoyLabel>,
    analyte: timsquery::chemistry::analyte::AnalyteRef<'a>,
    entry_name: Option<&'a str>,
}
impl ScoreBlock for AnalyteColumns<'_> {
    fn columns(&self, sink: &mut ColSink) {
        let mut sequence = self.analyte.peptide.known().and_then(|p| p.sequence());
        if let Some(label) = self.label {
            sequence = sequence.map(|sequence| label.apply(sequence));
        }
        let formula = self.analyte.formula.known().and_then(|f| f.notation());
        sink.optional_str("sequence", sequence.as_deref());
        sink.optional_str("entry_name", self.entry_name);
        sink.optional_str("molecular_formula", formula.as_deref());
        sink.optional_str(
            "formula_basis",
            self.analyte.formula.known().map(|f| f.basis.as_str()),
        );
    }

    fn column_schema(sink: &mut SchemaSink) {
        for name in [
            "sequence",
            "entry_name",
            "molecular_formula",
            "formula_basis",
        ] {
            sink.optional_str(name);
        }
    }

    fn nonlinear_feature_names(_: &mut super::blocks::NameSink) {}
}

/// Emit identifiers and analyte metadata first, then scoring and result metadata.
///
/// Resolve `library_id` and `decoy_group_id` through the result's arena row.
/// A raw row has no meta, so it emits no meta columns: emission needs no
/// projection.
fn emit_row(r: &ScoredCandidate, geom: &TargetColumns<IonAnnot>, sink: &mut ColSink) {
    let identity = &r.scoring.identity;
    Ids::of(geom, identity).columns(sink);
    AnalyteColumns {
        label: DecoyLabel::of(geom, identity),
        analyte: geom.analyte(identity.row),
        entry_name: geom.entry_name(identity.row),
    }
    .columns(sink);
    r.scoring.columns(sink);
    if let Some(mobility) = &r.mobility {
        mobility.columns(sink);
    }
    if let Some(meta) = &r.meta {
        meta.columns(sink);
    }
    sink.end_row();
}

/// Value-free Parquet schema of `columns`: identifiers, analyte metadata,
/// scoring blocks, mobility in a run that measures it, then result metadata on
/// rescored output, matching `emit_row` order.
///
/// The ID columns have their own block because the writer resolves them
/// from the arena, independently of scoring metadata. See [`Ids`].
fn column_schema(o: &mut SchemaSink, columns: ResultColumns) {
    <Ids<'_> as ScoreBlock>::column_schema(o);
    <AnalyteColumns<'_> as ScoreBlock>::column_schema(o);
    <ScoringFields as ScoreBlock>::column_schema(o);
    if columns.mobility {
        <MobilityScores as ScoreBlock>::column_schema(o);
    }
    match columns.mode {
        ResultMode::Raw => {}
        ResultMode::Rescored => <ResultMeta as ScoreBlock>::column_schema(o),
    }
}

/// Zero-row RecordBatch built directly from the block schema -- no fake row.
fn empty_batch(columns: ResultColumns) -> std::io::Result<RecordBatch> {
    let mut ss = super::blocks::SchemaSink::new();
    column_schema(&mut ss, columns);
    let fields = ss.into_fields();
    let arrays: Vec<ArrayRef> = fields
        .iter()
        .map(|f| new_empty_array(f.data_type()))
        .collect();
    let schema = Arc::new(Schema::new(fields));
    RecordBatch::try_new(schema, arrays)
        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))
}

/// Build a `RecordBatch` of `columns` from a slice of scored rows.
///
/// **COMPILE-TIME SAFETY:** each block's `columns()` is generated by walking
/// the same field list that defines the block struct (see
/// `#[derive(ScoreBlock)]` in `timsseek_macros`), so a new field cannot
/// silently skip the Parquet projection -- there is no hand-written destructure
/// to fall out of sync.
///
/// # Panics
///
/// Panics if a row's blocks disagree with `columns`: raw output takes
/// unrescored rows, rescored output rescored rows, and only a run that measures
/// mobility has rows with it. The empty batch and a populated one then share
/// one schema.
fn build_record_batch(
    results: &[ScoredCandidate],
    geom: &TargetColumns<IonAnnot>,
    columns: ResultColumns,
) -> std::io::Result<RecordBatch> {
    if results.is_empty() {
        return empty_batch(columns);
    }
    let rescored = columns.mode == ResultMode::Rescored;
    let mut sink = ColSink::new();
    for r in results {
        assert_eq!(
            r.meta.is_some(),
            rescored,
            "raw output takes unrescored rows; rescored output takes rescored rows"
        );
        assert_eq!(r.mobility.is_some(), columns.mobility);
        emit_row(r, geom, &mut sink);
    }

    let (fields, arrays) = sink.finish();
    let schema = Arc::new(Schema::new(fields));
    RecordBatch::try_new(schema, arrays)
        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))
}

// ---------------------------------------------------------------------------
// Buffered Parquet writer
// ---------------------------------------------------------------------------

/// Borrows the arena the results were scored against to resolve each result's
/// row handle into the external library and competition-group IDs. Its
/// columns are the run plan's Parquet selection.
pub struct ResultParquetWriter<'a> {
    writer: ArrowWriter<File>,
    buffer: Vec<ScoredCandidate>,
    row_group_size: usize,
    geom: &'a TargetColumns<IonAnnot>,
    columns: ResultColumns,
}

impl<'a> ResultParquetWriter<'a> {
    /// A writer for `plan`'s output: raw (no competition, discriminant score
    /// or q-value columns) or rescored.
    pub fn new(
        path: impl AsRef<Path>,
        row_group_size: usize,
        plan: &RunPlan<'a>,
    ) -> std::io::Result<Self> {
        let library = plan.library();
        let columns = plan.columns();
        let geom = library.geometry();
        let file = match File::create_new(path.as_ref()) {
            Ok(f) => f,
            Err(err) => {
                tracing::error!("Failed to create file {:?}: {}", path.as_ref(), err);
                return Err(err);
            }
        };

        // Build schema from a zero-row batch
        let empty_batch = empty_batch(columns)?;
        let schema = empty_batch.schema();

        let kv = vec![
            KeyValue {
                key: "library_rt_axis".into(),
                value: Some(serde_json::to_string(geom.rt_axis()).map_err(std::io::Error::other)?),
            },
            KeyValue {
                key: "result_mode".into(),
                value: Some(columns.mode.as_str().into()),
            },
            KeyValue {
                key: "scoring_plan".into(),
                value: Some(
                    serde_json::to_string(library.scoring_plan()).map_err(std::io::Error::other)?,
                ),
            },
            KeyValue {
                key: "all_sequence_counts_enabled".to_string(),
                value: Some(library.all_sequence_counts_enabled().to_string()),
            },
            KeyValue {
                key: "results_format_version".to_string(),
                value: Some(RESULTS_FORMAT_VERSION.to_string()),
            },
        ];
        let props = WriterProperties::builder()
            .set_compression(Compression::SNAPPY)
            .set_key_value_metadata(Some(kv))
            .build();

        let writer =
            ArrowWriter::try_new(file, schema, Some(props)).map_err(std::io::Error::other)?;

        Ok(Self {
            writer,
            buffer: Vec::with_capacity(row_group_size),
            row_group_size,
            geom,
            columns,
        })
    }

    /// Buffer one row; a full row group is written out.
    ///
    /// # Panics
    ///
    /// The flush panics if a row disagrees with the schema.
    pub fn add(&mut self, result: ScoredCandidate) -> std::io::Result<()> {
        self.buffer.push(result);
        if self.buffer.len() >= self.row_group_size {
            self.flush()?;
        }
        Ok(())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        if self.buffer.is_empty() {
            return Ok(());
        }
        debug!("Flushing {} results to parquet", self.buffer.len());
        let batch = build_record_batch(&self.buffer, self.geom, self.columns)?;
        self.writer.write(&batch).map_err(std::io::Error::other)?;
        self.buffer.clear();
        Ok(())
    }

    pub fn close(mut self) -> std::io::Result<()> {
        self.flush()?;
        self.writer.close().map_err(std::io::Error::other)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scoring::RunMeasures;
    use parquet::file::reader::{
        FileReader,
        SerializedFileReader,
    };
    use std::fs::File;
    use timsquery::models::capabilities::TargetCapabilities;
    use timsquery::models::{
        Row,
        TargetColumnsBuilder,
    };

    const RAW: ResultColumns = ResultColumns {
        mode: ResultMode::Raw,
        mobility: false,
    };
    const RESCORED: ResultColumns = ResultColumns {
        mode: ResultMode::Rescored,
        mobility: false,
    };

    /// A sealed arena with one row per `(sequence, id)`, for the writer to
    /// resolve ids against. `None` for an id leaves the row to be minted.
    #[test]
    fn raw_output_omits_fdr_and_competition_columns_including_empty_files() {
        let geom = one_row_arena();
        let mut row = sample_in(&geom);
        row.meta = None;
        let mut schemas = Vec::with_capacity(2);
        for rows in [&[][..], std::slice::from_ref(&row)] {
            let batch = build_record_batch(rows, &geom, RAW).unwrap();
            assert_eq!(batch.num_rows(), rows.len());
            for name in ["qvalue", "run_qvalue", "discriminant_score"] {
                assert!(batch.schema().field_with_name(name).is_err());
            }
            assert!(batch.schema().field_with_name("main_score").is_ok());
            assert!(batch.schema().field_with_name("library_id").is_ok());
            schemas.push(batch.schema());
        }
        assert_eq!(
            schemas[0], schemas[1],
            "empty and populated raw batches agree"
        );
        // An unrescored row emits no meta columns of its own: the raw batch
        // equals the rescored one minus the meta block.
        let rescored = build_record_batch(&[sample_in(&geom)], &geom, RESCORED).unwrap();
        assert_eq!(
            schemas[1].fields().len() + 3,
            rescored.num_columns(),
            "exactly the three meta columns"
        );
    }

    #[test]
    #[should_panic(expected = "raw output takes unrescored rows")]
    fn meta_presence_disagreeing_with_the_plan_is_an_invariant_failure() {
        let geom = one_row_arena();
        let _ = build_record_batch(&[sample_in(&geom)], &geom, RAW);
    }

    fn arena_of(rows: &[(&str, Option<&str>)]) -> TargetColumns<IonAnnot> {
        let mut geom = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        for (seq, id) in rows {
            geom.push_row(Row {
                precursor_mz: 900.4,
                charge: 2,
                rt: Some(timsquery::models::RtCoordinate::seconds(1.0)),
                mobility: Some(1.0),
                frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
                analyte: timsquery::chemistry::analyte::Analyte::from_sequence(seq).as_input(),
                id: id.map(Into::into),
                ..Default::default()
            });
        }
        geom.seal(crate::models::DecoyPolicy::Never)
            .expect("fixture ids are usable")
    }

    fn one_row_arena() -> TargetColumns<IonAnnot> {
        arena_of(&[("PEPTIDEK", None)])
    }

    /// A rescored placeholder row with zeroed meta.
    fn sample() -> ScoredCandidate {
        let mut r = ScoredCandidate::new(ScoringFields::sample_default());
        r.meta = Some(ResultMeta {
            discriminant_score: 0.0,
            qvalue: 0.0,
            run_qvalue: 0.0,
        });
        r
    }

    /// `sample()` carries a placeholder row, which by design reads no arena.
    /// Point it at a real one before writing.
    fn sample_in(geom: &TargetColumns<IonAnnot>) -> ScoredCandidate {
        let mut r = sample();
        r.scoring.identity.row = geom.rows().next().expect("one row");
        r
    }

    /// Golden byte-compat contract for the Parquet schema.
    ///
    /// The maintained contract: a SUBSET of columns downstream consumers rely on
    /// to join a row and threshold it. Each listed `column_name -> (dtype,
    /// nullable)` must be present and match. Everything else the writer emits
    /// (all the feature/diagnostic columns) is free to change or disappear --
    /// this test does NOT reject extra columns, and column ORDER is not asserted
    /// (downstream reads by name). Add a column here only when you commit to
    /// keeping it stable.
    const GOLDEN_SCHEMA: &[(&str, &str, bool)] = &[
        ("sequence", "Utf8", true),
        ("entry_name", "Utf8", true),
        ("molecular_formula", "Utf8", true),
        ("formula_basis", "Utf8", true),
        ("library_id", "Utf8", false),
        ("decoy_group_id", "Utf8", false),
        ("is_target", "Boolean", false),
        ("precursor_mz", "Float64", false),
        ("precursor_charge", "UInt8", false),
        ("main_score", "Float32", false),
        ("discriminant_score", "Float32", false),
        ("qvalue", "Float32", false),
        ("run_qvalue", "Float32", false),
    ];

    #[test]
    fn formula_only_output_keeps_label_and_has_null_sequence() {
        use arrow::array::{
            Array,
            StringArray,
        };
        use mzcore::chemistry::Element::{
            C,
            H,
            O,
        };
        use timsquery::chemistry::analyte::{
            Analyte,
            Formula,
            FormulaBasis,
            Property,
        };
        let analyte = Analyte {
            formula: Property::Known(Formula {
                elements: vec![(H, None, 6), (C, None, 2), (O, None, 1)],
                basis: FormulaBasis::NeutralMolecule,
            }),
            ..Default::default()
        };
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        builder.push_row(Row {
            analyte: analyte.as_input(),
            id: Some("source/123".into()),
            entry_name: Some("Compound label / not sequence"),
            ..Default::default()
        });
        let geom = builder.seal(crate::models::DecoyPolicy::Never).unwrap();
        let batch = build_record_batch(&[sample_in(&geom)], &geom, RESCORED).unwrap();
        let column = |name: &str| {
            batch
                .column_by_name(name)
                .unwrap()
                .as_any()
                .downcast_ref::<StringArray>()
                .unwrap()
        };
        assert!(column("sequence").is_null(0));
        assert_eq!(column("library_id").value(0), "source/123");
        assert_eq!(
            column("entry_name").value(0),
            "Compound label / not sequence"
        );
        assert_eq!(column("molecular_formula").value(0), "C2H6O1");
        assert_eq!(column("formula_basis").value(0), "neutral_molecule");
        assert_eq!(
            batch.schema(),
            build_record_batch(&[], &geom, RESCORED).unwrap().schema()
        );
    }

    #[test]
    fn a_mass_shifted_decoy_is_labelled_with_its_shift() {
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        builder.push_row(Row {
            precursor_mz: 450.0,
            charge: 2,
            frags: &[(IonAnnot::try_from("y3").unwrap(), 300.0)],
            analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEPTIDEK").as_input(),
            id: Some("PEPTIDEK/2".into()),
            ..Default::default()
        });
        let geom = builder.seal(crate::models::DecoyPolicy::Force).unwrap();
        let rows = [0, 1, 2].map(|variant| {
            let mut row = sample_in(&geom);
            row.scoring.identity.variant = variant;
            row
        });
        let batch = build_record_batch(&rows, &geom, RESCORED).unwrap();
        let column = |name| {
            let array = batch.column_by_name(name).unwrap().as_any();
            let array = array.downcast_ref::<arrow::array::StringArray>().unwrap();
            array.iter().map(Option::unwrap).collect::<Vec<_>>()
        };
        let labels = ["", "[+14.01565|INFO:decoy]?", "[-14.01565|INFO:decoy]?"];
        assert_eq!(column("sequence"), labels.map(|l| format!("{l}PEPTIDEK")));
        assert_eq!(
            column("library_id"),
            labels.map(|l| format!("{l}PEPTIDEK/2"))
        );
        assert_eq!(column("decoy_group_id"), ["PEPTIDEK/2"; 3]);
        for label in column("sequence").into_iter().skip(1) {
            timsquery::chemistry::analyte::Analyte::from_sequence_fields(label, "PEPTIDEK")
                .expect_err("a labelled decoy is no peptide");
        }
    }

    #[test]
    fn schema_first_matches_populated_data_path() {
        // The writer's schema comes from the empty (SchemaSink) batch; real data
        // goes through the ColSink path. They MUST have identical schemas (name,
        // dtype, nullability, ORDER) or the writer rejects populated batches.
        let geom = one_row_arena();
        for mobility in [None, Some(MobilityScores::sample_default())] {
            let columns = ResultColumns {
                mobility: mobility.is_some(),
                ..RESCORED
            };
            let mut row = sample_in(&geom);
            row.mobility = mobility;
            let empty = build_record_batch(&[], &geom, columns).expect("empty");
            let populated = build_record_batch(&[row], &geom, columns).expect("populated");
            assert_eq!(empty.schema(), populated.schema());
            let schema = empty.schema();
            let named = schema
                .fields()
                .iter()
                .any(|f| f.name().contains("mobility"));
            assert_eq!(named, columns.mobility);
        }
    }

    /// Output IDs must come from the arena row referenced by the result.
    #[test]
    fn ids_resolve_from_the_arena_row() {
        use arrow::array::StringArray;

        // The names DIA-NN would give these rows, which is the case that must
        // not come back as digits.
        let geom = arena_of(&[
            ("PEPTIDEK", Some("PEPTIDEK2")),
            ("AAAAAAALQAK", Some("AAAAAAALQAK2")),
        ]);

        let second = geom.rows().nth(1).expect("two rows");
        let mut result = sample();
        result.scoring.identity.row = second;

        let batch = build_record_batch(&[result], &geom, RESCORED).expect("batch");
        let ids = batch
            .column_by_name("library_id")
            .expect("library_id column")
            .as_any()
            .downcast_ref::<StringArray>()
            .expect("library_id is Utf8");
        assert_eq!(ids.value(0), "AAAAAAALQAK2");

        // No declared groups, so the row is its own group and the group id is
        // the id the row reports.
        let groups = batch
            .column_by_name("decoy_group_id")
            .expect("decoy_group_id column")
            .as_any()
            .downcast_ref::<StringArray>()
            .expect("decoy_group_id is Utf8");
        assert_eq!(groups.value(0), "AAAAAAALQAK2");
    }

    #[test]
    fn parquet_schema_contains_maintained_subset() {
        use std::collections::BTreeMap;
        let batch = build_record_batch(&[], &one_row_arena(), RESCORED).expect("schema");
        let got: BTreeMap<String, (String, bool)> = batch
            .schema()
            .fields()
            .iter()
            .map(|f| {
                (
                    f.name().clone(),
                    (format!("{:?}", f.data_type()), f.is_nullable()),
                )
            })
            .collect();

        for (name, dtype, nullable) in GOLDEN_SCHEMA {
            let got_ty = got
                .get(*name)
                .unwrap_or_else(|| panic!("maintained column missing: `{name}`"));
            assert_eq!(
                got_ty,
                &(dtype.to_string(), *nullable),
                "dtype/nullable mismatch for `{name}`"
            );
        }
    }

    #[test]
    fn unused_group_margin_columns_are_absent() {
        let batch = build_record_batch(&[], &one_row_arena(), RESCORED).expect("schema");
        let schema = batch.schema();

        assert!(schema.index_of("delta_group_ln1p_diff").is_err());
        assert!(schema.index_of("delta_group_ln1p_ratio").is_err());
    }

    #[test]
    fn all_sequence_counts_enabled_key_in_parquet_metadata() {
        let tmp = tempfile::NamedTempFile::new().expect("tmpfile");
        let path = tmp.path().to_path_buf();
        // Close the NamedTempFile so ResultParquetWriter can create the file
        // (File::create_new fails if the path already exists on some platforms,
        //  but NamedTempFile holds it open; drop it first).
        drop(tmp);
        {
            let geom = one_row_arena();
            let library = crate::data_sources::reference_library::ReferenceLibrary::try_from(
                timsquery::serde::TargetTable::Mzpaf {
                    frag_intens: Some(vec![1.0; geom.n_fragments()]),
                    geom,
                },
            )
            .unwrap();
            let writer = ResultParquetWriter::new(
                &path,
                1024,
                &RunPlan::new(&library, RunMeasures::default()),
            )
            .expect("create writer");
            writer.close().expect("close");
        }
        let file = File::open(&path).expect("open");
        let reader = SerializedFileReader::new(file).expect("reader");
        let meta = reader.metadata().file_metadata();
        let kv_list = meta.key_value_metadata().expect("kv metadata present");
        let axis = kv_list
            .iter()
            .find(|k| k.key == "library_rt_axis")
            .expect("RT metadata");
        let axis: serde_json::Value = serde_json::from_str(axis.value.as_deref().unwrap()).unwrap();
        assert_eq!(axis["kind"], "seconds");
        let plan = kv_list
            .iter()
            .find(|k| k.key == "scoring_plan")
            .expect("plan metadata");
        let plan: serde_json::Value = serde_json::from_str(plan.value.as_deref().unwrap()).unwrap();
        assert_eq!(plan["rows"], 1);
        assert_eq!(plan["isotopes"]["method"], "composition_cs");
        assert_eq!(plan["isotopes"]["composition_rows"], 1);
        assert!(plan["isotopes"].get("envelopes").is_none());
        assert_eq!(plan["unmodified_rows"], 1);
        assert_eq!(plan["operations"][0]["requirement"], "residue_sequence");
        assert_eq!(
            plan["operations"][0]["columns"].as_array().unwrap().len(),
            21
        );
        assert_eq!(plan["operations"][1]["enabled"], true);
        assert!(!kv_list.iter().any(|k| k.key == "parsable_sequences"));
        let found: Vec<_> = kv_list
            .iter()
            .filter(|k| k.key == "all_sequence_counts_enabled")
            .collect();
        assert_eq!(
            found.len(),
            1,
            "expected exactly one all_sequence_counts_enabled key"
        );
        assert_eq!(
            found[0].value.as_deref(),
            Some("true"),
            "all_sequence_counts_enabled value should be 'true'"
        );
    }
}
