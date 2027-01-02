use std::fs::File;
use std::path::Path;

use arrow::record_batch::RecordBatch;
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::metadata::KeyValue;
use parquet::file::properties::WriterProperties;
use timsquery::IonAnnot;
use timsquery::models::TargetColumns;
use timsquery::traits::Target;
use tracing::debug;

use super::{
    AnalyteText,
    Ids,
    RESULTS_FORMAT_VERSION,
    metadata,
    schema,
};
use crate::scoring::blocks::{
    ColSink,
    ScoreBlock,
};
use crate::scoring::results::ScoredCandidate;
use crate::scoring::run_plan::{
    ResultColumns,
    ResultMode,
    RunPlan,
};

/// Emit identifiers and analyte metadata first, then scoring and result metadata.
///
/// The library resolves the ids and the analyte through the result's slot;
/// `sequence` is scratch space. A raw row has no meta, so it emits no meta columns: emission needs no
/// projection.
fn emit_row(
    r: &ScoredCandidate,
    geom: &TargetColumns<IonAnnot>,
    sequence: &mut String,
    sink: &mut ColSink,
) {
    let query = geom.item_at(r.scoring.identity.slot);
    Ids {
        library_id: query.output_id(),
        decoy_group_id: geom.decoy_group(query.row()),
    }
    .columns(sink);
    AnalyteText {
        sequence: query.sequence_into(sequence),
        analyte: geom.analyte(query.row()),
        entry_name: query.entry_name(),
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

/// Build a `RecordBatch` of `columns` from a slice of scored rows.
///
/// # Panics
///
/// Panics if a row's blocks disagree with `columns`: raw output takes
/// unrescored rows, rescored output rescored rows, and only a run that measures
/// mobility has rows with it.
fn build_record_batch(
    results: &[ScoredCandidate],
    geom: &TargetColumns<IonAnnot>,
    columns: ResultColumns,
) -> std::io::Result<RecordBatch> {
    let rescored = columns.mode == ResultMode::Rescored;
    let mut sink = ColSink::new(schema(columns), results.len());
    let mut sequence = String::new();
    for r in results {
        assert_eq!(
            r.meta.is_some(),
            rescored,
            "raw output takes unrescored rows; rescored output takes rescored rows"
        );
        assert_eq!(r.mobility.is_some(), columns.mobility);
        emit_row(r, geom, &mut sequence, &mut sink);
    }
    sink.finish().map_err(std::io::Error::other)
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

        let kv = vec![
            KeyValue {
                key: metadata::LIBRARY_RT_AXIS.into(),
                value: Some(serde_json::to_string(geom.rt_axis()).map_err(std::io::Error::other)?),
            },
            KeyValue {
                key: metadata::RESULT_MODE.into(),
                value: Some(columns.mode.as_str().into()),
            },
            KeyValue {
                key: metadata::SCORING_PLAN.into(),
                value: Some(
                    serde_json::to_string(library.scoring_plan()).map_err(std::io::Error::other)?,
                ),
            },
            KeyValue {
                key: metadata::ALL_SEQUENCE_COUNTS_ENABLED.into(),
                value: Some(library.all_sequence_counts_enabled().to_string()),
            },
            KeyValue {
                key: metadata::FORMAT_VERSION.into(),
                value: Some(RESULTS_FORMAT_VERSION.to_string()),
            },
        ];
        let props = WriterProperties::builder()
            .set_compression(Compression::SNAPPY)
            .set_key_value_metadata(Some(kv))
            .build();

        let writer = ArrowWriter::try_new(file, schema(columns), Some(props))
            .map_err(std::io::Error::other)?;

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
    use crate::scoring::blocks::mobility::MobilityScores;
    use crate::scoring::blocks::result_meta::ResultMeta;
    use crate::scoring::results::ScoringFields;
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
        r.scoring.identity.slot = geom.flats().next().expect("one row");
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
        let rows = geom.flats().map(|slot| {
            let mut row = sample();
            row.scoring.identity.slot = slot;
            row
        });
        let batch = build_record_batch(&rows.collect::<Vec<_>>(), &geom, RESCORED).unwrap();
        let column = |name| {
            let array = batch.column_by_name(name).unwrap().as_any();
            let array = array.downcast_ref::<arrow::array::StringArray>().unwrap();
            array.iter().map(Option::unwrap).collect::<Vec<_>>()
        };
        let labels = ["", "[+14.01565|INFO:decoy]?", "[-14.01565|INFO:decoy]?"];
        assert_eq!(column("sequence"), labels.map(|l| format!("{l}PEPTIDEK")));
        assert_eq!(
            column("library_id"),
            ["PEPTIDEK/2", "PEPTIDEK/2|decoy1", "PEPTIDEK/2|decoy2"]
        );
        assert_eq!(column("decoy_group_id"), ["PEPTIDEK/2"; 3]);
        for label in column("sequence").into_iter().skip(1) {
            timsquery::chemistry::analyte::Analyte::from_sequence_fields(label, "PEPTIDEK")
                .expect_err("a labelled decoy is no peptide");
        }
    }

    #[test]
    fn only_a_run_with_mobility_has_its_columns() {
        let geom = one_row_arena();
        for mobility in [None, Some(MobilityScores::sample_default())] {
            let columns = ResultColumns {
                mobility: mobility.is_some(),
                ..RESCORED
            };
            let mut row = sample_in(&geom);
            row.mobility = mobility;
            let schema = build_record_batch(&[row], &geom, columns).unwrap().schema();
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

        let second = geom.flats().nth(1).expect("two rows");
        let mut result = sample();
        result.scoring.identity.slot = second;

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
