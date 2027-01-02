//! Output contracts for both search modes against the same two-cycle DIA run.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs::{
    self,
    File,
};
use std::path::Path;
use std::process::Command;

use parquet::file::reader::{
    FileReader,
    SerializedFileReader,
};
use parquet::record::{
    Field,
    Row,
};
use serde_json::{
    Value,
    json,
};
use sha2::{
    Digest,
    Sha256,
};

#[path = "../../timscentroid/tests/support/synthetic_mzml.rs"]
mod synthetic_mzml;

/// Two annotated entries inside the synthetic run's 400-404 m/z windows.
const LIBRARY: &str = "<mzSpecLib>
MS:1003186|library format version=1.0
MS:1003188|library name=summary
<Spectrum=7>
MS:1003061|library spectrum name=p0
MS:1000041|charge state=2
MS:1000744|selected ion m/z=401.0
MS:1003059|number of peaks=2
<Analyte=1>
MS:1003270|proforma peptidoform ion notation=PEPTIDEK/2
<Peaks>
300.0\t0.5\tb2/0.0
350.0\t1.0\ty3/0.0

<Spectrum=9>
MS:1003061|library spectrum name=p1
MS:1000041|charge state=2
MS:1000744|selected ion m/z=403.0
MS:1003059|number of peaks=2
<Analyte=1>
MS:1003270|proforma peptidoform ion notation=PEPTIDER/2
<Peaks>
300.0\t1.0\tb2/0.0
350.0\t0.5\ty3/0.0
";

#[test]
fn a_search_writes_a_summary_per_run() {
    let dir = tempfile::tempdir().unwrap();
    let trace = "modified\tcharge\nPEPTIDEK\t2\nPEPTIDER\t2\n";
    let mzml_bytes = write_search_inputs(dir.path(), LIBRARY, trace);
    let library = dir.path().join("summary.mzspeclib.txt");
    let mzml = dir.path().join("synthetic.mzML");
    let output = dir.path().join("out");
    run_search(dir.path(), &output, "0", &["synthetic.mzML"]);
    let sample = output.join("synthetic.mzML");
    assert!(!sample.join("performance_report.json").exists());
    assert!(!sample.join("calibration.json").exists());
    let summary = read_json(&sample.join("summary.json"));
    // The sample directory name: an mzML keeps its extension.
    assert_eq!(summary["run_name"], "synthetic.mzML");
    assert_eq!(summary["input_uri"], mzml.to_str().unwrap());
    assert_eq!(
        summary["input_checksum"],
        format!("{:x}", Sha256::digest(&mzml_bytes))
    );
    assert_eq!(summary["input_checksum_kind"], "raw");
    assert_eq!(summary["acquisition_kind"], "DIA");
    assert_eq!(summary["cycle_count"], 2);
    assert_eq!(summary["timsseek_version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(summary["library_uri"], library.to_str().unwrap());
    assert_eq!(summary["load_policy"]["decoys"], "never");
    assert_eq!(summary["library_fingerprint"].as_str().unwrap().len(), 64);
    assert_eq!(summary["entry_key_fingerprint"].as_str().unwrap().len(), 64);
    assert_eq!(
        summary["key_source"],
        serde_json::json!({"kind": "spectrum_keys", "count": 2})
    );
    assert_eq!(summary["score_kind"], "raw");
    assert_eq!(
        summary["counts"],
        json!({"targets_scored": 2, "targets_written": 2, "decoys_scored": 0, "decoys_written": 0})
    );
    assert!(summary["timings_ms"]["load_index"].is_u64());

    let run_report = read_json(&output.join("run_report.json"));
    let outputs = run_report["files"][0]["outputs"].as_array().unwrap();
    assert!(
        outputs.iter().any(|uri| uri
            .as_str()
            .unwrap()
            .ends_with("synthetic.mzML/summary.json")),
        "{outputs:?}"
    );

    let reader = open_results(&sample, "raw");
    let rows = reader
        .get_row_iter(None)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(rows.len(), 2);
    // The first is in the window of both cycles, and the earlier of two equal
    // signals is its apex. The second is in the window of the second cycle only.
    let expected = [("PEPTIDEK", 401.0, 6.0), ("PEPTIDER", 403.0, 7.8)];
    for (row, (sequence, mz, rt)) in rows.iter().zip(expected) {
        assert_eq!(column(row, "sequence"), &Field::Str(sequence.into()));
        assert_eq!(column(row, "precursor_mz"), &Field::Double(mz));
        assert_eq!(column(row, "obs_rt_seconds"), &Field::Float(rt));
        assert_eq!(column(row, "is_target"), &Field::Bool(true));
    }
    assert_trace(
        &sample,
        [
            ("PEPTIDEK", "", "", "|phase6_written"),
            ("PEPTIDER", "", "", "|phase6_written"),
        ],
    );
}

#[test]
fn wider_second_input_refreshes_library_fingerprints_and_trace_slots() {
    let dir = tempfile::tempdir().unwrap();
    let trace = "modified\tcharge\nPEPTIDEK\t2\nPEPTIDER\t2\n";
    let library = LIBRARY.replace("selected ion m/z=403.0", "selected ion m/z=503.0");
    let mzml = write_search_inputs(dir.path(), &library, trace);
    let wider = mzml.replace(
        "name=\"isolation window target m/z\" value=\"403\"",
        "name=\"isolation window target m/z\" value=\"503\"",
    );
    assert_ne!(wider, mzml);
    fs::write(dir.path().join("wider.mzML"), wider).unwrap();

    let output = dir.path().join("out");
    run_search(dir.path(), &output, "0", &["synthetic.mzML", "wider.mzML"]);
    let first = output.join("synthetic.mzML");
    let second = output.join("wider.mzML");
    let first_summary = read_json(&first.join("summary.json"));
    let second_summary = read_json(&second.join("summary.json"));
    assert_eq!(first_summary["counts"]["targets_written"], 1);
    assert_eq!(second_summary["counts"]["targets_written"], 2);
    for key in ["library_fingerprint", "entry_key_fingerprint"] {
        let first_hash = first_summary[key].as_str().unwrap();
        let second_hash = second_summary[key].as_str().unwrap();
        assert_ne!(first_hash, second_hash, "{key}");
    }
    assert_trace(
        &first,
        [
            ("PEPTIDEK", "", "", "|phase6_written"),
            ("PEPTIDER", "", "library", "library"),
        ],
    );
    assert_trace(
        &second,
        [
            ("PEPTIDEK", "", "", "|phase6_written"),
            ("PEPTIDER", "", "", "|phase6_written"),
        ],
    );
}

#[test]
fn rescored_output_keeps_rows_at_the_cutoff_and_the_schema_below_it() {
    let dir = tempfile::tempdir().unwrap();
    let (library, trace) = rescored_fixture();
    write_search_inputs(dir.path(), &library, &trace);
    let output = dir.path().join("out");
    run_search(dir.path(), &output, "0.125", &["synthetic.mzML"]);
    let sample = output.join("synthetic.mzML");
    let summary = read_json(&sample.join("summary.json"));
    let calibration_path = sample.join("calibration.json");
    let calibration_bytes = fs::read(&calibration_path).unwrap();
    let calibration = read_json(&calibration_path);
    assert_eq!(calibration["version"], "v9");
    assert_eq!(calibration["library"]["n_entries"], 16);
    assert_eq!(calibration["run"], json!({"rt_range_seconds": [6.0, 7.8]}));
    assert_eq!(
        calibration["rt"],
        json!({"fit": {"kind": "whole_run", "reason": "no_fit"}})
    );
    assert_eq!(calibration["ms2_mz"]["errors"]["n"], 64);
    assert_eq!(calibration["mobility"]["fit"]["kind"], "absent");
    assert_eq!(
        calibration.get("ms2_intensity_per_count"),
        Some(&Value::Null)
    );

    let populated = open_results(&sample, "rescored");
    let rows = populated
        .get_row_iter(None)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(rows.len(), 8);
    for row in &rows {
        assert_eq!(column(row, "qvalue"), &Field::Float(0.125));
        assert_eq!(column(row, "is_target"), &Field::Bool(true));
    }
    let mut sequences = rows
        .iter()
        .map(|row| {
            let Field::Str(sequence) = column(row, "sequence") else {
                panic!("expected a peptide sequence");
            };
            sequence.as_str()
        })
        .collect::<Vec<_>>();
    sequences.sort_unstable();
    assert_eq!(
        sequences,
        [
            "PEPTIDAK", "PEPTIDDK", "PEPTIDEK", "PEPTIDGK", "PEPTIDNK", "PEPTIDPK", "PEPTIDSK",
            "PEPTIDTK"
        ]
    );
    assert_trace(
        &sample,
        [
            (
                "PEPTIDAK",
                "0.125",
                "",
                &format!("{SUPERVISED}|phase6_written"),
            ),
            ("PEPTIDCK", "1.0", "phase6_qvalue_filter", SUPERVISED),
        ],
    );
    run_search(dir.path(), &output, "0.1249", &["synthetic.mzML"]);
    let filtered = read_json(&sample.join("summary.json"));
    assert_rescored_counts(&summary, 8);
    assert_rescored_counts(&filtered, 0);
    assert_ne!(summary["config_hash"], filtered["config_hash"]);
    assert_eq!(fs::read(&calibration_path).unwrap(), calibration_bytes);
    assert_trace(
        &sample,
        [
            ("PEPTIDAK", "0.125", "phase6_qvalue_filter", SUPERVISED),
            ("PEPTIDCK", "1.0", "phase6_qvalue_filter", SUPERVISED),
        ],
    );

    let empty = open_results(&sample, "rescored");
    let empty_meta = empty.metadata().file_metadata();
    let populated_meta = populated.metadata().file_metadata();
    assert_eq!(empty_meta.num_rows(), 0);
    assert!(empty.get_row_iter(None).unwrap().next().is_none());
    assert_eq!(empty_meta.schema_descr(), populated_meta.schema_descr());
    assert_eq!(
        empty_meta.key_value_metadata(),
        populated_meta.key_value_metadata()
    );
}

/// A library from `merge` says how sure the experiment is of each peptide.
#[test]
fn a_peptide_is_no_surer_in_a_run_than_in_its_experiment() {
    let dir = tempfile::tempdir().unwrap();
    let (library, trace) = rescored_fixture();
    let name = "MS:1003061|library spectrum name=PEPTIDAK\n";
    let experiment = |qvalue: f32| {
        format!(
            "[1]MS:1003275|other attribute name=timsseek:experiment_qvalue\n\
             [1]MS:1003276|other attribute value={qvalue}\n"
        )
    };
    let library = library.replace(name, &format!("{name}{}", experiment(0.25)));
    // Decoys that passed the experiment have one too, and are not held to it.
    let decoy = "MS:1003072|spectrum origin type";
    let library = library.replace(decoy, &format!("{}{decoy}", experiment(1.0)));
    write_search_inputs(dir.path(), &library, &trace);
    let output = dir.path().join("out");
    run_search(dir.path(), &output, "1", &["synthetic.mzML"]);

    let results = open_results(&output.join("synthetic.mzML"), "rescored");
    let rows: Result<Vec<_>, _> = results.get_row_iter(None).unwrap().collect();
    let (targets, decoys): (Vec<_>, Vec<_>) =
        (rows.unwrap().into_iter()).partition(|row| column(row, "is_target") == &Field::Bool(true));
    assert_eq!((targets.len(), decoys.len()), (8, 8));
    assert!(
        decoys
            .iter()
            .any(|row| column(row, "run_qvalue") != &Field::Float(1.0))
    );
    for row in &decoys {
        assert_eq!(column(row, "qvalue"), column(row, "run_qvalue"));
    }
    for row in &targets {
        let from_experiment = column(row, "sequence") == &Field::Str("PEPTIDAK".into());
        let qvalue = if from_experiment { 0.25 } else { 0.125 };
        assert_eq!(column(row, "qvalue"), &Field::Float(qvalue));
        assert_eq!(column(row, "run_qvalue"), &Field::Float(0.125));
    }
}

fn assert_rescored_counts(summary: &Value, targets_written: u32) {
    assert_eq!(summary["score_kind"], "rescored");
    assert_eq!(
        summary["counts"],
        json!({
            "phase1_passed_filter": 16, "phase1_scored": 16,
            "targets_scored": 8, "decoys_scored": 8,
            "targets_after_competition": 8, "decoys_after_competition": 8,
            "targets_written": targets_written, "decoys_written": 0,
            "targets_at_1pct_qval": 0, "targets_at_5pct_qval": 0, "targets_at_10pct_qval": 0,
            "empirical_library_entries": null,
        })
    );
}

fn write_search_inputs(root: &Path, library: &str, trace: &str) -> String {
    let mzml = synthetic_mzml::synthetic_dia_mzml();
    fs::write(root.join("synthetic.mzML"), &mzml).unwrap();
    fs::write(root.join("summary.mzspeclib.txt"), library).unwrap();
    fs::write(root.join("trace.tsv"), trace).unwrap();
    let config = include_str!("../assets/default_config.toml")
        .replace("chunk_size = 20000", "chunk_size = 1");
    let config = config + "\n[diagnostics]\ntrace_precursors = 'trace.tsv'\n";
    fs::write(root.join("search.toml"), config).unwrap();
    mzml
}

/// Runs in which nothing passes can still be merged with others later; runs
/// without decoys have no q-values to merge.
#[test]
fn merge_accepts_a_run_where_nothing_passes_and_refuses_one_without_decoys() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let (library, trace) = rescored_fixture();
    write_search_inputs(root, &library, &trace);
    run_search(root, &root.join("out"), "1", &["synthetic.mzML"]);
    for (input, output) in [("out/synthetic.mzML", "first"), ("first", "second")] {
        let (merged, stderr) = merge(root, &[input], output, &[]);
        assert!(merged, "{stderr}");
        assert!(stderr.contains("no peptide passes 5%"), "{stderr}");
        assert!(
            !root
                .join(output)
                .join("experiment_library.mzspeclib.txt.gz")
                .exists()
        );
    }
    let table = |output: &str| fs::read(root.join(output).join("precursors.parquet")).unwrap();
    assert_eq!(table("first"), table("second"));

    let trace = "modified\tcharge\nPEPTIDEK\t2\nPEPTIDER\t2\n";
    write_search_inputs(root, LIBRARY, trace);
    run_search(root, &root.join("out"), "1", &["synthetic.mzML"]);
    let (merged, stderr) = merge(root, &["out/synthetic.mzML"], "third", &[]);
    assert!(!merged);
    assert!(stderr.contains("searched without decoys"), "{stderr}");
    assert_eq!(fs::read_dir(root.join("third")).unwrap().count(), 0);
}

fn merge(root: &Path, inputs: &[&str], output: &str, options: &[&str]) -> (bool, String) {
    let run = Command::new(env!("CARGO_BIN_EXE_timsseek"))
        .current_dir(root)
        .arg("merge")
        .args(inputs)
        .args(["-o", output])
        .args(options)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&run.stderr).into_owned();
    (run.status.success(), stderr)
}

/// The prediction fails after the runs are pooled.
#[test]
fn a_merge_that_fails_keeps_the_one_it_would_have_replaced() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let (library, trace) = rescored_fixture();
    write_search_inputs(root, &library, &trace);
    run_search(root, &root.join("out"), "1", &["synthetic.mzML"]);
    let (merged, stderr) = merge(root, &["out/synthetic.mzML"], "merged", &[]);
    assert!(merged, "{stderr}");
    let files = || -> BTreeMap<_, _> {
        fs::read_dir(root.join("merged"))
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .map(|path| (path.clone(), fs::read(path).unwrap()))
            .collect()
    };
    let before = files();
    assert!(before.contains_key(&root.join("merged/precursors.parquet")));

    let model = "[library.prediction]\nmodel = 'file:absent.model'\n";
    fs::write(root.join("absent.toml"), model).unwrap();
    let options = ["--overwrite", "--config", "absent.toml"];
    let (merged, stderr) = merge(root, &["merged"], "merged", &options);
    assert!(!merged);
    assert!(stderr.contains("absent.model"), "{stderr}");
    assert_eq!(files(), before);

    let (merged, stderr) = merge(root, &["merged"], "merged", &["--overwrite"]);
    assert!(merged, "a merge can replace its own input: {stderr}");
}

#[test]
fn a_command_that_only_works_locally_refuses_a_remote_path_by_flag() {
    let dir = tempfile::tempdir().unwrap();
    for (flag, command) in [
        (
            "--out",
            "library predict fasta p.fasta --out s3://bkt/l.mzspeclib.txt",
        ),
        (
            "<PATH>",
            "library predict fasta s3://bkt/p.fasta --out l.mzspeclib.txt",
        ),
        (
            "--output",
            "library filter --input l --output s3://bkt/l --precursor-mz 1:2",
        ),
        ("--log-path", "search --log-path s3://bkt/log"),
    ] {
        let run = Command::new(env!("CARGO_BIN_EXE_timsseek"))
            .current_dir(dir.path())
            .args(command.split(' '))
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success());
        assert!(stderr.contains(flag), "{stderr}");
        assert!(stderr.contains("only a local path works here"), "{stderr}");
    }
    assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 0);
}

/// Search into a store, merge from it and into it. Run it as the MinIO test of
/// `tims_stage` (see `docs/development.md`).
#[test]
#[ignore = "requires MinIO; run explicitly with --ignored"]
fn a_merge_reads_from_and_writes_to_a_store() {
    let variable = |name| std::env::var(name).unwrap_or_else(|_| panic!("{name} must be set"));
    let nonce = std::time::UNIX_EPOCH.elapsed().unwrap().as_nanos();
    let bucket = variable("MINIO_TEST_BUCKET");
    let store = format!("s3://{bucket}/merge/{nonce}");
    let endpoint = variable("MINIO_TEST_ENDPOINT");
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let (library, trace) = rescored_fixture();
    write_search_inputs(root, &library, &trace);
    let waiting = root.join("waiting");
    fs::create_dir(&waiting).unwrap();
    let staging = format!("\n[staging]\ntempdir_root = '{}'\n", waiting.display());
    let config = fs::read_to_string(root.join("search.toml")).unwrap() + &staging;
    fs::write(root.join("search.toml"), config).unwrap();
    fs::write(root.join("merge.toml"), &staging).unwrap();

    let timsseek = |arguments: &[&str]| {
        let run = Command::new(env!("CARGO_BIN_EXE_timsseek"))
            .current_dir(root)
            .env("AWS_ENDPOINT_URL", &endpoint)
            // MinIO's own, and ahead of any the user has.
            .env("AWS_ACCESS_KEY_ID", "minioadmin")
            .env("AWS_SECRET_ACCESS_KEY", "minioadmin")
            .env_remove("AWS_SESSION_TOKEN")
            // Nothing may fall back to the system's folder.
            .env("TMPDIR", root.join("absent"))
            .args(arguments)
            .output()
            .unwrap();
        let output = [run.stdout, run.stderr].concat();
        let output = String::from_utf8_lossy(&output).into_owned();
        (run.status.success(), output)
    };
    let searched = format!("{store}/out");
    let (done, output) = timsseek(&[
        "search",
        "--config",
        "search.toml",
        "--speclib-uri",
        "summary.mzspeclib.txt",
        "--raw-inputs",
        "synthetic.mzML",
        "--max-qvalue",
        "1",
        "--output-uri",
        &searched,
    ]);
    assert!(done, "{output}");

    let run = format!("{searched}/synthetic.mzML/");
    let first = format!("{store}/first");
    let merge = |input: &str, output: &str, options: &[&str]| {
        let arguments = ["merge", input, "-o", output, "--config", "merge.toml"];
        timsseek(&[&arguments, options].concat())
    };
    let (done, output) = merge(&run, &first, &[]);
    assert!(done, "{output}");
    let (done, output) = merge(&run, &first, &[]);
    assert!(!done && output.contains("pass --overwrite"), "{output}");
    let (done, output) = merge(&run, &first, &["--overwrite"]);
    assert!(done, "{output}");
    let (done, output) = merge(&first, &first, &["--overwrite"]);
    assert!(done, "a merge can replace its own input: {output}");
    let (done, output) = merge(&first, "second", &[]);
    assert!(done, "{output}");
    let (done, output) = merge(&searched, "third", &[]);
    assert!(!done && output.contains("holds neither"), "{output}");

    let summary = fs::read(root.join("second/merge_summary.json")).unwrap();
    let summary: Value = serde_json::from_slice(&summary).unwrap();
    assert_eq!(summary["runs"][0]["path"], run.trim_end_matches('/'));
    assert_eq!(fs::read_dir(waiting).unwrap().count(), 0);
    assert!(!root.join("s3:").exists());
}

#[test]
fn ms1_only_exits_with_a_dia_diagnostic() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    write_search_inputs(root, LIBRARY, "modified\tcharge\nPEPTIDEK\t2\n");
    let ms1 = synthetic_mzml::spectrum(0, "scan=1", 1, 0.1, None, &[(500.0, 1000.0)]);
    fs::write(
        root.join("ms1.mzML"),
        synthetic_mzml::mzml_document(&ms1, 1),
    )
    .unwrap();
    let run = search_command(root, &root.join("output"), "0", &["ms1.mzML"])
        .output()
        .unwrap();
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(run.status.code().is_some_and(|code| code != 0), "{log}");
    assert!(log.contains("is this a DIA run?"), "{log}");
    assert!(!log.contains("panicked"), "{log}");
}

fn search_command(root: &Path, output: &Path, cutoff: &str, inputs: &[&str]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_timsseek"));
    command
        .arg("search")
        .current_dir(root)
        .env("RAYON_NUM_THREADS", "2");
    for input in inputs {
        command.arg("--raw-inputs").arg(root.join(input));
    }
    command
        .arg("--speclib-uri")
        .arg(root.join("summary.mzspeclib.txt"))
        .arg("--output-uri")
        .arg(output)
        .args([
            "--config",
            "search.toml",
            "--decoy-strategy",
            "never",
            "--rescore-model",
            "lda",
        ])
        .args(["--no-feature-stats", "--overwrite", "--max-qvalue", cutoff]);
    command
}

fn run_search(root: &Path, output: &Path, cutoff: &str, inputs: &[&str]) {
    let run = search_command(root, output, cutoff, inputs)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
}

fn read_json(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}

fn open_results(sample: &Path, mode: &str) -> SerializedFileReader<File> {
    let reader =
        SerializedFileReader::new(File::open(sample.join("results.parquet")).unwrap()).unwrap();
    let metadata = reader.metadata().file_metadata();
    let key = |name| {
        metadata
            .key_value_metadata()
            .unwrap()
            .iter()
            .find(|key| key.key == name)
            .and_then(|key| key.value.as_deref())
    };
    assert_eq!(key("result_mode"), Some(mode));
    assert_eq!(key("results_format_version"), Some("8"));
    let columns = metadata.schema_descr().columns();
    assert!(columns.iter().any(|column| column.name() == "main_score"));
    for name in ["qvalue", "discriminant_score"] {
        assert_eq!(
            columns.iter().any(|column| column.name() == name),
            mode == "rescored"
        );
    }
    reader
}

fn column<'a>(row: &'a Row, name: &str) -> &'a Field {
    row.get_column_iter()
        .find(|(column, _)| *column == name)
        .unwrap()
        .1
}

const PHASE3: &str = concat!(
    "library|phase3_precursor_range|phase3_expected_fragments|phase3_extraction",
    "|phase3_apex|phase3_finalize|phase3_scored",
);
const SUPERVISED: &str =
    "|phase4_deduplication|phase4_competition|phase5_rescore|phase6_qvalue_filter";

fn assert_trace(sample: &Path, expected: [(&str, &str, &str, &str); 2]) {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(sample.join("precursor_trace.tsv"))
        .unwrap();
    let headers = reader.headers().unwrap().clone();
    let column = |name| headers.iter().position(|column| column == name).unwrap();
    let rows = reader.records().collect::<Result<Vec<_>, _>>().unwrap();
    assert_eq!(rows.len(), expected.len());
    for (row, (sequence, qvalue, dropped_stage, stages)) in rows.iter().zip(expected) {
        assert_eq!(&row[column("modified")], sequence);
        assert_eq!(&row[column("qvalue")], qvalue, "{sequence}");
        assert_eq!(&row[column("dropped_stage")], dropped_stage, "{sequence}");
        let reached = &row[column("reached_stages")];
        assert_eq!(
            reached.strip_prefix(PHASE3).unwrap_or(reached),
            stages,
            "{sequence}"
        );
    }
}

fn rescored_fixture() -> (String, String) {
    let mut library = String::with_capacity(6_000);
    library.push_str(LIBRARY.split_once("<Spectrum=").unwrap().0);
    // The observed 300:350 peak ratio is 2:1. Within-class variation keeps
    // the LDA fit usable, while reversing the ratio separates the labels.
    for (offset, residue) in "ADEGNPSTCFHIKLMQ".chars().enumerate() {
        let sequence = format!("PEPTID{residue}K");
        let key = offset + 1;
        let ratio = 40 + (key % 8) * 2;
        let (origin, first, second) = if key <= 8 {
            ("", 100, ratio)
        } else {
            (
                "MS:1003072|spectrum origin type=MS:1003195|unnatural peptidoform decoy spectrum\n",
                ratio,
                100,
            )
        };
        writeln!(
            library,
            "\
<Spectrum={key}>
MS:1003061|library spectrum name={sequence}
{origin}MS:1000041|charge state=2
MS:1000744|selected ion m/z=401.0
MS:1003059|number of peaks=2
<Analyte=1>
MS:1003270|proforma peptidoform ion notation={sequence}/2
<Peaks>
300.0\t{first}\tb2/0.0
350.0\t{second}\ty3/0.0
"
        )
        .unwrap();
    }
    (
        library,
        "modified\tcharge\nPEPTIDAK\t2\nPEPTIDCK\t2\n".into(),
    )
}
