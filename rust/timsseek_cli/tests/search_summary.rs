//! A search writes `summary.json` per run, and no `performance_report.json`.

use std::process::Command;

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

/// Decoys off, so the run takes the raw-score path the two-cycle synthetic run
/// can complete; the summary still carries the full identity and library.
#[test]
fn a_search_writes_a_summary_per_run() {
    let dir = tempfile::tempdir().unwrap();
    let mzml = dir.path().join("synthetic.mzML");
    let mzml_bytes = synthetic_mzml::synthetic_dia_mzml();
    std::fs::write(&mzml, &mzml_bytes).unwrap();
    let library = dir.path().join("summary.mzspeclib.txt");
    std::fs::write(&library, LIBRARY).unwrap();
    let output = dir.path().join("out");

    let run = Command::new(env!("CARGO_BIN_EXE_timsseek"))
        .arg("--raw-inputs")
        .arg(&mzml)
        .arg("--speclib-uri")
        .arg(&library)
        .arg("--output-uri")
        .arg(&output)
        .args(["--decoy-strategy", "never"])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );

    let sample = output.join("synthetic.mzML");
    assert!(!sample.join("performance_report.json").exists());
    let summary: serde_json::Value =
        serde_json::from_slice(&std::fs::read(sample.join("summary.json")).unwrap()).unwrap();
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
    let counts = &summary["counts"];
    assert_eq!(counts["decoys_scored"], 0);
    assert_eq!(counts["decoys_written"], 0);
    assert!(counts["targets_scored"].is_u64());
    assert_eq!(counts["targets_written"], counts["targets_scored"]);
    assert!(summary["timings_ms"]["load_index"].is_u64());

    let run_report: serde_json::Value =
        serde_json::from_slice(&std::fs::read(output.join("run_report.json")).unwrap()).unwrap();
    let outputs = run_report["files"][0]["outputs"].as_array().unwrap();
    assert!(
        outputs.iter().any(|uri| uri
            .as_str()
            .unwrap()
            .ends_with("synthetic.mzML/summary.json")),
        "{outputs:?}"
    );
}
