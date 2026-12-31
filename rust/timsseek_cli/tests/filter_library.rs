use std::fs;
use std::io::{
    Read,
    Write,
};
use std::path::Path;
use std::process::{
    Command,
    Output,
};

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use sha2::{
    Digest,
    Sha256,
};
use timsseek::ReferenceLibrary;

const FIXTURE: &str = include_str!("test_data/filter-library.mzspeclib.txt");

fn filter(input: &Path, output: &Path, range: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_timsseek"))
        .args(["library", "filter"])
        .arg("--input")
        .arg(input)
        .arg("--output")
        .arg(output)
        .args(["--precursor-mz", range])
        .output()
        .unwrap()
}

fn assert_counts(run: &Output) {
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(run.stdout.is_empty());
    let report: serde_json::Value = serde_json::from_slice(&run.stderr).unwrap();
    assert_eq!(
        report,
        serde_json::json!({"event": "done", "kept": 4, "total": 6})
    );
}

fn assert_preserved(text: &str, source: &[u8], newline: &str, fixture: &str) {
    let digest = Sha256::digest(source);
    let property = format!(
        "[8]MS:1003275|other attribute name=timsseek:precursor_mz_filter{newline}\
         [8]MS:1003276|other attribute value=500:600 source_sha256={digest:x}{newline}"
    );
    assert!(text.contains(&format!("{property}<AttributeSet Spectrum=all>")));
    let mut expect_kept = true;
    let mut expected = String::with_capacity(fixture.len());
    for line in fixture.split_inclusive('\n') {
        match line.trim_end() {
            "<Spectrum=2>" | "<Spectrum=11>" => expect_kept = false,
            "<Spectrum=7>" | "<Spectrum=18>" => expect_kept = true,
            _ => {}
        }
        if expect_kept {
            expected.push_str(line);
        }
    }
    assert_eq!(text.replace(&property, ""), expected);
}

#[test]
fn range_keeps_original_blocks_and_reloads_like_an_arena_filter() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt");
    let output = dir.path().join("output.mzspeclib.txt");
    fs::write(&input, FIXTURE).unwrap();
    assert_counts(&filter(&input, &output, "500:600"));
    assert_preserved(
        &fs::read_to_string(&output).unwrap(),
        FIXTURE.as_bytes(),
        "\n",
        FIXTURE,
    );

    let load = |path: &Path, range: std::ops::RangeInclusive<f64>| {
        let library = ReferenceLibrary::from_file(path, Default::default()).unwrap();
        let geometry = library.geometry();
        geometry
            .rows()
            .filter_map(|row| {
                let mz = geometry.precursor_mz(row);
                range.contains(&mz).then(|| {
                    (
                        geometry.library_id(row).to_string(),
                        mz,
                        geometry.is_decoy(row),
                        geometry.decoy_group(row).to_string(),
                        library.fragment_intensities()[geometry.frag_range(row)].to_vec(),
                    )
                })
            })
            .collect::<Vec<_>>()
    };
    let expected = load(&input, 500.0..=600.0);
    let actual = load(&output, f64::NEG_INFINITY..=f64::INFINITY);
    assert_eq!(actual, expected);
    assert_eq!(
        actual
            .iter()
            .map(|(key, mz, decoy, _, _)| (key.as_str(), *mz, *decoy))
            .collect::<Vec<_>>(),
        [
            ("Lower bound target", 500.0, false),
            ("Upper bound decoy", 600.0, true),
            ("Lower bound decoy", 500.0, true),
            ("Upper bound target", 600.0, false)
        ]
    );
}

#[test]
fn a_split_group_fails_without_replacing_the_output() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt");
    let output = dir.path().join("output.mzspeclib.txt");
    fs::write(&output, "previous output").unwrap();
    for (changed, group) in [
        (
            FIXTURE.replacen("selected ion m/z=500", "selected ion m/z=499", 1),
            42,
        ),
        (
            FIXTURE.replace("monoisotopic m/z=600.00001", "monoisotopic m/z=601"),
            35,
        ),
    ] {
        fs::write(&input, changed).unwrap();
        let run = filter(&input, &output, "500:600");
        assert!(!run.status.success());
        assert!(
            String::from_utf8_lossy(&run.stderr).contains(&format!("splits decoy group {group}"))
        );
        assert_eq!(fs::read_to_string(&output).unwrap(), "previous output");
    }
}

#[test]
fn gzip_preserves_crlf_and_source_byte_fingerprint() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt.gz");
    let output = dir.path().join("output");
    let fixture = FIXTURE.replace('\n', "\r\n");
    let mut compressed = Vec::with_capacity(4096);
    // Multi-member input is legal gzip. Put a member boundary inside a text line.
    let (first, second) = fixture.as_bytes().split_at(21);
    for bytes in [first, second] {
        let mut encoder = GzEncoder::new(&mut compressed, Compression::fast());
        encoder.write_all(bytes).unwrap();
        encoder.finish().unwrap();
    }
    fs::write(&input, &compressed).unwrap();

    assert_counts(&filter(&input, &output, "500:600"));
    let mut text = String::with_capacity(fixture.len());
    MultiGzDecoder::new(fs::File::open(&output).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    assert_preserved(&text, &compressed, "\r\n", &fixture);
    assert_eq!(
        ReferenceLibrary::from_file(&output, Default::default())
            .unwrap()
            .geometry()
            .n_rows(),
        4
    );
}

#[test]
fn unsupported_input_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt");
    let output = dir.path().join("output.mzspeclib.txt");
    for (contents, error) in [
        (
            "precursor_mz,fragment_mz\n500,123\n".to_string(),
            "unsupported library format",
        ),
        (
            format!("{FIXTURE}<Cluster=1>\n"),
            "clusters may refer to removed spectra",
        ),
    ] {
        fs::write(&input, contents).unwrap();
        let run = filter(&input, &output, "500:600");
        assert!(!run.status.success());
        assert!(String::from_utf8_lossy(&run.stderr).contains(error));
        assert!(!output.exists());
    }
}

#[test]
fn unsupported_key_references_name_the_attribute() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt");
    let output = dir.path().join("output.mzspeclib.txt");
    for attribute in [
        "MS:1003263|similar spectrum keys",
        "MS:1003268|spectrum cluster member spectrum keys",
        "MS:1003298|contributing replicate spectrum keys",
    ] {
        let reference = format!("{attribute}=2\n");
        // Key 2 falls outside the requested range. Test both a header reference
        // and a grouped reference attached to a retained spectrum.
        for contents in [
            FIXTURE.replace(
                "<AttributeSet Spectrum=all>",
                &format!("{reference}<AttributeSet Spectrum=all>"),
            ),
            FIXTURE.replace("<Spectrum=7>\n", &format!("<Spectrum=7>\n[10]{reference}")),
        ] {
            fs::write(&input, contents).unwrap();
            let run = filter(&input, &output, "500:600");
            assert!(!run.status.success());
            assert!(String::from_utf8_lossy(&run.stderr).contains(attribute));
            assert!(!output.exists());
        }
    }
}

#[test]
fn direct_groups_do_not_hide_dangling_related_keys() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt");
    let output = dir.path().join("output.mzspeclib.txt");
    for related_key in [2, 99] {
        let contents = FIXTURE.replace(
            "<Spectrum=7>\n",
            &format!("<Spectrum=7>\nMS:1003259|related spectrum keys={related_key}\n"),
        );
        fs::write(&input, contents).unwrap();
        let run = filter(&input, &output, "500:600");
        assert!(!run.status.success());
        assert!(String::from_utf8_lossy(&run.stderr).contains(&format!(
            "spectrum 7 has a dangling related spectrum key {related_key}"
        ),));
        assert!(!output.exists());
    }
    let retained_link = FIXTURE.replace(
        "<Spectrum=7>\n",
        "<Spectrum=7>\nMS:1003259|related spectrum keys=35\n",
    );
    fs::write(&input, retained_link).unwrap();
    assert_counts(&filter(&input, &output, "500:600"));
    assert!(
        fs::read_to_string(&output)
            .unwrap()
            .contains("MS:1003259|related spectrum keys=35")
    );
}

#[test]
fn header_set_rejects_related_keys_used_only_by_dropped_spectra() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt");
    let output = dir.path().join("output.mzspeclib.txt");
    // Keys 2 and 11 both fall outside the range. Their set would survive.
    let contents = FIXTURE.replace(
        "<Spectrum=2>\n",
        "<AttributeSet Spectrum=Linked>\nMS:1003259|related spectrum keys=11\n\
         <Spectrum=2>\nMS:1003212|library attribute set name=Linked\n",
    );
    fs::write(&input, contents).unwrap();
    let run = filter(&input, &output, "500:600");
    assert!(!run.status.success());
    assert!(
        String::from_utf8_lossy(&run.stderr)
            .contains("unsupported spectrum key reference: MS:1003259|related spectrum keys")
    );
    assert!(!output.exists());
}

#[test]
fn related_keys_respect_both_rows_explicit_groups() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt");
    let output = dir.path().join("output.mzspeclib.txt");
    let direct_group = |key: u32, group: u32| {
        format!(
            "<Spectrum={key}>\n[10]MS:1003275|other attribute name=msspeculator:decoy_group\n\
         [10]MS:1003276|other attribute value={group}\n",
        )
    };
    // The reader uses group 70 on target 35 even though spectrum 18 refers
    // to it and therefore competes in group 35.
    let separate_groups = FIXTURE.replace("<Spectrum=35>\n", &direct_group(35, 70));
    fs::write(&input, &separate_groups).unwrap();
    let run = filter(&input, &output, "500:500");
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );

    let dropped_referrer = separate_groups.replace("selected ion m/z=600", "selected ion m/z=601");
    fs::write(&input, dropped_referrer).unwrap();
    let run = filter(&input, &output, "500:600");
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let keys = |path: &Path| {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|line| line.starts_with("<Spectrum="))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        keys(&output),
        ["<Spectrum=7>", "<Spectrum=24>", "<Spectrum=35>"]
    );

    let dropped_target =
        separate_groups.replace("monoisotopic m/z=600.00001", "monoisotopic m/z=601");
    fs::write(&input, dropped_target).unwrap();
    let run = filter(&input, &output, "500:600");
    assert!(!run.status.success());
    assert!(
        String::from_utf8_lossy(&run.stderr)
            .contains("spectrum 18 has a dangling related spectrum key 35",)
    );

    // An explicit group on the referring row never supplies a group for the
    // target, even when the number equals the referenced key.
    let direct_referrer = FIXTURE
        .replace("<Spectrum=18>\n", &direct_group(18, 35))
        .replace("selected ion m/z=600", "selected ion m/z=601");
    fs::write(&input, direct_referrer).unwrap();
    let run = filter(&input, &output, "500:600");
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert_eq!(
        keys(&output),
        ["<Spectrum=7>", "<Spectrum=24>", "<Spectrum=35>"]
    );
}

#[test]
fn section_limit_counts_exact_header_and_spectrum_bytes() {
    const LIMIT: usize = 16 * 1024 * 1024;
    const HEADER: &[u8] = b"<mzSpecLib>\n";
    const FIRST: &[u8] = b"<Spectrum=12345>\nMS:1000744|selected ion m/z=500\n<Peaks>\n";
    const SECOND: &[u8] = b"<Spectrum=42>\nMS:1000744|selected ion m/z=500\n<Peaks>\n";
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.mzspeclib.txt");
    let output = dir.path().join("output.mzspeclib.txt");
    let padding = vec![b'x'; LIMIT];
    let write_library = |sections: &[(&[u8], usize)]| {
        let mut file = fs::File::create(&input).unwrap();
        for &(prefix, length) in sections {
            file.write_all(prefix).unwrap();
            if length > prefix.len() {
                file.write_all(b"#").unwrap();
                file.write_all(&padding[..length - prefix.len() - 2])
                    .unwrap();
                file.write_all(b"\n").unwrap();
            }
        }
    };

    write_library(&[(HEADER, LIMIT), (FIRST, LIMIT), (SECOND, LIMIT)]);
    let run = filter(&input, &output, "500:600");
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let report: serde_json::Value = serde_json::from_slice(&run.stderr).unwrap();
    assert_eq!(
        report,
        serde_json::json!({"event": "done", "kept": 2, "total": 2})
    );

    for sections in [
        [
            (HEADER, LIMIT + 1),
            (FIRST, FIRST.len()),
            (SECOND, SECOND.len()),
        ],
        [
            (HEADER, HEADER.len()),
            (FIRST, LIMIT + 1),
            (SECOND, SECOND.len()),
        ],
        [
            (HEADER, HEADER.len()),
            (FIRST, FIRST.len()),
            (SECOND, LIMIT + 1),
        ],
    ] {
        write_library(&sections);
        let run = filter(&input, &output, "500:600");
        assert!(!run.status.success());
        assert!(String::from_utf8_lossy(&run.stderr).contains("exceeds 16 MiB"));
    }
}
