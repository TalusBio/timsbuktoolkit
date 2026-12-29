//! The confident peptides of a run, written as a library to search with.
//!
//! mzSpecLib text, gzipped. Targets only, so a search of it derives its decoys.

use std::ffi::OsString;
use std::fmt::Display;
use std::fs::File;
use std::io::{
    self,
    BufWriter,
    Write,
};
use std::path::Path;

use flate2::Compression;
use flate2::write::GzEncoder;
use timsquery::RtAxis;
use timsseek::ReferenceLibrary;
use timsseek::scoring::empirical::{
    EmpiricalSpectrum,
    MAX_FRAGMENTS,
    MAX_QVALUE,
    MIN_FRAGMENTS,
};

use crate::config::Config;
use crate::run_summary::{
    Fact,
    RunInput,
};

/// What was searched, and with which settings.
pub(crate) struct Search<'a> {
    pub input: &'a RunInput<'a>,
    pub config: &'a Config,
    pub library: &'a ReferenceLibrary,
}

/// Write `spectra`, measured in `search`, to a new file at `path`.
pub(crate) fn write(
    path: &Path,
    search: &Search<'_>,
    spectra: &[EmpiricalSpectrum],
) -> io::Result<()> {
    let file = BufWriter::new(File::create(path)?);
    let mut out = GzEncoder::new(file, Compression::fast());
    write_header(&mut out, search, spectra)?;
    for (index, spectrum) in spectra.iter().enumerate() {
        write_spectrum(&mut out, index + 1, search.library, spectrum)?;
    }
    out.finish()?.flush()
}

/// Everything needed to tell where the entries come from and how they were
/// made, without the files next to it.
fn write_header(
    out: &mut impl Write,
    search: &Search<'_>,
    spectra: &[EmpiricalSpectrum],
) -> io::Result<()> {
    let Search {
        input,
        config,
        library,
    } = search;
    writeln!(out, "<mzSpecLib>")?;
    writeln!(out, "MS:1003186|library format version=1.0")?;
    writeln!(out, "MS:1003187|library identifier={}", input.identifier())?;
    writeln!(out, "MS:1003188|library name={}", input.run_name)?;
    writeln!(
        out,
        "MS:1003189|library description=Confident targets of a timsseek search, as measured in the searched run"
    )?;
    let version = env!("CARGO_PKG_VERSION");
    writeln!(out, "MS:1003200|software version={version}")?;
    let arguments = command_line(std::env::args_os().skip(1));
    writeln!(out, "MS:1001885|command-line parameters={arguments}")?;
    writeln!(
        out,
        "MS:1003203|constituent spectrum file={}",
        input.input_uri
    )?;

    let mut facts = input.origin();
    // Not `library_rt_range`: a reader takes that as the range of this file.
    if let Some((low, high)) = library.rt_range() {
        facts.push(Fact::range("parent_library_rt_range", [low, high]));
    }
    facts.extend([
        Fact::new("config", serde_json::to_string(config)?),
        Fact::new("entries", spectra.len()),
        Fact::new("max_qvalue", MAX_QVALUE),
        Fact::new("decoys", "none"),
        Fact::new("fragments", format_args!("b and y ions, intact or without water or ammonia; the strongest {MIN_FRAGMENTS} to {MAX_FRAGMENTS}")),
        Fact::new("intensities", "summed over the apex cycle and its two neighbours, relative to the strongest"),
        Fact::new("retention_times", "observed apex, mapped to the axis of the parent library"),
    ]);
    if spectra
        .iter()
        .any(|spectrum| spectrum.mobility_ook0.is_some())
    {
        facts.push(Fact::new("ion_mobilities", "observed 1/K0"));
    }
    for (index, Fact { name, value }) in facts.iter().enumerate() {
        write_attribute(out, index + 1, format_args!("timsseek:{name}"), value)?;
    }
    if let RtAxis::NormalizedIndex { scale: Some(scale) } = library.geometry().rt_axis() {
        let name = "msspeculator:retention.normalized.scale";
        write_attribute(out, facts.len() + 1, name, scale)?;
    }

    writeln!(out, "<AttributeSet Spectrum=all>")?;
    writeln!(out, "MS:1000511|ms level=2")?;
    writeln!(
        out,
        "MS:1003065|spectrum aggregation type=MS:1003066|singleton spectrum"
    )?;
    writeln!(
        out,
        "MS:1003072|spectrum origin type=MS:1003424|selected fragment theoretical m/z observed intensity spectrum"
    )
}

/// The arguments on one line. One a shell would split, or that holds a line
/// break, is quoted and escaped.
fn command_line(arguments: impl Iterator<Item = OsString>) -> String {
    let quoted = arguments.map(|argument| {
        let argument = argument.to_string_lossy();
        if argument.is_empty() || argument.contains(|c: char| c.is_whitespace() || c == '"') {
            format!("{argument:?}")
        } else {
            argument.into_owned()
        }
    });
    quoted.collect::<Vec<_>>().join(" ")
}

/// A name and value that have no term of their own, tied by their group.
fn write_attribute(
    out: &mut impl Write,
    group: usize,
    name: impl Display,
    value: &str,
) -> io::Result<()> {
    writeln!(out, "[{group}]MS:1003275|other attribute name={name}")?;
    writeln!(out, "[{group}]MS:1003276|other attribute value={value}")
}

fn write_spectrum(
    out: &mut impl Write,
    key: usize,
    library: &ReferenceLibrary,
    spectrum: &EmpiricalSpectrum,
) -> io::Result<()> {
    let geometry = library.geometry();
    let charge = geometry.charge(spectrum.row);
    let peptide = geometry.analyte(spectrum.row).peptide.known();
    let sequence = peptide
        .and_then(|peptide| peptide.sequence())
        .expect("a measured spectrum has a known peptide");
    writeln!(out, "<Spectrum={key}>")?;
    writeln!(
        out,
        "MS:1003061|library spectrum name={}",
        geometry.output_id(spectrum.row)
    )?;
    writeln!(out, "MS:1000041|charge state={charge}")?;
    write_rt(out, geometry.rt_axis(), spectrum.library_rt.0)?;
    if let Some(ook0) = spectrum.mobility_ook0 {
        writeln!(out, "MS:1002815|inverse reduced ion mobility={ook0}")?;
    }
    writeln!(
        out,
        "MS:1003059|number of peaks={}",
        spectrum.fragments.len()
    )?;
    writeln!(out, "<Analyte=1>")?;
    writeln!(
        out,
        "MS:1003270|proforma peptidoform ion notation={sequence}/{charge}"
    )?;
    writeln!(
        out,
        "MS:1003053|theoretical monoisotopic m/z={}",
        spectrum.precursor_mz
    )?;
    writeln!(out, "<Peaks>")?;
    for fragment in &spectrum.fragments {
        writeln!(
            out,
            "{}\t{}\t{}",
            fragment.mz, fragment.intensity, fragment.ion
        )?;
    }
    writeln!(out)
}

/// On the axis and in the unit the searched library declared.
fn write_rt(out: &mut impl Write, axis: &RtAxis, rt: impl Display) -> io::Result<()> {
    match axis {
        RtAxis::Seconds => {
            writeln!(out, "[1]MS:1000894|retention time={rt}")?;
            writeln!(out, "[1]UO:0000000|unit=UO:0000010|second")
        }
        RtAxis::NormalizedIndex { scale: _ } => {
            writeln!(out, "MS:1000896|normalized retention time={rt}")
        }
        RtAxis::Unspecified => writeln!(out, "MS:1000894|retention time={rt}"),
        RtAxis::Absent => unreachable!("an RT curve needs a library RT"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run_summary::tests::overlapping_dia;
    use crate::run_summary::{
        Acquisition,
        LibraryProvenance,
    };
    use flate2::read::GzDecoder;
    use std::io::Read;
    use timsquery::{
        InputChecksum,
        IonAnnot,
        LibraryRT,
        Target,
    };
    use timsseek::models::LoadPolicy;
    use timsseek::scoring::empirical::EmpiricalFragment;

    const SEARCHED: &str = "<mzSpecLib>
MS:1003186|library format version=1.0
MS:1003188|library name=searched
[1]MS:1003275|other attribute name=msspeculator:retention.normalized.scale
[1]MS:1003276|other attribute value=anchors
<Spectrum=1>
MS:1003061|library spectrum name=first
MS:1000041|charge state=2
MS:1000744|selected ion m/z=538.25243
MS:1000896|normalized retention time=1.5
MS:1003059|number of peaks=1
<Analyte=1>
MS:1003270|proforma peptidoform ion notation=PEPTM[UNIMOD:35]IDEK/2
<Peaks>
605.31408\t1.0\ty5/0.0
";

    #[test]
    fn a_search_reads_back_what_was_written() {
        let dir = tempfile::tempdir().unwrap();
        let searched = dir.path().join("searched.mzspeclib.txt");
        std::fs::write(&searched, SEARCHED).unwrap();
        let searched = ReferenceLibrary::from_file(&searched, LoadPolicy::default()).unwrap();
        let geometry = searched.geometry();
        let peaks = [
            ("y4-H2O", 486.255_84, 0.5),
            ("y4", 504.266_40, 1.0),
            ("b5", 572.238_47, 0.25),
        ];
        let spectrum = EmpiricalSpectrum {
            row: geometry.rows().next().unwrap(),
            precursor_mz: 538.252_43,
            library_rt: LibraryRT(-3.25),
            mobility_ook0: Some(0.875),
            fragments: peaks
                .iter()
                .map(|&(ion, mz, intensity)| EmpiricalFragment {
                    ion: IonAnnot::try_from(ion).unwrap(),
                    mz,
                    intensity,
                })
                .collect(),
        };
        let path = dir.path().join("empirical.mzspeclib.txt.gz");
        let provenance = LibraryProvenance::new(
            Some("/data/searched.mzspeclib.txt".into()),
            LoadPolicy::default(),
            &searched,
        )
        .unwrap();
        let input = RunInput {
            run_name: "run",
            input_uri: "/data/run.d",
            input_checksum: &InputChecksum::Raw("0123456789abcdef".into()),
            library_provenance: &provenance,
            config_hash: "config-digest",
            acquisition: Acquisition::of(&overlapping_dia([[true; 4]; 2])),
        };
        let config = Config::default_config();
        let search = Search {
            input: &input,
            config: &config,
            library: &searched,
        };
        write(&path, &search, &[spectrum]).unwrap();

        let mut text = String::new();
        GzDecoder::new(File::open(&path).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        let config = serde_json::to_string(&config).unwrap();
        for line in [
            &format!("MS:1003187|library identifier={}", input.identifier()),
            "MS:1003203|constituent spectrum file=/data/run.d",
            "name=timsseek:parent_library_uri",
            "value=/data/searched.mzspeclib.txt",
            "name=timsseek:parent_library_rt_range",
            "value=1.5:1.5",
            "name=timsseek:rt_range_seconds",
            "value=0.1:0.4",
            "name=timsseek:config",
            &format!("value={config}"),
        ] {
            assert!(text.contains(&format!("{line}\n")), "{line}\n{text}");
        }

        let read = ReferenceLibrary::from_file(&path, LoadPolicy::default()).unwrap();
        let entry = read.geometry();
        let row = entry.rows().next().unwrap();
        assert_eq!(entry.rt_axis(), geometry.rt_axis());
        assert_eq!(entry.library_rt(row), Some(LibraryRT(-3.25)));
        assert_eq!(entry.output_id(row).to_string(), "first");
        assert_eq!(
            entry.analyte(row).peptide.known().unwrap().sequence(),
            Some("PEPTM[UNIMOD:35]IDEK".to_string())
        );
        let query = read.item_at(entry.flats().next().unwrap());
        assert_eq!(query.mobility_ook0(), Some(0.875));
        assert_eq!(query.precursor_charge(), 2);
        // The reader works each m/z out from the annotation, and sorts by it.
        for ((ion, mz), (name, expected, _)) in query.iter_fragments_refs().zip(peaks) {
            assert_eq!(ion.to_string(), name);
            assert!((mz - expected).abs() < 1e-3, "{name}: {mz} {expected}");
        }
        assert_eq!(read.fragment_intensities(), [0.5, 1.0, 0.25]);
        // Targets only, so the search derives the two mass-shift decoys.
        assert_eq!(read.len(), 3);
    }

    #[test]
    fn arguments_stay_on_one_line_and_apart() {
        let arguments = ["--name", "my run", "two\nlines", "plain"].map(OsString::from);
        assert_eq!(
            command_line(arguments.into_iter()),
            r#"--name "my run" "two\nlines" plain"#
        );
    }
}
