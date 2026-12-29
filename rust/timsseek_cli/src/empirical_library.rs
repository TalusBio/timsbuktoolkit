//! The confident peptides of a run, written as a library to search with.
//!
//! mzSpecLib text, gzipped. Targets only, so a search of it derives its decoys.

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
use timsseek::scoring::empirical::EmpiricalSpectrum;

/// Write `spectra`, measured from entries of `library`, to a new file at `path`.
pub(crate) fn write(
    path: &Path,
    library: &ReferenceLibrary,
    spectra: &[EmpiricalSpectrum],
) -> io::Result<()> {
    let file = BufWriter::new(File::create(path)?);
    let mut out = GzEncoder::new(file, Compression::fast());
    write_header(&mut out, library.geometry().rt_axis())?;
    for (index, spectrum) in spectra.iter().enumerate() {
        write_spectrum(&mut out, index + 1, library, spectrum)?;
    }
    out.finish()?.flush()
}

fn write_header(out: &mut impl Write, axis: &RtAxis) -> io::Result<()> {
    writeln!(out, "<mzSpecLib>")?;
    writeln!(out, "MS:1003186|library format version=1.0")?;
    writeln!(out, "MS:1003188|library name=timsseek empirical library")?;
    if let RtAxis::NormalizedIndex { scale: Some(scale) } = axis {
        writeln!(
            out,
            "[1]MS:1003275|other attribute name=msspeculator:retention.normalized.scale"
        )?;
        writeln!(out, "[1]MS:1003276|other attribute value={scale}")?;
    }
    writeln!(out, "<AttributeSet Spectrum=all>")?;
    writeln!(out, "MS:1000511|ms level=2")?;
    writeln!(
        out,
        "MS:1003072|spectrum origin type=MS:1003424|selected fragment theoretical m/z observed intensity spectrum"
    )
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
    writeln!(out, "MS:1000744|selected ion m/z={}", spectrum.precursor_mz)?;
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
    use timsquery::{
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
        write(&path, &searched, &[spectrum]).unwrap();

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
}
