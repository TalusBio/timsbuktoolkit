//! mzSpecLib text, gzipped: the entries [`super`] reads back.
//!
//! ```text
//! <mzSpecLib>              LibraryHeader: names, facts
//! <AttributeSet ...>       what every entry shares
//! <Spectrum=1>             LibraryEntry
//! <Spectrum=2>             LibraryEntry
//! ```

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
use rt_calibration::{
    LibraryRT,
    RtAxis,
};

use super::{
    EXPERIMENT_QVALUE,
    MSSPECULATOR_DECOY_GROUP,
    RETENTION_SCALE,
};
use crate::IonAnnot;
use crate::chemistry::analyte::PeptideRef;
use crate::models::SourceId;

/// One precursor of a library.
pub trait LibraryEntry {
    fn name(&self) -> SourceId<'_>;
    fn peptide(&self) -> PeptideRef<'_>;
    fn charge(&self) -> u8;
    fn precursor_mz(&self) -> f64;
    /// On the axis the header names.
    fn library_rt(&self) -> Option<LibraryRT<f32>>;
    fn mobility_ook0(&self) -> Option<f32>;
    fn is_decoy(&self) -> bool;
    /// Shared by a target and the decoy it competes with.
    fn decoy_group(&self) -> Option<u64>;
    fn experiment_qvalue(&self) -> Option<f32>;
    /// In any order; they are written by m/z.
    fn peaks(&self) -> impl Iterator<Item = LibraryPeak>;
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LibraryPeak {
    pub ion: IonAnnot,
    pub mz: f64,
    pub intensity: f32,
}

/// What a library says about itself.
pub struct LibraryHeader<'a> {
    pub name: &'a str,
    pub description: &'a str,
    pub software_version: &'a str,
    pub spectra: SpectraOrigin<'a>,
    pub rt_axis: &'a RtAxis,
    pub facts: &'a [Fact],
}

/// Where the spectra of a library come from.
pub enum SpectraOrigin<'a> {
    Predicted,
    Measured {
        /// Tells apart searches of one run.
        identifier: &'a str,
        spectrum_file: &'a str,
        command_line: &'a str,
    },
}

/// One thing a file says about how it was made.
pub struct Fact {
    pub name: &'static str,
    pub value: String,
}

impl Fact {
    pub fn new(name: &'static str, value: impl Display) -> Self {
        Self {
            name,
            value: value.to_string(),
        }
    }

    /// As `low:high`.
    pub fn range<T: Display>(name: &'static str, [low, high]: [T; 2]) -> Self {
        Self::new(name, format_args!("{low}:{high}"))
    }
}

pub struct LibraryWriter<'a> {
    out: GzEncoder<BufWriter<File>>,
    rt_axis: &'a RtAxis,
    entries: usize,
}

impl<'a> LibraryWriter<'a> {
    /// Start a library in a new file at `path`.
    pub fn create(path: &Path, header: &LibraryHeader<'a>) -> io::Result<Self> {
        let file = BufWriter::new(File::create(path)?);
        let mut out = GzEncoder::new(file, Compression::fast());
        write_header(&mut out, header)?;
        Ok(Self {
            out,
            rt_axis: header.rt_axis,
            entries: 0,
        })
    }

    /// # Errors
    /// A failed write, or a peptide whose modifications are not known.
    pub fn write(&mut self, entry: &impl LibraryEntry) -> io::Result<()> {
        self.entries += 1;
        write_entry(&mut self.out, self.entries, self.rt_axis, entry)
    }

    pub fn finish(self) -> io::Result<()> {
        self.out.finish()?.flush()
    }
}

fn write_header(out: &mut impl Write, header: &LibraryHeader<'_>) -> io::Result<()> {
    let LibraryHeader {
        name,
        description,
        software_version,
        spectra,
        rt_axis,
        facts,
    } = header;
    writeln!(out, "<mzSpecLib>")?;
    writeln!(out, "MS:1003186|library format version=1.0")?;
    writeln!(out, "MS:1003188|library name={name}")?;
    writeln!(out, "MS:1003189|library description={description}")?;
    writeln!(out, "MS:1003200|software version={software_version}")?;
    if let SpectraOrigin::Measured {
        identifier,
        spectrum_file,
        command_line,
    } = spectra
    {
        writeln!(out, "MS:1003187|library identifier={identifier}")?;
        writeln!(out, "MS:1001885|command-line parameters={command_line}")?;
        writeln!(out, "MS:1003203|constituent spectrum file={spectrum_file}")?;
    }
    for (index, Fact { name, value }) in facts.iter().enumerate() {
        write_attribute(out, index + 1, format_args!("timsseek:{name}"), value)?;
    }
    if let RtAxis::NormalizedIndex { scale: Some(scale) } = rt_axis {
        write_attribute(out, facts.len() + 1, RETENTION_SCALE, scale)?;
    }
    writeln!(out, "<AttributeSet Spectrum=all>")?;
    writeln!(out, "MS:1000511|ms level=2")?;
    match spectra {
        SpectraOrigin::Predicted => {
            let predicted = "MS:1003074|predicted spectrum";
            writeln!(out, "MS:1003065|spectrum aggregation type={predicted}")?;
            writeln!(out, "MS:1003072|spectrum origin type={predicted}")?;
        }
        SpectraOrigin::Measured { .. } => {
            writeln!(
                out,
                "MS:1003065|spectrum aggregation type=MS:1003066|singleton spectrum"
            )?;
            writeln!(
                out,
                "MS:1003072|spectrum origin type=MS:1003424|selected fragment theoretical m/z observed intensity spectrum"
            )?;
        }
    }
    writeln!(out, "<AttributeSet Spectrum=Decoy>")?;
    writeln!(
        out,
        "MS:1003072|spectrum origin type=MS:1003195|unnatural peptidoform decoy spectrum"
    )
}

fn write_entry(
    out: &mut impl Write,
    key: usize,
    rt_axis: &RtAxis,
    entry: &impl LibraryEntry,
) -> io::Result<()> {
    let charge = entry.charge();
    let sequence = entry
        .peptide()
        .sequence()
        .ok_or_else(|| io::Error::other(format!("{}: unknown modifications", entry.name())))?;
    writeln!(out, "<Spectrum={key}>")?;
    writeln!(out, "MS:1003061|library spectrum name={}", entry.name())?;
    if entry.is_decoy() {
        writeln!(out, "MS:1003212|library attribute set name=Decoy")?;
    }
    writeln!(out, "MS:1000041|charge state={charge}")?;
    writeln!(out, "MS:1000744|selected ion m/z={}", entry.precursor_mz())?;
    if let Some(rt) = entry.library_rt() {
        write_rt(out, rt_axis, rt.0)?;
    }
    if let Some(ook0) = entry.mobility_ook0() {
        writeln!(out, "MS:1002815|inverse reduced ion mobility={ook0}")?;
    }
    if let Some(group) = entry.decoy_group() {
        write_attribute(out, 2, MSSPECULATOR_DECOY_GROUP, group)?;
    }
    if let Some(qvalue) = entry.experiment_qvalue() {
        write_attribute(out, 3, EXPERIMENT_QVALUE, qvalue)?;
    }
    let mut peaks: Vec<_> = entry.peaks().collect();
    peaks.sort_by(|a, b| a.mz.total_cmp(&b.mz));
    writeln!(out, "MS:1003059|number of peaks={}", peaks.len())?;
    writeln!(out, "<Analyte=1>")?;
    writeln!(
        out,
        "MS:1003270|proforma peptidoform ion notation={sequence}/{charge}"
    )?;
    writeln!(out, "<Peaks>")?;
    for LibraryPeak { ion, mz, intensity } in peaks {
        writeln!(out, "{mz}\t{intensity}\t{ion}")?;
    }
    writeln!(out)
}

/// A name and value that have no term of their own, tied by their group.
fn write_attribute(
    out: &mut impl Write,
    group: usize,
    name: impl Display,
    value: impl Display,
) -> io::Result<()> {
    writeln!(out, "[{group}]MS:1003275|other attribute name={name}")?;
    writeln!(out, "[{group}]MS:1003276|other attribute value={value}")
}

fn write_rt(out: &mut impl Write, axis: &RtAxis, rt: f32) -> io::Result<()> {
    match axis {
        RtAxis::Seconds => {
            writeln!(out, "[1]MS:1000894|retention time={rt}")?;
            writeln!(out, "[1]UO:0000000|unit=UO:0000010|second")
        }
        RtAxis::NormalizedIndex { scale: _ } => {
            // No minutes, but the format wants a time unit.
            writeln!(out, "[1]MS:1000896|normalized retention time={rt}")?;
            writeln!(out, "[1]UO:0000000|unit=UO:0000031|minute")
        }
        RtAxis::Unspecified => writeln!(out, "MS:1000894|retention time={rt}"),
        RtAxis::Absent => unreachable!("an entry has a time, but its library no axis"),
    }
}
