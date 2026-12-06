//! Opt-in dump of every Phase-1 candidate: where its apex is and what the
//! finder and the scorer say there, or why it got none. A diagnostic of
//! calibrant selection; the search never reads it.
//!
//! Tab-separated, one header line, then one row per candidate Phase 1 scores
//! (every slot Phase 1 visits past the precursor-range gate; convergence can
//! stop before visiting all): [`IDENTITY_COLUMNS`] then
//! [`Phase1Record::COLUMNS`](super::phase1_record::Phase1Record::COLUMNS).
//! `status` is `ok`, or the reason it has no apex (extraction or apex
//! finding); such a row's record is NaN.

use std::fmt::Write as _;
use std::io::{
    BufWriter,
    Write as _,
};
use std::path::Path;
use std::sync::Mutex;

use timsquery::Target;

use super::phase1_record::Phase1Record;
use crate::data_sources::reference_library::{
    RefQuery,
    ReferenceLibrary,
    ScoredIdentity,
};
use crate::scoring::skip::SkipReason;

/// Candidate identity columns, before the record.
pub const IDENTITY_COLUMNS: [&str; 6] = [
    "sequence",
    "charge",
    "is_target",
    "precursor_mz",
    "library_rt",
    "status",
];

/// The dump file of one Phase 1. Batches append whole, so rows never
/// interleave; the first write error is kept and returned by [`Self::finish`],
/// since Phase 1 workers have no error channel.
pub struct Phase1Dump {
    sink: Mutex<Sink>,
}

struct Sink {
    writer: BufWriter<std::fs::File>,
    error: Option<std::io::Error>,
}

impl Phase1Dump {
    /// Creates `path` (which must not exist) and writes the header.
    ///
    /// # Errors
    /// When the file cannot be created or written.
    pub fn create(path: &Path) -> std::io::Result<Self> {
        let mut writer = BufWriter::new(std::fs::File::create_new(path)?);
        let mut header = IDENTITY_COLUMNS
            .iter()
            .chain(&Phase1Record::COLUMNS)
            .copied()
            .collect::<Vec<_>>()
            .join("\t");
        header.push('\n');
        writer.write_all(header.as_bytes())?;
        Ok(Self {
            sink: Mutex::new(Sink {
                writer,
                error: None,
            }),
        })
    }

    /// Flushes the file.
    ///
    /// # Errors
    /// The first error any batch met while appending, or the flush's.
    pub fn finish(self) -> std::io::Result<()> {
        let Sink { mut writer, error } =
            self.sink.into_inner().expect("Phase-1 dump lock poisoned");
        match error {
            Some(error) => Err(error),
            None => writer.flush(),
        }
    }

    fn append(&self, rows: &str) {
        let mut sink = self.sink.lock().expect("Phase-1 dump lock poisoned");
        if sink.error.is_some() {
            return;
        }
        if let Err(error) = sink.writer.write_all(rows.as_bytes()) {
            sink.error = Some(error);
        }
    }
}

/// Rows of one batch, appended to the dump in one piece.
pub(super) struct Rows<'a> {
    dump: &'a Phase1Dump,
    library: &'a ReferenceLibrary,
    text: String,
}

impl<'a> Rows<'a> {
    pub(super) fn new(dump: &'a Phase1Dump, library: &'a ReferenceLibrary) -> Self {
        Self {
            dump,
            library,
            text: String::new(),
        }
    }

    /// Appends one candidate: its record, or why it has no pick.
    pub(super) fn push(&mut self, query: &RefQuery<'_>, record: Result<Phase1Record, SkipReason>) {
        let (status, record) = match record {
            Ok(record) => ("ok", record),
            Err(reason) => (reason.as_str(), Phase1Record::MISSING),
        };
        let sequence = self
            .library
            .geometry()
            .analyte(query.handles().row)
            .peptide
            .known()
            .and_then(|peptide| peptide.sequence())
            .unwrap_or_default();
        let out = &mut self.text;
        write!(
            out,
            "{sequence}\t{}\t{}\t{:.4}\t{}\t{status}",
            query.precursor_charge(),
            u8::from(query.is_target()),
            query.mono_precursor_mz(),
            query.library_rt().map_or(f32::NAN, |rt| rt.0),
        )
        .expect("write to String");
        for value in record.values() {
            write!(out, "\t{value}").expect("write to String");
        }
        out.push('\n');
    }

    pub(super) fn write(self) {
        self.dump.append(&self.text);
    }
}
