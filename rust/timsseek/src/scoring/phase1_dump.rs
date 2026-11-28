//! Debug dump of every Phase-1 candidate, for fitting `apex_sim`'s presets
//! to real runs. Compiled only with the `phase1-dump` feature; a build with it
//! writes nothing unless `TIMSSEEK_PHASE1_DUMP=<path>` is set. One raw input
//! per run: every Phase-1 batch of the process appends to the same file.
//!
//! Tab-separated, one header line, then one row per candidate that reached
//! apex finding: [`IDENTITY_COLUMNS`] then
//! [`Phase1Record::COLUMNS`](super::phase1_record::Phase1Record::COLUMNS).
//! `status` is `ok` or the skip reason; a skipped row's record is NaN.

use std::fmt::Write as _;
use std::io::Write as _;
use std::sync::{
    Mutex,
    OnceLock,
};

use timsquery::Target;

use super::apex_finding::ApexLocation;
use super::phase1_record::Phase1Record;
use super::pipeline::ScoringWorker;
use super::stage::RankScore;
use crate::data_sources::reference_library::{
    RefQuery,
    ReferenceLibrary,
    ScoredIdentity,
};
use crate::scoring::skip::SkipReason;

pub const ENV_VAR: &str = "TIMSSEEK_PHASE1_DUMP";

/// Candidate identity columns, before the record.
pub const IDENTITY_COLUMNS: [&str; 6] = [
    "sequence",
    "charge",
    "is_target",
    "precursor_mz",
    "library_rt",
    "status",
];

static SINK: OnceLock<Option<Mutex<std::fs::File>>> = OnceLock::new();

fn sink() -> Option<&'static Mutex<std::fs::File>> {
    SINK.get_or_init(|| {
        let path = std::env::var_os(ENV_VAR)?;
        let mut file = std::fs::File::create(&path)
            .unwrap_or_else(|error| panic!("{ENV_VAR}: cannot create {}: {error}", path.display()));
        let header = IDENTITY_COLUMNS
            .iter()
            .chain(&Phase1Record::COLUMNS)
            .copied()
            .collect::<Vec<_>>()
            .join("\t");
        writeln!(file, "{header}").expect("write the Phase-1 dump header");
        Some(Mutex::new(file))
    })
    .as_ref()
}

/// Rows of one batch, written in one piece so batches never interleave.
pub(super) struct Rows(Option<String>);

impl Rows {
    pub(super) fn new() -> Self {
        Self(sink().map(|_| String::new()))
    }

    pub(super) fn push(
        &mut self,
        library: &ReferenceLibrary,
        query: &RefQuery<'_>,
        result: &Result<(ApexLocation, RankScore), SkipReason>,
        worker: &mut ScoringWorker,
        rt_mapper: &dyn Fn(usize) -> u32,
    ) {
        let Some(out) = &mut self.0 else {
            return;
        };
        let (status, record) = match result {
            Ok((location, rank)) => {
                let extraction = worker
                    .extraction
                    .as_ref()
                    .expect("a scored candidate has an extraction");
                let record = worker
                    .scorer
                    .phase1_record(extraction, location, *rank, rt_mapper);
                ("ok", record)
            }
            Err(reason) => (reason.as_str(), Phase1Record::MISSING),
        };
        let sequence = library
            .geometry()
            .analyte(query.handles().row)
            .peptide
            .known()
            .and_then(|peptide| peptide.sequence())
            .unwrap_or_default();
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
        if let (Some(rows), Some(sink)) = (self.0, sink()) {
            sink.lock()
                .expect("Phase-1 dump lock poisoned")
                .write_all(rows.as_bytes())
                .expect("write the Phase-1 dump");
        }
    }
}
