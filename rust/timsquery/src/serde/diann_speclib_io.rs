//! Reader for the DIA-NN `.speclib` binary spectral library format.
//!
//! The format was reverse-engineered from `empirical_library.tsv.speclib` and
//! cross-checked against ProteoWizard/BiblioSpec `DiaNNSpecLibReader.cpp`
//! (`Library::read`). See the `reverse_eng_speclib` spec for the byte layout.
//!
//! The file is a sequence of variable-length sections written back-to-back
//! (little-endian, no padding, no section table); it must be parsed strictly in
//! order, so there is no random access across sections. The file is read in
//! bounded range reads (a `ByteSource`: a local file or S3 object through
//! `StorageProvider`), never mapped or read whole.
//!
//! The reader is three layers:
//!   1. Decode (`Cursor`, `Fragment`, `Peptide`): typed, zero-copy views
//!      over byte ranges of one fetched chunk. No domain knowledge.
//!   2. Emit (`SpecLib`): fetches the file chunk by chunk, walks the
//!      variable-length envelope, and decodes one `EntryView` per precursor.
//!   3. Map (`map_entry`): `EntryView` -> rows pushed directly into a
//!      columnar `TargetColumns<IonAnnot>` (plus a parallel reference-intensity
//!      sidecar). This is where the ion-type table, dedup, and drop stats live.
//!
//! The `Fragment`/`Peptide` split falls out of the layout: a `Product` is a
//! fixed 12-byte record (cheap fixed-offset view), and a `Peptide`'s only
//! variable part (its fragment block) sits at the end after a version-gated
//! fixed header (so scalar fields are O(1) offset reads). The `Entry` envelope
//! has interior variable-length data (an optional embedded decoy peptide, then a
//! length-prefixed name) and so is consumed sequentially by the scan rather
//! than exposed as a random-access view.

use super::library_file::{
    TargetReadingError,
    TargetTable,
};
use crate::ion::{
    IonAnnot,
    IonSeriesOrdinal,
    NeutralLoss,
};
use crate::models::capabilities::{
    DecoyPolicy,
    LoadPolicy,
};
use crate::models::precursor_filter::PrecursorFilter;
use crate::models::{
    LibraryScope,
    Row,
    TargetCapabilities,
    TargetColumnsBuilder,
};
use std::fs::File;
use std::io::Read;
use std::ops::Range;
use std::path::Path;
use timscentroid::serialization::SerializationError;
use timscentroid::{
    StorageLocation,
    StorageProvider,
};
use tracing::{
    info,
    warn,
};

/// Newest (most-negative) `.speclib` version this reader understands. Files with
/// a version below this were written by a newer DIA-NN than was reverse-engineered.
const LATEST_SUPPORTED_VERSION: i32 = -3;

/// Bytes of one `Product`/fragment record.
const PRODUCT_SIZE: usize = 12;

/// Smallest plausible `Entry` on disk (peptide header + zero-fragment count +
/// `dc` + entry_flags + proteotypic + pid_index + empty-name count). Used only
/// to bound pre-allocation against a corrupt count prefix -- never a parse gate.
const MIN_ENTRY_BYTES: usize = 40;

// --- Layer 1: decode ------------------------------------------------------

/// Read a little-endian `i32` from `buf` at `offset`. The caller guarantees the
/// range is in bounds (view types only expose offsets validated at construction).
fn le_i32(buf: &[u8], offset: usize) -> i32 {
    i32::from_le_bytes(buf[offset..offset + 4].try_into().unwrap())
}

fn le_f32(buf: &[u8], offset: usize) -> f32 {
    f32::from_le_bytes(buf[offset..offset + 4].try_into().unwrap())
}

/// Little-endian cursor over one in-memory buffer (a header prefix or a chunk). Each accessor advances the
/// position and bounds-checks against the buffer end (a short read is a truncated
/// library, reported as [`TargetReadingError::SpeclibParse`]).
struct Cursor<'a> {
    data: &'a [u8],
    pos: usize,
    /// Set when a read ran past the end of `data`: the error came from a
    /// buffer too short to hold the record, not from the bytes in it.
    short: bool,
}

impl<'a> Cursor<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self {
            data,
            pos: 0,
            short: false,
        }
    }

    /// Borrow the next `n` bytes and advance.
    fn take(&mut self, n: usize) -> Result<&'a [u8], TargetReadingError> {
        let end = self.pos.checked_add(n).filter(|&e| e <= self.data.len());
        match end {
            Some(end) => {
                let slice = &self.data[self.pos..end];
                self.pos = end;
                Ok(slice)
            }
            None => {
                self.short = true;
                Err(TargetReadingError::SpeclibParse(format!(
                    "unexpected end of file: wanted {n} bytes at offset {} of {}",
                    self.pos,
                    self.data.len()
                )))
            }
        }
    }

    /// Borrow everything consumed since `start` (an earlier [`Cursor::mark`]).
    fn slice_since(&self, start: usize) -> &'a [u8] {
        &self.data[start..self.pos]
    }

    fn mark(&self) -> usize {
        self.pos
    }

    fn read_i32(&mut self) -> Result<i32, TargetReadingError> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }

    fn read_f64(&mut self) -> Result<f64, TargetReadingError> {
        Ok(f64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }

    /// `i32 count` that must be non-negative (a length/count prefix).
    fn read_count(&mut self) -> Result<usize, TargetReadingError> {
        let n = self.read_i32()?;
        if n < 0 {
            return Err(TargetReadingError::SpeclibParse(format!(
                "negative count/length prefix: {n}"
            )));
        }
        Ok(n as usize)
    }

    /// `i32 length` + `length` raw bytes decoded as latin-1 (1 byte per char), no
    /// terminator. Latin-1 (not UTF-8) because high bytes appear in Windows paths
    /// and accented protein names.
    fn read_str(&mut self) -> Result<String, TargetReadingError> {
        let n = self.read_count()?;
        Ok(self.take(n)?.iter().map(|&b| b as char).collect())
    }

    /// Skip `n` bytes.
    fn skip_bytes(&mut self, n: usize) -> Result<(), TargetReadingError> {
        self.take(n).map(|_| ())
    }

    /// `vec<i32>`: `i32 count` + `count` contiguous i32 -- skip.
    fn skip_vec_i32(&mut self) -> Result<(), TargetReadingError> {
        let n = self.read_count()?;
        self.skip_bytes(n * 4)
    }
}

/// Zero-copy view over one 12-byte `Product`/fragment record.
struct Fragment<'a>(&'a [u8; PRODUCT_SIZE]);

impl Fragment<'_> {
    fn mz(&self) -> f32 {
        le_f32(self.0, 0)
    }

    fn height(&self) -> f32 {
        le_f32(self.0, 4)
    }

    fn charge(&self) -> u8 {
        self.0[8]
    }

    fn typ(&self) -> u8 {
        self.0[9]
    }

    fn index(&self) -> u8 {
        self.0[10]
    }

    fn loss(&self) -> u8 {
        self.0[11]
    }
}

/// Zero-copy view over one `Peptide` record (target or embedded decoy). `buf` is
/// exactly the peptide's byte span; scalar fields are fixed-offset reads and the
/// trailing fragment block is a lazy [`Fragment`] iterator.
///
/// The header length is version-gated: `v <= -2` inserts `lib_qvalue`, `i_im`,
/// `s_im` after `s_rt`. Keeping the version here means the gating lives in one
/// place (offset arithmetic) rather than scattered through a read routine.
struct Peptide<'a> {
    buf: &'a [u8],
    version: i32,
}

impl<'a> Peptide<'a> {
    /// Bytes of the fixed header before the `nfrag` count.
    fn header_len(version: i32) -> usize {
        // index, charge, length, mz, i_rt, s_rt (6 * 4 = 24); v <= -2 adds
        // lib_qvalue, i_im, s_im (3 * 4 = 12).
        if version <= -2 { 36 } else { 24 }
    }

    fn charge(&self) -> i32 {
        le_i32(self.buf, 4)
    }

    fn length(&self) -> i32 {
        le_i32(self.buf, 8)
    }

    fn mz(&self) -> f32 {
        le_f32(self.buf, 12)
    }

    fn i_rt(&self) -> f32 {
        le_f32(self.buf, 16)
    }

    /// The library RT as the arena stores it. Library iRT is dimensionless
    /// here; it is kept raw (no minute->second scaling) -- Phase 1 RT
    /// tolerance is unrestricted.
    fn rt(&self) -> crate::models::RtCoordinate<'static> {
        static INDEX: crate::models::RtAxis =
            crate::models::RtAxis::NormalizedIndex { scale: None };
        crate::models::RtCoordinate {
            value: calibrt::LibraryRT(self.i_rt()),
            axis: &INDEX,
        }
    }

    /// A view over only the fixed header of the target peptide an entry at
    /// `entry_start` opens with: enough to read its m/z and RT without decoding
    /// the rest of the entry. The offset came from the serial entry scan, so the
    /// header is in bounds.
    fn header_at(bytes: &'a [u8], entry_start: usize, version: i32) -> Self {
        Self {
            buf: &bytes[entry_start..entry_start + Self::header_len(version)],
            version,
        }
    }

    /// Ion mobility (1/K0). Absent (returns 0.0) before version -2.
    fn i_im(&self) -> f32 {
        if self.version <= -2 {
            le_f32(self.buf, 28)
        } else {
            0.0
        }
    }

    fn fragments(&self) -> impl Iterator<Item = Fragment<'a>> {
        // The fragment block starts after the fixed header and the `nfrag`
        // count; its length was validated when the view was constructed.
        let start = Peptide::header_len(self.version) + 4;
        let (fragments, remainder) = self.buf[start..].as_chunks::<PRODUCT_SIZE>();
        assert!(
            remainder.is_empty(),
            "fragment block not a multiple of {PRODUCT_SIZE}: {} trailing bytes",
            remainder.len()
        );
        fragments.iter().map(Fragment)
    }
}

/// `Peptide::read` -- consume one peptide from `c` and return a view over its
/// span. Works for both the target and (when `dc != 0`) the embedded decoy.
fn read_peptide<'a>(c: &mut Cursor<'a>, version: i32) -> Result<Peptide<'a>, TargetReadingError> {
    let start = c.mark();
    c.skip_bytes(Peptide::header_len(version))?;
    let nfrag = c.read_count()?;
    c.skip_bytes(nfrag * PRODUCT_SIZE)?;
    Ok(Peptide {
        buf: c.slice_since(start),
        version,
    })
}

/// A decoded `Entry` envelope: the target peptide view plus the Entry-level
/// fields needed for mapping. `had_file_decoy` records that a `dc != 0` embedded
/// decoy was read-to-sync and discarded (counted by the mapping layer).
pub(crate) struct EntryView<'a> {
    peptide: Peptide<'a>,
    name: String,
    protein_id: String,
    had_file_decoy: bool,
}

/// `Entry::read` -- a target `Peptide`, an optional embedded decoy, then the
/// Entry-level fields.
fn read_entry<'a>(
    c: &mut Cursor<'a>,
    version: i32,
    pg_ids: &[String],
) -> Result<EntryView<'a>, TargetReadingError> {
    let peptide = read_peptide(c, version)?;

    let dc = c.read_i32()?;
    let had_file_decoy = dc != 0;
    if had_file_decoy {
        // A whole second Peptide is embedded between `dc` and `entry_flags`.
        // Read it (mandatory to stay byte-synced) then discard.
        //
        // Its position pairs it with the target, but this decoder recovers only
        // the entry's single target name/sequence. Reusing that sequence for
        // the second peptide would make composition-derived isotope metadata
        // inconsistent with its precursor and fragments. Consume the payload
        // without emitting a row; callers may derive mass-shift decoys instead.
        let _decoy = read_peptide(c, version)?;
    }

    let _entry_flags = c.read_i32()?;
    let _proteotypic = c.read_i32()?;
    let pid_index = c.read_i32()?;
    let name = c.read_str()?;
    if version <= -3 {
        // pg_qvalue, ptm_qvalue, site_conf (3 * f32).
        c.skip_bytes(12)?;
    }

    let protein_id = if pid_index >= 0 {
        pg_ids.get(pid_index as usize).cloned().unwrap_or_default()
    } else {
        String::new()
    };

    Ok(EntryView {
        peptide,
        name,
        protein_id,
        had_file_decoy,
    })
}

/// Advance `c` past exactly one entry without allocating. Mirrors [`read_entry`]'s
/// cursor walk (skipping the name rather than decoding it) so the serial offset
/// scan stays cheap before the parallel map re-parses each entry from its offset.
fn skip_entry(c: &mut Cursor, version: i32) -> Result<(), TargetReadingError> {
    let _ = read_peptide(c, version)?; // target peptide
    if c.read_i32()? != 0 {
        let _ = read_peptide(c, version)?; // embedded decoy, kept only to stay synced
    }
    let _entry_flags = c.read_i32()?;
    let _proteotypic = c.read_i32()?;
    let _pid_index = c.read_i32()?;
    let name_len = c.read_count()?;
    c.skip_bytes(name_len)?; // name bytes -- skipped, decoded later in parallel
    if version <= -3 {
        c.skip_bytes(12)?; // pg_qvalue, ptm_qvalue, site_conf
    }
    Ok(())
}

// --- Layer 2: emit --------------------------------------------------------

/// Bytes per range read of the file. Large enough that one chunk holds
/// hundreds of thousands of entries (so the parallel decode has work for every
/// core) and few round trips reach S3; small enough that the two chunks in
/// flight (the one decoding, the one fetching) stay far below the output arena.
pub(crate) const CHUNK_BYTES_DEFAULT: usize = 64 * 1024 * 1024;

/// Largest single entry accepted. A real entry is a few KiB (12 bytes per
/// fragment), so one past this bound is a corrupt count prefix: rejected
/// before the carry buffer grows toward the whole file.
const ENTRY_BYTES_MAX: usize = 256 * 1024 * 1024;

/// Header range doublings tried before giving up. Each round doubles the
/// fetched prefix, so 64 rounds cover any `u64` file size.
const HEADER_FETCH_ROUNDS_MAX: u32 = 64;

/// Room reserved in the carry past one chunk for the partial entry carried
/// over, so a typical round does not reallocate it.
const CARRY_SLACK_BYTES: usize = 1024 * 1024;

const _: () = assert!(MIN_ENTRY_BYTES <= CHUNK_BYTES_DEFAULT);
const _: () = assert!(CHUNK_BYTES_DEFAULT <= ENTRY_BYTES_MAX);

/// How the reader slices the file into range reads.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ChunkConfig {
    chunk_bytes: usize,
    entry_bytes_max: usize,
}

impl ChunkConfig {
    pub(crate) const DEFAULT: ChunkConfig = ChunkConfig {
        chunk_bytes: CHUNK_BYTES_DEFAULT,
        entry_bytes_max: ENTRY_BYTES_MAX,
    };

    /// Tests shrink the chunk to a few bytes, so entries straddle chunk
    /// boundaries and some exceed a whole chunk.
    #[cfg(test)]
    fn new(chunk_bytes: usize, entry_bytes_max: usize) -> Self {
        assert!(chunk_bytes > 0, "a zero-byte chunk never advances");
        assert!(
            entry_bytes_max >= MIN_ENTRY_BYTES,
            "entry_bytes_max={entry_bytes_max}"
        );
        Self {
            chunk_bytes,
            entry_bytes_max,
        }
    }
}

/// A random-access byte source the reader pulls range reads from.
pub(crate) trait ByteSource: Sync {
    fn size_bytes(&self) -> u64;

    /// Append exactly the bytes in `range` to `target`. A short read is an
    /// error, never a shorter append.
    fn fetch_into(&self, range: Range<u64>, target: &mut Vec<u8>)
    -> Result<(), TargetReadingError>;
}

/// An in-memory library (a whole stream read up front).
impl ByteSource for Vec<u8> {
    fn size_bytes(&self) -> u64 {
        bytes_u64(self.len())
    }

    fn fetch_into(
        &self,
        range: Range<u64>,
        target: &mut Vec<u8>,
    ) -> Result<(), TargetReadingError> {
        assert!(range.start <= range.end, "range={range:?}");
        if range.end <= self.size_bytes() {
            let start = usize::try_from(range.start).expect("in-memory offset fits usize");
            let end = usize::try_from(range.end).expect("in-memory offset fits usize");
            target.extend_from_slice(&self[start..end]);
            Ok(())
        } else {
            Err(TargetReadingError::IoError(std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                format!("range {range:?} past the end of {} bytes", self.len()),
            )))
        }
    }
}

/// A library behind a [`StorageProvider`] (a local directory or an `s3://`
/// prefix). Every read is a bounded range read, so nothing maps or buffers the
/// whole object. A file truncated mid-load fails the read; it cannot fault the
/// process the way a shrinking memory map would.
pub(crate) struct StorageSource {
    provider: StorageProvider,
    key: String,
    size_bytes: u64,
}

impl StorageSource {
    /// The object `key` under `provider`, sized by one HEAD.
    pub(crate) fn new(provider: StorageProvider, key: &str) -> Result<Self, TargetReadingError> {
        let meta = provider.head(key).map_err(storage_error)?;
        Ok(Self {
            provider,
            key: key.to_string(),
            size_bytes: meta.size,
        })
    }
}

impl ByteSource for StorageSource {
    fn size_bytes(&self) -> u64 {
        self.size_bytes
    }

    fn fetch_into(
        &self,
        range: Range<u64>,
        target: &mut Vec<u8>,
    ) -> Result<(), TargetReadingError> {
        assert!(range.start <= range.end, "range={range:?}");
        assert!(
            range.end <= self.size_bytes,
            "range={range:?} size={}",
            self.size_bytes
        );
        let expected = range.end - range.start;
        let chunk = self
            .provider
            .range_get(&self.key, range)
            .map_err(storage_error)?;
        // `range_get` rejects a short read; a long one would desync the parse.
        assert_eq!(bytes_u64(chunk.len()), expected);
        target.extend_from_slice(&chunk);
        Ok(())
    }
}

/// A local file as a [`StorageSource`]: its directory is the provider, its
/// file name the key.
fn local_source(path: &Path) -> Result<StorageSource, TargetReadingError> {
    let directory = match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    let key = path
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or_else(|| {
            TargetReadingError::IoError(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("{} has no UTF-8 file name", path.display()),
            ))
        })?;
    let provider =
        StorageProvider::open(StorageLocation::from_path(directory)).map_err(storage_error)?;
    StorageSource::new(provider, key)
}

fn storage_error(error: SerializationError) -> TargetReadingError {
    match error {
        SerializationError::Io(error) => TargetReadingError::IoError(error),
        other => TargetReadingError::IoError(std::io::Error::other(other.to_string())),
    }
}

fn bytes_u64(count: usize) -> u64 {
    u64::try_from(count).expect("usize fits u64")
}

/// A `.speclib` whose header (sections 0-6) is parsed. Entries are fetched,
/// scanned and decoded chunk by chunk by [`SpecLib::parse_parallel`].
pub(crate) struct SpecLib<S: ByteSource> {
    source: S,
    config: ChunkConfig,
    version: i32,
    pg_ids: Vec<String>,
    n_entries: usize,
    /// File offset of the first entry, just past the section 7 count prefix.
    entries_start: u64,
    /// Bytes `[entries_start, fetched_end)`, fetched along with the header.
    carry: Vec<u8>,
    fetched_end: u64,
}

/// The fields of sections 0-7 the entries need.
struct Header {
    version: i32,
    pg_ids: Vec<String>,
    n_entries: usize,
}

impl SpecLib<Vec<u8>> {
    /// Read a whole stream into memory, then parse the header. Kept for
    /// streams and tests; files go through `StorageSource`.
    pub(crate) fn open<R: Read>(mut reader: R) -> Result<Self, TargetReadingError> {
        let mut data = Vec::new();
        reader
            .read_to_end(&mut data)
            .map_err(TargetReadingError::IoError)?;
        Self::open_source(data, ChunkConfig::DEFAULT)
    }
}

impl<S: ByteSource> SpecLib<S> {
    /// Parse the header from a prefix of `source`. The prefix starts at one
    /// chunk and doubles until the header fits: it is usually a few KiB, but
    /// the PG ids section has no size bound.
    pub(crate) fn open_source(source: S, config: ChunkConfig) -> Result<Self, TargetReadingError> {
        let size_bytes = source.size_bytes();
        let mut target_end = bytes_u64(config.chunk_bytes).min(size_bytes);
        let mut fetched: Vec<u8> =
            Vec::with_capacity(usize::try_from(target_end).expect("a chunk fits usize"));
        let mut fetched_end: u64 = 0;
        for _ in 0..HEADER_FETCH_ROUNDS_MAX {
            if fetched_end < target_end {
                source.fetch_into(fetched_end..target_end, &mut fetched)?;
                fetched_end = target_end;
            }
            assert_eq!(bytes_u64(fetched.len()), fetched_end);
            let mut c = Cursor::new(&fetched);
            match parse_header(&mut c, size_bytes) {
                Ok(header) => {
                    let entries_start = c.mark();
                    fetched.drain(..entries_start);
                    return Ok(SpecLib {
                        source,
                        config,
                        version: header.version,
                        pg_ids: header.pg_ids,
                        n_entries: header.n_entries,
                        entries_start: bytes_u64(entries_start),
                        carry: fetched,
                        fetched_end,
                    });
                }
                Err(error) => {
                    let can_grow = c.short && fetched_end < size_bytes;
                    if !can_grow {
                        return Err(error);
                    }
                    target_end = fetched_end.saturating_mul(2).min(size_bytes);
                }
            }
        }
        panic!("header prefix did not reach the file size in {HEADER_FETCH_ROUNDS_MAX} doublings");
    }

    /// Parse and map every entry, chunk by chunk, in file order.
    ///
    /// Each round: append the fetched chunk to the carry (the unparsed tail
    /// of the previous chunk), serially scan the whole entries in it (an
    /// entry's position depends on every prior entry's length), deciding each
    /// on its fixed header, then decode the admitted ones in parallel while
    /// the next chunk is fetched. A rejected entry is never decoded or kept. The
    /// trailing partial entry stays in the carry for the next round; an entry
    /// longer than one chunk grows the carry until it fits.
    ///
    /// Memory: the carry (one chunk plus at most one partial entry), the chunk
    /// in flight, and the output arena.
    ///
    /// Returns the mapped entries in file order, merged drop stats, and whether
    /// parsing landed exactly on EOF (a `false` signals a structural desync).
    pub(crate) fn parse_parallel(
        self,
        precursor: PrecursorFilter,
    ) -> Result<ParsedSpeclib, TargetReadingError> {
        let SpecLib {
            source,
            config,
            version,
            pg_ids,
            n_entries,
            entries_start,
            mut carry,
            mut fetched_end,
        } = self;
        assert_eq!(entries_start + bytes_u64(carry.len()), fetched_end);
        let size_bytes = source.size_bytes();
        let mut scope = LibraryScope::new(precursor);
        let mut output = Shard::empty(precursor);
        let mut offsets: Vec<usize> = Vec::with_capacity(offsets_bound(
            carry.len().max(config.chunk_bytes) + CARRY_SLACK_BYTES,
        ));
        // The chunk fetched while the previous one decodes. Reused, so a chunk
        // costs no allocation after the first.
        let unfetched = (size_bytes - fetched_end).min(bytes_u64(config.chunk_bytes));
        let mut incoming: Vec<u8> =
            Vec::with_capacity(usize::try_from(unfetched).expect("a chunk fits usize"));
        let mut entries_done: usize = 0;
        // Bounded: each round decodes at least one entry or fetches one more
        // chunk, and both run out.
        while entries_done < n_entries {
            // `reserve_exact` once a chunk past the carry, not `extend`'s
            // doubling: the carry stays near one chunk.
            carry.reserve_exact(incoming.len() + CARRY_SLACK_BYTES);
            carry.extend_from_slice(&incoming);
            incoming.clear();
            let scan = scan_entries(
                &carry,
                version,
                n_entries - entries_done,
                &mut scope,
                &mut offsets,
            )?;
            if scan.entries == 0 {
                // The carry holds the head of one entry longer than the bytes
                // fetched so far.
                if fetched_end == size_bytes {
                    return Err(scan.short.expect("an empty scan stopped at a short read"));
                }
                if carry.len() > config.entry_bytes_max {
                    return Err(TargetReadingError::SpeclibParse(format!(
                        "entry {entries_done} exceeds {} bytes (corrupt count prefix?)",
                        config.entry_bytes_max
                    )));
                }
                fetch_next(&source, &mut fetched_end, config.chunk_bytes, &mut incoming)?;
                continue;
            }
            let fetch_wanted = entries_done + scan.entries < n_entries;
            // Every entry in this chunk may have been rejected.
            let (decoded, fetched) = rayon::join(
                || match offsets.is_empty() {
                    true => Ok(None),
                    false => {
                        decode_entries(&carry, &offsets, version, &pg_ids, precursor).map(Some)
                    }
                },
                || match fetch_wanted {
                    true => {
                        fetch_next(&source, &mut fetched_end, config.chunk_bytes, &mut incoming)
                    }
                    false => Ok(()),
                },
            );
            if let Some(decoded) = decoded? {
                output.append(decoded);
            }
            fetched?;
            entries_done += scan.entries;
            carry.drain(..scan.consumed);
        }
        assert!(
            incoming.is_empty(),
            "no chunk is fetched past the last entry"
        );
        let at_eof = trailer_lands_on_eof(&source, &carry, fetched_end, version)?;
        let Shard {
            mut geom,
            frag_intens,
            stats,
        } = output;
        // The scan decided every entry; the shards only recorded the filter
        // and pushed what it admitted.
        geom.inner.scope.merge(scope);
        Ok((geom, frag_intens, stats, at_eof))
    }
}

/// Parse sections 0-6 and the section 7 count. On success the cursor sits on
/// the first entry. `size_bytes` (the whole file, not the prefix) bounds the
/// PG ids pre-allocation exactly as when the whole file was in memory.
fn parse_header(c: &mut Cursor, size_bytes: u64) -> Result<Header, TargetReadingError> {
    // --- Section 0: header ---
    // A leading i32 >= 0 means v0 with no version word (the value is already
    // gen_decoys); a negative leading word is the version.
    let first = c.read_i32()?;
    let version = if first >= 0 {
        0
    } else {
        let _gen_decoys = c.read_i32()?;
        first
    };
    if version < LATEST_SUPPORTED_VERSION {
        return Err(TargetReadingError::UnsupportedSpeclibVersion(version));
    }
    let _gen_charges = c.read_i32()?;
    let _infer_proteotypicity = c.read_i32()?;
    let _name = c.read_str()?;
    let _fasta_names = c.read_str()?;

    // --- Section 1: proteins (Isoform[]) -- walk & discard ---
    let n_isoforms = c.read_count()?;
    for _ in 0..n_isoforms {
        skip_isoform(c)?;
    }

    // --- Section 2: protein_ids (PG[]) -- keep only `ids` per group ---
    let n_pg = c.read_count()?;
    let remaining =
        usize::try_from(size_bytes.saturating_sub(bytes_u64(c.mark()))).unwrap_or(usize::MAX);
    let mut pg_ids = Vec::with_capacity(bounded_capacity(n_pg, remaining, MIN_ENTRY_BYTES));
    for _ in 0..n_pg {
        pg_ids.push(read_pg_keep_ids(c)?);
    }

    // --- Sections 3-5: precursor / name / gene string dictionaries -- discard ---
    for _ in 0..3 {
        skip_strings(c)?;
    }

    // --- Section 6: iRT range (2x f64) -- discard (per-entry iRT present) ---
    let _irt_min = c.read_f64()?;
    let _irt_max = c.read_f64()?;

    // --- Section 7: entries -- the count; entries follow ---
    let n_entries = c.read_count()?;
    Ok(Header {
        version,
        pg_ids,
        n_entries,
    })
}

/// Upper bound on whole entries in `bytes` bytes: every entry is at least
/// [`MIN_ENTRY_BYTES`] on disk.
fn offsets_bound(bytes: usize) -> usize {
    bytes / MIN_ENTRY_BYTES + 1
}

/// Where a serial scan over a buffer stopped.
struct EntryScan {
    /// Whole entries scanned, admitted or not.
    entries: usize,
    /// Bytes of whole entries scanned; the rest is the carry.
    consumed: usize,
    /// The short read that ended the scan, if the buffer ran out mid-entry.
    short: Option<TargetReadingError>,
}

/// Scan the whole entries in `buffer`, at most `entries_max`, deciding each
/// on its target peptide's fixed header ([`LibraryScope::admits_precursor`],
/// which also records its RT), and record the start offset of each admitted
/// one. A rejected entry is never decoded. A short read ends the scan (the
/// tail is a partial entry); any other decode error is a corrupt file and is
/// returned.
fn scan_entries(
    buffer: &[u8],
    version: i32,
    entries_max: usize,
    scope: &mut LibraryScope,
    offsets: &mut Vec<usize>,
) -> Result<EntryScan, TargetReadingError> {
    assert!(entries_max > 0);
    offsets.clear();
    let bound = offsets_bound(buffer.len()).min(entries_max);
    offsets.reserve(bound);
    let mut c = Cursor::new(buffer);
    let mut consumed: usize = 0;
    let mut entries: usize = 0;
    let mut short = None;
    while entries < entries_max {
        match skip_entry(&mut c, version) {
            Ok(()) => {
                let header = Peptide::header_at(buffer, consumed, version);
                if scope.admits_precursor(f64::from(header.mz()), Some(header.rt())) {
                    offsets.push(consumed);
                }
                entries += 1;
                consumed = c.mark();
            }
            Err(error) => {
                if c.short {
                    short = Some(error);
                    break;
                }
                return Err(error);
            }
        }
    }
    assert!(
        offsets.len() <= bound,
        "offsets={} bound={bound}",
        offsets.len()
    );
    assert!(offsets.len() <= entries);
    assert!(consumed <= buffer.len());
    Ok(EntryScan {
        entries,
        consumed,
        short,
    })
}

/// Fill the empty `incoming` with the next chunk after `fetched_end`. At the
/// end of the file `incoming` stays empty.
fn fetch_next<S: ByteSource>(
    source: &S,
    fetched_end: &mut u64,
    chunk_bytes: usize,
    incoming: &mut Vec<u8>,
) -> Result<(), TargetReadingError> {
    let size_bytes = source.size_bytes();
    assert!(
        *fetched_end <= size_bytes,
        "fetched_end={fetched_end} size={size_bytes}"
    );
    assert!(incoming.is_empty(), "the previous chunk was consumed");
    if *fetched_end < size_bytes {
        let end = fetched_end
            .saturating_add(bytes_u64(chunk_bytes))
            .min(size_bytes);
        source.fetch_into(*fetched_end..end, incoming)?;
        assert_eq!(bytes_u64(incoming.len()), end - *fetched_end);
        *fetched_end = end;
    }
    Ok(())
}

/// Decode the entries starting at `offsets` in `buffer` into one shard, in
/// file order.
///
/// All per-entry work (`read_entry`, `map_entry`) is pure and shares only
/// immutable borrows of the buffer and PG ids, so it fans across cores with no
/// synchronization. `try_fold`/`try_reduce` short-circuit on the first error
/// and, on an indexed iterator, preserve file order. Each worker owns a shard
/// it pushes rows into; the reduce concatenates shards with `append_arena`.
/// The fold's second slot is a per-worker dedup scratch buffer reused across
/// every entry that worker maps (see `map_entry`).
fn decode_entries(
    buffer: &[u8],
    offsets: &[usize],
    version: i32,
    pg_ids: &[String],
    precursor: PrecursorFilter,
) -> Result<Shard, TargetReadingError> {
    use rayon::prelude::*;

    assert!(!offsets.is_empty());
    let (shard, _scratch) = offsets
        .par_iter()
        .try_fold(
            || (Shard::empty(precursor), Vec::new()),
            |(mut shard, mut scratch), &offset| -> Result<_, TargetReadingError> {
                let mut c = Cursor::new(buffer);
                c.pos = offset;
                let view = read_entry(&mut c, version, pg_ids)?;
                map_entry(
                    view,
                    &mut shard.geom,
                    &mut shard.frag_intens,
                    &mut shard.stats,
                    &mut scratch,
                )?;
                Ok((shard, scratch))
            },
        )
        .try_reduce(
            || (Shard::empty(precursor), Vec::new()),
            |(mut left, scratch), (right, _)| {
                left.append(right);
                Ok((left, scratch))
            },
        )?;
    Ok(shard)
}

/// After the last entry: an optional section 8 (`elution_groups`: an `i32 count`
/// then `count` i32, discarded), then EOF. Only lengths are checked, so the
/// section body is never fetched. Returns whether the bytes end exactly there.
fn trailer_lands_on_eof<S: ByteSource>(
    source: &S,
    carry: &[u8],
    fetched_end: u64,
    version: i32,
) -> Result<bool, TargetReadingError> {
    let size_bytes = source.size_bytes();
    assert!(fetched_end <= size_bytes);
    let remaining = bytes_u64(carry.len()) + (size_bytes - fetched_end);
    if remaining == 0 {
        return Ok(true);
    }
    if version <= -1 {
        let mut prefix = [0u8; 4];
        let from_carry = carry.len().min(4);
        prefix[..from_carry].copy_from_slice(&carry[..from_carry]);
        if from_carry < 4 {
            let wanted = bytes_u64(4 - from_carry);
            if size_bytes - fetched_end < wanted {
                return Err(TargetReadingError::SpeclibParse(format!(
                    "unexpected end of file: section 8 count needs 4 bytes, {remaining} remain"
                )));
            }
            let mut tail = Vec::with_capacity(4);
            source.fetch_into(fetched_end..fetched_end + wanted, &mut tail)?;
            prefix[from_carry..].copy_from_slice(&tail);
        }
        let count = i32::from_le_bytes(prefix);
        if count < 0 {
            return Err(TargetReadingError::SpeclibParse(format!(
                "negative count/length prefix: {count}"
            )));
        }
        let section_bytes = 4 + u64::from(count.unsigned_abs()) * 4;
        if section_bytes > remaining {
            return Err(TargetReadingError::SpeclibParse(format!(
                "unexpected end of file: section 8 wants {section_bytes} bytes, {remaining} remain"
            )));
        }
        Ok(section_bytes == remaining)
    } else {
        // No section 8 before version -1: any trailing byte is a desync.
        Ok(false)
    }
}

/// One worker's (or one chunk's) decoded rows: the arena, its parallel
/// reference-intensity sidecar, and drop stats.
struct Shard {
    geom: TargetColumnsBuilder<IonAnnot>,
    frag_intens: Vec<f32>,
    stats: SpeclibDecodeStats,
}

impl Shard {
    fn empty(precursor: PrecursorFilter) -> Self {
        Shard {
            geom: TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann())
                .with_precursor_filter(precursor),
            frag_intens: Vec::new(),
            stats: SpeclibDecodeStats::default(),
        }
    }

    /// Concatenate `other` after `self`, keeping file order.
    fn append(&mut self, other: Shard) {
        let Shard {
            geom,
            mut frag_intens,
            stats,
        } = other;
        append_arena(&mut self.geom, geom);
        self.frag_intens.append(&mut frag_intens);
        self.stats.merge(&stats);
        assert_eq!(self.frag_intens.len(), self.geom.n_fragments());
    }
}

/// `Isoform::read` -- read & discard.
fn skip_isoform(c: &mut Cursor) -> Result<(), TargetReadingError> {
    let _sp = c.read_i32()?;
    let size = c.read_count()?;
    let _id = c.read_str()?;
    let _name = c.read_str()?;
    let _gene = c.read_str()?;
    let _name_index = c.read_i32()?;
    let _gene_index = c.read_i32()?;
    c.skip_bytes(size * 4) // prec[size]
}

/// `PG::read` -- keep only the `;`-joined `ids` string.
fn read_pg_keep_ids(c: &mut Cursor) -> Result<String, TargetReadingError> {
    let size_p = c.read_count()?;
    let ids = c.read_str()?;
    let _names = c.read_str()?;
    let _genes = c.read_str()?;
    c.skip_vec_i32()?; // name_indices
    c.skip_vec_i32()?; // gene_indices
    c.skip_vec_i32()?; // precursors
    c.skip_bytes(size_p * 4)?; // proteins[size_p]
    Ok(ids)
}

/// `read_strings` -- read & discard.
fn skip_strings(c: &mut Cursor) -> Result<(), TargetReadingError> {
    let n = c.read_count()?;
    for _ in 0..n {
        let _ = c.read_str()?;
    }
    Ok(())
}

/// Cap a count-derived capacity at what the remaining bytes could actually hold,
/// so a corrupt/garbage count prefix can't trigger a multi-gigabyte reservation
/// before the per-record bounds checks ever run.
fn bounded_capacity(count: usize, remaining_bytes: usize, min_record_bytes: usize) -> usize {
    count.min(remaining_bytes / min_record_bytes + 1)
}

// --- Layer 3: map ---------------------------------------------------------

/// Counts of fragments/records dropped during a decode -- surfaced via `warn!`
/// and returned for callers to assert on.
#[derive(Debug, Default, Clone, Copy)]
pub struct SpeclibDecodeStats {
    /// Fragments flagged `ExcludeFromAssay` (`type & 0x80`). Kept (see
    /// `map_entry`); counted for reporting only.
    pub exclude_flagged: usize,
    /// Fragments whose neutral-loss code `loss_from_code` does not map. Water
    /// and ammonia are mapped and kept; anything else is dropped rather than
    /// guessed, and counted so the cost stays visible.
    pub loss_dropped: usize,
    /// Fragments whose ion-type code or recovered series was unusable.
    pub unknown_ion_dropped: usize,
    /// Fragments collapsed into an earlier one sharing the same `IonAnnot`.
    pub dedup_dropped: usize,
    /// Embedded (`dc != 0`) file decoys read-to-sync then discarded.
    pub decoys_dropped: usize,
}

impl SpeclibDecodeStats {
    /// Accumulate another partial count set (per-worker merge in the parallel map).
    fn merge(&mut self, o: &SpeclibDecodeStats) {
        self.exclude_flagged += o.exclude_flagged;
        self.loss_dropped += o.loss_dropped;
        self.unknown_ion_dropped += o.unknown_ion_dropped;
        self.dedup_dropped += o.dedup_dropped;
        self.decoys_dropped += o.decoys_dropped;
    }

    fn any_dropped(&self) -> bool {
        self.loss_dropped > 0
            || self.unknown_ion_dropped > 0
            || self.dedup_dropped > 0
            || self.decoys_dropped > 0
    }
}

/// Strip DIA-NN mod annotations -- anything inside `(...)` or `[...]` -- leaving
/// the bare residue string.
fn strip_mods(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut depth: i32 = 0;
    for c in s.chars() {
        match c {
            '(' | '[' => depth += 1,
            ')' | ']' => depth = (depth - 1).max(0),
            _ if depth == 0 => out.push(c),
            _ => {}
        }
    }
    out
}

/// Residue count of a mod-stripped sequence.
fn residue_count(stripped: &str) -> usize {
    stripped.chars().filter(|c| c.is_ascii_alphabetic()).count()
}

/// Concatenate `src` onto `dst` in place, rebasing every CSR offset by `dst`'s
/// current arena lengths and each structured-mod registry index by `dst`'s mod
/// registry. The empty arena is the identity, so this is the associative
/// reduce operator that merges the per-worker shards back into file order.
///
/// `dst.caps` is preserved (all shards share `default_diann`), so merging an
/// empty identity in either position is a no-op on capabilities.
fn append_arena(dst: &mut TargetColumnsBuilder<IonAnnot>, src: TargetColumnsBuilder<IonAnnot>) {
    let (dst, mut src) = (&mut dst.inner, src.inner);
    dst.scope.merge(src.scope);
    // Bases captured BEFORE the backing arenas are appended.
    let frag_base = dst.frag_labels.len();

    dst.precursor_mz.append(&mut src.precursor_mz);
    dst.charge.append(&mut src.charge);
    if dst.rt_values.is_empty() {
        dst.rt_axis = src.rt_axis.clone();
    } else if !src.rt_values.is_empty() && dst.rt_axis != src.rt_axis {
        dst.rt_error = Some("incompatible RT axes in library shards".into());
    }
    if src.rt_error.is_some() {
        dst.rt_error = src.rt_error.take();
    }
    dst.rt_values.append(&mut src.rt_values);
    dst.mobility.append(&mut src.mobility);
    dst.is_decoy.append(&mut src.is_decoy);
    dst.pending_ids.append(&mut src.pending_ids);
    dst.pending_groups.append(&mut src.pending_groups);
    dst.frag_labels.append(&mut src.frag_labels);
    dst.frag_mzs.append(&mut src.frag_mzs);
    dst.analytes.append(std::mem::take(&mut src.analytes));
    dst.entry_names.append(&mut src.entry_names);
    // CSR offset arrays carry a leading 0; skip it and rebase the remainder onto
    // the running arena length. `try_from` mirrors the checked pushes in
    // `TargetColumns` -- an overflow fails loud rather than wrapping an offset.
    dst.frag_off.extend(src.frag_off[1..].iter().map(|&o| {
        u32::try_from(o as usize + frag_base).expect("fragment arena exceeds u32 offset range")
    }));
}

/// Map DIA-NN's neutral-loss code (`Product` byte 11) to a supported loss.
/// Unknown codes are dropped by the caller.
fn loss_from_code(code: u8) -> Option<NeutralLoss> {
    match code {
        0 => Some(NeutralLoss::None),
        1 => Some(NeutralLoss::Water),
        2 => Some(NeutralLoss::Ammonia),
        _ => None,
    }
}

/// Map a decoded target `EntryView` directly into the columnar arena, folding
/// drop counters into `stats` and appending each kept fragment's reference
/// intensity to `frag_intens` IN THE SAME ORDER as the pushed fragment labels
/// (so the sidecar stays parallel to `geom.frag_labels`).
///
/// `scratch` is a caller-owned dedup buffer reused across entries (one per rayon
/// worker) so the per-entry dedup pass allocates nothing; it is cleared on entry.
fn map_entry(
    entry: EntryView,
    geom: &mut TargetColumnsBuilder<IonAnnot>,
    frag_intens: &mut Vec<f32>,
    stats: &mut SpeclibDecodeStats,
    scratch: &mut Vec<(IonAnnot, f64, f32)>,
) -> Result<(), TargetReadingError> {
    let pep = &entry.peptide;
    let name = entry.name;
    if entry.had_file_decoy {
        stats.decoys_dropped += 1;
    }

    // `name` (== transition_group_id) is `modified_peptide + charge`. Strip the
    // exact known-charge decimal suffix -- not "trailing digits" -- so a
    // C-terminal mod ending in a digit is left intact.
    let charge = pep.charge();
    if charge < 1 || charge > u8::MAX as i32 {
        return Err(TargetReadingError::SpeclibParse(format!(
            "entry {name:?}: precursor charge {charge} out of range 1..=255 (corrupt record?)"
        )));
    }
    let charge_suffix = charge.to_string();
    let modified_peptide = match name.strip_suffix(&charge_suffix) {
        Some(prefix) => prefix.to_string(),
        None => {
            warn!(
                "speclib entry name {:?} does not end with charge suffix {:?}; keeping whole name",
                name, charge_suffix
            );
            name.clone()
        }
    };
    let stripped_peptide = strip_mods(&modified_peptide);

    // `Peptide.length` may be 0 in some libraries; recover it from the sequence
    // when needed (b/a/c series don't need it, y/x/z series do).
    let resolved_len = if pep.length() > 0 {
        pep.length() as usize
    } else {
        residue_count(&stripped_peptide)
    };

    // (IonAnnot, fragment mz as f64, height). Dedup by IonAnnot keeping max
    // height so the scoring library receives unique fragment keys. Reuses the caller's scratch buffer.
    scratch.clear();
    let kept = scratch;

    for f in pep.fragments() {
        // `type & 0x80` => ExcludeFromAssay: DIA-NN's non-quantifier transitions.
        // They carry valid m/z + intensity and are kept -- dropping them leaves
        // ~3 fragments/precursor on real libraries, which starves cross-library
        // calibration matching (needs >=5 shared fragments). Counted only.
        if f.typ() & 0x80 != 0 {
            stats.exclude_flagged += 1;
        }
        let loss = match loss_from_code(f.loss()) {
            Some(loss) => loss,
            None => {
                warn!(
                    "speclib entry {:?}: unknown neutral-loss code {}; dropping fragment",
                    name,
                    f.loss()
                );
                stats.loss_dropped += 1;
                continue;
            }
        };

        let type_char = match f.typ() & 0x7F {
            1 => 'b',
            2 => 'y',
            3 => 'a',
            4 => 'x',
            5 => 'c',
            6 => 'z',
            other => {
                warn!(
                    "speclib entry {:?}: unknown ion-type code {}; dropping fragment",
                    name, other
                );
                stats.unknown_ion_dropped += 1;
                continue;
            }
        };

        // N-terminal (b/a/c): series = index; C-terminal (y/x/z): series =
        // length - index (isotope arg is always 0 -- a library fragment).
        let is_nterm = matches!(type_char, 'b' | 'a' | 'c');
        let series = if is_nterm {
            f.index() as i64
        } else {
            resolved_len as i64 - f.index() as i64
        };
        if series <= 0 || series > u8::MAX as i64 {
            warn!(
                "speclib entry {:?}: fragment series {} out of range (len {}, idx {}); dropping",
                name,
                series,
                resolved_len,
                f.index()
            );
            stats.unknown_ion_dropped += 1;
            continue;
        }

        // The wire value is unsigned; reject values that do not fit IonAnnot.
        let charge = match i8::try_from(f.charge()) {
            Ok(charge) => charge,
            Err(_) => {
                warn!(
                    "speclib entry {:?}: fragment charge byte {} is not a charge; dropping",
                    name,
                    f.charge()
                );
                stats.unknown_ion_dropped += 1;
                continue;
            }
        };

        let ion = match IonSeriesOrdinal::from_series_char(type_char, Some(series as u8))
            .and_then(|series| IonAnnot::new(series, loss, charge, 0))
        {
            Ok(ion) => ion,
            Err(e) => {
                warn!(
                    "speclib entry {:?}: failed to build IonAnnot ({}); dropping fragment",
                    name, e
                );
                stats.unknown_ion_dropped += 1;
                continue;
            }
        };

        if let Some(slot) = kept.iter_mut().find(|(k, _, _)| *k == ion) {
            stats.dedup_dropped += 1;
            if f.height() > slot.2 {
                slot.1 = f.mz() as f64;
                slot.2 = f.height();
            }
        } else {
            kept.push((ion, f.mz() as f64, f.height()));
        }
    }

    // (label, mz) pairs for the arena, with the parallel reference-intensity
    // sidecar filled in the same order -- dedup already collapsed duplicate
    // labels, so this order is what lands in `geom.frag_labels`.
    let mut frags: Vec<(IonAnnot, f64)> = Vec::with_capacity(kept.len());
    for &(ion, mz, height) in kept.iter() {
        frags.push((ion, mz));
        frag_intens.push(height);
    }

    // Record charge is i32; `push_target` wants u8. Charge was range-checked to
    // 1..=255 above, so the cast is safe.
    geom.push_row(Row {
        precursor_mz: pep.mz() as f64,
        charge: charge as u8,
        rt: Some(pep.rt()),
        mobility: pep.i_im(),
        frags: &frags,
        analyte: crate::chemistry::analyte::Analyte::from_sequence(&modified_peptide).as_input(),
        entry_name: Some(&name),
        // The entry name is DIA-NN's `transition_group_id`, so results name the
        // precursor the way the library does rather than by a minted counter.
        id: Some(name.as_str().into()),
        ..Default::default()
    });
    // `entry.protein_id` is intentionally dropped: the columnar arena has no
    // protein column.
    let _ = &entry.protein_id;
    Ok(())
}

// --- Public entry points --------------------------------------------------

/// The built arena, its parallel reference-intensity sidecar, drop statistics,
/// and whether parsing landed exactly on EOF.
type ParsedSpeclib = (
    TargetColumnsBuilder<IonAnnot>,
    Vec<f32>,
    SpeclibDecodeStats,
    bool,
);

/// Parse a whole `.speclib`. A `false` in the returned EOF flag signals a
/// structural desync.
///
/// Reads the file, parses the header, then parses+maps entries in parallel
/// (`SpecLib::open` + `SpecLib::parse_parallel`).
pub fn parse_speclib_reader<R: Read>(reader: R) -> Result<ParsedSpeclib, TargetReadingError> {
    SpecLib::open(reader)?.parse_parallel(PrecursorFilter::Unrestricted)
}

/// Cheap sniff: extension is `.speclib` and the first 4 bytes are not the
/// parquet magic `PAR1` (a `*.parquet.*.speclib` clash is handled by the parquet
/// reader). No version check here -- a too-new file must still sniff true so
/// `read` returns a real `UnsupportedSpeclibVersion` diagnostic.
pub fn sniff_diann_speclib_library_file<T: AsRef<Path>>(path: T) -> bool {
    let path = path.as_ref();
    let is_speclib = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("speclib"))
        .unwrap_or(false);
    if !is_speclib {
        return false;
    }

    match File::open(path) {
        Ok(mut f) => {
            let mut magic = [0u8; 4];
            match f.read_exact(&mut magic) {
                Ok(()) => &magic != b"PAR1",
                Err(_) => false, // too short to be a real library
            }
        }
        Err(_) => false,
    }
}

/// Read a DIA-NN `.speclib` binary library directly into the columnar arena,
/// returning [`TargetTable::Mzpaf`] with the reference-intensity sidecar.
pub fn read_diann_speclib_library_file<T: AsRef<Path>>(
    path: T,
    policy: LoadPolicy,
) -> Result<TargetTable, TargetReadingError> {
    let path = path.as_ref();
    info!("Reading DIA-NN .speclib binary from {}", path.display());
    let source = local_source(path)?;
    let label = path.display().to_string();
    read_diann_speclib_source(source, ChunkConfig::DEFAULT, &label, policy)
}

/// Read a DIA-NN `.speclib` stored as `key` under `provider` (an `s3://`
/// prefix, say) in bounded range reads: nothing downloads or buffers the
/// whole object first.
///
/// # Errors
/// A failed HEAD or range read, or a library the reader rejects.
pub fn read_diann_speclib_from_storage(
    provider: StorageProvider,
    key: &str,
    policy: LoadPolicy,
) -> Result<TargetTable, TargetReadingError> {
    info!("Reading DIA-NN .speclib binary from storage key {key}");
    let source = StorageSource::new(provider, key)?;
    read_diann_speclib_source(source, ChunkConfig::DEFAULT, key, policy)
}

/// Read a `.speclib` from any [`ByteSource`] (a local file or an S3 object
/// through [`StorageSource`]) in `config`-sized range reads. `label` names
/// the library in errors and logs.
pub(crate) fn read_diann_speclib_source<S: ByteSource>(
    source: S,
    config: ChunkConfig,
    label: &str,
    policy: LoadPolicy,
) -> Result<TargetTable, TargetReadingError> {
    let decoys = policy.decoys;
    let (geom, frag_intens, stats, at_eof) =
        SpecLib::open_source(source, config)?.parse_parallel(policy.precursor)?;

    if !at_eof {
        // A parse that doesn't land on EOF means the entries were misaligned
        // (wrong field sizes / version gating) -- the decoded library would be
        // silently corrupt. Fail loudly rather than return garbage.
        return Err(TargetReadingError::SpeclibParse(format!(
            "parse did not land on EOF for {} -- structural desync",
            label
        )));
    }
    if decoys == DecoyPolicy::Never && stats.decoys_dropped > 0 {
        return Err(TargetReadingError::SpeclibParse(format!(
            "DIA-NN .speclib {} contains {} optional decoy peptide payloads, but this decoder \
                 does not recover a separate sequence for them; decoy policy `never` cannot be \
                 honored. Use `if-missing` or `force` to derive mass-shift decoys instead",
            label, stats.decoys_dropped,
        )));
    }
    if stats.any_dropped() {
        warn!(
            "DIA-NN .speclib {}: dropped fragments (neutral-loss={}, unknown-ion={}, duplicate-label={}); discarded {} embedded decoys",
            label,
            stats.loss_dropped,
            stats.unknown_ion_dropped,
            stats.dedup_dropped,
            stats.decoys_dropped,
        );
    }
    if stats.exclude_flagged > 0 {
        info!(
            "DIA-NN .speclib {}: kept {} ExcludeFromAssay-flagged fragments",
            label, stats.exclude_flagged,
        );
    }
    info!(
        "Parsed {} precursors from DIA-NN .speclib {}",
        geom.n_rows(),
        label
    );

    assert_eq!(
        frag_intens.len(),
        geom.n_fragments(),
        "reference-intensity sidecar must stay parallel to the fragment-label arena"
    );
    let geom = geom.seal(decoys)?;
    Ok(TargetTable::Mzpaf {
        geom,
        frag_intens: Some(frag_intens),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::KeyLike;
    use crate::models::{
        RowIdx,
        TargetColumns,
    };
    use std::path::PathBuf;

    fn fixture_path() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("speclib_io_files")
            .join("diann-hela-diapasef-lib.speclib")
    }

    /// The arena hands out rows; there is no constructor from an integer. These
    /// tests assert on m/z and sequence values, so the lookup is noise.
    fn row<L: KeyLike>(geom: &TargetColumns<L>, i: usize) -> RowIdx {
        geom.rows().nth(i).expect("row is in range")
    }

    // All expected values below are sourced from `reference_parser.py` (an
    // independent decoder), not from this reader -- so the test is not circular.

    #[test]
    fn shard_merge_preserves_rt_axis_and_rejects_incompatible_presence() {
        fn shard(rt: Option<crate::RtCoordinate<'_>>) -> TargetColumnsBuilder<IonAnnot> {
            let mut builder =
                TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
            builder.push_row(Row {
                rt,
                charge: 2,
                precursor_mz: 500.0,
                ..Default::default()
            });
            builder
        }
        let axis = crate::RtAxis::NormalizedIndex { scale: None };
        let index = Some(crate::RtCoordinate {
            value: crate::LibraryRT(-20.0),
            axis: &axis,
        });
        let mut merged = shard(index);
        append_arena(&mut merged, shard(index));
        let geom = merged.seal(DecoyPolicy::Never).unwrap();
        assert_eq!(geom.rt_axis(), &axis);
        assert_eq!(geom.n_rows(), 2);
        for rt in [None, Some(crate::RtCoordinate::seconds(120.0))] {
            let mut merged = shard(index);
            append_arena(&mut merged, shard(rt));
            assert!(merged.seal(DecoyPolicy::Never).is_err());
        }
    }

    #[test]
    fn test_sniff_diann_speclib() {
        assert!(
            sniff_diann_speclib_library_file(fixture_path()),
            "fixture should sniff as a DIA-NN .speclib"
        );
        // A non-.speclib extension must not sniff true.
        let cargo_toml = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("Cargo.toml");
        assert!(!sniff_diann_speclib_library_file(cargo_toml));
    }

    #[test]
    fn test_read_fixture_lands_on_eof_with_expected_count() {
        let file = std::fs::File::open(fixture_path()).unwrap();
        let (geom, frag_intens, _stats, at_eof) =
            parse_speclib_reader(std::io::BufReader::new(file)).unwrap();
        assert!(at_eof, "parse must land exactly on EOF");
        assert_eq!(geom.n_rows(), 1064, "precursor count from reference parser");
        assert_eq!(
            frag_intens.len(),
            geom.n_fragments(),
            "intensity sidecar stays parallel to the fragment arena"
        );
    }

    /// Entries are parsed in parallel and merged by `append_arena`, which
    /// rebases each shard's rows. A permutation there would mislabel every
    /// result without failing anything else. Pin it against the property that
    /// defines the name: modified sequence plus charge, for every row.
    #[test]
    fn every_source_id_stays_paired_with_its_own_row() {
        let file = std::fs::File::open(fixture_path()).unwrap();
        let (geom, _frag_intens, _stats, _eof) =
            parse_speclib_reader(std::io::BufReader::new(file)).unwrap();
        let geom = geom
            .seal(DecoyPolicy::Never)
            .expect("the fixture's entry names are usable");

        assert!(geom.n_rows() > 1, "one row would not catch a permutation");
        for row in geom.rows() {
            let source = geom.source_id(row).unwrap().to_string();
            let charge = geom.charge(row).to_string();
            let annotation = source.strip_suffix(&charge).unwrap();
            let expected = crate::chemistry::analyte::Analyte::from_sequence(annotation);
            assert_eq!(
                geom.analyte(row).to_owned(),
                expected,
                "source label stayed paired with its chemistry"
            );
            assert_eq!(geom.entry_name(row), Some(source.as_str()));
        }
    }

    #[test]
    fn test_first_entry_fields_and_fragments() {
        let file = std::fs::File::open(fixture_path()).unwrap();
        let (geom, frag_intens, _stats, _eof) =
            parse_speclib_reader(std::io::BufReader::new(file)).unwrap();
        let geom = geom.seal(DecoyPolicy::Never).unwrap();

        assert_eq!(
            geom.analyte(row(&geom, 0))
                .peptide
                .known()
                .and_then(|p| p.sequence())
                .unwrap_or_default(),
            "AAAGAAATHLEVAR"
        );
        assert_eq!(
            geom.analyte(row(&geom, 0))
                .peptide
                .known()
                .map_or("", |p| p.residues),
            "AAAGAAATHLEVAR"
        );
        assert_eq!(geom.charge[0], 2);
        assert!((geom.precursor_mz[0] - 654.85541).abs() < 1e-3);
        // Library iRT kept raw (dimensionless), not scaled to seconds.
        assert!((geom.rt_values[0] - (-3.8674114)).abs() < 1e-3);
        assert!((geom.mobility[0] - 1.0254545).abs() < 1e-4);

        // The fixture has Peptide.length == 0, so y-series is recovered from the
        // sequence length (14). ExcludeFromAssay fragments are kept; only
        // neutral-loss/dup drop, so all 12 remain.
        let range = geom.frag_range(row(&geom, 0));
        assert_eq!(range.len(), 12, "all non-loss fragments kept");

        // First few fragments in file order, sourced independently. y9 carries
        // the ExcludeFromAssay flag but is kept. `frag_intens` is aligned by
        // index with `frag_labels`/`frag_mzs`.
        let expected = [
            (
                IonAnnot::try_new('y', Some(8), 1, 0).unwrap(),
                896.49591_f64,
                1.0_f32,
            ),
            (
                IonAnnot::try_new('y', Some(9), 1, 0).unwrap(),
                967.53308_f64,
                0.9636101_f32,
            ),
            (
                IonAnnot::try_new('y', Some(7), 1, 0).unwrap(),
                825.45880_f64,
                0.8792037_f32,
            ),
        ];
        let labels = &geom.frag_labels[range.clone()];
        let mzs = &geom.frag_mzs[range.clone()];
        let intens = &frag_intens[range];
        for (i, (exp_ion, exp_mz, exp_int)) in expected.iter().enumerate() {
            assert_eq!(labels[i], *exp_ion, "ion label");
            assert!(
                (mzs[i] - exp_mz).abs() < 1e-2,
                "frag mz {} vs {}",
                exp_mz,
                mzs[i]
            );
            assert!((intens[i] - exp_int).abs() < 1e-4, "frag intensity");
        }
    }

    #[test]
    fn test_mid_entry_fields() {
        let file = std::fs::File::open(fixture_path()).unwrap();
        let (geom, _intens, _stats, _eof) =
            parse_speclib_reader(std::io::BufReader::new(file)).unwrap();
        let geom = geom.seal(DecoyPolicy::Never).unwrap();

        assert_eq!(
            geom.analyte(row(&geom, 532))
                .peptide
                .known()
                .and_then(|p| p.sequence())
                .unwrap_or_default(),
            "LEGNSPQGSNQGVK"
        );
        assert_eq!(geom.charge[532], 2);
        assert!((geom.precursor_mz[532] - 707.85052).abs() < 1e-3);
        assert!((geom.rt_values[532] - (-31.935_83)).abs() < 1e-3);
        assert!((geom.mobility[532] - 0.9704546).abs() < 1e-4);
        assert_eq!(geom.frag_range(row(&geom, 532)).len(), 6);
    }

    #[test]
    fn test_read_targets_yields_mzpaf_arena_with_parallel_intensities() {
        use crate::serde::read_targets;
        let arena = read_targets(fixture_path()).expect("read .speclib as a TargetTable");
        match arena {
            TargetTable::Mzpaf { geom, frag_intens } => {
                assert!(geom.n_rows() > 0, "arena must hold precursors");
                assert_eq!(
                    frag_intens.as_ref().unwrap().len(),
                    geom.frag_labels.len(),
                    "frag_intens must stay parallel to the fragment-label arena"
                );
                assert!(
                    !geom.is_decoy.iter().any(|&d| d),
                    "the reader stores targets only"
                );
            }
            TargetTable::Str { .. } => panic!("DIA-NN .speclib must map to TargetTable::Mzpaf"),
        }
    }

    #[test]
    fn test_exclude_flagged_kept_and_loss_dropped() {
        let file = std::fs::File::open(fixture_path()).unwrap();
        let (geom, _intens, stats, _eof) =
            parse_speclib_reader(std::io::BufReader::new(file)).unwrap();
        let geom = geom.seal(DecoyPolicy::Never).unwrap();
        assert_eq!(stats.exclude_flagged, 8384);
        assert_eq!(stats.decoys_dropped, 0);
        assert_eq!(stats.loss_dropped, 0);
        let with_loss = geom
            .frag_labels
            .iter()
            .filter(|l| l.loss() != NeutralLoss::None)
            .count();
        assert_eq!(with_loss, 152, "every dropped loss is now a labelled one");
        // Exclude-flagged fragments are present in the output, not dropped:
        // entry[0] keeps its flagged y9.
        assert!(
            geom.frag_labels[geom.frag_range(row(&geom, 0))]
                .iter()
                .any(|l| *l == IonAnnot::try_new('y', Some(9), 1, 0).unwrap()),
            "flagged y9 must be kept"
        );
    }

    /// The filters the digest is taken under: everything, and a window that
    /// drops rows on both sides (exercises the precursor filter path).
    fn digest_filters() -> [(&'static str, PrecursorFilter); 2] {
        let window = crate::utils::TupleRange::try_new(500.0, 700.0).unwrap();
        [
            ("unrestricted", PrecursorFilter::Unrestricted),
            ("within-500-700", PrecursorFilter::Within(window)),
        ]
    }

    /// SHA-256 over every per-row output a caller can observe, in row order:
    /// scalars as raw bits, fragments with their sidecar intensities, the
    /// sealed id and analyte, plus the drop stats and EOF flag. A change in
    /// any decoded value or in row order changes the digest.
    fn digest_parsed(parsed: ParsedSpeclib) -> String {
        use sha2::{
            Digest,
            Sha256,
        };
        let (geom, frag_intens, stats, at_eof) = parsed;
        let rows_dropped = geom.inner.scope.rows_dropped;
        let geom = geom.seal(DecoyPolicy::Never).unwrap();
        let mut hasher = Sha256::new();
        hasher.update(format!("{stats:?} eof={at_eof} dropped={rows_dropped}\n"));
        for row in geom.rows() {
            let range = geom.frag_range(row);
            hasher.update(format!(
                "{:?}|{:?}|{:?}|{:?}\n",
                geom.source_id(row).map(|s| s.to_string()),
                geom.entry_name(row),
                geom.analyte(row).to_owned(),
                &geom.frag_labels[range.clone()],
            ));
            for value in &geom.frag_mzs[range.clone()] {
                hasher.update(value.to_bits().to_le_bytes());
            }
            for value in &frag_intens[range] {
                hasher.update(value.to_bits().to_le_bytes());
            }
        }
        for value in &geom.precursor_mz {
            hasher.update(value.to_bits().to_le_bytes());
        }
        hasher.update(&geom.charge);
        for value in geom.rt_values.iter().chain(&geom.mobility) {
            hasher.update(value.to_bits().to_le_bytes());
        }
        hasher.update(format!("{:?}", geom.is_decoy));
        format!("{:x}", hasher.finalize())
    }

    /// Prints the output digest of the library at `SPECLIB_DIGEST_PATH` (the
    /// fixture when unset) under each filter, with the parse wall time. Run
    /// before and after a reader change to prove the output did not move:
    /// `SPECLIB_DIGEST_PATH=big.speclib cargo test -p timsquery --release --
    /// --ignored --nocapture speclib_output_digest`. Set `SPECLIB_PARSE_ONLY`
    /// to time the unrestricted parse alone (for peak-RSS comparisons). Set
    /// `SPECLIB_CHUNK_BYTES` to override the chunk size.
    #[test]
    #[ignore = "manual: compares reader output across commits"]
    fn speclib_output_digest() {
        let path = std::env::var_os("SPECLIB_DIGEST_PATH")
            .map(PathBuf::from)
            .unwrap_or_else(fixture_path);
        for (label, filter) in digest_filters() {
            let start = std::time::Instant::now();
            let parsed = parse_path(&path, filter).unwrap();
            let elapsed = start.elapsed();
            let rows = parsed.0.n_rows();
            if std::env::var_os("SPECLIB_PARSE_ONLY").is_some() {
                // Measures the parse alone: no seal, no digest, one filter.
                println!("parse {label} rows={rows} parse={elapsed:?}");
                return;
            }
            println!(
                "digest {label} rows={rows} parse={elapsed:?} sha256={}",
                digest_parsed(parsed)
            );
        }
    }

    fn parse_path(
        path: &std::path::Path,
        filter: PrecursorFilter,
    ) -> Result<ParsedSpeclib, TargetReadingError> {
        let config = match std::env::var("SPECLIB_CHUNK_BYTES") {
            Ok(bytes) => ChunkConfig::new(bytes.parse().unwrap(), ENTRY_BYTES_MAX),
            Err(_) => ChunkConfig::DEFAULT,
        };
        SpecLib::open_source(local_source(path)?, config)?.parse_parallel(filter)
    }

    #[test]
    fn loss_codes_are_water_and_ammonia() {
        use std::collections::BTreeMap;
        let mut buf = Vec::new();
        std::fs::File::open(fixture_path())
            .unwrap()
            .read_to_end(&mut buf)
            .unwrap();
        let lib = SpecLib::open(std::io::Cursor::new(&buf[..])).unwrap();

        let mut hist: BTreeMap<u8, usize> = BTreeMap::new();
        let mut deltas: BTreeMap<u8, Vec<f64>> = BTreeMap::new();

        let mut c = Cursor::new(&buf);
        c.pos = usize::try_from(lib.entries_start).unwrap();
        for _ in 0..lib.n_entries {
            let entry = read_entry(&mut c, lib.version, &lib.pg_ids).unwrap();
            let frags: Vec<(u8, u8, u8, u8, f64)> = entry
                .peptide
                .fragments()
                .map(|f| {
                    (
                        f.typ() & 0x7F,
                        f.index(),
                        f.charge(),
                        f.loss(),
                        f.mz() as f64,
                    )
                })
                .collect();
            for &(_, _, _, loss, _) in &frags {
                *hist.entry(loss).or_default() += 1;
            }
            for &(t, i, c, loss, mz) in &frags {
                if loss == 0 || c == 0 {
                    continue;
                }
                if let Some(&(_, _, _, _, base)) = frags
                    .iter()
                    .find(|&&(t2, i2, c2, l2, _)| (t2, i2, c2, l2) == (t, i, c, 0))
                {
                    deltas.entry(loss).or_default().push((base - mz) * c as f64);
                }
            }
        }
        for &code in hist.keys() {
            assert!(
                loss_from_code(code).is_some(),
                "unmapped loss code {code} in the fixture: measure it before mapping it"
            );
        }
        let expected = [
            (1u8, NeutralLoss::Water, 18.0106_f64),
            (2, NeutralLoss::Ammonia, 17.0265),
        ];
        assert_eq!(
            deltas.keys().copied().collect::<Vec<_>>(),
            expected.iter().map(|e| e.0).collect::<Vec<_>>(),
            "the fixture's set of lossy codes changed"
        );
        for (code, loss, mass) in expected {
            assert_eq!(loss_from_code(code), Some(loss));
            let observed = &deltas[&code];
            assert!(!observed.is_empty());
            for &d in observed {
                assert!(
                    (d - mass).abs() < 3e-3,
                    "code {code} measures {d:.4}, not {mass:.4} -- it is not {loss:?}"
                );
            }
        }
    }

    fn fixture_bytes() -> Vec<u8> {
        std::fs::read(fixture_path()).unwrap()
    }

    fn parse_bytes(
        data: Vec<u8>,
        chunk_bytes: usize,
        filter: PrecursorFilter,
    ) -> Result<ParsedSpeclib, TargetReadingError> {
        SpecLib::open_source(data, ChunkConfig::new(chunk_bytes, ENTRY_BYTES_MAX))?
            .parse_parallel(filter)
    }

    /// Byte length of every fixture entry, from one scan over the whole file.
    fn fixture_entry_sizes() -> Vec<usize> {
        let data = fixture_bytes();
        let lib = SpecLib::open_source(data.clone(), ChunkConfig::DEFAULT).unwrap();
        let entries = &data[usize::try_from(lib.entries_start).unwrap()..];
        let mut offsets = Vec::new();
        let mut scope = LibraryScope::new(PrecursorFilter::Unrestricted);
        let scan = scan_entries(
            entries,
            lib.version,
            lib.n_entries,
            &mut scope,
            &mut offsets,
        )
        .unwrap();
        assert_eq!(offsets.len(), lib.n_entries);
        offsets.push(scan.consumed);
        offsets.windows(2).map(|pair| pair[1] - pair[0]).collect()
    }

    /// Asserts that parsing the fixture in `chunk_bytes` chunks gives the
    /// same digest as parsing it in one chunk, under every digest filter.
    fn assert_chunked_matches_single_chunk(chunk_bytes: usize) {
        let data = fixture_bytes();
        for (label, filter) in digest_filters() {
            let whole = digest_parsed(parse_bytes(data.clone(), data.len(), filter).unwrap());
            let chunked = digest_parsed(parse_bytes(data.clone(), chunk_bytes, filter).unwrap());
            assert_eq!(chunked, whole, "{label} chunk_bytes={chunk_bytes}");
        }
    }

    /// Digests of the fixture as decoded by the memory-mapped reader this one
    /// replaced (b32abc7). Streaming must not move a single output byte; an
    /// intended output change updates these. The filtered digest was updated
    /// when the load filter became a plain monoisotopic m/z range (#176): it
    /// now keeps exactly the rows whose precursor m/z lies in the window.
    #[test]
    fn output_matches_the_mmap_reader() {
        let expected = [
            "e22c20d8e1f06057caf013c4daaed67e9313d915c0829320fbfc6dea8cb52040",
            "9e8f0a55b6e6d14038bcfb105f37c829b01832e56eabccd5e36b6479189b7df6",
        ];
        for ((label, filter), expected) in digest_filters().into_iter().zip(expected) {
            let parsed = parse_path(&fixture_path(), filter).unwrap();
            assert_eq!(digest_parsed(parsed), expected, "{label}");
        }
    }

    #[test]
    fn entries_straddling_chunk_boundaries_decode_identically() {
        let sizes = fixture_entry_sizes();
        // A 300-byte chunk is near one entry, so most boundaries cut one.
        assert!(sizes.iter().any(|&size| size < 300));
        assert!(sizes.iter().any(|&size| size > 300));
        for chunk_bytes in [300, 4096, CHUNK_BYTES_DEFAULT] {
            assert_chunked_matches_single_chunk(chunk_bytes);
        }
    }

    #[test]
    fn entry_larger_than_a_chunk_decodes_identically() {
        let sizes = fixture_entry_sizes();
        // Every entry outgrows a 64-byte chunk, so each one grows the carry.
        assert!(
            sizes.iter().all(|&size| size > 64),
            "{:?}",
            sizes.iter().min()
        );
        // One byte per read: every header and entry read starts short.
        for chunk_bytes in [1, 64] {
            assert_chunked_matches_single_chunk(chunk_bytes);
        }
    }

    #[test]
    fn entry_past_the_size_bound_errors() {
        let config = ChunkConfig::new(64, MIN_ENTRY_BYTES);
        let result = SpecLib::open_source(fixture_bytes(), config)
            .unwrap()
            .parse_parallel(PrecursorFilter::Unrestricted);
        assert!(
            matches!(&result, Err(TargetReadingError::SpeclibParse(m)) if m.contains("exceeds")),
            "{:?}",
            result.err()
        );
    }

    /// A file cut anywhere before its end is an error at every chunk size:
    /// never a hang, a panic, or a quietly shorter library.
    #[test]
    fn truncated_file_errors() {
        let data = fixture_bytes();
        let lib = SpecLib::open_source(data.clone(), ChunkConfig::DEFAULT).unwrap();
        let entries_start = usize::try_from(lib.entries_start).unwrap();
        let cuts = [
            0,
            3,
            9,
            entries_start - 1,
            entries_start,
            entries_start + 1,
            entries_start + 1000,
            data.len() / 2,
            data.len() - 2,
            data.len() - 1,
        ];
        for cut in cuts {
            for chunk_bytes in [1, 64, 300, CHUNK_BYTES_DEFAULT] {
                let result = parse_bytes(
                    data[..cut].to_vec(),
                    chunk_bytes,
                    PrecursorFilter::Unrestricted,
                );
                assert!(
                    matches!(result, Err(TargetReadingError::SpeclibParse(_))),
                    "cut={cut} chunk_bytes={chunk_bytes}"
                );
            }
        }
    }

    #[test]
    fn trailing_bytes_fail_the_eof_check() {
        let mut padded = std::fs::read(fixture_path()).unwrap();
        padded.extend_from_slice(&[0; 4]);
        for chunk_bytes in [1, 300, CHUNK_BYTES_DEFAULT] {
            let parsed = parse_bytes(padded.clone(), chunk_bytes, PrecursorFilter::Unrestricted);
            let (_, _, _, at_eof) = parsed.unwrap();
            assert!(!at_eof, "chunk_bytes={chunk_bytes}");
        }
        // Through the file reader the desync is an error.
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("desync.speclib");
        std::fs::write(&path, &padded).unwrap();
        let Err(error) = read_diann_speclib_library_file(&path, LoadPolicy::default()) else {
            panic!("a desynced file must not load");
        };
        assert!(
            matches!(&error, TargetReadingError::SpeclibParse(m) if m.contains("did not land on EOF")),
            "{error:?}"
        );
    }

    /// A file name with characters a URL path escapes (`#`, `%`, space) must
    /// open: storage keys are taken as written, not escaped.
    #[test]
    fn reads_a_file_whose_name_needs_escaping() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("hela lib #1 100%.speclib");
        std::fs::copy(fixture_path(), &path).unwrap();
        match read_diann_speclib_library_file(&path, LoadPolicy::default()).unwrap() {
            TargetTable::Mzpaf { geom, .. } => assert_eq!(geom.n_rows(), 1064),
            TargetTable::Str { .. } => panic!("DIA-NN .speclib must map to TargetTable::Mzpaf"),
        }
    }

    /// The storage entry point (the one S3 uses) on a local store gives the
    /// same output as the file reader.
    #[test]
    fn storage_reader_matches_file_reader() {
        let directory = tempfile::tempdir().unwrap();
        std::fs::copy(fixture_path(), directory.path().join("lib.speclib")).unwrap();
        let location = timscentroid::StorageLocation::from_path(directory.path());
        let provider = StorageProvider::open(location).unwrap();
        let source = StorageSource::new(provider.clone(), "lib.speclib").unwrap();
        let config = ChunkConfig::new(300, ENTRY_BYTES_MAX);
        for (label, filter) in digest_filters() {
            let from_file = parse_path(&fixture_path(), filter).unwrap();
            let lib = SpecLib::open_source(
                StorageSource::new(provider.clone(), "lib.speclib").unwrap(),
                config,
            );
            let from_storage = lib.unwrap().parse_parallel(filter).unwrap();
            assert_eq!(
                digest_parsed(from_storage),
                digest_parsed(from_file),
                "{label}"
            );
        }
        assert_eq!(
            source.size_bytes(),
            std::fs::metadata(fixture_path()).unwrap().len()
        );
        let policy = LoadPolicy::default();
        match read_diann_speclib_from_storage(provider, "lib.speclib", policy).unwrap() {
            TargetTable::Mzpaf { geom, .. } => assert_eq!(geom.n_rows(), 1064),
            TargetTable::Str { .. } => panic!("DIA-NN .speclib must map to TargetTable::Mzpaf"),
        }
    }

    /// A dropped entry is decided on its fixed header during the scan and never
    /// decoded: an impossible precursor charge in it fails an unfiltered parse
    /// and never reaches a filtered one.
    #[test]
    fn an_entry_outside_the_filter_is_never_decoded() {
        let mut buf = std::fs::read(fixture_path()).unwrap();
        let lib = SpecLib::open(std::io::Cursor::new(&buf[..])).unwrap();
        let first = usize::try_from(lib.entries_start).unwrap();
        let first_mz = f64::from(Peptide::header_at(&buf, first, lib.version).mz());
        let (geom, ..) = lib.parse_parallel(PrecursorFilter::Unrestricted).unwrap();
        let mzs: Vec<f64> = (0..geom.n_rows())
            .map(|i| geom.inner.precursor_mz[i])
            .filter(|mz| *mz != first_mz)
            .collect();
        // Keep every entry on whichever side of the first holds more of them.
        let above = mzs.iter().filter(|mz| **mz > first_mz).count();
        let range = if above * 2 >= mzs.len() {
            crate::utils::TupleRange::try_new(first_mz + 1e-3, 1e5)
        } else {
            crate::utils::TupleRange::try_new(1.0, first_mz - 1e-3)
        }
        .unwrap();
        // The first entry's target charge (bytes 4..8 of its peptide header).
        buf[first + 4..first + 8].copy_from_slice(&0i32.to_le_bytes());

        let broken = || SpecLib::open(std::io::Cursor::new(&buf[..])).unwrap();
        assert!(
            broken()
                .parse_parallel(PrecursorFilter::Unrestricted)
                .is_err()
        );
        let (geom, frag_intens, _stats, at_eof) = broken()
            .parse_parallel(PrecursorFilter::Within(range))
            .unwrap();
        assert!(at_eof);
        assert!(geom.n_rows() > 0);
        assert_eq!(frag_intens.len(), geom.n_fragments());
        assert!(geom.inner.scope.rows_dropped > 0);
    }
}
