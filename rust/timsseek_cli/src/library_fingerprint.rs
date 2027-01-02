//! What library a run searched, as a hash of the library as searched.
//!
//! The fingerprint covers the sealed arena after every load decision (format,
//! decoy policy, precursor filter, unannotated peaks), not the file it came
//! from: the same peptides read from two formats, or under two load policies,
//! hash differently by design.

use std::collections::HashMap;
use std::io::BufWriter;

use serde::Serialize;
use sha2::{
    Digest,
    Sha256,
};
use timsquery::IonAnnot;
use timsquery::models::capabilities::IsotopeStrategy;
use timsquery::models::{
    KeySource,
    SourceId,
};
use timsseek::ReferenceLibrary;
use timsseek::data_sources::reference_library::MAX_FRAGMENTS;

/// Bumped whenever what the content hash covers changes, so a new hash is never
/// mistaken for an old one over the same library.
const LIBRARY_DOMAIN_TAG: &[u8] = b"timsseek-library-v5\0";
const ENTRY_KEYS_DOMAIN_TAG: &[u8] = b"timsseek-entry-keys-v1\0";

#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub(crate) struct LibraryFingerprint {
    /// SHA-256 over the header, then every row and its fragments in search
    /// order, floats as their bits.
    #[serde(rename = "library_fingerprint")]
    content: String,
    /// SHA-256 over the rows' entry keys alone, in search order.
    #[serde(rename = "entry_key_fingerprint")]
    entry_keys: String,
    key_source: KeySource,
}

impl LibraryFingerprint {
    pub(crate) fn content(&self) -> &str {
        &self.content
    }

    /// # Errors
    /// A row that fails to serialize into the hash.
    pub(crate) fn of(library: &ReferenceLibrary) -> Result<Self, serde_json::Error> {
        let geom = library.geometry();
        let mut content = header(library)?;
        let mut entry_keys = Sha256::new();
        entry_keys.update(ENTRY_KEYS_DOMAIN_TAG);
        // A group is named by its first row, so the hash does not depend on
        // how the arena numbers its groups.
        let mut group_leaders = HashMap::with_capacity(geom.n_rows());
        let mut peaks = Vec::with_capacity(MAX_FRAGMENTS);
        let opaque_labels = library.opaque_fragment_labels();
        let intensities = library.fragment_intensities();
        for (position, row) in geom.rows().enumerate() {
            let range = geom.frag_range(row);
            let labels = opaque_labels.map(|labels| &labels[range.clone()]);
            let row_intensities = &intensities[range];
            peaks.clear();
            let ion_mz = geom.frag_labels(row).iter().zip(geom.frag_mzs(row));
            for (index, (&ion, &mz)) in ion_mz.enumerate() {
                peaks.push(FingerprintPeak {
                    ion,
                    name: labels.map(|labels| labels[index].as_ref()),
                    mz: mz.to_bits(),
                    intensity: row_intensities[index].to_bits(),
                });
            }
            let key = geom.entry_key(row);
            let group_leader = *group_leaders
                .entry(geom.decoy_group_code(row))
                .or_insert(position);
            serde_json::to_writer(
                &mut content,
                &(
                    key,
                    FingerprintId::from(geom.library_id(row)),
                    FingerprintId::from(geom.decoy_group(row)),
                    group_leader,
                    geom.analyte(row),
                    geom.entry_name(row),
                    geom.precursor_mz(row).to_bits(),
                    geom.charge(row),
                    geom.library_rt(row).map(|rt| rt.0.to_bits()),
                    geom.mobility(row).map_or(0, f32::to_bits),
                    geom.is_decoy(row),
                    geom.experiment_qvalue(row).map(f32::to_bits),
                    &peaks,
                ),
            )?;
            entry_keys.update(key.to_le_bytes());
        }
        let content = content
            .into_inner()
            .map_err(|error| serde_json::Error::io(error.into_error()))?;
        Ok(Self {
            content: format!("{:x}", content.finalize()),
            entry_keys: format!("{:x}", entry_keys.finalize()),
            key_source: geom.key_source(),
        })
    }
}

/// The library-wide decisions, ahead of the rows they apply to. The RT
/// extent covers rows the load dropped too, and sizes Phase 1, so it is
/// hashed rather than derived from the rows.
fn header(library: &ReferenceLibrary) -> Result<BufWriter<Sha256>, serde_json::Error> {
    let geom = library.geometry();
    let capabilities = geom.capabilities();
    let IsotopeStrategy::FromComposition { n_isotopes } = capabilities.isotopes;
    let row_count = u64::try_from(geom.n_rows()).expect("a row count fits u64");
    let mut header = Sha256::new();
    header.update(LIBRARY_DOMAIN_TAG);
    serde_json::to_writer(
        &mut header,
        &(
            geom.rt_axis(),
            capabilities.decoys,
            n_isotopes,
            row_count,
            library
                .rt_range()
                .map(|(lower, upper)| [lower.to_bits(), upper.to_bits()]),
        ),
    )?;
    Ok(BufWriter::with_capacity(64 * 1024, header))
}

#[derive(Serialize)]
struct FingerprintPeak<'a> {
    ion: IonAnnot,
    name: Option<&'a str>,
    mz: u64,
    intensity: u32,
}

#[derive(Serialize)]
#[serde(untagged)]
enum FingerprintId<'a> {
    Numeric(u64),
    Text(&'a str),
}

impl<'a> From<SourceId<'a>> for FingerprintId<'a> {
    fn from(id: SourceId<'a>) -> Self {
        match id {
            SourceId::Numeric(number) => Self::Numeric(number),
            SourceId::Text(text) => Self::Text(text),
        }
    }
}

#[cfg(test)]
mod tests {
    use timsseek::{
        DecoyPolicy,
        LoadPolicy,
    };

    use super::*;

    const LIBRARY: &str =
        include_str!("../../timsquery/tests/mzspeclib_files/msspeculator_built.mzspeclib.txt");

    fn fingerprint(text: &str, decoys: DecoyPolicy) -> LibraryFingerprint {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("library.mzspeclib.txt");
        std::fs::write(&path, text).unwrap();
        let policy = LoadPolicy {
            decoys,
            ..LoadPolicy::default()
        };
        LibraryFingerprint::of(&ReferenceLibrary::from_file(&path, policy).unwrap()).unwrap()
    }

    /// The same file under the same policy hashes the same on every load.
    #[test]
    fn a_library_hashes_the_same_on_every_load() {
        let first = fingerprint(LIBRARY, DecoyPolicy::IfMissing);
        assert_eq!(first, fingerprint(LIBRARY, DecoyPolicy::IfMissing));
        assert_eq!(first.content.len(), 64);
        assert_eq!(first.key_source, KeySource::SpectrumKeys { count: 4 });
    }

    /// One fragment intensity changed by its last printed digit changes the
    /// content hash, and leaves the keys alone.
    #[test]
    fn a_changed_intensity_changes_the_content_hash_only() {
        let original = fingerprint(LIBRARY, DecoyPolicy::IfMissing);
        let (line, edited) = LIBRARY
            .lines()
            .skip_while(|line| *line != "<Peaks>")
            .nth(1)
            .map(|line| {
                let mut fields: Vec<&str> = line.split('\t').collect();
                let intensity: f64 = fields[1].parse().unwrap();
                let bumped = format!("{}", intensity + 0.5);
                fields[1] = &bumped;
                (line, fields.join("\t"))
            })
            .unwrap();
        let changed = fingerprint(&LIBRARY.replacen(line, &edited, 1), DecoyPolicy::IfMissing);
        assert_ne!(original.content, changed.content);
        assert_eq!(original.entry_keys, changed.entry_keys);
    }

    /// Searching the file's own decoys or derived ones is a different library:
    /// both hashes change. A file whose shipped decoys are dropped and
    /// replaced by derived ones keys its rows like the same file without them,
    /// but its content differs: the dropped decoys still widen the library's
    /// RT extent.
    #[test]
    fn the_decoy_policy_is_part_of_the_library() {
        let (header_and_first_target, rest) = LIBRARY.split_once("<Spectrum=2>").unwrap();
        let (_, second_target_and_decoy) = rest.split_once("<Spectrum=3>").unwrap();
        let (second_target, _) = second_target_and_decoy.split_once("<Spectrum=4>").unwrap();
        let targets_only = format!("{header_and_first_target}<Spectrum=3>{second_target}");

        let derived = fingerprint(LIBRARY, DecoyPolicy::Force);
        let stored = fingerprint(LIBRARY, DecoyPolicy::Never);
        assert_ne!(derived.content, stored.content);
        assert_ne!(derived.entry_keys, stored.entry_keys);
        let targets_only = fingerprint(&targets_only, DecoyPolicy::Force);
        assert_ne!(derived.content, targets_only.content);
        assert_eq!(derived.entry_keys, targets_only.entry_keys);
    }

    /// Two loads that keep the same rows hash differently when their libraries
    /// span different RT extents: the extent sizes Phase 1 calibrant bands, so
    /// it is part of what was searched.
    #[test]
    fn the_library_rt_extent_is_part_of_the_library() {
        let (first_pair, _) = LIBRARY.split_once("<Spectrum=3>").unwrap();
        let load = |text: &str, precursor: timsquery::models::PrecursorFilter| {
            let directory = tempfile::tempdir().unwrap();
            let path = directory.path().join("library.mzspeclib.txt");
            std::fs::write(&path, text).unwrap();
            let policy = LoadPolicy {
                decoys: DecoyPolicy::Never,
                precursor,
                ..LoadPolicy::default()
            };
            LibraryFingerprint::of(&ReferenceLibrary::from_file(&path, policy).unwrap()).unwrap()
        };
        let below_800 = timsquery::models::PrecursorFilter::Within(
            timsquery::TupleRange::try_new(0.0, 800.0).unwrap(),
        );
        let filtered = load(LIBRARY, below_800);
        let cut = load(first_pair, timsquery::models::PrecursorFilter::Unrestricted);
        assert_eq!(filtered.key_source, KeySource::SpectrumKeys { count: 4 });
        assert_eq!(cut.key_source, KeySource::SpectrumKeys { count: 2 });
        assert_eq!(filtered.entry_keys, cut.entry_keys);
        assert_ne!(filtered.content, cut.content);
    }
}
