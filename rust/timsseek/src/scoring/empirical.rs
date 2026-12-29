//! What confident peptides look like in this run, as entries of a new library.
//!
//! The library lists a few predicted fragments. Here the b and y ions of the
//! sequence, with their water and ammonia losses, are read over the apex cycle
//! and its two neighbours, and the strongest are kept. Charges and m/z range are
//! those of the b/y scores. Ions whose search windows overlap are left out. Retention time goes back
//! through the run's calibration, so entries from different runs of one library
//! share its axis.

use rt_calibration::{
    LibraryRT,
    ObservedRTSeconds,
};
use smallvec::SmallVec;
use timscentroid::rt_mapping::{
    MS1CycleIndex,
    RTIndex,
};
use timsquery::ion::{
    IonSeriesOrdinal,
    NeutralLoss,
};
use timsquery::models::tolerance::MzTolerance;
use timsquery::models::{
    RowIdx,
    RtCoordinate,
    SourceId,
};
use timsquery::utils::constants::PROTON_MASS;
use timsquery::{
    ExtractionQuery,
    IonAnnot,
    IonLimits,
    PeakTolerance,
    ResolvedMobility,
    ResolvedRt,
    SpectralCollector,
    Target,
};

use super::blocks::by_ions::{
    FRAGMENT_MZ,
    PeptideMasses,
    ResidueMasses,
    WATER,
    fragment_charges,
};
use super::pipeline::Scorer;
use super::results::ScoredCandidate;
use crate::ScorerQueriable;
use crate::calibration::ScoringCalibration;
use crate::data_sources::reference_library::{
    RefQuery,
    ReferenceLibrary,
};
use crate::utils::maybe_par::BlockWorkers;

const AMMONIA: f64 = 17.026_549;
/// Targets at or below this q-value become entries.
pub const MAX_QVALUE: f32 = 0.01;
/// The strongest ions of an entry are kept, up to this many.
pub const MAX_FRAGMENTS: usize = 12;
/// A peptide with fewer measured ions makes no entry.
pub const MIN_FRAGMENTS: usize = 3;
/// b and y, each intact and with two losses, at up to two charges.
const IONS_PER_SITE: usize = 2 * 3 * 2;

/// One confident target as this run measured it.
#[derive(Debug, Clone, PartialEq)]
pub struct EmpiricalSpectrum {
    /// The searched library's entry: its name, peptide and charge.
    pub row: RowIdx,
    /// From the sequence: the searched library may list a measured one.
    pub precursor_mz: f64,
    /// The observed apex on the library's RT axis.
    pub library_rt: LibraryRT<f32>,
    /// Observed 1/K0; `None` when the run has none.
    pub mobility_ook0: Option<f32>,
    /// Strongest first.
    pub fragments: SmallVec<[EmpiricalFragment; MAX_FRAGMENTS]>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EmpiricalFragment {
    pub ion: IonAnnot,
    /// From the sequence, not measured.
    pub mz: f64,
    /// Relative to the strongest fragment.
    pub intensity: f32,
}

/// The confident targets of a run: each has a spectrum or is counted.
#[derive(Debug, Default)]
pub struct EmpiricalSpectra {
    pub spectra: Vec<EmpiricalSpectrum>,
    /// Peptides with a residue or modification of unknown mass, or whose masses
    /// disagree with the library's precursor m/z.
    pub unusable_masses: usize,
    /// Peptides with too few measured ions for an entry.
    pub too_few_ions: usize,
}

impl EmpiricalSpectra {
    fn append(&mut self, other: Self) {
        let Self {
            spectra,
            unusable_masses,
            too_few_ions,
        } = other;
        self.spectra.extend(spectra);
        self.unusable_masses += unusable_masses;
        self.too_few_ions += too_few_ions;
    }
}

impl<I: ScorerQueriable> Scorer<I> {
    /// The spectra of the confident targets among `rows`, which must be
    /// rescored. `None` without an RT curve, which is what places an observed
    /// apex on the library's RT axis.
    pub fn empirical_spectra(
        &self,
        rows: &[ScoredCandidate],
        library: &ReferenceLibrary,
        calibration: &ScoringCalibration,
    ) -> Option<EmpiricalSpectra> {
        let bounds = calibration.bounds();
        if !bounds.has_rt_curve() {
            return None;
        }
        let confident: Vec<&ScoredCandidate> = rows
            .iter()
            .filter(|row| row.scoring.identity.is_target && row.rescored().qvalue <= MAX_QVALUE)
            .collect();
        let masses = ResidueMasses::of(library);
        let longest = confident
            .iter()
            .filter_map(|row| {
                let peptide = library.geometry().analyte(row.scoring.identity.row).peptide;
                peptide.known().map(|peptide| peptide.residues.len())
            })
            .max()
            .unwrap_or(0);
        Some(BlockWorkers::new().fold_reduce(
            &confident,
            || SpectrumReader::for_peptides_up_to(longest),
            |reader, rows| {
                let mut measured = EmpiricalSpectra {
                    spectra: Vec::with_capacity(rows.len()),
                    ..Default::default()
                };
                for row in rows {
                    let at = row.apex.expect("main scoring located the apex");
                    let query = library.item_at(at.flat);
                    let Some(peptide) = masses.of_query(&query) else {
                        measured.unusable_masses += 1;
                        continue;
                    };
                    let mobility_ook0 = row.obs_mobility();
                    let apex = Apex {
                        cycle: at.cycle,
                        mobility: bounds.refined_mobility(mobility_ook0),
                    };
                    let Some(fragments) =
                        reader.read(&self.index, &query, &peptide, apex, bounds.peak())
                    else {
                        measured.too_few_ions += 1;
                        continue;
                    };
                    let observed = ObservedRTSeconds(row.scoring.rt.obs_rt_seconds);
                    measured.spectra.push(EmpiricalSpectrum {
                        row: row.scoring.identity.row,
                        precursor_mz: peptide.precursor_mz(query.precursor_charge()),
                        library_rt: bounds.library_rt_at(observed).expect("checked for a curve"),
                        mobility_ook0,
                        fragments,
                    });
                }
                measured
            },
            EmpiricalSpectra::append,
        ))
    }
}

/// Where a peptide's fragments are read.
#[derive(Clone, Copy)]
struct Apex {
    cycle: u32,
    mobility: ResolvedMobility,
}

/// Reads one peptide after another in the same buffers.
struct SpectrumReader {
    ions: Vec<(IonAnnot, f64)>,
    spectrum: SpectralCollector<IonAnnot, f32>,
    measured: Vec<EmpiricalFragment>,
}

impl SpectrumReader {
    fn for_peptides_up_to(residues: usize) -> Self {
        let ions = residues.saturating_sub(1) * IONS_PER_SITE;
        Self {
            ions: Vec::with_capacity(ions),
            spectrum: SpectralCollector::with_capacity(IonLimits {
                precursors: 0,
                fragments: ions,
            }),
            measured: Vec::with_capacity(ions),
        }
    }

    /// The strongest b and y ions of `query`'s peptide at `apex`; `None` with
    /// fewer than [`MIN_FRAGMENTS`].
    fn read<I: ScorerQueriable>(
        &mut self,
        index: &I,
        query: &RefQuery<'_>,
        peptide: &PeptideMasses,
        apex: Apex,
        peak: &PeakTolerance,
    ) -> Option<SmallVec<[EmpiricalFragment; MAX_FRAGMENTS]>> {
        let residues = query.analyte().peptide.known()?.residues.as_bytes();
        list_ions(&mut self.ions, peptide, residues, query.precursor_charge());
        drop_overlapping(&mut self.ions, &peak.ms2);
        let target = PeptideIons {
            query,
            ions: &self.ions,
        };
        let cycle = MS1CycleIndex::new(apex.cycle);
        let rt = ResolvedRt::apex_triplet(index.ms1_cycle_mapping(), cycle);
        self.spectrum
            .reset_with(&ExtractionQuery::new(&target, rt, apex.mobility));
        index.add_query(&mut self.spectrum, peak);
        self.measured.clear();
        self.measured.extend(
            self.spectrum
                .iter_fragments()
                .map(|((&ion, &mz), &intensity)| EmpiricalFragment { ion, mz, intensity })
                .filter(|fragment| fragment.intensity > 0.0),
        );
        strongest(&mut self.measured)
    }
}

/// A library entry with the ions of its sequence in place of the listed ones.
struct PeptideIons<'a> {
    query: &'a RefQuery<'a>,
    ions: &'a [(IonAnnot, f64)],
}

impl Target for PeptideIons<'_> {
    type Label = IonAnnot;

    fn output_id(&self) -> SourceId<'_> {
        self.query.output_id()
    }

    fn mono_precursor_mz(&self) -> f64 {
        self.query.mono_precursor_mz()
    }

    fn precursor_charge(&self) -> u8 {
        self.query.precursor_charge()
    }

    fn rt(&self) -> Option<RtCoordinate<'_>> {
        self.query.rt()
    }

    fn mobility_ook0(&self) -> Option<f32> {
        self.query.mobility_ook0()
    }

    fn precursor_count(&self) -> usize {
        0
    }

    fn fragment_count(&self) -> usize {
        self.ions.len()
    }

    fn iter_precursors(&self) -> impl Iterator<Item = (i8, f64)> {
        std::iter::empty()
    }

    fn iter_fragments_refs(&self) -> impl Iterator<Item = (&IonAnnot, f64)> {
        self.ions.iter().map(|(ion, mz)| (ion, *mz))
    }
}

/// Every b and y ion with an m/z that is searched. A fragment loses water only
/// if it holds S, T, E or D, and ammonia only if it holds R, K, Q or N.
fn list_ions(
    ions: &mut Vec<(IonAnnot, f64)>,
    peptide: &PeptideMasses,
    residues: &[u8],
    charge: u8,
) {
    ions.clear();
    let sites = residues.len() - 1;
    let charges = fragment_charges(charge);
    let mut prefix = 0.0;
    for (site, mass) in peptide.residues[..sites].iter().enumerate() {
        prefix += mass;
        let (head, tail) = residues.split_at(site + 1);
        for (series, fragment, neutral) in
            [('b', head, prefix), ('y', tail, peptide.neutral - prefix)]
        {
            let Ok(ordinal) = u8::try_from(fragment.len()) else {
                continue;
            };
            let series = IonSeriesOrdinal::from_series_char(series, Some(ordinal))
                .expect("b and y take any ordinal above zero");
            let holds = |set: &[u8]| fragment.iter().any(|residue| set.contains(residue));
            for (loss, loss_mass, possible) in [
                (NeutralLoss::None, 0.0, true),
                (NeutralLoss::Water, WATER, holds(b"STED")),
                (NeutralLoss::Ammonia, AMMONIA, holds(b"RKQN")),
            ] {
                if !possible {
                    continue;
                }
                for z in charges.clone() {
                    let mz = (neutral - loss_mass) / f64::from(z) + PROTON_MASS;
                    if FRAGMENT_MZ.contains(&mz) {
                        let z = i8::try_from(z).expect("fragment charges are 1 or 2");
                        let ion = IonAnnot::new(series, loss, z, 0).expect("a labelled b/y ion");
                        ions.push((ion, mz));
                    }
                }
            }
        }
    }
}

/// Drops every ion that shares a search window with another one: both would take
/// the same peak. Sorts by m/z.
fn drop_overlapping(ions: &mut Vec<(IonAnnot, f64)>, window: &MzTolerance) {
    ions.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
    let overlap = |low: f64, high: f64| window.mz_range(low).end() >= window.mz_range(high).start();
    let mut below = None;
    let mut kept = 0;
    for i in 0..ions.len() {
        let mz = ions[i].1;
        let above = ions.get(i + 1).map(|ion| ion.1);
        let alone = below.is_none_or(|below| !overlap(below, mz))
            && above.is_none_or(|above| !overlap(mz, above));
        if alone {
            ions[kept] = ions[i];
            kept += 1;
        }
        below = Some(mz);
    }
    ions.truncate(kept);
}

/// The strongest measured ions, scaled to the first; `None` when too few.
fn strongest(
    measured: &mut [EmpiricalFragment],
) -> Option<SmallVec<[EmpiricalFragment; MAX_FRAGMENTS]>> {
    if measured.len() < MIN_FRAGMENTS {
        return None;
    }
    measured.sort_unstable_by(|a, b| {
        b.intensity
            .total_cmp(&a.intensity)
            .then(a.mz.total_cmp(&b.mz))
    });
    let base = measured[0].intensity;
    Some(
        measured
            .iter()
            .take(MAX_FRAGMENTS)
            .map(|fragment| EmpiricalFragment {
                intensity: fragment.intensity / base,
                ..*fragment
            })
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use timscentroid::geometry::QuadrupoleIsolationScheme;
    use timscentroid::indexing::{
        IndexedPeak,
        IndexedPeakGroup,
    };
    use timscentroid::rt_mapping::{
        CycleToRTMapping,
        WindowCycleIndex,
    };
    use timscentroid::{
        IndexedTimstofPeaks,
        MobilityAxis,
    };
    use timsquery::Tolerance;
    use timsquery::models::capabilities::TargetCapabilities;
    use timsquery::models::tolerance::MobilityTolerance;
    use timsquery::models::{
        Row,
        TargetColumnsBuilder,
    };
    use timsquery::serde::TargetTable;

    const APEX: u32 = 4;
    /// PEPTIDEK at 2+, and its ions at 1+, from atomic masses worked out by hand.
    const PRECURSOR: f64 = 464.734_73;
    const B3: f64 = 324.155_40;
    const Y5: f64 = 605.314_08;
    const Y5_WATER: f64 = 587.303_52;
    const Y5_AMMONIA: f64 = 588.287_53;

    fn library(precursor_mz: f64) -> ReferenceLibrary {
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        builder.push_row(Row {
            precursor_mz,
            charge: 2,
            mobility: Some(1.0),
            frags: &[(IonAnnot::try_from("y5").unwrap(), Y5)],
            analyte: timsquery::chemistry::analyte::Analyte::from_sequence("PEPTIDEK").as_input(),
            ..Default::default()
        });
        let geom = builder.seal(crate::models::DecoyPolicy::IfMissing).unwrap();
        TargetTable::Mzpaf {
            geom,
            frag_intens: Some(vec![1.0]),
        }
        .try_into()
        .unwrap()
    }

    /// `peaks` as (m/z, intensity) in every one of nine cycles.
    fn index(peaks: &[(f64, f32)]) -> IndexedTimstofPeaks {
        let rts: Vec<u32> = (0..9).map(|cycle| cycle * 1000).collect();
        let ms2 = (0..9)
            .flat_map(|cycle| {
                peaks.iter().map(move |&(mz, intensity)| IndexedPeak {
                    mz: mz as f32,
                    intensity,
                    mobility_ook0: half::f16::ONE,
                    cycle_index: WindowCycleIndex::new(cycle),
                })
            })
            .collect();
        let ms1 = vec![IndexedPeak {
            mz: 500.0,
            intensity: 1.0,
            mobility_ook0: half::f16::ONE,
            cycle_index: MS1CycleIndex::new(0),
        }];
        let (ms2, _) = IndexedPeakGroup::testing_new(ms2, CycleToRTMapping::new(rts.clone()), 4);
        let (ms1, _) = IndexedPeakGroup::testing_new(ms1, CycleToRTMapping::new(rts), 4);
        let window = QuadrupoleIsolationScheme::from_xxyy([(400.0, 500.0, 0.0, 2.0)].into_iter());
        IndexedTimstofPeaks::from_parts(ms1, vec![(window, ms2)])
            .with_mobility_axis(MobilityAxis::Absent)
    }

    #[test]
    fn a_measured_library_mz_stays_out_of_the_entry() {
        let library = library(PRECURSOR + 0.004);
        let query = library.item_at(library.geometry().flats().next().unwrap());
        let peptide = ResidueMasses::of(&library).of_query(&query).unwrap();
        let mz = peptide.precursor_mz(query.precursor_charge());
        assert!((mz - PRECURSOR).abs() < 1e-4, "{mz}");
    }

    fn fragments(peaks: &[(f64, f32)]) -> Option<Vec<(String, f32)>> {
        let library = library(PRECURSOR);
        let query = library.item_at(library.geometry().flats().next().unwrap());
        let peptide = ResidueMasses::of(&library).of_query(&query).unwrap();
        let apex = Apex {
            cycle: APEX,
            mobility: ResolvedMobility::resolve(None, &MobilityTolerance::Unrestricted),
        };
        let peak = Tolerance::default().peak_tolerance();
        let found = SpectrumReader::for_peptides_up_to(peptide.residues.len()).read(
            &index(peaks),
            &query,
            &peptide,
            apex,
            &peak,
        )?;
        Some(
            found
                .iter()
                .map(|fragment| (fragment.ion.to_string(), fragment.intensity))
                .collect(),
        )
    }

    #[test]
    fn ions_the_library_does_not_list_are_found_with_their_losses() {
        let found = fragments(&[
            (Y5, 100.0),
            (Y5_WATER, 50.0),
            (Y5_AMMONIA, 25.0),
            (B3, 75.0),
            // b3 is PEP, which holds nothing that loses ammonia.
            (B3 - AMMONIA, 80.0),
        ]);
        let expected = [("y5", 1.0), ("b3", 0.75), ("y5-H2O", 0.5), ("y5-NH3", 0.25)];
        assert_eq!(
            found.unwrap(),
            expected.map(|(ion, intensity)| (ion.to_string(), intensity))
        );
    }

    #[test]
    fn a_peptide_with_two_measured_ions_makes_no_entry() {
        assert_eq!(fragments(&[(Y5, 100.0), (B3, 75.0)]), None);
    }

    #[test]
    fn ions_in_one_search_window_are_both_dropped() {
        let ion = |name: &str| IonAnnot::try_from(name).unwrap();
        let mut ions = vec![
            (ion("y4"), 500.0),
            (ion("b4"), 500.004),
            (ion("b5"), 500.008),
            (ion("y5"), 600.0),
        ];
        drop_overlapping(&mut ions, &MzTolerance::Ppm((5.0, 5.0)));
        assert_eq!(ions, [(ion("y5"), 600.0)]);
    }
}
