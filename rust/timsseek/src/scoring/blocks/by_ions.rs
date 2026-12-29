//! Evidence for every backbone cleavage at the picked apex, including b/y ions
//! the library's fragment list leaves out.
//!
//! Measured after target/decoy competition, on the winners only: competition
//! ranks on the main score and never reads these lanes. Each peak counts
//! for as much as it is unlikely by chance where it was found, up to a limit, so
//! one tall interference is worth no more than one real fragment.

use std::collections::HashMap;

use mzcore::prelude::{
    AmbiguousMolecule,
    AminoAcid,
    Molecule,
};
use mzcore::sequence::SimpleModificationInner;
use smallvec::SmallVec;
use timscentroid::indexing::{
    CycleHint,
    IndexedPeakGroup,
};
use timscentroid::rt_mapping::{
    RTIndex,
    WindowCycleIndex,
};
use timscentroid::utils::OptionallyRestricted::{
    self,
    Restricted,
    Unrestricted,
};
use timsquery::chemistry::analyte::{
    ModificationSite,
    PeptideRef,
};
use timsquery::chemistry::ontologies;
use timsquery::models::capabilities::DecoyStrategy;
use timsquery::models::indexed_data::{
    isolated_mobility,
    searched_mobility,
};
use timsquery::models::tolerance::isolation_mzs;
use timsquery::utils::constants::PROTON_MASS;
use timsquery::{
    PeakTolerance,
    ResolvedMobility,
    Target,
    TupleRange,
};
use timsseek_macros::ScoreBlock;

use crate::data_sources::reference_library::{
    RefQuery,
    ReferenceLibrary,
};
use crate::scoring::ms2_background::Ms2Background;
use crate::scoring::query_bounds::QueryBounds;
use crate::traits::Ms2WindowAccess;
use crate::utils::maybe_par;

pub(crate) const WATER: f64 = 18.010_565;
const C13_STEP: f64 = 1.003_354_835;
/// Cycles read on each side of the apex.
const APEX_RADIUS: usize = 2;
/// Ions outside are not looked for. Neither are 3+ and higher fragments.
pub(crate) const FRAGMENT_MZ: std::ops::Range<f64> = 200.0..1500.0;
/// Largest gap between a library precursor and its sequence mass, in Da: above
/// any measurement error, below any modification.
const PRECURSOR_MASS_TOLERANCE: f64 = 0.1;
/// Two m/z values this close name the same theoretical ion.
const SAME_ION_MZ: f64 = 0.01;

/// NaN throughout when the peptide's fragment masses cannot be computed, when
/// the library's decoys are derived, and in raw output, which has no
/// competition to follow.
#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct ByIons {
    #[feat(raw, isna)]
    pub by_signal: f32,
    #[feat(raw, optional)]
    pub by_persistence: f32,
    #[feat(raw, optional)]
    pub by_above_precursor: f32,
    #[feat(raw, optional)]
    pub by_doubly_charged: f32,
    #[feat(raw, optional)]
    pub by_b_series: f32,
    #[feat(raw, optional)]
    pub by_y_series: f32,
    #[feat(raw, optional)]
    pub by_unlisted: f32,
    #[feat(raw, optional)]
    pub by_unlisted_persistence: f32,
    #[feat(raw, optional)]
    pub by_isotope: f32,
    #[feat(raw, optional)]
    pub by_adjacent: f32,
    #[feat(raw, optional)]
    pub by_complementary: f32,
    #[feat(raw, optional)]
    pub by_sites: f32,
    #[feat(raw, optional)]
    pub by_longest_run: f32,
    #[feat(raw, optional)]
    pub by_site_fraction: f32,
}

impl ByIons {
    pub(crate) const MISSING: Self = Self {
        by_signal: f32::NAN,
        by_persistence: f32::NAN,
        by_above_precursor: f32::NAN,
        by_doubly_charged: f32::NAN,
        by_b_series: f32::NAN,
        by_y_series: f32::NAN,
        by_unlisted: f32::NAN,
        by_unlisted_persistence: f32::NAN,
        by_isotope: f32::NAN,
        by_adjacent: f32::NAN,
        by_complementary: f32::NAN,
        by_sites: f32::NAN,
        by_longest_run: f32::NAN,
        by_site_fraction: f32::NAN,
    };

    /// Whether this library's rows can be measured alike: a derived decoy has
    /// its target's sequence, so it has no b/y ions of its own.
    pub(crate) fn measurable(library: &ReferenceLibrary) -> bool {
        match library.geometry().decoy_resolution().strategy {
            DecoyStrategy::Stored => true,
            DecoyStrategy::MassShift { offset: _ } => false,
        }
    }
}

/// One peptide's residue masses, modifications included.
pub(crate) struct PeptideMasses {
    pub(crate) residues: SmallVec<[f64; 32]>,
    /// Of the whole peptide, uncharged.
    pub(crate) neutral: f64,
}

impl PeptideMasses {
    /// The m/z of the intact peptide at `charge`.
    pub(crate) fn precursor_mz(&self, charge: u8) -> f64 {
        self.neutral / f64::from(charge) + PROTON_MASS
    }
}

/// The fragment charges looked for in a precursor of `charge`.
pub(crate) fn fragment_charges(charge: u8) -> std::ops::RangeInclusive<u8> {
    1..=charge.saturating_sub(1).clamp(1, 2)
}

/// Monoisotopic masses of the residues and of every modification the library
/// names. Unresolved ones stay out, and peptides carrying them go unmeasured.
pub(crate) struct ResidueMasses {
    residues: [Option<f64>; 26],
    modifications: HashMap<String, Option<f64>>,
}

impl ResidueMasses {
    pub(crate) fn of(library: &ReferenceLibrary) -> Self {
        let residues = std::array::from_fn(|i| {
            let letter = char::from(b'A' + u8::try_from(i).expect("26 letters"));
            // Ambiguity codes and the placeholder X have no mass of their own.
            if matches!(letter, 'B' | 'J' | 'X' | 'Z') {
                return None;
            }
            let residue = AminoAcid::try_from(letter).ok()?;
            let formulas = residue.formulas();
            (formulas.len() == 1).then(|| formulas[0].monoisotopic_mass().value)
        });
        let geometry = library.geometry();
        let mut modifications = HashMap::new();
        for row in geometry.rows() {
            let Some(peptide) = geometry.analyte(row).peptide.known() else {
                continue;
            };
            let Some(known) = peptide.modifications.known() else {
                continue;
            };
            for (_, modification) in known.iter() {
                let annotation = modification.annotation();
                if !modifications.contains_key(annotation) {
                    modifications.insert(annotation.to_owned(), modification_mass(annotation));
                }
            }
        }
        Self {
            residues,
            modifications,
        }
    }

    /// The masses of `query`'s peptide; `None` when one is unknown, or when they
    /// do not add up to the precursor the library lists.
    pub(crate) fn of_query(&self, query: &RefQuery<'_>) -> Option<PeptideMasses> {
        let residues = self.peptide(query.analyte().peptide.known()?)?;
        // Fragment masses come from the sequence: a library's measured precursor
        // m/z would carry its error into every y ion.
        let neutral = residues.iter().sum::<f64>() + WATER;
        let charge = f64::from(query.precursor_charge());
        let listed_neutral = (query.mono_precursor_mz() - PROTON_MASS) * charge;
        ((neutral - listed_neutral).abs() <= PRECURSOR_MASS_TOLERANCE)
            .then_some(PeptideMasses { residues, neutral })
    }

    /// Residue masses with each modification added at its site.
    fn peptide(&self, peptide: PeptideRef<'_>) -> Option<SmallVec<[f64; 32]>> {
        let mut masses = SmallVec::with_capacity(peptide.residues.len());
        for residue in peptide.residues.bytes() {
            let letter = usize::from(residue.checked_sub(b'A')?);
            masses.push((*self.residues.get(letter)?)?);
        }
        let last = masses.len().checked_sub(1)?;
        for (site, modification) in peptide.modifications.known()?.iter() {
            let at = match site {
                ModificationSite::NTerm => 0,
                ModificationSite::Residue(i) => usize::try_from(i).ok()?,
                ModificationSite::CTerm => last,
            };
            *masses.get_mut(at)? += (*self.modifications.get(modification.annotation())?)?;
        }
        Some(masses)
    }
}

fn modification_mass(annotation: &str) -> Option<f64> {
    let ((parsed, _), _) = SimpleModificationInner::pro_forma(
        annotation,
        &mut Default::default(),
        &mut Default::default(),
        ontologies(),
    )
    .ok()?;
    let modification = parsed.defined()?;
    match modification.as_ref() {
        SimpleModificationInner::Info(..) => None,
        defined => Some(defined.formula().monoisotopic_mass().value),
    }
}

fn cycle_range(first: usize, last: usize) -> TupleRange<WindowCycleIndex> {
    let at = |cycle: usize| WindowCycleIndex::new(u32::try_from(cycle).expect("u32 cycle axis"));
    TupleRange::try_new(at(first), at(last)).expect("ordered cycles")
}

/// Run-wide inputs of the b/y measurement.
pub(crate) struct ByIonRun<'a, I> {
    index: &'a I,
    masses: ResidueMasses,
    /// Of each window group, in the index's order.
    background: Vec<Ms2Background>,
    has_mobility: bool,
    peak: &'a PeakTolerance,
}

/// One ion's evidence around the apex.
#[derive(Clone, Copy, Default)]
struct IonSignal {
    mean: f64,
    /// Geometric mean of the odd and even cycles: zero unless both see it.
    persistence: f64,
}

impl IonSignal {
    fn total(self) -> f64 {
        self.mean + self.persistence
    }
}

impl<'a, I: Ms2WindowAccess> ByIonRun<'a, I> {
    /// `None` when the library is not [`ByIons::measurable`] or the run has no
    /// MS2 peaks.
    pub(crate) fn new(
        index: &'a I,
        library: &ReferenceLibrary,
        bounds: &'a QueryBounds,
    ) -> Option<Self> {
        if !ByIons::measurable(library) {
            tracing::info!("b/y ion scoring: off, the decoys are derived");
            return None;
        }
        let groups = index.ms2_window_groups();
        if groups.iter().all(|(_, group)| group.num_peaks() == 0) {
            return None;
        }
        let has_mobility = bounds.mobility().run_has_mobility();
        let cycle_count = index.ms1_cycle_mapping().len();
        let background = maybe_par::map(groups, |(_, group)| {
            Ms2Background::new(group, cycle_count, has_mobility)
        });
        Some(Self {
            index,
            masses: ResidueMasses::of(library),
            background,
            has_mobility,
            peak: bounds.peak(),
        })
    }

    /// The first window group that fragments this precursor, to visit rows that
    /// read the same peaks together.
    pub(crate) fn first_group(&self, precursor_mz: f64) -> usize {
        let groups = self.index.ms2_window_groups();
        groups
            .iter()
            .position(|(geometry, _)| {
                geometry
                    .fragmented_range()
                    .is_some_and(|(low, high)| (low..=high).contains(&precursor_mz))
            })
            .unwrap_or(groups.len())
    }

    /// `mobility` is around the observed 1/K0. Not used without a mobility axis.
    pub(crate) fn measure(
        &self,
        query: &RefQuery<'_>,
        apex: usize,
        mobility: ResolvedMobility,
    ) -> ByIons {
        let Some(PeptideMasses { residues, neutral }) = self.masses.of_query(query) else {
            return ByIons::MISSING;
        };
        let parent = query.mono_precursor_mz();
        let charge = query.precursor_charge();
        let last_cycle = self.index.ms1_cycle_mapping().len() - 1;
        assert!(apex <= last_cycle, "apex={apex} last_cycle={last_cycle}");
        // The windows and mobilities the normal extraction reads for this query.
        let quad = self.peak.isolation_ranges(isolation_mzs(parent));
        let mobility = if self.has_mobility {
            Restricted(searched_mobility(mobility.window_f16()))
        } else {
            Unrestricted
        };
        let groups = self
            .index
            .ms2_window_groups()
            .iter()
            .zip(&self.background)
            .filter_map(|((geometry, group), background)| match mobility {
                Unrestricted => quad
                    .clone()
                    .any(|mz| {
                        let mz = (f64::from(mz.start()), f64::from(mz.end()));
                        geometry.intersects(mz, (f64::MIN, f64::MAX))
                    })
                    .then_some((group, background, Unrestricted)),
                Restricted(range) => {
                    let (low, high) = isolated_mobility(geometry, quad.clone(), range)?;
                    let at = |ook0: f64| half::f16::from_f64(ook0);
                    let clipped = TupleRange::try_new(at(low), at(high)).expect("ordered bounds");
                    Some((group, background, Restricted(clipped)))
                }
            })
            .collect();
        let mut apex = ApexWindow {
            groups,
            cycles: cycle_range(
                apex.saturating_sub(APEX_RADIUS),
                (apex + APEX_RADIUS).min(last_cycle),
            ),
            apex,
            hint: CycleHint::default(),
        };
        let listed: SmallVec<[f64; 32]> = query.iter_fragments_refs().map(|(_, mz)| mz).collect();
        self.ladder(&residues, neutral, parent, charge, &listed, &mut apex)
    }

    #[allow(clippy::too_many_arguments)]
    fn ladder(
        &self,
        masses: &[f64],
        neutral: f64,
        parent: f64,
        charge: u8,
        listed: &[f64],
        apex: &mut ApexWindow<'_>,
    ) -> ByIons {
        let mut sums = Sums::default();
        let mut previous = [0.0_f64; 2];
        let (mut prefix, mut run) = (0.0, 0.0);
        for mass in &masses[..masses.len() - 1] {
            prefix += mass;
            let mut site = [0.0_f64; 2];
            let mut site_total = 0.0;
            for (s, base) in [prefix, neutral - prefix].into_iter().enumerate() {
                for z in fragment_charges(charge) {
                    let mz = base / f64::from(z) + PROTON_MASS;
                    if !FRAGMENT_MZ.contains(&mz) {
                        continue;
                    }
                    let ion = self.ion(mz, apex);
                    if ion.mean == 0.0 {
                        continue;
                    }
                    let total = ion.total();
                    sums.signal += ion.mean;
                    sums.persistence += ion.persistence;
                    sums.series[s] += total;
                    if mz > parent {
                        sums.above_precursor += total;
                    }
                    if z > 1 {
                        sums.doubly_charged += total;
                    }
                    if !listed.iter().any(|known| (known - mz).abs() < SAME_ION_MZ) {
                        sums.unlisted += total;
                        sums.unlisted_persistence += ion.persistence;
                    }
                    let isotope = self.ion(mz + C13_STEP / f64::from(z), apex);
                    sums.isotope += total * isotope.total();
                    site[s] = site[s].max(total);
                    site_total += total;
                }
                sums.adjacent += previous[s] * site[s];
            }
            sums.complementary += site[0] * site[1];
            sums.sites += site_total.min(1.0);
            run = if site_total > 0.2 { run + 1.0 } else { 0.0 };
            sums.longest_run = sums.longest_run.max(run);
            previous = site;
        }
        sums.finish(masses.len())
    }

    fn ion(&self, mz: f64, apex: &mut ApexWindow<'_>) -> IonSignal {
        let range = self.peak.ms2.mz_range_f32(mz as f32);
        let center = range.start().midpoint(range.end());
        // The window spans about three standard deviations on each side.
        let to_sigmas = 6.0 / (range.end() - range.start());
        let mut signal = [0.0_f64; 2 * APEX_RADIUS + 1];
        for (group, background, mobility) in &apex.groups {
            let local = background.around(range, *mobility);
            group.for_each_peak_near(&mut apex.hint, range, apex.cycles, *mobility, |peak| {
                if peak.intensity <= 0.0 {
                    return;
                }
                let cycle = peak.cycle_index.index();
                let slot = cycle + APEX_RADIUS - apex.apex;
                let error = f64::from((peak.mz - center) * to_sigmas);
                signal[slot] += local.evidence(cycle, peak.intensity) / (1.0 + 0.3 * error * error);
            });
        }
        let even = signal[2] + 0.5 * (signal[0] + signal[4]);
        let odd = signal[1] + signal[3];
        IonSignal {
            mean: (even + odd) * 0.25,
            persistence: (even * odd).sqrt() * 0.5,
        }
    }
}

type MobilityRange = OptionallyRestricted<TupleRange<half::f16>>;

struct ApexWindow<'a> {
    /// Each window that isolates the precursor, with the mobilities to read.
    groups: SmallVec<
        [(
            &'a IndexedPeakGroup<WindowCycleIndex>,
            &'a Ms2Background,
            MobilityRange,
        ); 4],
    >,
    cycles: TupleRange<WindowCycleIndex>,
    apex: usize,
    hint: CycleHint,
}

#[derive(Default)]
struct Sums {
    signal: f64,
    persistence: f64,
    above_precursor: f64,
    doubly_charged: f64,
    series: [f64; 2],
    unlisted: f64,
    unlisted_persistence: f64,
    isotope: f64,
    adjacent: f64,
    complementary: f64,
    sites: f64,
    longest_run: f64,
}

impl Sums {
    fn finish(self, n_residues: usize) -> ByIons {
        ByIons {
            by_signal: self.signal as f32,
            by_persistence: self.persistence as f32,
            by_above_precursor: self.above_precursor as f32,
            by_doubly_charged: self.doubly_charged as f32,
            by_b_series: self.series[0] as f32,
            by_y_series: self.series[1] as f32,
            by_unlisted: self.unlisted as f32,
            by_unlisted_persistence: self.unlisted_persistence as f32,
            by_isotope: self.isotope as f32,
            by_adjacent: self.adjacent as f32,
            by_complementary: self.complementary as f32,
            by_sites: self.sites as f32,
            by_longest_run: self.longest_run as f32,
            by_site_fraction: (self.sites / n_residues as f64) as f32,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::DecoyPolicy;
    use crate::scoring::{
        RunMeasures,
        RunPlan,
    };
    use timscentroid::geometry::QuadrupoleIsolationScheme;
    use timscentroid::indexing::IndexedPeak;
    use timscentroid::rt_mapping::{
        CycleToRTMapping,
        MS1CycleIndex,
    };
    use timscentroid::{
        IndexedTimstofPeaks,
        MobilityAxis,
    };
    use timsquery::models::capabilities::TargetCapabilities;
    use timsquery::models::{
        Row,
        TargetColumnsBuilder,
    };
    use timsquery::serde::TargetTable;
    use timsquery::{
        IonAnnot,
        Tolerance,
    };

    /// 2+ precursors, from atomic masses worked out by hand.
    const PEPTIDEK: (&str, f64) = ("PEPTIDEK", 464.734_73);
    const CARBAMIDOMETHYL: (&str, f64) = ("PEPTC[UNIMOD:4]IDEK", 544.750_06);
    const OXIDIZED: (&str, f64) = ("PEPTM[UNIMOD:35]IDEK", 538.252_43);
    /// b5 of each, which ends in the modified residue.
    const CARBAMIDOMETHYL_B5: f64 = 585.233_71;
    const OXIDIZED_B5: f64 = 572.238_47;
    /// b3 and y5 of PEPTIDEK at 1+.
    const B3: f64 = 324.155_40;
    const Y5: f64 = 605.314_08;
    const N_CYCLES: u32 = 9;
    const APEX: usize = 4;

    /// One precursor listing only y5.
    fn library(peptide: (&str, f64)) -> ReferenceLibrary {
        library_at(peptide, 2)
    }

    fn library_at(peptide: (&str, f64), charge: u8) -> ReferenceLibrary {
        library_with(peptide, charge, DecoyPolicy::Never)
    }

    fn library_with(
        (sequence, precursor_mz): (&str, f64),
        charge: u8,
        decoys: DecoyPolicy,
    ) -> ReferenceLibrary {
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        builder.push_row(Row {
            precursor_mz,
            charge,
            rt: Some(timsquery::models::RtCoordinate::seconds(1.0)),
            mobility: Some(1.0),
            frags: &[(IonAnnot::try_from("y5").unwrap(), Y5)],
            analyte: timsquery::chemistry::analyte::Analyte::from_sequence(sequence).as_input(),
            ..Default::default()
        });
        let geom = builder.seal(decoys).expect("fixture seals");
        TargetTable::Mzpaf {
            geom,
            frag_intens: Some(vec![1.0]),
        }
        .try_into()
        .unwrap()
    }

    /// Equal peaks at `mzs` in every cycle of one isolation window.
    fn index((low, high): (f64, f64), mzs: &[f64]) -> IndexedTimstofPeaks {
        let rts = || (0..N_CYCLES).map(|cycle| cycle * 1000).collect::<Vec<_>>();
        let peaks = (0..N_CYCLES)
            .flat_map(|cycle| {
                mzs.iter().map(move |&mz| IndexedPeak {
                    mz: mz as f32,
                    intensity: 100.0,
                    mobility_ook0: half::f16::ONE,
                    cycle_index: WindowCycleIndex::new(cycle),
                })
            })
            .collect();
        let (ms2, _) = IndexedPeakGroup::testing_new(peaks, CycleToRTMapping::new(rts()), 4);
        let ms1 = vec![IndexedPeak {
            mz: 500.0,
            intensity: 1.0,
            mobility_ook0: half::f16::ONE,
            cycle_index: MS1CycleIndex::new(0),
        }];
        let (ms1, _) = IndexedPeakGroup::testing_new(ms1, CycleToRTMapping::new(rts()), 4);
        let window = QuadrupoleIsolationScheme::from_xxyy([(low, high, 0.0, 2.0)].into_iter());
        IndexedTimstofPeaks::from_parts(ms1, vec![(window, ms2)])
            .with_mobility_axis(MobilityAxis::Absent)
    }

    fn bounds(index: &IndexedTimstofPeaks) -> QueryBounds {
        QueryBounds::broad(
            &Tolerance::default(),
            index.mobility_axis(),
            index.ms1_cycle_mapping(),
        )
    }

    fn measure(library: &ReferenceLibrary, mzs: &[f64]) -> ByIons {
        measure_in((400.0, 1000.0), library, mzs)
    }

    fn measure_in(window: (f64, f64), library: &ReferenceLibrary, mzs: &[f64]) -> ByIons {
        let index = index(window, mzs);
        let bounds = bounds(&index);
        let run = ByIonRun::new(&index, library, &bounds).expect("the index has MS2 peaks");
        let flat = library.geometry().flats().next().unwrap();
        let anywhere = ResolvedMobility::resolve(None, &Tolerance::default().mobility);
        run.measure(&library.item_at(flat), APEX, anywhere)
    }

    #[test]
    fn every_backbone_ion_counts_listed_or_not() {
        let measured = measure(&library(PEPTIDEK), &[B3, Y5]);
        assert!(measured.by_b_series > 0.0);
        assert_eq!(measured.by_b_series, measured.by_y_series);
        assert_eq!(
            measured.by_unlisted, measured.by_b_series,
            "only y5 is listed"
        );
        assert!(
            measured.by_complementary > 0.0,
            "b3 and y5 share a cleavage"
        );
    }

    #[test]
    fn derived_decoys_turn_the_measurement_off() {
        let library = library_with(PEPTIDEK, 2, DecoyPolicy::Force);
        let index = index((400.0, 1000.0), &[B3, Y5]);
        assert!(ByIonRun::new(&index, &library, &bounds(&index)).is_none());
        let lanes = |library: &ReferenceLibrary| {
            let plan = RunPlan::new(library, RunMeasures::default());
            let by = plan.names().iter().filter(|name| name.starts_with("by_"));
            by.count()
        };
        assert_eq!(lanes(&library), 0, "the model does not see the lanes");
        assert_eq!(lanes(&library_at(PEPTIDEK, 2)), ByIons::LINEAR_LEN);
    }

    #[test]
    fn modification_masses_come_from_their_chemistry() {
        for (case, b5) in [
            (CARBAMIDOMETHYL, CARBAMIDOMETHYL_B5),
            (OXIDIZED, OXIDIZED_B5),
        ] {
            let measured = measure(&library(case), &[b5]);
            assert!(measured.by_b_series > 0.0, "{case:?}: {measured:?}");
        }
    }

    #[test]
    fn a_measured_precursor_mz_does_not_move_the_fragments() {
        let (sequence, mz) = PEPTIDEK;
        let exact = measure(&library((sequence, mz)), &[Y5]);
        let measured = measure(&library((sequence, mz + 0.02)), &[Y5]);
        assert!(exact.by_y_series > 0.0);
        assert_eq!(measured.by_y_series, exact.by_y_series);
    }

    #[test]
    fn a_singly_charged_precursor_has_singly_charged_fragments() {
        let singly = 2.0 * PEPTIDEK.1 - PROTON_MASS;
        let measured = measure(&library_at((PEPTIDEK.0, singly), 1), &[B3, Y5]);
        assert!(measured.by_signal > 0.0);
        assert_eq!(measured.by_doubly_charged, 0.0);
    }

    #[test]
    fn a_window_without_the_lightest_isotope_is_not_read() {
        let library = library(PEPTIDEK);
        let (_, mono) = PEPTIDEK;
        let holds = |low| measure_in((low, 600.0), &library, &[Y5]).by_signal > 0.0;
        assert!(holds(mono + 0.05), "within the quadrupole tolerance");
        assert!(!holds(mono + 0.2), "the heavier isotopes only");
    }

    #[test]
    fn a_missing_measurement_reaches_the_model_as_missing() {
        let [signal, flag, rest @ ..] = ByIons::MISSING.linear_feature_array();
        assert_eq!(flag, 1.0);
        assert!(signal.is_nan() && rest.iter().all(|lane| lane.is_nan()));
    }

    #[test]
    fn a_precursor_its_sequence_cannot_explain_is_missing_not_zero() {
        let (sequence, mz) = PEPTIDEK;
        let measured = measure(&library((sequence, mz + 1.0)), &[B3]);
        assert!(measured.by_signal.is_nan());
        assert!(measured.by_site_fraction.is_nan());
    }
}
