//! Evidence for every backbone cleavage at the picked apex, including b/y ions
//! the library's fragment list leaves out.
//!
//! Measured after target/decoy competition, on the winners only: competition
//! ranks on the main score and never reads these lanes. Each ion's intensity
//! saturates against the run's typical MS2 peak, so one tall interference
//! counts about as much as one real fragment.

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
use timsquery::utils::constants::PROTON_MASS;
use timsquery::{
    PeakTolerance,
    Target,
    TupleRange,
};
use timsseek_macros::ScoreBlock;

use crate::data_sources::reference_library::{
    RefQuery,
    ReferenceLibrary,
};
use crate::traits::Ms2WindowAccess;
use crate::utils::maybe_par;

const WATER: f64 = 18.010_565;
const C13_STEP: f64 = 1.003_354_835;
/// Cycles read on each side of the apex.
const APEX_RADIUS: usize = 2;
const FRAGMENT_MZ: std::ops::Range<f64> = 200.0..1500.0;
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
    #[feat(raw, optional)]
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

/// Median intensity over every 64th cycle of every window group. `None` for a
/// run without MS2 peaks there.
fn median_ms2_intensity(index: &impl Ms2WindowAccess) -> Option<f64> {
    let all = TupleRange::try_new(0.0_f32, 10_000.0).expect("ordered bounds");
    let n_cycles = index.ms1_cycle_mapping().len();
    let sampled = maybe_par::map(index.ms2_window_groups(), |(_, group)| {
        let mut intensities = Vec::new();
        for cycle in (0..n_cycles.saturating_sub(1)).step_by(64) {
            // Two cycles: alternating windows skip every other one.
            let cycles = cycle_range(cycle, cycle + 1);
            group.for_each_peak(all, Restricted(cycles), Unrestricted, |peak| {
                intensities.push(peak.intensity);
            });
        }
        intensities
    });
    let mut intensities = sampled.concat();
    if intensities.is_empty() {
        return None;
    }
    let middle = intensities.len() / 2;
    let median = f64::from(*intensities.select_nth_unstable_by(middle, f32::total_cmp).1);
    (median.is_finite() && median > 0.0).then_some(median)
}

fn cycle_range(first: usize, last: usize) -> TupleRange<WindowCycleIndex> {
    let at = |cycle: usize| WindowCycleIndex::new(u32::try_from(cycle).expect("u32 cycle axis"));
    TupleRange::try_new(at(first), at(last)).expect("ordered cycles")
}

const BLOCK_MZ: f64 = 25.0;
const BLOCK_CYCLES: usize = 64;
const MOBILITY_LOW: f64 = 0.5;
const BLOCK_MOBILITY: f64 = 0.1;
const N_MOBILITY: usize = 14;
const N_MZ: usize = 60;
const N_INTENSITY: usize = 72;
/// Evidence saturates at a chance of 1 in 1000.
const MAX_SURPRISE: f64 = 6.907_755;

/// MS2 peak rates of one window group: per Th and cycle, how many peaks at
/// least this intense, by m/z, time and mobility block.
struct Background {
    rates: Vec<f32>,
    n_time: usize,
    n_mobility: usize,
}

/// Half-octave intensity bin.
fn intensity_bin(intensity: f32) -> usize {
    ((intensity.max(1.0).log2() * 2.0) as usize).min(N_INTENSITY - 1)
}

fn mobility_bin(ook0: f64) -> usize {
    (((ook0 - MOBILITY_LOW) / BLOCK_MOBILITY).max(0.0) as usize).min(N_MOBILITY - 1)
}

impl Background {
    fn of(group: &IndexedPeakGroup<WindowCycleIndex>, n_cycles: usize, on_axis: bool) -> Self {
        let n_time = n_cycles.div_ceil(BLOCK_CYCLES);
        let n_mobility = if on_axis { N_MOBILITY } else { 1 };
        let mut rates = vec![0.0_f32; N_MZ * n_time * n_mobility * N_INTENSITY];
        let all = TupleRange::try_new(0.0_f32, 10_000.0).expect("ordered bounds");
        group.for_each_peak(all, Unrestricted, Unrestricted, |peak| {
            let mz = (f64::from(peak.mz) / BLOCK_MZ) as usize;
            if mz >= N_MZ {
                return;
            }
            let time = peak.cycle_index.index() / BLOCK_CYCLES;
            let mobility = if on_axis {
                mobility_bin(peak.mobility_ook0.to_f64())
            } else {
                0
            };
            rates[((mz * n_time + time) * n_mobility + mobility) * N_INTENSITY
                + intensity_bin(peak.intensity)] += 1.0;
        });
        for (block, bins) in rates.chunks_exact_mut(N_INTENSITY).enumerate() {
            let time = block / n_mobility % n_time;
            let cycles = (n_cycles - time * BLOCK_CYCLES).min(BLOCK_CYCLES);
            let size = (BLOCK_MZ * cycles as f64) as f32;
            let mut above = 0.0;
            for bin in bins.iter_mut().rev() {
                above += *bin;
                *bin = above / size;
            }
        }
        Self {
            rates,
            n_time,
            n_mobility,
        }
    }

    /// Rates by intensity bin around one ion, and the share of the mobility
    /// block its window covers.
    fn at(&self, mz: f64, cycle: usize, mobility: MobilityRange) -> (&[f32], f64) {
        let mz = ((mz / BLOCK_MZ) as usize).min(N_MZ - 1);
        let (bin, share) = match mobility {
            Restricted(range) => {
                let (low, high) = (range.start().to_f64(), range.end().to_f64());
                (
                    mobility_bin(low.midpoint(high)),
                    (high - low) / BLOCK_MOBILITY,
                )
            }
            Unrestricted => (0, 1.0),
        };
        let at = ((mz * self.n_time + cycle / BLOCK_CYCLES) * self.n_mobility + bin) * N_INTENSITY;
        (&self.rates[at..at + N_INTENSITY], share)
    }
}

/// Run-wide inputs of the b/y measurement.
pub(crate) struct ByIonRun<'a, I> {
    index: &'a I,
    masses: ResidueMasses,
    background: Vec<Background>,
    on_axis: bool,
    peak: &'a PeakTolerance,
}

/// One ion's saturated signal around the apex.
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
    /// `None` when nothing can be measured fairly: a derived decoy has its
    /// target's sequence, so it has no b/y ions of its own.
    pub(crate) fn new(
        index: &'a I,
        library: &ReferenceLibrary,
        peak: &'a PeakTolerance,
    ) -> Option<Self> {
        match library.geometry().decoy_resolution().strategy {
            DecoyStrategy::Stored => {}
            DecoyStrategy::MassShift { offset: _ } => {
                tracing::info!("b/y ion scoring: off, the decoys are derived");
                return None;
            }
        }
        median_ms2_intensity(index)?;
        let started = std::time::Instant::now();
        let on_axis = index.mobility_kind().is_scoreable();
        let n_cycles = index.ms1_cycle_mapping().len();
        let background = maybe_par::map(index.ms2_window_groups(), |(_, group)| {
            Background::of(group, n_cycles, on_axis)
        });
        tracing::info!("b/y background: {:?}", started.elapsed());
        Some(Self {
            index,
            masses: ResidueMasses::of(library),
            background,
            on_axis,
            peak,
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

    /// `mobility` is the observed 1/K0, NaN without a mobility axis.
    pub(crate) fn measure(&self, query: &RefQuery<'_>, apex: usize, mobility: f32) -> ByIons {
        let Some(masses) = query
            .analyte()
            .peptide
            .known()
            .and_then(|peptide| self.masses.peptide(peptide))
        else {
            return ByIons::MISSING;
        };
        let parent = query.mono_precursor_mz();
        let charge = query.precursor_charge();
        // Fragment masses come from the sequence: a library's measured precursor
        // m/z would carry its error into every y ion.
        let neutral = masses.iter().sum::<f64>() + WATER;
        let listed_neutral = (parent - PROTON_MASS) * f64::from(charge);
        if (neutral - listed_neutral).abs() > PRECURSOR_MASS_TOLERANCE {
            return ByIons::MISSING;
        }
        let on_axis = self.on_axis && mobility.is_finite();
        let last_cycle = self.index.ms1_cycle_mapping().len() - 1;
        assert!(apex <= last_cycle, "apex={apex} last_cycle={last_cycle}");
        // The windows and mobilities the normal extraction reads for this query.
        let (low, high) = query.precursor_mz_limits();
        let quad = self.peak.quad_range_f32((low as f32, high as f32));
        let quad = (f64::from(quad.start()), f64::from(quad.end()));
        let mobility = if on_axis {
            self.peak.mobility_range_f16(mobility)
        } else {
            Unrestricted
        };
        let groups = self
            .index
            .ms2_window_groups()
            .iter()
            .zip(&self.background)
            .filter_map(|((geometry, group), background)| match mobility {
                Unrestricted => geometry
                    .intersects(quad, (f64::MIN, f64::MAX))
                    .then_some((group, background, Unrestricted)),
                Restricted(range) => {
                    let range = (range.start().to_f64(), range.end().to_f64());
                    let (low, high) = geometry.intersects_ranges(quad, range)?;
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
        self.ladder(&masses, neutral, parent, charge, &listed, &mut apex)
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
                for z in 1..=charge.saturating_sub(1).clamp(1, 2) {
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
            let (rates, share) = background.at(mz, apex.apex, *mobility);
            let size = f64::from(range.end() - range.start()) * share;
            group.for_each_peak_near(&mut apex.hint, range, apex.cycles, *mobility, |peak| {
                let slot = peak.cycle_index.index() + APEX_RADIUS - apex.apex;
                let error = f64::from((peak.mz - center) * to_sigmas);
                let expected = f64::from(rates[intensity_bin(peak.intensity)]) * size;
                let chance = -(-expected).exp_m1();
                let surprise = (-chance.max(1e-9).ln()).min(MAX_SURPRISE) / MAX_SURPRISE;
                signal[slot] += surprise / (1.0 + 0.3 * error * error);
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
            &'a Background,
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
    use timscentroid::geometry::QuadrupoleIsolationScheme;
    use timscentroid::indexing::IndexedPeak;
    use timscentroid::rt_mapping::{
        CycleToRTMapping,
        MS1CycleIndex,
    };
    use timscentroid::{
        IndexedTimstofPeaks,
        MobilityKind,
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
            mobility: 1.0,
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
            .with_mobility_kind(MobilityKind::Absent)
    }

    fn measure(library: &ReferenceLibrary, mzs: &[f64]) -> ByIons {
        measure_in((400.0, 1000.0), library, mzs)
    }

    fn measure_in(window: (f64, f64), library: &ReferenceLibrary, mzs: &[f64]) -> ByIons {
        let index = index(window, mzs);
        let peak = Tolerance::default().peak_tolerance();
        let run = ByIonRun::new(&index, library, &peak).expect("the index has MS2 peaks");
        let flat = library.geometry().flats().next().unwrap();
        run.measure(&library.item_at(flat), APEX, f32::NAN)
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
        let peak = Tolerance::default().peak_tolerance();
        assert!(ByIonRun::new(&index, &library, &peak).is_none());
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

    /// The normal extraction reads any window that isolates one of the scored
    /// precursor isotopes.
    #[test]
    fn a_window_that_isolates_only_an_isotope_is_read() {
        let library = library(PEPTIDEK);
        let above_monoisotopic = measure_in((465.0, 600.0), &library, &[Y5]);
        assert!(above_monoisotopic.by_y_series > 0.0);
        let above_the_envelope = measure_in((470.0, 600.0), &library, &[Y5]);
        assert_eq!(above_the_envelope.by_signal, 0.0);
    }

    #[test]
    fn a_missing_measurement_reaches_the_model_as_missing() {
        let lanes = ByIons::MISSING.linear_feature_array();
        assert!(lanes.iter().all(|lane| lane.is_nan()));
    }

    #[test]
    fn a_precursor_its_sequence_cannot_explain_is_missing_not_zero() {
        let (sequence, mz) = PEPTIDEK;
        let measured = measure(&library((sequence, mz + 1.0)), &[B3]);
        assert!(measured.by_signal.is_nan());
        assert!(measured.by_site_fraction.is_nan());
    }
}
