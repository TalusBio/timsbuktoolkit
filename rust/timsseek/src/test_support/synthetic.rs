//! A deterministic synthetic diaPASEF-like run and its library.
//!
//! The library is built first and sealed with the default decoy policy, so the
//! arena derives two ±CH2 `MassShift` decoys per target. Signal is then planted
//! at the m/z the scorer queries for a chosen slot (`library.item_at(flat)`),
//! which keeps the fixture independent of how decoys are derived.
//!
//! Every row falls into one of these signal kinds, so the parity captures see
//! every skip reason the scorer can reach on an eager index and a competition
//! won by a mass-shift variant:
//!
//! - `Target`: the target slot elutes, so the target should win.
//! - `MassShiftOnly`: only a mass-shift variant elutes, so it wins its group.
//! - `Both`: the target elutes strongly and a variant weakly elsewhere.
//! - `Absent`: nothing elutes; noise alone decides the scores.
//! - out-of-range rows: the precursor lies outside the fragmented range.
//! - off-curve rows: the library RT lies far outside the fitted curve.
//!
//! The random source is a local SplitMix64, not `rand`, so the fixture does not
//! move when a dependency changes its stream.

use crate::data_sources::reference_library::ReferenceLibrary;
use crate::models::DecoyPolicy;
use crate::rt_calibration::{
    CalibrationResult,
    DerivationParams,
    ErrorStats,
};
use crate::scoring::QueryBounds;
use crate::scoring::pipeline::Scorer;
use crate::{
    ExpectedIntensity,
    IonAnnot,
};
use timscentroid::IndexedTimstofPeaks;
use timscentroid::geometry::QuadrupoleIsolationScheme;
use timscentroid::indexing::{
    IndexedPeak,
    IndexedPeakGroup,
};
use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
};
use timsquery::models::capabilities::TargetCapabilities;
use timsquery::models::tolerance::{
    MobilityTolerance,
    MzTolerance,
    QuadTolerance,
    RtTolerance,
};
use timsquery::models::{
    FlatIdx,
    Row,
    RowIdx,
    TargetColumnsBuilder,
};
use timsquery::{
    Target,
    Tolerance,
    TupleRange,
};

/// MS1 cycles in the run.
pub const N_CYCLES: u32 = 240;
/// Milliseconds between MS1 frames.
const CYCLE_MS: u32 = 1_100;
/// RT of the first MS1 frame, in milliseconds.
const FIRST_FRAME_MS: u32 = 500;
/// MS2 isolation windows, `(mz_low, mz_high)`; the fragmented range is their union.
const WINDOWS: [(f64, f64); 4] = [
    (400.0, 500.0),
    (500.0, 600.0),
    (600.0, 700.0),
    (700.0, 800.0),
];
const MOBILITY_RANGE: (f64, f64) = (0.6, 1.4);
/// Library rows, out-of-range and off-curve rows included.
pub const N_ROWS: u32 = 160;
/// Rows whose precursor lies outside every isolation window.
const OUT_OF_RANGE_ROWS: [u32; 2] = [N_ROWS - 2, N_ROWS - 1];
/// Rows whose library RT lies far outside the RT curve.
const OFF_CURVE_ROWS: [u32; 2] = [N_ROWS - 4, N_ROWS - 3];
/// Rows forced to `MassShiftOnly`, so a mass-shift winner always exists.
const FORCED_MASS_SHIFT_ROWS: [u32; 2] = [3, 11];
/// Observed RT = `RT_SLOPE * library RT + RT_INTERCEPT_SECONDS` (plus noise).
const RT_SLOPE: f64 = 1.05;
const RT_INTERCEPT_SECONDS: f64 = 8.0;
/// Systematic m/z error planted on every signal peak.
const MZ_ERROR_PPM: f64 = 2.0;
/// Elution sigma, in cycles.
const ELUTION_SIGMA_CYCLES: f64 = 2.2;
/// Random noise peaks per MS2 window and cycle.
const MS2_NOISE_PER_CYCLE: u32 = 25;
/// Random noise peaks per MS1 frame.
const MS1_NOISE_PER_CYCLE: u32 = 30;
const FRAGMENT_LABELS: [&str; 6] = ["y3", "y4", "y5", "y6", "b3", "b4"];
const RESIDUES: &[u8] = b"ADEFGHILMNPQSTVWY";
const SEED: u64 = 0x5eed_0a0a_2026_1206;

const _: () = assert!(OUT_OF_RANGE_ROWS[0] > OFF_CURVE_ROWS[1]);
const _: () = assert!(FORCED_MASS_SHIFT_ROWS[1] < OFF_CURVE_ROWS[0]);

/// What elutes for one library row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SignalKind {
    Target,
    MassShiftOnly,
    Both,
    Absent,
    OutOfRange,
    OffCurve,
}

/// One planted elution: the slot whose query m/z carries signal.
#[derive(Debug, Clone, Copy)]
pub struct Planted {
    pub flat: FlatIdx,
    pub apex_cycle: f64,
    pub amplitude: f64,
}

/// The synthetic run: a scorer over an eager index, the library scored against
/// it, and what was planted.
pub struct SyntheticRun {
    pub scorer: Scorer<IndexedTimstofPeaks>,
    pub library: ReferenceLibrary,
    pub kinds: Vec<SignalKind>,
    pub planted: Vec<Planted>,
    rows: Vec<LibraryRow>,
}

/// How [`SyntheticRun::library_with`] reseals the fixture rows.
#[derive(Debug, Clone, Copy)]
pub struct LibraryOptions {
    pub decoys: DecoyPolicy,
    /// `false` drops every library RT: an RT-absent library.
    pub rt: bool,
    /// `false` puts the off-curve rows' library RT on the RT curve, so the
    /// library RT range spans only the curve.
    pub off_curve: bool,
    /// `false` relabels one fragment as an unknown ion (`?1`), which turns
    /// fragment-isotope scores off library-wide.
    pub fragment_isotopes: bool,
    /// `true` zeroes the predicted fragment intensities of row 0, a strongly
    /// eluting target: it still extracts, but its apex profile is zero, so
    /// main scoring rejects it at the apex stage.
    pub zero_predictions: bool,
}

impl LibraryOptions {
    /// What [`SyntheticRun::build`] seals with.
    pub const DEFAULT: Self = Self {
        decoys: DecoyPolicy::IfMissing,
        rt: true,
        off_curve: true,
        fragment_isotopes: true,
        zero_predictions: false,
    };
}

impl SyntheticRun {
    /// The fixture every parity capture and kernel bench runs on.
    ///
    /// # Panics
    ///
    /// Panics if the fixture library does not seal; that is a fixture bug.
    #[must_use]
    pub fn build() -> Self {
        let mut rng = SplitMix64(SEED);
        let rows = library_rows(&mut rng);
        let library = seal_library(&rows, LibraryOptions::DEFAULT);
        let geom = library.geometry();
        assert_eq!(
            geom.variants_per_row(),
            3,
            "two mass-shift decoys per target"
        );
        let kinds: Vec<SignalKind> = rows.iter().map(|row| row.kind).collect();
        let mut planted = Vec::with_capacity(rows.len() * 2);
        for (row_idx, row) in geom.rows().zip(&rows) {
            plant_row(&mut rng, &library, row_idx, row, &mut planted);
        }
        let mut elutions: Vec<Elution> = planted.iter().copied().map(Elution::full).collect();
        for (row_idx, row) in geom.rows().zip(&rows) {
            plant_chance_matches(&mut rng, &library, row_idx, row, &mut elutions);
        }
        let index = build_index(&mut rng, &library, &elutions);
        let scorer = Scorer {
            index,
            fragmented_range: TupleRange::try_new(WINDOWS[0].0, WINDOWS[3].1)
                .expect("windows span a valid range"),
            scoring: crate::scoring::params::ScoringParams::default(),
        };
        Self {
            scorer,
            library,
            kinds,
            planted,
            rows,
        }
    }

    /// The fixture rows sealed again under `options`, for captures that need
    /// another library shape over the same run (raw scoring, schemas).
    #[must_use]
    pub fn library_with(&self, options: LibraryOptions) -> ReferenceLibrary {
        seal_library(&self.rows, options)
    }

    /// A calibration fitted on the planted target elutions, with residuals
    /// matching the planted errors: the calibrated path without running Phase 1.
    ///
    /// # Panics
    ///
    /// Panics if the RT grid does not fit; that is a fixture bug.
    #[must_use]
    pub fn truth_calibration(&self) -> CalibrationResult {
        let geom = self.library.geometry();
        let points: Vec<(f64, f64)> = self
            .planted
            .iter()
            .filter(|planted| geom.is_target(planted.flat))
            .filter_map(|planted| {
                let library_rt = self.library.item_at(planted.flat).library_rt()?;
                Some((
                    f64::from(library_rt.0),
                    cycle_rt_seconds(planted.apex_cycle),
                ))
            })
            .collect();
        assert!(points.len() >= 32, "points={}", points.len());
        let mut state = calibrt::CalibrationState::deferred(100, 30).expect("valid grid geometry");
        state
            .refit(100, points.iter().copied())
            .expect("planted RT points fit a curve");
        let mut rng = SplitMix64(SEED ^ 0xca1b);
        let mz_ppm: Vec<f32> = (0..64)
            .map(|_| (MZ_ERROR_PPM + rng.normal() * 0.5) as f32)
            .collect();
        let mobility_pct: Vec<f32> = (0..64).map(|_| (0.4 + rng.normal() * 0.3) as f32).collect();
        let rt_seconds: Vec<f32> = (0..64).map(|_| (rng.normal() * 1.5) as f32).collect();
        CalibrationResult::from_measurements(
            state,
            &broad_tolerance(),
            self.scorer.index.ms1_cycle_mapping(),
            [&mz_ppm, &mz_ppm],
            ErrorStats::from_slice(&mobility_pct),
            ErrorStats::from_slice(&rt_seconds),
            DerivationParams::default(),
        )
        .with_rt_axis(geom.rt_axis())
        .with_poisson_gain(Some(4.0))
    }

    /// Calibrant-search and raw-search bounds: [`broad_tolerance`] over the
    /// whole run.
    #[must_use]
    pub fn broad_bounds(&self) -> QueryBounds {
        QueryBounds::broad(&broad_tolerance(), self.scorer.index.ms1_cycle_mapping())
    }
}

/// The broad tolerance of `timsseek_cli/assets/default_config.toml`.
#[must_use]
pub fn broad_tolerance() -> Tolerance {
    Tolerance {
        ms1: MzTolerance::Ppm((15.0, 15.0)),
        ms2: MzTolerance::Ppm((15.0, 15.0)),
        rt: RtTolerance::Unrestricted,
        mobility: MobilityTolerance::Unrestricted,
        quad: QuadTolerance::Absolute((0.1, 0.1)),
    }
}

fn cycle_rt_ms(cycle: u32) -> u32 {
    FIRST_FRAME_MS + cycle * CYCLE_MS
}

fn cycle_rt_seconds(cycle: f64) -> f64 {
    (f64::from(FIRST_FRAME_MS) + cycle * f64::from(CYCLE_MS)) / 1000.0
}

struct LibraryRow {
    sequence: String,
    charge: u8,
    precursor_mz: f64,
    library_rt_seconds: f32,
    mobility: f32,
    fragments: Vec<(IonAnnot, f64)>,
    intensities: Vec<f32>,
    kind: SignalKind,
    apex_cycle: f64,
}

fn library_rows(rng: &mut SplitMix64) -> Vec<LibraryRow> {
    let mut sequences = std::collections::HashSet::with_capacity(N_ROWS as usize);
    let mut rows = Vec::with_capacity(N_ROWS as usize);
    for row in 0..N_ROWS {
        let sequence = loop {
            let candidate = random_sequence(rng);
            if sequences.insert(candidate.clone()) {
                break candidate;
            }
        };
        let kind = row_kind(rng, row);
        let charge = if rng.uniform() < 0.8 { 2 } else { 3 };
        let precursor_mz = match kind {
            SignalKind::OutOfRange if row == OUT_OF_RANGE_ROWS[0] => 380.0,
            SignalKind::OutOfRange => 830.0,
            _ => rng.range(410.0, 790.0),
        };
        let apex_cycle = rng.range(14.0, f64::from(N_CYCLES) - 14.0);
        let library_rt_seconds = match kind {
            SignalKind::OffCurve if row == OFF_CURVE_ROWS[0] => -400.0,
            SignalKind::OffCurve => 2_000.0,
            _ => {
                (cycle_rt_seconds(apex_cycle) - RT_INTERCEPT_SECONDS) / RT_SLOPE
                    + rng.normal() * 0.8
            }
        };
        let mut fragments = Vec::with_capacity(FRAGMENT_LABELS.len());
        let mut intensities = Vec::with_capacity(FRAGMENT_LABELS.len());
        for label in FRAGMENT_LABELS {
            let annotation = IonAnnot::try_from(label).expect("fixture labels parse");
            fragments.push((annotation, rng.range(250.0, 1_250.0)));
            intensities.push(rng.range(0.1, 1.0) as f32);
        }
        // The base peak is 1.0, as a predicted library normalizes it.
        let max = intensities.iter().copied().fold(0.0f32, f32::max);
        for intensity in &mut intensities {
            *intensity /= max;
        }
        rows.push(LibraryRow {
            sequence,
            charge,
            precursor_mz,
            library_rt_seconds: library_rt_seconds as f32,
            mobility: rng.range(0.75, 1.25) as f32,
            fragments,
            intensities,
            kind,
            apex_cycle,
        });
    }
    rows
}

fn row_kind(rng: &mut SplitMix64, row: u32) -> SignalKind {
    let draw = rng.uniform();
    if OUT_OF_RANGE_ROWS.contains(&row) {
        return SignalKind::OutOfRange;
    }
    if OFF_CURVE_ROWS.contains(&row) {
        return SignalKind::OffCurve;
    }
    if FORCED_MASS_SHIFT_ROWS.contains(&row) {
        return SignalKind::MassShiftOnly;
    }
    match draw {
        draw if draw < 0.66 => SignalKind::Target,
        draw if draw < 0.68 => SignalKind::MassShiftOnly,
        draw if draw < 0.74 => SignalKind::Both,
        _ => SignalKind::Absent,
    }
}

fn random_sequence(rng: &mut SplitMix64) -> String {
    let len = 8 + rng.below(6);
    let mut sequence = String::with_capacity(len as usize + 1);
    for _ in 0..len {
        let residue = RESIDUES[rng.below(RESIDUES.len() as u32) as usize];
        sequence.push(char::from(residue));
    }
    sequence.push(if rng.uniform() < 0.5 { 'K' } else { 'R' });
    sequence
}

fn seal_library(rows: &[LibraryRow], options: LibraryOptions) -> ReferenceLibrary {
    let unknown = IonAnnot::try_from("?1").expect("unknown-ion label parses");
    let mut builder = TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
    for (index, row) in rows.iter().enumerate() {
        let analyte = timsquery::chemistry::analyte::Analyte::from_sequence(&row.sequence);
        let mut fragments = row.fragments.clone();
        if index == 0 && !options.fragment_isotopes {
            fragments[0].0 = unknown;
        }
        builder.push_row(Row {
            precursor_mz: row.precursor_mz,
            charge: row.charge,
            rt: options.rt.then(|| {
                timsquery::models::RtCoordinate::seconds(library_rt_seconds(row, options))
            }),
            mobility: row.mobility,
            frags: &fragments,
            analyte: analyte.as_input(),
            ..Default::default()
        });
    }
    let geom = builder.seal(options.decoys).expect("fixture rows seal");
    let frag_intens = rows
        .iter()
        .enumerate()
        .flat_map(|(index, row)| {
            let zeroed = index == 0 && options.zero_predictions;
            row.intensities
                .iter()
                .map(move |&intensity| if zeroed { 0.0 } else { intensity })
        })
        .collect();
    ReferenceLibrary::from_sealed_arena(timsquery::serde::TargetTable::Mzpaf {
        geom,
        frag_intens: Some(frag_intens),
    })
    .expect("fixture is a valid reference library")
}

fn plant_row(
    rng: &mut SplitMix64,
    library: &ReferenceLibrary,
    row_idx: RowIdx,
    row: &LibraryRow,
    planted: &mut Vec<Planted>,
) {
    let geom = library.geometry();
    let amplitude = (300.0f64.ln() + rng.uniform() * (100.0f64.ln())).exp();
    let variant = 1 + u8::from(rng.uniform() < 0.5);
    let target = Planted {
        flat: geom.flat_for(row_idx, 0),
        apex_cycle: row.apex_cycle,
        amplitude,
    };
    let shifted = Planted {
        flat: geom.flat_for(row_idx, variant),
        apex_cycle: row.apex_cycle,
        amplitude,
    };
    match row.kind {
        SignalKind::Target => planted.push(target),
        // Weak, so a mass-shift winner does not crowd the top of the q-value
        // ranking, where the fixture wants clean target identifications.
        SignalKind::MassShiftOnly => planted.push(Planted {
            amplitude: amplitude.min(800.0),
            ..shifted
        }),
        SignalKind::Both => {
            planted.push(target);
            let offset = if row.apex_cycle < f64::from(N_CYCLES) / 2.0 {
                25.0
            } else {
                -25.0
            };
            planted.push(Planted {
                apex_cycle: row.apex_cycle + offset,
                amplitude: amplitude * 0.3,
                ..shifted
            });
        }
        SignalKind::Absent | SignalKind::OutOfRange | SignalKind::OffCurve => {}
    }
}

/// Chance matches per slot: short low bumps on a few of the slot's own
/// fragments at random cycles, so decoys and absent targets score from noise
/// instead of finding no signal at all.
const CHANCE_BUMPS_PER_SLOT: u32 = 3;
const ALL_FRAGMENTS: u8 = (1 << FRAGMENT_LABELS.len()) - 1;
const _: () = assert!(FRAGMENT_LABELS.len() < 8);

/// Signal planted in the index: a full elution, or a chance match on some of a
/// slot's fragments.
#[derive(Debug, Clone, Copy)]
struct Elution {
    planted: Planted,
    /// Bit `i` set: fragment `i` (library order) carries signal.
    fragment_mask: u8,
    with_precursor: bool,
    sigma_cycles: f64,
}

impl Elution {
    fn full(planted: Planted) -> Self {
        Self {
            planted,
            fragment_mask: ALL_FRAGMENTS,
            with_precursor: true,
            sigma_cycles: ELUTION_SIGMA_CYCLES,
        }
    }
}

fn plant_chance_matches(
    rng: &mut SplitMix64,
    library: &ReferenceLibrary,
    row_idx: RowIdx,
    row: &LibraryRow,
    elutions: &mut Vec<Elution>,
) {
    if row.kind == SignalKind::OutOfRange {
        return;
    }
    let geom = library.geometry();
    for variant in 0..3u8 {
        if rng.uniform() < 0.1 {
            continue;
        }
        for _ in 0..CHANCE_BUMPS_PER_SLOT {
            let mut fragment_mask = 0u8;
            for _ in 0..1 + rng.below(3) {
                fragment_mask |= 1 << rng.below(FRAGMENT_LABELS.len() as u32);
            }
            elutions.push(Elution {
                planted: Planted {
                    flat: geom.flat_for(row_idx, variant),
                    apex_cycle: rng.range(0.0, f64::from(N_CYCLES)),
                    amplitude: (30.0f64.ln() + rng.uniform() * 20.0f64.ln()).exp(),
                },
                fragment_mask,
                with_precursor: rng.uniform() < 0.3,
                sigma_cycles: 1.2,
            });
        }
    }
}

fn window_of(mz: f64) -> Option<usize> {
    WINDOWS
        .iter()
        .position(|&(low, high)| mz >= low && mz < high)
}

fn build_index(
    rng: &mut SplitMix64,
    library: &ReferenceLibrary,
    elutions: &[Elution],
) -> IndexedTimstofPeaks {
    let peaks_per_elution = 13 * (FRAGMENT_LABELS.len() + 3);
    let planted = elutions;
    let mut ms1: Vec<IndexedPeak<MS1CycleIndex>> = Vec::with_capacity(
        planted.len() * peaks_per_elution + (N_CYCLES * MS1_NOISE_PER_CYCLE) as usize,
    );
    let mut ms2: Vec<Vec<IndexedPeak<WindowCycleIndex>>> = WINDOWS
        .iter()
        .map(|_| {
            Vec::with_capacity(
                planted.len() * peaks_per_elution + (N_CYCLES * MS2_NOISE_PER_CYCLE) as usize,
            )
        })
        .collect();
    for elution in elutions {
        let query = library.item_at(elution.planted.flat);
        let window = window_of(query.mono_precursor_mz()).expect("planted rows are in range");
        let mobility = f64::from(query.mobility_ook0()) * 1.004;
        let fragments: Vec<(f64, f32)> = query
            .iter_fragments_refs()
            .map(|(_, mz)| mz)
            .zip(
                query
                    .iter_expected_fragments()
                    .map(|(_, intensity)| intensity),
            )
            .collect();
        let precursors: Vec<(f64, f32)> = query
            .iter_precursors()
            .map(|(_, mz)| mz)
            .zip(
                query
                    .expected_precursor_envelope()
                    .iter()
                    .map(|&(_, intensity)| intensity * 0.5),
            )
            .collect();
        for cycle in 0..N_CYCLES {
            let z = (f64::from(cycle) - elution.planted.apex_cycle) / elution.sigma_cycles;
            let shape = (-0.5 * z * z).exp();
            if shape < 0.02 {
                continue;
            }
            for (fragment, &(mz, rel)) in fragments.iter().enumerate() {
                if elution.fragment_mask & (1 << fragment) == 0 {
                    continue;
                }
                let cycle_index = WindowCycleIndex::new(cycle);
                let peak = signal_peak(
                    rng,
                    mz,
                    f64::from(rel),
                    shape,
                    &elution.planted,
                    mobility,
                    cycle_index,
                );
                ms2[window].extend(peak);
            }
            for &(mz, rel) in precursors.iter().filter(|_| elution.with_precursor) {
                let cycle_index = MS1CycleIndex::new(cycle);
                let peak = signal_peak(
                    rng,
                    mz,
                    f64::from(rel),
                    shape,
                    &elution.planted,
                    mobility,
                    cycle_index,
                );
                ms1.extend(peak);
            }
        }
    }
    for cycle in 0..N_CYCLES {
        for peaks in &mut ms2 {
            for _ in 0..MS2_NOISE_PER_CYCLE {
                peaks.push(noise_peak(
                    rng,
                    (150.0, 1_500.0),
                    WindowCycleIndex::new(cycle),
                ));
            }
        }
        for _ in 0..MS1_NOISE_PER_CYCLE {
            ms1.push(noise_peak(rng, (400.0, 900.0), MS1CycleIndex::new(cycle)));
        }
    }
    let ms1_rt: Vec<u32> = (0..N_CYCLES).map(cycle_rt_ms).collect();
    let (ms1, _) = IndexedPeakGroup::testing_new(ms1, CycleToRTMapping::new(ms1_rt), 64);
    let groups = WINDOWS
        .iter()
        .zip(ms2)
        .enumerate()
        .map(|(window, (&(low, high), peaks))| {
            let offset_ms = 100 * (u32::try_from(window).expect("4 windows") + 1);
            let rt: Vec<u32> = (0..N_CYCLES).map(|c| cycle_rt_ms(c) + offset_ms).collect();
            let (group, _) = IndexedPeakGroup::testing_new(peaks, CycleToRTMapping::new(rt), 64);
            let scheme = QuadrupoleIsolationScheme::from_xxyy(
                [(low, high, MOBILITY_RANGE.0, MOBILITY_RANGE.1)].into_iter(),
            );
            (scheme, group)
        })
        .collect();
    IndexedTimstofPeaks::from_parts(ms1, groups)
}

fn signal_peak<T: timscentroid::rt_mapping::RTIndex>(
    rng: &mut SplitMix64,
    mz: f64,
    relative: f64,
    shape: f64,
    elution: &Planted,
    mobility: f64,
    cycle_index: T,
) -> Option<IndexedPeak<T>> {
    let intensity = elution.amplitude * relative * shape * (1.0 + 0.1 * rng.normal());
    if intensity < 1.0 {
        return None;
    }
    let ppm = MZ_ERROR_PPM + rng.normal() * 1.5;
    Some(IndexedPeak {
        mz: (mz * (1.0 + ppm * 1e-6)) as f32,
        intensity: intensity as f32,
        mobility_ook0: half::f16::from_f64(mobility + rng.normal() * 0.003),
        cycle_index,
    })
}

fn noise_peak<T: timscentroid::rt_mapping::RTIndex>(
    rng: &mut SplitMix64,
    mz_range: (f64, f64),
    cycle_index: T,
) -> IndexedPeak<T> {
    IndexedPeak {
        mz: rng.range(mz_range.0, mz_range.1) as f32,
        intensity: (5.0f64.ln() + rng.uniform() * 40.0f64.ln()).exp() as f32,
        mobility_ook0: half::f16::from_f64(rng.range(MOBILITY_RANGE.0, MOBILITY_RANGE.1)),
        cycle_index,
    }
}

/// SplitMix64: a fixed, dependency-free stream.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform in `[0, 1)`, from the top 53 bits.
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, low: f64, high: f64) -> f64 {
        assert!(low < high, "low={low} high={high}");
        low + self.uniform() * (high - low)
    }

    fn below(&mut self, bound: u32) -> u32 {
        assert!(bound > 0);
        (self.next() % u64::from(bound)) as u32
    }

    /// Standard normal by Box-Muller; one draw per call keeps the stream simple.
    fn normal(&mut self) -> f64 {
        let u1 = self.uniform().max(f64::MIN_POSITIVE);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

/// A row's library RT under `options`: off-curve rows move onto the curve
/// when `options.off_curve` is `false`.
fn library_rt_seconds(row: &LibraryRow, options: LibraryOptions) -> f32 {
    if options.off_curve || row.kind != SignalKind::OffCurve {
        return row.library_rt_seconds;
    }
    ((cycle_rt_seconds(row.apex_cycle) - RT_INTERCEPT_SECONDS) / RT_SLOPE) as f32
}
