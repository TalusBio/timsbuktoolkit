//! Fragment transmission along a fine, regularly sampled quadrupole sweep.
//! Use the actual window centers, even when index order differs from m/z order.
//! The central nine windows supply both the apex and the joint elution grid.

mod grid;

use crate::data_sources::reference_library::MAX_FRAGMENTS;
use crate::traits::Ms2WindowAccess;
use timscentroid::geometry::{
    QuadrupoleIsolationScheme,
    RingShape,
};
use timscentroid::rt_mapping::{
    RTIndex,
    WindowCycleIndex,
};
use timsquery::TupleRange;
use timsquery::models::indexed_data::WindowProfile;
use timsseek_macros::ScoreBlock;

// In precursor m/z. On the 0.3404 grid the profile has ten bins per side.
const HALF_SPAN: f64 = 3.4;
const MAX_STEP: f64 = 0.35;
const ALIGNMENT_SIGMA: f64 = 0.35;
const CENTRAL_RADIUS: f64 = 1.35;
const MAX_RADIUS: usize = 32;
const MAX_BINS: usize = 2 * MAX_RADIUS + 1;
const EDGE_BINS: usize = 2;

#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct Transmission {
    #[feat(raw, isna)]
    pub quad_error: f32,
    #[feat(raw, optional)]
    pub quad_signed: f32,
    #[feat(raw, optional)]
    pub quad_spread: f32,
    #[feat(raw, optional)]
    pub quad_local: f32,
    #[feat(raw, optional)]
    pub quad_compact: f32,
    #[feat(raw, optional)]
    pub quad_spectrum: f32,
    #[feat(raw, optional)]
    pub grid_agreement: f32,
    #[feat(raw, optional)]
    pub grid_alignment: f32,
    #[feat(raw, optional)]
    pub grid_concentration: f32,
    #[feat(raw, optional)]
    pub grid_spectrum: f32,
}

impl Transmission {
    pub(crate) const MISSING: Self = Self {
        quad_error: f32::NAN,
        quad_signed: f32::NAN,
        quad_spread: f32::NAN,
        quad_local: f32::NAN,
        quad_compact: f32::NAN,
        quad_spectrum: f32::NAN,
        grid_agreement: f32::NAN,
        grid_alignment: f32::NAN,
        grid_concentration: f32::NAN,
        grid_spectrum: f32::NAN,
    };
}

#[derive(Debug)]
pub(crate) struct Sweep {
    /// Actual center and index group in increasing center order, once per run.
    windows: Box<[(f64, usize)]>,
    first: f64,
    step: f64,
    radius: usize,
}

impl Sweep {
    pub(crate) fn detect(index: &impl Ms2WindowAccess) -> Option<Self> {
        let groups = index.ms2_window_groups();
        if groups.len() < 2 {
            return None;
        }
        let mut mobility_span = None;
        let mut windows = Vec::with_capacity(groups.len());
        for (group, (geometry, _)) in groups.iter().enumerate() {
            let [RingShape::Aabb { mz, im }] = geometry.shapes() else {
                return None;
            };
            // Windows that split the mobility range are not steps of one sweep.
            if *mobility_span.get_or_insert(*im) != *im {
                return None;
            }
            windows.push((mz.0.midpoint(mz.1), mz.1 - mz.0, group));
        }
        windows.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let sweep = Self::from_sorted(&windows)?;
        // A sweep can stop short at either end. Require a contiguous scan on
        // every cycle and at least one full profile common to all cycles.
        // Alternating windows on a staggered grid fail the contiguity check.
        let cycles = index.ms1_cycle_mapping().len();
        if cycles == 0 {
            return None;
        }
        let mut common = 0..windows.len();
        for cycle in 0..cycles {
            let cycle = WindowCycleIndex::new(cycle as u32);
            let mut acquired = windows
                .iter()
                .enumerate()
                .filter_map(|(i, &(_, _, group))| groups[group].1.has_frame(cycle).then_some(i));
            let start = acquired.next()?;
            let mut end = start + 1;
            for i in acquired {
                if i != end {
                    return None;
                }
                end += 1;
            }
            common.start = common.start.max(start);
            common.end = common.end.min(end);
            if common.len() < 2 * sweep.radius + 1 {
                return None;
            }
        }
        tracing::info!(
            cycles,
            windows = windows.len(),
            common_windows = common.len(),
            step_mz = sweep.step,
            radius = sweep.radius,
            "Quadrupole transmission scoring enabled"
        );
        Some(sweep)
    }

    fn nearest_position(&self, precursor: f64) -> isize {
        ((precursor - self.first) / self.step).round() as isize
    }

    fn from_sorted(windows: &[(f64, f64, usize)]) -> Option<Self> {
        let first = windows.first()?.0;
        let step = (windows.last()?.0 - first) / (windows.len() - 1) as f64;
        if !(step > 0.0 && step <= MAX_STEP) {
            return None;
        }
        let radius = (HALF_SPAN / step).round() as usize;
        if radius > MAX_RADIUS || windows.len() < 2 * radius + 1 {
            return None;
        }
        // Allow small rounding errors in mzML boundaries, never a missing
        // or doubled step, a gap or a set of broad overlapping rectangles.
        for (i, &(center, width, _)) in windows.iter().enumerate() {
            if (center - first - i as f64 * step).abs() > 0.01 || (width - step).abs() > 0.01 {
                return None;
            }
        }
        Some(Self {
            windows: windows.iter().map(|&(mz, _, id)| (mz, id)).collect(),
            first,
            step,
            radius,
        })
    }
}

/// One reusable matrix per worker. Rows correspond to acquired window
/// centers and columns follow fragment order. An unacquired edge bin is
/// absent from the background estimate.
pub(crate) struct Profile {
    values: Vec<f64>,
    offsets: [Option<f64>; MAX_BINS],
    first: f64,
    step: f64,
    bins: usize,
    ions: usize,
    precursor: f64,
}

impl Profile {
    pub(crate) fn new() -> Self {
        Self {
            values: Vec::with_capacity(MAX_BINS * MAX_FRAGMENTS),
            offsets: [None; MAX_BINS],
            first: 0.0,
            step: 0.0,
            bins: 0,
            ions: 0,
            precursor: 0.0,
        }
    }

    pub(crate) fn reset(&mut self, sweep: &Sweep, precursor: f64, ions: usize) {
        assert!((1..=MAX_FRAGMENTS).contains(&ions));
        self.ions = ions;
        self.bins = 2 * sweep.radius + 1;
        self.step = sweep.step;
        self.precursor = precursor;
        let middle = sweep.nearest_position(precursor) as f64;
        self.first = sweep.first + (middle - sweep.radius as f64) * sweep.step;
        self.offsets[..self.bins].fill(None);
        self.values.resize(self.bins * ions, 0.0);
        self.values.fill(0.0);
    }

    fn measure(&self, predictions: impl Iterator<Item = f32>) -> Transmission {
        let mut weights = 0.0;
        let mut total = 0.0;
        let mut area_sum = 0.0;
        let mut location = 0.0;
        let mut second = 0.0;
        let mut local = 0.0;
        let mut compact = 0.0;
        let mut predicted = 0.0;
        let mut count = 0;
        for (i, p) in predictions.enumerate() {
            count += 1;
            assert!(i < self.ions);
            if !p.is_finite() || p <= 0.0 {
                continue;
            }
            let p = f64::from(p);
            predicted += p;
            let intensity = |bin: usize| self.values[bin * self.ions + i];
            let mut background = 0.0;
            let mut edges = 0;
            for bin in (0..EDGE_BINS).chain(self.bins - EDGE_BINS..self.bins) {
                if self.offsets[bin].is_some() {
                    background += intensity(bin);
                    edges += 1;
                }
            }
            if edges == 0 {
                return Transmission::MISSING;
            }
            let floor = background / f64::from(edges);
            let mut area = 0.0;
            let mut moment = 0.0;
            for (bin, offset) in self.offsets[..self.bins].iter().enumerate() {
                let Some(delta) = offset else { continue };
                let raw = intensity(bin);
                total += raw;
                let net = (raw - floor).max(0.0);
                area += net;
                moment += net * delta;
                if delta.abs() < CENTRAL_RADIUS {
                    compact += net;
                }
            }
            if area > 0.0 {
                let delta = moment / area;
                let weight = (area * p).sqrt();
                weights += weight;
                area_sum += area;
                location += weight * delta;
                second += weight * delta * delta;
                local += p * (-0.5 * (delta / ALIGNMENT_SIGMA).powi(2)).exp();
            }
        }
        assert_eq!(count, self.ions);
        if weights == 0.0 {
            return Transmission::MISSING;
        }
        let mean = location / weights;
        Transmission {
            quad_error: mean.abs() as f32,
            quad_signed: mean as f32,
            quad_spread: (second / weights - mean * mean).max(0.0).sqrt() as f32,
            quad_local: (local / predicted) as f32,
            quad_compact: (compact / total) as f32,
            quad_spectrum: (weights / (area_sum * predicted).sqrt()) as f32,
            ..Transmission::MISSING
        }
    }
}

impl WindowProfile for Profile {
    fn quadrupole_mz_range(&self) -> TupleRange<f32> {
        assert!(self.bins > 0, "reset the profile before querying");
        let last = self.first + (self.bins - 1) as f64 * self.step;
        TupleRange::try_new(self.first as f32, last as f32).expect("positive sweep step")
    }

    fn fragment_sums(&mut self, geometry: &QuadrupoleIsolationScheme) -> Option<&mut [f64]> {
        let bin = self.record_window(geometry)?;
        // The grid pass supplies these apex values, even when an edge of
        // the sweep was acquired only in neighboring cycles.
        if bin.abs_diff(self.bins / 2) <= grid::HALF_WIDTH {
            return None;
        }
        Some(self.row(bin))
    }
}

impl Profile {
    fn row(&mut self, bin: usize) -> &mut [f64] {
        &mut self.values[bin * self.ions..(bin + 1) * self.ions]
    }

    fn record_window(&mut self, geometry: &QuadrupoleIsolationScheme) -> Option<usize> {
        let (lo, hi) = geometry
            .fragmented_range()
            .expect("validated sweep geometry");
        let center = lo.midpoint(hi);
        let k = ((center - self.first) / self.step).round();
        if !(0.0..self.bins as f64).contains(&k) {
            return None;
        }
        let k = k as usize;
        assert!(self.offsets[k].is_none());
        self.offsets[k] = Some(center - self.precursor);
        Some(k)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn windows(step: f64) -> Vec<(f64, f64, usize)> {
        (-10..=10)
            .enumerate()
            .map(|(group, i)| (500.0 + f64::from(i) * step, step, group))
            .collect()
    }

    fn bin(i: i32) -> QuadrupoleIsolationScheme {
        let center = 500.0 + f64::from(i) * 0.34;
        QuadrupoleIsolationScheme::from_xxyy([(center - 0.17, center + 0.17, 0.0, 2.0)].into_iter())
    }

    pub(super) fn two_cycles(second: impl Fn(i32) -> bool) -> timscentroid::IndexedTimstofPeaks {
        use timscentroid::indexing::{
            IndexedPeak,
            IndexedPeakGroup,
        };
        use timscentroid::rt_mapping::{
            CycleToRTMapping,
            MS1CycleIndex,
        };

        fn group<T: RTIndex>() -> IndexedPeakGroup<T> {
            let peak = IndexedPeak {
                mz: 300.0,
                intensity: 1.0,
                mobility_ook0: half::f16::ONE,
                cycle_index: T::new(0),
            };
            IndexedPeakGroup::testing_new(vec![peak], CycleToRTMapping::new(vec![0, 1000]), 4).0
        }
        // Acquisition order need not match the order of the index.
        let groups = (-11..=11)
            .rev()
            .map(|i| (bin(i), group().with_frame_presence(vec![true, second(i)])))
            .collect();
        timscentroid::IndexedTimstofPeaks::from_parts(group::<MS1CycleIndex>(), groups)
            .with_mobility_axis(timscentroid::MobilityAxis::Absent)
    }

    #[test]
    fn sweep_allows_clipped_ends_but_rejects_interior_gaps() {
        assert!(Sweep::detect(&two_cycles(|_| true)).is_some());
        assert!(Sweep::detect(&two_cycles(|i| i < 11)).is_some());
        assert!(Sweep::detect(&two_cycles(|i| i.abs() <= 10)).is_some());
        assert!(Sweep::detect(&two_cycles(|i| i != 0)).is_none());
        assert!(Sweep::detect(&two_cycles(|i| i % 2 == 0)).is_none());
        assert!(Sweep::detect(&two_cycles(|i| i.abs() < 10)).is_none());
        assert!(Sweep::detect(&two_cycles(|_| false)).is_none());
    }

    #[test]
    fn gate_requires_resolved_contiguous_sweep() {
        assert!(Sweep::from_sorted(&windows(2.0)).is_none());
        let mut input = windows(0.34);
        assert_eq!(Sweep::from_sorted(&input).unwrap().radius, 10);
        input[5].1 = 1.0;
        assert!(Sweep::from_sorted(&input).is_none());
        let mut gap = windows(0.34);
        gap[4].0 += 0.15;
        assert!(Sweep::from_sorted(&gap).is_none());
    }

    #[test]
    fn apex_query_records_all_positions_but_only_collects_flanks() {
        let sweep = Sweep::from_sorted(&windows(0.34)).unwrap();
        let mut profile = Profile::new();
        profile.reset(&sweep, 500., 2);
        for i in -10_i32..=10 {
            let sums = profile.fragment_sums(&bin(i));
            assert_eq!(sums.is_some(), i.abs() > 4);
            if let Some(row) = sums {
                row[1] += 3.;
            }
        }
        assert!(profile.offsets[..21].iter().all(Option::is_some));
        assert_eq!(profile.row(5), &[0., 3.]);
        assert_eq!(profile.row(6), &[0., 0.]);
        profile.reset(&sweep, 500., 2);
        assert!(profile.offsets[..21].iter().all(Option::is_none));
        assert_eq!(profile.row(5), &[0., 0.]);
    }

    #[test]
    fn profile_range_follows_the_nearest_window_center_on_reset() {
        let sweep = Sweep::from_sorted(&windows(0.34)).unwrap();
        let mut profile = Profile::new();
        profile.reset(&sweep, 500.1, 1);
        assert_eq!(
            profile.quadrupole_mz_range(),
            TupleRange::try_new(496.6, 503.4).unwrap()
        );
        profile.reset(&sweep, 500.3, 1);
        assert_eq!(
            profile.quadrupole_mz_range(),
            TupleRange::try_new(496.94, 503.74).unwrap()
        );
    }

    #[test]
    fn reversed_window_order_preserves_intensity_weighted_offsets() {
        let mut profile = Profile::new();
        let sweep = Sweep::from_sorted(&windows(0.34)).unwrap();
        profile.reset(&sweep, 500.0, 2);
        for i in (-10..=10).rev() {
            let k = profile.record_window(&bin(i)).unwrap();
            let sums = profile.row(k);
            sums[0] = 2.0 + if i == -1 { 9.0 } else { 0.0 };
            sums[1] = 1.0 + if i == 1 { 1.0 } else { 0.0 };
        }
        let scores = profile.measure([9., 1.].into_iter());
        assert!((scores.quad_signed + 0.272).abs() < 1e-6);
        assert_eq!(scores.quad_error, -scores.quad_signed);
        assert!((scores.quad_spread - 0.204).abs() < 1e-6);
        assert!((scores.quad_local - (-0.5_f32 * (0.34 / 0.35_f32).powi(2)).exp()).abs() < 1e-6);
        assert!((scores.quad_compact - 10.0 / 73.0).abs() < 1e-6);
        assert_eq!(scores.quad_spectrum, 1.0);

        // Only one flank was acquired. A constant background must vanish
        // even at an edge, and the previous two-ion profile must be gone.
        profile.reset(&sweep, 500.0, 1);
        for i in 0..=10 {
            let k = profile.record_window(&bin(i)).unwrap();
            profile.row(k)[0] = 1.0;
        }
        let empty = profile.measure([1.].into_iter());
        assert!(empty.quad_signed.is_nan());
        assert!(empty.quad_spectrum.is_nan());
    }
}
