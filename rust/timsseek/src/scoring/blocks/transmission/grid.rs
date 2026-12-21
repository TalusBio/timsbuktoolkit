//! Joint time and isolation profiles on validated fine sweeps.
//!
//! Accumulate one fragment at a time. The apex row also supplies the
//! central bins of the single-cycle transmission profile. Only the flanks
//! need separate frame lookups.

use super::{
    ALIGNMENT_SIGMA,
    Profile,
    Sweep,
    Transmission,
};
use crate::data_sources::reference_library::{
    ExpectedIntensity,
    RefQuery,
};
use crate::traits::Ms2WindowAccess;
use timscentroid::indexing::IndexedPeakGroup;
use timscentroid::rt_mapping::{
    RTIndex,
    WindowCycleIndex,
};
use timscentroid::utils::OptionallyRestricted::{
    Restricted,
    Unrestricted,
};
use timsquery::{
    PeakTolerance,
    Target,
    TupleRange,
};

pub(super) const HALF_WIDTH: usize = 4;
const WINDOWS: usize = 2 * HALF_WIDTH + 1;
const HALF_TIME: usize = 7;
const CYCLES: usize = 2 * HALF_TIME + 1;
const CORE_RADIUS_MZ: f64 = 0.75;
type Grid = [[f64; WINDOWS]; CYCLES];

struct Neighborhood<'a> {
    groups: [Option<&'a IndexedPeakGroup<WindowCycleIndex>>; WINDOWS],
    offsets: [f64; WINDOWS],
    apex: WindowCycleIndex,
    cycles: TupleRange<WindowCycleIndex>,
}

impl<'a> Neighborhood<'a> {
    fn new(
        index: &'a impl Ms2WindowAccess,
        sweep: &Sweep,
        precursor: f64,
        apex: WindowCycleIndex,
    ) -> Self {
        let groups = index.ms2_window_groups();
        let middle = sweep.nearest_position(precursor);
        let mut offsets = [0.; WINDOWS];
        let groups = std::array::from_fn(|column| {
            let position = middle + column as isize - HALF_WIDTH as isize;
            let &(center, id) = sweep.windows.get(usize::try_from(position).ok()?)?;
            offsets[column] = center - precursor;
            Some(&groups[id].1)
        });
        let last = index.ms1_cycle_mapping().len() - 1;
        assert!(apex.index() <= last);
        let first = apex.index().saturating_sub(HALF_TIME);
        let end = (apex.index() + HALF_TIME).min(last);
        let cycles = TupleRange::try_new(
            WindowCycleIndex::new(first as u32),
            WindowCycleIndex::new(end as u32),
        )
        .expect("interval contains the selected apex");
        Self {
            groups,
            offsets,
            apex,
            cycles,
        }
    }

    fn fragment(&self, range: TupleRange<f32>) -> Grid {
        let mut signal = Grid::default();
        for (column, group) in self.groups.iter().enumerate() {
            let Some(group) = group else { continue };
            group.for_each_peak(range, Restricted(self.cycles), Unrestricted, |peak| {
                let row = peak.cycle_index.index() + HALF_TIME - self.apex.index();
                signal[row][column] += f64::from(peak.intensity);
            });
        }
        signal
    }
}

impl Profile {
    pub(crate) fn measure_grid(
        &mut self,
        sweep: &Sweep,
        index: &impl Ms2WindowAccess,
        apex: WindowCycleIndex,
        tolerance: &PeakTolerance,
        query: &RefQuery<'_>,
    ) -> Transmission {
        let neighborhood = Neighborhood::new(index, sweep, self.precursor, apex);
        let mut scores = GridScores::default();
        let first = self.bins / 2 - HALF_WIDTH;
        for (i, ((key, mz), (predicted_key, p))) in query
            .iter_fragments_refs()
            .zip(query.iter_expected_fragments())
            .enumerate()
        {
            debug_assert_eq!(*key, predicted_key);
            if !p.is_finite() || p <= 0. {
                continue;
            }
            let signal = neighborhood.fragment(tolerance.ms2.mz_range_f32(mz as f32));
            for (j, &intensity) in signal[HALF_TIME].iter().enumerate() {
                self.row(first + j)[i] = intensity;
            }
            scores.add(f64::from(p), &signal, &neighborhood.offsets);
        }
        let mut result = self.measure(query.iter_expected_fragments().map(|(_, p)| p));
        scores.finish(&mut result);
        result
    }
}

#[derive(Default)]
struct GridScores {
    sum: Grid,
    prediction: f64,
    cross: f64,
    alignment: f64,
    concentration: f64,
    strength: f64,
    core: f64,
}

impl GridScores {
    fn add(&mut self, prediction: f64, signal: &Grid, offsets: &[f64; WINDOWS]) {
        self.prediction += prediction;
        let area: f64 = signal.iter().flatten().sum();
        if area == 0. {
            return;
        }
        // The increase in squared norm from pairs of distinct fragments.
        for (&x, sum) in signal.iter().flatten().zip(self.sum.iter_mut().flatten()) {
            if x > 0. {
                let scaled = (prediction * x / area).sqrt();
                self.cross += 2. * scaled * *sum;
                *sum += scaled;
            }
        }
        let mut moment = 0.;
        let mut weight = 0.;
        let mut core = 0.;
        for row in &signal[HALF_TIME - 1..=HALF_TIME + 1] {
            for (&x, &offset) in row.iter().zip(offsets) {
                moment += x * offset;
                weight += x;
                if offset.abs() < CORE_RADIUS_MZ {
                    core += x;
                }
            }
        }
        if weight > 0. {
            let standardized = moment / weight / ALIGNMENT_SIGMA;
            self.alignment += prediction * (-0.5 * standardized.powi(2)).exp();
            self.concentration += prediction * core / area;
            self.strength += (prediction * core).sqrt();
            self.core += core;
        }
    }

    fn finish(&self, scores: &mut Transmission) {
        let norm = self.sum.iter().flatten().map(|x| x * x).sum::<f64>();
        let ratio = |x: f64, y: f64| if y == 0. { 0. } else { (x / y) as f32 };
        scores.grid_agreement = ratio(self.cross, norm);
        scores.grid_alignment = ratio(self.alignment, self.prediction);
        scores.grid_concentration = ratio(self.concentration, self.prediction);
        scores.grid_spectrum = ratio(self.strength, (self.prediction * self.core).sqrt());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clipped_sweep_keeps_signal_from_before_a_missing_apex_frame() {
        let index = super::super::tests::two_cycles(|i| i <= 10);
        let sweep = Sweep::detect(&index).unwrap();
        let edge = 500. + 11. * 0.34;
        let grid = Neighborhood::new(&index, &sweep, edge, WindowCycleIndex::new(1));
        let signal = grid.fragment(TupleRange::try_new(299., 301.).unwrap());
        assert_eq!(signal[HALF_TIME - 1], [1., 1., 1., 1., 1., 0., 0., 0., 0.]);
        assert_eq!(signal[HALF_TIME], [0.; WINDOWS]);
        assert!((grid.offsets[0] + 1.36).abs() < 1e-6);
        assert!(grid.offsets[HALF_WIDTH].abs() < 1e-6);
    }

    #[test]
    fn agreement_requires_both_time_and_position() {
        for (cycle, column, expected) in [(7, 4, 0.5), (7, 5, 0.), (8, 4, 0.)] {
            let mut grid = GridScores::default();
            for (t, j) in [(HALF_TIME, HALF_WIDTH), (cycle, column)] {
                let mut signal = Grid::default();
                signal[t][j] = 1.;
                grid.add(1., &signal, &[0.; WINDOWS]);
            }
            let mut scores = Transmission::MISSING;
            grid.finish(&mut scores);
            assert_eq!(scores.grid_agreement, expected);
            assert_eq!(scores.grid_concentration, 1.);
            assert_eq!(scores.grid_alignment, 1.);
            assert_eq!(scores.grid_spectrum, 1.);
        }
    }

    #[test]
    fn off_center_and_late_peaks_do_not_fill_the_core() {
        let mut offsets = [0.; WINDOWS];
        offsets[0] = -1.;
        let mut signal = Grid::default();
        signal[HALF_TIME][0] = 10.;
        signal[HALF_TIME + 2][HALF_WIDTH] = 10.;
        let mut grid = GridScores::default();
        grid.add(1., &signal, &offsets);
        let mut scores = Transmission::MISSING;
        grid.finish(&mut scores);
        assert_eq!(scores.grid_spectrum, 0.);
        assert_eq!(scores.grid_concentration, 0.);
        assert!(scores.grid_alignment < 0.02);
    }
}
