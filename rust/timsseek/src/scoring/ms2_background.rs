//! How often an MS2 peak turns up somewhere by chance.
//!
//! Peaks are counted in coarse blocks of m/z, time and mobility, by intensity.
//! A search box small against its block then sees a Poisson number of peaks, so
//! a match counts for as much as it is unlikely where it was found: a weak peak
//! in a crowded block says little, the same peak in an empty one says more.

use half::f16;
use timscentroid::indexing::IndexedPeakGroup;
use timscentroid::rt_mapping::{
    RTIndex,
    WindowCycleIndex,
};
use timscentroid::utils::OptionallyRestricted::{
    self,
    Restricted,
    Unrestricted,
};
use timsquery::TupleRange;

/// In Th. The same in every window, so that a rate means the same everywhere.
/// Set by eye.
const MZ_BLOCK: f64 = 25.0;
const CYCLE_BLOCK: usize = 64;
/// In 1/K0 (V·s/cm²), no other mobility unit. Set by eye from the resolution of
/// trapped ion mobility, not fitted.
const MOBILITY_BLOCK: f64 = 0.1;
/// From 0.5 to 1.9 1/K0; the outer blocks also take what lies beyond.
const MOBILITY_BLOCKS: usize = 14;
const MOBILITY_START: f64 = 0.5;
/// Half octaves, up to 2^36.
const INTENSITY_BINS: usize = 72;
/// Chances below 1 in 1000 all count as full evidence.
const CHANCE_FLOOR: f64 = 1e-3;

/// Peak rates of one window group.
pub(crate) struct Ms2Background {
    /// Peaks per Th and frame at least as intense as each bin, by m/z block,
    /// then time, then mobility.
    rates: Vec<[f32; INTENSITY_BINS]>,
    /// From zero up to the highest m/z with a peak. Queries above read the last.
    /// The count differs between windows because the m/z range the instrument was
    /// set to record is not read yet; with it, all windows of a run would share one.
    mz_blocks: usize,
    time_blocks: usize,
    mobility_blocks: usize,
}

/// The rates where one ion is searched, for a box of a given size.
pub(crate) struct LocalBackground<'a> {
    /// Of each time block, then mobility block.
    rates: &'a [[f32; INTENSITY_BINS]],
    /// Mobility blocks the box reaches, and the share of each it covers.
    reached: std::ops::Range<usize>,
    shares: [f64; MOBILITY_BLOCKS],
    mobility_blocks: usize,
    width_mz: f64,
}

impl Ms2Background {
    pub(crate) fn new(
        group: &IndexedPeakGroup<WindowCycleIndex>,
        cycle_count: usize,
        has_mobility: bool,
    ) -> Self {
        let time_blocks = cycle_count.div_ceil(CYCLE_BLOCK);
        let mobility_blocks = if has_mobility { MOBILITY_BLOCKS } else { 1 };
        let frames: Vec<u32> = (0..time_blocks)
            .map(|time| {
                let first = time * CYCLE_BLOCK;
                let end = (first + CYCLE_BLOCK).min(cycle_count);
                (first..end)
                    .map(|cycle| u32::from(group.has_frame(WindowCycleIndex::new(cycle as u32))))
                    .sum()
            })
            .collect();
        let highest_mz = group.mz_range().map_or(0.0, |range| range.end());
        let mz_blocks = mz_block(f64::from(highest_mz)) + 1;
        let mut rates = vec![[0.0; INTENSITY_BINS]; mz_blocks * time_blocks * mobility_blocks];
        let all = TupleRange::try_new(0.0, highest_mz).expect("ordered bounds");
        group.for_each_peak(all, Unrestricted, Unrestricted, |peak| {
            if peak.intensity <= 0.0 {
                return;
            }
            let mobility = if has_mobility {
                mobility_block(peak.mobility_ook0.to_f64())
            } else {
                0
            };
            let block = (mz_block(f64::from(peak.mz)) * time_blocks
                + peak.cycle_index.index() / CYCLE_BLOCK)
                * mobility_blocks
                + mobility;
            rates[block][intensity_bin(peak.intensity)] += 1.0;
        });
        for (block, bins) in rates.iter_mut().enumerate() {
            let time = block / mobility_blocks % time_blocks;
            // A block without frames has no peaks either: any size will do.
            let size = MZ_BLOCK as f32 * frames[time].max(1) as f32;
            let mut at_least = 0.0;
            for bin in bins.iter_mut().rev() {
                at_least += *bin;
                *bin = at_least / size;
            }
        }
        Self {
            rates,
            mz_blocks,
            time_blocks,
            mobility_blocks,
        }
    }

    /// The background of a box of these extents, one cycle long.
    pub(crate) fn around(
        &self,
        mz: TupleRange<f32>,
        mobility: OptionallyRestricted<TupleRange<f16>>,
    ) -> LocalBackground<'_> {
        let mut shares = [1.0; MOBILITY_BLOCKS];
        let mut reached = 0..self.mobility_blocks;
        if let Restricted(range) = mobility {
            let (low, high) = (range.start().to_f64(), range.end().to_f64());
            reached = mobility_block(low)..mobility_block(high) + 1;
            for block in reached.clone() {
                shares[block] = mobility_share(block, low, high);
            }
        }
        let mz_at = mz_block(f64::from(mz.start().midpoint(mz.end()))).min(self.mz_blocks - 1);
        let block_count = self.time_blocks * self.mobility_blocks;
        LocalBackground {
            rates: &self.rates[mz_at * block_count..][..block_count],
            reached,
            shares,
            mobility_blocks: self.mobility_blocks,
            width_mz: f64::from(mz.end() - mz.start()),
        }
    }
}

impl LocalBackground<'_> {
    /// Evidence in a peak of this cycle and intensity, from 0 when one is sure
    /// to turn up by chance to 1 at [`CHANCE_FLOOR`].
    pub(crate) fn evidence(&self, cycle: usize, intensity: f32) -> f64 {
        let first = cycle / CYCLE_BLOCK * self.mobility_blocks;
        let bin = intensity_bin(intensity);
        let rate: f64 = self.rates[first..][self.reached.clone()]
            .iter()
            .zip(&self.shares[self.reached.clone()])
            .map(|(rates, share)| f64::from(rates[bin]) * share)
            .sum();
        let expected = rate * self.width_mz;
        let chance = -(-expected).exp_m1();
        chance.max(CHANCE_FLOOR).ln() / CHANCE_FLOOR.ln()
    }
}

fn mz_block(mz: f64) -> usize {
    (mz / MZ_BLOCK) as usize
}

fn mobility_block(ook0: f64) -> usize {
    // A float cast saturates, so mobilities below the start land in block 0.
    (((ook0 - MOBILITY_START) / MOBILITY_BLOCK) as usize).min(MOBILITY_BLOCKS - 1)
}

/// Share of a mobility block inside `low..high`, at most all of it. The outer
/// blocks reach on.
fn mobility_share(block: usize, low: f64, high: f64) -> f64 {
    let start = MOBILITY_START + block as f64 * MOBILITY_BLOCK;
    let from = if block == 0 { low } else { low.max(start) };
    let to = if block == MOBILITY_BLOCKS - 1 {
        high
    } else {
        high.min(start + MOBILITY_BLOCK)
    };
    ((to - from) / MOBILITY_BLOCK).clamp(0.0, 1.0)
}

fn intensity_bin(intensity: f32) -> usize {
    ((intensity.log2() * 2.0) as usize).min(INTENSITY_BINS - 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use timscentroid::indexing::IndexedPeak;
    use timscentroid::rt_mapping::CycleToRTMapping;

    const CYCLES: usize = 100;

    /// Every cycle holds `weak` peaks of intensity 10 and one of 1000 in the
    /// block from 500 Th, one of 10 in the block from 700 Th, and `weak` of 10
    /// in the block from 1700 Th, the last.
    fn background(weak: usize) -> Ms2Background {
        background_in(weak, false)
    }

    fn background_in(weak: usize, has_mobility: bool) -> Ms2Background {
        background_every(1, weak, has_mobility)
    }

    /// Only every `step`th cycle has a frame.
    fn background_every(step: usize, weak: usize, has_mobility: bool) -> Ms2Background {
        let mut peaks = Vec::new();
        for cycle in (0..CYCLES as u32).step_by(step) {
            let mut push = |mz, intensity| {
                peaks.push(IndexedPeak {
                    mz,
                    intensity,
                    mobility_ook0: f16::ONE,
                    cycle_index: WindowCycleIndex::new(cycle),
                });
            };
            for i in 0..weak {
                push(500.0 + 25.0 * i as f32 / weak as f32, 10.0);
                push(1700.0 + 25.0 * i as f32 / weak as f32, 10.0);
            }
            push(510.0, 1000.0);
            push(710.0, 10.0);
        }
        let rts = CycleToRTMapping::new((0..CYCLES as u32).map(|c| c * 1000).collect());
        let (group, _) = IndexedPeakGroup::testing_new(peaks, rts, 64);
        let present = (0..CYCLES)
            .map(|cycle| cycle.is_multiple_of(step))
            .collect();
        Ms2Background::new(&group.with_frame_presence(present), CYCLES, has_mobility)
    }

    fn evidence(background: &Ms2Background, mz: f32, cycle: usize, intensity: f32) -> f64 {
        let range = TupleRange::try_new(mz - 0.005, mz + 0.005).unwrap();
        background
            .around(range, Unrestricted)
            .evidence(cycle, intensity)
    }

    #[test]
    fn evidence_is_the_log_of_the_poisson_chance() {
        // 50 peaks of at least 10 per 25 Th and cycle, in a 0.01 Th box.
        let expected = 50.0 / 25.0 * 0.01_f64;
        let by_hand = (1.0 - (-expected).exp()).ln() / 1e-3_f64.ln();
        let measured = evidence(&background(49), 512.0, 3, 10.0);
        assert!(
            (measured - by_hand).abs() < 1e-3,
            "{measured} against {by_hand}"
        );
        // The last time block is only 36 cycles long and just as dense.
        let last = evidence(&background(49), 512.0, CYCLES - 1, 10.0);
        assert!((last - by_hand).abs() < 1e-3, "{last} against {by_hand}");
        // A window acquired every other cycle is as dense when it is acquired.
        let alternating = evidence(&background_every(2, 49, false), 512.0, 2, 10.0);
        assert!(
            (alternating - by_hand).abs() < 1e-3,
            "{alternating} against {by_hand}"
        );
    }

    /// Every peak sits at 1.0 1/K0.
    #[test]
    fn a_mobility_window_sees_its_share_of_its_block() {
        let background = background_in(49, true);
        let mz = TupleRange::try_new(511.995, 512.005).unwrap();
        let within = |low, high| {
            let range = TupleRange::try_new(f16::from_f64(low), f16::from_f64(high)).unwrap();
            background.around(mz, Restricted(range)).evidence(3, 10.0)
        };
        let anywhere = background.around(mz, Unrestricted).evidence(3, 10.0);
        assert!((anywhere - evidence(&background_in(49, false), 512.0, 3, 10.0)).abs() < 1e-6);
        assert!(within(1.02, 1.07) > anywhere, "half of the block");
        let across = within(0.93, 1.03);
        assert!(
            (across - within(1.0, 1.03)).abs() < 0.01,
            "only its overlap"
        );
        assert_eq!(within(1.22, 1.27), 1.0, "a block without peaks");
        assert_eq!(mobility_share(MOBILITY_BLOCKS - 1, 1.84, 1.96), 1.0);
    }

    #[test]
    fn the_rates_reach_the_highest_peak() {
        let background = background(49);
        let last = evidence(&background, 1712.0, 3, 10.0);
        let as_dense = evidence(&background, 512.0, 3, 10.0);
        assert!((last - as_dense).abs() < 0.01, "{last} against {as_dense}");
        let beyond = evidence(&background, 1912.0, 3, 10.0);
        assert_eq!(beyond, last, "read as the last block");
    }

    #[test]
    fn a_peak_counts_more_when_intense_or_where_peaks_are_rare() {
        let background = background(49);
        let weak = evidence(&background, 512.0, 3, 10.0);
        assert!(evidence(&background, 512.0, 3, 1000.0) > weak);
        assert!(evidence(&background, 712.0, 3, 10.0) > weak);
        assert_eq!(evidence(&background, 912.0, 3, 10.0), 1.0, "an empty block");
    }
}
