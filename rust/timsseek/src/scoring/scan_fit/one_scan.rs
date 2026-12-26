//! One scan: the fit of its best candidates, and what it leaves of every
//! peptide with its apex there.

use super::order::{
    Csr,
    RowOrder,
};
use super::sparse::{
    MAX_COLUMNS,
    Normal,
};
use super::{
    ScanFitRun,
    ratio,
    window_cycle,
};
use crate::data_sources::reference_library::{
    ExpectedIntensity,
    RefQuery,
};
use crate::scoring::blocks::shadow::ShadowScores;
use half::f16;
use smallvec::SmallVec;
use timscentroid::indexing::{
    CycleHint,
    IndexedPeakGroup,
};
use timscentroid::rt_mapping::WindowCycleIndex;
use timscentroid::utils::OptionallyRestricted::{
    self,
    Restricted,
    Unrestricted,
};
use timsquery::models::FlatIdx;
use timsquery::{
    Target,
    TupleRange,
};

pub(super) const MAX_IONS: usize = 12;
/// y1, y2, b1 and b2 are common to too many peptides outside the pool.
const MIN_ORDINAL: u8 = 3;
/// 1/K0 bins, each fitted as a scan of its own.
const BIN_WIDTH: f32 = 0.1;
const BIN_STEP: f32 = 0.05;
/// Peptides whose spectra differ by less than this share one coefficient.
const SAME_SPECTRUM: f64 = 1e-12;
/// Less than this fraction of a channel is rounding, not signal.
const RESIDUE: f64 = 1e-5;

#[derive(Clone, Copy)]
pub(super) struct Scan {
    pub(super) group: u16,
    pub(super) cycle: u32,
}

/// A predicted fragment of one pool member; weights of a member sum to 1.
#[derive(Clone, Copy)]
struct Ion {
    mz: f32,
    weight: f64,
    column: u8,
    slot: u8,
}

/// Fragments too close to tell apart: one row of the fit.
#[derive(Clone, Copy)]
struct Channel {
    first: usize,
    end: usize,
    center: f32,
    range: TupleRange<f32>,
    observed: f64,
    fitted: f64,
}

/// What one peptide got in one fit. Intensities are in the scan's units.
/// Lives until its scan is added to the peptide's `Total`.
#[derive(Clone, Copy)]
pub(super) struct Share {
    pub(super) peptide: FlatIdx,
    pub(super) apex: u32,
    pub(super) mobility: f32,
    pub(super) coefficient: f32,
    pub(super) all_coefficients: f32,
    pub(super) needed: f32,
    pub(super) squared: f32,
    pub(super) matched: f32,
    pub(super) matched_shared: f32,
    pub(super) active: f32,
    pub(super) observed: f32,
    pub(super) unexplained: f32,
    pub(super) left: [f32; MAX_IONS],
}

#[derive(Default)]
pub(super) struct Scratch {
    near: Vec<u32>,
    pool: Vec<u32>,
    ions: Vec<Ion>,
    channels: Vec<Channel>,
    visitor_ions: Vec<Ion>,
    visitor_channels: Vec<Channel>,
}

/// Intensity the fit gives each column of a pool. Identical spectra are one
/// peptide: `owner` is the first of them and has the intensity of all.
struct Fitted {
    intensity: [f64; MAX_COLUMNS],
    owner: [usize; MAX_COLUMNS],
}

/// What one scan gives. In a mobility run a peptide is in up to two bins and
/// has one entry per bin.
#[derive(Default)]
pub(super) struct Collected {
    pub(super) shares: Vec<Share>,
    pub(super) leftovers: Vec<(FlatIdx, ShadowScores)>,
}

pub(super) type Predicted = SmallVec<[(f32, f64); MAX_IONS]>;

/// The strongest predicted fragments, weights summing to 1.
pub(super) fn predicted(query: &RefQuery<'_>) -> Predicted {
    let mut ions = SmallVec::<[(f32, f64); 32]>::new();
    for ((label, mz), (expected, weight)) in query
        .iter_fragments_refs()
        .zip(query.iter_expected_fragments())
    {
        debug_assert_eq!(*label, expected);
        let common = label.try_get_ordinal().is_some_and(|n| n < MIN_ORDINAL);
        if !common && weight.is_finite() && weight > 0.0 {
            ions.push((mz as f32, f64::from(weight)));
        }
    }
    ions.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then(a.0.total_cmp(&b.0)));
    ions.truncate(MAX_IONS);
    let total: f64 = ions.iter().map(|ion| ion.1).sum();
    ions.iter().map(|&(mz, w)| (mz, w / total)).collect()
}

impl ScanFitRun<'_> {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn fit_scan(
        &self,
        index: &Csr,
        order: &RowOrder<'_>,
        scan: Scan,
        visitors: &[(usize, u32)],
        radius: u32,
        scratch: &mut Scratch,
        found: &mut Collected,
    ) {
        let mobility = |row: u32| {
            let candidate = &order.candidates[row as usize];
            candidate.scoring.mobility.obs_mobility
        };
        let first = scan.cycle.saturating_sub(radius);
        let last = (scan.cycle + radius).min(self.n_cycles - 1);
        // Each list is sorted by score, so without bins its head is enough.
        let per_cycle = match self.windows.mobility {
            true => usize::MAX,
            false => MAX_COLUMNS,
        };
        scratch.near.clear();
        for cycle in first..=last {
            let bucket = self.bucket(scan.group, cycle);
            scratch
                .near
                .extend(index.bucket(bucket).iter().take(per_cycle));
        }
        scratch.near.sort_unstable_by(|&a, &b| order.compare(a, b));

        if !self.windows.mobility {
            scratch.pool.clear();
            scratch.pool.extend(scratch.near.iter().take(MAX_COLUMNS));
            let visitors = visitors.iter().map(|visit| visit.1);
            self.fit_pool(order, scan, visitors, Unrestricted, scratch, found);
            return;
        }
        let bins = scratch
            .near
            .iter()
            .map(|&row| mobility(row))
            .filter(|value| value.is_finite())
            .map(|value| (value / BIN_STEP).floor() as i32)
            .fold(None, |span: Option<(i32, i32)>, bin| {
                Some(span.map_or((bin - 1, bin), |(lo, hi)| (lo.min(bin - 1), hi.max(bin))))
            });
        let Some((lowest, highest)) = bins else {
            return;
        };
        let holds = |bin: i32, row: u32| {
            let own = (mobility(row) / BIN_STEP).floor() as i32;
            mobility(row).is_finite() && (own == bin || own - 1 == bin)
        };
        for bin in lowest.max(0)..=highest {
            let start = bin as f32 * BIN_STEP;
            let end = start + BIN_WIDTH;
            scratch.pool.clear();
            scratch.pool.extend(
                scratch
                    .near
                    .iter()
                    .filter(|&&row| holds(bin, row))
                    .take(MAX_COLUMNS),
            );
            let range = TupleRange::try_new(f16::from_f32(start), f16::from_f32(end))
                .expect("a bin has positive width");
            let visitors = visitors
                .iter()
                .map(|visit| visit.1)
                .filter(|&row| holds(bin, row));
            self.fit_pool(order, scan, visitors, Restricted(range), scratch, found);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn fit_pool(
        &self,
        order: &RowOrder<'_>,
        scan: Scan,
        visitors: impl Iterator<Item = u32>,
        mobility: OptionallyRestricted<TupleRange<f16>>,
        scratch: &mut Scratch,
        found: &mut Collected,
    ) {
        let peaks = self.windows.peaks(scan.group);
        let Scratch {
            pool,
            ions,
            channels,
            visitor_ions,
            visitor_channels,
            near: _,
        } = scratch;
        self.lay_out(order, pool, ions, channels);
        observe(peaks, scan.cycle, mobility, channels);
        let fitted = share_out(order, pool, ions, channels, &mut found.shares);
        for row in visitors {
            let (column, own_ions, own_channels) = match pool.iter().position(|&p| p == row) {
                Some(column) => (column, &*ions, &*channels),
                None => {
                    self.lay_out(order, &[row], visitor_ions, visitor_channels);
                    observe(peaks, scan.cycle, mobility, visitor_channels);
                    (MAX_COLUMNS, &*visitor_ions, &*visitor_channels)
                }
            };
            let scores = self.leftover(ions, &fitted, column, own_ions, own_channels);
            found.leftovers.push((order.context(row).flat, scores));
        }
    }

    /// Lists the ions of `pool` by m/z and groups them into channels.
    fn lay_out(
        &self,
        order: &RowOrder<'_>,
        pool: &[u32],
        ions: &mut Vec<Ion>,
        channels: &mut Vec<Channel>,
    ) {
        assert!(pool.len() <= MAX_COLUMNS);
        ions.clear();
        channels.clear();
        for (column, &row) in pool.iter().enumerate() {
            let query = order.library.item_at(order.context(row).flat);
            ions.extend(
                predicted(&query)
                    .iter()
                    .enumerate()
                    .map(|(slot, &(mz, weight))| Ion {
                        mz,
                        weight,
                        column: column as u8,
                        slot: slot as u8,
                    }),
            );
        }
        ions.sort_unstable_by(|a, b| {
            (a.mz.total_cmp(&b.mz)).then((a.column, a.slot).cmp(&(b.column, b.slot)))
        });
        let mut first = 0;
        while first < ions.len() {
            let reach = self.overlap_tolerance.mz_range_f32(ions[first].mz).end();
            let count = ions[first..].partition_point(|ion| ion.mz <= reach);
            let end = first + count.max(1);
            let (low, high) = (ions[first].mz, ions[end - 1].mz);
            channels.push(Channel {
                first,
                end,
                center: low.midpoint(high),
                range: TupleRange::try_new(
                    self.tolerance.ms2.mz_range_f32(low).start(),
                    self.tolerance.ms2.mz_range_f32(high).end(),
                )
                .expect("channel ions are sorted by m/z"),
                observed: 0.0,
                fitted: 0.0,
            });
            first = end;
        }
    }

    /// The three shared-fragment values of one peptide, with the whole pool as
    /// its rival. `column` is its place in the pool, `MAX_COLUMNS` for a
    /// peptide outside it; its own ions then are column 0 of `own_ions`.
    fn leftover(
        &self,
        pool_ions: &[Ion],
        fitted: &Fitted,
        column: usize,
        own_ions: &[Ion],
        own_channels: &[Channel],
    ) -> ShadowScores {
        let pooled = column < MAX_COLUMNS;
        let own_column = if pooled { column } else { 0 };
        let (mut dot, mut norm_predicted, mut norm_left) = (0.0, 0.0, 0.0);
        let (mut before, mut after) = (0.0, 0.0);
        let (mut present, mut lost) = (0u8, 0u8);
        let reach = |channel: &Channel| {
            let around = |at: usize| self.overlap_tolerance.mz_range_f32(own_ions[at].mz);
            (around(channel.first).start(), around(channel.end - 1).end())
        };
        // Where the channel at `at` would take an ion, and how far off it is.
        let distance = |at: Option<usize>, mz: f32| {
            at.and_then(|at| own_channels.get(at))
                .filter(|channel| {
                    let (low, high) = reach(channel);
                    low <= mz && mz <= high
                })
                .map_or(f32::INFINITY, |channel| (mz - channel.center).abs())
        };
        for (at, channel) in own_channels.iter().enumerate() {
            let members = &own_ions[channel.first..channel.end];
            let predicted: f64 = members
                .iter()
                .filter(|ion| usize::from(ion.column) == own_column)
                .map(|ion| ion.weight)
                .sum();
            if predicted == 0.0 {
                continue;
            }
            let rivals = if pooled {
                members
            } else {
                let (low, high) = reach(channel);
                let first = pool_ions.partition_point(|ion| ion.mz < low);
                &pool_ions[first..first + pool_ions[first..].partition_point(|ion| ion.mz <= high)]
            };
            let explained: f64 = rivals
                .iter()
                .map(|ion| (ion, usize::from(ion.column)))
                .filter(|&(ion, other)| {
                    if pooled {
                        return fitted.owner[other] != fitted.owner[column];
                    }
                    // Like a peak, an ion counts in the nearest channel only.
                    let own = distance(Some(at), ion.mz);
                    own < distance(at.checked_sub(1), ion.mz)
                        && own <= distance(Some(at + 1), ion.mz)
                })
                .map(|(ion, other)| ion.weight * fitted.intensity[other])
                .sum();
            let left = channel.observed - explained;
            let left = if left > channel.observed * RESIDUE {
                left
            } else {
                0.0
            };
            dot += predicted * left;
            norm_predicted += predicted * predicted;
            norm_left += left * left;
            before += channel.observed;
            after += left;
            present += u8::from(channel.observed > 0.0);
            lost += u8::from(channel.observed > 0.0 && left == 0.0);
        }
        if present == 0 {
            return ShadowScores::default();
        }
        ShadowScores {
            shadow_cosine: ratio(dot, (norm_predicted * norm_left).sqrt()),
            shadow_retained: ratio(after, before),
            shadow_lost: f32::from(lost) / f32::from(present),
        }
    }
}

/// Sums the scan's peaks into the channels; a peak goes to the nearest one.
fn observe(
    peaks: &IndexedPeakGroup<WindowCycleIndex>,
    cycle: u32,
    mobility: OptionallyRestricted<TupleRange<f16>>,
    channels: &mut [Channel],
) {
    let cycle = window_cycle(cycle);
    let cycles = TupleRange::try_new(cycle, cycle).expect("one cycle is an ordered range");
    let mut hint = CycleHint::default();
    for at in 0..channels.len() {
        let own = channels[at];
        let before = at.checked_sub(1).map(|i| channels[i]);
        let after = channels.get(at + 1).copied();
        let mut observed = 0.0;
        peaks.for_each_peak_near(&mut hint, own.range, cycles, mobility, |peak| {
            // The tolerance is off center by the calibrated m/z error.
            let off = |channel: Channel| {
                let range = channel.range;
                (peak.mz - range.start().midpoint(range.end())).abs()
            };
            let distance = off(own);
            let to = |other: Option<Channel>| {
                other
                    .filter(|other| other.range.contains(peak.mz))
                    .map_or(f32::INFINITY, off)
            };
            if distance < to(before) && distance <= to(after) {
                observed += f64::from(peak.intensity);
            }
        });
        channels[at].observed = observed;
    }
}

/// Fits the pool to the channels and records what each member gets.
fn share_out(
    order: &RowOrder<'_>,
    pool: &[u32],
    ions: &[Ion],
    channels: &mut [Channel],
    shares: &mut Vec<Share>,
) -> Fitted {
    let observed: f64 = channels.iter().map(|channel| channel.observed).sum();
    let scale = if observed > 0.0 {
        observed.recip()
    } else {
        0.0
    };
    let mut normal = Normal::new(pool.len(), channels.len());
    for channel in &*channels {
        let y = channel.observed * scale;
        normal.y_squared += y * y;
        let members = &ions[channel.first..channel.end];
        for a in members {
            normal.correlation[usize::from(a.column)] += a.weight * y;
            for b in members {
                normal.gram[usize::from(a.column)][usize::from(b.column)] += a.weight * b.weight;
            }
        }
    }
    // The first of several identical spectra is fitted for all of them.
    let mut owner: [usize; MAX_COLUMNS] = std::array::from_fn(|column| column);
    let norm: [f64; MAX_COLUMNS] = std::array::from_fn(|column| normal.gram[column][column]);
    for column in 1..pool.len() {
        let same = (0..column).find(|&other| {
            owner[other] == other
                && norm[other] + norm[column] - 2.0 * normal.gram[other][column] < SAME_SPECTRUM
        });
        if let Some(other) = same {
            owner[column] = other;
        }
    }
    for column in 0..pool.len() {
        if owner[column] != column {
            normal.gram[column][column] = 0.0;
        }
    }
    let beta = normal.fit();
    let all: f64 = beta.iter().sum();
    let active = beta.iter().filter(|&&value| value > 0.0).count();
    let mut unexplained = 0.0;
    for channel in channels.iter_mut() {
        channel.fitted = ions[channel.first..channel.end]
            .iter()
            .map(|ion| ion.weight * beta[usize::from(ion.column)])
            .sum();
        unexplained += (channel.observed * scale - channel.fitted).max(0.0);
    }

    let start = shares.len();
    for (column, &row) in pool.iter().enumerate() {
        let context = order.context(row);
        let coefficient = beta[owner[column]];
        shares.push(Share {
            peptide: context.flat,
            apex: context.apex_cycle,
            mobility: order.candidates[row as usize].scoring.mobility.obs_mobility,
            coefficient: (coefficient * observed) as f32,
            all_coefficients: (all * observed) as f32,
            needed: (coefficient * coefficient * norm[column] * observed * observed) as f32,
            squared: 0.0,
            matched: 0.0,
            matched_shared: 0.0,
            active: active as f32,
            observed: observed as f32,
            unexplained: (unexplained * observed) as f32,
            left: [0.0; MAX_IONS],
        });
    }
    for channel in &*channels {
        let members = &ions[channel.first..channel.end];
        for (at, ion) in members.iter().enumerate() {
            let column = usize::from(ion.column);
            let own: f64 = members
                .iter()
                .filter(|other| other.column == ion.column)
                .map(|other| other.weight)
                .sum();
            let share = &mut shares[start + column];
            let residual = channel.observed * scale - channel.fitted;
            let left = residual + beta[owner[column]] * own;
            // Rounding residue of a channel that the others explain exactly.
            let left = if left > channel.observed * scale * RESIDUE {
                left
            } else {
                0.0
            };
            share.left[usize::from(ion.slot)] = (left * observed * ion.weight / own) as f32;
            if members[..at].iter().any(|other| other.column == ion.column) {
                continue;
            }
            share.matched += channel.observed as f32;
            share.squared += (channel.observed * channel.observed) as f32;
            let claimed = members.iter().any(|other| {
                let other = usize::from(other.column);
                owner[other] != owner[column] && beta[other] > 0.0
            });
            if claimed {
                share.matched_shared += channel.observed as f32;
            }
        }
    }
    Fitted {
        intensity: beta.map(|value| value * observed),
        owner,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use timscentroid::indexing::IndexedPeak;
    use timscentroid::rt_mapping::{
        CycleToRTMapping,
        RTIndex,
    };

    #[test]
    fn a_shifted_peak_goes_to_the_channel_it_was_shifted_from() {
        // Everything is measured 6 mDa too high; so is the ion at 500.000.
        let peak = IndexedPeak {
            mz: 500.006,
            intensity: 3.0,
            mobility_ook0: f16::ONE,
            cycle_index: WindowCycleIndex::new(0),
        };
        let (peaks, _) =
            IndexedPeakGroup::testing_new(vec![peak], CycleToRTMapping::new(vec![0]), 4);
        let mut channels = [500.0f32, 500.011].map(|center| Channel {
            first: 0,
            end: 1,
            center,
            range: TupleRange::try_new(center - 0.006, center + 0.018).unwrap(),
            observed: 0.0,
            fitted: 0.0,
        });
        observe(&peaks, 0, Unrestricted, &mut channels);
        assert_eq!(channels.map(|channel| channel.observed), [3.0, 0.0]);
    }
}
