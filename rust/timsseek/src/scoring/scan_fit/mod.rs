//! Explains each scan with all its candidate peptides at once and reduces what
//! a peptide gets across its scans to one value per feature. Runs after all
//! Phase 3 batches and before competition.
//!
//! ```text
//! scan (window, cycle)  -> pool: best main scores with an apex within `radius`
//! pool                  -> channels: predicted m/z, shared when they coincide
//! channels x peptides   -> one non-negative sparse fit
//! peptide x scan        -> `Share`, added to the peptide's `Total` of the window
//! totals of a peptide   -> `ScanFitScores`
//! apex scan of any peptide, pooled or not
//!                       -> what the rest of the pool leaves of it: `ShadowScores`
//! ```
//!
//! Windows run in parallel and the scans of a window in time order, so sums
//! have a fixed order. A few windows at a time are merged into one total per
//! peptide, so memory grows with the peptides, not with their scans or windows.

mod one_scan;
mod order;
mod sparse;

use super::window_map::{
    Groups,
    Span,
    WindowMap,
};
use crate::calibration::MobilityFit;
use crate::data_sources::reference_library::{
    RefQuery,
    ReferenceLibrary,
};
use crate::errors::TimsSeekError;
use crate::scoring::blocks::scan_fit::ScanFitScores;
use crate::scoring::blocks::shadow::ShadowScores;
use crate::scoring::pipeline::Scorer;
use crate::scoring::query_bounds::QueryBounds;
use crate::scoring::results::ScoredCandidate;
use crate::traits::{
    Ms2WindowAccess,
    ScorerQueriable,
};
use crate::utils::maybe_par;
use half::f16;
use one_scan::{
    Collected,
    MAX_IONS,
    Scan,
    Scratch,
    Share,
    predicted,
};
use order::{
    Csr,
    RowOrder,
};
use smallvec::SmallVec;
use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::num::NonZeroU16;
use timscentroid::indexing::IndexedPeakGroup;
use timscentroid::rt_mapping::{
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
};
use timscentroid::utils::OptionallyRestricted::{
    Restricted,
    Unrestricted,
};
use timsquery::models::FlatIdx;
use timsquery::models::tolerance::{
    MzTolerance,
    isolation_mzs,
};
use timsquery::{
    PeakTolerance,
    Target,
    TupleRange,
};

const MAX_HALF_WIDTH: u16 = 16;
/// Cycles in which a peptide can be pooled, its apex in the middle.
const MAX_TRACE: usize = 2 * MAX_HALF_WIDTH as usize + 1;
const MS1_MOBILITY_FRACTION: f32 = 0.03;
/// Windows fitted before their totals are merged.
const WINDOW_BATCH: usize = 64;

#[derive(Debug, Clone, Copy)]
pub(super) struct ScanContext {
    flat: FlatIdx,
    apex_cycle: u32,
    radius: NonZeroU16,
    group: u16,
    mobility: [f32; 2],
}

const _: () = assert!(size_of::<Option<ScanContext>>() == 20);

/// Phase 2.5 geometry and calibrated peak tolerances for one run.
pub(super) struct ScanFitRun<'a> {
    windows: WindowMap<'a>,
    ms1: &'a IndexedPeakGroup<MS1CycleIndex>,
    tolerance: PeakTolerance,
    mobility: MobilityFit,
    overlap_tolerance: MzTolerance,
    n_cycles: u32,
    n_offsets: u32,
}

/// Running total of one peptide, over the scans of a window and then over
/// its windows.
struct Total {
    peptide: FlatIdx,
    apex: u32,
    mobility: Option<f32>,
    scans: u32,
    kept: u32,
    /// In the order of [`Total::add`].
    sums: [f64; 9],
    /// Own and all coefficients at the apex.
    at_apex: [f64; 2],
    left: [f64; MAX_IONS],
    /// Coefficients by cycle, summed over windows, and how many there are.
    trace: [f32; MAX_TRACE],
    traced: [u8; MAX_TRACE],
}

impl Total {
    fn new(share: &Share) -> Self {
        Self {
            peptide: share.peptide,
            apex: share.apex,
            mobility: share.mobility,
            scans: 0,
            kept: 0,
            sums: [0.0; 9],
            at_apex: [0.0; 2],
            left: [0.0; MAX_IONS],
            trace: [0.0; MAX_TRACE],
            traced: [0; MAX_TRACE],
        }
    }

    /// Adds one scan. Mobility bins overlap: the scan counts once however many
    /// of them hold the peptide.
    fn add(&mut self, cycle: u32, bins: &[Share]) {
        let weight = 1.0 / bins.len() as f64;
        self.scans += 1;
        self.kept += u32::from(bins.iter().any(|share| share.coefficient > 0.0));
        let mut coefficient = 0.0;
        for share in bins {
            coefficient += f64::from(share.coefficient);
            let values = [
                share.coefficient,
                share.all_coefficients,
                share.needed,
                share.squared,
                share.matched,
                share.matched_shared,
                share.active,
                share.observed,
                share.unexplained,
            ];
            for (total, value) in self.sums.iter_mut().zip(values) {
                *total += weight * f64::from(value);
            }
            for (total, value) in self.left.iter_mut().zip(share.left) {
                *total += weight * f64::from(value);
            }
            if cycle == self.apex {
                self.at_apex[0] += weight * f64::from(share.coefficient);
                self.at_apex[1] += weight * f64::from(share.all_coefficients);
            }
        }
        let at = cycle + u32::from(MAX_HALF_WIDTH) - self.apex;
        self.trace[at as usize] += (coefficient / bins.len() as f64) as f32;
        self.traced[at as usize] += 1;
    }

    /// Adds the total of another window.
    fn merge(&mut self, other: &Self) {
        assert_eq!(self.peptide, other.peptide);
        self.scans += other.scans;
        self.kept += other.kept;
        add_each(&mut self.sums, &other.sums);
        add_each(&mut self.at_apex, &other.at_apex);
        add_each(&mut self.left, &other.left);
        for (total, value) in self.trace.iter_mut().zip(other.trace) {
            *total += value;
        }
        for (total, value) in self.traced.iter_mut().zip(other.traced) {
            *total = total
                .checked_add(value)
                .expect("few windows hold a peptide");
        }
    }
}

/// What one window gives: one entry per peptide in each table.
struct WindowFits {
    scans: usize,
    totals: Vec<Total>,
    leftovers: Vec<(FlatIdx, ShadowScores)>,
}

/// Both tables are sorted by peptide.
struct ScanFits {
    scores: Vec<(FlatIdx, ScanFitScores)>,
    leftovers: Vec<(FlatIdx, ShadowScores)>,
}

pub(super) fn bounds(message: &'static str) -> TimsSeekError {
    TimsSeekError::ScanFitBounds { message }
}

fn cycle_radius(fwhm: f32) -> NonZeroU16 {
    assert!(fwhm.is_finite());
    let radius = fwhm.ceil().clamp(1.0, f32::from(MAX_HALF_WIDTH)) as u16;
    NonZeroU16::new(radius).expect("radius is clamped above zero")
}

fn global_apex(offset: usize, local: usize) -> u32 {
    u32::try_from(offset.checked_add(local).expect("apex cycle addition fits"))
        .expect("apex lies on the u32 cycle axis")
}

impl<I: ScorerQueriable + Ms2WindowAccess> Scorer<I> {
    /// Windows and tolerances for this run: peaks are read with `query_bounds`'
    /// effective tolerance, the one the primary extraction used.
    pub(super) fn prepare_scan_fit(
        &self,
        query_bounds: &QueryBounds,
    ) -> Result<ScanFitRun<'_>, TimsSeekError> {
        let windows = WindowMap::new(&self.index, query_bounds.mobility())?;
        let n_cycles = u32::try_from(self.index.ms1_cycle_mapping().len())
            .map_err(|_| bounds("too many MS1 cycles"))?;
        let n_groups = u32::try_from(windows.group_count()).expect("checked group count");
        let n_offsets = n_groups
            .checked_mul(n_cycles)
            .and_then(|n| n.checked_add(1))
            .filter(|&n| n < u32::MAX)
            .ok_or_else(|| bounds("too many group/cycle offsets"))?;
        let tolerance = query_bounds.peak().clone();
        Ok(ScanFitRun {
            windows,
            ms1: self.index.ms1_peaks(),
            overlap_tolerance: recentered(tolerance.ms2),
            tolerance,
            mobility: query_bounds.mobility().clone(),
            n_cycles,
            n_offsets,
        })
    }
}

impl ScanFitRun<'_> {
    pub(super) fn context(
        &self,
        query: &RefQuery<'_>,
        flat: FlatIdx,
        offset: usize,
        local: usize,
        fwhm: f32,
    ) -> Option<ScanContext> {
        let apex_cycle = global_apex(offset, local);
        assert!(apex_cycle < self.n_cycles);
        let mobility = if self.windows.mobility {
            self.mobility
                .primary(query)
                .window_f16()
                .map(|range| [range.start().to_f32(), range.end().to_f32()])
                .unwrap_or([f32::NEG_INFINITY, f32::INFINITY])
        } else {
            [f32::NEG_INFINITY, f32::INFINITY]
        };
        let (group, _) = self.windows.holding(
            query.mono_precursor_mz(),
            self.precursor_bands(query),
            span(mobility),
            apex_cycle,
        )?;
        Some(ScanContext {
            flat,
            apex_cycle,
            radius: cycle_radius(fwhm),
            group,
            mobility,
        })
    }

    fn precursor_bands(&self, query: &RefQuery<'_>) -> impl Iterator<Item = Span> + use<> {
        self.tolerance
            .isolation_ranges(isolation_mzs(query.mono_precursor_mz()))
            .map(|mz| (f64::from(mz.start()), f64::from(mz.end())))
    }

    fn memberships(&self, context: ScanContext, library: &ReferenceLibrary) -> Groups {
        let query = library.item_at(context.flat);
        let (primary, groups) = self
            .windows
            .holding(
                query.mono_precursor_mz(),
                self.precursor_bands(&query),
                span(context.mobility),
                context.apex_cycle,
            )
            .expect("Phase 3 found a window group");
        assert_eq!(primary, context.group);
        groups
    }

    fn bucket(&self, group: u16, cycle: u32) -> usize {
        (u32::from(group) * self.n_cycles + cycle) as usize
    }

    /// Scores a whole run at once; row order and main scores do not change.
    pub(super) fn score(
        &self,
        candidates: &mut [ScoredCandidate],
        library: &ReferenceLibrary,
    ) -> Result<(), TimsSeekError> {
        let order = RowOrder {
            candidates,
            library,
        };
        let index = self.build_csr(&order)?;
        let fits = self.fit_scans(&index, &order);
        for row in candidates.iter_mut() {
            let Some(context) = row.scan_context else {
                continue;
            };
            if let Ok(at) = fits.scores.binary_search_by_key(&context.flat, |fit| fit.0) {
                row.scoring.scan_fit = fits.scores[at].1;
            }
            if let Ok(at) = fits
                .leftovers
                .binary_search_by_key(&context.flat, |fit| fit.0)
            {
                row.scoring.shadow = fits.leftovers[at].1;
            }
        }
        Ok(())
    }

    fn build_csr(&self, order: &RowOrder<'_>) -> Result<Csr, TimsSeekError> {
        let candidates = order.candidates;
        if candidates.len() >= u32::MAX as usize {
            return Err(bounds("too many scored rows"));
        }
        let mut n_members = 0u32;
        for context in candidates.iter().filter_map(|row| row.scan_context) {
            if context.apex_cycle >= self.n_cycles {
                return Err(bounds("apex outside the MS1 cycle axis"));
            }
            let groups = self.memberships(context, order.library);
            n_members = n_members
                .checked_add(groups.len() as u32)
                .filter(|&n| n < u32::MAX)
                .ok_or_else(|| bounds("too many window memberships"))?;
        }
        // The preflight above checks the exact size before either CSR allocation.
        let mut offsets = vec![0u32; self.n_offsets as usize];
        let mut rows = vec![0u32; n_members as usize];
        for context in candidates.iter().filter_map(|row| row.scan_context) {
            for group in self.memberships(context, order.library) {
                offsets[self.bucket(group, context.apex_cycle) + 1] += 1;
            }
        }
        for index in 1..offsets.len() {
            offsets[index] += offsets[index - 1];
        }
        assert_eq!(offsets.last().copied(), Some(n_members));
        for (row, candidate) in candidates.iter().enumerate() {
            let Some(context) = candidate.scan_context else {
                continue;
            };
            for group in self.memberships(context, order.library) {
                let cursor = &mut offsets[self.bucket(group, context.apex_cycle)];
                rows[*cursor as usize] = u32::try_from(row).expect("checked row count");
                *cursor += 1;
            }
        }
        offsets.copy_within(..self.n_offsets as usize - 1, 1);
        offsets[0] = 0;
        assert!(offsets.windows(2).all(|pair| pair[0] <= pair[1]));
        assert_eq!(offsets.last().copied(), Some(n_members));
        let mut remaining = rows.as_mut_slice();
        for pair in offsets.windows(2) {
            let (bucket, rest) = remaining.split_at_mut((pair[1] - pair[0]) as usize);
            bucket.sort_unstable_by(|&left, &right| order.compare(left, right));
            assert!(
                bucket
                    .windows(2)
                    .all(|pair| !order.compare(pair[0], pair[1]).is_gt())
            );
            remaining = rest;
        }
        assert!(remaining.is_empty());
        Ok(Csr { offsets, rows })
    }

    /// Scores of every peptide fitted in at least one scan, and what the others
    /// leave of every peptide at its apex.
    fn fit_scans(&self, index: &Csr, order: &RowOrder<'_>) -> ScanFits {
        let radius = pool_radius(order);
        let visits = self.visits(order, radius);
        let groups: Vec<u16> = (0..self.windows.group_count() as u16).collect();
        let mut slots = HashMap::<FlatIdx, usize>::new();
        let mut totals = Vec::<Total>::new();
        let mut leftovers = Vec::with_capacity(visits.len());
        let (mut scans, mut merged) = (0, 0);
        for batch in groups.chunks(WINDOW_BATCH) {
            let windows = maybe_par::map(batch, |&group| {
                self.fit_window(index, order, group, &visits, radius)
            });
            for mut window in windows {
                scans += window.scans;
                merged += window.totals.len();
                leftovers.append(&mut window.leftovers);
                for total in window.totals {
                    match slots.entry(total.peptide) {
                        Entry::Occupied(slot) => totals[*slot.get()].merge(&total),
                        Entry::Vacant(slot) => {
                            slot.insert(totals.len());
                            totals.push(total);
                        }
                    }
                }
            }
        }
        drop(slots);
        let mut scores =
            maybe_par::map(&totals, |total| (total.peptide, self.reduce(total, order)));
        maybe_par::sort_by(&mut scores, |a, b| a.0.cmp(&b.0));
        maybe_par::sort_by(&mut leftovers, |a, b| a.0.cmp(&b.0));
        tracing::info!(
            windows = groups.len(),
            scans,
            radius,
            window_totals = merged,
            peptides = scores.len(),
            leftovers = leftovers.len(),
            "Joint scan fit"
        );
        ScanFits { scores, leftovers }
    }

    /// Fits the scans of one window in time order.
    fn fit_window(
        &self,
        index: &Csr,
        order: &RowOrder<'_>,
        group: u16,
        visits: &[(usize, u32)],
        radius: u32,
    ) -> WindowFits {
        let peaks = self.windows.peaks(group);
        let mut scratch = Scratch::default();
        let mut found = Collected::default();
        let mut slots = HashMap::<FlatIdx, usize>::new();
        let mut window = WindowFits {
            scans: 0,
            totals: Vec::new(),
            leftovers: Vec::new(),
        };
        for cycle in (0..self.n_cycles).filter(|&cycle| peaks.has_frame(window_cycle(cycle))) {
            let bucket = self.bucket(group, cycle);
            let first = visits.partition_point(|visit| visit.0 < bucket);
            let count = visits[first..].partition_point(|visit| visit.0 == bucket);
            let visitors = &visits[first..first + count];
            let scan = Scan { group, cycle };
            found.shares.clear();
            found.leftovers.clear();
            self.fit_scan(
                index,
                order,
                scan,
                visitors,
                radius,
                &mut scratch,
                &mut found,
            );
            window.scans += 1;

            found.shares.sort_by_key(|share| share.peptide);
            for bins in found.shares.chunk_by(|a, b| a.peptide == b.peptide) {
                let slot = *slots.entry(bins[0].peptide).or_insert_with(|| {
                    window.totals.push(Total::new(&bins[0]));
                    window.totals.len() - 1
                });
                window.totals[slot].add(cycle, bins);
            }
            found.leftovers.sort_by_key(|leftover| leftover.0);
            window.leftovers.extend(
                found
                    .leftovers
                    .chunk_by(|a, b| a.0 == b.0)
                    .map(|bins| (bins[0].0, mean(bins))),
            );
        }
        window
    }

    /// Every row with the bucket of the one scan its leftover is taken from,
    /// sorted by bucket: its apex, or the nearest cycle within `radius` in
    /// which one of its windows was acquired.
    fn visits(&self, order: &RowOrder<'_>, radius: u32) -> Vec<(usize, u32)> {
        let rows: Vec<u32> = (0..order.candidates.len() as u32).collect();
        let found = maybe_par::map(&rows, |&row| {
            let context = order.candidates[row as usize].scan_context?;
            let acquired =
                |group: u16, cycle: u32| self.windows.peaks(group).has_frame(window_cycle(cycle));
            let apex = context.apex_cycle;
            if acquired(context.group, apex) {
                return Some((self.bucket(context.group, apex), row));
            }
            let groups = self.memberships(context, order.library);
            (1..=radius)
                .flat_map(|away| [apex.checked_sub(away), Some(apex + away)])
                .flatten()
                .filter(|&cycle| cycle < self.n_cycles)
                .find_map(|cycle| {
                    let group = groups.iter().find(|&&group| acquired(group, cycle))?;
                    Some((self.bucket(*group, cycle), row))
                })
        });
        let mut visits: Vec<_> = found.into_iter().flatten().collect();
        maybe_par::sort_by(&mut visits, |a, b| a.cmp(b));
        visits
    }

    fn reduce(&self, total: &Total, order: &RowOrder<'_>) -> ScanFitScores {
        let &Total {
            peptide,
            apex,
            mobility,
            scans,
            kept,
            sums,
            at_apex,
            left,
            trace,
            traced,
        } = total;
        let query = order.library.item_at(peptide);
        let [
            own,
            all,
            needed,
            squared,
            matched,
            shared,
            active,
            observed,
            unexplained,
        ] = sums;
        let trace: SmallVec<[(u32, f64); MAX_TRACE]> = (0..)
            .zip(trace.into_iter().zip(traced))
            .filter(|&(_, (_, count))| count > 0)
            .map(|(at, (sum, count))| {
                let cycle = apex + at - u32::from(MAX_HALF_WIDTH);
                (cycle, f64::from(sum) / f64::from(count))
            })
            .collect();
        let shift = trace
            .iter()
            .filter(|(_, value)| *value > 0.0)
            .max_by(|a, b| (a.1.total_cmp(&b.1)).then(b.0.abs_diff(apex).cmp(&a.0.abs_diff(apex))))
            .map_or(f32::NAN, |(cycle, _)| cycle.abs_diff(apex) as f32);
        ScanFitScores {
            scan_fit_share: ratio(own, all),
            scan_fit_share_apex: ratio(at_apex[0], at_apex[1]),
            scan_fit_cosine: cosine(&predicted(&query), &left),
            scan_fit_needed: ratio(needed, squared),
            scan_fit_kept: kept as f32 / scans as f32,
            scan_fit_scans: scans as f32,
            scan_fit_ms1_corr: correlation(&trace, &self.ms1_trace(&query, mobility, &trace)),
            scan_fit_apex_shift: shift,
            scan_fit_shared: ratio(shared, matched),
            scan_fit_crowd: (active / f64::from(scans)) as f32,
            scan_fit_unexplained: ratio(unexplained, observed),
        }
    }

    /// Intensity of the lightest isotope in the cycles of `trace`.
    fn ms1_trace(
        &self,
        query: &RefQuery<'_>,
        mobility: Option<f32>,
        trace: &[(u32, f64)],
    ) -> SmallVec<[f64; MAX_TRACE]> {
        let mut signal = SmallVec::from_elem(0.0, trace.len());
        if trace.len() < 3 {
            return signal;
        }
        let mz = self
            .tolerance
            .ms1
            .mz_range_f32(query.mono_precursor_mz() as f32);
        let cycles = TupleRange::try_new(
            MS1CycleIndex::new(trace[0].0),
            MS1CycleIndex::new(trace[trace.len() - 1].0),
        )
        .expect("the trace is sorted by cycle");
        let mobility = match mobility {
            Some(observed) => Restricted(
                TupleRange::try_new(
                    f16::from_f32(observed * (1.0 - MS1_MOBILITY_FRACTION)),
                    f16::from_f32(observed * (1.0 + MS1_MOBILITY_FRACTION)),
                )
                .expect("an observed mobility is positive"),
            ),
            None => Unrestricted,
        };
        self.ms1
            .for_each_peak(mz, Restricted(cycles), mobility, |peak| {
                let cycle = peak.cycle_index.as_u32();
                if let Ok(at) = trace.binary_search_by_key(&cycle, |point| point.0) {
                    signal[at] += f64::from(peak.intensity);
                }
            });
        signal
    }
}

fn span([lo, hi]: [f32; 2]) -> Span {
    (f64::from(lo), f64::from(hi))
}

fn recentered(tolerance: MzTolerance) -> MzTolerance {
    match tolerance {
        MzTolerance::Absolute((lo, hi)) => {
            let radius = lo.midpoint(hi);
            MzTolerance::Absolute((radius, radius))
        }
        MzTolerance::Ppm((lo, hi)) => {
            let radius = lo.midpoint(hi);
            MzTolerance::Ppm((radius, radius))
        }
    }
}

fn window_cycle(cycle: u32) -> WindowCycleIndex {
    WindowCycleIndex::from(MS1CycleIndex::new(cycle))
}

/// Median peak half-width reach, in cycles, of the best-scoring 1% of
/// candidates. The rest are mostly junk, and so are their widths.
fn pool_radius(order: &RowOrder<'_>) -> u32 {
    let mut widths: Vec<(f32, u16)> = order
        .candidates
        .iter()
        .filter_map(|row| {
            let context = row.scan_context?;
            Some((row.scoring.primary.rank(), context.radius.get()))
        })
        .collect();
    if widths.is_empty() {
        return 1;
    }
    let best = widths.len().div_ceil(100);
    widths.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut best: Vec<u16> = widths[..best].iter().map(|row| row.1).collect();
    best.sort_unstable();
    u32::from(best[best.len() / 2])
}

/// Mean over the bins with signal; missing if there is none.
fn mean(bins: &[(FlatIdx, ShadowScores)]) -> ShadowScores {
    let over = |value: fn(&ShadowScores) -> f32| {
        let found = bins.iter().map(|bin| value(&bin.1)).filter(|v| !v.is_nan());
        let (sum, count) = found.fold((0.0, 0.0), |(sum, count), v| (sum + v, count + 1.0));
        sum / count
    };
    ShadowScores {
        shadow_cosine: over(|scores| scores.shadow_cosine),
        shadow_retained: over(|scores| scores.shadow_retained),
        shadow_lost: over(|scores| scores.shadow_lost),
    }
}

fn add_each<const N: usize>(total: &mut [f64; N], values: &[f64; N]) {
    for (total, value) in total.iter_mut().zip(values) {
        *total += value;
    }
}

fn ratio(part: f64, whole: f64) -> f32 {
    if whole > 0.0 {
        (part / whole) as f32
    } else {
        0.0
    }
}

fn cosine(predicted: &[(f32, f64)], left: &[f64]) -> f32 {
    let (mut dot, mut a, mut b) = (0.0, 0.0, 0.0);
    for (&(_, weight), &value) in predicted.iter().zip(left) {
        dot += weight * value;
        a += weight * weight;
        b += value * value;
    }
    ratio(dot, (a * b).sqrt())
}

fn correlation(trace: &[(u32, f64)], signal: &[f64]) -> f32 {
    if trace.len() < 3 {
        return f32::NAN;
    }
    let n = trace.len() as f64;
    let mean_x = trace.iter().map(|point| point.1).sum::<f64>() / n;
    let mean_y = signal.iter().sum::<f64>() / n;
    let (mut xy, mut xx, mut yy) = (0.0, 0.0, 0.0);
    for (point, y) in trace.iter().zip(signal) {
        let (dx, dy) = (point.1 - mean_x, y - mean_y);
        xy += dx * dy;
        xx += dx * dx;
        yy += dy * dy;
    }
    if xx > 0.0 && yy > 0.0 {
        (xy / (xx * yy).sqrt()) as f32
    } else {
        f32::NAN
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::DecoyPolicy;
    use crate::scoring::blocks::mobility::MobilityScores;
    use crate::scoring::results::ScoringFields;
    use timscentroid::geometry::QuadrupoleIsolationScheme;
    use timscentroid::indexing::IndexedPeak;
    use timscentroid::rt_mapping::CycleToRTMapping;
    use timscentroid::{
        IndexedTimstofPeaks,
        MobilityAxis,
        UnreadAxis,
    };
    use timsquery::models::{
        Row,
        TargetCapabilities,
        TargetColumnsBuilder,
    };
    use timsquery::serde::TargetTable;

    const ABS: MzTolerance = MzTolerance::Absolute((0.010, 0.010));

    fn before_calibration(index: &IndexedTimstofPeaks) -> MobilityFit {
        MobilityFit::before_calibration(
            index.mobility_axis(),
            &timsquery::Tolerance::default().mobility,
        )
    }

    fn peaks(
        values: &[(f32, f32, f32, u32)],
        frames: &[u32],
    ) -> IndexedPeakGroup<WindowCycleIndex> {
        let peaks = values
            .iter()
            .map(|&(mz, intensity, mobility, cycle)| IndexedPeak {
                mz,
                intensity,
                mobility_ook0: f16::from_f32(mobility),
                cycle_index: WindowCycleIndex::new(cycle),
            })
            .collect();
        IndexedPeakGroup::testing_new(peaks, CycleToRTMapping::new(frames.to_vec()), 4).0
    }

    fn assert_scores(scores: ShadowScores, expected: [f32; 3]) {
        let actual = [
            scores.shadow_cosine,
            scores.shadow_retained,
            scores.shadow_lost,
        ];
        for (actual, expected) in actual.into_iter().zip(expected) {
            if expected.is_nan() {
                assert!(actual.is_nan());
            } else {
                assert!((actual - expected).abs() < 1e-6, "{actual} != {expected}");
            }
        }
    }

    fn library(weights: &[[f32; 4]], mobility: &[f32]) -> ReferenceLibrary {
        assert_eq!(weights.len(), mobility.len());
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        let fragments = [
            (timsquery::IonAnnot::try_from("y3").unwrap(), 300.0),
            (timsquery::IonAnnot::try_from("y4").unwrap(), 400.0),
            (timsquery::IonAnnot::try_from("y5").unwrap(), 500.0),
            (timsquery::IonAnnot::try_from("y6").unwrap(), 600.0),
        ];
        for &mobility in mobility {
            builder.push_row(Row {
                precursor_mz: 500.0,
                charge: 2,
                mobility: Some(mobility),
                frags: &fragments,
                ..Default::default()
            });
        }
        let geom = builder.seal(DecoyPolicy::Never).unwrap();
        ReferenceLibrary::try_from(TargetTable::Mzpaf {
            geom,
            frag_intens: Some(weights.iter().flatten().copied().collect()),
        })
        .unwrap()
    }

    fn index(
        groups: Vec<(
            QuadrupoleIsolationScheme,
            IndexedPeakGroup<WindowCycleIndex>,
        )>,
        mobility: MobilityAxis,
    ) -> IndexedTimstofPeaks {
        let ms1 = [IndexedPeak {
            mz: 500.0,
            intensity: 1.0,
            mobility_ook0: f16::ONE,
            cycle_index: MS1CycleIndex::new(0),
        }];
        let (ms1, _) = IndexedPeakGroup::testing_new(
            ms1.to_vec(),
            CycleToRTMapping::new(vec![0, 100, 200, 300]),
            4,
        );
        IndexedTimstofPeaks::from_parts(ms1, groups).with_mobility_axis(mobility)
    }

    const ANY_MOBILITY: Span = (f64::NEG_INFINITY, f64::INFINITY);

    /// The window of a one-cycle run that `mono_mz` is read from.
    fn nearest(map: &WindowMap<'_>, mono_mz: f64) -> Option<u16> {
        map.holding(mono_mz, [(mono_mz, mono_mz)], ANY_MOBILITY, 0)
            .map(|(primary, _)| primary)
    }

    fn windows(bounds: &[(f64, f64, f64, f64)], mobility: MobilityAxis) -> IndexedTimstofPeaks {
        let groups = bounds
            .iter()
            .map(|&window| {
                (
                    QuadrupoleIsolationScheme::from_xxyy([window].into_iter()),
                    peaks(&[(300.0, 1.0, 1.0, 0)], &[0]),
                )
            })
            .collect();
        index(groups, mobility)
    }

    #[test]
    fn static_group_covers_each_interval_without_filling_gaps() {
        for kind in [
            MobilityAxis::Absent,
            MobilityAxis::Unread(UnreadAxis::FaimsVoltage),
        ] {
            let window = QuadrupoleIsolationScheme::from_xxyy(
                [(490.0, 510.0, 0.0, 0.5), (530.0, 550.0, 1.0, 1.5)].into_iter(),
            );
            let index = index(vec![(window, peaks(&[(300.0, 1.0, 1.0, 0)], &[0]))], kind);
            let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
            assert_eq!(nearest(&map, 500.0), Some(0));
            assert_eq!(nearest(&map, 520.0), None);
            assert_eq!(nearest(&map, 540.0), Some(0));
        }
    }

    #[test]
    fn static_group_uses_the_centre_of_the_merged_interval() {
        let joined = QuadrupoleIsolationScheme::from_xxyy(
            [(490.0, 500.0, 0.5, 0.7), (500.0, 510.0, 0.9, 1.1)].into_iter(),
        );
        let other = QuadrupoleIsolationScheme::from_xxyy([(498.0, 506.0, 0.5, 1.1)].into_iter());
        let groups = [joined, other]
            .into_iter()
            .map(|window| (window, peaks(&[(300.0, 1.0, 1.0, 0)], &[0])))
            .collect();
        let index = index(groups, MobilityAxis::Absent);
        let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
        assert_eq!(nearest(&map, 500.0), Some(0));
        assert_eq!(nearest(&map, 502.0), Some(1));
    }

    #[test]
    fn static_group_projects_sloped_and_polygon_windows() {
        let window = serde_json::from_value(serde_json::json!([
            {"Trapezoid": {"im": [0.8, 1.2], "mz_lo": [500.0, 480.0], "mz_hi": [510.0, 490.0]}},
            {"Polygon": {"exterior": [
                {"x": 530.0, "y": 1.0}, {"x": 550.0, "y": 1.1},
                {"x": 535.0, "y": 1.2}, {"x": 530.0, "y": 1.0}
            ], "interiors": []}}
        ]))
        .unwrap();
        let index = index(
            vec![(window, peaks(&[(300.0, 1.0, 1.0, 0)], &[0]))],
            MobilityAxis::Absent,
        );
        let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
        for mz in [480.0, 495.0, 510.0, 530.0, 540.0, 550.0] {
            assert_eq!(nearest(&map, mz), Some(0));
        }
        assert_eq!(nearest(&map, 520.0), None);
    }

    #[test]
    fn mobility_band_crossing_two_intervals_counts_the_group_once() {
        let window = QuadrupoleIsolationScheme::from_xxyy(
            [(490.0, 510.0, 0.5, 0.7), (530.0, 550.0, 0.9, 1.1)].into_iter(),
        );
        let index = index(
            vec![(window, peaks(&[(300.0, 1.0, 1.0, 0)], &[0]))],
            MobilityAxis::Ook0,
        );
        let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
        let (primary, groups) = map.holding(520.0, [(495.0, 545.0)], (0.4, 1.2), 0).unwrap();
        assert_eq!(primary, 0);
        assert_eq!(groups.as_slice(), &[0]);
        assert!(
            map.holding(520.0, [(515.0, 525.0)], (0.4, 1.2), 0)
                .is_none()
        );
    }

    #[test]
    fn static_group_prefers_nearest_centre_then_id() {
        let index = windows(
            &[
                (400.0, 500.0, 0.0, 2.0),
                (480.0, 520.0, 0.0, 2.0),
                (450.0, 550.0, 0.0, 2.0),
                (450.0, 550.0, 0.0, 2.0),
                (490.0, 530.0, 0.0, 2.0),
            ],
            MobilityAxis::Absent,
        );
        let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
        // 505: groups 1-4 contain it, 1-3 centred at 500 tie with 4 (510).
        assert_eq!(nearest(&map, 505.0), Some(1));
        // 515: group 4 (centre 510) is nearest.
        assert_eq!(nearest(&map, 515.0), Some(4));
        // 420: only group 0.
        assert_eq!(nearest(&map, 420.0), Some(0));
        assert_eq!(nearest(&map, 600.0), None);
    }

    #[test]
    fn an_uneven_tolerance_does_not_move_the_precursor() {
        let index = windows(
            &[(490.0, 510.0, 0.0, 2.0), (496.0, 516.0, 0.0, 2.0)],
            MobilityAxis::Absent,
        );
        let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
        // 501 is nearer to 500 than to 506; the middle of its band, 504.5, is not.
        let (primary, _) = map
            .holding(501.0, [(501.0, 508.0)], ANY_MOBILITY, 0)
            .unwrap();
        assert_eq!(primary, 0);
    }

    #[test]
    fn a_mobility_run_picks_the_widest_projection_and_lists_every_overlap() {
        let mut bounds = vec![
            (490.0, 510.0, 0.90, 1.00),
            (490.0, 510.0, 0.95, 1.10),
            (490.0, 510.0, 1.05, 1.08),
            (490.0, 510.0, 2.00, 2.10),
        ];
        let index = windows(&bounds, MobilityAxis::Ook0);
        let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
        // Query mobility 0.92-1.07: overlaps groups 0 (0.08), 1 (0.12), 2 (0.02).
        let (primary, groups) = map
            .holding(500.0, [(499.0, 501.0)], (0.92, 1.07), 0)
            .unwrap();
        assert_eq!(primary, 1);
        assert_eq!(groups.as_slice(), &[0, 1, 2]);
        assert!(
            map.holding(500.0, [(499.0, 501.0)], (1.50, 1.60), 0)
                .is_none()
        );

        bounds.truncate(3);
        bounds.extend([(490.0, 510.0, 0.80, 1.20); 2]);
        let index = windows(&bounds, MobilityAxis::Ook0);
        let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
        let (primary, groups) = map
            .holding(500.0, [(499.0, 501.0)], (0.92, 1.07), 0)
            .unwrap();
        assert_eq!((primary, groups.len()), (3, 5));
    }

    #[test]
    fn alternating_window_sets_score_every_apex_against_rivals_from_both() {
        let library = library(&[[1.0, 0.0, 0.0, 0.0], [2.0, 0.5, 0.5, 0.5]], &[1.0; 2]);
        let flats: Vec<_> = library.geometry().flats().collect();
        let window =
            |lo, hi| QuadrupoleIsolationScheme::from_xxyy([(lo, hi, 0.0, 2.0)].into_iter());
        let rts = [0, 100, 200, 300];
        // Both windows hold the 500 m/z precursors. The nearest-centred one is
        // acquired in even cycles only, the other in odd ones.
        let even = peaks(&[], &rts).with_frame_presence(vec![true, false, true, false]);
        let odd = peaks(
            &[
                (300.0, 4.0, 1.0, 1),
                (400.0, 1.0, 1.0, 1),
                (500.0, 1.0, 1.0, 1),
                (600.0, 1.0, 1.0, 1),
            ],
            &rts,
        )
        .with_frame_presence(vec![false, true, false, true]);
        let scorer = Scorer {
            index: index(
                vec![(window(490.0, 510.0), even), (window(498.0, 518.0), odd)],
                MobilityAxis::Absent,
            ),
            fragmented_range: (490.0, 518.0).try_into().unwrap(),
            scoring: crate::scoring::params::ScoringParams::default(),
        };
        let tolerance = timsquery::Tolerance {
            ms2: ABS,
            ..Default::default()
        };
        let bounds = QueryBounds::broad(
            &tolerance,
            scorer.index.mobility_axis(),
            scorer.index.ms1_cycle_mapping(),
        );
        let run = scorer.prepare_scan_fit(&bounds).unwrap();
        for rival_apex in 0..4 {
            let mut rows = [(0, 1, 1.0), (1, rival_apex, 2.0)].map(|(row, apex, score)| {
                let flat = flats[row];
                let mut candidate = ScoredCandidate::new(ScoringFields::sample_default());
                candidate.scoring.primary.main_score = score;
                candidate.scan_context = run.context(&library.item_at(flat), flat, 0, apex, 1.9);
                candidate
            });
            run.score(&mut rows, &library).unwrap();
            assert_scores(rows[0].scoring.shadow, [0.0, 0.0, 1.0]);
        }
    }

    #[test]
    fn a_dropped_scan_keeps_the_other_window_set() {
        let window =
            |lo, hi| QuadrupoleIsolationScheme::from_xxyy([(lo, hi, 0.0, 2.0)].into_iter());
        let rts = [0, 100, 200, 300];
        let even = peaks(&[], &rts).with_frame_presence(vec![true, false, true, false]);
        // The scan of cycle 3 was dropped.
        let odd = peaks(&[], &rts).with_frame_presence(vec![false, true, false, false]);
        let index = index(
            vec![(window(490.0, 510.0), even), (window(498.0, 518.0), odd)],
            MobilityAxis::Absent,
        );
        let map = WindowMap::new(&index, &before_calibration(&index)).unwrap();
        let groups = |apex| {
            let (primary, groups) = map
                .holding(500.0, [(500.0, 500.0)], ANY_MOBILITY, apex)
                .unwrap();
            (primary, groups.to_vec())
        };
        assert_eq!(groups(0), (0, vec![0, 1]));
        assert_eq!(groups(1), (1, vec![0, 1]));
        assert_eq!(groups(2), (0, vec![0, 1]));
        // No window was acquired at the apex: fall back to the nearest centre.
        assert_eq!(groups(3), (0, vec![0, 1]));
    }

    #[test]
    fn the_window_follows_the_fitted_primary_window() {
        let library = library(&[[1.0, 0.5, 0.5, 0.5]], &[1.0]);
        let flat = library.geometry().flats().next().unwrap();
        let query = library.item_at(flat);
        let scorer = Scorer {
            index: windows(
                &[(490., 510., 0.95, 1.05), (490., 510., 1.15, 1.25)],
                MobilityAxis::Ook0,
            ),
            fragmented_range: (490.0, 510.0).try_into().unwrap(),
            scoring: crate::scoring::params::ScoringParams::default(),
        };
        let tolerance = timsquery::Tolerance::default();
        let cycles = scorer.index.ms1_cycle_mapping();
        let bounds = QueryBounds::whole_run(MobilityFit::at(1.2), &tolerance, cycles);
        let run = scorer.prepare_scan_fit(&bounds).unwrap();
        let context = run.context(&query, flat, 0, 0, 1.).unwrap();
        assert_eq!(context.group, 1);
        let range = bounds.primary_mobility(&query).window_f16().unwrap();
        assert_eq!(
            context.mobility,
            [range.start().to_f32(), range.end().to_f32()]
        );
    }

    /// Scores `peptides` (name, main score), all with their apex in cycle
    /// `apex`, in a run of two alternating windows. A and B are real, B passes
    /// only the first window. C has two ions of each and nothing of its own. D
    /// has two ions around A's first and a stray peak on the lower one.
    fn score_alternating(peptides: &[(char, f32)], apex: usize) -> Vec<ScoredCandidate> {
        let ions = |names: [(&str, f64); 4]| {
            names.map(|(name, mz)| (timsquery::IonAnnot::try_from(name).unwrap(), mz))
        };
        let a = ions([("y3", 300.0), ("y4", 310.0), ("y5", 320.0), ("y6", 330.0)]);
        let b = ions([("y3", 400.0), ("y4", 410.0), ("y5", 420.0), ("y6", 430.0)]);
        let c = ions([("y3", 300.0), ("y4", 310.0), ("y5", 400.0), ("y6", 410.0)]);
        let d = ions([
            ("y3", 299.991),
            ("y4", 300.003),
            ("y5", 400.0),
            ("y6", 410.0),
        ]);
        let mut builder =
            TargetColumnsBuilder::with_capabilities(TargetCapabilities::default_diann());
        for (name, _) in peptides {
            let (precursor_mz, frags) = match name {
                'A' => (500.0, &a),
                'B' => (492.0, &b),
                'C' => (500.0, &c),
                'D' => (500.0, &d),
                _ => unreachable!("four peptides"),
            };
            builder.push_row(Row {
                precursor_mz,
                charge: 2,
                mobility: Some(1.0),
                frags,
                ..Default::default()
            });
        }
        let library = ReferenceLibrary::try_from(TargetTable::Mzpaf {
            geom: builder.seal(DecoyPolicy::Never).unwrap(),
            frag_intens: Some(vec![1.0; 4 * peptides.len()]),
        })
        .unwrap();

        let rts = [0, 100, 200, 300, 400];
        let signal_a = [5.0, 15.0, 25.0, 15.0, 5.0];
        let signal_b = [11.0, 0.0, 17.0, 0.0, 11.0];
        let window = |parity: usize| {
            let mut found = vec![(299.985, 7.0, 1.0, parity as u32 + 2)];
            for cycle in (parity..5).step_by(2) {
                found.extend(a.map(|(_, mz)| (mz as f32, signal_a[cycle], 1.0, cycle as u32)));
                if parity == 0 {
                    found.extend(b.map(|(_, mz)| (mz as f32, signal_b[cycle], 1.0, cycle as u32)));
                }
            }
            peaks(&found, &rts)
                .with_frame_presence((0..5).map(|cycle| cycle % 2 == parity).collect())
        };
        let quadrupole =
            |low, high| QuadrupoleIsolationScheme::from_xxyy([(low, high, 0.0, 2.0)].into_iter());
        let ms1: Vec<_> = (0..5)
            .map(|cycle| IndexedPeak {
                mz: 500.0,
                intensity: signal_a[cycle],
                mobility_ook0: f16::ONE,
                cycle_index: MS1CycleIndex::new(cycle as u32),
            })
            .collect();
        let (ms1, _) = IndexedPeakGroup::testing_new(ms1, CycleToRTMapping::new(rts.to_vec()), 4);
        let scorer = Scorer {
            index: IndexedTimstofPeaks::from_parts(
                ms1,
                vec![
                    (quadrupole(490.0, 510.0), window(0)),
                    (quadrupole(498.0, 518.0), window(1)),
                ],
            )
            .with_mobility_axis(MobilityAxis::Absent),
            fragmented_range: (490.0, 518.0).try_into().unwrap(),
            scoring: crate::scoring::params::ScoringParams::default(),
        };
        let tolerance = timsquery::Tolerance {
            ms2: ABS,
            ..Default::default()
        };
        let bounds = QueryBounds::broad(
            &tolerance,
            scorer.index.mobility_axis(),
            scorer.index.ms1_cycle_mapping(),
        );
        let run = scorer.prepare_scan_fit(&bounds).unwrap();
        let mut rows: Vec<_> = library
            .geometry()
            .flats()
            .zip(peptides)
            .map(|(flat, &(_, main_score))| {
                let mut candidate = ScoredCandidate::new(ScoringFields::sample_default());
                candidate.scoring.primary.main_score = main_score;
                candidate.scoring.scan_fit = ScanFitScores::default();
                candidate.scan_context = run.context(&library.item_at(flat), flat, 0, apex, 1.9);
                candidate
            })
            .collect();
        run.score(&mut rows, &library).unwrap();
        rows
    }

    #[test]
    fn the_pool_is_subtracted_from_a_peptide_outside_it() {
        let mut peptides = vec![('A', 10.0); sparse::MAX_COLUMNS];
        peptides.push(('C', 1.0));
        let rows = score_alternating(&peptides, 2);
        let [pooled, outside] = [&rows[0], &rows[peptides.len() - 1]];
        // Copies of one spectrum are not each other's rivals.
        for row in &rows[..peptides.len() - 1] {
            assert_scores(row.scoring.shadow, [1.0, 1.0, 0.0]);
        }
        assert!(!pooled.scoring.scan_fit.scan_fit_share.is_nan());
        assert!(outside.scoring.scan_fit.scan_fit_share.is_nan());
        // Two ions of 25 go to A, two of 17 stay.
        let kept = 34.0 / 84.0;
        assert_scores(outside.scoring.shadow, [0.5f32.sqrt(), kept, 0.5]);
    }

    #[test]
    fn a_rival_ion_between_two_of_a_peptide_is_subtracted_once() {
        let mut peptides = vec![('A', 10.0); sparse::MAX_COLUMNS];
        peptides.push(('D', 1.0));
        let rows = score_alternating(&peptides, 2);
        // Left: the stray 7 and the two 17 of B. Only the 25 of A is gone.
        let cosine = 41.0 / (2.0 * 627.0f32.sqrt());
        assert_scores(
            rows[peptides.len() - 1].scoring.shadow,
            [cosine, 41.0 / 66.0, 0.25],
        );
    }

    #[test]
    fn a_lookalike_gets_nothing_from_the_scans_two_peptides_explain() {
        let rows = score_alternating(&[('A', 1.0), ('B', 2.0), ('C', 3.0)], 2);
        let [a, b, c] = [0, 1, 2].map(|row| rows[row].scoring.scan_fit);
        // Shares of all the fitted signal in the scans that hold the peptide.
        assert!((a.scan_fit_share - 260.0 / 416.0).abs() < 1e-3, "{a:?}");
        assert!((b.scan_fit_share - 156.0 / 296.0).abs() < 1e-3, "{b:?}");
        assert_eq!(c.scan_fit_share, 0.0, "{c:?}");
        assert_eq!([a, b, c].map(|row| row.scan_fit_scans), [5.0, 3.0, 5.0]);
        assert_eq!([a, b, c].map(|row| row.scan_fit_kept), [1.0, 1.0, 0.0]);
        assert_eq!([a, b, c].map(|row| row.scan_fit_shared), [0.0, 0.0, 1.0]);
        assert!(a.scan_fit_cosine > 0.999 && b.scan_fit_cosine > 0.999);
        assert_eq!(c.scan_fit_cosine, 0.0);
        assert!(a.scan_fit_ms1_corr > 0.999, "{a:?}");
        assert_eq!(a.scan_fit_apex_shift, 0.0);
        assert_scores(rows[0].scoring.shadow, [1.0, 1.0, 0.0]);
        assert_scores(rows[1].scoring.shadow, [1.0, 1.0, 0.0]);
        assert_scores(rows[2].scoring.shadow, [0.0, 0.0, 1.0]);
    }

    #[test]
    fn the_leftover_is_read_from_the_nearest_cycle_when_the_apex_was_not_acquired() {
        let rows = score_alternating(&[('B', 1.0)], 1);
        assert_scores(rows[0].scoring.shadow, [1.0, 1.0, 0.0]);
    }

    #[test]
    fn peptides_far_apart_in_mobility_do_not_compete() {
        let subject = |rival_mobility: f32| {
            let mobility = [1.02, rival_mobility];
            let library = library(&[[1.0, 0.0, 0.0, 0.0], [2.0, 0.5, 0.5, 0.5]], &mobility);
            let window =
                QuadrupoleIsolationScheme::from_xxyy([(490.0, 510.0, 0.5, 1.6)].into_iter());
            let found = peaks(
                &[
                    (300.0, 4.0, 1.02, 1),
                    (400.0, 1.0, 1.02, 1),
                    (500.0, 1.0, 1.02, 1),
                    (600.0, 1.0, 1.02, 1),
                ],
                &[0, 100, 200],
            );
            let scorer = Scorer {
                index: index(vec![(window, found)], MobilityAxis::Ook0),
                fragmented_range: (490.0, 510.0).try_into().unwrap(),
                scoring: crate::scoring::params::ScoringParams::default(),
            };
            let tolerance = timsquery::Tolerance {
                ms2: ABS,
                ..Default::default()
            };
            let bounds = QueryBounds::broad(
                &tolerance,
                scorer.index.mobility_axis(),
                scorer.index.ms1_cycle_mapping(),
            );
            let run = scorer.prepare_scan_fit(&bounds).unwrap();
            let mut rows: Vec<_> = library
                .geometry()
                .flats()
                .zip(mobility)
                .zip([1.0, 2.0])
                .map(|((flat, mobility), main_score)| {
                    let mut candidate = ScoredCandidate::new(ScoringFields::sample_default());
                    candidate.scoring.primary.main_score = main_score;
                    candidate.mobility = Some(MobilityScores {
                        obs_mobility: mobility,
                        ..MobilityScores::sample_default()
                    });
                    candidate.scan_context = run.context(&library.item_at(flat), flat, 0, 1, 1.0);
                    candidate
                })
                .collect();
            run.score(&mut rows, &library).unwrap();
            rows[0].scoring.shadow
        };
        assert_scores(subject(1.02), [0.0, 0.0, 1.0]);
        assert_scores(subject(1.42), [1.0, 1.0, 0.0]);
    }
}
