//! The mobility of one calibrant, read over every mobility that was searched.

use timsquery::models::aggregators::spectrum_agg::MatchedPeak;

/// Finds the mobility peak that a calibrant's ions share.
///
/// Nothing is calibrated yet, so the peaks span the whole isolation window, and
/// other ions fill what the calibrant leaves empty. Their mean lies between the
/// calibrant and the middle of the window. This keeps the narrowest interval with
/// half of the intensity, and repeats within it (the half-sample mode):
///
/// ```text
/// intensity       ▂▁▂▁▁▂▁▂▁▁▂▃▆█▅▂
/// round 1                    [---]
/// round 2                     [-]
/// ```
#[derive(Debug, Default)]
pub(crate) struct MobilityPeak {
    /// Of one calibrant; cleared and reused for the next.
    peaks: Vec<WeightedPeak>,
    ion_intensities: Vec<f64>,
}

#[derive(Debug, Clone, Copy)]
struct WeightedPeak {
    ion_mz: f64,
    mobility: f64,
    weight: f64,
}

impl MobilityPeak {
    pub(crate) fn clear(&mut self) {
        self.peaks.clear();
    }

    pub(crate) fn add(&mut self, peak: MatchedPeak) {
        if peak.intensity > 0.0 && peak.mobility_ook0 > 0.0 {
            self.peaks.push(WeightedPeak {
                ion_mz: peak.reference_mz,
                mobility: f64::from(peak.mobility_ook0),
                weight: f64::from(peak.intensity),
            });
        }
    }

    /// `None` when fewer than `min_ions` ions were seen.
    pub(crate) fn center(&mut self, min_ions: usize) -> Option<f64> {
        assert!(min_ions > 0);
        self.cap_ion_intensities(min_ions)?;
        self.peaks
            .sort_unstable_by(|a, b| a.mobility.total_cmp(&b.mobility));
        let mut kept = self.peaks.as_slice();
        while let Some(half) = narrowest_half(kept)
            && half.len() < kept.len()
        {
            kept = half;
        }
        let weight: f64 = kept.iter().map(|peak| peak.weight).sum();
        let moment: f64 = kept.iter().map(|peak| peak.weight * peak.mobility).sum();
        Some(moment / weight)
    }

    /// Scales each ion down to the lower median intensity of the ions, which
    /// limits what one intense contaminant can do.
    fn cap_ion_intensities(&mut self, min_ions: usize) -> Option<()> {
        self.peaks
            .sort_unstable_by(|a, b| a.ion_mz.total_cmp(&b.ion_mz));
        let same_ion = |a: &WeightedPeak, b: &WeightedPeak| a.ion_mz == b.ion_mz;
        let intensities = &mut self.ion_intensities;
        intensities.clear();
        intensities.extend(
            self.peaks
                .chunk_by(same_ion)
                .map(|ion| ion.iter().map(|peak| peak.weight).sum::<f64>()),
        );
        if intensities.len() < min_ions {
            return None;
        }
        intensities.sort_unstable_by(f64::total_cmp);
        let cap = intensities[(intensities.len() - 1) / 2];
        for ion in self.peaks.chunk_by_mut(same_ion) {
            let intensity: f64 = ion.iter().map(|peak| peak.weight).sum();
            for peak in ion {
                peak.weight *= (cap / intensity).min(1.0);
            }
        }
        Some(())
    }
}

/// The narrowest run of `peaks`, sorted by mobility, with half of their weight.
/// `None` once they share one mobility or are too few to tell.
fn narrowest_half(peaks: &[WeightedPeak]) -> Option<&[WeightedPeak]> {
    let (first, last) = (peaks.first()?, peaks.last()?);
    if peaks.len() < 3 || first.mobility == last.mobility {
        return None;
    }
    let half = peaks.iter().map(|peak| peak.weight).sum::<f64>() / 2.0;
    let mut narrowest = peaks;
    let mut narrowest_width = last.mobility - first.mobility;
    let mut weight = 0.0;
    let mut start = 0;
    for (end, peak) in peaks.iter().enumerate() {
        weight += peak.weight;
        while start < end && weight - peaks[start].weight >= half {
            weight -= peaks[start].weight;
            start += 1;
        }
        let width = peak.mobility - peaks[start].mobility;
        if weight >= half && width < narrowest_width {
            narrowest_width = width;
            narrowest = &peaks[start..=end];
        }
    }
    Some(narrowest)
}

#[cfg(test)]
mod tests {
    use timsquery::models::aggregators::spectrum_agg::MsLevel;

    use super::*;

    fn center(peaks: impl IntoIterator<Item = (f64, f32, f32)>, min_ions: usize) -> Option<f64> {
        let mut found = MobilityPeak::default();
        for (reference_mz, mobility_ook0, intensity) in peaks {
            found.add(MatchedPeak {
                level: MsLevel::Ms2,
                reference_mz,
                mz: reference_mz as f32,
                mobility_ook0,
                intensity,
            });
        }
        found.center(min_ions)
    }

    /// Three fragments that peak at 0.95.
    fn calibrant() -> impl Iterator<Item = (f64, f32, f32)> {
        [300.0, 400.0, 500.0].into_iter().flat_map(|mz| {
            [
                (0.94, 40.0),
                (0.945, 80.0),
                (0.95, 100.0),
                (0.955, 80.0),
                (0.96, 40.0),
            ]
            .map(|(mobility, intensity)| (mz, mobility, intensity))
        })
    }

    #[test]
    fn ions_elsewhere_in_the_window_do_not_pull_the_center() {
        // As much intensity again, spread over 0.70-0.93: the mean is 0.88.
        let others = (0..48_u8).map(|i| {
            let mz = 300.0 + 100.0 * f64::from(i % 3);
            (mz, 0.70 + 0.005 * f32::from(i), 21.0)
        });
        let found = center(calibrant().chain(others), 3).unwrap();
        assert!((found - 0.95).abs() < 0.005, "{found}");
    }

    #[test]
    fn one_intense_contaminant_does_not_decide() {
        let found = center(calibrant().chain([(600.0, 0.80, 1e6)]), 3).unwrap();
        assert!((found - 0.95).abs() < 0.005, "{found}");
    }

    #[test]
    fn two_of_three_peaks_outvote_the_third() {
        let peaks = [(300.0, 1.0, 5.0), (400.0, 1.0, 5.0), (500.0, 1.125, 5.0)];
        assert_eq!(center(peaks, 3), Some(1.0));
    }

    #[test]
    fn too_few_ions_give_none_and_one_mobility_gives_itself() {
        assert_eq!(center([(300.0, 0.9, 5.0), (400.0, 0.9, 5.0)], 3), None);
        assert_eq!(center([], 1), None);
        let same = (0..8).map(|i| (300.0 + f64::from(i), 0.875, 5.0));
        assert_eq!(center(same, 3), Some(0.875));
    }
}
