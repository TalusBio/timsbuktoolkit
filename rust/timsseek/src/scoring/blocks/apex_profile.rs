//! Agreement of individual ion traces around an already selected apex.
//! Reuse the pruned chromatograms. Only observed cycles contribute to the floor.

use crate::scoring::apex_finding::Extraction;
use timsquery::traits::KeyLike;
use timsseek_macros::ScoreBlock;

const RADIUS: usize = 7;
const CYCLES: usize = 2 * RADIUS + 1;
type Trace = [f64; CYCLES];

#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct ApexProfile {
    #[feat(raw)]
    pub profile_ms1_cosine: f32,
    #[feat(raw)]
    pub profile_mono_cosine: f32,
    #[feat(raw)]
    pub profile_isotope_cosine: f32,
    #[feat(raw)]
    pub profile_fragment_coincidence: f32,
    #[feat(raw)]
    pub profile_fragment_centrality: f32,
    #[feat(raw)]
    pub profile_fragment_concentration: f32,
    #[feat(raw)]
    pub profile_fragment_strength: f32,
    #[feat(raw)]
    pub profile_fragment_cosine: f32,
    #[feat(raw)]
    pub profile_precursor_area: f32,
    #[feat(raw)]
    pub profile_envelope_cosine: f32,
    /// Sum of fragment log ranks against their own local background.
    #[feat(raw)]
    pub fragment_intensity_rank: f32,
    /// How rarely the apex fragments occur away from the peak.
    #[feat(raw)]
    pub fragment_rarity: f32,
}

fn ratio(numerator: f64, denominator: f64) -> f64 {
    if denominator == 0.0 {
        0.0
    } else {
        numerator / denominator
    }
}

fn dot(a: &Trace, b: &Trace) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn cosine(a: &Trace, b: &Trace) -> f32 {
    ratio(dot(a, b), (dot(a, a) * dot(b, b)).sqrt()) as f32
}

fn center(trace: &Trace) -> f64 {
    trace[RADIUS - 2..=RADIUS + 2].iter().sum()
}

#[derive(Default)]
struct IonGroup {
    // Sum of sqrt(prediction * background-corrected intensity) per cycle.
    profile: Trace,
    cross_terms: f64,
    prediction: f64,
    area: f64,
    strength: f64,
    concentration: f64,
}

impl IonGroup {
    /// Return the individual, unweighted trace after local background removal.
    fn add(&mut self, intensities: &[f32], apex: usize, expected: f32) -> Trace {
        assert!(apex < intensities.len());
        let first = apex.saturating_sub(RADIUS);
        let end = (apex + RADIUS + 1).min(intensities.len());
        let offset = RADIUS - (apex - first);
        let mut trace = [0.0; CYCLES];
        let mut edge_sum = 0.0;
        let mut edge_count = 0_u32;
        for (i, &value) in intensities[first..end].iter().enumerate() {
            let slot = offset + i;
            trace[slot] = f64::from(value.max(0.0));
            if slot.abs_diff(RADIUS) >= 5 {
                edge_sum += trace[slot];
                edge_count += 1;
            }
        }
        // Score abundance on the original signal, shape on the residual.
        // Imported predictions can be invalid. Keep the observed area in
        // the spectrum norm, but give such ions no prediction weight.
        let p = if expected.is_finite() && expected > 0.0 {
            f64::from(expected)
        } else {
            0.0
        };
        let area = center(&trace);
        self.prediction += p;
        self.area += area;
        self.strength += (area * p).sqrt();
        self.concentration += p * ratio(area, trace.iter().sum());
        let floor = ratio(edge_sum, f64::from(edge_count));
        for (sum, x) in self.profile.iter_mut().zip(&mut trace) {
            *x = (*x - floor).max(0.0);
            let signal = (*x * p).sqrt();
            // Cross terms of the squared sum exclude self-agreement.
            self.cross_terms += 2.0 * *sum * signal;
            *sum += signal;
        }
        trace
    }

    fn area_cosine(&self) -> f32 {
        ratio(self.strength, (self.prediction * self.area).sqrt()) as f32
    }

    fn coincidence(&self) -> f32 {
        ratio(self.cross_terms, dot(&self.profile, &self.profile)) as f32
    }
}

#[derive(Default)]
struct FragmentRanks {
    intensity: f32,
    rarity: f32,
}

/// Use complete triplets out to ±64 cycles. Skip the central 15 cycles
/// so a shoulder of the same peak does not count as background.
impl FragmentRanks {
    fn add(&mut self, trace: &[f32], apex: usize) {
        assert!(apex < trace.len());
        if apex == 0 || apex + 1 == trace.len() {
            return;
        }
        let area = |group: &[f32]| group.iter().map(|v| f64::from(v.max(0.0))).sum::<f64>();
        let center = area(&trace[apex - 1..=apex + 1]);
        if center == 0.0 {
            return;
        }

        // Anchor triplets to the apex even when extraction clips one edge.
        const GROUPS_PER_SIDE: usize = 19;
        let (_, before) = trace[..apex.saturating_sub(RADIUS)].as_rchunks::<3>();
        let (after, _) = trace[(apex + RADIUS + 1).min(trace.len())..].as_chunks::<3>();
        let left = before.iter().rev().take(GROUPS_PER_SIDE);
        let right = after.iter().take(GROUPS_PER_SIDE);
        let mut n = 0_u8;
        let mut at_least = 0_u8;
        let mut present = 0_u8;
        for group in left.chain(right) {
            let background = area(group);
            n += 1;
            at_least += u8::from(background >= center);
            present += u8::from(background > 0.0);
        }
        if n < 4 {
            return;
        }
        assert!(at_least <= present && present <= n);
        // Include the apex in the rank. Ties count against the fragment.
        let rank = |count: u8| (f32::from(n + 1) / f32::from(count + 1)).ln();
        self.intensity += rank(at_least);
        self.rarity += rank(present);
    }
}

impl ApexProfile {
    pub(crate) fn measure<K: KeyLike>(extraction: &Extraction<K>, apex: usize) -> Self {
        let expected = &extraction.expected_intensities;
        let mut fragments = IonGroup::default();
        let mut ranks = FragmentRanks::default();
        for ((key, _), values) in extraction.chromatograms.fragments.iter_mzs() {
            let prediction = expected.get_fragment(key).expect("fragment prediction");
            fragments.add(values, apex, prediction);
            ranks.add(values, apex);
        }

        let mut precursors = IonGroup::default();
        let mut mono = 0.0;
        let mut isotope = 0.0;
        for ((key, _), values) in extraction.chromatograms.precursors.iter_mzs() {
            if *key < 0 {
                continue;
            }
            let prediction = expected.get_precursor(*key).expect("isotope prediction");
            let trace = precursors.add(values, apex, prediction);
            match *key {
                0 => mono = cosine(&trace, &fragments.profile),
                1 => isotope = cosine(&trace, &fragments.profile),
                _ => {}
            }
        }
        Self {
            profile_ms1_cosine: cosine(&precursors.profile, &fragments.profile),
            profile_mono_cosine: mono,
            profile_isotope_cosine: isotope,
            profile_fragment_coincidence: fragments.coincidence(),
            profile_fragment_centrality: ratio(
                center(&fragments.profile),
                fragments.profile.iter().sum(),
            ) as f32,
            profile_fragment_concentration: ratio(fragments.concentration, fragments.prediction)
                as f32,
            profile_fragment_strength: fragments.strength.ln_1p() as f32,
            profile_fragment_cosine: fragments.area_cosine(),
            profile_precursor_area: precursors.area.ln_1p() as f32,
            profile_envelope_cosine: precursors.area_cosine(),
            fragment_intensity_rank: ranks.intensity,
            fragment_rarity: ranks.rarity,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scoring::apex_finding::tests::extraction;

    #[test]
    fn fragment_rank_counts_ties_but_excludes_the_peak_and_partial_triplets() {
        let mut trace = [0.0; 41];
        trace[19..=21].copy_from_slice(&[1., 2., 1.]);
        trace[0] = 100.; // incomplete triplet
        trace[1] = 4.; // tied
        trace[12] = 1.; // present
        trace[13] = 100.; // inside the guard
        trace[27] = 100.; // inside the guard
        trace[28] = 5.; // stronger
        trace[40] = 100.; // incomplete triplet
        let scores = ApexProfile::measure(&extraction(&trace, &trace), 20);
        assert_eq!(scores.fragment_intensity_rank, 3_f32.ln());
        assert_eq!(scores.fragment_rarity, 2.25_f32.ln());
    }

    #[test]
    fn fragment_rank_requires_a_complete_center_and_four_background_triplets() {
        let mut trace = [0.0; 22];
        trace[1] = 1.;
        let mut ranks = FragmentRanks::default();
        ranks.add(&trace, 0);
        ranks.add(&trace[..20], 1);
        ranks.add(&trace, 20);
        assert_eq!(ranks.intensity, 0.);
        ranks.add(&trace, 1);
        assert_eq!(ranks.intensity, 5_f32.ln());
        assert_eq!(ranks.rarity, ranks.intensity);
    }

    #[test]
    fn separate_floors_leave_aligned_peaks_and_reject_an_offset_peak() {
        let mut fragment = [11.; CYCLES];
        fragment[RADIUS] += 3.;
        let mut precursor = [100.; CYCLES];
        precursor[RADIUS] += 2.;
        let aligned = ApexProfile::measure(&extraction(&fragment, &precursor), RADIUS);
        assert_eq!(aligned.profile_ms1_cosine, 1.);
        assert_eq!(aligned.profile_mono_cosine, 1.);
        assert_eq!(aligned.profile_fragment_coincidence, 0.);
        precursor.swap(RADIUS, RADIUS + 1);
        let offset = ApexProfile::measure(&extraction(&fragment, &precursor), RADIUS);
        assert_eq!(offset.profile_ms1_cosine, 0.);
        assert_eq!(offset.profile_mono_cosine, 0.);
    }

    #[test]
    fn clipped_flat_background_and_empty_evidence() {
        for apex in [0, RADIUS, CYCLES - 1] {
            let flat = ApexProfile::measure(&extraction(&[10.; CYCLES], &[2.; CYCLES]), apex);
            assert_eq!(flat.profile_fragment_centrality, 0.);
            assert_eq!(flat.profile_ms1_cosine, 0.);
        }
        let zero = ApexProfile::measure(&extraction(&[0.], &[0.]), 0);
        assert_eq!(zero.profile_envelope_cosine, 0.);
        assert_eq!(zero.profile_fragment_concentration, 0.);
        assert_eq!(zero.profile_fragment_cosine, 0.);
    }

    #[test]
    fn invalid_predictions_have_zero_weight_but_keep_observed_area() {
        for expected in [-1.0, f32::NAN, f32::INFINITY] {
            let mut ions = IonGroup::default();
            ions.add(&[1.0], 0, 1.0);
            ions.add(&[3.0], 0, expected);
            assert_eq!(ions.area_cosine(), 0.5);
            assert_eq!(ions.coincidence(), 0.0);
            assert_eq!(ions.profile[RADIUS], 1.0);
        }
    }

    #[test]
    fn only_simultaneous_fragments_contribute_cross_terms() {
        let mut ions = IonGroup::default();
        ions.add(&[1., 0.], 0, 1.);
        ions.add(&[1., 0.], 0, 1.);
        assert_eq!(ions.coincidence(), 0.5);
        ions.add(&[0., 1.], 0, 1.);
        assert_eq!(ions.coincidence(), 0.4);
    }
}
