//! Thin wrapper over the real `timsseek` trace fill, finder and apex
//! measurement: the same fill, [`profile_argmax`] pick and [`measure_apex`]
//! main scoring runs on an extraction, with smoothing off.
//!
//! No reimplementation: `TraceBuffers`, `ElutionTraces`, `Pick` and
//! `ApexBlocks` are the exact types the CLI pipeline uses.

use timsseek::scoring::apex_finding::{
    ApexBlocks,
    ApexScratch,
    Extraction,
    Located,
    Pick,
    measure_apex,
    profile_argmax,
};
use timsseek::scoring::traces::{
    ElutionTraces,
    Smoothing,
    TraceBuffers,
    TraceSpec,
};

/// Caller-owned scratch, reused across extractions like a production worker.
pub struct SimScorer {
    traces: TraceBuffers,
    apex: ApexScratch,
}

impl SimScorer {
    /// Scratch for extractions of up to `n_cycles` cycles and `max_frags`
    /// fragment rows.
    #[must_use]
    pub fn new(n_cycles: usize, max_frags: usize) -> Self {
        Self {
            traces: TraceBuffers::new(TraceSpec::new(Smoothing::Off), n_cycles, max_frags),
            apex: ApexScratch::new(max_frags),
        }
    }
}

/// The pick and the blocks measured there.
pub struct Measured {
    pub pick: Pick,
    pub apex: ApexBlocks,
}

/// Everything the UI needs after scoring one synthetic extraction.
pub struct ScoreResult {
    /// The per-cycle traces (cosine/scribe/lazyscore/...).
    pub traces: ElutionTraces,
    pub pick: Pick,
    pub apex: ApexBlocks,
}

fn measure(
    scorer: &mut SimScorer,
    extraction: &Extraction<String>,
    rt_mapper: &dyn Fn(usize) -> u32,
    keep_traces: bool,
) -> Result<(Measured, Option<ElutionTraces>), String> {
    let located = Located::new(scorer.traces.fill(extraction), profile_argmax, rt_mapper)
        .map_err(|e| format!("no apex: {e:?}"))?;
    let apex = measure_apex(&located, &mut scorer.apex)
        .map_err(|e| format!("measure_apex failed: {e:?}"))?;
    let traces = keep_traces.then(|| located.traces().clone());
    Ok((
        Measured {
            pick: *located.pick(),
            apex,
        },
        traces,
    ))
}

/// Fill, pick and measure on a CALLER-OWNED scorer, without cloning the
/// traces. The allocation-free hot path used by the sensitivity bench.
pub fn run_with(
    scorer: &mut SimScorer,
    extraction: &Extraction<String>,
    rt_mapper: &dyn Fn(usize) -> u32,
) -> Result<Measured, String> {
    measure(scorer, extraction, rt_mapper, false).map(|(measured, _)| measured)
}

/// Fill, pick and measure `extraction` on a fresh scorer, cloning the traces
/// for display. Convenience for the interactive app.
///
/// `rt_mapper` maps a global cycle index to retention time in ms, exactly as
/// the pipeline supplies it.
pub fn run(
    extraction: &Extraction<String>,
    rt_mapper: &dyn Fn(usize) -> u32,
) -> Result<ScoreResult, String> {
    let n_cycles = extraction.chromatograms.num_cycles();
    let max_frags = extraction.chromatograms.fragments.num_ions().max(1);
    let mut scorer = SimScorer::new(n_cycles, max_frags);
    let (Measured { pick, apex }, traces) = measure(&mut scorer, extraction, rt_mapper, true)?;
    Ok(ScoreResult {
        traces: traces.expect("kept"),
        pick,
        apex,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sim::{
        RandomPeaks,
        SimParams,
        build,
    };

    /// `SimParams::default()` with the noise/interference knobs a test picks.
    fn params(noise_floor: f32, apex_cycle: f32) -> SimParams {
        SimParams {
            noise_floor,
            apex_cycle,
            random_peaks: RandomPeaks {
                enabled: false,
                ..Default::default()
            },
            ..Default::default()
        }
    }

    #[test]
    fn clean_peak_is_picked_at_the_configured_apex() {
        let p = params(0.0, 30.0);
        let data = build(&p);
        let map = p.rt_mapper();
        let res = run(&data.extraction, &map).unwrap();
        assert!((res.pick.cycle() as i64 - 30).abs() <= 2);
        assert_eq!(res.traces.len(), p.n_cycles);
        assert_eq!(res.apex.retention_time_ms, res.pick.retention_time_ms());
    }

    #[test]
    fn reused_scorer_measures_like_a_fresh_one() {
        let p = params(0.05, 30.0);
        let other = build(&params(0.05, 60.0));
        let data = build(&p);
        let map = p.rt_mapper();
        let fresh = run(&data.extraction, &map).unwrap();
        let mut scorer = SimScorer::new(
            p.n_cycles,
            data.extraction.chromatograms.fragments.num_ions(),
        );
        run_with(&mut scorer, &other.extraction, &map).unwrap();
        let reused = run_with(&mut scorer, &data.extraction, &map).unwrap();
        assert_eq!(reused.pick.cycle(), fresh.pick.cycle());
        assert_eq!(
            reused.apex.primary.main_score.to_bits(),
            fresh.apex.primary.main_score.to_bits()
        );
    }

    #[test]
    fn empty_transition_lowers_score() {
        // With realistic noise (>0) an absent fragment's row is noise, so it
        // survives pruning and stays expected -> it should score lower than
        // the fully-observed case (coverage/cosine penalty).
        let base = params(0.1, 30.0);

        let clean = build(&base);
        let map = base.rt_mapper();
        let clean_score = run(&clean.extraction, &map)
            .unwrap()
            .apex
            .primary
            .main_score;

        let mut dropped = base.clone();
        dropped.real_fragments[0].obs_scale = 0.0; // top fragment goes missing
        let d = build(&dropped);
        let dropped_score = run(&d.extraction, &map).unwrap().apex.primary.main_score;

        assert!(
            dropped_score < clean_score,
            "dropped={dropped_score:e} clean={clean_score:e}"
        );
    }
}
