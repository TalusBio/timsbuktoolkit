//! Stage-split kernel benches (checkpoint 0a).
//!
//! Times each per-candidate kernel seam of `timsseek::test_support::kernels`
//! on one fixed extraction of the synthetic run. Each kernel runs in
//! `SAMPLES` samples of a fixed iteration count (sized to about `SAMPLE_TARGET`
//! once, then held), and reports the median, 10th and 90th percentile time per
//! call. Std only: no bench framework is needed for a handful of kernels.
//!
//! ```text
//! cargo bench -p timsseek --features test-support --bench kernels
//! ```
//!
//! - `KERNEL_BENCH_WRITE=<path>` writes the result as the new baseline.
//! - `KERNEL_BENCH_BASELINE=<path>` compares with a baseline and exits 1 on a
//!   regression outside its measured noise: a kernel whose median exceeds
//!   both the baseline's 90th percentile and 1.03x the baseline median.
//!   A kernel absent from the baseline fails, except those in
//!   `NOT_IN_0A_BASELINE`, added after the checked-in baseline was recorded,
//!   which are reported and timed from then on.
//!
//! The checked-in baseline is `benches/kernels_baseline.tsv`. Baselines are
//! per machine: compare runs from the same host only.

use std::hint::black_box;
use std::time::{
    Duration,
    Instant,
};

use timsseek::test_support::kernels::KernelFixture;

const SAMPLES: usize = 41;
const SAMPLE_TARGET: Duration = Duration::from_millis(5);
const WARMUP: Duration = Duration::from_millis(200);
/// A kernel regresses only beyond both its baseline p90 and this ratio.
const REGRESSION_RATIO: f64 = 1.03;
/// Kernels added after the checked-in 0a baseline was recorded: missing from
/// a baseline, they are reported, not failed. Any other missing kernel fails,
/// so a renamed or dropped seam cannot pass unnoticed.
const NOT_IN_0A_BASELINE: [&str; 1] = ["project_lanes_filtered"];

type Kernel = fn(&mut KernelFixture);

const KERNELS: [(&str, Kernel); 9] = [
    ("fill_calibrant", |f| f.fill_calibrant()),
    ("fill_main", |f| f.fill_main()),
    ("find_calibrant", |f| {
        black_box(f.find_calibrant());
    }),
    ("find_main", |f| {
        black_box(f.find_main());
    }),
    ("measure_apex", |f| {
        black_box(f.measure_apex());
    }),
    ("spectral_requery", |f| f.spectral_requery()),
    ("spectral_blocks", |f| {
        black_box(f.spectral_blocks());
    }),
    ("project_lanes", |f| {
        black_box(f.project_lanes());
    }),
    ("project_lanes_filtered", |f| {
        black_box(f.project_lanes_filtered());
    }),
];

struct Timing {
    name: &'static str,
    median_ns: f64,
    p10_ns: f64,
    p90_ns: f64,
    iterations: u64,
}

fn main() {
    let mut fixture = KernelFixture::new();
    eprintln!(
        "fixture: main extraction {} cycles, calibrant extraction {} cycles",
        fixture.main_cycles(),
        fixture.calibrant_cycles()
    );
    let timings: Vec<Timing> = KERNELS
        .iter()
        .map(|&(name, kernel)| time_kernel(name, kernel, &mut fixture))
        .collect();

    let mut text = String::from("kernel\tmedian_ns\tp10_ns\tp90_ns\titerations\n");
    for timing in &timings {
        text.push_str(&format!(
            "{}\t{:.1}\t{:.1}\t{:.1}\t{}\n",
            timing.name, timing.median_ns, timing.p10_ns, timing.p90_ns, timing.iterations
        ));
    }
    print!("{text}");
    if let Some(path) = std::env::var_os("KERNEL_BENCH_WRITE") {
        std::fs::write(&path, &text).expect("baseline path is writable");
    }
    if let Some(path) = std::env::var_os("KERNEL_BENCH_BASELINE") {
        let baseline = std::fs::read_to_string(&path).expect("baseline is readable");
        let regressions = regressions(&baseline, &timings);
        if !regressions.is_empty() {
            eprintln!("kernel regressions: {regressions:#?}");
            std::process::exit(1);
        }
        eprintln!("no kernel regression against {}", path.to_string_lossy());
    }
}

fn time_kernel(name: &'static str, kernel: Kernel, fixture: &mut KernelFixture) -> Timing {
    let warmup_end = Instant::now() + WARMUP;
    let mut calls = 0u64;
    while Instant::now() < warmup_end {
        kernel(fixture);
        calls += 1;
    }
    let per_call = WARMUP.as_secs_f64() / calls.max(1) as f64;
    let iterations = ((SAMPLE_TARGET.as_secs_f64() / per_call) as u64).max(1);
    let mut samples_ns: Vec<f64> = Vec::with_capacity(SAMPLES);
    for _ in 0..SAMPLES {
        let start = Instant::now();
        for _ in 0..iterations {
            kernel(fixture);
        }
        samples_ns.push(start.elapsed().as_nanos() as f64 / iterations as f64);
    }
    samples_ns.sort_by(f64::total_cmp);
    let at = |quantile: f64| samples_ns[((SAMPLES - 1) as f64 * quantile).round() as usize];
    Timing {
        name,
        median_ns: at(0.5),
        p10_ns: at(0.1),
        p90_ns: at(0.9),
        iterations,
    }
}

fn regressions(baseline: &str, timings: &[Timing]) -> Vec<String> {
    let mut out = Vec::with_capacity(timings.len());
    for timing in timings {
        let Some(line) = baseline
            .lines()
            .find(|line| line.split('\t').next() == Some(timing.name))
        else {
            if NOT_IN_0A_BASELINE.contains(&timing.name) {
                eprintln!("{}: not in the baseline (added after 0a)", timing.name);
            } else {
                out.push(format!("{}: missing from the baseline", timing.name));
            }
            continue;
        };
        let fields: Vec<f64> = line
            .split('\t')
            .skip(1)
            .map(|field| field.parse().expect("numeric baseline"))
            .collect();
        let (median, p90) = (fields[0], fields[2]);
        if timing.median_ns > p90 && timing.median_ns > median * REGRESSION_RATIO {
            out.push(format!(
                "{}: median {:.1} ns > baseline p90 {p90:.1} ns and {REGRESSION_RATIO}x median \
                 {median:.1} ns",
                timing.name, timing.median_ns
            ));
        }
    }
    out
}
