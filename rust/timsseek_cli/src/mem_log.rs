//! Per-phase memory lines on the `timsseek::mem` target, at debug level.
//!
//! Off by default; the heap walk only runs when the target is enabled. To see
//! the lines on stderr next to a log file, set
//! `TIMSSEEK_STDERR_LOG=timsseek::mem=debug` (see docs/development.md).

use alloc_track::HeapSize;
use std::fmt;
use timsseek::data_sources::reference_library::ReferenceLibrary;
use timsseek::scoring::{
    CompetedCandidate,
    ScoredCandidate,
};

/// The candidate buffer alive at a phase boundary. At most one is: Phase 4
/// converts the results into the competed set in place, then shrinks the buffer.
pub(crate) enum Candidates<'a> {
    None,
    Scored(&'a Vec<ScoredCandidate>),
    Competed(&'a Vec<CompetedCandidate>),
}

/// Log one `mem phase=...` line when `timsseek::mem` is enabled at debug.
pub(crate) fn log_phase(
    phase: &str,
    speclib: &ReferenceLibrary,
    index: &impl HeapSize,
    candidates: Candidates<'_>,
) {
    if !tracing::enabled!(target: "timsseek::mem", tracing::Level::DEBUG) {
        return;
    }
    let (results_bytes, competed_bytes) = match candidates {
        Candidates::None => (0, 0),
        Candidates::Scored(results) => (results.heap_bytes(), 0),
        Candidates::Competed(competed) => (0, competed.heap_bytes()),
    };
    let line = MemLine {
        phase,
        speclib_bytes: speclib.heap_bytes(),
        index_bytes: index.heap_bytes(),
        results_bytes,
        competed_bytes,
        process: process_memory(),
    };
    tracing::debug!(target: "timsseek::mem", "{line}");
}

/// One phase's memory. Displays with a fixed key order, so lines from
/// different runs and phases line up and parse with one pattern.
struct MemLine<'a> {
    phase: &'a str,
    speclib_bytes: usize,
    index_bytes: usize,
    results_bytes: usize,
    competed_bytes: usize,
    /// `None` where the platform has no cheap source (anything but Linux).
    process: Option<ProcessMemory>,
}

impl fmt::Display for MemLine<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self {
            phase,
            speclib_bytes,
            index_bytes,
            results_bytes,
            competed_bytes,
            process,
        } = self;
        write!(
            f,
            "mem phase={phase} speclib_gib={} index_gib={} results_gib={} competed_gib={}",
            gib(*speclib_bytes),
            gib(*index_bytes),
            gib(*results_bytes),
            gib(*competed_bytes),
        )?;
        match process {
            Some(ProcessMemory {
                rss_bytes,
                hwm_bytes,
            }) => write!(
                f,
                " rss_gib={} hwm_gib={}",
                gib(*rss_bytes),
                gib(*hwm_bytes)
            ),
            None => write!(f, " rss_gib=na hwm_gib=na"),
        }
    }
}

fn gib(bytes: usize) -> String {
    // Display only: three decimals of GiB, so f64 rounding is irrelevant.
    #[allow(clippy::cast_precision_loss)]
    let gib = bytes as f64 / f64::from(1u32 << 30);
    format!("{gib:.3}")
}

#[derive(Debug, PartialEq)]
struct ProcessMemory {
    rss_bytes: usize,
    hwm_bytes: usize,
}

#[cfg(target_os = "linux")]
fn process_memory() -> Option<ProcessMemory> {
    // An unreadable status file only blanks the two process columns.
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    parse_proc_status(&status)
}

/// macOS needs `getrusage` through libc, which is not a dependency; the heap
/// columns still print.
#[cfg(not(target_os = "linux"))]
fn process_memory() -> Option<ProcessMemory> {
    None
}

/// `VmRSS` and `VmHWM` from `/proc/self/status`, which reports them in kB.
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
fn parse_proc_status(status: &str) -> Option<ProcessMemory> {
    let kib = |key: &str| -> Option<usize> {
        let line = status.lines().find(|line| line.starts_with(key))?;
        let value = line[key.len()..].trim().strip_suffix("kB")?.trim();
        value.parse::<usize>().ok().map(|kib| kib * 1024)
    };
    Some(ProcessMemory {
        rss_bytes: kib("VmRSS:")?,
        hwm_bytes: kib("VmHWM:")?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_line_keeps_a_fixed_key_order() {
        let line = MemLine {
            phase: "compete",
            speclib_bytes: 1 << 30,
            index_bytes: 3 << 29,
            results_bytes: 0,
            competed_bytes: 1 << 20,
            process: Some(ProcessMemory {
                rss_bytes: 2 << 30,
                hwm_bytes: 5 << 30,
            }),
        };
        assert_eq!(
            line.to_string(),
            "mem phase=compete speclib_gib=1.000 index_gib=1.500 results_gib=0.000 \
             competed_gib=0.001 rss_gib=2.000 hwm_gib=5.000"
        );
    }

    #[test]
    fn a_platform_without_process_memory_prints_na() {
        let line = MemLine {
            phase: "score",
            speclib_bytes: 0,
            index_bytes: 0,
            results_bytes: 0,
            competed_bytes: 0,
            process: None,
        };
        assert!(line.to_string().ends_with(" rss_gib=na hwm_gib=na"));
    }

    #[test]
    fn proc_status_yields_rss_and_high_water_mark() {
        let status = "Name:\ttimsseek\nVmHWM:\t  2048 kB\nVmRSS:\t  1024 kB\nThreads:\t8\n";
        assert_eq!(
            parse_proc_status(status),
            Some(ProcessMemory {
                rss_bytes: 1024 * 1024,
                hwm_bytes: 2048 * 1024,
            })
        );
        assert_eq!(parse_proc_status("VmRSS:\t1024 kB\n"), None);
    }
}
