//! End-to-end smoke test. Runs only with `--features enabled` because it
//! installs `TrackingAllocator` as the global allocator for the test binary.

#![cfg(feature = "enabled")]

use alloc_track::{
    Counters,
    TrackingAllocator,
    current,
};

#[global_allocator]
static GLOBAL: TrackingAllocator = TrackingAllocator::new();

#[test]
fn counts_bytes_for_vec() {
    let before = current();

    let v: Vec<u8> = vec![0u8; 1_000_000];
    let mid = current();
    assert!(
        mid.total_bytes >= before.total_bytes + 1_000_000,
        "expected total_bytes to grow by at least 1_000_000, got {} -> {}",
        before.total_bytes,
        mid.total_bytes,
    );
    assert!(mid.total_count > before.total_count);
    assert!(mid.peak_bytes >= mid.live_bytes);

    drop(v);
    let after = current();
    assert!(
        after.live_bytes <= mid.live_bytes,
        "live_bytes should shrink after drop: {} -> {}",
        mid.live_bytes,
        after.live_bytes,
    );
    assert!(
        after.peak_bytes >= mid.peak_bytes,
        "peak is monotone: {} -> {}",
        mid.peak_bytes,
        after.peak_bytes,
    );
}

#[test]
fn counters_zero_const() {
    let z = Counters::ZERO;
    assert_eq!(z.total_bytes, 0);
    assert_eq!(z.hist, [0u64; 16]);
}

/// Growing a block counts only the size change. The default `realloc`
/// (alloc + copy + free) would push the peak up by the whole new block while
/// the old one is still counted.
#[test]
fn realloc_counts_the_size_change() {
    const MIB: usize = 1 << 20;
    let mut v: Vec<u8> = Vec::with_capacity(64 * MIB);
    let mid = current();
    v.reserve_exact(128 * MIB);
    let after = current();
    let live = |c: &Counters| usize::try_from(c.live_bytes).unwrap();
    let peak = usize::try_from(after.peak_bytes).unwrap();
    assert!(live(&after) >= live(&mid) + 64 * MIB);
    assert!(
        peak < live(&mid) + 96 * MIB,
        "peak={peak} live_mid={}",
        live(&mid)
    );
    drop(v);
}
