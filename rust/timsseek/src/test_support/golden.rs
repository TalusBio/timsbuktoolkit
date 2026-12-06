//! Golden text files for the parity captures.
//!
//! A capture is tab-separated text with one header line. `PARITY_BLESS=1`
//! rewrites the golden; otherwise a mismatch writes `<name>.actual` next to it
//! (gitignored) and panics with the first differing line, so two checkpoints
//! compare with `diff <name> <name>.actual`.

use std::collections::HashSet;
use std::path::Path;

/// Set to rewrite every golden a parity test checks.
pub const BLESS_VAR: &str = "PARITY_BLESS";

/// Whether this run rewrites goldens.
#[must_use]
pub fn blessing() -> bool {
    std::env::var_os(BLESS_VAR).is_some()
}

/// Compares `actual` with the golden `dir/name`, after asserting that the
/// tab-separated `key` columns are unique per body row.
///
/// # Panics
///
/// Panics on a duplicate key, a missing golden, or a mismatch.
pub fn check(dir: &str, name: &str, actual: &str, key: &[usize]) {
    if !key.is_empty() {
        assert_unique_keys(name, actual, key);
    }
    let path = Path::new(dir).join(name);
    if blessing() {
        std::fs::create_dir_all(dir).expect("golden dir is writable");
        std::fs::write(&path, actual).expect("golden is writable");
        return;
    }
    let expected = std::fs::read_to_string(&path).unwrap_or_else(|_| {
        panic!(
            "missing golden {}; bless with {BLESS_VAR}=1",
            path.display()
        )
    });
    if expected == actual {
        return;
    }
    let mut actual_path = path.clone().into_os_string();
    actual_path.push(".actual");
    std::fs::write(&actual_path, actual).expect("actual capture is writable");
    let pairs = || expected.lines().zip(actual.lines());
    let differing = pairs().filter(|(left, right)| left != right).count();
    let first = pairs().enumerate().find(|(_, (left, right))| left != right);
    panic!(
        "{name} differs from its golden: {differing} differing lines, {} vs {} lines; \
         first difference {first:?}; actual written to {}",
        expected.lines().count(),
        actual.lines().count(),
        Path::new(&actual_path).display()
    );
}

/// # Panics
///
/// Panics when two body rows share the `key` columns.
pub fn assert_unique_keys(name: &str, text: &str, key: &[usize]) {
    let mut seen = HashSet::with_capacity(text.lines().count());
    for line in text.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let key: Vec<&str> = key.iter().map(|&i| fields[i]).collect();
        assert!(seen.insert(key.join("\t")), "{name}: duplicate key {key:?}");
    }
}
