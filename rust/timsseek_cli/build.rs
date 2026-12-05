//! Record the commit the binary was built from as `TIMSSEEK_GIT_SHA`, for the
//! per-run `summary.json`, and `TIMSSEEK_DISPLAY_VERSION` (crate version plus
//! commit) for `--version` and the `--help` header. A build outside a git
//! checkout (a source tarball) records no commit rather than failing.

use std::process::Command;

fn main() {
    let version = env!("CARGO_PKG_VERSION");
    let Some(sha) = git(&["rev-parse", "HEAD"]) else {
        println!("cargo:rustc-env=TIMSSEEK_DISPLAY_VERSION={version} (commit unknown)");
        return;
    };
    println!("cargo:rustc-env=TIMSSEEK_GIT_SHA={sha}");
    println!("cargo:rustc-env=TIMSSEEK_DISPLAY_VERSION={version} ({sha})");
    // Rebuild when HEAD moves: a checkout changes HEAD, a commit changes the
    // ref it points at, and a gc moves loose refs into packed-refs.
    for path in ["HEAD", "packed-refs"] {
        // A watched path that does not exist would rerun this script on every build.
        if let Some(path) = git(&["rev-parse", "--git-path", path])
            && std::path::Path::new(&path).exists()
        {
            println!("cargo:rerun-if-changed={path}");
        }
    }
    if let Some(reference) = git(&["symbolic-ref", "--quiet", "HEAD"])
        && let Some(path) = git(&["rev-parse", "--git-path", &reference])
    {
        println!("cargo:rerun-if-changed={path}");
    }
}

/// Trimmed stdout of a successful `git` call, or `None`.
fn git(arguments: &[&str]) -> Option<String> {
    let output = Command::new("git").args(arguments).output().ok()?;
    if !output.status.success() {
        return None;
    }
    let text = String::from_utf8(output.stdout).ok()?;
    let text = text.trim();
    if text.is_empty() {
        None
    } else {
        Some(text.to_owned())
    }
}
