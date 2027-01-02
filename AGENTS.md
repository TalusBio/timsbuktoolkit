# Agent notes

- Format with `task fmt`. It runs nightly rustfmt plus ruff. Plain `cargo fmt`
  on stable silently drops the nightly-only options in `rustfmt.toml` and
  reports hundreds of spurious diffs. CI checks with nightly.
- Before a PR, run `task ci`: the same tasks as GitHub. Do not rebuild that list by
  hand. Code that reads from or writes to a store also needs `task test:s3`, which
  takes a local S3 server and keeps your AWS settings out. Never test against real AWS.
- Improving the code matters more than matching the patterns already in it. If a
  pattern is unclear or no longer fits (an unnamed tuple, a type whose fields no
  longer belong together), fix it where you touch it instead of copying it. If
  the fix is too large for the change, say so and propose it separately.
- Errors are typed (`thiserror`), in the binaries too. Do not add `anyhow` where it
  is not in use yet.
- Everything else: `docs/development.md`.
