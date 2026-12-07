//! Test and bench support: a deterministic synthetic run and the kernel seams
//! the kernel benches measure. Compiled only with the `test-support` feature, so
//! a shipped build carries none of it.

pub mod kernels;
pub mod synthetic;
