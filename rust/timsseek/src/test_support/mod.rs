//! Test and bench support: a deterministic synthetic run and the kernel seams
//! the parity suite measures. Compiled only with the `test-support` feature, so
//! a shipped build carries none of it.
//!
//! The stage-split refactor compares every checkpoint against captures taken
//! on this fixture (checkpoint 0a). The fixture, the seams and the capture
//! formats are the contract: change them only together with the goldens.

pub mod golden;
pub mod kernels;
pub mod synthetic;
