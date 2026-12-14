//! The reference checker's test suite (contract, must-fix regressions,
//! differential checks against independent arithmetic, replay fixtures) and
//! the tests of the RustFlow gate.

mod contract;
mod differential;
mod gate;
mod isolation;
mod must_fix;
mod replay;
mod support;
