//! Endpoint certification (contract v3): three outcomes, fail closed.
//!
//! A physical-endpoint projection may release a finite value only when every
//! divergent mode `eta^lambda log(eta)^k` (`lambda < 0`, or `lambda = 0` and
//! `k > 0`) is proven to vanish *exactly*. No digit floor, absolute ceiling or
//! relative band certifies a cancellation; only an exact witness does. A
//! numerical enclosure that excludes zero proves a divergence, provided every
//! error source is inside it. Everything else is indeterminate and withheld.
//!
//! The modules are a std-only reference checker:
//!
//! * [`inventory`]: expected divergent-mode inventory from exact data only,
//!   before any numerical value is read (complete traversal; short prefixes,
//!   regulator-dependent powers and log-degree overflow are explicit errors).
//! * [`exact`]: exact column data and the mechanically derived `d = w c + b`.
//! * [`witness`]: one joint boundary system `A c = h` with reviewed
//!   derivations; exact witnesses `y A = w`, `y h + b = 0` over Q(i). The
//!   finiteness of the limit is never a premise.
//! * [`ball`]: directed-rounding real and complex balls, rigorous modulus,
//!   checked `f64` intervals.
//! * [`projection`]: per-operation boxes over the inventory's summands.
//! * [`solve`]: verified linear solve with `||I - R M|| <= q < 1`.
//! * [`decision`]: binding checks, exact tolerances, the outcomes
//!   `CertifiedZero` / `CertifiedDivergent` / `Indeterminate` /
//!   `ConflictFailClosed`, and an immutable retry schedule.
//! * [`replay`]: replays of recorded production failures.
//! * [`rustflow`]: the gate inside [`crate::frobenius`]'s endpoint projection
//!   ([`rustflow::CertMode`]; legacy behaviour unless enabled).
#![forbid(unsafe_code)]

pub mod arith;
pub mod ball;
pub mod bigint;
pub mod canonical;
pub mod decision;
pub mod digest;
pub mod exact;
pub mod inventory;
pub mod json;
pub mod projection;
pub mod rational;
pub mod replay;
pub mod rustflow;
pub mod solve;
pub mod witness;

#[cfg(test)]
mod tests;

pub use arith::ArithError;
pub use ball::{Ball, CBall, Dyadic, F64Interval, Mag};
pub use bigint::BigInt;
pub use canonical::{ModeKey, shifted_exponent};
pub use decision::{
    CertificationInput, DivergenceProof, EndpointDecision, ErrorBudget, FailClosedReason,
    FiniteCheck, FiniteEvidence, IndeterminateReason, ModeEvidence, ModeVerdict, NextAction,
    NormKind, RetryPolicy, RetrySettings, Tolerance, WithholdCause, certify,
};
pub use exact::{BindingError, ExactColumnData};
pub use inventory::{
    CoeffIndex, ColumnExponent, ColumnSpec, ExpansionSpec, ExpectedInventory, InventoryError,
    InventoryKey, RegulatedExponent, Summand, WeightTerm,
};
pub use projection::{ColumnBoxes, ProjectionError};
pub use rational::{BigRat, GaussRat};
pub use solve::{SolveError, VerifiedSolution, verified_solve};
pub use witness::{
    AffineMode, BoundaryRow, Derivation, JointBoundarySystem, Membership, RowKind, SystemReport,
    WitnessError,
};
