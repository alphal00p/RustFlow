//! Guards for programs that run a flow or a transport in steps: a wrong value shall be
//! impossible, or it shall be loud.
//!
//! * [`StateFile`] binds saved numbers to all settings, to the content of all inputs and to
//!   the program that made them. A difference is refused by name.
//! * [`check_start`] puts start values into their equations before the first step.
//! * [`Turns`] keeps the vectors after every turn around a singular end point. Every turn is
//!   written to a [`TurnLog`] with its tail *before* it is judged, so that a refused one is
//!   on record too.
//! * [`Turns::regular_part`] removes the singular powers that are named, and gives a value
//!   only if one more turn confirms that none is missing.
//!
//! `docs/run-guards.md` says what each guard does not see.
mod start;
mod state;
#[cfg(test)]
mod tests;
mod turns;

pub use start::{StartCheck, check_start};
pub use state::{RunIdentity, Saved, StateFile};
pub use turns::{Regular, SingularPower, TurnLog, TurnRecord, Turns};

/// `log2` of a modulus; minus infinity for zero.
fn size(value: &rug::Complex) -> f64 {
    let modulus = rug::Float::with_val(64, value.abs_ref());
    log2(&modulus)
}

fn log2(value: &rug::Float) -> f64 {
    if value.is_zero() {
        f64::NEG_INFINITY
    } else {
        rug::Float::with_val(64, value.log2_ref()).to_f64()
    }
}

fn is_finite(value: &rug::Complex) -> bool {
    value.real().is_finite() && value.imag().is_finite()
}
