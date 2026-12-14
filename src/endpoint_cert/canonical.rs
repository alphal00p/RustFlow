//! Canonical endpoint modes `eta^lambda log(eta)^k`.
//!
//! A column with exact exponent `lambda`, weighted by a target-weight term
//! `eta^v` and expanded to series power `k`, contributes to the mode with
//! exponent `lambda + v + k`. v2 (`must_fix #4`): the integer shift `v + k`
//! is formed in `i128` *before* it is added, so `i64::MIN + (-1)` and
//! `i64::MAX + 1` never wrap and never move a mode across the divergent /
//! finite boundary. The mode inventory itself is built in
//! [`crate::endpoint_cert::inventory`], never from numerical values.

use crate::endpoint_cert::rational::BigRat;
use std::fmt;

/// One canonical endpoint mode.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ModeKey {
    pub exponent: BigRat,
    pub log: u32,
}
impl ModeKey {
    pub fn new(exponent: BigRat, log: u32) -> Self {
        Self { exponent, log }
    }
    /// `eta^lambda log(eta)^k` diverges as eta -> 0+ iff `lambda < 0`, or
    /// `lambda = 0` and `k > 0`.
    pub fn is_divergent(&self) -> bool {
        self.exponent.signum() < 0 || (self.exponent.is_zero() && self.log > 0)
    }
    pub fn is_finite_part(&self) -> bool {
        self.exponent.is_zero() && self.log == 0
    }
    /// Vanishes at the endpoint (positive exponent, any finite log degree).
    pub fn vanishes(&self) -> bool {
        self.exponent.signum() > 0
    }
    /// Resonance class: exponents congruent modulo the integers.
    pub fn resonance_class(&self) -> BigRat {
        self.exponent.fract()
    }
}
impl fmt::Display for ModeKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "eta^{} log(eta)^{}", self.exponent, self.log)
    }
}

/// `lambda + weight_power + series_power`, exactly. The two machine integers
/// are widened to `i128` before they are added (their sum always fits), then
/// the result is added to the exact rational `lambda`.
pub fn shifted_exponent(lambda: &BigRat, weight_power: i64, series_power: i64) -> BigRat {
    let shift = i128::from(weight_power) + i128::from(series_power);
    lambda + &BigRat::from_i128(shift)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn widened_shift_never_wraps() {
        // v1: i64::MIN + (-1) wrapped to i64::MAX (with overflow checks off),
        // turning a divergent mode into a vanishing one that was dropped.
        let e = shifted_exponent(&BigRat::zero(), i64::MIN, -1);
        assert_eq!(e, &BigRat::from_i128(i128::from(i64::MIN)) - &BigRat::one());
        assert!(ModeKey::new(e, 0).is_divergent());
        // v1: i64::MAX + 1 wrapped to i64::MIN; with lambda = i64::MIN the true
        // exponent 0 (finite part) was misclassified as divergent.
        let e = shifted_exponent(&BigRat::from_i64(i64::MIN), i64::MAX, 1);
        assert!(e.is_zero());
        assert!(ModeKey::new(e.clone(), 0).is_finite_part());
        assert!(ModeKey::new(e, 1).is_divergent());
        let e = shifted_exponent(&BigRat::from_i64(i64::MAX), i64::MAX, i64::MAX);
        assert_eq!(e.to_string(), (3 * i128::from(i64::MAX)).to_string());
        assert!(ModeKey::new(e, 0).vanishes());
    }

    #[test]
    fn classification_and_resonance() {
        let k = ModeKey::new(BigRat::parse("-1/2").unwrap(), 0);
        assert!(k.is_divergent());
        assert_eq!(k.resonance_class(), BigRat::parse("1/2").unwrap());
        assert!(!ModeKey::new(BigRat::zero(), 0).is_divergent());
    }
}
