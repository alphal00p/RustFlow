//! Arithmetic domain guards shared by every module.
//!
//! Every exponent, shift, mantissa size and decimal scale that can come from
//! input data is checked against a practical limit *before* any allocation.
//! Violations are controlled `Err` values, never wrapping, truncation,
//! saturation or a panic (`must_fix #4`).

use std::fmt;

/// Largest mantissa (and aligned-shift) size in bits, about 4 million bits.
pub const MAX_BITS: u64 = 1 << 22;
/// Largest binary exponent magnitude of a [`crate::endpoint_cert::ball::Dyadic`].
pub const MAX_EXP: i64 = 1 << 40;
/// Largest decimal exponent magnitude accepted by `BigRat::parse` / `pow10`.
pub const MAX_DECIMAL_EXP: i64 = 100_000;
/// Longest literal accepted by the parsers (bytes).
pub const MAX_LITERAL_LEN: usize = 100_000;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ArithError {
    /// A value exceeded a declared practical limit.
    Limit {
        what: &'static str,
        value: String,
        limit: String,
    },
    /// An exact integer computation would overflow its machine type.
    Overflow(&'static str),
    /// A literal could not be parsed exactly.
    Parse(String),
    /// Division by zero or by an interval containing zero.
    DivisionByZero(&'static str),
    /// A floating-point input outside the supported domain (NaN, inverted bounds).
    InvalidFloat(&'static str),
    /// A requested precision below the supported minimum.
    Precision(&'static str),
}
impl fmt::Display for ArithError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

pub type AResult<T> = Result<T, ArithError>;

/// Check a binary exponent computed in `i128` and narrow it to `i64`.
pub fn check_exp(what: &'static str, e: i128) -> AResult<i64> {
    if e.unsigned_abs() > MAX_EXP as u128 {
        return Err(ArithError::Limit {
            what,
            value: e.to_string(),
            limit: format!("|e| <= {MAX_EXP}"),
        });
    }
    Ok(e as i64)
}

/// Check a mantissa or shift size in bits.
pub fn check_bits(what: &'static str, bits: u128) -> AResult<u64> {
    if bits > MAX_BITS as u128 {
        return Err(ArithError::Limit {
            what,
            value: bits.to_string(),
            limit: format!("<= {MAX_BITS} bits"),
        });
    }
    Ok(bits as u64)
}

/// Check a decimal exponent.
pub fn check_decimal_exp(what: &'static str, e: i128) -> AResult<i64> {
    if e.unsigned_abs() > MAX_DECIMAL_EXP as u128 {
        return Err(ArithError::Limit {
            what,
            value: e.to_string(),
            limit: format!("|e| <= {MAX_DECIMAL_EXP}"),
        });
    }
    Ok(e as i64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn limits_are_checked_without_wrapping() {
        assert!(check_exp("e", i128::from(i64::MIN) - 1).is_err());
        assert!(check_exp("e", -(1i128 << 40)).is_ok());
        assert!(check_bits("b", u128::from(u64::MAX) + 1).is_err());
        assert!(check_decimal_exp("d", -4_294_967_296).is_err());
        assert_eq!(check_decimal_exp("d", -14), Ok(-14));
    }
}
