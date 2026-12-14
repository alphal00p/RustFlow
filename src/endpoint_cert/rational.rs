//! Exact rationals `BigRat` and Gaussian rationals `GaussRat` (the field Q(i)).
//!
//! `GaussRat` mirrors RustFlow's exact coefficient field
//! `crate::frobenius::exact::Gaussian = symbolica Complex<Rational>`.
//!
//! v2 (`must_fix #4`): parsing and powers of ten are fallible. A decimal
//! exponent is parsed as `i64`, combined with the fraction length in `i128`
//! and checked against [`crate::endpoint_cert::arith::MAX_DECIMAL_EXP`] before any power is
//! formed, so `1e-4294967296` is a controlled error and never `1`.

use crate::endpoint_cert::arith::{AResult, ArithError, MAX_LITERAL_LEN, check_decimal_exp};
use crate::endpoint_cert::bigint::BigInt;
use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, Mul, Neg, Sub};

/// A reduced fraction with positive denominator.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct BigRat {
    num: BigInt,
    den: BigInt,
}

impl BigRat {
    /// Reduced `num / den`; a zero denominator is an error.
    pub fn new(num: BigInt, den: BigInt) -> AResult<Self> {
        if den.is_zero() {
            return Err(ArithError::DivisionByZero("rational denominator"));
        }
        Ok(Self::reduce(num, den))
    }
    /// Internal constructor for denominators already known to be nonzero.
    fn reduce(num: BigInt, den: BigInt) -> Self {
        debug_assert!(!den.is_zero());
        let g = BigInt::gcd(&num, &den);
        let (mut n, _) = num.divrem(&g);
        let (mut d, _) = den.divrem(&g);
        if d.is_negative() {
            n = -&n;
            d = -&d;
        }
        Self { num: n, den: d }
    }
    pub fn from_int(n: BigInt) -> Self {
        Self {
            num: n,
            den: BigInt::one(),
        }
    }
    pub fn from_i64(n: i64) -> Self {
        Self::from_int(BigInt::from_i64(n))
    }
    pub fn from_i128(n: i128) -> Self {
        Self::from_int(BigInt::from_i128(n))
    }
    pub fn zero() -> Self {
        Self::from_i64(0)
    }
    pub fn one() -> Self {
        Self::from_i64(1)
    }
    pub fn num(&self) -> &BigInt {
        &self.num
    }
    pub fn den(&self) -> &BigInt {
        &self.den
    }
    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }
    pub fn is_integer(&self) -> bool {
        self.den == BigInt::one()
    }
    pub fn signum(&self) -> i32 {
        self.num.signum()
    }
    pub fn abs(&self) -> Self {
        Self {
            num: self.num.abs(),
            den: self.den.clone(),
        }
    }
    pub fn recip(&self) -> Option<Self> {
        if self.is_zero() {
            None
        } else {
            Some(Self::reduce(self.den.clone(), self.num.clone()))
        }
    }
    /// Exact quotient; division by zero is an error.
    pub fn div(&self, o: &Self) -> AResult<Self> {
        let r = o
            .recip()
            .ok_or(ArithError::DivisionByZero("rational division"))?;
        Ok(self * &r)
    }
    /// Floor as an integer.
    pub fn floor(&self) -> BigInt {
        let (q, r) = self.num.divrem(&self.den);
        if r.is_negative() {
            &q - &BigInt::one()
        } else {
            q
        }
    }
    /// `self - floor(self)`, in [0, 1): the resonance class of an exponent.
    pub fn fract(&self) -> Self {
        self - &Self::from_int(self.floor())
    }
    /// `10^e`, for `|e| <= MAX_DECIMAL_EXP`; otherwise a controlled error.
    pub fn pow10(e: i64) -> AResult<Self> {
        let e = check_decimal_exp("power of ten", i128::from(e))?;
        let p = BigInt::from_u64(10).pow(e.unsigned_abs() as u32);
        Ok(if e >= 0 {
            Self::from_int(p)
        } else {
            Self::reduce(BigInt::one(), p)
        })
    }
    /// Split a decimal literal into (digits, scale): value = digits * 10^scale.
    fn decimal_parts(s: &str) -> AResult<(BigInt, i64, i64)> {
        check_literal_len(s)?;
        let (mantissa, exp) = match s.find(['e', 'E']) {
            Some(i) => {
                let e = s[i + 1..]
                    .parse::<i64>()
                    .map_err(|_| ArithError::Parse(format!("decimal exponent in {s:?}")))?;
                (&s[..i], e)
            }
            None => (s, 0),
        };
        let (int_part, frac_part) = mantissa.split_once('.').unwrap_or((mantissa, ""));
        if !frac_part.bytes().all(|b| b.is_ascii_digit()) {
            return Err(ArithError::Parse(format!("fraction digits in {s:?}")));
        }
        let digits = format!("{int_part}{frac_part}");
        let n =
            BigInt::parse(&digits).ok_or_else(|| ArithError::Parse(format!("digits in {s:?}")))?;
        let places =
            i64::try_from(frac_part.len()).map_err(|_| ArithError::Overflow("fraction length"))?;
        // Widen before subtracting: i64::MIN - places must not wrap.
        let scale = check_decimal_exp("decimal scale", i128::from(exp) - i128::from(places))?;
        Ok((n, scale, places))
    }
    /// Parse `a`, `-a/b` or a decimal `[-]d.ddd[e[-]x]` exactly.
    pub fn parse(s: &str) -> AResult<Self> {
        let s = s.trim();
        // Length cap before any split or digit parse, for fractions and decimals alike.
        check_literal_len(s)?;
        if let Some((n, d)) = s.split_once('/') {
            let d = BigInt::parse(d)
                .ok_or_else(|| ArithError::Parse(format!("denominator in {s:?}")))?;
            let n =
                BigInt::parse(n).ok_or_else(|| ArithError::Parse(format!("numerator in {s:?}")))?;
            if n.bit_len() > crate::endpoint_cert::arith::MAX_BITS
                || d.bit_len() > crate::endpoint_cert::arith::MAX_BITS
            {
                return Err(ArithError::Limit {
                    what: "fraction size",
                    value: s.len().to_string(),
                    limit: "MAX_BITS".into(),
                });
            }
            return Self::new(n, d);
        }
        let (n, scale, _) = Self::decimal_parts(s)?;
        Ok(&Self::from_int(n) * &Self::pow10(scale)?)
    }
    /// Half a unit in the last printed place of a decimal literal such as
    /// `1.136e-43` (that is `5e-47`): the rounding radius of a `{:.3e}` print.
    pub fn half_unit_of_decimal(s: &str) -> AResult<Self> {
        let (_, scale, _) = Self::decimal_parts(s.trim())?;
        Ok(&Self::pow10(scale)? * &Self::reduce(BigInt::one(), BigInt::from_u64(2)))
    }
}

impl fmt::Display for BigRat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_integer() {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}
impl PartialOrd for BigRat {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for BigRat {
    fn cmp(&self, other: &Self) -> Ordering {
        (&self.num * &other.den).cmp(&(&other.num * &self.den))
    }
}
impl Add for &BigRat {
    type Output = BigRat;
    fn add(self, o: &BigRat) -> BigRat {
        BigRat::reduce(
            &(&self.num * &o.den) + &(&o.num * &self.den),
            &self.den * &o.den,
        )
    }
}
impl Sub for &BigRat {
    type Output = BigRat;
    fn sub(self, o: &BigRat) -> BigRat {
        self + &(-o)
    }
}
impl Neg for &BigRat {
    type Output = BigRat;
    fn neg(self) -> BigRat {
        BigRat {
            num: -&self.num,
            den: self.den.clone(),
        }
    }
}
impl Mul for &BigRat {
    type Output = BigRat;
    fn mul(self, o: &BigRat) -> BigRat {
        BigRat::reduce(&self.num * &o.num, &self.den * &o.den)
    }
}

/// An element `re + i im` of Q(i).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct GaussRat {
    pub re: BigRat,
    pub im: BigRat,
}

impl GaussRat {
    pub fn new(re: BigRat, im: BigRat) -> Self {
        Self { re, im }
    }
    pub fn real(re: BigRat) -> Self {
        Self {
            re,
            im: BigRat::zero(),
        }
    }
    pub fn from_i64(v: i64) -> Self {
        Self::real(BigRat::from_i64(v))
    }
    pub fn zero() -> Self {
        Self::from_i64(0)
    }
    pub fn one() -> Self {
        Self::from_i64(1)
    }
    pub fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
    /// Parse `re` or `re,im` (each part as accepted by [`BigRat::parse`]).
    pub fn parse(s: &str) -> AResult<Self> {
        match s.split_once(',') {
            Some((a, b)) => Ok(Self::new(BigRat::parse(a)?, BigRat::parse(b)?)),
            None => Ok(Self::real(BigRat::parse(s)?)),
        }
    }
    /// Exact squared modulus.
    pub fn norm_sq(&self) -> BigRat {
        &(&self.re * &self.re) + &(&self.im * &self.im)
    }
    pub fn inv(&self) -> Option<Self> {
        let r = self.norm_sq().recip()?;
        Some(Self::new(&self.re * &r, &(-&self.im) * &r))
    }
}
impl fmt::Display for GaussRat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.im.is_zero() {
            write!(f, "{}", self.re)
        } else {
            write!(f, "({} + {} i)", self.re, self.im)
        }
    }
}
impl Add for &GaussRat {
    type Output = GaussRat;
    fn add(self, o: &GaussRat) -> GaussRat {
        GaussRat::new(&self.re + &o.re, &self.im + &o.im)
    }
}
impl Sub for &GaussRat {
    type Output = GaussRat;
    fn sub(self, o: &GaussRat) -> GaussRat {
        GaussRat::new(&self.re - &o.re, &self.im - &o.im)
    }
}
impl Neg for &GaussRat {
    type Output = GaussRat;
    fn neg(self) -> GaussRat {
        GaussRat::new(-&self.re, -&self.im)
    }
}
impl Mul for &GaussRat {
    type Output = GaussRat;
    fn mul(self, o: &GaussRat) -> GaussRat {
        GaussRat::new(
            &(&self.re * &o.re) - &(&self.im * &o.im),
            &(&self.re * &o.im) + &(&self.im * &o.re),
        )
    }
}

/// Pre-allocation cap on the length of one literal.
fn check_literal_len(s: &str) -> AResult<()> {
    if s.len() > MAX_LITERAL_LEN {
        return Err(ArithError::Limit {
            what: "literal length",
            value: s.len().to_string(),
            limit: MAX_LITERAL_LEN.to_string(),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn literal_length_cap_covers_fractions_and_decimals() {
        let long = "1".repeat(MAX_LITERAL_LEN);
        for lit in [
            format!("1/{long}"),
            format!("{long}/1"),
            format!("0.{long}"),
        ] {
            assert!(
                matches!(
                    BigRat::parse(&lit),
                    Err(ArithError::Limit {
                        what: "literal length",
                        ..
                    })
                ),
                "{}",
                lit.len()
            );
        }
        // At the cap the fraction branch still parses.
        let at_cap = format!("1/{}", "1".repeat(MAX_LITERAL_LEN - 2));
        assert_eq!(at_cap.len(), MAX_LITERAL_LEN);
        assert!(BigRat::parse(&at_cap).is_ok());
    }

    #[test]
    fn parse_decimal_exactly() {
        assert_eq!(
            BigRat::parse("1.136e-43").unwrap(),
            &BigRat::from_i64(1136) * &BigRat::pow10(-46).unwrap()
        );
        assert_eq!(
            BigRat::parse("-3/6").unwrap(),
            BigRat::new(BigInt::from_i64(-1), BigInt::from_i64(2)).unwrap()
        );
        assert_eq!(
            BigRat::half_unit_of_decimal("1.136e-43").unwrap(),
            &BigRat::from_i64(5) * &BigRat::pow10(-47).unwrap()
        );
        assert!(BigRat::parse("1/0").is_err());
        assert!(BigRat::new(BigInt::one(), BigInt::zero()).is_err());
    }

    #[test]
    fn huge_decimal_exponents_are_controlled_errors_never_one() {
        // v1 narrowed |e| to u32: 4294967296 -> 0, so this parsed as exactly 1.
        for s in [
            "1e-4294967296",
            "1e4294967296",
            "1e-9223372036854775808",
            "1.5e-9223372036854775808",
        ] {
            let r = BigRat::parse(s);
            assert!(matches!(r, Err(ArithError::Limit { .. })), "{s}: {r:?}");
        }
        assert!(matches!(
            BigRat::parse("1e-99999999999999999999"),
            Err(ArithError::Parse(_))
        ));
        assert!(BigRat::pow10(i64::MIN).is_err());
        assert!(BigRat::pow10(i64::MAX).is_err());
        assert!(BigRat::half_unit_of_decimal("1.0e-9223372036854775808").is_err());
        assert_eq!(BigRat::parse("1e-80").unwrap(), BigRat::pow10(-80).unwrap());
    }

    #[test]
    fn floor_and_fract() {
        let q = BigRat::parse("-7/2").unwrap();
        assert_eq!(q.floor(), BigInt::from_i64(-4));
        assert_eq!(q.fract(), BigRat::parse("1/2").unwrap());
    }

    #[test]
    fn gaussian_field_inverse() {
        let z = GaussRat::new(BigRat::from_i64(3), BigRat::from_i64(-4));
        assert_eq!(&z * &z.inv().unwrap(), GaussRat::one());
        assert!(GaussRat::zero().inv().is_none());
        assert!(BigRat::one().div(&BigRat::zero()).is_err());
    }
}
