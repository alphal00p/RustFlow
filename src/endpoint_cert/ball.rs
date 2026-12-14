//! Directed-rounding enclosures with guarded arithmetic domains.
//!
//! * [`Dyadic`]: exact `m * 2^e` with a `BigInt` mantissa, `|e| <= MAX_EXP`.
//! * [`Mag`]: an upper bound (radius), rounded **up** to 64 mantissa bits, or `+inf`
//!   (unknown). `+inf` never compares as bounded (`must_fix #3`).
//! * [`Ball`]: `mid +- rad`; every operation rounds `mid` to the working
//!   precision `p` (truncation toward zero) and adds the exact bound of that
//!   rounding error to `rad`, rounded upward. Every partial sum and every
//!   product therefore carries its own reference box (`must_fix #2`).
//! * [`CBall`]: a rectangular complex enclosure `re x im`.
//! * [`F64Interval`]: a cheap `f64` interval with outward rounding. NaN inputs
//!   are rejected, indeterminate forms widen to the whole line, and reciprocal
//!   and division are checked (`must_fix #4`). Prefilter only, never a release
//!   decision.
//!
//! Every fallible step returns [`crate::endpoint_cert::arith::ArithError`]: no exponent,
//! shift or mantissa size is ever wrapped, narrowed or saturated.

use crate::endpoint_cert::arith::{AResult, ArithError, check_bits, check_exp};
use crate::endpoint_cert::bigint::BigInt;
use crate::endpoint_cert::rational::{BigRat, GaussRat};
use std::cmp::Ordering;
use std::fmt;

/// Exact dyadic number `m * 2^e`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Dyadic {
    m: BigInt,
    e: i64,
}

impl Dyadic {
    pub fn zero() -> Self {
        Self {
            m: BigInt::zero(),
            e: 0,
        }
    }
    /// Normalized `m * 2^e` (odd mantissa); checks mantissa size and exponent range.
    pub fn new(m: BigInt, e: i64) -> AResult<Self> {
        if m.is_zero() {
            return Ok(Self::zero());
        }
        check_bits("dyadic mantissa", u128::from(m.bit_len()))?;
        let tz = m.trailing_zeros();
        let (m, _) = m.shr_trunc(tz);
        let e = check_exp("dyadic exponent", i128::from(e) + i128::from(tz))?;
        Ok(Self { m, e })
    }
    pub fn from_i64(v: i64) -> Self {
        Self::new(BigInt::from_i64(v), 0).expect("64-bit integers are in range")
    }
    /// Exact `f64` value (finite inputs only).
    pub fn from_f64(x: f64) -> AResult<Self> {
        if !x.is_finite() {
            return Err(ArithError::InvalidFloat("non-finite f64 to dyadic"));
        }
        if x == 0.0 {
            return Ok(Self::zero());
        }
        let bits = x.to_bits();
        let exp = ((bits >> 52) & 0x7ff) as i64;
        let frac = bits & ((1u64 << 52) - 1);
        let (mant, e) = if exp == 0 {
            (frac, -1074)
        } else {
            (frac | (1u64 << 52), exp - 1075)
        };
        let m = BigInt::from_u64(mant);
        Self::new(if x < 0.0 { -&m } else { m }, e)
    }
    pub fn pow2(e: i64) -> AResult<Self> {
        Self::new(BigInt::one(), e)
    }
    pub fn mantissa(&self) -> &BigInt {
        &self.m
    }
    pub fn exponent(&self) -> i64 {
        self.e
    }
    pub fn is_zero(&self) -> bool {
        self.m.is_zero()
    }
    pub fn signum(&self) -> i32 {
        self.m.signum()
    }
    pub fn abs(&self) -> Self {
        Self {
            m: self.m.abs(),
            e: self.e,
        }
    }
    pub fn neg(&self) -> Self {
        Self {
            m: -&self.m,
            e: self.e,
        }
    }
    /// Exponent of the most significant bit plus one (`|x| < 2^msb_exp`), widened.
    pub fn msb_exp(&self) -> i128 {
        i128::from(self.e) + i128::from(self.m.bit_len())
    }
    pub fn add(&self, o: &Self) -> AResult<Self> {
        if self.is_zero() {
            return Ok(o.clone());
        }
        if o.is_zero() {
            return Ok(self.clone());
        }
        let e = self.e.min(o.e);
        let sa = check_bits(
            "aligned addend",
            i128::from(self.e - e) as u128 + u128::from(self.m.bit_len()),
        )?;
        let sb = check_bits(
            "aligned addend",
            i128::from(o.e - e) as u128 + u128::from(o.m.bit_len()),
        )?;
        let a = self.m.shl(sa - self.m.bit_len());
        let b = o.m.shl(sb - o.m.bit_len());
        Self::new(&a + &b, e)
    }
    pub fn sub(&self, o: &Self) -> AResult<Self> {
        self.add(&o.neg())
    }
    pub fn mul(&self, o: &Self) -> AResult<Self> {
        if self.is_zero() || o.is_zero() {
            return Ok(Self::zero());
        }
        check_bits(
            "product mantissa",
            u128::from(self.m.bit_len()) + u128::from(o.m.bit_len()),
        )?;
        let e = check_exp("product exponent", i128::from(self.e) + i128::from(o.e))?;
        Self::new(&self.m * &o.m, e)
    }
    /// Exact comparison of `|self|` and `|o|`, without large shifts.
    fn cmp_abs(&self, o: &Self) -> Ordering {
        match (self.is_zero(), o.is_zero()) {
            (true, true) => return Ordering::Equal,
            (true, false) => return Ordering::Less,
            (false, true) => return Ordering::Greater,
            _ => {}
        }
        let (ma, mb) = (self.msb_exp(), o.msb_exp());
        if ma != mb {
            return ma.cmp(&mb);
        }
        // Same top bit: the alignment shift is below the longer mantissa length.
        let e = self.e.min(o.e);
        let a = self.m.abs().shl((self.e - e) as u64);
        let b = o.m.abs().shl((o.e - e) as u64);
        a.cmp(&b)
    }
    /// Exact comparison of values.
    pub fn cmp_value(&self, o: &Self) -> Ordering {
        let (s, t) = (self.signum(), o.signum());
        if s != t {
            return s.cmp(&t);
        }
        match s {
            0 => Ordering::Equal,
            1 => self.cmp_abs(o),
            _ => o.cmp_abs(self),
        }
    }
    /// Truncate toward zero to `p >= 2` significant bits; returns the rounded
    /// value and an exact upper bound on the rounding error.
    pub fn round(&self, p: u32) -> AResult<(Self, Mag)> {
        if p < 2 {
            return Err(ArithError::Precision("working precision below 2 bits"));
        }
        let len = self.m.bit_len();
        if len <= u64::from(p) {
            return Ok((self.clone(), Mag::zero()));
        }
        let shift = len - u64::from(p);
        let (q, inexact) = self.m.shr_trunc(shift);
        let e = check_exp("rounded exponent", i128::from(self.e) + i128::from(shift))?;
        let err = if inexact { Mag::pow2(e)? } else { Mag::zero() };
        Ok((Self::new(q, e)?, err))
    }
    /// Truncation of a rational to about `p` bits and an error bound.
    pub fn from_rat(q: &BigRat, p: u32) -> AResult<(Self, Mag)> {
        if p < 2 {
            return Err(ArithError::Precision("working precision below 2 bits"));
        }
        if q.is_zero() {
            return Ok((Self::zero(), Mag::zero()));
        }
        let k = i128::from(p) + i128::from(q.den().bit_len()) - i128::from(q.num().bit_len()) + 1;
        let k = check_exp("rational scaling", k)?;
        let (t, r) = if k >= 0 {
            check_bits(
                "scaled numerator",
                u128::from(q.num().bit_len()) + k as u128,
            )?;
            q.num().shl(k as u64).divrem(q.den())
        } else {
            check_bits(
                "scaled denominator",
                u128::from(q.den().bit_len()) + k.unsigned_abs() as u128,
            )?;
            q.num().divrem(&q.den().shl(k.unsigned_abs()))
        };
        let neg_k = check_exp("rational scaling", -i128::from(k))?;
        let err = if r.is_zero() {
            Mag::zero()
        } else {
            Mag::pow2(neg_k)?
        };
        Ok((Self::new(t, neg_k)?, err))
    }
    /// Exact rational value.
    pub fn to_rat(&self) -> AResult<BigRat> {
        check_bits(
            "dyadic to rational",
            u128::from(self.m.bit_len()) + u128::from(self.e.unsigned_abs()),
        )?;
        Ok(if self.e >= 0 {
            BigRat::from_int(self.m.shl(self.e as u64))
        } else {
            BigRat::new(self.m.clone(), BigInt::one().shl(self.e.unsigned_abs()))?
        })
    }
    /// Rigorous `f64` bounds `lo <= self <= hi` (outward rounded).
    pub fn to_f64_bounds(&self) -> (f64, f64) {
        if self.is_zero() {
            return (0.0, 0.0);
        }
        let (top, shift, inexact) = self.m.top_bits(53);
        let exp = self.e + shift as i64;
        let lo_mag = ldexp_once(top as f64, exp).next_down().max(0.0);
        let hi_top = if inexact { top + 1 } else { top };
        let hi_mag = ldexp_once(hi_top as f64, exp).next_up();
        if self.m.is_negative() {
            (-hi_mag, -lo_mag)
        } else {
            (lo_mag, hi_mag)
        }
    }
    /// Approximate `f64` for display and for non-rigorous estimates only.
    pub fn to_f64_display(&self) -> f64 {
        let (lo, hi) = self.to_f64_bounds();
        0.5 * lo + 0.5 * hi
    }
}

/// `x * 2^exp` for `1 <= x < 2^54` with at most one rounding step.
fn ldexp_once(x: f64, exp: i64) -> f64 {
    let two = |k: i64| f64::from_bits(((k + 1023) as u64) << 52);
    if (-1022..=1023).contains(&exp) {
        x * two(exp)
    } else if exp > 1023 {
        if exp - 1023 > 1023 {
            f64::INFINITY
        } else {
            x * two(1023) * two(exp - 1023)
        }
    } else if exp + 1022 < -1022 {
        0.0
    } else {
        // x * 2^-1022 is exact and normal; the second factor is a normal power of two.
        x * two(-1022) * two(exp + 1022)
    }
}

impl fmt::Display for Dyadic {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:.6e}", self.to_f64_display())
    }
}

/// An upper bound `>= 0`, or `+inf` (not computed / unbounded).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mag(Option<Dyadic>);

impl Mag {
    pub fn zero() -> Self {
        Self(Some(Dyadic::zero()))
    }
    pub fn infinite() -> Self {
        Self(None)
    }
    pub fn pow2(e: i64) -> AResult<Self> {
        Ok(Self(Some(Dyadic::pow2(e)?)))
    }
    pub fn is_infinite(&self) -> bool {
        self.0.is_none()
    }
    pub fn is_finite(&self) -> bool {
        self.0.is_some()
    }
    pub fn is_zero(&self) -> bool {
        self.0.as_ref().is_some_and(Dyadic::is_zero)
    }
    pub fn finite(&self) -> Option<&Dyadic> {
        self.0.as_ref()
    }
    /// `|d|` rounded up to 64 mantissa bits.
    pub fn from_abs(d: &Dyadic) -> AResult<Self> {
        let a = d.abs();
        let len = a.m.bit_len();
        if len <= 64 {
            return Ok(Self(Some(a)));
        }
        let shift = len - 64;
        let (q, inexact) = a.m.shr_trunc(shift);
        let q = if inexact { &q + &BigInt::one() } else { q };
        let e = check_exp("magnitude exponent", i128::from(a.e) + i128::from(shift))?;
        Ok(Self(Some(Dyadic::new(q, e)?)))
    }
    /// Upper bound on `|q|`.
    pub fn from_rat_up(q: &BigRat) -> AResult<Self> {
        let (t, err) = Dyadic::from_rat(&q.abs(), 64)?;
        Self::from_abs(&t)?.add(&err)
    }
    /// `10^-digits` rounded **up**: only for *radii* (inputs that must not be
    /// understated). Never use it as an acceptance threshold; see
    /// [`crate::endpoint_cert::decision::Tolerance`].
    pub fn pow10_neg_up(digits: u32) -> AResult<Self> {
        Self::from_rat_up(&BigRat::pow10(-i64::from(digits))?)
    }
    pub fn add(&self, o: &Self) -> AResult<Self> {
        match (&self.0, &o.0) {
            (Some(a), Some(b)) => Self::from_abs(&a.add(b)?),
            _ => Ok(Self::infinite()),
        }
    }
    /// Product of two bounds. An exact zero times an unbounded bound of a
    /// *finite* quantity is zero (the contribution is exactly absent).
    pub fn mul(&self, o: &Self) -> AResult<Self> {
        if self.is_zero() || o.is_zero() {
            return Ok(Self::zero());
        }
        match (&self.0, &o.0) {
            (Some(a), Some(b)) => Self::from_abs(&a.mul(b)?),
            _ => Ok(Self::infinite()),
        }
    }
    pub fn max(&self, o: &Self) -> Self {
        if self.le(o) { o.clone() } else { self.clone() }
    }
    /// `self <= |d|`? An unbounded `self` is never known to be `<=`.
    pub fn le_abs(&self, d: &Dyadic) -> bool {
        match &self.0 {
            None => false,
            Some(m) => m.cmp_abs(d) != Ordering::Greater,
        }
    }
    /// `self < |d|`? An unbounded `self` is never `<`.
    pub fn lt_abs(&self, d: &Dyadic) -> bool {
        match &self.0 {
            None => false,
            Some(m) => m.cmp_abs(d) == Ordering::Less,
        }
    }
    /// `self <= o`? An unbounded `self` is never known to be `<=` anything,
    /// including another unbounded value (v1 accepted `inf <= inf`).
    pub fn le(&self, o: &Self) -> bool {
        match (&self.0, &o.0) {
            (None, _) => false,
            (Some(_), None) => true,
            (Some(a), Some(b)) => a.cmp_value(b) != Ordering::Greater,
        }
    }
    /// `self < 1` exactly.
    pub fn lt_one(&self) -> bool {
        match &self.0 {
            None => false,
            Some(a) => a.cmp_value(&Dyadic::from_i64(1)) == Ordering::Less,
        }
    }
    /// Exact rational value of a finite bound; `None` if unbounded.
    pub fn to_rat(&self) -> AResult<Option<BigRat>> {
        self.0.as_ref().map(Dyadic::to_rat).transpose()
    }
    /// Upward-rounded square root.
    pub fn sqrt_up(&self) -> AResult<Self> {
        let Some(d) = &self.0 else {
            return Ok(Self::infinite());
        };
        if d.is_zero() {
            return Ok(Self::zero());
        }
        let (mut m, mut e) = (d.m.abs(), i128::from(d.e));
        if e % 2 != 0 {
            m = m.shl(1);
            e -= 1;
        }
        let len = m.bit_len();
        if len < 130 {
            let s = (130 - len + 1) & !1;
            m = m.shl(s);
            e -= i128::from(s);
        }
        let r = m.isqrt_floor().expect("nonnegative");
        let r = if &r * &r == m { r } else { &r + &BigInt::one() };
        let e = check_exp("square root exponent", e / 2)?;
        Self::from_abs(&Dyadic::new(r, e)?)
    }
    /// `self / den`, rounded up, for an exact positive `den`.
    pub fn div_up(&self, den: &Dyadic) -> AResult<Self> {
        if den.signum() <= 0 {
            return Err(ArithError::DivisionByZero(
                "division of a bound by a nonpositive value",
            ));
        }
        let Some(n) = &self.0 else {
            return Ok(Self::infinite());
        };
        Self::from_rat_up(&n.to_rat()?.div(&den.to_rat()?)?)
    }
    pub fn to_f64_up(&self) -> f64 {
        match &self.0 {
            None => f64::INFINITY,
            Some(d) => d.to_f64_bounds().1,
        }
    }
}
impl fmt::Display for Mag {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.0 {
            None => write!(f, "inf"),
            Some(_) => write!(f, "{:.3e}", self.to_f64_up()),
        }
    }
}

/// Real ball `mid +- rad`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ball {
    pub mid: Dyadic,
    pub rad: Mag,
}

impl Ball {
    pub fn exact(mid: Dyadic) -> Self {
        Self {
            mid,
            rad: Mag::zero(),
        }
    }
    pub fn zero() -> Self {
        Self::exact(Dyadic::zero())
    }
    /// The whole line (unknown value).
    pub fn unbounded() -> Self {
        Self {
            mid: Dyadic::zero(),
            rad: Mag::infinite(),
        }
    }
    pub fn from_rat(q: &BigRat, p: u32) -> AResult<Self> {
        let (mid, rad) = Dyadic::from_rat(q, p)?;
        Ok(Self { mid, rad })
    }
    /// The ball `q +- r` for an exact rational centre and radius (rounded outward).
    pub fn from_rat_radius(q: &BigRat, r: &BigRat, p: u32) -> AResult<Self> {
        Self::from_rat(q, p)?.inflate(&Mag::from_rat_up(r)?)
    }
    pub fn inflate(&self, r: &Mag) -> AResult<Self> {
        Ok(Self {
            mid: self.mid.clone(),
            rad: self.rad.add(r)?,
        })
    }
    pub fn neg(&self) -> Self {
        Self {
            mid: self.mid.neg(),
            rad: self.rad.clone(),
        }
    }
    /// One rounded addition: its rounding error is charged to this partial sum.
    pub fn add(&self, o: &Self, p: u32) -> AResult<Self> {
        let (mid, err) = self.mid.add(&o.mid)?.round(p)?;
        Ok(Self {
            mid,
            rad: self.rad.add(&o.rad)?.add(&err)?,
        })
    }
    pub fn sub(&self, o: &Self, p: u32) -> AResult<Self> {
        self.add(&o.neg(), p)
    }
    /// One rounded product: `|a||rb| + |b||ra| + ra rb + rounding`, all upward.
    pub fn mul(&self, o: &Self, p: u32) -> AResult<Self> {
        let (mid, err) = self.mid.mul(&o.mid)?.round(p)?;
        let a = Mag::from_abs(&self.mid)?;
        let b = Mag::from_abs(&o.mid)?;
        let rad = a
            .mul(&o.rad)?
            .add(&b.mul(&self.rad)?)?
            .add(&self.rad.mul(&o.rad)?)?
            .add(&err)?;
        Ok(Self { mid, rad })
    }
    pub fn contains_zero(&self) -> bool {
        !self.rad.lt_abs(&self.mid)
    }
    pub fn excludes_zero(&self) -> bool {
        !self.contains_zero()
    }
    /// Does the ball contain the exact rational `q`? (exact comparison)
    pub fn contains_rat(&self, q: &BigRat) -> AResult<bool> {
        Ok(match self.rad.to_rat()? {
            None => true,
            Some(r) => (&self.mid.to_rat()? - q).abs() <= r,
        })
    }
    /// Upper bound on `|x|` for every `x` in the ball.
    pub fn abs_upper(&self) -> AResult<Mag> {
        Mag::from_abs(&self.mid)?.add(&self.rad)
    }
}
impl fmt::Display for Ball {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{} +- {}]", self.mid, self.rad)
    }
}

/// Rectangular complex enclosure.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CBall {
    pub re: Ball,
    pub im: Ball,
}

impl CBall {
    pub fn zero() -> Self {
        Self {
            re: Ball::zero(),
            im: Ball::zero(),
        }
    }
    pub fn unbounded() -> Self {
        Self {
            re: Ball::unbounded(),
            im: Ball::unbounded(),
        }
    }
    pub fn real(re: Ball) -> Self {
        Self {
            re,
            im: Ball::zero(),
        }
    }
    /// Box around an exact Gaussian rational: the conversion error of each
    /// component is the first reference box of every weighted term.
    pub fn from_gauss(q: &GaussRat, p: u32) -> AResult<Self> {
        Ok(Self {
            re: Ball::from_rat(&q.re, p)?,
            im: Ball::from_rat(&q.im, p)?,
        })
    }
    /// Exact box from `f64` parts (finite only).
    pub fn from_f64(re: f64, im: f64) -> AResult<Self> {
        Ok(Self {
            re: Ball::exact(Dyadic::from_f64(re)?),
            im: Ball::exact(Dyadic::from_f64(im)?),
        })
    }
    /// Inflate both components by `r`: a disk of modulus radius `r` lies in the box.
    pub fn inflate(&self, r: &Mag) -> AResult<Self> {
        Ok(Self {
            re: self.re.inflate(r)?,
            im: self.im.inflate(r)?,
        })
    }
    pub fn add(&self, o: &Self, p: u32) -> AResult<Self> {
        Ok(Self {
            re: self.re.add(&o.re, p)?,
            im: self.im.add(&o.im, p)?,
        })
    }
    pub fn sub(&self, o: &Self, p: u32) -> AResult<Self> {
        Ok(Self {
            re: self.re.sub(&o.re, p)?,
            im: self.im.sub(&o.im, p)?,
        })
    }
    /// Four rounded real products and two rounded sums, each with its own box.
    pub fn mul(&self, o: &Self, p: u32) -> AResult<Self> {
        Ok(Self {
            re: self.re.mul(&o.re, p)?.sub(&self.im.mul(&o.im, p)?, p)?,
            im: self.re.mul(&o.im, p)?.add(&self.im.mul(&o.re, p)?, p)?,
        })
    }
    pub fn contains_zero(&self) -> bool {
        self.re.contains_zero() && self.im.contains_zero()
    }
    pub fn excludes_zero(&self) -> bool {
        !self.contains_zero()
    }
    pub fn contains_gauss(&self, q: &GaussRat) -> AResult<bool> {
        Ok(self.re.contains_rat(&q.re)? && self.im.contains_rat(&q.im)?)
    }
    pub fn is_bounded(&self) -> bool {
        self.re.rad.is_finite() && self.im.rad.is_finite()
    }
    /// Upper bound on `|z|` via `|re| + |im|` (triangle inequality, upward).
    pub fn abs_upper_sum(&self) -> AResult<Mag> {
        self.re.abs_upper()?.add(&self.im.abs_upper()?)
    }
    /// Rigorous upper bound on the modulus `|z|`: `sqrt(re_up^2 + im_up^2)`,
    /// every step rounded upward. Never a round-to-nearest norm.
    pub fn abs_upper_modulus(&self) -> AResult<Mag> {
        let (a, b) = (self.re.abs_upper()?, self.im.abs_upper()?);
        a.mul(&a)?.add(&b.mul(&b)?)?.sqrt_up()
    }
    /// Largest component radius (component-max norm of the uncertainty).
    pub fn radius_component_max(&self) -> Mag {
        self.re.rad.max(&self.im.rad)
    }
    /// Upper bound on the modulus of the uncertainty: `sqrt(r_re^2 + r_im^2)`.
    pub fn radius_modulus_up(&self) -> AResult<Mag> {
        self.re
            .rad
            .mul(&self.re.rad)?
            .add(&self.im.rad.mul(&self.im.rad)?)?
            .sqrt_up()
    }
}
impl fmt::Display for CBall {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} + i {}", self.re, self.im)
    }
}

/// Outward-rounded `f64` interval, a cheap pre-filter. Fields are private so
/// a NaN endpoint can never be constructed. Each operation is done in
/// round-to-nearest and widened by one adjacent float in each direction
/// (`f64::next_down` / `next_up`, stable since Rust 1.86). An indeterminate
/// form (`0 * inf`, `inf - inf`) widens to the whole line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct F64Interval {
    lo: f64,
    hi: f64,
}
impl F64Interval {
    pub fn new(lo: f64, hi: f64) -> AResult<Self> {
        if lo.is_nan() || hi.is_nan() {
            return Err(ArithError::InvalidFloat("NaN interval endpoint"));
        }
        if lo > hi {
            return Err(ArithError::InvalidFloat("inverted interval"));
        }
        Ok(Self { lo, hi })
    }
    pub fn point(x: f64) -> AResult<Self> {
        Self::new(x, x)
    }
    pub fn entire() -> Self {
        Self {
            lo: f64::NEG_INFINITY,
            hi: f64::INFINITY,
        }
    }
    pub fn lo(self) -> f64 {
        self.lo
    }
    pub fn hi(self) -> f64 {
        self.hi
    }
    pub fn from_dyadic(d: &Dyadic) -> Self {
        let (lo, hi) = d.to_f64_bounds();
        Self { lo, hi }
    }
    pub fn is_entire(self) -> bool {
        self.lo == f64::NEG_INFINITY && self.hi == f64::INFINITY
    }
    pub fn contains_zero(self) -> bool {
        self.lo <= 0.0 && 0.0 <= self.hi
    }
    fn outward(lo: f64, hi: f64) -> Self {
        if lo.is_nan() || hi.is_nan() || lo > hi {
            return Self::entire();
        }
        Self {
            lo: lo.next_down(),
            hi: hi.next_up(),
        }
    }
    /// Checked reciprocal: an interval containing zero is an error.
    pub fn recip(self) -> AResult<Self> {
        if self.contains_zero() {
            return Err(ArithError::DivisionByZero(
                "reciprocal of an interval containing zero",
            ));
        }
        Ok(Self::outward(1.0 / self.hi, 1.0 / self.lo))
    }
    /// Checked directed division `self / o`.
    pub fn checked_div(self, o: Self) -> AResult<Self> {
        Ok(self * o.recip()?)
    }
}

impl std::ops::Add for F64Interval {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self::outward(self.lo + o.lo, self.hi + o.hi)
    }
}
impl std::ops::Neg for F64Interval {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}
impl std::ops::Sub for F64Interval {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + (-o)
    }
}
impl std::ops::Mul for F64Interval {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let c = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        if c.iter().any(|x| x.is_nan()) {
            return Self::entire();
        }
        let lo = c.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = c.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        Self::outward(lo, hi)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(s: &str) -> BigRat {
        BigRat::parse(s).unwrap()
    }

    #[test]
    fn rounding_error_is_an_upper_bound() {
        let third = r("1/3");
        for p in [8u32, 53, 236, 400] {
            let b = Ball::from_rat(&third, p).unwrap();
            assert!(b.contains_rat(&third).unwrap());
            assert!(!b.rad.is_zero());
        }
        assert!(Ball::from_rat(&r("3/8"), 8).unwrap().rad.is_zero());
        assert!(Ball::from_rat(&third, 1).is_err());
    }

    #[test]
    fn ten_to_48_unit_residual_is_exact_at_236_bits() {
        let big = r("1000000000000000000000000000000000000000000000000");
        let a = Ball::from_rat(&big, 236).unwrap();
        let b = Ball::from_rat(&(&BigRat::one() - &big), 236).unwrap();
        let s = a.add(&b, 236).unwrap();
        assert!(s.rad.is_zero());
        assert!(s.excludes_zero());
        assert_eq!(s.mid, Dyadic::from_i64(1));
    }

    #[test]
    fn exponent_and_size_limits_are_controlled_errors() {
        assert!(Dyadic::pow2(i64::MAX).is_err());
        assert!(Dyadic::pow2(i64::MIN).is_err());
        let big = Dyadic::pow2(crate::endpoint_cert::arith::MAX_EXP).unwrap();
        assert!(big.mul(&big).is_err());
        let tiny = Dyadic::pow2(-crate::endpoint_cert::arith::MAX_EXP).unwrap();
        assert!(big.add(&tiny).is_err(), "alignment shift beyond MAX_BITS");
        assert_eq!(
            big.cmp_value(&tiny),
            Ordering::Greater,
            "comparison needs no shift"
        );
        assert!(big.to_rat().is_err());
        assert!(
            Mag::pow2(crate::endpoint_cert::arith::MAX_EXP)
                .unwrap()
                .mul(&Mag::pow2(1).unwrap())
                .is_err()
        );
    }

    #[test]
    fn infinite_bounds_are_never_le() {
        assert!(!Mag::infinite().le(&Mag::infinite()));
        assert!(!Mag::infinite().le(&Mag::zero()));
        assert!(Mag::zero().le(&Mag::infinite()));
        assert!(!Mag::infinite().lt_one());
        assert!(Ball::unbounded().contains_zero());
    }

    #[test]
    fn sqrt_and_division_round_up() {
        let two = Mag::pow2(1).unwrap();
        let s = two.sqrt_up().unwrap();
        let sr = s.to_rat().unwrap().unwrap();
        assert!(
            &sr * &sr >= r("2") && &sr * &sr < &r("2") + &r("1e-17"),
            "64-bit upward root"
        );
        let four = Mag::pow2(2).unwrap();
        assert_eq!(four.sqrt_up().unwrap(), two);
        let third = Mag::from_abs(&Dyadic::from_i64(1))
            .unwrap()
            .div_up(&Dyadic::from_i64(3))
            .unwrap();
        assert!(third.to_rat().unwrap().unwrap() >= r("1/3"));
        assert!(Mag::zero().div_up(&Dyadic::zero()).is_err());
    }

    #[test]
    fn modulus_bound_is_rigorous_upper() {
        let z = CBall::from_gauss(&GaussRat::new(r("3"), r("4")), 64).unwrap();
        let m = z.abs_upper_modulus().unwrap().to_rat().unwrap().unwrap();
        assert!(m >= r("5") && m < r("5.000000001"));
        let w = CBall::from_gauss(&GaussRat::new(r("1/3"), r("1/7")), 64).unwrap();
        let mu = w.abs_upper_modulus().unwrap().to_rat().unwrap().unwrap();
        assert!(&mu * &mu >= GaussRat::new(r("1/3"), r("1/7")).norm_sq());
    }

    #[test]
    fn f64_bounds_are_outward() {
        let d = Dyadic::from_rat(&r("1e-300"), 300).unwrap().0;
        let (lo, hi) = d.to_f64_bounds();
        assert!(lo < 1e-300 && 1e-300 < hi);
        let tiny = Dyadic::pow2(-1100).unwrap();
        let (lo, hi) = tiny.to_f64_bounds();
        assert!(lo <= 0.0 && hi > 0.0);
        let p = |x: f64| F64Interval::point(x).unwrap();
        let i = p(0.1) + p(0.2);
        assert!(i.lo() <= 0.30000000000000004 && 0.3 <= i.hi());
        let j = p(1e16) + p(1.0) - p(1e16);
        let k = F64Interval::new(-2.0, 3.0).unwrap() * p(1.0 / 3.0);
        assert!(k.lo() <= -2.0 / 3.0 && 1.0 <= k.hi() && k.contains_zero());
        assert!(j.lo() <= 1.0 && 1.0 <= j.hi());
        assert_eq!(Dyadic::from_f64(0.375).unwrap().to_rat().unwrap(), r("3/8"));
        assert_eq!(
            Dyadic::from_f64(-f64::from_bits(1)).unwrap(),
            Dyadic::pow2(-1074).unwrap().neg()
        );
    }
}
