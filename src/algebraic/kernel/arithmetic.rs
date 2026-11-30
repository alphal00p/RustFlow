//! Exact, multiprecision and double-double arithmetic of the kernel.
use super::*;

// ---------------------------------------------------------------------------
// Arithmetic
// ---------------------------------------------------------------------------

/// The ring operations shared by exact and floating evaluation on a line.
pub(super) trait Ring: Copy {
    type Number: Clone;
    fn rational(self, re: &Rational, im: &Rational) -> Self::Number;
    fn add(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn mul(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn is_zero(self, a: &Self::Number) -> bool;
    fn zero(self) -> Self::Number {
        self.rational(&Rational::zero(), &Rational::zero())
    }
    fn one(self) -> Self::Number {
        self.rational(&Rational::one(), &Rational::zero())
    }
}

/// Fixed-precision complex arithmetic of one transport.
pub(super) trait Arithmetic: Ring {
    /// Binary digits of one real component.
    fn bits(self) -> u32;
    fn import(self, value: &C) -> Self::Number;
    /// Exact image of a number at `bits` binary digits or more.
    fn export(self, value: &Self::Number, bits: u32) -> C;
    fn sub(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn div(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn neg(self, a: &Self::Number) -> Self::Number;
    fn times_integer(self, a: &Self::Number, n: usize) -> Self::Number;
    fn over_integer(self, a: &Self::Number, n: usize) -> Self::Number;
    /// Principal square root with a negative real axis mapped to `+i sqrt|a|`.
    fn principal_sqrt(self, a: &Self::Number) -> Result<Self::Number>;
    /// The modulus in binary64 for the error accounts: at least
    /// `f64::MIN_POSITIVE` for a nonzero number, see [`normal_up`].
    fn magnitude(self, a: &Self::Number) -> f64;
    /// The modulus rounded to the nearest binary64 number, which can be
    /// subnormal or zero for a nonzero number: for divisors, see
    /// [`magnitude_below`].
    fn nearest_magnitude(self, a: &Self::Number) -> f64;
    /// An upper bound of the modulus within a few rounding units, cheaper
    /// than [`Arithmetic::magnitude`] where it is only a scale.
    fn magnitude_bound(self, a: &Self::Number) -> f64 {
        self.magnitude(a)
    }
    /// The modulus as a [`Wide`] account, rounded to the nearest, also
    /// outside the binary64 range.
    fn wide_magnitude(self, a: &Self::Number) -> Wide {
        Wide::from(self.nearest_magnitude(a))
    }
    /// The moduli of the real and the imaginary component, rounded to the
    /// nearest binary64 numbers: for the tests of the
    /// [double-double domain](in_domain), which measure each component.
    fn component_moduli(self, a: &Self::Number) -> (f64, f64);
    /// Whether the real and the imaginary component are negative; a zero of
    /// either sign is not.
    fn negative_components(self, a: &Self::Number) -> (bool, bool);
    /// Whether this arithmetic keeps to the [double-double domain](in_domain):
    /// each component of every number it imports or forms where the
    /// estimates rely on it is zero or has a modulus in `[2^-400, 2^400]`.
    /// Multiprecision numbers have no such limit.
    fn bounded(self) -> bool {
        false
    }
    /// Whether every coefficient of a series is real or imaginary.
    fn shape(self, _series: &[Self::Number]) -> Shape {
        Shape::Complex
    }
    /// `sum_{l = first}^{k} a[l] * b[k - l]`, with `shape` describing `a`.
    fn convolution(
        self,
        a: &[Self::Number],
        _shape: Shape,
        b: &[Self::Number],
        k: usize,
        first: usize,
    ) -> Self::Number {
        let mut sum = self.zero();
        for l in first..=k {
            sum = self.add(&sum, &self.mul(&a[l], &b[k - l]));
        }
        sum
    }
    /// One row of the recurrence: the sum over `entries` of the convolutions
    /// of `matrix[entry]` with `solution[offset + columns[entry]]`.
    #[allow(clippy::too_many_arguments)]
    fn row_convolution(
        self,
        entries: Range<usize>,
        columns: &[usize],
        offset: usize,
        matrix: &[Vec<Self::Number>],
        shapes: &[Shape],
        solution: &[Vec<Self::Number>],
        k: usize,
        first: usize,
    ) -> Self::Number {
        let mut sum = self.zero();
        for index in entries {
            sum = self.add(
                &sum,
                &self.convolution(
                    &matrix[index],
                    shapes[index],
                    &solution[offset + columns[index]],
                    k,
                    first,
                ),
            );
        }
        sum
    }
    /// Binary exponent of the relative rounding unit of one operation.
    fn rounding_exponent(self) -> i64 {
        1 - i64::from(self.bits())
    }
    /// Binary exponent of the relative rounding unit of one plain addition,
    /// multiplication or division, without the dot products of the
    /// recurrence that [`Arithmetic::rounding_exponent`] also covers.
    fn operation_exponent(self) -> i64 {
        self.rounding_exponent()
    }
    /// `magnitude` times the relative rounding unit of one operation, by
    /// exponent arithmetic: the unit itself leaves the binary64 range above
    /// 1075 bits, but the product never vanishes for a positive magnitude
    /// (see [`scaled_up`]). Every rounding estimate of the kernel is formed
    /// this way, never as a product with the unit.
    fn rounding(self, magnitude: f64) -> f64 {
        scaled_up(magnitude, self.rounding_exponent())
    }
}

// ---------------------------------------------------------------------------
// Binary64 error accounts
// ---------------------------------------------------------------------------
//
// The error estimates of a transport are nonnegative binary64 numbers. A
// product, quotient or conversion whose exact value is positive but below the
// binary64 normal range is raised to `f64::MIN_POSITIVE` by the helpers
// below: it is then never zero, and never smaller than its exact value, so a
// later product with a large factor (a weight or a coefficient of 10^300)
// cannot erase an error. Within the normal range the helpers return the
// plain binary64 result, whose relative rounding the export widening covers.

/// `2^k` exactly, also below the normal range, where `powi` returns zero
/// (it divides one by `2^-k`, which overflows); zero below `2^-1074`.
pub(super) fn power_of_two(k: i32) -> f64 {
    match k {
        1024.. => f64::INFINITY,
        -1022..=1023 => f64::from_bits(((k + 1023) as u64) << 52),
        -1074..=-1023 => f64::from_bits(1 << (k + 1074)),
        _ => 0.0,
    }
}

/// The smallest subnormal binary64 number, `2^-1074`: a product or quotient
/// whose exact value lies below the normal range is rounded by at most half
/// of it.
pub(super) const SUBNORMAL_UNIT: f64 = f64::from_bits(1);

/// Slack for a sum of `terms` products whose factors after the first are at
/// most one (at most 8/3 in a geometric tail): each loses at most half a
/// subnormal unit below the normal range, and later factors only shrink
/// that. Three units per term and eight more cover such a sum with its tail.
/// The slack, `(3 terms + 8) 2^-1074`, is below half a unit in the last place
/// of every sum of at least `2^-1012` for series of up to 167 terms (81 at
/// the series order 80 of the Higgs+jet benchmark), and of every sum of at
/// least about `2^-1001` for the largest series order: it vanishes in the
/// rounding of such sums and changes no bound well inside the normal range.
/// Zero for a series that is zero, whose sums are exact.
#[inline(always)]
pub(super) fn underflow_slack(terms: usize, nonzero: bool) -> f64 {
    if nonzero {
        (3 * terms + 8) as f64 * SUBNORMAL_UNIT
    } else {
        0.0
    }
}

/// `value`, raised to `f64::MIN_POSITIVE` if it is positive and below the
/// normal range.
#[inline(always)]
pub(super) fn normal_up(value: f64) -> f64 {
    if value > 0.0 && value < f64::MIN_POSITIVE {
        f64::MIN_POSITIVE
    } else {
        value
    }
}

/// `a * b` of nonnegative accounts, raised to `f64::MIN_POSITIVE` if both
/// factors are positive and the product is below the normal range. NaN and
/// infinity pass through.
#[inline(always)]
pub(super) fn mul_up(a: f64, b: f64) -> f64 {
    let product = a * b;
    // Non-short-circuit `&`: a select, not branches, in the hot loops.
    if (product < f64::MIN_POSITIVE) & (a > 0.0) & (b > 0.0) {
        f64::MIN_POSITIVE
    } else {
        product
    }
}

/// `a * b` of nonnegative sizes: zero when either is exactly zero, also next
/// to an infinite one, which stands for a finite size beyond the binary64
/// range (a letter coefficient of `10^400`); otherwise [`mul_up`]. NaN passes
/// through.
#[inline(always)]
pub(super) fn size_product(a: f64, b: f64) -> f64 {
    if (a == 0.0 && !b.is_nan()) || (b == 0.0 && !a.is_nan()) {
        0.0
    } else {
        mul_up(a, b)
    }
}

/// `a / b` of a nonnegative account by a positive finite scale, raised to
/// `f64::MIN_POSITIVE` if `a` is positive and the quotient is below the
/// normal range. NaN passes through.
#[inline(always)]
pub(super) fn div_up(a: f64, b: f64) -> f64 {
    let quotient = a / b;
    if (quotient < f64::MIN_POSITIVE) & (a > 0.0) {
        f64::MIN_POSITIVE
    } else {
        quotient
    }
}

/// `span^l` for `l < length` by repeated multiplication from one, each power
/// raised to `f64::MIN_POSITIVE` below the binary64 range. One table per
/// attempt serves every series, so no product chain runs per series.
pub(super) fn span_powers(span: f64, length: usize) -> Vec<f64> {
    let mut powers = Vec::with_capacity(length);
    let mut power = 1.0;
    for _ in 0..length {
        powers.push(power);
        power = mul_up(power, span);
    }
    powers
}

/// `magnitude * 2^exponent` for a nonnegative `magnitude` and `exponent <= 0`,
/// by exponent arithmetic: each factor `2^k`, `-1022 <= k < 0`, is normal, and
/// a product that stays in the normal range is exact. A positive result below
/// the normal range is raised to `f64::MIN_POSITIVE`, an upper bound of the
/// exact product. NaN and infinity pass through.
pub(super) fn scaled_up(magnitude: f64, exponent: i64) -> f64 {
    let positive = magnitude > 0.0;
    let mut value = magnitude;
    let mut exponent = exponent;
    while exponent < 0 && value >= f64::MIN_POSITIVE && value.is_finite() {
        let k = exponent.max(-1022);
        value *= power_of_two(k as i32);
        exponent -= k;
    }
    if positive && value < f64::MIN_POSITIVE {
        f64::MIN_POSITIVE
    } else {
        value
    }
}

/// The relative floor `10^-digits` of supplied evidence in binary64, at least
/// `f64::MIN_POSITIVE` and never more than one unit (`2^-52` relative) below
/// the exact power:
///
/// - up to 307 digits, `powi` where it lies at most that far below `10^-digits`
///   or above it (every count up to 64 digits, as in earlier versions), and
///   otherwise `10^-digits` rounded upward (`powi` falls up to 3.4 units
///   below the exact power);
/// - beyond 307 digits the normal floor, which exceeds `10^-digits`
///   (`-(digits as i32)` would also overflow above `i32::MAX`).
///
/// The floor is then rounded once more as the factor of a product (the
/// weight, the growth bound) before its export, which widens it by four
/// units: an exported floor is never below the exact one.
pub(super) fn decimal_floor(digits: u32) -> f64 {
    match decimal_floors().get(digits as usize) {
        Some(&floor) => floor,
        None => f64::MIN_POSITIVE,
    }
}

/// [`decimal_floor`] for 0 to 307 digits, computed once against the exact
/// powers.
fn decimal_floors() -> &'static [f64; 308] {
    static FLOORS: std::sync::OnceLock<[f64; 308]> = std::sync::OnceLock::new();
    FLOORS.get_or_init(|| {
        let ten = Rational::from(10);
        let lower = Rational::one() - Rational::from((1, 1_i64 << 52));
        let mut exact = Rational::one();
        let mut floors = [0.0; 308];
        for (digits, floor) in floors.iter_mut().enumerate() {
            if digits > 0 {
                exact = &exact / &ten;
            }
            // black_box: the run-time `powi` of earlier versions, which the
            // compiler would evaluate differently for constant arguments.
            let power = std::hint::black_box(10.0_f64).powi(-std::hint::black_box(digits as i32));
            *floor = match Rational::try_from(power) {
                Ok(value) if value >= &exact * &lower => power,
                _ => rounded_up(&exact),
            };
        }
        floors
    })
}

/// The smallest binary64 number not below a positive rational in the normal
/// range.
fn rounded_up(exact: &Rational) -> f64 {
    let exact_of = |value: f64| Rational::try_from(value).ok();
    let mut value = exact.to_f64();
    while exact_of(value).is_some_and(|v| &v < exact) {
        value = f64::from_bits(value.to_bits() + 1);
    }
    while value > f64::MIN_POSITIVE {
        let below = f64::from_bits(value.to_bits() - 1);
        if exact_of(below).is_some_and(|v| &v >= exact) {
            value = below;
        } else {
            break;
        }
    }
    value
}

/// `scale * 10^-digits` for a finite `scale >= 1`, at least
/// `f64::MIN_POSITIVE`: the product with [`decimal_floor`] up to 307 digits
/// (the export widening covers its rounding, see there), and beyond the exact
/// product rounded upward, so that a large scale keeps a floor that
/// `10^-digits` alone cannot represent (`10^290 * 10^-325 = 10^-35`). Beyond
/// 616 digits even `f64::MAX * 10^-digits` lies below the normal range.
pub(super) fn scaled_decimal_floor(scale: f64, digits: u32) -> f64 {
    if digits <= 307 {
        return mul_up(decimal_floor(digits), scale);
    }
    if digits > 616 || !scale.is_finite() {
        return if scale.is_finite() {
            f64::MIN_POSITIVE
        } else {
            scale
        };
    }
    let Ok(scale) = Rational::try_from(scale) else {
        return f64::MIN_POSITIVE;
    };
    let exact = &scale / &Rational::from(Integer::from(10).pow(u64::from(digits)));
    match Rational::try_from(f64::MIN_POSITIVE) {
        Ok(normal) if exact > normal => rounded_up(&exact),
        _ => f64::MIN_POSITIVE,
    }
}

/// A nonnegative account `mantissa * 2^exponent` whose exponent is not
/// limited to the binary64 range. The rounding estimates of the letters are
/// kept this way: a rounding unit far below `2^-1074` (above 1075 bits) is
/// multiplied by a letter's cancellation, a constant and coefficients up to
/// `10^308` before the result is an error of a coefficient. Each operation
/// rounds the mantissas once and adds exponents exactly, so wherever the
/// plain binary64 products stay in the normal range the result equals them
/// bit for bit. A zero account is zero whatever exponents its factors bring,
/// and NaN and infinity carry no exponent.
#[derive(Clone, Copy, Debug)]
pub(super) struct Wide {
    /// Zero, NaN, infinity, or in `[1, 2)`.
    mantissa: f64,
    exponent: i64,
}

impl Wide {
    pub(super) const ZERO: Self = Self {
        mantissa: 0.0,
        exponent: 0,
    };

    /// `mantissa * 2^exponent` for a mantissa from `split`: zero, NaN and
    /// infinity with the exponent zero.
    fn new(mantissa: f64, exponent: i64) -> Self {
        if mantissa == 0.0 {
            Self::ZERO
        } else if mantissa.is_finite() {
            Self { mantissa, exponent }
        } else {
            Self {
                mantissa,
                exponent: 0,
            }
        }
    }

    /// `value` with its binary exponent split off.
    pub(super) fn from(value: f64) -> Self {
        let (mantissa, exponent) = split(value);
        Self { mantissa, exponent }
    }

    /// `self * factor`. A zero factor or account gives zero also next to an
    /// infinite one, which stands for a finite bound beyond the binary64
    /// range; a NaN is kept.
    pub(super) fn times(self, factor: f64) -> Self {
        if (factor == 0.0 && !self.mantissa.is_nan()) || (self.mantissa == 0.0 && !factor.is_nan())
        {
            return Self::ZERO;
        }
        let (mantissa, exponent) = split(factor);
        let (mantissa, shift) = split(self.mantissa * mantissa);
        Self::new(mantissa, self.exponent + exponent + shift)
    }

    /// `self * other` of two accounts: zero where either is zero, also next
    /// to an infinite one; a NaN is kept.
    pub(super) fn product(self, other: Self) -> Self {
        if (other.mantissa == 0.0 && !self.mantissa.is_nan())
            || (self.mantissa == 0.0 && !other.mantissa.is_nan())
        {
            return Self::ZERO;
        }
        let (mantissa, shift) = split(self.mantissa * other.mantissa);
        Self::new(mantissa, self.exponent + other.exponent + shift)
    }

    /// `self / divisor` for a positive divisor.
    pub(super) fn over(self, divisor: f64) -> Self {
        let (mantissa, exponent) = split(divisor);
        let (mantissa, shift) = split(self.mantissa / mantissa);
        Self::new(mantissa, self.exponent - exponent + shift)
    }

    /// `self * 2^exponent`, exactly.
    pub(super) fn scaled(self, exponent: i64) -> Self {
        Self::new(self.mantissa, self.exponent + exponent)
    }

    /// `self + other`; a term below `2^-1074` of the other is below the
    /// rounding of the sum. Accounts are nonnegative: a NaN is kept, and an
    /// infinite account absorbs every other.
    pub(super) fn plus(self, other: Self) -> Self {
        if !self.mantissa.is_finite() || !other.mantissa.is_finite() {
            return Self::new(self.mantissa + other.mantissa, 0);
        }
        let (large, small) =
            if other.mantissa == 0.0 || (self.mantissa != 0.0 && self.exponent >= other.exponent) {
                (self, other)
            } else {
                (other, self)
            };
        if small.mantissa == 0.0 {
            return large;
        }
        let shift = (small.exponent - large.exponent).max(-1075) as i32;
        let (mantissa, carry) = split(large.mantissa + small.mantissa * power_of_two(shift));
        Self::new(mantissa, large.exponent + carry)
    }

    /// The larger of two accounts; a NaN is kept.
    pub(super) fn larger(self, other: Self) -> Self {
        if self.mantissa.is_nan() || other.mantissa == 0.0 {
            return self;
        }
        if other.mantissa.is_nan() || self.mantissa == 0.0 {
            return other;
        }
        let key = |a: &Self| {
            // Infinity is returned with exponent zero by `split`.
            (a.mantissa.is_infinite(), a.exponent)
        };
        let larger = match key(&self).cmp(&key(&other)) {
            std::cmp::Ordering::Greater => true,
            std::cmp::Ordering::Less => false,
            std::cmp::Ordering::Equal => self.mantissa >= other.mantissa,
        };
        if larger { self } else { other }
    }

    /// The smaller of two accounts; a NaN is kept.
    pub(super) fn smaller(self, other: Self) -> Self {
        if self.mantissa.is_nan() || other.mantissa.is_nan() {
            return Self::new(f64::NAN, 0);
        }
        let larger = self.larger(other);
        if larger.mantissa.to_bits() == self.mantissa.to_bits() && larger.exponent == self.exponent
        {
            other
        } else {
            self
        }
    }

    /// `self / other` in binary64 for a positive finite `other`, below the
    /// normal range as zero or subnormal.
    pub(super) fn ratio(self, other: Self) -> f64 {
        if !self.mantissa.is_finite() || self.mantissa == 0.0 {
            return self.mantissa;
        }
        let shift = self.exponent - other.exponent;
        (self.mantissa / other.mantissa) * power_of_two(shift.clamp(-1100, 1100) as i32)
    }

    /// The value in binary64: infinite above the binary64 range, and raised
    /// to `f64::MIN_POSITIVE` below it when positive.
    pub(super) fn value(self) -> f64 {
        if !self.mantissa.is_finite() || self.mantissa == 0.0 {
            return self.mantissa;
        }
        if self.exponent > 1023 {
            return f64::INFINITY;
        }
        if self.exponent >= -1022 {
            return self.mantissa * power_of_two(self.exponent as i32);
        }
        scaled_up(self.mantissa, self.exponent)
    }

    /// The binary exponent of a positive finite account: it lies in
    /// `[2^exponent, 2^(exponent + 1))`. `None` for zero, NaN and infinity.
    pub(super) fn exponent(self) -> Option<i64> {
        (self.mantissa.is_finite() && self.mantissa != 0.0).then_some(self.exponent)
    }

    /// The value, if it lies in the binary64 normal range or is zero.
    pub(super) fn normal(self) -> Option<f64> {
        if self.mantissa == 0.0 {
            return Some(0.0);
        }
        (self.mantissa.is_finite() && (-1022..=1023).contains(&self.exponent))
            .then(|| self.mantissa * power_of_two(self.exponent as i32))
    }
}

/// `value = mantissa * 2^exponent` with the mantissa in `[1, 2)`; zero, NaN
/// and infinity are returned with exponent zero.
#[inline(always)]
fn split(value: f64) -> (f64, i64) {
    if value == 0.0 || !value.is_finite() {
        return (value, 0);
    }
    let (value, offset) = if value.abs() < f64::MIN_POSITIVE {
        (value * power_of_two(64), -64)
    } else {
        (value, 0)
    };
    let bits = value.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i64 - 1023;
    let mantissa = f64::from_bits((bits & !(0x7ff_u64 << 52)) | (1023_u64 << 52));
    (mantissa, exponent + offset)
}

/// A lower bound of the modulus of `a` for a divisor of an error account:
/// the nearest binary64 modulus, less one subnormal unit below the normal
/// range, where the nearest value lies within half a unit of the exact one
/// but may be far from it relatively. Zero when no positive bound is known.
pub(super) fn magnitude_below<A: Arithmetic>(ar: A, a: &A::Number) -> f64 {
    let nearest = ar.nearest_magnitude(a);
    if nearest < f64::MIN_POSITIVE {
        (nearest - f64::from_bits(1)).max(0.0)
    } else {
        nearest
    }
}

/// A nonnegative multiprecision account in binary64, at least
/// `f64::MIN_POSITIVE` when it is positive. NaN, infinity and negative values
/// pass through for the caller to refuse.
pub(super) fn account_f64(value: &Float) -> f64 {
    let rounded = value.to_f64();
    if rounded < f64::MIN_POSITIVE && !value.is_negative() && !value.is_zero() && rounded >= 0.0 {
        f64::MIN_POSITIVE
    } else {
        rounded
    }
}

/// Exact structure of a connection series on a real line: letters of real
/// roots are real, phases of imaginary roots are imaginary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Shape {
    Real,
    Imaginary,
    Complex,
}

/// Exact Gaussian rationals, used for chart centers and singular points.
#[derive(Clone, Copy)]
pub(super) struct Exact;

impl Ring for Exact {
    type Number = (Rational, Rational);
    fn rational(self, re: &Rational, im: &Rational) -> Self::Number {
        (re.clone(), im.clone())
    }
    fn add(self, a: &Self::Number, b: &Self::Number) -> Self::Number {
        (&a.0 + &b.0, &a.1 + &b.1)
    }
    fn mul(self, a: &Self::Number, b: &Self::Number) -> Self::Number {
        if a.1.is_zero() && b.1.is_zero() {
            return (&a.0 * &b.0, Rational::zero());
        }
        (
            &(&a.0 * &b.0) - &(&a.1 * &b.1),
            &(&a.0 * &b.1) + &(&a.1 * &b.0),
        )
    }
    fn is_zero(self, a: &Self::Number) -> bool {
        a.0.is_zero() && a.1.is_zero()
    }
}

impl Ring for Precision {
    type Number = C;
    fn rational(self, re: &Rational, im: &Rational) -> C {
        C::new(
            re.to_multi_prec_float(self.bits),
            im.to_multi_prec_float(self.bits),
        )
    }
    fn add(self, a: &C, b: &C) -> C {
        Precision::add(&self, a, b)
    }
    fn mul(self, a: &C, b: &C) -> C {
        Precision::mul(&self, a, b)
    }
    fn is_zero(self, a: &C) -> bool {
        a.re.is_zero() && a.im.is_zero()
    }
}

impl Arithmetic for Precision {
    fn bits(self) -> u32 {
        self.bits
    }
    fn import(self, value: &C) -> C {
        self.round(value)
    }
    fn export(self, value: &C, bits: u32) -> C {
        Precision {
            bits: bits.max(self.bits),
        }
        .round(value)
    }
    fn sub(self, a: &C, b: &C) -> C {
        Precision::sub(&self, a, b)
    }
    fn div(self, a: &C, b: &C) -> C {
        Precision::div(&self, a, b)
    }
    fn neg(self, a: &C) -> C {
        Precision::neg(&self, a)
    }
    fn times_integer(self, a: &C, n: usize) -> C {
        Precision::mul(&self, a, &self.i(n as i64))
    }
    fn over_integer(self, a: &C, n: usize) -> C {
        Precision::div(&self, a, &self.i(n as i64))
    }
    fn principal_sqrt(self, a: &C) -> Result<C> {
        principal_sqrt(self, a)
    }
    fn magnitude(self, a: &C) -> f64 {
        account_f64(&self.norm(a))
    }
    fn nearest_magnitude(self, a: &C) -> f64 {
        self.norm(a).to_f64()
    }
    fn wide_magnitude(self, a: &C) -> Wide {
        let norm = self.norm(a);
        let rounded = norm.to_f64();
        if rounded.is_normal() || rounded.is_nan() || norm.is_zero() {
            return Wide::from(rounded);
        }
        match norm.as_raw().get_exp() {
            // `norm 2^-exponent` lies in [1/2, 1), and the power is exact.
            Some(exponent) => {
                let power = Float::with_val(64, 2).pow(u64::from(exponent.unsigned_abs()));
                let scaled = if exponent > 0 {
                    norm / power
                } else {
                    norm * power
                };
                Wide::from(scaled.to_f64()).scaled(i64::from(exponent))
            }
            None => Wide::from(rounded),
        }
    }
    fn component_moduli(self, a: &C) -> (f64, f64) {
        (a.re.to_f64().abs(), a.im.to_f64().abs())
    }
    fn negative_components(self, a: &C) -> (bool, bool) {
        (a.re.is_negative(), a.im.is_negative())
    }
}

/// Symbolica's 106-bit `DoubleFloat` in both components.
#[derive(Clone, Copy, Debug)]
pub(super) struct DoubleDouble;

#[derive(Clone, Copy, Debug)]
pub(super) struct DoubleComplex {
    pub(super) re: DoubleFloat,
    pub(super) im: DoubleFloat,
}

impl DoubleComplex {
    pub(super) fn real_only(&self) -> bool {
        self.im.to_f64() == 0.0
    }
}

impl Ring for DoubleDouble {
    type Number = DoubleComplex;
    fn rational(self, re: &Rational, im: &Rational) -> DoubleComplex {
        DoubleComplex {
            re: DoubleFloat::from(re),
            im: DoubleFloat::from(im),
        }
    }
    fn add(self, a: &DoubleComplex, b: &DoubleComplex) -> DoubleComplex {
        DoubleComplex {
            re: a.re + b.re,
            im: a.im + b.im,
        }
    }
    fn mul(self, a: &DoubleComplex, b: &DoubleComplex) -> DoubleComplex {
        // Real factors are frequent on a real line; their zero imaginary
        // parts would only add exact zeros.
        if b.real_only() {
            return DoubleComplex {
                re: a.re * b.re,
                im: if a.real_only() { a.im } else { a.im * b.re },
            };
        }
        if a.real_only() {
            return DoubleComplex {
                re: a.re * b.re,
                im: a.re * b.im,
            };
        }
        DoubleComplex {
            re: a.re * b.re - a.im * b.im,
            im: a.re * b.im + a.im * b.re,
        }
    }
    fn is_zero(self, a: &DoubleComplex) -> bool {
        a.re.to_f64() == 0.0 && a.im.to_f64() == 0.0
    }
}

impl Arithmetic for DoubleDouble {
    fn bits(self) -> u32 {
        106
    }
    fn import(self, value: &C) -> DoubleComplex {
        DoubleComplex {
            re: value.re.to_double_float(),
            im: value.im.to_double_float(),
        }
    }
    fn export(self, value: &DoubleComplex, bits: u32) -> C {
        let bits = bits.max(107);
        C::new(
            Float::with_val(bits, Float::from(value.re).as_raw()),
            Float::with_val(bits, Float::from(value.im).as_raw()),
        )
    }
    fn sub(self, a: &DoubleComplex, b: &DoubleComplex) -> DoubleComplex {
        DoubleComplex {
            re: a.re - b.re,
            im: a.im - b.im,
        }
    }
    fn div(self, a: &DoubleComplex, b: &DoubleComplex) -> DoubleComplex {
        if b.real_only() {
            return DoubleComplex {
                re: a.re / b.re,
                im: a.im / b.re,
            };
        }
        // Smith's division: the ratio of the components of `b` stays at most
        // one, so no square of a component can overflow or underflow.
        if b.re.to_f64().abs() >= b.im.to_f64().abs() {
            let ratio = b.im / b.re;
            let denominator = b.re + b.im * ratio;
            DoubleComplex {
                re: (a.re + a.im * ratio) / denominator,
                im: (a.im - a.re * ratio) / denominator,
            }
        } else {
            let ratio = b.re / b.im;
            let denominator = b.re * ratio + b.im;
            DoubleComplex {
                re: (a.re * ratio + a.im) / denominator,
                im: (a.im * ratio - a.re) / denominator,
            }
        }
    }
    fn neg(self, a: &DoubleComplex) -> DoubleComplex {
        DoubleComplex {
            re: -a.re,
            im: -a.im,
        }
    }
    fn times_integer(self, a: &DoubleComplex, n: usize) -> DoubleComplex {
        let n = DoubleFloat::from(n as f64);
        DoubleComplex {
            re: a.re * n,
            im: a.im * n,
        }
    }
    fn over_integer(self, a: &DoubleComplex, n: usize) -> DoubleComplex {
        let n = DoubleFloat::from(n as f64);
        DoubleComplex {
            re: a.re / n,
            im: a.im / n,
        }
    }
    fn principal_sqrt(self, a: &DoubleComplex) -> Result<DoubleComplex> {
        let (re, im) = (a.re.to_f64(), a.im.to_f64());
        if !re.is_finite() || !im.is_finite() || (re == 0.0 && im == 0.0) {
            return Err(Error::Numerical(
                "square-root branch point or nonfinite radicand".into(),
            ));
        }
        let zero = DoubleFloat::from(0.0);
        if im == 0.0 {
            return Ok(if re > 0.0 {
                DoubleComplex {
                    re: a.re.sqrt(),
                    im: zero,
                }
            } else {
                DoubleComplex {
                    re: zero,
                    im: (-a.re).sqrt(),
                }
            });
        }
        // sqrt(z) = u + i v with u >= 0, from the larger of the two real parts
        // to avoid cancellation. The radicand is first scaled by an even
        // power of two that brings its larger component near one, exactly,
        // so that its squared modulus neither overflows nor underflows; the
        // root is scaled back by the square root of that power.
        let exponent = re.abs().max(im.abs()).log2().floor() as i32;
        let half = exponent.div_euclid(2);
        // 2^-half twice: one factor 2^-(2 half) would leave the binary64
        // range for subnormal radicands.
        let down = DoubleFloat::from(2.0_f64.powi(-half));
        let up = DoubleFloat::from(2.0_f64.powi(half));
        let (x, y) = (a.re * down * down, a.im * down * down);
        let two = DoubleFloat::from(2.0);
        let norm = (x * x + y * y).sqrt();
        let (u, v) = if re >= 0.0 {
            let u = ((norm + x) / two).sqrt();
            (u, y / (two * u))
        } else {
            let v = ((norm - x) / two).sqrt();
            let v = if im < 0.0 { -v } else { v };
            (y / (two * v), v)
        };
        Ok(DoubleComplex {
            re: u * up,
            im: v * up,
        })
    }
    fn magnitude(self, a: &DoubleComplex) -> f64 {
        normal_up(self.nearest_magnitude(a))
    }
    fn nearest_magnitude(self, a: &DoubleComplex) -> f64 {
        a.re.to_f64().hypot(a.im.to_f64())
    }
    fn magnitude_bound(self, a: &DoubleComplex) -> f64 {
        normal_up(a.re.to_f64().abs() + a.im.to_f64().abs())
    }
    fn component_moduli(self, a: &DoubleComplex) -> (f64, f64) {
        (a.re.to_f64().abs(), a.im.to_f64().abs())
    }
    fn negative_components(self, a: &DoubleComplex) -> (bool, bool) {
        (a.re.to_f64() < 0.0, a.im.to_f64() < 0.0)
    }
    fn shape(self, series: &[DoubleComplex]) -> Shape {
        if series.iter().all(DoubleComplex::real_only) {
            Shape::Real
        } else if series.iter().all(|a| a.re.to_f64() == 0.0) {
            Shape::Imaginary
        } else {
            Shape::Complex
        }
    }
    fn convolution(
        self,
        a: &[DoubleComplex],
        shape: Shape,
        b: &[DoubleComplex],
        k: usize,
        first: usize,
    ) -> DoubleComplex {
        double_row(0..1, &[0], 0, &[a], &[shape], &[b], k, first)
    }
    fn row_convolution(
        self,
        entries: Range<usize>,
        columns: &[usize],
        offset: usize,
        matrix: &[Vec<DoubleComplex>],
        shapes: &[Shape],
        solution: &[Vec<DoubleComplex>],
        k: usize,
        first: usize,
    ) -> DoubleComplex {
        double_row(entries, columns, offset, matrix, shapes, solution, k, first)
    }
    fn rounding_exponent(self) -> i64 {
        // The dot products accumulate their low parts in binary64, which
        // costs a few of the 106 bits on long sums.
        -100
    }
    fn operation_exponent(self) -> i64 {
        // A double-double sum or product errs by a few units of 2^-106.
        -104
    }
    fn bounded(self) -> bool {
        true
    }
}

// ---------------------------------------------------------------------------
// The double-double domain
// ---------------------------------------------------------------------------
//
// A double-double number keeps its 106 bits only between `2^-969` and about
// `2^996`: below, its low part is subnormal and errs by up to `2^-1075`
// absolutely (below `2^-1075` the number is zero), and above, the splitting of
// a product overflows. The rounding estimates of the kernel are relative to
// the numbers they describe, and the differential defect, recomputed from the
// same rounded numbers, cannot see such an absolute loss, which a large
// constant, coefficient or boundary value then multiplies. A run in
// double-double arithmetic therefore keeps to one domain: each component of
// every number it imports or forms where the estimates rely on it is zero
// (exactly, as in the source, or because a factor is exactly zero) or has a
// modulus in `[2^-400, 2^400]`; a component of a coefficient of the solution
// may also lie below the domain when the coefficient's error bound lies in it
// (see `below_its_error`). The components are tested one by one, not by the
// modulus of the number: the sign of a component decides branches (the
// principal square root jumps across the negative real axis), and a component
// rounded from an exact one must keep it, not vanish next to a large other
// component (`-1 - i/2^1080` would round to `-1`). A series is measured by its
// largest coefficient. Wherever a number leaves the domain the run ends with
// `InsufficientPrecision` and the call is repeated in MPFR arithmetic, whose
// exponent range holds every such number; numbers of the request are tested
// before the arithmetic is chosen. The bounds keep every operation of the
// kernel on numbers in the domain far inside the range where double-double
// numbers keep their 106 bits:
//
// - a product or quotient of two numbers of the domain lies in
//   `[2^-800, 2^800]`, `2^169` above `2^-969` and `2^196` below `2^996`, a
//   margin for sums of up to `2^18` terms (series orders up to 200,000) and
//   their integer factors. With bounds of `2^500`, a product of two numbers
//   could fall to `2^-1000`, below `2^-969`;
// - a series whose largest coefficient lies in the domain may have smaller
//   higher coefficients. Each of them errs absolutely by at most a few units
//   of `2^-1074`, at most `2^(-1074 + 400 + 104) = 2^-570` rounding units of
//   the largest coefficient; a product with another such series adds at most
//   a few units of `2^-1074` per product, at most `2^-170` rounding units of
//   its largest product (at least `2^-800`). Later operations amplify these
//   errors exactly as they amplify the rounding errors of the same
//   coefficients, which the estimates account for, so they stay below
//   `2^-170` of those;
// - every number that the estimates divide by or are relative to (a letter
//   value and its reciprocal, the size of a logarithmic derivative and a
//   constant times it, the coefficients at the start and the end of a chart,
//   the weights) lies in the domain itself, or is a coefficient of the
//   solution below its error bound;
// - a coefficient of the solution that is zero or below the domain with an
//   error bound `b >= 2^-400` has lost at most its products' absolute losses,
//   together below `2^-1047` in a chart (`2^27` products of at most
//   `2^-1074`). The losses enter the next orders and charts through the same
//   connection as the bound, below `2^-647` of it.
//
// The Higgs+jet transports never leave the domain: every number they form,
// from coordinates and letter values to the errors of their boundaries, lies
// within `10^+-40`, except for numerical zeros among the coefficients (about
// `10^-200` in the stored boundaries, with errors of `10^-26`), which lie
// below their error bounds.

/// Binary exponent of the bounds of the double-double domain.
pub(super) const DOMAIN_EXPONENT: i32 = 400;
/// `2^-400`, the lower bound of the double-double domain.
pub(super) const DOMAIN_LOW: f64 = f64::from_bits(((1023 - DOMAIN_EXPONENT) as u64) << 52);
/// `2^400`, the upper bound of the double-double domain.
pub(super) const DOMAIN_HIGH: f64 = f64::from_bits(((1023 + DOMAIN_EXPONENT) as u64) << 52);

/// Whether a binary64 modulus lies in the double-double domain
/// `[2^-400, 2^400]`; never for zero or NaN.
#[inline(always)]
pub(super) fn in_domain(modulus: f64) -> bool {
    (DOMAIN_LOW..=DOMAIN_HIGH).contains(&modulus)
}

/// Whether each component of an exact Gaussian rational is zero or has a
/// modulus in the double-double domain.
pub(super) fn exact_in_domain(re: &Rational, im: &Rational) -> bool {
    let component = |x: &Rational| x.is_zero() || in_domain(x.to_f64().abs());
    component(re) && component(im)
}

/// Whether a coefficient of the solution below the double-double domain (zero
/// included) has an error bound in the domain, and so is smaller than that
/// bound. The absolute losses of such a coefficient in double-double
/// arithmetic, below `2^-1047` in a chart, are then negligible next to the
/// bound, which is at least `2^-400` and is propagated as they are. Stored
/// boundaries hold such coefficients: numerical zeros, of about `10^-200`
/// with errors of `10^-26` in the Higgs+jet grids, and the numbers of true
/// value zero that are formed from them.
#[inline(always)]
pub(super) fn below_its_error(modulus: f64, bound: f64) -> bool {
    modulus < DOMAIN_LOW && bound >= DOMAIN_LOW && bound.is_finite()
}

/// Whether `a` lies in the domain of a bounded arithmetic: each component is
/// zero or has a modulus in the domain, and `a` is not zero unless `zero`
/// allows it; always for multiprecision numbers.
#[inline(always)]
pub(super) fn value_in_domain<A: Arithmetic>(ar: A, a: &A::Number, zero: bool) -> bool {
    if !ar.bounded() {
        return true;
    }
    let (re, im) = ar.component_moduli(a);
    if re == 0.0 && im == 0.0 {
        return zero;
    }
    (re == 0.0 || in_domain(re)) && (im == 0.0 || in_domain(im))
}

/// Whether `a`, the exact Gaussian rational `exact` rounded once, lies in the
/// domain of a bounded arithmetic: each component that is not exactly zero
/// has a modulus in the domain, so that none has vanished or lost its
/// relative precision in the rounding; always for multiprecision numbers.
#[inline]
pub(super) fn rounded_in_domain<A: Arithmetic>(
    ar: A,
    a: &A::Number,
    (re, im): &(Rational, Rational),
) -> bool {
    if !ar.bounded() {
        return true;
    }
    let (re_modulus, im_modulus) = ar.component_moduli(a);
    (re.is_zero() || in_domain(re_modulus)) && (im.is_zero() || in_domain(im_modulus))
}

/// Whether a coefficient `a` of the solution with the error bound `bound` may
/// be held in a bounded arithmetic: each component is zero next to a nonzero
/// one, or lies in the domain, or below it with the bound in the domain (see
/// [`below_its_error`]); a zero coefficient needs that bound too. Always for
/// multiprecision numbers.
#[inline]
pub(super) fn coefficient_in_domain<A: Arithmetic>(ar: A, a: &A::Number, bound: f64) -> bool {
    if !ar.bounded() {
        return true;
    }
    let (re, im) = ar.component_moduli(a);
    if re == 0.0 && im == 0.0 {
        return below_its_error(0.0, bound);
    }
    let component =
        |modulus: f64| modulus == 0.0 || in_domain(modulus) || below_its_error(modulus, bound);
    component(re) && component(im)
}

/// Whether the largest coefficient of `series` lies in the domain of a bounded
/// arithmetic, or the series is zero where `zero` allows it; always for
/// multiprecision numbers.
#[inline]
pub(super) fn scale_in_domain<A: Arithmetic>(ar: A, series: &[A::Number], zero: bool) -> bool {
    if !ar.bounded() {
        return true;
    }
    let scale = series
        .iter()
        .map(|a| ar.magnitude_bound(a))
        .fold(0.0, nan_max);
    in_domain(scale) || (zero && scale == 0.0)
}

/// The principal square root of the nonzero exact Gaussian rational `value`
/// in `ar`: on the negative real axis `+i sqrt|value|`, otherwise the root
/// with a positive real part. Its magnitude comes from `value` rounded once,
/// its sheet from the exact signs. The principal root jumps across the
/// negative real axis, so next to it the sign of a rounded imaginary part
/// decides nothing (in double-double arithmetic that of `-1 - i/2^1080`
/// vanishes); with a negative real part the root's imaginary part dominates
/// it and takes the exact sign (positive on the axis), and otherwise its real
/// part does and is positive. In double-double arithmetic each component that
/// is not exactly zero must lie in the domain (see [`rounded_in_domain`]), or
/// the run restarts in MPFR arithmetic.
pub(super) fn exact_principal_sqrt<A: Arithmetic>(
    ar: A,
    value: &(Rational, Rational),
    what: &str,
) -> Result<A::Number> {
    let (re, im) = value;
    if re.is_zero() && im.is_zero() {
        return Err(Error::Numerical(format!(
            "{what} is a square-root branch point"
        )));
    }
    let rounded = ar.rational(re, im);
    if !rounded_in_domain(ar, &rounded, value) {
        return Err(outside_double_double(what));
    }
    let root = ar.principal_sqrt(&rounded)?;
    let (root_re_negative, root_im_negative) = ar.negative_components(&root);
    let opposite = if re.is_negative() {
        root_im_negative != im.is_negative()
    } else {
        root_re_negative
    };
    Ok(if opposite { ar.neg(&root) } else { root })
}

/// [`value_in_domain`], or the error that repeats the call in MPFR.
#[inline(always)]
pub(super) fn check_value<A: Arithmetic>(
    ar: A,
    a: &A::Number,
    zero: bool,
    what: &str,
) -> Result<()> {
    if value_in_domain(ar, a, zero) {
        Ok(())
    } else {
        Err(outside_double_double(what))
    }
}

/// [`scale_in_domain`], or the error that repeats the call in MPFR.
#[inline]
pub(super) fn check_scale<A: Arithmetic>(
    ar: A,
    series: &[A::Number],
    zero: bool,
    what: &str,
) -> Result<()> {
    if scale_in_domain(ar, series, zero) {
        Ok(())
    } else {
        Err(outside_double_double(what))
    }
}

/// `InsufficientPrecision` for a number outside the double-double domain: a
/// run in double-double arithmetic that meets one restarts in MPFR
/// arithmetic.
pub(super) fn outside_double_double(what: &str) -> Error {
    Error::InsufficientPrecision {
        minimum_bits: 2 * 106,
        context: format!("{what} lies outside the double-double domain [2^-400, 2^400]"),
    }
}

/// Rounding error of the binary64 product `a * b`, exactly.
#[inline(always)]
pub(super) fn product_error<const FMA: bool>(a: f64, b: f64, product: f64) -> f64 {
    if FMA {
        a.mul_add(b, -product)
    } else {
        // Dekker's product with Veltkamp splitting.
        let split = |x: f64| {
            let t = 134_217_729.0 * x;
            let hi = t - (t - x);
            (hi, x - hi)
        };
        let (a_hi, a_lo) = split(a);
        let (b_hi, b_lo) = split(b);
        ((a_hi * b_hi - product) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo
    }
}

/// A double-double accumulator of products.
#[derive(Clone, Copy)]
pub(super) struct Accumulator {
    pub(super) hi: f64,
    pub(super) lo: f64,
}

impl Accumulator {
    const ZERO: Self = Self { hi: 0.0, lo: 0.0 };

    /// Add `(a_hi + a_lo) * (b_hi + b_lo)`. The leading product and its sum
    /// with the accumulator are error-free transformations; the terms of
    /// relative size 2^-53 are collected in binary64.
    #[inline(always)]
    pub(super) fn add_product<const FMA: bool>(&mut self, a: (f64, f64), b: (f64, f64)) {
        let product = a.0 * b.0;
        let error = product_error::<FMA>(a.0, b.0, product);
        let sum = self.hi + product;
        let virtual_product = sum - self.hi;
        let rounding = (self.hi - (sum - virtual_product)) + (product - virtual_product);
        self.hi = sum;
        self.lo += rounding + (error + (a.0 * b.1 + a.1 * b.0));
    }

    pub(super) fn finish(self, other: Self) -> DoubleFloat {
        DoubleFloat::from_compensated_sum(self.hi, self.lo)
            + DoubleFloat::from_compensated_sum(other.hi, other.lo)
    }
}

#[inline(always)]
pub(super) fn parts(value: DoubleFloat) -> (f64, f64) {
    let inner = value.into_inner();
    (inner.hi(), inner.lo())
}

/// The row sum of [`Arithmetic::row_convolution`] in one set of accumulators.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(super) fn double_row_with<
    const FMA: bool,
    M: AsRef<[DoubleComplex]>,
    S: AsRef<[DoubleComplex]>,
>(
    entries: Range<usize>,
    columns: &[usize],
    offset: usize,
    matrix: &[M],
    shapes: &[Shape],
    solution: &[S],
    k: usize,
    first: usize,
) -> DoubleComplex {
    // Two accumulators per component shorten the dependency chains.
    let mut re = [Accumulator::ZERO; 2];
    let mut im = [Accumulator::ZERO; 2];
    for index in entries {
        let a = &matrix[index].as_ref()[first..=k];
        let b = &solution[offset + columns[index]].as_ref()[..=k - first];
        let shape = shapes[index];
        for (x, y) in a.iter().zip(b.iter().rev()) {
            let (y_re, y_im) = (parts(y.re), parts(y.im));
            if shape != Shape::Imaginary {
                let x_re = parts(x.re);
                re[0].add_product::<FMA>(x_re, y_re);
                im[0].add_product::<FMA>(x_re, y_im);
            }
            if shape != Shape::Real {
                let x_im = parts(x.im);
                re[1].add_product::<FMA>((-x_im.0, -x_im.1), y_im);
                im[1].add_product::<FMA>(x_im, y_re);
            }
        }
    }
    DoubleComplex {
        re: re[0].finish(re[1]),
        im: im[0].finish(im[1]),
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
#[allow(clippy::too_many_arguments)]
pub(super) fn double_row_fma<M: AsRef<[DoubleComplex]>, S: AsRef<[DoubleComplex]>>(
    entries: Range<usize>,
    columns: &[usize],
    offset: usize,
    matrix: &[M],
    shapes: &[Shape],
    solution: &[S],
    k: usize,
    first: usize,
) -> DoubleComplex {
    double_row_with::<true, M, S>(entries, columns, offset, matrix, shapes, solution, k, first)
}

/// Dispatch on the fused multiply-add of the running processor. Calling
/// `f64::mul_add` without it would fall back to a slow library routine.
#[allow(clippy::too_many_arguments)]
pub(super) fn double_row<M: AsRef<[DoubleComplex]>, S: AsRef<[DoubleComplex]>>(
    entries: Range<usize>,
    columns: &[usize],
    offset: usize,
    matrix: &[M],
    shapes: &[Shape],
    solution: &[S],
    k: usize,
    first: usize,
) -> DoubleComplex {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("fma") {
        // SAFETY: the processor supports FMA, as detected on this line.
        return unsafe {
            double_row_fma(entries, columns, offset, matrix, shapes, solution, k, first)
        };
    }
    double_row_with::<{ cfg!(target_feature = "fma") || cfg!(target_arch = "aarch64") }, M, S>(
        entries, columns, offset, matrix, shapes, solution, k, first,
    )
}
