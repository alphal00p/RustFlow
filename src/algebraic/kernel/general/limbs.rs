//! Multiprecision numbers of a fixed size.
//!
//! MPFR numbers allocate every result, and their sums and products are calls. The
//! requests of a transport beyond double-double arithmetic need a few hundred bits,
//! for which numbers of a few 64-bit limbs in place are several times faster. The
//! recurrence, where almost all of the time of a large system goes, is computed in
//! fixed-point arithmetic relative to the largest coefficient of every series: its
//! long sums of products are then sums of integers, without any alignment or rounding
//! per term.
use super::super::arithmetic::parts;
use super::real::*;
use super::*;

/// Arithmetic with `L` limbs of 64 bits.
#[derive(Clone, Copy, Debug)]
pub(super) struct LimbArithmetic<const L: usize>;

/// `0.limbs * 2^exponent` with a sign; the most significant bit of the last limb is
/// set, or the number is zero.
#[derive(Clone, Copy, Debug)]
pub(super) struct Limbs<const L: usize> {
    negative: bool,
    exponent: i64,
    /// The least significant limb first.
    limbs: [u64; L],
}

/// Limbs of the largest supported number.
const MOST_LIMBS: usize = 8;

/// The numbers of most bits.
pub(super) type Wide = Limbs<MOST_LIMBS>;

impl<const L: usize> Limbs<L> {
    const ZERO: Self = Self {
        negative: false,
        exponent: 0,
        limbs: [0; L],
    };

    fn vanishes(&self) -> bool {
        self.limbs[L - 1] == 0
    }

    /// From limbs of any size, least significant first, as an integer times
    /// `2^exponent`; rounded to nearest.
    fn from_limbs(negative: bool, limbs: &[u64], exponent: i64) -> Self {
        let Some(top) = limbs.iter().rposition(|&limb| limb != 0) else {
            return Self::ZERO;
        };
        let shift = limbs[top].leading_zeros();
        let limb = |index: isize| {
            if index < 0 { 0 } else { limbs[index as usize] }
        };
        let aligned = |place: usize| {
            // `place` counts down from the most significant limb.
            let index = top as isize - place as isize;
            if shift == 0 {
                limb(index)
            } else {
                limb(index) << shift | limb(index - 1) >> (64 - shift)
            }
        };
        let mut result = Self {
            negative,
            exponent: exponent + 64 * (top as i64 + 1) - i64::from(shift),
            limbs: std::array::from_fn(|index| aligned(L - 1 - index)),
        };
        if aligned(L) >> 63 == 1 {
            result.increment();
        }
        result
    }

    /// Add one unit in the last place.
    fn increment(&mut self) {
        for limb in &mut self.limbs {
            let (sum, carry) = limb.overflowing_add(1);
            *limb = sum;
            if !carry {
                return;
            }
        }
        self.limbs[L - 1] = 1 << 63;
        self.exponent += 1;
    }

    fn of(value: u64) -> Self {
        Self::from_limbs(false, &[value], 0)
    }

    /// The mantissa in `[1/2, 1)`, rounded.
    fn leading(&self) -> f64 {
        self.limbs[L - 1] as f64 * (1.0 / 18_446_744_073_709_551_616.0)
    }

    fn negated(mut self) -> Self {
        self.negative = !self.negative && !self.vanishes();
        self
    }

    /// The same number times `2^exponent`.
    fn scaled_by(mut self, exponent: i64) -> Self {
        if !self.vanishes() {
            self.exponent += exponent;
        }
        self
    }

    #[inline]
    fn times(&self, other: &Self) -> Self {
        if self.vanishes() || other.vanishes() {
            return Self::ZERO;
        }
        let mut product = [0_u64; 2 * MOST_LIMBS];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0_u64;
            for (j, &b) in other.limbs.iter().enumerate() {
                let sum =
                    u128::from(a) * u128::from(b) + u128::from(product[i + j]) + u128::from(carry);
                product[i + j] = sum as u64;
                carry = (sum >> 64) as u64;
            }
            product[i + L] = carry;
        }
        let shift = product[2 * L - 1].leading_zeros();
        let mut result = Self {
            negative: self.negative != other.negative,
            exponent: self.exponent + other.exponent - i64::from(shift),
            limbs: std::array::from_fn(|index| {
                if shift == 0 {
                    product[L + index]
                } else {
                    product[L + index] << 1 | product[L + index - 1] >> 63
                }
            }),
        };
        // The bit below the last place.
        if product[L - 1] >> (63 - shift) & 1 == 1 {
            result.increment();
        }
        result
    }

    #[inline]
    fn plus(&self, other: &Self) -> Self {
        if other.vanishes() {
            return *self;
        }
        if self.vanishes() {
            return *other;
        }
        let larger = self.exponent > other.exponent
            || (self.exponent == other.exponent
                && self.limbs.iter().rev().ge(other.limbs.iter().rev()));
        let (x, y) = if larger { (self, other) } else { (other, self) };
        let distance = x.exponent - y.exponent;
        if distance > 64 * L as i64 + 1 {
            return *x;
        }
        // One guard limb below the larger number.
        let mut sum = [0_u64; MOST_LIMBS + 1];
        sum[1..=L].copy_from_slice(&x.limbs);
        let (skip, shift) = ((distance / 64) as usize, (distance % 64) as u32);
        // Limb `index` of the smaller number in the places of `sum`.
        let limb = |index: usize| {
            let source = |place: usize| {
                // `place` counts the limbs of `y` with a zero guard limb.
                if place == 0 || place > L {
                    0
                } else {
                    y.limbs[place - 1]
                }
            };
            let low = source(index + skip);
            if shift == 0 {
                low
            } else {
                low >> shift | source(index + skip + 1) << (64 - shift)
            }
        };
        if x.negative == y.negative {
            let mut carry = false;
            for (index, target) in sum[..=L].iter_mut().enumerate() {
                let (partial, first) = target.overflowing_add(limb(index));
                let (total, second) = partial.overflowing_add(u64::from(carry));
                *target = total;
                carry = first || second;
            }
            let mut result = Self {
                negative: x.negative,
                exponent: x.exponent,
                limbs: std::array::from_fn(|index| sum[index + 1]),
            };
            let mut round = sum[0] >> 63 == 1;
            if carry {
                round = result.limbs[0] & 1 == 1;
                for index in 0..L {
                    let above = if index + 1 < L {
                        result.limbs[index + 1]
                    } else {
                        1
                    };
                    result.limbs[index] = result.limbs[index] >> 1 | above << 63;
                }
                result.exponent += 1;
            }
            if round {
                result.increment();
            }
            result
        } else {
            let mut borrow = false;
            for (index, target) in sum[..=L].iter_mut().enumerate() {
                let (partial, first) = target.overflowing_sub(limb(index));
                let (total, second) = partial.overflowing_sub(u64::from(borrow));
                *target = total;
                borrow = first || second;
            }
            Self::from_limbs(x.negative, &sum[..=L], x.exponent - 64 * (L as i64 + 1))
        }
    }

    fn minus(&self, other: &Self) -> Self {
        self.plus(&other.negated())
    }

    /// Newton steps that bring a binary64 start to full accuracy.
    const STEPS: usize = {
        let mut bits = 50;
        let mut steps = 0;
        while bits < 64 * L {
            bits = 2 * bits - 2;
            steps += 1;
        }
        steps
    };

    /// Quotient by a nonzero number.
    fn over(&self, other: &Self) -> Self {
        debug_assert!(!other.vanishes());
        // The reciprocal of the mantissa by Newton's iteration.
        let divisor = Self {
            exponent: 0,
            negative: false,
            limbs: other.limbs,
        };
        let mut inverse = Self::from_f64(1.0 / divisor.leading());
        let two = Self::of(2);
        for _ in 0..Self::STEPS {
            inverse = inverse.times(&two.minus(&divisor.times(&inverse)));
        }
        let mantissa = Self {
            exponent: 0,
            ..*self
        };
        let mut quotient = mantissa.times(&inverse);
        let remainder = mantissa.minus(&divisor.times(&quotient));
        quotient = quotient.plus(&remainder.times(&inverse));
        if other.negative {
            quotient = quotient.negated();
        }
        quotient.scaled_by(self.exponent - other.exponent)
    }

    /// Square root of a positive number.
    fn root(&self) -> Self {
        if self.vanishes() {
            return Self::ZERO;
        }
        // An even exponent leaves a mantissa in [1/2, 2).
        let odd = self.exponent.rem_euclid(2);
        let mantissa = Self {
            exponent: odd,
            ..*self
        };
        let leading = mantissa.leading() * if odd == 1 { 2.0 } else { 1.0 };
        let mut inverse = Self::from_f64(1.0 / leading.sqrt());
        let one = Self::of(1);
        for _ in 0..Self::STEPS {
            let defect = one.minus(&mantissa.times(&inverse.times(&inverse)));
            inverse = inverse.plus(&inverse.times(&defect).scaled_by(-1));
        }
        let mut root = mantissa.times(&inverse);
        let defect = mantissa.minus(&root.times(&root));
        root = root.plus(&defect.times(&inverse).scaled_by(-1));
        root.scaled_by((self.exponent - odd) / 2)
    }

    /// A number of another size, rounded where it is longer.
    pub(super) fn of_size<const M: usize>(other: &Limbs<M>) -> Self {
        Self::from_limbs(other.negative, &other.limbs, other.exponent - 64 * M as i64)
    }

    /// The exact value of a finite double-double number; not a number and
    /// infinities become zero.
    pub(super) fn of_double(value: DoubleFloat) -> Self {
        let (hi, lo) = parts(value);
        let part = |x: f64| {
            if x.is_finite() {
                Self::from_f64(x)
            } else {
                Self::ZERO
            }
        };
        part(hi).plus(&part(lo))
    }

    /// A finite binary64 number, exactly.
    pub(super) fn from_f64(value: f64) -> Self {
        let bits = value.to_bits();
        let exponent = (bits >> 52 & 0x7ff) as i64;
        let fraction = bits & ((1 << 52) - 1);
        let (mantissa, exponent) = if exponent == 0 {
            (fraction, -1074)
        } else {
            (fraction | 1 << 52, exponent - 1075)
        };
        Self::from_limbs(value < 0.0, &[mantissa], exponent)
    }

    /// The nearest binary64 number; zero or infinite outside its range.
    fn rounded(&self) -> f64 {
        if self.vanishes() {
            return 0.0;
        }
        // 53 bits with a sticky bit below them.
        let top = self.limbs[L - 1];
        let sticky = self.limbs[..L - 1].iter().any(|&limb| limb != 0);
        let mantissa = (top | u64::from(sticky)) as f64;
        let value = if self.exponent > 1100 {
            f64::INFINITY
        } else if self.exponent < -1200 {
            0.0
        } else {
            // Two exact factors, unless the result is subnormal.
            let shift = self.exponent - 64;
            let half = shift.div_euclid(2);
            mantissa * power_of_two(half as i32) * power_of_two((shift - half) as i32)
        };
        if self.negative { -value } else { value }
    }

    /// The leading 126 bits of the mantissa as an integer.
    fn leading_integer(&self) -> i128 {
        let top = u128::from(self.limbs[L - 1]) << 64 | u128::from(self.limbs[L - 2]);
        let value = (top >> 2) as i128;
        if self.negative { -value } else { value }
    }

    /// `magnitude * 2^exponent` of a nonnegative integer.
    fn from_integer(negative: bool, magnitude: &Integer, exponent: i64) -> Self {
        match magnitude {
            Integer::Single(value) => Self::from_limbs(negative, &[value.unsigned_abs()], exponent),
            Integer::Double(value) => {
                let value = value.get().unsigned_abs();
                Self::from_limbs(negative, &[value as u64, (value >> 64) as u64], exponent)
            }
            #[cfg(feature = "native")]
            Integer::Large(value) => {
                let value = value.as_raw();
                let mut limbs = [0_u64; 24];
                let length = value.significant_digits::<u64>();
                if length <= limbs.len() {
                    value.write_digits(&mut limbs, rug::integer::Order::Lsf);
                    return Self::from_limbs(negative, &limbs[..length], exponent);
                }
                let drop = 64 * (length - limbs.len()) as u32;
                let rest = rug::Integer::from(value >> drop);
                rest.write_digits(&mut limbs, rug::integer::Order::Lsf);
                Self::from_limbs(negative, &limbs, exponent + i64::from(drop))
            }
            #[cfg(not(feature = "native"))]
            Integer::Large(_) => {
                let mut rest = magnitude.clone();
                let mut limbs = [0_u64; MOST_LIMBS + 3];
                let bits = rest.significant_bits() as i64;
                let drop = (bits - 64 * (L as i64 + 1)).max(0);
                if drop > 0 {
                    rest = &rest >> (drop as usize);
                }
                // Pieces of 60 bits from below.
                let mut place = 0;
                while !rest.is_zero() {
                    let high = &rest >> 60_usize;
                    let low = &rest - &(&high << 60_usize);
                    let low = match low {
                        Integer::Single(value) => value as u64,
                        Integer::Double(value) => value.get() as u64,
                        Integer::Large(_) => unreachable!("a 60-bit integer"),
                    };
                    let (limb, shift) = (place / 64, place % 64);
                    limbs[limb] |= low << shift;
                    if shift > 4 {
                        limbs[limb + 1] |= low >> (64 - shift);
                    }
                    place += 60;
                    rest = high;
                }
                Self::from_limbs(negative, &limbs, exponent + drop)
            }
        }
    }

    /// `mantissa * 2^shift` as an integer, with the sign, for a shift that makes
    /// it one.
    fn to_integer(self) -> (Integer, i64) {
        let mut result = Integer::zero();
        for &limb in self.limbs.iter().rev() {
            result = &(&result << 64_usize) + &Integer::from(limb);
        }
        if self.negative {
            result = -result;
        }
        (result, self.exponent - 64 * L as i64)
    }
}

impl<const L: usize> std::ops::Add for Limbs<L> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        self.plus(&other)
    }
}

impl<const L: usize> std::ops::Sub for Limbs<L> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self.minus(&other)
    }
}

impl<const L: usize> std::ops::Mul for Limbs<L> {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        self.times(&other)
    }
}

impl<const L: usize> std::ops::Div for Limbs<L> {
    type Output = Self;
    fn div(self, other: Self) -> Self {
        self.over(&other)
    }
}

impl<const L: usize> std::ops::Neg for Limbs<L> {
    type Output = Self;
    fn neg(self) -> Self {
        self.negated()
    }
}

impl<const L: usize> std::ops::AddAssign for Limbs<L> {
    fn add_assign(&mut self, other: Self) {
        *self = self.plus(&other);
    }
}

impl<const L: usize> std::ops::SubAssign for Limbs<L> {
    fn sub_assign(&mut self, other: Self) {
        *self = self.minus(&other);
    }
}

impl<const L: usize> RealArithmetic for LimbArithmetic<L> {
    type Number = Limbs<L>;
    fn bits(self) -> u32 {
        // Sums and products round to nearest; quotients and square roots err by
        // a few units in the last place.
        64 * L as u32 - 4
    }
    fn bounded(self) -> bool {
        false
    }
    fn rounding_exponent(self) -> i64 {
        1 - i64::from(RealArithmetic::bits(self))
    }
    fn operation_exponent(self) -> i64 {
        1 - i64::from(RealArithmetic::bits(self))
    }
    fn fixed_exponent(self) -> Option<i64> {
        // A factor and a result are truncated by one unit of their last digit, on
        // scales up to four times their largest coefficients, and up to nine
        // columns of a product are left out.
        Some(8 - fixed::DIGIT as i64 * fixed::digits(L) as i64)
    }
    fn zero(self) -> Limbs<L> {
        Limbs::ZERO
    }
    fn one(self) -> Limbs<L> {
        Limbs::of(1)
    }
    fn is_zero(self, a: &Limbs<L>) -> bool {
        a.vanishes()
    }
    fn add(self, a: &Limbs<L>, b: &Limbs<L>) -> Limbs<L> {
        a.plus(b)
    }
    fn sub(self, a: &Limbs<L>, b: &Limbs<L>) -> Limbs<L> {
        a.minus(b)
    }
    fn mul(self, a: &Limbs<L>, b: &Limbs<L>) -> Limbs<L> {
        a.times(b)
    }
    fn div(self, a: &Limbs<L>, b: &Limbs<L>) -> Limbs<L> {
        a.over(b)
    }
    fn neg(self, a: &Limbs<L>) -> Limbs<L> {
        a.negated()
    }
    fn small(self, n: usize) -> Limbs<L> {
        Limbs::of(n as u64)
    }
    fn sqrt(self, a: &Limbs<L>) -> Limbs<L> {
        a.root()
    }
    fn to_f64(self, a: &Limbs<L>) -> f64 {
        a.rounded()
    }
    fn to_double(self, a: &Limbs<L>) -> DoubleFloat {
        if a.vanishes() {
            return DoubleFloat::from(0.0);
        }
        RealArithmetic::shifted(
            DoubleDouble,
            &double_of(a.leading_integer()),
            a.exponent - 126,
        )
    }
    fn to_wide(self, a: &Limbs<L>) -> Wide {
        Wide::of_size(a)
    }
    fn is_negative(self, a: &Limbs<L>) -> bool {
        a.negative
    }
    fn scale_of(self, value: &Integer) -> i64 {
        // The error accounts are binary64.
        value.significant_bits() as i64
    }
    fn integer(self, value: &Integer, exponent: i64) -> Limbs<L> {
        let negative = value.is_negative();
        if negative {
            Limbs::from_integer(true, &-value.clone(), exponent)
        } else {
            Limbs::from_integer(false, value, exponent)
        }
    }
    fn shifted(self, a: &Limbs<L>, exponent: i64) -> Limbs<L> {
        a.scaled_by(exponent)
    }
    fn normalized(self, a: Scaled<Limbs<L>>) -> Scaled<Limbs<L>> {
        // The accounts are binary64: the number keeps near one.
        let exponent = a.value.exponent;
        if a.value.vanishes() || exponent.unsigned_abs() <= 256 {
            return a;
        }
        Scaled {
            value: a.value.scaled_by(-exponent),
            exponent: a.exponent + exponent,
        }
    }
    fn import(self, value: &Float) -> Limbs<L> {
        // Requests are finite, and their exponents moderate.
        let rational = value
            .try_to_rational()
            .expect("a finite boundary coefficient");
        // The denominator is a power of two.
        let bits = rational.denominator_ref().significant_bits() as i64 - 1;
        self.integer(rational.numerator_ref(), -bits)
    }
    fn export(self, value: &Limbs<L>, bits: u32) -> Float {
        let bits = bits.max(RealArithmetic::bits(self));
        let (integer, exponent) = value.to_integer();
        let p = Precision { bits };
        RealArithmetic::shifted(
            p,
            &Rational::from(integer).to_multi_prec_float(bits),
            exponent,
        )
    }
    fn recurrence(
        self,
        layout: &Layout<'_>,
        matrix: &[Limbs<L>],
        order: usize,
        values: &[(Limbs<L>, Limbs<L>)],
        context: &RunContext,
    ) -> Result<SolutionSeries<Limbs<L>>> {
        fixed::recurrence(layout, matrix, order, values, context)
    }
}

/// The recurrence in fixed-point arithmetic.
///
/// A series is a list of integers of `D` digits in base `2^58` over one power of two
/// that its largest coefficient determines: `coefficient = integer 2^(scale - 58 D)`.
/// All digits of a number carry its sign. The products of two series' digits are
/// below `2^116`, and sums of `2^11` of them fit 128-bit integers. Of the double
/// length product only the columns from `D - 1` on are formed: what the others hold,
/// with the truncation of the factors and of the results, is below
/// [`RealArithmetic::fixed_exponent`] relative to the largest coefficients. That is far
/// below the rounding unit of the numbers, but not where coefficients far larger than
/// the terms of a shortened step share their series with them: the kernel accounts for
/// both.
mod fixed {
    use super::*;

    /// Bits of a digit.
    pub(super) const DIGIT: u32 = 58;
    const MASK: u64 = (1 << DIGIT) - 1;
    /// Largest number of terms of one sum of products.
    const MOST_TERMS: usize = 128;
    /// Digits of the largest supported number, and of a sum of double length
    /// products with room above it.
    const MOST_DIGITS: usize = 10;
    const SUM_DIGITS: usize = 2 * MOST_DIGITS + 4;

    /// Digits that hold `L` limbs with 20 bits to spare.
    pub(super) const fn digits(limbs: usize) -> usize {
        (64 * limbs + 20).div_ceil(DIGIT as usize)
    }

    /// A list of fixed-point series: digit `d` of the coefficient of power `k`
    /// of series `s` is `digits[d][s * length + place(k)]`.
    struct Table {
        length: usize,
        /// Whether the coefficients are stored from the highest power down.
        reversed: bool,
        digits: Vec<Vec<i64>>,
        /// For every digit and series the number of its first coefficients
        /// beyond which the digit vanishes: coefficients that decrease lose
        /// their leading digits.
        extents: Vec<Vec<u32>>,
        /// The power of two of every series; `None` for a series that is zero.
        scales: Vec<Option<i64>>,
    }

    impl Table {
        fn new(count: usize, series: usize, length: usize, reversed: bool) -> Self {
            Self {
                length,
                reversed,
                digits: vec![vec![0; series * length]; count],
                extents: vec![vec![0; series]; count],
                scales: vec![None; series],
            }
        }

        /// Place of the coefficient of a power.
        fn place(&self, power: usize) -> usize {
            if self.reversed {
                self.length - 1 - power
            } else {
                power
            }
        }

        fn set(&mut self, series: usize, power: usize, digits: &[i64]) {
            let place = series * self.length + self.place(power);
            for ((column, extents), &digit) in
                self.digits.iter_mut().zip(&mut self.extents).zip(digits)
            {
                column[place] = digit;
                if digit != 0 {
                    extents[series] = extents[series].max(power as u32 + 1);
                }
            }
        }

        /// Give a series a larger power of two.
        fn rescale(&mut self, series: usize, scale: i64) {
            let Some(old) = self.scales[series].replace(scale) else {
                return;
            };
            let shift = scale - old;
            let count = self.digits.len();
            let (skip, shift) = (
                (shift / i64::from(DIGIT)) as usize,
                (shift % i64::from(DIGIT)) as u32,
            );
            for place in series * self.length..(series + 1) * self.length {
                let mut number = [0_i64; MOST_DIGITS];
                for (target, column) in number.iter_mut().zip(&self.digits) {
                    *target = column[place];
                }
                let negative = number.iter().any(|&digit| digit < 0);
                let digit = |index: usize| {
                    if index < count {
                        number[index].unsigned_abs()
                    } else {
                        0
                    }
                };
                for index in 0..count {
                    let value = (digit(index + skip) >> shift
                        | digit(index + skip + 1) << (DIGIT - shift))
                        & MASK;
                    let value = value as i64;
                    self.digits[index][place] = if negative { -value } else { value };
                }
            }
            // A digit is now part of what two higher ones were.
            for index in 0..count {
                let extent = (index..count)
                    .map(|index| self.extents[index][series])
                    .max()
                    .unwrap_or(0);
                self.extents[index][series] = extent;
            }
        }
    }

    /// The digits of a number over `2^scale`, truncated; its modulus is below
    /// `2^scale`.
    fn digits_of<const L: usize>(value: &Limbs<L>, scale: i64, digits: &mut [i64]) {
        digits.fill(0);
        if value.vanishes() {
            return;
        }
        let count = digits.len();
        // Bit `b` of the fraction, from the top, is bit `b - distance` of the
        // mantissa.
        let distance = scale - value.exponent;
        debug_assert!(distance >= 0);
        for (place, digit) in digits.iter_mut().rev().enumerate() {
            // Bits `first..first + 58` of the mantissa, from the top.
            let first = place as i64 * i64::from(DIGIT) - distance;
            let mut bits = 0_u64;
            let total = 64 * L as i64;
            if first < total && first + i64::from(DIGIT) > 0 {
                // The limb that holds bit `first` and the next one.
                let limb = first.div_euclid(64);
                let offset = first.rem_euclid(64) as u32;
                let at = |index: i64| {
                    if index < 0 || index >= L as i64 {
                        0
                    } else {
                        value.limbs[L - 1 - index as usize]
                    }
                };
                let window = if offset == 0 {
                    at(limb)
                } else {
                    at(limb) << offset | at(limb + 1) >> (64 - offset)
                };
                bits = window >> (64 - DIGIT);
            }
            let signed = bits as i64;
            *digit = if value.negative { -signed } else { signed };
        }
        debug_assert_eq!(count, digits.len());
    }

    /// The number of digits over `2^scale`.
    fn number_of<const L: usize>(digits: &[i64], scale: i64) -> Limbs<L> {
        let negative = digits.iter().any(|&digit| digit < 0);
        let mut limbs = [0_u64; MOST_DIGITS + 1];
        for (place, digit) in digits.iter().enumerate() {
            let value = digit.unsigned_abs();
            let bit = place * DIGIT as usize;
            let (limb, shift) = (bit / 64, (bit % 64) as u32);
            limbs[limb] |= value << shift;
            if shift > 64 - DIGIT {
                limbs[limb + 1] |= value >> (64 - shift);
            }
        }
        Limbs::from_limbs(
            negative,
            &limbs,
            scale - digits.len() as i64 * i64::from(DIGIT),
        )
    }

    /// `sum a[l] b[l]` of digits.
    #[inline(always)]
    fn dot(a: &[i64], b: &[i64]) -> i128 {
        a.iter()
            .zip(b)
            .map(|(&x, &y)| i128::from(x) * i128::from(y))
            .sum()
    }

    /// A signed sum of double length products: `sum_c digits[c] 2^(58 (c - 2 D))`
    /// over a power of two.
    struct Sum {
        digits: [i128; SUM_DIGITS],
    }

    impl Sum {
        /// Add the columns from `first` on, times `2^-shift`.
        #[inline(always)]
        fn add(&mut self, columns: &[i128], first: usize, shift: i64, negative: bool) {
            let (skip, shift) = (
                (shift / i64::from(DIGIT)) as usize,
                (shift % i64::from(DIGIT)) as u32,
            );
            // Digits of the sum of the columns, signed, with a carry.
            let mut carry = 0_i128;
            let mut place = first;
            let mut add = |place: usize, digit: i128| {
                let digit = if negative { -digit } else { digit };
                // Two places of headroom below the first column.
                if place + 1 >= skip {
                    let target = place + 1 - skip;
                    self.digits[target] += digit >> shift;
                    if shift > 0 && target > 0 {
                        self.digits[target - 1] += (digit & ((1 << shift) - 1)) << (DIGIT - shift);
                    }
                }
            };
            for column in columns {
                let total = column + carry;
                add(place, total & i128::from(MASK));
                carry = total >> DIGIT;
                place += 1;
            }
            add(place, carry & i128::from(MASK));
            add(place + 1, carry >> DIGIT);
        }
    }

    pub(super) fn recurrence<const L: usize>(
        layout: &Layout<'_>,
        matrix: &[Limbs<L>],
        order: usize,
        values: &[(Limbs<L>, Limbs<L>)],
        context: &RunContext,
    ) -> Result<SolutionSeries<Limbs<L>>> {
        let count = digits(L);
        let n = layout.dimension;
        let size = values.len();
        let mut buffer = [0_i64; MOST_DIGITS];
        // The connection, every coupling over its largest coefficient.
        let mut couplings = Table::new(count, layout.couplings.len(), order, false);
        for (index, series) in matrix.chunks_exact(order).enumerate() {
            let scale = series
                .iter()
                .filter(|value| !value.vanishes())
                .map(|value| value.exponent)
                .max();
            couplings.scales[index] = scale;
            if let Some(scale) = scale {
                for (l, value) in series.iter().enumerate() {
                    digits_of(value, scale, &mut buffer[..count]);
                    couplings.set(index, l, &buffer[..count]);
                }
            }
        }
        // The solution's real and imaginary parts, in reverse, so that the sums
        // read both factors forward.
        let stride = order + 1;
        let mut parts = [(); 2].map(|()| Table::new(count, size, stride, true));
        for (component, value) in values.iter().enumerate() {
            for (table, part) in parts.iter_mut().zip([&value.0, &value.1]) {
                if !part.vanishes() && layout.active[component] {
                    table.scales[component] = Some(part.exponent);
                    digits_of(part, part.exponent, &mut buffer[..count]);
                    table.set(component, 0, &buffer[..count]);
                }
            }
        }
        for k in 0..order {
            context.cancellation.check()?;
            for e in 0..layout.count {
                for row in 0..n {
                    let target = e * n + row;
                    if !layout.active[target] {
                        continue;
                    }
                    for part in 0..2 {
                        // The couplings of this part with their power of two.
                        let products = layout.rows[row]
                            .clone()
                            .take_while(|&index| layout.couplings[index].order <= e)
                            .filter_map(|index| {
                                let coupling = &layout.couplings[index];
                                let source = (e - coupling.order) * n + coupling.column;
                                // (x + i y) i = -y + i x
                                let from = part ^ usize::from(coupling.imaginary);
                                let scale = couplings.scales[index]? + parts[from].scales[source]?;
                                Some((index, from, source, scale))
                            });
                        let Some(largest) = products.clone().map(|(.., scale)| scale).max() else {
                            continue;
                        };
                        let mut sum = Sum {
                            digits: [0; SUM_DIGITS],
                        };
                        for (index, from, source, scale) in products {
                            let negative = layout.couplings[index].imaginary && part == 0;
                            let start = source * stride + order - k;
                            for first in (0..=k).step_by(MOST_TERMS) {
                                let last = (first + MOST_TERMS).min(k + 1);
                                let mut columns = [0_i128; MOST_DIGITS];
                                for i in 0..count {
                                    // The digit of the coupling vanishes from
                                    // here on.
                                    let last = last.min(couplings.extents[i][index] as usize);
                                    for j in count - 1 - i..count {
                                        // And that of the solution before.
                                        let extent = parts[from].extents[j][source] as usize;
                                        let first = first.max((k + 1).saturating_sub(extent));
                                        if first >= last {
                                            continue;
                                        }
                                        let x = &couplings.digits[i]
                                            [index * order + first..index * order + last];
                                        let y = &parts[from].digits[j][start + first..start + last];
                                        columns[i + j + 1 - count] += dot(x, y);
                                    }
                                }
                                sum.add(&columns[..count], count - 1, largest - scale, negative);
                            }
                        }
                        store(
                            &mut parts[part],
                            target,
                            k + 1,
                            &sum,
                            largest,
                            (k + 1) as u64,
                            count,
                        );
                    }
                }
            }
        }
        let collect = |table: &Table| {
            (0..size)
                .map(|component| {
                    let Some(scale) = table.scales[component] else {
                        return vec![Limbs::ZERO; stride];
                    };
                    (0..=order)
                        .map(|k| {
                            let place = component * stride + table.place(k);
                            let mut number = [0_i64; MOST_DIGITS];
                            for (target, column) in number.iter_mut().zip(&table.digits) {
                                *target = column[place];
                            }
                            number_of(&number[..count], scale)
                        })
                        .collect()
                })
                .collect()
        };
        Ok(SolutionSeries {
            real: collect(&parts[0]),
            imaginary: collect(&parts[1]),
        })
    }

    /// Store a sum over `divisor` as a coefficient of a series of the solution.
    fn store(
        table: &mut Table,
        series: usize,
        power: usize,
        sum: &Sum,
        sum_scale: i64,
        divisor: u64,
        count: usize,
    ) {
        // Carries, with the sign apart.
        let mut digits = sum.digits;
        let mut carry = 0_i128;
        for digit in &mut digits {
            let total = *digit + carry;
            *digit = total & i128::from(MASK);
            carry = total >> DIGIT;
        }
        let negative = carry < 0;
        if negative {
            // The two's complement of what is there.
            let mut borrow = 1_i128;
            for digit in &mut digits {
                let total = (i128::from(MASK) - *digit) + borrow;
                *digit = total & i128::from(MASK);
                borrow = total >> DIGIT;
            }
        }
        // The quotient by a small number, from the top; every digit in two
        // halves, so that the dividends fit 64 bits.
        const HALF: u32 = DIGIT / 2;
        let mut remainder = 0_u64;
        for digit in digits.iter_mut().rev() {
            let value = *digit as u64;
            let high = remainder << HALF | value >> HALF;
            let low = (high % divisor) << HALF | value & ((1 << HALF) - 1);
            remainder = low % divisor;
            *digit = i128::from(((high / divisor) << HALF) | (low / divisor));
        }
        let Some(top) = digits.iter().rposition(|&digit| digit != 0) else {
            return;
        };
        // Digit `c` of the sum, one place of headroom below, has the weight
        // `2^(58 (c - 1 - 2 D))` over the sum's power of two.
        let bits = 64 - (digits[top] as u64).leading_zeros();
        let exponent =
            sum_scale + i64::from(DIGIT) * (top as i64 - 1 - 2 * count as i64) + i64::from(bits);
        match table.scales[series] {
            Some(scale) if scale >= exponent => {}
            // One bit more than needed, for the next coefficients.
            _ => table.rescale(series, exponent + 1),
        }
        let Some(scale) = table.scales[series] else {
            return;
        };
        // Digit `d` of the result has the weight `2^(scale + 58 (d - D))`: it
        // starts at bit `offset + 58 d` of the sum.
        let offset = scale - sum_scale + i64::from(DIGIT) * (1 + count as i64);
        let mut result = [0_i64; MOST_DIGITS];
        for (index, target) in result.iter_mut().take(count).enumerate() {
            let bit = offset + i64::from(DIGIT) * index as i64;
            let limb = bit.div_euclid(i64::from(DIGIT));
            let shift = bit.rem_euclid(i64::from(DIGIT)) as u32;
            let at = |index: i64| {
                if index < 0 || index >= SUM_DIGITS as i64 {
                    0
                } else {
                    digits[index as usize] as u64
                }
            };
            let value = if shift == 0 {
                at(limb)
            } else {
                (at(limb) >> shift | at(limb + 1) << (DIGIT - shift)) & MASK
            };
            let value = value as i64;
            *target = if negative { -value } else { value };
        }
        table.set(series, power, &result[..count]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Random(u64);

    impl Random {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }
        /// A random integer of at most `bits` bits, often with long runs of equal
        /// bits.
        fn integer(&mut self, bits: usize) -> Integer {
            let mut value = Integer::zero();
            while (value.significant_bits() as usize) < bits {
                let piece = match self.next() % 5 {
                    0 => 0,
                    1 => u64::MAX,
                    2 => 1 << (self.next() % 64),
                    _ => self.next(),
                };
                value = &(&value << 64_usize) + &Integer::from(piece);
                if self.next().is_multiple_of(8) && value.is_zero() {
                    return value;
                }
            }
            let surplus = value.significant_bits() as usize - bits;
            value = &value >> surplus;
            if self.next().is_multiple_of(2) {
                -value
            } else {
                value
            }
        }
    }

    const Q: Precision = Precision { bits: 1400 };

    fn exact<const L: usize>(value: &Limbs<L>) -> Float {
        LimbArithmetic::<L>.export(value, Q.bits)
    }

    /// `|value - reference|` over `2^(-64 L)` times the larger of `reference` and
    /// `scale`: half a unit in the last place is at most one.
    fn units<const L: usize>(value: &Limbs<L>, reference: &Float, scale: &Float) -> f64 {
        let difference = RealArithmetic::sub(Q, &exact(value), reference);
        let size = if reference.clone().norm() > scale.clone().norm() {
            reference.clone().norm()
        } else {
            scale.clone().norm()
        };
        if size.is_zero() {
            return if difference.is_zero() {
                0.0
            } else {
                f64::INFINITY
            };
        }
        let quotient = RealArithmetic::div(Q, &difference, &size);
        RealArithmetic::shifted(Q, &quotient, 64 * L as i64)
            .to_f64()
            .abs()
    }

    fn operations<const L: usize>(random: &mut Random) {
        let ar = LimbArithmetic::<L>;
        let number = |random: &mut Random| {
            let bits = 1 + (random.next() % (64 * L as u64 + 40)) as usize;
            let exponent = (random.next() % 700) as i64 - 350;
            (random.integer(bits), exponent)
        };
        let reference = |(value, exponent): &(Integer, i64)| {
            RealArithmetic::shifted(
                Q,
                &Rational::from(value.clone()).to_multi_prec_float(Q.bits),
                *exponent,
            )
        };
        let zero = RealArithmetic::zero(Q);
        for _ in 0..300 {
            let (a, mut b) = (number(random), number(random));
            if random.next().is_multiple_of(3) {
                // Close to a: cancellation.
                let bits = 1 + (random.next() % 40) as usize;
                b = (&a.0 + &random.integer(bits), a.1);
            }
            let (x, y) = (ar.integer(&a.0, a.1), ar.integer(&b.0, b.1));
            assert!(units(&x, &reference(&a), &zero) <= 1.0001);
            assert_eq!(ar.is_zero(&x), a.0.is_zero());
            assert_eq!(ar.is_negative(&x), a.0.is_negative());
            let (p, q) = (exact(&x), exact(&y));
            let sum = RealArithmetic::add(Q, &p, &q);
            let difference = RealArithmetic::sub(Q, &p, &q);
            assert!(units(&ar.add(&x, &y), &sum, &zero) <= 1.01, "{a:?} {b:?}");
            assert!(
                units(&ar.sub(&x, &y), &difference, &zero) <= 1.01,
                "{a:?} {b:?}"
            );
            let product = RealArithmetic::mul(Q, &p, &q);
            assert!(units(&ar.mul(&x, &y), &product, &zero) <= 1.01);
            if !ar.is_zero(&y) {
                let quotient = RealArithmetic::div(Q, &p, &q);
                assert!(
                    units(&ar.div(&x, &y), &quotient, &zero) <= 4.0,
                    "{a:?} {b:?}"
                );
            }
            let positive = if ar.is_negative(&x) { ar.neg(&x) } else { x };
            let root = RealArithmetic::sqrt(Q, &exact(&positive));
            assert!(units(&ar.sqrt(&positive), &root, &zero) <= 4.0, "{a:?}");
            assert_eq!(ar.to_f64(&x), p.to_f64());
            let double = RealArithmetic::to_double(ar, &x);
            let double = Float::with_val(Q.bits, Float::from(double).as_raw());
            let error = RealArithmetic::sub(Q, &double, &p).to_f64().abs();
            assert!(error <= 2.0_f64.powi(-105) * p.to_f64().abs());
            // Back and forth.
            let again = ar.import(&ar.export(&x, 64 * L as u32));
            assert!(ar.is_zero(&ar.sub(&again, &x)));
        }
        // The ends of the binary64 range.
        for exponent in [-1300, -1100, -1075, -1073, -1030, 1000, 1023, 1025, 1200] {
            let x = ar.integer(&Integer::from(5), exponent);
            let p = reference(&(Integer::from(5), exponent));
            assert_eq!(ar.to_f64(&x), p.to_f64(), "{exponent}");
            assert!(ar.magnitude(&x) >= f64::MIN_POSITIVE);
        }
        let large = &(&Integer::one() << 5000_usize) + &Integer::from(7);
        assert!(
            units(
                &ar.integer(&large, -5000),
                &reference(&(large, -5000)),
                &zero
            ) <= 1.0001
        );
    }

    #[test]
    fn operations_are_correct_to_a_unit_in_the_last_place() {
        let mut random = Random(0x0BAD_5EED_1234_4321);
        operations::<2>(&mut random);
        operations::<3>(&mut random);
        operations::<4>(&mut random);
        operations::<5>(&mut random);
        operations::<6>(&mut random);
        operations::<8>(&mut random);
    }

    fn recurrences<const L: usize>(random: &mut Random, longest: u64) {
        let ar = LimbArithmetic::<L>;
        let context = RunContext::default();
        for case in 0..25 {
            let dimension = 1 + (random.next() % 5) as usize;
            let count = 1 + (random.next() % 3) as usize;
            let order = 1 + (random.next() % longest) as usize;
            let number = |random: &mut Random, exponent: i64| {
                ar.integer(&random.integer(64 * L), exponent - 64 * L as i64)
            };
            let mut rows = Vec::new();
            let mut couplings = Vec::new();
            let mut matrix = Vec::new();
            for _ in 0..dimension {
                let start = couplings.len();
                for coupling_order in 0..count {
                    for column in 0..dimension {
                        if random.next().is_multiple_of(3) {
                            continue;
                        }
                        couplings.push(Coupling {
                            order: coupling_order,
                            column,
                            imaginary: random.next().is_multiple_of(2),
                            position: couplings.len(),
                        });
                        // Entries of very different size, some of them zero.
                        let size = (random.next() % 300) as i64 - 150;
                        let decay = (random.next() % 4) as i64;
                        let vanishing = random.next().is_multiple_of(7);
                        matrix.extend((0..order).map(|l| {
                            if vanishing {
                                Limbs::ZERO
                            } else {
                                number(random, size - decay * l as i64)
                            }
                        }));
                    }
                }
                rows.push(start..couplings.len());
            }
            let values = (0..dimension * count)
                .map(|_| {
                    let size = (random.next() % 100) as i64 - 50;
                    let imaginary = if random.next().is_multiple_of(4) {
                        Limbs::ZERO
                    } else {
                        number(random, size)
                    };
                    (number(random, size), imaginary)
                })
                .collect::<Vec<_>>();
            let active = (0..dimension * count)
                .map(|_| !random.next().is_multiple_of(9))
                .collect::<Vec<_>>();
            let layout = Layout {
                dimension,
                count,
                rows: &rows,
                couplings: &couplings,
                active: &active,
            };
            let solution = ar
                .recurrence(&layout, &matrix, order, &values, &context)
                .unwrap();
            // Every coefficient satisfies the recurrence up to the rounding unit
            // times the sums of the moduli of the two factors' series.
            let moduli = |series: &[Limbs<L>]| {
                series.iter().fold(RealArithmetic::zero(Q), |sum, value| {
                    RealArithmetic::add(Q, &sum, &exact(value).norm())
                })
            };
            let power = |exponent| RealArithmetic::shifted(Q, &RealArithmetic::one(Q), exponent);
            let unit = power(ar.rounding_exponent() + 4);
            // The largest modulus of a series, and the units of the fixed point and of
            // the numbers.
            let largest = |series: &[Limbs<L>]| {
                series.iter().fold(RealArithmetic::zero(Q), |sum, value| {
                    let modulus = exact(value).norm();
                    if RealArithmetic::is_negative(Q, &RealArithmetic::sub(Q, &sum, &modulus)) {
                        modulus
                    } else {
                        sum
                    }
                })
            };
            let fixed = power(ar.fixed_exponent().unwrap());
            let number = power(1 - 64 * L as i64);
            for e in 0..count {
                for (row, range) in rows.iter().enumerate() {
                    let target = e * dimension + row;
                    if !active[target] {
                        assert!(solution.real[target].iter().skip(1).all(Limbs::vanishes));
                        continue;
                    }
                    for part in 0..2 {
                        let mut allowed = RealArithmetic::zero(Q);
                        for index in range.clone() {
                            let coupling = &couplings[index];
                            if coupling.order > e {
                                continue;
                            }
                            let source = (e - coupling.order) * dimension + coupling.column;
                            if !active[source] {
                                continue;
                            }
                            let series = moduli(&matrix[index * order..(index + 1) * order]);
                            let from = if (part == 1) != coupling.imaginary {
                                moduli(&solution.imaginary[source])
                            } else {
                                moduli(&solution.real[source])
                            };
                            allowed = RealArithmetic::add(
                                Q,
                                &allowed,
                                &RealArithmetic::mul(Q, &series, &from),
                            );
                        }
                        allowed = RealArithmetic::mul(Q, &allowed, &unit);
                        // The stored coefficients are rounded on the scale of
                        // the largest one of their series.
                        let own = moduli(if part == 0 {
                            &solution.real[target]
                        } else {
                            &solution.imaginary[target]
                        });
                        let own_largest = largest(if part == 0 {
                            &solution.real[target]
                        } else {
                            &solution.imaginary[target]
                        });
                        for k in 0..order {
                            let mut sum = RealArithmetic::zero(Q);
                            // Products of the largest coefficients, and of the moduli.
                            let mut scales = own_largest.clone();
                            let mut products = RealArithmetic::zero(Q);
                            for index in range.clone() {
                                let coupling = &couplings[index];
                                if coupling.order > e {
                                    continue;
                                }
                                let source = (e - coupling.order) * dimension + coupling.column;
                                if !active[source] {
                                    continue;
                                }
                                let (series, negative) = match (part, coupling.imaginary) {
                                    (0, false) => (&solution.real[source], false),
                                    (0, true) => (&solution.imaginary[source], true),
                                    (_, false) => (&solution.imaginary[source], false),
                                    (_, true) => (&solution.real[source], false),
                                };
                                let scale = RealArithmetic::mul(
                                    Q,
                                    &largest(&matrix[index * order..(index + 1) * order]),
                                    &largest(series),
                                );
                                scales = RealArithmetic::add(Q, &scales, &scale);
                                for l in 0..=k {
                                    let product = RealArithmetic::mul(
                                        Q,
                                        &exact(&matrix[index * order + l]),
                                        &exact(&series[k - l]),
                                    );
                                    products = RealArithmetic::add(Q, &products, &product.norm());
                                    sum = if negative {
                                        RealArithmetic::sub(Q, &sum, &product)
                                    } else {
                                        RealArithmetic::add(Q, &sum, &product)
                                    };
                                }
                            }
                            let value = if part == 0 {
                                &solution.real[target][k + 1]
                            } else {
                                &solution.imaginary[target][k + 1]
                            };
                            let left = RealArithmetic::mul(
                                Q,
                                &exact(value),
                                &RealArithmetic::small(Q, k + 1),
                            );
                            let difference = RealArithmetic::sub(Q, &left, &sum).norm();
                            let degree = RealArithmetic::small(Q, k + 1);
                            let scales = RealArithmetic::mul(Q, &scales, &degree);
                            let products = RealArithmetic::add(Q, &products, &left.norm());
                            let apart = RealArithmetic::add(
                                Q,
                                &RealArithmetic::mul(Q, &scales, &fixed),
                                &RealArithmetic::mul(Q, &products, &number),
                            );
                            assert!(
                                difference <= apart,
                                "{L} limbs, case {case}, component {target}, part {part}, order {k}"
                            );
                            let own = RealArithmetic::mul(
                                Q,
                                &RealArithmetic::mul(Q, &own, &unit),
                                &RealArithmetic::small(Q, k + 1),
                            );
                            let allowed = RealArithmetic::add(Q, &allowed, &own);
                            assert!(
                                difference <= allowed,
                                "{L} limbs, case {case}, component {target}, part {part}, order {k}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn fixed_point_recurrences_satisfy_their_equations() {
        let mut random = Random(0x7777_1234_ABCD_0001);
        recurrences::<3>(&mut random, 30);
        recurrences::<4>(&mut random, 20);
        recurrences::<5>(&mut random, 20);
        recurrences::<6>(&mut random, 15);
        recurrences::<8>(&mut random, 12);
    }

    /// Sums of more products than one block holds.
    #[test]
    fn long_fixed_point_recurrences_are_split() {
        // y' = y / (1 - x): all coefficients are one.
        let ar = LimbArithmetic::<3>;
        let order = 300;
        let couplings = [Coupling {
            order: 0,
            column: 0,
            imaginary: false,
            position: 0,
        }];
        let layout = Layout {
            dimension: 1,
            count: 1,
            rows: std::slice::from_ref(&(0..1)),
            couplings: &couplings,
            active: &[true],
        };
        let solution = ar
            .recurrence(
                &layout,
                &vec![ar.one(); order],
                order,
                &[(ar.one(), ar.zero())],
                &RunContext::default(),
            )
            .unwrap();
        for value in &solution.real[0] {
            let error = ar.to_f64(&ar.sub(value, &ar.one())).abs();
            assert!(error < 1e-54, "{error}");
        }
    }
}
