//! Real arithmetic of the algebraic kernel.
//!
//! On a real segment every coefficient of the exact normal form is a real
//! number times a power of the imaginary unit, so all series are formed in real
//! arithmetic, either MPFR or double-double. The solution alone is complex, and
//! its components are two real series.
use super::super::arithmetic::{Accumulator, parts};
use super::limbs::{LimbArithmetic, Wide};
use super::*;

/// `value * 2^exponent`.
#[derive(Clone, Debug)]
pub(super) struct Scaled<N> {
    pub(super) value: N,
    pub(super) exponent: i64,
}

/// One nonzero series of the connection in the recurrence.
#[derive(Clone, Copy, Debug)]
pub(super) struct Coupling {
    /// Epsilon order of the connection coefficient.
    pub(super) order: usize,
    pub(super) column: usize,
    /// Whether the series multiplies the imaginary unit.
    pub(super) imaginary: bool,
    /// Index of the position of the exact connection.
    pub(super) position: usize,
}

/// What the recurrence needs besides the numbers.
pub(super) struct Layout<'a> {
    pub(super) dimension: usize,
    pub(super) count: usize,
    /// `couplings[rows[i]]` belong to row `i`, by ascending epsilon order.
    pub(super) rows: &'a [Range<usize>],
    pub(super) couplings: &'a [Coupling],
    /// Components of the solution, by epsilon order and row, that are not
    /// identically zero.
    pub(super) active: &'a [bool],
}

/// Taylor coefficients of the solution: `(order + 1)` real and as many
/// imaginary parts of every component.
pub(super) struct SolutionSeries<N> {
    pub(super) real: Vec<Vec<N>>,
    pub(super) imaginary: Vec<Vec<N>>,
}

/// Fixed-precision real arithmetic of one transport.
pub(super) trait RealArithmetic: Copy {
    type Number: Clone;
    fn bits(self) -> u32;
    /// Whether the numbers keep to the double-double domain.
    fn bounded(self) -> bool;
    /// Binary exponent of the relative rounding unit of a sum of products.
    fn rounding_exponent(self) -> i64;
    /// Binary exponent of the relative rounding unit of one operation.
    fn operation_exponent(self) -> i64;
    /// For a recurrence in fixed point, binary exponent of the unit by which every
    /// coefficient of a series and every product of two of them errs, relative to the
    /// largest coefficients of the series, however small these two are.
    fn fixed_exponent(self) -> Option<i64> {
        None
    }
    fn zero(self) -> Self::Number;
    fn one(self) -> Self::Number;
    fn is_zero(self, a: &Self::Number) -> bool;
    fn add(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn sub(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn mul(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn div(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn neg(self, a: &Self::Number) -> Self::Number;
    fn small(self, n: usize) -> Self::Number;
    /// Square root of a positive number.
    fn sqrt(self, a: &Self::Number) -> Self::Number;
    /// The nearest binary64 number.
    fn to_f64(self, a: &Self::Number) -> f64;
    /// The nearest double-double number.
    fn to_double(self, a: &Self::Number) -> DoubleFloat;
    /// The nearest number of the largest fixed size, for a finite one.
    fn to_wide(self, a: &Self::Number) -> Wide;
    fn is_negative(self, a: &Self::Number) -> bool;
    /// The modulus in binary64, at least `f64::MIN_POSITIVE` for a nonzero
    /// number, also one that binary64 rounds to zero.
    fn magnitude(self, a: &Self::Number) -> f64 {
        let modulus = self.to_f64(a).abs();
        if modulus < f64::MIN_POSITIVE && !self.is_zero(a) {
            f64::MIN_POSITIVE
        } else {
            modulus
        }
    }
    /// A binary exponent that brings `value` into the range of this
    /// arithmetic; zero where the range is not limited.
    fn scale_of(self, value: &Integer) -> i64;
    /// `value * 2^exponent`, rounded once.
    fn integer(self, value: &Integer, exponent: i64) -> Self::Number;
    /// `a * 2^exponent`, exactly unless it leaves the range.
    fn shifted(self, a: &Self::Number, exponent: i64) -> Self::Number;
    /// The same product with the value near one, where the range is limited.
    fn normalized(self, a: Scaled<Self::Number>) -> Scaled<Self::Number>;
    fn import(self, value: &Float) -> Self::Number;
    fn export(self, value: &Self::Number, bits: u32) -> Float;

    fn rounding(self, magnitude: f64) -> f64 {
        super::super::arithmetic::scaled_up(magnitude, self.rounding_exponent())
    }
    fn operation(self, magnitude: f64) -> f64 {
        super::super::arithmetic::scaled_up(magnitude, self.operation_exponent())
    }
    fn scaled(self, value: &Integer) -> Scaled<Self::Number> {
        let exponent = self.scale_of(value);
        Scaled {
            value: self.integer(value, -exponent),
            exponent,
        }
    }
    fn scaled_rational(self, value: &Rational) -> Scaled<Self::Number> {
        let numerator = self.scaled(value.numerator_ref());
        self.scaled_div(&numerator, &self.scaled(value.denominator_ref()))
    }
    fn scaled_mul(
        self,
        a: &Scaled<Self::Number>,
        b: &Scaled<Self::Number>,
    ) -> Scaled<Self::Number> {
        self.normalized(Scaled {
            value: self.mul(&a.value, &b.value),
            exponent: a.exponent + b.exponent,
        })
    }
    fn scaled_div(
        self,
        a: &Scaled<Self::Number>,
        b: &Scaled<Self::Number>,
    ) -> Scaled<Self::Number> {
        self.normalized(Scaled {
            value: self.div(&a.value, &b.value),
            exponent: a.exponent - b.exponent,
        })
    }
    /// Square root of a positive number.
    fn scaled_sqrt(self, a: &Scaled<Self::Number>) -> Scaled<Self::Number> {
        let odd = a.exponent.rem_euclid(2);
        Scaled {
            value: self.sqrt(&self.shifted(&a.value, odd)),
            exponent: (a.exponent - odd) / 2,
        }
    }
    /// `polynomial * series` to the length of the series.
    fn polynomial_product(
        self,
        polynomial: &[Self::Number],
        series: &[Self::Number],
    ) -> Vec<Self::Number> {
        (0..series.len())
            .map(|k| {
                let mut sum = self.zero();
                for (j, a) in polynomial.iter().enumerate().take(k + 1) {
                    sum = self.add(&sum, &self.mul(a, &series[k - j]));
                }
                sum
            })
            .collect()
    }
    /// Divide a series in place by `1 + sum_(j >= 1) divisor[j] m^j`.
    fn divide(self, series: &mut [Self::Number], divisor: &[Self::Number]) {
        for k in 1..series.len() {
            let mut value = series[k].clone();
            for (j, g) in divisor.iter().enumerate().skip(1).take(k) {
                value = self.sub(&value, &self.mul(g, &series[k - j]));
            }
            series[k] = value;
        }
    }
    /// The Taylor coefficients of a chart's solution from the row form of the
    /// connection (see [`super::rows`]), and whether the row form needed more
    /// guard bits than the first ones: `Ok(None)` where this arithmetic or the
    /// connection does not use it, `Ok(Some(Err(())))` where its sums cancelled
    /// beyond its guard bits; [`Self::recurrence`] runs then.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn row_solution(
        self,
        _numbers: &Numbers<'_, Self>,
        _center: &Dyadic,
        _unit: &Dyadic,
        _layout: &Layout<'_>,
        _order: usize,
        _values: &[(Self::Number, Self::Number)],
        _context: &RunContext,
    ) -> Result<Option<std::result::Result<(SolutionSeries<Self::Number>, bool), ()>>> {
        Ok(None)
    }
    /// The Taylor coefficients of the solution from its values at the center:
    /// `(k + 1) Y_(e, i, k + 1) = sum A_(o, i, j, l) Y_(e - o, j, k - l)`.
    /// `matrix` holds `order` coefficients of every coupling.
    fn recurrence(
        self,
        layout: &Layout<'_>,
        matrix: &[Self::Number],
        order: usize,
        values: &[(Self::Number, Self::Number)],
        context: &RunContext,
    ) -> Result<SolutionSeries<Self::Number>> {
        let n = layout.dimension;
        let start = |value: &Self::Number| {
            let mut series = Vec::with_capacity(order + 1);
            series.push(value.clone());
            series
        };
        let mut real = values.iter().map(|(x, _)| start(x)).collect::<Vec<_>>();
        let mut imaginary = values.iter().map(|(_, y)| start(y)).collect::<Vec<_>>();
        for k in 0..order {
            context.cancellation.check()?;
            let divisor = self.small(k + 1);
            for e in 0..layout.count {
                for row in 0..n {
                    let target = e * n + row;
                    let mut sums = [self.zero(), self.zero()];
                    if layout.active[target] {
                        for index in layout.rows[row].clone() {
                            let coupling = &layout.couplings[index];
                            if coupling.order > e {
                                break;
                            }
                            let source = (e - coupling.order) * n + coupling.column;
                            if !layout.active[source] {
                                continue;
                            }
                            let a = &matrix[index * order..(index + 1) * order];
                            for l in 0..=k {
                                if self.is_zero(&a[l]) {
                                    continue;
                                }
                                let x = self.mul(&a[l], &real[source][k - l]);
                                let y = self.mul(&a[l], &imaginary[source][k - l]);
                                if coupling.imaginary {
                                    sums[0] = self.sub(&sums[0], &y);
                                    sums[1] = self.add(&sums[1], &x);
                                } else {
                                    sums[0] = self.add(&sums[0], &x);
                                    sums[1] = self.add(&sums[1], &y);
                                }
                            }
                        }
                    }
                    let [x, y] = sums;
                    real[target].push(self.div(&x, &divisor));
                    imaginary[target].push(self.div(&y, &divisor));
                }
            }
        }
        Ok(SolutionSeries { real, imaginary })
    }
}

impl RealArithmetic for Precision {
    type Number = Float;
    fn row_solution(
        self,
        numbers: &Numbers<'_, Self>,
        center: &Dyadic,
        unit: &Dyadic,
        layout: &Layout<'_>,
        order: usize,
        values: &[(Float, Float)],
        context: &RunContext,
    ) -> Result<Option<std::result::Result<(SolutionSeries<Float>, bool), ()>>> {
        use super::rows::RowOutcome;
        Ok(
            match numbers.row_solution(center, unit, layout, order, values, context)? {
                Ok(solved) => Some(Ok((solved.solution, solved.widened))),
                Err(RowOutcome::NotApplicable) => None,
                Err(RowOutcome::Cancelled) => Some(Err(())),
            },
        )
    }
    fn bits(self) -> u32 {
        self.bits
    }
    fn bounded(self) -> bool {
        false
    }
    fn rounding_exponent(self) -> i64 {
        1 - i64::from(self.bits)
    }
    fn operation_exponent(self) -> i64 {
        1 - i64::from(self.bits)
    }
    fn zero(self) -> Float {
        self.real(0)
    }
    fn one(self) -> Float {
        self.real(1)
    }
    fn is_zero(self, a: &Float) -> bool {
        a.is_zero()
    }
    fn add(self, a: &Float, b: &Float) -> Float {
        a.add_round(b, self.bits, Nearest)
    }
    fn sub(self, a: &Float, b: &Float) -> Float {
        a.sub_round(b, self.bits, Nearest)
    }
    fn mul(self, a: &Float, b: &Float) -> Float {
        a.mul_round(b, self.bits, Nearest)
    }
    fn div(self, a: &Float, b: &Float) -> Float {
        a.div_round(b, self.bits, Nearest)
    }
    fn neg(self, a: &Float) -> Float {
        -a.clone()
    }
    fn small(self, n: usize) -> Float {
        self.real(n as i64)
    }
    fn sqrt(self, a: &Float) -> Float {
        Float::with_val(self.bits, a.as_raw()).sqrt()
    }
    fn to_f64(self, a: &Float) -> f64 {
        a.to_f64()
    }
    fn to_double(self, a: &Float) -> DoubleFloat {
        a.to_double_float()
    }
    fn to_wide(self, a: &Float) -> Wide {
        match a.try_to_rational() {
            Some(rational) => {
                // The denominator is a power of two.
                let bits = rational.denominator_ref().significant_bits() as i64 - 1;
                LimbArithmetic.integer(rational.numerator_ref(), -bits)
            }
            None => Wide::from_f64(0.0),
        }
    }
    fn is_negative(self, a: &Float) -> bool {
        a.is_negative()
    }
    fn scale_of(self, value: &Integer) -> i64 {
        // MPFR numbers hold any integer, but the error accounts are binary64.
        value.significant_bits() as i64
    }
    fn integer(self, value: &Integer, exponent: i64) -> Float {
        let value = Rational::from(value.clone()).to_multi_prec_float(self.bits);
        self.shifted(&value, exponent)
    }
    fn shifted(self, a: &Float, exponent: i64) -> Float {
        let mut value = a.clone();
        let mut exponent = exponent;
        while exponent != 0 {
            let step = exponent.clamp(-1000, 1000);
            let power = Float::with_val(self.bits, power_of_two(step as i32));
            value = value.mul_round(&power, self.bits, Nearest);
            exponent -= step;
        }
        value
    }
    fn normalized(self, a: Scaled<Float>) -> Scaled<Float> {
        match a.value.as_raw().get_exp() {
            Some(exponent) if exponent.unsigned_abs() > 256 => Scaled {
                value: self.shifted(&a.value, -i64::from(exponent)),
                exponent: a.exponent + i64::from(exponent),
            },
            _ => a,
        }
    }
    fn import(self, value: &Float) -> Float {
        Float::with_val(self.bits, value.as_raw())
    }
    fn export(self, value: &Float, bits: u32) -> Float {
        Float::with_val(bits.max(self.bits), value.as_raw())
    }
}

/// `x * 2^exponent` in binary64; infinite or zero outside the range.
pub(super) fn ldexp(x: f64, exponent: i64) -> f64 {
    let mut value = x;
    let mut exponent = exponent.clamp(-4000, 4000);
    while exponent != 0 {
        let step = exponent.clamp(-1000, 1000);
        value *= power_of_two(step as i32);
        exponent -= step;
    }
    value
}

/// The exact value of a 126-bit integer as a double-double number; its low
/// part is rounded, to a relative error of at most `2^-106`.
pub(super) fn double_of(value: i128) -> DoubleFloat {
    let hi = value as f64;
    let lo = (value - hi as i128) as f64;
    DoubleFloat::from_compensated_sum(hi, lo)
}

/// The leading 126 bits of an integer and the number of bits dropped.
fn leading_bits(value: &Integer) -> (i128, i64) {
    let drop = value.significant_bits() as i64 - 126;
    let shortened;
    let (value, drop) = if drop > 0 {
        shortened = value >> (drop as usize);
        (&shortened, drop)
    } else {
        (value, 0)
    };
    match value {
        Integer::Single(value) => (i128::from(*value), drop),
        Integer::Double(value) => (value.get(), drop),
        Integer::Large(_) => {
            // A 126-bit number is never stored as a multiprecision one; its
            // decimal digits would give it all the same.
            (value.to_string().parse().unwrap_or(i128::MAX), drop)
        }
    }
}

impl RealArithmetic for DoubleDouble {
    type Number = DoubleFloat;
    fn bits(self) -> u32 {
        106
    }
    fn bounded(self) -> bool {
        true
    }
    fn rounding_exponent(self) -> i64 {
        // The accumulators collect their low parts in binary64 and are
        // renormalized after every coupling, see `Accumulator`.
        -100
    }
    fn operation_exponent(self) -> i64 {
        // A sum, product, quotient or square root errs by a few units of
        // 2^-106.
        -102
    }
    fn zero(self) -> DoubleFloat {
        DoubleFloat::from(0.0)
    }
    fn one(self) -> DoubleFloat {
        DoubleFloat::from(1.0)
    }
    fn is_zero(self, a: &DoubleFloat) -> bool {
        RealLike::to_f64(a) == 0.0
    }
    fn add(self, a: &DoubleFloat, b: &DoubleFloat) -> DoubleFloat {
        *a + *b
    }
    fn sub(self, a: &DoubleFloat, b: &DoubleFloat) -> DoubleFloat {
        *a - *b
    }
    fn mul(self, a: &DoubleFloat, b: &DoubleFloat) -> DoubleFloat {
        *a * *b
    }
    fn div(self, a: &DoubleFloat, b: &DoubleFloat) -> DoubleFloat {
        *a / *b
    }
    fn neg(self, a: &DoubleFloat) -> DoubleFloat {
        -*a
    }
    fn small(self, n: usize) -> DoubleFloat {
        DoubleFloat::from(n as f64)
    }
    fn sqrt(self, a: &DoubleFloat) -> DoubleFloat {
        Real::sqrt(a)
    }
    fn to_f64(self, a: &DoubleFloat) -> f64 {
        RealLike::to_f64(a)
    }
    fn to_double(self, a: &DoubleFloat) -> DoubleFloat {
        *a
    }
    fn to_wide(self, a: &DoubleFloat) -> Wide {
        Wide::of_double(*a)
    }
    fn is_negative(self, a: &DoubleFloat) -> bool {
        RealLike::to_f64(a) < 0.0
    }
    fn scale_of(self, value: &Integer) -> i64 {
        value.significant_bits() as i64
    }
    fn integer(self, value: &Integer, exponent: i64) -> DoubleFloat {
        let (bits, dropped) = leading_bits(value);
        self.shifted(&double_of(bits), exponent + dropped)
    }
    fn shifted(self, a: &DoubleFloat, exponent: i64) -> DoubleFloat {
        let (hi, lo) = parts(*a);
        DoubleFloat::from_compensated_sum(ldexp(hi, exponent), ldexp(lo, exponent))
    }
    fn normalized(self, a: Scaled<DoubleFloat>) -> Scaled<DoubleFloat> {
        let size = RealLike::to_f64(&a.value).abs();
        if size == 0.0 || !size.is_finite() || (0.25..=4.0).contains(&size) {
            return a;
        }
        let exponent = size.log2().floor() as i64;
        Scaled {
            value: self.shifted(&a.value, -exponent),
            exponent: a.exponent + exponent,
        }
    }
    fn import(self, value: &Float) -> DoubleFloat {
        value.to_double_float()
    }
    fn export(self, value: &DoubleFloat, bits: u32) -> Float {
        Float::with_val(bits.max(107), Float::from(*value).as_raw())
    }
    fn polynomial_product(
        self,
        polynomial: &[DoubleFloat],
        series: &[DoubleFloat],
    ) -> Vec<DoubleFloat> {
        double::polynomial_product(polynomial, series)
    }
    fn divide(self, series: &mut [DoubleFloat], divisor: &[DoubleFloat]) {
        double::divide(series, divisor)
    }
    fn recurrence(
        self,
        layout: &Layout<'_>,
        matrix: &[DoubleFloat],
        order: usize,
        values: &[(DoubleFloat, DoubleFloat)],
        context: &RunContext,
    ) -> Result<SolutionSeries<DoubleFloat>> {
        double::recurrence(layout, matrix, order, values, context)
    }
}

/// The double-double loops, with the processor's fused multiply-add where it
/// is detected at run time.
mod double {
    use super::*;

    #[inline(always)]
    fn product_with<const FMA: bool>(
        polynomial: &[DoubleFloat],
        series: &[DoubleFloat],
    ) -> Vec<DoubleFloat> {
        let mut result = Vec::with_capacity(series.len());
        for k in 0..series.len() {
            let mut sum = Accumulator { hi: 0.0, lo: 0.0 };
            for (a, b) in polynomial[..polynomial.len().min(k + 1)]
                .iter()
                .zip(series[..=k].iter().rev())
            {
                sum.add_product::<FMA>(parts(*a), parts(*b));
            }
            result.push(DoubleFloat::from_compensated_sum(sum.hi, sum.lo));
        }
        result
    }

    #[inline(always)]
    fn divide_with<const FMA: bool>(series: &mut [DoubleFloat], divisor: &[DoubleFloat]) {
        for k in 1..series.len() {
            let (hi, lo) = parts(series[k]);
            let mut sum = Accumulator { hi, lo };
            let (known, rest) = series.split_at_mut(k);
            for (g, b) in divisor.iter().skip(1).zip(known.iter().rev()) {
                let (g_hi, g_lo) = parts(*g);
                sum.add_product::<FMA>((-g_hi, -g_lo), parts(*b));
            }
            rest[0] = DoubleFloat::from_compensated_sum(sum.hi, sum.lo);
        }
    }

    const STATIC_FMA: bool = cfg!(target_feature = "fma") || cfg!(target_arch = "aarch64");

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "fma")]
    fn product_fma(polynomial: &[DoubleFloat], series: &[DoubleFloat]) -> Vec<DoubleFloat> {
        product_with::<true>(polynomial, series)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "fma")]
    fn divide_fma(series: &mut [DoubleFloat], divisor: &[DoubleFloat]) {
        divide_with::<true>(series, divisor)
    }

    pub(super) fn polynomial_product(
        polynomial: &[DoubleFloat],
        series: &[DoubleFloat],
    ) -> Vec<DoubleFloat> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the processor supports FMA, as detected on this line.
            return unsafe { product_fma(polynomial, series) };
        }
        product_with::<STATIC_FMA>(polynomial, series)
    }

    pub(super) fn divide(series: &mut [DoubleFloat], divisor: &[DoubleFloat]) {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the processor supports FMA, as detected on this line.
            return unsafe { divide_fma(series, divisor) };
        }
        divide_with::<STATIC_FMA>(series, divisor)
    }

    /// Four independent double-double accumulators, one per lane.
    #[derive(Clone, Copy)]
    struct Lanes {
        hi: [f64; 4],
        lo: [f64; 4],
    }

    impl Lanes {
        const ZERO: Self = Self {
            hi: [0.0; 4],
            lo: [0.0; 4],
        };

        fn total(&self) -> DoubleFloat {
            (0..4).fold(DoubleFloat::from(0.0), |sum, lane| {
                sum + DoubleFloat::from_compensated_sum(self.hi[lane], self.lo[lane])
            })
        }
    }

    /// Real and imaginary solution coefficients that multiply one coupling, in
    /// the order of the connection coefficients.
    #[derive(Clone, Copy)]
    struct Source<'a> {
        real_hi: &'a [f64],
        real_lo: &'a [f64],
        imaginary_hi: &'a [f64],
        imaginary_lo: &'a [f64],
    }

    /// Add `sum_l a[l] y[l]` for the real and the imaginary parts of `y`.
    #[inline(always)]
    fn dot_with<const FMA: bool>(a_hi: &[f64], a_lo: &[f64], y: Source<'_>, sums: &mut [Lanes; 2]) {
        for (parts, sum) in [(y.real_hi, y.real_lo), (y.imaginary_hi, y.imaginary_lo)]
            .into_iter()
            .zip(sums)
        {
            for lane in 0..4 {
                let mut total = Accumulator {
                    hi: sum.hi[lane],
                    lo: sum.lo[lane],
                };
                let mut l = lane;
                while l < a_hi.len() {
                    total.add_product::<FMA>((a_hi[l], a_lo[l]), (parts.0[l], parts.1[l]));
                    l += 4;
                }
                // Renormalize: the low part stays a rounding error of the
                // high one.
                let hi = total.hi + total.lo;
                sum.lo[lane] = total.lo - (hi - total.hi);
                sum.hi[lane] = hi;
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    fn dot_avx2(a_hi: &[f64], a_lo: &[f64], y: Source<'_>, sums: &mut [Lanes; 2]) {
        use std::arch::x86_64::*;
        let n = a_hi.len();
        assert!(
            a_lo.len() == n
                && y.real_hi.len() == n
                && y.real_lo.len() == n
                && y.imaginary_hi.len() == n
                && y.imaginary_lo.len() == n
        );
        // SAFETY: every load reads four elements at an index below `n` rounded
        // down to a multiple of four, inside slices of length `n`, and every
        // load and store of the accumulators covers arrays of four elements.
        unsafe {
            let mut state = [
                (
                    _mm256_loadu_pd(sums[0].hi.as_ptr()),
                    _mm256_loadu_pd(sums[0].lo.as_ptr()),
                ),
                (
                    _mm256_loadu_pd(sums[1].hi.as_ptr()),
                    _mm256_loadu_pd(sums[1].lo.as_ptr()),
                ),
            ];
            let mut l = 0;
            while l + 4 <= n {
                let x_hi = _mm256_loadu_pd(a_hi.as_ptr().add(l));
                let x_lo = _mm256_loadu_pd(a_lo.as_ptr().add(l));
                for (index, (y_hi, y_lo)) in
                    [(y.real_hi, y.real_lo), (y.imaginary_hi, y.imaginary_lo)]
                        .into_iter()
                        .enumerate()
                {
                    let y_hi = _mm256_loadu_pd(y_hi.as_ptr().add(l));
                    let y_lo = _mm256_loadu_pd(y_lo.as_ptr().add(l));
                    let (hi, lo) = state[index];
                    let product = _mm256_mul_pd(x_hi, y_hi);
                    let error = _mm256_fmsub_pd(x_hi, y_hi, product);
                    let sum = _mm256_add_pd(hi, product);
                    let virtual_product = _mm256_sub_pd(sum, hi);
                    let rounding = _mm256_add_pd(
                        _mm256_sub_pd(hi, _mm256_sub_pd(sum, virtual_product)),
                        _mm256_sub_pd(product, virtual_product),
                    );
                    let cross = _mm256_fmadd_pd(x_hi, y_lo, _mm256_mul_pd(x_lo, y_hi));
                    let low = _mm256_add_pd(rounding, _mm256_add_pd(error, cross));
                    state[index] = (sum, _mm256_add_pd(lo, low));
                }
                l += 4;
            }
            for ((hi, lo), sum) in state.iter().zip(sums.iter_mut()) {
                let total = _mm256_add_pd(*hi, *lo);
                _mm256_storeu_pd(sum.hi.as_mut_ptr(), total);
                _mm256_storeu_pd(
                    sum.lo.as_mut_ptr(),
                    _mm256_sub_pd(*lo, _mm256_sub_pd(total, *hi)),
                );
            }
            if l < n {
                // The remaining terms go to the first lanes.
                let rest = |values: &[f64], index: usize| values[l + index];
                for (parts, sum) in [(y.real_hi, y.real_lo), (y.imaginary_hi, y.imaginary_lo)]
                    .into_iter()
                    .zip(sums)
                {
                    for lane in 0..n - l {
                        let mut total = Accumulator {
                            hi: sum.hi[lane],
                            lo: sum.lo[lane],
                        };
                        total.add_product::<true>(
                            (rest(a_hi, lane), rest(a_lo, lane)),
                            (rest(parts.0, lane), rest(parts.1, lane)),
                        );
                        sum.hi[lane] = total.hi;
                        sum.lo[lane] = total.lo;
                    }
                }
            }
        }
    }

    /// The solution and the connection as separate arrays of high and low
    /// parts. The solution's coefficients are stored in reverse, so that a
    /// convolution reads both factors forward.
    struct Arrays {
        order: usize,
        matrix_hi: Vec<f64>,
        matrix_lo: Vec<f64>,
        /// `[real hi, real lo, imaginary hi, imaginary lo]`.
        solution: [Vec<f64>; 4],
    }

    impl Arrays {
        fn source(&self, component: usize, k: usize) -> Source<'_> {
            let stride = self.order + 1;
            let range = component * stride + self.order - k..(component + 1) * stride;
            Source {
                real_hi: &self.solution[0][range.clone()],
                real_lo: &self.solution[1][range.clone()],
                imaginary_hi: &self.solution[2][range.clone()],
                imaginary_lo: &self.solution[3][range],
            }
        }

        fn set(&mut self, component: usize, k: usize, real: DoubleFloat, imaginary: DoubleFloat) {
            let index = component * (self.order + 1) + self.order - k;
            let (real_hi, real_lo) = parts(real);
            let (imaginary_hi, imaginary_lo) = parts(imaginary);
            for (array, value) in
                self.solution
                    .iter_mut()
                    .zip([real_hi, real_lo, imaginary_hi, imaginary_lo])
            {
                array[index] = value;
            }
        }
    }

    pub(super) fn recurrence(
        layout: &Layout<'_>,
        matrix: &[DoubleFloat],
        order: usize,
        values: &[(DoubleFloat, DoubleFloat)],
        context: &RunContext,
    ) -> Result<SolutionSeries<DoubleFloat>> {
        #[cfg(target_arch = "x86_64")]
        let vectors = std::arch::is_x86_feature_detected!("avx2")
            && std::arch::is_x86_feature_detected!("fma");
        #[cfg(not(target_arch = "x86_64"))]
        let vectors = false;
        recurrence_with(layout, matrix, order, values, vectors, context)
    }

    /// `vectors` only where the processor supports AVX2 and FMA.
    pub(super) fn recurrence_with(
        layout: &Layout<'_>,
        matrix: &[DoubleFloat],
        order: usize,
        values: &[(DoubleFloat, DoubleFloat)],
        vectors: bool,
        context: &RunContext,
    ) -> Result<SolutionSeries<DoubleFloat>> {
        let n = layout.dimension;
        let size = values.len();
        let mut arrays = Arrays {
            order,
            matrix_hi: matrix.iter().map(|value| parts(*value).0).collect(),
            matrix_lo: matrix.iter().map(|value| parts(*value).1).collect(),
            solution: std::array::from_fn(|_| vec![0.0; size * (order + 1)]),
        };
        for (component, (real, imaginary)) in values.iter().enumerate() {
            arrays.set(component, 0, *real, *imaginary);
        }
        for k in 0..order {
            context.cancellation.check()?;
            let divisor = DoubleFloat::from((k + 1) as f64);
            for e in 0..layout.count {
                for row in 0..n {
                    let target = e * n + row;
                    if !layout.active[target] {
                        continue;
                    }
                    // Sums over the real and over the imaginary couplings.
                    let mut sums = [[Lanes::ZERO; 2]; 2];
                    for index in layout.rows[row].clone() {
                        let coupling = &layout.couplings[index];
                        if coupling.order > e {
                            break;
                        }
                        let source = (e - coupling.order) * n + coupling.column;
                        if !layout.active[source] {
                            continue;
                        }
                        let start = index * order;
                        let a_hi = &arrays.matrix_hi[start..=start + k];
                        let a_lo = &arrays.matrix_lo[start..=start + k];
                        let y = arrays.source(source, k);
                        let sum = &mut sums[usize::from(coupling.imaginary)];
                        #[cfg(target_arch = "x86_64")]
                        if vectors {
                            // SAFETY: the processor supports AVX2 and FMA, as
                            // the caller has detected.
                            unsafe { dot_avx2(a_hi, a_lo, y, sum) };
                            continue;
                        }
                        dot_with::<STATIC_FMA>(a_hi, a_lo, y, sum);
                    }
                    let real = sums[0][0].total() - sums[1][1].total();
                    let imaginary = sums[0][1].total() + sums[1][0].total();
                    arrays.set(target, k + 1, real / divisor, imaginary / divisor);
                }
            }
        }
        let collect = |hi: usize, lo: usize| {
            (0..size)
                .map(|component| {
                    let start = component * (order + 1);
                    (0..=order)
                        .rev()
                        .map(|index| {
                            DoubleFloat::from_compensated_sum(
                                arrays.solution[hi][start + index],
                                arrays.solution[lo][start + index],
                            )
                        })
                        .collect()
                })
                .collect()
        };
        Ok(SolutionSeries {
            real: collect(0, 1),
            imaginary: collect(2, 3),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const Q: Precision = Precision { bits: 400 };

    struct Random(u64);

    impl Random {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }
        /// In `(-1, 1)`, times a power of two.
        fn number(&mut self, exponent: i32) -> DoubleFloat {
            let mut part = || (self.next() >> 11) as f64 / (1_u64 << 53) as f64 - 0.5;
            let (hi, lo) = (2.0 * part(), part() * f64::EPSILON / 4.0);
            let scale = power_of_two(exponent);
            DoubleFloat::from_compensated_sum(hi * scale, lo * scale)
        }
    }

    fn exact(value: &DoubleFloat) -> Float {
        Float::with_val(Q.bits, Float::from(*value).as_raw())
    }

    fn difference(value: &DoubleFloat, reference: &Float) -> f64 {
        RealArithmetic::sub(Q, &exact(value), reference)
            .to_f64()
            .abs()
    }

    #[test]
    fn double_double_series_operations_match_multiprecision() {
        let mut random = Random(0x9E37_79B9_7F4A_7C15);
        let unit = 2.0_f64.powi(-100);
        for case in 0..200 {
            let length = 1 + (random.next() % 60) as usize;
            let degree = (random.next() % 30) as usize;
            let decay = -((random.next() % 4) as i32);
            let series = (0..length)
                .map(|k| random.number(decay * k as i32))
                .collect::<Vec<_>>();
            let polynomial = (0..=degree)
                .map(|k| random.number(decay * k as i32))
                .collect::<Vec<_>>();
            let of = |numbers: &[DoubleFloat]| numbers.iter().map(exact).collect::<Vec<_>>();
            let product = DoubleDouble.polynomial_product(&polynomial, &series);
            let reference = Q.polynomial_product(&of(&polynomial), &of(&series));
            for (k, (value, reference)) in product.iter().zip(&reference).enumerate() {
                let sum = (0..=k.min(degree))
                    .map(|j| {
                        RealLike::to_f64(&polynomial[j]).abs()
                            * RealLike::to_f64(&series[k - j]).abs()
                    })
                    .sum::<f64>();
                assert!(difference(value, reference) <= unit * sum, "{case} {k}");
            }
            // A divisor 1 + ... with coefficients that fall like 4^-k.
            let mut divisor = vec![DoubleFloat::from(1.0)];
            divisor.extend((1..=degree).map(|k| random.number(-2 * k as i32)));
            let (mut quotient, mut reference) = (series.clone(), of(&series));
            DoubleDouble.divide(&mut quotient, &divisor);
            Q.divide(&mut reference, &of(&divisor));
            let size = quotient
                .iter()
                .chain(&series)
                .map(|x| RealLike::to_f64(x).abs())
                .sum::<f64>();
            for (k, (value, reference)) in quotient.iter().zip(&reference).enumerate() {
                assert!(
                    difference(value, reference) <= 16.0 * unit * size,
                    "{case} {k}"
                );
            }
        }
    }

    #[test]
    fn double_double_recurrences_match_multiprecision() {
        let mut random = Random(0x1234_5678_9ABC_DEF1);
        let context = RunContext::default();
        for case in 0..40 {
            let dimension = 1 + (random.next() % 6) as usize;
            let count = 1 + (random.next() % 3) as usize;
            let order = 1 + (random.next() % 33) as usize;
            let mut rows = Vec::new();
            let mut couplings = Vec::new();
            let mut matrix = Vec::new();
            for _ in 0..dimension {
                let start = couplings.len();
                for coupling_order in 0..count {
                    for column in 0..dimension {
                        if !random.next().is_multiple_of(3) {
                            continue;
                        }
                        couplings.push(Coupling {
                            order: coupling_order,
                            column,
                            imaginary: random.next().is_multiple_of(2),
                            position: couplings.len(),
                        });
                        matrix.extend((0..order).map(|l| random.number(-(l as i32))));
                    }
                }
                rows.push(start..couplings.len());
            }
            let values = (0..dimension * count)
                .map(|_| (random.number(0), random.number(0)))
                .collect::<Vec<_>>();
            let active = vec![true; dimension * count];
            let layout = Layout {
                dimension,
                count,
                rows: &rows,
                couplings: &couplings,
                active: &active,
            };
            let reference = Q
                .recurrence(
                    &layout,
                    &matrix.iter().map(exact).collect::<Vec<_>>(),
                    order,
                    &values
                        .iter()
                        .map(|(x, y)| (exact(x), exact(y)))
                        .collect::<Vec<_>>(),
                    &context,
                )
                .unwrap();
            let check = |solution: &SolutionSeries<DoubleFloat>| {
                for (parts, references) in [
                    (&solution.real, &reference.real),
                    (&solution.imaginary, &reference.imaginary),
                ] {
                    for (series, references) in parts.iter().zip(references) {
                        assert_eq!(series.len(), order + 1);
                        for (value, reference) in series.iter().zip(references) {
                            assert!(difference(value, reference) < 1e-27, "{case}");
                        }
                    }
                }
            };
            check(
                &DoubleDouble
                    .recurrence(&layout, &matrix, order, &values, &context)
                    .unwrap(),
            );
            check(
                &double::recurrence_with(&layout, &matrix, order, &values, false, &context)
                    .unwrap(),
            );
        }
    }

    #[test]
    fn numbers_below_the_binary64_range_keep_a_modulus_and_a_sign() {
        let tiny = Float::parse("1e-400", Some(200)).unwrap();
        let negative = Float::parse("-1e-400", Some(200)).unwrap();
        for p in [Precision { bits: 100 }, Precision { bits: 400 }] {
            assert_eq!(RealArithmetic::magnitude(p, &tiny), f64::MIN_POSITIVE);
            assert_eq!(RealArithmetic::magnitude(p, &negative), f64::MIN_POSITIVE);
            assert_eq!(RealArithmetic::magnitude(p, &p.real(0)), 0.0);
            assert_eq!(RealArithmetic::magnitude(p, &p.real(-3)), 3.0);
            assert!(RealArithmetic::magnitude(p, &Float::with_val(100, f64::NAN)).is_nan());
            assert!(RealArithmetic::is_negative(p, &negative));
            assert!(!RealArithmetic::is_negative(p, &tiny));
        }
        let modulus = |x: f64| RealArithmetic::magnitude(DoubleDouble, &DoubleFloat::from(x));
        assert_eq!(modulus(5e-324), f64::MIN_POSITIVE);
        assert_eq!(modulus(0.0), 0.0);
        assert!(modulus(f64::NAN).is_nan());
    }

    /// Integers of any size and their quotients, rounded once each.
    #[test]
    fn scaled_numbers_cover_every_integer() {
        let mut random = Random(0xDEAD_BEEF_0BAD_CAFE);
        for bits in [1_usize, 53, 64, 105, 126, 127, 130, 300, 5000] {
            for _ in 0..20 {
                let mut value = Integer::from(1 + (random.next() >> 2) as i64);
                while (value.significant_bits() as usize) < bits {
                    value = &(&value << 61_u32) + &Integer::from((random.next() >> 3) as i64);
                }
                let surplus = (value.significant_bits() as usize).saturating_sub(bits);
                value = &value >> surplus;
                if random.next().is_multiple_of(2) {
                    value = -value;
                }
                let scaled = DoubleDouble.scaled(&value);
                let reference = Q.shifted(
                    &Rational::from(value.clone()).to_multi_prec_float(Q.bits),
                    -scaled.exponent,
                );
                let size = reference.to_f64().abs();
                assert!((0.25..=1.0).contains(&size), "{bits} {size}");
                assert!(difference(&scaled.value, &reference) <= 2.0_f64.powi(-105) * size);
                let other = Integer::from(3).pow(1 + random.next() % 400);
                let quotient = Rational::from((value, other));
                let scaled = DoubleDouble.scaled_rational(&quotient);
                let reference = Q.shifted(&quotient.to_multi_prec_float(Q.bits), -scaled.exponent);
                let size = reference.to_f64().abs();
                assert!(difference(&scaled.value, &reference) <= 2.0_f64.powi(-100) * size);
            }
        }
    }
}
