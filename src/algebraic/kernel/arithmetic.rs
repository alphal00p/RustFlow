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
    fn magnitude(self, a: &Self::Number) -> f64;
    /// An upper bound of the modulus within a few rounding units, cheaper
    /// than [`Arithmetic::magnitude`] where it is only a scale.
    fn magnitude_bound(self, a: &Self::Number) -> f64 {
        self.magnitude(a)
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
    /// Relative rounding unit of one operation.
    fn epsilon(self) -> f64 {
        2.0_f64.powi(1 - self.bits() as i32)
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
        self.norm(a).to_f64()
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
        a.re.to_f64().hypot(a.im.to_f64())
    }
    fn magnitude_bound(self, a: &DoubleComplex) -> f64 {
        a.re.to_f64().abs() + a.im.to_f64().abs()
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
    fn epsilon(self) -> f64 {
        // The dot products accumulate their low parts in binary64, which
        // costs a few of the 106 bits on long sums.
        2.0_f64.powi(-100)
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
