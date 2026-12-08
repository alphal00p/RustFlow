//! Allocation-free replicas of the fixed-precision complex operations.
//!
//! Every helper reproduces the corresponding [`Precision`] formula operation
//! by operation: the same branch selection, the same MPFR functions, the same
//! operand order and nearest rounding to the working precision. The results
//! are therefore identical, including signed zeros, infinities and range
//! limits. Only the destination storage differs: each MPFR result is written
//! into a preallocated scratch float rather than a fresh allocation.
//!
//! MPFR leaves the sign bit of a NaN result to the destination and to the
//! operation path (an in-place negation keeps it, a borrowed negation flips
//! it). Any nonfinite operand therefore takes the allocating formula itself,
//! whose result is moved into the register. A NaN produced from finite
//! operands (an overflowed `inf - inf`) is recomputed into a fresh float, as
//! the allocating formula would produce it.
//!
//! "Identical" covers every returned value (precision, sign of zero, NaN
//! sign), and hence every bound, error and decision derived from them. MPFR's
//! global sticky status flags are not part of the contract; RustFlow never
//! reads them.
use super::{ComplexFloat, Precision};
use rug::{
    Assign, Float as Mpfr,
    float::Round,
    ops::AssignRound,
};
use symbolica::domains::float::{Complex, Float};

/// Borrowed real and imaginary parts of a complex operand.
pub(crate) trait Parts {
    fn re(&self) -> &Mpfr;
    fn im(&self) -> &Mpfr;
    #[inline]
    fn finite(&self) -> bool {
        self.re().is_finite() && self.im().is_finite()
    }
    /// An owned copy, for the allocating fallback.
    fn owned(&self) -> ComplexFloat {
        Complex::new(
            Float::from_raw(copy(self.re())),
            Float::from_raw(copy(self.im())),
        )
    }
}

/// A clone that also keeps the sign bit of a NaN, which `mpfr_set` drops.
/// It stands in for moving the allocating result out of its temporary.
pub(super) fn copy(x: &Mpfr) -> Mpfr {
    let mut y = x.clone();
    if x.is_nan() {
        // SAFETY: both are initialized NaNs owned by Rug; only the sign
        // field of the destination changes, as MPFR_SET_SIGN would.
        unsafe { (*y.as_raw_mut()).sign = (*x.as_raw()).sign };
    }
    y
}

impl Parts for ComplexFloat {
    #[inline]
    fn re(&self) -> &Mpfr {
        self.re.as_raw()
    }
    #[inline]
    fn im(&self) -> &Mpfr {
        self.im.as_raw()
    }
}

/// A complex accumulator whose parts always have exactly the working precision.
pub(crate) struct Raw {
    re: Mpfr,
    im: Mpfr,
}

impl Parts for Raw {
    #[inline]
    fn re(&self) -> &Mpfr {
        &self.re
    }
    #[inline]
    fn im(&self) -> &Mpfr {
        &self.im
    }
}

impl Raw {
    /// Positive zero, as `Precision::zero`.
    pub(crate) fn zero(p: Precision) -> Self {
        Self {
            re: Mpfr::with_val(p.bits, 0),
            im: Mpfr::with_val(p.bits, 0),
        }
    }

    /// Reset to positive zero without reallocating.
    #[inline]
    pub(crate) fn set_zero(&mut self) {
        self.re.assign(0);
        self.im.assign(0);
    }

    /// Either part is a negative zero.
    #[inline]
    pub(crate) fn has_negative_zero(&self) -> bool {
        (self.re.is_zero() && self.re.is_sign_negative())
            || (self.im.is_zero() && self.im.is_sign_negative())
    }

    /// Both parts compare equal to zero (either sign), as `== p.zero()`.
    #[inline]
    pub(crate) fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }

    /// Copy a finite value of exactly the working precision, as a clone would.
    /// `false` (leaving `self` unchanged) for any other value.
    #[inline]
    pub(crate) fn load(&mut self, value: &ComplexFloat) -> bool {
        let bits = self.re.prec();
        let (re, im) = (value.re.as_raw(), value.im.as_raw());
        if re.prec() != bits || im.prec() != bits || !re.is_finite() || !im.is_finite() {
            return false;
        }
        self.re.assign(re);
        self.im.assign(im);
        true
    }

    pub(crate) fn to_complex(&self) -> ComplexFloat {
        self.owned()
    }

    pub(crate) fn into_complex(self) -> ComplexFloat {
        Complex::new(Float::from_raw(self.re), Float::from_raw(self.im))
    }

    /// Replace the value by an allocating result of the working precision.
    fn set(&mut self, value: ComplexFloat) {
        self.re = value.re.into_raw();
        self.im = value.im.into_raw();
    }
}

/// The conjugate of a borrowed operand, without copying its mantissas.
struct Conjugate<'a, T: Parts> {
    value: &'a T,
    im: rug::float::BorrowFloat<'a>,
}

impl<'a, T: Parts> Conjugate<'a, T> {
    fn new(value: &'a T) -> Self {
        Self {
            value,
            im: value.im().as_neg(),
        }
    }
}

impl<T: Parts> Parts for Conjugate<'_, T> {
    #[inline]
    fn re(&self) -> &Mpfr {
        self.value.re()
    }
    #[inline]
    fn im(&self) -> &Mpfr {
        &self.im
    }
}

macro_rules! primitive {
    ($name:ident, $op:tt) => {
        /// `dst = round_nearest(x op y)` at `dst`'s precision; `dst` must not
        /// alias an operand. A NaN is recomputed in a fresh float.
        #[inline]
        fn $name(dst: &mut Mpfr, x: &Mpfr, y: &Mpfr) {
            dst.assign_round(x $op y, Round::Nearest);
            if dst.is_nan() {
                *dst = Mpfr::with_val_round(dst.prec(), x $op y, Round::Nearest).0;
            }
        }
    };
}
primitive!(mul, *);
primitive!(add, +);
primitive!(sub, -);
primitive!(div, /);

/// Product registers for `p.mul`, with the two temporaries of its general branch.
struct Product {
    re: Mpfr,
    im: Mpfr,
    t0: Mpfr,
    t1: Mpfr,
}

impl Product {
    fn new(bits: u32) -> Self {
        Self {
            re: Mpfr::new(bits),
            im: Mpfr::new(bits),
            t0: Mpfr::new(bits),
            t1: Mpfr::new(bits),
        }
    }

    /// Exactly `Precision::mul(a, b)`.
    #[inline]
    fn set(&mut self, a: &impl Parts, b: &impl Parts) {
        let finite = a.finite() && b.finite();
        if b.im().is_zero() && finite {
            mul(&mut self.re, a.re(), b.re());
            mul(&mut self.im, a.im(), b.re());
        } else if a.im().is_zero() && finite {
            mul(&mut self.re, a.re(), b.re());
            mul(&mut self.im, a.re(), b.im());
        } else {
            mul(&mut self.t0, a.re(), b.re());
            mul(&mut self.t1, a.im(), b.im());
            sub(&mut self.re, &self.t0, &self.t1);
            mul(&mut self.t0, a.re(), b.im());
            mul(&mut self.t1, a.im(), b.re());
            add(&mut self.im, &self.t0, &self.t1);
        }
    }
}

/// Reusable registers for the working-precision complex formulas.
pub(crate) struct Kernel {
    bits: u32,
    product: Product,
    denominator: Product,
    sum: Mpfr,
}

impl Kernel {
    pub(crate) fn new(p: Precision) -> Self {
        Self {
            bits: p.bits,
            product: Product::new(p.bits),
            denominator: Product::new(p.bits),
            sum: Mpfr::new(p.bits),
        }
    }

    #[inline]
    fn debug_check(&self, acc: &Raw) {
        debug_assert!(acc.re.prec() == self.bits && acc.im.prec() == self.bits);
    }

    fn p(&self) -> Precision {
        Precision { bits: self.bits }
    }

    /// Any nonfinite input takes the allocating formula.
    #[inline]
    fn finite(acc: &Raw, a: &impl Parts, b: &impl Parts) -> bool {
        acc.finite() && a.finite() && b.finite()
    }

    /// `acc = p.add(&acc, &p.mul(a, b))`.
    #[inline]
    pub(crate) fn mul_add(&mut self, acc: &mut Raw, a: &impl Parts, b: &impl Parts) {
        self.debug_check(acc);
        if !Self::finite(acc, a, b) {
            let p = self.p();
            acc.set(p.add(&acc.owned(), &p.mul(&a.owned(), &b.owned())));
            return;
        }
        self.product.set(a, b);
        add(&mut self.sum, &acc.re, &self.product.re);
        std::mem::swap(&mut acc.re, &mut self.sum);
        add(&mut self.sum, &acc.im, &self.product.im);
        std::mem::swap(&mut acc.im, &mut self.sum);
    }

    /// `acc = p.sub(&acc, &p.mul(a, b))`.
    #[inline]
    pub(crate) fn mul_sub(&mut self, acc: &mut Raw, a: &impl Parts, b: &impl Parts) {
        self.debug_check(acc);
        if !Self::finite(acc, a, b) {
            let p = self.p();
            acc.set(p.sub(&acc.owned(), &p.mul(&a.owned(), &b.owned())));
            return;
        }
        self.product.set(a, b);
        sub(&mut self.sum, &acc.re, &self.product.re);
        std::mem::swap(&mut acc.re, &mut self.sum);
        sub(&mut self.sum, &acc.im, &self.product.im);
        std::mem::swap(&mut acc.im, &mut self.sum);
    }

    /// One Horner step, `acc = p.add(&p.mul(&acc, x), addend)`.
    #[inline]
    pub(crate) fn horner(&mut self, acc: &mut Raw, x: &impl Parts, addend: &impl Parts) {
        self.debug_check(acc);
        if !Self::finite(acc, x, addend) {
            let p = self.p();
            acc.set(p.add(&p.mul(&acc.owned(), &x.owned()), &addend.owned()));
            return;
        }
        self.product.set(acc, x);
        add(&mut self.sum, &self.product.re, addend.re());
        std::mem::swap(&mut acc.re, &mut self.sum);
        add(&mut self.sum, &self.product.im, addend.im());
        std::mem::swap(&mut acc.im, &mut self.sum);
    }

    /// `out = p.div(a, b)`, including the conjugate formula.
    #[inline]
    pub(crate) fn div(&mut self, out: &mut Raw, a: &impl Parts, b: &impl Parts) {
        self.debug_check(out);
        if !a.finite() || !b.finite() {
            out.set(self.p().div(&a.owned(), &b.owned()));
            return;
        }
        if b.im().is_zero() && !b.re().is_zero() {
            div(&mut out.re, a.re(), b.re());
            div(&mut out.im, a.im(), b.re());
            return;
        }
        let conjugate = Conjugate::new(b);
        self.product.set(a, &conjugate);
        self.denominator.set(b, &conjugate);
        div(&mut out.re, &self.product.re, &self.denominator.re);
        div(&mut out.im, &self.product.im, &self.denominator.re);
    }

    /// `out = p.scale(a, k, 1)` when that is decided by the direct integer
    /// product, and `false` when the caller must use `Precision::scale`.
    #[inline]
    pub(crate) fn scale_integer(&mut self, out: &mut Raw, a: &impl Parts, k: i64) -> bool {
        self.debug_check(out);
        if !a.finite() || !integer_is_exact(self.bits, k) {
            return false;
        }
        mul_integer(&mut out.re, a.re(), k);
        mul_integer(&mut out.im, a.im(), k);
        // `scale(a, 1, 1)` divides by one directly. A larger factor first
        // multiplies; its division by one is the identity only when finite.
        k == 1 || out.finite()
    }
}

/// `x * k` for an exactly representable nonzero integer, as a working
/// precision product with `Float::with_val(bits, k)`. MPFR rounds both
/// correctly, so the integer form only skips that operand's mantissa.
#[inline]
fn mul_integer(dst: &mut Mpfr, x: &Mpfr, k: i64) {
    dst.assign_round(x * k, Round::Nearest);
}

/// `Float::with_val(bits, k)` is exactly `k`: its significand fits and the
/// current exponent range contains it. Zero is excluded deliberately.
#[inline]
pub(crate) fn integer_is_exact(bits: u32, k: i64) -> bool {
    let magnitude = k.unsigned_abs();
    magnitude != 0
        && u64::BITS - magnitude.leading_zeros() <= bits.min(64)
        && rug::float::exp_min() <= 1
        && rug::float::exp_max() >= 64
}

/// `p.scale(a, n, d)` for finite `a` in the two integer forms used by the
/// Taylor recurrence and residual derivative, or `None` for the general path.
pub(crate) fn scale(p: Precision, a: &ComplexFloat, n: i64, d: i64) -> Option<ComplexFloat> {
    if !p.finite(a) {
        return None;
    }
    let part = |x: &Float, k: i64, divide: bool| {
        let raw = if divide {
            Mpfr::with_val_round(p.bits, x.as_raw() / k, Round::Nearest).0
        } else {
            Mpfr::with_val_round(p.bits, x.as_raw() * k, Round::Nearest).0
        };
        Float::from_raw(raw)
    };
    if n == 1 && integer_is_exact(p.bits, d) {
        // `div(a, i(d))` takes its real-denominator branch.
        return Some(Complex::new(part(&a.re, d, true), part(&a.im, d, true)));
    }
    if d == 1 && integer_is_exact(p.bits, n) {
        // `mul(a, i(n))` takes its real-factor branch. Dividing a finite
        // product by one is exact; a nonfinite product keeps `div`.
        let product = Complex::new(part(&a.re, n, false), part(&a.im, n, false));
        return Some(if p.finite(&product) {
            product
        } else {
            p.div(&product, &p.i(1))
        });
    }
    None
}
