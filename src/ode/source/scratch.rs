//! Register replicas of the directed complex ball products and sums.
//!
//! `multiply_coefficient` followed by a ball sum or difference allocates about
//! fifty MPFR temporaries: endpoint pairs, directed products and midpoint sums.
//! This kernel performs the same MPFR operations in the same precision and
//! rounding directions, and stores the same packed midpoint and radius, but
//! keeps every intermediate in reusable registers. The stored balls are
//! therefore identical to the allocating functions (MPFR sticky status flags
//! are outside this contract; RustFlow never reads them).
//!
//! The kernel covers only its common case: every operand ball has its center
//! and radius at one precision, each real product takes the point-multiplier
//! branch of `multiply_by_point`, each midpoint sum is finite, and the exponent
//! range admits the in-place halving. In every other case, including a panic
//! the allocating code would raise, a method returns `false` before writing
//! its destination, and the caller evaluates the original functions.
use super::*;
use rug::{Float as Mpfr, float::Round, ops::AssignRound};

/// Center and radius of a ball held in registers or borrowed from storage.
pub(in crate::ode) trait Parts {
    fn center(&self) -> &Mpfr;
    fn radius(&self) -> &Mpfr;
}

impl Parts for RealBall {
    #[inline]
    fn center(&self) -> &Mpfr {
        self.center.as_raw()
    }
    #[inline]
    fn radius(&self) -> &Mpfr {
        self.radius.as_raw()
    }
}

pub(in crate::ode) struct Packed {
    pub(in crate::ode) center: Mpfr,
    pub(in crate::ode) radius: Mpfr,
}

impl Parts for Packed {
    #[inline]
    fn center(&self) -> &Mpfr {
        &self.center
    }
    #[inline]
    fn radius(&self) -> &Mpfr {
        &self.radius
    }
}

impl Packed {
    pub(in crate::ode) fn new(bits: u32) -> Self {
        Self {
            center: Mpfr::new(bits),
            radius: Mpfr::new(bits),
        }
    }
}

/// Endpoint and packing registers shared by every ball operation.
pub(in crate::ode) struct Registers {
    bits: u32,
    left_lower: Mpfr,
    left_upper: Mpfr,
    right_lower: Mpfr,
    right_upper: Mpfr,
    lower: Mpfr,
    upper: Mpfr,
    left_radius: Mpfr,
    right_radius: Mpfr,
}

macro_rules! directed {
    ($name:ident, $op:tt) => {
        /// `dst = round(x op y, direction)` at `dst`'s precision. The fast
        /// path never produces NaN; a NaN is still recomputed freshly.
        #[inline]
        fn $name(dst: &mut Mpfr, x: &Mpfr, y: &Mpfr, round: Round) {
            dst.assign_round(x $op y, round);
            if dst.is_nan() {
                *dst = Mpfr::with_val_round(dst.prec(), x $op y, round).0;
            }
        }
    };
}
directed!(add, +);
directed!(sub, -);
directed!(mul, *);

impl Registers {
    pub(in crate::ode) fn new(bits: u32) -> Self {
        let f = || Mpfr::new(bits);
        Self {
            bits,
            left_lower: f(),
            left_upper: f(),
            right_lower: f(),
            right_upper: f(),
            lower: f(),
            upper: f(),
            left_radius: f(),
            right_radius: f(),
        }
    }

    /// `RealBall::lower_bound` and `upper_bound` at the uniform precision.
    #[inline]
    pub(in crate::ode) fn bounds(lower: &mut Mpfr, upper: &mut Mpfr, ball: &impl Parts) {
        sub(lower, ball.center(), ball.radius(), Round::Down);
        add(upper, ball.center(), ball.radius(), Round::Up);
    }

    /// `ball::from_bounds` / `from_outward_bounds` of `self.lower`,
    /// `self.upper`, for finite midpoint sums with an in-range halving.
    #[inline]
    fn pack(&mut self, out: &mut Packed) -> bool {
        // `from_bounds` asserts this order; let the caller's original raise it.
        if !(self.lower <= self.upper) {
            return false;
        }
        add(&mut out.center, &self.lower, &self.upper, Round::Nearest);
        if !out.center.is_finite() || rug::float::exp_min() > 2 || rug::float::exp_max() < 2 {
            return false;
        }
        // The owned sum is halved in place with MPFR's nearest rounding.
        out.center >>= 1i32;
        // Both radius forms round the same difference upward at `bits`.
        sub(&mut self.left_radius, &out.center, &self.lower, Round::Up);
        sub(&mut self.right_radius, &self.upper, &out.center, Round::Up);
        if self.left_radius >= self.right_radius {
            std::mem::swap(&mut out.radius, &mut self.left_radius);
        } else {
            std::mem::swap(&mut out.radius, &mut self.right_radius);
        }
        true
    }

    /// `ball::from_bounds(lo.mul_round(lo_arg, bits, Down),
    /// hi.mul_round(hi_arg, bits, Up))` at the uniform precision `bits`.
    /// Returns `false` (with `out` unspecified) exactly when the packing
    /// falls outside the register fast path.
    #[inline]
    pub(in crate::ode) fn directed_product(
        &mut self,
        out: &mut Packed,
        (lo, lo_arg): (&Mpfr, &Mpfr),
        (hi, hi_arg): (&Mpfr, &Mpfr),
    ) -> bool {
        mul(&mut self.lower, lo, lo_arg, Round::Down);
        mul(&mut self.upper, hi, hi_arg, Round::Up);
        self.pack(out)
    }

    /// `RealBall::from_bounds(center.sub_round(radius, bits, Down),
    /// center.add_round(radius, bits, Up))` for any input precisions.
    /// Returns `false` (with `out` unspecified) exactly when the packing
    /// falls outside the register fast path.
    #[inline]
    pub(in crate::ode) fn centered(
        &mut self,
        out: &mut Packed,
        center: &Mpfr,
        radius: &Mpfr,
    ) -> bool {
        sub(&mut self.lower, center, radius, Round::Down);
        add(&mut self.upper, center, radius, Round::Up);
        self.pack(out)
    }

    /// The uniform precision of every register.
    #[inline]
    pub(in crate::ode) fn bits(&self) -> u32 {
        self.bits
    }

    /// `multiply_by_point(interval, point)` in its point-multiplier branch.
    #[inline]
    fn multiply_by_point(&mut self, out: &mut Packed, interval: &RealBall, point: &RealBall) -> bool {
        let point_center = point.center.as_raw();
        if !point.radius.is_zero()
            || point_center.is_zero()
            || !point_center.is_finite()
            || !interval.center.is_finite()
            || !interval.radius.is_finite()
        {
            return false;
        }
        Self::bounds(&mut self.left_lower, &mut self.left_upper, interval);
        let (lower, upper) = if point_center.is_sign_negative() {
            (&self.left_upper, &self.left_lower)
        } else {
            (&self.left_lower, &self.left_upper)
        };
        mul(&mut self.lower, lower, point_center, Round::Down);
        mul(&mut self.upper, upper, point_center, Round::Up);
        self.pack(out)
    }

    /// `ball::add` (or `ball::sub`) of two uniform-precision balls.
    #[inline]
    pub(in crate::ode) fn combine(
        &mut self,
        out: &mut Packed,
        left: &impl Parts,
        right: &impl Parts,
        subtract: bool,
    ) -> bool {
        Self::bounds(&mut self.left_lower, &mut self.left_upper, left);
        Self::bounds(&mut self.right_lower, &mut self.right_upper, right);
        if subtract {
            sub(&mut self.lower, &self.left_lower, &self.right_upper, Round::Down);
            sub(&mut self.upper, &self.left_upper, &self.right_lower, Round::Up);
        } else {
            add(&mut self.lower, &self.left_lower, &self.right_lower, Round::Down);
            add(&mut self.upper, &self.left_upper, &self.right_upper, Round::Up);
        }
        self.pack(out)
    }
}

/// Reusable registers for complex point products followed by a ball sum.
pub(in crate::ode) struct BallKernel {
    registers: Registers,
    products: [Packed; 4],
    product: [Packed; 2],
    /// Result registers, exchanged with the destination's floats on commit.
    out: Option<[Packed; 2]>,
}

fn uniform(ball: &RealBall, bits: u32) -> bool {
    ball.center.prec() == bits && ball.radius.prec() == bits
}

fn uniform_complex(ball: &ComplexBall, bits: u32) -> bool {
    uniform(&ball.re, bits) && uniform(&ball.im, bits)
}

/// Exchange a register with stored ball storage; neither side allocates.
fn exchange(slot: &mut RealBall, register: Packed) -> Packed {
    let center = std::mem::replace(&mut slot.center, Float::from_raw(register.center));
    let radius = std::mem::replace(&mut slot.radius, Float::from_raw(register.radius));
    Packed {
        center: center.into_raw(),
        radius: radius.into_raw(),
    }
}

impl BallKernel {
    pub(in crate::ode) fn new(bits: u32) -> Self {
        Self {
            registers: Registers::new(bits),
            products: std::array::from_fn(|_| Packed::new(bits)),
            product: std::array::from_fn(|_| Packed::new(bits)),
            out: Some(std::array::from_fn(|_| Packed::new(bits))),
        }
    }

    /// `multiply_coefficient(left, right)` into `self.product`, outside its
    /// real-axis field branch.
    fn multiply(&mut self, left: &ComplexBall, right: &ComplexBall) -> bool {
        let bits = self.registers.bits;
        if (left.im.is_exact_zero() && right.im.is_exact_zero())
            || !uniform_complex(left, bits)
            || !uniform_complex(right, bits)
        {
            return false;
        }
        let [a, b, c, d] = &mut self.products;
        let r = &mut self.registers;
        if !(r.multiply_by_point(a, &left.re, &right.re)
            && r.multiply_by_point(b, &left.im, &right.im)
            && r.multiply_by_point(c, &left.re, &right.im)
            && r.multiply_by_point(d, &left.im, &right.re))
        {
            return false;
        }
        let [real, imaginary] = &mut self.product;
        r.combine(real, a, b, true) && r.combine(imaginary, c, d, false)
    }

    /// Combine the product with `slot` and store the result in `slot`.
    fn finish(&mut self, slot: &mut ComplexBall, product_first: bool, subtract: bool) -> bool {
        let bits = self.registers.bits;
        let Some(mut out) = self.out.take() else {
            return false;
        };
        // Registers exchanged with stored balls may carry another precision.
        for register in out.iter_mut().flat_map(|p| [&mut p.center, &mut p.radius]) {
            if register.prec() != bits {
                register.set_prec(bits);
            }
        }
        let [re, im] = &mut out;
        let [real, imaginary] = &self.product;
        let r = &mut self.registers;
        let done = if product_first {
            r.combine(re, real, &slot.re, subtract) && r.combine(im, imaginary, &slot.im, subtract)
        } else {
            r.combine(re, &slot.re, real, subtract) && r.combine(im, &slot.im, imaginary, subtract)
        };
        if done {
            let [re, im] = out;
            out = [exchange(&mut slot.re, re), exchange(&mut slot.im, im)];
        }
        self.out = Some(out);
        done
    }

    /// `slot = ball::add_complex(&multiply_coefficient(left, right), slot)`.
    pub(in crate::ode) fn add_product_to(
        &mut self,
        slot: &mut ComplexBall,
        left: &ComplexBall,
        right: &ComplexBall,
    ) -> bool {
        uniform_complex(slot, self.registers.bits)
            && self.multiply(left, right)
            && self.finish(slot, true, false)
    }

    /// `slot = ball::add_complex(slot, &product)` or the componentwise
    /// `ball::sub(slot, product)`, with `product = multiply_coefficient(a, b)`.
    pub(in crate::ode) fn accumulate(
        &mut self,
        slot: &mut ComplexBall,
        a: &ComplexBall,
        b: &ComplexBall,
        subtract: bool,
    ) -> bool {
        uniform_complex(slot, self.registers.bits)
            && self.multiply(a, b)
            && self.finish(slot, false, subtract)
    }
}

thread_local! {
    static KERNEL: std::cell::RefCell<Option<BallKernel>> = const { std::cell::RefCell::new(None) };
}

/// Run `f` with this thread's kernel for `bits`, creating it on first use.
/// A nested call receives a temporary kernel rather than a shared one.
pub(in crate::ode) fn with_kernel<T>(bits: u32, f: impl FnOnce(&mut BallKernel) -> T) -> T {
    let reused = KERNEL.with(|cell| {
        let mut slot = cell.try_borrow_mut().ok()?;
        Some(slot.take().filter(|kernel| kernel.registers.bits == bits))
    });
    let Some(kernel) = reused else {
        return f(&mut BallKernel::new(bits));
    };
    let mut kernel = kernel.unwrap_or_else(|| BallKernel::new(bits));
    let result = f(&mut kernel);
    KERNEL.with(|cell| {
        if let Ok(mut slot) = cell.try_borrow_mut() {
            *slot = Some(kernel);
        }
    });
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    fn same(actual: &RealBall, expected: &RealBall) -> bool {
        [(&actual.center, &expected.center), (&actual.radius, &expected.radius)]
            .into_iter()
            .all(|(a, b)| {
                a.prec() == b.prec()
                    && a.as_raw().is_nan() == b.as_raw().is_nan()
                    && a.as_raw().is_sign_negative() == b.as_raw().is_sign_negative()
                    && (a.as_raw().is_nan() || a.as_raw() == b.as_raw())
            })
    }

    fn same_complex(actual: &ComplexBall, expected: &ComplexBall) -> bool {
        same(&actual.re, &expected.re) && same(&actual.im, &expected.im)
    }

    fn reals(bits: u32) -> Vec<RealBall> {
        let p = Precision { bits };
        let interval = |c: i64, d: i64, r: i64| {
            RealBall::from_rational_ball(&Rational::from((c, d)), &Rational::from((r, 1000 * d)), bits)
        };
        let point = |value: f64| RealBall::exact(Float::with_val(bits, value));
        let huge = RealBall::exact(Float::from_raw(
            rug::Float::with_val(bits, 3) << (rug::float::exp_max() - 3),
        ));
        let tiny = RealBall::exact(Float::from_raw(
            rug::Float::with_val(bits, 1) << (rug::float::exp_min() + 1),
        ));
        let mut wide = point(1.5);
        wide.radius = Float::with_val(bits + 7, 0.25);
        // An invalid negative radius inverts the endpoints, so the reference
        // point product's `from_bounds` assertion panics.
        let mut inverted = point(1.0);
        inverted.radius = Float::with_val(bits, -0.5);
        vec![
            point(0.0),
            point(-0.0),
            point(1.0),
            point(-3.25),
            interval(1, 3, 1),
            interval(-22, 7, 5),
            interval(0, 1, 3),
            dyadic_ball(p, &p.rational(&Rational::from((-5, 9)))).re,
            huge,
            tiny,
            wide,
            inverted,
            point(f64::INFINITY),
            RealBall::exact(Float::with_val(bits, f64::NAN)),
        ]
    }

    #[test]
    fn register_products_and_sums_match_the_allocating_balls() {
        for bits in [2, 53, 201, 933] {
            let reals = reals(bits);
            let complex = reals
                .iter()
                .enumerate()
                .flat_map(|(i, re)| {
                    reals.iter().skip(i % 4).step_by(4).map(move |im| ComplexBall::new(re.clone(), im.clone()))
                })
                .collect::<Vec<_>>();
            let mut kernel = BallKernel::new(bits);
            let mut fast = 0;
            let mut add_product_panics = 0;
            let mut accumulate_add_panics = 0;
            let mut accumulate_sub_panics = 0;
            for left in &complex {
                for right in &complex {
                    for slot in complex.iter().step_by(5) {
                        match std::panic::catch_unwind(|| {
                            ball::add_complex(&polynomials::multiply_coefficient(left, right), slot)
                        }) {
                            Ok(expected) => {
                                let mut actual = slot.clone();
                                if kernel.add_product_to(&mut actual, left, right) {
                                    fast += 1;
                                    assert!(
                                        same_complex(&actual, &expected),
                                        "{left:?} {right:?} {slot:?}"
                                    );
                                } else {
                                    assert!(same_complex(&actual, slot));
                                }
                            }
                            Err(_) => {
                                // The reference panics: the kernel must
                                // decline and leave the destination intact.
                                let mut actual = slot.clone();
                                assert!(!kernel.add_product_to(&mut actual, left, right));
                                assert!(same_complex(&actual, slot));
                                add_product_panics += 1;
                            }
                        }
                        for subtract in [false, true] {
                            match std::panic::catch_unwind(|| {
                                let product = polynomials::multiply_coefficient(left, right);
                                if subtract {
                                    ComplexBall::new(
                                        ball::sub(&slot.re, &product.re),
                                        ball::sub(&slot.im, &product.im),
                                    )
                                } else {
                                    ball::add_complex(slot, &product)
                                }
                            }) {
                                Ok(expected) => {
                                    let mut actual = slot.clone();
                                    if kernel.accumulate(&mut actual, left, right, subtract) {
                                        fast += 1;
                                        assert!(same_complex(&actual, &expected));
                                    } else {
                                        assert!(same_complex(&actual, slot));
                                    }
                                }
                                Err(_) => {
                                    // The reference panics: the kernel must
                                    // decline and leave the destination intact.
                                    let mut actual = slot.clone();
                                    assert!(!kernel.accumulate(&mut actual, left, right, subtract));
                                    assert!(same_complex(&actual, slot));
                                    if subtract {
                                        accumulate_sub_panics += 1;
                                    } else {
                                        accumulate_add_panics += 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            assert!(fast > 1000, "{bits}: {fast}");
            assert!(
                add_product_panics > 0,
                "{bits}: no add_product_to reference panic was exercised"
            );
            assert!(
                accumulate_add_panics > 0,
                "{bits}: no accumulate(false) reference panic was exercised"
            );
            assert!(
                accumulate_sub_panics > 0,
                "{bits}: no accumulate(true) reference panic was exercised"
            );
        }
    }

    #[test]
    fn shifted_sources_match_the_field_translation() {
        for bits in [53, 201, 933] {
            let p = Precision { bits };
            let ring = FloatField::from_rep(dyadic_ball(p, &p.zero()));
            let variable = Arc::new(PolyVariable::Temporary(0));
            let gaussian = |a: i64, b: i64, c: i64| {
                exact_ball(&Gaussian::new(Rational::from((a, c)), Rational::from((b, c))), p)
            };
            let polynomial = BallPolynomial::from_coefficients(
                &ring,
                vec![gaussian(1, 0, 3), gaussian(-2, 5, 7), gaussian(0, 0, 1), gaussian(9, -1, 11)],
                variable.clone(),
            );
            for center in [p.complex(2, -3), p.parse("0.375", "-1.5").unwrap(), p.i(-5)] {
                let center = dyadic_ball(p, &center);
                let expected = polynomial.shift_var(&center);
                let actual = polynomials::shift_complex_source(polynomial.clone(), &center, &variable);
                assert_eq!(actual.coefficients().len(), expected.coefficients().len());
                for (actual, expected) in actual.coefficients().iter().zip(expected.coefficients()) {
                    assert!(same_complex(actual, expected));
                }
            }
        }
    }
}
