//! Native Horner evaluation with precomputed bounds for the fixed argument.
//!
//! The directed Horner loops allocate about a dozen MPFR temporaries per real
//! step and fifty per complex step (endpoint pairs, directed products and
//! midpoint packings). When every ball has its center and radius at one
//! precision, [`HornerRegisters`] performs the same MPFR operations in the same
//! precision and rounding directions in reusable registers, so it returns the
//! identical ball. Every other case, including the panics of the allocating
//! code, falls back to the allocating loop from the start.
use super::{BallPolynomial, RealPolynomial};
use crate::ComplexFloat as C;
use crate::numeric::fixed::{Complex, Real};
use crate::numeric::fixed_ball::{self, Ball, Mag};
use crate::ode::source::ball;
use crate::ode::source::scratch::{Packed, Registers};
use rug::{Assign, Float as Mpfr};
use std::cell::RefCell;
use std::sync::Arc;
use symbolica::domains::float::{
    ComplexBall, Float, FloatLike, RealBall,
    RoundingDirection::{Down, Up},
    SingleFloat,
};

struct Bounds {
    lower: Float,
    upper: Float,
}

impl Bounds {
    fn new(ball: &RealBall) -> Self {
        Self {
            lower: ball.lower_bound(),
            upper: ball.upper_bound(),
        }
    }

    fn finite(&self) -> bool {
        self.lower.is_finite() && self.upper.is_finite()
    }

    fn zero(&self) -> bool {
        self.lower.is_zero() && self.upper.is_zero()
    }
}

enum Sign {
    Positive,
    Negative,
    Zero,
}

/// The accumulator and step endpoints whose products are the lower and upper
/// bounds of a fixed-sign product, shared by the allocating and register loops.
fn corners<'a, T>(
    sign: &Sign,
    zero: bool,
    negative: impl Fn(&T) -> bool,
    (a, b): (&'a T, &'a T),
    (c, d): (&'a T, &'a T),
) -> ((&'a T, &'a T), (&'a T, &'a T)) {
    // For a fixed-sign step, multiplication is monotone in the
    // accumulator. At each selected accumulator endpoint, its sign
    // determines which step endpoint gives the extremal product.
    // If all products are zero, keep the first corner and its zero sign.
    if zero {
        return ((a, c), (a, c));
    }
    match sign {
        Sign::Zero => ((a, c), (a, c)),
        Sign::Positive => (
            (a, if negative(a) { d } else { c }),
            (b, if negative(b) { c } else { d }),
        ),
        Sign::Negative => (
            (b, if negative(b) { d } else { c }),
            (a, if negative(a) { c } else { d }),
        ),
    }
}

struct Multiplier<'a> {
    argument: &'a RealBall,
    bounds: Bounds,
    sign: Sign,
}

impl<'a> Multiplier<'a> {
    fn new(argument: &'a RealBall) -> Option<Self> {
        let bounds = Bounds::new(argument);
        if !bounds.finite() {
            return None;
        }
        let sign = if bounds.zero() {
            Sign::Zero
        } else if !bounds.lower.is_zero() && !bounds.lower.is_sign_negative() {
            Sign::Positive
        } else if !bounds.upper.is_zero() && bounds.upper.is_sign_negative() {
            Sign::Negative
        } else {
            return None;
        };
        Some(Self {
            argument,
            bounds,
            sign,
        })
    }

    fn multiply(&self, value: &RealBall, value_bounds: &Bounds) -> RealBall {
        if !value_bounds.finite() || value_bounds.lower.is_zero() != value_bounds.upper.is_zero() {
            return value * self.argument;
        }
        let ((lo, lo_arg), (hi, hi_arg)) = corners(
            &self.sign,
            value_bounds.zero(),
            Float::is_sign_negative,
            (&value_bounds.lower, &value_bounds.upper),
            (&self.bounds.lower, &self.bounds.upper),
        );
        let bits = value.get_precision().min(self.argument.get_precision());
        ball::from_bounds(
            lo.mul_round(lo_arg, bits, Down),
            hi.mul_round(hi_arg, bits, Up),
        )
    }

    /// [`Self::multiply`] of a register ball with endpoints `lower`, `upper`
    /// into `out`, at the registers' precision, which the caller has checked
    /// is the uniform precision of the accumulator and the argument. `false`
    /// where `multiply` would leave its directed fixed-sign branch.
    fn multiply_registers(
        &self,
        registers: &mut Registers,
        out: &mut Packed,
        lower: &Mpfr,
        upper: &Mpfr,
    ) -> bool {
        if !lower.is_finite() || !upper.is_finite() || lower.is_zero() != upper.is_zero() {
            return false;
        }
        let (low, high) = corners(
            &self.sign,
            lower.is_zero() && upper.is_zero(),
            Mpfr::is_sign_negative,
            (lower, upper),
            (self.bounds.lower.as_raw(), self.bounds.upper.as_raw()),
        );
        registers.directed_product(out, low, high)
    }
}

fn uniform(ball: &RealBall, bits: u32) -> bool {
    ball.center.prec() == bits && ball.radius.prec() == bits
}

fn load(register: &mut Packed, ball: &RealBall) {
    // Same precision: both assignments are exact.
    register.center.assign(ball.center.as_raw());
    register.radius.assign(ball.radius.as_raw());
}

fn store(register: &Packed) -> RealBall {
    RealBall {
        center: Float::from_raw(register.center.clone()),
        radius: Float::from_raw(register.radius.clone()),
    }
}

fn is_zero(register: &Packed) -> bool {
    register.center.is_zero() && register.radius.is_zero()
}

/// Reusable registers for one evaluator's Horner loops.
struct HornerRegisters {
    registers: Registers,
    lower: [Mpfr; 2],
    upper: [Mpfr; 2],
    products: [Packed; 4],
    value: [Packed; 2],
    next: [Packed; 2],
}

impl HornerRegisters {
    fn new(bits: u32) -> Self {
        Self {
            registers: Registers::new(bits),
            lower: std::array::from_fn(|_| Mpfr::new(bits)),
            upper: std::array::from_fn(|_| Mpfr::new(bits)),
            products: std::array::from_fn(|_| Packed::new(bits)),
            value: std::array::from_fn(|_| Packed::new(bits)),
            next: std::array::from_fn(|_| Packed::new(bits)),
        }
    }

    /// The register replica of [`real_horner`], or `None` to run it instead.
    fn real(&mut self, multiplier: &Multiplier, coefficients: &[RealBall]) -> Option<RealBall> {
        let bits = self.registers.bits();
        let (last, rest) = coefficients.split_last()?;
        if !uniform(multiplier.argument, bits) || !uniform(last, bits) {
            return None;
        }
        let Self {
            registers,
            lower,
            upper,
            value,
            next,
            ..
        } = self;
        load(&mut value[0], last);
        for coefficient in rest.iter().rev() {
            Registers::bounds(&mut lower[0], &mut upper[0], &value[0]);
            if !multiplier.multiply_registers(registers, &mut next[0], &lower[0], &upper[0]) {
                return None;
            }
            if coefficient.is_zero() {
                std::mem::swap(&mut value[0], &mut next[0]);
            } else if !uniform(coefficient, bits)
                || !registers.combine(&mut value[0], &next[0], coefficient, false)
            {
                return None;
            }
        }
        Some(store(&value[0]))
    }

    /// The register replica of [`complex_horner`], or `None` to run it instead.
    fn complex(
        &mut self,
        (re, im): (&Multiplier, &Multiplier),
        argument: &ComplexBall,
        coefficients: &[ComplexBall],
    ) -> Option<ComplexBall> {
        let bits = self.registers.bits();
        let uniform_complex =
            |ball: &ComplexBall| uniform(&ball.re, bits) && uniform(&ball.im, bits);
        let (last, rest) = coefficients.split_last()?;
        if !uniform_complex(argument) || !uniform_complex(last) {
            return None;
        }
        let real_argument = argument.im.is_zero();
        let Self {
            registers,
            lower,
            upper,
            products,
            value,
            next,
        } = self;
        load(&mut value[0], &last.re);
        load(&mut value[1], &last.im);
        for coefficient in rest.iter().rev() {
            if real_argument && is_zero(&value[1]) {
                // The original's real-axis product uses the field's own
                // signed-zero arithmetic. Replay that step exactly.
                let mut product = ComplexBall::new(store(&value[0]), store(&value[1])) * argument;
                if !coefficient.is_zero() {
                    product = ball::add_complex(&product, coefficient);
                }
                if !uniform_complex(&product) {
                    return None;
                }
                load(&mut value[0], &product.re);
                load(&mut value[1], &product.im);
                continue;
            }
            for k in 0..2 {
                Registers::bounds(&mut lower[k], &mut upper[k], &value[k]);
            }
            let [a, b, c, d] = products;
            if !(re.multiply_registers(registers, a, &lower[0], &upper[0])
                && im.multiply_registers(registers, b, &lower[1], &upper[1])
                && im.multiply_registers(registers, c, &lower[0], &upper[0])
                && re.multiply_registers(registers, d, &lower[1], &upper[1])
                && registers.combine(&mut next[0], &*a, &*b, true)
                && registers.combine(&mut next[1], &*c, &*d, false))
            {
                return None;
            }
            if coefficient.is_zero() {
                std::mem::swap(value, next);
            } else if !uniform_complex(coefficient)
                || !registers.combine(&mut value[0], &next[0], &coefficient.re, false)
                || !registers.combine(&mut value[1], &next[1], &coefficient.im, false)
            {
                return None;
            }
        }
        Some(ComplexBall::new(store(&value[0]), store(&value[1])))
    }
}

/// The allocating directed Horner loop for a real polynomial.
fn real_horner(multiplier: &Multiplier, last: &RealBall, coefficients: &[RealBall]) -> RealBall {
    let mut value = last.clone();
    for coefficient in coefficients.iter().rev() {
        value = multiplier.multiply(&value, &Bounds::new(&value));
        if !coefficient.is_zero() {
            value = ball::add(&value, coefficient);
        }
    }
    value
}

/// The allocating directed Horner loop for a complex polynomial.
fn complex_horner(
    (re, im): (&Multiplier, &Multiplier),
    argument: &ComplexBall,
    last: &ComplexBall,
    coefficients: &[ComplexBall],
) -> ComplexBall {
    let mut value = last.clone();
    for coefficient in coefficients.iter().rev() {
        // Symbolica's real-axis product has its own signed-zero arithmetic.
        value = if argument.im.is_zero() && value.im.is_zero() {
            value * argument
        } else {
            let real = Bounds::new(&value.re);
            let imaginary = Bounds::new(&value.im);
            ComplexBall::new(
                ball::sub(
                    &re.multiply(&value.re, &real),
                    &im.multiply(&value.im, &imaginary),
                ),
                ball::add(
                    &im.multiply(&value.re, &real),
                    &re.multiply(&value.im, &imaginary),
                ),
            )
        };
        if !coefficient.is_zero() {
            value = ball::add_complex(&value, coefficient);
        }
    }
    value
}

pub(super) fn real_evaluator(argument: &RealBall) -> impl Fn(&RealPolynomial) -> RealBall + '_ {
    let multiplier = Multiplier::new(argument);
    let registers = RefCell::new(None::<HornerRegisters>);
    move |polynomial| {
        let (Some(multiplier), Some((last, coefficients))) =
            (&multiplier, polynomial.coefficients().split_last())
        else {
            return polynomial.evaluate(argument);
        };
        let mut registers = registers.borrow_mut();
        let registers =
            registers.get_or_insert_with(|| HornerRegisters::new(argument.center.prec()));
        registers
            .real(multiplier, polynomial.coefficients())
            .unwrap_or_else(|| real_horner(multiplier, last, coefficients))
    }
}

pub(super) fn complex_evaluator(
    argument: &ComplexBall,
) -> impl Fn(&BallPolynomial) -> ComplexBall + '_ {
    let multipliers = Multiplier::new(&argument.re).zip(Multiplier::new(&argument.im));
    let registers = RefCell::new(None::<HornerRegisters>);
    move |polynomial| {
        let (Some((re, im)), Some((last, coefficients))) =
            (&multipliers, polynomial.coefficients().split_last())
        else {
            return polynomial.evaluate(argument);
        };
        let mut registers = registers.borrow_mut();
        let registers =
            registers.get_or_insert_with(|| HornerRegisters::new(argument.re.center.prec()));
        registers
            .complex((re, im), argument, polynomial.coefficients())
            .unwrap_or_else(|| complex_horner((re, im), argument, last, coefficients))
    }
}

/// Conditioning polynomials with their stored coefficients held exactly in
/// the fixed form of [`crate::numeric::fixed`] and their one-unit
/// perturbations as [`Ball`] radii, evaluated by [`fixed_ball::horner`].
///
/// The ball of a stored part `x` of precision `q` is `x ± |x| 2^-min(p, q)`,
/// exactly the set that [`super::perturbation_real`] encloses, with `|x|`
/// bounded above by a [`crate::numeric::fixed_ball::Mag`]; the step is
/// perturbed the same way. [`fixed_ball::horner`] then encloses every value
/// of every polynomial with coefficients and argument in those sets, as the
/// MPFR ball evaluation does, with rectangular radii rounded up.
pub(super) trait FixedPolynomials: std::fmt::Debug + Send + Sync {
    /// The number of polynomials.
    fn len(&self) -> usize;
    /// The enclosures of the polynomials at the perturbed `step`, centers
    /// and radii at `bits`, or `None` when the fixed form does not apply
    /// (another precision than the chart's, a step wider than the working
    /// limbs, or an exponent outside the guards).
    fn evaluate(&self, bits: u32, step: &C) -> Option<Vec<ComplexBall>>;
    /// The stored coefficients, exactly, indexed by power and polynomial.
    fn coefficients(&self) -> Vec<Vec<C>>;
}

#[derive(Debug)]
struct Fixed<const L: usize, const A: usize> {
    bits: u32,
    /// Per polynomial, the balls of its coefficients in increasing power.
    polynomials: Vec<Vec<Ball<L>>>,
    /// The precisions of the stored parts, per power and polynomial.
    precisions: Vec<Vec<[u32; 2]>>,
}

/// A stored part exactly, the radius `|x| 2^-min(bits, q)` of its one-unit
/// perturbation, and its precision `q`.
fn perturbed<const L: usize>(bits: u32, x: &Float) -> Option<(Real<L>, Mag, u32)> {
    let raw = x.as_raw();
    let value = Real::<L>::from_mpfr(raw)?;
    let radius = if value.is_zero() {
        Mag::ZERO
    } else {
        Mag::of_real(&value).scale(-i64::from(bits.min(raw.prec())))
    };
    Some((value, radius, raw.prec()))
}

fn perturbed_ball<const L: usize>(bits: u32, z: &C) -> Option<(Ball<L>, [u32; 2])> {
    let (re, r_re, q_re) = perturbed::<L>(bits, &z.re)?;
    let (im, r_im, q_im) = perturbed::<L>(bits, &z.im)?;
    let ball = Ball {
        c: Complex { re, im },
        r: [r_re, r_im],
    };
    ball.guarded().then_some((ball, [q_re, q_im]))
}

impl<const L: usize, const A: usize> FixedPolynomials for Fixed<L, A> {
    fn len(&self) -> usize {
        self.polynomials.len()
    }

    fn evaluate(&self, bits: u32, step: &C) -> Option<Vec<ComplexBall>> {
        if bits != self.bits {
            return None;
        }
        let (z, _) = perturbed_ball::<L>(bits, step)?;
        self.polynomials
            .iter()
            .map(|a| fixed_ball::horner::<L, A>(a, &z, bits)?.to_complex_ball(bits))
            .collect()
    }

    fn coefficients(&self) -> Vec<Vec<C>> {
        // `to_mpfr` checks that a part fits its precision only under
        // `debug_assert`. Here it holds by construction: each center was read
        // exactly from an MPFR part of precision `q` ([`perturbed`]) and goes
        // back at the same `q`, with the same exponent.
        self.precisions
            .iter()
            .enumerate()
            .map(|(k, row)| {
                row.iter()
                    .zip(&self.polynomials)
                    .map(|([q_re, q_im], polynomial)| {
                        let c = &polynomial[k].c;
                        C::new(
                            Float::from_raw(c.re.to_mpfr(*q_re)),
                            Float::from_raw(c.im.to_mpfr(*q_im)),
                        )
                    })
                    .collect()
            })
            .collect()
    }
}

/// The fixed form of the conditioning polynomials of `coefficients` (indexed
/// by power and component) at `bits`, or `None` when it does not apply: a
/// width outside 2 to 16 limbs, a part wider than the working limbs or not
/// finite, or an exponent outside the fixed kernel's guard.
pub(super) fn fixed_polynomials(
    bits: u32,
    coefficients: &[Vec<C>],
) -> Option<Arc<dyn FixedPolynomials>> {
    fn width<const L: usize, const A: usize>(
        bits: u32,
        coefficients: &[Vec<C>],
    ) -> Option<Arc<dyn FixedPolynomials>> {
        let n = coefficients.first()?.len();
        let mut polynomials = vec![Vec::with_capacity(coefficients.len()); n];
        let mut precisions = Vec::with_capacity(coefficients.len());
        for row in coefficients {
            if row.len() != n {
                return None;
            }
            let mut row_precisions = Vec::with_capacity(n);
            for (polynomial, value) in polynomials.iter_mut().zip(row) {
                let (ball, precision) = perturbed_ball::<L>(bits, value)?;
                polynomial.push(ball);
                row_precisions.push(precision);
            }
            precisions.push(row_precisions);
        }
        Some(Arc::new(Fixed::<L, A> {
            bits,
            polynomials,
            precisions,
        }))
    }
    macro_rules! widths {
        ($($l:literal => $a:literal),*) => {
            match (bits as usize).div_ceil(64) {
                $($l => width::<$l, $a>(bits, coefficients),)*
                _ => None,
            }
        };
    }
    widths!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18)
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::FloatField;
    use symbolica::prelude::PolyVariable;

    fn assert_same(actual: &RealBall, expected: &RealBall) {
        for (actual, expected) in [
            (&actual.center, &expected.center),
            (&actual.radius, &expected.radius),
        ] {
            assert_eq!(actual.prec(), expected.prec());
            assert_eq!(actual.as_raw().is_nan(), expected.as_raw().is_nan());
            if !expected.as_raw().is_nan() {
                assert_eq!(actual.as_raw(), expected.as_raw());
                assert_eq!(actual.is_sign_negative(), expected.is_sign_negative());
            }
        }
    }

    fn intervals(bits: u32) -> Vec<RealBall> {
        let f = |x| Float::with_val(bits, x);
        [
            (-11.0, 3.0),
            (7.2, 0.75),
            (-1.0, 1.0),
            (2.0, 2.0),
            (0.0, 1.0),
            (-0.0, 0.0),
            (0.0, 0.0),
            (0.25, 0.0),
        ]
        .into_iter()
        .map(|(center, radius)| RealBall::new(f(center), f(radius)))
        .collect()
    }

    #[test]
    fn fixed_product_matches_all_corners() {
        for bits in [1, 32, 80, 201, 1040] {
            let tiny =
                Float::from_raw(rug::Float::with_val(bits, 1) << (rug::float::exp_min() - 1));
            let huge =
                Float::from_raw(rug::Float::with_val(bits, 1) << (rug::float::exp_max() - 1));
            let mut values = intervals(bits);
            values.extend([
                RealBall::exact(tiny.clone()),
                RealBall::exact(-tiny),
                RealBall::exact(huge.clone()),
                RealBall::exact(-huge),
                RealBall::exact(Float::with_val(bits, f64::INFINITY)),
            ]);
            let mut args = intervals(bits + 7);
            args.extend(values.iter().cloned());
            for argument in &args {
                if let Some(multiplier) = Multiplier::new(argument) {
                    for value in &values {
                        assert_same(
                            &multiplier.multiply(value, &Bounds::new(value)),
                            &(value * argument),
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn directed_horner_matches_real_and_complex_polynomials() {
        let variable = Arc::new(PolyVariable::Temporary(0));
        for bits in [32, 128, 1040] {
            let a = intervals(bits);
            let x = intervals(bits + 23);
            let real_ring = FloatField::from_rep(a[6].clone());
            let complex_ring = FloatField::from_rep(ComplexBall::new(a[6].clone(), a[6].clone()));
            for offset in 0..a.len() {
                for len in [0, 1, 2, 17] {
                    let indices = || (offset..offset + len).map(|i| i % a.len());
                    let polynomial = RealPolynomial::from_coefficients(
                        &real_ring,
                        indices().map(|i| a[i].clone()).collect(),
                        variable.clone(),
                    );
                    let complex_polynomial = BallPolynomial::from_coefficients(
                        &complex_ring,
                        indices()
                            .map(|i| ComplexBall::new(a[i].clone(), a[(3 * i) % a.len()].clone()))
                            .collect(),
                        variable.clone(),
                    );
                    for re in &x {
                        assert_same(&real_evaluator(re)(&polynomial), &polynomial.evaluate(re));
                        for im in &x {
                            let argument = ComplexBall::new(re.clone(), im.clone());
                            let actual = complex_evaluator(&argument)(&complex_polynomial);
                            let expected = complex_polynomial.evaluate(&argument);
                            assert_same(&actual.re, &expected.re);
                            assert_same(&actual.im, &expected.im);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn register_horner_matches_the_allocating_loop() {
        let variable = Arc::new(PolyVariable::Temporary(0));
        for bits in [32, 128, 1040] {
            let a = intervals(bits);
            // One register set serves every polynomial, as in an evaluator.
            let mut registers = HornerRegisters::new(bits);
            let (mut fast, mut total) = (0, 0);
            for offset in 0..a.len() {
                for len in [1, 2, 5, 17] {
                    let indices = || (offset..offset + len).map(|i| i % a.len());
                    let real = indices().map(|i| a[i].clone()).collect::<Vec<_>>();
                    let complex = indices()
                        .map(|i| ComplexBall::new(a[i].clone(), a[(3 * i) % a.len()].clone()))
                        .collect::<Vec<_>>();
                    let (last, rest) = real.split_last().unwrap();
                    let (complex_last, complex_rest) = complex.split_last().unwrap();
                    let real_ring = FloatField::from_rep(a[6].clone());
                    let real_polynomial = RealPolynomial::from_coefficients(
                        &real_ring,
                        real.clone(),
                        variable.clone(),
                    );
                    for re in &a {
                        if let Some(multiplier) = Multiplier::new(re) {
                            let expected = real_horner(&multiplier, last, rest);
                            total += 1;
                            if let Some(actual) = registers.real(&multiplier, &real) {
                                fast += 1;
                                assert_same(&actual, &expected);
                            }
                            // The public evaluator returns the allocating ball
                            // for the normalized polynomial it holds.
                            if let Some((top, lower)) = real_polynomial.coefficients().split_last()
                            {
                                assert_same(
                                    &real_evaluator(re)(&real_polynomial),
                                    &real_horner(&multiplier, top, lower),
                                );
                            }
                        }
                        for im in &a {
                            let argument = ComplexBall::new(re.clone(), im.clone());
                            let (Some(r), Some(i)) =
                                (Multiplier::new(&argument.re), Multiplier::new(&argument.im))
                            else {
                                continue;
                            };
                            let expected =
                                complex_horner((&r, &i), &argument, complex_last, complex_rest);
                            total += 1;
                            if let Some(actual) = registers.complex((&r, &i), &argument, &complex) {
                                fast += 1;
                                assert_same(&actual.re, &expected.re);
                                assert_same(&actual.im, &expected.im);
                            }
                        }
                    }
                }
            }
            // The fast path covers most uniform-precision evaluations.
            assert!(
                2 * fast > total,
                "bits={bits}: {fast} of {total} on registers"
            );
        }
    }
}
