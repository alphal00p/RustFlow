//! Native Horner evaluation with precomputed bounds for the fixed argument.
use super::{BallPolynomial, RealPolynomial};
use crate::ode::source::ball;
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
        let Bounds { lower: a, upper: b } = value_bounds;
        let Bounds { lower: c, upper: d } = &self.bounds;
        // For a fixed-sign step, multiplication is monotone in the
        // accumulator. At each selected accumulator endpoint, its sign
        // determines which step endpoint gives the extremal product.
        // If all products are zero, keep the first corner and its zero sign.
        let ((lo, lo_arg), (hi, hi_arg)) = if value_bounds.zero() {
            ((a, c), (a, c))
        } else {
            match self.sign {
                Sign::Zero => ((a, c), (a, c)),
                Sign::Positive => (
                    (a, if a.is_sign_negative() { d } else { c }),
                    (b, if b.is_sign_negative() { c } else { d }),
                ),
                Sign::Negative => (
                    (b, if b.is_sign_negative() { d } else { c }),
                    (a, if a.is_sign_negative() { c } else { d }),
                ),
            }
        };
        let bits = value.get_precision().min(self.argument.get_precision());
        ball::from_bounds(
            lo.mul_round(lo_arg, bits, Down),
            hi.mul_round(hi_arg, bits, Up),
        )
    }
}

pub(super) fn real_evaluator(argument: &RealBall) -> impl Fn(&RealPolynomial) -> RealBall + '_ {
    let multiplier = Multiplier::new(argument);
    move |polynomial| {
        let (Some(multiplier), Some((last, coefficients))) =
            (&multiplier, polynomial.coefficients().split_last())
        else {
            return polynomial.evaluate(argument);
        };
        let mut value = last.clone();
        for coefficient in coefficients.iter().rev() {
            value = multiplier.multiply(&value, &Bounds::new(&value));
            if !coefficient.is_zero() {
                value = ball::add(&value, coefficient);
            }
        }
        value
    }
}

pub(super) fn complex_evaluator(
    argument: &ComplexBall,
) -> impl Fn(&BallPolynomial) -> ComplexBall + '_ {
    let multipliers = Multiplier::new(&argument.re).zip(Multiplier::new(&argument.im));
    move |polynomial| {
        let (Some((re, im)), Some((last, coefficients))) =
            (&multipliers, polynomial.coefficients().split_last())
        else {
            return polynomial.evaluate(argument);
        };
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
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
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
}
