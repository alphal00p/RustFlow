//! Directed coefficient arithmetic for the exact-source residual loops.
use symbolica::domains::float::{ComplexBall, Float, RealBall};

#[cfg(feature = "native")]
use symbolica::domains::float::{
    FloatLike,
    RoundingDirection::{Down, Nearest, Up},
};

#[cfg(feature = "native")]
use rug::{
    float::Round,
    ops::{SubAssignRound, SubFromRound},
};

#[cfg(feature = "native")]
fn from_outward_bounds(lower: Float, upper: Float, bits: u32) -> RealBall {
    let sum = lower.add_round(&upper, bits, Nearest);
    // Preserve the rounded sum and both upward radius computations. Halving
    // the owned MPFR sum scales its exponent in place, using MPFR's nearest
    // underflow handling. Keep the field's division for nonfinite sums or if
    // the current exponent range cannot represent its divisor.
    let center = if sum.is_finite() && rug::float::exp_min() <= 2 && rug::float::exp_max() >= 2 {
        Float::from_raw(sum.into_raw() >> 1i32)
    } else {
        sum.clone() / sum.from_usize(2)
    };
    // MPFR permits the destination to alias either input. Keep the original
    // destination for a nonfinite midpoint because MPFR can retain the sign
    // of a destination when an indeterminate subtraction produces NaN.
    let finite_midpoint = center.is_finite();
    let left = if finite_midpoint && lower.prec() == bits {
        let mut lower = lower.into_raw();
        lower.sub_from_round(center.as_raw(), Round::Up);
        Float::from_raw(lower)
    } else {
        center.sub_round(&lower, bits, Up)
    };
    let right = if finite_midpoint && upper.prec() == bits {
        let mut upper = upper.into_raw();
        upper.sub_assign_round(center.as_raw(), Round::Up);
        Float::from_raw(upper)
    } else {
        upper.sub_round(&center, bits, Up)
    };
    let radius = if left >= right { left } else { right };
    RealBall { center, radius }
}

pub(in crate::ode) fn from_bounds(lower: Float, upper: Float) -> RealBall {
    #[cfg(feature = "native")]
    {
        assert!(lower <= upper, "lower interval bound exceeds upper bound");
        let bits = lower.prec().min(upper.prec());
        from_outward_bounds(lower, upper, bits)
    }
    #[cfg(not(feature = "native"))]
    RealBall::from_bounds(lower, upper)
}

pub(in crate::ode) fn add(left: &RealBall, right: &RealBall) -> RealBall {
    #[cfg(feature = "native")]
    {
        let bits = left.get_precision().min(right.get_precision());
        let lower = left
            .lower_bound()
            .add_round(&right.lower_bound(), bits, Down);
        let upper = left.upper_bound().add_round(&right.upper_bound(), bits, Up);
        from_outward_bounds(lower, upper, bits)
    }
    #[cfg(not(feature = "native"))]
    {
        left + right
    }
}

pub(in crate::ode) fn sub(left: &RealBall, right: &RealBall) -> RealBall {
    #[cfg(feature = "native")]
    {
        let bits = left.get_precision().min(right.get_precision());
        let lower = left
            .lower_bound()
            .sub_round(&right.upper_bound(), bits, Down);
        let upper = left.upper_bound().sub_round(&right.lower_bound(), bits, Up);
        from_outward_bounds(lower, upper, bits)
    }
    #[cfg(not(feature = "native"))]
    {
        left - right
    }
}

pub(in crate::ode) fn add_complex(left: &ComplexBall, right: &ComplexBall) -> ComplexBall {
    ComplexBall::new(add(&left.re, &right.re), add(&left.im, &right.im))
}

#[cfg(all(test, feature = "native"))]
mod tests {
    use super::*;

    fn assert_same(actual: &RealBall, expected: &RealBall) {
        for (a, b) in [
            (&actual.center, &expected.center),
            (&actual.radius, &expected.radius),
        ] {
            assert_eq!(a.prec(), b.prec());
            assert_eq!(a.serialize(), b.serialize());
            assert_eq!(a.is_sign_negative(), b.is_sign_negative());
        }
    }

    #[test]
    fn native_midpoint_matches_the_directed_field() {
        for bits in [1, 53, 201, 614] {
            let f = |v| Float::with_val(bits, v);
            let tiny =
                Float::from_raw(rug::Float::with_val(bits, 1) << (rug::float::exp_min() - 1));
            let huge =
                Float::from_raw(rug::Float::with_val(bits, 1) << (rug::float::exp_max() - 1));
            let negative_tiny = -tiny.clone();
            let values = [
                f(f64::NEG_INFINITY),
                -huge.clone(),
                f(-8.0),
                f(-0.75),
                negative_tiny,
                f(-0.0),
                f(0.0),
                tiny,
                f(0.75),
                f(8.0),
                huge,
                f(f64::INFINITY),
            ];
            for lower in &values {
                for upper in values.iter().filter(|upper| lower <= *upper) {
                    let upper = Float::with_val(bits + 19, upper.as_raw());
                    let expected = RealBall::from_bounds(lower.clone(), upper.clone());
                    assert_same(&from_bounds(lower.clone(), upper), &expected);
                }
            }
            let balls = [
                RealBall::exact(f(-0.0)),
                RealBall::exact(f(0.0)),
                RealBall::new(f(1.0), Float::with_val(bits + 19, 0.5)),
                RealBall::new(Float::with_val(bits + 19, -1.25), f(2.0)),
                RealBall::exact(f(f64::INFINITY)),
                RealBall::exact(f(f64::NEG_INFINITY)),
                RealBall::exact(f(f64::NAN)),
            ];
            for left in &balls {
                for right in &balls {
                    assert_same(&add(left, right), &(left + right));
                    assert_same(&sub(left, right), &(left - right));
                }
            }
        }
    }
}
