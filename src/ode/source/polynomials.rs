//! Shared residual polynomial construction in real or complex directed balls.
use super::*;

type Polynomial<T> = UnivariatePolynomial<FloatField<T>>;

#[cfg(any(not(feature = "native"), test))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)] // One recurrence, with either coefficient field.
pub(super) fn construct<T>(
    ring: FloatField<T>,
    rows: &[ExactPolynomialRow],
    center: T,
    coefficients: &[Vec<C>],
    channels: usize,
    dyadic: impl Fn(&C) -> T,
    exact: impl Fn(&Gaussian) -> T,
    shift_source: impl Fn(Polynomial<T>, &T, &Arc<PolyVariable>) -> Polynomial<T>,
    multiply_solution: impl Fn(&Polynomial<T>, &Polynomial<T>, &Arc<PolyVariable>) -> Polynomial<T>,
) -> (
    Vec<Polynomial<T>>,
    Vec<(Polynomial<T>, Vec<(Polynomial<T>, usize)>)>,
)
where
    T: SingleFloat + std::hash::Hash + Eq + symbolica::domains::InternalOrdering,
{
    let n = rows.len();
    let size = n * channels;
    let variable = Arc::new(PolyVariable::Temporary(0));
    let polynomial = |a| Polynomial::from_coefficients(&ring, a, variable.clone());
    let shifted = |a: &[Gaussian]| {
        let source = polynomial(a.iter().map(&exact).collect());
        shift_source(source, &center, &variable)
    };
    let solutions = (0..size)
        .map(|i| polynomial(coefficients.iter().map(|r| dyadic(&r[i])).collect()))
        .collect::<Vec<_>>();
    let mut residuals = vec![polynomial(vec![ring.zero()]); size];
    let mut denominators = Vec::with_capacity(n);
    for (i, row) in rows.iter().enumerate() {
        let denominator = shifted(&row.denominator);
        let entries = row
            .entries
            .iter()
            .map(|(j, a)| (*j, shifted(a)))
            .collect::<Vec<_>>();
        for channel in 0..channels {
            let index = channel * n + i;
            let mut numerator = &denominator * &solutions[index].derivative();
            for (column, a) in &entries {
                let shift = column / n;
                if shift <= channel {
                    let source = (channel - shift) * n + column % n;
                    numerator = &numerator - &multiply_solution(a, &solutions[source], &variable);
                }
            }
            residuals[index] = numerator;
        }
        let factors = row
            .denominator_factors
            .iter()
            .map(|(a, multiplicity)| (shifted(a), *multiplicity))
            .collect();
        denominators.push((denominator, factors));
    }
    (residuals, denominators)
}

/// In a product with a nonzero stored dyadic, monotonicity selects the same
/// two directed corners as the exhaustive interval product.
fn multiply_by_point(interval: &RealBall, point: &RealBall) -> RealBall {
    if !point.radius.is_zero()
        || point.center.is_zero()
        || point.center.prec() != point.get_precision()
        || !point.center.is_finite()
        || !interval.center.is_finite()
        || !interval.radius.is_finite()
    {
        return interval.clone() * point;
    }

    let precision = interval.get_precision().min(point.get_precision());
    let lower = interval.lower_bound();
    let upper = interval.upper_bound();
    let (lower, upper) = if point.center.is_sign_negative() {
        (upper, lower)
    } else {
        (lower, upper)
    };
    ball::from_bounds(
        lower.mul_round(&point.center, precision, RoundingDirection::Down),
        upper.mul_round(&point.center, precision, RoundingDirection::Up),
    )
}

pub(in crate::ode) fn multiply_coefficient(left: &ComplexBall, right: &ComplexBall) -> ComplexBall {
    if left.im.is_exact_zero() && right.im.is_exact_zero() {
        // The field handles the real-axis case, including signed zeros.
        return left * right;
    }

    let real = ball::sub(
        &multiply_by_point(&left.re, &right.re),
        &multiply_by_point(&left.im, &right.im),
    );
    let imaginary = ball::add(
        &multiply_by_point(&left.re, &right.im),
        &multiply_by_point(&left.im, &right.re),
    );
    ComplexBall::new(real, imaginary)
}

pub(in crate::ode) fn shift_complex_source(
    polynomial: BallPolynomial,
    center: &ComplexBall,
    variable: &Arc<PolyVariable>,
) -> BallPolynomial {
    let degree = polynomial.degree();
    if degree == 0 {
        return polynomial;
    }

    let mut coefficients = polynomial.coefficients().to_vec();
    // Follow the field's triangular translation in the same order. The
    // center is usually a stored point, so only the product can use fewer
    // directed corners.
    #[cfg(feature = "native")]
    super::scratch::with_kernel(center.re.center.prec(), |kernel| {
        for first in 0..degree {
            for j in (first..degree).rev() {
                let (lower, higher) = coefficients.split_at_mut(j + 1);
                // The same product and directed sum, in reused registers.
                if !kernel.add_product_to(&mut lower[j], &higher[0], center) {
                    lower[j] =
                        ball::add_complex(&multiply_coefficient(&higher[0], center), &lower[j]);
                }
            }
        }
    });
    #[cfg(not(feature = "native"))]
    for first in 0..degree {
        for j in (first..degree).rev() {
            let (lower, higher) = coefficients.split_at_mut(j + 1);
            lower[j] = ball::add_complex(&multiply_coefficient(&higher[0], center), &lower[j]);
        }
    }
    BallPolynomial::from_coefficients(
        polynomial.coefficient_ring(),
        coefficients,
        variable.clone(),
    )
}

#[cfg(any(not(feature = "native"), test))]
pub(super) fn multiply_complex_solution(
    left: &BallPolynomial,
    right: &BallPolynomial,
    variable: &Arc<PolyVariable>,
) -> BallPolynomial {
    if left.degree() == 0 || right.degree() == 0 {
        return left * right;
    }

    let right_terms = right
        .coefficients()
        .iter()
        .enumerate()
        .filter(|(_, coefficient)| !coefficient.is_exact_zero())
        .collect::<Vec<_>>();
    let ring = left.coefficient_ring();
    let mut coefficients = vec![ring.zero(); left.degree() + right.degree() + 1];
    // Keep the field's convolution and summation order. Only the interval
    // products inside each complex coefficient multiplication are specialized.
    for (i, left) in left.coefficients().iter().enumerate() {
        if left.is_exact_zero() {
            continue;
        }
        for &(j, right) in &right_terms {
            let sum = &mut coefficients[i + j];
            *sum = ball::add_complex(&multiply_coefficient(left, right), sum);
        }
    }
    BallPolynomial::from_coefficients(ring, coefficients, variable.clone())
}

pub(super) fn all_real(rows: &[ExactPolynomialRow], center: &C, coefficients: &[Vec<C>]) -> bool {
    center.im.is_zero()
        && coefficients.iter().flatten().all(|a| a.im.is_zero())
        && rows.iter().all(|r| {
            r.denominator
                .iter()
                .chain(r.entries.iter().flat_map(|(_, a)| a))
                .chain(r.denominator_factors.iter().flat_map(|(a, _)| a))
                .all(|a| a.im.is_zero())
        })
}

pub(super) fn promote(p: Precision, polynomial: Polynomial<RealBall>) -> BallPolynomial {
    let ring = FloatField::from_rep(dyadic_ball(p, &p.zero()));
    BallPolynomial::from_coefficients(
        &ring,
        polynomial
            .coefficients()
            .iter()
            .map(|a| ComplexBall::new(a.clone(), RealBall::exact(p.real(0))))
            .collect(),
        Arc::new(PolyVariable::Temporary(0)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_same_complex_polynomial(actual: &BallPolynomial, expected: &BallPolynomial) {
        assert_eq!(actual.coefficients().len(), expected.coefficients().len());
        for (actual, expected) in actual.coefficients().iter().zip(expected.coefficients()) {
            for (actual, expected) in [(&actual.re, &expected.re), (&actual.im, &expected.im)] {
                assert_eq!(actual.center.serialize(), expected.center.serialize());
                assert_eq!(actual.radius.serialize(), expected.radius.serialize());
            }
        }
    }

    #[test]
    fn point_products_and_shifts_match_the_directed_field() {
        for bits in [53, 201, 614] {
            let p = Precision { bits };
            let ball = |center, radius| {
                RealBall::from_rational_ball(
                    &Rational::from((center, 7)),
                    &Rational::from((radius, 11)),
                    bits,
                )
            };
            let point = |value| RealBall::exact(p.real(value));
            for interval in [ball(4, 2), ball(-4, 2), ball(0, 2), point(0)] {
                for right in [point(-3), point(0), point(2), ball(4, 2)] {
                    let expected = interval.clone() * &right;
                    let actual = multiply_by_point(&interval, &right);
                    assert_eq!(actual.center.serialize(), expected.center.serialize());
                    assert_eq!(actual.radius.serialize(), expected.radius.serialize());
                }
            }

            let c = ComplexBall::new;
            let ring = FloatField::from_rep(dyadic_ball(p, &p.zero()));
            let variable = Arc::new(PolyVariable::Temporary(0));
            let polynomial = |a| BallPolynomial::from_coefficients(&ring, a, variable.clone());
            let left = polynomial(vec![
                c(ball(3, 2), ball(-4, 2)),
                ring.zero(),
                c(ball(1, 2), point(0)),
                c(ball(-2, 2), ball(3, 1)),
            ]);
            let right = polynomial(vec![
                c(point(0), point(-2)),
                c(point(0), point(3)),
                ring.zero(),
                c(point(2), point(0)),
            ]);
            let expected = &left * &right;
            let actual = multiply_complex_solution(&left, &right, &variable);
            assert_same_complex_polynomial(&actual, &expected);

            for center in [
                c(point(0), point(-2)),
                c(point(-2), point(3)),
                c(point(2), point(0)),
                c(ball(4, 2), point(3)),
                ring.zero(),
            ] {
                let expected = left.shift_var(&center);
                let actual = shift_complex_source(left.clone(), &center, &variable);
                assert_same_complex_polynomial(&actual, &expected);
            }
        }
    }

    #[test]
    fn real_field_encloses_the_exact_rational_residual_in_each_channel() {
        for bits in [53, 201, 400] {
            let p = Precision { bits };
            let gaussian = |n, d| Gaussian::new(Rational::from((n, d)), Rational::zero());
            let rows = vec![ExactPolynomialRow {
                denominator: vec![gaussian(1, 7), gaussian(-2, 3)],
                denominator_factors: vec![(vec![gaussian(1, 7), gaussian(-2, 3)], 1)],
                entries: vec![
                    (0, vec![gaussian(-4, 5), gaussian(1, 11)]),
                    (1, vec![gaussian(2, 13)]),
                ],
            }];
            let center = p.rational(&Rational::from((1, 3)));
            let coefficients = (0..9)
                .map(|k| {
                    vec![
                        p.rational(&Rational::from((k - 3, 7))),
                        p.rational(&Rational::from((2 * k - 5, 11))),
                    ]
                })
                .collect::<Vec<_>>();
            assert!(all_real(&rows, &center, &coefficients));
            let actual = ExactSourceResidual::new(p, &rows, &center, &coefficients, 2).unwrap();
            let exact_dyadic = |a: &C| Gaussian::new(a.re.to_rational(), a.im.to_rational());
            let (exact, _) = construct(
                FloatField::from_rep(gaussian(0, 1)),
                &rows,
                exact_dyadic(&center),
                &coefficients,
                2,
                exact_dyadic,
                Clone::clone,
                |polynomial, center, _| polynomial.shift_var(center),
                |left, right, _| left * right,
            );
            for (actual, exact) in actual.residuals.iter().zip(exact) {
                assert_eq!(actual.coefficients().len(), exact.coefficients().len());
                for (ball, value) in actual.coefficients().iter().zip(exact.coefficients()) {
                    assert!(ball.re.lower_bound().to_rational() <= value.re);
                    assert!(ball.re.upper_bound().to_rational() >= value.re);
                    assert!(ball.im.is_zero() && value.im.is_zero());
                }
            }
            let mut complex_center = center.clone();
            complex_center.im = p.tolerance(1000);
            assert!(!all_real(&rows, &complex_center, &coefficients));
            let mut complex_coefficients = coefficients;
            complex_coefficients[1][0].im = p.tolerance(1000);
            assert!(!all_real(&rows, &center, &complex_coefficients));
            let mut complex_rows = rows;
            complex_rows[0].entries[1].1[0].im = Rational::from((1, 97));
            assert!(!all_real(&complex_rows, &center, &complex_coefficients));
        }
    }
}
