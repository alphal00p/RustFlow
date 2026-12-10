//! One preparation serves every numerical evaluation of a flow: its exact
//! rows are built once, and resonances between rational exponents are
//! decided by exact rational arithmetic. Each evaluation must equal, bit for
//! bit, that of a fresh preparation, at every parameter value, precision and
//! order, including resonant exponents, several eigenspaces and Jordan blocks.
use super::recurrence::{RationalDifference, RationalExponent};
use super::*;

fn system(x: Symbol, matrix: &[&[&str]]) -> DifferentialSystem {
    DifferentialSystem {
        variable: x,
        matrix: matrix
            .iter()
            .map(|row| row.iter().map(|entry| parse!(entry)).collect())
            .collect(),
    }
}

pub(super) fn assert_same(a: &FrobeniusBasis, b: &FrobeniusBasis, label: &str) {
    assert_eq!(a.precision.bits, b.precision.bits, "{label}");
    assert_eq!(a.columns.len(), b.columns.len(), "{label}");
    for (column, (x, y)) in a.columns.iter().zip(&b.columns).enumerate() {
        assert_eq!(x.exponent, y.exponent, "{label}: exponent of column {column}");
        assert_eq!(x.coefficients.len(), y.coefficients.len(), "{label}");
        for (k, (u, v)) in x.coefficients.iter().zip(&y.coefficients).enumerate() {
            assert_eq!(u.len(), v.len(), "{label}: logs of column {column} order {k}");
            for (r, s) in u.iter().flatten().zip(v.iter().flatten()) {
                // Equal values at equal precision: the same bits.
                assert!(
                    r.re == s.re && r.im == s.im && r.re.prec() == s.re.prec(),
                    "{label}: column {column} order {k}"
                );
            }
        }
    }
}

/// Systems with resonant rational exponents (fast exact test), resonant
/// symbolic exponents (symbolic test), several eigenspaces, a Jordan block
/// and a nontrivial normalisation.
pub(super) fn fixtures() -> Vec<(DifferentialSystem, Option<Symbol>)> {
    let x = symbol!("frobenius_reuse::x");
    let e = symbol!("frobenius_reuse::e");
    vec![
        (
            system(
                x,
                &[
                    &["-12/frobenius_reuse::x", "1"],
                    &["0", "-13/frobenius_reuse::x"],
                ],
            ),
            None,
        ),
        (
            system(
                x,
                &[
                    &["frobenius_reuse::e/frobenius_reuse::x", "1"],
                    &["0", "(frobenius_reuse::e - 1)/frobenius_reuse::x"],
                ],
            ),
            Some(e),
        ),
        (
            system(
                x,
                &[
                    &["frobenius_reuse::e/frobenius_reuse::x", "1/frobenius_reuse::x", "0"],
                    &["0", "frobenius_reuse::e/frobenius_reuse::x", "1"],
                    &["0", "0", "-1/(2*frobenius_reuse::x) + 1/(1 - frobenius_reuse::x)"],
                ],
            ),
            Some(e),
        ),
        (
            system(
                x,
                &[
                    &["1/(3*frobenius_reuse::x)", "1", "0"],
                    &["0", "-1/(2*frobenius_reuse::x)", "frobenius_reuse::x"],
                    &["1", "0", "2/frobenius_reuse::x + 1/(1 + frobenius_reuse::x)"],
                ],
            ),
            None,
        ),
        (
            // A higher pole: the preparation normalises with a balance.
            system(
                x,
                &[
                    &["0", "1/frobenius_reuse::x^2"],
                    &["0", "-frobenius_reuse::e/frobenius_reuse::x"],
                ],
            ),
            Some(e),
        ),
    ]
}

#[test]
fn shared_preparations_evaluate_like_fresh_ones() -> Result<()> {
    let context = RunContext::default();
    for (index, (system, parameter)) in fixtures().into_iter().enumerate() {
        let shared = system.prepare_frobenius(&context)?;
        let samples: &[(i64, i64)] = if parameter.is_some() {
            &[(1, 3), (-2, 7), (5, 11)]
        } else {
            &[(0, 1)]
        };
        for &(numerator, denominator) in samples {
            for (digits, order) in [(40, 6), (120, 14), (40, 20)] {
                let p = Precision::decimal(digits)?;
                let mut values = ahash::HashMap::default();
                if let Some(e) = parameter {
                    values.insert(
                        Atom::var(e),
                        p.rational(&Rational::from((numerator, denominator))),
                    );
                }
                let label = format!("system {index}, e={numerator}/{denominator}, {digits} digits, order {order}");
                let fresh = system.prepare_frobenius(&context)?;
                assert_same(
                    &shared.evaluate(p, &values, order, &context)?,
                    &fresh.evaluate(p, &values, order, &context)?,
                    &label,
                );
                let fresh = system.prepare_frobenius(&context)?;
                assert_same(
                    &shared.evaluate_endpoint(p, &values, order, &context)?,
                    &fresh.evaluate_endpoint(p, &values, order, &context)?,
                    &format!("{label}, endpoint"),
                );
            }
        }
        // The rows were built once and are now shared.
        assert!(shared.rows.0.get().is_some());
    }
    Ok(())
}

#[test]
fn concurrent_first_evaluations_share_one_row_set() -> Result<()> {
    let context = RunContext::default();
    let (system, parameter) = fixtures().swap_remove(2);
    let e = parameter.unwrap();
    let shared = system.prepare_frobenius(&context)?;
    let p = Precision::decimal(60)?;
    let values = ahash::HashMap::from_iter([(Atom::var(e), p.rational(&Rational::from((3, 8))))]);
    let expected = system
        .prepare_frobenius(&context)?
        .evaluate(p, &values, 10, &context)?;
    std::thread::scope(|scope| {
        let jobs = (0..4)
            .map(|_| scope.spawn(|| shared.evaluate(p, &values, 10, &context)))
            .collect::<Vec<_>>();
        for job in jobs {
            assert_same(&job.join().unwrap().unwrap(), &expected, "concurrent");
        }
    });
    Ok(())
}

/// The exact rational decision agrees with the symbolic difference and the
/// numerical near-resonance test it replaces, at every precision it is used.
#[test]
fn rational_differences_decide_like_the_symbolic_test() -> Result<()> {
    let numbers = [
        (0, 1),
        (1, 1),
        (-1, 1),
        (1, 2),
        (-7, 2),
        (1, 1024),
        (-1, 1024),
        (1, 1025),
        (3, 1000000),
        (1, 3),
        (-13, 1),
    ];
    let values = ahash::HashMap::default();
    for &a in &numbers {
        for &b in &numbers {
            for order in [0, 1, 2, 7] {
                let left = Atom::num(Rational::from(a));
                let right = Atom::num(Rational::from(b));
                let exact = (&left + Atom::num(order as i64) - &right).together().cancel();
                let decision = RationalExponent::read(&left)
                    .unwrap()
                    .shifted_difference(order, &RationalExponent::read(&right).unwrap());
                assert_eq!(decision == RationalDifference::Zero, exact.is_zero());
                if decision == RationalDifference::Far {
                    for bits in [16, 24, 53, 64, 333, 2000] {
                        let p = Precision { bits };
                        assert!(
                            p.norm(&p.eval(&exact, &values)?) >= p.tolerance(p.bits / 4),
                            "{a:?} + {order} - {b:?} at {bits} bits"
                        );
                    }
                }
            }
        }
    }
    // Symbolic exponents keep the symbolic test.
    assert!(RationalExponent::read(&parse!("frobenius_reuse::e + 1")).is_none());
    Ok(())
}
