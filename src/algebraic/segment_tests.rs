//! The exact normal form and its restriction to a segment against the general
//! pullback.
use super::super::connection::{ExactConnection, Radicand};
use super::super::{AlgebraicKinematicSystem, SquareRoot, principal_sqrt};
use super::*;
use crate::kinematics::KinematicPath;
use crate::{ComplexFloat as C, Precision};
use std::collections::BTreeMap;

fn parse(text: &str) -> Atom {
    Atom::parse(text, "segment_tests", Default::default()).unwrap()
}

fn symbol(text: &str) -> Symbol {
    match parse(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => panic!("not a symbol: {text}"),
    }
}

fn system(
    variables: &[&str],
    matrices: &[&[&[&str]]],
    roots: &[(&str, &str)],
) -> AlgebraicKinematicSystem {
    AlgebraicKinematicSystem {
        epsilon: symbol("eps"),
        derivatives: variables
            .iter()
            .zip(matrices)
            .map(|(v, m)| {
                (
                    symbol(v),
                    m.iter()
                        .map(|row| row.iter().map(|a| parse(a)).collect())
                        .collect(),
                )
            })
            .collect(),
        roots: roots
            .iter()
            .map(|(r, radicand)| SquareRoot {
                symbol: symbol(r),
                radicand: parse(radicand),
            })
            .collect(),
    }
}

fn line_value(coefficients: &[Integer], l: &Rational) -> Rational {
    coefficients.iter().rev().fold(Rational::zero(), |sum, c| {
        &(&sum * l) + &Rational::from(c.clone())
    })
}

/// Every entry of the normal form on the segment against the pulled-back
/// matrices of the general route, at several points of the segment.
fn check(
    system: &AlgebraicKinematicSystem,
    start: &[(&str, Rational)],
    end: &[(&str, Rational)],
    orders: usize,
) {
    let p = Precision { bits: 300 };
    let context = RunContext::default();
    let connection = ExactConnection::new(system, orders, 1, &context).unwrap();
    let parameter = symbol("path_parameter");
    let coordinates = |point: &[(&str, Rational)]| {
        point
            .iter()
            .map(|(v, x)| (symbol(v), Atom::num(x.clone())))
            .collect::<BTreeMap<_, _>>()
    };
    let path =
        KinematicPath::straight_line(parameter, &coordinates(start), &coordinates(end)).unwrap();
    let pulled = system.pullback(&path, orders - 1).unwrap();
    let values = |point: &[(&str, Rational)]| {
        connection
            .variables
            .iter()
            .map(|variable| {
                point
                    .iter()
                    .find(|(v, _)| symbol(v) == *variable)
                    .unwrap()
                    .1
                    .clone()
            })
            .collect::<Vec<_>>()
    };
    let segment =
        Segment::new(&connection, &values(start), &values(end), orders, &context).unwrap();
    let mut nonzero = 0;
    for l in [(0, 1), (1, 3), (5, 7), (1, 1)].map(Rational::from) {
        // The roots on their principal sheets, from the general pullback's
        // radicands and from the normal form's.
        let mut map = ahash::HashMap::default();
        map.insert(Atom::var(parameter), p.rational(&l));
        let mut root_values = Vec::new();
        for (index, root) in pulled.roots.iter().enumerate() {
            let value = p.eval(&root.radicand, &map).unwrap();
            let own = match &connection.roots[index].radicand {
                Radicand::Real { constant, factors } => {
                    let mut value = constant.clone();
                    for &(factor, power) in factors {
                        let degree = connection.factors[factor].degree as u64;
                        let f = &line_value(&segment.factors[factor], &l)
                            / &Rational::from(segment.scales[0].pow(degree));
                        for _ in 0..power.unsigned_abs() {
                            value = if power > 0 { &value * &f } else { &value / &f };
                        }
                    }
                    p.rational(&value)
                }
                Radicand::Complex {
                    constant,
                    denominator,
                    ..
                } => {
                    let (re, im, degree) = segment.radicands[index].as_ref().unwrap();
                    let mut scale =
                        &constant.clone() / &Rational::from(segment.scales[0].pow(*degree as u64));
                    for &(factor, power) in denominator {
                        let degree = connection.factors[factor].degree as u64;
                        let f = &line_value(&segment.factors[factor], &l)
                            / &Rational::from(segment.scales[0].pow(degree));
                        for _ in 0..power {
                            scale = &scale / &f;
                        }
                    }
                    C::new(
                        p.rational(&(&line_value(re, &l) * &scale)).re,
                        p.rational(&(&line_value(im, &l) * &scale)).re,
                    )
                }
            };
            assert!(p.close(&value, &own, 80), "radicand {index}: {value} {own}");
            let principal = principal_sqrt(p, &value).unwrap();
            map.insert(Atom::var(root.symbol), principal.clone());
            root_values.push(principal);
        }
        let mut own = BTreeMap::<(usize, usize, usize), C>::new();
        for position in &connection.positions {
            let mut sum = p.zero();
            for index in position.terms.clone() {
                let term = &connection.terms[index];
                let numerator = &segment.numerators[index];
                let mut value = &term.constant.clone() * &line_value(&numerator.coefficients, &l);
                value = &value * &segment.scale_rational(&numerator.power);
                for &(factor, power) in &term.denominator {
                    let f = line_value(&segment.factors[factor], &l);
                    for _ in 0..power {
                        value = &value / &f;
                    }
                }
                let mut value = p.rational(&value);
                if term.imaginary {
                    value = C::new(p.neg(&value).im, value.re);
                }
                for &root in &connection.monomials[term.monomial] {
                    value = p.mul(&value, &root_values[root]);
                }
                sum = p.add(&sum, &value);
            }
            own.insert((position.order, position.row, position.column), sum);
        }
        for (order, matrix) in pulled.system.matrices.iter().enumerate() {
            for (row, values) in matrix.iter().enumerate() {
                for (column, value) in values.iter().enumerate() {
                    let expected = p.eval(value, &map).unwrap();
                    let actual = own
                        .get(&(order, row, column))
                        .cloned()
                        .unwrap_or_else(|| p.zero());
                    assert!(
                        p.close(&actual, &expected, 75),
                        "order {order} entry ({row}, {column}) at {l}: {actual} {expected}"
                    );
                    if expected != p.zero() {
                        nonzero += 1;
                    }
                }
            }
        }
    }
    assert!(nonzero > 0);
}

fn q(n: i64, d: i64) -> Rational {
    Rational::from((n, d))
}

#[test]
fn rational_entries_with_epsilon_orders() {
    let s = system(
        &["x", "y"],
        &[
            &[
                &["(1+eps)/(x-y) + eps^3*x", "y/(x^2+y)"],
                &["(2*x+3)/(x+y)^2*eps + 1/7", "-eps^2/(3*x)"],
            ],
            &[
                &["(eps-2)/(x-y)", "1/(x^2+y)^2"],
                &["(x-1)*(x+1)/(x+y)^2*eps", "1/(1-2*eps)/y"],
            ],
        ],
        &[],
    );
    check(
        &s,
        &[("x", q(3, 2)), ("y", q(1, 5))],
        &[("x", q(17, 7)), ("y", q(-11, 13))],
        4,
    );
    // A coordinate that does not move.
    check(
        &s,
        &[("x", q(3, 2)), ("y", q(1, 5))],
        &[("x", q(17, 7)), ("y", q(1, 5))],
        3,
    );
}

#[test]
fn entries_with_roots_and_imaginary_constants() {
    let s = system(
        &["x", "y"],
        &[
            &[
                &["1/(r*w)", "(1+2𝑖)*r/(x+3)"],
                &["r^3*w/(y*x^2) + eps*w", "1/(2+r)"],
            ],
            &[
                &["eps/(r+w)", "𝑖/(x+𝑖*y)"],
                &["(r*w-1)/(w-3*y)", "r^2/w^4 + w^5/r^3 + (1-𝑖)/7"],
            ],
        ],
        &[("r", "x-4"), ("w", "(x+y/2)/(3*y+1)")],
    );
    check(
        &s,
        &[("x", q(9, 2)), ("y", q(5, 4))],
        &[("x", q(37, 5)), ("y", q(21, 8))],
        3,
    );
    // Negative radicands.
    check(
        &s,
        &[("x", q(3, 2)), ("y", q(5, 4))],
        &[("x", q(7, 5)), ("y", q(19, 8))],
        2,
    );
}

#[test]
fn gaussian_radicands_and_rational_epsilon_dependence() {
    let s = system(
        &["x", "y"],
        &[
            &[
                &["r/(x*(1-eps*y))", "1/r^3"],
                &["eps*r^5/(x+1)", "(x+eps)/(y-eps)"],
            ],
            &[
                &["0", "r^2/(y+2)"],
                &["r^(-2)+r^(-1)", "1/(1+eps)^2/(x-3*eps)"],
            ],
        ],
        &[("r", "(x+𝑖*y/3)/(y+4)")],
    );
    check(
        &s,
        &[("x", q(9, 2)), ("y", q(5, 4))],
        &[("x", q(37, 5)), ("y", q(21, 8))],
        4,
    );
}

#[test]
fn a_root_relation_can_cancel_an_entry() {
    // r^2 - x vanishes under the root relation, and (r^2 - x) / (x - 1) with it.
    let s = system(
        &["x"],
        &[&[&["(r^2-x)/(x-1)", "1/(x-2)"], &["r/(r^2+1)", "(x^2-r^4)/r"]]],
        &[("r", "x")],
    );
    check(&s, &[("x", q(9, 2))], &[("x", q(37, 5))], 1);
}

#[test]
fn several_workers_give_the_same_connection() {
    let mut rows = Vec::new();
    for i in 0..12 {
        let mut row = Vec::new();
        for j in 0..12 {
            row.push(if (i * j) % 3 == 1 {
                format!("({i}+x)/(x+{j})^2*eps/(x*y+{i})")
            } else {
                "0".to_string()
            });
        }
        rows.push(row);
    }
    let s = AlgebraicKinematicSystem {
        epsilon: symbol("eps"),
        derivatives: ["x", "y"]
            .map(|v| {
                (
                    symbol(v),
                    rows.iter()
                        .map(|row| row.iter().map(|a| parse(a)).collect())
                        .collect(),
                )
            })
            .into_iter()
            .collect(),
        roots: Vec::new(),
    };
    let context = RunContext::default();
    let one = ExactConnection::new(&s, 2, 1, &context).unwrap();
    // Concurrent exact algebra needs a Symbolica licence.
    if LicenseManager::is_licensed() {
        let many = ExactConnection::new(&s, 2, 4, &context).unwrap();
        assert_eq!(format!("{one:?}"), format!("{many:?}"));
    }
    context.cancellation.cancel();
    assert!(matches!(
        ExactConnection::new(&s, 2, 1, &context),
        Err(Error::Cancelled)
    ));
}

#[test]
fn exact_taylor_shift() {
    let coefficients = [3, -5, 0, 7, 11].map(Integer::from).to_vec();
    let value = |coefficients: &[Integer], x: &Rational| line_value(coefficients, x);
    for (center, unit, bits) in [(0, 1, 0), (5, 3, 4), (-7, 1, 2), (13, 13, 6)] {
        let shifted = shifted(
            &coefficients,
            &Integer::from(center),
            &Integer::from(unit),
            bits,
        );
        for m in [q(0, 1), q(1, 1), q(-2, 3), q(5, 7)] {
            let l = &(&q(center, 1) + &(&q(unit, 1) * &m)) / &q(1 << bits, 1);
            let scale = Rational::from(Integer::from(1_i64 << bits).pow(4));
            assert_eq!(value(&shifted, &m), &scale * &value(&coefficients, &l));
        }
    }
    assert!(super::shifted(&[], &Integer::one(), &Integer::one(), 3).is_empty());
}

#[test]
fn paths_on_singular_surfaces_are_refused() {
    let s = system(&["x", "y"], &[&[&["1/(x-y)"]], &[&["1/(x-y)"]]], &[]);
    let connection = ExactConnection::new(&s, 1, 1, &RunContext::default()).unwrap();
    assert!(
        Segment::new(
            &connection,
            &[q(1, 1), q(1, 1)],
            &[q(2, 1), q(2, 1)],
            1,
            &RunContext::default()
        )
        .is_err()
    );
    let pole = system(&["x"], &[&[&["1/(x*eps)"]]], &[]);
    assert!(ExactConnection::new(&pole, 1, 1, &RunContext::default()).is_err());
}

/// Fix 1: the restriction to a complex segment with one denominator per
/// variable equals, entry by entry as exact Gaussian rationals, the one with
/// the common denominator of all coordinates, for a moving coordinate with
/// small denominators and a fixed one with the denominator `3 2^200`; a wrong
/// scale exponent is caught by the same comparison.
#[test]
fn per_variable_denominators_match_the_common_denominator_exactly() {
    let s = system(
        &["x", "y"],
        &[
            &[
                &["1/(x-y)", "x/(x^2+y+1)"],
                &["eps*y/(x+2*y-3)^2", "(x+eps)/(y-eps)"],
            ],
            &[&["0", "0"], &["0", "0"]],
        ],
        &[],
    );
    let orders = 2;
    let context = RunContext::default();
    let connection = ExactConnection::new(&s, orders, 1, &context).unwrap();
    let big = Rational::from(Integer::from(2).pow(200));
    let y = (&q(1, 3) + &(&q(3, 1) / &big), &q(5, 1) / &big);
    let start = [("x", (q(9, 2), q(1, 3))), ("y", y.clone())];
    let end = [("x", (q(37, 5), q(-2, 7))), ("y", y)];
    let ordered = |point: &[(&str, (Rational, Rational))]| {
        connection
            .variables
            .iter()
            .map(|variable| {
                point
                    .iter()
                    .find(|(name, _)| symbol(name) == *variable)
                    .unwrap()
                    .1
                    .clone()
            })
            .collect::<Vec<_>>()
    };
    let restrict = |common: bool| {
        Segment::new_gaussian_scaled(
            &connection,
            &ordered(&start),
            &ordered(&end),
            orders,
            common,
            &context,
        )
        .unwrap()
    };
    let per_variable = restrict(false);
    let common = restrict(true);
    assert_ne!(per_variable.scales, common.scales);
    // `i^imaginary constant prod_v q_v^(power_v) numerator(l) / prod factors(l)^n`.
    let entry = |segment: &Segment<'_>, terms: std::ops::Range<usize>, l: &Rational| {
        let (mut re, mut im) = (Rational::zero(), Rational::zero());
        for index in terms {
            let term = &connection.terms[index];
            let numerator = &segment.numerators[index];
            if numerator.coefficients.is_empty() && numerator.imaginary.is_empty() {
                continue;
            }
            let mut factor = &term.constant.clone() * &segment.scale_rational(&numerator.power);
            for &(f, power) in &term.denominator {
                let value = line_value(&segment.factors[f], l);
                for _ in 0..power {
                    factor = &factor / &value;
                }
            }
            let a = &factor * &line_value(&numerator.coefficients, l);
            let b = &factor * &line_value(&numerator.imaginary, l);
            let (a, b) = if term.imaginary {
                (&Rational::zero() - &b, a)
            } else {
                (a, b)
            };
            re = &re + &a;
            im = &im + &b;
        }
        (re, im)
    };
    let points = [(0, 1), (1, 3), (5, 7), (1, 1)].map(Rational::from);
    let mut compared = 0;
    for l in &points {
        for position in &connection.positions {
            if position.order >= orders {
                continue;
            }
            let a = entry(&per_variable, position.terms.clone(), l);
            let b = entry(&common, position.terms.clone(), l);
            assert_eq!(
                a, b,
                "entry ({}, {}, {}) at {l}",
                position.order, position.row, position.column
            );
            if !a.0.is_zero() || !a.1.is_zero() {
                compared += 1;
            }
        }
    }
    assert!(compared > 0);
    // The per-variable restriction has the smaller integers.
    let bits = |segment: &Segment<'_>| {
        segment
            .numerators
            .iter()
            .flat_map(|n| n.coefficients.iter().chain(&n.imaginary))
            .map(|c| c.significant_bits() as u64)
            .sum::<u64>()
    };
    assert!(bits(&per_variable) < bits(&common));
    // Negative control: one wrong scale exponent changes an entry.
    let mut wrong = restrict(false);
    let index = wrong
        .numerators
        .iter()
        .position(|n| !n.coefficients.is_empty() && !n.power.is_empty())
        .unwrap();
    wrong.numerators[index].power[0] += 1;
    let position = connection
        .positions
        .iter()
        .find(|position| position.terms.contains(&index))
        .unwrap();
    assert!(
        points
            .iter()
            .any(|l| entry(&wrong, position.terms.clone(), l)
                != entry(&per_variable, position.terms.clone(), l))
    );
}
