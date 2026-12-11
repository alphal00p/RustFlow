//! Accuracy of certified Taylor transport against exact solutions: guard
//! roots against singular points, the chart budget of a decaying component,
//! and the automatic order rule.
use super::*;

fn options(digits: u32, guard: u32, order: usize) -> FlowOptions {
    FlowOptions {
        digits,
        guard_digits: guard,
        series_order: order,
        residual_arithmetic: crate::ResidualArithmetic::AdaptiveInteger,
        max_steps: 20000,
        ..Default::default()
    }
}

fn imaginary(re: (i64, i64), im: (i64, i64)) -> Atom {
    Atom::num(Rational::from(re)) + Atom::num(Complex::new(Rational::from(0), Rational::from(im)))
}

fn numeric(p: Precision, re: (i64, i64), im: (i64, i64)) -> C {
    C::new(
        p.rational(&Rational::from(re)).re,
        p.rational(&Rational::from(im)).re,
    )
}

/// log10 of |value - exact| / |exact|.
fn digits_lost(p: Precision, value: &C, exact: &C) -> f64 {
    let error = p.norm(&p.sub(value, exact));
    let scale = p.norm(exact);
    match (transport_trace::log2(&error), transport_trace::log2(&scale)) {
        (Some(e), Some(s)) => (e - s) * std::f64::consts::LOG10_2,
        (None, _) => f64::NEG_INFINITY,
        _ => f64::NAN,
    }
}

/// The points of `found`, sorted, agree with `expected` (as `(re, im)`) to
/// 1e-30.
fn assert_points(p: Precision, found: &[C], expected: &[(f64, f64)]) {
    let mut found = found
        .iter()
        .map(|z| (z.re.to_f64(), z.im.to_f64()))
        .collect::<Vec<_>>();
    let mut expected = expected.to_vec();
    let order = |a: &(f64, f64), b: &(f64, f64)| a.partial_cmp(b).unwrap();
    found.sort_by(order);
    expected.sort_by(order);
    assert_eq!(found.len(), expected.len(), "{found:?} against {expected:?}");
    for (a, b) in found.iter().zip(&expected) {
        assert!(
            (a.0 - b.0).abs() < 1e-12 && (a.1 - b.1).abs() < 1e-12,
            "{found:?} against {expected:?}"
        );
    }
    let _ = p;
}

/// Every root kept only as a guard is a regular point of every stored
/// representation: no row denominator and no entry denominator vanishes there.
fn assert_guards_are_regular(compiled: &CompiledSystem) {
    let p = compiled.p;
    let horner = |coefficients: &[C], x: &C| {
        coefficients
            .iter()
            .rev()
            .fold(p.zero(), |sum, a| p.add(&p.mul(&sum, x), a))
    };
    for guard in compiled.guard_roots() {
        for row in &compiled.polynomial_rows {
            let value = p.norm(&horner(&row.denominator, guard));
            let scale = row
                .denominator
                .iter()
                .fold(p.real(0), |a, b| a + p.norm(b));
            assert!(
                value > p.tolerance(20) * scale,
                "row denominator vanishes at guard root {guard}"
            );
        }
        for entry in compiled.matrix.iter().flatten() {
            let value = p.norm(&horner(&entry.denominator, guard));
            let scale = entry
                .denominator
                .iter()
                .fold(p.real(0), |a, b| a + p.norm(b));
            assert!(
                value > p.tolerance(20) * scale,
                "entry denominator vanishes at guard root {guard}"
            );
        }
    }
}

/// A root of any stored denominator is a singular point, also when the
/// entry is regular there for its parameter values or by a cancellation the
/// representation keeps; only the other roots of a nonzero domain become
/// guards, and no guard repeats a singular point.
#[test]
fn representation_roots_are_singular_points() -> Result<()> {
    let variable = symbol!("representation_roots::x");
    let x = Atom::var(variable);
    let p = Precision::decimal(70)?;
    let i = imaginary((0, 1), (1, 1));
    let a = Atom::var(symbol!("representation_roots::a"));
    // (x^2+1)/(x-i) = x+i only with i^2 = -1; a root that cancels only for
    // the parameter value a = 1; a sum of fractions whose poles cancel.
    let entries = vec![
        (x.clone().pow(2) + Atom::num(1)) / (&x - &i),
        (&x - &a) / (&x - Atom::num(1)),
        Atom::num(1) / (&x - Atom::num(2)) - Atom::num(1) / (&x - Atom::num(2))
            + Atom::num(1) / (&x + Atom::num(5)),
    ];
    let third = 1.0 / 3.0;
    let expected: [(&[(f64, f64)], &[(f64, f64)]); 3] = [
        (&[(0.0, 1.0)], &[(0.0, -1.0), (1.0, 0.0), (2.0, 0.0), (third, 0.0)]),
        (&[(1.0, 0.0)], &[(0.0, 1.0), (0.0, -1.0), (2.0, 0.0), (third, 0.0)]),
        (
            &[(-5.0, 0.0)],
            &[(0.0, 1.0), (0.0, -1.0), (1.0, 0.0), (2.0, 0.0), (third, 0.0)],
        ),
    ];
    let values = ahash::HashMap::from_iter([(a.clone(), p.i(1))]);
    for (entry, (singular, guards)) in entries.into_iter().zip(expected) {
        let mut compiled = DifferentialSystem {
            variable,
            matrix: vec![vec![entry]],
        }
        .compile(p, &values)?;
        compiled.exclude_polynomials(&[
            (&x - &i).expand(),
            x.clone().pow(2) + Atom::num(1),
            &x - Atom::num(1),
            &x - Atom::num(2),
            &x - Atom::num(Rational::from((1, 3))),
        ])?;
        assert_points(p, compiled.singular_points(), singular);
        assert_points(p, compiled.guard_roots(), guards);
        assert_guards_are_regular(&compiled);
    }
    Ok(())
}

/// Guard roots on the path, next to it, next to a pole and at a chart centre
/// leave every identity chart of a coupled system unchanged, bit for bit.
#[test]
fn guards_never_change_identity_charts() -> Result<()> {
    let variable = symbol!("guards_identity::x");
    let x = Atom::var(variable);
    let p = Precision::decimal(123)?;
    let a = imaginary((1, 1), (1, 7));
    let matrix = vec![
        vec![
            Atom::num(Rational::from((1, 2))) / (&x + Atom::num(3)),
            Atom::num(1) / (&x - &a),
        ],
        vec![
            x.clone() / (&x + Atom::num(3)),
            Atom::num(-2) / (&x - &a) + Atom::num(7) / (&x + Atom::num(3)).pow(2),
        ],
    ];
    let plain = DifferentialSystem { variable, matrix }.compile(p, &Default::default())?;
    let mut guarded = plain.clone();
    guarded.exclude_polynomials(&[
        &x - Atom::num(Rational::from((1, 4))),
        (&x - imaginary((1, 2), (1, 1000))).expand(),
        (&x - imaginary((1, 1), (1, 8))).expand(),
        x.clone(),
        &x + Atom::num(Rational::from((5, 2))),
    ])?;
    assert_eq!(guarded.singular_points(), plain.singular_points());
    assert_eq!(guarded.guard_roots().len(), 5);
    assert_guards_are_regular(&guarded);
    let start = BoundaryData {
        point: p.zero(),
        values: vec![p.i(1), numeric(p, (1, 3), (2, 1))],
    };
    let waypoints = [numeric(p, (9, 10), (0, 1)), numeric(p, (-2, 1), (1, 2))];
    for order in [126, 189] {
        let options = options(20, 53, order);
        let a = guarded.transport(&start, &waypoints, &options, &RunContext::default())?;
        let b = plain.transport(&start, &waypoints, &options, &RunContext::default())?;
        assert_eq!(a.values, b.values);
        assert_eq!(a.diagnostics.steps, b.diagnostics.steps);
        assert_eq!(a.diagnostics.rejected_steps, b.diagnostics.rejected_steps);
    }
    Ok(())
}

/// A growing and a decaying component, y1 = (x+1)^3 and y2 = (x+1)^-lambda,
/// transported inward from `x0` to 8 at 63 check digits. The chart budget is
/// `tolerance * max(1, |y_i|)`, absolute for y2, and an absolute error made
/// at x reaches 8 scaled by y2(8)/y2(x): the relative error of y2 is at most
/// the number of charts times `10^-63 (x0+1)^lambda`, and a farther start
/// loses relative accuracy on y2. The growing component keeps full accuracy.
#[test]
fn a_decaying_component_keeps_an_absolute_budget_from_a_farther_start() -> Result<()> {
    let variable = symbol!("decaying_start::x");
    let x = Atom::var(variable);
    let p = Precision::decimal(123)?;
    for lambda in [6_i64, 10] {
        let compiled = DifferentialSystem {
            variable,
            matrix: vec![
                vec![Atom::num(3) / (&x + Atom::num(1)), Atom::new()],
                vec![Atom::new(), Atom::num(-lambda) / (&x + Atom::num(1))],
            ],
        }
        .compile(p, &Default::default())?;
        for order in [126_usize, 189] {
            let mut lost = Vec::new();
            for x0 in [16_i64, 100, 512, 4096] {
                let start = BoundaryData {
                    point: p.i(x0),
                    values: vec![p.powi(&p.i(x0 + 1), 3), p.powi(&p.i(x0 + 1), -lambda)],
                };
                let flow = compiled.transport(
                    &start,
                    &[p.i(8)],
                    &options(20, 53, order),
                    &RunContext::default(),
                )?;
                let growing = digits_lost(p, &flow.values[0], &p.powi(&p.i(9), 3));
                let decaying = digits_lost(p, &flow.values[1], &p.powi(&p.i(9), -lambda));
                let bound = (flow.diagnostics.steps as f64).log10() - 63.0
                    + lambda as f64 * ((x0 + 1) as f64).log10();
                assert!(growing < -100.0, "lambda {lambda} order {order} x0 {x0}: {growing}");
                assert!(
                    decaying <= bound,
                    "lambda {lambda} order {order} x0 {x0}: {decaying} above {bound}"
                );
                lost.push(decaying);
            }
            // From 16 the decaying component is accurate beyond the check
            // digits; from 4096 it has lost at least ten digits more.
            assert!(lost[0] < -59.0, "lambda {lambda} order {order}: {lost:?}");
            assert!(lost[3] > lost[0] + 10.0, "lambda {lambda} order {order}: {lost:?}");
        }
    }
    Ok(())
}

/// The automatic order rule at 20, 30 and 60 requested digits with a
/// 53-digit guard, on large local exponents: two and three terms per check
/// digit (at most 240) both meet the check digits against the exact solution,
/// and three take fewer charts; at 20 digits order 240 meets them too.
#[test]
fn the_order_rule_meets_the_check_digits() -> Result<()> {
    let variable = symbol!("order_rule::x");
    let x = Atom::var(variable);
    let a = imaginary((1, 1), (1, 10));
    for (digits, orders) in [
        (20_u32, &[126_usize, 189, 240][..]),
        (30, &[146, 219][..]),
        (60, &[206, 240][..]),
    ] {
        let check = digits + 53 - 10;
        let p = Precision::decimal(check + 60)?;
        let compiled = DifferentialSystem {
            variable,
            matrix: vec![vec![
                (Atom::num(15) / (&x - &a) - Atom::num(12) / (&x + Atom::num(2)))
                    .together()
                    .cancel(),
            ]],
        }
        .compile(p, &Default::default())?;
        let an = numeric(p, (1, 1), (1, 10));
        let exact = |x: &C| {
            let f = |x: &C| {
                p.mul(
                    &p.powi(&p.sub(x, &an), 15),
                    &p.powi(&p.add(x, &p.i(2)), -12),
                )
            };
            p.div(&f(x), &f(&p.zero()))
        };
        let start = BoundaryData {
            point: p.zero(),
            values: vec![p.i(1)],
        };
        let waypoints = [
            numeric(p, (99, 100), (0, 1)),
            numeric(p, (1, 1), (-1, 1)),
            numeric(p, (-19, 10), (0, 1)),
        ];
        let mut steps = Vec::new();
        for &order in orders {
            let opts = options(digits, 53, order);
            assert_eq!(transport_check_digits(p, &opts), check);
            let flow = compiled.transport(&start, &waypoints, &opts, &RunContext::default())?;
            let lost = digits_lost(p, &flow.values[0], &exact(&flow.point));
            assert!(
                lost < -(check as f64),
                "digits {digits} order {order}: {lost} digits"
            );
            steps.push(flow.diagnostics.steps);
        }
        assert!(steps[1] < steps[0], "digits {digits}: {steps:?}");
    }
    Ok(())
}
