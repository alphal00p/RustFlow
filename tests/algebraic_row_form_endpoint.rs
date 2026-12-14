//! The row-form recurrence of multiprecision charts, `AlgebraicKernel::regular_endpoint`,
//! per-variable denominators of coordinates that a path holds fixed, and negative
//! controls of each.
//!
//! Every result is compared with a closed form, or with the same transport in the
//! dense recurrence of a fixed-size arithmetic.
use std::collections::BTreeMap;
use symbolica::domains::float::Float;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, KernelRequest, KernelSolution,
};
use symbolica_amflow::{ComplexFloat as C, Error, FlowOptions, Precision, RunContext};

const NAMESPACE: &str = "row_form_endpoint";
/// Bits of the references.
const P: Precision = Precision { bits: 900 };

fn atom(text: &str) -> Atom {
    Atom::parse(text, NAMESPACE, Default::default()).unwrap()
}

fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => unreachable!(),
    }
}

fn point(values: &[(&str, &str)]) -> BTreeMap<Symbol, Atom> {
    values
        .iter()
        .map(|(name, value)| (symbol(name), atom(value)))
        .collect()
}

fn system(matrices: &[(&str, &[&[&str]])]) -> AlgebraicKinematicSystem {
    AlgebraicKinematicSystem {
        epsilon: symbol("eps"),
        derivatives: matrices
            .iter()
            .map(|(variable, rows)| {
                (
                    symbol(variable),
                    rows.iter()
                        .map(|row| row.iter().map(|a| atom(a)).collect())
                        .collect(),
                )
            })
            .collect(),
        roots: Vec::new(),
    }
}

fn kernel(system: &AlgebraicKinematicSystem) -> AlgebraicKernel {
    AlgebraicKernel::new(system, 1, 1, &RunContext::default()).unwrap()
}

fn ratio(n: i64, d: i64) -> C {
    P.rational(&Rational::from((n, d)))
}

/// `|a - b| / max(1, |b|)` in binary64.
fn deviation(a: &C, b: &C) -> f64 {
    let scale = P.norm(b).to_f64().max(1.0);
    P.norm(&P.sub(a, b)).to_f64() / scale
}

/// `(3 + 5 i) / 2^600`: a regulator value with a large dyadic denominator.
fn regulator() -> C {
    let mut value = P.complex(3, 5);
    for _ in 0..600 {
        value = P.scale(&value, 1, 2);
    }
    value
}
const REGULATOR: &str = "(3+5*𝑖)/2^600";

/// `Y1 = (x + 2 + e)^3`, `Y2 = Y1 / (x + 5)`, with `e` a second coordinate that
/// every path holds fixed (a zero derivative matrix). `numerator` is the
/// numerator of the first entry: 3 for the system of the closed form.
fn cubic(numerator: i64) -> AlgebraicKinematicSystem {
    let first = format!("{numerator}/(x+2+e)");
    system(&[
        (
            "x",
            &[&[first.as_str(), "0"], &["3/((x+2+e)*(x+5))", "-1/(x+5)"]],
        ),
        ("e", &[&["0", "0"], &["0", "0"]]),
    ])
}

fn cubic_values(x: &C) -> Vec<C> {
    let base = P.add(&P.add(x, &ratio(2, 1)), &regulator());
    let y1 = P.mul(&P.mul(&base, &base), &base);
    let y2 = P.div(&y1, &P.add(x, &ratio(5, 1)));
    vec![y1, y2]
}

fn transport(
    kernel: &AlgebraicKernel,
    start: &BTreeMap<Symbol, Atom>,
    end: &BTreeMap<Symbol, Atom>,
    values: &[C],
    relative_boundary_error: f64,
    digits: (u32, u32),
) -> symbolica_amflow::Result<KernelSolution> {
    let coefficients = vec![values.to_vec()];
    let errors = vec![
        values
            .iter()
            .map(|v| Float::with_val(64, P.norm(v).to_f64() * relative_boundary_error))
            .collect::<Vec<_>>(),
    ];
    kernel.transport(
        &KernelRequest::new(start, end, None, &coefficients, &errors, 300)
            .with_complete_errors(true),
        &FlowOptions {
            digits: digits.0,
            guard_digits: digits.1,
            series_order: 120,
            ..Default::default()
        },
        &RunContext::default(),
    )
}

/// Beyond 508 bits every chart forms its solution from the row form of the
/// connection; the result matches the closed form and the dense recurrence of
/// a fixed-size arithmetic. The regulator `e` has a denominator `2^600` and is
/// restricted with its own denominator.
#[test]
fn multiprecision_charts_use_the_row_form_and_match_the_dense_recurrence() {
    let kernel = kernel(&cubic(3));
    let start = point(&[("x", "1"), ("e", REGULATOR)]);
    let end = point(&[("x", "3+𝑖/2"), ("e", REGULATOR)]);
    let x_end = P.parse("3", "0.5").unwrap();
    let values = cubic_values(&ratio(1, 1));
    let exact = cubic_values(&x_end);

    let wide = transport(&kernel, &start, &end, &values, 0.0, (160, 10)).unwrap();
    assert!(wide.diagnostics.working_bits > 508);
    assert!(wide.diagnostics.row_form_expansions > 0);
    assert_eq!(wide.diagnostics.row_form_fallbacks, 0);
    for (value, expected) in wide.coefficients[0].iter().zip(&exact) {
        assert!(deviation(value, expected) < 1e-160, "{value} {expected}");
    }

    // The same transport in a fixed-size arithmetic, with the dense recurrence.
    let narrow = transport(&kernel, &start, &end, &values, 0.0, (110, 10)).unwrap();
    assert!(narrow.diagnostics.working_bits <= 508);
    assert_eq!(narrow.diagnostics.row_form_expansions, 0);
    for ((a, b), expected) in narrow.coefficients[0]
        .iter()
        .zip(&wide.coefficients[0])
        .zip(&exact)
    {
        assert!(deviation(a, b) < 1e-110, "{a} {b}");
        assert!(deviation(a, expected) < 1e-110);
    }
}

/// NC1 analogue: one numerator changed by one gives other connection bytes and
/// a transport that misses the closed form by far more than its error estimate.
#[test]
fn a_perturbed_entry_is_detected_in_the_bytes_and_in_the_values() {
    let context = RunContext::default();
    let key = b"row-form-endpoint".to_vec();
    let bytes = |system: &AlgebraicKinematicSystem| {
        system
            .prepare_connection(0, 1, &context)
            .unwrap()
            .to_bytes(&key)
            .unwrap()
    };
    assert_ne!(bytes(&cubic(3)), bytes(&cubic(4)));
    let start = point(&[("x", "1"), ("e", REGULATOR)]);
    let end = point(&[("x", "3+𝑖/2"), ("e", REGULATOR)]);
    let exact = cubic_values(&P.parse("3", "0.5").unwrap());
    let perturbed = transport(
        &kernel(&cubic(4)),
        &start,
        &end,
        &cubic_values(&ratio(1, 1)),
        0.0,
        (30, 10),
    )
    .unwrap();
    let reported = perturbed.errors[0][0].to_f64();
    let missed = P
        .norm(&P.sub(&perturbed.coefficients[0][0], &exact[0]))
        .to_f64();
    assert!(missed > 1e6 * reported.max(1e-300), "{missed} {reported}");
}

/// NC2 analogue: a low precision is reported, and an uncertain boundary carries
/// its error into the result.
#[test]
fn low_precision_and_boundary_uncertainty_are_reported() {
    let kernel = kernel(&cubic(3));
    let start = point(&[("x", "1"), ("e", REGULATOR)]);
    let end = point(&[("x", "3+𝑖/2"), ("e", REGULATOR)]);
    let values = cubic_values(&ratio(1, 1));
    let exact = cubic_values(&P.parse("3", "0.5").unwrap());
    let low = transport(&kernel, &start, &end, &values, 0.0, (16, 4)).unwrap();
    for ((value, error), expected) in low.coefficients[0].iter().zip(&low.errors[0]).zip(&exact) {
        let missed = P.norm(&P.sub(value, expected)).to_f64();
        assert!(missed <= error.to_f64(), "{missed} {error}");
        assert!(deviation(value, expected) < 1e-15);
    }
    let uncertain = transport(&kernel, &start, &end, &values, 1e-100, (90, 10)).unwrap();
    for ((value, error), expected) in uncertain.coefficients[0]
        .iter()
        .zip(&uncertain.errors[0])
        .zip(&exact)
    {
        assert!(
            error.to_f64() > 1e-102 * P.norm(expected).to_f64(),
            "{error}"
        );
        assert!(P.norm(&P.sub(value, expected)).to_f64() <= error.to_f64());
    }
    // More digits than the boundary holds are refused.
    let refused = transport(&kernel, &start, &end, &values, 1e-100, (160, 10));
    assert!(matches!(refused, Err(Error::Accuracy(_))), "{refused:?}");
}

/// NC3 analogue: damaged, truncated and foreign-key connection bytes are refused.
#[test]
fn damaged_connection_bytes_are_refused() {
    let context = RunContext::default();
    let system = cubic(3);
    let prepared = system.prepare_connection(0, 1, &context).unwrap();
    let signature = prepared.signature();
    let key = b"row-form-endpoint".to_vec();
    let bytes = prepared.to_bytes(&key).unwrap();
    let load = |bytes: &[u8], key: &[u8]| {
        symbolica_amflow::algebraic::PreparedAlgebraicConnection::from_bytes(bytes, &signature, key)
    };
    assert!(load(&bytes, &key).is_ok());
    let mut flipped = bytes.clone();
    let middle = flipped.len() / 2;
    flipped[middle] ^= 0x10;
    assert!(matches!(load(&flipped, &key), Err(Error::Cache(_))));
    assert!(matches!(
        load(&bytes[..bytes.len() - 7], &key),
        Err(Error::Cache(_))
    ));
    assert!(matches!(load(&bytes, b"another key"), Err(Error::Cache(_))));
}

/// `y' = (a/x)(y - k) + u`, `u' = -u/(1 + x)`, `w' = 0` with `a = 1/3`,
/// `k = 2/7` and `w = 1`: the solution holomorphic at the regular singular
/// point `x = 0` is `y = k + sum_n (-1)^n x^(n+1) / (n + 1 - a)`,
/// `u = 1/(1 + x)`; `x^a` solves the homogeneous equation of `y`.
fn regular_system() -> AlgebraicKinematicSystem {
    system(&[(
        "x",
        &[
            &["1/(3*x)", "1", "-2/(21*x)"],
            &["0", "-1/(1+x)", "0"],
            &["0", "0", "0"],
        ],
    )])
}

fn regular_values(x: &C) -> Vec<C> {
    let mut y = ratio(2, 7);
    let mut power = x.clone();
    for n in 0..4000_i64 {
        let term = P.scale(&power, 3, 3 * n + 2);
        let term = if n % 2 == 0 { term } else { P.neg(&term) };
        y = P.add(&y, &term);
        if P.norm(&term).to_f64() < 1e-300 && n > 50 && P.norm(&power).to_f64() < 1e-290 {
            break;
        }
        power = P.mul(&power, x);
    }
    vec![y, P.div(&ratio(1, 1), &P.add(&ratio(1, 1), x)), ratio(1, 1)]
}

/// Fix 2: the regular part continued to the singular end point matches the
/// closed form there.
#[test]
fn regular_endpoint_matches_the_closed_form_at_a_regular_singular_point() {
    let kernel = kernel(&regular_system());
    let source = point(&[("x", "1/2-𝑖/4")]);
    let origin = point(&[("x", "0")]);
    let x0 = P.parse("0.5", "-0.25").unwrap();
    let p = Precision { bits: 600 };
    let result = kernel
        .regular_endpoint(
            &source,
            &origin,
            &[regular_values(&x0)],
            p,
            480,
            &RunContext::default(),
        )
        .unwrap();
    let expected = [ratio(2, 7), ratio(1, 1), ratio(1, 1)];
    for (value, expected) in result.values[0].iter().zip(&expected) {
        assert!(deviation(value, expected) < 1e-170, "{value} {expected}");
    }
    assert!(result.convergence_ratio < 1.0);
    assert!(result.tail_error <= 2f64.powi(-600));
    assert!(result.tail_error_log2 <= -600.0);
    assert!(result.midpoint_defect <= 2f64.powi(-600));
    // Uncertain coefficients. The perturbed coefficients (1 + delta) times
    // those of the regular solution are again those of a regular solution (the
    // system is linear). Toward the singular end point the carried majorant
    // does not separate the regular solutions from x^(1/3): it is unbounded
    // there. At a regular destination it bounds the actual deviation (here by
    // some 1e-20 for 3e-60 at the source: it neglects all cancellations).
    let factor = P.add(&ratio(1, 1), &P.parse("1e-60", "-2e-61").unwrap());
    let values = regular_values(&x0)
        .iter()
        .map(|value| P.mul(value, &factor))
        .collect::<Vec<_>>();
    let errors = vec![Float::with_val(64, 3e-60); 3];
    let uncertain = |destination: &BTreeMap<Symbol, Atom>| {
        kernel
            .regular_endpoint_with_errors(
                &source,
                destination,
                &[values.clone()],
                &[errors.clone()],
                p,
                480,
                &RunContext::default(),
            )
            .unwrap()
    };
    let singular = uncertain(&origin);
    assert!(singular.errors[0].iter().any(|error| error.is_infinite()));
    let middle = uncertain(&point(&[("x", "1/4-𝑖/8")]));
    let x1 = P.parse("0.25", "-0.125").unwrap();
    let exact = regular_values(&x1);
    for ((value, expected), error) in middle.values[0].iter().zip(&exact).zip(&middle.errors[0]) {
        let actual = P.norm(&P.sub(value, expected)).to_f64();
        assert!(actual <= *error, "{actual:e} > {error:e}");
        // A majorant without cancellations: finite, but far from tight.
        assert!(error.is_finite(), "{error:e}");
    }
    assert!(P.norm(&P.sub(&middle.values[0][1], &exact[1])).to_f64() > 1e-62);
    // Nearer than the singular point, the coefficients of the faster
    // components reach the floor of the rounding before the last quarter.
    assert!(middle.floor_limited > 0);
    assert!(middle.tail_error_log2 <= -600.0);
}

/// NC4: a solution with a singular component at the end point, and a singular
/// point nearer than the end point, are refused.
#[test]
fn regular_endpoint_refuses_singular_components_and_nearer_singular_points() {
    let kernel = kernel(&regular_system());
    let origin = point(&[("x", "0")]);
    let p = Precision { bits: 600 };
    let x0 = P.parse("0.5", "-0.25").unwrap();
    let mut values = regular_values(&x0);
    values[0] = P.add(&values[0], &P.pow(&x0, &ratio(1, 3)));
    let singular = kernel.regular_endpoint(
        &point(&[("x", "1/2-𝑖/4")]),
        &origin,
        &[values],
        p,
        480,
        &RunContext::default(),
    );
    assert!(matches!(singular, Err(Error::Accuracy(_))), "{singular:?}");

    // x = -1 is nearer to the source than the end point.
    let x1 = P.parse("-0.75", "0.125").unwrap();
    let nearer = kernel.regular_endpoint(
        &point(&[("x", "-3/4+𝑖/8")]),
        &origin,
        &[regular_values(&x1)],
        p,
        480,
        &RunContext::default(),
    );
    assert!(matches!(nearer, Err(Error::Accuracy(_))), "{nearer:?}");
}

/// `y' = (-2/x) y + (2c/x - c/(1 + x)) u + (b/x^2 + 2k/x) w`,
/// `z' = (-5/(3x)) (z - w)`, `u' = -u/(1 + x)`, `w' = 0` with `c = 1/3`,
/// `b = -7/4`, `k = 2/7` and `w = 1`: `y = a/x^2 + b/x + k + c/(1 + x)` for any
/// `a` (`x^-2` solves the homogeneous equation of `y`), with the constant term
/// `k + c = 13/21` at the regular singular point `x = 0`; `z = 1` there, and
/// `x^(-5/3)` solves the homogeneous equation of `z`.
fn pole_system() -> AlgebraicKinematicSystem {
    system(&[(
        "x",
        &[
            &["-2/x", "0", "2/(3*x)-1/(3*(1+x))", "-7/(4*x^2)+4/(7*x)"],
            &["0", "-5/(3*x)", "0", "5/(3*x)"],
            &["0", "0", "-1/(1+x)", "0"],
            &["0", "0", "0", "0"],
        ],
    )])
}

/// The solution of [`pole_system`] with the coefficients `a` of `x^-2` and
/// `b` of `x^-1` in `y`.
fn pole_values(x: &C, a: &C, b: &C) -> Vec<C> {
    let one = ratio(1, 1);
    let u = P.div(&one, &P.add(&one, x));
    let mut y = P.add(&ratio(2, 7), &P.scale(&u, 1, 3));
    y = P.add(&y, &P.div(b, x));
    y = P.add(&y, &P.div(a, &P.mul(x, x)));
    vec![y, one.clone(), u, one]
}

/// G1: the constant term of the Laurent expansion at a regular singular point,
/// for a double and a simple pole, matches the closed form; the pole
/// coefficients are those in `s`, with `x = s x_source`. Values at the source
/// without the term `b/x` (which the system fixes) are those of the solution
/// with `a = -b x_source`: a double pole, with the same constant term. Without
/// a pole the result is that of `regular_endpoint`, to the last bit.
#[test]
fn laurent_endpoint_matches_the_closed_form_of_double_and_simple_poles() {
    let kernel = kernel(&pole_system());
    let source = point(&[("x", "1/2-𝑖/4")]);
    let origin = point(&[("x", "0")]);
    let x0 = P.parse("0.5", "-0.25").unwrap();
    let p = Precision { bits: 600 };
    let expected = [ratio(13, 21), ratio(1, 1), ratio(1, 1), ratio(1, 1)];
    let laurent = |values: Vec<C>, max_pole_order: usize| {
        kernel.laurent_endpoint(
            &source,
            &origin,
            &[values],
            &[],
            p,
            480,
            max_pole_order,
            &RunContext::default(),
        )
    };
    let (a, b) = (ratio(3, 5), ratio(-7, 4));
    let zero = ratio(0, 1);
    // (a, b) of the values at the source, (a, b) of the solution through them.
    for (input, (a, b), pole_order) in [
        ((a.clone(), b.clone()), (a.clone(), b.clone()), 2),
        ((zero.clone(), b.clone()), (zero.clone(), b.clone()), 1),
        (
            (zero.clone(), zero.clone()),
            (P.neg(&P.mul(&b, &x0)), b.clone()),
            2,
        ),
    ] {
        let result = laurent(pole_values(&x0, &input.0, &input.1), 4).unwrap();
        // The pole order of each value: only y has a pole.
        assert_eq!(result.pole_order, pole_order);
        assert_eq!(result.pole_orders, vec![vec![pole_order, 0, 0, 0]]);
        assert!(result.unconverged.is_empty());
        for ((value, expected), error) in result.values[0]
            .iter()
            .zip(&expected)
            .zip(&result.series_errors[0])
        {
            assert!(deviation(value, expected) < 1e-170, "{value} {expected}");
            let actual = P.norm(&P.sub(value, expected)).to_f64();
            assert!(actual <= *error, "{actual:e} > {error:e}");
            assert!(*error < 1e-170, "{error:e}");
        }
        // Exact coefficients: the errors are those of the series.
        assert_eq!(result.errors, result.series_errors);
        assert!(result.tail_error_log2 <= -600.0);
        assert!(result.midpoint_defect <= 2f64.powi(-600));
        // In s: a/x0^2 s^-2 + b/x0 s^-1; the other components have no pole.
        let in_s = [P.div(&b, &x0), P.div(&a, &P.mul(&x0, &x0))];
        assert_eq!(result.poles.len(), pole_order);
        for (i, pole) in result.poles.iter().enumerate() {
            assert!(deviation(&pole[0][0], &in_s[i]) < 1e-170, "{}", pole[0][0]);
            for value in &pole[0][1..] {
                assert_eq!(P.norm(value).to_f64(), 0.0, "{value}");
            }
        }
    }
    // Without a pole (the system of the regular end point, whose homogeneous
    // solution x^(1/3) does not grow), the result of regular_endpoint, to the
    // last bit.
    let regular_kernel =
        AlgebraicKernel::new(&regular_system(), 1, 1, &RunContext::default()).unwrap();
    let holomorphic = regular_values(&x0);
    let regular = regular_kernel
        .regular_endpoint(
            &source,
            &origin,
            &[holomorphic.clone()],
            p,
            480,
            &RunContext::default(),
        )
        .unwrap();
    let laurent_regular = regular_kernel
        .laurent_endpoint(
            &source,
            &origin,
            &[holomorphic],
            &[],
            p,
            480,
            4,
            &RunContext::default(),
        )
        .unwrap();
    assert_eq!(laurent_regular.pole_orders, vec![vec![0, 0, 0]]);
    for (a, b) in regular.values[0].iter().zip(&laurent_regular.values[0]) {
        assert_eq!(P.norm(&P.sub(a, b)).to_f64(), 0.0);
    }
    assert_eq!(regular.errors, laurent_regular.errors);
    assert_eq!(regular.tail_error_log2, laurent_regular.tail_error_log2);
    // regular_endpoint refuses the double pole.
    let refused = kernel.regular_endpoint(
        &source,
        &origin,
        &[pole_values(&x0, &a, &b)],
        p,
        480,
        &RunContext::default(),
    );
    assert!(matches!(refused, Err(Error::Accuracy(_))), "{refused:?}");
}

/// NC4 of the Laurent end point: a non-integer exponent, a pole of a higher
/// order than allowed and a singular point nearer than the end point are
/// refused, each next to an accepted input of the same kind.
#[test]
fn laurent_endpoint_refuses_non_integer_exponents_higher_poles_and_nearer_singular_points() {
    let kernel = kernel(&pole_system());
    let source = point(&[("x", "1/2-𝑖/4")]);
    let origin = point(&[("x", "0")]);
    let x0 = P.parse("0.5", "-0.25").unwrap();
    let p = Precision { bits: 600 };
    let laurent = |source: &BTreeMap<Symbol, Atom>, values: Vec<C>, max_pole_order: usize| {
        kernel.laurent_endpoint(
            source,
            &origin,
            &[values],
            &[],
            p,
            480,
            max_pole_order,
            &RunContext::default(),
        )
    };
    let (a, b) = (ratio(3, 5), ratio(-7, 4));
    let valid = pole_values(&x0, &a, &b);
    assert_eq!(laurent(&source, valid.clone(), 2).unwrap().pole_order, 2);
    // x^(-5/3) in z: no pole order removes it. The partial call names z alone
    // and keeps the constant term of y.
    let mut singular = valid.clone();
    singular[1] = P.add(&singular[1], &P.pow(&x0, &ratio(-5, 3)));
    let refused = laurent(&source, singular.clone(), 8);
    match &refused {
        Err(Error::Accuracy(message)) => {
            assert!(message.contains("1 of 4 values"), "{message}");
            assert!(message.contains("component 1"), "{message}");
        }
        other => panic!("{other:?}"),
    }
    let partial = kernel
        .laurent_endpoint_partial(
            &source,
            &origin,
            &[singular],
            &[],
            p,
            480,
            8,
            &RunContext::default(),
        )
        .unwrap();
    assert_eq!(partial.unconverged, vec![(0, 1)]);
    assert!(partial.errors[0][1].is_infinite());
    assert!(partial.last_terms_log2_by_value[0][1] > -600.0);
    assert_eq!(partial.pole_orders[0][0], 2);
    assert!(deviation(&partial.values[0][0], &ratio(13, 21)) < 1e-170);
    assert!(partial.errors[0][0] < 1e-170);
    // The double pole with at most a simple one allowed.
    let refused = laurent(&source, valid, 1);
    assert!(matches!(refused, Err(Error::Accuracy(_))), "{refused:?}");
    // x = -1 is nearer to the source than the end point.
    let x1 = P.parse("-0.75", "0.125").unwrap();
    let nearer = laurent(&point(&[("x", "-3/4+𝑖/8")]), pole_values(&x1, &a, &b), 4);
    assert!(matches!(nearer, Err(Error::Accuracy(_))), "{nearer:?}");
    // Pole orders beyond the largest supported one are invalid input.
    let invalid = laurent(&source, pole_values(&x0, &a, &b), 9);
    assert!(
        matches!(invalid, Err(Error::InvalidInput(_))),
        "{invalid:?}"
    );
}
