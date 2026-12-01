//! Transport of general algebraic systems along complex paths: straight segments
//! between Gaussian rational points, `+i0` bridges across real singular loci, and
//! complex parameters.
//!
//! Every result is compared with an exact solution or with a stored record, and the
//! difference must lie within the error that the kernel reports.
#[path = "common/algebraic_kernel.rs"]
mod common;
use common::*;
use std::collections::BTreeMap;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, ImaginaryDirection, KernelRequest, KernelSolution,
    PathPrescription, SideRule, SquareRoot,
};
use symbolica_amflow::transport_cache::*;
use symbolica_amflow::{ComplexFloat as C, Error, Prescription, RunContext};

fn transport(
    kernel: &AlgebraicKernel,
    path: &[BTreeMap<Symbol, Atom>],
    sheets: Option<&RootGerm>,
    at_start: &[Vec<C>],
    digits: (u32, u32),
) -> KernelSolution {
    let errors = zero_errors(at_start);
    let (start, rest) = path.split_first().unwrap();
    let (end, waypoints) = rest.split_last().unwrap();
    kernel
        .transport_path(
            &KernelRequest::new(start, end, sheets, at_start, &errors, 200)
                .with_complete_errors(true),
            waypoints,
            &options(digits.0, digits.1),
            &RunContext::default(),
        )
        .unwrap_or_else(|error| panic!("transport: {error}"))
}

fn direction(constant: &[(&str, i64)], scaling: &[(&str, i64)]) -> SideRule {
    let map = |pairs: &[(&str, i64)]| {
        pairs
            .iter()
            .map(|(name, value)| (symbol(name), Rational::from(*value)))
            .collect()
    };
    SideRule::Direction(ImaginaryDirection {
        constant: map(constant),
        scaling: map(scaling),
    })
}

/// `y = x + r` and `1/r` with `r^2 = x^2 - 1` along complex segments: a triangle that
/// encloses no branch point gives the values of the straight path, also on the other
/// sheet.
#[test]
fn complex_segments_reproduce_closed_forms_on_both_sheets() {
    let s = system(
        &[("x", &[&["1/r", "0"], &["eps*(x+1)/r^3", "-x/r^2"]])],
        &[("r", "x^2-1")],
    );
    let kernel = kernel(&s, 1);
    for sheet in [RootSheet::Principal, RootSheet::Opposite] {
        let sign = if sheet == RootSheet::Principal { 1 } else { -1 };
        let values = |x: C| {
            let r = P.scale(
                &P.pow(&P.sub(&P.mul(&x, &x), &P.i(1)), &ratio(1, 2)),
                sign,
                1,
            );
            vec![vec![P.add(&x, &r), P.div(&P.i(1), &r)]]
        };
        for (digits, guard) in [(16, 4), (30, 10)] {
            let path = [
                point(&[("x", "5/4")]),
                point(&[("x", "2+𝑖/2")]),
                point(&[("x", "13/5")]),
            ];
            let solution = transport(
                &kernel,
                &path,
                Some(&germ(&[("r", sheet)])),
                &values(ratio(5, 4)),
                (digits, guard),
            );
            check(&solution, &values(ratio(13, 5)), "triangle");
            assert_eq!(solution.germ, Some(germ(&[("r", sheet)])));
            // To a complex end point: the principal branch is continuous there.
            let path = [point(&[("x", "5/4")]), point(&[("x", "2+𝑖/2")])];
            let solution = transport(
                &kernel,
                &path,
                Some(&germ(&[("r", sheet)])),
                &values(ratio(5, 4)),
                (digits, guard),
            );
            let end = C::new(ratio(2, 1).re, ratio(1, 2).re);
            check(&solution, &values(end), "complex end");
            assert_eq!(solution.germ, Some(germ(&[("r", sheet)])));
        }
    }
}

/// `y = exp(r)`, `r^2 = x - 1`: around the branch point above or below. From `x = 0`,
/// where `r = i` on the principal sheet (`x - 1 + i0`), the path above reaches `r = 1`,
/// the principal root, and the path below `r = -1`, the other sheet.
#[test]
fn a_branch_point_is_passed_on_either_side() {
    let s = system(&[("x", &[&["1/(2*r)"]])], &[("r", "x-1")]);
    let kernel = kernel(&s, 1);
    let start = vec![vec![P.exp(&P.complex(0, 1))]];
    for (vertex, root, sheet) in [
        ("1+𝑖/3", 1, RootSheet::Principal),
        ("1-𝑖/3", -1, RootSheet::Opposite),
    ] {
        for (digits, guard) in [(16, 4), (24, 6), (30, 10)] {
            let path = [
                point(&[("x", "0")]),
                point(&[("x", vertex)]),
                point(&[("x", "2")]),
            ];
            let solution = transport(
                &kernel,
                &path,
                Some(&germ(&[("r", RootSheet::Principal)])),
                &start,
                (digits, guard),
            );
            check(&solution, &[vec![P.exp(&P.i(root))]], vertex);
            assert_eq!(solution.germ, Some(germ(&[("r", sheet)])), "{vertex}");
        }
    }
}

/// `x^a (y + 3)^b exp(eps x y)` in two variables along a path with complex points in
/// both, and a pole on another sheet of the conjugate factor.
#[test]
fn several_variables_and_gaussian_points() {
    // d/dx: a/x + eps y, d/dy: b/(y+3) + eps x
    let s = system(
        &[
            ("x", &[&["(2/3)/x + eps*y"]]),
            ("y", &[&["(-5/4)/(y+3) + eps*x"]]),
        ],
        &[],
    );
    let kernel = kernel(&s, 3);
    let exact = |x: C, y: C| -> Vec<Vec<C>> {
        let base = P.mul(
            &P.exp(&P.mul(&ratio(2, 3), &P.log(&x))),
            &P.exp(&P.mul(&ratio(-5, 4), &P.log(&P.add(&y, &P.i(3))))),
        );
        let xy = P.mul(&x, &y);
        vec![
            vec![base.clone()],
            vec![P.mul(&base, &xy)],
            vec![P.div(&P.mul(&base, &P.mul(&xy, &xy)), &P.i(2))],
        ]
    };
    let c = |re: (i64, i64), im: (i64, i64)| C::new(ratio(re.0, re.1).re, ratio(im.0, im.1).re);
    let path = [
        point(&[("x", "1"), ("y", "1/2")]),
        point(&[("x", "3/2+𝑖/4"), ("y", "1-𝑖/3")]),
        point(&[("x", "2+𝑖/5"), ("y", "-1/2+𝑖/7")]),
        point(&[("x", "5/2"), ("y", "-1")]),
    ];
    for (digits, guard) in [(16, 4), (30, 10)] {
        let solution = transport(
            &kernel,
            &path[..3],
            None,
            &exact(c((1, 1), (0, 1)), c((1, 2), (0, 1))),
            (digits, guard),
        );
        check(
            &solution,
            &exact(c((2, 1), (1, 5)), c((-1, 2), (1, 7))),
            "to a complex point",
        );
        let solution = transport(
            &kernel,
            &path,
            None,
            &exact(c((1, 1), (0, 1)), c((1, 2), (0, 1))),
            (digits, guard),
        );
        check(
            &solution,
            &exact(c((5, 2), (0, 1)), c((-1, 1), (0, 1))),
            "back to the real section",
        );
        // Starting from a complex point.
        let solution = transport(
            &kernel,
            &path[1..],
            None,
            &exact(c((3, 2), (1, 4)), c((1, 1), (-1, 3))),
            (digits, guard),
        );
        check(
            &solution,
            &exact(c((5, 2), (0, 1)), c((-1, 1), (0, 1))),
            "from a complex point",
        );
    }
}

/// A complex parameter: the pole `1/(x - mu2)` at the complex mass `mu2 = 1 - i/10`, as a
/// Gaussian coefficient on real segments, and with the mass as a transport variable moved
/// from a real value along a complex segment.
#[test]
fn complex_masses_as_coefficients_and_as_variables() {
    // y = (x - mu2)^(1/2 + eps) (1 + mu2 x)
    let exact = |x: C, mu2: C| -> Vec<Vec<C>> {
        let d = P.sub(&x, &mu2);
        let base = P.mul(
            &P.exp(&P.mul(&ratio(1, 2), &P.log(&d))),
            &P.add(&P.i(1), &P.mul(&mu2, &x)),
        );
        let log = P.log(&d);
        vec![
            vec![base.clone()],
            vec![P.mul(&base, &log)],
            vec![P.div(&P.mul(&base, &P.mul(&log, &log)), &P.i(2))],
        ]
    };
    let c = |re: (i64, i64), im: (i64, i64)| C::new(ratio(re.0, re.1).re, ratio(im.0, im.1).re);
    let mu2 = c((1, 1), (-1, 10));
    // As a coefficient: real segments around the pole above the real axis's image.
    let fixed = system(
        &[(
            "x",
            &[&["(1/2+eps)/(x-(1-𝑖/10)) + (1-𝑖/10)/(1+(1-𝑖/10)*x)"]],
        )],
        &[],
    );
    let kernel_fixed = kernel(&fixed, 3);
    for (digits, guard) in [(16, 4), (30, 10)] {
        let path = [point(&[("x", "3")]), point(&[("x", "-1/2")])];
        let solution = transport(
            &kernel_fixed,
            &path,
            None,
            &exact(c((3, 1), (0, 1)), mu2.clone()),
            (digits, guard),
        );
        check(
            &solution,
            &exact(c((-1, 2), (0, 1)), mu2.clone()),
            "complex mass as a coefficient",
        );
    }
    // As a variable: from the real mass 1 to 1 - i/10 at x = 3, then to x = -1/2.
    let moving = system(
        &[
            ("x", &[&["(1/2+eps)/(x-m2) + m2/(1+m2*x)"]]),
            ("m2", &[&["-(1/2+eps)/(x-m2) + x/(1+m2*x)"]]),
        ],
        &[],
    );
    let kernel_moving = kernel(&moving, 3);
    for (digits, guard) in [(16, 4), (30, 10)] {
        let path = [
            point(&[("x", "3"), ("m2", "1")]),
            point(&[("x", "3"), ("m2", "1-𝑖/10")]),
            point(&[("x", "-1/2"), ("m2", "1-𝑖/10")]),
        ];
        let solution = transport(
            &kernel_moving,
            &path,
            None,
            &exact(c((3, 1), (0, 1)), c((1, 1), (0, 1))),
            (digits, guard),
        );
        check(
            &solution,
            &exact(c((-1, 2), (0, 1)), mu2.clone()),
            "complex mass as a variable",
        );
    }
}

/// The planner's side follows the prescription: `y = exp(r)`, `r^2 = x - 1`, from
/// `x = 0` to `x = 2` with `x + i0` and `x - i0`. Only the first reaches the principal
/// sheet; with it as the physical sheet the second is refused.
#[test]
fn planned_paths_follow_the_prescription_and_refuse_other_sheets() {
    let s = system(&[("x", &[&["1/(2*r)"]])], &[("r", "x-1")]);
    let kernel = kernel(&s, 1);
    let principal = germ(&[("r", RootSheet::Principal)]);
    let (source, destination) = (point(&[("x", "0")]), point(&[("x", "2")]));
    let errors = zero_errors(&[vec![P.exp(&P.complex(0, 1))]]);
    // With x - i0 the root is -i at the source: the other sheet there. Either way it
    // continues to +1 at x = 2.
    for (sign, at_source) in [(1, RootSheet::Principal), (-1, RootSheet::Opposite)] {
        let prescription = PathPrescription::new(vec![direction(&[("x", sign)], &[])]);
        let start = vec![vec![P.exp(&P.complex(0, i64::from(sign == 1) * 2 - 1))]];
        let sheets = germ(&[("r", at_source)]);
        let request =
            KernelRequest::new(&source, &destination, Some(&sheets), &start, &errors, 200)
                .with_complete_errors(true);
        let (solution, plan) = kernel
            .transport_prescribed(
                &request,
                &prescription,
                None,
                &options(16, 4),
                &RunContext::default(),
            )
            .unwrap();
        assert_eq!(plan.crossings.len(), 1);
        assert_eq!(plan.crossings[0].roots, vec![symbol("r")]);
        assert_eq!(
            plan.crossings[0].side,
            if sign == 1 {
                Prescription::PlusI0
            } else {
                Prescription::MinusI0
            }
        );
        check(&solution, &[vec![P.exp(&P.i(1))]], "planned");
        // At x = 2 the root continues to +1 either way: the principal sheet.
        assert_eq!(plan.germ, Some(principal.clone()));
        assert_eq!(solution.germ, plan.germ);
    }
    // With x - i0 but the source on the principal sheet, the root arrives at -1, which
    // the physical sheets refuse.
    let prescription = PathPrescription::new(vec![direction(&[("x", -1)], &[])]);
    let refused = kernel.plan_path(
        &source,
        &destination,
        &prescription,
        Some(&principal),
        Some(&principal),
        &RunContext::default(),
    );
    assert!(
        matches!(refused, Err(Error::Unsupported(ref m)) if m.contains("physical")),
        "{refused:?}"
    );
    // A declared polynomial decides as well.
    let prescription = PathPrescription::new(vec![SideRule::Polynomial {
        polynomial: atom("1-x"),
        prescription: Prescription::MinusI0,
    }]);
    let plan = kernel
        .plan_path(
            &source,
            &destination,
            &prescription,
            Some(&principal),
            Some(&principal),
            &RunContext::default(),
        )
        .unwrap();
    assert_eq!(plan.crossings[0].side, Prescription::PlusI0);
}

/// Two variables, two loci, a nearby complex zero, and the refusals.
#[test]
fn planned_bridges_in_several_variables() {
    // (x + y - 3)^(1/3) (x - 2 y + 1)^(-1/2) with a factor whose complex zeros lie
    // next to the first crossing, in x + y: (x + y - 3)^2 + 1/100 = 0.
    let s = system(
        &[
            (
                "x",
                &[&["(1/3)/(x+y-3) - (1/2)/(x-2*y+1) + (x+y-3)/((x+y-3)^2+1/100)"]],
            ),
            (
                "y",
                &[&["(1/3)/(x+y-3) + 1/(x-2*y+1) + (x+y-3)/((x+y-3)^2+1/100)"]],
            ),
        ],
        &[],
    );
    let kernel = kernel(&s, 1);
    // From (0, 0), where x + y - 3 = -3 and x - 2y + 1 = 1, to (4, 1/2) and
    // (1, 3), crossing x + y = 3 and, for the second, x - 2y + 1 = 0.
    let exact = |x: C, y: C, a_side: i64, b_side: i64| -> Vec<Vec<C>> {
        let shifted = |value: C, side: i64| {
            // The boundary value of value^p with value + side i0.
            let tiny = P
                .parse("0", if side > 0 { "1e-400" } else { "-1e-400" })
                .unwrap();
            P.add(&value, &tiny)
        };
        let a = shifted(P.sub(&P.add(&x, &y), &P.i(3)), a_side);
        let b = shifted(P.add(&P.sub(&x, &P.mul(&P.i(2), &y)), &P.i(1)), b_side);
        let quadratic = P.add(&P.mul(&a, &a), &ratio(1, 100));
        vec![vec![P.mul(
            &P.mul(
                &P.exp(&P.mul(&ratio(1, 3), &P.log(&a))),
                &P.exp(&P.mul(&ratio(-1, 2), &P.log(&b))),
            ),
            &P.exp(&P.mul(&ratio(1, 2), &P.log(&quadratic))),
        )]]
    };
    let c = |re: (i64, i64)| ratio(re.0, re.1);
    let source = point(&[("x", "0"), ("y", "0")]);
    for side in [1_i64, -1] {
        let prescription = PathPrescription::new(vec![direction(&[("x", side), ("y", side)], &[])]);
        // One crossing.
        let destination = point(&[("x", "4"), ("y", "1/2")]);
        let start = exact(c((0, 1)), c((0, 1)), side, side);
        let start_errors = zero_errors(&start);
        let request = KernelRequest::new(&source, &destination, None, &start, &start_errors, 200)
            .with_complete_errors(true);
        let (solution, plan) = kernel
            .transport_prescribed(
                &request,
                &prescription,
                None,
                &options(16, 4),
                &RunContext::default(),
            )
            .unwrap();
        assert_eq!(plan.crossings.len(), 1, "{plan:?}");
        // The bridge stays below the complex zeros of the quadratic, at distance
        // 1/10 in x + y, i.e. 1/45 in the parameter of the segment.
        let (a, b, height) = &plan.crossings[0].bridge;
        assert!(height.abs() < (1, 45), "{plan:?} {a} {b}");
        check(
            &solution,
            &exact(c((4, 1)), c((1, 2)), side, side),
            "one crossing",
        );
        // Two crossings on the way to (1, 3): x - 2y + 1 = 0 at (1/5, 3/5) and
        // x + y = 3 at (3/4, 9/4).
        let destination = point(&[("x", "1"), ("y", "3")]);
        let request = KernelRequest::new(&source, &destination, None, &start, &start_errors, 200)
            .with_complete_errors(true);
        let (solution, plan) = kernel
            .transport_prescribed(
                &request,
                &prescription,
                None,
                &options(16, 4),
                &RunContext::default(),
            )
            .unwrap();
        assert_eq!(plan.crossings.len(), 2, "{plan:?}");
        check(
            &solution,
            &exact(c((1, 1)), c((3, 1)), side, -side),
            "two crossings",
        );
    }
    let context = RunContext::default();
    let plus = PathPrescription::new(vec![direction(&[("x", 1)], &[])]);
    // An end on a locus.
    let refused = kernel.plan_path(
        &source,
        &point(&[("x", "3"), ("y", "0")]),
        &plus,
        None,
        None,
        &context,
    );
    assert!(
        matches!(refused, Err(Error::Unsupported(ref m)) if m.contains("end")),
        "{refused:?}"
    );
    // A segment through the intersection of both loci, (5/3, 4/3).
    let refused = kernel.plan_path(
        &source,
        &point(&[("x", "10/3"), ("y", "8/3")]),
        &plus,
        None,
        None,
        &context,
    );
    assert!(
        matches!(refused, Err(Error::Unsupported(ref m)) if m.contains("one point")),
        "{refused:?}"
    );
    // A direction along the locus decides nothing: (1, -1) is tangent to x + y = 3.
    let tangent = PathPrescription::new(vec![direction(&[("x", 1), ("y", -1)], &[])]);
    let refused = kernel.plan_path(
        &source,
        &point(&[("x", "4"), ("y", "1/2")]),
        &tangent,
        None,
        None,
        &context,
    );
    assert!(
        matches!(refused, Err(Error::Unsupported(ref m)) if m.contains("decides")),
        "{refused:?}"
    );
    // ... and the next rule then does.
    let both = PathPrescription::new(vec![
        direction(&[("x", 1), ("y", -1)], &[]),
        direction(&[("x", 1)], &[]),
    ]);
    let plan = kernel
        .plan_path(
            &source,
            &point(&[("x", "4"), ("y", "1/2")]),
            &both,
            None,
            None,
            &context,
        )
        .unwrap();
    assert_eq!(plan.crossings[0].rule, 1);
}

/// The one-loop Higgs+jet system across the top threshold `s = 4 m^2`, from the record
/// below it to the one above it, with `m^2 - i0` (the variables are invariants over
/// `m^2`: `Im x = eta x`): the stored record and the principal sheets.
#[test]
fn the_one_loop_threshold_is_crossed_with_m2_minus_i0() {
    let text = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("fixtures/qcd-hj/one-loop.json"),
    )
    .unwrap();
    let document: serde_json::Value = serde_json::from_str(&text).unwrap();
    let n = document["masters"].as_array().unwrap().len();
    let eps = Atom::var(symbol("eps"));
    let derivatives = document["variables"]
        .as_array()
        .unwrap()
        .iter()
        .map(|variable| {
            let name = variable.as_str().unwrap();
            let mut matrix = vec![vec![Atom::new(); n]; n];
            for (k, entries) in document["matrices"][name]
                .as_array()
                .unwrap()
                .iter()
                .enumerate()
            {
                for entry in entries.as_array().unwrap() {
                    let index = |i: usize| entry[i].as_u64().unwrap() as usize;
                    matrix[index(0)][index(1)] +=
                        atom(entry[2].as_str().unwrap()) * eps.pow(Atom::num(k as i64));
                }
            }
            (symbol(name), matrix)
        })
        .collect();
    let roots = document["roots"]
        .as_array()
        .unwrap()
        .iter()
        .map(|root| SquareRoot {
            symbol: symbol(root[0].as_str().unwrap()),
            radicand: atom(root[1].as_str().unwrap()),
        })
        .collect::<Vec<_>>();
    let principal = RootGerm {
        sheets: roots
            .iter()
            .map(|root| (root.symbol, RootSheet::Principal))
            .collect(),
    };
    let s = AlgebraicKinematicSystem {
        epsilon: symbol("eps"),
        derivatives,
        roots,
    };
    let record = |name: &str| -> (BTreeMap<Symbol, Atom>, Vec<Vec<C>>) {
        let record = &document["records"][name];
        let point = record["point"]
            .as_object()
            .unwrap()
            .iter()
            .map(|(variable, value)| (symbol(variable), atom(value.as_str().unwrap())))
            .collect();
        let values = record["values"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| {
                row.as_array()
                    .unwrap()
                    .iter()
                    .map(|v| {
                        P.parse(v[0].as_str().unwrap(), v[1].as_str().unwrap())
                            .unwrap()
                    })
                    .collect()
            })
            .collect();
        (point, values)
    };
    let kernel = kernel(&s, 6);
    let mass = PathPrescription::new(vec![direction(&[], &[("pp4", 1), ("s", 1), ("t", 1)])]);
    for (from, to) in [
        ("top-345-10", "top-348-10"),
        ("top-348-10", "top-345-10"),
        ("top-342-10", "top-351-10"),
    ] {
        let (source, values) = record(from);
        let (destination, expected) = record(to);
        // The straight segment is refused.
        let errors = zero_errors(&values);
        let request = KernelRequest::new(
            &source,
            &destination,
            Some(&principal),
            &values,
            &errors,
            40,
        );
        assert!(
            kernel
                .transport(&request, &options(16, 4), &RunContext::default())
                .is_err()
        );
        for (digits, guard) in [(16, 4), (30, 10)] {
            let (solution, plan) = kernel
                .transport_prescribed(
                    &request,
                    &mass,
                    Some(&principal),
                    &options(digits, guard),
                    &RunContext::default(),
                )
                .unwrap_or_else(|e| panic!("{from} -> {to}: {e}"));
            assert_eq!(plan.crossings.len(), 1, "{plan:?}");
            assert_eq!(plan.crossings[0].roots, vec![symbol("r5")]);
            assert_eq!(solution.germ.as_ref(), Some(&principal));
            // The records agree with their neighbours to 28 digits.
            for (e, row) in solution.coefficients.iter().enumerate() {
                for (i, value) in row.iter().enumerate() {
                    let difference = P.norm(&P.sub(value, &expected[e][i]));
                    let allowed = solution.errors[e][i].clone() + &P.tolerance(27);
                    assert!(
                        difference <= allowed,
                        "{from} -> {to} {digits}+{guard}: order {e} master {i}: {difference} {allowed}"
                    );
                }
            }
        }
    }
}

/// Random gauge transforms with a root, along random complex triangles to real or complex
/// ends: `Y = T Z` with `Z_j = (x - c1)^(a_j + eps b_j) (x - c2)^(d_j)` and
/// `T = [[1, 0], [k r, 1]]`, `r^2 = x - c3`, on both sheets. The paths keep `Re x >= 1` and
/// every `c` at or below zero, where the principal powers and roots are continuous: the
/// closed forms are the continuations. Forty cases by default; `RUSTFLOW_ALGEBRAIC_CASES`
/// sets more.
#[test]
fn random_systems_along_complex_triangles_lie_within_their_errors() {
    let mut random = Random(0x5eed_c0de_2026_1201);
    let mut largest = 0.0_f64;
    let mut transports = 0;
    let rational =
        |random: &mut Random, low: i64, high: i64, d: i64| (random.integer(low * d, high * d), d);
    for case in 0..cases(40) {
        let c = [
            rational(&mut random, -3, 0, 4),
            rational(&mut random, -3, 0, 3),
            rational(&mut random, -3, 0, 5),
        ];
        let exponents = (0..2)
            .map(|_| {
                (
                    rational(&mut random, -2, 2, 3),
                    rational(&mut random, -2, 2, 2),
                    rational(&mut random, -1, 1, 4),
                )
            })
            .collect::<Vec<_>>();
        let k = rational(&mut random, -2, 2, 3);
        let text = |(n, d): (i64, i64)| format!("({n}/{d})");
        let d = |j: usize| {
            format!(
                "(({}+eps*{})/(x-{}) + {}/(x-{}))",
                text(exponents[j].0),
                text(exponents[j].1),
                text(c[0]),
                text(exponents[j].2),
                text(c[1])
            )
        };
        let entry = format!("{k}/(2*r) + {k}*r*({} - {})", d(0), d(1), k = text(k));
        let s = system(
            &[("x", &[&[&d(0), "0"], &[&entry, &d(1)]])],
            &[("r", &format!("x-{}", text(c[2])))],
        );
        let kernel = kernel(&s, 3);
        let sheet = if random.below(2) == 0 {
            RootSheet::Principal
        } else {
            RootSheet::Opposite
        };
        let sign = if sheet == RootSheet::Principal { 1 } else { -1 };
        let ratio_of = |(n, d): (i64, i64)| ratio(n, d);
        let exact = |x: &C| -> Vec<Vec<C>> {
            let shift = |c: (i64, i64)| P.sub(x, &ratio_of(c));
            let r = P.scale(&P.pow(&shift(c[2]), &ratio(1, 2)), sign, 1);
            let log1 = P.log(&shift(c[0]));
            let z = |j: usize| -> Vec<C> {
                let (a, b, dd) = exponents[j];
                let base = P.mul(
                    &P.exp(&P.mul(&ratio_of(a), &log1)),
                    &P.exp(&P.mul(&ratio_of(dd), &P.log(&shift(c[1])))),
                );
                let rate = P.mul(&ratio_of(b), &log1);
                let mut term = base;
                (0..3)
                    .map(|e| {
                        if e > 0 {
                            term = P.div(&P.mul(&term, &rate), &P.i(e as i64));
                        }
                        term.clone()
                    })
                    .collect()
            };
            let (z1, z2) = (z(0), z(1));
            let kr = P.mul(&ratio_of(k), &r);
            (0..3)
                .map(|e| vec![z1[e].clone(), P.add(&P.mul(&kr, &z1[e]), &z2[e])])
                .collect()
        };
        // Points with 1 <= Re x <= 3.
        let complex_point = |random: &mut Random, imaginary: bool| -> (String, C) {
            let (re, im) = (
                random.integer(4, 12),
                if imaginary { random.nonzero(8) } else { 0 },
            );
            (
                format!("{re}/4+𝑖*({im}/4)"),
                C::new(ratio(re, 4).re, ratio(im, 4).re),
            )
        };
        let complex_start = random.below(3) == 0;
        let (start, start_value) = complex_point(&mut random, complex_start);
        let (vertex, _) = complex_point(&mut random, true);
        let complex_end = random.below(2) == 0;
        let (end, end_value) = complex_point(&mut random, complex_end);
        let (digits, guard) = [(16, 4), (20, 6), (30, 10)][random.below(3) as usize];
        let path = [
            point(&[("x", &start)]),
            point(&[("x", &vertex)]),
            point(&[("x", &end)]),
        ];
        let germ = germ(&[("r", sheet)]);
        let errors = zero_errors(&exact(&start_value));
        let (first, rest) = path.split_first().unwrap();
        let (last, waypoints) = rest.split_last().unwrap();
        match kernel.transport_path(
            &KernelRequest::new(first, last, Some(&germ), &exact(&start_value), &errors, 200)
                .with_complete_errors(true),
            waypoints,
            &options(digits, guard),
            &RunContext::default(),
        ) {
            Ok(solution) => {
                transports += 1;
                largest = largest.max(check(
                    &solution,
                    &exact(&end_value),
                    &format!("case {case}: {start} -> {vertex} -> {end}"),
                ));
                assert_eq!(solution.germ.as_ref(), Some(&germ), "case {case}");
            }
            // A path that meets a singular point is refused exactly; others must complete.
            Err(Error::Unsupported(message)) if message.contains("singular point") => {}
            Err(error) => panic!("case {case}: {start} -> {vertex} -> {end}: {error}"),
        }
    }
    assert!(transports > 0);
    println!(
        "{transports} transports, largest ratio of the true to the reported error {largest:.3e}"
    );
}

/// Three loci whose first isolating intervals overlap in another order than their zeros
/// (the regression of SeaSyde's box along `s12` from -1 to 5: `s12 = 0`, `1/2` and `4` at
/// `l = 1/6`, `1/4` exactly and `5/6`): `y = x^(1/3) (x - 1/2)^(1/4) (x - 4)^(1/5)` with
/// `x + i0`, against its boundary values on both sides.
#[test]
fn crossings_are_separated_whatever_their_first_intervals() {
    let s = system(&[("x", &[&["(1/3)/x + (1/4)/(x-1/2) + (1/5)/(x-4)"]])], &[]);
    let kernel = kernel(&s, 1);
    let value = |x: (i64, i64)| -> Vec<Vec<C>> {
        let x = ratio(x.0, x.1);
        let tiny = P.parse("0", "1e-400").unwrap();
        let power =
            |base: C, (n, d): (i64, i64)| P.exp(&P.mul(&ratio(n, d), &P.log(&P.add(&base, &tiny))));
        vec![vec![P.mul(
            &P.mul(
                &power(x.clone(), (1, 3)),
                &power(P.sub(&x, &ratio(1, 2)), (1, 4)),
            ),
            &power(P.sub(&x, &P.i(4)), (1, 5)),
        )]]
    };
    let prescription = PathPrescription::new(vec![direction(&[("x", 1)], &[])]);
    for (digits, guard) in [(16, 4), (30, 10)] {
        let start = value((-1, 1));
        let errors = zero_errors(&start);
        let (source, destination) = (point(&[("x", "-1")]), point(&[("x", "5")]));
        let request = KernelRequest::new(&source, &destination, None, &start, &errors, 200)
            .with_complete_errors(true);
        let (solution, plan) = kernel
            .transport_prescribed(
                &request,
                &prescription,
                None,
                &options(digits, guard),
                &RunContext::default(),
            )
            .unwrap();
        assert_eq!(plan.crossings.len(), 3, "{plan:?}");
        check(&solution, &value((5, 1)), "three crossings");
    }
}

/// Review fix round 1. A radicand that touches the cut of the principal root without
/// crossing it, `-1 +- i x (x - 2^-4100)^2` on `[0, 1]`: the sheet at the destination is
/// decided exactly, in both directions, and a request for the other sheet is refused.
#[test]
fn a_radicand_touching_the_cut_keeps_its_sheet() {
    let context = RunContext::default();
    let plus = PathPrescription::new(vec![direction(&[("x", 1)], &[])]);
    let principal = germ(&[("r", RootSheet::Principal)]);
    let opposite = germ(&[("r", RootSheet::Opposite)]);
    for (radicand, at_end) in [
        ("-1+𝑖*x*(x-2^(-4100))^2", RootSheet::Principal),
        // Below the cut the continuation leaves the principal sheet at once.
        ("-1-𝑖*x*(x-2^(-4100))^2", RootSheet::Opposite),
    ] {
        let s = system(&[("x", &[&["r"]])], &[("r", radicand)]);
        let kernel = kernel(&s, 1);
        let other = if at_end == RootSheet::Principal {
            &opposite
        } else {
            &principal
        };
        let wanted = germ(&[("r", at_end)]);
        let (zero, one) = (point(&[("x", "0")]), point(&[("x", "1")]));
        let plan = kernel
            .plan_path(
                &zero,
                &one,
                &plus,
                Some(&principal),
                Some(&wanted),
                &context,
            )
            .unwrap_or_else(|e| panic!("{radicand}: {e}"));
        assert_eq!(plan.germ, Some(wanted.clone()), "{radicand}");
        assert!(
            kernel
                .plan_path(&zero, &one, &plus, Some(&principal), Some(other), &context)
                .is_err(),
            "{radicand}: the other sheet"
        );
        // Backwards from the sheet reached, to the principal one at x = 0.
        let back = kernel
            .plan_path(
                &one,
                &zero,
                &plus,
                Some(&wanted),
                Some(&principal),
                &context,
            )
            .unwrap_or_else(|e| panic!("{radicand} backwards: {e}"));
        assert_eq!(back.germ, Some(principal.clone()), "{radicand} backwards");
    }
}

/// Review fix round 1. Physical sheets need the sheets at the source, and both name
/// exactly the registered roots.
#[test]
fn physical_sheets_are_checked_or_refused() {
    let context = RunContext::default();
    let s = system(&[("x", &[&["1/(2*r)"]])], &[("r", "x")]);
    let kernel = kernel(&s, 1);
    let plus = PathPrescription::new(vec![direction(&[("x", 1)], &[])]);
    let (one, two) = (point(&[("x", "1")]), point(&[("x", "2")]));
    let principal = germ(&[("r", RootSheet::Principal)]);
    let opposite = germ(&[("r", RootSheet::Opposite)]);
    let extra = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
    let refused = |result: Result<(), Error>| matches!(result, Err(Error::InvalidInput(_)));
    assert!(refused(
        kernel
            .plan_path(&one, &two, &plus, None, Some(&opposite), &context)
            .map(|_| ())
    ));
    assert!(refused(
        kernel
            .plan_path(&one, &two, &plus, Some(&extra), None, &context)
            .map(|_| ())
    ));
    assert!(refused(
        kernel
            .plan_path(&one, &two, &plus, Some(&principal), Some(&extra), &context)
            .map(|_| ())
    ));
    assert!(
        kernel
            .plan_path(
                &one,
                &two,
                &plus,
                Some(&principal),
                Some(&opposite),
                &context
            )
            .is_err()
    );
    let plan = kernel
        .plan_path(
            &one,
            &two,
            &plus,
            Some(&principal),
            Some(&principal),
            &context,
        )
        .unwrap();
    assert_eq!(plan.germ, Some(principal.clone()));
    // The same for the transport.
    let start = vec![vec![P.exp(&P.i(1))]];
    let errors = zero_errors(&start);
    let request = KernelRequest::new(&one, &two, Some(&principal), &start, &errors, 200)
        .with_complete_errors(true);
    assert!(refused(
        kernel
            .transport_prescribed(&request, &plus, Some(&extra), &options(16, 4), &context)
            .map(|_| ())
    ));
    // A system without roots takes no sheets.
    let rootless = kernel_of_rootless();
    assert!(refused(
        rootless
            .plan_path(&one, &two, &plus, Some(&principal), None, &context)
            .map(|_| ())
    ));
}

fn kernel_of_rootless() -> AlgebraicKernel {
    kernel(&system(&[("x", &[&["1/x"]])], &[]), 1)
}

/// Review fix round 1. The reported crossing lies in its certified interval inside its
/// bridge; a lone pole next to an end is bridged; bridges of nearby crossings neither
/// overlap nor repeat a point; and every path reproduces its closed form.
#[test]
fn bridges_are_local_ordered_and_report_their_crossings() {
    let context = RunContext::default();
    let plus = PathPrescription::new(vec![direction(&[("x", 1)], &[])]);
    let tiny = P.parse("0", "1e-400").unwrap();
    // y = prod (x - c_k)^(1/3) with x + i0.
    let closed = |poles: &[(i64, i64)], x: (i64, i64)| -> Vec<Vec<C>> {
        let x = ratio(x.0, x.1);
        let mut value = P.i(1);
        for &(n, d) in poles {
            let base = P.add(&P.sub(&x, &ratio(n, d)), &tiny);
            value = P.mul(&value, &P.exp(&P.mul(&ratio(1, 3), &P.log(&base))));
        }
        vec![vec![value]]
    };
    for poles in [
        vec![(1, 10)],
        vec![(1, 100000)],
        vec![(99999, 100000)],
        vec![(37, 100), (1, 2)],
        vec![(1, 4), (1, 2)],
    ] {
        let entry = poles
            .iter()
            .map(|(n, d)| format!("(1/3)/(x-{n}/{d})"))
            .collect::<Vec<_>>()
            .join("+");
        let s = system(&[("x", &[&[&entry]])], &[]);
        let kernel = kernel(&s, 1);
        let (zero, one) = (point(&[("x", "0")]), point(&[("x", "1")]));
        let start = closed(&poles, (0, 1));
        let errors = zero_errors(&start);
        let request =
            KernelRequest::new(&zero, &one, None, &start, &errors, 200).with_complete_errors(true);
        let (solution, plan) = kernel
            .transport_prescribed(&request, &plus, None, &options(16, 4), &context)
            .unwrap_or_else(|e| panic!("{entry}: {e}"));
        check(&solution, &closed(&poles, (1, 1)), &entry);
        assert_eq!(plan.crossings.len(), poles.len(), "{entry}");
        let mut last = Rational::zero();
        for (crossing, &(n, d)) in plan.crossings.iter().zip(&poles) {
            let (a, b, _) = &crossing.bridge;
            let (lo, hi) = &crossing.interval;
            let exact = Rational::from((n, d));
            assert!(
                &last < a && a < lo && lo <= &exact && &exact <= hi && hi < b,
                "{entry}: {crossing:?}"
            );
            assert!(
                (crossing.parameter - n as f64 / d as f64).abs() <= (hi - lo).to_f64() + 1e-15,
                "{entry}"
            );
            last = b.clone();
        }
        assert!(last < Rational::one());
        assert!(
            plan.points.windows(2).all(|pair| pair[0] != pair[1]),
            "{entry}: repeated point"
        );
    }
}

/// Review fix round 1. The roots reported at a crossing include even powers of a
/// radicand's factors and the denominators of complex radicands.
#[test]
fn crossings_report_every_root_with_a_zero_or_pole_there() {
    let context = RunContext::default();
    for (radicand, from, to, sign) in [("x^2", "-1", "1", 1), ("(x+𝑖)/(x-1)", "0", "2", -1)] {
        let s = system(&[("x", &[&["r"]])], &[("r", radicand)]);
        let kernel = kernel(&s, 1);
        let prescription = PathPrescription::new(vec![direction(&[("x", sign)], &[])]);
        let plan = kernel
            .plan_path(
                &point(&[("x", from)]),
                &point(&[("x", to)]),
                &prescription,
                None,
                None,
                &context,
            )
            .unwrap_or_else(|e| panic!("{radicand}: {e}"));
        assert_eq!(plan.crossings.len(), 1, "{radicand}");
        assert_eq!(plan.crossings[0].roots, vec![symbol("r")], "{radicand}");
    }
}
