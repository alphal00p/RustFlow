//! Edge cases of the single-pass transport of general algebraic systems:
//! singular points next to the segment, cancellations, extreme magnitudes, and
//! systems built against the assumptions of its error estimates.
#[path = "common/algebraic_kernel.rs"]
mod common;
use common::*;
use std::collections::BTreeMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use symbolica::domains::float::RealLike;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, KernelRequest, KernelSolution,
};
use symbolica_amflow::transport_cache::*;
use symbolica_amflow::{ComplexFloat as C, Error, FlowOptions, Progress, Result, RunContext};

/// `base^(n/d)` of a positive number.
fn power(base: &C, (n, d): (i64, i64)) -> C {
    P.exp(&P.mul(&ratio(n, d), &P.log(base)))
}

fn rational_point(name: &str, value: &Rational) -> BTreeMap<Symbol, Atom> {
    BTreeMap::from([(symbol(name), Atom::num(value.clone()))])
}

/// `10^-n` exactly.
fn tenth(n: u32) -> Rational {
    Rational::from((Integer::one(), Integer::from(10).pow(u64::from(n))))
}

fn run(
    kernel: &AlgebraicKernel,
    (start, end): (&BTreeMap<Symbol, Atom>, &BTreeMap<Symbol, Atom>),
    sheets: Option<&RootGerm>,
    values: &[Vec<C>],
    errors: &[Vec<Float>],
    options: &FlowOptions,
) -> Result<KernelSolution> {
    kernel.transport(
        &KernelRequest::new(start, end, sheets, values, errors, 250).with_complete_errors(true),
        options,
        &RunContext::default(),
    )
}

/// The error bounds of `solution` cover the solution that starts from `moved`,
/// which differs from its boundary by at most the boundary's errors.
fn covers_moved(
    kernel: &AlgebraicKernel,
    path: (&BTreeMap<Symbol, Atom>, &BTreeMap<Symbol, Atom>),
    solution: &KernelSolution,
    moved: &[Vec<C>],
    options: &FlowOptions,
    what: &str,
) -> f64 {
    let other = run(kernel, path, None, moved, &zero_errors(moved), options).unwrap();
    check(solution, &other.coefficients, what)
}

/// The connection vanishes to a high order at the start, and at both points at
/// which the differential defect of a step is tested: a low Taylor order alone
/// would see no connection at all.
#[test]
fn numerators_beyond_the_taylor_order_are_not_lost() {
    let n = "x^20*(x-1)*(2*x-1)";
    let coupled = format!("1000*{n}");
    let s = system(
        &[(
            "x",
            &[
                &["0", "0", "0"],
                &[&coupled, "0", "0"],
                &["0", "0", &coupled],
            ],
        )],
        &[],
    );
    let kernel = kernel(&s, 1);
    let integral = P.scale(
        &P.rational(
            &(&(&Rational::from((2, 23)) - &Rational::from((3, 22))) + &Rational::from((1, 21))),
        ),
        1000,
        1,
    );
    let start = vec![vec![P.i(1), P.i(1), P.i(1)]];
    let end = vec![vec![P.i(1), P.add(&P.i(1), &integral), P.exp(&integral)]];
    for (digits, guard) in [(16, 4), (16, 8), (30, 12)] {
        exact_case(
            &kernel,
            &point(&[("x", "0")]),
            &point(&[("x", "1")]),
            None,
            &start,
            &end,
            &options(digits, guard),
            "high-order numerators",
        );
    }
    // Only the error of the first component: the second inherits it.
    let path = (point(&[("x", "0")]), point(&[("x", "1")]));
    let zero = vec![vec![P.zero(); 3]];
    let mut errors = zero_errors(&zero);
    errors[0][0] = Float::with_val(64, 1e-12);
    let solution = run(
        &kernel,
        (&path.0, &path.1),
        None,
        &zero,
        &errors,
        &options(10, 10),
    )
    .unwrap();
    let mut moved = zero.clone();
    moved[0][0] = real("1e-12");
    covers_moved(
        &kernel,
        (&path.0, &path.1),
        &solution,
        &moved,
        &options(30, 12),
        "inherited error",
    );
    assert!(solution.errors[0][1].to_f64() >= 1.7e-12 && solution.errors[0][1].to_f64() < 1e-11);
}

/// `x^a (1 - x) / (1 - (2 x / 9)^n)` vanishes at the end of the step from 0 to 1,
/// and its Taylor coefficients vanish except for two among `n`. Where those two
/// lie just beyond the Taylor order, neither the last coefficients nor the defect
/// at the end see that the connection's series is cut off. The same with square
/// roots, real and complex, in place of the quotient.
#[test]
fn lacunary_series_that_vanish_at_the_end() {
    let mut largest = 0.0_f64;
    for n in [8_u32, 12, 16, 24, 32, 45] {
        // The factor, the radicand of its root r, and its expansion in powers
        // of (2 x / 9)^n: (1 - z)^(p/2), or (1 + i z)^(p/2).
        let real = format!("(9^{n}-2^{n}*x^{n})/9^{n}");
        let gaussian = format!("(9^{n}+𝑖*2^{n}*x^{n})/9^{n}");
        let quotient = format!("9^{n}/(9^{n}-2^{n}*x^{n})");
        for (factor, radicand, p, turned) in [
            (quotient.as_str(), None, -2, false),
            ("r", Some(&real), 1, false),
            ("1/r", Some(&real), -1, false),
            ("r", Some(&gaussian), 1, true),
        ] {
            let roots = radicand.map(|radicand| ("r", radicand.as_str()));
            let roots = roots.as_slice();
            let sheets = radicand.map(|_| germ(&[("r", RootSheet::Principal)]));
            let direction = if turned { P.complex(0, 1) } else { P.i(-1) };
            let step = if n == 45 { 3 } else { 1 };
            for a in (0..n).step_by(step) {
                let entry = format!("x^{a}*(1-x)*{factor}");
                let kernel = kernel(&system(&[("x", &[&["0", "0"], &[&entry, "0"]])], roots), 1);
                let mut integral = P.zero();
                let mut coefficient = P.i(1);
                for j in 0..20 {
                    let power = P.powi(&ratio(2, 9), i64::from(n * j));
                    let k = i64::from(a + n * j);
                    let term = P.sub(&ratio(1, k + 1), &ratio(1, k + 2));
                    let term = P.mul(&coefficient, &P.mul(&power, &term));
                    integral = P.add(&integral, &term);
                    let j = i64::from(j);
                    let next = P.mul(&ratio(p - 2 * j, 2 * (j + 1)), &direction);
                    coefficient = P.mul(&coefficient, &next);
                }
                let start = vec![vec![P.i(1), P.i(1)]];
                let end = vec![vec![P.i(1), P.add(&P.i(1), &integral)]];
                for (digits, guard) in [(12, 4), (16, 4), (16, 8), (30, 10)] {
                    let solution = exact_case(
                        &kernel,
                        &point(&[("x", "0")]),
                        &point(&[("x", "1")]),
                        sheets.as_ref(),
                        &start,
                        &end,
                        &options(digits, guard),
                        &format!("a = {a}, n = {n}, {factor}, {digits} + {guard} digits"),
                    );
                    let difference = P.norm(&P.sub(&solution.coefficients[0][1], &end[0][1]));
                    let error = solution.errors[0][1].to_f64().max(1e-300);
                    largest = largest.max(difference.to_f64() / error);
                }
            }
        }
    }
    println!("largest ratio of the true to the reported error: {largest:.3e}");
}

/// `(4 / (4 - x))^p + beta (4 / (4 - x))^(p - 1)`: its Taylor coefficients at zero grow
/// up to the order `p / 3`, so that the first ones tell nothing about the others.
struct HiddenPole {
    p: u32,
    beta: Rational,
}

impl HiddenPole {
    /// It vanishes at `x = 1`.
    fn zero_at_the_end(p: u32) -> Self {
        Self {
            p,
            beta: Rational::from((-4, 3)),
        }
    }

    /// Its remainder at `x = 1` beyond a Taylor order vanishes.
    fn exact_at_the_end(p: u32, order: u32) -> Self {
        let remainder = |q: u32| {
            let sum = Self::coefficients(q, order)
                .iter()
                .fold(Rational::zero(), |sum, c| &sum + c);
            &Rational::from((4, 3)).pow(u64::from(q)) - &sum
        };
        Self {
            p,
            beta: -(&remainder(p) / &remainder(p - 1)),
        }
    }

    /// Taylor coefficients of `(4 / (4 - x))^q`.
    fn coefficients(q: u32, order: u32) -> Vec<Rational> {
        let mut coefficient = Rational::one();
        (0..i64::from(order))
            .map(|n| {
                let next = &coefficient * &Rational::from((n + i64::from(q), 4 * (n + 1)));
                std::mem::replace(&mut coefficient, next)
            })
            .collect()
    }

    /// The largest power of ten that lets an extrapolation of the last of `order`
    /// coefficients, together with the defect at `x = 1`, promise a share of `10^-digits`.
    fn scale(&self, order: u32, digits: u32) -> i32 {
        let series = Self::coefficients(self.p, order)
            .into_iter()
            .zip(Self::coefficients(self.p - 1, order))
            .map(|(a, b)| &a + &(&self.beta * &b))
            .collect::<Vec<_>>();
        let third = Rational::from((4, 3));
        let value =
            &third.pow(u64::from(self.p)) + &(&self.beta * &third.pow(u64::from(self.p - 1)));
        let defect = series.iter().fold(value, |sum, c| &sum - c);
        let last = series.last().unwrap().to_f64().abs();
        let estimate = 18.0 * last + defect.to_f64().abs();
        (-estimate.log10() - f64::from(digits) - 1.0).floor() as i32
    }

    fn entry(&self) -> String {
        let Self { p, beta } = self;
        format!("4^{}*(4+({beta})*(4-x))/(4-x)^{p}", p - 1)
    }

    /// Its integral from 0 to 1.
    fn integral(&self) -> Rational {
        let integral = |q: u32| {
            let power = &Rational::from((4, 3)).pow(u64::from(q - 1)) - &Rational::one();
            &power * &Rational::from((4, i64::from(q) - 1))
        };
        &integral(self.p) + &(&self.beta * &integral(self.p - 1))
    }
}

/// `10^k` exactly.
fn ten(k: i32) -> Rational {
    let power = Rational::from(Integer::from(10).pow(u64::from(k.unsigned_abs())));
    if k < 0 { power.inv() } else { power }
}

/// Entries with poles whose order is far beyond the Taylor order of a chart, scaled so
/// that the first coefficients of a step over the whole segment promise the accuracy:
/// the missing ones are up to `10^90` times as large as these suggest, and the defect at
/// the end of that step does not see them.
#[test]
fn poles_of_orders_beyond_the_taylor_order() {
    let path = (point(&[("x", "0")]), point(&[("x", "1")]));
    let mut largest = 0.0_f64;
    for (digits, guard, order, poles) in [
        (4, 0, 17, &[100, 160, 240, 300, 500, 800][..]),
        (8, 0, 23, &[160, 240, 300, 500, 800]),
        (16, 4, 43, &[300, 500, 800]),
        (26, 0, 53, &[300, 400, 500, 600, 800]),
        (30, 10, 76, &[500, 800]),
    ] {
        for &p in poles {
            for pole in [
                HiddenPole::zero_at_the_end(p),
                HiddenPole::exact_at_the_end(p, order - 1),
                HiddenPole::exact_at_the_end(p, order),
                HiddenPole::exact_at_the_end(p, order + 1),
            ] {
                let c = ten(pole.scale(order, digits + guard));
                let s = system(&[("x", &[&[&format!("eps*({c})*{}", pole.entry())]])], &[]);
                let kernel = kernel(&s, 2);
                let start = vec![vec![P.i(1)], vec![P.zero()]];
                let end = vec![vec![P.i(1)], vec![P.rational(&(&c * &pole.integral()))]];
                // Double-double or fixed-size arithmetic, and MPFR numbers.
                for arithmetic_guard_digits in [options(digits, guard).arithmetic_guard_digits, 160]
                {
                    let what = format!(
                        "p = {p}, beta = {}, {digits} + {guard} + {arithmetic_guard_digits} digits",
                        pole.beta.to_f64()
                    );
                    let solution = exact_case(
                        &kernel,
                        &path.0,
                        &path.1,
                        None,
                        &start,
                        &end,
                        &FlowOptions {
                            arithmetic_guard_digits,
                            ..options(digits, guard)
                        },
                        &what,
                    );
                    let bits = solution.diagnostics.working_bits;
                    assert_eq!(bits > 508, arithmetic_guard_digits == 160, "{what}: {bits}");
                    largest = largest.max(check(&solution, &end, &what));
                }
            }
        }
    }
    println!("largest ratio of the true to the reported error: {largest:.3e}");
}

/// Poles of high order in other places of a connection: in its blocks at `eps = 0`, where
/// the bounds of errors grow with them, under real and complex square roots, as pairs of
/// complex poles, and next to a boundary error that only they carry on.
#[test]
fn hidden_poles_in_blocks_roots_and_inherited_errors() {
    let path = (point(&[("x", "0")]), point(&[("x", "1")]));
    for (digits, guard, p) in [(4, 0, 100), (8, 0, 160), (16, 4, 300), (30, 10, 500)] {
        let o = options(digits, guard);
        let pole = HiddenPole::zero_at_the_end(p);
        // The integral of the entry is between 0.1 and 1.
        let integral = pole.integral();
        let c = ten(-(integral.to_f64().abs().log10().ceil() as i32));
        let entry = format!("({c})*{}", pole.entry());
        let integral = P.rational(&(&c * &integral));
        let exact = |rows: &[&[&str]], start: Vec<C>, end: Vec<C>, what: &str| {
            let kernel = kernel(&system(&[("x", rows)], &[]), 1);
            exact_case(
                &kernel,
                &path.0,
                &path.1,
                None,
                &[start],
                &[end],
                &o,
                &format!("{what}, p = {p}, {digits} + {guard} digits"),
            );
        };
        exact(
            &[&[&entry]],
            vec![P.i(1)],
            vec![P.exp(&integral)],
            "diagonal entry",
        );
        // A rotation by the integral.
        let (i, half) = (P.complex(0, 1), ratio(1, 2));
        let turned = P.exp(&P.mul(&i, &integral));
        let back = P.exp(&P.mul(&P.complex(0, -1), &integral));
        let cosine = P.mul(&half, &P.add(&turned, &back));
        let sine = P.mul(&P.complex(0, -1), &P.mul(&half, &P.sub(&turned, &back)));
        exact(
            &[&["0", &entry], &[&format!("-{entry}"), "0"]],
            vec![P.i(1), P.zero()],
            vec![cosine, P.neg(&sine)],
            "rotation",
        );
        // An error of the first component, carried on by the hidden pole alone.
        let kernel = kernel(&system(&[("x", &[&["0", "0"], &[&entry, "0"]])], &[]), 1);
        let zero = vec![vec![P.zero(); 2]];
        let mut errors = zero_errors(&zero);
        errors[0][0] = Float::with_val(64, 1e-40);
        let solution = run(&kernel, (&path.0, &path.1), None, &zero, &errors, &o).unwrap();
        let inherited = P.scale(&integral, 1, 1).re.to_f64().abs() * 1e-40;
        let error = solution.errors[0][1].to_f64();
        assert!(
            error >= inherited && error < 1e3 * inherited,
            "{error:e} {inherited:e}"
        );
    }
    // (4 / (4 - x))^q with a half-integer q, as a root, and (z / (z - x))^q with z = 4 + i.
    // With the factor (x - 1) / (z - 1) the entry vanishes at the end.
    for (digits, guard, odd) in [(4, 0, 121_i64), (8, 0, 161), (16, 4, 301)] {
        let o = options(digits, guard);
        for (z, text) in [(P.i(4), "4"), (P.complex(4, 1), "(4+𝑖)")] {
            let radicand = format!("{text}^{odd}/({text}-x)^{odd}");
            let end = P.sub(&z, &P.i(1));
            let base = P.div(&z, &end);
            // int (z / (z - x))^q = z / (q - 1) ((z / (z - 1))^(q - 1) - 1)
            let integral = |twice: i64| {
                let power = P.exp(&P.mul(&ratio(twice - 2, 2), &P.log(&base)));
                let factor = P.mul(&z, &ratio(2, twice - 2));
                P.mul(&factor, &P.sub(&power, &P.i(1)))
            };
            // (z / (z - x))^q (x - 1) / (z - 1) = (z / (z - x))^q - z / (z - 1) (...)^(q - 1)
            let entry = format!("eps*r*(x-1)/({text}-1)");
            let total = P.sub(&integral(odd), &P.mul(&base, &integral(odd - 2)));
            let c = -(P.norm(&total).to_f64().log10().ceil() as i32) - (digits + guard) as i32 / 2;
            let entry = format!("({})*{entry}", ten(c));
            let total = P.mul(&total, &P.rational(&ten(c)));
            let s = system(&[("x", &[&[&entry]])], &[("r", &radicand)]);
            let kernel = kernel(&s, 2);
            let start = vec![vec![P.i(1)], vec![P.zero()]];
            let at_end = vec![vec![P.i(1)], vec![total]];
            let sheets = germ(&[("r", RootSheet::Principal)]);
            let what = format!("root, z = {text}, power {odd}, {digits} + {guard} digits");
            let solution = run(
                &kernel,
                (&path.0, &path.1),
                Some(&sheets),
                &start,
                &zero_errors(&start),
                &o,
            )
            .unwrap_or_else(|error| panic!("{what}: {error}"));
            check(&solution, &at_end, &what);
            // The sheet of the continued root: half of the phase of its square.
            let phase = P.mul(&ratio(odd, 2), &P.log(&base)).im.to_f64();
            let turns = (phase / std::f64::consts::PI).round() as i64;
            let sheet = if turns % 2 == 0 {
                RootSheet::Principal
            } else {
                RootSheet::Opposite
            };
            let germ = solution.germ.unwrap();
            assert_eq!(germ.sheets[&symbol("r")], sheet, "{what}");
        }
    }
    // An irreducible factor of high degree, whose zeros lie on a circle around 4: binary64
    // resolves the norm of its inverse on small disks only.
    let pole = |j: i64| {
        let q = 101 * (j + 1) - 1;
        let powers = P.sub(&P.powi(&ratio(1, 3), q), &P.powi(&ratio(1, 4), q));
        P.mul(&powers, &P.scale(&P.powi(&P.i(2), j), 1, q))
    };
    let integral = (0..20).fold(P.zero(), |sum, j| P.add(&sum, &pole(j)));
    let integral = P.mul(&integral, &P.powi(&P.i(3), 101));
    let s = system(&[("x", &[&["eps*3^101/((4-x)^101-2)"]])], &[]);
    let kernel_of_degree = kernel(&s, 2);
    for (digits, guard) in PROFILES {
        exact_case(
            &kernel_of_degree,
            &path.0,
            &path.1,
            None,
            &[vec![P.i(1)], vec![P.zero()]],
            &[vec![P.i(1)], vec![integral.clone()]],
            &options(digits, guard),
            &format!("factor of degree 101, {digits} + {guard} digits"),
        );
    }
    // A pair of complex poles of high order: 1 / (16 + x^2)^p, against shorter segments.
    for (digits, guard, p) in [(4, 0, 160), (16, 4, 500)] {
        let entry = format!("eps*16^{p}*(1-x)/(16+(x-1)^2)^{p}");
        let kernel = kernel(&system(&[("x", &[&[&entry]])], &[]), 2);
        let start = vec![vec![P.i(1)], vec![P.zero()]];
        let errors = zero_errors(&start);
        let request = KernelRequest::new(&path.0, &path.1, None, &start, &errors, 250)
            .with_complete_errors(true);
        let waypoints = (1..8)
            .map(|k| point(&[("x", &format!("{k}/8"))]))
            .collect::<Vec<_>>();
        let reference = kernel
            .transport_path(
                &request,
                &waypoints,
                &options(40, 10),
                &RunContext::default(),
            )
            .unwrap();
        // int_0^1 u / (16 + u^2)^p du in u = 1 - x.
        let power = &Rational::from((16, 17)).pow(p - 1) - &Rational::one();
        let exact = &power * &Rational::from((-16, 2 * (p as i64 - 1)));
        let exact = vec![vec![P.i(1)], vec![P.rational(&exact)]];
        check(&reference, &exact, "pair of poles, reference");
        exact_case(
            &kernel,
            &path.0,
            &path.1,
            None,
            &start,
            &exact,
            &options(digits, guard),
            &format!("pair of poles, p = {p}, {digits} + {guard} digits"),
        );
    }
}

/// Blocks of `A_0` whose entries vanish to a high order at the center: their
/// propagators have a lower Taylor order than the chart, and still carry the errors that
/// the entries couple.
#[test]
fn blocks_whose_entries_begin_late() {
    let path = (point(&[("x", "0")]), point(&[("x", "1")]));
    let mut largest = 0.0_f64;
    for (first, second) in [
        ("(7-6*x-3*x^2)*x^41/(78^12-8^12*x^12)", "(13+4*x+x^2)*x^22"),
        ("x^30/10^20", "23*x^22/(1+x^9/9^9)"),
        ("x^17/(9-x)^20", "40*x^39"),
        ("50*x^49", "20*x^19"),
    ] {
        let kernel = kernel(&system(&[("x", &[&["0", first], &[second, "0"]])], &[]), 1);
        for values in [
            vec![vec![ratio(3, 2), P.i(2)]],
            vec![vec![P.zero(), P.zero()]],
        ] {
            let what = format!("{first}, {second}");
            let reference = run(
                &kernel,
                (&path.0, &path.1),
                None,
                &values,
                &zero_errors(&values),
                &options(45, 15),
            )
            .unwrap();
            for (digits, guard) in [(8, 4), (12, 4), (16, 4), (20, 6), (30, 10)] {
                let o = options(digits, guard);
                let solution = run(
                    &kernel,
                    (&path.0, &path.1),
                    None,
                    &values,
                    &zero_errors(&values),
                    &o,
                )
                .unwrap();
                largest = largest.max(check(&solution, &reference.coefficients, &what));
            }
            // An error of either component reaches the other one.
            for component in 0..2 {
                let mut errors = zero_errors(&values);
                errors[0][component] = Float::with_val(64, 1e-12);
                let mut moved = values.clone();
                moved[0][component] = P.add(&moved[0][component], &real("1e-12"));
                let o = options(8, 8);
                let solution =
                    run(&kernel, (&path.0, &path.1), None, &values, &errors, &o).unwrap();
                let path = (&path.0, &path.1);
                let what = format!("{what}, component {component}");
                let ratio = covers_moved(&kernel, path, &solution, &moved, &options(40, 12), &what);
                largest = largest.max(ratio);
            }
        }
    }
    assert!(largest > 0.1 && largest <= 1.0, "{largest}");
}

/// Entries that fall by a hundred orders of magnitude along the segment, whose Taylor
/// coefficients in the first unit are up to `10^30` times their values: the recurrence in
/// fixed point errs on the scale of the largest ones, also where the step is shortened.
#[test]
fn fixed_point_errors_follow_the_largest_coefficients() {
    let path = (point(&[("x", "0")]), point(&[("x", "1")]));
    let waypoints = (1..16)
        .map(|k| point(&[("x", &format!("{k}/16"))]))
        .collect::<Vec<_>>();
    let mut largest = 0.0_f64;
    for (lower, diagonal) in [
        (
            "(-4+9*x-8*x^2)*x^36/(70+8*x)^4",
            "eps*11*x^24*(1-x)*(44-8*x)^400/44^400",
        ),
        ("(28-8*x)^200/28^200", "eps*(28-8*x)^200/28^200"),
        ("eps*(1-x)*20^400/(20+8*x)^400", "(44-8*x)^400/44^400"),
    ] {
        let kernel = kernel(
            &system(&[("x", &[&["0", "0"], &[lower, diagonal]])], &[]),
            3,
        );
        let values = vec![
            vec![ratio(3, 2), P.i(2)],
            vec![ratio(1, 2), P.i(7)],
            vec![ratio(5, 2), ratio(4, 3)],
        ];
        let errors = zero_errors(&values);
        let transport = |waypoints: &[BTreeMap<Symbol, Atom>], o: &FlowOptions| {
            let request = KernelRequest::new(&path.0, &path.1, None, &values, &errors, 200)
                .with_complete_errors(true);
            let context = RunContext::default();
            kernel
                .transport_path(&request, waypoints, o, &context)
                .unwrap()
        };
        // In MPFR arithmetic, whose numbers have their own exponents.
        let precise = FlowOptions {
            arithmetic_guard_digits: 160,
            ..options(45, 15)
        };
        let reference = transport(&waypoints, &precise);
        for (digits, guard) in [(8, 4), (12, 4), (16, 4), (20, 6), (30, 10)] {
            for series_order in [60, 160] {
                let o = FlowOptions {
                    series_order,
                    ..options(digits, guard)
                };
                let what = format!("{diagonal}, {digits} + {guard} digits, {series_order}");
                let solution = transport(&[], &o);
                largest = largest.max(check_against(solution, &reference, &what));
            }
        }
    }
    println!("largest ratio of the true to the reported error: {largest:.3e}");
}

/// A rational function without zeros of its denominator on `[0, 1]`: powers of
/// `x` and `1 - x` that hide it from the low Taylor orders and from the end of the
/// segment, and poles of several orders, complex poles and lacunary denominators
/// at different distances. With `far`, poles of orders far beyond the Taylor order too,
/// with the value one where they are largest.
fn hidden_entry(random: &mut Random, far: bool) -> String {
    let mut numerator = format!("({}", random.nonzero(20));
    if random.below(2) == 0 {
        numerator += &format!("+{}*x+{}*x^2", random.nonzero(9), random.nonzero(9));
    }
    numerator += ")";
    if random.below(2) == 0 {
        numerator += &format!("*x^{}", random.integer(1, 45));
    }
    if random.below(2) == 0 {
        numerator += &format!("*(1-x)^{}", random.integer(1, 3));
    }
    let distance = [1, 3, 8, 20, 36, 70][random.below(6) as usize];
    let power = random.integer(1, 4);
    if far && random.below(2) == 0 {
        let distance = [20, 36, 70][random.below(3) as usize];
        let power = [40, 90, 200, 400][random.below(4) as usize];
        let root = distance + 8;
        let factor = match random.below(4) {
            0 => format!("{distance}^{power}/({root}-8*x)^{power}"),
            1 => format!("{distance}^{power}/({distance}+8*x)^{power}"),
            2 => format!("({root}-8*x)^{power}/{root}^{power}"),
            _ => format!(
                "{distance}^{}/({distance}^2+(8*x-{})^2)^{power}",
                2 * power,
                random.integer(0, 8)
            ),
        };
        return format!("{numerator}*{factor}");
    }
    let denominator = match random.below(5) {
        0 => "1".into(),
        1 => format!("({distance}+8*x)^{power}"),
        2 => format!("({distance}+8-8*x)^{power}"),
        3 => format!("({distance}^2+(8*x-{})^2)^{power}", random.integer(0, 8)),
        _ => {
            let n = [3, 8, 12, 16, 24, 32, 45][random.below(7) as usize];
            let z = 8 + distance;
            format!("({z}^{n}-8^{n}*x^{n})")
        }
    };
    format!("{numerator}/{denominator}")
}

/// [`check`] against a solution whose own errors count: it may have fewer bits.
fn check_against(mut solution: KernelSolution, reference: &KernelSolution, what: &str) -> f64 {
    let errors = solution.errors.iter_mut().flatten();
    for (error, other) in errors.zip(reference.errors.iter().flatten()) {
        *error = error.clone() + other.clone();
    }
    check(&solution, &reference.coefficients, what)
}

/// Random rational connections built to hide from a Taylor series and from a test
/// of the defect at the end of a step, against transports with 60 digits.
/// Set `RUSTFLOW_ALGEBRAIC_CASES` for more cases.
#[test]
fn random_rational_connections_lie_within_their_errors() {
    random_rational_connections(0x0000_DD5E_21E5_A7AA, false);
}

/// The same with poles and zeros of orders up to 400, and with boundary errors of single
/// coefficients, which only the connection carries to the others.
#[test]
fn random_connections_with_hidden_poles_lie_within_their_errors() {
    random_rational_connections(0x0000_B01D_FACE_D0E5, true);
}

fn random_rational_connections(seed: u64, far: bool) {
    let mut random = Random(seed);
    let (mut completed, mut inaccurate, mut largest) = (0, 0, 0.0_f64);
    let (mut inherited, mut largest_inherited) = (0, 0.0_f64);
    let path = (point(&[("x", "0")]), point(&[("x", "1")]));
    let cases = cases(if far { 12 } else { 40 });
    for case in 0..cases {
        let n = random.integer(2, 4) as usize;
        let rows = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let lower = j < i;
                        if !(random.below(10) < if lower { 8 } else { 4 }) {
                            return "0".to_string();
                        }
                        // Sometimes a block of A_0 that couples both ways.
                        if lower || random.below(6) == 0 {
                            hidden_entry(&mut random, far)
                        } else {
                            format!("eps*{}", hidden_entry(&mut random, far))
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let columns = rows
            .iter()
            .map(|row| row.iter().map(String::as_str).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let slices = columns.iter().map(Vec::as_slice).collect::<Vec<_>>();
        let kernel = kernel(&system(&[("x", &slices)], &[]), 3);
        let start = (0..3)
            .map(|_| {
                (0..n)
                    .map(|_| ratio(random.nonzero(30), random.integer(1, 9)))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let errors = zero_errors(&start);
        let transport_from = |start: &[Vec<C>], errors: &[Vec<Float>], digits, guard| {
            run(
                &kernel,
                (&path.0, &path.1),
                None,
                start,
                errors,
                &FlowOptions {
                    series_order: 160,
                    ..options(digits, guard)
                },
            )
        };
        let transport = |digits, guard| transport_from(&start, &errors, digits, guard);
        let reference = match transport(45, 15) {
            Ok(reference) => reference,
            // Solutions that grow by many orders of magnitude.
            Err(Error::Accuracy(_) | Error::InsufficientPrecision { .. }) => {
                inaccurate += 1;
                continue;
            }
            Err(error) => panic!("case {case}, {rows:?}: {error}"),
        };
        for (digits, guard) in [(8, 4), (12, 4), (16, 4), (20, 6), (30, 10)] {
            let what = format!("case {case}, {digits} + {guard} digits, {rows:?}");
            match transport(digits, guard) {
                Ok(solution) => {
                    completed += 1;
                    largest = largest.max(check_against(solution, &reference, &what));
                }
                Err(Error::Accuracy(_) | Error::InsufficientPrecision { .. }) => inaccurate += 1,
                Err(error) => panic!("{what}: {error}"),
            }
        }
        if !far {
            continue;
        }
        // A boundary error of one coefficient, and the solution that starts from there.
        let (e, i) = (random.below(3) as usize, random.below(n as u64) as usize);
        let mut errors = errors.clone();
        errors[e][i] = Float::with_val(64, 1e-10);
        let mut moved = start.clone();
        moved[e][i] = P.add(&moved[e][i], &real("1e-10"));
        let what = format!("case {case}, error of coefficient ({e}, {i}), {rows:?}");
        let Ok(moved) = transport_from(&moved, &zero_errors(&start), 45, 15) else {
            continue;
        };
        if let Ok(solution) = transport_from(&start, &errors, 4, 12) {
            inherited += 1;
            largest_inherited = largest_inherited.max(check_against(solution, &moved, &what));
        }
    }
    println!(
        "{cases} cases: {completed} completed, {inaccurate} without the accuracy; largest ratio of the true to the reported error {largest:.6}; {inherited} with a boundary error, {largest_inherited:.6}"
    );
    assert!(completed > 4 * inaccurate, "{completed} {inaccurate}");
    assert!(!far || 4 * inherited > cases, "{inherited}");
}

/// Chains of integrals that are longer than the Taylor order of any propagator:
/// only the first component has an error, and the last one inherits it.
#[test]
fn chains_of_integrals_inherit_errors_to_their_end() {
    let length = 17;
    for (rate, distance, epsilon) in [
        ("1", 0, false),
        ("10", 0, false),
        ("-3/(x+5)", 5, false),
        ("1/(x+1/4)", 1, false),
        ("1", 0, true),
        ("20/(x+5)", 5, true),
    ] {
        let rows = (0..length)
            .map(|i| {
                (0..length)
                    .map(|j| match i == j + 1 {
                        true if epsilon => format!("eps*({rate})"),
                        true => rate.to_owned(),
                        false => "0".into(),
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let rows = rows
            .iter()
            .map(|row| row.iter().map(String::as_str).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let rows = rows.iter().map(Vec::as_slice).collect::<Vec<_>>();
        let orders = if epsilon { length } else { 1 };
        let kernel = kernel(&system(&[("x", &rows)], &[]), orders);
        let path = (point(&[("x", "0")]), point(&[("x", "1")]));
        // Zero everywhere, and one in the first component.
        for first in [0, 1] {
            let mut values = vec![vec![P.zero(); length]; orders];
            values[0][0] = P.i(first);
            let mut errors = zero_errors(&values);
            errors[0][0] = Float::with_val(64, 1e-9);
            let solution = run(
                &kernel,
                (&path.0, &path.1),
                None,
                &values,
                &errors,
                &options(1, 23),
            )
            .unwrap();
            let mut moved = values.clone();
            moved[0][0] = P.add(&moved[0][0], &real("1e-9"));
            let what = format!("chain {rate} {distance} {epsilon} {first}");
            covers_moved(
                &kernel,
                (&path.0, &path.1),
                &solution,
                &moved,
                &options(40, 20),
                &what,
            );
            // Not far above it either.
            let last = &solution.errors[if epsilon { length - 1 } else { 0 }][length - 1];
            assert!(last.to_f64() < 1e-2, "{what}: {last}");
        }
    }
}

/// Zeros of a letter next to the segment: complex ones on both sides, a zero
/// beyond its end, and a double zero on the line beyond it.
#[test]
fn singular_points_next_to_the_segment() {
    // y = ((x - 1/3)^2 + d^2)^(+-1/3)
    for n in [2_u32, 8, 20, 35] {
        for sign in [1_i64, -1] {
            let d2 = &tenth(n) * &tenth(n);
            let s = system(
                &[("x", &[&[&format!("{sign}*2*(x-1/3)/(3*((x-1/3)^2+{d2}))")]])],
                &[],
            );
            let kernel = kernel(&s, 1);
            let value = |x: &Rational| {
                let shift = x - &Rational::from((1, 3));
                vec![vec![power(
                    &P.rational(&(&(&shift * &shift) + &d2)),
                    (sign, 3),
                )]]
            };
            let (a, b) = (Rational::zero(), Rational::one());
            // Where the solution is small, its errors are not.
            let guard = if sign > 0 { 8 + n } else { 8 };
            let solution = exact_case(
                &kernel,
                &rational_point("x", &a),
                &rational_point("x", &b),
                None,
                &value(&a),
                &value(&b),
                &FlowOptions {
                    max_steps: 3000,
                    ..options(16, guard)
                },
                &format!("complex zeros at 10^-{n}, power {sign}/3"),
            );
            assert!(
                solution.diagnostics.steps as u32 > n,
                "{:?}",
                solution.diagnostics
            );
        }
    }
    // A zero beyond the end; y = (1 + 10^-n - x)^(1/3).
    for n in [3_u32, 30, 60] {
        let d = tenth(n);
        let s = system(&[("x", &[&[&format!("-1/(3*(1+{d}-x))")]])], &[]);
        let kernel = kernel(&s, 1);
        let value = |x: &Rational| {
            vec![vec![power(
                &P.rational(&(&(&Rational::one() + &d) - x)),
                (1, 3),
            )]]
        };
        for (a, b) in [(0, 1), (1, 0)].map(|(a, b)| (Rational::from(a), Rational::from(b))) {
            exact_case(
                &kernel,
                &rational_point("x", &a),
                &rational_point("x", &b),
                None,
                &value(&a),
                &value(&b),
                &options(16, if a.is_zero() { 6 } else { 6 + n / 2 }),
                &format!("zero 10^-{n} beyond the end"),
            );
        }
    }
    // A double zero of the restriction at x = 2 for y = 0, and two close ones
    // for small y; w = (x^3 - x^2 - 8 x + 12 + y)^(2/5).
    let letter = "x^3-x^2-8*x+12+y";
    let s = system(
        &[
            ("x", &[&[&format!("2*(3*x^2-2*x-8)/(5*({letter}))")]]),
            ("y", &[&[&format!("2/(5*({letter}))")]]),
        ],
        &[],
    );
    let kernel = kernel(&s, 1);
    let value = |x: &Rational, y: &Rational| {
        let cubic = &(&(&(&(&(x * x) * x) - &(x * x)) - &(&Rational::from(8) * x))
            + &Rational::from(12))
            + y;
        vec![vec![power(&P.rational(&cubic), (2, 5))]]
    };
    let at = |x: &Rational, y: &Rational| {
        BTreeMap::from([
            (symbol("x"), Atom::num(x.clone())),
            (symbol("y"), Atom::num(y.clone())),
        ])
    };
    for y in [Rational::zero(), tenth(30), -tenth(30), tenth(12)] {
        for (a, b) in [((0, 1), (3, 2)), ((3, 2), (-1, 1)), ((-2, 1), (199, 100))] {
            let (a, b) = (Rational::from(a), Rational::from(b));
            exact_case(
                &kernel,
                &at(&a, &y),
                &at(&b, &y),
                None,
                &value(&a, &y),
                &value(&b, &y),
                &options(16, 8),
                "tangent line",
            );
        }
        // Through the double zero: only where the close zeros are not real.
        let (a, b) = (Rational::from(1), Rational::from(3));
        let (start, end) = (at(&a, &y), at(&b, &y));
        let values = value(&a, &y);
        let result = run(
            &kernel,
            (&start, &end),
            None,
            &values,
            &zero_errors(&values),
            &options(16, 30),
        );
        if y > Rational::zero() {
            check(&result.unwrap(), &value(&b, &y), "between complex zeros");
        } else {
            assert!(matches!(result, Err(Error::Unsupported(_))));
        }
    }
}

/// Singular points at distances that the step control cannot represent end in an
/// error, never in a panic or a wrong result.
#[test]
fn distances_below_the_binary64_range_are_errors() {
    for n in [200_u32, 300, 320, 400, 1000] {
        let d = tenth(n);
        let s = system(&[("x", &[&[&format!("1/(x-1-{d})")]])], &[]);
        let kernel = kernel(&s, 1);
        let values = vec![vec![P.i(1)]];
        for (a, b) in [("0", "1"), ("1", "0"), ("1", "1-1/7")] {
            let result = run(
                &kernel,
                (&point(&[("x", a)]), &point(&[("x", b)])),
                None,
                &values,
                &zero_errors(&values),
                &FlowOptions {
                    max_steps: 400,
                    ..options(16, 6)
                },
            );
            match result {
                Err(
                    Error::Limit(_)
                    | Error::Numerical(_)
                    | Error::Accuracy(_)
                    | Error::InsufficientPrecision { .. },
                ) => {}
                other => panic!("10^-{n} {a} {b}: {other:?}"),
            }
        }
    }
}

/// Entries in which the terms of different roots cancel: their rounding is that
/// of the terms.
#[test]
fn cancelling_terms_enter_the_rounding() {
    for n in [6_u32, 14, 22, 30] {
        let d = tenth(n);
        // 1 / (r + w) = (w - r) / d
        let s = system(
            &[("x", &[&["1/(r+w)"]])],
            &[("r", "x"), ("w", &format!("x+{d}"))],
        );
        let kernel = kernel(&s, 1);
        let value = |x: (i64, i64)| {
            let x = Rational::from(x);
            let cube = |y: &Rational| power(&P.rational(y), (3, 2));
            let difference = P.sub(&cube(&(&x + &d)), &cube(&x));
            let exponent = P.div(&P.scale(&difference, 2, 3), &P.rational(&d));
            vec![vec![P.exp(&exponent)]]
        };
        let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
        for (digits, guard) in [(16, 4), (16, 8), (30, 10)] {
            let solution = exact_case(
                &kernel,
                &point(&[("x", "1")]),
                &point(&[("x", "3")]),
                Some(&sheets),
                &value((1, 1)),
                &value((3, 1)),
                &options(digits, guard),
                &format!("cancellation of {n} digits at {digits}+{guard}"),
            );
            // Double-double arithmetic holds 32 digits.
            if n + digits + guard > 32 {
                assert!(
                    solution.diagnostics.working_bits > 106
                        || solution.diagnostics.budget_relaxations > 0,
                    "{n} {digits} {guard} {:?}",
                    solution.diagnostics
                );
            }
        }
    }
}

/// Roots of complex radicands that turn around the origin, and products of two
/// of them.
#[test]
fn complex_roots_are_continued() {
    // R = (x + i)^2 + 1/100 turns through the negative real axis at x = 0;
    // r and exp(r).
    let s = system(
        &[("x", &[&["(x+𝑖)/r^2", "0"], &["0", "(x+𝑖)/r"]])],
        &[("r", "(x+𝑖)^2+1/100")],
    );
    let kernel_of = kernel(&s, 1);
    // -(x + i) sqrt(1 + 1 / (100 (x + i)^2)) is the principal root at x = -3.
    let root = |x: i64| {
        let z = P.complex(x, 1);
        let inner = P.add(&P.i(1), &P.div(&ratio(1, 100), &P.mul(&z, &z)));
        P.neg(&P.mul(&z, &P.pow(&inner, &ratio(1, 2))))
    };
    for (start, end, sheet) in [
        (-3, 3, RootSheet::Opposite),
        (-3, -1, RootSheet::Principal),
        (3, -3, RootSheet::Principal),
    ] {
        let own = |x: i64| {
            if x < 0 {
                RootSheet::Principal
            } else {
                RootSheet::Opposite
            }
        };
        assert_eq!(own(end), sheet);
        let values = |x: i64| vec![vec![root(x), P.exp(&root(x))]];
        for (digits, guard) in [(16, 6), (30, 10)] {
            let at_start = values(start);
            let sheets = germ(&[("r", own(start))]);
            let solution = run(
                &kernel_of,
                (
                    &point(&[("x", &start.to_string())]),
                    &point(&[("x", &end.to_string())]),
                ),
                Some(&sheets),
                &at_start,
                &zero_errors(&at_start),
                &options(digits, guard),
            )
            .unwrap();
            check(&solution, &values(end), "turning root");
            assert_eq!(solution.germ, Some(germ(&[("r", sheet)])));
        }
    }
    // sqrt(x + i) sqrt(x - i) = sqrt(x^2 + 1): asinh, through a product of two
    // complex roots whose imaginary parts cancel; and their quotient, a phase.
    let s = system(
        &[("x", &[&["1/(r*w)", "0"], &["0", "-𝑖/(x^2+1)"]])],
        &[("r", "x+𝑖"), ("w", "x-𝑖")],
    );
    let kernel_of = kernel(&s, 1);
    let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
    let values = |x: (i64, i64)| {
        let x = ratio(x.0, x.1);
        let i = P.complex(0, 1);
        let root = P.pow(&P.add(&P.mul(&x, &x), &P.i(1)), &ratio(1, 2));
        // r / w = exp(i (pi/2 - atan x)) = (x + i) / sqrt(x^2 + 1)
        vec![vec![P.add(&x, &root), P.div(&P.add(&x, &i), &root)]]
    };
    for (start, end) in [((-7, 2), (5, 1)), ((5, 1), (-1, 3)), ((1, 1000), (2, 1))] {
        for (digits, guard) in [(16, 4), (30, 10)] {
            exact_case(
                &kernel_of,
                &point(&[("x", &format!("{}/{}", start.0, start.1))]),
                &point(&[("x", &format!("{}/{}", end.0, end.1))]),
                Some(&sheets),
                &values(start),
                &values(end),
                &options(digits, guard),
                "two complex roots",
            );
        }
    }
}

/// Radicands next to the negative real axis, where the principal root jumps: the
/// side is decided by the exact radicand, however close it lies.
#[test]
fn sheets_next_to_the_negative_axis_are_exact() {
    for n in [1_u32, 20, 40, 119, 125, 330, 1100] {
        for sign in [1_i64, -1] {
            // r^2 = -x + i sign 10^-n, exp(r), and the same over x + 3.
            let d = &Rational::from(sign) * &tenth(n);
            let s = system(
                &[(
                    "x",
                    &[&["-1/(2*r)", "0"], &["0", "(-3-𝑖*DD)/(2*w*(x+3)^2)"]],
                )],
                &[],
            );
            let replace = |a: &Atom| {
                a.replace(Atom::var(symbol("DD")))
                    .with(Atom::num(d.clone()))
            };
            let mut s = s;
            for row in s.derivatives.values_mut().flatten() {
                for entry in row {
                    *entry = replace(entry);
                }
            }
            s.roots = [("r", "-x+𝑖*DD"), ("w", "(-x+𝑖*DD)/(x+3)")]
                .map(|(name, radicand)| symbolica_amflow::algebraic::SquareRoot {
                    symbol: symbol(name),
                    radicand: replace(&atom(radicand)),
                })
                .to_vec();
            let kernel = kernel(&s, 1);
            for sheet in [RootSheet::Principal, RootSheet::Opposite] {
                let value = |x: i64| {
                    let radicand = C::new(P.i(-x).re, P.rational(&d).re);
                    let root = |radicand: &C| {
                        let root = P.pow(radicand, &ratio(1, 2));
                        if sheet == RootSheet::Principal {
                            root
                        } else {
                            P.neg(&root)
                        }
                    };
                    let quotient = P.scale(&radicand, 1, x + 3);
                    vec![vec![P.exp(&root(&radicand)), P.exp(&root(&quotient))]]
                };
                let sheets = germ(&[("r", sheet), ("w", sheet)]);
                for (digits, guard) in [(16, 6), (30, 10)] {
                    exact_case(
                        &kernel,
                        &point(&[("x", "1")]),
                        &point(&[("x", "2")]),
                        Some(&sheets),
                        &value(1),
                        &value(2),
                        &options(digits, guard),
                        &format!("imaginary part {sign} 10^-{n}"),
                    );
                }
            }
        }
    }
    // Exactly on the axis the principal root is +i sqrt(x).
    let kernel = kernel(&system(&[("x", &[&["-1/(2*r)"]])], &[("r", "-x+0*𝑖")]), 1);
    let value = |x: i64| {
        let root = P.mul(&P.complex(0, 1), &power(&P.i(x), (1, 2)));
        vec![vec![P.exp(&root)]]
    };
    exact_case(
        &kernel,
        &point(&[("x", "1")]),
        &point(&[("x", "2")]),
        Some(&germ(&[("r", RootSheet::Principal)])),
        &value(1),
        &value(2),
        &options(16, 6),
        "on the axis",
    );
}

/// Coordinates at both ends of and beyond the binary64 range: the polynomials
/// are restricted exactly.
#[test]
fn coordinates_of_any_size() {
    // (x / x0)^(5/3) and (x y + 1)^(1/2) for x y of order one.
    let s = system(
        &[
            ("x", &[&["5/(3*x)", "0"], &["0", "y/(2*(x*y+1))"]]),
            ("y", &[&["0", "0"], &["0", "x/(2*(x*y+1))"]]),
        ],
        &[],
    );
    let kernel = kernel(&s, 1);
    for n in [0_u32, 30, 150, 290, 400] {
        let ten = Rational::from((Integer::from(10).pow(u64::from(n)), Integer::one()));
        for big in [true, false] {
            let unit = if big { ten.clone() } else { tenth(n) };
            let at = |x: (i64, i64), y: (i64, i64)| {
                (&Rational::from(x) * &unit, &Rational::from(y) / &unit)
            };
            let coordinates = |(x, y): &(Rational, Rational)| {
                BTreeMap::from([
                    (symbol("x"), Atom::num(x.clone())),
                    (symbol("y"), Atom::num(y.clone())),
                ])
            };
            let (a, b) = (at((1, 1), (3, 1)), at((7, 2), (1, 5)));
            let value = |(x, y): &(Rational, Rational)| {
                let scaled = P.rational(&(x / &unit));
                let product = P.rational(&(&(x * y) + &Rational::one()));
                vec![vec![power(&scaled, (5, 3)), power(&product, (1, 2))]]
            };
            for (digits, guard) in [(16, 4), (30, 10)] {
                let solution = exact_case(
                    &kernel,
                    &coordinates(&a),
                    &coordinates(&b),
                    None,
                    &value(&a),
                    &value(&b),
                    &options(digits, guard),
                    &format!("coordinates 10^{n} {big}"),
                );
                assert_eq!(
                    solution.diagnostics.working_bits == 106,
                    digits == 16,
                    "{n} {big} {:?}",
                    solution.diagnostics
                );
            }
        }
    }
}

/// `1/(1 - 2 eps)` is expanded in epsilon: `x^((1 + eps) / (1 - 2 eps))`.
#[test]
fn rational_dependence_on_epsilon_is_expanded() {
    let s = system(&[("x", &[&["(1+eps)/(x*(1-2*eps))"]])], &[]);
    let kernel = kernel(&s, 4);
    let value = |x: (i64, i64)| {
        let x = ratio(x.0, x.1);
        let l = P.log(&x);
        // exp(l (3 eps + 6 eps^2 + 12 eps^3 + ...))
        let l2 = P.mul(&l, &l);
        let l3 = P.mul(&l2, &l);
        let orders = [
            P.i(1),
            P.scale(&l, 3, 1),
            P.add(&P.scale(&l, 6, 1), &P.scale(&l2, 9, 2)),
            P.add(
                &P.add(&P.scale(&l, 12, 1), &P.scale(&l2, 18, 1)),
                &P.scale(&l3, 9, 2),
            ),
        ];
        orders
            .iter()
            .map(|order| vec![P.mul(order, &x)])
            .collect::<Vec<_>>()
    };
    for (digits, guard) in [(16, 4), (30, 10)] {
        exact_case(
            &kernel,
            &point(&[("x", "1/3")]),
            &point(&[("x", "5/2")]),
            None,
            &value((1, 3)),
            &value((5, 2)),
            &options(digits, guard),
            "rational epsilon",
        );
    }
}

/// Precisions near the limit of the binary64 accounts.
#[test]
fn high_precision_keeps_its_accounts() {
    let s = system(&[("x", &[&["1/(2*x)", "0"], &["eps/x", "1/(x-3)"]])], &[]);
    let kernel = kernel(&s, 2);
    let value = |x: (i64, i64)| {
        let x = ratio(x.0, x.1);
        let root = power(&x, (1, 2));
        // y2' = y2 / (x - 3) + eps x^(-1/2): y2 = (x - 3) int dx x^(-1/2) / (x - 3)
        let three = power(&P.i(3), (1, 2));
        let logarithm = P.log(&P.div(&P.sub(&three, &root), &P.add(&three, &root)));
        let integral = P.div(&logarithm, &three);
        vec![
            vec![root, P.zero()],
            vec![P.zero(), P.mul(&P.sub(&x, &P.i(3)), &integral)],
        ]
    };
    for (digits, guard) in [(100, 30), (150, 30), (170, 20)] {
        let solution = exact_case(
            &kernel,
            &point(&[("x", "1")]),
            &point(&[("x", "2")]),
            None,
            &value((1, 1)),
            &value((2, 1)),
            &FlowOptions {
                series_order: 400,
                max_precision_attempts: 3,
                ..options(digits, guard)
            },
            "high precision",
        );
        assert!(solution.verified_digits >= digits);
    }
}

/// Errors of boundaries far below the binary64 range are not lost.
#[test]
fn tiny_boundary_errors_survive() {
    let s = system(&[("x", &[&["2/x"]])], &[]);
    let kernel = kernel(&s, 1);
    let path = (point(&[("x", "1")]), point(&[("x", "100")]));
    for error in ["1e-300", "1e-307", "1e-310", "1e-320", "1e-340", "1e-5000"] {
        for value in ["1", "0", "1e-330"] {
            let values = vec![vec![real(value)]];
            let errors = vec![vec![Float::parse(error, Some(120)).unwrap()]];
            let solution = run(
                &kernel,
                (&path.0, &path.1),
                None,
                &values,
                &errors,
                &options(16, 6),
            )
            .unwrap();
            let grown = errors[0][0].clone() * Float::with_val(120, 10_000);
            assert!(solution.errors[0][0] >= grown, "{value} {error}");
            let moved = [vec![P.add(&values[0][0], &real(error))]];
            check(
                &solution,
                &[vec![P.scale(&moved[0][0], 10_000, 1)]],
                "tiny errors",
            );
        }
    }
}

/// Errors that a segment diminishes below the binary64 range are there for a later
/// segment that amplifies them: in a block of one component and in one of two.
#[test]
fn diminished_errors_do_not_vanish() {
    let at = |x: &str, u: &str| point(&[("x", x), ("u", u)]);
    let (start, middle, end) = (at("0", "0"), at("1", "0"), at("1", "1"));
    // Of a boundary of zeros with an error of its last component. Whether the second
    // segment is accepted.
    let covered = |s: &AlgebraicKinematicSystem, after: &[C], growth: i64, digits: u32| {
        let kernel = kernel(s, 1);
        let zero = vec![vec![P.zero(); after.len()]];
        let mut errors = zero_errors(&zero);
        *errors[0].last_mut().unwrap() = Float::with_val(64, 1e-24);
        let inherited = C::new(errors[0].last().unwrap().clone(), P.real(0));
        let mut accepted = false;
        for (end, waypoints, growth) in [
            (&middle, Vec::new(), 0),
            (&end, vec![middle.clone()], growth),
        ] {
            let request = KernelRequest::new(&start, end, None, &zero, &errors, 24)
                .with_complete_errors(true);
            let context = RunContext::default();
            match kernel.transport_path(&request, &waypoints, &options(digits, 4), &context) {
                Ok(solution) => {
                    for (error, factor) in solution.errors[0].iter().zip(after) {
                        let factor = P.mul(factor, &P.exp(&P.i(growth)));
                        let becomes = P.norm(&P.mul(&factor, &inherited));
                        assert!(*error >= becomes, "{growth}: {error} {becomes}");
                    }
                    accepted = true;
                }
                Err(Error::Accuracy(_)) if !waypoints.is_empty() => accepted = false,
                Err(error) => panic!("{error}"),
            }
        }
        accepted
    };
    for digits in [16, 20] {
        for (decay, growth) in [(800, 900), (800, 700), (720, 740), (300, 310)] {
            let s = system(
                &[
                    ("x", &[&[&format!("-{decay}")]]),
                    ("u", &[&[&format!("{growth}")]]),
                ],
                &[],
            );
            let accepted = covered(&s, &[P.exp(&P.i(-decay))], growth, digits);
            assert_eq!(accepted, decay == 300 && digits == 16, "{decay} {growth}");
        }
        for growth in [1_i64, 140, 900] {
            let diagonal = growth.to_string();
            let s = system(
                &[
                    ("x", &[&["-800", "1"], &["1", "-150"]]),
                    ("u", &[&[&diagonal, "0"], &["0", &diagonal]]),
                ],
                &[],
            );
            // The second column of the exponential of the first matrix.
            let root = power(&P.i(650 * 650 + 4), (1, 2));
            let [a, b] = [1, -1].map(|sign| {
                let root = P.scale(&root, sign, 2);
                (P.exp(&P.sub(&root, &P.i(475))), P.add(&root, &P.i(325)))
            });
            let after = [
                P.div(&P.sub(&a.0, &b.0), &root),
                P.div(&P.sub(&P.mul(&a.0, &a.1), &P.mul(&b.0, &b.1)), &root),
            ];
            let accepted = covered(&s, &after, growth, digits);
            assert_eq!(accepted, growth < 900, "{growth}");
        }
    }
    // Large errors that the segment diminishes to less than one, but not below the request.
    let path = (point(&[("x", "0")]), point(&[("x", "1")]));
    let block: &[&[&str]] = &[&["-760", "1/10^10"], &["1/10^10", "-61"]];
    for (rows, error) in [(block, 1e20), (&[&["-760"]], 1e307)] {
        let kernel = kernel(&system(&[("x", rows)], &[]), 1);
        let zero = vec![vec![P.zero(); rows.len()]];
        let mut errors = zero_errors(&zero);
        *errors[0].last_mut().unwrap() = Float::with_val(64, error);
        let transport = |digits: u32| {
            let path = (&path.0, &path.1);
            run(&kernel, path, None, &zero, &errors, &options(digits, 10))
        };
        assert!(matches!(transport(30), Err(Error::Accuracy(_))));
        if rows.len() == 2 {
            // 10^20 exp(-61)
            let error = transport(5).unwrap().errors[0][1].to_f64();
            assert!((3.2213e-7..3.3e-7).contains(&error), "{error:e}");
            // The floor of supplied digits.
            let none = zero_errors(&zero);
            let request = KernelRequest::new(&path.0, &path.1, None, &zero, &none, 20);
            let solution = kernel
                .transport(&request, &options(20, 6), &RunContext::default())
                .unwrap();
            assert!(solution.errors[0][1].to_f64() >= 3.2213e-47);
        }
    }
}

/// Many charts: the products of the propagators are folded into bounds that stay
/// close to the true growth.
#[test]
fn bounds_stay_sharp_over_many_charts() {
    // The elliptic block between its singular points at 0 and 1.
    let elliptic = system(
        &[(
            "m",
            &[
                &["-1/(2*m)", "1/(2*m*(1-m))", "0"],
                &["-1/(2*m)", "1/(2*m)", "0"],
                &["eps", "0", "0"],
            ],
        )],
        &[],
    );
    // A rotation by a large angle in a nilpotent frame.
    let rotation = system(
        &[(
            "m",
            &[
                &["40", "-1601/(1+m)", "0"],
                &["(1+m)", "-40+1/(1+m)", "0"],
                &["eps", "0", "0"],
            ],
        )],
        &[],
    );
    for (name, s, (start, end), slack) in [
        ("elliptic", &elliptic, ("1/2", "1-1/10^9"), 200.0),
        ("rotation", &rotation, ("0", "30"), 1e5),
    ] {
        let kernel = kernel(s, 2);
        let path = (point(&[("m", start)]), point(&[("m", end)]));
        let values = vec![vec![P.i(1), P.i(2), P.i(3)], vec![P.zero(); 3]];
        let errors = vec![vec![Float::with_val(64, 1e-20); 3]; 2];
        let o = FlowOptions {
            max_steps: 3000,
            ..options(2, 22)
        };
        let solution = run(&kernel, (&path.0, &path.1), None, &values, &errors, &o).unwrap();
        assert!(
            solution.diagnostics.steps > 14,
            "{name}: {:?}",
            solution.diagnostics
        );
        let mut largest = 0.0_f64;
        for direction in 0..6 {
            let mut moved = values.clone();
            let target = &mut moved[direction / 3][direction % 3];
            *target = P.add(target, &real("1e-20"));
            largest = largest.max(covers_moved(
                &kernel,
                (&path.0, &path.1),
                &solution,
                &moved,
                &FlowOptions {
                    max_steps: 3000,
                    ..options(40, 20)
                },
                name,
            ));
        }
        assert!(largest * slack > 1.0, "{name}: {largest}");
    }
}

/// Systems and paths with nothing to do.
#[test]
fn trivial_systems_and_paths() {
    // No coupling at all, and a direction in which nothing changes.
    let s = system(
        &[
            ("x", &[&["1/x", "0"], &["0", "0"]]),
            ("y", &[&["0", "0"], &["0", "0"]]),
        ],
        &[],
    );
    let kernel = kernel(&s, 2);
    let values = vec![vec![P.i(3), P.i(5)], vec![P.zero(), P.i(1)]];
    for (a, b, factor) in [
        (("2", "1"), ("2", "7"), 1),
        (("2", "1"), ("6", "1"), 3),
        (("2", "1"), ("2", "1"), 1),
    ] {
        let path = [a, b].map(|(x, y)| point(&[("x", x), ("y", y)]));
        let solution = run(
            &kernel,
            (&path[0], &path[1]),
            None,
            &values,
            &zero_errors(&values),
            &options(16, 4),
        )
        .unwrap();
        check(
            &solution,
            &[vec![P.i(3 * factor), P.i(5)], vec![P.zero(), P.i(1)]],
            "trivial",
        );
    }
    // Components that stay exactly zero.
    let zero = vec![vec![P.zero(); 2]; 2];
    let solution = run(
        &kernel,
        (
            &point(&[("x", "1"), ("y", "1")]),
            &point(&[("x", "3"), ("y", "2")]),
        ),
        None,
        &zero,
        &zero_errors(&zero),
        &options(16, 4),
    )
    .unwrap();
    assert!(
        solution
            .coefficients
            .iter()
            .flatten()
            .all(|x| P.norm(x).is_zero())
    );
    assert!(solution.errors.iter().flatten().all(|x| x.is_zero()));
    // Roots of constants.
    let s = system(
        &[("x", &[&["r", "0"], &["0", "r*w"]])],
        &[("r", "2"), ("w", "-3")],
    );
    if let Ok(kernel) = AlgebraicKernel::new(&s, 1, 1, &RunContext::default()) {
        let value = |x: i64| {
            let two = power(&P.i(2), (1, 2));
            let three = power(&P.i(3), (1, 2));
            let phase = P.mul(&P.complex(0, 1), &P.mul(&two, &three));
            vec![vec![
                P.exp(&P.scale(&two, x, 1)),
                P.exp(&P.scale(&phase, x, 1)),
            ]]
        };
        let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
        exact_case(
            &kernel,
            &point(&[("x", "0")]),
            &point(&[("x", "2")]),
            Some(&sheets),
            &value(0),
            &value(2),
            &options(16, 8),
            "constant radicands",
        );
    }
}

/// Values and errors of very different sizes in one coupled block: errors are
/// bounded component by component.
#[test]
fn components_of_different_sizes_keep_their_own_errors() {
    for n in [0_u32, 10, 40, 100] {
        let scale = Rational::from((Integer::from(10).pow(u64::from(n)), Integer::one()));
        // A gauge transform diag(1, scale) of the elliptic block.
        let s = system(
            &[(
                "m",
                &[
                    &["-1/(2*m)", &format!("1/(2*m*(1-m)*{scale})")],
                    &[&format!("-{scale}/(2*m)"), "1/(2*m)"],
                ],
            )],
            &[],
        );
        let kernel = kernel(&s, 1);
        let path = (point(&[("m", "3/10")]), point(&[("m", "9/10")]));
        let values = vec![vec![
            ratio(17, 10),
            P.mul(&ratio(14, 10), &P.rational(&scale)),
        ]];
        let errors = vec![vec![
            Float::with_val(64, 1e-25),
            Float::with_val(64, 1e-25) * Float::with_val(64, scale.to_f64()),
        ]];
        let solution = run(
            &kernel,
            (&path.0, &path.1),
            None,
            &values,
            &errors,
            &options(16, 6),
        )
        .unwrap();
        // The error of the small component does not know of the large one.
        assert!(
            solution.errors[0][0].to_f64() < 1e-20,
            "{n}: {}",
            solution.errors[0][0]
        );
        for direction in 0..2 {
            let mut moved = values.clone();
            moved[0][direction] = P.add(
                &moved[0][direction],
                &C::new(
                    Float::with_val(P.bits, errors[0][direction].as_raw()),
                    P.real(0),
                ),
            );
            covers_moved(
                &kernel,
                (&path.0, &path.1),
                &solution,
                &moved,
                &options(40, 20),
                "sizes",
            );
        }
    }
}

/// Segments far below the resolution of their coordinates, in either arithmetic
/// and through a change that the working precision cannot see.
#[test]
fn segments_of_any_length() {
    // x^(1/3) and its product with a logarithm, and a root.
    let s = system(
        &[(
            "x",
            &[
                &["1/(3*x)", "0", "0"],
                &["eps/(x-7)", "1/(3*x)", "0"],
                &["0", "0", "1/(2*r)"],
            ],
        )],
        &[("r", "x+2")],
    );
    let kernel = kernel(&s, 2);
    let sheets = germ(&[("r", RootSheet::Opposite)]);
    let value = |x: &Rational| {
        let cube = power(&P.rational(x), (1, 3));
        let logarithm = P.log(&P.rational(&(&Rational::from(7) - x)));
        let root = P.neg(&power(&P.rational(&(x + &Rational::from(2))), (1, 2)));
        vec![
            vec![cube.clone(), P.zero(), P.exp(&root)],
            vec![P.zero(), P.mul(&cube, &logarithm), P.zero()],
        ]
    };
    for n in [0_u32, 10, 25, 60, 120, 200, 310, 400, 2000] {
        let start = Rational::from((1, 3));
        let end = &start + &tenth(n);
        for (digits, guard) in [(16, 4), (30, 10)] {
            let solution = exact_case(
                &kernel,
                &rational_point("x", &start),
                &rational_point("x", &end),
                Some(&sheets),
                &value(&start),
                &value(&end),
                &options(digits, guard),
                &format!("length 10^-{n} at {digits}+{guard}"),
            );
            assert!(solution.verified_digits >= digits);
            assert!(solution.diagnostics.steps < if n == 0 { 12 } else { 4 });
        }
    }
}

/// Constants and coefficients whose products return to the order of one: no loss
/// in double-double arithmetic may stay unseen.
#[test]
fn compensating_extreme_constants_are_covered() {
    let (mut double, mut precise, mut failed) = (0, 0, Vec::new());
    for n in [0_i64, 40, 118, 122, 200, 300, 330, 700] {
        // y1' = 10^-n / (x + 1) y0, y2' = 10^n / (x + 2) y1 and a letter whose
        // coefficients compensate.
        let s = system(
            &[(
                "x",
                &[
                    &["0", "0", "0", "0"],
                    &[&format!("10^(-{n})/(x+1)"), "0", "0", "0"],
                    &["0", &format!("10^{n}/(x+2)"), "0", "0"],
                    &["0", "0", "0", &format!("10^{n}/(10^{n}*x+3*10^{n})")],
                ],
            )],
            &[],
        );
        let kernel = kernel(&s, 1);
        let scale = P.powi(&P.i(10), -n);
        for start in [1_i64, -50, -299, 250] {
            if n > 400 && start != 1 {
                continue;
            }
            let first = if start == 1 {
                P.i(1)
            } else {
                P.powi(&P.i(10), start)
            };
            // int_0^1 dx log(1 + x) / (x + 2) = -pi^2/12 + log(2) log(3) + Li2(2/3) ...:
            // by the transport in multiprecision instead.
            let at_start = vec![vec![first.clone(), P.zero(), P.zero(), P.i(3)]];
            let errors = zero_errors(&at_start);
            let path = (point(&[("x", "0")]), point(&[("x", "1")]));
            let reference = run(
                &kernel,
                (&path.0, &path.1),
                None,
                &at_start,
                &errors,
                &options(60, 30),
            );
            let logarithm = P.log(&P.i(2));
            for (digits, guard) in [(16, 4), (16, 8)] {
                match run(
                    &kernel,
                    (&path.0, &path.1),
                    None,
                    &at_start,
                    &errors,
                    &options(digits, guard),
                ) {
                    Ok(solution) => {
                        let what = format!("10^{n}, start 10^{start}, {digits}+{guard}");
                        let at_end = |third: C| {
                            vec![vec![
                                first.clone(),
                                P.mul(&P.mul(&first, &scale), &logarithm),
                                third,
                                P.i(4),
                            ]]
                        };
                        let third = match &reference {
                            Ok(reference) => reference.coefficients[0][2].clone(),
                            Err(_) => solution.coefficients[0][2].clone(),
                        };
                        check(&solution, &at_end(third), &what);
                        if solution.diagnostics.working_bits == 106 {
                            double += 1;
                        } else {
                            precise += 1;
                        }
                    }
                    Err(
                        error @ (Error::Accuracy(_)
                        | Error::Numerical(_)
                        | Error::InsufficientPrecision { .. }),
                    ) => failed.push(format!("10^{n}, start 10^{start}: {error}")),
                    Err(error) => panic!("{error}"),
                }
            }
        }
    }
    // The accounts are binary64: factors of 10^300 and more are beyond them.
    let beyond = |case: &String| ["10^3", "10^7"].iter().any(|n| case.starts_with(n));
    assert!(
        double >= 10 && precise >= 30 && failed.iter().all(beyond),
        "{double} {precise} {failed:#?}"
    );
}

/// Roots that depend on each other, roots of squares, and powers of roots.
#[test]
fn dependent_and_reducible_roots() {
    // r^2 = x, w^2 = 4 x, q^2 = x^2 (x + 1)^3, u^2 = (x + 1)^-1
    let s = system(
        &[(
            "x",
            &[
                &["r*w", "0", "0", "0"],
                &["0", "1/(r+w)", "0", "0"],
                &["0", "0", "q/(x*(x+1)^2)", "0"],
                &["0", "0", "0", "r^5*u*q"],
            ],
        )],
        &[
            ("r", "x"),
            ("w", "4*x"),
            ("q", "x^2*(x+1)^3"),
            ("u", "1/(x+1)"),
        ],
    );
    let Ok(kernel) = AlgebraicKernel::new(&s, 1, 1, &RunContext::default()) else {
        // Squares in a radicand are refused as a whole.
        return;
    };
    for signs in 0..16_u32 {
        let sign = |bit: u32| if signs >> bit & 1 == 1 { -1 } else { 1 };
        let sheet = |bit: u32| {
            if sign(bit) == 1 {
                RootSheet::Principal
            } else {
                RootSheet::Opposite
            }
        };
        let sheets = germ(&[
            ("r", sheet(0)),
            ("w", sheet(1)),
            ("q", sheet(2)),
            ("u", sheet(3)),
        ]);
        let value = |x: (i64, i64)| {
            let x = ratio(x.0, x.1);
            let one = P.add(&x, &P.i(1));
            // r w = s0 s1 2 x
            let first = P.exp(&P.scale(&P.mul(&x, &x), sign(0) * sign(1), 1));
            // 1 / (r + w) = 1 / ((s0 + 2 s1) sqrt(x))
            let second = P.exp(&P.div(
                &P.scale(&power(&x, (1, 2)), 2, 1),
                &P.i(sign(0) + 2 * sign(1)),
            ));
            // q / (x (x + 1)^2) = s2 (x + 1)^(-1/2)
            let third = P.exp(&P.scale(&power(&one, (1, 2)), 2 * sign(2), 1));
            // r^5 u q = s0 s2 s3 x^(7/2) (x + 1)
            let fourth = P.add(
                &P.scale(&power(&x, (9, 2)), 2, 9),
                &P.scale(&power(&x, (11, 2)), 2, 11),
            );
            let fourth = P.exp(&P.scale(&fourth, sign(0) * sign(2) * sign(3), 1));
            vec![vec![first, second, third, fourth]]
        };
        for (digits, guard) in [(16, 6), (30, 12)] {
            exact_case(
                &kernel,
                &point(&[("x", "1/2")]),
                &point(&[("x", "3/2")]),
                Some(&sheets),
                &value((1, 2)),
                &value((3, 2)),
                &options(digits, guard),
                &format!("dependent roots {signs}"),
            );
        }
    }
}

/// Products of many complex roots whose partial products leave the binary64 range, in
/// either direction: the complete ones do not.
#[test]
fn partial_products_of_roots_have_any_size() {
    let names = (0..12).map(|i| format!("r{i}")).collect::<Vec<_>>();
    let product = names.join("*");
    let sheets = names
        .iter()
        .map(|name| (name.as_str(), RootSheet::Principal))
        .collect::<Vec<_>>();
    let (start, end) = (point(&[("x", "0")]), point(&[("x", "1")]));
    let (small, large) = ("𝑖/2^380", "𝑖*2^380");
    let varying = [small, large].map(|radicand| format!("(x+1)*{radicand}"));
    for (what, first, last, integral) in [
        ("small ones first", small, large, (-1, 1)),
        ("large ones first", large, small, (-1, 1)),
        ("varying ones", &varying[0], &varying[1], (-127, 7)),
    ] {
        let roots = names
            .iter()
            .enumerate()
            .map(|(i, name)| (name.as_str(), if i < 6 { first } else { last }))
            .collect::<Vec<_>>();
        let s = system(&[("x", &[&["0", "0"], &[&product, "0"]])], &roots);
        let kernel = kernel(&s, 1);
        for (digits, guard) in [(16, 4), (20, 6), (26, 0), (30, 10), (60, 20)] {
            exact_case(
                &kernel,
                &start,
                &end,
                Some(&germ(&sheets)),
                &[vec![P.i(1), P.zero()]],
                &[vec![P.i(1), ratio(integral.0, integral.1)]],
                &options(digits, guard),
                &format!("{what}, {digits}+{guard}"),
            );
        }
    }
}

/// Connections that are not of the expected form are refused, not expanded.
#[test]
fn unsupported_connections_are_refused() {
    let construct = |rows: &[&[&str]], roots: &[(&str, &str)]| {
        AlgebraicKernel::new(&system(&[("x", rows)], roots), 2, 1, &RunContext::default())
    };
    for rows in [
        &[&["1/(eps*x)"][..]][..],
        &[&["sin(x)"][..]],
        &[&["x^(1/2)"][..]],
        &[&["y*x"][..]],
        &[&["1.5*x"][..]],
        &[&["1/(x-x)"][..]],
        &[&["1"][..], &["2"][..]],
    ] {
        assert!(construct(rows, &[]).is_err(), "{rows:?}");
    }
    // A denominator that vanishes by the root relation, and a wrong root.
    assert!(construct(&[&["1/(r^2-x)"]], &[("r", "x")]).is_err());
    assert!(construct(&[&["1/x"]], &[("x", "x+1")]).is_err());
    assert!(construct(&[&["r"]], &[("r", "0")]).is_err());
    let cancelled = RunContext::default();
    cancelled.cancellation.cancel();
    assert!(matches!(
        AlgebraicKernel::new(&system(&[("x", &[&["1/x"]])], &[]), 1, 1, &cancelled),
        Err(Error::Cancelled)
    ));
}

/// Degrees that the exact polynomials do not represent, in an entry or in what its
/// preparation forms, are refused: they neither panic nor wrap around.
#[test]
fn degrees_beyond_their_representation_are_refused() {
    let construct = |entry: &str, roots: &[(&str, &str)], orders: usize| {
        let s = system(&[("x", &[&[entry]]), ("y", &[&["0"]])], roots);
        AlgebraicKernel::new(&s, orders, 1, &RunContext::default())
    };
    let none: &[(&str, &str)] = &[];
    for (entry, roots, orders) in [
        ("1/(x^32768+𝑖)", none, 1),
        ("1/(x^40000+y+𝑖)", none, 1),
        ("x^65536", none, 1),
        ("(x^40000+y)*(x^40000-y)", none, 1),
        ("1/(x^40000+1)+1/(x^40000+2)", none, 1),
        ("r", &[("r", "x^65536")], 1),
        // Of moderate powers: norms, radicands and denominators of the expansion.
        ("1/((x^16000+1)*(x^16000+y)*(x^16000+2)+𝑖)", none, 1),
        ("r^10", &[("r", "x^16000+𝑖")], 1),
        ("r^10000", &[("r", "x^16000")], 1),
        ("1/(x^16000+eps)", none, 5),
    ] {
        match construct(entry, roots, orders) {
            Err(Error::Limit(message)) => assert!(message.contains("65535"), "{message}"),
            Err(error) => panic!("{entry}: {error}"),
            Ok(_) => panic!("{entry} is accepted"),
        }
    }
    for (entry, orders) in [("y/x^16000", 1), ("1/(x^300+eps)", 5)] {
        if let Err(error) = construct(entry, none, orders) {
            panic!("{entry}: {error}");
        }
    }
}

/// Several segments in one call: the errors of one are inherited by the next.
#[test]
fn paths_of_several_segments_inherit_their_errors() {
    // x^(1/3) y^(-2/5), an integral and a root, on paths in two variables.
    let s = system(
        &[
            (
                "x",
                &[
                    &["1/(3*x)", "0", "0"],
                    &["eps/(x+y)", "1/(3*x)", "0"],
                    &["0", "0", "1/(2*r)"],
                ],
            ),
            (
                "y",
                &[
                    &["-2/(5*y)", "0", "0"],
                    &["eps/(x+y)", "-2/(5*y)", "0"],
                    &["0", "0", "1/(2*r)"],
                ],
            ),
        ],
        &[("r", "x+y-1")],
    );
    let kernel = kernel(&s, 2);
    let sheets = germ(&[("r", RootSheet::Opposite)]);
    let at = |x: &str, y: &str| point(&[("x", x), ("y", y)]);
    let value = |x: (i64, i64), y: (i64, i64)| {
        let (x, y) = (ratio(x.0, x.1), ratio(y.0, y.1));
        let powers = P.mul(&power(&x, (1, 3)), &power(&y, (-2, 5)));
        let logarithm = P.log(&P.add(&x, &y));
        let root = power(&P.sub(&P.add(&x, &y), &P.i(1)), (1, 2));
        vec![
            vec![powers.clone(), P.zero(), P.exp(&P.neg(&root))],
            vec![P.zero(), P.mul(&powers, &logarithm), P.zero()],
        ]
    };
    let (start, end) = (at("1", "1"), at("5/2", "3"));
    let (at_start, at_end) = (value((1, 1), (1, 1)), value((5, 2), (3, 1)));
    let waypoints = [at("1/5", "4"), at("7", "9/2"), at("7", "1/3")];
    for (digits, guard) in [(16, 4), (16, 8), (30, 10)] {
        let o = options(digits, guard);
        let errors = zero_errors(&at_start);
        let request = KernelRequest::new(&start, &end, Some(&sheets), &at_start, &errors, 60)
            .with_complete_errors(true);
        let context = RunContext::default();
        let direct = kernel.transport(&request, &o, &context).unwrap();
        let path = kernel
            .transport_path(&request, &waypoints, &o, &context)
            .unwrap();
        check(&direct, &at_end, "direct");
        check(&path, &at_end, "path");
        assert!(path.diagnostics.steps > direct.diagnostics.steps + 3);
        // All segments share the step budget, and every chart is announced.
        let used = path.diagnostics.steps + path.diagnostics.rejected_steps;
        let announced = Arc::new(AtomicUsize::new(0));
        let counter = announced.clone();
        let observed = RunContext {
            progress: Some(Arc::new(move |event| {
                if let Progress::Step { .. } = event {
                    counter.fetch_add(1, Ordering::Relaxed);
                }
            })),
            ..Default::default()
        };
        for (max_steps, enough) in [(used, true), (used - 1, false)] {
            let o = FlowOptions {
                max_steps,
                ..o.clone()
            };
            match kernel.transport_path(&request, &waypoints, &o, &observed) {
                Ok(solution) => {
                    assert!(enough);
                    assert_eq!(solution.diagnostics.steps, path.diagnostics.steps);
                    assert!(announced.load(Ordering::Relaxed) >= solution.diagnostics.steps);
                }
                Err(Error::Limit(_)) => assert!(!enough),
                Err(error) => panic!("{error}"),
            }
        }
        assert_eq!(path.germ.as_ref(), Some(&sheets));
        for (total, transport) in path
            .errors
            .iter()
            .flatten()
            .zip(path.transport_errors.iter().flatten())
        {
            assert_eq!(total, transport);
        }
        // With errors of the boundary: they are part of the total alone.
        let errors = vec![vec![Float::with_val(64, 1e-24); 3]; 2];
        let mut moved = at_start.clone();
        moved[0][0] = P.add(&moved[0][0], &real("1e-24"));
        moved[1][1] = P.sub(&moved[1][1], &real("1e-24"));
        let request = KernelRequest::new(&start, &end, Some(&sheets), &moved, &errors, 60)
            .with_complete_errors(true);
        let o = options(16, digits + guard - 16);
        let path = kernel
            .transport_path(&request, &waypoints, &o, &context)
            .unwrap();
        check(&path, &at_end, "moved path");
        for (total, transport) in path
            .errors
            .iter()
            .flatten()
            .zip(path.transport_errors.iter().flatten())
        {
            assert!(transport <= total);
        }
        assert!(path.transport_errors[0][0].to_f64() < 1e-19);
        assert!(path.errors[0][0].to_f64() >= 5e-25);
        // There and back again.
        let back = [waypoints.to_vec(), vec![end.clone(), at("2", "2")]].concat();
        let errors = zero_errors(&at_start);
        let request = KernelRequest::new(&start, &start, Some(&sheets), &at_start, &errors, 60)
            .with_complete_errors(true);
        let closed = kernel
            .transport_path(&request, &back, &o, &context)
            .unwrap();
        check(&closed, &at_start, "closed path");
    }
    // A singular point on a later segment is found before any transport.
    let errors = zero_errors(&at_start);
    let request = KernelRequest::new(&start, &end, Some(&sheets), &at_start, &errors, 60);
    let o = FlowOptions {
        max_steps: 1,
        ..options(16, 4)
    };
    let context = RunContext::default();
    assert!(matches!(
        kernel.transport_path(&request, &[at("100", "1"), at("-1", "3")], &o, &context),
        Err(Error::Unsupported(_))
    ));
    assert!(matches!(
        kernel.transport_path(&request, &[point(&[("x", "2")])], &o, &context),
        Err(Error::InvalidInput(_))
    ));
}

// ---------------------------------------------------------------------------
// Steps of connections without singular points nearby
// ---------------------------------------------------------------------------

/// Four accuracies: double-double arithmetic, its limit, and multiprecision.
const PROFILES: [(u32, u32); 4] = [(16, 4), (20, 6), (26, 0), (30, 10)];

/// `(cos kx, -sin kx)`.
fn rotated(k: i64) -> Vec<Vec<C>> {
    let [plus, minus] = [k, -k].map(|k| P.exp(&P.complex(0, k)));
    vec![vec![
        P.scale(&P.add(&plus, &minus), 1, 2),
        P.neg(&P.div(&P.sub(&plus, &minus), &P.complex(0, 2))),
    ]]
}

/// Solutions that turn, grow or decay by many factors of `e` between two points,
/// far from all singular points: the steps follow the connection, and every result
/// has its digits, with estimates that do not exceed them.
#[test]
fn solutions_faster_than_the_singular_points_tell() {
    let at = |x: &str| point(&[("x", x)]);
    let path =
        |kernel: &AlgebraicKernel, start: &[Vec<C>], exact: &[Vec<C>], most: usize, what: &str| {
            for (digits, guard) in PROFILES {
                let what = format!("{what} at {digits}+{guard}");
                let o = options(digits, guard);
                let solution =
                    exact_case(kernel, &at("0"), &at("1"), None, start, exact, &o, &what);
                assert!(solution.verified_digits >= digits, "{what}");
                let diagnostics = &solution.diagnostics;
                let steps = diagnostics.steps + diagnostics.rejected_steps;
                assert!(steps <= most, "{what}: {steps} steps");
            }
        };
    let start = vec![vec![P.i(1), P.zero()]];
    for (k, most) in [(3, 8), (50, 40), (400, 250)] {
        let (positive, negative) = (k.to_string(), (-k).to_string());
        let rotation = system(&[("x", &[&["0", &positive], &[&negative, "0"]])], &[]);
        path(
            &kernel(&rotation, 1),
            &start,
            &rotated(k),
            most,
            &format!("rotation by {k}"),
        );
        // The same next to a component with a singular point far away.
        let rotation = system(
            &[(
                "x",
                &[
                    &["0", &positive, "0"],
                    &[&negative, "0", "0"],
                    &["0", "0", "1/(x-1000)"],
                ],
            )],
            &[],
        );
        let with_third = |values: &[Vec<C>], third: C| {
            let mut values = values.to_vec();
            values[0].push(third);
            values
        };
        path(
            &kernel(&rotation, 1),
            &with_third(&start, P.i(1000)),
            &with_third(&rotated(k), P.i(999)),
            most,
            &format!("rotation by {k} and a far singular point"),
        );
    }
    // y_0 = exp(kx), y_1 = x exp(kx).
    let start = vec![vec![P.i(1)], vec![P.zero()]];
    for (k, most) in [(-300, 80), (-40, 30), (40, 30), (250, 120)] {
        let s = system(&[("x", &[&[&format!("{k}+eps")]])], &[]);
        let exact = vec![vec![P.exp(&P.i(k))]; 2];
        path(
            &kernel(&s, 2),
            &start,
            &exact,
            most,
            &format!("exponential of {k}"),
        );
    }
    // Coefficients that vanish between those of every fourth order.
    let start = vec![vec![P.i(1)]];
    for c in [1, 30, -30] {
        let s = system(&[("x", &[&[&format!("{}*x^3", 4 * c)]])], &[]);
        let exact = vec![vec![P.exp(&P.i(c))]];
        path(
            &kernel(&s, 1),
            &start,
            &exact,
            60,
            &format!("exponential of {c} x^4"),
        );
    }
}

/// `exp(kx)` grows by more than the guard digits can make up for: the budget of the
/// charts is tightened until the estimate at the end meets the request.
#[test]
fn local_budgets_follow_the_amplification_of_errors() {
    // y_1 is small, and inherits the errors of exp(40 x).
    let s = system(&[("x", &[&["40", "0"], &["1", "40"]])], &[]);
    let kernel = kernel(&s, 1);
    let start = vec![vec![P.i(1), P.i(-1)]];
    let exact = vec![vec![P.exp(&P.i(40)), P.zero()]];
    let at = |x: &str| point(&[("x", x)]);
    for (digits, guard) in PROFILES {
        let solution = exact_case(
            &kernel,
            &at("0"),
            &at("1"),
            None,
            &start,
            &exact,
            &options(digits, guard),
            "tightened budget",
        );
        assert!(solution.diagnostics.budget_digits > digits + guard);
    }
    // Not for an error of the boundary, which no budget changes.
    let errors = vec![vec![Float::with_val(64, 1e-20); 2]];
    let refusal = run(
        &kernel,
        (&at("0"), &at("1")),
        None,
        &start,
        &errors,
        &options(16, 4),
    );
    assert!(matches!(refusal, Err(Error::Accuracy(_))), "{refusal:?}");
}

/// A connection that is too large for the step budget ends in an error that says so,
/// and so does a solution that leaves the binary64 range.
#[test]
fn large_connections_exhaust_the_step_budget() {
    let at = |x: &str| point(&[("x", x)]);
    for (entries, grows) in [
        (&[&["0", "10^7"], &["-10^7", "0"]][..], false),
        (&[&["-10^7", "1"], &["0", "0"]], false),
        (&[&["0", "10^40"], &["-10^40", "0"]], false),
        (&[&["-10^40", "1"], &["0", "0"]], false),
        (&[&["0", "10^300"], &["-10^300", "0"]], false),
        (&[&["10^7", "0"], &["0", "0"]], true),
    ] {
        let entries = entries.iter().map(|row| &row[..]).collect::<Vec<_>>();
        let kernel = kernel(&system(&[("x", &entries)], &[]), 1);
        let start = vec![vec![P.i(1), P.i(1)]];
        for (digits, guard) in PROFILES {
            let o = FlowOptions {
                max_steps: 300,
                ..options(digits, guard)
            };
            let path = (&at("0"), &at("1"));
            let refusal = run(&kernel, path, None, &start, &zero_errors(&start), &o);
            match refusal {
                Err(Error::Limit(message)) if !grows => {
                    assert!(message.contains("step budget exhausted"), "{message}");
                }
                Err(Error::Numerical(message)) if grows => {
                    assert!(message.contains("binary64 range"), "{message}");
                }
                other => panic!("{other:?}"),
            }
        }
    }
}

/// Blocks whose entries of the size `k` cancel: `A = A_0 / (1 + x)` with
/// `A_0 = [[k, -k], [k + 1, -k - 1]]`, `A_0^2 = -A_0`, and solutions
/// `(1 + A_0 (1 - 1/(1 + x))) Y(0)`. Every result lies within its errors and has its
/// digits; a refusal names the accuracy, the precision or a budget.
#[test]
fn blocks_with_cancelling_entries_of_any_size() {
    let at = |x: &str| point(&[("x", x)]);
    let mut completed = 0;
    for exponent in [1, 3, 6, 9, 12, 16, 20, 40, 80] {
        let k = Integer::from(10).pow(exponent);
        let next = &k + &Integer::one();
        let s = system(
            &[(
                "x",
                &[
                    &[&format!("{k}/(1+x)"), &format!("-{k}/(1+x)")],
                    &[&format!("{next}/(1+x)"), &format!("-{next}/(1+x)")],
                ],
            )],
            &[],
        );
        let kernel = kernel(&s, 1);
        let start = vec![vec![P.i(1), P.zero()]];
        for (end, (n, d)) in [("1", (1, 2)), ("3", (3, 4)), ("1/1000", (1, 1001))] {
            let factor = ratio(n, d);
            let product = |k: &Integer| P.mul(&P.rational(&Rational::from(k.clone())), &factor);
            let exact = vec![vec![P.add(&P.i(1), &product(&k)), product(&next)]];
            for (digits, guard) in PROFILES {
                if exponent > 12 && (end == "3" || digits > 16) {
                    continue;
                }
                let what = format!("k = 10^{exponent} to {end} at {digits}+{guard}");
                let path = (&at("0"), &at(end));
                let o = FlowOptions {
                    max_steps: 200,
                    ..options(digits, guard)
                };
                match run(&kernel, path, None, &start, &zero_errors(&start), &o) {
                    Ok(solution) => {
                        check(&solution, &exact, &what);
                        assert!(solution.verified_digits >= digits, "{what}");
                        completed += 1;
                    }
                    Err(
                        error @ (Error::Accuracy(_)
                        | Error::InsufficientPrecision { .. }
                        | Error::Limit(_)),
                    ) => assert!(exponent > 12, "{what}: {error}"),
                    Err(error) => panic!("{what}: {error}"),
                }
            }
        }
    }
    // Five sizes on three segments at four accuracies, and what the others give.
    println!("{completed} completed");
    assert!(completed >= 60, "{completed}");
}

/// `1 + p(x) e_i e_j^T` for a polynomial `p`, `i != j`.
struct Elementary {
    i: usize,
    j: usize,
    coefficients: [i64; 3],
}

impl Elementary {
    fn polynomial(&self, sign: i64) -> Atom {
        let [a, b, c] = self.coefficients.map(|c| sign * c);
        atom(&format!("{a}+({b})*x+({c})*x^2"))
    }
    fn value(&self, x: &C) -> C {
        let [a, b, c] = self.coefficients.map(|c| P.i(c));
        P.add(&a, &P.mul(x, &P.add(&b, &P.mul(x, &c))))
    }
}

/// Random connections without singular points and their exact solutions
/// `T(x) exp((D + eps C) x) c`: `T` a product of elementary polynomial matrices, `D`
/// rates and rotations of very different sizes, `C` a multiple of the unit matrix in
/// every block of `D`. The entries cancel between the components that `T` mixes.
/// Set `RUSTFLOW_ALGEBRAIC_CASES` for more cases.
#[test]
fn random_entire_connections_lie_within_their_errors() {
    let mut random = Random(0xE0_71_4E_5C_A1_E5);
    let cases = cases(40);
    let (mut completed, mut refused, mut largest, mut charts) = (0, 0, 0.0_f64, 0);
    for case in 0..cases {
        // Rate, rotation and rate in epsilon of the blocks.
        let blocks = (0..random.integer(1, 3))
            .map(|_| {
                let size = [1, 6, 30, 120][random.below(4) as usize];
                let turn = [0, random.nonzero(size)][random.below(2) as usize];
                (random.integer(-size, size), turn, random.integer(-3, 3))
            })
            .collect::<Vec<_>>();
        let mut diagonal = Vec::<Vec<Atom>>::new();
        let n = blocks
            .iter()
            .map(|block| if block.1 == 0 { 1 } else { 2 })
            .sum::<usize>();
        for &(rate, turn, epsilon) in &blocks {
            let start = diagonal.len();
            let own = atom(&format!("{rate}+({epsilon})*eps"));
            for k in 0..if turn == 0 { 1 } else { 2 } {
                let mut row = vec![Atom::new(); n];
                row[start + k] = own.clone();
                if turn != 0 {
                    row[start + 1 - k] = Atom::num(if k == 0 { turn } else { -turn });
                }
                diagonal.push(row);
            }
        }
        let factors = (0..if n == 1 { 0 } else { random.integer(0, 3) })
            .map(|_| {
                let i = random.below(n as u64) as usize;
                let size = [1, 3, 2000][random.below(3) as usize];
                Elementary {
                    i,
                    j: (i + 1 + random.below(n as u64 - 1) as usize) % n,
                    coefficients: [0; 3].map(|_: i64| random.integer(-size, size)),
                }
            })
            .collect::<Vec<_>>();
        let unit = || {
            (0..n)
                .map(|i| (0..n).map(|j| Atom::num(i64::from(i == j))).collect())
                .collect::<Vec<Vec<Atom>>>()
        };
        let product = |a: &[Vec<Atom>], b: &[Vec<Atom>]| {
            a.iter()
                .map(|row| {
                    (0..n)
                        .map(|j| {
                            row.iter()
                                .zip(b)
                                .fold(Atom::new(), |sum, (a, b)| sum + a * &b[j])
                                .expand()
                        })
                        .collect()
                })
                .collect::<Vec<Vec<Atom>>>()
        };
        let elementary = |factor: &Elementary, sign: i64| {
            let mut matrix = unit();
            matrix[factor.i][factor.j] = factor.polynomial(sign);
            matrix
        };
        let transformation = factors
            .iter()
            .fold(unit(), |t, factor| product(&t, &elementary(factor, 1)));
        let inverse = factors
            .iter()
            .fold(unit(), |t, factor| product(&elementary(factor, -1), &t));
        // A = (T' + T D) T^-1.
        let mut matrix = product(&transformation, &diagonal);
        for (row, values) in matrix.iter_mut().zip(&transformation) {
            for (target, value) in row.iter_mut().zip(values) {
                *target += value.derivative(symbol("x"));
            }
        }
        let matrix = product(&matrix, &inverse);
        let s = AlgebraicKinematicSystem {
            epsilon: symbol("eps"),
            derivatives: BTreeMap::from([(symbol("x"), matrix)]),
            roots: Vec::new(),
        };
        let kernel = kernel(&s, 2);
        let constants = (0..n)
            .map(|_| ratio(random.nonzero(9), random.integer(1, 9)))
            .collect::<Vec<_>>();
        let values = |x: &Rational| {
            let x = P.rational(x);
            (0..2)
                .map(|order| {
                    let mut vector = Vec::with_capacity(n);
                    for &(rate, turn, epsilon) in &blocks {
                        let mut size = P.exp(&P.mul(&P.i(rate), &x));
                        if order == 1 {
                            size = P.mul(&size, &P.mul(&P.i(epsilon), &x));
                        }
                        let start = vector.len();
                        if turn == 0 {
                            vector.push(P.mul(&size, &constants[start]));
                            continue;
                        }
                        // (cos, sin; -sin, cos)
                        let phase = P.exp(&P.mul(&P.complex(0, turn), &x));
                        let (cosine, sine) = (
                            C::new(phase.re.clone(), P.real(0)),
                            C::new(phase.im.clone(), P.real(0)),
                        );
                        let (a, b) = (&constants[start], &constants[start + 1]);
                        let first = P.add(&P.mul(&cosine, a), &P.mul(&sine, b));
                        let second = P.sub(&P.mul(&cosine, b), &P.mul(&sine, a));
                        vector.push(P.mul(&size, &first));
                        vector.push(P.mul(&size, &second));
                    }
                    for factor in factors.iter().rev() {
                        let change = P.mul(&factor.value(&x), &vector[factor.j]);
                        vector[factor.i] = P.add(&vector[factor.i], &change);
                    }
                    vector
                })
                .collect::<Vec<_>>()
        };
        let start = Rational::from((random.integer(-20, 20), 40));
        let end = &start + &Rational::from((random.integer(1, 40), 40));
        let (at_start, at_end) = (values(&start), values(&end));
        let path = (rational_point("x", &start), rational_point("x", &end));
        for (digits, guard) in [(8, 4), (16, 4), (20, 6), (30, 10)] {
            let what = format!("case {case} at {digits}+{guard}");
            let o = FlowOptions {
                max_steps: 3000,
                ..options(digits, guard)
            };
            let errors = zero_errors(&at_start);
            match run(&kernel, (&path.0, &path.1), None, &at_start, &errors, &o) {
                Ok(solution) => {
                    largest = largest.max(check(&solution, &at_end, &what));
                    completed += 1;
                    charts += solution.diagnostics.steps;
                }
                Err(
                    error @ (Error::Accuracy(_)
                    | Error::InsufficientPrecision { .. }
                    | Error::Limit(_)),
                ) => {
                    println!("{what}: {error}");
                    refused += 1;
                }
                Err(error) => panic!("{what}: {error}"),
            }
        }
    }
    println!(
        "{cases} entire connections: {completed} completed with {charts} charts, {refused} refused; largest ratio of the true to the reported error {largest:.6}"
    );
    assert!(completed > 20 * refused, "{completed} {refused}");
}

/// A block whose components differ in size by `10^47`, and whose couplings start at
/// high powers: the bounds of its propagator do not ask for ever shorter steps.
#[test]
fn blocks_of_very_different_components_take_few_steps() {
    let s = system(
        &[(
            "x",
            &[
                &["0", "0", "0", "-8*x^33/(11^45-8^45*x^45)"],
                &[
                    "-6+7*x-5*x^2",
                    "0",
                    "-(17+6*x+5*x^2)*(1-x)^3/(44-8*x)^4",
                    "0",
                ],
                &["0", "-3*x^34*(1-x)^3/(9+64*x^2)^4", "0", "0"],
                &["-13", "12*(1-x)/(78^3-8^3*x^3)", "0", "0"],
            ],
        )],
        &[],
    );
    let kernel = kernel(&s, 1);
    assert_eq!(kernel.coupled_blocks(), [4]);
    let start = vec![(1..=4).map(|i| ratio(i, 5 - i)).collect::<Vec<_>>()];
    let path = (point(&[("x", "0")]), point(&[("x", "1")]));
    let transport = |digits, guard| {
        let o = FlowOptions {
            series_order: 160,
            max_steps: 60,
            ..options(digits, guard)
        };
        let errors = zero_errors(&start);
        run(&kernel, (&path.0, &path.1), None, &start, &errors, &o).unwrap()
    };
    let reference = transport(60, 15);
    for (digits, guard) in [(8, 4), (16, 4), (20, 6), (30, 10), (45, 15)] {
        let what = format!("{digits}+{guard}");
        check(&transport(digits, guard), &reference.coefficients, &what);
    }
}

/// The claim of the boundary limits the verified digits of a path once, however
/// many segments it has.
#[test]
fn a_path_loses_digits_once() {
    let s = system(&[("x", &[&["1/x"]])], &[]);
    let kernel = kernel(&s, 1);
    let start = vec![vec![P.i(1)]];
    let errors = zero_errors(&start);
    let ends = (2..=9).map(|x| point(&[("x", &x.to_string())]));
    let ends = ends.collect::<Vec<_>>();
    let digits = (1..=ends.len())
        .map(|count| {
            let (end, waypoints) = ends[..count].split_last().unwrap();
            let source = point(&[("x", "1")]);
            let request = KernelRequest::new(&source, end, None, &start, &errors, 22);
            let context = RunContext::default();
            let solution = kernel
                .transport_path(&request, waypoints, &options(16, 6), &context)
                .unwrap();
            check(&solution, &[vec![P.i(count as i64 + 1)]], "path");
            solution.verified_digits
        })
        .collect::<Vec<_>>();
    assert_eq!(digits, vec![digits[0]; ends.len()]);
    assert!(digits[0] >= 19, "{digits:?}");
}

/// The step budget covers the steps of an arithmetic that the run had to abandon.
#[test]
fn abandoned_arithmetics_use_the_step_budget() {
    // The second component grows beyond the double-double domain after some charts.
    let s = system(&[("x", &[&["1/(x+1)", "0"], &["0", "300"]])], &[]);
    let kernel = kernel(&s, 1);
    let start = vec![vec![P.i(1), P.i(1)]];
    let exact = vec![vec![P.i(2), P.exp(&P.i(300))]];
    let at = |x: &str| point(&[("x", x)]);
    let transport = |max_steps: usize| {
        let o = FlowOptions {
            max_steps,
            ..options(16, 4)
        };
        let path = (&at("0"), &at("1"));
        run(&kernel, path, None, &start, &zero_errors(&start), &o)
    };
    let solution = transport(10_000).unwrap();
    check(&solution, &exact, "beyond the domain");
    assert!(solution.diagnostics.precision_escalations > 0);
    let last_run = solution.diagnostics.steps + solution.diagnostics.rejected_steps;
    assert!(matches!(transport(last_run), Err(Error::Limit(_))));
    // The smallest budget that suffices.
    let (mut short, mut enough) = (last_run, 10_000);
    while enough - short > 1 {
        let middle = short + (enough - short) / 2;
        match transport(middle) {
            Ok(_) => enough = middle,
            Err(Error::Limit(_)) => short = middle,
            Err(error) => panic!("{error}"),
        }
    }
    assert!(enough > last_run + 5, "{enough} {last_run}");
}

/// Kernels are shared between threads.
#[test]
fn kernels_are_send_and_sync() {
    fn shared<T: Send + Sync>() {}
    shared::<AlgebraicKernel>();
    shared::<KernelSolution>();
}
