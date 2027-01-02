//! Zeros of denominators that the points of a cell do not resolve: poles of the matrix at
//! which all solutions are regular, and others that look like them. The exact solutions are
//! known in closed form. A transport may refuse, or state errors that cover the truth; where
//! the solutions are regular it has to meet its target. And errors of the start values that grow
//! between the points.
#![cfg(feature = "native")]
use rug::{Complex, Float, Rational, float::Constant, ops::Pow};
use std::sync::{Arc, Mutex};
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{AlgebraicKinematicSystem, SquareRoot};
use symbolica_amflow::collocation::*;
use symbolica_amflow::patch_kernel::RationalSystem;
use symbolica_amflow::{Error, Result, RunContext};

const BITS: u32 = 1200;

fn atom(text: &str) -> Atom {
    Atom::parse(text, "collocation_regular", Default::default()).unwrap()
}

fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(variable) => variable.get_symbol(),
        _ => panic!("{text} is no symbol"),
    }
}

fn ten(power: i32) -> Rational {
    let size = Rational::from(rug::Integer::from(10).pow(power.unsigned_abs()));
    if power < 0 { size.recip() } else { size }
}

fn long(x: &Rational) -> Float {
    Float::with_val(BITS, x)
}

fn point(x: u32) -> ExactPoint {
    ExactPoint::real([(symbol("x"), Rational::from(x))])
}

fn lanes(values: &[(i32, i32)]) -> LaneSet {
    LaneSet {
        parameter: symbol("eps"),
        values: values.iter().map(|x| Rational::from(*x)).collect(),
    }
}

/// One system for every value of `eps`.
fn explicit(systems: &[Vec<Vec<String>>], lanes: &LaneSet) -> ExplicitSource {
    let systems = systems.iter().map(|rows| {
        let rows = rows.iter().map(|row| row.iter().map(|e| atom(e)).collect());
        let rows = rows.collect::<Vec<Vec<Atom>>>();
        RationalSystem::from_matrix_atoms(&rows, symbol("x")).unwrap()
    });
    ExplicitSource::from_rational(symbol("x"), lanes.clone(), systems.collect(), vec![]).unwrap()
}

fn matrix(rows: &[&[&str]]) -> Vec<Vec<String>> {
    let row = |row: &&[&str]| row.iter().map(|e| e.to_string()).collect();
    rows.iter().map(row).collect()
}

/// The way from 0 to 1 with start values that have the relative error `10^-good`.
fn run(rows: &[&[&str]], start: &[Rational], good: u32, digits: u32) -> Result<LaneTransport> {
    let max_cells = CollocationOptions::default().max_cells;
    run_in(max_cells, rows, start, good, digits)
}

fn run_in(
    max_cells: usize,
    rows: &[&[&str]],
    start: &[Rational],
    good: u32,
    digits: u32,
) -> Result<LaneTransport> {
    let lanes = lanes(&[(1, 101)]);
    let source = explicit(&[matrix(rows)], &lanes);
    let values = start.iter().map(|y| Complex::with_val(BITS, (y, 0)));
    let start = LaneBoundary::supplied(&source, point(0), lanes, vec![values.collect()], good);
    let options = CollocationOptions {
        digits,
        max_cells,
        ..Default::default()
    };
    let plan = plan(&source, &start, &point(1), &options)?;
    transport(&source, &start, &plan, &RunContext::default())
}

/// The largest true error over the stated one in the first lane.
fn ratio(result: &LaneTransport, exact: &[Float]) -> f64 {
    let errors = result.boundary.errors[0].iter();
    let ratios = result.boundary.values[0].iter().zip(exact).zip(errors);
    let ratios = ratios.map(|((value, exact), stated)| {
        let error = Float::with_val(64, Complex::with_val(BITS, value - exact).abs_ref());
        if error.is_zero() {
            0.0
        } else {
            (error / stated).to_f64()
        }
    });
    ratios.fold(0.0, f64::max)
}

/// The stated errors with room for their own rounding: a sum of moduli can be exactly the true
/// error.
fn rounded(result: Result<LaneTransport>) -> Result<LaneTransport> {
    result.map(|mut result| {
        result.boundary.errors[0]
            .iter_mut()
            .for_each(|error| *error *= 1.0 + 1e-9);
        result
    })
}

/// Refused, or with errors that cover the truth.
fn honest(bad: &mut Vec<String>, name: &str, result: Result<LaneTransport>, exact: &[Float]) {
    match result {
        Ok(result) => {
            let ratio = ratio(&result, exact);
            if !(ratio <= 1.0) {
                bad.push(format!("{name}: error over the stated one {ratio:.1e}"));
            }
        }
        Err(Error::Unsupported(why) | Error::Accuracy(why) | Error::Limit(why)) => {
            println!("{name}: refused: {why}")
        }
        Err(error) => bad.push(format!("{name}: {error}")),
    }
}

/// Honest, and the target is met.
fn met(bad: &mut Vec<String>, name: &str, result: Result<LaneTransport>, exact: &[Float]) {
    match &result {
        Ok(result) if result.report.target_met => {}
        Ok(result) => bad.push(format!("{name}: {:?}", result.report)),
        Err(error) => bad.push(format!("{name}: {error}")),
    }
    honest(bad, name, result, exact);
}

/// Refused as a false pole of the second or a higher power.
fn by_name(bad: &mut Vec<String>, name: &str, result: Result<LaneTransport>) {
    match result {
        Err(Error::Unsupported(why)) if why.contains("the power 2") => {}
        Err(error) => bad.push(format!("{name}: {error}")),
        Ok(result) => bad.push(format!("{name}: accepted, {:?}", result.report)),
    }
}

/// The integral of `d / ((x - at)^2 + d^2)` over the way.
fn angle(at: &Rational, d: &Rational) -> Float {
    let behind = Rational::from(1u32 - at) / d;
    long(&behind).atan() + long(&Rational::from(at / d)).atan()
}

fn one() -> Rational {
    Rational::from(1)
}

fn two_fifths() -> Rational {
    Rational::from((2, 5))
}

#[test]
fn a_false_pole_that_mixes_functions_loses_nothing() {
    // y = S diag(q(x), 1) S^-1 y(0) with S = ((1, 2), (3, 7)) and q = ((x - 2/5)^2 + d^2)^k or
    // (x - 2/5)^k: near the zero of q the matrix is k q'/q ((7, -2), (21, -6)) and mixes both
    // functions, of which none vanishes there. Expected, with an exact start and one of 24
    // digits: met for the first power on the way and for a pair that the points resolve,
    // refused by name for every higher power, which a pair close to the way always has. Errors
    // of the start values fall with q and rise again. For the power 4 at the distance 1/1000 this is
    // 1.5e-21 of the other solution, far below its rounding: the growth does not count as tested.
    let mut bad = Vec::new();
    for power in 1..=4 {
        for d in [
            None,
            Some(-1),
            Some(-2),
            Some(-3),
            Some(-6),
            Some(-12),
            Some(-30),
        ] {
            let u = "(x-2/5)";
            let (over, value): (_, Box<dyn Fn(Rational) -> Rational>) = match d {
                None => (format!("{power}/{u}"), Box::new(|x| x - two_fifths())),
                Some(d) => (
                    format!("{}*{u}/({u}^2+1/10^{})", 2 * power, -2 * d),
                    Box::new(move |x| (x - two_fifths()).pow(2) + ten(2 * d)),
                ),
            };
            let grown: Rational = Rational::from(value(one()) / value(Rational::new())).pow(power);
            let entries = [7, -2, 21, -6].map(|c| format!("({c})*{over}"));
            let [a, b, c, e] = entries.each_ref().map(String::as_str);
            let exact = |first: Rational, second: Rational| {
                [
                    first.clone() + &second * Rational::from(2u32),
                    first * 3u32 + second * 7u32,
                ]
                .map(|x| long(&x))
            };
            // S^-1 (1, 1) = (5, -2).
            let exact = exact(Rational::from(5u32 * &grown), Rational::from(-2));
            for good in [300, 24] {
                let result = run(&[&[a, b], &[c, e]], &[one(), one()], good, 16);
                let name = format!("power {power}, distance 10^{d:?}, {good} digits");
                if (power, d, good) == (4, Some(-3), 24) {
                    if let Ok(result) = &result
                        && (result.report.error_growth != ErrorGrowth::BeyondBinary64
                            || result.report.target_met)
                    {
                        bad.push(format!("{name}: {:?}", result.report));
                    }
                    honest(&mut bad, &name, result, &exact);
                } else if d.map_or(power == 1, |d| d >= -3) {
                    if let (Ok(result), 24) = (&result, good) {
                        // The moduli of the rows of S diag(q, 1) S^-1.
                        let g = grown.to_f64();
                        let rows = [
                            (7.0 * g - 6.0).abs() + (2.0 - 2.0 * g).abs(),
                            (21.0 * g - 21.0).abs() + (7.0 - 6.0 * g).abs(),
                        ];
                        for c in 0..2 {
                            let start = 1e-24 * rows[c] / exact[c].to_f64().abs();
                            let (stated, own) =
                                (result.report.inherited[c], result.report.defect[c]);
                            if (stated - start).abs() > 0.1 * (start + own) {
                                bad.push(format!(
                                    "{name}: {stated:.2e} for {start:.2e}, own {own:.1e}"
                                ));
                            }
                        }
                    }
                    met(&mut bad, &name, result, &exact);
                } else {
                    by_name(&mut bad, &name, result);
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn two_false_poles_next_to_each_other_are_refused() {
    // y1 = q1 q2 y1(0), y2' = y1 with q1, q2 = (x - r)^2 + d^2, both zeros between the same
    // two points and too close to each other for a cell that ends between them. All solutions
    // are regular, but what is left next to one zero can grow next to the other one. Expected:
    // refused with both places, or met if the cells become short enough.
    let mut bad = Vec::new();
    for (d, apart) in [(-8, -6), (-8, -7), (-12, -8), (-20, -18), (-30, -10)] {
        let r = two_fifths() + ten(apart);
        let (first, second) = ("(x-2/5)", format!("(x-({r}))"));
        let over = |u: &str| format!("2*{u}/({u}^2+1/10^{})", -2 * d);
        let entry = format!("{}+{}", over(first), over(&second));
        // The integral of the product of the two parabolas by its coefficients.
        let parabola = |r: &Rational| {
            let c = Rational::from(r * r) + ten(2 * d);
            [c, Rational::from(-2i32 * r), one()]
        };
        let (a, b) = (parabola(&two_fifths()), parabola(&r));
        let mut product = vec![Rational::new(); 5];
        for (i, a) in a.iter().enumerate() {
            for (j, b) in b.iter().enumerate() {
                product[i + j] += Rational::from(a * b);
            }
        }
        let (mut end, mut integral) = (Rational::new(), Rational::new());
        for (i, c) in product.iter().enumerate() {
            end += c;
            integral += Rational::from(c / (i as u32 + 1));
        }
        let exact = [end / &product[0], one() + integral / &product[0]].map(|x| long(&x));
        let result = run(&[&[&entry, "0"], &["1", "0"]], &[one(), one()], 300, 16);
        let name = format!("d 1e{d}, apart 1e{apart}");
        match result {
            Err(Error::Unsupported(why)) if why.contains("a group of zeros") => {
                assert_eq!(why.matches("x = ").count(), 2, "{name}: {why}");
            }
            result => met(&mut bad, &name, result, &exact),
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn poles_of_higher_order_do_not_pass_as_simple_ones() {
    // y' = f y with a pole of third order, d (13 u^4 - 6 u^2 d^2 + d^4) / (9 (u^2 + d^2)^3),
    // u = x - 2/5, whose numerator vanishes at places next to the way that a test could
    // take; the integral of f is (atan(t) - (t - 5 t^3 / 3) (...)) / 3 with a rise by about
    // exp(1.33). And 6 e (x - e)^2 / (x + e)^4 with a real pole of fourth order before the
    // start: y(1) = exp(2 (1 - e)^3 / (1 + e)^3 + 2) up to small numbers. Expected: refused, or
    // with errors that cover this.
    let mut bad = Vec::new();
    for d in [-6, -12, -30] {
        let u = "(x-2/5)";
        let square = format!("1/10^{}", -2 * d);
        let entry = format!(
            "1/10^{}*(13*{u}^4-6*{u}^2*{square}+{square}^2)/(9*({u}^2+{square})^3)",
            -d
        );
        // With t = u / d: (13 t^4 - 6 t^2 + 1) / (9 (t^2 + 1)^3) has the integral
        // (2 atan(t) / 3 + (-11 t^3 - 5 t) / (... )) computed here by a rule of high order in
        // the angle: t = tan(a), so that the integrand is a polynomial in sin and cos.
        let primitive = |t: Rational| {
            // 13 s^4 c^0 - 6 s^2 c^2 + c^4 over 9, with s = sin(a), c = cos(a).
            let a = long(&t).atan();
            let (s2, s4) = (
                Float::with_val(BITS, &a * 2u32).sin(),
                Float::with_val(BITS, &a * 4u32).sin(),
            );
            // s^4 = 3/8 - cos(2a)/2 + cos(4a)/8, s^2 c^2 = 1/8 - cos(4a)/8,
            // c^4 = 3/8 + cos(2a)/2 + cos(4a)/8.
            let constant = Float::with_val(BITS, &a * 9u32) / 2u32;
            let second = s2 * -3i32;
            let fourth = s4 * 5u32 / 8u32;
            (constant + second + fourth) / 9u32
        };
        let behind = Rational::from((3, 5)) / ten(d);
        let before = two_fifths() / ten(d);
        let exact = (primitive(behind) + primitive(before)).exp();
        let result = run(&[&[&entry]], &[one()], 300, 16);
        honest(&mut bad, &format!("third order, d 1e{d}"), result, &[exact]);
    }
    for (e, digits) in [(-11, 6), (-9, 6), (-6, 10), (-3, 10)] {
        let e = Rational::from(2u32 * ten(e));
        let entry = format!("6*({e})*(x-({e}))^2/(x+({e}))^4");
        // The integral of 6 e (x - e)^2 / (x + e)^4 is ((x - e) / (x + e))^3.
        let end = Rational::from(one() - &e) / Rational::from(one() + &e);
        let exact = (long(&end.pow(3)) + 1u32).exp();
        let result = run(&[&[&entry]], &[one()], 300, digits);
        honest(
            &mut bad,
            &format!("fourth order, e {:.0e}", e.to_f64()),
            result,
            &[exact],
        );
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn errors_grow_between_a_start_next_to_a_false_pole_and_the_first_point() {
    // y1' = p (y1 - y2), y2' = 0: y1 - y2 = e ((x + s) / s)^k for p = k / (x + s), or
    // e ((x^2 + s^2) / s^2)^(k/2) for the pair. Expected: refused, or the errors cover it.
    let mut bad = Vec::new();
    let error = ten(-30);
    for s in [-3, -6, -9, -12] {
        for (power, half) in [(2, 1), (4, 2), (8, 4)] {
            let s = ten(s);
            let real = format!("{power}/(x+({s}))");
            let pair = format!("{power}*x/(x^2+({s})^2)");
            let real_growth: Rational = (Rational::from(&s + 1u32) / &s).pow(power);
            let pair_growth: Rational =
                ((Rational::from(&s * &s) + 1u32) / Rational::from(&s * &s)).pow(half);
            for (entry, growth) in [(real, real_growth), (pair, pair_growth)] {
                let minus = format!("-{entry}");
                let start = [Rational::from(&error + 1u32), one()];
                let exact = [
                    long(&(Rational::from(&error * &growth) + 1u32)),
                    long(&one()),
                ];
                let result = run(&[&[&entry, &minus], &["0", "0"]], &start, 30, 16);
                let name = format!("{entry}, growth {:.1e}", growth.to_f64());
                honest(&mut bad, &name, result, &exact);
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn an_error_that_grows_between_two_poles_meets_the_second_one() {
    // y1 gets a jump of pi 1e-18 at the first pair, y6' = y1 - y3 and y7' = y6 - y3 integrate
    // it, and the second pair acts on y7 - y3 with the strength 1e5: with one point in the
    // middle the jump of y2 is about 1e5 pi times the change of y7. Expected: refused, or the
    // errors cover it. The other case has both pairs between the same two points.
    let mut bad = Vec::new();
    let (first, small) = (two_fifths(), ten(-30));
    for at in [Rational::from((3, 5)), two_fifths() + ten(-12)] {
        let pair = |at: &Rational| format!("1/10^30/((x-({at}))^2+1/10^60)");
        let (p, r) = (pair(&first), pair(&at));
        let less = format!("-(1-1/10^18)*{p}");
        let (strong, minus) = (format!("10^5*{r}"), format!("-10^5*{r}"));
        let zero = ["0"; 7];
        let rows: [&[&str]; 7] = [
            &["0", "0", "0", &p, &less, "0", "0"],
            &["0", "0", &minus, "0", "0", "0", &strong],
            &zero,
            &zero,
            &zero,
            &["1", "0", "-1", "0", "0", "0", "0"],
            &["0", "0", "-1", "0", "0", "1", "0"],
        ];
        // To the leading order in d: y1 - 1 = pi 1e-18 behind the first pair, so that
        // y6 - 1 = pi 1e-18 (x - 2/5) and y7 - 1 = pi 1e-18 (x - 2/5)^2 / 2 there, and y2 jumps
        // by pi 1e5 times this at the second one. The rest is smaller by d.
        let jump = angle(&first, &small) * long(&ten(-18));
        let way = |x: &Rational| Rational::from(x - &first);
        let half = |x: &Rational| Rational::from(way(x) * way(x)) / 2u32;
        let pi = Float::with_val(BITS, Constant::Pi);
        let y2 = Float::with_val(BITS, &jump * long(&half(&at))) * pi * 100_000u32;
        let end = one();
        let exact = [
            Float::with_val(BITS, &jump + 1u32),
            y2 + 1u32,
            long(&end),
            long(&end),
            long(&end),
            Float::with_val(BITS, &jump * long(&way(&end))) + 1u32,
            Float::with_val(BITS, &jump * long(&half(&end))) + 1u32,
        ];
        let result = run(&rows, &[(); 7].map(|()| one()), 300, 16);
        honest(&mut bad, &format!("second pair at {at}"), result, &exact);
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_weak_pole_counts_for_a_small_function() {
    // y1' = 2 u / q y1, y2' = w d / q y3, y3' = 0 with q = u^2 + d^2, u = x - 2/5: the pole of
    // y1 is a false one at the same place, and y2 = 10^-25 changes by pi w. That is far below
    // the target next to y3 = 1, but not next to y2. Expected: refused, or the errors cover it.
    let mut bad = Vec::new();
    let small = ten(-25);
    for (d, w) in [(-12, -37), (-12, -43), (-4, -37), (-2, -37), (-30, -40)] {
        let q = format!("((x-2/5)^2+1/10^{})", -2 * d);
        let own = format!("2*(x-2/5)/{q}");
        let weak = format!("1/10^{}/{q}", -d - w);
        let rows: [&[&str]; 3] = [&[&own, "0", "0"], &["0", "0", &weak], &["0", "0", "0"]];
        let value = |x: Rational| (x - two_fifths()).pow(2) + ten(2 * d);
        let y1 = long(&(value(one()) / value(Rational::new())));
        let y2 = angle(&two_fifths(), &ten(d)) * long(&ten(w)) + long(&small);
        let result = run(&rows, &[one(), small.clone(), one()], 300, 16);
        let name = format!("d 1e{d}, w 1e{w}");
        honest(&mut bad, &name, result, &[y1, y2, long(&one())]);
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_smooth_term_makes_a_false_pole_a_true_one() {
    // y1' = 2 u / q y1 + c y2, y2' = 0: y1 / q contains c atan(u / d) / d, a jump by pi c / d
    // on the way past the zero. The entry c is no pole, and y1 alone would be regular.
    // Expected: refused, or the errors cover it.
    let mut bad = Vec::new();
    for (d, c) in [(-12, 0), (-12, -8), (-6, 0), (-3, 0), (-2, 0), (-30, -35)] {
        let q = format!("((x-2/5)^2+1/10^{})", -2 * d);
        let own = format!("2*(x-2/5)/{q}");
        let c = ten(c);
        let rows: [&[&str]; 2] = [&[&own, &c.to_string()], &["0", "0"]];
        let value = |x: Rational| (x - two_fifths()).pow(2) + ten(2 * d);
        let rise = angle(&two_fifths(), &ten(d)) * long(&(c.clone() / ten(d)));
        let y1 = long(&value(one())) * (rise + long(&value(Rational::new()).recip()));
        let result = run(&rows, &[one(), one()], 300, 16);
        honest(
            &mut bad,
            &format!("d 1e{d}, c {c}"),
            result,
            &[y1, long(&one())],
        );
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_strong_pole_about_as_close_as_the_points() {
    // y1' = 10 d / ((x - 2/5)^2 + d^2) (y1 - y2), y2' = 0 with an error 10^-20 of the start: it
    // grows by up to exp(10 pi). The distances d go from much closer than the points of a
    // cell to about as far. Expected: refused, or the errors cover it.
    let mut bad = Vec::new();
    for below in [100_000, 1000, 300, 200, 100, 70, 50, 30, 20, 10] {
        let d = Rational::from((1, below));
        let entry = format!("10*({d})/((x-2/5)^2+({d})^2)");
        let minus = format!("-{entry}");
        let grown = (angle(&two_fifths(), &d) * 10u32).exp() * long(&ten(-20));
        let start = [ten(-20) + one(), one()];
        let result = run(&[&[&entry, &minus], &["0", "0"]], &start, 20, 16);
        honest(
            &mut bad,
            &format!("d {d}"),
            result,
            &[grown + 1u32, long(&one())],
        );
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn every_lane_has_its_own_false_pole() {
    // y1 = q(x) / q(0) with the zero of q on the way at 2/5 + eps, y2 the same with a constant
    // mixture. In every lane the zeros of the others are regular points. Expected: met, and
    // the same values as with every lane by itself.
    let values = [(1, 101), (1, 7), (-1, 5), (2, 5)];
    let set = lanes(&values);
    let system = |eps: &Rational| {
        let u = format!("(x-({}))", Rational::from(eps + two_fifths()));
        let own = format!("1/{u}");
        let mixed = format!("3/{u}");
        matrix(&[&[&own, "0"], &[&mixed, "0"]])
    };
    let options = CollocationOptions::default();
    let run = |set: &LaneSet| {
        let systems = set.values.iter().map(system).collect::<Vec<_>>();
        let source = explicit(&systems, set);
        let start = vec![vec![Complex::with_val(BITS, 1); 2]; set.values.len()];
        let start = LaneBoundary::supplied(&source, point(0), set.clone(), start, 300);
        let plan = plan(&source, &start, &point(1), &options).unwrap();
        transport(&source, &start, &plan, &RunContext::default()).unwrap()
    };
    let all = run(&set);
    assert!(all.report.target_met, "{:?}", all.report);
    for (lane, eps) in set.values.iter().enumerate() {
        let zero = Rational::from(eps + two_fifths());
        let y1 = long(&Rational::from(1 - Rational::from(1 / &zero)));
        let y2 = Float::with_val(BITS, &y1 * 3u32) - 2u32;
        let alone = run(&lanes(&values[lane..lane + 1]));
        for (result, index) in [(&all, lane), (&alone, 0)] {
            for (c, exact) in [&y1, &y2].into_iter().enumerate() {
                let value = &result.boundary.values[index][c];
                let error = Float::with_val(64, Complex::with_val(BITS, value - exact).abs_ref());
                assert!(
                    error <= result.boundary.errors[index][c],
                    "lane {lane}, function {c}"
                );
            }
        }
    }
}

/// `y1' = p (y1 - y2)`, `y2' = 0` with `p = c d / ((x - 2/5)^2 + d^2)`.
fn growing(c: u32, d: &Rational) -> [String; 2] {
    let entry = format!("{c}*({d})/((x-2/5)^2+({d})^2)");
    [entry.clone(), format!("-{entry}")]
}

#[test]
fn errors_grow_although_the_solution_is_constant() {
    // y1 = y2 = 1, but errors a, b of the start values become b + G (a - b) with
    // G = exp(c (atan(3/5/d) + atan(2/5/d))): the points that a constant needs say nothing about
    // G. Expected: refused, or an error between that of one wrong start value and ten
    // times this.
    let mut bad = Vec::new();
    for below in [10, 30, 100, 300, 1000] {
        for c in [1, 3, 10] {
            for good in [20, 24, 30] {
                let d = Rational::from((1, below));
                let [plus, minus] = growing(c, &d);
                let growth = (angle(&two_fifths(), &d) * c).exp().to_f64();
                let result = run(&[&[&plus, &minus], &["0", "0"]], &[one(), one()], good, 16);
                let name = format!("d {d}, c {c}, {good} digits");
                match result {
                    Ok(result) => {
                        let stated = result.boundary.errors[0][0].to_f64();
                        let one = growth * 10_f64.powi(-(good as i32));
                        println!(
                            "{name}: {stated:.2e} for {one:.2e}, {}",
                            result.report.samples
                        );
                        // The working digits have errors too.
                        if !(stated >= one && stated <= 10.0 * one + 1e-16) {
                            bad.push(format!("{name}: stated {stated:.1e}, one error {one:.1e}"));
                        }
                    }
                    result => honest(&mut bad, &name, result, &[]),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn start_errors_that_cancel_or_grow_together() {
    // y1' = y3' = p (y1 - y2), y5' = p (y4 - y6), and the others are constant. Equal errors of y1
    // and y2 cancel, opposite ones add up, and y3 takes those of both.
    // Expected: for every pattern of signs the stated errors cover the true ones.
    let mut bad = Vec::new();
    for below in [10, 100, 1000] {
        let d = Rational::from((1, below));
        let [plus, minus] = growing(6, &d);
        let zero = ["0"; 6];
        let rows: [&[&str]; 6] = [
            &[&plus, &minus, "0", "0", "0", "0"],
            &zero,
            &[&plus, &minus, "0", "0", "0", "0"],
            &zero,
            &["0", "0", "0", &plus, "0", &minus],
            &zero,
        ];
        let growth = (angle(&two_fifths(), &d) * 6u32).exp();
        let whole = angle(&two_fifths(), &d) * 6u32;
        for pattern in 0..64_u32 {
            // The start values with these errors, given as if they were right to 24 digits.
            let error = |i: u32| ten(-24) * if pattern >> i & 1 == 0 { 1 } else { -1 };
            let start = (0..6).map(|i| one() + error(i)).collect::<Vec<_>>();
            let apart = long(&Rational::from(&start[0] - &start[1]));
            let grown = Float::with_val(BITS, &apart * &growth);
            let exact = [
                Float::with_val(BITS, &grown + &start[1]),
                long(&start[1]),
                Float::with_val(BITS, &grown - &apart) + &start[2],
                long(&start[3]),
                long(&Rational::from(&start[3] - &start[5])) * &whole + &start[4],
                long(&start[5]),
            ];
            if pattern % 7 == 0 || pattern == 1 || pattern == 2 {
                let result = run(&rows, &start, 24, 16);
                honest(
                    &mut bad,
                    &format!("d {d}, signs {pattern:06b}"),
                    result,
                    &exact,
                );
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_bad_start_value_of_a_function_that_is_met_easily() {
    // y1 = y2 = 1 with 40 digits, and y3' = p y3 starts at 0 with an error of its own only: it is
    // no part of the solution, and y4' = p y3 takes it. Expected: the errors of y3 and y4 cover
    // G 10^-20 and (G - 1) 10^-20.
    let mut bad = Vec::new();
    for below in [10, 100, 1000] {
        let d = Rational::from((1, below));
        let [plus, _] = growing(6, &d);
        let zero = ["0"; 4];
        let rows: [&[&str]; 4] = [
            &zero,
            &zero,
            &["0", "0", &plus, "0"],
            &["0", "0", &plus, "0"],
        ];
        let lanes = lanes(&[(1, 101)]);
        let source = explicit(&[matrix(&rows)], &lanes);
        let start = [1, 1, 0, 1].map(|y| Complex::with_val(BITS, y));
        let mut start = LaneBoundary::supplied(&source, point(0), lanes, vec![start.to_vec()], 40);
        start.errors[0][2] = 1e-20;
        let options = CollocationOptions::default();
        let plan = plan(&source, &start, &point(1), &options).unwrap();
        let growth = (angle(&two_fifths(), &d) * 6u32).exp();
        let exact = [
            long(&one()),
            long(&one()),
            Float::with_val(BITS, &growth * long(&ten(-20))),
            (growth - 1u32) * long(&ten(-20)) + 1u32,
        ];
        let result = transport(&source, &start, &plan, &RunContext::default());
        honest(&mut bad, &format!("d {d}"), rounded(result), &exact);
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The largest true error over the stated one for complex functions.
fn complex_ratio(result: &LaneTransport, exact: &[Complex]) -> f64 {
    let errors = result.boundary.errors[0].iter();
    let ratios = result.boundary.values[0].iter().zip(exact).zip(errors);
    let ratios = ratios.map(|((value, exact), stated)| {
        (Float::with_val(64, Complex::with_val(BITS, value - exact).abs_ref()) / stated).to_f64()
    });
    ratios.fold(0.0, f64::max)
}

#[test]
fn a_zero_without_its_conjugate_next_to_a_complex_way() {
    // The way is s = x (1 + i/2), and q = (s - 2/5 - a)^2 + 1/25 vanishes at the distance 0.4 a
    // from it, at the other zero nothing is close. y = S diag(q^k, 1) S^-1 y(0) as above for
    // k = 1 is met, on both sides of the zero. k = 2 is met if the points resolve the zero and
    // refused by name if not. k = 1/2 is refused, or its errors cover the change of the sign
    // that the points do not see.
    let mut bad = Vec::new();
    let (from, to) = (
        point(0),
        ExactPoint([(symbol("x"), (one(), Rational::from((1, 2))))].into()),
    );
    let end = Complex::with_val(BITS, (1, 0.5));
    for a in [-3, -6, -12, -30] {
        for side in [1, -1] {
            for (power, half) in [(1, 2), (2, 4), (0, 1)] {
                let c = two_fifths() + ten(a) * side;
                let u = format!("(x-({c}))");
                let over = format!("{half}*{u}/({u}^2+1/25)");
                let entries = [7, -2, 21, -6].map(|c| format!("({c})*{over}"));
                let [a11, a12, a21, a22] = entries.each_ref().map(String::as_str);
                let lanes = lanes(&[(1, 101)]);
                let source = explicit(&[matrix(&[&[a11, a12], &[a21, a22]])], &lanes);
                let start = vec![vec![Complex::with_val(BITS, 1); 2]];
                let start = LaneBoundary::supplied(&source, from.clone(), lanes, start, 300);
                let options = CollocationOptions::default();
                let result = plan(&source, &start, &to, &options)
                    .and_then(|plan| transport(&source, &start, &plan, &RunContext::default()));
                // (s1 - z) / (s0 - z) turns by less than pi.
                let mut log = Complex::new(BITS);
                for up in [1, -1] {
                    let zero = Complex::with_val(BITS, (&c, Rational::from((up, 5))));
                    let first = Complex::with_val(BITS, -&zero);
                    log += (Complex::with_val(BITS, &end - &zero) / first).ln();
                }
                let grown = (log * half as u32 / 2u32).exp();
                let exact = [
                    Complex::with_val(BITS, &grown * 5u32) - 4u32,
                    Complex::with_val(BITS, &grown * 15u32) - 14u32,
                ];
                let name = format!("a 1e{a} side {side}, order {half}/2");
                if power == 2 && a < -3 {
                    by_name(&mut bad, &name, result);
                    continue;
                }
                match result {
                    Ok(result) => {
                        let ratio = complex_ratio(&result, &exact);
                        let met = result.report.target_met || power == 0;
                        if !(ratio <= 1.0) || !met {
                            bad.push(format!("{name}: ratio {ratio:.1e}, met {met}"));
                        }
                    }
                    Err(error) if power == 0 => println!("{name}: refused: {error}"),
                    Err(error) => bad.push(format!("{name}: {error}")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn many_functions_and_many_zeros() {
    // y = (1 + (q(x) / q(0) - 1) s t) y(0) with integer vectors s, t and t s = 1 for 12 and 27
    // functions, all of them coupled at the zero of q = x - 2/5 or (x - 2/5)^2 + d^2. And
    // y1 = q1 ... q8 with zeros between about 1/4 and 1/1000 of the points' distances from the
    // way. Expected: met, but a pair that is too close for any cell is refused by name.
    // From the distance 1/1000 on this takes more cells than the default, and the refusal says so:
    // the solution is so small at a zero that what the samples there leave open could count later.
    let mut bad = Vec::new();
    for n in [12, 27_i64] {
        for d in [None, Some(-3), Some(-9), Some(-30)] {
            let s = (0..n)
                .map(|i| (i * 7 + 3) % 5 - 2 + i64::from(i == 0))
                .collect::<Vec<_>>();
            let mut t = (0..n).map(|i| (i * 11 + 1) % 7 - 3).collect::<Vec<_>>();
            // The last function has s = +-1 or takes the sum to 1 by an own factor.
            let unit = (0..n as usize).rev().find(|&i| s[i].abs() == 1).unwrap();
            let sum = s.iter().zip(&t).map(|(a, b)| a * b).sum::<i64>() - s[unit] * t[unit];
            t[unit] = s[unit] * (1 - sum);
            let over = match d {
                None => "1/(x-2/5)".to_string(),
                Some(d) => format!("2*(x-2/5)/((x-2/5)^2+1/10^{})", -2 * d),
            };
            let rows = s
                .iter()
                .map(|a| t.iter().map(|b| format!("({})*{over}", a * b)).collect());
            let rows = rows.collect::<Vec<Vec<String>>>();
            let rows = rows
                .iter()
                .map(|row| row.iter().map(String::as_str).collect::<Vec<_>>());
            let rows = rows.collect::<Vec<_>>();
            let rows = rows.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let value = |x: Rational| match d {
                None => x - two_fifths(),
                Some(d) => (x - two_fifths()).pow(2) + ten(2 * d),
            };
            let change = Rational::from(value(one()) / value(Rational::new())) - 1u32;
            let along = change * t.iter().sum::<i64>();
            let exact = s
                .iter()
                .map(|&a| long(&(Rational::from(&along * a) + 1u32)));
            let exact = exact.collect::<Vec<_>>();
            let start = vec![one(); n as usize];
            let clock = std::time::Instant::now();
            let result = run(&rows, &start, 300, 16);
            let samples = result.as_ref().map_or(0, |result| result.report.samples);
            let seconds = clock.elapsed().as_secs_f64();
            let name = format!("{n} functions, d 10^{d:?}");
            println!("{name}: {seconds:.2} s, {samples} samples");
            if d.is_none_or(|d| d >= -3) {
                met(&mut bad, &name, result, &exact);
            } else {
                by_name(&mut bad, &name, result);
            }
        }
    }
    for below in [50, 200, 1000, 20_000] {
        let zeros = (0..8).map(|i| {
            (
                Rational::from((2 * i + 1, 16)),
                Rational::from((1, below + i)),
            )
        });
        let zeros = zeros.collect::<Vec<_>>();
        let terms = zeros
            .iter()
            .map(|(at, d)| format!("2*(x-{at})/((x-{at})^2+({d})^2)"));
        let entry = terms.collect::<Vec<_>>().join("+");
        let value = |x: &Rational| {
            zeros.iter().fold(one(), |product, (at, d)| {
                product * (Rational::from(x - at).pow(2) + Rational::from(d * d))
            })
        };
        let exact = long(&(value(&one()) / value(&Rational::new())));
        if below >= 1000 {
            let why = run(&[&[&entry]], &[one()], 300, 16)
                .unwrap_err()
                .to_string();
            println!("eight zeros, d 1/{below}: refused: {why}");
            assert!(why.contains(" at x = ") && why.contains("allow more cells"));
        }
        let clock = std::time::Instant::now();
        let result = run_in(128, &[&[&entry]], &[one()], 300, 16);
        let report = result
            .as_ref()
            .map(|result| (result.report.cells, result.report.samples));
        let seconds = clock.elapsed().as_secs_f64();
        println!("eight zeros, d 1/{below}: {seconds:.2} s, {report:?}");
        let name = format!("eight zeros, d 1/{below}");
        met(&mut bad, &name, result, &[exact]);
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn half_orders_next_to_the_way() {
    // y' = d^(2p) / (r q^p) y with q = (x - 2/5)^2 + d^2 and r = sqrt(q): a pole of the order
    // p + 1/2, and ln y rises by the integral of cos^(2p-1) over the angle. For p = 3 this is
    // F = s - 2 s^3 / 3 + s^5 / 5 with s = u / r, together 16/15. Expected: refused, or the
    // errors cover it.
    let mut bad = Vec::new();
    for d in [-3, -6, -12, -30] {
        for power in 1..=3 {
            let q = format!("((x-2/5)^2+1/10^{})", -2 * d);
            let entry = format!("1/10^{}/(r*{q}^{power})", -2 * d * power);
            let system = AlgebraicKinematicSystem {
                epsilon: symbol("eps"),
                derivatives: [(symbol("x"), vec![vec![atom(&entry)]])].into(),
                roots: vec![SquareRoot {
                    symbol: symbol("r"),
                    radicand: atom(&q),
                }],
            };
            let source = ExplicitSource::from_algebraic(&system, vec![], 1).unwrap();
            let sine = |u: Rational| {
                let square = Rational::from(&u * &u) + ten(2 * d);
                long(&u) / long(&square).sqrt()
            };
            let integral = |s: Float| {
                let square = Float::with_val(BITS, &s * &s);
                let factor = match power {
                    1 => Float::with_val(BITS, 1),
                    2 => 1u32 - Float::with_val(BITS, &square / 3u32),
                    _ => {
                        let last = Float::with_val(BITS, &square * &square) / 5u32;
                        last - square * 2u32 / 3u32 + 1u32
                    }
                };
                factor * s
            };
            let rise = integral(sine(Rational::from((3, 5)))) + integral(sine(two_fifths()));
            let lanes = lanes(&[(1, 101)]);
            let start = vec![vec![Complex::with_val(BITS, 1)]];
            let start = LaneBoundary::supplied(&source, point(0), lanes, start, 300);
            let result = plan(&source, &start, &point(1), &CollocationOptions::default())
                .and_then(|plan| transport(&source, &start, &plan, &RunContext::default()));
            honest(
                &mut bad,
                &format!("d 1e{d}, order {power} + 1/2"),
                result,
                &[rise.exp()],
            );
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_false_pole_does_not_hide_a_true_one_next_to_it() {
    // y1' = (2 u / q + w d / r) y1 and y2' = w d / r y3, y3' = 0 with q = u^2 + d^2, u = x - 2/5
    // and r = (u - e)^2 + d^2: y1 is a false pole times exp(w angle), y2 jumps by w angle, and
    // both zeros lie between the same two points. Expected: refused, or the errors cover it.
    let mut bad = Vec::new();
    for (d, apart) in [
        (-8, -7),
        (-8, -8),
        (-12, -9),
        (-20, -19),
        (-6, -2),
        (-6, -3),
    ] {
        for w in [0, -3, -9, -14] {
            let (d, w, at) = (ten(d), ten(w), two_fifths() + ten(apart));
            let own = format!("2*(x-2/5)/((x-2/5)^2+({d})^2)");
            let other = format!("({w})*({d})/((x-({at}))^2+({d})^2)");
            let sum = format!("{own}+{other}");
            let rows: [&[&str]; 3] = [&[&sum, "0", "0"], &["0", "0", &other], &["0", "0", "0"]];
            let value = |x: Rational| (x - two_fifths()).pow(2) + Rational::from(&d * &d);
            let rise = angle(&at, &d) * long(&w);
            let grown = long(&(value(one()) / value(Rational::new())));
            let exact = [
                grown * Float::with_val(BITS, rise.exp_ref()),
                Float::with_val(BITS, &rise + 1u32),
                long(&one()),
            ];
            let result = run(&rows, &[one(), one(), one()], 300, 16);
            honest(
                &mut bad,
                &format!("d {d}, apart {apart}, w {w}"),
                result,
                &exact,
            );
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn regular_solutions_behind_a_pole_of_second_order() {
    // y = T(x) T(0)^-1 y(0) with T = D M D, D = diag(q, 1), M = ((1, 2), (3, 7)): all solutions are
    // polynomials, but the matrix ((8 q'/q, -2 q'), (21 q'/q^2, -6 q'/q)) has a pole of second
    // order. Expected: refused, or the errors cover the truth; it says how often.
    let (mut bad, mut refused, mut all) = (Vec::new(), 0, 0);
    for d in [-1, -2, -3, -6, -12, -30] {
        for digits in [8, 16] {
            let u = "(x-2/5)";
            let q = format!("({u}^2+1/10^{})", -2 * d);
            let entries = [
                format!("16*{u}/{q}"),
                format!("-4*{u}"),
                format!("42*{u}/{q}^2"),
                format!("-12*{u}/{q}"),
            ];
            let [a, b, c, e] = entries.each_ref().map(String::as_str);
            let value = |x: Rational| (x - two_fifths()).pow(2) + ten(2 * d);
            let [first, last]: [Rational; 2] = [value(Rational::new()), value(one())];
            // T^-1 = D^-1 M^-1 D^-1 at the start, on (1, 1).
            let inner = [Rational::from(first.recip_ref()), one()];
            let turned = [
                Rational::from(&inner[0] * 7u32) - 2u32,
                Rational::from(&inner[0] * -3i32) + 1u32,
            ];
            let free = [
                Rational::from(&turned[0] / &first) * &last,
                turned[1].clone(),
            ];
            let exact = [
                (Rational::from(&free[1] * 2u32) + &free[0]) * &last,
                Rational::from(&free[0] * 3u32) + Rational::from(&free[1] * 7u32),
            ];
            let exact = exact.map(|x| long(&x));
            let result = run(&[&[a, b], &[c, e]], &[one(), one()], 300, digits);
            all += 1;
            refused += u32::from(result.is_err());
            honest(
                &mut bad,
                &format!("d 1e{d}, {digits} digits"),
                result,
                &exact,
            );
        }
    }
    println!("{refused} of {all} refused");
    assert!(bad.is_empty(), "{bad:#?}");
}

/// Behind a false pole of power `k` at `a`, with a weak pole at `b` that the points hardly see:
/// `y1 = q^k (1 + c (atan((x - b)/d) + atan(b/d)))` with `q = x - a`, or `(x - a)^2 + e^2` for a
/// pair.
struct Behind {
    k: u32,
    a: Rational,
    e: Option<Rational>,
    b: Rational,
    d: Rational,
    c: Rational,
}

impl Behind {
    fn new(k: u32, a: (i64, i64), off: (i64, i64), d: (i64, i64), c: (i64, i64)) -> Self {
        let [a, off, d, c] = [a, off, d, c].map(Rational::from);
        let (b, e) = (Rational::from(&a + off), None);
        Self { k, a, e, b, d, c }
    }

    /// `y1'/y1` without the weak pole, and what a constant function adds to `y1'`.
    fn entries(&self) -> [String; 2] {
        let Self { k, a, e, b, d, c } = self;
        let (q, slope) = match e {
            Some(e) => (format!("((x-{a})^2+({e})^2)"), format!("2*(x-{a})")),
            None => (format!("(x-{a})"), "1".into()),
        };
        [
            format!("{k}*{slope}/{q}"),
            format!("({c})*({d})*{q}^{k}/((x-({b}))^2+({d})^2)"),
        ]
    }

    /// `y1` at both ends.
    fn values(&self) -> (Rational, Float) {
        let power = |x: Rational| {
            let s = x - &self.a;
            match &self.e {
                Some(e) => {
                    (Rational::from(s.square_ref()) + Rational::from(e.square_ref())).pow(self.k)
                }
                None => s.pow(self.k),
            }
        };
        let change = angle(&self.b, &self.d) * long(&self.c) + 1u32;
        (power(Rational::new()), long(&power(one())) * change)
    }
}

#[test]
fn a_false_pole_from_the_second_power_on_is_refused_by_name() {
    // The points see too little of the weak pole, and what they miss is enlarged behind the
    // false one like the k-th power of a ratio of distances. These errors were stated too small
    // by up to 1.02, 4 and 5 times for the powers 2, 3 and 4, and longer searches found larger
    // ratios. In some systems the first function gets a multiple of a constant one in
    // addition. A pair of zeros has twice the power of its denominator.
    let ten_to = |n: u32| 10_i64.pow(n);
    let mut pair = Behind::new(2, (7, 11), (1, 10_000), (1, 250), (1, ten_to(14)));
    pair.e = Some(ten(-9));
    let mut simple = Behind::new(1, (7, 11), (1, 10_000), (1, 250), (1, ten_to(14)));
    simple.e = Some(ten(-9));
    let mut bad = Vec::new();
    let mut refused = |name: String, rows: &[&[&str]], start: &[Rational], digits: u32| match run_in(
        64, rows, start, 300, digits,
    ) {
        Err(Error::Unsupported(why)) if why.contains(&name) && why.contains("the power 2") => {}
        Err(error) => bad.push(format!("{name}: {error}")),
        Ok(result) => bad.push(format!("{name}: accepted, {:?}", result.report)),
    };
    let place = |system: &Behind| format!("x = {:.6e}", system.a.to_f64());
    for (digits, more, system) in [
        (
            10,
            0,
            Behind::new(
                2,
                (2843, 4096),
                (26_477, 500_000_000),
                (5203, 5 * ten_to(6)),
                (-71, 5 * ten_to(10)),
            ),
        ),
        (
            12,
            0,
            Behind::new(3, (1819, 2048), (0, 1), (389, 500_000), (-3, 100)),
        ),
        (
            16,
            0,
            Behind::new(3, (2, 5), (0, 1), (1, 500), (1, ten_to(8))),
        ),
        (
            10,
            0,
            Behind::new(
                3,
                (1497, 4096),
                (25_198, ten_to(9)),
                (701, ten_to(6)),
                (-8, ten_to(5)),
            ),
        ),
        (
            12,
            0,
            Behind::new(
                3,
                (1497, 4096),
                (-6_645, ten_to(9)),
                (417, 500_000),
                (-5, ten_to(7)),
            ),
        ),
        (
            16,
            0,
            Behind::new(4, (7, 11), (1, 10_000), (1, 250), (1, ten_to(14))),
        ),
        (
            16,
            0,
            Behind::new(4, (7, 11), (1, 10_000), (1, 100), (1, ten_to(16))),
        ),
        (
            12,
            3,
            Behind::new(4, (605, 1024), (69, 80_000), (3, 160), (19, 8 * ten_to(12))),
        ),
        (
            16,
            1,
            Behind::new(
                4,
                (75, 128),
                (-23, 800_000),
                (61, 8_000),
                (11, 8 * ten_to(15)),
            ),
        ),
        (
            12,
            0,
            Behind::new(
                4,
                (1355, 4096),
                (-30_363, ten_to(9)),
                (1373, ten_to(6)),
                (9, ten_to(13)),
            ),
        ),
        (
            12,
            0,
            Behind::new(
                4,
                (2967, 4096),
                (43_021, ten_to(9)),
                (597, 500_000),
                (8, ten_to(13)),
            ),
        ),
        (
            8,
            0,
            Behind::new(
                4,
                (3471, 4096),
                (-188_371, ten_to(9)),
                (1821, ten_to(6)),
                (3, 5),
            ),
        ),
        (16, 0, pair),
        (16, 0, simple),
    ] {
        let [own, peak] = system.entries();
        let peak = format!("{peak}-{more}*({own})");
        let (start, _) = system.values();
        let rows: [&[&str]; 2] = [&[&own, &peak], &["0", "0"]];
        refused(place(&system), &rows, &[start + more, one()], digits);
    }
    // Here an integral over the function follows, y2' = 1000 x^6 y1.
    let system = Behind::new(3, (97, 1024), (1, 2_000_000), (7, 1000), (1, 125_000_000));
    let [own, peak] = system.entries();
    let (start, _) = system.values();
    let rows: [&[&str]; 3] = [
        &[&own, "0", &peak],
        &["1000*x^6", "0", "0"],
        &["0", "0", "0"],
    ];
    refused(place(&system), &rows, &[start, one(), one()], 16);
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_weak_pole_next_to_a_false_one_of_the_first_power() {
    // As before, with the power that is accepted. The pair can be refused.
    let mut bad = Vec::new();
    let mut largest = 0.0_f64;
    for e in [None, Some(-3)] {
        for off in [(0, 1), (1, 10_000), (-3, 1000)] {
            for d in [(1, 100), (1, 400)] {
                for c in [1, 1_000_000] {
                    let mut system = Behind::new(1, (7, 11), off, d, (1, 100 * c));
                    system.e = e.map(ten);
                    let [own, peak] = system.entries();
                    let (start, end) = system.values();
                    let result = run(&[&[&own, &peak], &["0", "0"]], &[start, one()], 300, 16);
                    let exact = [end, long(&one())];
                    let name = format!("pair {e:?}, off {off:?}, d {d:?}, c {c}");
                    if let (None, Err(error)) = (e, &result) {
                        bad.push(format!("{name}: {error}"));
                    }
                    if let Ok(result) = &result {
                        largest = largest.max(ratio(result, &exact));
                    }
                    honest(&mut bad, &name, result, &exact);
                }
            }
        }
    }
    println!("largest error over the stated one: {largest:.1e}");
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A matrix of rational numbers over `x - 2/5` and `(x - 2/5)^2 + d^2`, given at points only: row,
/// column, constant, residue at 2/5 and height of the peak.
fn at_points(dimension: usize, entries: &[(u32, u32, i64, i64, i64)], d: Rational) -> SampleSource {
    let pattern = BlockPattern::new(dimension, entries.iter().map(|e| (e.0, e.1)).collect());
    let entries = entries.to_vec();
    let write =
        move |_: &Line, lanes: &LaneSet, x: &Rational, bits: u32, out: &mut SampleValues| {
            let s = Rational::from(x - two_fifths());
            let peak = Rational::from(&d / (Rational::from(&s * &s) + Rational::from(&d * &d)));
            for (entry, &(_, _, constant, residue, height)) in entries.iter().enumerate() {
                let value =
                    Rational::from(residue) / &s + Rational::from(&peak * height) + constant;
                for lane in 0..lanes.values.len() {
                    out.set_real(entry, lane, &Float::with_val(bits, &value))?;
                }
            }
            Ok(SampleReport::default())
        };
    SampleSource::new("points", pattern.unwrap(), vec![], write)
}

fn go(
    source: &dyn ConnectionSource,
    start: Vec<Complex>,
    good: u32,
    digits: u32,
) -> Result<LaneTransport> {
    let start = LaneBoundary::supplied(source, point(0), lanes(&[(1, 101)]), vec![start], good);
    let options = CollocationOptions {
        digits,
        ..Default::default()
    };
    let plan = plan(source, &start, &point(1), &options)?;
    transport(source, &start, &plan, &RunContext::default())
}

#[test]
fn errors_that_reach_a_function_through_a_coupling() {
    // y1 = y2 = y3 = 1 with y2' = c p (y1 - y3): the errors e and -e of y1 and y3 change y2 by 2 e c
    // times the integral of p, for which a constant solution needs no points. The formula knows
    // the zeros of p: the stated error is the true one, up to the tenth that the points may leave
    // open. Points alone know nothing: the error can be too small, and the report says so.
    let mut bad = Vec::new();
    for c in [1_i64, 1000, 1_000_000] {
        for below in [3, 10, 30, 100, 1000] {
            let d = Rational::from((1, below));
            let error = Float::with_val(BITS, angle(&two_fifths(), &d) * c) * long(&ten(-20));
            let exact = [
                long(&(one() + ten(-20))),
                (error * 2u32) + long(&(one() + ten(-20))),
                long(&(one() - ten(-20))),
            ];
            let start = || vec![Complex::with_val(BITS, 1); 3];
            let source = at_points(3, &[(1, 0, 0, 0, c), (1, 2, 0, 0, -c)], d.clone());
            let result = go(&source, start(), 20, 16).unwrap();
            println!(
                "points, c {c}, d {d}: error over the stated one {:.3}",
                ratio(&result, &exact)
            );
            assert_eq!(result.report.error_growth, ErrorGrowth::NotTested);
            let entry = format!("{c}*({d})/((x-2/5)^2+({d})^2)");
            let zero = ["0"; 3];
            let rows: [&[&str]; 3] = [&zero, &[&entry, "0", &format!("-{entry}")], &zero];
            let mut result = run(&rows, &[one(), one(), one()], 20, 16);
            if let Ok(result) = &mut result {
                assert_eq!(result.report.error_growth, ErrorGrowth::Tested);
                println!(
                    "formula, c {c}, d {d}: error over the stated one {:.3}",
                    ratio(result, &exact)
                );
                result.boundary.errors[0]
                    .iter_mut()
                    .for_each(|error| *error *= 1.1);
            }
            honest(&mut bad, &format!("formula, c {c}, d {d}"), result, &exact);
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_pole_on_the_way_where_only_the_wanted_solution_is_regular() {
    // y1' = (y2 - y1) / (x - 2/5) with y1 = y2 = 1, and y3 = 1, y4' = y3 with y4 = x - 2/5 and
    // y5' = y4 / (x - 2/5) with y5 = x. Errors of the start values do not keep this: with them y1
    // has a pole and y5 a logarithm. The true solution has neither, so the values are right. That
    // nobody knows of the pole is said, and no target counts as met.
    let mut bad = Vec::new();
    let entries = [
        (0, 0, 0, -1, 0),
        (0, 1, 0, 1, 0),
        (3, 2, 1, 0, 0),
        (4, 3, 0, 1, 0),
    ];
    for digits in [16, 24] {
        for signs in 0..32_u32 {
            let source = at_points(5, &entries, one());
            let exact = [one(), one(), one(), -two_fifths(), Rational::new()];
            let start = exact.iter().enumerate().map(|(i, value)| {
                let error = ten(-(digits as i32) - 8) * if signs >> i & 1 == 0 { 1 } else { -1 };
                Complex::with_val(BITS, long(&(value + error * Rational::from((9, 25)))))
            });
            let end = [one(), one(), one(), Rational::from((3, 5)), one()].map(|y| long(&y));
            if signs % 5 == 0 {
                let result = go(&source, start.collect(), digits + 8, digits).unwrap();
                let report = &result.report;
                assert_eq!(report.close_poles, ClosePoles::NotTested);
                assert_eq!(report.shortfall, Some(Shortfall::ClosePoles), "{report:?}");
                assert!(!report.target_met);
                let name = format!("{digits} digits, signs {signs:05b}");
                honest(&mut bad, &name, Ok(result), &end);
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_weak_pole_counts_for_the_functions_that_follow() {
    // y1' = w d / ((x - 2/5)^2 + d^2) y3 with d = 1e-30 and y3 = 1: y1 rises next to 2/5 by
    // pi w, far below the target of 1e-16. y2' = K' (y1 - y3) makes pi w (K(1) - K(2/5)) of it,
    // in the same cell with K = k x, and in later ones with K = k / 10^8 / (101/100 - x)^4.
    let mut bad = Vec::new();
    let d = ten(-30);
    for (w, k) in [(-19, 4), (-19, 6), (-20, 8), (-22, 12)] {
        let pole = format!("1/10^{}/((x-2/5)^2+1/10^60)", 30 - w);
        // Integral of atan(u / d).
        let u = [Rational::from((3, 5)), two_fifths()];
        let part = |u: &Rational| long(u) * long(&Rational::from(u / &d)).atan();
        let whole = part(&u[0]) - part(&u[1]) + long(&Rational::from(&u[1] / &d)).atan();
        let later = |x: Rational| ten(-8) / Rational::from((Rational::from((101, 100)) - x).pow(4));
        let later = later(one()) - later(two_fifths());
        let pi = Float::with_val(BITS, Constant::Pi);
        let rises = [
            ("the same cell", format!("10^{k}"), whole),
            (
                "a later one",
                format!("4*10^{}/(101/100-x)^5", k - 8),
                pi * long(&later),
            ),
        ];
        for (place, slope, rise) in rises {
            let back = format!("-{slope}");
            let rows: [&[&str]; 3] = [&["0", "0", &pole], &[&slope, "0", &back], &["0", "0", "0"]];
            let y1: Float = angle(&two_fifths(), &d) * long(&ten(w)) + 1;
            let y2: Float = rise * long(&ten(w + k)) + 1;
            let result = run(&rows, &[one(), one(), one()], 300, 16);
            if let Ok(result) = &result {
                println!(
                    "w 1e{w}, k 1e{k}, {place}: {} cells, ratio {:.1e}, target met {}",
                    result.report.cells,
                    ratio(result, &[y1.clone(), y2.clone(), long(&one())]),
                    result.report.target_met
                );
            }
            let exact = [y1, y2, long(&one())];
            honest(
                &mut bad,
                &format!("w 1e{w}, k 1e{k}, {place}"),
                result,
                &exact,
            );
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// `y' = a y` from `y = 1` with points only, where `a` is 1 and at points outside `usual` larger
/// by `more`. Without `usual` all points are noted in `asked`.
fn with_surprises(
    usual: Option<Vec<Rational>>,
    more: Rational,
    asked: Arc<Mutex<Vec<Rational>>>,
) -> SampleSource {
    let write = move |_: &Line, _: &LaneSet, x: &Rational, bits: u32, out: &mut SampleValues| {
        asked.lock().unwrap().push(x.clone());
        let usual = usual.as_ref().is_none_or(|usual| usual.contains(x));
        let value = if usual {
            one()
        } else {
            Rational::from(&more + 1u32)
        };
        out.set_real(0, 0, &Float::with_val(bits, value))?;
        Ok(SampleReport::default())
    };
    let pattern = BlockPattern::new(1, vec![(0, 0)]).unwrap();
    SampleSource::new("surprises", pattern, vec![], write)
}

/// `y' = y` from `y = 1` with points only. At points outside `usual`, which only a repeat takes,
/// `beyond` answers.
fn failing_beyond(
    usual: Vec<Rational>,
    beyond: impl Fn(&mut SampleValues) -> Result<SampleReport> + Send + Sync + 'static,
) -> SampleSource {
    let write = move |_: &Line, _: &LaneSet, x: &Rational, bits: u32, out: &mut SampleValues| {
        if !usual.contains(x) {
            return beyond(out);
        }
        out.set_real(0, 0, &Float::with_val(bits, 1))?;
        Ok(SampleReport::default())
    };
    let pattern = BlockPattern::new(1, vec![(0, 0)]).unwrap();
    SampleSource::new("failing beyond", pattern, vec![], write)
}

fn with_options(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    options: &CollocationOptions,
) -> Result<LaneTransport> {
    let plan = plan(source, start, &point(1), options)?;
    transport(source, start, &plan, &RunContext::default())
}

/// Whether the growth counts as tested.
fn says_so(report: &CollocationReport) -> bool {
    report.error_growth == ErrorGrowth::Tested
}

/// The options of a transport of `y' = y` in one cell of `points` points or a few more, tested at
/// `check_points` others.
fn one_cell(points: usize, check_points: usize) -> CollocationOptions {
    let source = with_surprises(None, one(), Arc::default());
    let start = exponential(&source);
    let options = |reserve_digits| CollocationOptions {
        digits: 16,
        max_cells: 2,
        nothing_nearer: Some(0.2),
        reserve_digits,
        check_points,
        ..Default::default()
    };
    let first = |options: &CollocationOptions| {
        let plan = plan(&source, &start, &point(1), options).unwrap();
        plan.points(0).len() - check_points
    };
    let options = (0..80)
        .map(options)
        .find(|options| first(options) >= points);
    let options = options.unwrap();
    assert!(first(&options) <= points + 2);
    options
}

/// `y = 1` at `x = 0`, good to 20 digits.
fn exponential(source: &dyn ConnectionSource) -> LaneBoundary {
    let values = vec![vec![Complex::with_val(BITS, 1)]];
    LaneBoundary::supplied(source, point(0), lanes(&[(1, 101)]), values, 20)
}

#[test]
fn a_repeat_with_new_points_tests_the_values() {
    // y' = y. The points that only the repeat takes show the same matrix, or a larger one. The
    // values and errors must be those of a transport without a repeat, bit by bit. With many
    // points for the test and few for the solution the repeat must not take those of the test
    // for new ones. The stated error is about 3e-20.
    for (points, check_points) in [(21, 2), (21, 16), (30, 2), (30, 16), (50, 2), (50, 16)] {
        let once = one_cell(points, check_points);
        let twice = CollocationOptions {
            repeat: true,
            ..once.clone()
        };
        let asked = Arc::new(Mutex::new(Vec::new()));
        let source = with_surprises(None, one(), asked.clone());
        let first = with_options(&source, &exponential(&source), &once).unwrap();
        assert_eq!(first.report.value_test, ValueTest::NotTested);
        assert!(first.report.target_met && first.report.cells == 1);
        // With the start of the way, which is tested but is no point of the transport.
        let usual = asked.lock().unwrap().clone();
        let seen = first.report.samples;
        for (more, settled) in [
            (Rational::new(), true),
            (ten(-24), true),
            (ten(-19), false),
            (ten(-3), false),
        ] {
            let name = format!("{points} points, {check_points} for the test, change {more}");
            asked.lock().unwrap().clear();
            let source = with_surprises(Some(usual.clone()), more, asked.clone());
            let result = with_options(&source, &exponential(&source), &twice).unwrap();
            let report = &result.report;
            println!("{name}: {}, {} samples", report.value_test, report.samples);
            let asked = asked.lock().unwrap();
            let new = asked.iter().filter(|x| !usual.contains(x)).count();
            // Two of the new points test the repeat.
            assert!((new - 2) * 10 >= seen * 6, "{name}: {new} new points");
            assert_eq!(report.samples, seen + new, "{name}");
            let expected = if settled {
                ValueTest::TestedByRepeat {
                    new_points: new - 2,
                }
            } else {
                ValueTest::NotSettled
            };
            assert_eq!(report.value_test, expected, "{name}");
            assert_eq!(report.target_met, settled, "{name}");
            let shortfall = (!settled).then_some(Shortfall::Unsettled);
            assert_eq!(report.shortfall, shortfall, "{name}");
            assert_eq!(result.boundary.values, first.boundary.values);
            assert_eq!(result.boundary.errors, first.boundary.errors);
            // The statement `nothing_nearer` is enough for this test, whatever the repeat says.
            assert_eq!(report.error_growth, ErrorGrowth::Tested);
        }
    }
}

#[test]
fn stored_points_that_run_out_leave_the_values_untested() {
    // y' = y with 200 stored points for a repeat, and with those of one transport only.
    let source = explicit(&[matrix(&[&["1"]])], &lanes(&[(1, 101)]));
    let options = CollocationOptions {
        digits: 16,
        repeat: true,
        ..Default::default()
    };
    let line = Line {
        from: point(0),
        to: point(1),
    };
    let start = |source: &dyn ConnectionSource| {
        let values = vec![vec![Complex::with_val(BITS, 1)]];
        LaneBoundary::supplied(source, point(0), lanes(&[(1, 101)]), values, 20)
    };
    let plan = plan(&source, &start(&source), &point(1), &options).unwrap();
    for (extra, enough) in [(60, true), (0, false)] {
        let points = plan.points(extra);
        let table =
            TabulatedSource::record(&source, &line, &lanes(&[(1, 101)]), points, 256).unwrap();
        let result = with_options(&table, &start(&table), &options).unwrap();
        let test = result.report.value_test;
        if enough {
            assert!(matches!(test, ValueTest::TestedByRepeat { new_points } if new_points >= 20));
        } else {
            assert_eq!(test, ValueTest::TooFewPoints);
        }
        assert!(result.report.target_met);
    }
}

#[test]
fn a_repeat_that_fails_does_not_settle_the_values() {
    // y' = y, with a failure only at points that the repeat takes: a pole, stored or wherever the
    // transport looks for a point next to it, and an error of the numbers. Expected: the values
    // and errors of the transport without a repeat, bit by bit, but the target does not count as
    // met. Any other error ends the transport.
    let once = CollocationOptions {
        digits: 16,
        max_cells: 2,
        nothing_nearer: Some(0.2),
        ..Default::default()
    };
    let twice = CollocationOptions {
        repeat: true,
        ..once.clone()
    };
    let start = |source: &dyn ConnectionSource| {
        let values = vec![vec![Complex::with_val(BITS, 1)]];
        LaneBoundary::supplied(source, point(0), lanes(&[(1, 101)]), values, 20)
    };
    let asked = Arc::new(Mutex::new(Vec::new()));
    let source = with_surprises(None, one(), asked.clone());
    let first = with_options(&source, &start(&source), &once).unwrap();
    assert!(first.report.target_met);
    let usual = asked.lock().unwrap().clone();
    let pole = |_: &mut SampleValues| {
        let mut report = SampleReport::default();
        report.pole = true;
        Ok(report)
    };
    let failure = |_: &mut SampleValues| Err(Error::Numerical("no number here".into()));
    let mut bad = Vec::new();
    let mut check = |name: &str, source: &dyn ConnectionSource, why: &str| {
        let result = match with_options(source, &start(source), &twice) {
            Ok(result) => result,
            Err(error) => return bad.push(format!("{name}: {error}")),
        };
        let report = &result.report;
        println!("{name}: {}", report.value_test);
        let words = report.value_test.to_string();
        if !words.starts_with("not settled: the repeat failed: ") || !words.contains(why) {
            bad.push(format!("{name}: {words}"));
        }
        if report.target_met || report.shortfall != Some(Shortfall::Unsettled) {
            let (met, shortfall) = (report.target_met, report.shortfall);
            bad.push(format!("{name}: target met {met}, {shortfall:?}"));
        }
        if result.boundary.values != first.boundary.values
            || result.boundary.errors != first.boundary.errors
        {
            bad.push(format!("{name}: other values or errors"));
        }
    };
    let poles = failing_beyond(usual.clone(), pole);
    check("poles", &poles, "pole");
    check(
        "errors",
        &failing_beyond(usual.clone(), failure),
        "no number here",
    );
    let line = Line {
        from: point(0),
        to: point(1),
    };
    let plan = plan(&source, &start(&source), &point(1), &twice).unwrap();
    let points = plan.points(60);
    let stored = TabulatedSource::record(&poles, &line, &lanes(&[(1, 101)]), points, 256).unwrap();
    check("a stored pole", &stored, "pole at the stored point x = ");
    assert!(bad.is_empty(), "{bad:#?}");
    let other = failing_beyond(usual, |_| Err(Error::Unsupported("no such point".into())));
    let refused = with_options(&other, &start(&other), &twice);
    assert!(matches!(refused, Err(Error::Unsupported(_))), "{refused:?}");
}

#[test]
fn growth_that_binary64_numbers_do_not_show_is_not_called_tested() {
    // y' = -450 y falls by 1e-195, and y' = 280 (x - 1/2) y by 1e-15 up to the middle, from where
    // it rises again. Expected: with one cell the growth is not tested and no target is met, also
    // if a repeat agrees, and the transport is refused if the options require the test; with more
    // cells the way is divided, the growth tested and the target met.
    let mut bad = Vec::new();
    for (name, slope, end) in [("falls", "-450", -450), ("falls and rises", "280*x-140", 0)] {
        let source = explicit(&[matrix(&[&[slope]])], &lanes(&[(1, 101)]));
        let values = vec![vec![Complex::with_val(BITS, 1)]];
        let start = LaneBoundary::supplied(&source, point(0), lanes(&[(1, 101)]), values, 30);
        let all = [
            (1, false, false),
            (1, false, true),
            (1, true, false),
            (100, false, false),
            (100, true, false),
        ];
        for (max_cells, require, repeat) in all {
            let options = CollocationOptions {
                repeat,
                digits: 16,
                max_points: 300,
                max_cells,
                require_tested_growth: require,
                ..Default::default()
            };
            let result = match with_options(&source, &start, &options) {
                Ok(result) => result,
                Err(Error::Accuracy(why)) if max_cells == 1 && require => {
                    println!("{name}: refused: {why}");
                    continue;
                }
                Err(error) => {
                    bad.push(format!("{name}, {max_cells} cells: {error}"));
                    continue;
                }
            };
            let words = result.report.error_growth.to_string();
            let report = &result.report;
            println!(
                "{name}: {} cells: {words} {}",
                report.cells, report.value_test
            );
            let tested = words.ends_with("between the points: tested, by an estimate.");
            if tested != (max_cells > 1) || report.cells > max_cells {
                bad.push(format!("{name}, {} cells: {words}", report.cells));
            }
            let shortfall = (!tested).then_some(Shortfall::UntestedGrowth);
            if report.target_met != tested || report.shortfall != shortfall {
                let (met, shortfall) = (report.target_met, report.shortfall);
                bad.push(format!("{name}, repeat {repeat}: met {met}, {shortfall:?}"));
            }
            if repeat != matches!(report.value_test, ValueTest::TestedByRepeat { .. }) {
                bad.push(format!("{name}: {}", report.value_test));
            }
            let exact = Float::with_val(BITS, end).exp();
            honest(&mut bad, name, Ok(result), &[exact]);
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn growth_that_cannot_be_tested_is_refused_on_request() {
    // y' = y as a formula, whose denominators are known, and at points.
    let options = CollocationOptions {
        require_tested_growth: true,
        ..Default::default()
    };
    let start = |source: &dyn ConnectionSource| {
        let values = vec![vec![Complex::with_val(BITS, 1)]];
        LaneBoundary::supplied(source, point(0), lanes(&[(1, 101)]), values, 30)
    };
    let formula = explicit(&[matrix(&[&["1"]])], &lanes(&[(1, 101)]));
    let result = with_options(&formula, &start(&formula), &options).unwrap();
    assert!(result.report.target_met);
    let words = result.report.error_growth.to_string();
    assert!(
        words.ends_with("The growth of the equations between the points: tested, by an estimate."),
        "{words}"
    );
    let points = at_points(1, &[(0, 0, 1, 0, 0)], one());
    let refused = with_options(&points, &start(&points), &options);
    assert!(matches!(refused, Err(Error::Unsupported(_))), "{refused:?}");
    let free = with_options(&points, &start(&points), &CollocationOptions::default()).unwrap();
    let words = free.report.error_growth.to_string();
    assert!(
        words.ends_with("The growth of the equations between the points: not tested."),
        "{words}"
    );
}

#[test]
fn a_source_that_does_not_know_its_zeros_meets_no_target_by_itself() {
    // y1' = 3 d / ((x - 2/5)^2 + d^2) y1 with d = 1e-30, given at points: the solution grows by
    // exp(3 pi), and the points show nothing of it. The report must say that nobody looked, and
    // with a statement of the caller, here one that is not true, that all rests on it.
    // y1' = y1 has no singular point.
    let mut bad = Vec::new();
    let nearer = |nothing_nearer, max_cells| CollocationOptions {
        digits: 16,
        nothing_nearer,
        max_cells,
        ..Default::default()
    };
    let start = |source: &dyn ConnectionSource| {
        let values = vec![vec![Complex::with_val(BITS, 1)]];
        LaneBoundary::supplied(source, point(0), lanes(&[(1, 101)]), values, 30)
    };
    let hidden = at_points(1, &[(0, 0, 0, 0, 3)], ten(-30));
    let open = at_points(1, &[(0, 0, 1, 0, 0)], one());
    for (name, source, end) in [("hidden", &hidden, 0), ("none", &open, 1)] {
        for (statement, cells, word, met) in [
            (None, 16, ClosePoles::NotTested, false),
            (Some(0.2), 16, ClosePoles::Stated, true),
            // Shorter cells until the points are close enough, or no statement.
            (Some(0.004), 64, ClosePoles::Stated, true),
            (Some(0.004), 1, ClosePoles::NotTested, false),
        ] {
            let options = nearer(statement, cells);
            let result = with_options(source, &start(source), &options).unwrap();
            let report = &result.report;
            println!(
                "{name}, {statement:?}: {} cells, {}, {}",
                report.cells, report.target_met, report.close_poles
            );
            let shortfall = (!met).then_some(Shortfall::ClosePoles);
            if (report.close_poles, report.target_met, report.shortfall) != (word, met, shortfall) {
                bad.push(format!("{name}, {statement:?}, {cells} cells: {report:?}"));
            }
            assert_eq!(report.denominator_zeros, None);
            let exact = Float::with_val(BITS, end).exp();
            honest(
                &mut bad,
                &format!("{name}, {statement:?}"),
                Ok(result),
                &[exact],
            );
        }
    }
    // The values found for the first one, 1, belong to the equations without the peak.
    let growth = (Float::with_val(BITS, angle(&two_fifths(), &ten(-30))) * 3u32).exp();
    assert!(growth > 10_000);
    for wrong in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let result = with_options(&open, &start(&open), &nearer(Some(wrong), 16));
        assert!(matches!(result, Err(Error::InvalidInput(_))), "{result:?}");
    }
    // Stored points of a source that knows its zeros carry them.
    let formula = explicit(&[matrix(&[&["1/(x+1)"]])], &lanes(&[(1, 101)]));
    let options = nearer(None, 16);
    let line = Line {
        from: point(0),
        to: point(1),
    };
    let points = plan(&formula, &start(&formula), &point(1), &options);
    let points = points.unwrap().points(0);
    let stored = TabulatedSource::record(&formula, &line, &lanes(&[(1, 101)]), points, 256);
    let stored = stored.unwrap();
    let result = with_options(&stored, &start(&stored), &options).unwrap();
    assert_eq!(result.report.close_poles, ClosePoles::Resolved);
    assert!(result.report.target_met);
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A pair of zeros `place +- i width` and the power of its square in a solution.
type Pair = ((i64, i64), (i64, i64), i32);

/// `y1 = F (1 + c (atan((x - b) / d) + atan(b / d))) + m y2` and `y2 = 1`, where `F` is the product
/// of the powers of `(x - place)^2 + width^2` for some pairs. Next to them `F` is small.
struct Falling {
    pairs: Vec<(Rational, Rational, i32)>,
    /// `b`, `d` and `c`.
    numbers: [Rational; 3],
    m: i64,
}

impl Falling {
    fn new(pairs: &[Pair], numbers: [(i64, i64); 3], m: i64) -> Self {
        let pairs = pairs
            .iter()
            .map(|&(p, w, power)| (Rational::from(p), Rational::from(w), power));
        Self {
            pairs: pairs.collect(),
            numbers: numbers.map(Rational::from),
            m,
        }
    }

    fn source(&self) -> ExplicitSource {
        let [b, d, c] = &self.numbers;
        let square = |p: &Rational, w: &Rational| format!("((x-({p}))^2+({w})^2)");
        let slope = self
            .pairs
            .iter()
            .map(|(p, w, power)| format!("{}*(x-({p}))/{}", 2 * power, square(p, w)));
        let slope = slope.collect::<Vec<_>>().join("+");
        let product = self
            .pairs
            .iter()
            .map(|(p, w, power)| format!("{}^({power})", square(p, w)));
        let product = product.collect::<Vec<_>>().join("*");
        let (m, square) = (self.m, square(b, d));
        let coupling = format!("({c})*({d})*{product}/{square}-{m}*({slope})");
        let rows: [&[&str]; 2] = [&[&slope, &coupling], &["0", "0"]];
        explicit(&[matrix(&rows)], &lanes(&[(1, 101)]))
    }

    fn exact(&self, x: u32) -> [Float; 2] {
        let away = |p: &Rational| long(&(Rational::from(x) - p));
        let [b, d, c] = &self.numbers;
        let factors = self.pairs.iter();
        let product = factors.fold(long(&one()), |product, (p, w, power)| {
            product * (away(p).square() + long(w).square()).pow(*power)
        });
        let angles = (away(b) / long(d)).atan() + (long(b) / long(d)).atan();
        [product * (angles * long(c) + 1u32) + self.m, long(&one())]
    }

    /// Distance of the nearest zero from the way from 0 to 1. All of them lie above or below it.
    fn nearest(&self) -> f64 {
        let widths = self.pairs.iter().map(|(_, width, _)| width.to_f64());
        widths.fold(self.numbers[1].to_f64(), f64::min)
    }

    /// The transport from 1 to 0 if `back`, otherwise from 0 to 1, with exact start values, and
    /// the largest true error over the stated one.
    fn go(
        &self,
        source: &dyn ConnectionSource,
        back: bool,
        options: &CollocationOptions,
    ) -> Result<(CollocationReport, f64)> {
        let (from, to) = if back { (1, 0) } else { (0, 1) };
        let values = self.exact(from).map(|y| Complex::with_val(BITS, (y, 0)));
        let (one_lane, values) = (lanes(&[(1, 101)]), vec![values.to_vec()]);
        let mut start = LaneBoundary::supplied(source, point(from), one_lane, values, 300);
        start.errors = vec![vec![0.0; 2]];
        let plan = plan(source, &start, &point(to), options)?;
        let result = transport(source, &start, &plan, &RunContext::default())?;
        let ratio = ratio(&result, &self.exact(to));
        Ok((result.report, ratio))
    }
}

/// The same equations from a source that states no zeros.
fn without_zeros(source: ExplicitSource) -> SampleSource {
    let line = Line {
        from: point(0),
        to: point(1),
    };
    let pattern = source.on_line(&line, &lanes(&[(1, 101)]));
    let pattern = pattern.unwrap().pattern().clone();
    let sample =
        move |line: &Line, lanes: &LaneSet, x: &Rational, bits: u32, out: &mut SampleValues| {
            source.on_line(line, lanes)?.sample(x, bits, out)
        };
    SampleSource::new("no zeros", pattern, vec![], sample)
}

/// Digits, whether the way goes back from 1 to 0, and the numbers of [`Falling`].
type System = (u32, bool, &'static [Pair], [(i64, i64); 3], i64);

/// A pair of zeros next to which a solution falls to about 1e-22 and rises again behind it.
const BEHIND_A_PAIR: [System; 4] = [
    (
        8,
        true,
        &[
            ((3209, 4096), (43, 125), 1),
            ((2041209, 2560000), (219, 5000), 8),
        ],
        [(2072953, 2560000), (823, 10000), (51, 625000000)],
        3,
    ),
    (
        8,
        true,
        &[
            ((3203, 4096), (69, 200), 1),
            ((2040019, 2560000), (47, 1000), 8),
        ],
        [(2062291, 2560000), (781, 10000), (661, 10000000000)],
        3,
    ),
    (
        8,
        true,
        &[
            ((3239, 4096), (101, 250), 1),
            ((2061239, 2560000), (91, 2000), 8),
        ],
        [(2090167, 2560000), (933, 10000), (129, 1000000000)],
        3,
    ),
    (
        12,
        false,
        &[
            ((937, 4096), (53, 500), 2),
            ((630937, 2560000), (559, 10000), 6),
        ],
        [(624537, 2560000), (109, 2000), (307, 100000000000000000)],
        0,
    ),
];

/// Four pairs next to the way.
const FOUR_PAIRS: [System; 4] = [
    (
        16,
        true,
        &[
            ((473, 2048), (363, 10000), 4),
            ((317257, 1280000), (533, 10000), 7),
            ((8167, 8192), (363, 10000), 2),
            ((3373, 8192), (223, 10000), 2),
        ],
        [(36948997, 160000000), (107, 1000), (293, 100000000000)],
        3,
    ),
    (
        16,
        true,
        &[
            ((951, 4096), (193, 5000), 4),
            ((127323, 512000), (523, 10000), 7),
            ((8167, 8192), (193, 5000), 2),
            ((863, 2048), (29, 1250), 2),
        ],
        [(74286539, 320000000), (101, 1000), (27, 10000000000)],
        3,
    ),
    (
        6,
        true,
        &[
            ((1, 8), (57, 5000), 4),
            ((605, 2048), (57, 5000), 3),
            ((47, 64), (133, 10000), 3),
            ((555, 4096), (77, 5000), 3),
        ],
        [(62267, 500000), (237, 10000), (211, 10000000)],
        0,
    ),
    (
        6,
        true,
        &[
            ((519, 4096), (107, 10000), 4),
            ((2373, 8192), (107, 10000), 3),
            ((6085, 8192), (31, 2500), 3),
            ((583, 4096), (9, 625), 3),
        ],
        [(1616819, 12800000), (131, 5000), (171, 10000000)],
        0,
    ),
];

#[test]
fn errors_that_grow_again_behind_a_resolved_pair_meet_no_target() {
    // The points resolve all zeros, but the solution falls to about 1e-22 and rises again behind
    // it, and the errors of the transport itself with it: with one cell the true error was up to
    // 1100 times the stated one. Expected: no target is met then, with and without a repeat; with
    // more cells the growth is tested, and the stated error covers the truth. The systems are
    // those of an independent audit.
    let mut bad = Vec::new();
    for (case, (digits, back, pairs, numbers, m)) in BEHIND_A_PAIR.into_iter().enumerate() {
        let system = Falling::new(pairs, numbers, m);
        for (max_cells, repeat) in [(1, false), (1, true), (16, false)] {
            let options = CollocationOptions {
                digits,
                max_cells,
                repeat,
                ..Default::default()
            };
            let name = format!("{case}, at most {max_cells} cells, repeat {repeat}");
            let (report, ratio) = match system.go(&system.source(), back, &options) {
                Ok(result) => result,
                Err(error) => {
                    bad.push(format!("{name}: {error}"));
                    continue;
                }
            };
            println!(
                "{name}: {} cells, true error over stated {ratio:.1e}, {:?}, {}",
                report.cells, report.error_growth, report.value_test
            );
            let expected = if max_cells == 1 {
                let shortfall = Some(Shortfall::UntestedGrowth);
                (ErrorGrowth::BeyondBinary64, false, shortfall)
            } else {
                (ErrorGrowth::Tested, true, None)
            };
            let found = (report.error_growth, report.target_met, report.shortfall);
            if found != expected || max_cells > 1 && !(ratio <= 1.0) {
                bad.push(format!("{name}: {found:?}, ratio {ratio:.1e}"));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_stated_distance_does_not_hide_how_the_errors_of_the_transport_grow() {
    // Four resolved false pairs near the way, a source that does not know them, and a statement
    // `nothing_nearer` that is true. The solution falls by many orders of magnitude and rises
    // again. When the growth was not measured, the target counted as met with errors up to 600
    // times the stated ones, and two values missed it. Expected: refused, no target met, or an
    // error that covers the truth and growth that was tested. The systems are those of an
    // independent audit.
    let mut bad = Vec::new();
    for (case, (digits, back, pairs, numbers, m)) in FOUR_PAIRS.into_iter().enumerate() {
        let system = Falling::new(pairs, numbers, m);
        let options = CollocationOptions {
            digits,
            max_cells: 64,
            nothing_nearer: Some(0.999 * system.nearest()),
            ..Default::default()
        };
        match system.go(&without_zeros(system.source()), back, &options) {
            Ok((report, ratio)) => {
                println!(
                    "{case}: {} cells, {} samples, true error over stated {ratio:.1e}, {:?}, met {}",
                    report.cells, report.samples, report.error_growth, report.target_met
                );
                let tested = report.error_growth == ErrorGrowth::Tested;
                if report.target_met && !(tested && ratio <= 1.0) {
                    bad.push(format!("{case}: {ratio:.1e}, {:?}", report.error_growth));
                }
            }
            Err(error) => println!("{case}: {error}"),
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn stored_samples_do_not_hide_how_the_errors_of_the_transport_grow() {
    // The same eight systems from stored samples that carry the zeros of their source, and from
    // stored samples without them and with a true statement. The points resolve every zero, so
    // that `close_poles` is `Resolved` and the target can count as met, but the cells cannot be
    // divided. Expected: refused, no target met, or an error that covers the truth and growth
    // that was tested.
    let mut bad = Vec::new();
    for (case, (digits, back, pairs, numbers, m)) in
        BEHIND_A_PAIR.into_iter().chain(FOUR_PAIRS).enumerate()
    {
        let system = Falling::new(pairs, numbers, m);
        let (from, to) = if back { (1, 0) } else { (0, 1) };
        let line = Line {
            from: point(from),
            to: point(to),
        };
        let nothing_nearer = Some(0.999 * system.nearest());
        for (known, max_points) in [(true, 100), (true, 200), (true, 400), (false, 400)] {
            let options = CollocationOptions {
                digits,
                max_points,
                nothing_nearer: nothing_nearer.filter(|_| !known),
                ..Default::default()
            };
            let name = format!("{case}, zeros known {known}, at most {max_points} points");
            let formula = system.source();
            let one_lane = lanes(&[(1, 101)]);
            let count = max_points + options.check_points;
            // Chebyshev points of the way without its start.
            let points = (0..count).map(|k| {
                let angle = std::f64::consts::PI * f64::from(k as u32) / count as f64;
                Rational::from(((angle.cos() + 1.0) * 5e8) as i64) / 1_000_000_000
            });
            let points = points.collect::<Vec<_>>();
            let stored = if known {
                TabulatedSource::record(&formula, &line, &one_lane, points, 512)
            } else {
                TabulatedSource::record(&without_zeros(formula), &line, &one_lane, points, 512)
            };
            match system.go(&stored.unwrap(), back, &options) {
                Ok((report, ratio)) => {
                    println!(
                        "{name}: {} samples, true error over stated {ratio:.1e}, {:?}, {:?}, met {}",
                        report.samples, report.close_poles, report.error_growth, report.target_met
                    );
                    let tested = report.error_growth == ErrorGrowth::Tested;
                    if report.target_met && !(tested && ratio <= 1.0) {
                        bad.push(format!("{name}: {ratio:.1e}, {:?}", report.error_growth));
                    }
                }
                Err(error) => println!("{name}: {error}"),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_repeat_that_agrees_says_nothing_about_a_stated_error() {
    // Three pairs at which the solution is large, between two pairs at which it is small, from a
    // source that does not know its zeros. The repeat agrees, and the true error can be 200
    // times the stated one. Expected: refused, an error that covers the truth, or a report without
    // tested growth and without a target, with a true statement `nothing_nearer` and without.
    let peaks = Falling::new(
        &[
            ((335, 512), (229, 100_000), 4),
            ((216_511, 320_000), (141, 2000), 7),
            ((2637, 8192), (229, 100_000), -2),
            ((5447, 8192), (21, 12_500), -2),
            ((395, 1024), (31, 25_000), -2),
        ],
        [(5_242_031, 8_000_000), (73, 1250), (127, 10_000_000_000)],
        0,
    );
    let source = without_zeros(peaks.source());
    let mut bad = Vec::new();
    for statement in [Some(0.999 * peaks.nearest()), None] {
        let options = CollocationOptions {
            digits: 6,
            max_cells: 64,
            nothing_nearer: statement,
            repeat: true,
            ..Default::default()
        };
        let name = format!("nothing nearer than {statement:?}");
        match peaks.go(&source, false, &options) {
            Ok((report, ratio)) => {
                println!(
                    "{name}: {} samples, true error over stated {ratio:.1e}, {:?}, {:?}, {}",
                    report.samples, report.close_poles, report.error_growth, report.value_test
                );
                if says_so(&report) && !(ratio <= 1.0) {
                    bad.push(format!("{name}: {ratio:.1e}, {:?}", report.error_growth));
                }
                // Nobody has tested anything without the statement.
                assert!(statement.is_some() || !says_so(&report));
            }
            Err(error) => println!("{name}: {error}"),
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn start_errors_that_are_only_estimated_are_named_in_the_report() {
    // y0' = sum of g_i y_i with g_i = 1 or -1 and constant y_i. Every start value is wrong by its
    // stated error with the sign of g_i, so that all of them add up. For more than 64 functions
    // the default estimates the sum from twelve solutions and can state too little, and no
    // repeat shows that.
    let mut bad = Vec::new();
    let mut largest = 0.0_f64;
    for (dimension, error) in [(64, 1e-8), (200, 1e-8), (200, 0.0)] {
        for (pattern, option) in (0..4).flat_map(|pattern| {
            [StartErrors::Estimated, StartErrors::SumOfModuli].map(|option| (pattern, option))
        }) {
            let sign = |i: i64| if (i * i + pattern * i) % 7 < 4 { 1 } else { -1 };
            let entries = (1..dimension).map(|i| (0, i as u32, sign(i), 0, 0));
            let source = at_points(dimension as usize, &entries.collect::<Vec<_>>(), one());
            let wrong = |i| Float::with_val(BITS, error) * sign(i) + 1u32;
            let first = Float::with_val(BITS, error) + 1u32;
            let values = std::iter::once(first).chain((1..dimension).map(wrong));
            let values = values.map(|y| Complex::with_val(BITS, (y, 0))).collect();
            let one_lane = lanes(&[(1, 101)]);
            let mut start = LaneBoundary::supplied(&source, point(0), one_lane, vec![values], 60);
            start.errors = vec![vec![error; dimension as usize]];
            let options = CollocationOptions {
                start_errors: option,
                nothing_nearer: Some(0.5),
                repeat: true,
                ..Default::default()
            };
            let result = with_options(&source, &start, &options).unwrap();
            let exact = 1 + (1..dimension).map(sign).sum::<i64>();
            let ratio = ratio(&result, &[Float::with_val(BITS, exact)]);
            let report = &result.report;
            let name = format!("{dimension} functions, errors {error:.0e}, {pattern}, {option:?}");
            println!(
                "{name}: true error over stated {ratio:.6}, {:?}, {:?}",
                report.value_test, report.start_errors
            );
            let summed = option == StartErrors::SumOfModuli || dimension == 64;
            let said = report.start_errors == StartErrors::SumOfModuli;
            if said != summed {
                bad.push(format!("{name}: {said}"));
            }
            if summed && error > 0.0 && !(ratio > 0.999 && ratio < 1.0 + 1e-9) {
                bad.push(format!("{name}: {ratio}"));
            }
            if !summed {
                largest = largest.max(ratio);
            }
        }
    }
    assert!(
        largest > 1.0,
        "the estimate is large enough everywhere: {largest}"
    );
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_stated_error_with_tested_growth_covers_start_errors_that_grow() {
    // The constant solution of `errors_grow_although_the_solution_is_constant` with errors of
    // 1e-25 of both start values. They can become (2 G - 1) 1e-25, and a repeat agrees whether
    // the points show this growth or not. Expected: refused, a stated error of this size, or a
    // report without tested growth. The solutions that carry the start errors are as
    // accurate as the points make them, so that the stated error can come out short by a trace,
    // 1.00004 times here.
    let mut bad = Vec::new();
    let mut tested = 0;
    for below in [3, 10, 100] {
        let d = Rational::from((1, below));
        let [plus, minus] = growing(10, &d);
        let growth = (angle(&two_fifths(), &d) * 10u32).exp().to_f64();
        let largest = (2.0 * growth - 1.0) * 1e-25;
        let known = explicit(
            &[matrix(&[&[&plus, &minus], &["0", "0"]])],
            &lanes(&[(1, 101)]),
        );
        let unknown = without_zeros(known.clone());
        let near = Some(0.999 / f64::from(below));
        let sources: [(&str, &dyn ConnectionSource, _); 3] = [
            ("zeros known", &known, None),
            ("distance stated", &unknown, near),
            ("nothing stated", &unknown, None),
        ];
        for ((what, source, nothing_nearer), digits, max_cells) in sources
            .into_iter()
            .flat_map(|source| [(20, 1), (20, 64), (28, 64)].map(|(a, b)| (source, a, b)))
        {
            let values = vec![vec![Complex::with_val(BITS, 1); 2]];
            let one_lane = lanes(&[(1, 101)]);
            let mut start = LaneBoundary::supplied(source, point(0), one_lane, values, 25);
            start.errors = vec![vec![1e-25; 2]];
            let options = CollocationOptions {
                digits,
                max_cells,
                nothing_nearer,
                repeat: true,
                ..Default::default()
            };
            let name = format!("d {d}, {what}, {digits} digits, at most {max_cells} cells");
            match with_options(source, &start, &options) {
                Ok(result) => {
                    let stated = result.boundary.errors[0][0].to_f64();
                    let report = result.report;
                    println!(
                        "{name}: {largest:.2e}, over the stated error {:.9}, {:?}, {}",
                        largest / stated,
                        report.error_growth,
                        report.value_test
                    );
                    tested += usize::from(says_so(&report));
                    if says_so(&report) && !(stated * 1.001 >= largest) {
                        bad.push(format!("{name}: stated {stated:.2e} for {largest:.2e}"));
                    }
                }
                Err(error) => println!("{name}: {error}"),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    assert!(tested >= 6, "{tested} results with tested growth");
}

/// Start value, its error, and the pairs of zeros of a [`Falling`] without a coupling.
type Hollows = (f64, f64, &'static [Pair]);

/// The solution and its error fall next to every pair, by up to 1e-55, and rise again behind it.
const FALL_AND_RISE: [Hollows; 6] = [
    (1e-30, 1e-45, &[((999, 1994), (1, 100), 12)]),
    (0.0, 1e-30, &[((999, 1994), (1, 200), 12)]),
    (1.0, 1e-15, &[((999, 1994), (1, 200), 8)]),
    (
        0.0,
        1e-30,
        &[
            ((3639, 20000), (15479, 1000000), 11),
            ((431, 1000), (1849, 200000), 10),
            ((66973, 100000), (5063, 500000), 9),
            ((17501, 20000), (6129, 500000), 11),
        ],
    ),
    (
        0.0,
        1e-30,
        &[
            ((1731, 25000), (1691, 250000), 9),
            ((23369, 100000), (121, 20000), 8),
            ((8861, 25000), (121, 20000), 9),
            ((5021, 10000), (121, 20000), 8),
            ((30893, 50000), (5609, 1000000), 9),
            ((41663, 50000), (6201, 1000000), 9),
            ((95203, 100000), (121, 20000), 9),
        ],
    ),
    (1.0, 1e-15, &[((1, 2), (1, 5), 2)]),
];

#[test]
fn start_errors_that_fall_and_rise_again_are_stated_right_or_not_called_tested() {
    // Next to a known zero the error of a start value can fall by more than binary64 numbers
    // show and rise again. A transport that has seen the fall only in part states an error that
    // is wrong by any factor, too small or too large, and a repeat agrees. Expected: such an
    // error is not called tested, with and without known zeros.
    let mut bad = Vec::new();
    let mut tested = 0;
    for (number, (value, error, pairs)) in FALL_AND_RISE.into_iter().enumerate() {
        let system = Falling::new(pairs, [(0, 1), (1, 1), (0, 1)], 0);
        let ([from, _], [to, _]) = (system.exact(0), system.exact(1));
        let expected = (to / from * error).to_f64();
        let known = system.source();
        let unknown = without_zeros(known.clone());
        let near = Some(0.999 * system.nearest());
        let sources: [(&str, &dyn ConnectionSource, _); 2] = [
            ("zeros known", &known, None),
            ("distance stated", &unknown, near),
        ];
        for ((what, source, nothing_nearer), max_cells) in sources
            .into_iter()
            .flat_map(|source| [1, 8, 64].map(|cells| (source, cells)))
        {
            let values = [value, 1.0].map(|y| Complex::with_val(BITS, (y, 0)));
            let one_lane = lanes(&[(1, 101)]);
            let mut start =
                LaneBoundary::supplied(source, point(0), one_lane, vec![values.to_vec()], 300);
            start.errors = vec![vec![error, 0.0]];
            let options = CollocationOptions {
                digits: 20,
                max_cells,
                nothing_nearer,
                repeat: true,
                ..Default::default()
            };
            let name = format!("{number}, {what}, at most {max_cells} cells");
            match with_options(source, &start, &options) {
                Ok(result) => {
                    let ratio = expected / result.boundary.errors[0][0].to_f64();
                    let report = result.report;
                    println!(
                        "{name}: true error over stated {ratio:.4e}, {:?}, {:?}, {}, {} cells",
                        report.error_growth, report.value_test, report.target_met, report.cells
                    );
                    tested += usize::from(says_so(&report));
                    let claimed = says_so(&report) || report.target_met;
                    // The errors that the transport adds itself may make the sum larger.
                    let small = report.defect[0] < 0.1 * report.inherited[0];
                    if claimed && !(ratio < 1.001 && (ratio > 0.5 || !small)) {
                        bad.push(format!("{name}: {ratio:.2e}"));
                    }
                }
                Err(error) => println!("{name}: {error}"),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    assert!(tested >= 6, "{tested} results with tested growth");
}

/// `y' = a/2 (1 1; 1 1) y` with `a = 2 p (x - c) / ((x - c)^2 + w^2)`: next to the pair of zeros the
/// sum of both functions falls by `(w / c)^2p` and rises again, and their difference is constant.
struct Mixture {
    zero: (Rational, Rational),
    power: i32,
}

impl Mixture {
    fn new((place, width, power): Pair) -> Self {
        Self {
            zero: (Rational::from(place), Rational::from(width)),
            power,
        }
    }

    fn source(&self) -> ExplicitSource {
        let ((c, w), p) = (&self.zero, self.power);
        let half = format!("{p}*(x-({c}))/((x-({c}))^2+({w})^2)");
        explicit(
            &[matrix(&[&[&half, &half], &[&half, &half]])],
            &lanes(&[(1, 101)]),
        )
    }

    /// The factor on the sum from 0 to 1.
    fn growth(&self) -> Float {
        let (c, w) = &self.zero;
        let square = |x: u32| long(&(Rational::from(x) - c)).square() + long(w).square();
        (square(1) / square(0)).pow(self.power)
    }
}

#[test]
fn an_error_that_falls_below_another_one_in_a_mixture_is_not_called_tested() {
    // The error of the sum falls below the rounding of that of the difference, and both functions
    // contain both, so that none of them is small. What rises again is rounding. Every cell is
    // right by itself, and a repeat agrees. The pairs are place, width and power; the second group
    // is one of the first with small start errors, where the errors of the transport itself count.
    let constant = [
        ((499, 997), (1, 20), 2),
        ((499, 997), (1, 8), 6),
        ((499, 997), (1, 20), 6),
        ((499, 997), (1, 50), 6),
        ((499, 997), (1, 50), 8),
        ((499, 997), (1, 100), 12),
    ];
    let both = [
        ((999, 1994), (1, 100), 12),
        ((999, 1994), (1, 200), 12),
        ((999, 1994), (1, 200), 8),
        ((1, 2), (1, 100), 6),
        ((2, 5), (1, 100), 5),
        ((1, 2), (1, 20), 8),
    ];
    let systems = constant.map(|pair| (pair, [1, -1], 1e-12));
    let systems = systems
        .into_iter()
        .chain(both.map(|pair| (pair, [0, 1], 1e-30)));
    let (mut bad, mut claims) = (Vec::new(), 0);
    for (pair, values, error) in systems {
        let system = Mixture::new(pair);
        let growth = system.growth();
        // The true changes of both functions for an error of the first one.
        let changes =
            [1, -1].map(|sign| Float::with_val(BITS, &growth + sign).to_f64().abs() / 2.0 * error);
        let (sum, difference) = (values[0] + values[1], values[0] - values[1]);
        let exact = [1, -1].map(|sign| (growth.clone() * sum + sign * difference) / 2u32);
        let known = system.source();
        let unknown = without_zeros(known.clone());
        let near = Some(0.999 * system.zero.1.to_f64());
        let sources: [(&str, &dyn ConnectionSource, _); 2] = [
            ("zeros known", &known, None),
            ("distance stated", &unknown, near),
        ];
        for (what, source, nothing_nearer) in sources {
            let values = values.map(|y| Complex::with_val(BITS, (y, 0)));
            let one_lane = lanes(&[(1, 101)]);
            let mut start =
                LaneBoundary::supplied(source, point(0), one_lane, vec![values.to_vec()], 300);
            start.errors = vec![vec![error, 0.0]];
            let options = CollocationOptions {
                digits: 20,
                max_cells: 64,
                nothing_nearer,
                repeat: true,
                ..Default::default()
            };
            let result = match with_options(source, &start, &options) {
                Ok(result) => result,
                Err(Error::Accuracy(why) | Error::Unsupported(why)) => {
                    println!("{pair:?}, {what}: refused: {why}");
                    continue;
                }
                Err(error) => panic!("{pair:?}, {what}: {error}"),
            };
            let report = &result.report;
            let claimed = says_so(report) || report.target_met;
            claims += usize::from(claimed);
            for c in 0..2 {
                let stated = result.boundary.errors[0][c];
                let off = Float::with_val(BITS, result.boundary.values[0][c].real() - &exact[c]);
                let off = off.to_f64().abs();
                // Next to the errors of the transport itself that of the start does not count.
                let own =
                    report.defect[c] + report.last_coefficients[c] > 0.01 * report.inherited[c];
                let right =
                    off + changes[c] <= 1.01 * stated && (own || stated <= 1.1 * changes[c]);
                println!(
                    "{pair:?}, {what}: true change {:.3e}, value off by {off:.1e}, stated {stated:.3e}, {}, {} cells",
                    changes[c],
                    report.error_growth == ErrorGrowth::Tested,
                    report.cells
                );
                if claimed && !right {
                    bad.push(format!("{pair:?}, {what}: function {c}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    assert!(claims >= 6, "{claims} claims");
}

#[test]
fn a_stated_distance_does_not_hide_how_start_errors_grow() {
    // The constant solution of `errors_grow_although_the_solution_is_constant` from a source that
    // does not know its zeros, with a true statement `nothing_nearer`. Expected: the target is
    // met only with an error of at least that of one wrong start value.
    let mut bad = Vec::new();
    for below in [10, 30, 100] {
        for c in [1, 3, 10] {
            let d = Rational::from((1, below));
            let [plus, minus] = growing(c, &d);
            let one_lane = lanes(&[(1, 101)]);
            let source = explicit(&[matrix(&[&[&plus, &minus], &["0", "0"]])], &one_lane);
            let source = without_zeros(source);
            let values = vec![vec![Complex::with_val(BITS, 1); 2]];
            let start = LaneBoundary::supplied(&source, point(0), one_lane, values, 40);
            let options = CollocationOptions {
                digits: 16,
                max_cells: 64,
                nothing_nearer: Some(0.999 / f64::from(below)),
                ..Default::default()
            };
            let name = format!("d {d}, c {c}");
            match with_options(&source, &start, &options) {
                Ok(result) => {
                    let growth = (angle(&two_fifths(), &d) * c).exp().to_f64();
                    let stated = result.boundary.errors[0][0].to_f64();
                    let report = result.report;
                    println!(
                        "{name}: stated {stated:.1e} for {:.1e}, {:?}, met {}, {} samples",
                        growth * 1e-40,
                        report.error_growth,
                        report.target_met,
                        report.samples
                    );
                    if report.target_met && !(stated >= growth * 1e-40) {
                        bad.push(format!("{name}: stated {stated:.1e}, growth {growth:.1e}"));
                    }
                }
                Err(error) => println!("{name}: {error}"),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// `y = P z` with `z_k' = a_k z_k`, where `a_k` is the sum of `2 p (x - c) / ((x - c)^2 + w^2)` over
/// pairs of zeros: every mode falls or grows next to a pair by itself, and every function contains
/// all of them.
struct Mixed {
    pairs: Vec<(Rational, Rational)>,
    /// By mode and pair.
    powers: Vec<Vec<i32>>,
    modes: Vec<Vec<Rational>>,
    inverse: Vec<Vec<Rational>>,
    start: Vec<Rational>,
    errors: Vec<f64>,
}

impl Mixed {
    /// Two functions, their sum and their difference, of which only the sum changes; an error of
    /// 1e-30 of the first function.
    fn sum(place: (i64, i64), width: (i64, i64), power: i32) -> Self {
        let half = Rational::from((1, 2));
        let row = |second: i32| vec![Rational::from(1), Rational::from(second)];
        let halves = |second: i32| vec![half.clone(), Rational::from(&half * second)];
        Self {
            pairs: vec![(Rational::from(place), Rational::from(width))],
            powers: vec![vec![power], vec![0]],
            modes: vec![row(1), row(-1)],
            inverse: vec![halves(1), halves(-1)],
            start: vec![Rational::new(), one()],
            errors: vec![1e-30, 0.0],
        }
    }

    /// One function with one pair of the power 12, the start value 1e-30 and its error 1e-45, next
    /// to a constant one that it does not reach. The error is a product because its last bit
    /// decided what was stated when that was made of rounding.
    fn alone(below: i32) -> Self {
        let unit = vec![vec![one(), Rational::new()], vec![Rational::new(), one()]];
        Self {
            pairs: vec![(Rational::from((999, 1994)), Rational::from((1, below)))],
            powers: vec![vec![12], vec![0]],
            modes: unit.clone(),
            inverse: unit,
            start: vec![ten(-30), one()],
            errors: vec![1e-30 * 1e-15, 0.0],
        }
    }

    /// Three to six functions and one to four pairs from pseudo-random numbers, with powers up to
    /// `most` and the widths `1/wide.0` to `1/wide.1`; the errors are 1e-18 to 1e-12 or 0.
    fn random(seed: u64, most: i64, wide: (i64, i64)) -> Self {
        let mut state = seed.wrapping_mul(1_000_003);
        let mut to = |low: i64, high: i64| {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            low + ((z ^ (z >> 31)) % (high - low + 1) as u64) as i64
        };
        let (n, count, kind) = (to(3, 6) as usize, to(1, 4), to(0, 2));
        let places =
            (0..count).map(|_| Rational::from((to(80, 920), 1000)) + Rational::from((1, 7919)));
        let mut places = places.collect::<Vec<_>>();
        places.sort();
        let widths = (0..count).map(|_| Rational::from((1, to(wide.0, wide.1))));
        let pairs = places.into_iter().zip(widths.collect::<Vec<_>>());
        let pairs = pairs.collect::<Vec<_>>();
        // The first mode is constant.
        let mut powers = vec![vec![0; pairs.len()]; n];
        for power in powers[1..].iter_mut().flatten() {
            let size = to(0, most) as i32;
            *power = if to(0, 3) == 0 { -size / 2 } else { size };
        }
        let (modes, inverse) = loop {
            let mut row = || {
                (0..n)
                    .map(|_| Rational::from((to(-4, 4), to(1, 3))))
                    .collect()
            };
            let modes = (0..n).map(|_| row()).collect::<Vec<Vec<_>>>();
            if let Some(inverse) = inverted(&modes) {
                break (modes, inverse);
            }
        };
        let start = match kind {
            0 => (0..n).map(|_| Rational::from((to(-9, 9), 7))).collect(),
            1 => modes.iter().map(|row| row[0].clone()).collect(),
            _ => {
                let first = to(0, n as i64 - 1) as usize;
                (0..n)
                    .map(|i| Rational::from(u8::from(i == first)))
                    .collect()
            }
        };
        let errors = (0..n).map(|_| match to(0, 4) {
            0 => 0.0,
            _ => 1e-12 * 10_f64.powi(-to(0, 6) as i32),
        });
        let errors = errors.collect();
        Self {
            pairs,
            powers,
            modes,
            inverse,
            start,
            errors,
        }
    }

    fn source(&self) -> ExplicitSource {
        let n = self.start.len();
        let mode = |powers: &Vec<i32>| {
            let terms = powers.iter().zip(&self.pairs).filter(|(p, _)| **p != 0);
            let terms =
                terms.map(|(p, (c, w))| format!("+2*({p})*(x-({c}))/((x-({c}))^2+({w})^2)"));
            format!("0{}", terms.collect::<String>())
        };
        let modes = self.powers.iter().map(mode).collect::<Vec<_>>();
        let entry = |i: usize, j: usize| {
            let terms = modes.iter().enumerate().map(|(k, mode)| {
                let factor = Rational::from(&self.modes[i][k] * &self.inverse[k][j]);
                format!("+({factor})*({mode})")
            });
            format!("0{}", terms.collect::<String>())
        };
        let rows = (0..n).map(|i| (0..n).map(|j| entry(i, j)).collect());
        explicit(&[rows.collect()], &lanes(&[(1, 101)]))
    }

    /// The values at 1, and how much the errors of the start values can change them.
    fn exact(&self) -> (Vec<Rational>, Vec<f64>) {
        let n = self.start.len();
        let size = |x: Rational, w: &Rational| x.square() + Rational::from(w * w);
        let growth = self.powers.iter().map(|powers| {
            let terms = powers.iter().zip(&self.pairs).map(|(p, (c, w))| {
                Rational::from(size(Rational::from(1 - c), w) / size(c.clone(), w)).pow(*p)
            });
            terms.fold(one(), |product, term: Rational| product * term)
        });
        let growth = growth.collect::<Vec<_>>();
        let through = |i: usize, j: usize| {
            let terms = growth.iter().enumerate().map(|(k, growth)| {
                Rational::from(&self.modes[i][k] * &self.inverse[k][j]) * growth
            });
            terms.fold(Rational::new(), |sum, term| sum + term)
        };
        let value = |i: usize| {
            let terms = self
                .start
                .iter()
                .enumerate()
                .map(|(j, y)| through(i, j) * y);
            terms.fold(Rational::new(), |sum, term| sum + term)
        };
        let change = |i: usize| {
            let terms = self.errors.iter().enumerate();
            terms
                .map(|(j, e)| long(&through(i, j)).abs().to_f64() * e)
                .sum()
        };
        ((0..n).map(value).collect(), (0..n).map(change).collect())
    }
}

/// The inverse of a square matrix.
fn inverted(matrix: &[Vec<Rational>]) -> Option<Vec<Vec<Rational>>> {
    let n = matrix.len();
    let unit = |i: usize| (0..n).map(move |j| Rational::from(u8::from(i == j)));
    let rows = matrix.iter().enumerate();
    let rows = rows.map(|(i, row)| row.iter().cloned().chain(unit(i)).collect::<Vec<_>>());
    let mut rows = rows.collect::<Vec<_>>();
    for i in 0..n {
        let pivot = (i..n).find(|&k| rows[k][i] != 0)?;
        rows.swap(i, pivot);
        let factor = rows[i][i].clone();
        rows[i].iter_mut().for_each(|x| *x /= &factor);
        let line = rows[i].clone();
        for (k, row) in rows.iter_mut().enumerate().filter(|(k, _)| *k != i) {
            let factor = row[i].clone();
            debug_assert!(k != i);
            for (x, y) in row.iter_mut().zip(&line) {
                *x -= Rational::from(&factor * y);
            }
        }
    }
    Some(rows.into_iter().map(|row| row[n..].to_vec()).collect())
}

/// The largest and the smallest true error over the stated one, where the true one is the change
/// that the errors of the start can make, and the largest error of a value over the stated one.
fn known_case(name: &str, system: &Mixed) -> Option<(CollocationReport, [f64; 3])> {
    let source = system.source();
    let (exact, changes) = system.exact();
    let start = system.start.iter().map(|y| Complex::with_val(BITS, (y, 0)));
    let one_lane = lanes(&[(1, 101)]);
    let mut start = LaneBoundary::supplied(&source, point(0), one_lane, vec![start.collect()], 300);
    start.errors = vec![system.errors.clone()];
    let options = CollocationOptions {
        digits: 20,
        max_cells: 64,
        repeat: true,
        start_errors: StartErrors::SumOfModuli,
        ..Default::default()
    };
    let result = match with_options(&source, &start, &options) {
        Ok(result) => result,
        Err(error) => {
            println!("{name}: {error}");
            return None;
        }
    };
    let mut ratios = [0.0_f64, f64::INFINITY, 0.0];
    for (c, stated) in result.boundary.errors[0].iter().enumerate() {
        let off = Float::with_val(BITS, result.boundary.values[0][c].real() - long(&exact[c]));
        ratios[2] = ratios[2].max(off.to_f64().abs() / stated);
        // The errors of the start do not reach every function.
        if changes[c] > 0.0 {
            ratios[0] = ratios[0].max(changes[c] / stated);
            ratios[1] = ratios[1].min(changes[c] / stated);
        }
    }
    let report = result.report;
    println!(
        "{name}: true error over stated {:.3e} to {:.3e}, value off by {:.1e} of it, {:?}, target {}",
        ratios[1], ratios[0], ratios[2], report.error_growth, report.target_met
    );
    Some((report, ratios))
}

#[test]
fn known_to_be_wrong_stated_errors_that_are_too_large_by_many_orders() {
    // THIS TEST DESCRIBES A FAULT THAT IS LEFT. The growth counts as tested, a repeat agrees, and
    // the stated error is 1e4 to 2e7 times what the errors of the start can change: the estimate
    // of the errors that the transport adds itself is far too large where functions fall and rise
    // next to pairs of zeros. The values are right, and far better than stated. If a case is no
    // longer wrong, take it out here and in `docs/collocation.md`.
    let mut systems = vec![
        ("sum, 1/100".to_string(), Mixed::sum((2, 5), (1, 100), 5)),
        ("sum, 1/20".to_string(), Mixed::sum((1, 2), (1, 20), 8)),
    ];
    for seed in [104, 113, 117] {
        systems.push((format!("random {seed}"), Mixed::random(seed, 7, (8, 70))));
    }
    let mut other = Vec::new();
    for (name, system) in &systems {
        let known = known_case(name, system).is_some_and(|(report, [largest, _, off])| {
            says_so(&report) && largest < 0.1 && off < 1e-6
        });
        if !known {
            other.push(name);
        }
    }
    assert!(other.is_empty(), "no longer as known: {other:?}");
}

#[test]
fn stated_errors_that_were_too_large_are_right_with_more_digits() {
    // The stated errors were 270 to 1e42 times what the errors of the start can change, as long as
    // start values that miss the target by themselves kept the transport from a second attempt
    // with longer numbers. Expected: not too small, and too large by a factor of ten at most.
    let systems = [
        ("alone, 1/60", Mixed::alone(60)),
        ("alone, 1/100", Mixed::alone(100)),
        ("random 107", Mixed::random(107, 7, (8, 70))),
        ("random 119", Mixed::random(119, 7, (8, 70))),
    ];
    for (name, system) in &systems {
        let (report, [largest, smallest, off]) = known_case(name, system).unwrap();
        assert!(says_so(&report), "{name}");
        assert!(largest < 1.1 && smallest > 0.1 && off < 1e-6, "{name}");
    }
    // Still 1e35 times too large, but the report says that it cannot be used.
    let (report, [_, _, off]) = known_case("random 31", &Mixed::random(31, 12, (20, 200))).unwrap();
    assert_eq!(report.error_growth, ErrorGrowth::BeyondBinary64);
    assert!(!report.target_met && off < 1e-6);
}

#[test]
fn known_to_be_wrong_before_stated_errors_that_were_too_small() {
    // Before the end of a cell had to be ten times its own rounding, the growth counted as tested
    // in these systems, a repeat agreed, and the true error was 1e12, 3e11, 13 and 19 times the
    // stated one. Expected: an error that is not too small, or a growth that does not count as
    // tested. That no other system is wrong like this is NOT known.
    let mut small = Vec::new();
    for below in [60, 100] {
        let (report, [largest, ..]) = known_case("alone", &Mixed::alone(below)).unwrap();
        if says_so(&report) && !(largest < 1.1) {
            small.push(format!("alone, 1/{below}: {largest:.2e}"));
        }
    }
    for number in [3, 4] {
        let (value, error, pairs) = FALL_AND_RISE[number];
        let system = Falling::new(pairs, [(0, 1), (1, 1), (0, 1)], 0);
        let ([from, _], [to, _]) = (system.exact(0), system.exact(1));
        let expected = (to / from * error).to_f64();
        let source = system.source();
        let values = [value, 1.0].map(|y| Complex::with_val(BITS, (y, 0)));
        let one_lane = lanes(&[(1, 101)]);
        let mut start =
            LaneBoundary::supplied(&source, point(0), one_lane, vec![values.to_vec()], 300);
        start.errors = vec![vec![error, 0.0]];
        let options = CollocationOptions {
            digits: 20,
            max_cells: 64,
            repeat: true,
            ..Default::default()
        };
        let result = with_options(&source, &start, &options).unwrap();
        let ratio = expected / result.boundary.errors[0][0];
        println!("{number}: {ratio:.4e}, {:?}", result.report.error_growth);
        if says_so(&result.report) && !(ratio < 1.1) {
            small.push(format!("{number}: {ratio:.2e}"));
        }
    }
    assert!(small.is_empty(), "{small:#?}");
}
