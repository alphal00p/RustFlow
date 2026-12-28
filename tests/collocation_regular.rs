//! Zeros of denominators that the points of a cell do not resolve: poles of the matrix at
//! which all solutions are regular, and others that look like them. The exact solutions are
//! known in closed form. A transport may refuse, or state errors that cover the truth; where
//! the solutions are regular it has to meet its target. And errors of the start values that grow
//! between the points.
#![cfg(feature = "native")]
use rug::{Complex, Float, Rational, float::Constant, ops::Pow};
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
    let lanes = lanes(&[(1, 101)]);
    let source = explicit(&[matrix(rows)], &lanes);
    let values = start.iter().map(|y| Complex::with_val(BITS, (y, 0)));
    let start = LaneBoundary::supplied(&source, point(0), lanes, vec![values.collect()], good);
    let options = CollocationOptions {
        digits,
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
    // functions, of which none vanishes there. Expected: met for every distance d, with an
    // exact start and one of 24 digits.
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
            let grown = Rational::from(value(one()) / value(Rational::new())).pow(power);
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
                met(&mut bad, &name, result, &exact);
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn two_false_poles_next_to_each_other_lose_nothing() {
    // y1 = q1 q2 y1(0), y2' = y1 with q1, q2 = (x - r)^2 + d^2, both zeros between the same
    // two points. Expected: met.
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
        met(
            &mut bad,
            &format!("d 1e{d}, apart 1e{apart}"),
            result,
            &exact,
        );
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
    // y1 = q(x) / q(0) with a zero of q at 2/5 + eps and the distance 10^-9 from the way, y2
    // the same with a constant mixture. In every lane the zeros of the others are regular
    // points. Expected: met, and the same values as with every lane by itself.
    let values = [(1, 101), (1, 7), (-1, 5), (2, 5)];
    let set = lanes(&values);
    let system = |eps: &Rational| {
        let u = format!("(x-({}))", Rational::from(eps + two_fifths()));
        let own = format!("2*{u}/({u}^2+1/10^18)");
        let mixed = format!("3*({own})");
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
        let value = |x: Rational| (x - &zero).pow(2) + ten(-18);
        let y1 = long(&(value(one()) / value(Rational::new())));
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
    // k = 1, 2 is met, on both sides of the zero, and k = 1/2 is refused, or its errors cover
    // the change of the sign that the points do not see.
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
    // functions, all of them coupled at the zero of q = (x - 2/5)^2 + d^2. And y1 = q1 ... q8 with
    // zeros between about 1/4 and 1/1000 of the points' distances from the way. Expected: met.
    let mut bad = Vec::new();
    for n in [12, 27_i64] {
        for d in [-3, -9, -30] {
            let s = (0..n)
                .map(|i| (i * 7 + 3) % 5 - 2 + i64::from(i == 0))
                .collect::<Vec<_>>();
            let mut t = (0..n).map(|i| (i * 11 + 1) % 7 - 3).collect::<Vec<_>>();
            // The last function has s = +-1 or takes the sum to 1 by an own factor.
            let unit = (0..n as usize).rev().find(|&i| s[i].abs() == 1).unwrap();
            let sum = s.iter().zip(&t).map(|(a, b)| a * b).sum::<i64>() - s[unit] * t[unit];
            t[unit] = s[unit] * (1 - sum);
            let over = format!("2*(x-2/5)/((x-2/5)^2+1/10^{})", -2 * d);
            let rows = s
                .iter()
                .map(|a| t.iter().map(|b| format!("({})*{over}", a * b)).collect());
            let rows = rows.collect::<Vec<Vec<String>>>();
            let rows = rows
                .iter()
                .map(|row| row.iter().map(String::as_str).collect::<Vec<_>>());
            let rows = rows.collect::<Vec<_>>();
            let rows = rows.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let value = |x: Rational| (x - two_fifths()).pow(2) + ten(2 * d);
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
            println!("{n} functions, d 1e{d}: {seconds:.2} s, {samples} samples");
            met(&mut bad, &format!("{n} functions, d 1e{d}"), result, &exact);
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
        let clock = std::time::Instant::now();
        let result = run(&[&[&entry]], &[one()], 300, 16);
        let report = result
            .as_ref()
            .map(|result| (result.report.cells, result.report.samples));
        let seconds = clock.elapsed().as_secs_f64();
        println!("eight zeros, d 1/{below}: {seconds:.2} s, {report:?}");
        met(
            &mut bad,
            &format!("eight zeros, d 1/{below}"),
            result,
            &[exact],
        );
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
