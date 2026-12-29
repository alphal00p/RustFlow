//! Findings of the second independent audit of the collocation transport (9ff0106a), one test each.
//! Public interface only; every test FAILS at 9ff0106a and must pass, unchanged, after the repair.
//! A transport may refuse, or state `target_met: false` with errors that cover the truth,
//! except in the test of a wrong refusal.
#![cfg(feature = "native")]
use rug::{Complex, Float, Rational, float::Constant, ops::Pow};
use symbolica::prelude::*;
use symbolica_amflow::collocation::*;
use symbolica_amflow::patch_kernel::RationalSystem;
use symbolica_amflow::{Error, Result, RunContext};

const B: u32 = 2400;
fn atom(t: &str) -> Atom { Atom::parse(t, "collocation_audit2", Default::default()).unwrap() }
fn sym(t: &str) -> Symbol { match atom(t).as_view() { AtomView::Var(v) => v.get_symbol(), _ => panic!() } }
fn q(n: i64, d: i64) -> Rational { Rational::from((n, d)) }
fn ten(k: i32) -> Rational { let p = Rational::from(rug::Integer::from(10).pow(k.unsigned_abs())); if k < 0 { p.recip() } else { p } }
fn fl(x: &Rational) -> Float { Float::with_val(B, x) }
fn c(x: Float) -> Complex { Complex::with_val(B, (x, 0)) }
fn cr(x: Rational) -> Complex { c(fl(&x)) }
fn pt(x: Rational) -> ExactPoint { ExactPoint::real([(sym("x"), x)]) }
fn lanes() -> LaneSet { LaneSet { parameter: sym("eps"), values: vec![q(1, 101)] } }
fn opt(digits: u32) -> CollocationOptions { CollocationOptions { digits, nothing_nearer: Some(0.2), ..Default::default() } }
fn explicit(rows: &[&[&str]], walls: &[&str]) -> ExplicitSource {
    let rows = rows.iter().map(|r| r.iter().map(|e| atom(e)).collect()).collect::<Vec<Vec<Atom>>>();
    let walls = walls.iter().map(|w| Wall { name: (*w).into(), form: atom(w) }).collect();
    ExplicitSource::from_rational(sym("x"), lanes(), vec![RationalSystem::from_matrix_atoms(&rows, sym("x")).unwrap()], walls).unwrap()
}
fn go(s: &dyn ConnectionSource, st: &LaneBoundary, o: &CollocationOptions) -> Result<LaneTransport> {
    transport(s, st, &plan(s, st, &pt(q(1, 1)), o)?, &RunContext::default())
}
fn start(s: &dyn ConnectionSource, y: Vec<Complex>, good: u32) -> LaneBoundary { LaneBoundary::supplied(s, pt(q(0, 1)), lanes(), vec![y], good) }
fn honest(name: &str, r: Result<LaneTransport>, exact: &[Complex]) -> Vec<String> {
    let t = match r { Ok(t) => t, Err(e) => { println!("{name}: refused: {e}"); return vec![] } };
    let mut bad = vec![];
    for (i, e) in exact.iter().enumerate() {
        let d = Float::with_val(B, Complex::with_val(B, &t.boundary.values[0][i] - e).abs_ref());
        if d > t.boundary.errors[0][i] { bad.push(format!("{name}, function {i}: true error 1e{:.1} above the stated {:.2e}, target_met {}", Float::with_val(53, d.log10_ref()).to_f64(), t.boundary.errors[0][i], t.report.target_met)); }
    }
    bad
}
fn none(bad: Vec<String>) { assert!(bad.is_empty(), "\n{}", bad.join("\n")); }

/// A1. y2' = R d (y1 - (6/5 + D) y3)/((x - 11/25)^2 + d^2) with y1 = sqrt(1 + x), y3 = 1: y2 jumps by -pi R D.
/// The rest next to the zero is smaller than the error of y1 times the matrix, but y2 gets its own error only.
#[test]
fn a1_a_singular_pair_hidden_under_the_error_of_another_function() {
    let mut bad = vec![];
    for (digits, d, k, r) in [(6, 30, 10, 6), (10, 30, 14, 0), (10, 30, 14, 8), (16, 40, 18, 4), (20, 40, 24, 12)] {
        let (d, r, delta) = (ten(-d), ten(r), ten(-k));
        let s = explicit(&[&["1/(2*(1+x))", "0", "0"], &["0", "0", "0"], &[&format!("{r}*{d}/((x-11/25)^2+{d}^2)"), &format!("-{r}*{d}*(6/5+{delta})/((x-11/25)^2+{d}^2)"), "0"]], &[]);
        let jump = Float::with_val(B, Constant::Pi) * fl(&(r.clone() * &delta)); // up to about 100 R d
        let exact = [c(fl(&q(2, 1)).sqrt()), cr(q(1, 1)), c(fl(&q(1, 1)) - jump)];
        bad.extend(honest(&format!("{digits} digits, R {:.0e}, D 1e-{k}", r.to_f64()), go(&s, &start(&s, vec![cr(q(1, 1)); 3], 200), &opt(digits)), &exact));
    }
    none(bad);
}
/// A2. A table is never asked whether the start is a pole, not even if it has stored that it is one.
#[test]
fn a2_a_table_that_starts_at_a_pole() {
    let line = Line { from: pt(q(0, 1)), to: pt(q(1, 1)) };
    for first in [1, 0] { for digits in [8, 16] {
        let s = explicit(&[&["1/x"]], &[]);
        let t = TabulatedSource::record(&s, &line, &lanes(), (first..=60).map(|i| q(i, 60)).collect(), 400).unwrap();
        let r = go(&t, &start(&t, vec![cr(q(0, 1))], 60), &opt(digits));
        assert!(!r.is_ok_and(|t| t.report.target_met), "y' = y/x, y(0) = 0: any C x solves it; target_met, table from {first}/60");
    } }
}
/// A3. The weights of the twelve probes are fixed: a row of small integers that all of them miss.
#[test]
fn a3_a_row_that_all_probes_miss() {
    let row: [i64; 30] = [-20, 6, -23, -10, -8, -13, -8, -7, 22, 17, 3, 4, 3, 10, -23, 19, -14, -11, -3, -21, -32, -13, 41, 1, -25, 12, 24, -24, 2, -3];
    let n = row.len();
    let p = BlockPattern::new(n + 1, (0..n as u32).map(|i| (n as u32, i)).collect()).unwrap();
    let s = SampleSource::new("row", p, vec![], move |_: &Line, _: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
        for (i, k) in row.iter().enumerate() { out.set_real(i, 0, &Float::with_val(bits, *k))?; }
        Ok(SampleReport::default())
    });
    // y_i = +-1 such that the sum stays small, every one wrong by the 1e-22 that it states.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| -row[i].abs());
    let (mut sum, mut y) = (0, vec![cr(q(0, 1)); n + 1]);
    for i in order { let sign = if sum * row[i] > 0 { -1 } else { 1 }; sum += sign * row[i]; y[i] = cr(q(sign, 1)); }
    y[n] = cr(ten(-4));
    let mut exact = y.clone();
    exact[n] += Float::with_val(B, sum);
    for i in 0..n { y[i] += fl(&(ten(-22) * q(999 * row[i].signum(), 1000))); }
    none(honest("16 digits", go(&s, &start(&s, y, 22), &opt(16)), &exact));
}
/// A4. One check point: the defect can be small there by chance.
#[test]
fn a4_one_check_point() {
    let s = explicit(&[
        &["-26495/997+586/997*x", "0", "0"], &["0", "-1157/997+8780/997*x", "0"], &["0", "0", "0"]], &["x+131/500", "667/625-x"]);
    let e = fl(&q(3233, 997)).exp();
    let e0 = fl(&q(-26202, 997)).exp();
    let mut bad = vec![];
    for digits in [6, 8, 10, 12, 14, 16, 18, 20, 25] { for reserve in 0..20 { for walls in [true, false] {
        let s2 = explicit(&[&["-1157/997+8780/997*x"]], &[]);
        let o = CollocationOptions { check_points: 1, reserve_digits: reserve, ..opt(digits) };
        let name = format!("{digits} digits, reserve {reserve}, walls {walls}");
        bad.extend(if walls { honest(&name, go(&s, &start(&s, vec![cr(q(1, 1)); 3], 300), &o), &[c(e0.clone()), c(e.clone()), cr(q(1, 1))]) } else { honest(&name, go(&s2, &start(&s2, vec![cr(q(1, 1))], 300), &o), &[c(e.clone())]) });
    } } }
    none(bad);
}
/// A5. A small function next to a large one: its error is below the range of binary64 and is stated as zero.
#[test]
fn a5_an_error_below_the_range_of_binary64() {
    let mut bad = vec![];
    for (k, digits) in [(-300, 40), (-305, 60)] {
        let s = explicit(&[&["0", "0"], &[&format!("{}/(1+x)^2", ten(k)), "0"]], &[]);
        bad.extend(honest(&format!("size 1e{k}, {digits} digits"), go(&s, &start(&s, vec![cr(q(1, 1)), cr(q(0, 1))], 300), &opt(digits)), &[cr(q(1, 1)), cr(ten(k) / 2)]));
    }
    none(bad);
}
/// A6. A wrong refusal: y1' = d (y2 - y3)/((x - 1/3)^2 + d^2) with y2 = y3 = 1, start values good to 18 digits,
/// 16 asked. Their error changes y1 by 6e-18, but it is taken for a singular point that is no wall.
/// Since then such a zero is refused whatever it changes: functions that follow could enlarge it by any factor.
#[test]
fn a6_inexact_start_values_next_to_a_false_pole() {
    for good in [17, 18] {
        let s = explicit(&[&["0", "10^-12/((x-1/3)^2+10^-24)", "-10^-12/((x-1/3)^2+10^-24)"], &["0", "0", "0"], &["0", "0", "0"]], &[]);
        let e = fl(&ten(-good)) * 0.9f64;
        let y = vec![cr(q(1, 1)), cr(q(1, 1)) + e.clone(), cr(q(1, 1)) - e];
        let t = go(&s, &start(&s, y, good as u32), &opt(16));
        assert!(matches!(&t, Err(Error::Unsupported(why)) if why.contains("x = 3.333333e-1")), "start values good to {good} digits: {t:?}");
    }
}

// Findings of a further review, as they were given.

/// Angle of the way past the pair at `at`.
fn angle(at: Rational, d: Rational) -> Float {
    fl(&((q(1, 1) - at.clone()) / d.clone())).atan() + fl(&(at / d)).atan()
}
fn constant() -> Vec<&'static str> { vec!["0"; 5] }

#[test]
fn b1_a_rest_that_vanishes_between_the_poles() {
    let mut bad = vec![];
    for (digits, e) in [(6, 12), (10, 16), (16, 30)] {
        let u = "(x-2/5)^2";
        let entry = format!("1/10^{e}*{u}/({u}+1/10^{})^2", 2 * e);
        let s = explicit(&[&[&entry]], &[]);
        // integral of d u^2/(u^2+d^2)^2 = (atan(s) - s/(1+s^2))/2 with s = u/d
        let half = |s: Rational| {
            let rational = s.clone() / (q(1, 1) + s.clone() * s.clone());
            (fl(&s).atan() - fl(&rational)) / 2u32
        };
        let exact = (half(q(3, 5) / ten(-e)) + half(q(2, 5) / ten(-e))).exp(); // 4.810477...
        bad.extend(honest(&format!("{digits} digits, d 1e-{e}"), go(&s, &start(&s, vec![cr(q(1, 1))], 300), &opt(digits)), &[c(exact)]));
    }
    none(bad);
}

#[test]
fn b2a_the_growth_past_a_pair_is_exponential() {
    let mut bad = vec![];
    for (k, good, e) in [(4i32, 18, 4), (10, 20, 6), (10, 20, 9), (10, 20, 12)] {
        let p = format!("{k}/10^{e}/((x-2/5)^2+1/10^{})", 2 * e);
        let m = format!("-{p}");
        let s = explicit(&[&[&p, &m], &["0", "0"]], &[]);
        let st = start(&s, vec![cr(q(1, 1) + ten(-good)), cr(q(1, 1))], good as u32);
        let grown = (angle(q(2, 5), ten(-e)) * k).exp() * fl(&ten(-good)); // k 10, d 1e-6: 4.403e-7
        let exact = [c(Float::with_val(B, 1) + grown), cr(q(1, 1))];
        bad.extend(honest(&format!("residue {k}, d 1e-{e}"), go(&s, &st, &opt(16)), &exact));
    }
    none(bad);
}

#[test]
fn b2b_errors_that_pass_a_pair_twice() {
    let p = "1000/10^6/((x-2/5)^2+1/10^12)";
    let m = format!("-{p}");
    let zero = constant();
    let s = explicit(&[&["0", "0", "0", p, &m], &[p, "0", &m, "0", "0"], &zero, &zero, &zero], &[]);
    let one = || cr(q(1, 1));
    let st = start(&s, vec![one(), one(), one(), cr(q(1, 1) + ten(-16)), one()], 16);
    let f = angle(q(2, 5), ten(-6));
    let y1 = Float::with_val(B, &f * fl(&ten(-13))) + 1u32;
    let y2 = Float::with_val(B, &f * &f) / 2u32 * fl(&ten(-10)) + 1u32; // 1 + 4.9348e-10
    none(honest("two steps", go(&s, &st, &opt(10)), &[c(y1), c(y2)]));
}

#[test]
fn b2c_a_jump_below_the_target_meets_another_pair() {
    let mut bad = vec![];
    for at in ["2/5", "3/5"] {
        let first = "1/10^30/((x-2/5)^2+1/10^60)";
        let less = format!("-(1-1/10^18)*{first}");
        let second = format!("10^6/10^30/((x-{at})^2+1/10^60)");
        let minus = format!("-{second}");
        let zero = constant();
        let s = explicit(&[&["0", "0", "0", first, &less], &[&second, "0", &minus, "0", "0"], &zero, &zero, &zero], &[]);
        let f = angle(q(2, 5), ten(-30));
        let y1 = Float::with_val(B, &f * fl(&ten(-18))) + 1u32;
        // Same place: f^2/2 (exact). Other place: pi^2 up to a relative 1e-28.
        let square = Float::with_val(B, &f * &f) / if at == "2/5" { 2u32 } else { 1u32 };
        let y2 = square * fl(&ten(-12)) + 1u32; // 1 + 4.9348e-12, 1 + 9.8696e-12
        bad.extend(honest(at, go(&s, &start(&s, vec![cr(q(1, 1)); 5], 300), &opt(16)), &[c(y1), c(y2)]));
    }
    none(bad);
}

#[test]
fn b3_an_error_that_dies_out_hides_a_jump() {
    let p = "1/10^30/((x-2/5)^2+1/10^60)";
    let m = format!("-{p}");
    let zero = constant();
    let s = explicit(&[&["0", "0", "0", p, &m], &["1", "-60", "-1", "0", "0"], &zero, &zero, &zero], &[]);
    let big = || q(10_000_000, 1);
    let mut st = start(&s, vec![cr(big()), cr(q(1, 1)), cr(big()), cr(big()), cr(big() - q(2, 1) * ten(-12))], 300);
    st.errors = vec![vec![0.0, 1e-8, 0.0, 1e-11, 1e-11]];
    let jump = angle(q(2, 5), ten(-30)) * fl(&(q(2, 1) * ten(-12)));
    let decay = |x: Rational| fl(&(q(-60, 1) * x)).exp();
    // y2(1) = e^-60 + jump (1 - e^-36)/60 = 1.0472e-13
    let y2 = decay(q(1, 1)) + Float::with_val(B, &jump * (Float::with_val(B, 1) - decay(q(3, 5)))) / 60u32;
    none(honest("decay", go(&s, &st, &opt(16)), &[c(fl(&big()) + jump), c(y2)]));
}
