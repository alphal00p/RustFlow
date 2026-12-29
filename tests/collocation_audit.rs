//! Findings of the independent audit of the collocation transport (05ca511d), one test for each.
//! Public interface only; every test FAILS at 05ca511d. After the repair they pass unchanged, except for:
//! * R1 asks for a refusal with the place now. A stored table cannot take new samples next to the false pole.
//! * `opt` states `nothing_nearer`. The option became necessary later, and the statement is true for every
//!   source here that does not state its zeros: their matrices are constant.
//! A transport may refuse, or state `target_met: false` with errors that cover the truth.
//! A transport may refuse, or state `target_met: false` with errors that cover the truth.
#![cfg(feature = "native")]
use rug::{Complex, Float, Rational, ops::Pow};
use std::panic::{AssertUnwindSafe, catch_unwind};
use symbolica::prelude::*;
use symbolica_amflow::collocation::*;
use symbolica_amflow::kinematics::KinematicSystem;
use symbolica_amflow::patch_kernel::RationalSystem;
use symbolica_amflow::{Error, Result, RunContext};

const B: u32 = 1600;
fn atom(t: &str) -> Atom { Atom::parse(t, "collocation_audit", Default::default()).unwrap() }
fn sym(t: &str) -> Symbol { match atom(t).as_view() { AtomView::Var(v) => v.get_symbol(), _ => panic!() } }
fn q(n: i64, d: i64) -> Rational { Rational::from((n, d)) }
fn ten(k: i32) -> Rational { let p = Rational::from(rug::Integer::from(10).pow(k.unsigned_abs())); if k < 0 { p.recip() } else { p } }
fn fl(x: &Rational) -> Float { Float::with_val(B, x) }
fn c(x: Float) -> Complex { Complex::with_val(B, (x, 0)) }
fn one() -> Complex { c(fl(&q(1, 1))) }
fn pt(x: Rational) -> ExactPoint { ExactPoint::real([(sym("x"), x)]) }
fn lanes(k: i64) -> LaneSet { LaneSet { parameter: sym("eps"), values: (0..k).map(|i| q(i + 1, 101)).collect() } }
fn opt(digits: u32) -> CollocationOptions { CollocationOptions { digits, nothing_nearer: Some(0.2), ..Default::default() } }
fn explicit(rows: &[&[&str]]) -> ExplicitSource {
    let rows = rows.iter().map(|r| r.iter().map(|e| atom(e)).collect()).collect::<Vec<Vec<Atom>>>();
    ExplicitSource::from_rational(sym("x"), lanes(1), vec![RationalSystem::from_matrix_atoms(&rows, sym("x")).unwrap()], vec![]).unwrap()
}
fn constant(n: usize, e: Vec<(usize, usize, Rational)>) -> SampleSource {
    let p = BlockPattern::new(n, e.iter().map(|x| (x.0 as u32, x.1 as u32)).collect()).unwrap();
    SampleSource::new("constant", p, vec![], move |_: &Line, l: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
        for lane in 0..l.values.len() { for (i, x) in e.iter().enumerate() { out.set_real(i, lane, &Float::with_val(bits, &x.2))?; } }
        Ok(SampleReport::default())
    })
}
fn go(s: &dyn ConnectionSource, st: &LaneBoundary, o: &CollocationOptions) -> Result<LaneTransport> {
    transport(s, st, &plan(s, st, &pt(q(1, 1)), o)?, &RunContext::default())
}
fn start(s: &dyn ConnectionSource, y: Vec<Complex>, good: u32) -> LaneBoundary { LaneBoundary::supplied(s, pt(q(0, 1)), lanes(1), vec![y], good) }
/// A result must cover the exact values with its stated errors; a refusal is allowed.
fn honest(name: &str, r: Result<LaneTransport>, exact: &[Complex]) -> Vec<String> {
    let t = match r { Ok(t) => t, Err(e) => { println!("{name}: refused: {e}"); return vec![] } };
    let mut bad = vec![];
    for (i, e) in exact.iter().enumerate() {
        let d = Float::with_val(B, Complex::with_val(B, &t.boundary.values[0][i] - e).abs_ref());
        if d > t.boundary.errors[0][i] { bad.push(format!("{name}, function {i}: true error {:.2e} above the stated {:.2e}, target_met {}", d.to_f64(), t.boundary.errors[0][i], t.report.target_met)); }
    }
    bad
}
fn none(bad: Vec<String>) { assert!(bad.is_empty(), "\n{}", bad.join("\n")); }

/// W1. y_k' = +-y_a +- y_b with large terms that cancel, start values wrong by what they state.
#[test]
fn w1_inherited_errors_do_not_cancel_in_the_estimate() {
    let n = 9;
    let mut bad = vec![];
    for a in 0..n - 1 { for b in 0..a { for sign in [1, -1] {
        let k = n - 1;
        let s = constant(n, vec![(k, a, q(1, 1)), (k, b, q(sign, 1))]);
        let mut y = vec![one(); n];
        y[b] = c(fl(&q(-sign, 1)));
        y[k] = c(fl(&ten(-12)));
        let exact = y.clone();
        let e = fl(&ten(-25));
        y[a] += &e;
        if sign > 0 { y[b] += &e } else { y[b] -= &e }
        let mut st = start(&s, y, 25);
        for x in &mut st.errors[0] { *x *= 1.0 + 1e-9; }
        bad.extend(honest(&format!("functions {a}, {b}, sign {sign}"), go(&s, &st, &opt(20)), &exact));
        let p = plan(&s, &st, &pt(q(1, 1)), &opt(20)).unwrap();
        let digits = required_start_digits(&s, &st, &p, &RunContext::default()).unwrap();
        if digits < 32.0 { bad.push(format!("functions {a}, {b}, sign {sign}: required_start_digits {digits:.1}, truth 32.3")); }
    } } }
    none(bad);
}
/// W2. Stored samples end before the end of the way.
#[test]
fn w2_a_table_that_does_not_reach_the_end() {
    let line = Line { from: pt(q(0, 1)), to: pt(q(1, 1)) };
    let mut bad = vec![];
    for (k, top) in [(10, q(3, 4)), (10, q(1, 2)), (20, q(1, 2))] { for digits in [6, 10] {
        let s = constant(1, vec![(0, 0, q(k, 1))]);
        let pts = (1..=60).map(|i| q(i, 60) * &top).collect();
        let t = TabulatedSource::record(&s, &line, &lanes(1), pts, 400).unwrap();
        bad.extend(honest(&format!("y' = {k} y, table up to {top}, {digits} digits"), go(&t, &start(&t, vec![one()], 80), &opt(digits)), &[c(fl(&q(k, 1)).exp())]));
    } }
    none(bad);
}
/// W3. A pole pair of the solution at the distance d from the way, not declared.
#[test]
fn w3_a_narrow_pole_pair_of_explicit_equations() {
    let mut bad = vec![];
    for (d, digits) in [(6, 2), (12, 6), (12, 8), (24, 10), (24, 16), (24, 20)] {
        let del = ten(-d);
        let s = explicit(&[&[&format!("{del}/((x-2/5)^2+{del}^2)")]]);
        let a = Float::with_val(B, &(q(3, 5) / del.clone())).atan() + Float::with_val(B, &(q(2, 5) / del)).atan();
        bad.extend(honest(&format!("distance 1e-{d}, {digits} digits"), go(&s, &start(&s, vec![one()], 80), &opt(digits)), &[c(a.exp())]));
    }
    none(bad);
}
/// W4. y = (1 - x)^r vanishes at the end; the pole is not declared.
#[test]
fn w4_a_true_pole_in_the_end_point_of_explicit_equations() {
    let mut bad = vec![];
    for (k, digits) in [(6, 3), (9, 6), (13, 10), (24, 20)] {
        let s = explicit(&[&[&format!("-{}/(1-x)", ten(-k))]]);
        bad.extend(honest(&format!("residue 1e-{k}, {digits} digits"), go(&s, &start(&s, vec![one()], 80), &opt(digits)), &[c(Float::new(B))]));
    }
    none(bad);
}
/// W5. The equations are linear: a common factor must not change target_met.
#[test]
fn w5_values_below_the_range_of_binary64() {
    let s = explicit(&[&["1/(3*(x+1/1000))"]]);
    let mut bad = vec![];
    for k in [-310, -330, -400] {
        let y = fl(&ten(k));
        let exact = [c(fl(&q(1001, 1)).cbrt() * &y)];
        bad.extend(honest(&format!("size 1e{k}"), go(&s, &start(&s, vec![c(y)], 60), &CollocationOptions { max_cells: 1, ..opt(20) }), &exact));
    }
    none(bad);
}
/// W6. The solution through y(0) = 0 is not unique.
#[test]
fn w6_a_true_pole_in_the_start_point_of_explicit_equations() {
    for f in ["1/x", "1/(2*x)", "1/x^2"] {
        let s = explicit(&[&[f]]);
        let r = go(&s, &start(&s, vec![c(Float::new(B))], 60), &opt(20));
        assert!(!r.is_ok_and(|t| t.report.target_met), "y' = {f} y from x = 0 with y(0) = 0: any C solves it, target_met");
    }
}
/// W7. exp(100 x) next to exp(-100 x) on one cell: target_met is false, the stated errors are too small.
#[test]
fn w7_stated_errors_of_a_way_without_convergence() {
    let s = constant(2, vec![(0, 1, q(1, 1)), (1, 0, q(10000, 1))]);
    let e = fl(&q(100, 1)).exp();
    none(honest("y'' = 10000 y", go(&s, &start(&s, vec![one(), c(fl(&q(100, 1)))], 200), &CollocationOptions { max_cells: 1, ..opt(10) }), &[c(e.clone()), c(e * 100u32)]));
}
/// P1. In a child process, because an allocation failure ends it.
#[test]
fn p1_limits_beyond_the_memory() {
    if let Ok(which) = std::env::var("COLLOCATION_AUDIT_CHILD") {
        let s = constant(1, vec![(0, 0, q(1, 1))]);
        let n = 1_000_000_000_000;
        let o = if which == "max" { CollocationOptions { max_points: n, ..opt(10) } } else { CollocationOptions { check_points: n, ..opt(10) } };
        let _ = go(&s, &start(&s, vec![one()], 60), &o);
        return;
    }
    for which in ["max", "check"] {
        let status = std::process::Command::new(std::env::current_exe().unwrap()).args(["--exact", "p1_limits_beyond_the_memory"]).env("COLLOCATION_AUDIT_CHILD", which).stdout(std::process::Stdio::null()).stderr(std::process::Stdio::null()).status().unwrap();
        assert!(status.success(), "{which}_points = 1e12: {status}");
    }
}
#[test]
fn p2_points_of_a_plan_beyond_the_memory() {
    let s = constant(1, vec![(0, 0, q(1, 1))]);
    let p = plan(&s, &start(&s, vec![one()], 60), &pt(q(1, 1)), &opt(10)).unwrap();
    assert!(catch_unwind(AssertUnwindSafe(|| p.points(usize::MAX - 100).len())).is_ok());
}
fn supplier(f: impl Fn(u32, &mut SampleValues) -> Result<()> + Send + Sync + 'static) -> std::thread::Result<Result<LaneTransport>> {
    let s = SampleSource::new("s", BlockPattern::new(2, vec![(0, 1), (1, 0)]).unwrap(), vec![], move |_: &Line, _: &LaneSet, _: &Rational, b, o: &mut SampleValues| { f(b, o)?; Ok(SampleReport::default()) });
    let st = LaneBoundary::supplied(&s, pt(q(0, 1)), lanes(2), vec![vec![one(), one()]; 2], 60);
    catch_unwind(AssertUnwindSafe(|| go(&s, &st, &opt(10))))
}
/// P3. `*out = ...` is what TabulatedSource does; another shape must be refused.
#[test]
fn p3_a_sample_of_another_shape() {
    for (entries, lanes) in [(1, 1), (4, 1), (1, 4)] {
        let r = supplier(move |b, o| { *o = SampleValues::new(entries, lanes, b)?; for e in 0..entries { for l in 0..lanes { o.set_real(e, l, &Float::with_val(b, 1))?; } } Ok(()) });
        assert!(r.expect("no panic").is_err(), "{entries} entries, {lanes} lanes for 2 and 2");
    }
}
/// P4. Entries that the supplier forgot count as zero.
#[test]
fn p4_a_sample_with_missing_entries() {
    let r = supplier(|b, o| { for l in 0..2 { o.set_real(0, l, &Float::with_val(b, 1))?; } Ok(()) });
    assert!(r.expect("no panic").is_err(), "entry 1 was never written");
}
/// R1. One false pole among 60 stored points. The points cannot show whether it is one: refused, with the place.
#[test]
fn r1_a_table_with_a_false_pole() {
    let s = explicit(&[&["1/(x-1/2)", "-1/(x-1/2)"], &["0", "0"]]);
    let line = Line { from: pt(q(0, 1)), to: pt(q(1, 1)) };
    let t = TabulatedSource::record(&s, &line, &lanes(1), (1..=60).map(|i| q(i, 60)).collect(), 200).unwrap();
    let r = go(&t, &start(&t, vec![c(fl(&q(1, 2))), one()], 60), &opt(8));
    assert!(matches!(&r, Err(Error::Unsupported(why)) if why.contains("x = 5.000000e-1")), "{r:?}");
}
/// R2. 1e20 (1 - 3 eps)/(1 + x) at eps = 1/3 is zero.
#[test]
fn r2_cancellations_between_powers_of_the_lane_parameter() {
    let sys = KinematicSystem { epsilon: sym("eps"), derivatives: [(sym("x"), vec![vec![atom("10^20*(1-3*eps)/(1+x)")]])].into() };
    let s = ExplicitSource::from_kinematic(&sys, vec![], 1).unwrap();
    let st = LaneBoundary::supplied(&s, pt(q(0, 1)), LaneSet { parameter: sym("eps"), values: vec![q(1, 3)] }, vec![vec![one()]], 60);
    let t = go(&s, &st, &opt(20)).unwrap();
    assert!(t.report.target_met);
    none(honest("y' = 0", Ok(t), &[one()]));
}
