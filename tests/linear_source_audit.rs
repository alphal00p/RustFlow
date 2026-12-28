//! Independent audit of `linear_source` through its public interface only.
//! The truth comes from an exact elimination over the rationals in this file.
#![cfg(feature = "native")]
use rug::{Complex, Float, Rational, ops::Pow};
use symbolica_amflow::RunContext;
use symbolica_amflow::collocation::{
    CollocationOptions, ConnectionSource, ExactPoint, LaneBoundary, LaneSet, Line, SampleReport,
    SampleValues, plan, transport,
};
use symbolica_amflow::linear_source::*;
use std::collections::BTreeMap;
use std::sync::Arc;
use symbolica::domains::rational::Q;
use symbolica::poly::PolyVariable;
use symbolica::prelude::{Symbol, symbol};

/// Terms: factor and exponents of x, y, eps.
type P = Vec<(Rational, [u16; 3])>;

fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}
fn two(e: i32) -> Rational {
    if e >= 0 { Rational::from(1) << e as u32 } else { Rational::from(1) >> (-e) as u32 }
}
fn c(v: impl Into<Rational>) -> P {
    vec![(v.into(), [0; 3])]
}
/// a + b x
fn lin(a: impl Into<Rational>, b: impl Into<Rational>) -> P {
    vec![(a.into(), [0; 3]), (b.into(), [1, 0, 0])]
}
fn mul(a: &P, b: &P) -> P {
    let mut m = BTreeMap::<[u16; 3], Rational>::new();
    for (f, p) in a {
        for (g, r) in b {
            *m.entry(std::array::from_fn(|i| p[i] + r[i])).or_default() += Rational::from(f * g);
        }
    }
    m.into_iter().filter(|t| t.1 != 0).map(|(p, f)| (f, p)).collect()
}
fn sum(a: &P, b: &P) -> P {
    let mut m = BTreeMap::<[u16; 3], Rational>::new();
    for (f, p) in a.iter().chain(b) {
        *m.entry(*p).or_default() += f;
    }
    m.into_iter().filter(|t| t.1 != 0).map(|(p, f)| (f, p)).collect()
}
fn eval(p: &P, at: &[Rational; 3]) -> Rational {
    let mut s = Rational::new();
    for (f, e) in p {
        let mut t = f.clone();
        for v in 0..3 {
            t *= Rational::from((&at[v]).pow(u32::from(e[v])));
        }
        s += t;
    }
    s
}

#[derive(Clone, Default)]
struct Sys {
    rows: Vec<Vec<(u32, P)>>,
    unknowns: u32,
    order: Vec<u32>,
    free: Vec<u32>,
    den: Vec<P>,
    der: Vec<Vec<(u32, u32, P)>>,
    /// Set by [`Sys::exact`] where the functions have one more relation.
    special: std::cell::Cell<bool>,
    /// The pivots of the last [`Sys::exact`].
    pivots: std::cell::RefCell<Vec<bool>>,
}

fn syms() -> [Symbol; 3] {
    [symbol!("ls_audit::x"), symbol!("ls_audit::y"), symbol!("ls_audit::eps")]
}

impl Sys {
    fn new(unknowns: u32, free: Vec<u32>) -> Self {
        Self {
            unknowns,
            order: (0..unknowns).collect(),
            der: vec![vec![]; free.len()],
            free,
            den: vec![c(1), c(1)],
            rows: vec![],
            special: Default::default(),
            pivots: Default::default(),
        }
    }
    fn build(&self) -> LinearSystem {
        let s = syms();
        let vars: Arc<Vec<PolyVariable>> = Arc::new(s.into_iter().map(PolyVariable::Symbol).collect());
        let mut coefficients = vec![];
        let mut add = |p: &P| {
            let mut out = SystemPolynomial::new(&Q, None, vars.clone());
            for (f, e) in p {
                out.append_monomial(f.clone().into(), e);
            }
            coefficients.push(out);
            coefficients.len() as u32 - 1
        };
        let rows = self.rows.iter().map(|r| r.iter().map(|(u, p)| (*u, add(p))).collect()).collect();
        let denominators = self.den.iter().map(&mut add).collect();
        let mut der = vec![];
        for r in &self.der {
            der.push(
                r.iter()
                    .map(|(v, u, p)| DerivativeTerm { variable: *v, unknown: *u, numerator: add(p) })
                    .collect(),
            );
        }
        LinearSystem {
            variables: vec![s[0], s[1]],
            parameter: s[2],
            coefficients,
            rows,
            order: self.order.clone(),
            free: self.free.clone(),
            derivatives: DerivativeRows { denominators, rows: der },
            walls: vec![],
        }
    }
    fn record(&self) -> symbolica_amflow::Result<SystemSource> {
        SystemSource::record(&self.build(), &RecordOptions::default())
    }
    /// Own exact reduction at a point: words in terms of `basis`; `None` if a
    /// word does not reduce to it.
    fn exact(&self, basis: &[u32], at: &[Rational; 3], words: &[BTreeMap<u32, Rational>]) -> Vec<Option<Vec<Rational>>> {
        let n = self.unknowns as usize;
        // Position: basis lowest, then other free, then the rest by the order.
        let mut pos = vec![usize::MAX; n];
        let mut next = 0;
        for &u in basis.iter().chain(&self.free).chain(&self.order) {
            if pos[u as usize] == usize::MAX {
                pos[u as usize] = next;
                next += 1;
            }
        }
        let mut piv: Vec<Option<Vec<(usize, Rational)>>> = vec![None; n];
        let red = |piv: &Vec<Option<Vec<(usize, Rational)>>>, mut r: BTreeMap<usize, Rational>, full: bool| {
            let mut left = vec![];
            while let Some((p, v)) = r.pop_last() {
                if v == 0 {
                    continue;
                }
                match &piv[p] {
                    Some(row) => {
                        for (k, w) in row {
                            *r.entry(*k).or_default() -= Rational::from(w * &v);
                        }
                    }
                    None => {
                        left.push((p, v));
                        if !full {
                            left.extend(r.into_iter().rev().filter(|t| t.1 != 0));
                            return left;
                        }
                    }
                }
            }
            left
        };
        for row in &self.rows {
            let mut m = BTreeMap::new();
            for (u, p) in row {
                *m.entry(pos[*u as usize]).or_default() += eval(p, at);
            }
            let mut left = red(&piv, m, false);
            if left.is_empty() {
                continue;
            }
            let (p, v) = left.remove(0);
            for e in &mut left {
                e.1 /= &v;
            }
            if p < basis.len() {
                // The functions depend on each other here: the matrix is not unique.
                self.special.set(true);
            }
            piv[p] = Some(left);
        }
        *self.pivots.borrow_mut() = piv.iter().map(Option::is_some).collect();
        words
            .iter()
            .map(|w| {
                let mut m = BTreeMap::new();
                for (u, f) in w {
                    *m.entry(pos[*u as usize]).or_default() += f;
                }
                let mut out = vec![Rational::new(); basis.len()];
                for (p, v) in red(&piv, m, true) {
                    *out.get_mut(p)? = v;
                }
                Some(out)
            })
            .collect()
    }
    /// The matrix for `functions`; at a special point or lane, where it is not
    /// unique, its limit from generic values next to it (to about 2000 bits).
    fn matrix(&self, functions: &[u32], way: &Way, x: &Rational, lane: &Rational) -> Option<Vec<Vec<Rational>>> {
        self.special.set(false);
        let here = self.matrix_at(functions, way, x, lane);
        if here.is_some() && !self.special.get() {
            return here;
        }
        SPECIAL.with(|n| n.set(n.get() + 1));
        // Off the line too: all of it may be special.
        let mut near = way.clone();
        near[0][1] += two(-2502) / 7;
        near[1][1] += two(-2503) / 5;
        self.special.set(false);
        let limit = self.matrix_at(functions, &near, &(x + two(-2500)), &(lane + two(-2501) / 3));
        assert!(!self.special.get(), "the reference is not unique");
        limit
    }
    /// The matrix for `functions` at `from + x (to - from)`.
    fn matrix_at(&self, functions: &[u32], way: &Way, x: &Rational, lane: &Rational) -> Option<Vec<Vec<Rational>>> {
        let step: [Rational; 2] = std::array::from_fn(|v| Rational::from(&way[1][v] - &way[0][v]));
        let [a, b] = std::array::from_fn(|v| Rational::from(&step[v] * x) + &way[0][v]);
        let at = [a, b, lane.clone()];
        let den: Vec<Rational> = self.den.iter().map(|d| eval(d, &at)).collect();
        if den.iter().any(|d| *d == 0) {
            return None;
        }
        let words: Vec<_> = functions
            .iter()
            .map(|f| {
                let i = self.free.iter().position(|u| u == f).unwrap();
                let mut w = BTreeMap::new();
                for (v, u, p) in &self.der[i] {
                    let v = *v as usize;
                    *w.entry(*u).or_insert(Rational::new()) += eval(p, &at) / &den[v] * &step[v];
                }
                w
            })
            .collect();
        self.exact(functions, &at, &words).into_iter().collect()
    }
}

type Way = [[Rational; 2]; 2];
thread_local! { static SPECIAL: std::cell::Cell<u32> = const { std::cell::Cell::new(0) }; }
fn unit_way() -> Way {
    [[q(0, 1), q(1, 1)], [q(1, 1), q(1, 1)]]
}
fn point(p: &[Rational; 2]) -> ExactPoint {
    let s = syms();
    ExactPoint::real([(s[0], p[0].clone()), (s[1], p[1].clone())])
}
fn line(w: &Way) -> Line {
    Line { from: point(&w[0]), to: point(&w[1]) }
}
fn lanes(values: Vec<Rational>) -> LaneSet {
    LaneSet { parameter: syms()[2], values }
}
fn sample(s: &SystemSource, w: &Way, l: &LaneSet, x: &Rational, bits: u32) -> symbolica_amflow::Result<(SampleReport, Vec<Vec<Float>>)> {
    let on = s.on_line(&line(w), l)?;
    let n = on.pattern().entries().len();
    let mut out = SampleValues::new(n, l.values.len(), (bits + 60).min(1024))?;
    let r = on.sample(x, bits, &mut out)?;
    let v = (0..n).map(|e| (0..l.values.len()).map(|k| out.get(e, k).into_real_imag().0).collect()).collect();
    Ok((r, v))
}
/// log2 of the relative error; exact zeros count absolutely.
fn err(v: &Float, exact: &Rational) -> f64 {
    let e = Float::with_val(4000, exact);
    let d = Float::with_val(4000, v - &e);
    if d.is_zero() {
        return -1e9;
    }
    let d = f64::from(d.get_exp().unwrap());
    if e.is_zero() || f64::from(e.get_exp().unwrap()) < -1900.0 { d } else { d - f64::from(e.get_exp().unwrap()) }
}
/// Largest log2(true / stated error) over all entries of the checked lanes.
fn worst(sys: &Sys, s: &SystemSource, w: &Way, l: &LaneSet, x: &Rational, bits: u32, check: &[usize]) -> symbolica_amflow::Result<Option<(f64, u32)>> {
    let (r, v) = sample(s, w, l, x, bits)?;
    if r.pole {
        return Ok(None);
    }
    let mut top = f64::NEG_INFINITY;
    for &k in check {
        let Some(mut m) = sys.matrix(s.functions(), w, x, &l.values[k]) else {
            println!("NO EXACT MATRIX");
            return Ok(None);
        };
        for (&(a, b), v) in s.on_line(&line(w), l).unwrap().pattern().entries().iter().zip(&v) {
            let t = std::mem::take(&mut m[a as usize][b as usize]);
            top = top.max(err(&v[k], &t) + f64::from(bits) - f64::from(r.lost_bits));
        }
        if m.iter().flatten().any(|v| *v != 0) {
            println!("MISSING ENTRY");
            return Ok(Some((f64::INFINITY, r.lost_bits)));
        }
    }
    Ok(Some((top, r.lost_bits)))
}

// ---------------------------------------------------------------- findings

/// `I_0 = y`, `d I_k = I_{k-1} - (1 - d) y`: every `I_k = y`, and `y' = I_K`,
/// so `A = 1`. Every step divides by `d = 8 x - 4`.
fn cascade(k: u32) -> Sys {
    let mut s = Sys::new(k + 2, vec![0]);
    s.rows.push(vec![(1, c(1)), (0, c(-1))]);
    let d = lin(-4, 8);
    for i in 1..=k {
        s.rows.push(vec![(i + 1, d.clone()), (i, c(-1)), (0, lin(5, -8))]);
    }
    s.der[0] = vec![(0, k + 1, c(1))];
    s
}

#[test]
fn losses_of_many_pivots_add_up() {
    let mut bad = 0;
    for k in [1, 5, 10, 20, 40] {
        let sys = cascade(k);
        let s = sys.record().unwrap();
        for e in [4, 7, 10, 14, 18, 19] {
            // Not a binary fraction, or nothing is rounded.
            let x = q(1, 2) + two(-e) / 3;
            let (r, v) = sample(&s, &unit_way(), &lanes(vec![q(1, 10)]), &x, 160).unwrap();
            let t = err(&v[0][0], &q(1, 1));
            println!("cascade K={k} x=1/2+2^-{e}/3: value {:e} lost_bits {} pole {} log2 err {t}", v[0][0].to_f64(), r.lost_bits, r.pole);
            bad += u32::from(!r.pole && t > -160.0 + f64::from(r.lost_bits) + 1.0);
        }
    }
    assert_eq!(bad, 0, "samples whose error is larger than stated");
}

#[test]
fn a_transport_through_a_cascade() {
    let mut bad = 0;
    for k in [10, 20, 40, 80] {
        let sys = cascade(k);
        let s = sys.record().unwrap();
        let l = lanes(vec![q(1, 10)]);
        let y = vec![vec![Complex::with_val(400, 1)]];
        let start = LaneBoundary::supplied(&s, point(&unit_way()[0]), l, y, 40);
        let o = CollocationOptions::default();
        let to = point(&unit_way()[1]);
        let end = plan(&s, &start, &to, &o).and_then(|p| transport(&s, &start, &p, &RunContext::default()));
        match end {
            Err(e) => println!("transport K={k}: refused: {e}"),
            Ok(t) => {
                let e = Float::with_val(400, 1).exp();
                let d = Float::with_val(400, t.boundary.values[0][0].real() - &e).abs().to_f64();
                println!("transport K={k}: true error {d:e} stated {:e} target_met {}", t.boundary.errors[0][0], t.report.target_met);
                bad += u32::from(d > t.boundary.errors[0][0]);
            }
        }
    }
    assert_eq!(bad, 0);
}

/// `y1' = y1 + t y2`: an entry far below the other one of its row.
#[test]
fn a_small_entry_is_not_zero() {
    let mut bad = 0;
    for e in [100, 200, 250, 280, 300, 310, 320, 400, 1000] {
        for sign in [q(1, 1), q(-1, 1), q(1, 3), q(-1, 3)] {
            let mut s = Sys::new(2, vec![0, 1]);
            s.der[0] = vec![(0, 0, c(1)), (0, 1, c(two(-e) * &sign))];
            s.der[1] = vec![(0, 1, c(1))];
            let src = s.record().unwrap();
            for bits in [160, 500] {
                let (r, v) = sample(&src, &unit_way(), &lanes(vec![q(1, 10)]), &q(1, 3), bits).unwrap();
                let t = err(&v[1][0], &(two(-e) * &sign));
                println!("small {sign}*2^-{e} bits {bits}: value {:?} lost {} log2 err {t}", v[1][0].to_f64(), r.lost_bits);
                bad += u32::from(t > f64::from(r.lost_bits) - f64::from(bits) + 1.0);
            }
        }
    }
    assert_eq!(bad, 0);
}

/// The same from a small value of the parameter: `y1' = y1 + eps^6 y2`.
#[test]
fn a_power_of_a_small_parameter_is_not_zero() {
    let mut s = Sys::new(2, vec![0, 1]);
    s.der[0] = vec![(0, 0, c(1)), (0, 1, vec![(q(1, 1), [0, 0, 6])])];
    s.der[1] = vec![(0, 1, c(1))];
    let src = s.record().unwrap();
    let mut bad = 0;
    for d in [6, 10, 16, 20, 30] {
        let eps = Rational::from(1) / Rational::from(Rational::from(10).pow(d));
        let (r, v) = sample(&src, &unit_way(), &lanes(vec![eps.clone()]), &q(1, 3), 160).unwrap();
        let t = err(&v[1][0], &Rational::from(eps.pow(6)));
        println!("eps=1e-{d}: eps^6 entry {:e} lost {} log2 err {t}", v[1][0].to_f64(), r.lost_bits);
        bad += u32::from(t > f64::from(r.lost_bits) - 159.0);
    }
    assert_eq!(bad, 0);
}

#[test]
fn a_small_factor_of_a_word_is_not_zero() {
    let mut s = Sys::new(2, vec![0, 1]);
    s.der[0] = vec![(0, 0, c(1))];
    s.der[1] = vec![(0, 1, c(1))];
    let src = s.record().unwrap();
    let mut bad = 0;
    for e in [100, 300, 340, 380, 450, 700] {
        let w = Word(vec![(0, vec![q(1, 1)]), (1, vec![two(-e)])]);
        let row = src.reduce_words(&point(&unit_way()[0]), &lanes(vec![q(1, 10)]), &[w], 160).unwrap().remove(0).unwrap();
        println!("word 2^-{e}: {:?}", row.values[1][0].to_f64());
        bad += u32::from(err(&row.values[1][0], &two(-e)) > -159.0);
    }
    assert_eq!(bad, 0);
}

/// An entry with a zero at a point where the loss is measured, and another zero.
#[test]
fn a_zero_at_a_measured_point_hides_nothing() {
    let mut s = Sys::new(2, vec![0, 1]);
    let p = mul(&lin(q(-377, 610), 1), &lin(q(-1, 2), 1));
    s.der[0] = vec![(0, 0, c(1)), (0, 1, p.clone())];
    s.der[1] = vec![(0, 1, c(1))];
    let src = s.record().unwrap();
    let mut bad = 0;
    for e in [20, 60, 100, 140, 200] {
        let x = q(1, 2) + two(-e);
        let l = lanes(vec![q(1, 10)]);
        let (t, lost) = worst(&s, &src, &unit_way(), &l, &x, 160, &[0]).unwrap().unwrap();
        println!("zero x=1/2+2^-{e}: lost {lost} log2(true/stated) {t}");
        bad += u32::from(t > 1.0);
    }
    assert_eq!(bad, 0);
}

/// A coefficient that the prime of the record divides.
#[test]
fn a_multiple_of_the_prime_is_not_zero() {
    let mut s = Sys::new(2, vec![0, 1]);
    s.der[0] = vec![(0, 0, c(1)), (0, 1, c((1_i64 << 62) - 57))];
    s.der[1] = vec![(0, 1, c(1))];
    match s.record() {
        Err(e) => println!("prime: refused {e}"),
        Ok(src) => {
            let on = src.on_line(&line(&unit_way()), &lanes(vec![q(1, 10)]));
            println!("prime: on_line {:?}", on.as_ref().map(|o| o.pattern().entries().to_vec()));
            assert!(on.is_err() || on.unwrap().pattern().entries().len() == 3, "the entry is lost");
        }
    }
}

fn related() -> Sys {
    let mut s = Sys::new(3, vec![0, 1, 2]);
    s.rows.push(vec![(2, c(1)), (0, c(-1)), (1, c(-1))]);
    s.der[0] = vec![(0, 0, c(1))];
    s.der[1] = vec![(0, 1, c(1))];
    s.der[2] = vec![(0, 2, c(1))];
    s
}

#[test]
fn start_values_that_are_no_numbers() {
    let src = related().record().unwrap();
    let mut bad = 0;
    for (name, v) in [("nan", f64::NAN), ("inf", f64::INFINITY), ("1e300", 1e300)] {
        let mut y = vec![Complex::with_val(200, 1), Complex::with_val(200, 1), Complex::with_val(200, v)];
        if name == "1e300" {
            for z in &mut y {
                *z *= Float::with_val(200, 10).pow(100);
            }
        }
        let r = src.start(&point(&unit_way()[0]), &lanes(vec![q(1, 10)]), &[y], 32);
        match r {
            Err(e) => println!("start {name}: refused {e}"),
            Ok((b, r)) => {
                println!("start {name}: {r:?} too much {} errors {:?}", r.stated_too_much(), b.errors);
                bad += u32::from(!r.stated_too_much());
            }
        }
    }
    assert_eq!(bad, 0);
}

#[test]
fn a_number_of_bits_near_the_largest() {
    let src = cascade(3).record().unwrap();
    let mut bad = 0;
    for bits in [u32::MAX, u32::MAX - 7] {
        let w = Word(vec![(0, vec![q(1, 3)])]);
        let l = lanes(vec![q(1, 10)]);
        let r = src.reduce_words(&point(&unit_way()[0]), &l, &[w], bits);
        println!("bits {bits}: {:?}", r.as_ref().map(|r| r[0].as_ref().map(|r| (r.values[0][0].prec(), r.values[0][0].to_f64()))));
        bad += u32::from(r.is_ok());
        let on = src.on_line(&line(&unit_way()), &l).unwrap();
        let mut out = SampleValues::new(1, 1, 1000).unwrap();
        let r = on.sample(&q(1, 3), bits, &mut out);
        println!("sample bits {bits}: {r:?}");
        bad += u32::from(r.is_ok());
    }
    assert_eq!(bad, 0);
}

/// `(x - y) I_2 = (x - y) y` on the line `x = y`: a pivot vanishes on the whole
/// line. The record is good; what does the message say?
#[test]
fn a_pivot_that_vanishes_on_the_whole_line() {
    let mut s = Sys::new(2, vec![0]);
    let d: P = vec![(q(1, 1), [1, 0, 0]), (q(-1, 1), [0, 1, 0])];
    s.rows.push(vec![(1, d.clone()), (0, mul(&d, &c(-1)))]);
    s.der[0] = vec![(0, 1, c(1)), (1, 1, c(1))];
    let src = s.record().unwrap();
    let w = [[q(0, 1), q(0, 1)], [q(1, 1), q(1, 1)]];
    let r = src.on_line(&line(&w), &lanes(vec![q(1, 10)])).map(|_| ());
    println!("x=y: {r:?}");
    let e = r.unwrap_err().to_string();
    assert!(!e.contains("does not reproduce"), "a special line is called a bad record: {e}");
}

#[test]
fn a_special_value_of_the_parameter() {
    let mut s = Sys::new(2, vec![0]);
    let e: P = vec![(q(1, 1), [0, 0, 1])];
    s.rows.push(vec![(1, e.clone()), (0, mul(&e, &c(-1)))]);
    s.der[0] = vec![(0, 1, c(1))];
    let src = s.record().unwrap();
    for l in [vec![q(0, 1)], vec![q(0, 1), q(1, 10)], vec![q(1, 10), q(0, 1)]] {
        let r = sample(&src, &unit_way(), &lanes(l.clone()), &q(1, 3), 160);
        println!("lanes {l:?}: {r:?}");
        assert!(r.is_err() || r.unwrap().0.pole);
    }
}

// ---------------------------------------------------------------- refusals

#[test]
fn unusable_input() {
    let good = cascade(3);
    let ok = |name: &str, s: LinearSystem, o: RecordOptions| {
        let r = std::panic::catch_unwind(|| SystemSource::record(&s, &o).map(|s| s.report().clone()));
        println!("{name}: {r:?}");
        assert!(r.is_ok(), "panic: {name}");
        r.unwrap().is_ok()
    };
    let o = RecordOptions::default;
    assert!(!ok("empty", LinearSystem { order: vec![], free: vec![], rows: vec![], coefficients: vec![], derivatives: DerivativeRows::default(), ..good.build() }, o()));
    assert!(!ok("no rows", LinearSystem { rows: vec![], ..good.build() }, o()));
    let mut b = good.build();
    b.rows[1][0].0 = 99;
    assert!(!ok("unknown out of range", b, o()));
    let mut b = good.build();
    b.rows[1][0].1 = 9999;
    assert!(!ok("coefficient out of range", b, o()));
    assert!(!ok("word out of range", good.build(), RecordOptions { words: vec![77], seed: 0 }));
    let mut b = good.build();
    b.derivatives.rows.pop();
    assert!(!ok("no derivative", b, o()));
    let mut s = good.clone();
    s.rows.push(vec![(0, c(1))]);
    assert!(!ok("y = 0", s.build(), o()));
    let mut s = good.clone();
    s.den[0] = vec![];
    assert!(!ok("denominator zero", s.build(), o()));
    let mut b = good.build();
    b.variables[1] = b.variables[0];
    ok("variable twice", b, o());
    let mut s = good.clone();
    s.rows.extend([vec![], vec![(1, vec![])], s.rows[2].clone()]);
    assert!(ok("empty, zero and double rows", s.build(), o()));
}

#[test]
fn unusable_requests() {
    let src = cascade(3).record().unwrap();
    let l = lanes(vec![q(1, 10), q(1, 100)]);
    let p = point(&unit_way()[0]);
    let mut bad = 0;
    let mut show = |name: &str, r: Result<bool, String>| {
        println!("{name}: {r:?}");
        bad += u32::from(r != Ok(true));
    };
    let words = |w: Word| {
        std::panic::catch_unwind(|| src.reduce_words(&p, &l, &[w], 100).is_err() || src.reduce_words(&p, &l, &[], 100).is_err()).map_err(|_| "PANIC".to_string())
    };
    let one = |w: Word| std::panic::catch_unwind(|| src.reduce_words(&p, &l, &[w], 100).unwrap()[0].is_err()).map_err(|_| "PANIC".to_string());
    let _ = &words;
    show("three factors for two lanes", one(Word(vec![(0, vec![q(1, 1); 3])])));
    show("no factor", one(Word(vec![(0, vec![])])));
    show("unknown 55", one(Word(vec![(55, vec![q(1, 1)])])));
    show("unknown not kept", one(Word(vec![(2, vec![q(1, 1)])])).map(|_| true));
    show("empty word", std::panic::catch_unwind(|| src.reduce_words(&p, &l, &[Word(vec![])], 100).unwrap()[0].as_ref().unwrap().values[0][0].is_zero()).map_err(|_| "PANIC".into()));
    show("no lanes", std::panic::catch_unwind(|| src.on_line(&line(&unit_way()), &lanes(vec![])).is_err()).map_err(|_| "PANIC".into()));
    show("no words", std::panic::catch_unwind(|| src.reduce_words(&p, &l, &[], 100).unwrap().is_empty()).map_err(|_| "PANIC".into()));
    show("point without y", std::panic::catch_unwind(|| src.reduce_words(&ExactPoint::real([(syms()[0], q(1, 1))]), &l, &[], 100).is_err()).map_err(|_| "PANIC".into()));
    let on = src.on_line(&line(&unit_way()), &l).unwrap();
    let mut small = SampleValues::new(1, 1, 200).unwrap();
    show("values too small", Ok(on.sample(&q(1, 3), 100, &mut small).is_err()));
    let mut out = SampleValues::new(1, 2, 200).unwrap();
    show("pole", on.sample(&q(1, 2), 100, &mut out).map(|r| r.pole).map_err(|e| e.to_string()));
    let bytes = src.to_bytes().unwrap();
    for n in [0, 5, 8, 30, 40, bytes.len() / 2, bytes.len() - 1] {
        show("cut", std::panic::catch_unwind(|| SystemSource::from_bytes(&bytes[..n]).is_err()).map_err(|_| "PANIC".into()));
    }
    let mut flips = 0;
    for i in 0..bytes.len() * 8 {
        let mut b = bytes.clone();
        b[i / 8] ^= 1 << (i % 8);
        flips += u32::from(SystemSource::from_bytes(&b).is_err());
    }
    show("all flips refused", Ok(flips as usize == bytes.len() * 8));
    assert_eq!(bad, 0);
}

// ---------------------------------------------------------------- random systems

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn int(&mut self, n: i64) -> i64 {
        let v = self.below(2 * n as u64) as i64 - n;
        if v >= 0 { v + 1 } else { v }
    }
    fn chance(&mut self, percent: u64) -> bool {
        self.below(100) < percent
    }
}

fn poly(r: &mut Rng, wild: bool) -> P {
    let mut p = c(r.int(9));
    if r.chance(60) {
        p.push((r.int(9).into(), [1, 0, 0]));
    }
    if r.chance(30) {
        p.push((r.int(5).into(), [0, 1, 0]));
    }
    if r.chance(40) {
        p.push((r.int(5).into(), [0, 0, 1]));
    }
    if r.chance(15) {
        p.push((r.int(5).into(), [1, 1, 1]));
    }
    if wild && r.chance(25) {
        let e = r.below(80) as i32 - 40;
        let f = two(e);
        p.iter_mut().for_each(|t| t.0 *= &f);
    }
    p
}

/// Spurious factor `64 x - 32 - s` with zeros inside the line.
fn spurious() -> P {
    lin(-4, 8)
}

fn random_system(seed: u64) -> (Sys, &'static str) {
    let mut r = Rng(seed);
    let kind = ["sparse", "dense", "spurious", "wild"][(seed % 4) as usize];
    let nf = 1 + r.below(5) as u32;
    let n = match kind {
        "dense" => 5 + r.below(18) as u32,
        "sparse" => 5 + r.below(296) as u32,
        _ => 5 + r.below(100) as u32,
    }
    .max(nf + 2);
    let mut s = Sys::new(n, (0..nf).collect());
    let wild = kind == "wild";
    for u in nf..n {
        let terms = if kind == "dense" { u } else { 1 + r.below(3) as u32 };
        let mut row = BTreeMap::new();
        for t in 0..terms {
            let to = if kind == "dense" {
                t
            } else if r.chance(35) {
                r.below(u64::from(nf)) as u32
            } else {
                u - 1 - (r.below(6) as u32).min(u - 1)
            };
            row.insert(to, poly(&mut r, wild));
        }
        let mut lead = poly(&mut r, wild);
        if kind == "spurious" && r.chance(50) {
            lead = mul(&lead, &spurious());
        }
        row.insert(u, lead);
        s.rows.push(row.into_iter().collect());
    }
    // Mix neighbouring rows so that the leading unknown has to be found.
    let count = s.rows.len();
    for _ in 0..count / 3 {
        let i = r.below(count as u64) as usize;
        let j = (i + 1 + r.below(3) as usize) % count;
        if i != j {
            let f = c(r.int(5));
            let mut m: BTreeMap<u32, P> = s.rows[i].iter().cloned().collect();
            for (u, p) in s.rows[j].clone() {
                let e = m.entry(u).or_default();
                *e = sum(e, &mul(&p, &f));
            }
            m.retain(|_, p| !p.is_empty());
            // Multiples of one row at most: the span stays the same, as i != j.
            s.rows[i] = m.into_iter().collect();
        }
    }
    // Dependent rows.
    for _ in 0..1 + r.below(4) {
        let (i, j) = (r.below(count as u64) as usize, r.below(count as u64) as usize);
        let (f, g) = (poly(&mut r, false), poly(&mut r, false));
        let mut m: BTreeMap<u32, P> = BTreeMap::new();
        for (row, f) in [(i, &f), (j, &g)] {
            for (u, p) in s.rows[row].clone() {
                let e = m.entry(u).or_default();
                *e = sum(e, &mul(&p, f));
            }
        }
        m.retain(|_, p| !p.is_empty());
        let at = r.below(s.rows.len() as u64 + 1) as usize;
        s.rows.insert(at, m.into_iter().collect());
    }
    // A relation between functions.
    if nf > 1 && r.chance(25) {
        let row = (0..nf).filter(|_| r.chance(70)).collect::<Vec<_>>();
        if row.len() > 1 {
            s.rows.push(row.into_iter().map(|u| (u, poly(&mut r, false))).collect());
        }
    }
    for i in (1..s.rows.len()).rev() {
        s.rows.swap(i, r.below(i as u64 + 1) as usize);
    }
    s.den = vec![poly(&mut r, false), poly(&mut r, false)];
    for f in 0..nf as usize {
        for _ in 0..1 + r.below(3) {
            let u = if r.chance(50) { n - 1 - r.below(5.min(u64::from(n))) as u32 } else { r.below(u64::from(n)) as u32 };
            let v = r.below(2) as u32;
            let p = poly(&mut r, wild);
            s.der[f].push((v, u, p));
        }
    }
    (s, kind)
}

/// Lanes, line and points of a random system.
fn request(seed: u64) -> (LaneSet, Way, [Rational; 3], u32, [[usize; 2]; 3]) {
    let mut r = Rng(seed ^ 0xABCDEF);
    let count = 1 + r.below(11) as usize;
    let e: Vec<Rational> = (0..count)
        .map(|k| Rational::from((1 + k as i64, 10_i64.pow(1 + r.below(6) as u32))) * if k % 2 == 1 { -1 } else { 1 })
        .collect();
    let w: Way = [[q(0, 1), q(r.int(9), 7)], [q(1, 1), q(r.int(9), 5)]];
    let near = 3 + r.below(16) as i32;
    let far = 20 + r.below(100) as i32;
    let xs = [q(1 + r.below(996) as i64, 997), q(1, 2) + two(-near), q(1, 2) - two(-far)];
    let bits = [64, 160, 300][r.below(3) as usize];
    let check = std::array::from_fn(|_| [r.below(count as u64) as usize, count - 1]);
    (lanes(e), w, xs, bits, check)
}

/// Shows one random system in detail: `AUDIT_LIST=seed,seed`.
#[test]
fn look_at_seeds() {
    let list = std::env::var("AUDIT_LIST").unwrap_or_default();
    for seed in list.split(',').filter_map(|s| s.parse().ok()) {
        let (sys, kind) = random_system(seed);
        let src = sys.record().unwrap();
        let (l, w, xs, bits, _) = request(seed);
        println!("SEED {seed} {kind} n {} bits {bits} lanes {:?} way {w:?} report {:?}", sys.unknowns, l.values, src.report());
        for x in &xs {
            for k in 0..l.values.len() {
                let exact = sys.matrix(src.functions(), &w, x, &l.values[k]);
                if exact.is_none() { println!("  x {} lane {k}: my own elimination finds no matrix", x.to_f64()); }
            }
            let (rep, v) = match sample(&src, &w, &l, x, bits) {
                Ok(v) => v,
                Err(e) => { println!("  x {}: {e}", x.to_f64()); continue }
            };
            let long = sample(&src, &w, &l, x, 900).map(|v| v.1);
            let on = src.on_line(&line(&w), &l).unwrap();
            for k in 0..l.values.len() {
                let Some(m) = sys.matrix(src.functions(), &w, x, &l.values[k]) else { continue };
                let mut largest = 0.0_f64;
                for t in m.iter().flatten() { largest = largest.max(t.to_f64().abs()); }
                for (e, &(a, b)) in on.pattern().entries().iter().enumerate() {
                    let t = &m[a as usize][b as usize];
                    if rep.pole { continue }
                    let g = err(&v[e][k], t);
                    if g > 1.0 - f64::from(bits) + f64::from(rep.lost_bits) {
                        let g2 = long.as_ref().map(|v| (v[e][k].to_f64(), err(&v[e][k], t)));
                        println!("  x {} lane {k} entry ({a},{b}) value {:e} exact {:e} log2err {g} lost {} | at 900 bits {g2:?} | row/matrix largest {largest:e}", x.to_f64(), v[e][k].to_f64(), Float::with_val(53, t).to_f64(), rep.lost_bits);
                    }
                }
            }
        }
    }
}

fn random_run(seeds: std::ops::Range<u64>) {
    let (mut systems, mut refused, mut samples, mut poles, mut values) = (0, 0, 0, 0, 0_u64);
    let mut refused_lines = 0;
    let mut bad = vec![];
    let mut top = f64::NEG_INFINITY;
    let mut buckets = BTreeMap::<&str, (u32, f64, u32)>::new();
    for seed in seeds {
        let (sys, kind) = random_system(seed);
        let src = match sys.record() {
            Ok(s) => s,
            Err(e) => {
                refused += 1;
                println!("seed {seed} {kind}: {e}");
                continue;
            }
        };
        systems += 1;
        let (l, w, xs, bits, check) = request(seed);
        for (x, check) in xs.into_iter().zip(check) {
            match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| worst(&sys, &src, &w, &l, &x, bits, &check))) {
                Err(_) => bad.push((seed, format!("PANIC x={x}"))),
                Ok(Err(e)) => {
                    refused_lines += 1;
                    let exact = l.values.iter().filter(|e| sys.matrix(src.functions(), &w, &x, e).is_some()).count();
                    println!("LINE REFUSED seed {seed} {kind} x {}: {e}; exact matrix in {exact} of {} lanes", x.to_f64(), l.values.len());
                }
                Ok(Ok(None)) => poles += 1,
                Ok(Ok(Some((t, lost)))) => {
                    samples += 1;
                    values += 2 * src.report().entries as u64;
                    top = top.max(t);
                    let b = buckets.entry(kind).or_insert((0, f64::NEG_INFINITY, 0));
                    b.0 += 1;
                    b.1 = b.1.max(t);
                    if t > 1.0 {
                        b.2 += 1;
                        bad.push((seed, format!("{kind} n={} x={x} bits {bits} lost {lost} log2 ratio {t}", sys.unknowns)));
                    }
                }
            }
        }
    }
    println!("RANDOM systems {systems} refused {refused} samples {samples} poles {poles} refused lines {refused_lines} entries checked {values} largest log2(true/stated) {top}");
    println!("RANDOM special points or lanes compared with the limit: {}", SPECIAL.with(|n| n.get()));
    println!("RANDOM by kind (samples, worst log2 ratio, bad): {buckets:?}");
    for b in &bad {
        println!("BAD {b:?}");
    }
    assert!(bad.is_empty());
}

/// Seeds `first..last` from the environment, to run parts side by side.
fn seeds(default: std::ops::Range<u64>) -> std::ops::Range<u64> {
    let get = |name: &str| std::env::var(name).ok().and_then(|v| v.parse().ok());
    get("AUDIT_FIRST").unwrap_or(default.start)..get("AUDIT_LAST").unwrap_or(default.end)
}

#[test]
fn random_systems() {
    random_run(seeds(0..40));
}

// ---------------------------------------------------------------- same bits

#[test]
fn the_same_bits_however_it_is_asked() {
    let (mut compared, mut same, mut other_bits) = (0, 0, 0);
    for seed in seeds(0..20) {
        let (sys, _) = random_system(seed);
        if sys.unknowns > 120 {
            continue;
        }
        let Ok(src) = sys.record() else { continue };
        let again = SystemSource::from_bytes(&src.to_bytes().unwrap()).unwrap();
        let mut r = Rng(seed + 77);
        let n = 1 + r.below(19) as usize;
        let l = lanes((0..n).map(|k| q(1 + k as i64, 10_i64.pow(1 + r.below(5) as u32))).collect());
        let w: Way = [[q(0, 1), q(3, 7)], [q(1, 1), q(9, 5)]];
        let mut xs: Vec<Rational> = (0..9).map(|_| q(1 + r.below(996) as i64, 997)).collect();
        xs.push(q(1, 2));
        xs.push(q(1, 2) + two(-30));
        let run = |src: &SystemSource, l: &LaneSet, xs: &[Rational], threads: usize| {
            let on = src.on_line(&line(&w), l).unwrap();
            let e = on.pattern().entries().len();
            let mut out = vec![SampleValues::new(e, l.values.len(), 200).unwrap(); xs.len()];
            let rep = on.sample_many(xs, 160, threads, &RunContext::default(), &mut out)?;
            let v: Vec<Vec<Vec<Float>>> = rep.iter().zip(&out)
                .map(|(rep, o)| if rep.pole { vec![] } else { (0..e).map(|i| (0..l.values.len()).map(|k| o.get(i, k).into_real_imag().0).collect()).collect() })
                .collect();
            Ok::<_, symbolica_amflow::Error>((rep, v))
        };
        let Ok(one) = run(&src, &l, &xs, 1) else { println!("seed {seed} refused"); continue };
        for t in [2, 7, 30] {
            assert_eq!(one, run(&src, &l, &xs, t).unwrap(), "seed {seed} threads {t}");
        }
        assert_eq!(one, run(&again, &l, &xs, 3).unwrap(), "seed {seed} file");
        for (i, x) in xs.iter().enumerate().rev() {
            let (rep, v) = run(&src, &l, std::slice::from_ref(x), 1).unwrap();
            assert_eq!((rep[0], &v[0]), (one.0[i], &one.1[i]), "seed {seed} point {i}");
        }
        compared += 1;
        // Lanes alone and rows in another order: equal to the asked accuracy.
        let k = r.below(n as u64) as usize;
        let mut other = sys.clone();
        other.rows.reverse();
        let other = other.record().unwrap();
        assert_eq!(other.functions(), src.functions());
        let run_other = |other: &SystemSource| match other.on_line(&line(&w), &l) {
            Ok(_) => run(other, &l, &xs, 1),
            Err(e) => Err(e),
        };
        for (name, rep_v, k2) in [("lane", run(&src, &lanes(vec![l.values[k].clone()]), &xs, 1), 0), ("rows", run_other(&other), k)] {
            let Ok((rep, v)) = rep_v else {
                println!("REFUSED with other {name} only: seed {seed}");
                continue;
            };
            for i in 0..xs.len() {
                if rep[i].pole || one.0[i].pole {
                    if name == "lane" && !one.0[i].pole { println!("seed {seed} point {i}: pole in the lane alone only"); }
                    continue;
                }
                let step = one.0[i].lost_bits.max(rep[i].lost_bits);
                for (a, b) in one.1[i].iter().zip(&v[i]) {
                    if name == "lane" {
                        if a[k] == b[k2] { same += 1 } else { other_bits += 1 }
                    }
                    let d = Float::with_val(300, &a[k] - &b[k2]);
                    if let (Some(d), Some(s)) = (d.get_exp(), b[k2].get_exp()) {
                        if d - s > step as i32 - 158 { println!("DIFFERENT {name} seed {seed} point {i} lane {k}: 2^{} lost {step}", d - s); }
                    }
                }
            }
        }
    }
    println!("compared {compared}; a lane alone: {same} values with the same bits, {other_bits} with others");
}

// ---------------------------------------------------------------- words

/// Words over random systems against the exact elimination: closing words are
/// right, others are refused, each at its own place.
#[test]
fn random_words() {
    let (mut good, mut refused, mut wrong, mut special) = (0, 0, 0, 0);
    for seed in seeds(7000..7030) {
        let (mut sys, _) = random_system(seed);
        if sys.unknowns > 70 {
            continue;
        }
        let mut r = Rng(seed);
        // Take equations away: some unknowns stay open.
        for _ in 0..1 + sys.rows.len() / 6 {
            let i = r.below(sys.rows.len() as u64) as usize;
            sys.rows.remove(i);
        }
        let nf = sys.free.len() as u32;
        for f in 0..nf {
            sys.der[f as usize] = vec![(0, f, c(1))];
        }
        let all: Vec<u32> = (0..sys.unknowns).collect();
        let Ok(src) = SystemSource::record(&sys.build(), &RecordOptions { words: all, seed }) else { continue };
        let at = [q(r.int(50), 7), q(r.int(50), 11), q(1, 100)];
        let l = lanes(vec![at[2].clone(), q(3, 1000)]);
        let at2 = [at[0].clone(), at[1].clone(), l.values[1].clone()];
        let mut words = vec![];
        for _ in 0..12 {
            // A random combination of equations plus functions, and maybe one unknown.
            let mut m: [BTreeMap<u32, Rational>; 2] = Default::default();
            for _ in 0..1 + r.below(4) {
                let row = &sys.rows[r.below(sys.rows.len() as u64) as usize];
                let f = q(r.int(20), 3);
                for (m, at) in m.iter_mut().zip([&at, &at2]) {
                    for (u, p) in row {
                        *m.entry(*u).or_default() += eval(p, at) * &f;
                    }
                }
            }
            let f = r.below(u64::from(nf)) as u32;
            let v = q(r.int(9), 5);
            for m in &mut m {
                *m.entry(f).or_default() += &v;
            }
            if r.chance(40) {
                let u = r.below(u64::from(sys.unknowns)) as u32;
                let only_second = r.chance(50);
                *m[1].entry(u).or_default() += q(1, 1000003);
                if !only_second {
                    *m[0].entry(u).or_default() += q(1, 1000003);
                } else {
                    m[0].entry(u).or_default();
                }
            }
            words.push(m);
        }
        let asked: Vec<Word> = words.iter().map(|m| Word(m[1].keys().map(|u| (*u, vec![m[0].get(u).cloned().unwrap_or_default(), m[1][u].clone()])).collect())).collect();
        let rows = match src.reduce_words(&point(&[at[0].clone(), at[1].clone()]), &l, &asked, 160) {
            Ok(rows) => rows,
            Err(e) => { println!("seed {seed}: {e}"); continue }
        };
        // Where the equations have other pivots than next to the point, more or
        // other words close, and the numbers are not unique.
        let mut unusual = false;
        for at in [&at, &at2] {
            let near = std::array::from_fn(|v| Rational::from(&at[v] + two(-300 - 7 * v as i32) / 3));
            sys.exact(src.functions(), at, &[]);
            let here = sys.pivots.borrow().clone();
            sys.exact(src.functions(), &near, &[]);
            unusual |= here != *sys.pivots.borrow();
        }
        if unusual {
            special += rows.len();
            continue;
        }
        for (w, (m, row)) in words.iter().zip(&rows).enumerate() {
            let t: Vec<Option<Vec<Rational>>> = [&at, &at2].iter().zip(m).map(|(at, m)| sys.exact(src.functions(), at, std::slice::from_ref(m)).remove(0)).collect();
            match (row, t.iter().all(Option::is_some)) {
                (Err(_), false) => refused += 1,
                (Ok(row), true) => {
                    good += 1;
                    for (k, t) in t.iter().enumerate() {
                        for (f, t) in t.as_ref().unwrap().iter().enumerate() {
                            if err(&row.values[f][k], t) > -159.0 { wrong += 1; println!("WRONG seed {seed} word {w} f {f} lane {k}: {:e} exact {:e}", row.values[f][k].to_f64(), t.to_f64()); }
                        }
                    }
                }
                (row, closes) => {
                    wrong += 1;
                    if std::env::var_os("AUDIT_SHOW").is_some() {
                        for (k, at) in [&at, &at2].iter().enumerate() {
                            let near = std::array::from_fn(|v| Rational::from(&at[v] + two(-300 - 7 * v as i32) / 3));
                            for u in 0..sys.unknowns {
                                let one = [BTreeMap::from([(u, q(1, 1))])];
                                let here = sys.exact(src.functions(), at, &one).remove(0).is_some();
                                let there = sys.exact(src.functions(), &near, &one).remove(0).is_some();
                                if here != there { println!("  lane {k}: unknown {u} alone closes here {here}, next to it {there}"); }
                            }
                            println!("  lane {k} at {at:?} library open {:?} word {:?}", src.report().open, m[k].iter().map(|(u, f)| (u, f.to_f64())).collect::<Vec<_>>());
                        }
                    } println!("WRONG DECISION seed {seed} word {w}: closes {closes}, got {:?}", row.as_ref().map(|_| ())); }
            }
        }
    }
    println!("words good {good} refused {refused} wrong {wrong}, at special points {special}");
    assert_eq!(wrong, 0);
}

/// Bytes that are changed together with their digest: an error, or a source that
/// works or refuses, but no panic.
#[test]
#[ignore = "a changed length asks for up to 10^18 bytes and aborts the whole process"]
fn changed_files_with_a_right_digest() {
    let mut sys = cascade(4);
    sys.rows.push(vec![(1, c(3)), (0, c(-3))]);
    let bytes = sys.record().unwrap().to_bytes().unwrap();
    let (mut refused, mut read, mut panics) = (0, 0, BTreeMap::<String, u32>::new());
    let l = lanes(vec![q(1, 10)]);
    for at in seeds(40..bytes.len() as u64).map(|at| at as usize).filter(|&at| at < bytes.len()) {
        for change in [1_u8, 2, 0x10, 0x80, 0xff] {
            let mut b = bytes.clone();
            b[at] ^= change;
            let digest = blake3::hash(&b[40..]);
            b[8..40].copy_from_slice(digest.as_bytes());
            let r = std::panic::catch_unwind(|| {
                let s = SystemSource::from_bytes(&b).ok()?;
                let _ = sample(&s, &unit_way(), &l, &q(1, 3), 100);
                let _ = s.reduce_words(&point(&unit_way()[0]), &l, &[Word(vec![(0, vec![q(1, 1)])])], 100);
                Some(())
            });
            match r {
                Ok(None) => refused += 1,
                Ok(Some(())) => read += 1,
                Err(e) => {
                    let e = e.downcast_ref::<String>().cloned().or(e.downcast_ref::<&str>().map(|s| s.to_string()));
                    *panics.entry(e.unwrap_or_default()).or_default() += 1;
                }
            }
        }
    }
    println!("changed files: refused {refused} read {read} panics {panics:?}");
    assert!(panics.is_empty());
}

/// Work that has no bound: a large power, and a number of bits beyond reason.
#[test]
fn large_powers() {
    for n in [100, 400] {
        let mut s = Sys::new(2, vec![0]);
        s.rows.push(vec![(1, vec![(q(1, 1), [n, 0, 0]), (q(1, 1), [0; 3])]), (0, c(-1))]);
        s.der[0] = vec![(0, 1, c(1))];
        let src = s.record().unwrap();
        let w: Way = [[q(1, 7), q(1, 1)], [q(8, 9), q(1, 1)]];
        let t = std::time::Instant::now();
        let on = src.on_line(&line(&w), &lanes(vec![q(1, 10)])).unwrap();
        println!("power {n}: line after {:?}", t.elapsed());
        let mut out = SampleValues::new(1, 1, 200).unwrap();
        println!("power {n}: {:?} after {:?}", on.sample(&q(1, 3), 100, &mut out), t.elapsed());
    }
}

/// `y1' = y1 + t y2`, `y2' = y2` with `y2 = e^x / t`, `y1 = x e^x`: the unknowns
/// have different sizes, the solution does not depend on `t`.
#[test]
fn a_transport_with_functions_of_different_size() {
    let mut bad = 0;
    for e in [60, 100, 200, 300, 400] {
        for sign in [q(1, 1), q(-1, 1), q(1, 3), q(-1, 3)] {
            let mut s = Sys::new(2, vec![0, 1]);
            let t: Rational = two(-e) * &sign;
            s.der[0] = vec![(0, 0, c(1)), (0, 1, c(t.clone()))];
            s.der[1] = vec![(0, 1, c(1))];
            let src = s.record().unwrap();
            let y = vec![vec![Complex::with_val(400, 0), Complex::with_val(400, Float::with_val(400, t.recip()))]];
            let start = LaneBoundary::supplied(&src, point(&unit_way()[0]), lanes(vec![q(1, 10)]), y, 40);
            let end = plan(&src, &start, &point(&unit_way()[1]), &CollocationOptions::default())
                .and_then(|p| transport(&src, &start, &p, &RunContext::default()));
            match end {
                Err(e2) => println!("sizes {sign}*2^-{e}: refused: {e2}"),
                Ok(r) => {
                    let v = r.boundary.values[0][0].real();
                    let d = Float::with_val(400, v - Float::with_val(400, 1).exp()).abs().to_f64();
                    println!("sizes {sign}*2^-{e}: y1 = {:e} instead of e, stated error {:e}, target_met {}", v.to_f64(), r.boundary.errors[0][0], r.report.target_met);
                    bad += u32::from(d > r.boundary.errors[0][0]);
                }
            }
        }
    }
    assert_eq!(bad, 0);
}

/// Many slopes and lengths of the cascade: is the end ever worse than stated?
#[test]
fn transports_through_many_cascades() {
    let (mut bad, mut runs) = (0, 0);
    for k in [8, 12, 16, 24, 32, 48, 64] {
        for (a, b) in [(-4, 8), (-3, 8), (-1, 3), (-2, 7), (-10, 23)] {
            let mut s = Sys::new(k + 2, vec![0]);
            s.rows.push(vec![(1, c(1)), (0, c(-1))]);
            for i in 1..=k {
                s.rows.push(vec![(i + 1, lin(a, b)), (i, c(-1)), (0, lin(1 - a, -b))]);
            }
            s.der[0] = vec![(0, k + 1, c(1))];
            let src = s.record().unwrap();
            let start = LaneBoundary::supplied(&src, point(&unit_way()[0]), lanes(vec![q(1, 10)]), vec![vec![Complex::with_val(400, 1)]], 40);
            let end = plan(&src, &start, &point(&unit_way()[1]), &CollocationOptions::default())
                .and_then(|p| transport(&src, &start, &p, &RunContext::default()));
            runs += 1;
            match end {
                Err(e) => println!("cascades K={k} d={a}+{b}x: refused: {e}"),
                Ok(r) => {
                    let d = Float::with_val(400, r.boundary.values[0][0].real() - Float::with_val(400, 1).exp()).abs().to_f64();
                    println!("cascades K={k} d={a}+{b}x: true {d:e} stated {:e} target_met {} lost_digits {}", r.boundary.errors[0][0], r.report.target_met, r.report.lost_digits);
                    bad += u32::from(d > r.boundary.errors[0][0]);
                }
            }
        }
    }
    println!("cascades: {runs} runs, {bad} worse than stated");
    assert_eq!(bad, 0);
}

/// `J_k = a + b` for many `k`, and `I = a + t b` with a small `t`. The coefficient of `b` in
/// `I` gets the difference of two random changes. With whole units of the last place they are equal
/// for some numbers of words, and two replays of one length agreed in a number that had lost
/// up to 124 of 160 bits. Expected: all bits, for every number of words, order and sign.
/// Which numbers of words meet such an accident depends on the start of the random numbers; the rule
/// against it is tested by `replays_that_agree_by_accident_are_repeated`.
#[test]
fn random_changes_that_cancel() {
    let l = lanes(vec![q(1, 10)]);
    let (mut bad, mut least) = (vec![], f64::INFINITY);
    for (b, count, more) in [(1u32, 512u32, 47u32), (0, 392, 142)] {
        for (e, sign) in [(100, 1), (170, 1), (560, 1), (100, -1), (170, -1)] {
            let t = two(-e) * q(sign, 3);
            let mut s = Sys::new(count + 3, vec![0, 1]);
            for k in 0..=count {
                let factor = if k == count { t.clone() } else { q(1, 1) };
                s.rows.push(vec![(k + 2, c(1)), (1 - b, c(-1)), (b, c(-factor))]);
            }
            s.der[0] = vec![(0, 0, c(1))];
            s.der[1] = vec![(0, 1, c(1))];
            let options = RecordOptions { words: (2..count + 3).collect(), ..Default::default() };
            let src = SystemSource::record(&s.build(), &options).unwrap();
            let word = |u: u32| Word(vec![(u, vec![q(1, 1)])]);
            for more in more - 4..more + 5 {
                let mut words: Vec<Word> = (2..count + 2).map(word).collect();
                words.extend((0..more).map(|_| word(1 - b)));
                words.push(word(count + 2));
                for bits in [90, 100, 160, 224] {
                    let mut rows = src.reduce_words(&point(&unit_way()[0]), &l, &words, bits).unwrap();
                    let row = rows.pop().unwrap().unwrap();
                    let good = -err(&row.values[b as usize][0], &t);
                    least = least.min(good - f64::from(bits));
                    if good < f64::from(bits) {
                        bad.push(format!("{sign} 2^-{e} / 3, {count} rows, {more} words: {good:.0} of {bits} bits"));
                    }
                }
            }
        }
    }
    println!("at least {least:.0} bits more than asked for");
    assert!(bad.is_empty(), "\n{}", bad.join("\n"));
}

/// Functions of the size 1e-300 with 32 digits: their errors are below the range of binary64, and
/// zero would mean that the values are exact.
#[test]
fn an_error_below_the_range_of_binary64_is_not_zero() {
    let src = related().record().unwrap();
    let small = Float::with_val(300, 10).pow(-300);
    let y = [1, 2, 3].map(|k| Complex::with_val(300, (Float::with_val(300, &small * k), 0))).to_vec();
    let (at, l) = (point(&unit_way()[0]), lanes(vec![q(1, 10)]));
    let (start, report) = src.start(&at, &l, &[y.clone()], 32).unwrap();
    assert!(!report.stated_too_much(), "{report:?}");
    let all = src.all_values(&start).unwrap();
    let supplied = LaneBoundary::supplied(&src, at, l, vec![y[..2].to_vec()], 32);
    for errors in [&start.errors, &all.errors, &supplied.errors] {
        println!("{errors:?}");
        assert!(errors.iter().flatten().all(|&e| e > 0.0 && e < 1e-300), "{errors:?}");
    }
}
