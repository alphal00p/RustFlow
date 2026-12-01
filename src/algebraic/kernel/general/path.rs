//! Paths through complex kinematics across real singular loci, on the side that a
//! `+i0` prescription selects.
//!
//! The straight segment between two real points may cross real loci of the singular
//! polynomials of a connection. Every crossing is bridged in the complex line of the
//! segment, `x(lambda) = x0 + lambda (x1 - x0)`: between two real points `a < l_c < b` of
//! the segment the path passes through the complex point `(a + b)/2 + i eta (b - a)`.
//! On that line every singular polynomial is a polynomial in the one complex variable
//! `lambda` with rational coefficients, and near the crossing `l_c` of `P`,
//! `Im P = P'(l_c) Im lambda`: the sign of `eta` gives `P` the imaginary part that the
//! prescription asks for. Everything is decided in exact rational arithmetic:
//!
//! - the crossings, simple and distinct, by Sturm sequences on the restrictions;
//! - the side, by the sign of a polynomial at an algebraic crossing point;
//! - that the triangle `a, b, (a + b)/2 + i eta (b - a)` holds no zero of any singular
//!   polynomial but the crossing itself, by the argument principle, with Cauchy indices
//!   from Sturm sequences along the edges of a polygon around it;
//! - the sheet of every root at the destination, by the crossings of its radicand with
//!   the cut of the principal square root along the path.
//!
//! `docs/complex-paths.md` describes the method and its use.
use super::super::super::connection::{ExactConnection, Polynomial as ExactPolynomial};
use super::super::super::segment::{GaussianRational, Segment, gaussian_coordinates};
use super::*;
use crate::Prescription;

/// The imaginary direction of a prescription: the variables take
/// `Im x_v = eta (constant_v + scaling_v x_v)` with a small `eta > 0`.
///
/// `m^2 - i0` for a variable `m2` is `constant = {m2: -1}`; `s + i0` is
/// `constant = {s: 1}`; a common mass `m^2 - i0` of variables that are invariants
/// over `m^2`, `x_v (1 + i eta)`, is `scaling = {x_v: 1}` for all of them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ImaginaryDirection {
    pub constant: BTreeMap<Symbol, Rational>,
    pub scaling: BTreeMap<Symbol, Rational>,
}

/// One rule that may decide the side of a crossed locus.
#[derive(Clone, Debug)]
pub enum SideRule {
    /// The imaginary part of a singular polynomial `P` at its crossing is that of
    /// `P(x + i eta v)`: the sign of `v . grad P`. It does not decide where that
    /// vanishes, on a locus tangent to the direction.
    Direction(ImaginaryDirection),
    /// A polynomial in the variables with its prescription, as for
    /// [`crate::contour::PrescribedContour`]: where it vanishes simply along the
    /// segment, at the crossing, it takes the imaginary part of `prescription`.
    Polynomial {
        polynomial: Atom,
        prescription: Prescription,
    },
}

/// The `+i0` prescription of a path: rules tried in order at every crossing, the first
/// that decides chooses the side.
#[derive(Clone, Debug)]
pub struct PathPrescription {
    pub rules: Vec<SideRule>,
    /// The most crossings a path may bridge.
    pub max_crossings: usize,
}

impl PathPrescription {
    pub fn new(rules: Vec<SideRule>) -> Self {
        Self {
            rules,
            max_crossings: 8,
        }
    }
}

/// One locus that a planned path passes through complex kinematics.
#[derive(Clone, Debug, PartialEq)]
pub struct PlannedCrossing {
    /// The singular polynomial, as text in the variables.
    pub polynomial: String,
    /// Where the straight segment crosses it, in its parameter from 0 to 1
    /// (binary64 approximation of the middle of [`Self::interval`]).
    pub parameter: f64,
    /// An interval of the segment parameter that holds the crossing and no other zero of
    /// its polynomial, inside the bridge's base. It is an isolating interval, even where
    /// the crossing is rational (for `x = 1/10` on `0 -> 1`, e.g. `[3/32, 13/128]`).
    pub interval: (Rational, Rational),
    /// The sign of the polynomial's imaginary part where the path passes it.
    pub side: Prescription,
    /// The index of the rule of the prescription that decided the side.
    pub rule: usize,
    /// The roots whose radicands vanish or have a pole on the locus there: a factor of the
    /// radicand, of any power, or of its denominator, or the numerator of a complex
    /// radicand, vanishes at the crossing.
    pub roots: Vec<Symbol>,
    /// The bridge in the segment parameter: its real ends and the imaginary part of
    /// its vertex.
    pub bridge: (Rational, Rational, Rational),
}

/// A path from a source to a destination: across the real loci of the straight segment
/// between real ends, or the straight segment itself where an end is complex.
#[derive(Clone, Debug)]
pub struct PlannedPath {
    /// The points after the source: the waypoints, then the destination.
    pub points: Vec<BTreeMap<Symbol, Atom>>,
    pub crossings: Vec<PlannedCrossing>,
    /// The sheets of the roots at the destination along this path from the sheets at
    /// the source, decided exactly; `None` for a system without roots or a request
    /// without a germ.
    pub germ: Option<RootGerm>,
}

impl PlannedPath {
    /// The waypoints of [`AlgebraicKernel::transport_path`].
    pub fn waypoints(&self) -> &[BTreeMap<Symbol, Atom>] {
        self.points
            .split_last()
            .map_or(&[], |(_, waypoints)| waypoints)
    }
}

/// Heights of a bridge tried, a quarter of the one before each.
const BRIDGE_HEIGHTS: usize = 8;
/// Lengths of a bridge's base tried, a quarter of the one before each.
const BRIDGE_LENGTHS: usize = 6;
/// Bisections of an isolating interval before a sign is given up.
const MAX_BISECTIONS: usize = 4096;

// ---------------------------------------------------------------------------
// Univariate polynomials with rational coefficients, lowest power first.
// ---------------------------------------------------------------------------

type Poly = Vec<Rational>;
type G = GaussianRational;
type GPoly = Vec<G>;

fn sign(x: &Rational) -> i8 {
    if x.is_zero() {
        0
    } else if x.is_negative() {
        -1
    } else {
        1
    }
}

fn trim(mut p: Poly) -> Poly {
    while p.last().is_some_and(Rational::is_zero) {
        p.pop();
    }
    p
}

fn eval(p: &[Rational], x: &Rational) -> Rational {
    p.iter()
        .rev()
        .fold(Rational::zero(), |sum, c| &(&sum * x) + c)
}

fn derivative(p: &[Rational]) -> Poly {
    trim(
        p.iter()
            .enumerate()
            .skip(1)
            .map(|(k, c)| c * &Rational::from(k as i64))
            .collect(),
    )
}

/// The remainder of `a` by a nonzero `b`.
fn rem(a: &[Rational], b: &[Rational]) -> Poly {
    let b = trim(b.to_vec());
    let mut r = trim(a.to_vec());
    let n = b.len() - 1;
    let lead = b[n].clone();
    while r.len() > n && !r.is_empty() {
        let shift = r.len() - 1 - n;
        let factor = &r[r.len() - 1] / &lead;
        for (k, c) in b.iter().enumerate() {
            r[shift + k] = &r[shift + k] - &(&factor * c);
        }
        r.pop();
        r = trim(r);
    }
    r
}

/// The exact quotient of `a` by a nonzero `b`.
fn quotient(a: &[Rational], b: &[Rational]) -> Poly {
    let b = trim(b.to_vec());
    let mut r = trim(a.to_vec());
    let n = b.len() - 1;
    if r.len() <= n {
        return Vec::new();
    }
    let mut q = vec![Rational::zero(); r.len() - n];
    let lead = b[n].clone();
    while r.len() > n && !r.is_empty() {
        let shift = r.len() - 1 - n;
        let factor = &r[r.len() - 1] / &lead;
        for (k, c) in b.iter().enumerate() {
            r[shift + k] = &r[shift + k] - &(&factor * c);
        }
        q[shift] = factor;
        r.pop();
        r = trim(r);
    }
    trim(q)
}

/// Divide by the modulus of the leading coefficient: smaller numbers, same signs.
fn normalized(p: Poly) -> Poly {
    let p = trim(p);
    match p.last() {
        None => p,
        Some(lead) => {
            let lead = lead.abs();
            p.iter().map(|c| c / &lead).collect()
        }
    }
}

fn gcd(a: &[Rational], b: &[Rational]) -> Poly {
    let (mut a, mut b) = (trim(a.to_vec()), trim(b.to_vec()));
    while !b.is_empty() {
        let r = normalized(rem(&a, &b));
        a = b;
        b = r;
    }
    normalized(a)
}

fn square_free(p: &[Rational]) -> Poly {
    let p = trim(p.to_vec());
    if p.len() <= 2 {
        return p;
    }
    let g = gcd(&p, &derivative(&p));
    if g.len() <= 1 {
        p
    } else {
        normalized(quotient(&p, &g))
    }
}

/// The product of the square-free factors of odd multiplicity of a nonzero `p` (Yun's
/// decomposition `p = c prod a_k^k`): its zeros are those where `p` changes sign.
fn odd_part(p: &[Rational]) -> Poly {
    let p = trim(p.to_vec());
    if p.len() <= 1 {
        return vec![Rational::one()];
    }
    let difference = |x: &[Rational], y: &[Rational]| -> Poly {
        trim(
            (0..x.len().max(y.len()))
                .map(|k| {
                    let a = x.get(k).cloned().unwrap_or_else(Rational::zero);
                    let b = y.get(k).cloned().unwrap_or_else(Rational::zero);
                    &a - &b
                })
                .collect(),
        )
    };
    let derivative_p = derivative(&p);
    let a = gcd(&p, &derivative_p);
    let mut b = quotient(&p, &a);
    let mut d = difference(&quotient(&derivative_p, &a), &derivative(&b));
    let mut odd = vec![Rational::one()];
    let mut multiplicity = 1;
    while b.len() > 1 {
        // The factor of this multiplicity, and what remains of higher ones.
        let factor = if d.is_empty() { b.clone() } else { gcd(&b, &d) };
        if multiplicity % 2 == 1 && factor.len() > 1 {
            odd = product(&odd, &factor);
        }
        b = quotient(&b, &factor);
        let c = if d.is_empty() {
            Vec::new()
        } else {
            quotient(&d, &factor)
        };
        d = difference(&c, &derivative(&b));
        multiplicity += 1;
    }
    normalized(odd)
}

/// The generalized Sturm sequence `s0, s1, -rem(s0, s1), ...`.
fn chain(s0: &[Rational], s1: &[Rational]) -> Vec<Poly> {
    let mut sequence = vec![trim(s0.to_vec()), trim(s1.to_vec())];
    loop {
        let n = sequence.len();
        if sequence[n - 1].is_empty() {
            sequence.pop();
            break;
        }
        let r = rem(&sequence[n - 2], &sequence[n - 1]);
        if r.is_empty() {
            break;
        }
        sequence.push(normalized(r.iter().map(|c| -c.clone()).collect()));
    }
    sequence
}

fn variations(sequence: &[Poly], x: &Rational) -> usize {
    let mut count = 0;
    let mut last = 0_i8;
    for p in sequence {
        let s = sign(&eval(p, x));
        if s != 0 {
            if last != 0 && s != last {
                count += 1;
            }
            last = s;
        }
    }
    count
}

/// The Sturm sequence of a polynomial, for counts of its distinct zeros.
struct Sturm(Vec<Poly>);

impl Sturm {
    fn new(p: &[Rational]) -> Self {
        let p = trim(p.to_vec());
        if p.len() <= 1 {
            return Self(Vec::new());
        }
        Self(chain(&p, &derivative(&p)))
    }

    /// Distinct zeros in `lo < x <= hi`.
    fn count(&self, lo: &Rational, hi: &Rational) -> usize {
        if self.0.is_empty() {
            return 0;
        }
        variations(&self.0, lo).saturating_sub(variations(&self.0, hi))
    }
}

/// Distinct zeros of `p` in `lo < x <= hi`; `p` nonzero.
fn zeros_between(p: &[Rational], lo: &Rational, hi: &Rational) -> usize {
    Sturm::new(p).count(lo, hi)
}

/// Whether `p` vanishes on the closed interval.
fn vanishes_on(p: &[Rational], lo: &Rational, hi: &Rational) -> bool {
    let p = trim(p.to_vec());
    if p.is_empty() {
        return true;
    }
    if p.len() == 1 {
        return false;
    }
    eval(&p, lo).is_zero() || zeros_between(&p, lo, hi) > 0
}

/// The Cauchy index of `numerator / denominator` on `[0, 1]`, for a denominator that
/// does not vanish at either end.
fn cauchy_index(numerator: &[Rational], denominator: &[Rational]) -> i64 {
    let sequence = chain(denominator, numerator);
    variations(&sequence, &Rational::zero()) as i64 - variations(&sequence, &Rational::one()) as i64
}

/// An isolated zero of a polynomial: exact, or the only zero in an open interval at
/// whose ends the polynomial has opposite signs.
#[derive(Clone, Debug)]
enum Zero {
    Exact(Rational),
    Interval(Rational, Rational),
}

impl Zero {
    fn lower(&self) -> &Rational {
        match self {
            Zero::Exact(x) | Zero::Interval(x, _) => x,
        }
    }
    fn upper(&self) -> &Rational {
        match self {
            Zero::Exact(x) | Zero::Interval(_, x) => x,
        }
    }
    fn approximation(&self) -> f64 {
        match self {
            Zero::Exact(x) => x.to_f64(),
            Zero::Interval(a, b) => (a.to_f64() + b.to_f64()) / 2.0,
        }
    }

    /// Halve the interval of a zero of `p`.
    fn bisect(&mut self, p: &[Rational]) {
        if let Zero::Interval(lo, hi) = self {
            let middle = &(&*lo + &*hi) / &Rational::from(2);
            let at = sign(&eval(p, &middle));
            if at == 0 {
                *self = Zero::Exact(middle);
            } else if at == sign(&eval(p, lo)) {
                *lo = middle;
            } else {
                *hi = middle;
            }
        }
    }
}

/// The distinct zeros of a square-free `p` in `(0, 1)`, isolated, in increasing order;
/// `p` does not vanish at 0 or 1.
fn isolate(p: &[Rational]) -> Vec<Zero> {
    let sturm = Sturm::new(p);
    let zeros_between = |_: &[Rational], lo: &Rational, hi: &Rational| sturm.count(lo, hi);
    let mut found = Vec::new();
    let mut pending = vec![(Rational::zero(), Rational::one())];
    while let Some((lo, hi)) = pending.pop() {
        let count = zeros_between(p, &lo, &hi);
        if count == 0 {
            continue;
        }
        if count == 1 && sign(&eval(p, &lo)) != sign(&eval(p, &hi)) {
            found.push(Zero::Interval(lo, hi));
            continue;
        }
        let middle = &(&lo + &hi) / &Rational::from(2);
        if eval(p, &middle).is_zero() {
            found.push(Zero::Exact(middle.clone()));
            // The zero is not inside either half below, whose ends are excluded or
            // where it is the upper end of the left half.
            let left = zeros_between(p, &lo, &middle) - 1;
            if left > 0 {
                // Shrink the left half so that it ends before the exact zero.
                let mut end = middle.clone();
                let mut step = &(&middle - &lo) / &Rational::from(2);
                while eval(p, &end).is_zero() || zeros_between(p, &lo, &end) != left {
                    end = &middle - &step;
                    step = &step / &Rational::from(2);
                }
                pending.push((lo, end));
            }
            let right = zeros_between(p, &middle, &hi);
            if right > 0 {
                let mut start = middle.clone();
                let mut step = &(&hi - &middle) / &Rational::from(2);
                while eval(p, &start).is_zero() || zeros_between(p, &start, &hi) != right {
                    start = &middle + &step;
                    step = &step / &Rational::from(2);
                }
                pending.push((start, hi));
            }
            continue;
        }
        pending.push((lo, middle.clone()));
        pending.push((middle, hi));
    }
    found.sort_by(|a, b| {
        a.lower()
            .partial_cmp(b.lower())
            .expect("rationals are ordered")
    });
    found
}

/// The sign of `h` at a zero of `p` (zero where `h` vanishes there too).
fn sign_at_zero(p: &[Rational], zero: &Zero, h: &[Rational]) -> Result<i8> {
    let h = trim(h.to_vec());
    if h.is_empty() {
        return Ok(0);
    }
    let mut zero = zero.clone();
    if let Zero::Interval(lo, hi) = &zero {
        let common = gcd(p, &h);
        if common.len() > 1 && zeros_between(&common, lo, hi) > 0 {
            return Ok(0);
        }
    }
    let free = Sturm::new(&square_free(&h));
    for _ in 0..MAX_BISECTIONS {
        match &zero {
            Zero::Exact(x) => return Ok(sign(&eval(&h, x))),
            Zero::Interval(lo, hi) => {
                let (a, b) = (sign(&eval(&h, lo)), sign(&eval(&h, hi)));
                if a != 0 && a == b && free.count(lo, hi) == 0 {
                    return Ok(a);
                }
            }
        }
        zero.bisect(p);
    }
    Err(Error::Accuracy(
        "the sign of a polynomial at a crossing could not be decided".into(),
    ))
}

// ---------------------------------------------------------------------------
// Polynomials with Gaussian rational coefficients.
// ---------------------------------------------------------------------------

fn g_add(a: &G, b: &G) -> G {
    (&a.0 + &b.0, &a.1 + &b.1)
}
fn g_sub(a: &G, b: &G) -> G {
    (&a.0 - &b.0, &a.1 - &b.1)
}
fn g_mul(a: &G, b: &G) -> G {
    (
        &(&a.0 * &b.0) - &(&a.1 * &b.1),
        &(&a.0 * &b.1) + &(&a.1 * &b.0),
    )
}
fn g_zero() -> G {
    (Rational::zero(), Rational::zero())
}
fn g_real(x: &Rational) -> G {
    (x.clone(), Rational::zero())
}

fn gp_mul(a: &[G], b: &[G]) -> GPoly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut result = vec![g_zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            result[i + j] = g_add(&result[i + j], &g_mul(x, y));
        }
    }
    result
}

/// `p(z0 + w t)` as a polynomial in `t`.
fn compose(p: &[G], z0: &G, w: &G) -> GPoly {
    let linear = [z0.clone(), w.clone()];
    let mut result: GPoly = Vec::new();
    for c in p.iter().rev() {
        result = gp_mul(&result, &linear);
        if result.is_empty() {
            result.push(c.clone());
        } else {
            result[0] = g_add(&result[0], c);
        }
    }
    result
}

fn parts(p: &[G]) -> (Poly, Poly) {
    (
        trim(p.iter().map(|c| c.0.clone()).collect()),
        trim(p.iter().map(|c| c.1.clone()).collect()),
    )
}

fn conjugate(p: &[G]) -> GPoly {
    p.iter().map(|(re, im)| (re.clone(), -im.clone())).collect()
}

fn real_poly(p: &[Rational]) -> GPoly {
    p.iter().map(g_real).collect()
}

/// Whether `u + i v` vanishes somewhere on `0 <= t <= 1`.
fn vanishes_on_unit(u: &[Rational], v: &[Rational]) -> bool {
    let common = match (u.is_empty(), v.is_empty()) {
        (true, true) => return true,
        (true, false) => v.to_vec(),
        (false, true) => u.to_vec(),
        (false, false) => gcd(u, v),
    };
    vanishes_on(&common, &Rational::zero(), &Rational::one())
}

/// Rotations `c` of a polynomial, tried until `Im (c p)` vanishes at no vertex.
fn rotations() -> impl Iterator<Item = G> {
    [
        (1, 0),
        (0, 1),
        (1, 1),
        (1, -1),
        (2, 1),
        (1, 2),
        (3, 1),
        (1, 3),
        (2, -1),
        (1, -2),
    ]
    .into_iter()
    .chain((4..64).map(|k| (k, 1)))
    .map(|(a, b)| (Rational::from(a), Rational::from(b)))
}

/// The number of zeros, with multiplicities, of `p` (Gaussian coefficients in
/// `lambda`) inside the closed counterclockwise polygon `vertices`; `None` where `p`
/// vanishes on its boundary. Argument principle: the winding number of `p` along the
/// boundary is half the sum of the Cauchy indices of `Re p / Im p` along its edges,
/// where `Im p` vanishes at no vertex (after a rotation of `p`).
fn zeros_inside(p: &[G], vertices: &[G]) -> Option<usize> {
    let edges = vertices
        .iter()
        .zip(vertices.iter().cycle().skip(1))
        .map(|(z0, z1)| compose(p, z0, &g_sub(z1, z0)))
        .collect::<Vec<_>>();
    for edge in &edges {
        let (u, v) = parts(edge);
        if vanishes_on_unit(&u, &v) {
            return None;
        }
    }
    for c in rotations() {
        let rotated = edges
            .iter()
            .map(|edge| edge.iter().map(|x| g_mul(&c, x)).collect::<GPoly>())
            .collect::<Vec<_>>();
        if rotated
            .iter()
            .any(|edge| edge.first().is_none_or(|v| v.1.is_zero()))
        {
            continue;
        }
        let mut total = 0_i64;
        for edge in &rotated {
            let (u, v) = parts(edge);
            total += cauchy_index(&u, &v);
        }
        return (total >= 0 && total % 2 == 0).then_some((total / 2) as usize);
    }
    None
}

/// Twice the signed area of a polygon.
fn signed_area(vertices: &[G]) -> Rational {
    vertices
        .iter()
        .zip(vertices.iter().cycle().skip(1))
        .fold(Rational::zero(), |sum, (a, b)| {
            &sum + &(&(&a.0 * &b.1) - &(&b.0 * &a.1))
        })
}

/// Half turns, modulo two, by which the continuation of the square root of `u + i v`
/// along `0 <= t <= 1` passes from the principal sheet to the other one: crossings of
/// the negative real axis, where the principal root is continuous from above.
fn cut_crossings(u: &[Rational], v: &[Rational]) -> Result<usize> {
    if v.is_empty() {
        return Ok(0);
    }
    let (zero, one) = (Rational::zero(), Rational::one());
    let mut flips = 0;
    // Leaving the cut at t = 0 downwards, or arriving on it from below at t = 1.
    let lowest_sign = |p: &[Rational]| p.iter().find(|c| !c.is_zero()).map_or(0, sign);
    if eval(v, &zero).is_zero() && sign(&eval(u, &zero)) < 0 && lowest_sign(v) < 0 {
        flips += 1;
    }
    if eval(v, &one).is_zero() && sign(&eval(u, &one)) < 0 {
        // v(1 - s) for small s > 0.
        let reflected = compose(&real_poly(v), &g_real(&one), &g_real(&-one.clone()));
        if lowest_sign(&parts(&reflected).0) < 0 {
            flips += 1;
        }
    }
    // Inside, v changes sign exactly at the zeros of its factors of odd multiplicity: those
    // are decided exactly, without separating any zero from the ends.
    let mut inner = odd_part(v);
    for end in [&zero, &one] {
        while inner.len() > 1 && eval(&inner, end).is_zero() {
            let linear = vec![-end.clone(), Rational::one()];
            inner = quotient(&inner, &linear);
        }
    }
    if inner.len() <= 1 {
        return Ok(flips % 2);
    }
    for zero_of_v in isolate(&inner) {
        // A sign change of v there; a crossing of the cut where u < 0.
        match sign_at_zero(&inner, &zero_of_v, u)? {
            0 => {
                return Err(Error::Accuracy(
                    "the sheet of a root along a planned path is undecided: its radicand vanishes on the path"
                        .into(),
                ));
            }
            s if s < 0 => flips += 1,
            _ => {}
        }
    }
    Ok(flips % 2)
}

// ---------------------------------------------------------------------------
// Polynomials in the variables of the connection.
// ---------------------------------------------------------------------------

/// The exponents of every monomial of the connection's table.
fn exponents(connection: &ExactConnection) -> Vec<Vec<u32>> {
    let n = connection.variables.len();
    let mut result = vec![vec![0_u32; n]];
    for &(parent, variable) in &connection.table.products {
        let mut e = result[parent as usize].clone();
        e[variable as usize] += 1;
        result.push(e);
    }
    result
}

/// `x(l) = start + l direction` of one variable, raised to powers.
struct ChordPowers {
    powers: Vec<Vec<Poly>>,
}

impl ChordPowers {
    fn new(start: &[Rational], direction: &[Rational], largest: &[u32]) -> Self {
        let powers = start
            .iter()
            .zip(direction)
            .zip(largest)
            .map(|((a, b), &largest)| {
                let linear = trim(vec![a.clone(), b.clone()]);
                let mut list = vec![vec![Rational::one()]];
                for _ in 0..largest {
                    let last = list.last().expect("one power");
                    list.push(product(last, &linear));
                }
                list
            })
            .collect();
        Self { powers }
    }

    fn monomial(&self, exponents: &[u32]) -> Poly {
        let mut result = vec![Rational::one()];
        for (v, &e) in exponents.iter().enumerate() {
            if e > 0 {
                result = product(&result, &self.powers[v][e as usize]);
            }
        }
        result
    }
}

fn product(a: &[Rational], b: &[Rational]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut result = vec![Rational::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            result[i + j] = &result[i + j] + &(x * y);
        }
    }
    trim(result)
}

fn add_scaled(target: &mut Poly, source: &[Rational], factor: &Rational) {
    if target.len() < source.len() {
        target.resize(source.len(), Rational::zero());
    }
    for (t, s) in target.iter_mut().zip(source) {
        *t = &*t + &(s * factor);
    }
}

/// A polynomial of the connection on the chord, `p(x(l))`.
fn on_chord(polynomial: &ExactPolynomial, exponents: &[Vec<u32>], chord: &ChordPowers) -> Poly {
    let mut result = Vec::new();
    for (index, coefficient) in &polynomial.terms {
        let line = chord.monomial(&exponents[*index as usize]);
        add_scaled(&mut result, &line, &Rational::from(coefficient.clone()));
    }
    trim(result)
}

/// `sum_v (c_v + w_v x_v(l)) dp/dx_v (x(l))` on the chord.
fn directional_on_chord(
    polynomial: &ExactPolynomial,
    exponents: &[Vec<u32>],
    chord: &ChordPowers,
    direction: &[(Rational, Rational)],
    start: &[Rational],
    step: &[Rational],
) -> Poly {
    let mut result = Vec::new();
    for (index, coefficient) in &polynomial.terms {
        let e = &exponents[*index as usize];
        for (v, &power) in e.iter().enumerate() {
            let (c, w) = &direction[v];
            if power == 0 || (c.is_zero() && w.is_zero()) {
                continue;
            }
            let mut lowered = e.clone();
            lowered[v] -= 1;
            let field = trim(vec![c + &(w * &start[v]), w * &step[v]]);
            let line = product(&chord.monomial(&lowered), &field);
            let factor = &Rational::from(coefficient.clone()) * &Rational::from(i64::from(power));
            add_scaled(&mut result, &line, &factor);
        }
    }
    trim(result)
}

fn polynomial_text(
    polynomial: &ExactPolynomial,
    exponents: &[Vec<u32>],
    variables: &[Symbol],
) -> String {
    let mut text = String::new();
    for (index, coefficient) in polynomial.terms.iter().rev() {
        let e = &exponents[*index as usize];
        let negative = coefficient.is_negative();
        let magnitude = if negative {
            -coefficient.clone()
        } else {
            coefficient.clone()
        };
        if text.is_empty() {
            if negative {
                text.push('-');
            }
        } else {
            text.push_str(if negative { " - " } else { " + " });
        }
        let factors = e
            .iter()
            .enumerate()
            .filter(|(_, p)| **p > 0)
            .map(|(v, &p)| {
                let name = variables[v].get_stripped_name().to_string();
                if p == 1 { name } else { format!("{name}^{p}") }
            })
            .collect::<Vec<_>>();
        if factors.is_empty() {
            text.push_str(&magnitude.to_string());
        } else {
            if !magnitude.is_one() {
                text.push_str(&format!("{magnitude}*"));
            }
            text.push_str(&factors.join("*"));
        }
    }
    if text.is_empty() { "0".into() } else { text }
}

/// A polynomial given as an expression, on the chord.
fn expression_on_chord(
    expression: &Atom,
    variables: &[Symbol],
    start: &[Rational],
    step: &[Rational],
) -> Result<Poly> {
    let parameter = symbol!("symbolica_amflow::complex_path_parameter");
    let l = Atom::var(parameter);
    let rules = variables
        .iter()
        .zip(start.iter().zip(step))
        .map(|(&variable, (a, b))| (variable, Atom::num(a.clone()) + &l * Atom::num(b.clone())))
        .collect::<BTreeMap<_, _>>();
    let substituted = expression
        .replace_map(|view, _, out| {
            if let AtomView::Var(var) = view
                && let Some(value) = rules.get(&var.get_symbol())
            {
                **out = value.clone();
            }
        })
        .expand();
    let fraction: RationalPolynomial<IntegerRing, u16> = substituted
        .try_to_rational_polynomial(&Q, &Z, None)
        .map_err(|e| Error::Unsupported(format!("a prescribed polynomial: {e}")))?;
    if !fraction.denominator.is_constant()
        || fraction
            .numerator
            .variables()
            .iter()
            .any(|v| *v != PolyVariable::Symbol(parameter))
    {
        return Err(Error::Unsupported(
            "a prescribed polynomial must be a polynomial with rational coefficients in the variables of the system".into(),
        ));
    }
    let denominator = Rational::from(fraction.denominator.get_constant());
    if fraction.numerator.is_constant() {
        return Ok(trim(vec![
            &Rational::from(fraction.numerator.get_constant()) / &denominator,
        ]));
    }
    Ok(trim(
        fraction
            .numerator
            .to_univariate_from_univariate(0)
            .coefficients()
            .iter()
            .map(|c| &Rational::from(c.clone()) / &denominator)
            .collect(),
    ))
}

/// Exact Gaussian point of the chord at a complex parameter, as variables.
fn chord_point(
    variables: &[Symbol],
    start: &[Rational],
    step: &[Rational],
    at: &G,
) -> BTreeMap<Symbol, Atom> {
    variables
        .iter()
        .enumerate()
        .map(|(v, &variable)| {
            let re = &start[v] + &(&at.0 * &step[v]);
            let im = &at.1 * &step[v];
            let value = if im.is_zero() {
                Atom::num(re)
            } else {
                Atom::num(symbolica::domains::float::Complex::new(re, im))
            };
            (variable, value)
        })
        .collect()
}

/// A short rational in the open interval `(lo, hi)`, next to `target`: the one with
/// the fewest decimal digits.
fn short_between(target: &Rational, lo: &Rational, hi: &Rational) -> Rational {
    let mut scale = Integer::from(10);
    for _ in 0..40 {
        let scaled = target * &Rational::from(scale.clone());
        let numerator = scaled.numerator_ref();
        let denominator = scaled.denominator_ref();
        let floor = numerator / denominator;
        for candidate in [
            floor.clone(),
            &floor + &Integer::one(),
            &floor - &Integer::one(),
        ] {
            let value = Rational::from((candidate, scale.clone()));
            if &value > lo && &value < hi {
                return value;
            }
        }
        scale = &scale * &Integer::from(10);
    }
    target.clone()
}

/// A crossing of the chord with a real singular polynomial.
struct Crossing {
    polynomial: usize,
    line: Poly,
    zero: Zero,
}

impl AlgebraicKernel {
    /// Plan a path from `source` to `destination` that crosses the real loci of the
    /// singular polynomials on the side that `prescription` selects (module `path`,
    /// `docs/complex-paths.md`).
    ///
    /// Between real points the straight segment is followed, and every crossing of a
    /// locus is bridged through one complex point. Where an end is complex, the
    /// straight segment is the path and must avoid every singular point. With a
    /// `germ` at the source the sheets of the roots at the destination are decided
    /// exactly ([`PlannedPath::germ`]); with `physical` sheets there a path that
    /// arrives on other sheets is refused.
    ///
    /// Refusals are [`Error::Unsupported`]: an end on a locus, a locus that the segment
    /// touches without crossing it, two loci crossed at one point, a complex singular
    /// polynomial that vanishes on the segment, more than
    /// [`PathPrescription::max_crossings`] crossings, a side that no rule decides, a
    /// bridge that no height clears, and roots that arrive on other sheets.
    pub fn plan_path(
        &self,
        source: &BTreeMap<Symbol, Atom>,
        destination: &BTreeMap<Symbol, Atom>,
        prescription: &PathPrescription,
        germ: Option<&RootGerm>,
        physical: Option<&RootGerm>,
        context: &RunContext,
    ) -> Result<PlannedPath> {
        context.cancellation.check()?;
        let connection = &*self.connection;
        let variables = &connection.variables;
        // Sheets name exactly the registered roots; physical sheets at the destination can
        // only be checked from the sheets at the source.
        self.validate_germ(germ, "source")?;
        self.validate_germ(physical, "physical")?;
        if physical.is_some() && germ.is_none() {
            return Err(Error::InvalidInput(
                "physical sheets at the destination of a planned path need the sheets at its source"
                    .into(),
            ));
        }
        for rule in &prescription.rules {
            if let SideRule::Direction(direction) = rule {
                for name in direction.constant.keys().chain(direction.scaling.keys()) {
                    if !variables.contains(name) {
                        return Err(Error::InvalidInput(format!(
                            "a prescribed direction names {}, which is not a variable of the system",
                            name.get_stripped_name()
                        )));
                    }
                }
            }
        }
        let start = gaussian_coordinates(variables, source)?;
        let end = gaussian_coordinates(variables, destination)?;
        let orders = connection.orders;
        if start.iter().chain(&end).any(|(_, im)| !im.is_zero()) {
            // A complex end: the straight segment, which must avoid every singular
            // point.
            let segment = Segment::new_gaussian(connection, &start, &end, orders, context)?;
            singularities_of(&segment, context)?;
            let mut planned = PlannedPath {
                points: vec![destination.clone()],
                crossings: Vec::new(),
                germ: None,
            };
            planned.germ = self.predicted_germ(&start, &end, germ)?;
            check_physical(&planned, physical)?;
            return Ok(planned);
        }
        let start = start.into_iter().map(|(re, _)| re).collect::<Vec<_>>();
        let end = end.into_iter().map(|(re, _)| re).collect::<Vec<_>>();
        let step = start
            .iter()
            .zip(&end)
            .map(|(a, b)| b - a)
            .collect::<Vec<_>>();
        let exponents = exponents(connection);
        let mut largest = vec![0_u32; variables.len()];
        for e in &exponents {
            for (l, &x) in largest.iter_mut().zip(e) {
                *l = (*l).max(x);
            }
        }
        let chord = ChordPowers::new(&start, &step, &largest);
        let (zero, one) = (Rational::zero(), Rational::one());
        let refuse = |why: String| Error::Unsupported(format!("no prescribed path: {why}"));
        let text = |index: usize| {
            let polynomial = &connection.singular[index];
            let real = polynomial_text(&polynomial.real, &exponents, variables);
            if polynomial.imaginary.terms.is_empty() {
                real
            } else {
                format!(
                    "{real} + i ({})",
                    polynomial_text(&polynomial.imaginary, &exponents, variables)
                )
            }
        };
        // The singular polynomials on the chord, and their crossings.
        let mut lines = Vec::new();
        let mut crossings = Vec::new();
        for (index, polynomial) in connection.singular.iter().enumerate() {
            context.cancellation.check()?;
            if polynomial.order >= orders {
                continue;
            }
            let real = on_chord(&polynomial.real, &exponents, &chord);
            let imaginary = on_chord(&polynomial.imaginary, &exponents, &chord);
            if real.is_empty() && imaginary.is_empty() {
                return Err(refuse(format!(
                    "the straight segment lies on the locus {} = 0",
                    text(index)
                )));
            }
            if !imaginary.is_empty() {
                if vanishes_on_unit(&real, &imaginary) {
                    return Err(refuse(
                        "the straight segment meets a singular point of a complex singular polynomial"
                            .into(),
                    ));
                }
                let length = real.len().max(imaginary.len());
                let line = (0..length)
                    .map(|k| {
                        (
                            real.get(k).cloned().unwrap_or_else(Rational::zero),
                            imaginary.get(k).cloned().unwrap_or_else(Rational::zero),
                        )
                    })
                    .collect::<GPoly>();
                lines.push((index, line));
                continue;
            }
            if eval(&real, &zero).is_zero() || eval(&real, &one).is_zero() {
                return Err(refuse(format!(
                    "an end of the path lies on the locus {} = 0",
                    text(index)
                )));
            }
            lines.push((index, real_poly(&real)));
            let free = square_free(&real);
            if free.len() <= 1 || zeros_between(&free, &zero, &one) == 0 {
                continue;
            }
            let multiple = gcd(&real, &derivative(&real));
            if multiple.len() > 1 && zeros_between(&multiple, &zero, &one) > 0 {
                return Err(refuse(format!(
                    "the straight segment touches the locus {} = 0 without crossing it simply",
                    text(index)
                )));
            }
            for zero in isolate(&free) {
                crossings.push(Crossing {
                    polynomial: index,
                    line: real.clone(),
                    zero,
                });
            }
        }
        if crossings.len() > prescription.max_crossings {
            return Err(refuse(format!(
                "the straight segment crosses {} loci, more than {}",
                crossings.len(),
                prescription.max_crossings
            )));
        }
        // Separate the crossings, or refuse two at one point. Halving one pair of intervals
        // can reorder the crossings, so every adjacent pair is checked again until all are
        // disjoint.
        let by_lower = |a: &Crossing, b: &Crossing| {
            a.zero
                .lower()
                .partial_cmp(b.zero.lower())
                .expect("rationals are ordered")
        };
        let mut separated = false;
        for _ in 0..MAX_BISECTIONS {
            crossings.sort_by(by_lower);
            let Some(i) = (1..crossings.len())
                .find(|&i| crossings[i - 1].zero.upper() >= crossings[i].zero.lower())
            else {
                separated = true;
                break;
            };
            let common = gcd(&crossings[i - 1].line, &crossings[i].line);
            let lo = crossings[i - 1]
                .zero
                .lower()
                .clone()
                .max(crossings[i].zero.lower().clone());
            let hi = crossings[i - 1]
                .zero
                .upper()
                .clone()
                .min(crossings[i].zero.upper().clone());
            if common.len() > 1 && vanishes_on(&common, &lo, &hi) {
                return Err(refuse(format!(
                    "the loci {} = 0 and {} = 0 cross the straight segment at one point",
                    text(crossings[i - 1].polynomial),
                    text(crossings[i].polynomial)
                )));
            }
            let (left, right) = crossings.split_at_mut(i);
            let (a, b) = (&mut left[i - 1], &mut right[0]);
            a.zero.bisect(&a.line);
            b.zero.bisect(&b.line);
        }
        if !separated {
            return Err(Error::Accuracy(
                "the crossings of the straight segment could not be separated".into(),
            ));
        }
        // Rules on the chord: the field of a direction, or a declared polynomial.
        enum RuleLine {
            Direction(Vec<(Rational, Rational)>),
            Polynomial(Poly, Prescription),
        }
        let rules = prescription
            .rules
            .iter()
            .map(|rule| -> Result<RuleLine> {
                Ok(match rule {
                    SideRule::Direction(direction) => RuleLine::Direction(
                        variables
                            .iter()
                            .map(|v| {
                                (
                                    direction
                                        .constant
                                        .get(v)
                                        .cloned()
                                        .unwrap_or_else(Rational::zero),
                                    direction
                                        .scaling
                                        .get(v)
                                        .cloned()
                                        .unwrap_or_else(Rational::zero),
                                )
                            })
                            .collect(),
                    ),
                    SideRule::Polynomial {
                        polynomial,
                        prescription,
                    } => RuleLine::Polynomial(
                        expression_on_chord(polynomial, variables, &start, &step)?,
                        *prescription,
                    ),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        // The side of every crossing: the sign of Im lambda.
        let mut sides = Vec::with_capacity(crossings.len());
        for crossing in &crossings {
            context.cancellation.check()?;
            let slope = sign_at_zero(&crossing.line, &crossing.zero, &derivative(&crossing.line))?;
            let mut decided = None;
            for (rule_index, rule) in rules.iter().enumerate() {
                let upward = match rule {
                    RuleLine::Direction(field) => {
                        let h = directional_on_chord(
                            &connection.singular[crossing.polynomial].real,
                            &exponents,
                            &chord,
                            field,
                            &start,
                            &step,
                        );
                        match sign_at_zero(&crossing.line, &crossing.zero, &h)? {
                            0 => continue,
                            s => s * slope > 0,
                        }
                    }
                    RuleLine::Polynomial(h, prescription) => {
                        // The declared polynomial must vanish simply at the crossing.
                        if sign_at_zero(&crossing.line, &crossing.zero, h)? != 0 {
                            continue;
                        }
                        let s = sign_at_zero(&crossing.line, &crossing.zero, &derivative(h))?;
                        if s == 0 {
                            continue;
                        }
                        let wanted = if *prescription == Prescription::PlusI0 {
                            1
                        } else {
                            -1
                        };
                        s * wanted > 0
                    }
                };
                decided = Some((rule_index, upward));
                break;
            }
            let Some((rule, upward)) = decided else {
                return Err(refuse(format!(
                    "no rule of the prescription decides the side of {} = 0",
                    text(crossing.polynomial)
                )));
            };
            sides.push((rule, upward, slope));
        }
        // The bridges.
        let mut planned = Vec::with_capacity(crossings.len());
        let half = Rational::from((1, 2));
        let quarter = Rational::from((1, 4));
        // Every bridge stays in its own cell: between the middles of the gaps to the
        // neighbouring crossings, so that bridges neither overlap nor turn back.
        let cell_ends = (0..=crossings.len())
            .map(|k| {
                if k == 0 {
                    zero.clone()
                } else if k == crossings.len() {
                    one.clone()
                } else {
                    &(crossings[k - 1].zero.upper() + crossings[k].zero.lower()) * &half
                }
            })
            .collect::<Vec<_>>();
        for (i, crossing) in crossings.iter().enumerate() {
            let (rule, upward, slope) = sides[i];
            let (left, right) = (cell_ends[i].clone(), cell_ends[i + 1].clone());
            // The crossing's interval, small against its clearance from both ends of its cell.
            let mut zero_of = crossing.zero.clone();
            let mut clear_of_ends = false;
            for _ in 0..MAX_BISECTIONS {
                let clearance = (zero_of.lower() - &left).min(&right - zero_of.upper());
                if clearance > Rational::zero()
                    && &(zero_of.upper() - zero_of.lower()) * &Rational::from(8) < clearance
                {
                    clear_of_ends = true;
                    break;
                }
                zero_of.bisect(&crossing.line);
            }
            if !clear_of_ends {
                return Err(Error::Accuracy(format!(
                    "the crossing of {} = 0 could not be separated from the ends of its bridge",
                    text(crossing.polynomial)
                )));
            }
            let mut length: Option<Rational> = None;
            let mut found = None;
            'lengths: for _ in 0..BRIDGE_LENGTHS {
                let room = |zero: &Zero| {
                    let middle = &(zero.lower() + zero.upper()) * &half;
                    let room = (&middle - &left).min(&right - &middle);
                    (middle, room)
                };
                let wanted = length.clone().unwrap_or_else(|| &room(&zero_of).1 * &half);
                for _ in 0..MAX_BISECTIONS {
                    if &(zero_of.upper() - zero_of.lower()) * &Rational::from(4) < wanted {
                        break;
                    }
                    zero_of.bisect(&crossing.line);
                }
                let (middle, _) = room(&zero_of);
                let current = wanted.clone();
                length = Some(&current * &quarter);
                let slack = &current * &quarter;
                let a = short_between(
                    &(&middle - &current),
                    &(&(&middle - &current) - &slack),
                    &(&(&middle - &current) + &slack),
                );
                let b = short_between(
                    &(&middle + &current),
                    &(&(&middle + &current) - &slack),
                    &(&(&middle + &current) + &slack),
                );
                if !(a > left && &a < zero_of.lower() && &b > zero_of.upper() && b < right) {
                    continue;
                }
                let center = &(&a + &b) * &half;
                let width = &b - &a;
                let mut height = half.clone();
                for _ in 0..BRIDGE_HEIGHTS {
                    context.cancellation.check()?;
                    let eta = if upward {
                        height.clone()
                    } else {
                        -height.clone()
                    };
                    let apex = (center.clone(), &eta * &width);
                    // A small dip to the other side holds the crossing inside.
                    let dip = (
                        center.clone(),
                        &(&-eta.clone() * &width) / &Rational::from(64),
                    );
                    let mut polygon = vec![g_real(&a), dip, g_real(&b), apex.clone()];
                    if signed_area(&polygon).is_negative() {
                        polygon.reverse();
                    }
                    let clear = lines.iter().all(|(index, line)| {
                        let wanted = usize::from(*index == crossing.polynomial);
                        zeros_inside(line, &polygon) == Some(wanted)
                    });
                    if clear {
                        found = Some((a.clone(), b.clone(), apex));
                        break 'lengths;
                    }
                    height = &height * &quarter;
                }
            }
            let Some((a, b, apex)) = found else {
                return Err(refuse(format!(
                    "no bridge over {} = 0 encloses that locus alone",
                    text(crossing.polynomial)
                )));
            };
            let roots = self.vanishing_roots(crossing, &exponents, &chord)?;
            planned.push((
                PlannedCrossing {
                    polynomial: text(crossing.polynomial),
                    parameter: zero_of.approximation(),
                    interval: (zero_of.lower().clone(), zero_of.upper().clone()),
                    side: if (slope > 0) == upward {
                        Prescription::PlusI0
                    } else {
                        Prescription::MinusI0
                    },
                    rule,
                    roots,
                    bridge: (a.clone(), b.clone(), apex.1.clone()),
                },
                [g_real(&a), apex, g_real(&b)],
            ));
        }
        let mut path_parameters: Vec<G> = Vec::new();
        for (_, bridge) in &planned {
            path_parameters.extend(bridge.iter().cloned());
        }
        path_parameters.push(g_real(&one));
        // No segment of length zero.
        path_parameters.dedup();
        let points = path_parameters
            .iter()
            .map(|at| chord_point(variables, &start, &step, at))
            .collect::<Vec<_>>();
        let mut parameters = vec![g_zero()];
        parameters.extend(path_parameters);
        let germ = self.chord_germ(&parameters, &exponents, &chord, germ)?;
        let planned = PlannedPath {
            points,
            crossings: planned.into_iter().map(|(crossing, _)| crossing).collect(),
            germ,
        };
        check_physical(&planned, physical)?;
        Ok(planned)
    }

    /// A germ names exactly the registered roots; a system without roots has none.
    fn validate_germ(&self, germ: Option<&RootGerm>, what: &str) -> Result<()> {
        let roots = &self.connection.roots;
        match germ {
            None => Ok(()),
            Some(germ)
                if !roots.is_empty()
                    && germ.sheets.len() == roots.len()
                    && roots
                        .iter()
                        .all(|root| germ.sheets.contains_key(&root.symbol)) =>
            {
                Ok(())
            }
            Some(_) => Err(Error::InvalidInput(format!(
                "the {what} sheets of a planned path must name exactly the registered roots"
            ))),
        }
    }

    /// The roots whose radicands vanish or have a pole at a crossing.
    fn vanishing_roots(
        &self,
        crossing: &Crossing,
        exponents: &[Vec<u32>],
        chord: &ChordPowers,
    ) -> Result<Vec<Symbol>> {
        let connection = &*self.connection;
        let mut result = Vec::new();
        for root in &connection.roots {
            let at_crossing = |polynomial: &ExactPolynomial| -> Result<bool> {
                let line = on_chord(polynomial, exponents, chord);
                Ok(sign_at_zero(&crossing.line, &crossing.zero, &line)? == 0)
            };
            // A factor of any power, of the radicand or of its denominator, or the numerator
            // of a complex radicand.
            let mut vanishes = false;
            match &root.radicand {
                Radicand::Real { factors, .. } => {
                    for &(factor, _) in factors {
                        vanishes |= at_crossing(&connection.factors[factor])?;
                    }
                }
                Radicand::Complex {
                    real,
                    imaginary,
                    denominator,
                    ..
                } => {
                    vanishes = at_crossing(real)? && at_crossing(imaginary)?;
                    for &(factor, _) in denominator {
                        vanishes |= at_crossing(&connection.factors[factor])?;
                    }
                }
            }
            if vanishes {
                result.push(root.symbol);
            }
        }
        Ok(result)
    }

    /// The radicand of every root on the chord's complex line, as a polynomial in
    /// `lambda` whose argument is that of the radicand: the numerator times the
    /// conjugate of the denominator is formed on every edge.
    #[allow(clippy::type_complexity)]
    fn chord_radicands(
        &self,
        exponents: &[Vec<u32>],
        chord: &ChordPowers,
    ) -> Vec<(i8, Vec<GPoly>, Vec<GPoly>)> {
        let connection = &*self.connection;
        connection
            .roots
            .iter()
            .map(|root| match &root.radicand {
                Radicand::Real { constant, factors } => {
                    let mut numerator = Vec::new();
                    let mut denominator = Vec::new();
                    for &(factor, power) in factors {
                        let line =
                            real_poly(&on_chord(&connection.factors[factor], exponents, chord));
                        for _ in 0..power.unsigned_abs() {
                            if power > 0 {
                                numerator.push(line.clone());
                            } else {
                                denominator.push(line.clone());
                            }
                        }
                    }
                    (sign(constant), numerator, denominator)
                }
                Radicand::Complex {
                    constant,
                    real,
                    imaginary,
                    denominator: powers,
                } => {
                    let re = on_chord(real, exponents, chord);
                    let im = on_chord(imaginary, exponents, chord);
                    // re + i im with real-coefficient parts, at complex lambda.
                    let length = re.len().max(im.len());
                    let line = (0..length)
                        .map(|k| {
                            (
                                re.get(k).cloned().unwrap_or_else(Rational::zero),
                                im.get(k).cloned().unwrap_or_else(Rational::zero),
                            )
                        })
                        .collect::<GPoly>();
                    let mut denominator = Vec::new();
                    for &(factor, power) in powers {
                        let line =
                            real_poly(&on_chord(&connection.factors[factor], exponents, chord));
                        for _ in 0..power {
                            denominator.push(line.clone());
                        }
                    }
                    (sign(constant), vec![line], denominator)
                }
            })
            .collect()
    }

    /// The sheets at the end of a polygonal path in the chord's complex line, from
    /// those at its start.
    fn chord_germ(
        &self,
        parameters: &[G],
        exponents: &[Vec<u32>],
        chord: &ChordPowers,
        germ: Option<&RootGerm>,
    ) -> Result<Option<RootGerm>> {
        let Some(germ) = germ else {
            return Ok(None);
        };
        let connection = &*self.connection;
        if connection.roots.is_empty() {
            return Ok(None);
        }
        let radicands = self.chord_radicands(exponents, chord);
        let mut sheets = BTreeMap::new();
        for (root, (constant, numerator, denominator)) in connection.roots.iter().zip(&radicands) {
            let mut flips = 0;
            for pair in parameters.windows(2) {
                let w = g_sub(&pair[1], &pair[0]);
                let mut edge: GPoly = vec![g_real(&Rational::from(i64::from(*constant)))];
                // A constant of zero cannot occur: the radicand would vanish.
                for line in numerator {
                    edge = gp_mul(&edge, &compose(line, &pair[0], &w));
                }
                for line in denominator {
                    edge = gp_mul(&edge, &conjugate(&compose(line, &pair[0], &w)));
                }
                let (u, v) = parts(&edge);
                if vanishes_on_unit(&u, &v) {
                    return Err(Error::Unsupported(
                        "no prescribed path: it meets a branch point of a root".into(),
                    ));
                }
                flips += cut_crossings(&u, &v)?;
            }
            let at_source = germ.sheets.get(&root.symbol).copied().ok_or_else(|| {
                Error::InvalidInput(
                    "algebraic root germ must name exactly the registered roots".into(),
                )
            })?;
            let flipped = flips % 2 == 1;
            sheets.insert(
                root.symbol,
                match (at_source, flipped) {
                    (RootSheet::Principal, false) | (RootSheet::Opposite, true) => {
                        RootSheet::Principal
                    }
                    _ => RootSheet::Opposite,
                },
            );
        }
        Ok(Some(RootGerm { sheets }))
    }

    /// The sheets at the end of a straight segment between Gaussian points.
    fn predicted_germ(
        &self,
        start: &[G],
        end: &[G],
        germ: Option<&RootGerm>,
    ) -> Result<Option<RootGerm>> {
        let Some(germ) = germ else {
            return Ok(None);
        };
        let connection = &*self.connection;
        if connection.roots.is_empty() {
            return Ok(None);
        }
        // The chord in Gaussian coordinates: x = start + t (end - start). The
        // polynomials of the radicands are formed by composing every monomial.
        let exponents = exponents(connection);
        let step = start
            .iter()
            .zip(end)
            .map(|(a, b)| g_sub(b, a))
            .collect::<Vec<_>>();
        let monomial = |e: &[u32]| -> GPoly {
            let mut result = vec![g_real(&Rational::one())];
            for (v, &power) in e.iter().enumerate() {
                for _ in 0..power {
                    result = gp_mul(&result, &[start[v].clone(), step[v].clone()]);
                }
            }
            result
        };
        let on_line = |polynomial: &ExactPolynomial| -> GPoly {
            let mut result: GPoly = Vec::new();
            for (index, coefficient) in &polynomial.terms {
                let line = monomial(&exponents[*index as usize]);
                let c = Rational::from(coefficient.clone());
                if result.len() < line.len() {
                    result.resize(line.len(), g_zero());
                }
                for (t, x) in result.iter_mut().zip(&line) {
                    *t = g_add(t, &g_mul(x, &g_real(&c)));
                }
            }
            result
        };
        let mut sheets = BTreeMap::new();
        for root in &connection.roots {
            let mut edge: GPoly;
            match &root.radicand {
                Radicand::Real { constant, factors } => {
                    edge = vec![g_real(&Rational::from(i64::from(sign(constant))))];
                    for &(factor, power) in factors {
                        let line = on_line(&connection.factors[factor]);
                        for _ in 0..power.unsigned_abs() {
                            edge = if power > 0 {
                                gp_mul(&edge, &line)
                            } else {
                                gp_mul(&edge, &conjugate(&line))
                            };
                        }
                    }
                }
                Radicand::Complex {
                    constant,
                    real,
                    imaginary,
                    denominator,
                } => {
                    let (re, im) = (on_line(real), on_line(imaginary));
                    let length = re.len().max(im.len());
                    let i = (Rational::zero(), Rational::one());
                    edge = (0..length)
                        .map(|k| {
                            let a = re.get(k).cloned().unwrap_or_else(g_zero);
                            let b = im.get(k).cloned().unwrap_or_else(g_zero);
                            g_add(&a, &g_mul(&i, &b))
                        })
                        .collect();
                    edge = gp_mul(&edge, &[g_real(&Rational::from(i64::from(sign(constant))))]);
                    for &(factor, power) in denominator {
                        let line = conjugate(&on_line(&connection.factors[factor]));
                        for _ in 0..power {
                            edge = gp_mul(&edge, &line);
                        }
                    }
                }
            }
            let (u, v) = parts(&edge);
            if vanishes_on_unit(&u, &v) {
                return Err(Error::Unsupported(
                    "no prescribed path: the segment meets a branch point of a root".into(),
                ));
            }
            let flipped = cut_crossings(&u, &v)? == 1;
            let at_source = germ.sheets.get(&root.symbol).copied().ok_or_else(|| {
                Error::InvalidInput(
                    "algebraic root germ must name exactly the registered roots".into(),
                )
            })?;
            sheets.insert(
                root.symbol,
                match (at_source, flipped) {
                    (RootSheet::Principal, false) | (RootSheet::Opposite, true) => {
                        RootSheet::Principal
                    }
                    _ => RootSheet::Opposite,
                },
            );
        }
        Ok(Some(RootGerm { sheets }))
    }

    /// Transport along the path that [`Self::plan_path`] plans for the request's
    /// source and destination. The sheets that the transport reports at the
    /// destination must be those that the plan decided exactly, and, with `physical`,
    /// those. Returns the solution and the plan.
    pub fn transport_prescribed(
        &self,
        request: &KernelRequest<'_>,
        prescription: &PathPrescription,
        physical: Option<&RootGerm>,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(KernelSolution, PlannedPath)> {
        let planned = self.plan_path(
            request.source,
            request.destination,
            prescription,
            request.germ,
            physical,
            context,
        )?;
        let solution = self.transport_path(request, planned.waypoints(), options, context)?;
        if planned.germ.is_some() && solution.germ != planned.germ {
            return Err(Error::Accuracy(
                "the transported root sheets differ from those decided exactly for the planned path"
                    .into(),
            ));
        }
        Ok((solution, planned))
    }
}

fn check_physical(planned: &PlannedPath, physical: Option<&RootGerm>) -> Result<()> {
    let Some(physical) = physical else {
        return Ok(());
    };
    let Some(germ) = &planned.germ else {
        return Err(Error::InvalidInput(
            "physical sheets at the destination of a planned path could not be checked".into(),
        ));
    };
    if germ == physical {
        return Ok(());
    }
    for (symbol, sheet) in &germ.sheets {
        if physical.sheets.get(symbol) != Some(sheet) {
            return Err(Error::Unsupported(format!(
                "no prescribed path: the root {} arrives on its {} sheet, not on the physical one",
                symbol.get_stripped_name(),
                if *sheet == RootSheet::Principal {
                    "principal"
                } else {
                    "opposite"
                }
            )));
        }
    }
    Err(Error::InvalidInput(
        "physical sheets must name exactly the registered roots".into(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64, d: i64) -> Rational {
        Rational::from((n, d))
    }
    fn g(a: (i64, i64), b: (i64, i64)) -> G {
        (q(a.0, a.1), q(b.0, b.1))
    }

    #[test]
    fn zeros_inside_counts_by_the_argument_principle() {
        // (lambda - (1/2 + i/5)) (lambda - 3) (lambda - (1/2 - i/5))
        let p = gp_mul(
            &gp_mul(
                &[g((-1, 2), (-1, 5)), g((1, 1), (0, 1))],
                &[g((-3, 1), (0, 1)), g((1, 1), (0, 1))],
            ),
            &[g((-1, 2), (1, 5)), g((1, 1), (0, 1))],
        );
        let triangle = vec![g((0, 1), (0, 1)), g((1, 1), (0, 1)), g((1, 2), (1, 2))];
        assert_eq!(zeros_inside(&p, &triangle), Some(1));
        let lower = vec![g((0, 1), (0, 1)), g((1, 2), (-1, 2)), g((1, 1), (0, 1))];
        assert_eq!(zeros_inside(&p, &lower), Some(1));
        let large = vec![
            g((-1, 1), (-1, 1)),
            g((4, 1), (-1, 1)),
            g((4, 1), (1, 1)),
            g((-1, 1), (1, 1)),
        ];
        assert_eq!(zeros_inside(&p, &large), Some(3));
        let small = vec![g((0, 1), (0, 1)), g((1, 1), (0, 1)), g((1, 2), (1, 10))];
        assert_eq!(zeros_inside(&p, &small), Some(0));
        // A double zero counts twice; a zero on the boundary is reported.
        let double = gp_mul(
            &[g((-1, 2), (-1, 5)), g((1, 1), (0, 1))],
            &[g((-1, 2), (-1, 5)), g((1, 1), (0, 1))],
        );
        assert_eq!(zeros_inside(&double, &triangle), Some(2));
        let through = vec![g((0, 1), (0, 1)), g((1, 1), (0, 1)), g((1, 2), (1, 5))];
        assert_eq!(zeros_inside(&p, &through), None);
    }

    #[test]
    fn cut_crossings_follow_the_principal_root() {
        // lambda^2 - 1 + i eps along the real segment from 0 to 2: Im < 0 throughout,
        // the radicand passes from the negative to the positive axis below the cut,
        // which it leaves at -1: no crossing of the cut inside, but the start on
        // `-1 + 0 i` lies on the cut and the path leaves it downwards.
        let u = vec![q(-1, 1), q(0, 1), q(4, 1)]; // -1 + 4 t^2
        let v = vec![q(0, 1), q(-1, 1)]; // -t
        assert_eq!(cut_crossings(&u, &v).unwrap(), 1);
        // The same upwards: none.
        let v = vec![q(0, 1), q(1, 1)];
        assert_eq!(cut_crossings(&u, &v).unwrap(), 0);
        // Around the origin once: z = e^(i phi) approximated by a square path is
        // checked by two edges crossing the negative axis once.
        let u = vec![q(-1, 1)];
        let v = vec![q(1, 1), q(-2, 1)]; // from +i to -i through -1
        assert_eq!(cut_crossings(&u, &v).unwrap(), 1);
    }

    #[test]
    fn isolation_and_signs_are_exact() {
        // (2 l - 1)(3 l - 1)(l^2 - 1/2)
        let p = product(
            &product(&[q(-1, 1), q(2, 1)], &[q(-1, 1), q(3, 1)]),
            &[q(-1, 2), q(0, 1), q(1, 1)],
        );
        let zeros = isolate(&p);
        assert_eq!(zeros.len(), 3);
        let approximations = zeros.iter().map(Zero::approximation).collect::<Vec<_>>();
        assert!((approximations[0] - 1.0 / 3.0).abs() < 0.2);
        // l - 1/2 vanishes at the second, is positive at the third.
        let h = vec![q(-1, 2), q(1, 1)];
        assert_eq!(sign_at_zero(&p, &zeros[1], &h).unwrap(), 0);
        assert_eq!(sign_at_zero(&p, &zeros[2], &h).unwrap(), 1);
        assert_eq!(sign_at_zero(&p, &zeros[0], &h).unwrap(), -1);
    }
}
