//! A unit-mass two-line bubble dressed by a two-loop massless propagator.
//! Reduce tensor numerators by rotations about the transfer, the five-line
//! massless kite by its triangle IBP, and pinches by the massless G function.
use crate::{ComplexFloat as C, Error, Integral, IntegralFamily, Precision, Result};
use std::collections::BTreeMap;
use symbolica::domains::float::RoundingDirection::Nearest;
use symbolica::prelude::*;

type Q = Rational;
type Poly<const N: usize> = BTreeMap<[i32; N], Q>;
type Powers = [i32; 5];
type Moments = BTreeMap<([i32; 6], bool), Q>;

fn add<K: Ord>(p: &mut BTreeMap<K, Q>, k: K, c: Q) {
    if !c.is_zero() {
        *p.entry(k).or_insert_with(Q::zero) += c;
    }
}
fn unit<const N: usize>() -> Poly<N> {
    BTreeMap::from([([0; N], Q::one())])
}
fn var<const N: usize>(i: usize) -> Poly<N> {
    let mut k = [0; N];
    k[i] = 1;
    BTreeMap::from([(k, Q::one())])
}
fn combine<const N: usize>(mut a: Poly<N>, b: &Poly<N>, factor: Q) -> Poly<N> {
    for (k, v) in b {
        add(&mut a, *k, v * &factor)
    }
    a.retain(|_, v| !v.is_zero());
    a
}
fn mul<const N: usize>(a: &Poly<N>, b: &Poly<N>) -> Poly<N> {
    let mut out = Poly::new();
    for (x, u) in a {
        for (y, v) in b {
            add(&mut out, std::array::from_fn(|i| x[i] + y[i]), u * v)
        }
    }
    out.retain(|_, v| !v.is_zero());
    out
}
fn scaled<const N: usize>(a: &Poly<N>, k: i64, den: i64) -> Poly<N> {
    combine(Poly::new(), a, Q::from((k, den)))
}
fn quotient<const N: usize>(p: &Poly<N>, variable: usize) -> Poly<N> {
    p.iter()
        .map(|(k, c)| {
            let mut k = *k;
            k[variable] -= 1;
            (k, c.clone())
        })
        .collect()
}
// 2 X.Y = X²+Y²-(X-Y)².
fn dot<const N: usize>(x: usize, y: usize, xy: usize) -> Poly<N> {
    let mut p = Poly::new();
    for (i, s) in [(x, 1), (y, 1), (xy, -1)] {
        p = combine(p, &var(i), Q::from((s, 2)))
    }
    p
}

type Route = (usize, Vec<Atom>);
struct Chart {
    family: IntegralFamily,
    slots: Vec<Option<usize>>,
}

fn delta(a: &[Atom], b: &[Atom]) -> Vec<Atom> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}
fn signed(a: &[Atom], s: i64) -> Vec<Atom> {
    a.iter().map(|x| x * Atom::num(s)).collect()
}
fn same(a: &[Atom], b: &[Atom]) -> bool {
    a == b || a.iter().zip(b).all(|(x, y)| x == &(-y))
}

fn chart(f: &IntegralFamily) -> Result<Option<Chart>> {
    if f.dimension != 3
        || f.loops.len() != 4
        || !f.external.is_empty()
        || !(6..=8).contains(&f.physical_propagators)
    {
        return Ok(None);
    }
    f.validate()?;
    let mut zero = Vec::<Route>::new();
    let mut massive = Vec::<Route>::new();
    for (i, p) in f.propagators[..f.physical_propagators].iter().enumerate() {
        if p.scalar_products.iter().any(|x| Q::try_from(x).is_err()) {
            return Ok(None);
        }
        let v = match crate::regions::branch(p, 4) {
            Ok(v) => v,
            Err(Error::Unsupported(_)) => return Ok(None),
            Err(e) => return Err(e),
        };
        let j = v
            .iter()
            .position(|x| !x.is_zero())
            .expect("rank-one branch");
        if p.scalar_products[(0..j).map(|k| 4 - k).sum::<usize>()] != Atom::num(1) {
            return Ok(None);
        }
        if p.constant.is_zero() {
            zero.push((i, v))
        } else if p.constant == Atom::num(-1) {
            massive.push((i, v))
        } else {
            return Ok(None);
        }
    }
    let [(_, z), (_, z2)] = massive.as_slice() else {
        return Ok(None);
    };
    for s in [1, -1] {
        let transfer = delta(z, &signed(z2, s));
        for (j, (_, q)) in zero.iter().enumerate() {
            for (_, r) in &zero[j + 1..] {
                for sx in [1, -1] {
                    for sy in [1, -1] {
                        let x = signed(q, sx);
                        let y = signed(r, sy);
                        let standard = [
                            transfer.clone(),
                            x.clone(),
                            delta(&transfer, &x),
                            y.clone(),
                            delta(&transfer, &y),
                            delta(&x, &y),
                        ];
                        let mut slots = vec![None; f.physical_propagators];
                        for (idx, v) in &zero {
                            slots[*idx] = standard.iter().position(|w| same(v, w));
                        }
                        if zero.iter().any(|(idx, _)| slots[*idx].is_none()) {
                            continue;
                        }
                        let basis = vec![transfer.clone(), x, y, z.clone()];
                        let det = crate::algebra::determinant(basis.clone());
                        if det != Atom::num(1) && det != Atom::num(-1) {
                            continue;
                        }
                        return Ok(Some(Chart {
                            family: f.transform_loops(&crate::algebra::inverse(&basis)?)?,
                            slots,
                        }));
                    }
                }
            }
        }
    }
    Ok(None)
}

// Variables in the chart: P, x, y, z. Monomials: P², x², (x-P)²,
// y², (y-P)², (x-y)². Decompose z=P/2+v at fixed P. Canceling either
// massive denominator leaves only a shifted tadpole and a homogeneous
// massless P integration, so P.z=t/2 and z²=-1 modulo scaleless pinches.
fn scalar(i: usize, j: usize) -> Poly<6> {
    match (i, j) {
        (0, 0) => var(0),
        (1, 1) => var(1),
        (2, 2) => var(3),
        (0, 1) => dot(0, 1, 2),
        (0, 2) => dot(0, 3, 4),
        (1, 2) => dot(1, 3, 5),
        (3, 3) => scaled(&unit(), -1, 1),
        (0, 3) => scaled(&var(0), 1, 2),
        (_, 3) => scaled(&scalar(0, i), 1, 2),
        _ => unreachable!("ordered loop indices"),
    }
}

struct Linear {
    scalar: Poly<6>,
    transverse: [Q; 2],
}
fn linear(f: &IntegralFamily, i: usize) -> Option<Linear> {
    let p = &f.propagators[i];
    let mut a = Linear {
        scalar: BTreeMap::from([([0; 6], Q::try_from(&p.constant).ok()?)]),
        transverse: [Q::zero(), Q::zero()],
    };
    for ((u, v), q) in (0..4)
        .flat_map(|u| (u..4).map(move |v| (u, v)))
        .zip(&p.scalar_products)
    {
        let c = -Q::try_from(q).ok()?; // Minkowski inverse-propagator numerator
        if !c.is_zero() {
            if v == 3 && (u == 1 || u == 2) {
                a.transverse[u - 1] = c.clone()
            }
            a.scalar = combine(a.scalar, &scalar(u, v), c);
        }
    }
    Some(a)
}

impl Chart {
    fn project(&self, integral: &Integral) -> Result<Option<Moments>> {
        self.family.validate_integral(integral)?;
        let a = &integral.0;
        let mut base = [0i32; 6];
        let mut sum = 0;
        for (slot, &n) in self.slots.iter().zip(a) {
            if let Some(i) = slot {
                if n.unsigned_abs() > 4 {
                    return Ok(None);
                }
                base[*i] -= i32::from(n);
                sum += i32::from(n);
            } else if n <= 0 {
                return Ok(Some(Moments::new()));
            } else if n != 1 {
                return Ok(None);
            }
        }
        let isp = &a[self.slots.len()..];
        if isp.iter().map(|n| u32::from(n.unsigned_abs())).sum::<u32>() > 2 {
            return Ok(None);
        }
        let mut numerators = Vec::new();
        for (j, &n) in isp.iter().enumerate() {
            for _ in n..0 {
                let Some(factor) = linear(&self.family, j + self.slots.len()) else {
                    return Ok(None);
                };
                numerators.push(factor);
            }
        }
        let pref = BTreeMap::from([(base, Q::from(if sum % 2 == 0 { 1 } else { -1 }))]);
        let plain = numerators
            .iter()
            .fold(pref.clone(), |p, n| mul(&p, &n.scalar));
        let mut terms: Moments = plain.into_iter().map(|(p, c)| ((p, false), c)).collect();
        if let [one, two] = numerators.as_slice() {
            let v2 = combine(scaled(&unit(), -1, 1), &var(0), Q::from((-1, 4)));
            let fac = mul(&pref, &v2);
            for i in 1..=2 {
                for j in 1..=2 {
                    let c = &one.transverse[i - 1] * &two.transverse[j - 1];
                    if c.is_zero() {
                        continue;
                    }
                    // <(v.x)(v.y)>=v² [x.y-(P.x)(P.y)/t]/(D-1).
                    let xperp = combine(
                        scalar(i.min(j), i.max(j)),
                        &quotient(&mul(&scalar(0, i), &scalar(0, j)), 0),
                        Q::from(-1),
                    );
                    for (k, v) in mul(&fac, &xperp) {
                        add(&mut terms, (k, true), &c * &v)
                    }
                }
            }
        }
        terms.retain(|_, v| !v.is_zero());
        Ok(Some(terms))
    }
}

pub(crate) struct Plan(Vec<Moments>);
pub(crate) fn plan(f: &IntegralFamily, targets: &[Integral]) -> Result<Option<Plan>> {
    let Some(chart) = chart(f)? else {
        return Ok(None);
    };
    let mut rows = Vec::new();
    for t in targets {
        let Some(terms) = chart.project(t)? else {
            return Ok(None);
        };
        rows.push(terms);
    }
    Ok(Some(Plan(rows)))
}

struct Node {
    h: Q,
    p: Precision,
    kites: BTreeMap<Powers, C>,
    bubbles: BTreeMap<(Q, Q), C>,
    outer: BTreeMap<i32, C>,
}
impl Node {
    // Gamma products are meromorphic in D. A numerator at a pole needs an
    // analytic limit; decline the terminal. 1/Gamma at a pole is exactly zero
    // once all numerator factors have been checked.
    fn gamma_ratio(&self, top: &[Q], bottom: &[Q]) -> Result<Option<C>> {
        let pole = |x: &Q| x <= &Q::zero() && x.denominator_ref().is_one();
        if top.iter().any(pole) {
            return Ok(None);
        }
        if bottom.iter().any(pole) {
            return Ok(Some(self.p.zero()));
        }
        let gamma = |x: &Q| self.p.gamma_real(&self.p.rational(x).re);
        let mut c = self.p.i(1);
        for x in top {
            c = self.p.mul(&c, &gamma(x)?)
        }
        for x in bottom {
            c = self.p.div(&c, &gamma(x)?)
        }
        Ok(self.p.finite(&c).then_some(c))
    }

    fn bubble(&mut self, a: Q, b: Q) -> Result<Option<C>> {
        let key = if a <= b { (a, b) } else { (b, a) };
        if let Some(v) = self.bubbles.get(&key) {
            return Ok(Some(v.clone()));
        }
        let (a, b) = &key;
        if [a, b]
            .into_iter()
            .any(|x| x <= &Q::zero() && x.denominator_ref().is_one())
        {
            return Ok(Some(self.p.zero()));
        }
        let Some(v) = self.gamma_ratio(
            &[a + b - &self.h, &self.h - a, &self.h - b],
            &[a.clone(), b.clone(), &self.h * &Q::from(2) - a - b],
        )?
        else {
            return Ok(None);
        };
        self.bubbles.insert(key, v.clone());
        Ok(Some(v))
    }

    // Integrate l with denominators L=l²,M=(l-H)² and polynomial
    // [(l-S)²]^m. Variables [L,M,X=H²,Y=S²,Z=(H-S)²].
    // The two vectors perpendicular to H have only an even second moment
    // at degree <=3. This preserves the full dimensional angular factor.
    fn missing_line(&self, m: usize) -> Poly<5> {
        let ph = dot(0, 2, 1);
        let sh = dot(2, 3, 4); // l.H, S.H
        let linear = combine(
            combine(var(0), &var(3), Q::one()),
            &quotient(&mul(&ph, &sh), 2),
            Q::from(-2),
        );
        let mut out = unit();
        for _ in 0..m {
            out = mul(&out, &linear)
        }
        if m >= 2 {
            let l2 = combine(var(0), &quotient(&mul(&ph, &ph), 2), Q::from(-1));
            let s2 = combine(var(3), &quotient(&mul(&sh, &sh), 2), Q::from(-1));
            let mut even = mul(&l2, &s2);
            for _ in 2..m {
                even = mul(&even, &linear)
            }
            let factor = Q::from((2 * m * (m - 1)) as i64) / (&self.h * &Q::from(2) - Q::one());
            out = combine(out, &even, factor);
        }
        out
    }

    // Local triple: l²,(l-P)²,(l-r)², centers 0,P,r. At least one
    // nonpositive power allows a direct tensor bubble. With <=1 positive
    // denominator, integrating l yields a scaleless Laurent monomial.
    fn pinched(&mut self, local: [i32; 3], outer: [i32; 2]) -> Result<Option<C>> {
        let pos: Vec<_> = (0..3).filter(|&i| local[i] > 0).collect();
        let [a, b] = pos.as_slice() else {
            return Ok(Some(self.p.zero()));
        };
        let c = 3 - a - b;
        let m = (-local[c]) as usize;
        if m > 3 {
            return Ok(None);
        }
        let side = |u: usize, v: usize| match (u.min(v), u.max(v)) {
            (0, 1) => 0,
            (0, 2) => 1,
            (1, 2) => 2,
            _ => unreachable!(),
        };
        let [x, y, z] = [side(*a, *b), side(*a, c), side(*b, c)];
        let mut ans = self.p.zero();
        for ([nl, nm, nx, ny, nz], co) in self.missing_line(m) {
            let a1 = Q::from(local[*a] - nl);
            let b1 = Q::from(local[*b] - nm);
            let Some(inner) = self.bubble(a1.clone(), b1.clone())? else {
                return Ok(None);
            };
            if inner == self.p.zero() {
                continue;
            }
            // X,Y,Z in [t,r²,(P-r)²]. Set t=1; homogeneity restores its
            // exact power when integrating the massive bubble.
            let mut powers = [Q::zero(), Q::from(outer[0]), Q::from(outer[1])];
            powers[x] += a1 + b1 - &self.h - Q::from(nx);
            powers[y] -= Q::from(ny);
            powers[z] -= Q::from(nz);
            let Some(ext) = self.bubble(powers[1].clone(), powers[2].clone())? else {
                return Ok(None);
            };
            ans = self.p.add(
                &ans,
                &self.p.mul(&self.p.rational(&co), &self.p.mul(&inner, &ext)),
            );
        }
        Ok(Some(ans))
    }

    fn kite(&mut self, a: Powers) -> Result<Option<C>> {
        if let Some(v) = self.kites.get(&a) {
            return Ok(Some(v.clone()));
        }
        let result = if a[0] <= 0 || a[1] <= 0 || a[4] <= 0 {
            self.pinched([a[0], a[1], a[4]], [a[2], a[3]])?
        } else if a[2] <= 0 || a[3] <= 0 {
            self.pinched([a[2], a[3], a[4]], [a[0], a[1]])?
        } else {
            // Total derivative d/dx . (x-y) for the five positive lines.
            // Each term lowers a[2]+a[3]+a[4] by one, until a pinch.
            let div = &self.h * &Q::from(2) - Q::from(a[0] + a[1] + 2 * a[4]);
            if div.is_zero() {
                return Ok(None);
            }
            let mut ans = self.p.zero();
            for (raised, lowered, sign) in [(0, 4, 1), (0, 2, -1), (1, 4, 1), (1, 3, -1)] {
                let mut shifted = a;
                shifted[raised] += 1;
                shifted[lowered] -= 1;
                let Some(v) = self.kite(shifted)? else {
                    return Ok(None);
                };
                ans = self.p.add(
                    &ans,
                    &self.p.mul(&self.p.i(i64::from(sign * a[raised])), &v),
                );
            }
            Some(self.p.div(&ans, &self.p.rational(&div)))
        };
        if let Some(v) = &result {
            self.kites.insert(a, v.clone());
        }
        Ok(result)
    }

    fn sunset(&mut self, shift: i32) -> Result<Option<C>> {
        if let Some(v) = self.outer.get(&shift) {
            return Ok(Some(v.clone()));
        }
        let d = &self.h * &Q::from(2);
        // Massless two-loop subintegral supplies t^(2h-sum a).
        let c = Q::from(shift) - &d;
        let b = Q::one() + &c - &self.h;
        let res = self.gamma_ratio(
            &[&self.h - &c, Q::from(2) + &c - &d, b.clone(), b.clone()],
            &[self.h.clone(), &b * &Q::from(2)],
        )?;
        if let Some(v) = &res {
            self.outer.insert(shift, v.clone());
        }
        Ok(res)
    }
}

impl Plan {
    fn at(&self, epsilon: &Q, p: Precision) -> Result<Option<Vec<C>>> {
        let h = Q::from((3, 2)) - epsilon;
        let transverse = &h * &Q::from(2) - Q::one();
        let mut node = Node {
            h,
            p,
            kites: BTreeMap::new(),
            bubbles: BTreeMap::new(),
            outer: BTreeMap::new(),
        };
        let mut values = Vec::with_capacity(self.0.len());
        for row in &self.0 {
            let mut sum = p.zero();
            for (&(powers, has_transverse), coeff) in row {
                let a = std::array::from_fn(|i| -powers[i + 1]);
                let Some(inner) = node.kite(a)? else {
                    return Ok(None);
                };
                if inner == p.zero() {
                    continue;
                }
                let Some(outer) = node.sunset(a.iter().sum::<i32>() - powers[0])? else {
                    return Ok(None);
                };
                let factor = if has_transverse {
                    coeff / &transverse
                } else {
                    coeff.clone()
                };
                sum = p.add(&sum, &p.mul(&p.mul(&inner, &outer), &p.rational(&factor)));
            }
            if !p.finite(&sum) {
                return Ok(None);
            }
            values.push(sum);
        }
        Ok(Some(values))
    }
    pub(crate) fn evaluate(&self, epsilon: &Q, p: Precision) -> Result<Option<Vec<C>>> {
        if epsilon.is_zero() || epsilon.abs() >= Q::from((1, 16)) || !(64..=4096).contains(&p.bits)
        {
            return Ok(None);
        }
        // Triangle and tensor terms can cancel. Re-evaluate at an independent
        // arithmetic precision before rounding the common target vector.
        let Some(low) = self.at(epsilon, Precision { bits: p.bits + 48 })? else {
            return Ok(None);
        };
        let hi = Precision { bits: p.bits + 96 };
        let Some(high) = self.at(epsilon, hi)? else {
            return Ok(None);
        };
        let tol = hi.powi(&hi.i(2), -(p.bits as i64)).re;
        for (l, h) in low.iter().zip(&high) {
            let mag = hi.norm(h);
            let scale = if mag > hi.real(1) { mag } else { hi.real(1) };
            if hi.norm(&hi.sub(l, h)) > tol.mul_round(&scale, hi.bits, Nearest) {
                return Ok(None);
            }
        }
        Ok(Some(high.iter().map(|v| p.round(v)).collect()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Propagator;

    fn family(routes: &[[i64; 4]], isp: &[usize]) -> IntegralFamily {
        let n = routes.len();
        let mut lines: Vec<_> = routes
            .iter()
            .enumerate()
            .map(|(i, v)| {
                Propagator::quadratic(v, &[], Atom::num(i64::from(i + 2 >= n)), &[]).unwrap()
            })
            .collect();
        for &j in isp {
            let mut c = vec![Atom::new(); 10];
            c[j] = Atom::num(1);
            lines.push(Propagator {
                scalar_products: c,
                constant: Atom::new(),
            });
        }
        IntegralFamily {
            name: "kite sunset test".into(),
            loops: ["a", "b", "c", "d"].map(str::to_string).to_vec(),
            external: vec![],
            external_gram: vec![],
            dimension: 3,
            physical_propagators: n,
            propagators: lines,
            epsilon: symbol!("kite_sunset_tests::eps"),
        }
    }

    fn verify(f: &IntegralFamily, cases: &[([i16; 10], &str)]) {
        let t: Vec<_> = cases.iter().map(|(v, _)| Integral(v.to_vec())).collect();
        let q = Precision::decimal(66).unwrap();
        let p = plan(f, &t)
            .unwrap()
            .expect("admitted family and signed targets");
        let v = p
            .evaluate(&Q::from((1, 160000)), q)
            .unwrap()
            .expect("regular regulator node");
        for (actual, (indices, expected)) in v.iter().zip(cases) {
            assert!(
                q.close(actual, &q.parse(expected, "0").unwrap(), 34),
                "{indices:?}: {actual:?} vs {expected}"
            );
        }
    }

    #[test]
    fn seven_lines_with_massive_spectator_pinches() {
        // Data from one-worker independently prepared standard native AMF, D130,
        // first sample-4143df1b6695130c7e8f35f0fcb4b0b6d8414c19641f5268f32be124652d5219.bin
        let f = family(
            &[
                [1, 0, 0, 0],
                [0, 1, 0, 0],
                [1, 1, 0, 0],
                [1, 0, -1, 0],
                [0, 0, 1, 0],
                [0, 0, 0, 1],
                [1, 1, -1, -1],
            ],
            &[3, 5, 6],
        );
        verify(
            &f,
            &[
                (
                    [0, 1, 1, 1, 1, 1, 1, 0, 0, 0],
                    "7792577.221109345052454442560457931434556461",
                ),
                (
                    [1, 0, 1, 1, 1, 1, 1, 0, 0, 0],
                    "-126324735382.9531504749714918825861686755635",
                ),
                (
                    [1, 1, 1, 1, 1, 1, 1, 0, -1, 0],
                    "-738112.2959695122120437055965783514089250647",
                ),
                ([1, 1, 1, 1, 1, 0, 1, -1, 0, 0], "0"),
            ],
        );
    }

    fn eight_lines() -> IntegralFamily {
        family(
            &[
                [1, 0, 0, 0],
                [0, 1, 0, 0],
                [0, 0, 1, 0],
                [1, -1, -1, 0],
                [1, -1, 0, 0],
                [1, 0, -1, 0],
                [0, 0, 0, 1],
                [1, -1, 0, -1],
            ],
            &[3, 8],
        )
    }
    #[test]
    fn raised_central_propagator_and_rank_two_tensor_match_amf() {
        // D024, standard AMF first sample before the new terminal.
        verify(
            &eight_lines(),
            &[
                (
                    [-1, 1, 1, 0, 2, 1, 1, 1, 0, 0],
                    "42110350618.86335317219476697917328599911563",
                ),
                (
                    [-1, 1, 1, 1, 1, 1, 1, 1, 0, 0],
                    "-126327893619.7716049957778964100530133364552",
                ),
                (
                    [1, 1, 1, 1, 1, 1, 1, 1, -1, -1],
                    "-31582473304.55673142553156415340642542277288",
                ),
                (
                    [1, 1, 1, 1, 2, 0, 1, 1, -1, -1],
                    "487036.0763193340657784026600286207146597788",
                ),
            ],
        );
    }

    #[test]
    fn negative_squared_massless_index() {
        // D034, standard AMF first sample, ordering and signs differ from D024.
        let f = family(
            &[
                [1, 0, 0, 0],
                [0, 1, 0, 0],
                [1, 0, -1, 0],
                [0, 0, 1, 0],
                [1, -1, -1, 0],
                [1, -1, 0, 0],
                [0, 0, 0, 1],
                [1, -1, 0, -1],
            ],
            &[3, 8],
        );
        verify(
            &f,
            &[
                (
                    [-2, 1, 1, 1, 1, 2, 1, 1, 0, 0],
                    "-126328946365.3777565027133645858752948900858",
                ),
                (
                    [1, 1, 1, 1, 1, 1, 1, 1, -2, 0],
                    "-31582368165.79882470444437895187833807079103",
                ),
            ],
        );
    }

    #[test]
    fn reject_multiple_masses_or_mixed_massive_private_direction() {
        let mut f = eight_lines();
        f.propagators[6].constant = Atom::num(-3);
        let t = Integral(vec![1, 1, 1, 1, 1, 1, 1, 1, 0, 0]);
        assert!(plan(&f, std::slice::from_ref(&t)).unwrap().is_none());
        let mut f = eight_lines();
        f.propagators[0] = Propagator::quadratic(&[1, 0, 0, 1], &[], Atom::new(), &[]).unwrap();
        assert!(plan(&f, &[t]).unwrap().is_none());
    }
}
