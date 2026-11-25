//! Three independent equal-mass or massless Euclidean bubbles sharing P.
//! Massive pinches retain their tensor tadpoles until the final radial integration.
use crate::coefficient::{exact_coefficient_list, powers};
use crate::mixed_bubble_series::EqualMassTerm;
use crate::{Error, Integral, IntegralFamily, Propagator, Result};
use std::collections::BTreeMap;
use symbolica::prelude::*;

#[derive(Clone)]
struct Line {
    index: usize,
    route: Vec<Atom>,
    massive: bool,
}
struct Pair {
    a: usize,
    b: usize,
    massive: bool,
}
struct Chart {
    family: IntegralFamily,
    pairs: Vec<Pair>,
    central: Option<usize>,
}

fn same_square(a: &[Atom], b: &[Atom]) -> bool {
    a == b || a.iter().zip(b).all(|(x, y)| x == &(-y))
}

fn unit_line(p: &Propagator) -> Option<Vec<Atom>> {
    let mut matrix = vec![vec![Atom::new(); 4]; 4];
    let mut entries = p.scalar_products.iter();
    for i in 0..4 {
        for j in i..4 {
            let a = entries.next()?;
            Rational::try_from(a).ok()?;
            let v = if i == j { a.clone() } else { a / Atom::num(2) };
            matrix[i][j] = v.clone();
            matrix[j][i] = v;
        }
    }
    let pivot = (0..4).find(|&i| !matrix[i][i].is_zero())?;
    if matrix[pivot][pivot] != Atom::num(1) {
        return None;
    }
    let row = &matrix[pivot];
    (0..4)
        .all(|i| (0..4).all(|j| matrix[i][j] == &row[i] * &row[j]))
        .then(|| row.clone())
}

fn chart(f: &IntegralFamily) -> Result<Option<Chart>> {
    if f.loops.len() != 4
        || f.dimension != 3
        || !f.external.is_empty()
        || !matches!(f.physical_propagators, 6 | 7)
    {
        return Ok(None);
    }
    f.validate()?;
    let mut lines = Vec::new();
    for (index, p) in f.propagators[..f.physical_propagators].iter().enumerate() {
        let Some(route) = unit_line(p) else {
            return Ok(None);
        };
        if !p.constant.is_zero() && p.constant != Atom::num(-1) {
            return Ok(None);
        }
        lines.push(Line {
            index,
            route,
            massive: !p.constant.is_zero(),
        });
    }
    let Some(first) = lines.iter().find(|l| l.massive) else {
        return Ok(None);
    };
    for second in lines.iter().filter(|l| l.massive && l.index != first.index) {
        for sign in [-1, 1] {
            let transfer: Vec<_> = first
                .route
                .iter()
                .zip(&second.route)
                .map(|(a, b)| a + b * Atom::num(sign))
                .collect();
            let central = lines
                .iter()
                .find(|l| !l.massive && same_square(&l.route, &transfer))
                .map(|l| l.index);
            if central.is_some() != (lines.len() == 7) {
                continue;
            }
            let mut remaining: Vec<_> = lines.iter().filter(|l| Some(l.index) != central).collect();
            let mut basis = vec![transfer.clone()];
            let mut pairs = Vec::new();
            while let Some(a) = remaining.pop() {
                let found = [1, -1].into_iter().find_map(|sign| {
                    let q: Vec<_> = a.route.iter().map(|v| v * Atom::num(sign)).collect();
                    let other: Vec<_> = transfer.iter().zip(&q).map(|(p, k)| p - k).collect();
                    remaining
                        .iter()
                        .position(|l| l.massive == a.massive && same_square(&other, &l.route))
                        .map(|j| (q, j))
                });
                let Some((q, j)) = found else { break };
                let b = remaining.swap_remove(j);
                basis.push(q);
                pairs.push(Pair {
                    a: a.index,
                    b: b.index,
                    massive: a.massive,
                });
            }
            if pairs.len() != 3 || pairs.iter().filter(|p| p.massive).count() < 2 {
                continue;
            }
            let det = crate::algebra::determinant(basis.clone());
            if det == Atom::num(1) || det == Atom::num(-1) {
                return Ok(Some(Chart {
                    family: f.transform_loops(&crate::algebra::inverse(&basis)?)?,
                    pairs,
                    central,
                }));
            }
        }
    }
    Ok(None)
}

type Shape = (i32, usize, usize, usize);
pub(crate) struct Plan {
    epsilon: Symbol,
    targets: Vec<BTreeMap<Shape, Atom>>,
}
impl Plan {
    pub(crate) fn at_epsilon(&self, eps: &Rational) -> Result<Vec<Vec<EqualMassTerm>>> {
        let replace = BTreeMap::from([(Atom::var(self.epsilon), Atom::num(eps.clone()))]);
        self.targets
            .iter()
            .map(|row| {
                row.iter()
                    .map(
                        |(&(t_power, massless_bubbles, massive_bubbles, tadpoles), c)| {
                            let coefficient = Rational::try_from(
                                &crate::family::substitute(c, &replace).together().cancel(),
                            )
                            .map_err(|_| {
                                Error::InvalidInput(
                                    "nonrational equal-mass bubble weight at requested epsilon"
                                        .into(),
                                )
                            })?;
                            Ok(EqualMassTerm {
                                coefficient,
                                t_power,
                                massless_bubbles,
                                massive_bubbles,
                                tadpoles,
                            })
                        },
                    )
                    .collect()
            })
            .collect()
    }
}

struct Moments {
    ab: Vec<Atom>,
    edges: Vec<Atom>,
    t: Atom,
    d: Atom,
    radii: Vec<Atom>,
    numerators: Vec<Atom>,
}
impl Moments {
    fn new(c: &Chart) -> Option<Self> {
        let ab = [
            symbol!("equal_bubble::a0"),
            symbol!("equal_bubble::b0"),
            symbol!("equal_bubble::a1"),
            symbol!("equal_bubble::b1"),
            symbol!("equal_bubble::a2"),
            symbol!("equal_bubble::b2"),
        ]
        .map(Atom::var)
        .to_vec();
        let edges = [
            symbol!("equal_bubble::z01"),
            symbol!("equal_bubble::z02"),
            symbol!("equal_bubble::z12"),
        ]
        .map(Atom::var)
        .to_vec();
        let t = Atom::var(symbol!("equal_bubble::t"));
        let d = Atom::num(c.family.dimension) - Atom::num(2) * Atom::var(c.family.epsilon);
        // a=q²+m², b=(q-P)²+m². Therefore 2P.q=a-b+t in Euclidean signature.
        let pq: Vec<_> = (0..3)
            .map(|i| (&ab[2 * i] - &ab[2 * i + 1] + &t) / Atom::num(2))
            .collect();
        let q2: Vec<_> = (0..3)
            .map(|i| &ab[2 * i] - Atom::num(i32::from(c.pairs[i].massive)))
            .collect();
        let radii = (0..3).map(|i| &q2[i] - &pq[i] * &pq[i] / &t).collect();
        let dots = [
            t.clone(),
            pq[0].clone(),
            pq[1].clone(),
            pq[2].clone(),
            q2[0].clone(),
            &pq[0] * &pq[1] / &t + &edges[0],
            &pq[0] * &pq[2] / &t + &edges[1],
            q2[1].clone(),
            &pq[1] * &pq[2] / &t + &edges[2],
            q2[2].clone(),
        ];
        let mut numerators = Vec::new();
        for p in &c.family.propagators[c.family.physical_propagators..] {
            let mut n = Atom::num(Rational::try_from(&p.constant).ok()?);
            for (a, dot) in p.scalar_products.iter().zip(&dots) {
                n -= Atom::num(Rational::try_from(a).ok()?) * dot;
            }
            numerators.push(n);
        }
        Some(Self {
            ab,
            edges,
            t,
            d,
            radii,
            numerators,
        })
    }

    fn angular(&self, num: &Atom) -> Result<Atom> {
        let mut sum = Atom::new();
        for (monomial, mut c) in exact_coefficient_list(num, &self.edges)? {
            let e = powers(&monomial, &self.edges)?;
            let degrees = [e[0] + e[1], e[0] + e[2], e[1] + e[2]];
            if degrees.iter().any(|&d| d % 2 != 0) {
                continue;
            }
            // Through three cross-dots, even degrees form a doubled edge or a triangle.
            let touched = degrees.iter().filter(|&&d| d > 0).count();
            if touched > 0 {
                for (r, deg) in self.radii.iter().zip(degrees) {
                    if deg > 0 {
                        c *= r
                    }
                }
                c /= (&self.d - Atom::num(1)).pow((touched - 1) as i64);
            }
            sum += c;
        }
        Ok(sum)
    }

    fn tadpole_polynomial(&self, k: u32) -> Atom {
        // ∫ b^k/a = ∫ (t-2P.q)^k/a. Terms divisible by a integrate to zero.
        // Isotropy of the tadpole gives q^(2j)=(-1)^j modulo a.
        let mut sum = Atom::new();
        let mut moment = Atom::num(1);
        let mut choose = 1i64;
        for j in 0..=k / 2 {
            if j > 0 {
                let j = i64::from(j);
                let k = i64::from(k);
                choose = choose * (k - 2 * j + 2) * (k - 2 * j + 1) / ((2 * j) * (2 * j - 1));
                moment *= Atom::num(-4 * (2 * j - 1)) / (&self.d + Atom::num(2 * j - 2));
            }
            sum += Atom::num(choose) * &moment * self.t.clone().pow(i64::from(k - j));
        }
        sum
    }

    fn reduce(&self, c: &Chart, target: &Integral) -> Result<Option<BTreeMap<Shape, Atom>>> {
        c.family.validate_integral(target)?;
        let n = &target.0;
        let phys = c.family.physical_propagators;
        if c.pairs.iter().any(|p| n[p.a] > 1 || n[p.b] > 1) {
            return Ok(None);
        }
        let degree: i32 = n.iter().map(|&v| -i32::from(v.min(0))).sum();
        if degree > 3 || c.central.is_some_and(|i| n[i].unsigned_abs() > 12) {
            return Ok(None);
        }
        if c.pairs
            .iter()
            .any(|p| (!p.massive && (n[p.a] <= 0 || n[p.b] <= 0)) || (n[p.a] <= 0 && n[p.b] <= 0))
        {
            return Ok(Some(BTreeMap::new()));
        }
        let central = c.central.map_or(0, |i| i32::from(n[i]));
        let neg = n[..phys].iter().map(|&v| i32::from(v)).sum::<i32>() % 2 != 0;
        let mut expr = Atom::num(if neg { -1 } else { 1 });
        for (&n, isp) in n[phys..].iter().zip(&self.numerators) {
            if n < 0 {
                expr *= isp.clone().pow(-i64::from(n));
            }
        }
        let mut shapes = BTreeMap::<(usize, usize, usize), Atom>::new();
        // Each of the three input dots or transverse radii supplies at most 1/t.
        const CLEAR: i64 = 6;
        let averaged = (self.angular(&expr)? * self.t.clone().pow(CLEAR)).expand();
        for (monomial, mut weight) in exact_coefficient_list(&averaged, &self.ab)? {
            let powers = powers(&monomial, &self.ab)?;
            let mut live = (0, 0, 0);
            let mut zero = false;
            for (i, pair) in c.pairs.iter().enumerate() {
                let a = i32::from(n[pair.a]) - i32::from(powers[2 * i]);
                let b = i32::from(n[pair.b]) - i32::from(powers[2 * i + 1]);
                match (a, b) {
                    (1, 1) => {
                        if pair.massive {
                            live.1 += 1
                        } else {
                            live.0 += 1
                        }
                    }
                    (1, k) | (k, 1) if pair.massive && k <= 0 => {
                        live.2 += 1;
                        weight *= self.tadpole_polynomial((-k) as u32);
                    }
                    _ => {
                        zero = true;
                        break;
                    }
                }
            }
            // With no surviving massive bubble, the outer massless P integral is homogeneous.
            if !zero && live.1 > 0 {
                *shapes.entry(live).or_default() += weight;
            }
        }
        let mut out = BTreeMap::new();
        for ((massless, massive, tad), v) in shapes {
            for (power, c) in exact_coefficient_list(&v.expand(), std::slice::from_ref(&self.t))? {
                let e = powers(&power, std::slice::from_ref(&self.t))?[0];
                let coeff = c.together().cancel();
                if !coeff.is_zero() {
                    out.insert(
                        (
                            i32::from(e) - CLEAR as i32 - central,
                            massless,
                            massive,
                            tad,
                        ),
                        coeff,
                    );
                }
            }
        }
        Ok(Some(out))
    }
}

pub(crate) fn plan(family: &IntegralFamily, targets: &[Integral]) -> Result<Option<Plan>> {
    let Some(chart) = chart(family)? else {
        return Ok(None);
    };
    let Some(moments) = Moments::new(&chart) else {
        return Ok(None);
    };
    let mut rows = Vec::with_capacity(targets.len());
    for t in targets {
        let Some(row) = moments.reduce(&chart, t)? else {
            return Ok(None);
        };
        rows.push(row);
    }
    Ok(Some(Plan {
        epsilon: family.epsilon,
        targets: rows,
    }))
}
