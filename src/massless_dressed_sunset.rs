//! Vacuum rings of massless bubbles and one equal-mass bubble. A common
//! transfer P may carry an additional massless denominator. All physical
//! routes must be reconstructed in an exact, unit-Jacobian Euclidean chart.
use crate::{ComplexFloat, Error, Integral, IntegralFamily, Precision, Result};
use std::collections::BTreeMap;
use symbolica::prelude::*;

type Route = (usize, Vec<Atom>);

struct Chart {
    family: IntegralFamily,
    central: Option<usize>,
}

fn same_square(a: &[Atom], b: &[Atom]) -> bool {
    a == b || a.iter().zip(b).all(|(x, y)| x == &(-y))
}

fn chart(f: &IntegralFamily) -> Result<Option<Chart>> {
    let l = f.loops.len();
    if !(3..=5).contains(&l)
        || f.dimension != 3
        || !f.external.is_empty()
        || !(2 * l - 2..=2 * l - 1).contains(&f.physical_propagators)
    {
        return Ok(None);
    }
    f.validate()?;
    let mut massive = Vec::<Route>::new();
    let mut zero = Vec::<Route>::new();
    for (i, p) in f.propagators[..f.physical_propagators].iter().enumerate() {
        if p.scalar_products
            .iter()
            .any(|a| Rational::try_from(a).is_err())
        {
            return Ok(None);
        }
        let v = match crate::regions::branch(p, l) {
            Ok(v) => v,
            Err(Error::Unsupported(_)) => return Ok(None),
            Err(e) => return Err(e),
        };
        let pivot = v
            .iter()
            .position(|x| !x.is_zero())
            .expect("rank-one branch");
        let diag: usize = (0..pivot).map(|j| l - j).sum();
        if p.scalar_products[diag] != Atom::num(1) {
            return Ok(None);
        }
        if p.constant == Atom::num(-1) {
            massive.push((i, v))
        } else if p.constant.is_zero() {
            zero.push((i, v))
        } else {
            return Ok(None);
        }
    }
    let [(_, q), (_, other)] = massive.as_slice() else {
        return Ok(None);
    };
    for sign in [1, -1] {
        let transfer: Vec<_> = q
            .iter()
            .zip(other)
            .map(|(a, b)| a + b * Atom::num(sign))
            .collect();
        let central = zero
            .iter()
            .find(|(_, v)| same_square(v, &transfer))
            .map(|(i, _)| *i);
        if central.is_some() != (f.physical_propagators == 2 * l - 1) {
            continue;
        }
        let mut remaining: Vec<_> = zero.iter().filter(|(i, _)| Some(*i) != central).collect();
        // Variables: P, momentum in the massive pair, then one private
        // momentum in each massless pair. Both legs of every pair are
        // accounted for, up to sign and permutation.
        let mut basis = vec![transfer, q.clone()];
        while let Some((_, v)) = remaining.pop() {
            let found = [1, -1].into_iter().find_map(|s| {
                let oriented: Vec<_> = v.iter().map(|x| x * Atom::num(s)).collect();
                let partner: Vec<_> = basis[0].iter().zip(&oriented).map(|(p, k)| p - k).collect();
                remaining
                    .iter()
                    .position(|(_, v)| same_square(&partner, v))
                    .map(|j| (j, oriented))
            });
            let Some((j, oriented)) = found else { break };
            remaining.swap_remove(j);
            basis.push(oriented);
        }
        if basis.len() != l {
            continue;
        }
        let det = crate::algebra::determinant(basis.clone());
        if det == Atom::num(1) || det == Atom::num(-1) {
            return Ok(Some(Chart {
                family: f.transform_loops(&crate::algebra::inverse(&basis)?)?,
                central,
            }));
        }
    }
    Ok(None)
}

// Monomials in t=P_E² and transverse dots v_i.v_j. At fixed P write
// q_i=P/2+v_i. Any term cancelling a private denominator is scaleless
// *after full integration*: a pinched massless bubble gives a massless
// tadpole and a pinched massive bubble leaves a homogeneous P integral.
// Thus q_i²=-m_i², P.q_i=t/2 modulo precisely these integrals.
type Poly = BTreeMap<(i32, Vec<(usize, usize)>), Rational>;
type Moments = BTreeMap<(i32, i32), Rational>; // coefficient * t^s /(D-1)^r

fn add<K: Ord>(sum: &mut BTreeMap<K, Rational>, key: K, value: Rational) {
    if !value.is_zero() {
        *sum.entry(key).or_insert_with(Rational::zero) += value;
    }
}

fn numerator(f: &IntegralFamily, slot: usize) -> Option<Poly> {
    let prop = &f.propagators[slot];
    let mut out = Poly::new();
    add(
        &mut out,
        (0, vec![]),
        Rational::try_from(&prop.constant).ok()?,
    );
    let mut entries = prop.scalar_products.iter();
    for i in 0..f.loops.len() {
        for j in i..f.loops.len() {
            // Wick rotation of the Minkowski dot contributes a minus sign.
            let c = -Rational::try_from(entries.next()?).ok()?;
            if c.is_zero() {
                continue;
            }
            match (i, j) {
                (0, 0) => add(&mut out, (1, vec![]), c),
                (0, _) => add(&mut out, (1, vec![]), c / Rational::from(2)),
                (1, 1) => add(&mut out, (0, vec![]), -c), // massive private pair
                (i, j) if i != j => {
                    add(&mut out, (1, vec![]), &c / &Rational::from(4));
                    add(&mut out, (0, vec![(i, j)]), c);
                }
                _ => (), // remaining private q_i² vanish modulo pinches
            }
        }
    }
    Some(out)
}

fn multiply(left: Poly, right: &Poly) -> Poly {
    let mut out = Poly::new();
    for ((a, x), u) in left {
        for ((b, y), v) in right {
            let mut edges = x.clone();
            edges.extend_from_slice(y);
            edges.sort_unstable();
            add(&mut out, (a + b, edges), &u * v);
        }
    }
    out
}

fn angular(poly: Poly, loops: usize) -> Moments {
    let mut out = Moments::new();
    for ((s, edges), c) in poly {
        if edges.is_empty() {
            add(&mut out, (s, 0), c);
            continue;
        }
        let mut degree = vec![0u8; loops];
        for (i, j) in edges {
            degree[i] += 1;
            degree[j] += 1;
        }
        if degree.iter().any(|n| n % 2 != 0) {
            continue;
        }
        // For up to three cross-dots all even-degree monomials are a
        // doubled edge or triangle. The angular mean is the product of the
        // radii squared divided by (D-1)^(number of touched vectors - 1).
        let touched = degree.iter().filter(|&&n| n != 0).count() as i32;
        let massless = touched - i32::from(degree[1] != 0);
        let factor = Rational::from((-1, 4)).pow(massless as u64) * c;
        if degree[1] == 0 {
            add(&mut out, (s + massless, touched - 1), factor);
        } else {
            // Massive transverse radius squared is -1-t/4.
            add(
                &mut out,
                (s + massless + 1, touched - 1),
                -(&factor / &Rational::from(4)),
            );
            add(&mut out, (s + massless, touched - 1), -factor);
        }
    }
    out.retain(|_, v| !v.is_zero());
    out
}

impl Chart {
    fn reduce(&self, target: &Integral) -> Result<Option<Moments>> {
        self.family.validate_integral(target)?;
        let p = &target.0;
        // The private pairs must be undotted or pinched. Removing any
        // member factorizes a scaleless loop integration as described above.
        for (i, &n) in p[..self.family.physical_propagators].iter().enumerate() {
            if Some(i) != self.central && n > 1 {
                return Ok(None);
            }
        }
        if p[..self.family.physical_propagators]
            .iter()
            .enumerate()
            .any(|(i, &n)| Some(i) != self.central && n <= 0)
        {
            return Ok(Some(Moments::new()));
        }
        let central = self.central.map_or(0, |i| i32::from(p[i]));
        if central.unsigned_abs() > 12
            || p[self.family.physical_propagators..]
                .iter()
                .map(|&n| i32::from(n).unsigned_abs())
                .sum::<u32>()
                > 3
        {
            return Ok(None);
        }
        // Both members of every private pair occur, hence even Wick parity.
        let sign = if central % 2 == 0 { 1 } else { -1 };
        let mut poly = Poly::from([((-central, vec![]), Rational::from(sign))]);
        for (i, &n) in p.iter().enumerate().skip(self.family.physical_propagators) {
            if n == 0 {
                continue;
            }
            let Some(factor) = numerator(&self.family, i) else {
                return Ok(None);
            };
            for _ in n..0 {
                poly = multiply(poly, &factor);
            }
        }
        Ok(Some(angular(poly, self.family.loops.len())))
    }
}

pub(crate) struct Plan {
    massless_bubbles: usize,
    targets: Vec<Moments>,
}

pub(crate) fn plan(family: &IntegralFamily, targets: &[Integral]) -> Result<Option<Plan>> {
    let Some(chart) = chart(family)? else {
        return Ok(None);
    };
    let mut terms = Vec::with_capacity(targets.len());
    for target in targets {
        let Some(moment) = chart.reduce(target)? else {
            return Ok(None);
        };
        terms.push(moment);
    }
    Ok(Some(Plan {
        massless_bubbles: family.loops.len() - 2,
        targets: terms,
    }))
}

// Given a massless link of index c between two unit-mass lines, Schwinger
// integration gives J(c)=Gamma(h-c)Gamma(2+c-2h)Gamma(1+c-h)^2 /
// [Gamma(h)Gamma(2+2c-2h)]. Other indices differ by integers. Use their
// rational recurrence exactly, before multiplying the common gamma factor.
fn adjacent(c: &Rational, h: &Rational) -> Option<Rational> {
    let one = Rational::one();
    let two = Rational::from(2);
    let b = &one + c - h;
    let denom = (h - c - &one) * (&two * &b) * (&two * &b + &one);
    (!denom.is_zero()).then(|| (&two + c - &two * h) * &b * &b / denom)
}

impl Plan {
    pub(crate) fn evaluate(
        &self,
        eps: &Rational,
        p: Precision,
    ) -> Result<Option<Vec<ComplexFloat>>> {
        let h = Rational::from((3, 2)) - eps;
        let one = Rational::one();
        let two = Rational::from(2);
        let twice_h = &two * &h;
        let c = (&two - &h) * Rational::from(self.massless_bubbles as i64);
        let transverse = &twice_h - &one;
        if transverse.is_zero() {
            return Ok(None);
        }
        // Each massless bubble contributes Gamma(2-h)Gamma(h-1)^2 /
        // Gamma(2h-2) and t^(h-2), included in c.
        let arguments = [
            &two - &h,
            &h - &one,
            &twice_h - &two,
            &h - &c,
            &two + &c - &twice_h,
            &one + &c - &h,
            h.clone(),
            &two + &(&two * &c) - &twice_h,
        ];
        if arguments
            .iter()
            .any(|x| x <= &Rational::zero() && x.denominator_ref().is_one())
        {
            return Ok(None);
        }
        let g = arguments
            .iter()
            .map(|x| p.gamma_real(&p.rational(x).re))
            .collect::<Result<Vec<_>>>()?;
        let bubble = p.div(&p.mul(&g[0], &p.powi(&g[1], 2)), &g[2]);
        let sunset = p.div(
            &p.mul(&p.mul(&g[3], &g[4]), &p.powi(&g[5], 2)),
            &p.mul(&g[6], &g[7]),
        );
        let norm = p.mul(&sunset, &p.powi(&bubble, self.massless_bubbles as i64));
        let mut values = Vec::with_capacity(self.targets.len());
        for target in &self.targets {
            let mut sum = Rational::zero();
            for (&(s, r), coef) in target {
                let mut moment = coef / &transverse.pow(r as u64);
                for j in 0..(-s).max(0) {
                    let Some(ratio) = adjacent(&(&c + &Rational::from(j)), &h) else {
                        return Ok(None);
                    };
                    moment *= ratio;
                }
                for j in 0..s.max(0) {
                    let Some(ratio) = adjacent(&(&c - &Rational::from(j + 1)), &h) else {
                        return Ok(None);
                    };
                    if ratio.is_zero() {
                        return Ok(None);
                    }
                    moment /= ratio;
                }
                sum += moment;
            }
            let v = p.mul(&norm, &p.rational(&sum));
            if !p.finite(&v) {
                return Ok(None);
            }
            values.push(v);
        }
        Ok(Some(values))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Propagator;

    fn family() -> IntegralFamily {
        let mut props: Vec<_> = [
            ([1, 0, 0, 0], 0),
            ([0, 1, 0, 0], 0),
            ([0, 0, 1, 0], 0),
            ([1, -1, 1, 0], 0),
            ([1, -1, 0, 0], 0),
            ([0, 0, 0, 1], 1),
            ([1, -1, 0, 1], 1),
        ]
        .iter()
        .map(|(route, m)| Propagator::quadratic(route, &[], Atom::num(*m), &[]).unwrap())
        .collect();
        for slot in [2, 3, 8] {
            let mut c = vec![Atom::new(); 10];
            c[slot] = Atom::num(1);
            props.push(Propagator {
                scalar_products: c,
                constant: Atom::new(),
            });
        }
        IntegralFamily {
            name: "dressed sunset test".into(),
            loops: ["a", "b", "c", "d"].map(str::to_string).to_vec(),
            external: vec![],
            external_gram: vec![],
            dimension: 3,
            physical_propagators: 7,
            propagators: props,
            epsilon: symbol!("dressed_sunset_tests::epsilon"),
        }
    }

    #[test]
    fn independent_amf_sample_with_central_line_and_tensor_numerators() {
        // Independent, one-worker standard AMF first-grid checkpoints at
        // epsilon=1/160000. Scalar values: D107/D179; tensors: D026.
        // D026 original vector checksum is keyed by 0f18c73df8c4a3c0f92309baf8de1f164346a6d82002f3ac051307f0ccd5eabd.
        let targets = [
            [1, 1, 1, 1, 0, 1, 1, 0, 0, 0],
            [1, 1, 1, 1, 1, 1, 1, 0, 0, 0],
            [1, 1, 1, 1, 1, 1, 1, -1, 0, 0],
            [1, 1, 1, 1, 2, 1, 1, -1, -1, 0],
            [1, 1, 1, 1, 2, 1, 1, -1, 0, -1],
            [1, 1, 1, 1, 3, 1, 1, -1, -1, -1],
            [0, 1, 1, 1, 1, 1, 1, -1, 0, 0],
        ]
        .map(|v| Integral(v.to_vec()));
        let expected = [
            "7792577.221109345052454442560457931434556461",
            "48.70269445641234884629939788915164987254277",
            "-1948144.305277336263113610640114482858639115",
            "487036.0763193340657784026600286207146597788",
            "-487036.0763193340657784026600286207146597788",
            "91319.64479848653999706074420193036483951907",
            "0",
        ];
        let p = Precision::decimal(60).unwrap();
        let plan = plan(&family(), &targets).unwrap().unwrap();
        let actual = plan
            .evaluate(&Rational::from((1, 160000)), p)
            .unwrap()
            .unwrap();
        for (v, e) in actual.iter().zip(expected) {
            assert!(
                p.close(v, &p.parse(e, "0").unwrap(), 34),
                "actual={v:?}, expected={e}"
            );
        }
        assert!(plan.evaluate(&Rational::zero(), p).unwrap().is_none());
    }

    #[test]
    fn reject_nonunit_mass_new_external_scale_and_dotted_private_line() {
        let mut f = family();
        f.propagators[5].constant = Atom::num(-2);
        let t = Integral(vec![1, 1, 1, 1, 1, 1, 1, 0, 0, 0]);
        assert!(plan(&f, std::slice::from_ref(&t)).unwrap().is_none());
        let mut f = family();
        f.external.push("external".into());
        assert!(plan(&f, std::slice::from_ref(&t)).unwrap().is_none());
        let mut t = t;
        t.0[0] = 2;
        assert!(plan(&family(), &[t]).unwrap().is_none());
    }
}
