//! Recognize a Euclidean vacuum integral with independent mixed bubbles
//! q_i², (q_i-P)²+1 and an optional closing line P²+1. All matching uses
//! the supplied inverse propagators, including the routing of the numerator.
use std::collections::BTreeMap;

use crate::{Error, Integral, IntegralFamily, Propagator, Result};
use symbolica::prelude::*;

/// A monomial in t=P_E², the scalar mixed bubble B_D(t), and the unit
/// Euclidean tadpole T_D. The radial measure t^(D/2-1)dt/Gamma(D/2)
/// is applied by the evaluator.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RadialTerm {
    pub coefficient: Rational,
    pub t_power: i32,
    pub one_plus_t_power: i32,
    pub bubbles: usize,
    pub tadpoles: usize,
}

struct Routing {
    central: Option<usize>,
    /// Original physical slots in the order (q_i², (q_i-P)²+1).
    pairs: Vec<(usize, usize)>,
    /// Propagator coefficients in the basis (P, q_1, ..., q_N).
    transformed: IntegralFamily,
}

fn unit_route(prop: &Propagator, loops: usize) -> Result<Option<Vec<Atom>>> {
    if prop
        .scalar_products
        .iter()
        .any(|a| Rational::try_from(a).is_err())
    {
        return Ok(None);
    }
    let route = match crate::regions::branch(prop, loops) {
        Ok(r) => r,
        Err(Error::Unsupported(_)) => return Ok(None),
        Err(e) => return Err(e),
    };
    // branch normalizes by the first nonzero diagonal. Certify its scale
    // is one: proportional quadratic forms would have different integrals.
    let pivot = route
        .iter()
        .position(|a| !a.is_zero())
        .expect("nonzero branch");
    let slot: usize = (0..pivot).map(|i| loops - i).sum();
    Ok((prop.scalar_products[slot] == Atom::num(1)).then_some(route))
}

fn same_line(a: &[Atom], b: &[Atom]) -> bool {
    a == b || a.iter().zip(b).all(|(x, y)| x == &(-y))
}

type Line = (usize, Vec<Atom>);

fn match_transfer(
    family: &IntegralFamily,
    transfer: Vec<Atom>,
    massless: &[Line],
    massive: &[Line],
) -> Result<Option<Routing>> {
    let mut basis = vec![transfer];
    let mut used = vec![false; massive.len()];
    let mut pairs = Vec::with_capacity(massless.len());
    for (zero_index, raw) in massless {
        let mut found = None;
        for sign in [1, -1] {
            let q: Vec<_> = raw.iter().map(|x| x * Atom::num(sign)).collect();
            let partner: Vec<_> = basis[0].iter().zip(&q).map(|(p, k)| p - k).collect();
            if let Some(pos) = massive
                .iter()
                .enumerate()
                .position(|(j, (_, v))| !used[j] && same_line(&partner, v))
            {
                found = Some((pos, q));
                break;
            }
        }
        let Some((pos, q)) = found else {
            return Ok(None);
        };
        used[pos] = true;
        pairs.push((*zero_index, massive[pos].0));
        basis.push(q);
    }
    let central = if let Some(j) = used.iter().position(|done| !done) {
        if !same_line(&basis[0], &massive[j].1) {
            return Ok(None);
        }
        Some(massive[j].0)
    } else {
        None
    };
    let det = crate::algebra::determinant(basis.clone());
    if det != Atom::num(1) && det != Atom::num(-1) {
        return Ok(None);
    }
    Ok(Some(Routing {
        central,
        pairs,
        transformed: family.transform_loops(&crate::algebra::inverse(&basis)?)?,
    }))
}

fn routing(family: &IntegralFamily) -> Result<Option<Routing>> {
    let loops = family.loops.len();
    if family.dimension != 3
        || !(3..=5).contains(&loops)
        || !family.external.is_empty()
        || !(2 * (loops - 1)..=2 * loops - 1).contains(&family.physical_propagators)
    {
        return Ok(None);
    }
    family.validate()?;
    let mut zero = Vec::new();
    let mut massive = Vec::new();
    for (i, prop) in family.propagators[..family.physical_propagators]
        .iter()
        .enumerate()
    {
        let Some(route) = unit_route(prop, loops)? else {
            return Ok(None);
        };
        if prop.constant.is_zero() {
            zero.push((i, route));
        } else if prop.constant == Atom::num(-1) {
            massive.push((i, route));
        } else {
            return Ok(None);
        }
    }
    if zero.len() != loops - 1 {
        return Ok(None);
    }
    // Up to reversal, P must be either the sum or difference of the first
    // massless momentum and a massive partner. Try just these possibilities.
    for (_, v) in &massive {
        for sign in [1, -1] {
            let p: Vec<_> = zero[0]
                .1
                .iter()
                .zip(v)
                .map(|(a, b)| a + b * Atom::num(sign))
                .collect();
            if let Some(chart) = match_transfer(family, p, &zero, &massive)? {
                return Ok(Some(chart));
            }
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
enum Pair {
    Bubble,
    ShiftedTadpole, // massless line pinched; integral over (q-P)²+1
}

// Replacing the scalar q integral with its vector moment multiplies by P.
// A shifted tadpole has moment P*T. A full mixed bubble has moment P*C,
// 2t C = (1+t)B + T. The common B was already included in each input term.
fn vector_moment(terms: Vec<RadialTerm>, pair: Pair) -> Vec<RadialTerm> {
    if matches!(pair, Pair::ShiftedTadpole) {
        return terms;
    }
    let mut out = Vec::with_capacity(2 * terms.len());
    for mut term in terms {
        term.coefficient /= Rational::from(2);
        term.t_power -= 1;
        let mut tadpole = term.clone();
        tadpole.bubbles -= 1;
        tadpole.tadpoles += 1;
        term.one_plus_t_power += 1;
        out.extend([term, tadpole]);
    }
    out
}

fn dot_moment(mut base: RadialTerm, i: usize, j: usize, pairs: &[Pair]) -> Vec<RadialTerm> {
    // Off-diagonal products factor into vector moments of independent
    // bubbles at fixed P. By convention coordinate 0 is P itself.
    if i == j && i > 0 {
        return match pairs[i - 1] {
            Pair::Bubble => {
                // q² cancels the massless denominator exactly.
                base.bubbles -= 1;
                base.tadpoles += 1;
                vec![base]
            }
            Pair::ShiftedTadpole => {
                // Translate q=r+P; the integral of q² is (t-1)T.
                let mut constant = base.clone();
                constant.coefficient = -constant.coefficient;
                base.t_power += 1;
                vec![base, constant]
            }
        };
    }
    base.t_power += 1;
    let mut terms = vec![base];
    for index in [i, j] {
        if index > 0 {
            terms = vector_moment(terms, pairs[index - 1]);
        }
    }
    terms
}

fn collect(terms: Vec<RadialTerm>) -> Vec<RadialTerm> {
    let mut sums = BTreeMap::<_, Rational>::new();
    for t in terms {
        if t.bubbles == 0 && t.one_plus_t_power >= 0 {
            // The remaining integral is a sum of scaleless powers of P².
            continue;
        }
        let key = (t.t_power, t.one_plus_t_power, t.bubbles, t.tadpoles);
        *sums.entry(key).or_insert_with(Rational::zero) += t.coefficient;
    }
    sums.into_iter()
        .filter(|(_, c)| !c.is_zero())
        .map(
            |((t_power, one_plus_t_power, bubbles, tadpoles), coefficient)| RadialTerm {
                coefficient,
                t_power,
                one_plus_t_power,
                bubbles,
                tadpoles,
            },
        )
        .collect()
}

impl Routing {
    fn target(&self, target: &Integral) -> Result<Option<Vec<RadialTerm>>> {
        self.transformed.validate_integral(target)?;
        let mut numerator = None;
        for (i, &power) in target.0.iter().enumerate() {
            match power {
                0 | 1 => (),
                // Repeated closing lines share the same transfer. Arbitrary
                // positive powers here only change the outer radial measure.
                n if n > 1 && self.central == Some(i) => (),
                -1 if numerator.is_none() => numerator = Some(&self.transformed.propagators[i]),
                _ => return Ok(None),
            }
        }
        let mut pairs = Vec::new();
        let mut n = 0;
        for &(i, j) in &self.pairs {
            // An unconstrained integration or a polynomial times a lone
            // massless denominator has no scale, even after expanding dots.
            if target.0[j] <= 0 {
                return Ok(Some(Vec::new()));
            }
            if target.0[i] > 0 {
                pairs.push(Pair::Bubble);
                n += 1;
            } else {
                pairs.push(Pair::ShiftedTadpole);
            }
        }
        let denominator_power: i32 = target.0.iter().map(|&p| i32::from(p.max(0))).sum();
        let central_power = self.central.map_or(0, |i| i32::from(target.0[i].max(0)));
        let base = RadialTerm {
            coefficient: Rational::from(if denominator_power % 2 == 0 { 1 } else { -1 }),
            t_power: 0,
            one_plus_t_power: -central_power,
            bubbles: n,
            tadpoles: pairs.len() - n,
        };
        let Some(prop) = numerator else {
            return Ok(Some(collect(vec![base])));
        };
        let Ok(constant) = Rational::try_from(&prop.constant) else {
            return Ok(None);
        };
        let mut offset = base.clone();
        offset.coefficient *= constant;
        let mut terms = vec![offset];
        let mut coefficients = prop.scalar_products.iter();
        for i in 0..=pairs.len() {
            for j in i..=pairs.len() {
                let Ok(c) =
                    Rational::try_from(coefficients.next().expect("validated loop-pair count"))
                else {
                    return Ok(None);
                };
                if !c.is_zero() {
                    let mut term = base.clone();
                    // Native Minkowski dot -> negative Euclidean dot.
                    term.coefficient *= -c;
                    terms.extend(dot_moment(term, i, j, &pairs));
                }
            }
        }
        Ok(Some(collect(terms)))
    }
}

pub(crate) fn plan(
    family: &IntegralFamily,
    targets: &[Integral],
) -> Result<Option<Vec<Vec<RadialTerm>>>> {
    let Some(chart) = routing(family)? else {
        return Ok(None);
    };
    let mut result = Vec::with_capacity(targets.len());
    for target in targets {
        let Some(terms) = chart.target(target)? else {
            return Ok(None);
        };
        result.push(terms);
    }
    Ok(Some(result))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Coordinates (P,u,v), physical lines u², (P-u)²-1, v²,
    // (P-v)²-1, P²-1 and the ISP u.v in Minkowski signature.
    fn chain() -> IntegralFamily {
        let mut lines: Vec<_> = [
            ([0, 1, 0], 0),
            ([1, -1, 0], 1),
            ([0, 0, 1], 0),
            ([1, 0, -1], 1),
            ([1, 0, 0], 1),
        ]
        .iter()
        .map(|(v, m)| Propagator::quadratic(v, &[], Atom::num(*m), &[]).unwrap())
        .collect();
        lines.push(Propagator {
            scalar_products: [0, 0, 0, 0, 1, 0].into_iter().map(Atom::num).collect(),
            constant: Atom::new(),
        });
        IntegralFamily {
            name: "mixed bubbles test".into(),
            loops: vec!["P".into(), "u".into(), "v".into()],
            external: vec![],
            external_gram: vec![],
            propagators: lines,
            physical_propagators: 5,
            epsilon: symbol!("mixed_bubbles_test::epsilon"),
            dimension: 3,
        }
    }

    fn term(
        fraction: (i64, i64),
        t_power: i32,
        one_plus_t_power: i32,
        bubbles: usize,
        tadpoles: usize,
    ) -> RadialTerm {
        RadialTerm {
            coefficient: Rational::from(fraction),
            t_power,
            one_plus_t_power,
            bubbles,
            tadpoles,
        }
    }

    #[test]
    fn bubble_pinches_and_cross_moment_follow_the_same_chart() {
        let targets = [
            [1, 1, 1, 1, 1, 0],
            [1, 1, 1, 1, 0, 0],
            [0, 1, 1, 1, 1, 0],
            [1, 0, 1, 1, 1, 0],
            [1, 1, 1, 1, 1, -1],
            [1, 1, 1, 1, 2, 0],
            [1, 1, 1, 1, 3, 0],
            [1, 1, 1, 1, 2, -1],
        ]
        .map(|a| Integral(a.to_vec()));
        let actual = plan(&chain(), &targets).unwrap().unwrap();
        assert_eq!(actual[0], vec![term((-1, 1), 0, -1, 2, 0)]);
        assert_eq!(actual[1], vec![term((1, 1), 0, 0, 2, 0)]);
        assert_eq!(actual[2], vec![term((1, 1), 0, -1, 1, 1)]);
        assert!(actual[3].is_empty());
        assert_eq!(
            actual[4],
            vec![
                term((1, 4), -1, -1, 0, 2),
                term((1, 2), -1, 0, 1, 1),
                term((1, 4), -1, 1, 2, 0)
            ]
        );
        assert_eq!(actual[5], vec![term((1, 1), 0, -2, 2, 0)]);
        assert_eq!(actual[6], vec![term((-1, 1), 0, -3, 2, 0)]);
        assert_eq!(
            actual[7],
            vec![
                term((-1, 4), -1, -2, 0, 2),
                term((-1, 2), -1, -1, 1, 1),
                term((-1, 4), -1, 0, 2, 0),
            ]
        );

        // Unimodular rerouting changes the loop labels in every numerator
        // and propagator, including the orientation of one private momentum.
        let transform: Vec<Vec<_>> = [[1, 1, 0], [0, -1, 0], [0, 0, 1]]
            .into_iter()
            .map(|row| row.into_iter().map(Atom::num).collect())
            .collect();
        let mut rerouted = chain().transform_loops(&transform).unwrap();
        rerouted.propagators.swap(0, 4);
        let mut permuted = targets.clone();
        for t in &mut permuted {
            t.0.swap(0, 4)
        }
        assert_eq!(plan(&rerouted, &permuted).unwrap().unwrap(), actual);
    }

    #[test]
    fn unrelated_denominators_masses_and_double_powers_fall_back() {
        let scalar = Integral(vec![1, 1, 1, 1, 1, 0]);
        let mut f = chain();
        f.propagators[1].constant = Atom::num(-2);
        assert!(plan(&f, std::slice::from_ref(&scalar)).unwrap().is_none());
        let mut f = chain();
        f.propagators[3] = Propagator::quadratic(&[1, 1, 1], &[], Atom::num(1), &[]).unwrap();
        assert!(plan(&f, std::slice::from_ref(&scalar)).unwrap().is_none());
        let mut squared = scalar.clone();
        squared.0[0] = 2;
        assert!(plan(&chain(), &[scalar, squared]).unwrap().is_none());
    }
}
