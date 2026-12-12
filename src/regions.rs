#![allow(clippy::needless_range_loop)] // Exact quadratic forms use explicit row/column coordinates.
//! Hard/soft loop regions and exact large-mass integrand expansions.
//!
//! Region enumeration includes independent branch momentum routings, rather than
//! just hard/soft assignments in the caller's original loop coordinates.
use crate::algebra::{determinant, inverse, matmul};
use crate::{Error, Integral, IntegralFamily, Propagator, Result};
use std::collections::BTreeSet;
use symbolica::prelude::*;

#[derive(Clone, Debug)]
pub struct LoopRegion {
    /// old_loop[i] = sum_j transformation[i][j] new_loop[j].
    pub transformation: Vec<Vec<Atom>>,
    pub hard: Vec<bool>,
    pub hard_branches: Vec<bool>,
    pub jacobian_determinant: Atom,
}

#[derive(Clone, Debug)]
pub struct RegionExpansion {
    /// Overall eta power, before the series in t = eta^(-1/2).
    pub eta_power: Atom,
    pub coordinates: Vec<Atom>,
    /// Coefficients of t^0, t^1, ... . The integration measure Jacobian is
    /// |det(transformation)|^(D0 - 2 epsilon) and is kept separately.
    pub coefficients: Vec<Atom>,
    pub jacobian_determinant: Atom,
}

fn quadratic_matrix(p: &Propagator, loops: usize) -> Vec<Vec<Atom>> {
    let mut matrix = vec![vec![Atom::new(); loops]; loops];
    let mut k = 0;
    for i in 0..loops {
        for j in i..loops {
            let a = if i == j {
                p.scalar_products[k].clone()
            } else {
                &p.scalar_products[k] / Atom::num(2)
            };
            matrix[i][j] = a.clone();
            matrix[j][i] = a;
            k += 1;
        }
    }
    matrix
}

fn transpose(a: &[Vec<Atom>]) -> Vec<Vec<Atom>> {
    (0..a[0].len())
        .map(|j| a.iter().map(|r| r[j].clone()).collect())
        .collect()
}

pub(crate) fn branch(p: &Propagator, loops: usize) -> Result<Vec<Atom>> {
    let q = quadratic_matrix(p, loops);
    let pivot = (0..loops)
        .find(|&i| !q[i][i].is_zero())
        .ok_or_else(|| Error::Unsupported("propagator has no squared loop momentum".into()))?;
    let vector = q[pivot]
        .iter()
        .map(|a| (a / &q[pivot][pivot]).together().cancel())
        .collect::<Vec<_>>();
    for i in 0..loops {
        for j in 0..loops {
            if !(&q[i][j] - &q[pivot][pivot] * &vector[i] * &vector[j])
                .together()
                .cancel()
                .is_zero()
            {
                return Err(Error::Unsupported(
                    "region analysis requires ordinary rank-one quadratic propagators".into(),
                ));
            }
        }
    }
    Ok(vector)
}

/// The most candidates, routings times hard/soft assignments, that
/// [`enumerate_regions`] examines when called by the solver.
///
/// A family with `b` distinct line momenta and `L` loops has `C(b, L)`
/// routings and `2^L` assignments. Every routing is examined: the regions are
/// the distinct hard-line sets of all of them. Cubic vacuum graphs have
/// `b = 3 (L - 1)` lines: four loops 126 x 16 = 2,016 candidates, five loops
/// 792 x 32 = 25,344, six loops 5,005 x 64 = 320,320 and seven loops
/// 31,824 x 128 = 4,073,472. The limit only bounds the symbolic work of a
/// family beyond that; [`enumerate_regions`] names it when it is exceeded.
pub const MAX_REGION_CANDIDATES: usize = 1 << 22;

/// The routings and hard/soft assignments [`enumerate_regions`] examines for
/// `branches` distinct line momenta of a family with `loops` loops, and their
/// product, or `None` when the product exceeds `u128`.
pub fn region_candidates(branches: usize, loops: usize) -> Option<(u128, u128, u128)> {
    let routings = if loops > branches {
        0
    } else {
        // C(b, L) = prod_{i<L} (b - i) / (i + 1); every partial product is
        // itself a binomial coefficient, so each division is exact.
        (0..loops).try_fold(1_u128, |acc, i| {
            Some(acc.checked_mul((branches - i) as u128)? / (i as u128 + 1))
        })?
    };
    let assignments = 1_u128.checked_shl(u32::try_from(loops).ok()?)?;
    Some((routings, assignments, routings.checked_mul(assignments)?))
}

/// The loop regions of `family`: every hard/soft assignment of every routing
/// of the loop momenta through `L` independent line momenta, once per
/// distinct set of hard lines, in the order of the routings (lexicographic in
/// the lines) and their assignments.
///
/// `max_candidates` bounds the routings times assignments examined; a family
/// above it fails with [`Error::Limit`] naming both counts before any work.
/// The solver passes [`MAX_REGION_CANDIDATES`].
pub fn enumerate_regions(
    family: &IntegralFamily,
    max_candidates: usize,
) -> Result<Vec<LoopRegion>> {
    family.validate()?;
    let loops = family.loops.len();
    let mut branches = Vec::new();
    for p in &family.propagators[..family.physical_propagators] {
        let b = branch(p, loops)?;
        if !branches.contains(&b) {
            branches.push(b);
        }
    }
    let (routings, assignments, candidates) = region_candidates(branches.len(), loops)
        .ok_or_else(|| {
            Error::Limit(format!(
                "region enumeration of {} distinct lines at {loops} loops overflows its count",
                branches.len()
            ))
        })?;
    if candidates > max_candidates as u128 {
        return Err(Error::Limit(format!(
            "region enumeration needs C({}, {loops}) = {routings} routings x {assignments} hard/soft assignments = {candidates} candidates, above the limit of {max_candidates} (regions::MAX_REGION_CANDIDATES)",
            branches.len()
        )));
    }
    let assignments = assignments as usize;
    let mut choices = Vec::with_capacity(routings as usize);
    fn choose(n: usize, k: usize, start: usize, current: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if current.len() == k {
            out.push(current.clone());
            return;
        }
        for i in start..n {
            current.push(i);
            choose(n, k, i + 1, current, out);
            current.pop();
        }
    }
    choose(branches.len(), loops, 0, &mut Vec::new(), &mut choices);
    let mut seen = BTreeSet::new();
    let mut regions = Vec::new();
    for choice in choices {
        let routing = choice
            .iter()
            .map(|&i| branches[i].clone())
            .collect::<Vec<_>>();
        if determinant(routing.clone()).is_zero() {
            continue;
        }
        let transformation = inverse(&routing)?;
        let transformed = matmul(&branches, &transformation);
        for mask in 0..assignments {
            let hard = (0..loops).map(|i| mask & (1 << i) != 0).collect::<Vec<_>>();
            let signature = transformed
                .iter()
                .map(|r| r.iter().zip(&hard).any(|(a, h)| *h && !a.is_zero()))
                .collect::<Vec<_>>();
            if seen.insert(signature.clone()) {
                regions.push(LoopRegion {
                    jacobian_determinant: determinant(transformation.clone()),
                    transformation: transformation.clone(),
                    hard,
                    hard_branches: signature,
                });
            }
        }
    }
    if regions.is_empty() {
        return Err(Error::InvalidInput(
            "loop branch momenta do not span loop space".into(),
        ));
    }
    crate::path_ledger::regions(regions.len(), candidates);
    Ok(regions)
}

impl IntegralFamily {
    pub fn transform_loops(&self, transformation: &[Vec<Atom>]) -> Result<Self> {
        let loops = self.loops.len();
        if transformation.len() != loops
            || transformation.iter().any(|r| r.len() != loops)
            || determinant(transformation.to_vec()).is_zero()
        {
            return Err(Error::InvalidInput("singular loop transformation".into()));
        }
        let transposed = transpose(transformation);
        let mut out = self.clone();
        let offset = loops * (loops + 1) / 2;
        for (old, new) in self.propagators.iter().zip(&mut out.propagators) {
            let q = matmul(
                &matmul(&transposed, &quadratic_matrix(old, loops)),
                transformation,
            );
            let mut coefficients = Vec::new();
            for (i, row) in q.iter().enumerate() {
                for (j, a) in row.iter().enumerate().skip(i) {
                    coefficients.push(if i == j { a.clone() } else { Atom::num(2) * a });
                }
            }
            for j in 0..loops {
                for e in 0..self.external.len() {
                    coefficients.push(
                        (0..loops)
                            .fold(Atom::new(), |sum, i| {
                                sum + &transformation[i][j]
                                    * &old.scalar_products[offset + i * self.external.len() + e]
                            })
                            .together()
                            .cancel(),
                    );
                }
            }
            new.scalar_products = coefficients;
        }
        Ok(out)
    }
}

pub fn expand_region(
    family: &IntegralFamily,
    integral: &Integral,
    shifted: &[bool],
    region: &LoopRegion,
    order: usize,
) -> Result<RegionExpansion> {
    validate_region_request(family, integral, shifted, region)?;
    if order > 100 {
        return Err(Error::Limit("boundary integrand order exceeds 100".into()));
    }
    let transformed = family.transform_loops(&region.transformation)?;
    expand_transformed_region(family, &transformed, integral, shifted, region, order)
}

/// The overall eta power of `expand_region`, without the series expansion.
///
/// `transformed` must be `family.transform_loops(&region.transformation)`.
/// The power depends only on which scaling degrees of the transformed
/// propagators are present, so it is exactly the `eta_power` of every
/// expansion order of the same integral and region.
pub(crate) fn transformed_region_power(
    family: &IntegralFamily,
    transformed: &IntegralFamily,
    integral: &Integral,
    shifted: &[bool],
    region: &LoopRegion,
) -> Result<Atom> {
    validate_region_request(family, integral, shifted, region)?;
    let (_, _, scaling) = region_integrand(family, transformed, integral, shifted, region, false)?;
    Ok(region_eta_power(family, region, scaling))
}

/// `expand_region` with the region's loop transformation already applied.
///
/// `transformed` must be `family.transform_loops(&region.transformation)`;
/// every master of a family shares it for a given region.
pub(crate) fn expand_transformed_region(
    family: &IntegralFamily,
    transformed: &IntegralFamily,
    integral: &Integral,
    shifted: &[bool],
    region: &LoopRegion,
    order: usize,
) -> Result<RegionExpansion> {
    validate_region_request(family, integral, shifted, region)?;
    if order > 100 {
        return Err(Error::Limit("boundary integrand order exceeds 100".into()));
    }
    let (coordinates, integrand, scaling) =
        region_integrand(family, transformed, integral, shifted, region, true)?;
    let t = symbol!("symbolica_amflow::region_t");
    let expanded = integrand
        .series(t, 0, (order + 1) as i64)
        .map_err(|e| Error::Unsupported(e.to_string()))?;
    Ok(RegionExpansion {
        eta_power: region_eta_power(family, region, scaling),
        coordinates,
        coefficients: (0..=order)
            .map(|i| {
                expanded
                    .coefficient(Rational::from(i as i64))
                    .unwrap_or_default()
            })
            .collect(),
        jacobian_determinant: region.jacobian_determinant.clone(),
    })
}

fn validate_region_request(
    family: &IntegralFamily,
    integral: &Integral,
    shifted: &[bool],
    region: &LoopRegion,
) -> Result<()> {
    family.validate_integral(integral)?;
    if shifted.len() != family.propagators.len() || region.hard.len() != family.loops.len() {
        return Err(Error::InvalidInput("region mask dimensions".into()));
    }
    Ok(())
}

fn region_eta_power(family: &IntegralFamily, region: &LoopRegion, scaling: i64) -> Atom {
    let hard = region.hard.iter().filter(|&&h| h).count() as i64;
    (Atom::num(hard) * (Atom::num((family.dimension, 2)) - Atom::var(family.epsilon))
        - Atom::num((scaling, 2)))
    .together()
    .cancel()
}

/// Region coordinates, the integrand in t = eta^(-1/2) when requested, and
/// the total eta scaling degree of the denominators.
fn region_integrand(
    family: &IntegralFamily,
    transformed: &IntegralFamily,
    integral: &Integral,
    shifted: &[bool],
    region: &LoopRegion,
    build: bool,
) -> Result<(Vec<Atom>, Atom, i64)> {
    if transformed.propagators.len() != family.propagators.len() {
        return Err(Error::InvalidInput("transformed region family".into()));
    }
    let loops = family.loops.len();
    let mut coordinate_powers = Vec::new();
    for i in 0..loops {
        for j in i..loops {
            coordinate_powers.push(u8::from(region.hard[i]) + u8::from(region.hard[j]));
        }
    }
    for i in 0..loops {
        for _ in &family.external {
            coordinate_powers.push(u8::from(region.hard[i]));
        }
    }
    let coordinates = (0..coordinate_powers.len())
        .map(|i| Atom::var(symbol!(format!("symbolica_amflow::sp_{i}"))))
        .collect::<Vec<_>>();
    let t = symbol!("symbolica_amflow::region_t");
    let mut integrand = Atom::num(1);
    let mut scaling = 0_i64;
    for ((p, &nu), &q) in transformed.propagators.iter().zip(&integral.0).zip(shifted) {
        if nu == 0 {
            continue;
        }
        let mut terms = [
            p.constant.clone(),
            Atom::new(),
            if q { Atom::num(-1) } else { Atom::new() },
        ];
        for ((c, sp), &power) in p
            .scalar_products
            .iter()
            .zip(&coordinates)
            .zip(&coordinate_powers)
        {
            terms[power as usize] = &terms[power as usize] + c * sp;
        }
        let degree = (0..=2)
            .rev()
            .find(|&k| !terms[k].is_zero())
            .ok_or_else(|| Error::InvalidInput("zero propagator in region".into()))?;
        if build {
            let polynomial = (0..=degree).fold(Atom::new(), |s, k| {
                s + &terms[k] * Atom::var(t).pow((degree - k) as i64)
            });
            integrand *= polynomial.pow(-(nu as i64));
        }
        scaling += degree as i64 * nu as i64;
    }
    Ok((coordinates, integrand, scaling))
}
