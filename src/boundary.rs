//! Boundary providers and matching of asymptotic data to a Frobenius basis.
use crate::frobenius::FrobeniusBasis;
use crate::frobenius::stream::{RetainedBasis, RetainedReads, Retention};
use crate::numeric::{
    ConstraintFailure, ConstraintRow, solve_constraints_at_digits, solve_sparse_constraints,
};
use crate::{ComplexFloat as C, Error, Integral, IntegralFamily, Precision, Result};
use symbolica::prelude::*;

mod exponents;
use exponents::Exponents;
#[cfg(test)]
mod retention_tests;

#[derive(Clone, Debug)]
pub struct LeadingBoundary {
    pub exponent: Atom,
    pub coefficient: C,
}

pub trait BoundaryProvider: Send + Sync {
    /// Whether this provider matches a complete inventory of physical powers
    /// at auxiliary-mass infinity and enforces zero on all absent classes.
    /// A provider of leading data or arbitrary matching constants cannot
    /// certify that an unrecognized sampled homogeneous mode is absent.
    fn matches_complete_regions(&self) -> bool {
        false
    }

    /// Match the explicitly prepared deformation. Custom providers which use
    /// `constants` retain their supplied-boundary contract; automatic providers
    /// must use this mask rather than reconstructing it from evaluation options.
    #[allow(clippy::too_many_arguments)]
    fn constants_with_deformation(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &FrobeniusBasis,
    ) -> Result<Vec<C>> {
        validate_deformation_mask(family, shifted)?;
        self.constants(family, basis, epsilon, p, solutions)
    }

    /// `refine(precision)` rebuilds `solutions` at `precision`. A provider
    /// may call it with a higher precision when its match is precision
    /// limited, or with the basis' own precision to rebuild a basis it
    /// released while evaluating recursive boundary data; the rebuilt basis
    /// is then identical to the original.
    #[doc(hidden)]
    #[allow(clippy::too_many_arguments)]
    fn constants_with_refinement(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut FrobeniusBasis,
        _refine: &dyn Fn(Precision) -> Result<FrobeniusBasis>,
    ) -> Result<Vec<C>> {
        self.constants_with_deformation(family, basis, shifted, epsilon, p, solutions)
    }

    /// The Frobenius order this provider needs to plan its boundary data,
    /// if it can plan from a truncated basis; see
    /// [`Self::constants_with_planning_prefix`].
    #[doc(hidden)]
    fn planning_order(&self) -> Option<usize> {
        None
    }

    /// As [`Self::constants_with_refinement`], with `solutions` holding only
    /// the first [`Self::planning_order`] orders of the basis at its full
    /// precision, and `refine` building the complete basis. On success
    /// `solutions` is complete, and the constants are those
    /// [`Self::constants_with_refinement`] returns for the complete basis.
    #[doc(hidden)]
    #[allow(clippy::too_many_arguments)]
    fn constants_with_planning_prefix(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut FrobeniusBasis,
        refine: &dyn Fn(Precision) -> Result<FrobeniusBasis>,
    ) -> Result<Vec<C>> {
        *solutions = refine(solutions.precision)?;
        self.constants_with_refinement(family, basis, shifted, epsilon, p, solutions, refine)
    }

    /// As [`Self::constants_with_planning_prefix`], with `retained` able to
    /// build the complete basis as a stream that keeps only what a
    /// [`Retention`] states, for the [`RetainedReads`] given (`Ok(None)`
    /// when it must be built in full).
    /// Returns the constants and, when they were matched on a retained
    /// basis, that basis; `solutions` is then not the complete basis. The
    /// constants are those [`Self::constants_with_planning_prefix`] returns.
    /// The retained types are crate internal: other providers keep this
    /// default.
    #[doc(hidden)]
    #[allow(clippy::too_many_arguments, private_interfaces)]
    fn constants_with_retained_basis(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut FrobeniusBasis,
        refine: &dyn Fn(Precision) -> Result<FrobeniusBasis>,
        _retained: &dyn Fn(Precision, &Retention, RetainedReads) -> Result<Option<RetainedBasis>>,
    ) -> Result<(Vec<C>, Option<RetainedBasis>)> {
        self.constants_with_planning_prefix(family, basis, shifted, epsilon, p, solutions, refine)
            .map(|constants| (constants, None))
    }

    fn constants(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        epsilon: &Rational,
        p: Precision,
        solutions: &FrobeniusBasis,
    ) -> Result<Vec<C>> {
        solutions.match_leading(&self.leading(family, basis, epsilon, p)?)
    }
    /// Data at z=1/eta -> 0; one entry per integral in the supplied basis.
    fn leading(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        epsilon: &Rational,
        p: Precision,
    ) -> Result<Vec<LeadingBoundary>>;
}

/// All-hard boundary for one-loop families with unit quadratic coefficients.
/// Its coefficients are analytic massive-vacuum integrals, not fitted values.
#[derive(Clone, Copy, Debug, Default)]
pub struct OneLoopBoundary;
impl BoundaryProvider for OneLoopBoundary {
    fn constants_with_deformation(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &FrobeniusBasis,
    ) -> Result<Vec<C>> {
        validate_deformation_mask(family, shifted)?;
        if !all_physical_lines_shifted(family, shifted) {
            return Err(Error::Unsupported(
                "OneLoopBoundary requires all physical propagators to be shifted; use RecursiveBoundary for partial deformations".into(),
            ));
        }
        self.constants(family, basis, epsilon, p, solutions)
    }

    fn leading(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        epsilon: &Rational,
        p: Precision,
    ) -> Result<Vec<LeadingBoundary>> {
        if family.loops.len() != 1 {
            return Err(Error::Unsupported(
                "OneLoopBoundary supports one-loop families; use RecursiveBoundary for multiloop families".into(),
            ));
        }
        for d in &family.propagators {
            if d.scalar_products.first() != Some(&Atom::num(1)) {
                return Err(Error::Unsupported(
                    "one-loop boundary requires unit coefficient of l^2".into(),
                ));
            }
        }
        let half_dimension = Rational::from((family.dimension, 2)) - epsilon;
        basis
            .iter()
            .map(|integral| {
                let power = integral.0[..family.physical_propagators]
                    .iter()
                    .map(|&v| v as i64)
                    .sum::<i64>();
                let rank = -integral.0[family.physical_propagators..]
                    .iter()
                    .map(|&v| v as i64)
                    .sum::<i64>();
                if power <= 0 {
                    return Ok(LeadingBoundary {
                        exponent: Atom::num(power - rank) - Atom::num((family.dimension, 2))
                            + Atom::var(family.epsilon),
                        coefficient: p.zero(),
                    });
                }
                let gamma = |q: Rational| p.gamma_real(&p.rational(&q).re);
                let coefficient = p.div(
                    &p.mul(
                        &gamma(&half_dimension + &Rational::from(rank))?,
                        &gamma(Rational::from(power - rank) - &half_dimension)?,
                    ),
                    &p.mul(
                        &gamma(half_dimension.clone())?,
                        &gamma(Rational::from(power))?,
                    ),
                );
                let coefficient = if (power + rank) % 2 == 0 {
                    coefficient
                } else {
                    p.neg(&coefficient)
                };
                Ok(LeadingBoundary {
                    exponent: Atom::num(power - rank) - Atom::num((family.dimension, 2))
                        + Atom::var(family.epsilon),
                    coefficient,
                })
            })
            .collect()
    }
}

pub(crate) fn validate_deformation_mask(family: &IntegralFamily, shifted: &[bool]) -> Result<()> {
    if shifted.len() != family.propagators.len()
        || family.physical_propagators > shifted.len()
        || !shifted.iter().any(|&shift| shift)
        || shifted[family.physical_propagators..]
            .iter()
            .any(|&shift| shift)
    {
        return Err(Error::InvalidInput(
            "auxiliary deformation must select physical propagators with one mask slot per family propagator".into(),
        ));
    }
    Ok(())
}

pub(crate) fn all_physical_lines_shifted(family: &IntegralFamily, shifted: &[bool]) -> bool {
    shifted[..family.physical_propagators]
        .iter()
        .all(|&shift| shift)
}

impl FrobeniusBasis {
    /// Fix constants from asymptotic leading coefficients and absence of other
    /// power sectors. Only valid when the provider supplies all contributing regions.
    pub fn match_leading(&self, leading: &[LeadingBoundary]) -> Result<Vec<C>> {
        self.match_leading_at_digits(leading, self.precision.bits / 5)
    }
    pub(crate) fn match_leading_at_digits(
        &self,
        leading: &[LeadingBoundary],
        check_digits: u32,
    ) -> Result<Vec<C>> {
        let p = self.precision;
        let n = self.columns.len();
        if leading.len() != n {
            return Err(Error::InvalidInput("boundary basis dimension".into()));
        }
        let mut equations = Vec::new();
        let mut rhs = Vec::new();
        for (j, column) in self.columns.iter().enumerate() {
            if !leading.iter().any(|b| {
                (&b.exponent - &column.exponent)
                    .together()
                    .cancel()
                    .to_string()
                    .parse::<i64>()
                    .is_ok()
            }) {
                let mut row = vec![p.zero(); n];
                row[j] = p.i(1);
                equations.push(row);
                rhs.push(p.zero());
            }
        }
        for (i, boundary) in leading.iter().enumerate() {
            let mut max_preceding = 0;
            for column in &self.columns {
                if let Ok(k) = (&boundary.exponent - &column.exponent)
                    .together()
                    .cancel()
                    .to_string()
                    .parse::<i64>()
                {
                    max_preceding = max_preceding.max(k);
                }
            }
            if max_preceding > self.columns[0].coefficients.len() as i64 {
                return Err(Error::Accuracy("insufficient boundary series order".into()));
            }
            for before in 0..=max_preceding.max(0) {
                let mut row = vec![p.zero(); n];
                for (j, column) in self.columns.iter().enumerate() {
                    if let Ok(k) = (&boundary.exponent - &column.exponent - Atom::num(before))
                        .together()
                        .cancel()
                        .to_string()
                        .parse::<i64>()
                        && k >= 0
                    {
                        let coeff = column.coefficients.get(k as usize).ok_or_else(|| {
                            Error::Accuracy("boundary expansion too short".into())
                        })?;
                        row[j] = coeff[0][i].clone();
                    }
                }
                equations.push(row);
                rhs.push(if before == 0 {
                    boundary.coefficient.clone()
                } else {
                    p.zero()
                });
            }
        }
        solve_constraints_at_digits(p, equations, rhs, n, check_digits)
    }
}

/// One Taylor series within a dimensional region at z=1/eta=0.
#[derive(Clone, Debug)]
pub struct RegionBoundary {
    pub exponent: Atom,
    pub coefficients: Vec<C>,
}

impl FrobeniusBasis {
    /// Match every supplied power and require logarithmic coefficients to vanish.
    /// Distinct epsilon-dependent exponent classes are kept separate.
    pub fn match_regions(&self, data: &[Vec<RegionBoundary>]) -> Result<Vec<C>> {
        self.match_regions_at_digits(data, self.precision.bits / 5)
    }
    pub(crate) fn match_regions_at_digits(
        &self,
        data: &[Vec<RegionBoundary>],
        check_digits: u32,
    ) -> Result<Vec<C>> {
        self.match_regions_with_precision_hint(data, self.precision, check_digits)
            .map_err(|failure| failure.error)
    }

    pub(crate) fn match_regions_with_precision_hint(
        &self,
        data: &[Vec<RegionBoundary>],
        rhs_precision: Precision,
        check_digits: u32,
    ) -> std::result::Result<Vec<C>, ConstraintFailure> {
        match_regions_with_precision_hint(self, data, rhs_precision, check_digits)
    }
}

/// [`FrobeniusBasis::match_regions_with_precision_hint`] of any basis a
/// boundary reads.
pub(crate) fn match_regions_with_precision_hint<B: BoundaryBasis + ?Sized>(
    basis: &B,
    data: &[Vec<RegionBoundary>],
    rhs_precision: Precision,
    check_digits: u32,
) -> std::result::Result<Vec<C>, ConstraintFailure> {
    let p = basis.precision();
    let n = basis.columns();
    if data.len() != n {
        return Err(Error::InvalidInput("region boundary dimension".into()).into());
    }
    let mut exponents = Exponents::default();
    let columns = (0..n)
        .map(|j| exponents.id(basis.exponent(j)))
        .collect::<Vec<_>>();
    let regions_of = data
        .iter()
        .map(|regions| {
            regions
                .iter()
                .map(|r| exponents.id(&r.exponent))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut rows = Vec::new();
    let mut rhs = Vec::new();
    for (i, regions) in data.iter().enumerate() {
        let region_ids = &regions_of[i];
        // The powers of this component in atom order, each once.
        let mut powers = Vec::new();
        let mut seen = std::collections::HashSet::new();
        let mut insert = |id: usize| {
            if seen.insert(id) {
                powers.push(id);
            }
        };
        for (region, &r) in regions.iter().zip(region_ids) {
            for k in 0..region.coefficients.len() {
                insert(exponents.shifted(r, k));
            }
        }
        // A region starts at its stated leading power. Lower powers in
        // the same indicial class are known zeros, not missing data.
        let end_powers: Vec<_> = regions
            .iter()
            .map(|r| {
                exponents.id(&(&r.exponent + Atom::num(r.coefficients.len() as i64 - 1)))
            })
            .collect();
        for (j, &c) in columns.iter().enumerate() {
            let orders = basis.orders(j);
            let end = regions
                .iter()
                .zip(&end_powers)
                .filter_map(|(r, &end_power)| {
                    let end = exponents.index(end_power, c)?;
                    // An uncomputed region states its leading power only.
                    // Use available lower known-zero coefficients without
                    // demanding a longer expansion for an unused component.
                    Some(if r.coefficients.is_empty() {
                        end.min(orders.saturating_sub(1))
                    } else {
                        end
                    })
                })
                .max();
            if let Some(end) = end {
                if end >= orders {
                    return Err(Error::Accuracy("insufficient boundary series".into()).into());
                }
                for k in 0..=end {
                    insert(exponents.shifted(c, k));
                }
            }
        }
        // A class absent in this component is identically zero even when
        // it is allowed in another component. These constraints can fix
        // constants without evaluating any region integral here.
        for (j, &c) in columns.iter().enumerate() {
            if !region_ids
                .iter()
                .any(|&r| exponents.signed(r, c).is_some())
            {
                basis.nonzero_orders(j, i, &mut |k| insert(exponents.shifted(c, k)))?;
            }
        }
        // The order and identity of an ordered set of the atoms.
        powers.sort_by(|&a, &b| exponents.atom(a).cmp(exponents.atom(b)));
        powers.dedup_by(|a, b| exponents.atom(*a).cmp(exponents.atom(*b)).is_eq());
        'powers: for exponent in powers {
            let absent_class = !region_ids
                .iter()
                .any(|&r| exponents.signed(exponent, r).is_some());
            // Do not mistake an uncomputed subleading term of another
            // region in the same class for a known zero.
            if regions.iter().zip(region_ids).any(|(region, &r)| {
                exponents
                    .index(exponent, r)
                    .is_some_and(|k| k >= region.coefficients.len())
            }) {
                continue;
            }
            let mut desired = rhs_precision.zero();
            for (region, &r) in regions.iter().zip(region_ids) {
                if let Some(k) = exponents.index(exponent, r)
                    && let Some(value) = region.coefficients.get(k)
                {
                    desired = rhs_precision.add(&desired, value);
                }
            }
            // Sparse rows: the entries of the columns in this class, in
            // column order.
            let mut logarithms: Vec<ConstraintRow> = vec![Vec::new()];
            for (j, &c) in columns.iter().enumerate() {
                if let Some(k) = exponents.index(exponent, c) {
                    let Some(logs) = basis.logs(j, k) else {
                        if absent_class {
                            continue 'powers;
                        }
                        return Err(Error::Accuracy(
                            "insufficient Frobenius boundary order".into(),
                        )
                        .into());
                    };
                    if logarithms.len() < logs {
                        logarithms.resize_with(logs, Vec::new);
                    }
                    for (l, row) in logarithms.iter_mut().enumerate().take(logs) {
                        row.push((j, basis.value(j, k, l, i)?.clone()));
                    }
                }
            }
            for (l, row) in logarithms.into_iter().enumerate() {
                rows.push(row);
                rhs.push(if l == 0 { desired.clone() } else { p.zero() });
            }
        }
    }
    for (j, &c) in columns.iter().enumerate() {
        if !regions_of
            .iter()
            .flatten()
            .any(|&r| exponents.signed(r, c).is_some())
        {
            rows.push(vec![(j, p.i(1))]);
            rhs.push(p.zero());
        }
    }
    solve_sparse_constraints(p, rows, rhs, n, check_digits)
}

// Greedy row-rank analysis of the Frobenius solution determines which region
// coefficients are actually needed. Most components need no boundary integral:
// the differential equations already determine them from a smaller set.
impl FrobeniusBasis {
    pub(crate) fn region_orders(
        &self,
        powers: &[Vec<Atom>],
        max_half_order: usize,
    ) -> Result<Vec<Vec<Option<usize>>>> {
        self.region_orders_at_digits(powers, max_half_order, self.precision.bits / 5)
    }
    pub(crate) fn region_orders_at_digits(
        &self,
        powers: &[Vec<Atom>],
        max_half_order: usize,
        check_digits: u32,
    ) -> Result<Vec<Vec<Option<usize>>>> {
        region_orders_at_digits(self, powers, max_half_order, check_digits)
    }

    /// [`Self::region_orders_at_digits`] of the complete basis, planned from
    /// this basis holding only its lowest orders with the same values, or
    /// `None` if more orders could change the plan.
    ///
    /// The plan adds candidate coefficients to an independent set in
    /// (cost, component, exponent) order until every constant is fixed. Its
    /// orders are those of the complete basis when every processed candidate
    /// was complete in the prefix and every candidate only higher orders
    /// generate costs more than the last processed one: the complete basis
    /// then processes the same candidates with the same rows first. A
    /// candidate's cost never decreases with its order, so the first order
    /// beyond each column's prefix bounds it. A class unrelated to every
    /// region of a component costs nothing at any order there and is not
    /// bounded, unless it is unrelated to every region of every component:
    /// its constants are then fixed to zero before any candidate, and a
    /// candidate row of that class has no other column.
    pub(crate) fn prefix_region_orders_at_digits(
        &self,
        powers: &[Vec<Atom>],
        max_half_order: usize,
        check_digits: u32,
    ) -> Result<Option<Vec<Vec<Option<usize>>>>> {
        let mut exponents = Exponents::default();
        let plan =
            match plan_region_orders(self, &mut exponents, powers, max_half_order, check_digits) {
                Ok(plan) => plan,
                Err(Error::IncompleteReduction(_)) => return Ok(None),
                Err(error) => return Err(error),
            };
        if plan.incomplete {
            return Ok(None);
        }
        let power_ids = powers
            .iter()
            .map(|regions| regions.iter().map(|p| exponents.id(p)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        for column in &self.columns {
            let c = exponents.id(&column.exponent);
            if !power_ids
                .iter()
                .flatten()
                .any(|&power| exponents.half_signed(power, c).is_some())
            {
                continue;
            }
            let missing = i64::try_from(column.coefficients.len())
                .map_err(|_| Error::InvalidInput("Frobenius prefix length".into()))?;
            for regions in &power_ids {
                let mut cost = None;
                for &power in regions {
                    if let Some(offset) = exponents.half_signed(c, power) {
                        let offset = offset.saturating_add(missing.saturating_mul(2));
                        if offset >= 0 {
                            cost = Some(cost.unwrap_or(0).max(offset));
                        }
                    }
                }
                if cost.unwrap_or(0) <= plan.last_cost {
                    return Ok(None);
                }
            }
        }
        Ok(Some(plan.orders))
    }

}

/// [`FrobeniusBasis::region_orders_at_digits`] of any basis a boundary
/// reads.
pub(crate) fn region_orders_at_digits<B: BoundaryBasis + ?Sized>(
    basis: &B,
    powers: &[Vec<Atom>],
    max_half_order: usize,
    check_digits: u32,
) -> Result<Vec<Vec<Option<usize>>>> {
    plan_region_orders(
        basis,
        &mut Exponents::default(),
        powers,
        max_half_order,
        check_digits,
    )
    .map(|plan| plan.orders)
}

fn plan_region_orders<B: BoundaryBasis + ?Sized>(
    basis: &B,
    exponents: &mut Exponents,
    powers: &[Vec<Atom>],
    max_half_order: usize,
    check_digits: u32,
) -> Result<RegionOrderPlan> {
    let p = basis.precision();
    let n = basis.columns();
    if powers.len() != n || !basis.square() {
        return Err(Error::InvalidInput("region planning dimension".into()));
    }
    let zero = p.zero();
    let mut orders: Vec<Vec<Option<usize>>> = powers
        .iter()
        .map(|regions| vec![None; regions.len()])
        .collect();
    let mut independent = IndependentBoundaryRows::new(p, check_digits);
    let columns = (0..n)
        .map(|j| exponents.id(basis.exponent(j)))
        .collect::<Vec<_>>();
    let power_ids = powers
        .iter()
        .map(|regions| regions.iter().map(|p| exponents.id(p)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    // Classes absent from every region have zero integration constants.
    for (j, &c) in columns.iter().enumerate() {
        if !power_ids
            .iter()
            .flatten()
            .any(|&power| exponents.half_signed(power, c).is_some())
        {
            let mut row = vec![zero.clone(); n];
            row[j] = p.i(1);
            independent.insert(row);
        }
    }
    // A candidate is a coefficient in one component of the full solution.
    // Store only its identity; dense rows are built lazily after sorting.
    // Candidates are ordered and deduplicated like an ordered set of
    // (component, exponent atom) pairs.
    let mut candidates = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for (j, &c) in columns.iter().enumerate() {
        for k in 0..basis.orders(j) {
            let mut shifted = None;
            basis.nonzero_components(j, k, &mut |i| {
                let exponent = *shifted.get_or_insert_with(|| exponents.shifted(c, k));
                if seen.insert((i, exponent)) {
                    candidates.push((i, exponent));
                }
            });
        }
    }
    drop(seen);
    candidates.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| exponents.atom(a.1).cmp(exponents.atom(b.1)))
    });
    candidates.dedup_by(|a, b| {
        a.0 == b.0 && exponents.atom(a.1).cmp(exponents.atom(b.1)).is_eq()
    });
    let mut candidates = candidates
        .into_iter()
        .filter_map(|(i, exponent)| {
            let required = power_ids[i]
                .iter()
                .map(|&power| {
                    exponents
                        .half_signed(exponent, power)
                        .and_then(|k| usize::try_from(k).ok())
                })
                .collect::<Vec<_>>();
            let cost = required.iter().flatten().copied().max().unwrap_or(0);
            (cost <= max_half_order).then_some((cost, i, exponent, required))
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|a, b| {
        (a.0, a.1)
            .cmp(&(b.0, b.1))
            .then_with(|| exponents.atom(a.2).cmp(exponents.atom(b.2)))
    });
    // The cost of the last processed candidate, and whether any
    // processed candidate lacked a coefficient of some column.
    let mut last_cost = -1;
    let mut incomplete = false;
    for (cost, i, exponent, required) in candidates {
        if independent.rows.len() == n {
            return Ok(RegionOrderPlan {
                orders,
                last_cost,
                incomplete,
            });
        }
        last_cost = cost as i64;
        let mut rows = vec![vec![zero.clone(); n]];
        let mut complete = true;
        for (j, &c) in columns.iter().enumerate() {
            let Some(k) = exponents.index(exponent, c) else {
                continue;
            };
            let Some(logs) = basis.logs(j, k) else {
                complete = false;
                break;
            };
            if rows.len() < logs {
                rows.resize_with(logs, || vec![zero.clone(); n]);
            }
            for (l, row) in rows.iter_mut().enumerate().take(logs) {
                row[j] = basis.value(j, k, l, i)?.clone();
            }
        }
        if !complete {
            incomplete = true;
            continue;
        }
        let mut useful = false;
        for row in rows {
            useful |= independent.insert(row);
        }
        if useful {
            for (order, needed) in orders[i].iter_mut().zip(required) {
                if let Some(needed) = needed {
                    *order = Some(order.unwrap_or(0).max(needed));
                }
            }
        }
    }
    if independent.rows.len() == n {
        Ok(RegionOrderPlan {
            orders,
            last_cost,
            incomplete,
        })
    } else {
        Err(Error::IncompleteReduction(format!(
            "boundary coefficients through half-order {max_half_order} fix {} of {n} constants; increase the Frobenius order or boundary limit",
            independent.rows.len()
        )))
    }
}

/// The coefficients of a basis at auxiliary-mass infinity that a boundary
/// plan or match reads: a full basis, or what a [`Retention`] kept of a
/// streamed one ([`region_retention`]).
pub(crate) trait BoundaryBasis {
    fn precision(&self) -> Precision;
    fn columns(&self) -> usize;
    fn exponent(&self, column: usize) -> &Atom;
    /// The number of orders of `column`.
    fn orders(&self, column: usize) -> usize;
    /// The logarithm count of order `k` of `column`, `None` past its end.
    fn logs(&self, column: usize, k: usize) -> Option<usize>;
    /// Coefficient `[k][l][i]` of `column`, `l` below [`Self::logs`]. An
    /// error if it was not kept.
    fn value(&self, column: usize, k: usize, l: usize, i: usize) -> Result<&C>;
    /// Calls `f(i)` for each component `i`, increasing, that is nonzero in
    /// some logarithm at order `k` of `column`. A retained basis visits only
    /// the components it kept at that order; a plan reads no other there.
    fn nonzero_components(&self, column: usize, k: usize, f: &mut dyn FnMut(usize));
    /// Calls `f(k)` for each order `k`, increasing, at which component `i`
    /// of `column` is nonzero in some logarithm. An error if the component
    /// was not kept at every order.
    fn nonzero_orders(&self, column: usize, i: usize, f: &mut dyn FnMut(usize)) -> Result<()>;
    /// Whether every coefficient row has one entry per column.
    fn square(&self) -> bool;
}

impl BoundaryBasis for FrobeniusBasis {
    fn precision(&self) -> Precision {
        self.precision
    }
    fn columns(&self) -> usize {
        self.columns.len()
    }
    fn exponent(&self, column: usize) -> &Atom {
        &self.columns[column].exponent
    }
    fn orders(&self, column: usize) -> usize {
        self.columns[column].coefficients.len()
    }
    fn logs(&self, column: usize, k: usize) -> Option<usize> {
        self.columns[column].coefficients.get(k).map(Vec::len)
    }
    fn value(&self, column: usize, k: usize, l: usize, i: usize) -> Result<&C> {
        Ok(&self.columns[column].coefficients[k][l][i])
    }
    fn nonzero_components(&self, column: usize, k: usize, f: &mut dyn FnMut(usize)) {
        let zero = self.precision.zero();
        let logs = &self.columns[column].coefficients[k];
        for i in 0..self.columns.len() {
            if logs.iter().any(|row| row[i] != zero) {
                f(i);
            }
        }
    }
    fn nonzero_orders(&self, column: usize, i: usize, f: &mut dyn FnMut(usize)) -> Result<()> {
        let zero = self.precision.zero();
        for (k, logs) in self.columns[column].coefficients.iter().enumerate() {
            if logs.iter().any(|row| row[i] != zero) {
                f(k);
            }
        }
        Ok(())
    }
    fn square(&self) -> bool {
        let n = self.columns.len();
        !self.columns.iter().any(|column| {
            column
                .coefficients
                .iter()
                .flatten()
                .any(|row| row.len() != n)
        })
    }
}

fn retention_miss() -> Error {
    Error::Numerical(crate::frobenius::stream::RETENTION_MISS.into())
}

impl BoundaryBasis for RetainedBasis {
    fn precision(&self) -> Precision {
        self.precision
    }
    fn columns(&self) -> usize {
        RetainedBasis::columns(self)
    }
    fn exponent(&self, column: usize) -> &Atom {
        RetainedBasis::exponent(self, column)
    }
    fn orders(&self, column: usize) -> usize {
        RetainedBasis::orders(self, column)
    }
    fn logs(&self, column: usize, k: usize) -> Option<usize> {
        RetainedBasis::logs(self, column, k)
    }
    fn value(&self, column: usize, k: usize, l: usize, i: usize) -> Result<&C> {
        RetainedBasis::value(self, column, k, l, i).ok_or_else(retention_miss)
    }
    fn nonzero_components(&self, column: usize, k: usize, f: &mut dyn FnMut(usize)) {
        RetainedBasis::nonzero_components(self, column, k, f)
    }
    fn nonzero_orders(&self, column: usize, i: usize, f: &mut dyn FnMut(usize)) -> Result<()> {
        if RetainedBasis::nonzero_orders(self, column, i, f) {
            Ok(())
        } else {
            Err(retention_miss())
        }
    }
    fn square(&self) -> bool {
        self.components() == RetainedBasis::columns(self)
    }
}

/// The coefficients of a basis with column `exponents` that a plan of the
/// region `powers` (one list per component) up to `max_half_order`, and a
/// match of the regions it plans, read.
///
/// For a component `i` and a column `c`:
/// - If `c` differs by an integer from no region power of `i`, the match
///   reads every order of component `i` where `c` is nonzero (an absent
///   class), so all its nonzero coefficients are kept. A plan's candidates
///   from such a pair cost nothing or are half-integer related; they too
///   are among these.
/// - Otherwise a plan reads order `k` of `c` at component `i` only through
///   a candidate of cost `max(0, top + 2k)` at most `max_half_order`, where
///   `top` is the largest half-integer offset of `c` above a region power of
///   `i`; the cost never decreases with `k`. A match reads region powers up
///   to the planned region orders, which such candidates set, and the
///   column orders below them. So the lowest `(max_half_order - top) / 2 +
///   1` orders are kept for every component.
///
/// A read outside this set fails with
/// [`RETENTION_MISS`](crate::frobenius::stream::RETENTION_MISS) and its
/// reader falls back to the full basis.
pub(crate) fn region_retention(
    exponents: &[Atom],
    powers: &[Vec<Atom>],
    max_half_order: usize,
) -> Retention {
    let mut ids = Exponents::default();
    let columns = exponents.iter().map(|e| ids.id(e)).collect::<Vec<_>>();
    let power_ids = powers
        .iter()
        .map(|regions| regions.iter().map(|p| ids.id(p)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let max = i64::try_from(max_half_order).unwrap_or(i64::MAX);
    let mut dense = vec![0; columns.len()];
    let mut rows = vec![Vec::new(); columns.len()];
    for (j, &c) in columns.iter().enumerate() {
        for (i, regions) in power_ids.iter().enumerate() {
            if !regions.iter().any(|&r| ids.signed(r, c).is_some()) {
                rows[j].push(i);
                continue;
            }
            let Some(top) = regions.iter().filter_map(|&r| ids.half_signed(c, r)).max() else {
                continue;
            };
            if top <= max {
                let kept = usize::try_from((max - top) / 2)
                    .unwrap_or(usize::MAX)
                    .saturating_add(1);
                dense[j] = dense[j].max(kept);
            }
        }
    }
    Retention {
        exponents: exponents.to_vec(),
        dense,
        rows,
    }
}

/// Region orders and what the planning read of the basis.
struct RegionOrderPlan {
    orders: Vec<Vec<Option<usize>>>,
    /// The cost of the last processed candidate, -1 if none was processed.
    last_cost: i64,
    /// Whether a processed candidate lacked a coefficient of some column.
    incomplete: bool,
}

/// Region and Frobenius columns often share exponents across components and log rows.
/// Cache the normalized difference while the encoded keys and entry allowance fit.
/// [`Exponents`] uses this for exponents that are not affine.
#[derive(Default)]
struct ExponentOffsets<const SCALE: u8> {
    values: std::collections::HashMap<Atom, std::collections::HashMap<Atom, Option<i128>>>,
    charged_bytes: usize,
}

impl<const SCALE: u8> ExponentOffsets<SCALE> {
    fn get(&mut self, a: &Atom, b: &Atom) -> Option<i128> {
        if let Some(&value) = self.values.get(a).and_then(|row| row.get(b)) {
            return value;
        }
        let delta = a - b;
        let scaled = if SCALE == 1 {
            delta
        } else {
            Atom::num(SCALE as i64) * delta
        };
        let value = scaled.together().cancel().to_string().parse().ok();
        // Charge even a shared outer key for each pair. The per-entry allowance
        // also caps the number of retained pairs when both expressions are tiny.
        const BUDGET: usize = 1024 * 1024;
        let charge = a
            .as_view()
            .get_byte_size()
            .saturating_add(b.as_view().get_byte_size())
            .saturating_add(256);
        if charge > BUDGET {
            return value;
        }
        if charge > BUDGET - self.charged_bytes {
            self.values.clear();
            self.charged_bytes = 0;
        }
        self.values
            .entry(a.clone())
            .or_default()
            .insert(b.clone(), value);
        self.charged_bytes += charge;
        value
    }

    #[cfg(test)]
    fn signed(&mut self, a: &Atom, b: &Atom) -> Option<i64> {
        i64::try_from(self.get(a, b)?).ok()
    }

    #[cfg(test)]
    fn index(&mut self, a: &Atom, b: &Atom) -> Option<usize> {
        usize::try_from(self.get(a, b)?).ok()
    }
}

/// Echelon rows of the boundary plan. A row is independent if, after
/// elimination by the earlier rows, an entry exceeds both the absolute
/// tolerance and the rounding the elimination could leave in it
/// ([`crate::numeric::above_rounding`]): a dependent row of large entries
/// leaves rounding above any fixed tolerance.
struct IndependentBoundaryRows {
    p: Precision,
    tolerance: Float,
    /// Pivot column, normalized row, and its largest entry norm.
    rows: Vec<(usize, Vec<C>, Float)>,
}
impl IndependentBoundaryRows {
    fn new(p: Precision, check_digits: u32) -> Self {
        Self {
            p,
            tolerance: p.tolerance(check_digits),
            rows: Vec::new(),
        }
    }
    fn insert(&mut self, mut row: Vec<C>) -> bool {
        let p = self.p;
        let larger = |a: Float, b: Float| if b > a { b } else { a };
        let mut magnitude = row.iter().map(|v| p.norm(v)).fold(p.real(0), larger);
        let mut steps = 1_u32;
        for (pivot, previous, size) in &self.rows {
            let factor = row[*pivot].clone();
            if !(factor.re.is_zero() && factor.im.is_zero()) {
                magnitude = larger(magnitude, p.norm(&factor) * size);
                steps = steps.saturating_add(1);
            }
            for j in *pivot..row.len() {
                row[j] = p.sub(&row[j], &p.mul(&factor, &previous[j]));
            }
        }
        let absolute = row.iter().position(|v| p.norm(v) > self.tolerance);
        let independent = row.iter().position(|v| {
            let norm = p.norm(v);
            norm > self.tolerance
                && crate::numeric::above_rounding(p, &norm, &magnitude, steps)
        });
        if independent != absolute {
            crate::path_ledger::count(crate::path_ledger::Path::RankAtRoundingNoise);
        }
        let Some(pivot) = independent else {
            return false;
        };
        row[..pivot].fill(p.zero());
        let divisor = row[pivot].clone();
        for value in &mut row[pivot..] {
            *value = p.div(value, &divisor);
        }
        let size = row[pivot..].iter().map(|v| p.norm(v)).fold(p.real(0), larger);
        // Insertion can discover a pivot left of an older pivot. Keep echelon
        // order so later rows eliminate that new pivot first.
        let index = self.rows.partition_point(|(column, _, _)| *column < pivot);
        self.rows.insert(index, (pivot, row, size));
        true
    }
}

#[cfg(test)]
mod planning_tests {
    use super::*;
    use crate::frobenius::FrobeniusColumn;

    #[test]
    fn exponent_offsets_preserve_classes_and_integer_ranges() {
        let mut whole = ExponentOffsets::<1>::default();
        let mut halves = ExponentOffsets::<2>::default();
        let x = parse!("offset_x");
        let rational = parse!("(offset_x^2 - 1)/(offset_x - 1)");
        assert_eq!(whole.signed(&rational, &x), Some(1));
        assert_eq!(whole.index(&x, &rational), None);
        let shifted = &x + Atom::num((1, 2));
        assert_eq!(whole.index(&shifted, &x), None);
        assert_eq!(halves.signed(&shifted, &x), Some(1));
        let zero = Atom::new();
        let large = parse!("9223372036854775808");
        assert_eq!(whole.signed(&large, &zero), None);
        assert_eq!(
            whole.index(&large, &zero),
            usize::try_from(1_u128 << 63).ok()
        );
        assert_eq!(whole.signed(&zero, &large), Some(i64::MIN));
        assert_eq!(halves.signed(&zero, &large), None);
    }

    /// A row proportional to an earlier one in exact arithmetic, with
    /// entries of size `10^50`, leaves rounding near `10^-15` at 60 digits,
    /// above a 20-digit tolerance. It fixes no further constant.
    #[test]
    fn a_dependent_row_of_large_entries_adds_no_constant() {
        let p = Precision::decimal(60).unwrap();
        let s = p.powi(&p.i(10), 50);
        let third = p.div(&s, &p.i(3));
        let seventh = p.div(&s, &p.i(7));
        let mut rows = IndependentBoundaryRows::new(p, 20);
        assert!(rows.insert(vec![s.clone(), third.clone()]));
        let second = vec![seventh.clone(), p.div(&third, &p.i(7))];
        let residue = p.sub(&second[1], &p.mul(&seventh, &p.div(&third, &s)));
        assert!(p.norm(&residue) > p.tolerance(20), "{residue}");
        assert!(!rows.insert(second));
        assert_eq!(rows.rows.len(), 1);
        // An independent row of the same size is still taken.
        assert!(rows.insert(vec![seventh, third]));
        assert_eq!(rows.rows.len(), 2);
    }

    #[test]
    fn avoids_high_order_components_already_fixed_by_the_system() {
        let p = Precision::decimal(60).unwrap();
        // Fundamental matrix [[1,0],[x^12,1]]. Its two constants are
        // determined at order zero; expanding the second component to x^12
        // would ask for a redundant, potentially expensive boundary integral.
        let mut first = vec![vec![vec![p.zero(); 2]]; 13];
        first[0][0][0] = p.i(1);
        first[12][0][1] = p.i(1);
        let mut second = vec![vec![vec![p.zero(); 2]]; 13];
        second[0][0][1] = p.i(1);
        let basis = FrobeniusBasis {
            columns: vec![
                FrobeniusColumn {
                    exponent: Atom::new(),
                    coefficients: first,
                },
                FrobeniusColumn {
                    exponent: Atom::new(),
                    coefficients: second,
                },
            ],
            precision: p,
        };
        let powers = vec![vec![Atom::new()]; 2];
        assert_eq!(
            basis.region_orders(&powers, 0).unwrap(),
            vec![vec![Some(0)]; 2]
        );
        let values = basis
            .match_regions(&[
                vec![RegionBoundary {
                    exponent: Atom::new(),
                    coefficients: vec![p.i(2)],
                }],
                vec![RegionBoundary {
                    exponent: Atom::new(),
                    coefficients: vec![p.i(3)],
                }],
            ])
            .unwrap();
        assert!(p.close(&values[0], &p.i(2), 40));
        assert!(p.close(&values[1], &p.i(3), 40));
    }

    /// The basis truncated after its first `length` orders.
    fn prefix(basis: &FrobeniusBasis, length: usize) -> FrobeniusBasis {
        FrobeniusBasis {
            columns: basis
                .columns
                .iter()
                .map(|column| FrobeniusColumn {
                    exponent: column.exponent.clone(),
                    coefficients: column.coefficients[..length].to_vec(),
                })
                .collect(),
            precision: basis.precision,
        }
    }

    /// Every prefix certifies the complete basis' orders or defers to it,
    /// and the prefixes from `certified` on certify them.
    fn check_prefixes(basis: &FrobeniusBasis, powers: &[Vec<Atom>], certified: Option<usize>) {
        let complete = basis.region_orders(powers, 0).unwrap();
        let length = basis.columns[0].coefficients.len();
        for l in 1..=length {
            let planned = prefix(basis, l)
                .prefix_region_orders_at_digits(powers, 0, basis.precision.bits / 5)
                .unwrap();
            if let Some(orders) = &planned {
                assert_eq!(orders, &complete, "prefix of {l} orders");
            }
            assert_eq!(
                planned.is_some(),
                certified.is_some_and(|c| l >= c),
                "prefix of {l} orders"
            );
        }
    }

    #[test]
    fn planning_prefixes_certify_the_complete_basis_plan_or_defer() {
        let p = Precision::decimal(60).unwrap();
        let column = |exponent: Atom, entries: &[(usize, usize, i64)], n: usize| {
            let mut coefficients = vec![vec![vec![p.zero(); n]]; 13];
            for &(k, i, value) in entries {
                coefficients[k][0][i] = p.i(value);
            }
            FrobeniusColumn {
                exponent,
                coefficients,
            }
        };
        let basis = |columns| FrobeniusBasis {
            columns,
            precision: p,
        };
        // Both constants are fixed at order zero, and a higher order of
        // either column costs more than any processed candidate.
        let fixed = basis(vec![
            column(Atom::new(), &[(0, 0, 1), (12, 1, 1)], 2),
            column(Atom::new(), &[(0, 1, 1)], 2),
        ]);
        check_prefixes(&fixed, &vec![vec![Atom::new()]; 2], Some(1));
        // The only candidate is the coefficient of x^3: shorter prefixes
        // cannot fix the constant, and longer ones certify the plan.
        let late = basis(vec![column(Atom::new(), &[(3, 0, 1), (7, 0, 2)], 1)]);
        check_prefixes(&late, &[vec![Atom::num(3)]], Some(4));
        // A class absent from every region has a zero constant: its higher
        // orders cannot change the plan.
        let absent = basis(vec![
            column(Atom::new(), &[(0, 0, 1), (5, 1, 1)], 2),
            column(parse!("prefix_y"), &[(0, 1, 1), (9, 0, 1)], 2),
        ]);
        check_prefixes(&absent, &[vec![Atom::new()], vec![Atom::new()]], Some(1));
        // A class with regions in one component but none in the other costs
        // nothing there at any order, so no prefix can certify the plan.
        let unrelated = basis(vec![
            column(Atom::new(), &[(0, 0, 1), (2, 1, 1)], 2),
            column(parse!("prefix_z"), &[(0, 1, 1), (4, 0, 3)], 2),
        ]);
        check_prefixes(
            &unrelated,
            &[vec![Atom::new()], vec![parse!("prefix_z")]],
            None,
        );
    }

    #[test]
    fn includes_every_overlapping_region_at_the_selected_power() {
        let p = Precision::decimal(60).unwrap();
        let basis = FrobeniusBasis {
            columns: vec![FrobeniusColumn {
                exponent: Atom::num(1),
                coefficients: vec![vec![vec![p.i(1)]]],
            }],
            precision: p,
        };
        let powers = vec![vec![Atom::new(), Atom::num(1)]];
        assert!(matches!(
            basis.region_orders(&powers, 1),
            Err(Error::IncompleteReduction(_))
        ));
        assert_eq!(
            basis.region_orders(&powers, 2).unwrap(),
            vec![vec![Some(2), Some(0)]]
        );
        let values = basis
            .match_regions(&[vec![
                RegionBoundary {
                    exponent: Atom::new(),
                    coefficients: vec![p.zero(), p.i(2)],
                },
                RegionBoundary {
                    exponent: Atom::num(1),
                    coefficients: vec![p.i(3)],
                },
            ]])
            .unwrap();
        assert!(p.close(&values[0], &p.i(5), 40));
        // Leaving the first region uncomputed must not pretend its x^1 term
        // vanishes and return the second region's coefficient alone.
        assert!(matches!(
            basis.match_regions(&[vec![
                RegionBoundary {
                    exponent: Atom::new(),
                    coefficients: vec![]
                },
                RegionBoundary {
                    exponent: Atom::num(1),
                    coefficients: vec![p.i(3)]
                },
            ]]),
            Err(Error::IncompleteReduction(_))
        ));
    }

    #[test]
    fn uses_log_constraints_without_evaluating_redundant_components() {
        let p = Precision::decimal(60).unwrap();
        let basis = FrobeniusBasis {
            columns: vec![
                FrobeniusColumn {
                    exponent: Atom::new(),
                    coefficients: vec![vec![vec![p.i(1), p.zero()]]],
                },
                FrobeniusColumn {
                    exponent: Atom::new(),
                    coefficients: vec![vec![vec![p.zero(), p.i(1)], vec![p.i(1), p.zero()]]],
                },
            ],
            precision: p,
        };
        let powers = vec![vec![Atom::new()]; 2];
        assert_eq!(
            basis.region_orders(&powers, 0).unwrap(),
            vec![vec![Some(0)], vec![None]]
        );
        let values = basis
            .match_regions(&[
                vec![RegionBoundary {
                    exponent: Atom::new(),
                    coefficients: vec![p.i(7)],
                }],
                vec![RegionBoundary {
                    exponent: Atom::new(),
                    coefficients: vec![],
                }],
            ])
            .unwrap();
        assert!(p.close(&values[0], &p.i(7), 40));
        assert!(p.close(&values[1], &p.zero(), 40));
    }

    #[test]
    fn per_component_absent_classes_are_known_zero_constraints() {
        let p = Precision::decimal(60).unwrap();
        let basis = FrobeniusBasis {
            columns: vec![
                FrobeniusColumn {
                    exponent: parse!("component_eps"),
                    coefficients: vec![vec![vec![p.i(1), p.zero()]]],
                },
                FrobeniusColumn {
                    exponent: parse!("component_eps"),
                    coefficients: vec![vec![vec![p.i(1), p.i(1)]]],
                },
            ],
            precision: p,
        };
        let powers = vec![vec![Atom::new()], vec![parse!("component_eps")]];
        assert_eq!(
            basis.region_orders(&powers, 0).unwrap(),
            vec![vec![None], vec![Some(0)]]
        );
        let values = basis
            .match_regions(&[
                vec![RegionBoundary {
                    exponent: Atom::new(),
                    coefficients: vec![],
                }],
                vec![RegionBoundary {
                    exponent: parse!("component_eps"),
                    coefficients: vec![p.i(5)],
                }],
            ])
            .unwrap();
        assert!(p.close(&values[0], &p.i(-5), 40));
        assert!(p.close(&values[1], &p.i(5), 40));
    }

    #[test]
    fn unused_late_region_does_not_require_a_longer_frobenius_series() {
        let p = Precision::decimal(60).unwrap();
        let basis = FrobeniusBasis {
            columns: vec![
                FrobeniusColumn {
                    exponent: Atom::new(),
                    coefficients: vec![vec![vec![p.i(1), p.zero()]]],
                },
                FrobeniusColumn {
                    exponent: Atom::new(),
                    coefficients: vec![vec![vec![p.zero(), p.i(1)]]],
                },
            ],
            precision: p,
        };
        let powers = vec![vec![Atom::new()], vec![Atom::num(100)]];
        assert_eq!(
            basis.region_orders(&powers, 0).unwrap(),
            vec![vec![Some(0)], vec![None]]
        );
        let values = basis
            .match_regions(&[
                vec![RegionBoundary {
                    exponent: Atom::new(),
                    coefficients: vec![p.i(5)],
                }],
                vec![RegionBoundary {
                    exponent: Atom::num(100),
                    coefficients: vec![],
                }],
            ])
            .unwrap();
        assert!(p.close(&values[0], &p.i(5), 40));
        assert!(p.close(&values[1], &p.zero(), 40));
    }

    #[test]
    fn retains_half_integer_and_absent_dimensional_classes() {
        let p = Precision::decimal(60).unwrap();
        let basis = FrobeniusBasis {
            columns: vec![
                FrobeniusColumn {
                    exponent: Atom::num((1, 2)),
                    coefficients: vec![vec![vec![p.i(1), p.zero()]]],
                },
                FrobeniusColumn {
                    exponent: parse!("planning_eps"),
                    coefficients: vec![vec![vec![p.zero(), p.i(1)]]],
                },
            ],
            precision: p,
        };
        let powers = vec![vec![Atom::new()]; 2];
        assert_eq!(
            basis.region_orders(&powers, 1).unwrap(),
            vec![vec![Some(1)], vec![None]]
        );
        let values = basis
            .match_regions(&[
                vec![
                    RegionBoundary {
                        exponent: Atom::new(),
                        coefficients: vec![p.zero()],
                    },
                    RegionBoundary {
                        exponent: Atom::num((1, 2)),
                        coefficients: vec![p.i(4)],
                    },
                ],
                vec![
                    RegionBoundary {
                        exponent: Atom::new(),
                        coefficients: vec![],
                    },
                    RegionBoundary {
                        exponent: Atom::num((1, 2)),
                        coefficients: vec![],
                    },
                ],
            ])
            .unwrap();
        assert!(p.close(&values[0], &p.i(4), 40));
        assert!(p.close(&values[1], &p.zero(), 40));
    }
}
