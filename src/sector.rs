//! Compaction of an integral family to the propagators that a sector uses.
//!
//! Integrals whose indices vanish on some propagators do not depend on them.
//! A family of `N = L(L+1)/2 + L E` propagators can then be replaced by a
//! smaller complete family: a shift of the loop momenta by external momenta,
//! `l = l' + T p`, removes as many external momenta as possible from the used
//! propagators, the remaining external directions are spanned by `r <= E` new
//! external momenta `q = R p` with Gram matrix `R G R^T`, and new massless
//! irreducible numerators complete the family to `L(L+1)/2 + L r` propagators.
//! Reductions in the compact family involve fewer scalar products, which is
//! often an order of magnitude faster for low sectors of large families.
//!
//! Every used propagator keeps its slot order, its loop-momentum part and its
//! value as a function of the original momenta; [`SectorCompaction::verify`]
//! checks this exactly. Integral indices map both ways without loss:
//! [`SectorCompaction::to_compact`] and [`SectorCompaction::to_full`].
use crate::algebra::rref;
use crate::{Error, Integral, IntegralFamily, Propagator, Result};
use symbolica::prelude::*;

/// Maximum anchor subsets tried when choosing the loop-momentum shift.
const MAX_ANCHOR_SUBSETS: usize = 4096;

/// A complete family for the sector of some integrals of a larger family.
#[derive(Clone, Debug)]
pub struct SectorCompaction {
    /// The compact family: used propagators in their original order (physical
    /// before irreducible numerators), then new massless numerators.
    pub family: IntegralFamily,
    /// Full-family slot of each used propagator; compact slots beyond
    /// `slots.len()` are the new irreducible numerators.
    pub slots: Vec<usize>,
    /// Number of propagators in the full family.
    pub full_propagators: usize,
    /// Loop-momentum shift `T` (loops x full externals): `l = l' + T p`.
    pub shift: Vec<Vec<Atom>>,
    /// New external momenta `q_k = sum_j R_kj p_j` (compact x full externals).
    pub external_basis: Vec<Vec<Atom>>,
}

impl SectorCompaction {
    /// Compact `family` to the propagators with a nonzero index in any of
    /// `targets`, including irreducible numerators with negative indices.
    ///
    /// Scalar-product coefficients must be exact rationals; constants and the
    /// Gram matrix may be symbolic. The result is verified exactly before it
    /// is returned.
    pub fn new(family: &IntegralFamily, targets: &[Integral]) -> Result<Self> {
        if targets.is_empty() {
            return Err(Error::InvalidInput(
                "sector compaction needs targets".into(),
            ));
        }
        let shape = Shape::of(family)?;
        for target in targets {
            family.validate_integral(target)?;
        }
        let slots = (0..family.propagators.len())
            .filter(|&i| targets.iter().any(|t| t.0[i] != 0))
            .collect::<Vec<_>>();
        if slots.is_empty() {
            return Err(Error::InvalidInput(
                "sector compaction needs a nonzero index".into(),
            ));
        }
        let used = slots
            .iter()
            .map(|&i| shape.split(&family.propagators[i]))
            .collect::<Result<Vec<_>>>()?;
        let shift = choose_shift(&shape, &used)?;
        let shifted = used
            .iter()
            .map(|q| shape.shifted(q, &shift))
            .collect::<Vec<_>>();
        // A row-reduced basis of the external directions still in use.
        let rows = shifted
            .iter()
            .flat_map(|q| q.linear.iter().cloned())
            .collect::<Vec<_>>();
        let (reduced, pivots) = rref(rows);
        let external_basis = reduced.into_iter().take(pivots.len()).collect::<Vec<_>>();
        let r = external_basis.len();
        let gram = (0..r)
            .map(|a| {
                (0..r)
                    .map(|b| {
                        bilinear(
                            &external_basis[a],
                            &family.external_gram,
                            &external_basis[b],
                        )
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let compact = Shape {
            loops: shape.loops,
            externals: r,
        };
        let mut propagators = Vec::new();
        for (q, slot) in shifted.iter().zip(&slots) {
            // Coordinates in the reduced basis are the entries at the pivots.
            let coordinates = q
                .linear
                .iter()
                .map(|row| pivots.iter().map(|&j| row[j].clone()).collect())
                .collect::<Vec<Vec<Atom>>>();
            let constant = family.propagators[*slot].constant.clone()
                + shift_constant(
                    &family.propagators[*slot],
                    &shape,
                    &shift,
                    &family.external_gram,
                );
            propagators.push(compact.join(&q.quadratic, &coordinates, constant));
        }
        let physical = slots
            .iter()
            .filter(|&&i| i < family.physical_propagators)
            .count();
        complete(&compact, &gram, &mut propagators)?;
        let externals = (1..=r)
            .map(|k| {
                let mut name = format!("q{k}");
                while family.loops.contains(&name) || family.external.contains(&name) {
                    name.insert(0, '_');
                }
                name
            })
            .collect();
        let name = format!(
            "{}_sector_{}",
            family.name,
            slots
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join("_")
        );
        let compaction = Self {
            family: IntegralFamily {
                name,
                loops: family.loops.clone(),
                external: externals,
                external_gram: gram,
                propagators,
                physical_propagators: physical,
                epsilon: family.epsilon,
                dimension: family.dimension,
            },
            slots,
            full_propagators: family.propagators.len(),
            shift,
            external_basis,
        };
        compaction.verify(family)?;
        Ok(compaction)
    }

    /// True when the compact family has fewer propagators than the full one.
    pub fn is_smaller(&self) -> bool {
        self.family.propagators.len() < self.full_propagators
    }

    /// Indices of a full-family integral in the compact family. Fails for an
    /// integral with a nonzero index on a propagator that was dropped.
    pub fn to_compact(&self, integral: &Integral) -> Result<Integral> {
        if integral.0.len() != self.full_propagators {
            return Err(Error::InvalidInput(
                "integral index count does not match the full family".into(),
            ));
        }
        if let Some(i) =
            (0..self.full_propagators).find(|i| integral.0[*i] != 0 && !self.slots.contains(i))
        {
            return Err(Error::InvalidInput(format!(
                "propagator {i} has a nonzero index but is not part of the compacted sector"
            )));
        }
        let mut out = self
            .slots
            .iter()
            .map(|&i| integral.0[i])
            .collect::<Vec<_>>();
        out.resize(self.family.propagators.len(), 0);
        Ok(Integral(out))
    }

    /// Indices of a compact-family integral in the full family. Fails for an
    /// integral with a nonzero index on a new irreducible numerator, which
    /// has no counterpart in the full family.
    pub fn to_full(&self, integral: &Integral) -> Result<Integral> {
        if integral.0.len() != self.family.propagators.len() {
            return Err(Error::InvalidInput(
                "integral index count does not match the compact family".into(),
            ));
        }
        if integral.0[self.slots.len()..].iter().any(|&v| v != 0) {
            return Err(Error::InvalidInput(
                "a new irreducible numerator of the compact family has no full-family slot".into(),
            ));
        }
        let mut out = vec![0; self.full_propagators];
        for (&slot, &power) in self.slots.iter().zip(&integral.0) {
            out[slot] = power;
        }
        Ok(Integral(out))
    }

    /// Check exactly that every used propagator equals its full-family slot
    /// as a function of the original momenta, that the Gram matrix is that of
    /// the new external momenta, and that the compact family is complete.
    pub fn verify(&self, full: &IntegralFamily) -> Result<()> {
        let fail = |what: String| Err(Error::Numerical(format!("sector compaction: {what}")));
        let shape = Shape::of(full)?;
        let compact = Shape::of(&self.family)?;
        let r = compact.externals;
        if self.full_propagators != full.propagators.len()
            || self.family.loops != full.loops
            || self.family.epsilon != full.epsilon
            || self.family.dimension != full.dimension
        {
            return fail("families differ in loops, epsilon, dimension or size".into());
        }
        if self.slots.is_empty()
            || self.slots.windows(2).any(|w| w[0] >= w[1])
            || self
                .slots
                .last()
                .is_some_and(|&i| i >= full.propagators.len())
        {
            return fail("slots are not increasing full-family indices".into());
        }
        let physical = self
            .slots
            .iter()
            .filter(|&&i| i < full.physical_propagators)
            .count();
        if self.family.physical_propagators != physical {
            return fail("physical propagator count".into());
        }
        if self.shift.len() != shape.loops
            || self.shift.iter().any(|row| row.len() != shape.externals)
            || self.external_basis.len() != r
            || self
                .external_basis
                .iter()
                .any(|row| row.len() != shape.externals)
        {
            return fail("shift or external basis dimensions".into());
        }
        for a in 0..r {
            for b in 0..r {
                let expected = bilinear(
                    &self.external_basis[a],
                    &full.external_gram,
                    &self.external_basis[b],
                );
                if !zero(&(&self.family.external_gram[a][b] - &expected)) {
                    return fail(format!("Gram entry ({a}, {b})"));
                }
            }
        }
        for (k, &slot) in self.slots.iter().enumerate() {
            let original = shape.split(&full.propagators[slot])?;
            let mapped = compact.split(&self.family.propagators[k])?;
            if original
                .quadratic
                .iter()
                .zip(&mapped.quadratic)
                .any(|(a, b)| !zero(&(a - b)))
            {
                return fail(format!(
                    "loop momenta of compact propagator {k} (slot {slot})"
                ));
            }
            // Back to the original momenta: D = X R - 2 C T.
            let shifted = shape.shifted(&original, &self.shift);
            for i in 0..shape.loops {
                for j in 0..shape.externals {
                    let mut value = Atom::new();
                    for m in 0..r {
                        value += &mapped.linear[i][m] * &self.external_basis[m][j];
                    }
                    if !zero(&(value - &shifted.linear[i][j])) {
                        return fail(format!(
                            "external momenta of compact propagator {k} (slot {slot})"
                        ));
                    }
                }
            }
            let constant = full.propagators[slot].constant.clone()
                + shift_constant(
                    &full.propagators[slot],
                    &shape,
                    &self.shift,
                    &full.external_gram,
                );
            if !zero(&(&self.family.propagators[k].constant - &constant)) {
                return fail(format!("constant of compact propagator {k} (slot {slot})"));
            }
        }
        let rows = self
            .family
            .propagators
            .iter()
            .map(|p| p.scalar_products.clone())
            .collect::<Vec<_>>();
        if self.family.propagators.len() != compact.products()
            || rref(rows).1.len() != compact.products()
        {
            return fail("compact family is not complete".into());
        }
        Ok(())
    }
}

/// Compact the sector of `targets`, evaluate there and return the results in
/// target order. Families that do not become smaller are evaluated as given.
///
/// Explicit `MassMode::Propagators` slots refer to the full family and are
/// mapped to the compact family; a dropped slot is an error.
#[cfg(feature = "automatic")]
pub fn solve_integrals_compacted(
    family: &IntegralFamily,
    targets: &[Integral],
    point: &crate::KinematicPoint,
    last: i32,
    options: &crate::FlowOptions,
    backend: &dyn crate::reduction::ReductionBackend,
    context: &crate::RunContext,
) -> Result<Vec<crate::LaurentExpansion>> {
    let compaction = SectorCompaction::new(family, targets)?;
    if !compaction.is_smaller() {
        return crate::solve_integrals(family, targets, point, last, options, backend, context);
    }
    let compact_targets = targets
        .iter()
        .map(|t| compaction.to_compact(t))
        .collect::<Result<Vec<_>>>()?;
    let mut options = options.clone();
    if let crate::MassMode::Propagators(slots) = &options.mass_mode {
        let mapped = slots
            .iter()
            .map(|slot| {
                compaction
                    .slots
                    .iter()
                    .position(|s| s == slot)
                    .ok_or_else(|| {
                        Error::InvalidInput(format!(
                            "deformed propagator {slot} is not part of the compacted sector"
                        ))
                    })
            })
            .collect::<Result<Vec<_>>>()?;
        options.mass_mode = crate::MassMode::Propagators(mapped);
    }
    crate::solve_integrals(
        &compaction.family,
        &compact_targets,
        point,
        last,
        &options,
        backend,
        context,
    )
}

fn zero(a: &Atom) -> bool {
    a.expand().together().cancel().is_zero()
}

fn rational(a: &Atom) -> bool {
    a.is_zero() || matches!(a.as_view(), AtomView::Num(_))
}

/// `u^T G v`.
fn bilinear(u: &[Atom], gram: &[Vec<Atom>], v: &[Atom]) -> Atom {
    let mut out = Atom::new();
    for (i, a) in u.iter().enumerate() {
        if a.is_zero() {
            continue;
        }
        for (j, b) in v.iter().enumerate() {
            if !b.is_zero() {
                out += a * b * &gram[i][j];
            }
        }
    }
    out.expand().together().cancel()
}

/// Change of the constant under `l = l' + T p`: `sum (T^T C T + T^T D) . G`.
fn shift_constant(p: &Propagator, shape: &Shape, shift: &[Vec<Atom>], gram: &[Vec<Atom>]) -> Atom {
    let q = shape
        .split(p)
        .expect("propagator dimensions were checked before shifting");
    let mut out = Atom::new();
    for j in 0..shape.externals {
        for l in 0..shape.externals {
            let mut m = Atom::new();
            for a in 0..shape.loops {
                if shift[a][j].is_zero() {
                    continue;
                }
                for b in 0..shape.loops {
                    m += &shift[a][j] * &q.quadratic[a * shape.loops + b] * &shift[b][l];
                }
                m += &shift[a][j] * &q.linear[a][l];
            }
            if !m.is_zero() {
                out += m * &gram[j][l];
            }
        }
    }
    out.expand().together().cancel()
}

#[derive(Clone, Copy)]
struct Shape {
    loops: usize,
    externals: usize,
}

/// A propagator's loop-loop matrix `C` (row-major, symmetric) and loop-external
/// matrix `D`: `l^T C l + sum_ij D_ij l_i.p_j + constant`.
struct Quadric {
    quadratic: Vec<Atom>,
    linear: Vec<Vec<Atom>>,
}

impl Shape {
    fn of(family: &IntegralFamily) -> Result<Self> {
        let shape = Self {
            loops: family.loops.len(),
            externals: family.external.len(),
        };
        if family.external_gram.len() != shape.externals
            || family
                .external_gram
                .iter()
                .any(|r| r.len() != shape.externals)
        {
            return Err(Error::InvalidInput("external Gram dimensions".into()));
        }
        if family.propagators.len() != shape.products()
            || family.physical_propagators > family.propagators.len()
        {
            return Err(Error::InvalidInput(
                "sector compaction needs a complete family".into(),
            ));
        }
        for p in &family.propagators {
            if p.scalar_products.len() != shape.products() {
                return Err(Error::InvalidInput("scalar-product dimensions".into()));
            }
            if !p.scalar_products.iter().all(rational) {
                return Err(Error::Unsupported(
                    "sector compaction needs rational scalar-product coefficients".into(),
                ));
            }
        }
        Ok(shape)
    }
    fn products(&self) -> usize {
        self.loops * (self.loops + 1) / 2 + self.loops * self.externals
    }
    fn split(&self, p: &Propagator) -> Result<Quadric> {
        if p.scalar_products.len() != self.products() {
            return Err(Error::InvalidInput("scalar-product dimensions".into()));
        }
        let l = self.loops;
        let mut quadratic = vec![Atom::new(); l * l];
        let mut k = 0;
        for i in 0..l {
            for j in i..l {
                let c = &p.scalar_products[k];
                if i == j {
                    quadratic[i * l + i] = c.clone();
                } else {
                    let half = (Atom::num((1, 2)) * c).expand();
                    quadratic[i * l + j] = half.clone();
                    quadratic[j * l + i] = half;
                }
                k += 1;
            }
        }
        let linear = (0..l)
            .map(|i| {
                p.scalar_products[k + i * self.externals..k + (i + 1) * self.externals].to_vec()
            })
            .collect();
        Ok(Quadric { quadratic, linear })
    }
    /// `D + 2 C T`.
    fn shifted(&self, q: &Quadric, shift: &[Vec<Atom>]) -> Quadric {
        let l = self.loops;
        let linear = (0..l)
            .map(|i| {
                (0..self.externals)
                    .map(|j| {
                        let mut v = q.linear[i][j].clone();
                        for m in 0..l {
                            v += Atom::num(2) * &q.quadratic[i * l + m] * &shift[m][j];
                        }
                        v.expand()
                    })
                    .collect()
            })
            .collect();
        Quadric {
            quadratic: q.quadratic.clone(),
            linear,
        }
    }
    fn join(&self, quadratic: &[Atom], linear: &[Vec<Atom>], constant: Atom) -> Propagator {
        let l = self.loops;
        let mut scalar_products = Vec::with_capacity(self.products());
        for i in 0..l {
            for j in i..l {
                let c = &quadratic[i * l + j];
                scalar_products.push(if i == j {
                    c.clone()
                } else {
                    (Atom::num(2) * c).expand()
                });
            }
        }
        for row in linear.iter().take(l) {
            scalar_products.extend(row.iter().cloned());
        }
        Propagator {
            constant: constant.expand().together().cancel(),
            scalar_products,
        }
    }
}

/// Number of independent external directions in `D + 2 C T` over all used
/// propagators.
fn external_rank(shape: &Shape, used: &[Quadric], shift: &[Vec<Atom>]) -> usize {
    let rows = used
        .iter()
        .flat_map(|q| shape.shifted(q, shift).linear)
        .collect::<Vec<_>>();
    rref(rows).1.len()
}

/// Shift that removes the external momenta from `loops` anchor propagators,
/// if it exists and is unique: `D_k + 2 C_k T = 0` for every anchor `k`.
fn anchor_shift(shape: &Shape, anchors: &[&Quadric]) -> Option<Vec<Vec<Atom>>> {
    let l = shape.loops;
    // Equations (k, i) for T[., j]: sum_m 2 C_k[i][m] T[m][j] = -D_k[i][j].
    let mut shift = vec![vec![Atom::new(); shape.externals]; l];
    for j in 0..shape.externals {
        let rows = anchors
            .iter()
            .flat_map(|q| {
                (0..l).map(move |i| {
                    let mut row = (0..l)
                        .map(|m| (Atom::num(2) * &q.quadratic[i * l + m]).expand())
                        .collect::<Vec<_>>();
                    row.push(-q.linear[i][j].clone());
                    row
                })
            })
            .collect::<Vec<_>>();
        let (reduced, pivots) = rref(rows);
        // Unique and consistent: pivots exactly in the first `l` columns.
        if pivots.len() != l || pivots.iter().enumerate().any(|(i, &p)| p != i) {
            return None;
        }
        for (m, row) in reduced.iter().take(l).enumerate() {
            shift[m][j] = row[l].clone();
        }
    }
    Some(shift)
}

/// The shift with the fewest remaining external directions: no shift, or one
/// that removes the external momenta from some `loops` used propagators.
/// The first minimum in a fixed order is kept, so the choice is deterministic.
fn choose_shift(shape: &Shape, used: &[Quadric]) -> Result<Vec<Vec<Atom>>> {
    let mut best = vec![vec![Atom::new(); shape.externals]; shape.loops];
    let mut best_rank = external_rank(shape, used, &best);
    if best_rank == 0 || shape.externals == 0 {
        return Ok(best);
    }
    let mut subset = (0..shape.loops).collect::<Vec<_>>();
    let mut tried = 0;
    while shape.loops <= used.len() && tried < MAX_ANCHOR_SUBSETS {
        tried += 1;
        let anchors = subset.iter().map(|&k| &used[k]).collect::<Vec<_>>();
        if let Some(shift) = anchor_shift(shape, &anchors) {
            let rank = external_rank(shape, used, &shift);
            if rank < best_rank {
                best = shift;
                best_rank = rank;
                if rank == 0 {
                    break;
                }
            }
        }
        // Next combination in lexicographic order.
        let n = used.len();
        let Some(i) = (0..shape.loops)
            .rev()
            .find(|&i| subset[i] < n - shape.loops + i)
        else {
            break;
        };
        subset[i] += 1;
        for j in i + 1..shape.loops {
            subset[j] = subset[j - 1] + 1;
        }
    }
    Ok(best)
}

/// Complete `propagators` with massless numerators `(a.l + q_k)^2` and
/// `(a.l)^2`, `a` in `e_i`, `e_i + e_j`, `e_i - e_j`, kept when they raise
/// the rank of the scalar-product matrix.
fn complete(shape: &Shape, gram: &[Vec<Atom>], propagators: &mut Vec<Propagator>) -> Result<()> {
    let l = shape.loops;
    let r = shape.externals;
    let mut directions = Vec::new();
    for i in 0..l {
        let mut a = vec![0i64; l];
        a[i] = 1;
        directions.push(a);
    }
    for i in 0..l {
        for j in i + 1..l {
            for sign in [1, -1] {
                let mut a = vec![0i64; l];
                a[i] = 1;
                a[j] = sign;
                directions.push(a);
            }
        }
    }
    let rows = |p: &[Propagator]| {
        p.iter()
            .map(|p| p.scalar_products.clone())
            .collect::<Vec<_>>()
    };
    let mut rank = rref(rows(propagators)).1.len();
    if rank != propagators.len() {
        return Err(Error::InvalidInput(
            "used propagators are linearly dependent".into(),
        ));
    }
    for external in std::iter::once(None).chain((0..r).map(Some)) {
        for a in &directions {
            if propagators.len() == shape.products() {
                return Ok(());
            }
            let quadratic = (0..l * l)
                .map(|k| Atom::num(a[k / l] * a[k % l]))
                .collect::<Vec<_>>();
            let linear = (0..l)
                .map(|i| {
                    (0..r)
                        .map(|m| Atom::num(if Some(m) == external { 2 * a[i] } else { 0 }))
                        .collect()
                })
                .collect::<Vec<Vec<Atom>>>();
            let constant = external.map_or_else(Atom::new, |m| gram[m][m].clone());
            let candidate = shape.join(&quadratic, &linear, constant);
            propagators.push(candidate);
            let raised = rref(rows(propagators)).1.len();
            if raised > rank {
                rank = raised;
            } else {
                propagators.pop();
            }
        }
    }
    if propagators.len() == shape.products() {
        Ok(())
    } else {
        Err(Error::Unsupported(
            "no complete set of irreducible numerators found for the compact family".into(),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two-loop planar double box with seven lines and two numerators,
    /// three external momenta `p1, p2, p4` with symbolic `s, t`.
    fn double_box() -> IntegralFamily {
        let s = Atom::var(symbol!("sector_s"));
        let t = Atom::var(symbol!("sector_t"));
        let half = |a: &Atom| (Atom::num((1, 2)) * a).expand();
        // p1^2 = p2^2 = p4^2 = 0, p1.p2 = s/2, p1.p4 = t/2, p2.p4 = -(s+t)/2.
        let gram = vec![
            vec![Atom::new(), half(&s), half(&t)],
            vec![half(&s), Atom::new(), -half(&(&s + &t))],
            vec![half(&t), -half(&(&s + &t)), Atom::new()],
        ];
        let lines: [([i64; 2], [i64; 3], i64); 9] = [
            ([1, 0], [0, 0, 0], 0),
            ([1, 0], [1, 0, 0], 0),
            ([1, 0], [1, 1, 0], 0),
            ([0, 1], [1, 1, 0], 0),
            ([0, 1], [0, 0, -1], 1),
            ([0, 1], [0, 0, 0], 0),
            ([1, -1], [0, 0, 0], 0),
            ([1, 0], [0, 0, -1], 0),
            ([0, 1], [1, 0, 0], 0),
        ];
        IntegralFamily {
            name: "sector_double_box".into(),
            loops: vec!["k".into(), "l".into()],
            external: vec!["p1".into(), "p2".into(), "p4".into()],
            propagators: lines
                .iter()
                .map(|(a, b, m)| Propagator::quadratic(a, b, Atom::num(*m), &gram).unwrap())
                .collect(),
            external_gram: gram,
            physical_propagators: 7,
            epsilon: symbol!("sector_eps"),
            dimension: 4,
        }
    }

    #[test]
    fn sunrise_sector_of_a_double_box_needs_one_external_momentum() {
        let family = double_box();
        // Lines 2 (k+p1+p2), 5 (l) and 6 (k-l): a sunrise in s = (p1+p2)^2.
        let target = Integral(vec![0, 0, 1, 0, 0, 1, 1, 0, 0]);
        let c = SectorCompaction::new(&family, std::slice::from_ref(&target)).unwrap();
        assert_eq!(c.slots, vec![2, 5, 6]);
        assert_eq!(c.family.external.len(), 1);
        assert_eq!(c.family.propagators.len(), 5);
        assert_eq!(c.family.physical_propagators, 3);
        assert!(c.is_smaller());
        // Only k + p1 + p2 carries an external momentum, so no shift is
        // needed: q = p1 + p2 with q^2 = s.
        assert!(c.shift.iter().flatten().all(Atom::is_zero));
        assert_eq!(
            c.external_basis,
            vec![vec![Atom::num(1), Atom::num(1), Atom::new()]]
        );
        let s = Atom::var(symbol!("sector_s"));
        assert!(zero(&(&c.family.external_gram[0][0] - &s)));
        // (k + q)^2 has the constant q^2 = s; l^2 and (k - l)^2 have none.
        assert!(zero(&(&c.family.propagators[0].constant - &s)));
        assert!(zero(&c.family.propagators[1].constant));
        assert!(zero(&c.family.propagators[2].constant));
        let compact = c.to_compact(&target).unwrap();
        assert_eq!(compact, Integral(vec![1, 1, 1, 0, 0]));
        assert_eq!(c.to_full(&compact).unwrap(), target);
        c.verify(&family).unwrap();
    }

    #[test]
    fn active_propagators_and_numerators_are_kept_in_order() {
        let family = double_box();
        // Four lines 0, 1, 3, 4 and a numerator on slot 8 (l+p1).
        let targets = [
            Integral(vec![1, 1, 0, 1, 1, 0, 0, 0, 0]),
            Integral(vec![1, 1, 0, 1, 1, 0, 0, 0, -2]),
            Integral(vec![2, 1, 0, 1, -1, 0, 0, 0, -1]),
        ];
        let c = SectorCompaction::new(&family, &targets).unwrap();
        assert_eq!(c.slots, vec![0, 1, 3, 4, 8]);
        assert_eq!(c.family.physical_propagators, 4);
        let products = c.family.loops.len() * (c.family.loops.len() + 1) / 2
            + c.family.loops.len() * c.family.external.len();
        assert_eq!(c.family.propagators.len(), products);
        assert!(c.family.external.len() <= 3);
        for t in &targets {
            let compact = c.to_compact(t).unwrap();
            // The negative numerator power survives in its compact slot.
            assert_eq!(compact.0[4], t.0[8]);
            assert!(compact.0[5..].iter().all(|&v| v == 0));
            c.family.validate_integral(&compact).unwrap();
            assert_eq!(&c.to_full(&compact).unwrap(), t);
        }
    }

    #[test]
    fn every_used_propagator_is_unchanged_as_a_function_of_the_momenta() {
        // Exhaustive round trip on every two- and three-line subsector.
        let family = double_box();
        let n = family.physical_propagators;
        for mask in 1u32..(1 << n) {
            if !(2..=3).contains(&mask.count_ones()) {
                continue;
            }
            let target = Integral(
                (0..family.propagators.len())
                    .map(|i| i16::from(i < n && mask & (1 << i) != 0))
                    .collect(),
            );
            let c = SectorCompaction::new(&family, std::slice::from_ref(&target)).unwrap();
            c.verify(&family).unwrap();
            let compact = c.to_compact(&target).unwrap();
            assert_eq!(c.to_full(&compact).unwrap(), target, "mask {mask:b}");
        }
    }

    #[test]
    fn corrupted_compactions_are_rejected() {
        let family = double_box();
        let targets = [Integral(vec![1, 1, 0, 1, 1, 0, 0, 0, -1])];
        let c = SectorCompaction::new(&family, &targets).unwrap();
        let rejected = |c: &SectorCompaction| c.verify(&family).is_err();
        // A slot that points at another full-family propagator.
        let mut bad = c.clone();
        bad.slots[1] = 2;
        assert!(rejected(&bad));
        // A changed mass, a changed loop routing and a changed external routing.
        let mut bad = c.clone();
        bad.family.propagators[3].constant = &bad.family.propagators[3].constant + Atom::num(1);
        assert!(rejected(&bad));
        let mut bad = c.clone();
        bad.family.propagators[0].scalar_products[1] = Atom::num(2);
        assert!(rejected(&bad));
        let mut bad = c.clone();
        let last = bad.family.propagators[2].scalar_products.len() - 1;
        bad.family.propagators[2].scalar_products[last] =
            &bad.family.propagators[2].scalar_products[last] + Atom::num(1);
        assert!(rejected(&bad));
        // A wrong Gram entry, if the compact family has external momenta.
        if !c.family.external.is_empty() {
            let mut bad = c.clone();
            bad.family.external_gram[0][0] = &bad.family.external_gram[0][0] + Atom::num(1);
            assert!(rejected(&bad));
        }
        // A numerator that makes the family incomplete.
        let mut bad = c.clone();
        let duplicate = bad.family.propagators[0].clone();
        *bad.family.propagators.last_mut().unwrap() = duplicate;
        assert!(rejected(&bad));
        // The unmodified compaction passes.
        c.verify(&family).unwrap();
    }

    #[test]
    fn indices_outside_the_sector_are_refused() {
        let family = double_box();
        let c =
            SectorCompaction::new(&family, &[Integral(vec![1, 1, 0, 1, 1, 0, 0, 0, 0])]).unwrap();
        // A power on a dropped full-family propagator.
        assert!(
            c.to_compact(&Integral(vec![1, 1, 1, 1, 1, 0, 0, 0, 0]))
                .is_err()
        );
        // A power on a new numerator of the compact family.
        let mut compact = c
            .to_compact(&Integral(vec![1, 1, 0, 1, 1, 0, 0, 0, 0]))
            .unwrap();
        *compact.0.last_mut().unwrap() = -1;
        assert!(c.to_full(&compact).is_err());
        // Wrong lengths, and no target or an all-zero target.
        assert!(c.to_compact(&Integral(vec![1, 1])).is_err());
        assert!(c.to_full(&Integral(vec![1, 1])).is_err());
        assert!(SectorCompaction::new(&family, &[]).is_err());
        assert!(SectorCompaction::new(&family, &[Integral(vec![0; 9])]).is_err());
        // A positive power on an irreducible numerator slot.
        assert!(
            SectorCompaction::new(&family, &[Integral(vec![1, 0, 0, 0, 0, 0, 0, 0, 1])]).is_err()
        );
    }

    #[test]
    fn top_sector_and_incomplete_families_are_left_alone() {
        let family = double_box();
        let top = Integral(vec![1, 1, 1, 1, 1, 1, 1, 0, 0]);
        let c = SectorCompaction::new(&family, std::slice::from_ref(&top)).unwrap();
        // Seven lines of three momenta need all nine slots: nothing to gain.
        assert!(!c.is_smaller());
        let mut incomplete = family.clone();
        incomplete.propagators.pop();
        assert!(SectorCompaction::new(&incomplete, &[Integral(vec![1; 8])]).is_err());
    }
}
