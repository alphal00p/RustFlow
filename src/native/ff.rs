//! Finite-field setup of native reductions (`RustRedBackend::ff_setup`).
//!
//! The numerical pivot-trace discovery of RustRed is cheap; replaying the
//! discovered traces exactly over Q(eps, eta), and composing the resulting
//! rules exactly in [`super::Expander`], is not. In this mode neither exact
//! step runs:
//!
//! * every union trace is kept unreplayed ([`FfTrace`]); it is replayed with
//!   Symbolica's native sparse GPLU over Z/p, for word-size primes p, at
//!   sampled values of the (at most two) coefficient variables;
//! * the substitution DAG is composed over Z/p from those replays and from
//!   the exact rules of other sources (direct hits, bubbles);
//! * search frontiers are the nonzero leaves of one such evaluation;
//! * only the coefficients of the requested roots are reconstructed: in the
//!   inner variable at sampled values of the outer variable, then each
//!   normalized coefficient in the outer variable (polynomial Cauchy
//!   interpolation with the maximal-quotient criterion), Chinese remaindering
//!   and rational reconstruction across primes. A candidate is accepted only
//!   when it is stable under one more prime and reproduces fresh replays at a
//!   prime never used for reconstruction.
//!
//! The reconstructed reduction has the same form as an exact one, so plan
//! caches, nonzero conditions and differential systems are unchanged. The
//! acceptance is a modular certificate (as for any finite-field
//! reconstruction), not a characteristic-zero proof.

use super::Expander;
use crate::reduction::{LinearCombination, Reduction};
use crate::{Error, Integral, Progress, Result, RunContext};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use symbolica::domains::finite_field::{FiniteFieldCore, PrimeIteratorU64, ToFiniteField, Zp64};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;
use symbolica::poly::PolyVariable;
use symbolica::poly::polynomial::MultivariatePolynomial;
use symbolica::prelude::*;
use symbolica::tensors::sparse::{LuLMode, SparseRowReducer};

/// Coefficient variables of a finite-field reduction (outer first).
pub(crate) const MAX_VARIABLES: usize = 2;
const RECONSTRUCTION_PRIMES_FROM: u64 = (1 << 62) - (1 << 44);
const VERIFICATION_PRIMES_FROM: u64 = (1 << 62) - (1 << 52);
const PROBE_PRIMES_FROM: u64 = (1 << 61) + (1 << 40);
const MAX_PRIMES: usize = 400;
const MAX_POINTS: usize = 4096;
const VERIFICATION_POINTS: usize = 4;
/// Fresh primes, never used for reconstruction, that must each reproduce a
/// candidate at two or more points.
const VERIFICATION_PRIMES: usize = 2;

fn unsupported(message: impl std::fmt::Display) -> Error {
    Error::Unsupported(format!("{FF_UNSUPPORTED}: {message}"))
}
/// Prefix of the errors after which the exact reduction is used instead.
pub(crate) const FF_UNSUPPORTED: &str = "ff-setup unsupported";

fn failure(message: impl std::fmt::Display) -> Error {
    Error::Reduction(format!("ff-setup: {message}"))
}

// ---------------------------------------------------------------------------
// Z/p arithmetic for p < 2^62.

#[derive(Clone, Copy, Debug)]
struct Fp {
    p: u64,
    /// floor(2^124 / p): Barrett reduction of products below p^2 < 2^124.
    mu: u128,
}
impl Fp {
    fn new(p: u64) -> Self {
        debug_assert!(p > 1 << 60 && p < 1 << 62);
        Self {
            p,
            mu: (1u128 << 124) / p as u128,
        }
    }
    /// x mod p for x < p^2. The quotient estimate is at most a few units
    /// low and never high, so a few conditional subtractions finish.
    fn reduce(self, x: u128) -> u64 {
        let p = self.p as u128;
        let q = ((x >> 62) * self.mu) >> 62;
        let mut r = x - q * p;
        while r >= p {
            r -= p;
        }
        r as u64
    }
    fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }
    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }
    fn neg(self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }
    fn mul(self, a: u64, b: u64) -> u64 {
        self.reduce(a as u128 * b as u128)
    }
    fn pow(self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    fn inv(self, a: u64) -> u64 {
        debug_assert!(a != 0);
        self.pow(a, self.p - 2)
    }
    fn integer(self, a: &Integer) -> u64 {
        let field = Zp64::new(self.p);
        field.from_element(&a.to_finite_field(&field))
    }
    /// n / d mod p, or None when p divides d.
    fn rational(self, q: &Rational) -> Option<u64> {
        let d = self.integer(&q.denominator());
        (d != 0).then(|| self.mul(self.integer(&q.numerator()), self.inv(d)))
    }
}

/// Montgomery arithmetic modulo p < 2^62 (R = 2^64), for the inner loops
/// of the compiled trace replay: one 64 x 64 product and two 64-bit
/// products per multiplication.
#[derive(Clone, Copy, Debug)]
struct Montgomery {
    p: u64,
    /// -p^-1 mod 2^64.
    neg_inv: u64,
    /// R^2 mod p.
    r2: u64,
}
impl Montgomery {
    fn new(p: u64) -> Self {
        let mut inv: u64 = 1;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        let r = ((1u128 << 64) % p as u128) as u64;
        let r2 = ((r as u128 * r as u128) % p as u128) as u64;
        Self {
            p,
            neg_inv: inv.wrapping_neg(),
            r2,
        }
    }
    /// a b R^-1 mod p.
    #[inline(always)]
    fn mul(self, a: u64, b: u64) -> u64 {
        let t = a as u128 * b as u128;
        let m = (t as u64).wrapping_mul(self.neg_inv);
        let u = ((t + m as u128 * self.p as u128) >> 64) as u64;
        if u >= self.p { u - self.p } else { u }
    }
    #[inline(always)]
    fn to(self, a: u64) -> u64 {
        self.mul(a, self.r2)
    }
    #[inline(always)]
    fn from(self, a: u64) -> u64 {
        self.mul(a, 1)
    }
}

/// Deterministic splitmix64 stream.
#[derive(Clone, Debug)]
pub(crate) struct Rng(u64);
impl Rng {
    pub(crate) fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// A nonzero element of Z/p.
    fn element(&mut self, p: u64) -> u64 {
        1 + self.next() % (p - 1)
    }
}

fn primes(from: u64, count: usize) -> Vec<u64> {
    PrimeIteratorU64::new(from).take(count).collect()
}

// ---------------------------------------------------------------------------
// Polynomials over the free coefficient variables.

/// Integer polynomials in at most [`MAX_VARIABLES`] variables, stored flat.
#[derive(Clone, Debug, Default)]
struct PolyStore {
    coefficients: Vec<Integer>,
    exponents: Vec<[u16; MAX_VARIABLES]>,
    ranges: Vec<(usize, usize)>,
    degrees: [u16; MAX_VARIABLES],
    /// Distinct polynomials are stored once.
    lookup: HashMap<Monomials, u32>,
    /// Distinct polynomials used as denominators (inverted per point).
    denominators: Vec<u32>,
    is_denominator: Vec<bool>,
}
type Monomials = Vec<(Integer, [u16; MAX_VARIABLES])>;
impl PolyStore {
    /// Store `poly`, whose variable `i` is the free variable `slots[i]`.
    fn push(
        &mut self,
        poly: &MultivariatePolynomial<IntegerRing, u16>,
        slots: &[Option<usize>],
    ) -> Result<u32> {
        let mut monomials = Monomials::new();
        for monomial in poly {
            let mut exponents = [0u16; MAX_VARIABLES];
            for (variable, &power) in monomial.exponents.iter().enumerate() {
                if power == 0 {
                    continue;
                }
                let slot = slots
                    .get(variable)
                    .copied()
                    .flatten()
                    .ok_or_else(|| unsupported("a coefficient depends on a fixed parameter"))?;
                exponents[slot] = power;
                self.degrees[slot] = self.degrees[slot].max(power);
            }
            monomials.push((monomial.coefficient.clone(), exponents));
        }
        if let Some(&id) = self.lookup.get(&monomials) {
            return Ok(id);
        }
        let start = self.coefficients.len();
        for (coefficient, exponents) in &monomials {
            self.coefficients.push(coefficient.clone());
            self.exponents.push(*exponents);
        }
        self.ranges.push((start, self.coefficients.len()));
        let id = u32::try_from(self.ranges.len() - 1)
            .map_err(|_| unsupported("too many polynomials"))?;
        self.lookup.insert(monomials, id);
        Ok(id)
    }
    /// Store a denominator: [`Reduced::tables`] inverts it at every point.
    fn push_denominator(
        &mut self,
        poly: &MultivariatePolynomial<IntegerRing, u16>,
        slots: &[Option<usize>],
    ) -> Result<u32> {
        let id = self.push(poly, slots)?;
        if self.is_denominator.len() <= id as usize {
            self.is_denominator.resize(id as usize + 1, false);
        }
        if !self.is_denominator[id as usize] {
            self.is_denominator[id as usize] = true;
            self.denominators.push(id);
        }
        Ok(id)
    }
    fn reduce(&self, f: Fp) -> Vec<u64> {
        let field = Zp64::new(f.p);
        self.coefficients
            .iter()
            .map(|c| field.from_element(&c.to_finite_field(&field)))
            .collect()
    }
}

/// The coefficient table of a [`PolyStore`] modulo one prime.
struct Reduced<'a> {
    store: &'a PolyStore,
    table: Vec<u64>,
    f: Fp,
}
/// Powers of one sample point.
struct Powers(Vec<Vec<u64>>);
impl Powers {
    fn new(f: Fp, point: &[u64; MAX_VARIABLES], degrees: &[u16; MAX_VARIABLES]) -> Self {
        Self(
            (0..MAX_VARIABLES)
                .map(|v| {
                    let mut powers = Vec::with_capacity(degrees[v] as usize + 1);
                    let mut x = 1;
                    for _ in 0..=degrees[v] {
                        powers.push(x);
                        x = f.mul(x, point[v]);
                    }
                    powers
                })
                .collect(),
        )
    }
}
impl Reduced<'_> {
    /// Values of all polynomials at one point and inverses of all
    /// denominators (one field inversion: Montgomery's batch trick), or None
    /// when a denominator vanishes.
    fn tables(&self, powers: &Powers) -> Option<(Vec<u64>, Vec<u64>)> {
        let f = self.f;
        let n = self.store.ranges.len();
        let values = (0..n as u32)
            .map(|id| self.eval(id, powers))
            .collect::<Vec<_>>();
        let mut inverses = vec![0u64; n];
        let denominators = &self.store.denominators;
        let mut prefix = Vec::with_capacity(denominators.len());
        let mut product = 1u64;
        for &d in denominators {
            let value = values[d as usize];
            if value == 0 {
                return None;
            }
            prefix.push(product);
            product = f.mul(product, value);
        }
        let mut inverse = f.inv(product);
        for (&d, before) in denominators.iter().zip(prefix).rev() {
            inverses[d as usize] = f.mul(inverse, before);
            inverse = f.mul(inverse, values[d as usize]);
        }
        Some((values, inverses))
    }
    fn eval(&self, id: u32, powers: &Powers) -> u64 {
        let (start, end) = self.store.ranges[id as usize];
        let mut sum = 0;
        for i in start..end {
            let [a, b] = self.store.exponents[i];
            let term = self.f.mul(
                self.table[i],
                self.f.mul(powers.0[0][a as usize], powers.0[1][b as usize]),
            );
            sum = self.f.add(sum, term);
        }
        sum
    }
}

/// Free-variable slot of each variable of a polynomial: `variables` maps a
/// polynomial variable (as an atom) to a RustFlow parameter.
fn slots(
    variables: &[PolyVariable],
    free: &[Atom],
    rename: &BTreeMap<Atom, Atom>,
) -> Vec<Option<usize>> {
    variables
        .iter()
        .map(|variable| {
            let PolyVariable::Symbol(symbol) = variable else {
                return None;
            };
            let atom = Atom::var(*symbol);
            let atom = rename.get(&atom).unwrap_or(&atom);
            free.iter().position(|f| f == atom)
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Deferred union traces.

/// One unreplayed RustRed union trace and the rules it defines.
#[derive(Debug)]
pub(crate) struct FfTrace {
    store: PolyStore,
    index: HashMap<Integral, u32>,
    /// (column, numerator, denominator) of every nonzero source term.
    rows: Vec<Vec<(u32, u32, u32)>>,
    columns: Vec<Integral>,
    /// Pivot column of each rule.
    targets: Vec<u32>,
    /// Generic pivot sequence of the replayed prefix.
    pivots: Vec<Option<u32>>,
    /// Generic right-hand-side columns of each rule.
    supports: Vec<Vec<u32>>,
    /// The generic elimination as a flat program; None when it could not be
    /// compiled (the sparse replay is used then).
    compiled: Option<Compiled>,
}

impl FfTrace {
    /// Convert a RustRed trace. `rename` maps RustRed parameters to RustFlow
    /// atoms; `free` lists the RustFlow coefficient variables.
    pub(crate) fn new<const N: usize>(
        trace: &rustred::solver::NumericTrace<N>,
        free: &[Atom],
        rename: &BTreeMap<Atom, Atom>,
        seed: u64,
    ) -> Result<Self> {
        let integral = |i: &rustred::solver::Integral<N>| -> Result<Integral> {
            if i.powers().iter().any(|p| p.is_symbolic()) {
                return Err(unsupported("symbolic indices in a numerical trace"));
            }
            Ok(Integral(i.powers().iter().map(|p| p.value()).collect()))
        };
        let columns = trace
            .columns
            .iter()
            .map(integral)
            .collect::<Result<Vec<_>>>()?;
        let index = columns
            .iter()
            .enumerate()
            .map(|(i, c)| (c.clone(), i as u32))
            .collect::<HashMap<_, _>>();
        let mut store = PolyStore::default();
        let mut cache: HashMap<*const Vec<PolyVariable>, Vec<Option<usize>>> = HashMap::new();
        let mut rows = Vec::with_capacity(trace.rows.len());
        for row in &trace.rows {
            let mut out = Vec::with_capacity(row.len());
            for term in row.iter() {
                let column = index[&integral(&term.integral)?];
                let coefficient = &term.coefficient;
                if coefficient.numerator.is_zero() {
                    continue;
                }
                let mut push = |poly: &MultivariatePolynomial<IntegerRing, u16>,
                                denominator: bool| {
                    let key = std::sync::Arc::as_ptr(&poly.get_vars());
                    let slots = cache
                        .entry(key)
                        .or_insert_with(|| slots(poly.get_vars_ref(), free, rename))
                        .clone();
                    if denominator {
                        store.push_denominator(poly, &slots)
                    } else {
                        store.push(poly, &slots)
                    }
                };
                let numerator = push(&coefficient.numerator, false)?;
                let denominator = push(&coefficient.denominator, true)?;
                out.push((column, numerator, denominator));
            }
            rows.push(out);
        }
        let targets = trace
            .targets
            .iter()
            .map(|(_, column)| *column as u32)
            .collect::<Vec<_>>();
        let mut trace = Self {
            store,
            index,
            rows,
            columns,
            targets,
            pivots: Vec::new(),
            supports: Vec::new(),
            compiled: None,
        };
        trace.generic(seed)?;
        trace.compiled = Compiled::new(&trace, seed).ok();
        Ok(trace)
    }

    /// The generic pivot sequence and supports: majority over three points.
    fn generic(&mut self, seed: u64) -> Result<()> {
        let p = primes(PROBE_PRIMES_FROM, 1)[0];
        let f = Fp::new(p);
        let table = self.store.reduce(f);
        let reduced = Reduced {
            store: &self.store,
            table,
            f,
        };
        let mut rng = Rng::new(seed);
        let mut branches: Vec<(Vec<Option<u32>>, Vec<BTreeSet<u32>>, usize)> = Vec::new();
        for _ in 0..3 {
            let point = [rng.element(p), rng.element(p)];
            let Some((rows, pivots)) = self.replay(&reduced, &point, None) else {
                continue;
            };
            let supports = rows
                .iter()
                .zip(&self.targets)
                .map(|(row, target)| {
                    row.iter()
                        .filter(|(c, v)| *v != 0 && c != target)
                        .map(|(c, _)| *c)
                        .collect::<BTreeSet<_>>()
                })
                .collect::<Vec<_>>();
            if let Some(branch) = branches.iter_mut().find(|b| b.0 == pivots) {
                for (union, support) in branch.1.iter_mut().zip(supports) {
                    union.extend(support);
                }
                branch.2 += 1;
            } else {
                branches.push((pivots, supports, 1));
            }
        }
        let (pivots, supports, _) = branches
            .into_iter()
            .max_by_key(|b| b.2)
            .ok_or_else(|| failure("no generic replay point of a union trace"))?;
        self.pivots = pivots;
        self.supports = supports
            .into_iter()
            .map(|s| s.into_iter().collect())
            .collect();
        Ok(())
    }

    /// Replay through the last rule pivot. Returns each rule's normalized U
    /// row and the pivot sequence, or None at a pole, a non-generic pivot
    /// sequence (when `generic` is given) or a missing pivot.
    #[allow(clippy::type_complexity)]
    fn replay(
        &self,
        reduced: &Reduced<'_>,
        point: &[u64; MAX_VARIABLES],
        generic: Option<&[Option<u32>]>,
    ) -> Option<(Vec<Vec<(u32, u64)>>, Vec<Option<u32>>)> {
        let f = reduced.f;
        let field = Zp64::new(f.p);
        let powers = Powers::new(f, point, &self.store.degrees);
        let (polynomials, inverses) = reduced.tables(&powers)?;
        let columns = u32::try_from(self.columns.len() + 1).ok()?;
        let mut reducer = SparseRowReducer::new(columns, field.clone(), LuLMode::None);
        let mut wanted = HashMap::with_capacity(self.targets.len());
        for (k, t) in self.targets.iter().enumerate() {
            wanted.insert(*t, k);
        }
        let mut found = vec![None; self.targets.len()];
        let mut remaining = self.targets.len();
        let mut pivots = Vec::new();
        let mut values = Vec::new();
        let mut ids = Vec::new();
        for (ordinal, row) in self.rows.iter().enumerate() {
            if remaining == 0 {
                break;
            }
            values.clear();
            ids.clear();
            for &(column, numerator, denominator) in row {
                let value = f.mul(
                    polynomials[numerator as usize],
                    inverses[denominator as usize],
                );
                if value != 0 {
                    ids.push(column);
                    values.push(field.to_element(value));
                }
            }
            let pivot = reducer.add_row(&values, &ids);
            if let Some(generic) = generic
                && generic.get(ordinal) != Some(&pivot)
            {
                return None;
            }
            pivots.push(pivot);
            if let Some(k) = pivot.and_then(|c| wanted.get(&c).copied())
                && found[k].is_none()
            {
                let u = reducer.u();
                let start = u.row_ptrs()[u.nrows() as usize - 1];
                let end = u.row_ptrs()[u.nrows() as usize];
                found[k] = Some(
                    u.col_idcs()[start..end]
                        .iter()
                        .zip(&u.values()[start..end])
                        .map(|(&c, v)| (c, field.from_element(v)))
                        .collect::<Vec<_>>(),
                );
                remaining -= 1;
            }
        }
        if remaining != 0 {
            return None;
        }
        Some((found.into_iter().map(Option::unwrap).collect(), pivots))
    }

    /// Rule `k`: its target and right-hand-side integrals.
    pub(crate) fn rule(&self, k: usize) -> (Integral, Vec<Integral>) {
        (
            self.columns[self.targets[k] as usize].clone(),
            self.supports[k]
                .iter()
                .map(|c| self.columns[*c as usize].clone())
                .collect(),
        )
    }
    pub(crate) fn rules(&self) -> usize {
        self.targets.len()
    }

    /// Each rule's U row on its generic support (aligned with `supports`),
    /// from the compiled program when there is one, or None at an unusable
    /// point.
    fn evaluate_rules(
        &self,
        reduced: &Reduced<'_>,
        point: &[u64; MAX_VARIABLES],
    ) -> Option<Vec<Vec<u64>>> {
        match &self.compiled {
            Some(compiled) => {
                let powers = Powers::new(reduced.f, point, &self.store.degrees);
                let (polynomials, inverses) = reduced.tables(&powers)?;
                compiled.run(self, reduced.f, &polynomials, &inverses)
            }
            None => self.sparse_rules(reduced, point),
        }
    }

    /// [`Self::evaluate_rules`] by the sparse replay.
    fn sparse_rules(
        &self,
        reduced: &Reduced<'_>,
        point: &[u64; MAX_VARIABLES],
    ) -> Option<Vec<Vec<u64>>> {
        let (rows, _) = self.replay(reduced, point, Some(self.pivots.as_slice()))?;
        Some(
            rows.into_iter()
                .zip(&self.supports)
                .map(|(row, support)| {
                    let row = row.into_iter().collect::<HashMap<_, _>>();
                    support
                        .iter()
                        .map(|c| row.get(c).copied().unwrap_or(0))
                        .collect()
                })
                .collect(),
        )
    }
}

// ---------------------------------------------------------------------------
// The finite-field reduction state of one native solve.

/// Where the coefficients of a rule come from.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Deferred {
    trace: usize,
    rule: usize,
}

pub(crate) struct FfReduction {
    /// Free coefficient variables (RustFlow atoms), outer first.
    free: Vec<Atom>,
    traces: Vec<FfTrace>,
    deferred: HashMap<Integral, Deferred>,
    seed: u64,
    /// Placeholder coefficient tag of the next deferred rule.
    tag: i64,
}

/// A substitution plan in index form.
struct Plan {
    /// Retained non-terminal nodes in dependency order (children first) and
    /// their retained terms: (child slot, coefficient).
    nodes: Vec<(usize, Vec<(usize, Coefficient)>)>,
    /// Number of slots: terminals first, then nodes.
    slots: usize,
    terminals: Vec<Integral>,
    roots: Vec<(Integral, usize)>,
    exact: PolyStore,
    traces: Vec<usize>,
}
#[derive(Clone, Copy, Debug)]
enum Coefficient {
    Exact(u32, u32),
    Deferred {
        trace: usize,
        rule: usize,
        /// Index of the column in the rule's generic support.
        position: u32,
    },
}

impl FfReduction {
    pub(crate) fn new(free: Vec<Atom>, seed: u64) -> Result<Self> {
        if free.len() > MAX_VARIABLES {
            return Err(unsupported(format!(
                "{} coefficient variables (at most {MAX_VARIABLES})",
                free.len()
            )));
        }
        Ok(Self {
            free,
            traces: Vec::new(),
            deferred: HashMap::new(),
            seed,
            tag: 0,
        })
    }
    pub(crate) fn free(&self) -> &[Atom] {
        &self.free
    }
    pub(crate) fn seed(&self, salt: u64) -> u64 {
        self.seed ^ salt.wrapping_mul(0xD1B5_4A32_D192_ED03)
    }

    /// Register a trace; returns its rules with placeholder coefficients.
    /// Placeholders are distinct per rule so a replaced rule is detected.
    pub(crate) fn push(&mut self, trace: FfTrace) -> Vec<(Integral, LinearCombination, Deferred)> {
        #[cfg(test)]
        tests::record_compiled_parity(&trace, self.seed(self.traces.len() as u64));
        let id = self.traces.len();
        let mut rules = Vec::with_capacity(trace.rules());
        for k in 0..trace.rules() {
            let (target, rhs) = trace.rule(k);
            self.tag += 1;
            let tag = Atom::num(self.tag);
            rules.push((
                target,
                rhs.into_iter().map(|i| (i, tag.clone())).collect(),
                Deferred { trace: id, rule: k },
            ));
        }
        self.traces.push(trace);
        rules
    }
    /// Record the source of a rule just inserted into the reduction.
    pub(crate) fn record(&mut self, integral: &Integral, source: Option<Deferred>) {
        match source {
            Some(source) => {
                self.deferred.insert(integral.clone(), source);
            }
            None => {
                self.deferred.remove(integral);
            }
        }
    }

    fn plan(
        &self,
        reduction: &Reduction,
        roots: &[Integral],
        minimum_lines: usize,
        context: &RunContext,
    ) -> Result<Plan> {
        let (order, retained) = Expander::new(reduction, context)?.plan(roots, minimum_lines)?;
        let mut terminals = Vec::new();
        let mut slot = HashMap::new();
        for node in order.iter().filter(|n| retained.contains(*n)) {
            if !reduction.rules.contains_key(node) {
                slot.insert(node.clone(), terminals.len());
                terminals.push(node.clone());
            }
        }
        let mut exact = PolyStore::default();
        let mut converted = HashMap::<Atom, (u32, u32)>::new();
        let mut nodes = Vec::new();
        let mut traces = BTreeSet::new();
        let mut next = terminals.len();
        for node in order.iter().filter(|n| retained.contains(*n)) {
            let Some(terms) = reduction.rules.get(node) else {
                continue;
            };
            let source = self.deferred.get(node).copied();
            let trace = source.map(|s| &self.traces[s.trace]);
            let mut edges = Vec::new();
            for (child, coefficient) in terms {
                let Some(&child_slot) = slot.get(child) else {
                    continue;
                };
                let coefficient = if let (Some(source), Some(trace)) = (source, trace) {
                    traces.insert(source.trace);
                    let column = *trace
                        .index
                        .get(child)
                        .ok_or_else(|| failure("deferred rule term outside its trace"))?;
                    let position = trace.supports[source.rule]
                        .binary_search(&column)
                        .map_err(|_| failure("deferred rule term outside its support"))?;
                    Coefficient::Deferred {
                        trace: source.trace,
                        rule: source.rule,
                        position: position as u32,
                    }
                } else {
                    let (n, d) = if let Some(c) = converted.get(coefficient) {
                        *c
                    } else {
                        let rational: RationalPolynomial<IntegerRing, u16> = coefficient
                            .try_to_rational_polynomial(&Q, &Z, None)
                            .map_err(|e| unsupported(format!("rule coefficient: {e}")))?;
                        let s = slots(
                            rational.numerator.get_vars_ref(),
                            &self.free,
                            &BTreeMap::new(),
                        );
                        let pair = (
                            exact.push(&rational.numerator, &s)?,
                            exact.push_denominator(&rational.denominator, &s)?,
                        );
                        converted.insert(coefficient.clone(), pair);
                        pair
                    };
                    Coefficient::Exact(n, d)
                };
                edges.push((child_slot, coefficient));
            }
            slot.insert(node.clone(), next);
            nodes.push((next, edges));
            next += 1;
        }
        let roots = roots
            .iter()
            .filter_map(|r| slot.get(r).map(|s| (r.clone(), *s)))
            .collect();
        Ok(Plan {
            nodes,
            slots: next,
            terminals,
            roots,
            exact,
            traces: traces.into_iter().collect(),
        })
    }
}

/// A [`Plan`] prepared for one prime.
struct PrimePlan<'a> {
    plan: &'a Plan,
    owner: &'a FfReduction,
    f: Fp,
    exact: Reduced<'a>,
    traces: Vec<(usize, Reduced<'a>)>,
}
impl<'a> PrimePlan<'a> {
    fn new(owner: &'a FfReduction, plan: &'a Plan, p: u64) -> Self {
        let f = Fp::new(p);
        Self {
            plan,
            owner,
            f,
            exact: Reduced {
                store: &plan.exact,
                table: plan.exact.reduce(f),
                f,
            },
            traces: plan
                .traces
                .iter()
                .map(|&t| {
                    let store = &owner.traces[t].store;
                    (
                        t,
                        Reduced {
                            store,
                            table: store.reduce(f),
                            f,
                        },
                    )
                })
                .collect(),
        }
    }
    /// Root expansions over the terminals (dense, one row per root), or None
    /// at an unusable point.
    fn evaluate(&self, point: &[u64; MAX_VARIABLES]) -> Option<Vec<Vec<u64>>> {
        let f = self.f;
        let mut rows: HashMap<usize, Vec<Vec<u64>>> = HashMap::new();
        for (t, reduced) in &self.traces {
            let trace = &self.owner.traces[*t];
            rows.insert(*t, trace.evaluate_rules(reduced, point)?);
        }
        let powers = Powers::new(f, point, &self.plan.exact.degrees);
        let (polynomials, inverses) = self.exact.tables(&powers)?;
        let width = self.plan.terminals.len();
        let mut values = vec![Vec::new(); self.plan.slots];
        for (k, value) in values.iter_mut().enumerate().take(width) {
            let mut unit = vec![0; width];
            unit[k] = 1;
            *value = unit;
        }
        for (slot, edges) in &self.plan.nodes {
            let mut sum = vec![0u64; width];
            for (child, coefficient) in edges {
                let c = match *coefficient {
                    Coefficient::Exact(n, d) => {
                        f.mul(polynomials[n as usize], inverses[d as usize])
                    }
                    Coefficient::Deferred {
                        trace,
                        rule,
                        position,
                    } => f.neg(rows[&trace][rule][position as usize]),
                };
                if c == 0 {
                    continue;
                }
                for (s, v) in sum.iter_mut().zip(&values[*child]) {
                    if *v != 0 {
                        // s + c v < p + p^2 < 2^124: one reduction.
                        *s = f.reduce(*s as u128 + c as u128 * *v as u128);
                    }
                }
            }
            values[*slot] = sum;
        }
        Some(
            self.plan
                .roots
                .iter()
                .map(|(_, s)| values[*s].clone())
                .collect(),
        )
    }
}

impl FfReduction {
    /// Nonzero retained terminals of each root at one random point: the
    /// finite-field counterpart of an exact frontier expansion.
    pub(crate) fn frontier(
        &self,
        reduction: &Reduction,
        roots: &[Integral],
        minimum_lines: usize,
        context: &RunContext,
        salt: u64,
    ) -> Result<BTreeMap<Integral, BTreeSet<Integral>>> {
        let plan = self.plan(reduction, roots, minimum_lines, context)?;
        let p = primes(PROBE_PRIMES_FROM, 2)[1];
        let prime = PrimePlan::new(self, &plan, p);
        let mut rng = Rng::new(self.seed(salt));
        for _ in 0..16 {
            context.cancellation.check()?;
            let point = [rng.element(p), rng.element(p)];
            if let Some(rows) = prime.evaluate(&point) {
                return Ok(plan
                    .roots
                    .iter()
                    .zip(rows)
                    .map(|((root, _), row)| {
                        (
                            root.clone(),
                            plan.terminals
                                .iter()
                                .zip(row)
                                .filter(|(_, v)| *v != 0)
                                .map(|(t, _)| t.clone())
                                .collect(),
                        )
                    })
                    .collect());
            }
        }
        Err(failure("no usable point for a frontier evaluation"))
    }

    /// Reconstruct the exact expansions of `roots` over all leaves, with the
    /// nonconstant denominators of the reconstructed coefficients,
    /// optionally with the free variable `fixed.0` held at the
    /// exact rational `fixed.1` (reduced modulo every prime): the
    /// coefficients are reconstructed in the remaining variable only.
    #[allow(clippy::type_complexity)]
    pub(crate) fn reconstruct_at(
        &self,
        reduction: &Reduction,
        roots: &[Integral],
        fixed: Option<(&Atom, &Rational)>,
        context: &RunContext,
    ) -> Result<(BTreeMap<Integral, BTreeMap<Integral, Atom>>, Vec<Atom>)> {
        let started = std::time::Instant::now();
        let plan = self.plan(reduction, roots, 0, context)?;
        let fixed = fixed.and_then(|(atom, value)| {
            self.free
                .iter()
                .position(|f| f == atom)
                .map(|i| (i, value.clone()))
        });
        let at = |f: Fp, point: &mut [u64; MAX_VARIABLES]| -> bool {
            match &fixed {
                Some((i, value)) => match f.rational(value) {
                    Some(v) => {
                        point[*i] = v;
                        true
                    }
                    None => false,
                },
                None => true,
            }
        };
        // Entries: (root, terminal) pairs nonzero at two probe points.
        let probe = primes(PROBE_PRIMES_FROM, 3)[2];
        let probe_f = Fp::new(probe);
        let prime = PrimePlan::new(self, &plan, probe);
        let mut rng = Rng::new(self.seed(0x5eed));
        let mut support = vec![BTreeSet::new(); plan.roots.len()];
        let mut good = 0;
        // Cost split of one evaluation, for progress reports, and a bit-exact
        // check of every compiled trace against the sparse replay.
        let (sparse_seconds, compiled_seconds, compiled_traces, operations) = {
            let mut point = [rng.element(probe), rng.element(probe)];
            at(probe_f, &mut point);
            let started = std::time::Instant::now();
            let sparse = prime
                .traces
                .iter()
                .map(|(t, reduced)| self.traces[*t].sparse_rules(reduced, &point))
                .collect::<Vec<_>>();
            let sparse_seconds = started.elapsed().as_secs_f64();
            let started = std::time::Instant::now();
            let compiled = prime
                .traces
                .iter()
                .map(|(t, reduced)| self.traces[*t].evaluate_rules(reduced, &point))
                .collect::<Vec<_>>();
            let compiled_seconds = started.elapsed().as_secs_f64();
            for ((t, _), (a, b)) in prime.traces.iter().zip(sparse.iter().zip(&compiled)) {
                if a.is_some() && a != b {
                    return Err(failure(format!(
                        "compiled replay of union trace {t} differs from the sparse replay"
                    )));
                }
            }
            let with = plan
                .traces
                .iter()
                .filter(|t| self.traces[**t].compiled.is_some())
                .count();
            let operations = plan
                .traces
                .iter()
                .filter_map(|t| self.traces[*t].compiled.as_ref())
                .map(|c| c.operations)
                .sum::<usize>();
            (sparse_seconds, compiled_seconds, with, operations)
        };
        let probe_started = std::time::Instant::now();
        for _ in 0..32 {
            if good == 2 {
                break;
            }
            let mut point = [rng.element(probe), rng.element(probe)];
            if !at(probe_f, &mut point) {
                return Err(failure(
                    "the fixed value is singular modulo the probe prime",
                ));
            }
            if let Some(rows) = prime.evaluate(&point) {
                good += 1;
                for (s, row) in support.iter_mut().zip(rows) {
                    s.extend(
                        row.iter()
                            .enumerate()
                            .filter(|(_, v)| **v != 0)
                            .map(|(k, _)| k),
                    );
                }
            }
        }
        if good < 2 {
            return Err(failure("no usable probe point for reconstruction"));
        }
        context.emit(Progress::Stage {
            name: format!(
                "ff-progress: plan {} nodes, {} edges, {} terminals, {} traces ({} rows, {} \
                 polynomials), {} exact polynomials, {:.4}s per evaluation ({:.4}s trace \
                 replays; sparse replays {:.4}s; {} of {} traces compiled, {} operations)",
                plan.nodes.len(),
                plan.nodes.iter().map(|n| n.1.len()).sum::<usize>(),
                plan.terminals.len(),
                plan.traces.len(),
                plan.traces
                    .iter()
                    .map(|t| self.traces[*t].rows.len())
                    .sum::<usize>(),
                plan.traces
                    .iter()
                    .map(|t| self.traces[*t].store.ranges.len())
                    .sum::<usize>(),
                plan.exact.ranges.len(),
                probe_started.elapsed().as_secs_f64() / good as f64,
                compiled_seconds,
                sparse_seconds,
                compiled_traces,
                plan.traces.len(),
                operations
            ),
        })?;
        let entries = support
            .iter()
            .enumerate()
            .flat_map(|(r, s)| s.iter().map(move |t| (r, *t)))
            .collect::<Vec<_>>();
        let mut used = self.used_variables(&plan);
        if let Some((i, _)) = &fixed {
            used[*i] = false;
        }
        let outer = used
            .iter()
            .position(|u| *u)
            .filter(|_| used.iter().filter(|u| **u).count() == 2);
        let inner = used.iter().rposition(|u| *u);
        let black_box = BlackBox {
            owner: self,
            plan: &plan,
            entries: &entries,
            outer,
            inner,
            fixed: fixed.clone(),
        };
        let images = reconstruct(&black_box, context, self.seed(0xab5))?;
        let mut out = BTreeMap::new();
        for (root, _) in &plan.roots {
            out.insert(root.clone(), BTreeMap::new());
        }
        for (root, _) in roots.iter().zip(0..) {
            if !plan.roots.iter().any(|(r, _)| r == root) {
                out.insert(root.clone(), BTreeMap::new());
            }
        }
        let mut denominators = Vec::new();
        for ((r, t), value) in entries.iter().zip(images.values) {
            let (atom, denominator) = value.to_atom(&self.free, outer, inner)?;
            denominators.extend(denominator);
            if !atom.is_zero() {
                out.get_mut(&plan.roots[*r].0)
                    .expect("root entry")
                    .insert(plan.terminals[*t].clone(), atom);
            }
        }
        context.emit(Progress::Stage {
            name: format!(
                "ff-setup reconstruction: {} roots, {} terminals, {} entries, {} traces, \
                 variables {:?}, primes {}, points {}, sample sizes (inner {}, outer {}), {:.1}s",
                plan.roots.len(),
                plan.terminals.len(),
                entries.len(),
                plan.traces.len(),
                self.free,
                images.primes,
                images.points,
                images.inner_samples,
                images.outer_samples,
                started.elapsed().as_secs_f64()
            ),
        })?;
        denominators.sort();
        denominators.dedup();
        Ok((out, denominators))
    }

    fn used_variables(&self, plan: &Plan) -> [bool; MAX_VARIABLES] {
        let mut used = [false; MAX_VARIABLES];
        let mut mark = |degrees: &[u16; MAX_VARIABLES]| {
            for (u, d) in used.iter_mut().zip(degrees) {
                *u |= *d > 0;
            }
        };
        mark(&plan.exact.degrees);
        for t in &plan.traces {
            mark(&self.traces[*t].store.degrees);
        }
        used
    }
}

// ---------------------------------------------------------------------------
// Rational reconstruction.

struct BlackBox<'a> {
    owner: &'a FfReduction,
    plan: &'a Plan,
    entries: &'a [(usize, usize)],
    outer: Option<usize>,
    inner: Option<usize>,
    /// A free variable held at an exact rational value.
    fixed: Option<(usize, Rational)>,
}
/// Evaluations of all entries at (outer, inner) modulo one prime; None at
/// unlucky points.
type PrimeEval<'a> = Box<dyn Fn(u64, u64) -> Option<Vec<u64>> + Send + Sync + 'a>;

/// The black box reconstructed by [`reconstruct`].
trait Oracle: Sync {
    fn entries(&self) -> usize;
    fn has_outer(&self) -> bool;
    fn has_inner(&self) -> bool;
    fn at_prime(&self, p: u64) -> PrimeEval<'_>;
}
impl Oracle for BlackBox<'_> {
    fn entries(&self) -> usize {
        self.entries.len()
    }
    fn has_outer(&self) -> bool {
        self.outer.is_some()
    }
    fn has_inner(&self) -> bool {
        self.inner.is_some()
    }
    fn at_prime(&self, p: u64) -> PrimeEval<'_> {
        let prime = PrimePlan::new(self.owner, self.plan, p);
        let fixed = match &self.fixed {
            Some((i, value)) => match Fp::new(p).rational(value) {
                Some(v) => Some((*i, v)),
                // p divides the denominator: no usable point at this prime.
                None => return Box::new(|_, _| None),
            },
            None => None,
        };
        Box::new(move |outer, inner| {
            let mut point = [0u64; MAX_VARIABLES];
            if let Some((i, v)) = fixed {
                point[i] = v;
            }
            if let Some(o) = self.outer {
                point[o] = outer;
            }
            if let Some(i) = self.inner {
                point[i] = inner;
            }
            let rows = prime.evaluate(&point)?;
            Some(self.entries.iter().map(|(r, t)| rows[*r][*t]).collect())
        })
    }
}

/// Dense polynomial over Z/p, lowest degree first, without trailing zeros.
type Poly = Vec<u64>;

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}
fn poly_eval(f: Fp, a: &[u64], x: u64) -> u64 {
    a.iter().rev().fold(0, |acc, c| f.add(f.mul(acc, x), *c))
}
fn poly_sub(f: Fp, a: &[u64], b: &[u64]) -> Poly {
    let mut out = vec![0; a.len().max(b.len())];
    for (i, o) in out.iter_mut().enumerate() {
        *o = f.sub(
            a.get(i).copied().unwrap_or(0),
            b.get(i).copied().unwrap_or(0),
        );
    }
    trim(out)
}
fn poly_mul(f: Fp, a: &[u64], b: &[u64]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if *x == 0 {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(*x, *y));
        }
    }
    trim(out)
}
fn poly_divrem(f: Fp, a: &[u64], b: &[u64]) -> (Poly, Poly) {
    let mut r = a.to_vec();
    if r.len() < b.len() {
        return (Vec::new(), trim(r));
    }
    let lead = f.inv(*b.last().expect("nonzero divisor"));
    let mut q = vec![0; r.len() - b.len() + 1];
    for k in (0..q.len()).rev() {
        let c = f.mul(r[k + b.len() - 1], lead);
        q[k] = c;
        if c != 0 {
            for (j, y) in b.iter().enumerate() {
                r[k + j] = f.sub(r[k + j], f.mul(c, *y));
            }
        }
    }
    r.truncate(b.len() - 1);
    (trim(q), trim(r))
}

/// A rational function image n/d with d monic (d = [1] for polynomials).
#[derive(Clone, Debug, PartialEq, Eq)]
struct Image {
    num: Poly,
    den: Poly,
}

/// Cauchy interpolation of a rational function through (xs, ys): the
/// maximal-quotient pair of the extended Euclidean sequence of
/// (prod (x - x_i), Newton interpolant). None when no quotient has degree at
/// least two (too few points) or the pair is not a valid interpolant.
fn interpolate(f: Fp, xs: &[u64], ys: &[u64]) -> Option<Image> {
    let n = xs.len();
    // Newton divided differences.
    let mut c = ys.to_vec();
    for j in 1..n {
        for i in (j..n).rev() {
            let dx = f.sub(xs[i], xs[i - j]);
            if dx == 0 {
                return None;
            }
            c[i] = f.mul(f.sub(c[i], c[i - 1]), f.inv(dx));
        }
    }
    let mut p: Poly = Vec::new();
    for i in (0..n).rev() {
        // p = p * (x - x_i) + c_i
        let mut next = vec![0; p.len() + 1];
        for (k, v) in p.iter().enumerate() {
            next[k + 1] = f.add(next[k + 1], *v);
            next[k] = f.sub(next[k], f.mul(*v, xs[i]));
        }
        next[0] = f.add(next[0], c[i]);
        p = trim(next);
    }
    if p.is_empty() {
        return Some(Image {
            num: Vec::new(),
            den: vec![1],
        });
    }
    let mut m: Poly = vec![1];
    for x in xs {
        m = poly_mul(f, &m, &[f.neg(*x), 1]);
    }
    let (mut r0, mut r1) = (m, p);
    let (mut t0, mut t1): (Poly, Poly) = (Vec::new(), vec![1]);
    let mut best = 0;
    let mut candidate = None;
    while !r1.is_empty() {
        let (q, r) = poly_divrem(f, &r0, &r1);
        let degree = q.len().saturating_sub(1);
        if degree > best {
            best = degree;
            candidate = Some((r1.clone(), t1.clone()));
        }
        let t = poly_sub(f, &t0, &poly_mul(f, &q, &t1));
        (r0, r1) = (r1, r);
        (t0, t1) = (t1, t);
    }
    if best < 2 {
        return None;
    }
    let (num, den) = candidate?;
    let lead = f.inv(*den.last()?);
    let num = num.iter().map(|v| f.mul(*v, lead)).collect::<Vec<_>>();
    let den = den.iter().map(|v| f.mul(*v, lead)).collect::<Vec<_>>();
    if xs.iter().any(|x| poly_eval(f, &den, *x) == 0) {
        return None;
    }
    Some(Image { num, den })
}
fn image_eval(f: Fp, image: &Image, x: u64) -> Option<u64> {
    let d = poly_eval(f, &image.den, x);
    (d != 0).then(|| f.mul(poly_eval(f, &image.num, x), f.inv(d)))
}

/// Interpolate every column of `ys` (one row per point) on all but the last
/// point and check the last; None for a column that does not close.
fn interpolate_columns(f: Fp, xs: &[u64], ys: &[Vec<u64>], columns: usize) -> Vec<Option<Image>> {
    let n = xs.len();
    (0..columns)
        .into_par_iter()
        .map(|k| {
            if n < 2 {
                return None;
            }
            let values = ys.iter().map(|y| y[k]).collect::<Vec<_>>();
            let image = interpolate(f, &xs[..n - 1], &values[..n - 1])?;
            (image_eval(f, &image, xs[n - 1]) == Some(values[n - 1])).then_some(image)
        })
        .collect()
}

/// One entry modulo one prime: inner-variable coefficient functions of the
/// outer variable, numerator then denominator (the monic leading
/// denominator coefficient included).
#[derive(Clone, Debug, PartialEq, Eq)]
struct EntryImage {
    num: Vec<Image>,
    den: Vec<Image>,
}
impl EntryImage {
    fn shape(&self) -> Vec<(usize, usize)> {
        self.num
            .iter()
            .chain(&self.den)
            .map(|i| (i.num.len(), i.den.len()))
            .collect()
    }
    fn flat(&self) -> Vec<u64> {
        self.num
            .iter()
            .chain(&self.den)
            .flat_map(|i| i.num.iter().chain(&i.den).copied())
            .collect()
    }
}

struct Images {
    values: Vec<ExactEntry>,
    primes: usize,
    points: usize,
    /// Largest per-prime sample counts in the inner and outer variable.
    inner_samples: usize,
    outer_samples: usize,
}

/// Exact entry: coefficient functions with rational coefficients.
#[derive(Clone, Debug, PartialEq)]
struct ExactEntry {
    num: Vec<(Vec<Rational>, Vec<Rational>)>,
    den: Vec<(Vec<Rational>, Vec<Rational>)>,
}
impl ExactEntry {
    fn eval(&self, f: Fp, outer: u64, inner: u64) -> Option<u64> {
        let function = |(n, d): &(Vec<Rational>, Vec<Rational>)| -> Option<u64> {
            let n = n
                .iter()
                .map(|q| f.rational(q))
                .collect::<Option<Vec<_>>>()?;
            let d = d
                .iter()
                .map(|q| f.rational(q))
                .collect::<Option<Vec<_>>>()?;
            image_eval(f, &Image { num: n, den: d }, outer)
        };
        let sum = |fs: &[(Vec<Rational>, Vec<Rational>)]| -> Option<u64> {
            let values = fs.iter().map(function).collect::<Option<Vec<_>>>()?;
            Some(poly_eval(f, &values, inner))
        };
        let d = sum(&self.den)?;
        if d == 0 {
            return None;
        }
        Some(f.mul(sum(&self.num)?, f.inv(d)))
    }
    fn to_atom(
        &self,
        free: &[Atom],
        outer: Option<usize>,
        inner: Option<usize>,
    ) -> Result<(Atom, Option<Atom>)> {
        let x = outer.map(|o| free[o].clone());
        let y = inner.map(|i| free[i].clone());
        let polynomial = |coefficients: &[Rational], variable: &Option<Atom>| -> Atom {
            let mut sum = Atom::new();
            for (k, q) in coefficients.iter().enumerate() {
                if q.is_zero() {
                    continue;
                }
                let mut term = Atom::num(q.clone());
                if k > 0 {
                    term = term
                        * variable
                            .clone()
                            .expect("variable of a nonconstant term")
                            .pow(k as i64);
                }
                sum = sum + term;
            }
            sum
        };
        let function =
            |(n, d): &(Vec<Rational>, Vec<Rational>)| polynomial(n, &x) / polynomial(d, &x);
        let side = |fs: &[(Vec<Rational>, Vec<Rational>)]| -> Atom {
            let mut sum = Atom::new();
            for (k, c) in fs.iter().enumerate() {
                if c.0.is_empty() {
                    continue;
                }
                let mut term = function(c);
                if k > 0 {
                    term = term * y.clone().expect("inner variable").pow(k as i64);
                }
                sum = sum + term;
            }
            sum
        };
        let value = side(&self.num) / side(&self.den);
        let variables = std::sync::Arc::new(
            free.iter()
                .filter_map(|a| match a.as_view() {
                    AtomView::Var(v) => Some(PolyVariable::Symbol(v.get_symbol())),
                    _ => None,
                })
                .collect::<Vec<_>>(),
        );
        let rational: RationalPolynomial<IntegerRing, u16> = value
            .try_to_rational_polynomial(&Q, &Z, Some(variables))
            .map_err(|e| failure(format!("exact coefficient: {e}")))?;
        let denominator =
            (!rational.denominator.is_constant()).then(|| rational.denominator.to_expression());
        Ok((rational.to_expression(), denominator))
    }
}

/// Reconstruct one prime's images of all entries. `known` gives the inner
/// and outer point counts of an earlier prime (None: grow adaptively).
fn prime_images(
    bb: &impl Oracle,
    p: u64,
    known: Option<(usize, usize)>,
    rng: &mut Rng,
    context: &RunContext,
) -> Result<Option<(Vec<EntryImage>, usize, usize, usize)>> {
    let f = Fp::new(p);
    let eval = bb.at_prime(p);
    let entries = bb.entries();
    let threads = rayon::current_num_threads().max(4);
    let mut points = 0usize;
    // Inner images at one outer value. Returns None for an unlucky value.
    let inner_images = |outer: u64,
                        count: Option<usize>,
                        rng: &mut Rng,
                        points: &mut usize|
     -> Result<Option<(Vec<Image>, usize)>> {
        if !bb.has_inner() {
            let Some(values) = eval(outer, 0) else {
                return Ok(None);
            };
            *points += 1;
            return Ok(Some((
                values
                    .into_iter()
                    .map(|v| Image {
                        num: trim(vec![v]),
                        den: vec![1],
                    })
                    .collect(),
                1,
            )));
        }
        let mut xs: Vec<u64> = Vec::new();
        let mut ys: Vec<Vec<u64>> = Vec::new();
        let mut done: Vec<Option<Image>> = vec![None; entries];
        let mut misses = 0;
        loop {
            context.cancellation.check()?;
            let want = match count {
                Some(c) => c.saturating_sub(xs.len()),
                None => threads,
            };
            if want == 0 && count.is_some() {
                break;
            }
            let batch = (0..want.max(1)).map(|_| rng.element(p)).collect::<Vec<_>>();
            let values = batch
                .par_iter()
                .map(|x| eval(outer, *x))
                .collect::<Vec<_>>();
            *points += batch.len();
            for (x, v) in batch.into_iter().zip(values) {
                match v {
                    Some(v) if !xs.contains(&x) => {
                        xs.push(x);
                        ys.push(v);
                    }
                    _ => misses += 1,
                }
            }
            if misses > 64 + xs.len() {
                return Ok(None);
            }
            if count.is_some() {
                continue;
            }
            let open = (0..entries)
                .filter(|k| done[*k].is_none())
                .collect::<Vec<_>>();
            let found = interpolate_columns(
                f,
                &xs,
                &ys.iter()
                    .map(|y| open.iter().map(|k| y[*k]).collect())
                    .collect::<Vec<Vec<u64>>>(),
                open.len(),
            );
            for (k, image) in open.into_iter().zip(found) {
                done[k] = image;
            }
            if done.iter().all(Option::is_some) {
                break;
            }
            if xs.len() > MAX_POINTS {
                return Err(failure("inner reconstruction exceeds the point limit"));
            }
        }
        if count.is_some() {
            let found = interpolate_columns(f, &xs, &ys, entries);
            if found.iter().any(Option::is_none) {
                return Ok(None);
            }
            done = found;
        }
        Ok(Some((
            done.into_iter().map(Option::unwrap).collect(),
            xs.len(),
        )))
    };

    let inner_count = known.map(|k| k.0);
    if !bb.has_outer() {
        let mut attempts = 0;
        loop {
            let Some((images, used)) = inner_images(0, inner_count, rng, &mut points)? else {
                attempts += 1;
                if attempts > 8 {
                    return Ok(None);
                }
                continue;
            };
            let images = images
                .into_iter()
                .map(|i| EntryImage {
                    num: i
                        .num
                        .iter()
                        .map(|c| Image {
                            num: trim(vec![*c]),
                            den: vec![1],
                        })
                        .collect(),
                    den: i
                        .den
                        .iter()
                        .map(|c| Image {
                            num: trim(vec![*c]),
                            den: vec![1],
                        })
                        .collect(),
                })
                .collect();
            return Ok(Some((images, used, 1, points)));
        }
    }

    // Outer direction: inner images at outer values, then each coefficient.
    let mut inner_points = inner_count;
    let mut outer_xs: Vec<u64> = Vec::new();
    let mut samples: Vec<Vec<Image>> = Vec::new();
    let mut shape: Option<Vec<(usize, usize)>> = None;
    let mut done: Vec<Option<EntryImage>> = vec![None; entries];
    let outer_count = known.map(|k| k.1);
    let mut misses = 0;
    let started = std::time::Instant::now();
    loop {
        context.cancellation.check()?;
        if started.elapsed().as_secs() >= 10 {
            context.emit(Progress::Stage {
                name: format!(
                    "ff-progress: prime {p}: {} outer samples x {:?} inner points, {} of {entries} \
                     entries open, {points} points, {:.1}s",
                    outer_xs.len(),
                    inner_points,
                    done.iter().filter(|d| d.is_none()).count(),
                    started.elapsed().as_secs_f64()
                ),
            })?;
        }
        let wanted = match outer_count {
            Some(c) => c.saturating_sub(outer_xs.len()),
            None if outer_xs.is_empty() => 2,
            None => 4,
        };
        for _ in 0..wanted {
            let x = rng.element(p);
            if outer_xs.contains(&x) {
                continue;
            }
            let Some((images, used)) = inner_images(x, inner_points, rng, &mut points)? else {
                misses += 1;
                if misses > 16 + outer_xs.len() {
                    return Ok(None);
                }
                continue;
            };
            if inner_points.is_none() {
                // Fix the inner count for this prime: one spare point.
                inner_points = Some(used + 1);
            }
            let s = images
                .iter()
                .map(|i| (i.num.len(), i.den.len()))
                .collect::<Vec<_>>();
            match &shape {
                None => shape = Some(s),
                Some(old) if *old == s => {}
                Some(old) => {
                    let larger = s.iter().zip(old).all(|(a, b)| a.0 >= b.0 && a.1 >= b.1);
                    if larger {
                        // Every earlier value was unlucky.
                        outer_xs.clear();
                        samples.clear();
                        done = vec![None; entries];
                        shape = Some(s);
                    } else {
                        misses += 1;
                        continue;
                    }
                }
            }
            outer_xs.push(x);
            samples.push(images);
        }
        if outer_count.is_some_and(|c| outer_xs.len() < c) || outer_xs.len() < 2 {
            continue;
        }
        // Interpolate every coefficient function of every open entry.
        let shape_now = shape.clone().unwrap_or_default();
        let open = (0..entries)
            .filter(|k| done[*k].is_none())
            .collect::<Vec<_>>();
        let results = open
            .par_iter()
            .map(|&k| {
                let (nn, nd) = shape_now[k];
                let coefficient = |c: usize, numerator: bool| -> Vec<u64> {
                    samples
                        .iter()
                        .map(|images| {
                            let side = if numerator {
                                &images[k].num
                            } else {
                                &images[k].den
                            };
                            side.get(c).copied().unwrap_or(0)
                        })
                        .collect()
                };
                let mut num = Vec::with_capacity(nn);
                for c in 0..nn {
                    let ys = coefficient(c, true);
                    let image =
                        interpolate(f, &outer_xs[..outer_xs.len() - 1], &ys[..ys.len() - 1])?;
                    if image_eval(f, &image, *outer_xs.last()?) != Some(*ys.last()?) {
                        return None;
                    }
                    num.push(image);
                }
                let mut den = Vec::with_capacity(nd);
                for c in 0..nd {
                    let ys = coefficient(c, false);
                    let image =
                        interpolate(f, &outer_xs[..outer_xs.len() - 1], &ys[..ys.len() - 1])?;
                    if image_eval(f, &image, *outer_xs.last()?) != Some(*ys.last()?) {
                        return None;
                    }
                    den.push(image);
                }
                Some(EntryImage { num, den })
            })
            .collect::<Vec<_>>();
        for (k, r) in open.into_iter().zip(results) {
            done[k] = r;
        }
        if done.iter().all(Option::is_some) {
            break;
        }
        if outer_count.is_some() {
            return Ok(None);
        }
        if outer_xs.len() > MAX_POINTS {
            return Err(failure("outer reconstruction exceeds the point limit"));
        }
    }
    Ok(Some((
        done.into_iter().map(Option::unwrap).collect(),
        inner_points.unwrap_or(1),
        outer_xs.len(),
        points,
    )))
}

/// Chinese remaindering and rational reconstruction across primes.
fn reconstruct(bb: &impl Oracle, context: &RunContext, seed: u64) -> Result<Images> {
    let started = std::time::Instant::now();
    let mut rng = Rng::new(seed);
    let candidates = primes(RECONSTRUCTION_PRIMES_FROM, MAX_PRIMES);
    let verification = primes(VERIFICATION_PRIMES_FROM, 8);
    let mut shape: Option<Vec<Vec<(usize, usize)>>> = None;
    let mut residues: Vec<Vec<Integer>> = Vec::new();
    let mut modulus = Integer::one();
    let mut known = None;
    let mut used = 0;
    let mut points = 0;
    let mut previous: Option<Vec<ExactEntry>> = None;
    let mut samples = (0, 0);
    for &p in &candidates {
        let Some((images, inner, outer, n)) = prime_images(bb, p, known, &mut rng, context)? else {
            // An unlucky prime, or point counts that no longer suffice.
            known = None;
            continue;
        };
        points += n;
        known = Some((inner, outer));
        samples = (samples.0.max(inner), samples.1.max(outer));
        let s = images.iter().map(EntryImage::shape).collect::<Vec<_>>();
        if let Some(old) = shape.as_ref()
            && *old != s
        {
            // Unlucky primes lose terms: keep the larger structure.
            let size = |s: &Vec<Vec<(usize, usize)>>| {
                s.iter().flatten().map(|x| x.0 + x.1 + 1).sum::<usize>()
            };
            if size(&s) <= size(old) {
                continue;
            }
            residues.clear();
            modulus = Integer::one();
            previous = None;
        }
        shape = Some(s);
        let flat = images.iter().map(EntryImage::flat).collect::<Vec<_>>();
        let prime = Integer::from(p as i64);
        if residues.is_empty() {
            residues = flat
                .iter()
                .map(|v| v.iter().map(|x| Integer::from(*x as i64)).collect())
                .collect();
        } else {
            for (old, new) in residues.iter_mut().zip(&flat) {
                for (o, n) in old.iter_mut().zip(new) {
                    *o = Integer::chinese_remainder(
                        Integer::from(*n as i64),
                        o.clone(),
                        prime.clone(),
                        modulus.clone(),
                    );
                }
            }
        }
        modulus = &modulus * &prime;
        used += 1;
        if started.elapsed().as_secs() >= 10 {
            context.emit(Progress::Stage {
                name: format!(
                    "ff-progress: {used} primes, {points} points (last prime: inner {inner}, \
                     outer {outer}, {n} points), {:.1}s",
                    started.elapsed().as_secs_f64()
                ),
            })?;
        }
        // Rational reconstruction of every coefficient.
        let rationals = residues
            .par_iter()
            .map(|entry| {
                entry
                    .iter()
                    .map(|v| Rational::maximal_quotient_reconstruction(v, &modulus, None).ok())
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>();
        let Some(rationals) = rationals else {
            continue;
        };
        let exact = rationals
            .into_iter()
            .zip(images.iter())
            .map(|(values, image)| unflatten(&values, image))
            .collect::<Vec<_>>();
        if previous.as_ref() != Some(&exact) {
            previous = Some(exact);
            continue;
        }
        // Stable under one more prime: verify against fresh replays.
        if verify(bb, &exact, &verification, &mut rng, context)? {
            return Ok(Images {
                values: exact,
                primes: used,
                points,
                inner_samples: samples.0,
                outer_samples: samples.1,
            });
        }
        previous = Some(exact);
    }
    Err(failure(format!(
        "no verified reconstruction after {used} primes"
    )))
}

fn unflatten(values: &[Rational], image: &EntryImage) -> ExactEntry {
    let mut at = 0;
    let mut take = |i: &Image| {
        let n = values[at..at + i.num.len()].to_vec();
        at += i.num.len();
        let d = values[at..at + i.den.len()].to_vec();
        at += i.den.len();
        (n, d)
    };
    let num = image.num.iter().map(&mut take).collect();
    let den = image.den.iter().map(&mut take).collect();
    ExactEntry { num, den }
}

fn verify(
    bb: &impl Oracle,
    exact: &[ExactEntry],
    primes: &[u64],
    rng: &mut Rng,
    context: &RunContext,
) -> Result<bool> {
    let mut verified = 0;
    for &p in primes {
        context.cancellation.check()?;
        let f = Fp::new(p);
        let eval = bb.at_prime(p);
        let points = (0..VERIFICATION_POINTS)
            .map(|_| (rng.element(p), rng.element(p)))
            .collect::<Vec<_>>();
        let replays = points
            .par_iter()
            .map(|(x, y)| eval(*x, *y))
            .collect::<Vec<_>>();
        let mut checked = 0;
        for ((x, y), replay) in points.iter().zip(replays) {
            let Some(replay) = replay else { continue };
            let mut usable = true;
            for (entry, value) in exact.iter().zip(&replay) {
                match entry.eval(f, *x, *y) {
                    Some(v) if v == *value => {}
                    Some(_) => return Ok(false),
                    None => usable = false,
                }
            }
            if usable {
                checked += 1;
            }
        }
        if checked >= 2 {
            verified += 1;
            if verified == VERIFICATION_PRIMES {
                return Ok(true);
            }
        }
    }
    Err(failure("no usable verification point"))
}

// ---------------------------------------------------------------------------
// A completed finite-field search, finished once or at many fixed values.

/// The state of a native finite-field reduction after its search: the
/// reduction with deferred (placeholder) trace rules, the unreplayed traces
/// and the searched integrals. [`Self::finish`] reconstructs the requested
/// roots; with a fixed value of a free variable (epsilon) it reconstructs
/// only in the remaining variable, so one symbolic-epsilon search serves the
/// reductions at every epsilon sample.
pub(crate) struct FfCaptured {
    pub(crate) ff: FfReduction,
    pub(crate) result: Reduction,
    pub(crate) roots: Vec<Integral>,
    pub(crate) visited: BTreeSet<Vec<i16>>,
}

impl FfCaptured {
    pub(crate) fn finish(
        &self,
        fixed: Option<(&Atom, &Rational)>,
        context: &RunContext,
    ) -> Result<Reduction> {
        let mut result = self.result.clone();
        let mut conditions = std::mem::take(&mut result.nonzero_conditions);
        if let Some((atom, value)) = fixed {
            let rules = BTreeMap::from([(atom.clone(), Atom::num(value.clone()))]);
            let mut kept = Vec::new();
            for condition in &conditions {
                let v = crate::family::substitute(condition, &rules)
                    .together()
                    .cancel();
                if v.is_zero() {
                    return Err(unsupported(format!(
                        "nonzero condition {condition} vanishes at {atom} = {value}"
                    )));
                }
                if !matches!(v.as_view(), AtomView::Num(_)) {
                    kept.push(v);
                }
            }
            conditions = kept;
        }
        let (expansions, denominators) =
            self.ff
                .reconstruct_at(&self.result, &self.roots, fixed, context)?;
        conditions.extend(denominators);
        conditions.sort();
        conditions.dedup();
        result.nonzero_conditions = conditions;
        let mut flattened = BTreeMap::new();
        let mut residuals = BTreeSet::new();
        for (integral, terms) in expansions {
            residuals.extend(terms.keys().cloned());
            if result.rules.contains_key(&integral) {
                flattened.insert(integral, terms);
            }
        }
        if residuals.iter().any(|i| !self.visited.contains(&i.0)) {
            return Err(Error::IncompleteReduction(
                "native reduction left an unsearched target contribution".into(),
            ));
        }
        result.rules = flattened;
        result.residuals = residuals.into_iter().collect();
        for root in &self.roots {
            result.expand(root)?;
        }
        Ok(result)
    }
}

// ---------------------------------------------------------------------------
// Precompiled fixed-pattern replay of a union trace.

/// No entry: the value is zero.
const ABSENT: u32 = u32::MAX;

/// The generic elimination of one union trace, compiled once into flat index
/// arrays. It performs the same row operations as `SparseRowReducer` (each
/// new row is reduced by the U rows of the pivot columns left of its own
/// pivot, in increasing column order, then normalized), but over a fixed
/// pivot sequence and fill pattern: no hash maps, no column scans and no
/// allocation per evaluation. Rows whose U row no rule needs are dropped.
///
/// The pattern is the structural fill restricted to the entries that are
/// nonzero at one of two probe points (and to the rules' generic supports);
/// an entry outside it vanishes identically. At any point where every pivot
/// is nonzero the result is the value of the same rational functions as the
/// sparse replay with the generic pivot sequence; a vanishing pivot makes the
/// point unusable (None), like a non-generic sparse replay.
#[derive(Debug, Default)]
struct Compiled {
    rows: Vec<CompiledRow>,
    /// Eliminations of every row: indices into `rows`.
    steps: Vec<u32>,
    /// Off-pivot columns of every U row, flat; U values share this layout.
    u_columns: Vec<u32>,
    /// Workspace columns written by every row, cleared after it.
    clear: Vec<u32>,
    /// Per rule: the U value index of each generic support column.
    outputs: Vec<Vec<u32>>,
    /// Row of each rule.
    rule_rows: Vec<u32>,
    /// Workspace width.
    columns: usize,
    /// Number of multiply-subtract operations of one evaluation (upper bound).
    operations: usize,
}

#[derive(Debug, Clone, Copy)]
struct CompiledRow {
    /// Index into the trace rows.
    source: u32,
    pivot: u32,
    steps: (u32, u32),
    u: (u32, u32),
    clear: (u32, u32),
}

thread_local! {
    /// Zeroed workspace and U values of [`Compiled::run`], reused per thread.
    static WORKSPACE: std::cell::RefCell<(Vec<u64>, Vec<u64>)> =
        const { std::cell::RefCell::new((Vec::new(), Vec::new())) };
}

impl Compiled {
    /// Compile `trace` (with its generic pivots and supports).
    fn new(trace: &FfTrace, seed: u64) -> Result<Self> {
        let columns = trace.columns.len() + 1;
        // Candidate rows: the generic prefix through the last rule pivot.
        let wanted = trace
            .targets
            .iter()
            .enumerate()
            .map(|(k, t)| (*t, k))
            .collect::<HashMap<_, _>>();
        // Two probe evaluations at independent primes and points.
        let mut rng = Rng::new(seed ^ 0xC0_4F11ED);
        let probe_primes = primes(PROBE_PRIMES_FROM + (1 << 36), 2);
        let mut probes = Vec::new();
        for &p in &probe_primes {
            let f = Fp::new(p);
            let table = trace.store.reduce(f);
            let reduced = Reduced {
                store: &trace.store,
                table,
                f,
            };
            let mut found = None;
            for _ in 0..16 {
                let point = [rng.element(p), rng.element(p)];
                let powers = Powers::new(f, &point, &trace.store.degrees);
                if let Some(t) = reduced.tables(&powers) {
                    found = Some(t);
                    break;
                }
            }
            let (polynomials, inverses) =
                found.ok_or_else(|| failure("no probe point to compile a union trace"))?;
            probes.push((f, polynomials, inverses, vec![0u64; columns]));
        }
        // Row of the pivot of each column (generic sequence).
        let mut pivot_row: Vec<u32> = vec![ABSENT; columns];
        // Per compiled row: pattern (u columns) and probe U values.
        struct Draft {
            source: u32,
            pivot: u32,
            steps: Vec<u32>,
            u_columns: Vec<u32>,
            values: Vec<[u64; 2]>,
            clear: Vec<u32>,
        }
        let mut drafts: Vec<Draft> = Vec::new();
        let mut rule_rows = vec![ABSENT; trace.targets.len()];
        let mut remaining = trace.targets.len();
        let mut pattern = std::collections::BTreeSet::<u32>::new();
        for (ordinal, pivot) in trace.pivots.iter().enumerate() {
            if remaining == 0 {
                break;
            }
            let Some(pivot) = *pivot else { continue };
            let row = &trace.rows[ordinal];
            pattern.clear();
            for (f, polynomials, inverses, w) in probes.iter_mut() {
                for &(column, numerator, denominator) in row {
                    let v = f.mul(
                        polynomials[numerator as usize],
                        inverses[denominator as usize],
                    );
                    w[column as usize] = f.add(w[column as usize], v);
                }
            }
            pattern.extend(row.iter().map(|t| t.0));
            let mut touched = pattern.iter().copied().collect::<Vec<_>>();
            let mut steps = Vec::new();
            let mut next = 0u32;
            loop {
                let Some(&c) = pattern.range(next..).next() else {
                    break;
                };
                if c >= pivot {
                    break;
                }
                next = c + 1;
                let k = pivot_row[c as usize];
                if k == ABSENT {
                    // Generically zero (the generic pivot lies further right).
                    for (_, _, _, w) in probes.iter() {
                        if w[c as usize] != 0 {
                            return Err(failure(
                                "union trace: a column left of the generic pivot is nonzero",
                            ));
                        }
                    }
                    continue;
                }
                steps.push(k);
                let draft = &drafts[k as usize];
                for (slot, (f, _, _, w)) in probes.iter_mut().enumerate() {
                    let factor = w[c as usize];
                    if factor == 0 {
                        continue;
                    }
                    w[c as usize] = 0;
                    for (j, u) in draft.u_columns.iter().zip(&draft.values) {
                        w[*j as usize] = f.sub(w[*j as usize], f.mul(factor, u[slot]));
                    }
                }
                for j in &draft.u_columns {
                    if pattern.insert(*j) {
                        touched.push(*j);
                    }
                }
            }
            // Normalize at both probes.
            let mut inverse = [0u64; 2];
            for (slot, (f, _, _, w)) in probes.iter().enumerate() {
                let v = w[pivot as usize];
                if v == 0 {
                    return Err(failure("union trace: generic pivot vanishes at a probe"));
                }
                inverse[slot] = f.inv(v);
            }
            let rule = wanted.get(&pivot).copied();
            let support = rule.map(|k| trace.supports[k].as_slice()).unwrap_or(&[]);
            let mut u_columns = Vec::new();
            let mut values = Vec::new();
            for &j in pattern.range(pivot + 1..) {
                let v = [
                    probes[0].0.mul(probes[0].3[j as usize], inverse[0]),
                    probes[1].0.mul(probes[1].3[j as usize], inverse[1]),
                ];
                if v != [0, 0] || support.binary_search(&j).is_ok() {
                    u_columns.push(j);
                    values.push(v);
                }
            }
            for (_, _, _, w) in probes.iter_mut() {
                for &c in &touched {
                    w[c as usize] = 0;
                }
            }
            touched.sort_unstable();
            let index = drafts.len() as u32;
            pivot_row[pivot as usize] = index;
            if let Some(k) = rule
                && rule_rows[k] == ABSENT
            {
                rule_rows[k] = index;
                remaining -= 1;
            }
            drafts.push(Draft {
                source: ordinal as u32,
                pivot,
                steps,
                u_columns,
                values,
                clear: touched,
            });
        }
        if remaining != 0 {
            return Err(failure("union trace: a rule pivot is missing"));
        }
        // Keep the rows the rules need, transitively.
        let mut needed = vec![false; drafts.len()];
        for &r in &rule_rows {
            needed[r as usize] = true;
        }
        for r in (0..drafts.len()).rev() {
            if needed[r] {
                for &k in &drafts[r].steps {
                    needed[k as usize] = true;
                }
            }
        }
        let mut renumber = vec![ABSENT; drafts.len()];
        let mut out = Self {
            columns,
            ..Self::default()
        };
        for (r, draft) in drafts.into_iter().enumerate() {
            if !needed[r] {
                continue;
            }
            renumber[r] = out.rows.len() as u32;
            let steps = (out.steps.len() as u32, 0);
            out.steps
                .extend(draft.steps.iter().map(|k| renumber[*k as usize]));
            let u = (out.u_columns.len() as u32, 0);
            out.u_columns.extend(&draft.u_columns);
            let clear = (out.clear.len() as u32, 0);
            out.clear.extend(&draft.clear);
            out.rows.push(CompiledRow {
                source: draft.source,
                pivot: draft.pivot,
                steps: (steps.0, out.steps.len() as u32),
                u: (u.0, out.u_columns.len() as u32),
                clear: (clear.0, out.clear.len() as u32),
            });
        }
        out.operations = out
            .rows
            .iter()
            .map(|row| {
                out.steps[row.steps.0 as usize..row.steps.1 as usize]
                    .iter()
                    .map(|k| {
                        let u = out.rows[*k as usize].u;
                        (u.1 - u.0) as usize
                    })
                    .sum::<usize>()
            })
            .sum();
        out.rule_rows = rule_rows.iter().map(|r| renumber[*r as usize]).collect();
        out.outputs = out
            .rule_rows
            .iter()
            .zip(&trace.supports)
            .map(|(&r, support)| {
                let row = out.rows[r as usize];
                let columns = &out.u_columns[row.u.0 as usize..row.u.1 as usize];
                support
                    .iter()
                    .map(|c| match columns.binary_search(c) {
                        Ok(i) => row.u.0 + i as u32,
                        Err(_) => ABSENT,
                    })
                    .collect()
            })
            .collect();
        Ok(out)
    }

    /// Each rule's U row on its generic support (dense, aligned with
    /// `FfTrace::supports`), or None when a pivot vanishes.
    fn run(
        &self,
        trace: &FfTrace,
        f: Fp,
        polynomials: &[u64],
        inverses: &[u64],
    ) -> Option<Vec<Vec<u64>>> {
        WORKSPACE.with(|cell| {
            let (w, u) = &mut *cell.borrow_mut();
            if w.len() < self.columns {
                w.resize(self.columns, 0);
            }
            if u.len() < self.u_columns.len() {
                u.resize(self.u_columns.len(), 0);
            }
            let ok = self.eliminate(trace, f, polynomials, inverses, w, u);
            let m = Montgomery::new(f.p);
            if !ok {
                return None;
            }
            Some(
                self.outputs
                    .iter()
                    .map(|indices| {
                        indices
                            .iter()
                            .map(|&i| {
                                if i == ABSENT {
                                    0
                                } else {
                                    m.from(u[i as usize])
                                }
                            })
                            .collect()
                    })
                    .collect(),
            )
        })
    }

    /// Fill `u` (U values); `w` is zero on entry and on exit.
    fn eliminate(
        &self,
        trace: &FfTrace,
        f: Fp,
        polynomials: &[u64],
        inverses: &[u64],
        w: &mut [u64],
        u: &mut [u64],
    ) -> bool {
        // Workspace and U values are in Montgomery form.
        let m = Montgomery::new(f.p);
        for row in &self.rows {
            for &(column, numerator, denominator) in &trace.rows[row.source as usize] {
                let v = m.to(f.mul(
                    polynomials[numerator as usize],
                    inverses[denominator as usize],
                ));
                let x = &mut w[column as usize];
                *x = f.add(*x, v);
            }
            for &k in &self.steps[row.steps.0 as usize..row.steps.1 as usize] {
                let pivot_row = &self.rows[k as usize];
                let c = pivot_row.pivot as usize;
                let factor = w[c];
                if factor == 0 {
                    continue;
                }
                w[c] = 0;
                let (start, end) = (pivot_row.u.0 as usize, pivot_row.u.1 as usize);
                for (j, value) in self.u_columns[start..end].iter().zip(&u[start..end]) {
                    let x = &mut w[*j as usize];
                    *x = f.sub(*x, m.mul(factor, *value));
                }
            }
            let v = w[row.pivot as usize];
            let ok = v != 0;
            if ok {
                // (v R)^-1 R^2 = v^-1 R: the inverse in Montgomery form.
                let inverse = m.to(m.to(f.inv(v)));
                let (start, end) = (row.u.0 as usize, row.u.1 as usize);
                for i in start..end {
                    u[i] = m.mul(w[self.u_columns[i] as usize], inverse);
                }
            }
            for &c in &self.clear[row.clear.0 as usize..row.clear.1 as usize] {
                w[c as usize] = 0;
            }
            if !ok {
                return false;
            }
        }
        true
    }
}

#[cfg(test)]
mod tests;
