//! Exact replay rows in one variable, without generic rational-function
//! arithmetic.
//!
//! On a fiber where every specialized coefficient depends on at most one
//! variable `x`, each coefficient is an element of `Q(x)` whose denominator
//! Symbolica factors completely ([`Coefficient::from_num_den`]: integer
//! univariate factorization is complete) into primitive irreducible integer
//! polynomials with positive leading coefficients, the *bases*. A row entry
//! is a sum of products of coefficients, so the irreducible factors of its
//! reduced denominator are among the bases: an irreducible polynomial is
//! prime in `Q[x]`, and the reduced denominator of a sum of products divides
//! the product of the coefficient denominators.
//!
//! # The form of a value
//!
//! A value is `num / (scale * prod_b b^(k_b))` over a fixed table of bases,
//! with `num` in `Z[x]`, an integer `scale > 0`, and the invariants
//!
//! 1. no base with `k_b > 0` divides `num` in `Z[x]`, and
//! 2. `scale` is coprime to the content of `num`.
//!
//! This form is unique. Let `f = N / (S D) = N' / (S' D')` be two such forms
//! with `D = prod b^(k_b)` and `D' = prod b^(k'_b)`. Then `N S' D' = N' S D`.
//! Since bases are pairwise non-associate primes of `Z[x]` that do not divide
//! nonzero integers, comparing the valuations at a base `b` gives
//! `v_b(N) + k'_b = v_b(N') + k_b`. If `k_b > 0` then `v_b(N) = 0` by (1), so
//! `k'_b = v_b(N') + k_b > 0`, hence `v_b(N') = 0` and `k'_b = k_b`; the same
//! holds with the roles exchanged, so `D = D'`. Then `N S' = N' S`; taking
//! contents (multiplicative by Gauss's lemma) gives
//! `c(N) S' = c(N') S`, and (2) gives `S | S'` and `S' | S`, so `S = S'` and
//! `N = N'`.
//!
//! Symbolica's canonical factorized form of the same function (primitive
//! numerator with positive leading coefficient, signed scalar numerator,
//! positive scalar denominator, coprime scalars, reduced irreducible bases
//! with positive leading coefficients) is this form with the content and sign
//! of `num` moved into the scalar numerator; [`Converter::atom`] builds it that
//! way, so a row converted here and the generic exact row are the same
//! expression. Only the order of the denominator factors may differ, which
//! the expression's product normalization removes.
//!
//! What is checked and what is assumed: a base is checked to be primitive
//! with a positive leading coefficient and positive degree, and the factors
//! of a denominator to multiply back to it. That the factors are irreducible
//! is Symbolica's factorization, as it is for the generic rows
//! (`Coefficient::from_num_den`), and is not checked. The arithmetic below
//! does not use it: with a reducible base every value is still the exact
//! sum. Only the uniqueness of the form, and with it the identity of the
//! expression with the generic row, rests on it.
//!
//! # Arithmetic
//!
//! A row entry `sum_e c_e v_e` is formed over the least common denominator
//! of its unreduced products and reduced once: every base of that
//! denominator is divided out of the numerator while it divides it, and the
//! integer gcd of the scale and the numerator's content is removed. Each
//! division is exact over `Z` (a primitive base divides an integer polynomial
//! in `Z[x]` exactly when it does in `Q[x]`, by Gauss's lemma) and is
//! attempted only after a one-sided modular filter: if a base divides the
//! numerator, the images modulo a prime satisfy the same identity, so a
//! nonzero modular remainder by the monic image of the base proves that it
//! does not. The result satisfies (1) and (2) and is therefore the unique
//! form of the exact sum, whatever the order of the products. The least
//! common scale is built from the widest scale of the products, with an lcm
//! only for a scale that does not divide it already, and the content gcd
//! starts from the narrowest coefficient: both are the same integers
//! whichever way they are computed.
//!
//! # Coefficients
//!
//! A replay specializes and factors the denominators of its local
//! coefficients first ([`factored`]): each distinct primitive denominator
//! once, its factorization checked by multiplying it back. Backward rows
//! then make each coefficient's value ([`made`]) when an edge first reads
//! it and release it after its last edge ([`backward`]), so only the values
//! between their first and last use are held; forward rows read every
//! coefficient from every root and make them all first.
use super::compact::{NONE, Polynomial, Shape};
use crate::native::coefficient::Coefficient;
use crate::native::parallel::Workers;
use crate::{Error, Result, RunContext};
use rug::{Assign, Integer as Int};
use std::sync::Arc;
use symbolica::domains::factorized_rational_polynomial::{
    FactorizedRationalPolynomial, FromNumeratorAndFactorizedDenominator,
};
use symbolica::domains::integer::{Integer, MultiPrecisionInteger};
use symbolica::poly::PolyVariable;
use symbolica::prelude::*;

/// The prime of the divisibility filter: the largest below `2^32`.
const FILTER_PRIME: u64 = 4_294_967_291;

/// A dense polynomial in `Z[x]`, coefficients from `x^0` up, without
/// trailing zeros; zero has none.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub(super) struct Poly(pub(super) Vec<Int>);

impl Poly {
    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    fn degree(&self) -> usize {
        self.0.len().saturating_sub(1)
    }

    pub(super) fn trim(&mut self) {
        while self.0.last().is_some_and(|c| *c == 0) {
            self.0.pop();
        }
    }

    fn is_constant(&self) -> bool {
        self.0.len() <= 1
    }
}

/// `out += a * b`, with `out` long enough.
fn add_product(out: &mut [Int], a: &[Int], b: &[Int]) {
    for (i, x) in a.iter().enumerate() {
        if *x == 0 {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
}

fn mul(a: &Poly, b: &Poly) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::default();
    }
    let mut out = vec![Int::new(); a.0.len() + b.0.len() - 1];
    add_product(&mut out, &a.0, &b.0);
    let mut out = Poly(out);
    out.trim();
    out
}

/// The residue of `value` modulo [`FILTER_PRIME`], in `0..FILTER_PRIME`.
fn residue(value: &Int) -> u64 {
    // GMP's `fdiv_ui` returns the nonnegative remainder.
    u64::from(value.mod_u(FILTER_PRIME as u32))
}

fn mul_mod(a: u64, b: u64) -> u64 {
    a * b % FILTER_PRIME
}

fn inverse_mod(a: u64) -> u64 {
    // Fermat: `a^(p - 2)` for `a` nonzero modulo the prime `p`.
    let (mut base, mut exponent, mut out) = (a, FILTER_PRIME - 2, 1u64);
    while exponent > 0 {
        if exponent & 1 == 1 {
            out = mul_mod(out, base);
        }
        base = mul_mod(base, base);
        exponent >>= 1;
    }
    out
}

/// A base: a primitive irreducible polynomial of positive degree with a
/// positive leading coefficient.
#[derive(Debug)]
struct Base {
    poly: Poly,
    /// The image modulo [`FILTER_PRIME`] made monic, without its leading
    /// one, or `None` when the leading coefficient vanishes there.
    monic: Option<Vec<u64>>,
}

/// The bases of a replay's coefficients, each once.
#[derive(Debug, Default)]
pub(super) struct Table {
    bases: Vec<Base>,
    index: ahash::HashMap<Poly, u32>,
}

impl Table {
    /// The index of `poly`, which must be primitive with a positive leading
    /// coefficient and positive degree; `None` otherwise.
    fn insert(&mut self, poly: Poly) -> Option<u32> {
        if let Some(&b) = self.index.get(&poly) {
            return Some(b);
        }
        if poly.is_constant() || *poly.0.last()? <= 0 {
            return None;
        }
        let mut content = Int::new();
        for c in &poly.0 {
            content.gcd_mut(c);
        }
        if content != 1 {
            return None;
        }
        let image = poly.0.iter().map(residue).collect::<Vec<_>>();
        let lead = *image.last()?;
        let monic = (lead != 0).then(|| {
            let inverse = inverse_mod(lead);
            image[..image.len() - 1]
                .iter()
                .map(|c| mul_mod(*c, inverse))
                .collect()
        });
        let b = u32::try_from(self.bases.len()).ok()?;
        self.bases.push(Base {
            poly: poly.clone(),
            monic,
        });
        self.index.insert(poly, b);
        Some(b)
    }

    pub(super) fn len(&self) -> usize {
        self.bases.len()
    }
}

/// A value in the unique form of the module documentation; zero has an
/// empty numerator.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Value {
    num: Poly,
    scale: Int,
    /// Bases and their positive powers, by increasing base.
    den: Vec<(u32, u32)>,
}

impl Value {
    pub(super) fn one() -> Self {
        Self {
            num: Poly(vec![Int::from(1)]),
            scale: Int::from(1),
            den: Vec::new(),
        }
    }

    pub(super) fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    fn is_scalar(&self) -> bool {
        self.num.is_constant() && self.den.is_empty()
    }
}

fn to_rug(c: &Integer) -> Int {
    match c {
        Integer::Single(v) => Int::from(*v),
        Integer::Double(v) => Int::from(v.get()),
        Integer::Large(v) => v.as_raw().clone(),
    }
}

fn from_rug(c: Int) -> Integer {
    Integer::from(MultiPrecisionInteger::from_raw(c))
}

/// The dense coefficients of `polynomial` in its `variable`, or `None` if
/// another variable occurs.
fn dense(polynomial: &Polynomial, variable: Option<usize>) -> Option<Poly> {
    let mut out = Poly(
        crate::native::modular_replay::dense(polynomial, variable)?
            .iter()
            .map(to_rug)
            .collect(),
    );
    out.trim();
    Some(out)
}

/// The single variable that occurs in `coefficients`: `Ok(None)` if they are
/// all constant, `Err(())` if more than one occurs.
pub(super) fn active_variable(
    coefficients: &[Coefficient],
) -> std::result::Result<Option<usize>, ()> {
    let mut active = None;
    for c in coefficients {
        let value = c.as_rational();
        for polynomial in
            std::iter::once(&value.numerator).chain(value.denominators.iter().map(|(b, _)| b))
        {
            if polynomial.nvars() == 0 {
                continue;
            }
            for exponents in polynomial.exponents_iter() {
                for (index, &e) in exponents.iter().enumerate() {
                    if e != 0 && *active.get_or_insert(index) != index {
                        return Err(());
                    }
                }
            }
        }
    }
    Ok(active)
}

/// The values of canonical coefficients in `variable`, with their bases in a
/// new table; `None` if a coefficient is not of the expected form, in which
/// case the generic arithmetic must replay.
pub(super) fn values(
    coefficients: &[Coefficient],
    variable: Option<usize>,
) -> Option<(Table, Vec<Value>)> {
    let mut table = Table::default();
    let mut ws = Workspace::default();
    let mut out = Vec::with_capacity(coefficients.len());
    for c in coefficients {
        let value = c.as_rational();
        if value.is_zero() {
            out.push(Value::default());
            continue;
        }
        let mut num = dense(&value.numerator, variable)?;
        let factor = to_rug(&value.numer_coeff);
        if factor != 1 {
            for c in &mut num.0 {
                *c *= &factor;
            }
        }
        let scale = to_rug(&value.denom_coeff);
        if scale <= 0 {
            return None;
        }
        let mut den = Vec::with_capacity(value.denominators.len());
        for (base, power) in &value.denominators {
            let b = table.insert(dense(base, variable)?)?;
            den.push((b, u32::try_from(*power).ok()?));
        }
        den.sort_unstable();
        if den.windows(2).any(|w| w[0].0 == w[1].0) {
            return None;
        }
        // Canonical coefficients are reduced already; reducing again
        // establishes the invariants without relying on it.
        out.push(reduce(&table, &mut ws, num, scale, den).unwrap_or_default());
    }
    Some((table, out))
}

/// Coefficients evaluated or densified per shared work item.
const CHUNK: usize = 256;

/// An unreduced fraction of integer polynomials in the active variable.
pub(super) struct Fraction {
    pub(super) num: Poly,
    pub(super) den: Poly,
}

fn constant(c: Int) -> Poly {
    let mut p = Poly(vec![c]);
    p.trim();
    p
}

fn power(p: &Poly, k: u32) -> Poly {
    let mut out = constant(Int::from(1));
    for _ in 0..k {
        out = mul(&out, p);
    }
    out
}

/// Dense fractions of a declined modular attempt, in its one variable.
pub(super) fn densified(fractions: Vec<crate::native::modular_replay::Fraction>) -> Vec<Fraction> {
    fractions
        .into_iter()
        .map(|f| {
            let mut num = Poly(f.numerator.iter().map(to_rug).collect());
            let mut den = Poly(f.denominator.iter().map(to_rug).collect());
            num.trim();
            den.trim();
            Fraction { num, den }
        })
        .collect()
}

/// `num / den` as `num' / (scale * primitive)` with `scale > 0` and
/// `primitive` the primitive part of `den` with a positive leading
/// coefficient; `den` is nonzero.
pub(super) fn normalized(f: Fraction) -> (Poly, Int, Poly) {
    let Fraction { mut num, den } = f;
    let mut content = Int::new();
    for c in &den.0 {
        content.gcd_mut(c);
    }
    if *den.0.last().expect("nonzero denominator") < 0 {
        content = -content;
    }
    let primitive = Poly(
        den.0
            .iter()
            .map(|c| Int::from(c.div_exact_ref(&content)))
            .collect(),
    );
    if content < 0 {
        content = -content;
        for c in &mut num.0 {
            *c = -std::mem::take(c);
        }
    }
    (num, content, primitive)
}

/// Marks a constant primitive denominator, which has no bases.
const CONSTANT: u32 = u32::MAX;

/// Distinct primitive denominators of a replay's coefficients and their
/// bases in a table.
#[derive(Default)]
pub(super) struct Denominators {
    index: ahash::HashMap<Poly, u32>,
    distinct: Vec<Poly>,
    bases: Vec<Vec<(u32, u32)>>,
}

impl Denominators {
    /// The identifier of `primitive`, or [`CONSTANT`].
    pub(super) fn insert(&mut self, primitive: Poly) -> u32 {
        if primitive.is_constant() {
            return CONSTANT;
        }
        if let Some(&id) = self.index.get(&primitive) {
            return id;
        }
        let id = self.distinct.len() as u32;
        self.distinct.push(primitive.clone());
        self.index.insert(primitive, id);
        id
    }

    /// Factor every distinct denominator into a new table, shared with
    /// `workers`; `None` unless each factors into bases exactly.
    pub(super) fn factor(
        &mut self,
        variables: &Arc<Vec<PolyVariable>>,
        workers: Workers<'_>,
        context: &RunContext,
    ) -> Result<Option<Table>> {
        let chunks = self.distinct.chunks(16).collect::<Vec<_>>();
        let factored = workers.map(&chunks, |chunk| -> Result<Option<Vec<Vec<(Poly, u32)>>>> {
            context.cancellation.check()?;
            // Variables of the chunk's own, as specialization gives each
            // helper.
            let variables = Arc::new(variables.as_ref().clone());
            Ok(chunk.iter().map(|p| factor(p, &variables)).collect())
        });
        let mut table = Table::default();
        self.bases.clear();
        for chunk in factored {
            let Some(chunk) = chunk? else {
                return Ok(None);
            };
            for factors in chunk {
                let mut bases: Vec<(u32, u32)> = Vec::with_capacity(factors.len());
                for (f, m) in factors {
                    let Some(b) = table.insert(f) else {
                        return Ok(None);
                    };
                    match bases.iter_mut().find(|(c, _)| *c == b) {
                        Some((_, k)) => *k += m,
                        None => bases.push((b, m)),
                    }
                }
                bases.sort_unstable();
                self.bases.push(bases);
            }
        }
        // The distinct polynomials are no longer needed.
        self.index = Default::default();
        self.distinct = Vec::new();
        Ok(Some(table))
    }

    fn bases(&self, id: u32) -> Vec<(u32, u32)> {
        if id == CONSTANT {
            Vec::new()
        } else {
            self.bases[id as usize].clone()
        }
    }
}

/// The value of a normalized fraction whose primitive denominator has the
/// factored identifier `id`.
pub(super) fn value_of(
    table: &Table,
    denominators: &Denominators,
    ws: &mut Workspace,
    (num, scale, id): (Poly, Int, u32),
) -> Value {
    reduce(table, ws, num, scale, denominators.bases(id)).unwrap_or_default()
}

/// The values of `fractions` (nonzero denominators) over a table of the
/// bases of their denominators, factoring each distinct primitive
/// denominator once with `variables`; `None` if a factorization is not a
/// product of bases (which the generic arithmetic would then handle).
///
/// A denominator `D = c D'` with `D'` primitive with a positive leading
/// coefficient factors as `D' = prod f^m` into primitive irreducible `f`
/// with positive leading coefficients; the product is checked exactly.
pub(super) fn values_of(
    fractions: Vec<Fraction>,
    variables: &Arc<Vec<PolyVariable>>,
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Option<(Table, Vec<Value>)>> {
    let mut denominators = Denominators::default();
    let parts = fractions
        .into_iter()
        .map(|f| {
            let (num, scale, primitive) = normalized(f);
            (num, scale, denominators.insert(primitive))
        })
        .collect::<Vec<_>>();
    let Some(table) = denominators.factor(variables, workers, context)? else {
        return Ok(None);
    };
    let mut parts = parts.into_iter();
    let chunks = std::iter::from_fn(|| {
        let chunk = parts.by_ref().take(CHUNK).collect::<Vec<_>>();
        (!chunk.is_empty()).then(|| std::sync::Mutex::new(Some(chunk)))
    })
    .collect::<Vec<_>>();
    let (table_ref, denominators_ref) = (&table, &denominators);
    let reduced = workers.map(&chunks, |chunk| -> Result<Vec<Value>> {
        context.cancellation.check()?;
        let chunk = chunk
            .lock()
            .map_err(|_| Error::Reduction("poisoned coefficient chunk".into()))?
            .take()
            .expect("each chunk is reduced once");
        let mut ws = Workspace::default();
        Ok(chunk
            .into_iter()
            .map(|part| value_of(table_ref, denominators_ref, &mut ws, part))
            .collect())
    });
    let mut out = Vec::new();
    for chunk in reduced {
        out.extend(chunk?);
    }
    Ok(Some((table, out)))
}

/// The table of the bases of primitive denominators given by chunk (each
/// distinct one of a chunk once, and its index for each coefficient of the
/// chunk), and the factored identifier of each coefficient's denominator,
/// factoring each distinct one once as [`values_of`] does; `None` if a
/// factorization is not a product of bases.
#[allow(clippy::type_complexity)]
pub(super) fn factored(
    chunks: Vec<(Vec<Poly>, Vec<u32>)>,
    variables: &Arc<Vec<PolyVariable>>,
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Option<(Table, Denominators, Vec<u32>)>> {
    let mut denominators = Denominators::default();
    let mut ids = Vec::with_capacity(chunks.iter().map(|(_, local)| local.len()).sum());
    for (distinct, local) in chunks {
        let global = distinct
            .into_iter()
            .map(|p| denominators.insert(p))
            .collect::<Vec<_>>();
        ids.extend(local.iter().map(|l| global[*l as usize]));
    }
    let Some(table) = denominators.factor(variables, workers, context)? else {
        return Ok(None);
    };
    Ok(Some((table, denominators, ids)))
}

/// The value of `fraction`, whose primitive denominator (as
/// [`normalized`] makes it) has the factored identifier `id`.
pub(super) fn made(
    table: &Table,
    denominators: &Denominators,
    ws: &mut Workspace,
    id: u32,
    fraction: Fraction,
) -> Value {
    let (num, scale, _) = normalized(fraction);
    value_of(table, denominators, ws, (num, scale, id))
}

/// The irreducible factors and multiplicities of a primitive `polynomial`
/// with a positive leading coefficient, each with a positive leading
/// coefficient, by degree and then coefficients; `None` unless they
/// multiply back to it exactly.
///
/// Symbolica lists the factors of one polynomial in an order that varies
/// between calls. The order here makes the numbering of a table's bases a
/// function of its denominators. No value depends on that numbering.
fn factor(polynomial: &Poly, variables: &Arc<Vec<PolyVariable>>) -> Option<Vec<(Poly, u32)>> {
    let mut sparse = Polynomial::new(&Z, Some(polynomial.0.len()), variables.clone());
    for (k, c) in polynomial.0.iter().enumerate() {
        if *c != 0 {
            sparse.append_monomial(from_rug(c.clone()), &[u16::try_from(k).ok()?]);
        }
    }
    let mut check = constant(Int::from(1));
    let mut out = Vec::new();
    for (f, m) in sparse.factor() {
        if f.is_constant() {
            continue;
        }
        let mut dense = dense(&f, Some(0))?;
        if *dense.0.last()? < 0 {
            for c in &mut dense.0 {
                *c = -std::mem::take(c);
            }
        }
        let m = u32::try_from(m).ok()?;
        check = mul(&check, &power(&dense, m));
        out.push((dense, m));
    }
    out.sort_by(|(a, _), (b, _)| a.0.len().cmp(&b.0.len()).then_with(|| a.0.cmp(&b.0)));
    (check == *polynomial).then_some(out)
}

/// Reusable buffers and cached base powers of one thread.
#[derive(Default)]
pub(super) struct Workspace {
    powers: ahash::HashMap<(u32, u32), Poly>,
    image: Vec<u64>,
    /// A scratch integer for products with a cofactor.
    product: Int,
}

impl Workspace {
    fn power(&mut self, table: &Table, base: u32, exponent: u32) -> &Poly {
        if !self.powers.contains_key(&(base, exponent)) {
            let poly = &table.bases[base as usize].poly;
            let mut p = poly.clone();
            for _ in 1..exponent {
                p = mul(&p, poly);
            }
            self.powers.insert((base, exponent), p);
        }
        &self.powers[&(base, exponent)]
    }
}

/// Whether `base` certainly does not divide the polynomial with residues
/// `image` (see the module documentation).
fn certainly_not_divisible(base: &Base, image: &[u64]) -> bool {
    let Some(monic) = &base.monic else {
        return false;
    };
    let k = monic.len();
    if image.len() <= k {
        // A nonzero image of lower degree is its own remainder; a zero
        // image proves nothing.
        return image.iter().any(|c| *c != 0);
    }
    let mut r = image.to_vec();
    for top in (k..r.len()).rev() {
        let q = r[top];
        if q == 0 {
            continue;
        }
        for (j, m) in monic.iter().enumerate() {
            let i = top - k + j;
            r[i] = (r[i] + FILTER_PRIME - mul_mod(q, *m)) % FILTER_PRIME;
        }
    }
    r[..k].iter().any(|c| *c != 0)
}

/// `n / b` if `b` divides `n` exactly in `Z[x]`; `n` is nonzero.
fn exact_quotient(n: &Poly, b: &Poly) -> Option<Poly> {
    let (d, k) = (n.degree(), b.degree());
    if d < k {
        return None;
    }
    let lead = &b.0[k];
    let unit = *lead == 1;
    let mut r = n.0.clone();
    let mut q = vec![Int::new(); d - k + 1];
    for i in (0..=d - k).rev() {
        let top = std::mem::take(&mut r[i + k]);
        if top == 0 {
            continue;
        }
        let quotient = if unit {
            top
        } else {
            if !top.is_divisible(lead) {
                return None;
            }
            top.div_exact(lead)
        };
        for j in 0..k {
            r[i + j] -= &quotient * &b.0[j];
        }
        q[i] = quotient;
    }
    if r[..k].iter().any(|c| *c != 0) {
        return None;
    }
    let mut q = Poly(q);
    q.trim();
    Some(q)
}

/// Reduce `num / (scale * prod den)` into the unique form; `None` if zero.
fn reduce(
    table: &Table,
    ws: &mut Workspace,
    mut num: Poly,
    mut scale: Int,
    mut den: Vec<(u32, u32)>,
) -> Option<Value> {
    num.trim();
    if num.is_zero() {
        return None;
    }
    if !den.is_empty() && !num.is_constant() {
        let mut image = std::mem::take(&mut ws.image);
        image.clear();
        image.extend(num.0.iter().map(residue));
        for (b, k) in den.iter_mut() {
            let base = &table.bases[*b as usize];
            while *k > 0 && num.degree() >= base.poly.degree() {
                if certainly_not_divisible(base, &image) {
                    break;
                }
                let Some(q) = exact_quotient(&num, &base.poly) else {
                    break;
                };
                num = q;
                *k -= 1;
                image.clear();
                image.extend(num.0.iter().map(residue));
            }
        }
        ws.image = image;
        den.retain(|(_, k)| *k > 0);
    }
    if scale != 1 {
        // The narrowest coefficient first: its gcd with the scale is the
        // cheapest, and often one already.
        let narrowest = num
            .0
            .iter()
            .filter(|c| **c != 0)
            .min_by_key(|c| c.significant_bits())
            .expect("a nonzero numerator");
        let mut g = Int::from(scale.gcd_ref(narrowest));
        for c in &num.0 {
            if g == 1 {
                break;
            }
            if *c != 0 {
                g.gcd_mut(c);
            }
        }
        if g != 1 {
            for c in &mut num.0 {
                c.div_exact_mut(&g);
            }
            scale.div_exact_mut(&g);
        }
    }
    Some(Value { num, scale, den })
}

/// Bases and powers of `a` and `b` together, adding shared powers.
fn merged(a: &[(u32, u32)], b: &[(u32, u32)], out: &mut Vec<(u32, u32)>) {
    out.clear();
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        match (a.get(i), b.get(j)) {
            (Some(x), Some(y)) if x.0 == y.0 => {
                out.push((x.0, x.1 + y.1));
                i += 1;
                j += 1;
            }
            (Some(x), Some(y)) if x.0 < y.0 => {
                out.push(*x);
                i += 1;
            }
            (Some(x), None) => {
                out.push(*x);
                i += 1;
            }
            (_, Some(y)) => {
                out.push(*y);
                j += 1;
            }
            (None, None) => unreachable!(),
        }
    }
}

/// One denominator signature of a sum and the numerators over it.
struct Group {
    den: Vec<(u32, u32)>,
    num: Vec<Int>,
}

/// The scale of a product of two values.
enum Scale<'a> {
    /// The product is zero.
    Zero,
    One,
    /// The scale of one factor, the other's being one.
    Of(&'a Int),
    Product(Int),
}

impl<'a> Scale<'a> {
    fn of(c: &'a Value, v: &'a Value) -> Self {
        if c.is_zero() || v.is_zero() {
            return Self::Zero;
        }
        match (c.scale == 1, v.scale == 1) {
            (true, true) => Self::One,
            (true, false) => Self::Of(&v.scale),
            (false, true) => Self::Of(&c.scale),
            (false, false) => Self::Product(Int::from(&c.scale * &v.scale)),
        }
    }

    /// The scale unless it is one (or the product zero).
    fn above_one(&self) -> Option<&Int> {
        match self {
            Self::Of(s) => Some(s),
            Self::Product(s) => Some(s),
            Self::Zero | Self::One => None,
        }
    }
}

/// The reduced value of `sum_e c_e * v_e`, `None` if zero.
pub(super) fn sum_products(
    table: &Table,
    ws: &mut Workspace,
    terms: &[(&Value, &Value)],
) -> Option<Value> {
    let scales = terms
        .iter()
        .map(|(c, v)| Scale::of(c, v))
        .collect::<Vec<_>>();
    if scales.iter().all(|s| matches!(s, Scale::Zero)) {
        return None;
    }
    // The least common scale of the products, from the widest one: an lcm
    // only for a scale that does not divide it already.
    let mut scale = scales
        .iter()
        .filter_map(Scale::above_one)
        .max_by_key(|s| s.significant_bits())
        .cloned()
        .unwrap_or_else(|| Int::from(1));
    for s in scales.iter().filter_map(Scale::above_one) {
        if *s != scale && !scale.is_divisible(s) {
            scale.lcm_mut(s);
        }
    }
    // Numerators over the least common scale, grouped by denominator.
    let mut groups: Vec<Group> = Vec::new();
    let mut den = Vec::new();
    for ((c, v), s) in terms.iter().zip(&scales) {
        if matches!(s, Scale::Zero) {
            continue;
        }
        merged(&c.den, &v.den, &mut den);
        let g = match groups.iter().position(|g| g.den == den) {
            Some(g) => g,
            None => {
                groups.push(Group {
                    den: den.clone(),
                    num: Vec::new(),
                });
                groups.len() - 1
            }
        };
        let group = &mut groups[g];
        let length = c.num.0.len() + v.num.0.len() - 1;
        if group.num.len() < length {
            group.num.resize(length, Int::new());
        }
        // The cofactor `scale / s`, unless it is one.
        let quotient;
        let cofactor = match s.above_one() {
            None => (scale != 1).then_some(&scale),
            Some(s) if *s == scale => None,
            Some(s) => {
                quotient = Int::from(scale.div_exact_ref(s));
                Some(&quotient)
            }
        };
        match (cofactor, c.is_scalar(), v.is_scalar()) {
            (None, true, _) => {
                for (o, y) in group.num.iter_mut().zip(&v.num.0) {
                    *o += &c.num.0[0] * y;
                }
            }
            (None, _, true) => {
                for (o, x) in group.num.iter_mut().zip(&c.num.0) {
                    *o += x * &v.num.0[0];
                }
            }
            (None, _, _) => add_product(&mut group.num, &c.num.0, &v.num.0),
            (Some(f), true, _) => {
                ws.product.assign(&c.num.0[0] * f);
                for (o, y) in group.num.iter_mut().zip(&v.num.0) {
                    *o += &ws.product * y;
                }
            }
            (Some(f), _, _) => {
                let (short, long) = if c.num.0.len() <= v.num.0.len() {
                    (&c.num, &v.num)
                } else {
                    (&v.num, &c.num)
                };
                for (i, x) in short.0.iter().enumerate() {
                    if *x == 0 {
                        continue;
                    }
                    ws.product.assign(x * f);
                    for (o, y) in group.num[i..].iter_mut().zip(&long.0) {
                        *o += &ws.product * y;
                    }
                }
            }
        }
    }
    if groups.is_empty() {
        return None;
    }
    // The least common denominator and the numerator over it.
    let mut common: Vec<(u32, u32)> = Vec::new();
    for g in &groups {
        let mut out = Vec::with_capacity(common.len() + g.den.len());
        let (mut i, mut j) = (0, 0);
        while i < common.len() || j < g.den.len() {
            match (common.get(i), g.den.get(j)) {
                (Some(x), Some(y)) if x.0 == y.0 => {
                    out.push((x.0, x.1.max(y.1)));
                    i += 1;
                    j += 1;
                }
                (Some(x), Some(y)) if x.0 < y.0 => {
                    out.push(*x);
                    i += 1;
                }
                (Some(x), None) => {
                    out.push(*x);
                    i += 1;
                }
                (_, Some(y)) => {
                    out.push(*y);
                    j += 1;
                }
                (None, None) => unreachable!(),
            }
        }
        common = out;
    }
    let num = if groups.len() == 1 {
        let mut num = Poly(groups.pop().expect("one group").num);
        num.trim();
        num
    } else {
        let mut num: Vec<Int> = Vec::new();
        for g in groups {
            let mut part = Poly(g.num);
            part.trim();
            if part.is_zero() {
                continue;
            }
            for (b, k) in &common {
                let own = g.den.iter().find(|(c, _)| c == b).map_or(0, |(_, p)| *p);
                if *k > own {
                    part = mul(&part, ws.power(table, *b, k - own));
                }
            }
            if num.len() < part.0.len() {
                num.resize(part.0.len(), Int::new());
            }
            for (o, x) in num.iter_mut().zip(part.0) {
                *o += x;
            }
        }
        let mut num = Poly(num);
        num.trim();
        num
    };
    reduce(table, ws, num, scale, common)
}

/// [`backward`] on values already made.
pub(super) fn backward_values(
    shape: &Shape,
    table: &Table,
    values: Vec<Value>,
    roots: &[u32],
    context: &RunContext,
) -> Result<Vec<Vec<(u32, Value)>>> {
    let count = values.len();
    let mut values = values.into_iter().map(Some).collect::<Vec<_>>();
    backward(
        shape,
        table,
        count,
        |_, c| values[c].take().expect("each coefficient is made once"),
        roots,
        context,
    )
}

/// Backward substitution in one variable: as [`super::compact::backward`],
/// every retained rank once, children first, each released after its last
/// use. Rows of the retained `roots`, in their order.
///
/// The value of each of the `count` local coefficients is made by `make`
/// when an edge first reads it, once, and released after its last edge, so
/// only the coefficients between their first and last use are held.
pub(super) fn backward(
    shape: &Shape,
    table: &Table,
    count: usize,
    mut make: impl FnMut(&mut Workspace, usize) -> Value,
    roots: &[u32],
    context: &RunContext,
) -> Result<Vec<Vec<(u32, Value)>>> {
    let ranks = shape.nodes.len();
    let mut uses = vec![0u32; ranks];
    for &root in roots {
        uses[root as usize] += 1;
    }
    for &child in &shape.children {
        uses[child as usize] += 1;
    }
    let mut left = vec![0u32; count];
    for &c in &shape.coefficient {
        left[c as usize] += 1;
    }
    // A coefficient is absent before its first edge and after its last.
    let mut coefficients: Vec<Option<Value>> = Vec::with_capacity(count);
    coefficients.resize_with(count, || None);
    let mut rows: Vec<Option<Vec<(u32, Value)>>> = Vec::with_capacity(ranks);
    rows.resize_with(ranks, || None);
    let mut ws = Workspace::default();
    let mut terms = Vec::<(u32, u32, u32, u32)>::new();
    for r in 0..ranks as u32 {
        context.cancellation.check()?;
        let terminal = shape.terminal[r as usize];
        let row = if terminal != NONE {
            vec![(terminal, Value::one())]
        } else {
            terms.clear();
            for e in shape.edges(r) {
                let local = shape.coefficient[e] as usize;
                if coefficients[local].is_none() {
                    // The first edge that reads it: its remaining uses
                    // include this one, so it was never released.
                    debug_assert!(left[local] > 0);
                    coefficients[local] = Some(make(&mut ws, local));
                }
            }
            for e in shape.edges(r) {
                let child = shape.children[e];
                let row = rows[child as usize].as_ref().expect("child expanded first");
                for (i, (t, _)) in row.iter().enumerate() {
                    terms.push((*t, shape.coefficient[e], child, i as u32));
                }
            }
            terms.sort_unstable();
            let mut out = Vec::new();
            let mut start = 0;
            while start < terms.len() {
                let t = terms[start].0;
                let end = start + terms[start..].partition_point(|x| x.0 == t);
                let pairs = terms[start..end]
                    .iter()
                    .map(|&(_, c, child, i)| {
                        let coefficient = coefficients[c as usize]
                            .as_ref()
                            .expect("read before its last edge");
                        let row = rows[child as usize].as_ref().expect("child alive");
                        (coefficient, &row[i as usize].1)
                    })
                    .collect::<Vec<_>>();
                if let Some(value) = sum_products(table, &mut ws, &pairs) {
                    out.push((t, value));
                }
                start = end;
            }
            for e in shape.edges(r) {
                let child = shape.children[e] as usize;
                let local = shape.coefficient[e] as usize;
                left[local] -= 1;
                if left[local] == 0 {
                    coefficients[local] = None;
                }
                uses[child] -= 1;
                if uses[child] == 0 {
                    rows[child] = None;
                }
            }
            out
        };
        rows[r as usize] = Some(row);
    }
    Ok(roots
        .iter()
        .map(|r| rows[*r as usize].take().unwrap_or_default())
        .collect())
}

/// Forward substitution of one root in one variable, as
/// [`super::compact::forward`]: pending ranks from the root down, each
/// finished once every parent has contributed. `pending` holds an empty list
/// per rank and is left so.
fn forward(
    shape: &Shape,
    table: &Table,
    coefficients: &[Value],
    root: u32,
    ws: &mut Workspace,
    pending: &mut [Vec<(u32, u32)>],
    context: &RunContext,
) -> Result<Vec<(u32, Value)>> {
    context.cancellation.check()?;
    // Finished values of rule ranks, referenced by pending products.
    let mut finished: Vec<Value> = vec![Value::one()];
    let one = Value::one();
    pending[root as usize].push((0, NONE));
    let mut out = Vec::new();
    for r in (0..=root).rev() {
        if pending[r as usize].is_empty() {
            continue;
        }
        context.cancellation.check()?;
        let products = std::mem::take(&mut pending[r as usize]);
        let pairs = products
            .iter()
            .map(|&(f, c)| {
                let coefficient = if c == NONE {
                    &one
                } else {
                    &coefficients[c as usize]
                };
                (coefficient, &finished[f as usize])
            })
            .collect::<Vec<_>>();
        let value = sum_products(table, ws, &pairs);
        drop(pairs);
        let Some(value) = value else {
            continue;
        };
        let terminal = shape.terminal[r as usize];
        if terminal != NONE {
            out.push((terminal, value));
            continue;
        }
        let f = finished.len() as u32;
        finished.push(value);
        for e in shape.edges(r) {
            pending[shape.children[e] as usize].push((f, shape.coefficient[e]));
        }
    }
    out.sort_unstable_by_key(|(t, _)| *t);
    Ok(out)
}

/// Forward rows of `roots`, shared with `workers`; each helper uses its own
/// workspace and pending lists.
pub(super) fn forward_rows(
    shape: &Shape,
    table: &Table,
    coefficients: &[Value],
    roots: &[u32],
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Vec<Vec<(u32, Value)>>> {
    let ranks = shape.nodes.len();
    let state = || {
        let mut pending = Vec::with_capacity(ranks);
        pending.resize_with(ranks, Vec::new);
        (Workspace::default(), pending)
    };
    let mut owner = state();
    workers
        .map_with(roots, &mut owner, state, |(ws, pending), &root| {
            let row = forward(shape, table, coefficients, root, ws, pending, context);
            if row.is_err() {
                pending.iter_mut().for_each(Vec::clear);
            }
            row
        })
        .into_iter()
        .collect()
}

/// Converts values into the expressions of their canonical factorized
/// forms.
pub(super) struct Converter<'a> {
    table: &'a Table,
    variables: Arc<Vec<PolyVariable>>,
    bases: Vec<Option<Polynomial>>,
}

impl<'a> Converter<'a> {
    /// A converter over `table`, whose polynomials are in the one variable
    /// of `variables` (or none), with a map of its own.
    pub(super) fn new(table: &'a Table, variables: &[PolyVariable]) -> Self {
        Self {
            table,
            variables: Arc::new(variables.to_vec()),
            bases: vec![None; table.len()],
        }
    }

    fn polynomial(&self, p: &Poly) -> Result<Polynomial> {
        let mut out = Polynomial::new(&Z, Some(p.0.len()), self.variables.clone());
        if self.variables.is_empty() {
            return Ok(match p.0.first() {
                Some(c) if *c != 0 => out.constant(from_rug(c.clone())),
                _ => out,
            });
        }
        for (k, c) in p.0.iter().enumerate() {
            if *c != 0 {
                // An exponent is sixteen bits wide.
                let k = u16::try_from(k)
                    .map_err(|_| Error::Limit("replay row degree exceeds 65535".into()))?;
                out.append_monomial(from_rug(c.clone()), &[k]);
            }
        }
        Ok(out)
    }

    /// The expression of `value`, as `rational_atom` of its canonical form.
    pub(super) fn atom(&mut self, value: &Value) -> Result<Atom> {
        let mut dens = Vec::with_capacity(value.den.len() + 1);
        if value.scale != 1 {
            let constant = Polynomial::new(&Z, Some(1), self.variables.clone())
                .constant(from_rug(value.scale.clone()));
            dens.push((constant, 1));
        }
        for &(b, k) in &value.den {
            if self.bases[b as usize].is_none() {
                let p = self.polynomial(&self.table.bases[b as usize].poly)?;
                self.bases[b as usize] = Some(p);
            }
            dens.push((self.bases[b as usize].clone().expect("set"), k as usize));
        }
        // The value is reduced (module documentation), so the factors are
        // kept as they are; Symbolica only moves the scalar parts and signs.
        let rational: FactorizedRationalPolynomial<IntegerRing, u16> =
            FactorizedRationalPolynomial::from_num_den(
                self.polynomial(&value.num)?,
                dens,
                &Z,
                false,
            );
        Ok(crate::native::rational_atom(&rational))
    }
}

/// Rows of values as rows of expressions, shared with `workers`.
pub(super) fn atoms(
    rows: Vec<Vec<(u32, Value)>>,
    table: &Table,
    variables: &[PolyVariable],
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Vec<Vec<(u32, Atom)>>> {
    let rows = rows
        .into_iter()
        .map(|r| std::sync::Mutex::new(Some(r)))
        .collect::<Vec<_>>();
    workers
        .map(&rows, |row| -> Result<Vec<(u32, Atom)>> {
            context.cancellation.check()?;
            let row = row
                .lock()
                .map_err(|_| Error::Reduction("poisoned replay row".into()))?
                .take()
                .expect("each row is converted once");
            let mut converter = Converter::new(table, variables);
            row.into_iter()
                .map(|(t, v)| Ok((t, converter.atom(&v)?)))
                .collect()
        })
        .into_iter()
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::native::coefficient::CoefficientField;

    struct Random(u64);

    impl Random {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn integer(&mut self, bits: u32) -> Int {
            let mut out = Int::new();
            for _ in 0..bits.div_ceil(64) {
                out <<= 64;
                out += self.next();
            }
            out >>= bits.div_ceil(64) * 64 - bits;
            if self.next() & 1 == 1 { -out } else { out }
        }

        fn poly(&mut self, degree: usize, bits: u32) -> Poly {
            let mut p = Poly((0..=degree).map(|_| self.integer(bits)).collect());
            p.trim();
            p
        }
    }

    #[test]
    fn the_filter_never_rejects_a_multiple_and_quotients_are_exact() {
        let mut random = Random(0x5eed);
        let mut table = Table::default();
        let bases = [
            Poly(vec![Int::from(-1), Int::from(1)]),
            Poly(vec![Int::from(-1), Int::from(2)]),
            Poly(vec![Int::from(3), Int::from(160000)]),
            Poly(vec![Int::from(1), Int::from(1), Int::from(1)]),
            // A leading coefficient that vanishes modulo the filter prime.
            Poly(vec![Int::from(1), Int::from(FILTER_PRIME)]),
        ];
        for poly in bases {
            let b = table.insert(poly.clone()).unwrap() as usize;
            for round in 0..200 {
                let q = random.poly(round % 9, 1 + (round as u32 * 37) % 700);
                if q.is_zero() {
                    continue;
                }
                let n = mul(&poly, &q);
                let image = n.0.iter().map(residue).collect::<Vec<_>>();
                assert!(!certainly_not_divisible(&table.bases[b], &image));
                assert_eq!(exact_quotient(&n, &poly), Some(q.clone()));
                // Adding a nonzero remainder of lower degree breaks it.
                let mut off = n.clone();
                off.0[0] += 1;
                off.trim();
                assert_eq!(exact_quotient(&off, &poly), None);
            }
        }
        // Non-primitive, constant or negative bases are not bases.
        assert_eq!(table.insert(Poly(vec![Int::from(2), Int::from(4)])), None);
        assert_eq!(table.insert(Poly(vec![Int::from(5)])), None);
        assert_eq!(table.insert(Poly(vec![Int::from(1), Int::from(-1)])), None);
    }

    fn coefficient(text: &str, variables: &Arc<Vec<PolyVariable>>) -> Coefficient {
        let atom = Atom::parse(text, "univariate_test", Default::default()).unwrap();
        let f: symbolica::domains::rational_polynomial::RationalPolynomial<IntegerRing, u16> = atom
            .try_to_rational_polynomial(&Q, &Z, Some(variables.clone()))
            .unwrap();
        Coefficient::from_num_den(f.numerator, f.denominator)
    }

    #[test]
    fn sums_of_products_equal_the_generic_arithmetic() {
        let x = Atom::parse("x", "univariate_test", Default::default()).unwrap();
        let variables = Arc::new(vec![PolyVariable::Symbol(x.get_symbol().unwrap())]);
        let pool = [
            "1",
            "-5/3",
            "x",
            "x^3-2",
            "1/(x+1)",
            "3/(x+1)^2",
            "(x+1)/(x-1)",
            "(x-1)^2/(x+1)^3",
            "7/(2*x-1)",
            "(4*x-1)/(x^2+x+1)",
            "(x^2+x+1)^2/(160000*x+1)^2",
            "98765432109876543210987654321/(x-1)",
            "-(2*x-1)*(x+1)/(6*(x^2+x+1))",
        ]
        .map(|t| coefficient(t, &variables));
        let field = CoefficientField::new(variables.clone());
        let variable = active_variable(&pool).unwrap();
        let (table, values) = values(&pool, variable).unwrap();
        let mut ws = Workspace::default();
        let mut converter = Converter::new(&table, &variables);
        let mut random = Random(0xfeed);
        for round in 0..400 {
            let n = 1 + round % 9;
            let mut generic = field.zero();
            let mut terms = Vec::new();
            for _ in 0..n {
                let (a, b) = (
                    random.next() as usize % pool.len(),
                    random.next() as usize % pool.len(),
                );
                generic = field.add(&generic, &field.mul(&pool[a], &pool[b]));
                terms.push((a, b));
            }
            // Cancel to zero now and then.
            if round % 7 == 0 {
                let (a, b) = terms[0];
                let minus = field.mul(
                    &coefficient("-1", &variables),
                    &field.mul(&pool[a], &pool[b]),
                );
                generic = field.add(&generic, &minus);
                terms.push((usize::MAX, a));
                terms.push((usize::MAX - 1, b));
            }
            let minus_one = values_of(&coefficient("-1", &variables), &table, variable);
            let mut pairs = Vec::new();
            let mut k = 0;
            while k < terms.len() {
                match terms[k] {
                    (usize::MAX, a) => {
                        // -(pool[a] * pool[b]) as (-pool[a]) * pool[b].
                        let negated =
                            sum_products(&table, &mut ws, &[(&minus_one, &values[a])]).unwrap();
                        let b = terms[k + 1].1;
                        pairs.push((negated, values[b].clone()));
                        k += 2;
                    }
                    (a, b) => {
                        pairs.push((values[a].clone(), values[b].clone()));
                        k += 1;
                    }
                }
            }
            let refs = pairs.iter().map(|(a, b)| (a, b)).collect::<Vec<_>>();
            let sum = sum_products(&table, &mut ws, &refs);
            match sum {
                None => assert!(generic.is_zero(), "round {round}"),
                Some(sum) => assert_eq!(
                    converter.atom(&sum).unwrap(),
                    crate::native::rational_atom(generic.as_rational()),
                    "round {round}"
                ),
            }
        }
    }

    /// `c` as a value over an existing table, which holds its bases.
    fn values_of(c: &Coefficient, table: &Table, variable: Option<usize>) -> Value {
        let (own, mut values) = values(std::slice::from_ref(c), variable).unwrap();
        assert!(own.bases.iter().all(|b| table.index.contains_key(&b.poly)));
        let mut value = values.pop().unwrap();
        for (b, _) in &mut value.den {
            *b = table.index[&own.bases[*b as usize].poly];
        }
        value.den.sort_unstable();
        value
    }
}

#[cfg(test)]
mod differential;
