//! Deductive acceptance of reconstructed rows.
//!
//! Every edge coefficient is split once into atoms: irreducible primitive
//! factors of its numerator and denominator, and the prime-power and
//! residual parts of their integer contents, the integer atoms refined into a
//! pairwise coprime base. A coefficient is then a unit times a product of
//! atoms with signed exponents. Along post-order each node's exact row is
//! written as `row_v = A_v R_v`, with `A_v` a product of atoms with signed
//! exponents and `R_v` a row of integer polynomials: an edge contributes
//! `A_e = a_e A_child` (exponents add, so a numerator atom cancels a
//! denominator atom), the node takes, atom by atom, the smallest
//! exponent over its edges (zero where an edge lacks the atom), and
//! `R_v = sum_e (A_e / A_v) R_child` with every `A_e / A_v` a polynomial.
//! This bounds `deg R_v` exactly and `log2 |R_v|_1` from above (the L1 norm
//! is submultiplicative). At a root, the atoms with positive exponents form
//! `P_t` and those with negative ones `D_t`, so `N_t = P_t R_t` and the exact
//! row is `N_t / D_t`.
//!
//! A candidate row `n / q` (scaled to integer polynomials) then differs from
//! the exact row by `G / (D_t q)` with `G = q N_t - D_t n` in `Z[x]`, whose
//! degree and coefficients are bounded by the row bound. At a point where no
//! reachable edge denominator vanishes modulo `p`, the graph's value is the
//! image of `N_t / D_t`, so agreement there makes `G` vanish. Agreement of
//! every entry, zeros included, at `deg G + 1` distinct points modulo primes
//! whose product exceeds `|G|_1` proves `G = 0`, the row is exact.
use super::*;
use std::sync::{Arc, Mutex};

/// Upper bound of `log2 |n|` (`-inf` for zero), safely rounded up.
pub(in crate::native) fn log2_up(n: &Integer) -> f64 {
    let bits = n.significant_bits();
    if bits == 0 {
        return f64::NEG_INFINITY;
    }
    // |n| < (top + 1) 2^shift with a top of at most 52 bits; `bits` itself
    // bounds `log2 |n|` should the quotient not be a single word.
    let shift = bits.saturating_sub(52);
    let top = if shift == 0 {
        n.abs()
    } else {
        n.abs().quot_rem(&Integer::from(2).pow(shift)).0
    };
    match top {
        // Below 2^53 the quotient is `|n|` itself, exactly.
        Integer::Single(v) if shift == 0 => up((v as f64).log2()).min(bits as f64),
        Integer::Single(v) => up(((v as f64) + 1.0).log2() + shift as f64).min(bits as f64),
        _ => bits as f64,
    }
}

/// `x` rounded up past any floating-point error of one operation.
fn up(x: f64) -> f64 {
    if x.is_infinite() {
        return x;
    }
    x + x.abs() * 1e-12 + 1e-9
}

/// Upper bound of `log2(2^a + 2^b)`.
fn log2_add(a: f64, b: f64) -> f64 {
    let (high, low) = if a >= b { (a, b) } else { (b, a) };
    if low == f64::NEG_INFINITY {
        return high;
    }
    up(high + (1.0 + (low - high).exp2()).log2())
}

/// Upper bound of `log2 |p|_1` of a dense integer polynomial.
pub(super) fn norm_bits(p: &[Integer]) -> f64 {
    let mut sum = Integer::zero();
    for c in p {
        sum += &c.abs();
    }
    log2_up(&sum)
}

fn degree(p: &[Integer]) -> usize {
    p.iter().rposition(|c| !c.is_zero()).unwrap_or(0)
}

/// Primes below 2^12, for splitting integer contents.
fn small_primes() -> &'static [i64] {
    static PRIMES: OnceLock<Vec<i64>> = OnceLock::new();
    PRIMES.get_or_init(|| {
        (2..1i64 << 12)
            .filter(|n| (2..*n).take_while(|d| d * d <= *n).all(|d| n % d != 0))
            .collect()
    })
}

/// The proven size of one root's exact row: `D_t` and, over every leaf,
/// `N_{t,l} = D_t row_{t,l}`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(in crate::native) struct RowBound {
    pub(in crate::native) denominator_degree: usize,
    pub(in crate::native) denominator_bits: f64,
    pub(in crate::native) numerator_degree: usize,
    pub(in crate::native) numerator_bits: f64,
}

/// Atoms of all coefficients: degree and `log2` norm bound per atom, and
/// each coefficient's signed atom exponents (sorted by atom); numerator
/// atoms count positively, denominator atoms negatively.
struct Atoms {
    degree: Vec<usize>,
    bits: Vec<f64>,
    of: Vec<Vec<(u32, i32)>>,
}

/// Splits integer polynomials into atoms, memoized by polynomial. The
/// memo borrows the program's coefficients instead of copying them.
struct Splitter<'a> {
    index: ahash::HashMap<Vec<Integer>, u32>,
    split: ahash::HashMap<&'a [Integer], Vec<(u32, i32)>>,
    variables: Arc<Vec<symbolica::poly::PolyVariable>>,
}

impl<'a> Splitter<'a> {
    /// Sorted atom exponents of a nonzero polynomial, up to its sign;
    /// `None` if an exponent overflows.
    fn split(&mut self, atoms: &mut Atoms, polynomial: &'a [Integer]) -> Option<Vec<(u32, i32)>> {
        let polynomial = &polynomial[..(degree(polynomial) + 1).min(polynomial.len())];
        if let Some(found) = self.split.get(polynomial) {
            return Some(found.clone());
        }
        let mut exponents = ahash::HashMap::<u32, i32>::default();
        let index = &mut self.index;
        let mut overflow = false;
        let mut add = |key: Vec<Integer>, exponent: usize| {
            let id = match index.get(&key) {
                Some(&id) => id,
                None => {
                    let id = index.len() as u32;
                    atoms.degree.push(degree(&key));
                    atoms.bits.push(norm_bits(&key));
                    index.insert(key, id);
                    id
                }
            };
            let slot = exponents.entry(id).or_default();
            match i32::try_from(exponent)
                .ok()
                .and_then(|e| slot.checked_add(e))
            {
                Some(e) => *slot = e,
                None => overflow = true,
            }
        };
        let content = polynomial
            .iter()
            .fold(Integer::zero(), |g, c| g.gcd(c))
            .abs();
        let mut rest = content.clone();
        for &p in small_primes() {
            if rest.is_one() {
                break;
            }
            let p = Integer::from(p);
            let mut e = 0usize;
            loop {
                let (q, r) = rest.quot_rem(&p);
                if !r.is_zero() {
                    break;
                }
                rest = q;
                e += 1;
            }
            if e > 0 {
                add(vec![p], e);
            }
        }
        if !rest.is_one() {
            add(vec![rest], 1);
        }
        if polynomial.len() > 1 {
            let primitive = polynomial
                .iter()
                .map(|c| c.quot_rem(&content).0)
                .collect::<Vec<_>>();
            let mut p = MultivariatePolynomial::<IntegerRing, u16>::new(
                &Z,
                Some(primitive.len()),
                self.variables.clone(),
            );
            for (e, c) in primitive.iter().enumerate() {
                if !c.is_zero() {
                    p.append_monomial(c.clone(), &[e as u16]);
                }
            }
            for (factor, exponent) in p.factor() {
                let mut dense = dense(&factor, Some(0)).expect("univariate factor");
                dense.truncate(degree(&dense) + 1);
                if dense.len() == 1 {
                    // A unit content of the primitive part.
                    debug_assert!(dense[0].abs().is_one());
                    continue;
                }
                if dense.last().unwrap().is_negative() {
                    for c in &mut dense {
                        *c = -c.clone();
                    }
                }
                add(dense, exponent);
            }
        }
        if overflow {
            return None;
        }
        let mut list = exponents.into_iter().collect::<Vec<_>>();
        list.sort_unstable();
        self.split.insert(polynomial, list.clone());
        Some(list)
    }
}

impl Atoms {
    /// The atoms of every coefficient within `atom_budget` bytes of atom table
    /// state; returns `Err(Decline::ProofMemory)` as soon as the live atom
    /// table exceeds `atom_budget` (before factoring remaining coefficients or
    /// refining integer coprime bases), or `Err(Decline::Overflow)` if an
    /// exponent overflows.
    fn new(
        program: &Program,
        fixed: usize,
        max_bytes: usize,
        peak_bytes: &mut usize,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<std::result::Result<Self, Decline>> {
        let entry = std::mem::size_of::<(u32, i32)>();
        let Some(of_header) = program
            .coefficients
            .len()
            .checked_mul(std::mem::size_of::<Vec<(u32, i32)>>())
        else {
            *peak_bytes = usize::MAX;
            return Ok(Err(Decline::ProofMemory));
        };
        let Some(base_live) = fixed.checked_add(of_header) else {
            *peak_bytes = usize::MAX;
            return Ok(Err(Decline::ProofMemory));
        };
        *peak_bytes = (*peak_bytes).max(base_live);
        if base_live > max_bytes {
            return Ok(Err(Decline::ProofMemory));
        }
        let mut atoms = Self {
            degree: Vec::new(),
            bits: Vec::new(),
            of: Vec::with_capacity(program.coefficients.len()),
        };
        let mut splitter = Splitter {
            index: Default::default(),
            split: Default::default(),
            variables: Arc::new(vec![symbolica::poly::PolyVariable::Symbol(symbol!(
                "rustflow_modular_proof::x"
            ))]),
        };
        let mut entry_bytes = 0usize;
        for (k, fraction) in program.coefficients.iter().enumerate() {
            if k & 255 == 255 {
                check()?;
            }
            if fraction.numerator.iter().all(Integer::is_zero) {
                // Zero coefficients contribute no edge.
                atoms.of.push(Vec::new());
                continue;
            }
            let (Some(numerator), Some(denominator)) = (
                splitter.split(&mut atoms, &fraction.numerator),
                splitter.split(&mut atoms, &fraction.denominator),
            ) else {
                return Ok(Err(Decline::Overflow));
            };
            let Some(quotient) = negate(&denominator).and_then(|d| sum(&numerator, &d)) else {
                return Ok(Err(Decline::Overflow));
            };
            entry_bytes = entry_bytes.saturating_add(quotient.capacity().saturating_mul(entry));
            atoms.of.push(quotient);
            let table_bytes = atoms
                .degree
                .capacity()
                .saturating_mul(std::mem::size_of::<usize>())
                .saturating_add(
                    atoms
                        .bits
                        .capacity()
                        .saturating_mul(std::mem::size_of::<f64>()),
                );
            let live = base_live
                .saturating_add(entry_bytes)
                .saturating_add(table_bytes);
            *peak_bytes = (*peak_bytes).max(live);
            if live > max_bytes {
                return Ok(Err(Decline::ProofMemory));
            }
        }
        let Splitter { index, split, .. } = splitter;
        drop(split);
        let integers = index
            .into_iter()
            .filter(|(key, _)| key.len() == 1)
            .map(|(mut key, id)| (id, key.pop().expect("one integer")))
            .collect::<Vec<_>>();
        match atoms.refine_integers(integers, fixed, max_bytes, peak_bytes, check)? {
            Ok(()) => Ok(Ok(atoms)),
            Err(decline) => Ok(Err(decline)),
        }
    }

    /// Bytes held by the atom table.
    fn bytes(&self) -> usize {
        let entry = std::mem::size_of::<(u32, i32)>();
        self.degree.capacity() * std::mem::size_of::<usize>()
            + self.bits.capacity() * std::mem::size_of::<f64>()
            + self
                .of
                .iter()
                .map(|of| of.capacity() * entry + std::mem::size_of::<Vec<(u32, i32)>>())
                .sum::<usize>()
    }

    /// Rewrite the integer atoms over a pairwise coprime base. Integer
    /// contents beyond the small primes are split only into a residual, and
    /// residuals of different coefficients share large primes (values of
    /// the same regulator polynomials); as separate atoms, the node-wise
    /// minimum counts a shared prime once per residual holding it. Over a
    /// coprime base the minimum is taken prime by prime.
    ///
    /// Soundness needs only that every atom is an integer polynomial and
    /// that each coefficient is a unit times its atoms' product: every
    /// decomposition is multiplied back and compared before it is used.
    /// `None` if an exponent overflows (the table is then unusable).
    fn refine_integers(
        &mut self,
        mut integers: Vec<(u32, Integer)>,
        fixed: usize,
        max_bytes: usize,
        peak_bytes: &mut usize,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<std::result::Result<(), Decline>> {
        integers.sort_unstable_by_key(|(id, _)| *id);
        let values = integers.iter().map(|(_, v)| v.clone()).collect::<Vec<_>>();
        let Some((base, decompositions)) = coprime_base(&values, check)? else {
            return Ok(Ok(()));
        };
        let first = self.degree.len() as u32;
        for b in &base {
            self.degree.push(0);
            self.bits.push(norm_bits(std::slice::from_ref(b)));
        }
        let mut live = fixed.saturating_add(self.bytes());
        *peak_bytes = (*peak_bytes).max(live);
        if live > max_bytes {
            return Ok(Err(Decline::ProofMemory));
        }
        let entry = std::mem::size_of::<(u32, i32)>();
        let mut map = ahash::HashMap::<u32, Vec<(u32, i32)>>::default();
        for ((id, _), decomposition) in integers.iter().zip(&decompositions) {
            map.insert(
                *id,
                decomposition
                    .iter()
                    .map(|&(j, k)| (first + j as u32, k))
                    .collect(),
            );
        }
        for (k, of) in self.of.iter_mut().enumerate() {
            if k & 1023 == 1023 {
                check()?;
            }
            if !of.iter().any(|(a, _)| map.contains_key(a)) {
                continue;
            }
            let old_bytes = of.capacity().saturating_mul(entry);
            let mut out = Vec::with_capacity(of.len());
            for &(a, e) in of.iter() {
                match map.get(&a) {
                    Some(parts) => {
                        for &(b, k) in parts {
                            let Some(e) = k.checked_mul(e) else {
                                return Ok(Err(Decline::Overflow));
                            };
                            out.push((b, e));
                        }
                    }
                    None => out.push((a, e)),
                }
            }
            out.sort_unstable();
            let mut merged: Vec<(u32, i32)> = Vec::with_capacity(out.len());
            for (a, e) in out {
                match merged.last_mut() {
                    Some(last) if last.0 == a => {
                        let Some(e) = last.1.checked_add(e) else {
                            return Ok(Err(Decline::Overflow));
                        };
                        last.1 = e;
                    }
                    _ => merged.push((a, e)),
                }
            }
            merged.retain(|(_, e)| *e != 0);
            let new_bytes = merged.capacity().saturating_mul(entry);
            live = live.saturating_sub(old_bytes).saturating_add(new_bytes);
            *peak_bytes = (*peak_bytes).max(live);
            *of = merged;
            if live > max_bytes {
                return Ok(Err(Decline::ProofMemory));
            }
        }
        Ok(Ok(()))
    }

    /// Degree and `log2` norm bound of the atoms with positive (`sign = 1`)
    /// or negative (`sign = -1`) exponents; `None` if the degree overflows.
    fn part(&self, map: &[(u32, i32)], sign: i32) -> Option<(usize, f64)> {
        let (mut degree, mut bits) = (0usize, 0f64);
        for &(a, e) in map {
            let e = e.checked_mul(sign)?;
            if e > 0 {
                degree = degree.checked_add(self.degree[a as usize].checked_mul(e as usize)?)?;
                bits += self.bits[a as usize] * e as f64;
            }
        }
        Some((degree, up(bits)))
    }
}

/// Products of adjacent pairs, the last element carried.
fn pair_products(level: &[Integer]) -> Vec<Integer> {
    level
        .chunks(2)
        .map(|pair| match pair {
            [a, b] => a * b,
            [a] => a.clone(),
            _ => unreachable!(),
        })
        .collect()
}

/// For each of `ys` (each above one), `gcd(y, prod of the others)`: the part
/// of `y` it shares with the others. With `P` the product of all, a
/// remainder tree gives `P mod y^2 = y ((P / y) mod y)`.
fn shared_parts(ys: &[Integer], check: &dyn Fn() -> Result<()>) -> Result<Vec<Integer>> {
    if ys.len() < 2 {
        return Ok(vec![Integer::one(); ys.len()]);
    }
    let mut squares = vec![ys.iter().map(|y| y * y).collect::<Vec<_>>()];
    while squares.last().unwrap().len() > 1 {
        check()?;
        let next = pair_products(squares.last().unwrap());
        squares.push(next);
    }
    let mut product = ys.to_vec();
    while product.len() > 1 {
        check()?;
        product = pair_products(&product);
    }
    // P < prod y^2, so the root remainder is P itself.
    let mut remainders = product;
    for level in squares.iter().rev().skip(1) {
        check()?;
        remainders = level
            .iter()
            .enumerate()
            .map(|(k, modulus)| remainders[k / 2].quot_rem(modulus).1)
            .collect();
    }
    Ok(ys
        .iter()
        .zip(remainders)
        .map(|(y, r)| y.gcd(&r.quot_rem(y).0))
        .collect())
}

/// Insert `x` into the pairwise coprime `base`, splitting elements that
/// share a factor with it.
fn refine_base(base: &mut Vec<Integer>, x: Integer) {
    let mut pending = vec![x];
    while let Some(y) = pending.pop() {
        if y.is_one() {
            continue;
        }
        let found = base
            .iter()
            .enumerate()
            .find_map(|(k, b)| Some((k, y.gcd(b))).filter(|(_, g)| !g.is_one()));
        match found {
            None => base.push(y),
            Some((k, g)) => {
                let b = base.swap_remove(k);
                pending.push(b.quot_rem(&g).0);
                pending.push(y.quot_rem(&g).0);
                pending.push(g);
            }
        }
    }
}

/// A pairwise coprime base of the integers `ys` (each above one) and each
/// input's exponents over it, every decomposition checked by multiplying it
/// back; `None` if one fails, and the integers then stay as they are.
///
/// An input coprime to all others is its own base element. The parts the
/// others share are refined into a base among themselves, divided out, and
/// what remains is coprime to every other input.
#[allow(clippy::type_complexity)]
pub(super) fn coprime_base(
    ys: &[Integer],
    check: &dyn Fn() -> Result<()>,
) -> Result<Option<(Vec<Integer>, Vec<Vec<(usize, i32)>>)>> {
    if ys
        .iter()
        .any(|y| y.is_negative() || y.is_zero() || y.is_one())
    {
        return Ok(None);
    }
    let shared = shared_parts(ys, check)?;
    let mut base = Vec::new();
    let mut distinct = shared.iter().filter(|g| !g.is_one()).collect::<Vec<_>>();
    distinct.sort_unstable();
    distinct.dedup();
    for (k, g) in distinct.into_iter().enumerate() {
        if k & 63 == 63 {
            check()?;
        }
        refine_base(&mut base, g.clone());
    }
    let common = base.len();
    let mut decompositions = Vec::with_capacity(ys.len());
    for (k, (y, g)) in ys.iter().zip(&shared).enumerate() {
        if k & 255 == 255 {
            check()?;
        }
        let mut rest = y.clone();
        let mut parts = Vec::new();
        if !g.is_one() {
            for (j, b) in base[..common].iter().enumerate() {
                if !g.quot_rem(b).1.is_zero() {
                    continue;
                }
                let mut exponent = 0i32;
                loop {
                    let (q, r) = rest.quot_rem(b);
                    if !r.is_zero() {
                        break;
                    }
                    rest = q;
                    let Some(next) = exponent.checked_add(1) else {
                        return Ok(None);
                    };
                    exponent = next;
                }
                parts.push((j, exponent));
            }
            // What remains must share nothing with the other inputs.
            if !rest.gcd(g).is_one() {
                return Ok(None);
            }
        }
        if !rest.is_one() {
            parts.push((base.len(), 1));
            base.push(rest);
        }
        let mut back = Integer::one();
        for &(j, e) in &parts {
            back = &back * &base[j].pow(e as u64);
        }
        if &back != y {
            return Ok(None);
        }
        decompositions.push(parts);
    }
    Ok(Some((base, decompositions)))
}

/// Atom-wise negation of a signed exponent map; `None` on overflow.
fn negate(a: &[(u32, i32)]) -> Option<Vec<(u32, i32)>> {
    a.iter()
        .map(|&(atom, e)| Some((atom, e.checked_neg()?)))
        .collect()
}

/// Atom-wise sum of two sorted signed exponent maps, zeros dropped; `None`
/// if an exponent overflows. A wrapped exponent would move an atom between
/// numerator and denominator and make every later bound unsound.
pub(super) fn sum(a: &[(u32, i32)], b: &[(u32, i32)]) -> Option<Vec<(u32, i32)>> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        if j == b.len() || (i < a.len() && a[i].0 < b[j].0) {
            out.push(a[i]);
            i += 1;
        } else if i == a.len() || b[j].0 < a[i].0 {
            out.push(b[j]);
            j += 1;
        } else {
            let e = a[i].1.checked_add(b[j].1)?;
            if e != 0 {
                out.push((a[i].0, e));
            }
            i += 1;
            j += 1;
        }
    }
    Some(out)
}

/// Atom-wise minimum of two sorted signed exponent maps, an absent atom
/// counting as exponent zero.
fn floor(a: &[(u32, i32)], b: &[(u32, i32)]) -> Vec<(u32, i32)> {
    let mut out = Vec::with_capacity(a.len().max(b.len()));
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        let (atom, e) = if j == b.len() || (i < a.len() && a[i].0 < b[j].0) {
            i += 1;
            (a[i - 1].0, a[i - 1].1.min(0))
        } else if i == a.len() || b[j].0 < a[i].0 {
            j += 1;
            (b[j - 1].0, b[j - 1].1.min(0))
        } else {
            i += 1;
            j += 1;
            (a[i - 1].0, a[i - 1].1.min(b[j - 1].1))
        };
        if e != 0 {
            out.push((atom, e));
        }
    }
    out
}

/// Degree and `log2` norm bound of the polynomial `A_e / A_v`, for `A_v`
/// below `A_e` atom-wise; `None` on overflow.
fn cofactor(atoms: &Atoms, e: &[(u32, i32)], v: &[(u32, i32)]) -> Option<(usize, f64)> {
    let quotient = sum(e, &negate(v)?)?;
    debug_assert!(quotient.iter().all(|&(_, x)| x > 0));
    atoms.part(&quotient, 1)
}

/// Bytes of live proof state (atom maps, the atom table and scratch) one
/// bounding may hold. Without release, a 36,000-edge chain of distinct
/// factors would hold every node's map at once (5 GB); with release it
/// holds the maps still referenced by unprocessed parents.
pub(super) const MAX_PROOF_BYTES: usize = 128 << 20;

/// Proven bounds of every root's row, or a decline if an exponent or
/// degree overflows ([`Decline::Overflow`]) or the live atom maps would
/// exceed [`MAX_PROOF_BYTES`] ([`Decline::ProofMemory`]).
pub(in crate::native) fn row_bounds(
    program: &Program,
    telemetry: &mut ProofTelemetry,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<Vec<RowBound>, Decline>> {
    row_bounds_within(program, MAX_PROOF_BYTES, telemetry, check)
}

/// [`row_bounds`] within `max_bytes` of live proof state. A node's atom map
/// is released after its last parent is processed (roots keep theirs), and
/// every allocation is priced against the budget before it is made.
pub(super) fn row_bounds_within(
    program: &Program,
    max_bytes: usize,
    telemetry: &mut ProofTelemetry,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<Vec<RowBound>, Decline>> {
    let entry = std::mem::size_of::<(u32, i32)>();
    let nodes = program.leaf.len();
    // Per-node scalars: references, degree, bits and an empty map.
    let Some(fixed) = nodes.checked_mul(
        std::mem::size_of::<u32>()
            + std::mem::size_of::<usize>()
            + std::mem::size_of::<f64>()
            + std::mem::size_of::<Vec<(u32, i32)>>(),
    ) else {
        return Ok(Err(Decline::ProofMemory));
    };
    if fixed > max_bytes {
        return Ok(Err(Decline::ProofMemory));
    }
    let atoms = match Atoms::new(
        program,
        fixed,
        max_bytes,
        &mut telemetry.bounds_peak_bytes,
        check,
    )? {
        Ok(atoms) => atoms,
        Err(decline) => return Ok(Err(decline)),
    };
    let Some(mut live) = fixed.checked_add(atoms.bytes()) else {
        return Ok(Err(Decline::ProofMemory));
    };
    telemetry.bounds_peak_bytes = telemetry.bounds_peak_bytes.max(live);
    if live > max_bytes {
        return Ok(Err(Decline::ProofMemory));
    }
    // Remaining parent references of every node; roots hold one more.
    let mut references = vec![0u32; nodes];
    for &child in &program.children {
        references[child as usize] = references[child as usize].saturating_add(1);
    }
    for &root in &program.roots {
        references[root as usize] = references[root as usize].saturating_add(1);
    }
    let mut factors: Vec<Vec<(u32, i32)>> = vec![Vec::new(); nodes];
    let mut degrees = vec![0usize; nodes];
    let mut bits = vec![f64::NEG_INFINITY; nodes];
    let mut edges: Vec<(usize, Vec<(u32, i32)>)> = Vec::new();
    for node in 0..nodes {
        if node & 1023 == 1023 {
            check()?;
        }
        if program.leaf[node] != NO_LEAF {
            bits[node] = 0.0;
            continue;
        }
        edges.clear();
        // Bytes of this node's scratch: edge maps and their running floor.
        let mut scratch = 0usize;
        let mut common: Option<Vec<(u32, i32)>> = None;
        let range = program.offsets[node] as usize..program.offsets[node + 1] as usize;
        for edge in range.clone() {
            let child = program.children[edge] as usize;
            let c = program.coefficient[edge] as usize;
            if program.coefficients[c]
                .numerator
                .iter()
                .all(Integer::is_zero)
                || bits[child] == f64::NEG_INFINITY
            {
                // A zero coefficient or an identically zero child.
                continue;
            }
            // `sum` allocates at most both lengths, and the floor at most
            // the longer of its inputs.
            let needed = (atoms.of[c].len() + factors[child].len())
                .checked_mul(2 * entry)
                .and_then(|b| b.checked_add(live))
                .and_then(|b| b.checked_add(scratch));
            match needed {
                Some(b) if b <= max_bytes => {
                    telemetry.bounds_peak_bytes = telemetry.bounds_peak_bytes.max(b)
                }
                _ => return Ok(Err(Decline::ProofMemory)),
            }
            let Some(a) = sum(&atoms.of[c], &factors[child]) else {
                return Ok(Err(Decline::Overflow));
            };
            let previous = common.as_ref().map_or(0, Vec::capacity);
            let next = match common {
                None => a.clone(),
                Some(common) => floor(&common, &a),
            };
            scratch = scratch - previous * entry + (a.capacity() + next.capacity()) * entry;
            common = Some(next);
            edges.push((child, a));
        }
        let common = common.unwrap_or_default();
        let (mut degree, mut total) = (0usize, f64::NEG_INFINITY);
        for (child, a) in &edges {
            let Some((cd, cb)) = cofactor(&atoms, a, &common) else {
                return Ok(Err(Decline::Overflow));
            };
            let Some(d) = cd.checked_add(degrees[*child]) else {
                return Ok(Err(Decline::Overflow));
            };
            degree = degree.max(d);
            total = log2_add(total, up(cb + bits[*child]));
        }
        edges.clear();
        live += common.capacity() * entry;
        factors[node] = common;
        degrees[node] = degree;
        bits[node] = total;
        // Release every child map on its last use, and this node's map if
        // nothing refers to it.
        for edge in range {
            let child = program.children[edge] as usize;
            references[child] -= 1;
            if references[child] == 0 {
                live -= factors[child].capacity() * entry;
                drop(std::mem::take(&mut factors[child]));
            }
        }
        if references[node] == 0 {
            live -= factors[node].capacity() * entry;
            drop(std::mem::take(&mut factors[node]));
        }
    }
    let mut out = Vec::with_capacity(program.roots.len());
    for &r in &program.roots {
        let a = &factors[r as usize];
        let (Some((pd, pb)), Some((dd, db))) = (atoms.part(a, 1), atoms.part(a, -1)) else {
            return Ok(Err(Decline::Overflow));
        };
        let Some(numerator_degree) = pd.checked_add(degrees[r as usize]) else {
            return Ok(Err(Decline::Overflow));
        };
        out.push(RowBound {
            denominator_degree: dd,
            denominator_bits: db,
            numerator_degree,
            numerator_bits: up(pb + bits[r as usize]),
        });
    }
    Ok(Ok(out))
}

/// One candidate entry `n / q` scaled to integer polynomials: degrees and
/// norm bounds of `n` and `q`.
fn entry_size(f: &Function) -> (usize, f64, usize, f64) {
    let lcm = f
        .numerator
        .iter()
        .chain(&f.denominator)
        .fold(Integer::one(), |l, c| l.lcm(c.denominator_ref()));
    let scale = |c: &Rational| c.numerator_ref() * &(&lcm / c.denominator_ref());
    let n = f.numerator.iter().map(scale).collect::<Vec<_>>();
    let q = f.denominator.iter().map(scale).collect::<Vec<_>>();
    (degree(&n), norm_bits(&n), degree(&q), norm_bits(&q))
}

/// Degree and `log2` height bounds of `G = q N_t - D_t n` over a whole row,
/// zero entries (`n = 0`, `q = 1`) included; `None` if a degree overflows.
pub(super) fn requirement(bound: &RowBound, row: &[(u32, Function)]) -> Option<(usize, f64)> {
    let mut degree = bound.numerator_degree;
    let mut bits = bound.numerator_bits;
    for (_, f) in row {
        let (nd, nb, qd, qb) = entry_size(f);
        degree = degree
            .max(qd.checked_add(bound.numerator_degree)?)
            .max(bound.denominator_degree.checked_add(nd)?);
        bits = bits.max(log2_add(
            up(qb + bound.numerator_bits),
            up(bound.denominator_bits + nb),
        ));
    }
    Some((degree, bits))
}

/// Proof primes: 62-bit primes disjoint from the reconstruction primes,
/// generated on demand.
pub(super) fn proof_prime(index: usize) -> u64 {
    static PRIMES: Mutex<Vec<u64>> = Mutex::new(Vec::new());
    let mut primes = PRIMES.lock().unwrap_or_else(|e| e.into_inner());
    while primes.len() <= index {
        let start = primes
            .last()
            .copied()
            .unwrap_or((1u64 << 62) + (1u64 << 61));
        let next = PrimeIteratorU64::new(start).next().expect("62-bit prime");
        primes.push(next);
    }
    primes[index]
}

/// `log2` of every proof prime, rounded down.
const PRIME_BITS: f64 = 62.0;

/// Points per prime above which a row is not proven modularly.
pub(super) const MAX_PROOF_POINTS: usize = 1 << 14;
/// Proof primes per row above which it is not proven modularly.
pub(super) const MAX_PROOF_PRIMES: usize = 1 << 12;
/// Work units ([`plan`]) a proof may spend when nothing is known about the
/// exact replay it replaces; beyond it the replay runs exactly. Deductive
/// bounds are loose wherever IBP sums cancel, and on most dumped D186 and
/// D187 graphs a proof costs more than the exact replay (a 94-prime proof
/// took 3.5 s against 0.37 s exact), so without a measurement only proofs
/// costing a few hundredths of a second are attempted. Callers that have
/// timed the exact replay pass a budget derived from it instead.
pub(in crate::native) const MAX_PROOF_WORK: u128 = 1 << 22;

/// Statistics of a proof, for progress reports.
#[derive(Clone, Copy, Debug, Default)]
pub(in crate::native) struct ProofTelemetry {
    pub(in crate::native) max_degree: usize,
    pub(in crate::native) max_bits: f64,
    pub(in crate::native) primes: usize,
    pub(in crate::native) points: usize,
    pub(in crate::native) passes: usize,
    /// Planned work units ([`plan`]) of the last admission or proof.
    pub(in crate::native) work: u128,
    /// Peak bytes of live proof state observed while bounding the rows
    /// (including an over-budget atom-table size that triggered `ProofMemory`
    /// during `Atoms::new` or `refine_integers`; during the edge loop, checks
    /// fire before allocating an over-budget node entry).
    pub(in crate::native) bounds_peak_bytes: usize,
    /// Seconds spent bounding the rows, and checking them.
    pub(in crate::native) bounds_seconds: f64,
    pub(in crate::native) check_seconds: f64,
}

/// Proof primes each row needs, or `None` if a row needs more than
/// [`MAX_PROOF_PRIMES`] primes or [`MAX_PROOF_POINTS`] points, or has an
/// unbounded height. Checked row by row before any planning, so an absurd
/// height declines at once instead of planning one round per prime.
pub(super) fn needed_primes(requirements: &[(usize, f64)]) -> Option<Vec<usize>> {
    let limit = (MAX_PROOF_PRIMES as f64) * PRIME_BITS;
    requirements
        .iter()
        .map(|&(degree, bits)| {
            // Zero rows have `-inf` bits and need one prime.
            if degree >= MAX_PROOF_POINTS || bits.is_nan() || bits >= limit {
                return None;
            }
            let primes = (bits.max(0.0) / PRIME_BITS).floor() as usize + 1;
            (primes <= MAX_PROOF_PRIMES).then_some(primes)
        })
        .collect()
}

/// The planned cost of proving rows with these requirements, which need
/// `primes` proof primes each ([`needed_primes`]): the total work, in
/// edge-lane evaluations, of the passes, the candidate comparisons and each
/// prime's coefficient images. Planning stops as soon as the work exceeds
/// `max_work` and returns the work so far.
pub(super) fn plan(
    program: &Program,
    requirements: &[(usize, f64)],
    primes: &[usize],
    entries: &[usize],
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
) -> Result<u128> {
    // Rows by decreasing primes: the rows active in a round are a prefix.
    let mut order = (0..requirements.len()).collect::<Vec<_>>();
    order.sort_unstable_by_key(|&r| std::cmp::Reverse(primes[r]));
    let mut points = Vec::with_capacity(order.len());
    let mut compared = Vec::with_capacity(order.len());
    for &r in &order {
        let p = points
            .last()
            .copied()
            .unwrap_or(0)
            .max(requirements[r].0 + 1);
        let c = compared.last().copied().unwrap_or(0u128) + entries[r] as u128;
        points.push(p);
        compared.push(c);
    }
    let rounds = order.first().map_or(0, |&r| primes[r]);
    let edges = program.children.len().max(1) as u128;
    let images = program.coefficients.len() as u128;
    let mut active = order.len();
    let mut work = 0u128;
    for round in 0..rounds {
        if round & 63 == 63 {
            check()?;
        }
        while active > 0 && primes[order[active - 1]] <= round {
            active -= 1;
        }
        let lanes = (points[active - 1].div_ceil(LANES) * LANES) as u128;
        work = work.saturating_add(
            lanes
                .saturating_mul(edges.saturating_add(compared[active - 1]))
                .saturating_add(images),
        );
        if work > max_work {
            break;
        }
    }
    Ok(work)
}

/// Whether rows bounded by `bounds` can be proven within `max_work` units,
/// judged before reconstruction from the requirements of zero candidates,
/// which no candidate lowers. A declined replay runs exactly without first
/// paying for the modular passes.
pub(super) fn admit(
    program: &Program,
    bounds: &[RowBound],
    telemetry: &mut ProofTelemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<(), Decline>> {
    let requirements = bounds
        .iter()
        .map(|b| (b.numerator_degree, b.numerator_bits))
        .collect::<Vec<_>>();
    telemetry.max_degree = requirements.iter().map(|r| r.0).max().unwrap_or(0);
    telemetry.max_bits = requirements.iter().map(|r| r.1).fold(0.0, f64::max);
    affordable(
        program,
        &requirements,
        &vec![program.leaves; requirements.len()],
        telemetry,
        max_work,
        check,
    )
    .map(|planned| planned.map(|_| ()))
}

/// The primes every row needs, if its proof fits the limits and `max_work`.
/// A row beyond the per-row limits records unbounded work, so the measured
/// replay cost never admits it again.
fn affordable(
    program: &Program,
    requirements: &[(usize, f64)],
    entries: &[usize],
    telemetry: &mut ProofTelemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<Vec<usize>, Decline>> {
    let Some(needed) = needed_primes(requirements) else {
        telemetry.work = u128::MAX;
        return Ok(Err(Decline::Proof));
    };
    let work = plan(program, requirements, &needed, entries, max_work, check)?;
    telemetry.work = work;
    if work > max_work {
        return Ok(Err(Decline::Proof));
    }
    Ok(Ok(needed))
}

/// Marks a candidate entry that is zero.
const ZERO_ENTRY: usize = usize::MAX;

/// Replace every value by its inverse with one field inversion; `false`
/// (values unspecified) if any is zero.
fn invert_all(field: &Zp64, values: &mut [E], prefix: &mut Vec<E>) -> bool {
    prefix.clear();
    let mut running = field.one();
    for v in values.iter() {
        if field.is_zero(v) {
            return false;
        }
        prefix.push(running);
        running = field.mul(running, *v);
    }
    let mut inverse = field.inv(&running);
    for (v, before) in values.iter_mut().zip(prefix.iter()).rev() {
        let next = field.mul(inverse, *v);
        *v = field.mul(inverse, *before);
        inverse = next;
    }
    true
}
/// Helpers that may check proof primes at the same time.
#[derive(Clone, Copy)]
pub(in crate::native) struct ProofHelpers<'a> {
    pub(in crate::native) workers: crate::native::parallel::Workers<'a>,
    pub(in crate::native) cancellation: &'a crate::CancellationToken,
}

/// Primes checked at once at most: bounds the transient memory of the
/// checks (each holds one prime's coefficient images and pass values).
const MAX_PARALLEL_PRIMES: usize = 16;

/// Prove every row of `rows` equal to the graph's exact rows, bounded by
/// `bounds` ([`row_bounds`]) within `max_work` units, or decline.
#[cfg_attr(not(test), allow(dead_code))]
pub(super) fn prove(
    program: &Program,
    bounds: &[RowBound],
    rows: &Rows,
    telemetry: &mut ProofTelemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<(), Decline>> {
    prove_with(program, bounds, rows, telemetry, max_work, check, None)
}

/// [`prove`], checking several primes at once on `helpers`. The outcome is
/// that of checking them one by one: the results are read in prime order
/// and the first that decides (a decline, or the last prime a row needs)
/// ends the round, as it ends the serial loop; checks of later primes that
/// the serial loop would not have reached are discarded.
pub(super) fn prove_with(
    program: &Program,
    bounds: &[RowBound],
    rows: &Rows,
    telemetry: &mut ProofTelemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
    helpers: Option<ProofHelpers<'_>>,
) -> Result<std::result::Result<(), Decline>> {
    let started = std::time::Instant::now();
    let outcome = prove_rows(program, bounds, rows, telemetry, max_work, check, helpers);
    telemetry.check_seconds += started.elapsed().as_secs_f64();
    outcome
}

/// What checking one prime found.
enum PrimeCheck {
    /// A coefficient or candidate entry has no image modulo the prime.
    Unusable,
    /// Every active row agreed at enough distinct points.
    Proven { points: usize, passes: usize },
    /// The rows cannot be proven ([`Decline::Points`] or
    /// [`Decline::Verification`]).
    Declined { decline: Decline, passes: usize },
    /// Stopped early because an earlier prime of the same batch already
    /// decided the round ([`check_batch`]). Never read: the round ends at
    /// that earlier prime.
    Abandoned,
}

/// `check(index, stop)` for every prime index of `indices`, on `workers`,
/// results in index order. Once the check of an index declines or fails,
/// the checks of later indices see `stop()` and may return early: the
/// serial loop reads the outcomes in index order and ends the round at that
/// index, so no later outcome is read. Earlier indices run to their end,
/// since one of them may still decide first. A check stopped this way, or
/// finishing after the decision, reports [`PrimeCheck::Abandoned`].
fn check_batch(
    workers: crate::native::parallel::Workers<'_>,
    indices: &[usize],
    check: impl Fn(usize, &dyn Fn() -> bool) -> Result<PrimeCheck> + Sync,
) -> Vec<Result<PrimeCheck>> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    // The least index whose check declined or failed, `usize::MAX` before.
    let decided = AtomicUsize::new(usize::MAX);
    workers.map(indices, |&i| {
        let stop = || decided.load(Ordering::Relaxed) < i;
        if stop() {
            return Ok(PrimeCheck::Abandoned);
        }
        let outcome = check(i, &stop);
        if matches!(outcome, Err(_) | Ok(PrimeCheck::Declined { .. })) {
            decided.fetch_min(i, Ordering::Relaxed);
        } else if stop() {
            return Ok(PrimeCheck::Abandoned);
        }
        outcome
    })
}

/// Check the candidate rows `roots` of `rows` against the subprogram `sub`
/// (whose leaf `k` is `leaf_map[k]` of the program) modulo `prime`, at the
/// points their `requirements` need.
#[allow(clippy::too_many_arguments)]
fn check_prime(
    sub: &Program,
    leaf_map: &[u32],
    pass: &Pass,
    leaves: usize,
    roots: &[usize],
    rows: &Rows,
    requirements: &[(usize, f64)],
    prime: u64,
    check: &dyn Fn() -> Result<()>,
    stop: &dyn Fn() -> bool,
) -> Result<PrimeCheck> {
    if stop() {
        return Ok(PrimeCheck::Abandoned);
    }
    let Some(images) = sub.images(prime) else {
        return Ok(PrimeCheck::Unusable);
    };
    let field = &images.field;
    // Images of each active row's candidate entries, by local leaf.
    let mut local = vec![u32::MAX; leaves];
    for (k, &l) in leaf_map.iter().enumerate() {
        local[l as usize] = k as u32;
    }
    let mut entries: Vec<Vec<(usize, Vec<E>, Vec<E>)>> = Vec::with_capacity(roots.len());
    for &r in roots {
        let mut row = Vec::with_capacity(rows[r].len());
        for (leaf, f) in &rows[r] {
            let image = |c: &[Rational]| -> Option<Vec<E>> {
                c.iter().map(|c| rational_image(field, c)).collect()
            };
            let slot = local[*leaf as usize];
            match (image(&f.numerator), image(&f.denominator)) {
                // A zero entry keeps the expected value zero.
                _ if f.numerator.iter().all(|c| c.is_zero()) => {
                    row.push((ZERO_ENTRY, Vec::new(), Vec::new()))
                }
                // A candidate entry on a leaf the row cannot reach is
                // checked against zero like any other.
                (Some(n), Some(d)) => row.push((slot as usize, n, d)),
                _ => return Ok(PrimeCheck::Unusable),
            }
        }
        entries.push(row);
    }
    let points = roots
        .iter()
        .map(|&r| requirements[r].0 + 1)
        .max()
        .unwrap_or(1);
    let width = sub.leaves;
    let mut seen = ahash::HashSet::<E>::default();
    let mut next = 0u64;
    let mut passes = 0;
    let mut expected = vec![field.zero(); roots.len() * width];
    let mut stray = Vec::new();
    let (mut denominators, mut prefix) = (Vec::new(), Vec::new());
    while seen.len() < points {
        if stop() {
            return Ok(PrimeCheck::Abandoned);
        }
        if next as usize > 4 * points + 64 {
            return Ok(PrimeCheck::Declined {
                decline: Decline::Points,
                passes,
            });
        }
        let mut xs = [field.zero(); LANES];
        for (lane, x) in xs.iter_mut().enumerate() {
            *x = point(field, !prime, next + lane as u64);
        }
        next += LANES as u64;
        let (matrix, regular) = sub.evaluate(&images, &xs, pass, check)?;
        passes += 1;
        'lanes: for lane in 0..LANES {
            if !regular[lane] || seen.contains(&xs[lane]) {
                continue;
            }
            expected.iter_mut().for_each(|e| *e = field.zero());
            stray.clear();
            // Denominators first, inverted together.
            denominators.clear();
            for (slot, _, d) in entries.iter().flatten() {
                if *slot != ZERO_ENTRY {
                    denominators.push(evaluate_poly(field, d, xs[lane]));
                }
            }
            if !invert_all(field, &mut denominators, &mut prefix) {
                continue 'lanes;
            }
            let mut inverse = denominators.iter();
            for (row, entries) in entries.iter().enumerate() {
                for (slot, n, _) in entries {
                    if *slot == ZERO_ENTRY {
                        continue;
                    }
                    let value = field.mul(
                        evaluate_poly(field, n, xs[lane]),
                        *inverse.next().expect("one inverse per entry"),
                    );
                    if *slot == u32::MAX as usize {
                        stray.push(value);
                    } else {
                        expected[row * width + slot] = value;
                    }
                }
            }
            if stray.iter().any(|v| !field.is_zero(v))
                || matrix.iter().zip(&expected).any(|(v, e)| v[lane] != *e)
            {
                return Ok(PrimeCheck::Declined {
                    decline: Decline::Verification,
                    passes,
                });
            }
            seen.insert(xs[lane]);
        }
    }
    Ok(PrimeCheck::Proven {
        points: seen.len(),
        passes,
    })
}

fn prove_rows(
    program: &Program,
    bounds: &[RowBound],
    rows: &Rows,
    telemetry: &mut ProofTelemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
    helpers: Option<ProofHelpers<'_>>,
) -> Result<std::result::Result<(), Decline>> {
    let Some(requirements) = bounds
        .iter()
        .zip(rows)
        .map(|(b, row)| requirement(b, row))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(Err(Decline::Overflow));
    };
    telemetry.max_degree = requirements.iter().map(|r| r.0).max().unwrap_or(0);
    telemetry.max_bits = requirements.iter().map(|r| r.1).fold(0.0, f64::max);
    let entries = rows.iter().map(Vec::len).collect::<Vec<_>>();
    let needed = match affordable(program, &requirements, &entries, telemetry, max_work, check)? {
        Ok(needed) => needed,
        Err(decline) => return Ok(Err(decline)),
    };
    let mut proven = vec![0usize; rows.len()];
    let mut roots = (0..rows.len()).collect::<Vec<_>>();
    let mut current: Option<(Program, Vec<u32>, Pass)> = None;
    let full_pass = Pass::new(program, check)?;
    let identity = (0..program.leaves as u32).collect::<Vec<_>>();
    // Unusable primes are skipped; give up after an absurd number.
    let last = 2 * MAX_PROOF_PRIMES + 64;
    let mut index = 0usize;
    loop {
        let active = roots
            .iter()
            .copied()
            .filter(|&r| proven[r] < needed[r])
            .collect::<Vec<_>>();
        if active.is_empty() {
            return Ok(Ok(()));
        }
        if active.len() < roots.len() {
            let (sub, map) = program.restrict(&active);
            let pass = Pass::new(&sub, check)?;
            current = Some((sub, map, pass));
            roots = active;
        }
        let (sub, leaf_map, pass) = match &current {
            Some((s, m, p)) => (s, m.as_slice(), p),
            None => (program, identity.as_slice(), &full_pass),
        };
        // The usable primes this set of rows needs before one of them is
        // proven and the set shrinks.
        let wanted = roots
            .iter()
            .map(|&r| needed[r] - proven[r])
            .min()
            .expect("an active row");
        let batch = match helpers {
            Some(helpers) if helpers.workers.parallel() => wanted.min(MAX_PARALLEL_PRIMES),
            _ => 1,
        };
        let indices = (index..index + batch)
            .filter(|&i| i < last)
            .collect::<Vec<_>>();
        let outcomes = match helpers {
            Some(helpers) if indices.len() > 1 => {
                let token = helpers.cancellation;
                let check = || token.check();
                check_batch(helpers.workers, &indices, |i, stop| {
                    check_prime(
                        sub,
                        leaf_map,
                        pass,
                        program.leaves,
                        &roots,
                        rows,
                        &requirements,
                        proof_prime(i),
                        &check,
                        stop,
                    )
                })
            }
            _ => indices
                .iter()
                .map(|&i| {
                    check_prime(
                        sub,
                        leaf_map,
                        pass,
                        program.leaves,
                        &roots,
                        rows,
                        &requirements,
                        proof_prime(i),
                        check,
                        &|| false,
                    )
                })
                .collect(),
        };
        let mut counted = 0;
        for outcome in outcomes {
            index += 1;
            match outcome? {
                PrimeCheck::Unusable => {}
                // Only primes after the one that decided are abandoned, and
                // the round ends at that one.
                PrimeCheck::Abandoned => {
                    return Err(crate::Error::Numerical(
                        "an abandoned proof prime was read before the prime that decided".into(),
                    ));
                }
                PrimeCheck::Declined { decline, passes } => {
                    telemetry.passes += passes;
                    return Ok(Err(decline));
                }
                PrimeCheck::Proven { points, passes } => {
                    telemetry.passes += passes;
                    telemetry.points += points;
                    telemetry.primes += 1;
                    for &r in &roots {
                        proven[r] += 1;
                    }
                    counted += 1;
                    if counted == wanted {
                        break;
                    }
                }
            }
        }
        if counted < wanted && index >= last {
            return Ok(Err(Decline::Primes));
        }
    }
}

#[cfg(test)]
mod batch_tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// Helpers over a fresh four-thread pool.
    fn with_workers<R>(f: impl FnOnce(crate::native::parallel::Workers<'_>) -> R) -> R {
        let board = Arc::new(crate::native::parallel::Board::default());
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(4)
                .build()
                .unwrap(),
        );
        board.attach_pool(&pool);
        f(crate::native::parallel::Workers::new(Some(&board), 3))
    }

    fn kind(outcome: &Result<PrimeCheck>) -> &'static str {
        match outcome {
            Ok(PrimeCheck::Unusable) => "unusable",
            Ok(PrimeCheck::Proven { .. }) => "proven",
            Ok(PrimeCheck::Declined { .. }) => "declined",
            Ok(PrimeCheck::Abandoned) => "abandoned",
            Err(_) => "error",
        }
    }

    /// A decline stops the later checks of its batch early; the checks
    /// before it run to their end, so the first deciding outcome in index
    /// order is the serial loop's.
    #[test]
    fn a_decline_stops_later_primes_but_not_earlier_ones() {
        with_workers(|workers| {
            let indices = (10..16).collect::<Vec<_>>();
            let steps = (0..16).map(|_| AtomicUsize::new(0)).collect::<Vec<_>>();
            let started = std::time::Instant::now();
            let outcomes = check_batch(workers, &indices, |i, stop| {
                if i == 12 {
                    return Ok(PrimeCheck::Declined {
                        decline: Decline::Verification,
                        passes: 1,
                    });
                }
                // Long checks: indices after the decline must see `stop`;
                // the ones before it never do and finish.
                for _ in 0..400 {
                    if stop() {
                        return Ok(PrimeCheck::Abandoned);
                    }
                    steps[i].fetch_add(1, Ordering::Relaxed);
                    std::thread::sleep(std::time::Duration::from_millis(5));
                }
                Ok(PrimeCheck::Proven {
                    points: 1,
                    passes: 1,
                })
            });
            let kinds = outcomes.iter().map(kind).collect::<Vec<_>>();
            assert_eq!(&kinds[..3], ["proven", "proven", "declined"]);
            assert!(kinds[3..].iter().all(|k| *k == "abandoned"), "{kinds:?}");
            for i in [10, 11] {
                assert_eq!(steps[i].load(Ordering::Relaxed), 400);
            }
            for i in 13..16 {
                assert!(steps[i].load(Ordering::Relaxed) < 400);
            }
            // Two full checks run in about 2 s on the helpers; six would
            // take longer whichever way they were scheduled.
            assert!(started.elapsed() < std::time::Duration::from_secs(8));
        });
    }

    /// An error decides like a decline; an earlier decline still comes
    /// first in index order, and nothing before either is abandoned.
    #[test]
    fn an_error_stops_later_primes_and_an_earlier_decline_still_decides() {
        with_workers(|workers| {
            let indices = (0..8).collect::<Vec<_>>();
            let outcomes = check_batch(workers, &indices, |i, stop| match i {
                3 => {
                    // Decline late, after the error at 5 has been seen.
                    std::thread::sleep(std::time::Duration::from_millis(200));
                    Ok(PrimeCheck::Declined {
                        decline: Decline::Points,
                        passes: 2,
                    })
                }
                5 => Err(crate::Error::Cancelled),
                _ => {
                    for _ in 0..100 {
                        if stop() {
                            return Ok(PrimeCheck::Abandoned);
                        }
                        std::thread::sleep(std::time::Duration::from_millis(5));
                    }
                    Ok(PrimeCheck::Unusable)
                }
            });
            let kinds = outcomes.iter().map(kind).collect::<Vec<_>>();
            assert_eq!(
                &kinds[..4],
                ["unusable", "unusable", "unusable", "declined"],
                "{kinds:?}"
            );
            // Index 5 errs unless index 3 had already decided when it started.
            assert!(["error", "abandoned"].contains(&kinds[5]), "{kinds:?}");
            // The serial reading ends at index 3: its decline decides.
            let first = outcomes
                .iter()
                .position(|o| !matches!(o, Ok(PrimeCheck::Unusable)))
                .unwrap();
            assert_eq!(first, 3);
        });
    }

    /// Without helpers every check runs on this thread, in order, and the
    /// checks after a decline are not run at all.
    #[test]
    fn serial_batches_skip_the_checks_after_a_decline() {
        let outcomes = check_batch(Default::default(), &[0, 1, 2], |i, stop| {
            assert!(!stop());
            Ok(if i == 0 {
                PrimeCheck::Declined {
                    decline: Decline::Points,
                    passes: 0,
                }
            } else {
                PrimeCheck::Unusable
            })
        });
        assert_eq!(
            outcomes.iter().map(kind).collect::<Vec<_>>(),
            ["declined", "abandoned", "abandoned"]
        );
    }
}

#[cfg(test)]
mod review_x_batch_tests {
    use super::*;
    use std::time::Duration;

    fn with_workers<R>(
        threads: usize,
        f: impl FnOnce(crate::native::parallel::Workers<'_>) -> R,
    ) -> R {
        let board = Arc::new(crate::native::parallel::Board::default());
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap(),
        );
        board.attach_pool(&pool);
        f(crate::native::parallel::Workers::new(
            Some(&board),
            threads - 1,
        ))
    }

    fn kind(outcome: &Result<PrimeCheck>) -> &'static str {
        match outcome {
            Ok(PrimeCheck::Unusable) => "unusable",
            Ok(PrimeCheck::Proven { .. }) => "proven",
            Ok(PrimeCheck::Declined { .. }) => "declined",
            Ok(PrimeCheck::Abandoned) => "abandoned",
            Err(_) => "error",
        }
    }

    /// A slow earlier prime that ends in an error after a later prime has
    /// already declined is never abandoned: its error is read first.
    #[test]
    fn a_slow_earlier_error_after_a_later_decline_still_decides() {
        with_workers(4, |workers| {
            let outcomes = check_batch(workers, &[0, 1, 2, 3, 4], |i, stop| match i {
                0 => {
                    for _ in 0..60 {
                        assert!(!stop(), "index 0 must never see stop");
                        std::thread::sleep(Duration::from_millis(5));
                    }
                    Err(crate::Error::Numerical("late".into()))
                }
                1 => {
                    for _ in 0..40 {
                        assert!(!stop(), "index 1 must never see stop");
                        std::thread::sleep(Duration::from_millis(5));
                    }
                    Ok(PrimeCheck::Proven {
                        points: 1,
                        passes: 1,
                    })
                }
                2 => Ok(PrimeCheck::Declined {
                    decline: Decline::Points,
                    passes: 0,
                }),
                _ => {
                    for _ in 0..200 {
                        if stop() {
                            return Ok(PrimeCheck::Abandoned);
                        }
                        std::thread::sleep(Duration::from_millis(5));
                    }
                    Ok(PrimeCheck::Unusable)
                }
            });
            let kinds = outcomes.iter().map(kind).collect::<Vec<_>>();
            assert_eq!(&kinds[..3], ["error", "proven", "declined"], "{kinds:?}");
        });
    }

    /// Randomized: whatever the timing, every index before the first
    /// deciding index reports its own outcome, the deciding index reports
    /// its own, and only later indices may be abandoned.
    #[test]
    fn randomized_batches_keep_the_serial_prefix() {
        let mut seed = 0x1234_5678_9abc_def0_u64;
        let mut next = move || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seed >> 33
        };
        with_workers(6, |workers| {
            for trial in 0..150 {
                let len = 2 + (next() % 9) as usize;
                let plan = (0..len)
                    .map(|_| ((next() % 10) as u8, (next() % 4) as u64))
                    .collect::<Vec<_>>();
                let expected = |i: usize| match plan[i].0 {
                    0 => "declined",
                    1 => "error",
                    2..=5 => "unusable",
                    _ => "proven",
                };
                let indices = (0..len).collect::<Vec<_>>();
                let outcomes = check_batch(workers, &indices, |i, stop| {
                    for _ in 0..plan[i].1 {
                        if stop() {
                            return Ok(PrimeCheck::Abandoned);
                        }
                        std::thread::sleep(Duration::from_millis(1));
                    }
                    Ok(match expected(i) {
                        "declined" => PrimeCheck::Declined {
                            decline: Decline::Verification,
                            passes: 0,
                        },
                        "error" => return Err(crate::Error::Cancelled),
                        "unusable" => PrimeCheck::Unusable,
                        _ => PrimeCheck::Proven {
                            points: 1,
                            passes: 1,
                        },
                    })
                });
                let kinds = outcomes.iter().map(kind).collect::<Vec<_>>();
                let m = (0..len)
                    .find(|&i| matches!(expected(i), "declined" | "error"))
                    .unwrap_or(len);
                for i in 0..len {
                    if i <= m {
                        assert_eq!(kinds[i], expected(i), "trial {trial}: {kinds:?} m {m}");
                    } else {
                        assert!(
                            kinds[i] == expected(i) || kinds[i] == "abandoned",
                            "trial {trial}: {kinds:?}"
                        );
                    }
                }
            }
        });
    }

    /// `row_bounds_within` declines `ProofMemory` during `Atoms::new` as soon
    /// as the atom table exceeds the byte budget, without factoring the rest
    /// of the coefficient table.
    #[test]
    fn row_bounds_declines_during_atom_table_construction() {
        let coefficients = (1..=200i64)
            .map(|k| Fraction {
                numerator: vec![Integer::from(k), Integer::from(1)],
                denominator: vec![Integer::from(k + 1000), Integer::from(1)],
            })
            .collect::<Vec<_>>();
        let program = Program {
            offsets: vec![0, 0, 1],
            leaf: vec![0, NO_LEAF],
            children: vec![0],
            coefficient: vec![0],
            coefficients,
            roots: vec![1],
            leaves: 1,
        };
        let mut telemetry = ProofTelemetry::default();
        // Tight budget: fits fixed per-node scalars and header, but not all
        // 200 distinct linear factors' atom maps.
        let fixed = 2
            * (std::mem::size_of::<u32>()
                + std::mem::size_of::<usize>()
                + std::mem::size_of::<f64>()
                + std::mem::size_of::<Vec<(u32, i32)>>());
        let header = 200 * std::mem::size_of::<Vec<(u32, i32)>>();
        let budget = fixed + header + 256;
        let outcome = row_bounds_within(&program, budget, &mut telemetry, &|| Ok(())).unwrap();
        assert_eq!(outcome, Err(Decline::ProofMemory));
        assert!(telemetry.bounds_peak_bytes > budget);
        // Header alone exceeding the budget declines immediately before any factoring.
        let mut tiny_telemetry = ProofTelemetry::default();
        let tiny = row_bounds_within(&program, fixed + 16, &mut tiny_telemetry, &|| Ok(())).unwrap();
        assert_eq!(tiny, Err(Decline::ProofMemory));
        assert!(tiny_telemetry.bounds_peak_bytes >= fixed + header);
    }
}
