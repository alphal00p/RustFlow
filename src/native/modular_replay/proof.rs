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
pub(super) fn log2_up(n: &Integer) -> f64 {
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
pub(super) struct RowBound {
    pub(super) denominator_degree: usize,
    pub(super) denominator_bits: f64,
    pub(super) numerator_degree: usize,
    pub(super) numerator_bits: f64,
}

/// Atoms of all coefficients: degree and `log2` norm bound per atom, and
/// each coefficient's signed atom exponents (sorted by atom); numerator
/// atoms count positively, denominator atoms negatively.
struct Atoms {
    degree: Vec<usize>,
    bits: Vec<f64>,
    of: Vec<Vec<(u32, i32)>>,
}

/// Splits integer polynomials into atoms, memoized by polynomial.
struct Splitter {
    index: ahash::HashMap<Vec<Integer>, u32>,
    split: ahash::HashMap<Vec<Integer>, Vec<(u32, i32)>>,
    variables: Arc<Vec<symbolica::poly::PolyVariable>>,
}

impl Splitter {
    /// Sorted atom exponents of a nonzero polynomial, up to its sign.
    fn split(&mut self, atoms: &mut Atoms, polynomial: &[Integer]) -> Vec<(u32, i32)> {
        let mut polynomial = polynomial.to_vec();
        polynomial.truncate(degree(&polynomial) + 1);
        if let Some(found) = self.split.get(&polynomial) {
            return found.clone();
        }
        let mut exponents = ahash::HashMap::<u32, i32>::default();
        let index = &mut self.index;
        let mut add = |key: Vec<Integer>, exponent: usize| {
            let next = index.len() as u32;
            let id = *index.entry(key.clone()).or_insert_with(|| {
                atoms.degree.push(degree(&key));
                atoms.bits.push(norm_bits(&key));
                next
            });
            *exponents.entry(id).or_default() += exponent as i32;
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
            let mut e = 0;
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
        let mut list = exponents.into_iter().collect::<Vec<_>>();
        list.sort_unstable();
        self.split.insert(polynomial, list.clone());
        list
    }
}

impl Atoms {
    fn new(program: &Program, check: &dyn Fn() -> Result<()>) -> Result<Self> {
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
        for (k, fraction) in program.coefficients.iter().enumerate() {
            if k & 255 == 255 {
                check()?;
            }
            if fraction.numerator.iter().all(Integer::is_zero) {
                // Zero coefficients contribute no edge.
                atoms.of.push(Vec::new());
                continue;
            }
            let numerator = splitter.split(&mut atoms, &fraction.numerator);
            let denominator = splitter.split(&mut atoms, &fraction.denominator);
            let negated = denominator
                .iter()
                .map(|&(a, e)| (a, -e))
                .collect::<Vec<_>>();
            atoms.of.push(sum(&numerator, &negated));
        }
        let integers = splitter
            .index
            .iter()
            .filter(|(key, _)| key.len() == 1)
            .map(|(key, &id)| (id, key[0].clone()))
            .collect::<Vec<_>>();
        atoms.refine_integers(integers, check)?;
        Ok(atoms)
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
    fn refine_integers(
        &mut self,
        mut integers: Vec<(u32, Integer)>,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<()> {
        integers.sort_unstable_by_key(|(id, _)| *id);
        let values = integers.iter().map(|(_, v)| v.clone()).collect::<Vec<_>>();
        let Some((base, decompositions)) = coprime_base(&values, check)? else {
            return Ok(());
        };
        let first = self.degree.len() as u32;
        for b in &base {
            self.degree.push(0);
            self.bits.push(norm_bits(std::slice::from_ref(b)));
        }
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
            let mut out = Vec::with_capacity(of.len());
            for &(a, e) in of.iter() {
                match map.get(&a) {
                    Some(parts) => out.extend(parts.iter().map(|&(b, k)| (b, k * e))),
                    None => out.push((a, e)),
                }
            }
            out.sort_unstable();
            let mut merged: Vec<(u32, i32)> = Vec::with_capacity(out.len());
            for (a, e) in out {
                match merged.last_mut() {
                    Some(last) if last.0 == a => last.1 += e,
                    _ => merged.push((a, e)),
                }
            }
            merged.retain(|(_, e)| *e != 0);
            *of = merged;
        }
        Ok(())
    }

    /// Degree and `log2` norm bound of the atoms with positive (`sign = 1`)
    /// or negative (`sign = -1`) exponents.
    fn part(&self, map: &[(u32, i32)], sign: i32) -> (usize, f64) {
        let (mut degree, mut bits) = (0usize, 0f64);
        for &(a, e) in map {
            let e = e * sign;
            if e > 0 {
                degree += self.degree[a as usize] * e as usize;
                bits += self.bits[a as usize] * e as f64;
            }
        }
        (degree, up(bits))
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
                let mut exponent = 0;
                loop {
                    let (q, r) = rest.quot_rem(b);
                    if !r.is_zero() {
                        break;
                    }
                    rest = q;
                    exponent += 1;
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

/// Atom-wise sum of two sorted signed exponent maps, zeros dropped.
fn sum(a: &[(u32, i32)], b: &[(u32, i32)]) -> Vec<(u32, i32)> {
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
            let e = a[i].1 + b[j].1;
            if e != 0 {
                out.push((a[i].0, e));
            }
            i += 1;
            j += 1;
        }
    }
    out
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
/// below `A_e` atom-wise.
fn cofactor(atoms: &Atoms, e: &[(u32, i32)], v: &[(u32, i32)]) -> (usize, f64) {
    let quotient = sum(e, &v.iter().map(|&(a, x)| (a, -x)).collect::<Vec<_>>());
    debug_assert!(quotient.iter().all(|&(_, x)| x > 0));
    atoms.part(&quotient, 1)
}

/// Proven bounds of every root's row.
pub(super) fn row_bounds(
    program: &Program,
    check: &dyn Fn() -> Result<()>,
) -> Result<Vec<RowBound>> {
    let atoms = Atoms::new(program, check)?;
    let nodes = program.leaf.len();
    let mut factors: Vec<Vec<(u32, i32)>> = vec![Vec::new(); nodes];
    let mut degrees = vec![0usize; nodes];
    let mut bits = vec![f64::NEG_INFINITY; nodes];
    let mut edges = Vec::new();
    for node in 0..nodes {
        if node & 1023 == 1023 {
            check()?;
        }
        if program.leaf[node] != NO_LEAF {
            bits[node] = 0.0;
            continue;
        }
        edges.clear();
        let mut common: Option<Vec<(u32, i32)>> = None;
        for edge in program.offsets[node] as usize..program.offsets[node + 1] as usize {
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
            let a = sum(&atoms.of[c], &factors[child]);
            common = Some(match common {
                None => a.clone(),
                Some(common) => floor(&common, &a),
            });
            edges.push((child, a));
        }
        let common = common.unwrap_or_default();
        let (mut degree, mut total) = (0usize, f64::NEG_INFINITY);
        for (child, a) in &edges {
            let (cd, cb) = cofactor(&atoms, a, &common);
            degree = degree.max(cd + degrees[*child]);
            total = log2_add(total, up(cb + bits[*child]));
        }
        factors[node] = common;
        degrees[node] = degree;
        bits[node] = total;
    }
    Ok(program
        .roots
        .iter()
        .map(|&r| {
            let a = &factors[r as usize];
            let (pd, pb) = atoms.part(a, 1);
            let (dd, db) = atoms.part(a, -1);
            RowBound {
                denominator_degree: dd,
                denominator_bits: db,
                numerator_degree: pd + degrees[r as usize],
                numerator_bits: up(pb + bits[r as usize]),
            }
        })
        .collect())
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
/// zero entries (`n = 0`, `q = 1`) included.
pub(super) fn requirement(bound: &RowBound, row: &[(u32, Function)]) -> (usize, f64) {
    let mut degree = bound.numerator_degree;
    let mut bits = bound.numerator_bits;
    for (_, f) in row {
        let (nd, nb, qd, qb) = entry_size(f);
        degree = degree.max((qd + bound.numerator_degree).max(bound.denominator_degree + nd));
        bits = bits.max(log2_add(
            up(qb + bound.numerator_bits),
            up(bound.denominator_bits + nb),
        ));
    }
    (degree, bits)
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
    /// Seconds spent bounding the rows, and checking them.
    pub(in crate::native) bounds_seconds: f64,
    pub(in crate::native) check_seconds: f64,
}

/// The planned cost of proving rows with these requirements: proof primes
/// needed by each row and the total work, in edge-lane evaluations, of the
/// passes, the candidate comparisons and each prime's coefficient images.
fn plan(program: &Program, requirements: &[(usize, f64)], entries: &[usize]) -> (Vec<usize>, u128) {
    let primes = requirements
        .iter()
        .map(|(_, bits)| (bits.max(0.0) / PRIME_BITS).floor() as usize + 1)
        .collect::<Vec<_>>();
    let rounds = primes.iter().copied().max().unwrap_or(0);
    let edges = program.children.len().max(1) as u128;
    let mut work = 0u128;
    for round in 0..rounds {
        let active = || {
            requirements
                .iter()
                .zip(&primes)
                .zip(entries)
                .filter(|((_, p), _)| **p > round)
        };
        let points = active().map(|(((d, _), _), _)| d + 1).max().unwrap_or(0);
        let compared = active().map(|(_, e)| *e as u128).sum::<u128>();
        work += (points.div_ceil(LANES) * LANES) as u128 * (edges + compared)
            + program.coefficients.len() as u128;
    }
    (primes, work)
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
) -> std::result::Result<(), Decline> {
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
    )
}

fn affordable(
    program: &Program,
    requirements: &[(usize, f64)],
    entries: &[usize],
    telemetry: &mut ProofTelemetry,
    max_work: u128,
) -> std::result::Result<(), Decline> {
    if requirements
        .iter()
        .any(|(d, b)| *d + 1 > MAX_PROOF_POINTS || !b.is_finite() && *b > 0.0)
    {
        return Err(Decline::Proof);
    }
    let (needed, work) = plan(program, requirements, entries);
    telemetry.work = work;
    if needed.iter().any(|p| *p > MAX_PROOF_PRIMES) || work > max_work {
        return Err(Decline::Proof);
    }
    Ok(())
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

/// Prove every row of `rows` equal to the graph's exact rows, bounded by
/// `bounds` ([`row_bounds`]) within `max_work` units, or decline.
pub(super) fn prove(
    program: &Program,
    bounds: &[RowBound],
    rows: &Rows,
    telemetry: &mut ProofTelemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<(), Decline>> {
    let started = std::time::Instant::now();
    let outcome = prove_rows(program, bounds, rows, telemetry, max_work, check);
    telemetry.check_seconds += started.elapsed().as_secs_f64();
    outcome
}

fn prove_rows(
    program: &Program,
    bounds: &[RowBound],
    rows: &Rows,
    telemetry: &mut ProofTelemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<(), Decline>> {
    let requirements = bounds
        .iter()
        .zip(rows)
        .map(|(b, row)| requirement(b, row))
        .collect::<Vec<_>>();
    telemetry.max_degree = requirements.iter().map(|r| r.0).max().unwrap_or(0);
    telemetry.max_bits = requirements.iter().map(|r| r.1).fold(0.0, f64::max);
    let entries = rows.iter().map(Vec::len).collect::<Vec<_>>();
    if let Err(decline) = affordable(program, &requirements, &entries, telemetry, max_work) {
        return Ok(Err(decline));
    }
    let (needed, _) = plan(program, &requirements, &entries);
    let mut proven = vec![0usize; rows.len()];
    let mut roots = (0..rows.len()).collect::<Vec<_>>();
    let mut current: Option<(Program, Vec<u32>, Pass)> = None;
    let full_pass = Pass::new(program, check)?;
    let identity = (0..program.leaves as u32).collect::<Vec<_>>();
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
        let prime = proof_prime(index);
        index += 1;
        // Unusable primes are skipped; give up after an absurd number.
        if index > 2 * MAX_PROOF_PRIMES + 64 {
            return Ok(Err(Decline::Primes));
        }
        let (sub, leaf_map, pass) = match &current {
            Some((s, m, p)) => (s, m.as_slice(), p),
            None => (program, identity.as_slice(), &full_pass),
        };
        let Some(images) = sub.images(prime) else {
            continue;
        };
        let field = &images.field;
        // Images of each active row's candidate entries, by local leaf.
        let mut local = vec![u32::MAX; program.leaves];
        for (k, &l) in leaf_map.iter().enumerate() {
            local[l as usize] = k as u32;
        }
        let mut entries: Vec<Vec<(usize, Vec<E>, Vec<E>)>> = Vec::with_capacity(roots.len());
        let mut usable = true;
        'rows: for &r in &roots {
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
                    _ => {
                        usable = false;
                        break 'rows;
                    }
                }
            }
            entries.push(row);
        }
        if !usable {
            continue;
        }
        let points = roots
            .iter()
            .map(|&r| requirements[r].0 + 1)
            .max()
            .unwrap_or(1);
        let width = sub.leaves;
        let mut seen = ahash::HashSet::<E>::default();
        let mut next = 0u64;
        let mut expected = vec![field.zero(); roots.len() * width];
        let mut stray = Vec::new();
        let (mut denominators, mut prefix) = (Vec::new(), Vec::new());
        while seen.len() < points {
            if next as usize > 4 * points + 64 {
                return Ok(Err(Decline::Points));
            }
            let mut xs = [field.zero(); LANES];
            for (lane, x) in xs.iter_mut().enumerate() {
                *x = point(field, !prime, next + lane as u64);
            }
            next += LANES as u64;
            let (matrix, regular) = sub.evaluate(&images, &xs, pass, check)?;
            telemetry.passes += 1;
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
                    return Ok(Err(Decline::Verification));
                }
                seen.insert(xs[lane]);
            }
        }
        telemetry.points += seen.len();
        telemetry.primes += 1;
        for &r in &roots {
            proven[r] += 1;
        }
    }
}
