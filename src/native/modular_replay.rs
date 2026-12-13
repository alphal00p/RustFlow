//! Certified multi-prime replay of a raw reduction graph on a univariate
//! fiber.
//!
//! Exact replay of a large graph over `Q(eta)` spends nearly all of its time
//! in polynomial GCDs of intermediate coefficients that are much larger than
//! the final rows. Here the specialized graph is a linear straight-line
//! program: every edge coefficient is a fraction of integer polynomials in at
//! most one variable. It is evaluated at scalar points modulo word-sized
//! primes, every `(target, leaf)` entry is reconstructed as a rational
//! function over each prime field, and the normalized coefficients are lifted
//! to `Q` by Chinese remaindering and rational reconstruction.
//!
//! Soundness:
//! * an evaluation point is used only if every reachable edge denominator is
//!   nonzero there, so each value is the image of the exact entry;
//! * a nonzero image proves a nonzero entry; a zero entry is concluded only
//!   from all points of every prime used;
//! * coefficient lifts stop only once they reproduce the image of one more
//!   independent prime;
//! * the lifted rows are accepted only with a deductive proof
//!   ([`proof`]): proven degree and height bounds of every exact row, from
//!   the graph's own coefficients, fix how many points and primes force the
//!   difference to vanish identically, and every entry, zeros included,
//!   must reproduce the graph's values at that many fresh points modulo
//!   enough independent primes.
//!
//! Any failure (an unlucky prime or point budget, a degree disagreement, a
//! failed lift, a proof beyond its budget or a disagreement) declines, and
//! the caller replays exactly.
use super::Result;
use std::sync::OnceLock;
use symbolica::domains::finite_field::{
    FiniteFieldCore, FiniteFieldElement, PrimeIteratorU64, ToFiniteField, Zp64,
};
use symbolica::domains::integer::Integer;
use symbolica::poly::polynomial::MultivariatePolynomial;
use symbolica::prelude::*;

type E = FiniteFieldElement<u64>;

/// Points evaluated together in one pass over the graph.
const LANES: usize = 8;
/// First reconstruction attempt; grown geometrically up to `MAX_POINTS`.
const INITIAL_POINTS: usize = 16;
pub(super) const MAX_POINTS: usize = 1024;
/// Points held back from each first-prime reconstruction to check it.
const CHECK_POINTS: usize = 2;
/// Reconstruction primes tried before declining (unlucky ones included).
const MAX_PRIMES: usize = 320;
/// Bytes of point values kept for the first prime's reconstruction.
const MAX_VALUE_BYTES: usize = 384 << 20;
/// Bytes of leaf-support bitsets the backward pass may be priced with.
const MAX_SUPPORT_BYTES: usize = 256 << 20;

pub(super) mod proof;

/// Reconstruction primes: a deterministic set of 62-bit primes, so word
/// arithmetic never overflows. Proof primes ([`proof`]) lie above them.
fn primes() -> &'static [u64] {
    static RECONSTRUCTION: OnceLock<Vec<u64>> = OnceLock::new();
    RECONSTRUCTION.get_or_init(|| PrimeIteratorU64::new(1u64 << 62).take(MAX_PRIMES).collect())
}

/// `numerator / denominator` with dense integer coefficients, lowest degree
/// first, in the fiber's single remaining variable (or none).
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Fraction {
    pub(super) numerator: Vec<Integer>,
    pub(super) denominator: Vec<Integer>,
}

/// Dense coefficients, lowest degree first, of a polynomial whose only
/// active variable is `variable`; `None` if another variable occurs.
pub(super) fn dense(
    polynomial: &MultivariatePolynomial<IntegerRing, u16>,
    variable: Option<usize>,
) -> Option<Vec<Integer>> {
    // Symbolica cannot iterate exponents without variables.
    if polynomial.nvars() == 0 {
        return Some(polynomial.coefficients.clone());
    }
    let mut out = Vec::new();
    for (coefficient, exponents) in polynomial
        .coefficients
        .iter()
        .zip(polynomial.exponents_iter())
    {
        let mut degree = 0usize;
        for (index, &e) in exponents.iter().enumerate() {
            if e == 0 {
                continue;
            }
            if Some(index) != variable {
                return None;
            }
            degree = e as usize;
        }
        if out.len() <= degree {
            out.resize(degree + 1, Integer::zero());
        }
        out[degree] += coefficient;
    }
    Some(out)
}

/// The polynomial over `variables` whose [`dense`] coefficients in
/// `variable` are `coefficients`: the inverse of [`dense`], term for term.
pub(super) fn sparse(
    coefficients: &[Integer],
    variables: &std::sync::Arc<Vec<symbolica::poly::PolyVariable>>,
    variable: Option<usize>,
) -> MultivariatePolynomial<IntegerRing, u16> {
    let nonzero = coefficients.iter().filter(|c| !c.is_zero()).count();
    let mut p = MultivariatePolynomial::new(&Z, Some(nonzero), variables.clone());
    if variables.is_empty() {
        // [`dense`] copies a polynomial without variables as it is.
        return match coefficients.first() {
            Some(c) if !c.is_zero() => p.constant(c.clone()),
            _ => p,
        };
    }
    let mut exponents = vec![0u16; variables.len()];
    for (degree, c) in coefficients.iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        match variable {
            Some(index) => {
                exponents[index] = u16::try_from(degree).expect("a dense degree fits its exponent")
            }
            None => assert_eq!(degree, 0, "a constant has no degree"),
        }
        p.append_monomial(c.clone(), &exponents);
    }
    p
}

/// A linear straight-line program in post-order: every child precedes its
/// parents. A node is either a leaf (with its leaf index) or a rule, possibly
/// empty, combining children with coefficient indices.
pub(super) struct Program {
    pub(super) offsets: Vec<u32>,
    pub(super) leaf: Vec<u32>,
    pub(super) children: Vec<u32>,
    pub(super) coefficient: Vec<u32>,
    pub(super) coefficients: Vec<Fraction>,
    pub(super) roots: Vec<u32>,
    pub(super) leaves: usize,
}

pub(super) const NO_LEAF: u32 = u32::MAX;

/// A reconstructed entry: `numerator / denominator` over `Q` with a monic
/// denominator, coefficients lowest degree first.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Function {
    pub(super) numerator: Vec<Rational>,
    pub(super) denominator: Vec<Rational>,
}

/// Rows of the reconstructed matrix: per root, its nonzero leaves in
/// increasing leaf order.
pub(super) type Rows = Vec<Vec<(u32, Function)>>;

/// Why the modular replay declined; the caller replays exactly.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum Decline {
    Points,
    Primes,
    Degrees,
    Memory,
    Verification,
    /// The proven bounds need more points, primes or work than allowed.
    Proof,
    /// An atom exponent or a proven degree overflows its integer type.
    Overflow,
    /// Bounding the rows would hold more than
    /// [`proof::MAX_PROOF_BYTES`] of atom maps.
    ProofMemory,
}

/// Counters for progress reports.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Telemetry {
    pub(super) points: usize,
    pub(super) primes: usize,
    pub(super) passes: usize,
    pub(super) max_degree: usize,
    pub(super) restrictions: usize,
    pub(super) forward: bool,
    /// Seconds in graph passes, field interpolation and integer lifting.
    pub(super) evaluation: f64,
    pub(super) interpolation: f64,
    pub(super) lifting: f64,
    /// The acceptance proof's bounds and work.
    pub(super) proof: proof::ProofTelemetry,
    /// Whether the proof's planned work was admitted, so that
    /// reconstruction ran.
    pub(super) admitted: bool,
}

/// Coefficient images modulo one prime, flattened.
struct Images {
    field: Zp64,
    offsets: Vec<u32>,
    numerators: Vec<E>,
    denominator_offsets: Vec<u32>,
    denominators: Vec<E>,
}

fn reduce(field: &Zp64, value: &Integer) -> E {
    value.to_finite_field(field)
}

fn horner(field: &Zp64, coefficients: &[E], x: E) -> E {
    let mut value = field.zero();
    for c in coefficients.iter().rev() {
        value = field.add(field.mul(value, x), *c);
    }
    value
}

impl Program {
    fn images(&self, prime: u64) -> Option<Images> {
        let field = Zp64::new(prime);
        let mut images = Images {
            offsets: Vec::with_capacity(self.coefficients.len() + 1),
            numerators: Vec::new(),
            denominator_offsets: Vec::with_capacity(self.coefficients.len() + 1),
            denominators: Vec::new(),
            field,
        };
        images.offsets.push(0);
        images.denominator_offsets.push(0);
        for fraction in &self.coefficients {
            let start = images.denominators.len();
            images.denominators.extend(
                fraction
                    .denominator
                    .iter()
                    .map(|c| reduce(&images.field, c)),
            );
            // A denominator vanishing modulo the prime makes it unlucky.
            if images.denominators[start..]
                .iter()
                .all(|c| images.field.is_zero(c))
            {
                return None;
            }
            images
                .numerators
                .extend(fraction.numerator.iter().map(|c| reduce(&images.field, c)));
            images.offsets.push(images.numerators.len() as u32);
            images
                .denominator_offsets
                .push(images.denominators.len() as u32);
        }
        Some(images)
    }

    /// The subprogram of the roots `keep` (indices into `roots`, kept in
    /// that order) and the original index of each of its leaves.
    fn restrict(&self, keep: &[usize]) -> (Program, Vec<u32>) {
        let nodes = self.leaf.len();
        let mut reached = vec![false; nodes];
        for &r in keep {
            reached[self.roots[r] as usize] = true;
        }
        // Parents follow their children, so one descending sweep suffices.
        for node in (0..nodes).rev() {
            if reached[node] {
                for edge in self.offsets[node] as usize..self.offsets[node + 1] as usize {
                    reached[self.children[edge] as usize] = true;
                }
            }
        }
        let mut position = vec![u32::MAX; nodes];
        let mut coefficient_position = vec![u32::MAX; self.coefficients.len()];
        let mut leaf_position = vec![u32::MAX; self.leaves];
        for node in 0..nodes {
            if reached[node] && self.leaf[node] != NO_LEAF {
                leaf_position[self.leaf[node] as usize] = 0;
            }
        }
        let mut leaf_map = Vec::new();
        for (leaf, slot) in leaf_position.iter_mut().enumerate() {
            if *slot == 0 {
                *slot = leaf_map.len() as u32;
                leaf_map.push(leaf as u32);
            }
        }
        let mut out = Program {
            offsets: vec![0],
            leaf: Vec::new(),
            children: Vec::new(),
            coefficient: Vec::new(),
            coefficients: Vec::new(),
            roots: Vec::new(),
            leaves: leaf_map.len(),
        };
        for node in (0..nodes).filter(|n| reached[*n]) {
            position[node] = out.leaf.len() as u32;
            let leaf = self.leaf[node];
            out.leaf.push(if leaf == NO_LEAF {
                NO_LEAF
            } else {
                leaf_position[leaf as usize]
            });
            for edge in self.offsets[node] as usize..self.offsets[node + 1] as usize {
                out.children.push(position[self.children[edge] as usize]);
                let c = self.coefficient[edge] as usize;
                if coefficient_position[c] == u32::MAX {
                    coefficient_position[c] = out.coefficients.len() as u32;
                    out.coefficients.push(self.coefficients[c].clone());
                }
                out.coefficient.push(coefficient_position[c]);
            }
            out.offsets.push(out.children.len() as u32);
        }
        out.roots = keep
            .iter()
            .map(|&r| position[self.roots[r] as usize])
            .collect();
        (out, leaf_map)
    }

    /// Coefficient values at `LANES` points, and which lanes are regular (no
    /// coefficient denominator vanishes there).
    fn coefficient_values(
        &self,
        images: &Images,
        xs: &[E; LANES],
    ) -> (Vec<[E; LANES]>, [bool; LANES]) {
        let field = &images.field;
        let count = self.coefficients.len();
        let mut values = vec![[field.zero(); LANES]; count];
        let mut inverses = vec![[field.one(); LANES]; count];
        let mut regular = [true; LANES];
        for c in 0..count {
            let n = &images.numerators[images.offsets[c] as usize..images.offsets[c + 1] as usize];
            let d = &images.denominators[images.denominator_offsets[c] as usize
                ..images.denominator_offsets[c + 1] as usize];
            for lane in 0..LANES {
                values[c][lane] = horner(field, n, xs[lane]);
                let den = horner(field, d, xs[lane]);
                if field.is_zero(&den) {
                    regular[lane] = false;
                } else {
                    inverses[c][lane] = den;
                }
            }
        }
        // Montgomery's batch inversion: one field inversion per lane.
        let mut prefix = vec![[field.one(); LANES]; count];
        let mut running = [field.one(); LANES];
        for c in 0..count {
            prefix[c] = running;
            for lane in 0..LANES {
                running[lane] = field.mul(running[lane], inverses[c][lane]);
            }
        }
        let mut inverse = [field.one(); LANES];
        for lane in 0..LANES {
            inverse[lane] = field.inv(&running[lane]);
        }
        for c in (0..count).rev() {
            for lane in 0..LANES {
                let den = inverses[c][lane];
                let inv = field.mul(inverse[lane], prefix[c][lane]);
                inverse[lane] = field.mul(inverse[lane], den);
                values[c][lane] = field.mul(values[c][lane], inv);
            }
        }
        (values, regular)
    }

    /// Values of every `(root, leaf)` entry at `LANES` points, row-major,
    /// and which lanes are regular (no reachable denominator vanishes).
    fn evaluate(
        &self,
        images: &Images,
        xs: &[E; LANES],
        pass: &Pass,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<(Vec<[E; LANES]>, [bool; LANES])> {
        let (values, regular) = self.coefficient_values(images, xs);
        let matrix = if pass.forward {
            self.forward(&images.field, &values, check)?
        } else {
            self.backward(&images.field, &values, &pass.uses, check)?
        };
        Ok((matrix, regular))
    }

    /// Propagate leaf vectors from the leaves up to the roots.
    fn backward(
        &self,
        field: &Zp64,
        values: &[[E; LANES]],
        uses: &[u32],
        check: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<[E; LANES]>> {
        let nodes = self.leaf.len();
        let mut remaining = uses.to_vec();
        let mut vectors: Vec<Vec<(u32, [E; LANES])>> = vec![Vec::new(); nodes];
        let mut scratch = vec![[field.zero(); LANES]; self.leaves];
        let mut touched = Vec::<u32>::new();
        let mut marked = vec![false; self.leaves];
        for node in 0..nodes {
            if node & 1023 == 1023 {
                check()?;
            }
            if self.leaf[node] != NO_LEAF {
                vectors[node] = vec![(self.leaf[node], [field.one(); LANES])];
                continue;
            }
            for edge in self.offsets[node] as usize..self.offsets[node + 1] as usize {
                let child = self.children[edge] as usize;
                let c = &values[self.coefficient[edge] as usize];
                for (leaf, v) in &vectors[child] {
                    let slot = &mut scratch[*leaf as usize];
                    if !marked[*leaf as usize] {
                        marked[*leaf as usize] = true;
                        touched.push(*leaf);
                    }
                    for lane in 0..LANES {
                        field.add_mul_assign(&mut slot[lane], c[lane], v[lane]);
                    }
                }
                remaining[child] -= 1;
                if remaining[child] == 0 {
                    vectors[child] = Vec::new();
                }
            }
            let mut out = Vec::with_capacity(touched.len());
            for leaf in touched.drain(..) {
                marked[leaf as usize] = false;
                let slot = std::mem::replace(&mut scratch[leaf as usize], [field.zero(); LANES]);
                if slot.iter().any(|v| !field.is_zero(v)) {
                    out.push((leaf, slot));
                }
            }
            vectors[node] = out;
        }
        let mut matrix = vec![[field.zero(); LANES]; self.roots.len() * self.leaves];
        for (row, &root) in self.roots.iter().enumerate() {
            for (leaf, v) in &vectors[root as usize] {
                matrix[row * self.leaves + *leaf as usize] = *v;
            }
        }
        Ok(matrix)
    }

    /// Push each root's weight down to the leaves, one root at a time.
    fn forward(
        &self,
        field: &Zp64,
        values: &[[E; LANES]],
        check: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<[E; LANES]>> {
        let nodes = self.leaf.len();
        let zero = [field.zero(); LANES];
        let mut weight = vec![zero; nodes];
        let mut live = vec![false; nodes];
        let mut matrix = vec![zero; self.roots.len() * self.leaves];
        for (row, &root) in self.roots.iter().enumerate() {
            check()?;
            weight[root as usize] = [field.one(); LANES];
            live[root as usize] = true;
            for node in (0..=root as usize).rev() {
                if !live[node] {
                    continue;
                }
                live[node] = false;
                let w = std::mem::replace(&mut weight[node], zero);
                if self.leaf[node] != NO_LEAF {
                    matrix[row * self.leaves + self.leaf[node] as usize] = w;
                    continue;
                }
                if w.iter().all(|v| field.is_zero(v)) {
                    continue;
                }
                for edge in self.offsets[node] as usize..self.offsets[node + 1] as usize {
                    let child = self.children[edge] as usize;
                    let c = &values[self.coefficient[edge] as usize];
                    let slot = &mut weight[child];
                    for lane in 0..LANES {
                        field.add_mul_assign(&mut slot[lane], c[lane], w[lane]);
                    }
                    live[child] = true;
                }
            }
        }
        Ok(matrix)
    }
}

/// How a program is propagated: per root from the top when the roots'
/// reachable edges are fewer than the leaf supports below every edge.
struct Pass {
    forward: bool,
    uses: Vec<u32>,
}

/// Bytes of one leaf-support bitset per node, `None` on overflow.
fn support_bytes(nodes: usize, leaves: usize) -> Option<usize> {
    nodes
        .checked_mul(leaves.div_ceil(64).max(1))?
        .checked_mul(std::mem::size_of::<u64>())
}

impl Pass {
    fn new(program: &Program, check: &dyn Fn() -> Result<()>) -> Result<Self> {
        let nodes = program.leaf.len();
        // Remaining parents of each node, plus one per root occurrence so
        // root values are never released.
        let mut uses = vec![0u32; nodes];
        for &child in &program.children {
            uses[child as usize] += 1;
        }
        for &root in &program.roots {
            uses[root as usize] += 1;
        }
        // Backward work: the leaf support of every edge's child. Pricing it
        // needs one bitset per node; beyond the budget, propagate forward,
        // whose working set is one weight per node.
        let words = program.leaves.div_ceil(64).max(1);
        if support_bytes(nodes, program.leaves).is_none_or(|b| b > MAX_SUPPORT_BYTES) {
            return Ok(Self {
                forward: true,
                uses,
            });
        }
        let mut support = vec![0u64; nodes * words];
        let mut backward = 0usize;
        for node in 0..nodes {
            if node & 4095 == 4095 {
                check()?;
            }
            let leaf = program.leaf[node];
            if leaf != NO_LEAF {
                support[node * words + leaf as usize / 64] |= 1 << (leaf % 64);
                continue;
            }
            for edge in program.offsets[node] as usize..program.offsets[node + 1] as usize {
                let child = program.children[edge] as usize;
                for w in 0..words {
                    let bits = support[child * words + w];
                    backward += bits.count_ones() as usize;
                    support[node * words + w] |= bits;
                }
            }
        }
        drop(support);
        // Forward work: the edges reachable from every root, stopping as
        // soon as it exceeds the backward work.
        let mut forward = 0usize;
        let mut stamp = vec![u32::MAX; nodes];
        let mut stack = Vec::new();
        'roots: for (row, &root) in program.roots.iter().enumerate() {
            check()?;
            stack.push(root);
            stamp[root as usize] = row as u32;
            while let Some(node) = stack.pop() {
                let range = program.offsets[node as usize] as usize
                    ..program.offsets[node as usize + 1] as usize;
                forward += range.len();
                if forward > backward {
                    stack.clear();
                    break 'roots;
                }
                for edge in range {
                    let child = program.children[edge];
                    if stamp[child as usize] != row as u32 {
                        stamp[child as usize] = row as u32;
                        stack.push(child);
                    }
                }
            }
        }
        Ok(Self {
            forward: forward <= backward,
            uses,
        })
    }
}

/// Deterministic pseudo-random points of a prime field, distinct per index.
fn point(field: &Zp64, salt: u64, index: u64) -> E {
    let mut hash = blake3::Hasher::new();
    hash.update(b"rustflow-modular-replay-v1");
    hash.update(&field.get_prime().to_le_bytes());
    hash.update(&salt.to_le_bytes());
    hash.update(&index.to_le_bytes());
    let bytes = hash.finalize();
    let raw = u64::from_le_bytes(bytes.as_bytes()[..8].try_into().unwrap());
    field.to_element(raw % field.get_prime())
}

/// Bytes of `points` entry values of every `(root, leaf)` pair, `None` on
/// overflow.
fn value_bytes(program: &Program, points: usize) -> Option<usize> {
    program
        .roots
        .len()
        .checked_mul(program.leaves)?
        .max(1)
        .checked_mul(points)?
        .checked_mul(std::mem::size_of::<E>())
}

/// Regular points and the entry values there, accumulated over passes.
struct Samples {
    xs: Vec<E>,
    // Per point, row-major entry values.
    values: Vec<Vec<E>>,
    next: u64,
    passes: usize,
    seconds: f64,
}

impl Samples {
    fn new() -> Self {
        Self {
            xs: Vec::new(),
            values: Vec::new(),
            next: 0,
            passes: 0,
            seconds: 0.0,
        }
    }

    /// Evaluate until at least `count` regular, distinct points are known.
    fn extend(
        &mut self,
        program: &Program,
        images: &Images,
        pass: &Pass,
        salt: u64,
        count: usize,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<std::result::Result<(), Decline>> {
        let field = &images.field;
        while self.xs.len() < count {
            if value_bytes(program, self.xs.len() + LANES).is_none_or(|b| b > MAX_VALUE_BYTES) {
                return Ok(Err(Decline::Memory));
            }
            // A singular lane is skipped; give up if most points are singular.
            if self.next as usize > 4 * MAX_POINTS {
                return Ok(Err(Decline::Points));
            }
            let mut xs = [field.zero(); LANES];
            for (lane, x) in xs.iter_mut().enumerate() {
                *x = point(field, salt, self.next + lane as u64);
            }
            self.next += LANES as u64;
            let started = std::time::Instant::now();
            let (matrix, regular) = program.evaluate(images, &xs, pass, check)?;
            self.seconds += started.elapsed().as_secs_f64();
            self.passes += 1;
            for lane in 0..LANES {
                if !regular[lane] || self.xs.contains(&xs[lane]) {
                    continue;
                }
                self.xs.push(xs[lane]);
                self.values.push(matrix.iter().map(|v| v[lane]).collect());
            }
        }
        Ok(Ok(()))
    }

    fn column(&self, entry: usize, count: usize) -> Vec<E> {
        self.values[..count].iter().map(|v| v[entry]).collect()
    }
}

// Dense polynomials over a prime field, lowest degree first, trimmed.

fn trim(field: &Zp64, p: &mut Vec<E>) {
    while p.last().is_some_and(|c| field.is_zero(c)) {
        p.pop();
    }
}

fn evaluate_poly(field: &Zp64, p: &[E], x: E) -> E {
    horner(field, p, x)
}

/// Shared interpolation data of a point prefix: Newton divided-difference
/// inverses and the vanishing polynomial `prod (x - x_i)`.
struct Interpolation {
    count: usize,
    // inverse[i][j - 1] = 1 / (x_i - x_{i-j}) for 1 <= j <= i.
    inverse: Vec<Vec<E>>,
    vanishing: Vec<E>,
}

impl Interpolation {
    fn new(field: &Zp64, xs: &[E]) -> Self {
        let count = xs.len();
        let mut differences = Vec::with_capacity(count * count / 2);
        for i in 0..count {
            for j in 1..=i {
                differences.push(field.sub(xs[i], xs[i - j]));
            }
        }
        // Batch inversion; the points are distinct.
        let mut prefix = Vec::with_capacity(differences.len());
        let mut running = field.one();
        for d in &differences {
            prefix.push(running);
            running = field.mul(running, *d);
        }
        let mut inv = field.inv(&running);
        let mut inverted = vec![field.zero(); differences.len()];
        for k in (0..differences.len()).rev() {
            inverted[k] = field.mul(inv, prefix[k]);
            inv = field.mul(inv, differences[k]);
        }
        let mut inverse = Vec::with_capacity(count);
        let mut k = 0;
        for i in 0..count {
            inverse.push(inverted[k..k + i].to_vec());
            k += i;
        }
        let mut vanishing = vec![field.one()];
        for x in xs {
            // Multiply by (t - x).
            let mut next = vec![field.zero(); vanishing.len() + 1];
            for (k, c) in vanishing.iter().enumerate() {
                next[k + 1] = field.add(next[k + 1], *c);
                next[k] = field.sub(next[k], field.mul(*c, *x));
            }
            vanishing = next;
        }
        Self {
            count,
            inverse,
            vanishing,
        }
    }

    /// The interpolating polynomial of degree below `count`.
    fn polynomial(&self, field: &Zp64, xs: &[E], ys: &[E]) -> Vec<E> {
        let n = self.count;
        let mut c = ys[..n].to_vec();
        for j in 1..n {
            for i in (j..n).rev() {
                c[i] = field.mul(field.sub(c[i], c[i - 1]), self.inverse[i][j - 1]);
            }
        }
        let mut p = vec![field.zero(); n];
        let mut len = 0usize;
        for i in (0..n).rev() {
            // p = p * (t - x_i) + c_i
            if len > 0 {
                let mut carry = field.zero();
                for k in 0..len {
                    let shifted = carry;
                    carry = p[k];
                    p[k] = field.sub(shifted, field.mul(p[k], xs[i]));
                }
                p[len] = carry;
                len += 1;
            }
            if len == 0 {
                p[0] = c[i];
                len = 1;
            } else {
                p[0] = field.add(p[0], c[i]);
            }
        }
        p.truncate(len);
        trim(field, &mut p);
        p
    }
}

/// `a = q b + r` over a prime field; `b` is nonzero and trimmed.
fn divide(field: &Zp64, a: &[E], b: &[E]) -> (Vec<E>, Vec<E>) {
    let mut r = a.to_vec();
    trim(field, &mut r);
    if r.len() < b.len() {
        return (Vec::new(), r);
    }
    let lead = field.inv(b.last().unwrap());
    let mut q = vec![field.zero(); r.len() - b.len() + 1];
    for k in (0..q.len()).rev() {
        let c = field.mul(r[k + b.len() - 1], lead);
        q[k] = c;
        if !field.is_zero(&c) {
            for (i, bi) in b.iter().enumerate() {
                field.sub_mul_assign(&mut r[k + i], c, *bi);
            }
        }
    }
    r.truncate(b.len() - 1);
    trim(field, &mut r);
    (q, r)
}

fn sub_mul(field: &Zp64, a: &[E], q: &[E], b: &[E]) -> Vec<E> {
    let mut out = a.to_vec();
    if !q.is_empty() && !b.is_empty() {
        out.resize(out.len().max(q.len() + b.len() - 1), field.zero());
        for (i, qi) in q.iter().enumerate() {
            if field.is_zero(qi) {
                continue;
            }
            for (j, bj) in b.iter().enumerate() {
                field.sub_mul_assign(&mut out[i + j], *qi, *bj);
            }
        }
    }
    trim(field, &mut out);
    out
}

/// Maximal-quotient rational reconstruction of `p mod vanishing`: the
/// candidate `r / t` of least total degree, with `t` monic and coprime to
/// `r`. `None` if no quotient of degree at least two singles one out.
fn rational_function(field: &Zp64, vanishing: &[E], p: &[E]) -> Option<(Vec<E>, Vec<E>)> {
    if p.is_empty() {
        return Some((Vec::new(), vec![field.one()]));
    }
    let (mut r0, mut r1) = (vanishing.to_vec(), p.to_vec());
    let (mut t0, mut t1) = (Vec::<E>::new(), vec![field.one()]);
    let mut best: Option<(usize, Vec<E>, Vec<E>)> = None;
    while !r1.is_empty() {
        let (q, r2) = divide(field, &r0, &r1);
        let degree = q.len() - 1;
        if best.as_ref().is_none_or(|(d, _, _)| degree > *d) {
            best = Some((degree, r1.clone(), t1.clone()));
        }
        let t2 = sub_mul(field, &t0, &q, &t1);
        (r0, r1) = (r1, r2);
        (t0, t1) = (t1, t2);
    }
    let (degree, mut r, mut t) = best?;
    if degree < 2 || t.is_empty() {
        return None;
    }
    // gcd(r, t) = 1, else the candidate is not reduced.
    let (mut a, mut b) = (t.clone(), r.clone());
    while !b.is_empty() {
        let (_, rem) = divide(field, &a, &b);
        (a, b) = (b, rem);
    }
    if a.len() != 1 {
        return None;
    }
    let lead = field.inv(t.last().unwrap());
    for c in r.iter_mut().chain(t.iter_mut()) {
        *c = field.mul(*c, lead);
    }
    Some((r, t))
}

fn agrees(field: &Zp64, (r, t): &(Vec<E>, Vec<E>), x: E, y: E) -> bool {
    let den = evaluate_poly(field, t, x);
    !field.is_zero(&den) && field.mul(y, den) == evaluate_poly(field, r, x)
}

/// One prime's normalized images of every entry, `None` for zero entries.
type PrimeImages = Vec<Option<(Vec<E>, Vec<E>)>>;

/// Reconstruct every entry over the first usable prime, growing the point
/// set until each candidate also matches the held-back points.
fn first_prime(
    program: &Program,
    pass: &Pass,
    telemetry: &mut Telemetry,
    primes: &mut impl Iterator<Item = u64>,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<(u64, PrimeImages), Decline>> {
    let entries = program.roots.len() * program.leaves;
    let (prime, images) = loop {
        let Some(prime) = primes.next() else {
            return Ok(Err(Decline::Primes));
        };
        telemetry.primes += 1;
        if let Some(images) = program.images(prime) {
            break (prime, images);
        }
    };
    let field = &images.field;
    let started = std::time::Instant::now();
    let mut samples = Samples::new();
    let mut solved: PrimeImages = vec![None; entries];
    let mut pending: Vec<usize> = (0..entries).collect();
    let mut count = INITIAL_POINTS;
    loop {
        if let Err(decline) =
            samples.extend(program, &images, pass, prime, count + CHECK_POINTS, check)?
        {
            return Ok(Err(decline));
        }
        let fit = samples.xs.len() - CHECK_POINTS;
        let interpolation = Interpolation::new(field, &samples.xs[..fit]);
        let mut unsolved = Vec::new();
        for (index, &entry) in pending.iter().enumerate() {
            if index & 63 == 63 {
                check()?;
            }
            let ys = samples.column(entry, samples.xs.len());
            if ys.iter().all(|y| field.is_zero(y)) {
                continue;
            }
            let p = interpolation.polynomial(field, &samples.xs, &ys);
            let candidate = rational_function(field, &interpolation.vanishing, &p).filter(|c| {
                (fit..samples.xs.len()).all(|k| agrees(field, c, samples.xs[k], ys[k]))
            });
            match candidate {
                Some(c) => solved[entry] = Some(c),
                None => unsolved.push(entry),
            }
        }
        pending = unsolved;
        if pending.is_empty() {
            break;
        }
        if count >= MAX_POINTS {
            return Ok(Err(Decline::Points));
        }
        count = (count + count / 2).min(MAX_POINTS);
    }
    telemetry.points += samples.xs.len();
    telemetry.passes += samples.passes;
    telemetry.evaluation += samples.seconds;
    telemetry.interpolation += started.elapsed().as_secs_f64() - samples.seconds;
    Ok(Ok((prime, solved)))
}

/// Images over a further prime with the first prime's degrees: exactly
/// enough points plus one spare and one check point. `None` if the prime
/// is unlucky (a vanishing denominator image or a degree drop).
fn next_prime(
    program: &Program,
    pass: &Pass,
    prime: u64,
    shape: &[Option<(usize, usize)>],
    telemetry: &mut Telemetry,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<Option<PrimeImages>, Decline>> {
    let Some(images) = program.images(prime) else {
        return Ok(Ok(None));
    };
    let field = &images.field;
    let needed = shape
        .iter()
        .flatten()
        .map(|(n, d)| n + d + 1)
        .max()
        .unwrap_or(1);
    // One spare point makes the maximal quotient at least two; one checks.
    let total = needed + 2;
    let started = std::time::Instant::now();
    let mut samples = Samples::new();
    if let Err(decline) = samples.extend(program, &images, pass, prime, total, check)? {
        return Ok(Err(decline));
    }
    let fit = samples.xs.len() - 1;
    let interpolation = Interpolation::new(field, &samples.xs[..fit]);
    let mut solved: PrimeImages = vec![None; shape.len()];
    for (entry, degrees) in shape.iter().enumerate() {
        if entry & 63 == 63 {
            check()?;
        }
        let ys = samples.column(entry, samples.xs.len());
        let Some((n, d)) = degrees else {
            if ys.iter().any(|y| !field.is_zero(y)) {
                // A nonzero image proves the first prime missed this entry.
                return Ok(Err(Decline::Degrees));
            }
            continue;
        };
        let p = interpolation.polynomial(field, &samples.xs, &ys);
        let Some(candidate) = rational_function(field, &interpolation.vanishing, &p) else {
            return Ok(Ok(None));
        };
        if candidate.0.len() != n + 1
            || candidate.1.len() != d + 1
            || !agrees(field, &candidate, samples.xs[fit], ys[fit])
        {
            return Ok(Ok(None));
        }
        solved[entry] = Some(candidate);
    }
    telemetry.points += samples.xs.len();
    telemetry.passes += samples.passes;
    telemetry.evaluation += samples.seconds;
    telemetry.interpolation += started.elapsed().as_secs_f64() - samples.seconds;
    Ok(Ok(Some(solved)))
}

/// A Chinese-remainder accumulator for one rational coefficient.
#[derive(Clone)]
struct Lift {
    residue: Integer,
    candidate: Option<Rational>,
    done: bool,
}

fn rational_image(field: &Zp64, value: &Rational) -> Option<E> {
    let den = reduce(field, value.denominator_ref());
    if field.is_zero(&den) {
        return None;
    }
    Some(field.mul(reduce(field, value.numerator_ref()), field.inv(&den)))
}

/// Reconstruct every entry of `program`'s root-by-leaf matrix over `Q`.
///
/// Entry sizes are very uneven: a few rows of top-sector targets can need
/// ten times more primes than all others. Rows whose coefficients are all
/// lifted drop out, and the program is pruned to the remaining roots
/// whenever they shrink by a quarter.
pub(super) fn reconstruct(
    program: &Program,
    telemetry: &mut Telemetry,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<Rows, Decline>> {
    let pass = Pass::new(program, check)?;
    telemetry.forward |= pass.forward;
    let mut primes = primes().iter().copied();
    let (first, images) = match first_prime(program, &pass, telemetry, &mut primes, check)? {
        Ok(found) => found,
        Err(decline) => return Ok(Err(decline)),
    };
    let shape = images
        .iter()
        .map(|e| e.as_ref().map(|(n, d)| (n.len() - 1, d.len() - 1)))
        .collect::<Vec<_>>();
    telemetry.max_degree = shape
        .iter()
        .flatten()
        .map(|(n, d)| n.max(d))
        .copied()
        .max()
        .unwrap_or(0);
    // Unknowns: numerator coefficients and non-leading denominator ones.
    let unknowns = |entry: &(Vec<E>, Vec<E>)| -> Vec<E> {
        entry
            .0
            .iter()
            .chain(&entry.1[..entry.1.len() - 1])
            .copied()
            .collect()
    };
    let field = Zp64::new(first);
    let mut modulus = Integer::from(first);
    let mut lifts = images
        .iter()
        .map(|entry| {
            entry
                .as_ref()
                .map(|entry| {
                    unknowns(entry)
                        .into_iter()
                        .map(|c| {
                            let residue = field.to_integer(&c);
                            Lift {
                                candidate: Rational::maximal_quotient_reconstruction(
                                    &residue, &modulus, None,
                                )
                                .ok(),
                                residue,
                                done: false,
                            }
                        })
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default()
        })
        .collect::<Vec<_>>();
    let leaves = program.leaves;
    let rows = program.roots.len();
    // The program of the active roots, its roots and original leaf indices.
    let mut pruned: Option<(Program, Pass)> = None;
    let mut roots = (0..rows).collect::<Vec<_>>();
    let mut leaf_map = (0..leaves as u32).collect::<Vec<_>>();
    let mut unlucky = 0;
    loop {
        let done = |r: usize| {
            lifts[r * leaves..(r + 1) * leaves]
                .iter()
                .flatten()
                .all(|l| l.done)
        };
        let active = roots
            .iter()
            .copied()
            .filter(|&r| !done(r))
            .collect::<Vec<_>>();
        if active.is_empty() {
            break;
        }
        if active.len() * 4 <= roots.len() * 3 {
            let (sub, map) = program.restrict(&active);
            let pass = Pass::new(&sub, check)?;
            telemetry.restrictions += 1;
            telemetry.forward |= pass.forward;
            pruned = Some((sub, pass));
            roots = active;
            leaf_map = map;
        }
        let Some(prime) = primes.next() else {
            return Ok(Err(Decline::Primes));
        };
        telemetry.primes += 1;
        let current = pruned.as_ref();
        let (program, pass) = match current {
            Some((sub, pass)) => (sub, pass),
            None => (program, &pass),
        };
        let entry = |row: usize, leaf: usize| roots[row] * leaves + leaf_map[leaf] as usize;
        let local_shape = (0..roots.len())
            .flat_map(|row| (0..leaf_map.len()).map(move |leaf| (row, leaf)))
            .map(|(row, leaf)| shape[entry(row, leaf)])
            .collect::<Vec<_>>();
        let images = match next_prime(program, pass, prime, &local_shape, telemetry, check)? {
            Ok(Some(images)) => images,
            Ok(None) => {
                unlucky += 1;
                if unlucky > 4 {
                    return Ok(Err(Decline::Degrees));
                }
                continue;
            }
            Err(decline) => return Ok(Err(decline)),
        };
        let field = Zp64::new(prime);
        let p = Integer::from(prime);
        let product = &modulus * &p;
        let started = std::time::Instant::now();
        for (local, image) in images.iter().enumerate() {
            let Some(image) = image else {
                continue;
            };
            if local & 63 == 63 {
                check()?;
            }
            let entry = entry(local / leaf_map.len(), local % leaf_map.len());
            for (lift, r) in lifts[entry].iter_mut().zip(unknowns(image)) {
                if lift.done {
                    continue;
                }
                if let Some(candidate) = &lift.candidate
                    && rational_image(&field, candidate) == Some(r)
                {
                    lift.done = true;
                    continue;
                }
                let residue = std::mem::replace(&mut lift.residue, Integer::zero());
                lift.residue = Integer::chinese_remainder(
                    residue,
                    field.to_integer(&r),
                    modulus.clone(),
                    p.clone(),
                );
                if lift.residue.is_negative() {
                    lift.residue += &product;
                }
                lift.candidate =
                    Rational::maximal_quotient_reconstruction(&lift.residue, &product, None).ok();
            }
        }
        modulus = product;
        telemetry.lifting += started.elapsed().as_secs_f64();
    }
    let mut out: Rows = vec![Vec::new(); rows];
    for (entry, (image, lifts)) in images.iter().zip(lifts).enumerate() {
        let Some((n, _)) = image else {
            continue;
        };
        let mut lifted = lifts.into_iter().map(|l| l.candidate.expect("stable lift"));
        let numerator = lifted.by_ref().take(n.len()).collect();
        let mut denominator = lifted.collect::<Vec<_>>();
        denominator.push(Rational::one());
        out[entry / leaves].push((
            (entry % leaves) as u32,
            Function {
                numerator,
                denominator,
            },
        ));
    }
    Ok(Ok(out))
}

/// Reconstruct and prove, planning at most `max_work` proof work units
/// ([`proof::MAX_PROOF_WORK`] when the exact replay's cost is unknown);
/// `Err(Decline)` asks for exact replay.
#[cfg_attr(not(test), allow(dead_code))]
pub(super) fn replay(
    program: &Program,
    telemetry: &mut Telemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<Rows, Decline>> {
    replay_with(program, telemetry, max_work, check, None)
}

/// [`replay`], checking the proof's primes on `helpers` ([`proof::prove_with`]).
pub(in crate::native) fn replay_with(
    program: &Program,
    telemetry: &mut Telemetry,
    max_work: u128,
    check: &dyn Fn() -> Result<()>,
    helpers: Option<proof::ProofHelpers<'_>>,
) -> Result<std::result::Result<Rows, Decline>> {
    // Per-entry tables are allocated before the first point is sampled;
    // price them like the first points' values.
    if value_bytes(program, INITIAL_POINTS + CHECK_POINTS).is_none_or(|b| b > MAX_VALUE_BYTES) {
        return Ok(Err(Decline::Memory));
    }
    let started = std::time::Instant::now();
    let bounds = proof::row_bounds(program, &mut telemetry.proof, check)?;
    telemetry.proof.bounds_seconds = started.elapsed().as_secs_f64();
    let bounds = match bounds {
        Ok(bounds) => bounds,
        Err(decline) => {
            // Bounds that cannot be formed cannot be proven on any budget.
            telemetry.proof.work = u128::MAX;
            return Ok(Err(decline));
        }
    };
    if let Err(decline) = proof::admit(program, &bounds, &mut telemetry.proof, max_work, check)? {
        return Ok(Err(decline));
    }
    telemetry.admitted = true;
    let rows = match reconstruct(program, telemetry, check)? {
        Ok(rows) => rows,
        Err(decline) => return Ok(Err(decline)),
    };
    if let Err(decline) = proof::prove_with(
        program,
        &bounds,
        &rows,
        &mut telemetry.proof,
        max_work,
        check,
        helpers,
    )? {
        return Ok(Err(decline));
    }
    Ok(Ok(rows))
}

#[cfg(test)]
mod tests;
