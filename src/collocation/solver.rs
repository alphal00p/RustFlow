//! The collocation equations of one cell in one lane, block after block.
//!
//! For the nodes `x_0 < ... ` of a cell, with `x_0` its start, the values of the
//! functions satisfy `sum_j D_ij y_c(x_j) - sum_c' A_cc'(x_i) y_c'(x_i) = 0` at
//! every node but the first. A coupled block is solved with a factorisation in
//! binary64 numbers and corrections: a correction has 53 bits, so the residual
//! `r - M d` needs only products of a long and a short number, and it is formed
//! without loss. The factorisation is repeated in long arithmetic if the
//! corrections do not converge.
use super::arithmetic::{Sum, Words, largest_product, scaled};
#[cfg(target_arch = "x86_64")]
use super::batch::{self, Batch, Eight, Equations};
use super::grid::Grid;
use super::{BlockPattern, SampleValues};
use crate::{Error, Result, RunContext};
use rug::{Complex, ops::CompleteRound};
use std::ops::Range;

#[cfg(target_arch = "x86_64")]
pub(super) mod threshold;

/// Solves with pseudo-random weights that measure the propagation of errors.
pub(super) const PROBES: usize = 12;
/// Factor on the largest of them, for errors that add up; `docs/collocation.md` has
/// the measured shares of estimates that are too small.
pub(super) const PROBE_FACTOR: f64 = 8.0;

/// The solutions that carry the errors.
#[derive(Clone, Copy, Debug)]
pub(super) struct Carried {
    /// How many of them are for the errors of the boundary; [`PROBES`] follow for
    /// all others.
    pub(super) boundary: usize,
    /// Whether those of the boundary have the error of one function each, with one more
    /// for changes of these errors on the way, and their moduli are added.
    pub(super) sum: bool,
}

impl Carried {
    pub(super) fn count(&self) -> usize {
        self.boundary + PROBES
    }

    /// The errors of one function from its probes, given by their moduli: that from
    /// the boundary and that from everything else.
    pub(super) fn errors(&self, moduli: impl Iterator<Item = f64>) -> [f64; 2] {
        let mut largest = [0.0_f64; 2];
        for (probe, size) in moduli.enumerate() {
            let boundary = probe < self.boundary;
            let kind = &mut largest[usize::from(!boundary)];
            // A failed estimate must not look small.
            *kind = if size.is_nan() {
                f64::INFINITY
            } else if boundary && self.sum {
                *kind + size
            } else {
                kind.max(size)
            };
        }
        let factor = if self.sum { 1.0 } else { PROBE_FACTOR };
        [factor * largest[0], PROBE_FACTOR * largest[1]]
    }
}
/// Bits that every correction must gain.
pub(super) const LEAST_GAIN: i32 = 3;
pub(super) const MAX_CORRECTIONS: usize = 400;
/// Largest number of equations of a block: 8 GiB for real factors in binary64. Factors in
/// longer numbers take about 112 bytes for every entry, fourteen times as much.
const MAX_UNKNOWNS: usize = 32_768;
/// Words of a long factorisation beyond those of the values.
const LONG_WORDS: usize = 2;

/// One coupled block with its entries inside and those to blocks before it.
pub(super) struct Block {
    pub(super) components: Vec<usize>,
    /// Row, column (both within the block) and entry of the pattern.
    pub(super) inside: Vec<(usize, usize, usize)>,
    /// Row within the block, component and entry of the pattern.
    outside: Vec<(usize, usize, usize)>,
}

/// The pattern sorted by blocks.
pub(super) struct Layout {
    pub(super) blocks: Vec<Block>,
}

impl Layout {
    pub(super) fn new(pattern: &BlockPattern) -> Self {
        let mut place = vec![(0, 0); pattern.dimension()];
        for (index, block) in pattern.blocks().iter().enumerate() {
            for (local, &component) in block.iter().enumerate() {
                place[component as usize] = (index, local);
            }
        }
        let mut blocks = pattern
            .blocks()
            .iter()
            .map(|block| Block {
                components: block.iter().map(|&c| c as usize).collect(),
                inside: Vec::new(),
                outside: Vec::new(),
            })
            .collect::<Vec<_>>();
        for (entry, &(row, column)) in pattern.entries().iter().enumerate() {
            let ((block, row), (other, local)) = (place[row as usize], place[column as usize]);
            if block == other {
                blocks[block].inside.push((row, local, entry));
            } else {
                blocks[block].outside.push((row, column as usize, entry));
            }
        }
        for block in &mut blocks {
            block.inside.sort_unstable();
            block.outside.sort_unstable();
        }
        Self { blocks }
    }
}

/// Real and imaginary parts.
#[derive(Clone, Debug)]
pub(super) struct Vector {
    pub(super) real: Words,
    pub(super) imaginary: Words,
}

impl Solution {
    /// Largest exponent of every function at the nodes, `None` for zero.
    pub(super) fn exponents(&self) -> Vec<Option<i32>> {
        let n = self.defect.len() / self.tail.len();
        (0..self.tail.len())
            .map(|c| {
                (c * n..(c + 1) * n)
                    .filter_map(|place| self.values.modulus_exponent(place))
                    .max()
            })
            .collect()
    }
}

impl Vector {
    fn modulus_exponent(&self, index: usize) -> Option<i32> {
        let exponent = self.exponent(index);
        (exponent > i32::MIN / 8).then_some(exponent)
    }

    pub(super) fn new(words: usize, length: usize) -> Self {
        Self {
            real: Words::new(words, length),
            imaginary: Words::new(words, length),
        }
    }

    pub(super) fn set(&mut self, index: usize, value: &Complex) {
        self.real.set(index, value.real());
        self.imaginary.set(index, value.imag());
    }

    pub(super) fn get(&self, index: usize) -> Complex {
        let bits = 64 * self.real.words() as u32;
        Complex::with_val(bits, (self.real.float(index), self.imaginary.float(index)))
    }

    fn exponent(&self, index: usize) -> i32 {
        self.real
            .exponent(index)
            .max(self.imaginary.exponent(index))
    }

    pub(super) fn modulus(&self, index: usize) -> f64 {
        self.real
            .binary64(index, 0)
            .hypot(self.imaginary.binary64(index, 0))
    }

    fn pair(&self, index: usize) -> Pair {
        (
            self.real.binary64(index, 0),
            self.imaginary.binary64(index, 0),
        )
    }
}

type Pair = (f64, f64);

/// A product `+- a[i] b[j]` of a long number and another one.
#[derive(Clone, Copy)]
struct Product<'a> {
    a: &'a Words,
    i: usize,
    b: &'a Words,
    j: usize,
    negate: bool,
}

/// `start + sum of products` of long numbers, into `target[index]`.
fn long_sum<const K: usize, const W: usize>(
    products: &[Product<'_>],
    target: &mut Words,
    index: usize,
) {
    let top = products
        .iter()
        .map(|p| largest_product(p.a, p.i, p.b, p.j))
        .max();
    let mut sum = Sum::<K, W>::below(top.unwrap_or(i32::MIN / 2));
    for p in products {
        sum.add_long(p.a, p.i, p.b, p.j, p.negate);
    }
    sum.store(target, index);
}

/// The two parts of `sum_k +- A_k y_k` as products, for an entry of a sample.
fn entry_products<'a>(
    sample: &'a SampleValues,
    index: usize,
    y: &'a Vector,
    j: usize,
    negate: bool,
    real: &mut Vec<Product<'a>>,
    imaginary: &mut Vec<Product<'a>>,
) {
    let product = |a, b, negate| Product {
        a,
        i: index,
        b,
        j,
        negate,
    };
    if !sample.real.is_zero(index) {
        real.push(product(&sample.real, &y.real, negate));
        imaginary.push(product(&sample.real, &y.imaginary, negate));
    }
    if let Some(a) = sample.imaginary.as_ref().filter(|a| !a.is_zero(index)) {
        real.push(product(a, &y.imaginary, !negate));
        imaginary.push(product(a, &y.real, negate));
    }
}

/// Dense factors with row exchanges.
enum Factors {
    Real(Vec<f64>),
    Complex(Vec<f64>, Vec<f64>),
    Long(Vec<Complex>),
}

/// The factorised equations of a block.
struct Factorisation {
    size: usize,
    factors: Factors,
    /// Row `i` of the factors is row `order[i]` of the equations.
    order: Vec<usize>,
    /// Row `i` of the equations was multiplied by `2^-scales[i]`.
    scales: Vec<i32>,
    /// Whether an unknown is `i` times a real solution of real equations.
    turned: Vec<bool>,
}

/// `z_c` with `y_c = i^turned_c z_c` such that the equations for `z` are real:
/// possible when every entry is real or imaginary and these fit together.
fn real_form(
    block: &Block,
    samples: &[&SampleValues],
    lane: usize,
    lanes: usize,
) -> Option<Vec<bool>> {
    let n = block.components.len();
    let mut neighbours = vec![Vec::new(); n];
    for &(row, column, entry) in &block.inside {
        let index = entry * lanes + lane;
        let present = |part: fn(&SampleValues) -> Option<&Words>| {
            samples
                .iter()
                .any(|s| part(s).is_some_and(|words| !words.is_zero(index)))
        };
        let imaginary = match (
            present(|s| Some(&s.real)),
            present(|s| s.imaginary.as_ref()),
        ) {
            (true, true) => return None,
            (false, false) => continue,
            (_, imaginary) => imaginary,
        };
        neighbours[row].push((column, imaginary));
        neighbours[column].push((row, imaginary));
    }
    let mut turned = vec![None; n];
    for root in 0..n {
        if turned[root].is_some() {
            continue;
        }
        turned[root] = Some(false);
        let mut waiting = vec![root];
        while let Some(c) = waiting.pop() {
            for &(other, imaginary) in &neighbours[c] {
                let expected = turned[c].map(|t| t != imaginary);
                if turned[other].is_none() {
                    turned[other] = expected;
                    waiting.push(other);
                } else if turned[other] != expected {
                    return None;
                }
            }
        }
    }
    turned.into_iter().collect()
}

impl Factorisation {
    /// Factorise the equations of a block; `None` for a vanishing pivot.
    fn new(
        block: &Block,
        grid: &Grid,
        samples: &[&SampleValues],
        lane: usize,
        lanes: usize,
        long: bool,
    ) -> Option<Self> {
        let (n, m) = (grid.len(), block.components.len());
        let size = (n - 1) * m;
        // Scales from the largest entry of every row.
        let mut scales = Vec::with_capacity(size);
        for i in 1..n {
            let largest = (1..n)
                .map(|j| grid.derivative.exponent(i * n + j))
                .max()
                .unwrap_or(0);
            scales.extend(std::iter::repeat_n(largest, m));
            for &(row, _, entry) in &block.inside {
                let index = entry * lanes + lane;
                let sample = samples[i - 1];
                let scale = &mut scales[(i - 1) * m + row];
                *scale = (*scale).max(sample.real.exponent(index));
                if let Some(a) = &sample.imaginary {
                    *scale = (*scale).max(a.exponent(index));
                }
            }
        }
        let turned = if long {
            None
        } else {
            real_form(block, samples, lane, lanes)
        };
        let factors = if long {
            Factors::Long(Self::long_matrix(block, grid, samples, lane, &scales))
        } else {
            let complex = turned.is_none();
            let mut real = vec![0.0; size * size];
            let mut imaginary = vec![0.0; if complex { size * size } else { 0 }];
            for i in 1..n {
                let sample = samples[i - 1];
                for c in 0..m {
                    let row = (i - 1) * m + c;
                    for j in 1..n {
                        real[row * size + (j - 1) * m + c] =
                            grid.derivative.binary64(i * n + j, scales[row]);
                    }
                }
                for &(c, column, entry) in &block.inside {
                    let row = (i - 1) * m + c;
                    let place = row * size + (i - 1) * m + column;
                    let index = entry * lanes + lane;
                    let a = sample.real.binary64(index, scales[row]);
                    let b = sample
                        .imaginary
                        .as_ref()
                        .map_or(0.0, |b| b.binary64(index, scales[row]));
                    match &turned {
                        // i^(t' - t) (a + i b), of which one part vanishes.
                        Some(turned) => {
                            real[place] -= if turned[c] == turned[column] {
                                a
                            } else if turned[c] {
                                b
                            } else {
                                -b
                            }
                        }
                        None => {
                            real[place] -= a;
                            imaginary[place] -= b;
                        }
                    }
                }
            }
            if complex {
                Factors::Complex(real, imaginary)
            } else {
                Factors::Real(real)
            }
        };
        let mut result = Self {
            size,
            factors,
            order: (0..size).collect(),
            scales,
            turned: turned.unwrap_or_default(),
        };
        let regular = match &mut result.factors {
            Factors::Real(a) => factorise([a], &mut result.order),
            Factors::Complex(a, b) => factorise([a, b], &mut result.order),
            Factors::Long(a) => factorise_long(a, &mut result.order),
        };
        regular.then_some(result)
    }

    fn long_matrix(
        block: &Block,
        grid: &Grid,
        samples: &[&SampleValues],
        lane: usize,
        scales: &[i32],
    ) -> Vec<Complex> {
        let (n, m) = (grid.len(), block.components.len());
        let size = (n - 1) * m;
        let bits = 64 * (grid.derivative.words() + LONG_WORDS) as u32;
        let mut matrix = vec![Complex::new(bits); size * size];
        for i in 1..n {
            for c in 0..m {
                for j in 1..n {
                    *matrix[((i - 1) * m + c) * size + (j - 1) * m + c].mut_real() +=
                        grid.derivative.float(i * n + j);
                }
            }
            for &(c, column, entry) in &block.inside {
                matrix[((i - 1) * m + c) * size + (i - 1) * m + column] -=
                    samples[i - 1].get(entry, lane);
            }
        }
        for (row, &scale) in matrix.chunks_exact_mut(size).zip(scales) {
            for value in row {
                *value >>= scale;
            }
        }
        matrix
    }

    /// Solve in place for `count` right-hand sides, `rhs[row * count + k]`, whose
    /// rows were already multiplied by the scales.
    fn solve(&self, real: &mut [f64], imaginary: &mut [f64], count: usize) {
        let m = self.turned.len().max(1);
        let turn = |real: &mut [f64], imaginary: &mut [f64], back: bool| {
            for row in (0..self.size).filter(|row| *self.turned.get(row % m).unwrap_or(&false)) {
                for k in row * count..(row + 1) * count {
                    // Times -i before and i after.
                    (real[k], imaginary[k]) = if back {
                        (-imaginary[k], real[k])
                    } else {
                        (imaginary[k], -real[k])
                    };
                }
            }
        };
        turn(real, imaginary, false);
        let permuted = |values: &[f64]| {
            self.order
                .iter()
                .flat_map(|&row| values[row * count..(row + 1) * count].iter().copied())
                .collect::<Vec<_>>()
        };
        let (mut a, mut b) = (permuted(real), permuted(imaginary));
        match &self.factors {
            Factors::Real(matrix) => {
                for part in [&mut a, &mut b] {
                    // Real systems have no imaginary part.
                    if part.iter().any(|&x| x != 0.0) {
                        substitute_real(matrix, self.size, part, count);
                    }
                }
            }
            Factors::Complex(re, im) => {
                substitute_complex(re, im, self.size, &mut a, &mut b, count);
            }
            Factors::Long(matrix) => {
                let bits = matrix[0].prec().0;
                for k in 0..count {
                    let mut x = (0..self.size)
                        .map(|row| {
                            Complex::with_val(bits, (a[row * count + k], b[row * count + k]))
                        })
                        .collect::<Vec<_>>();
                    substitute_long(matrix, &mut x);
                    for (row, x) in x.iter().enumerate() {
                        a[row * count + k] = x.real().to_f64();
                        b[row * count + k] = x.imag().to_f64();
                    }
                }
            }
        }
        real.copy_from_slice(&a);
        imaginary.copy_from_slice(&b);
        turn(real, imaginary, true);
    }
}

/// Columns that a factorisation finishes before it changes those to their right.
const PANEL: usize = 32;
/// Size up to which a matrix is one panel, because it stays in the cache.
const SMALL: usize = 256;
/// Columns to the right that are changed together, so that they stay there too.
const STRIP: usize = 256;

/// `a[row][j] -= sum_k a[row][k] a[k][j]` for `k` in `pivots`, all above `row`,
/// and `j` in `columns`, for real numbers (`P = 1`) or real and imaginary parts.
/// The products are subtracted one after the other in the order of `k`.
fn reduce<const P: usize>(
    a: &mut [&mut [f64]; P],
    n: usize,
    row: usize,
    pivots: Range<usize>,
    columns: Range<usize>,
) {
    let length = columns.len();
    let factor = |a: &[&mut [f64]; P], k: usize| a.each_ref().map(|part| part[row * n + k]);
    let mut k = pivots.start;
    while k + 4 <= pivots.end {
        let factors: [[f64; P]; 4] = std::array::from_fn(|m| factor(a, k + m));
        let mut parts = a.each_mut().map(|part| {
            let (above, below) = part.split_at_mut(row * n);
            let pivot = |m: usize| &above[(k + m) * n + columns.start..][..length];
            let rows = [pivot(0), pivot(1), pivot(2), pivot(3)];
            (&mut below[columns.clone()], rows)
        });
        match &mut parts[..] {
            [(x, [u, v, w, z])] => {
                let [f, g, h, l] = factors.map(|factor| factor[0]);
                let rows = u.iter().zip(*v).zip(w.iter().zip(*z));
                for (x, ((u, v), (w, z))) in x.iter_mut().zip(rows) {
                    *x = *x - f * u - g * v - h * w - l * z;
                }
            }
            [(x, re), (y, im)] => {
                let row = |m: usize| re[m].iter().zip(im[m]);
                let rows = row(0).zip(row(1)).zip(row(2).zip(row(3)));
                let [f, g] = [0, 1].map(|part| factors.map(|factor| factor[part]));
                for ((x, y), ((a, b), (c, d))) in x.iter_mut().zip(y.iter_mut()).zip(rows) {
                    *x = *x
                        - (f[0] * a.0 - g[0] * a.1)
                        - (f[1] * b.0 - g[1] * b.1)
                        - (f[2] * c.0 - g[2] * c.1)
                        - (f[3] * d.0 - g[3] * d.1);
                    *y = *y
                        - (f[0] * a.1 + g[0] * a.0)
                        - (f[1] * b.1 + g[1] * b.0)
                        - (f[2] * c.1 + g[2] * c.0)
                        - (f[3] * d.1 + g[3] * d.0);
                }
            }
            _ => unreachable!("one or two parts"),
        }
        k += 4;
    }
    for k in k..pivots.end {
        let factor = factor(a, k);
        if factor.iter().all(|&f| f == 0.0) {
            continue;
        }
        let mut parts = a.each_mut().map(|part| {
            let (above, below) = part.split_at_mut(row * n);
            (
                &mut below[columns.clone()],
                &above[k * n + columns.start..][..length],
            )
        });
        match (&mut parts[..], &factor[..]) {
            ([(x, u)], [f]) => {
                for (x, u) in x.iter_mut().zip(*u) {
                    *x -= f * u;
                }
            }
            ([(x, u), (y, v)], [f, g]) => {
                for ((x, y), (u, v)) in x.iter_mut().zip(y.iter_mut()).zip(u.iter().zip(*v)) {
                    *x -= f * u - g * v;
                    *y -= f * v + g * u;
                }
            }
            _ => unreachable!("one or two parts"),
        }
    }
}

/// Factorise in place with row exchanges; `false` for a vanishing pivot. The
/// panels change the order of the work only, not the bits of the result.
fn factorise<const P: usize>(mut a: [&mut [f64]; P], order: &mut [usize]) -> bool {
    let n = order.len();
    let panel = if n <= SMALL { SMALL } else { PANEL };
    for first in (0..n).step_by(panel) {
        let last = (first + panel).min(n);
        for c in first..last {
            let entry = |a: &[&mut [f64]; P], i: usize| a.each_ref().map(|part| part[i * n + c]);
            let size = |a: &[&mut [f64]; P], i: usize| {
                let value = entry(a, i);
                if P == 1 {
                    value[0].abs()
                } else {
                    value.iter().map(|x| x * x).sum()
                }
            };
            let mut pivot = (c, size(&a, c));
            for i in c + 1..n {
                let size = size(&a, i);
                if size > pivot.1 {
                    pivot = (i, size);
                }
            }
            if pivot.0 != c {
                order.swap(c, pivot.0);
                for part in &mut a {
                    let (above, below) = part.split_at_mut(pivot.0 * n);
                    above[c * n..(c + 1) * n].swap_with_slice(&mut below[..n]);
                }
            }
            let value = entry(&a, c);
            let inverse = if P == 1 { value[0] } else { pivot.1 }.recip();
            if !inverse.is_finite() {
                return false;
            }
            for i in c + 1..n {
                let other = entry(&a, i);
                if other.iter().all(|&x| x == 0.0) {
                    continue;
                }
                if P == 1 {
                    a[0][i * n + c] = other[0] * inverse;
                } else {
                    let (p, q) = (value[0] * inverse, -value[1] * inverse);
                    let (x, y) = (other[0], other[1]);
                    a[0][i * n + c] = x * p - y * q;
                    a[1][i * n + c] = x * q + y * p;
                }
                reduce(&mut a, n, i, c..c + 1, c + 1..last);
            }
        }
        for start in (last..n).step_by(STRIP) {
            let columns = start..(start + STRIP).min(n);
            for row in first + 1..n {
                reduce(&mut a, n, row, first..row.min(last), columns.clone());
            }
        }
    }
    true
}

fn factorise_long(a: &mut [Complex], order: &mut [usize]) -> bool {
    let n = order.len();
    for c in 0..n {
        let size = |a: &[Complex], i: usize| {
            a[i * n + c]
                .norm_ref()
                .complete(a[0].prec())
                .into_real_imag()
                .0
        };
        let mut pivot = c;
        for i in c + 1..n {
            if size(a, i) > size(a, pivot) {
                pivot = i;
            }
        }
        if a[pivot * n + c].is_zero() {
            return false;
        }
        if pivot != c {
            order.swap(c, pivot);
            for j in 0..n {
                a.swap(c * n + j, pivot * n + j);
            }
        }
        let inverse = a[c * n + c].clone().recip();
        for i in c + 1..n {
            if a[i * n + c].is_zero() {
                continue;
            }
            a[i * n + c] *= &inverse;
            let factor = a[i * n + c].clone();
            let (above, below) = a.split_at_mut(i * n);
            for j in c + 1..n {
                below[j] -= &factor * &above[c * n + j];
            }
        }
    }
    true
}

/// `x[row] -= factor x[other]` for rows of `count` numbers.
#[inline(always)]
fn eliminate(x: &mut [f64], row: usize, other: usize, count: usize, factor: f64) {
    if factor == 0.0 {
        return;
    }
    let (low, high) = x.split_at_mut(row.max(other) * count);
    let low = &mut low[row.min(other) * count..][..count];
    let high = &mut high[..count];
    let (target, from) = if row > other {
        (high, low)
    } else {
        (low, high)
    };
    for (value, other) in target.iter_mut().zip(from) {
        *value -= factor * *other;
    }
}

/// `x[row] -= (f + i g) x[other]` for rows of `count` complex numbers.
#[inline(always)]
fn eliminate_complex(
    [x, y]: [&mut [f64]; 2],
    row: usize,
    other: usize,
    count: usize,
    (f, g): (f64, f64),
) {
    if f == 0.0 && g == 0.0 {
        return;
    }
    let (start, first, last) = (row * count, row.min(other), row.max(other));
    let (x_low, x_high) = x.split_at_mut(last * count);
    let (y_low, y_high) = y.split_at_mut(last * count);
    let (x_low, y_low) = (&mut x_low[first * count..], &mut y_low[first * count..]);
    let (target, from) = if start == last * count {
        ((x_high, y_high), (x_low, y_low))
    } else {
        ((x_low, y_low), (x_high, y_high))
    };
    let (x, y) = (&mut target.0[..count], &mut target.1[..count]);
    let (u, v) = (&from.0[..count], &from.1[..count]);
    for k in 0..count {
        x[k] -= f * u[k] - g * v[k];
        y[k] -= f * v[k] + g * u[k];
    }
}

/// Rows of a length known to the compiler are several times faster: the errors
/// have always the same number of columns.
fn substitute_real(a: &[f64], n: usize, x: &mut [f64], count: usize) {
    if count == 2 * PROBES {
        substitute_real_rows(a, n, x, 2 * PROBES);
    } else {
        substitute_real_rows(a, n, x, count);
    }
}

#[inline(always)]
fn substitute_real_rows(a: &[f64], n: usize, x: &mut [f64], count: usize) {
    for i in 0..n {
        for j in 0..i {
            eliminate(x, i, j, count, a[i * n + j]);
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            eliminate(x, i, j, count, a[i * n + j]);
        }
        for value in &mut x[i * count..(i + 1) * count] {
            *value /= a[i * n + i];
        }
    }
}

/// See [`substitute_real`].
fn substitute_complex(a: &[f64], b: &[f64], n: usize, x: &mut [f64], y: &mut [f64], count: usize) {
    if count == 2 * PROBES {
        substitute_complex_rows([a, b], n, x, y, 2 * PROBES);
    } else {
        substitute_complex_rows([a, b], n, x, y, count);
    }
}

#[inline(always)]
fn substitute_complex_rows(
    [a, b]: [&[f64]; 2],
    n: usize,
    x: &mut [f64],
    y: &mut [f64],
    count: usize,
) {
    let entry = |i: usize, j: usize| (a[i * n + j], b[i * n + j]);
    for i in 0..n {
        for j in 0..i {
            eliminate_complex([&mut *x, &mut *y], i, j, count, entry(i, j));
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            eliminate_complex([&mut *x, &mut *y], i, j, count, entry(i, j));
        }
        let (p, q) = entry(i, i);
        let norm = p * p + q * q;
        let (p, q) = (p / norm, -q / norm);
        for k in i * count..(i + 1) * count {
            (x[k], y[k]) = (x[k] * p - y[k] * q, x[k] * q + y[k] * p);
        }
    }
}

fn substitute_long(a: &[Complex], x: &mut [Complex]) {
    let n = x.len();
    for i in 0..n {
        let (done, rest) = x.split_at_mut(i);
        for (j, value) in done.iter().enumerate() {
            rest[0] -= &a[i * n + j] * value;
        }
    }
    for i in (0..n).rev() {
        let (rest, done) = x.split_at_mut(i + 1);
        for (j, value) in done.iter().enumerate() {
            rest[i] -= &a[i * n + i + 1 + j] * value;
        }
        rest[i] /= &a[i * n + i];
    }
}

/// Work of one solve that the report states.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Work {
    /// Largest number of corrections of a block.
    pub(super) corrections: usize,
    /// Blocks factorised in long arithmetic.
    pub(super) long_blocks: usize,
}

/// A point at which the equations are tested only.
pub(super) struct Check<'a> {
    pub(super) sample: &'a SampleValues,
    /// `l_j` and `dl_j/dx` there.
    pub(super) values: Words,
    pub(super) derivatives: Words,
    /// `dx/dt` there, which turns the defect into one of `dy/dt`.
    pub(super) slope: f64,
}

/// A change of the errors at a place between two nodes that the nodes do not see: next
/// to a zero of a denominator.
#[derive(Clone, Debug)]
pub(super) struct Jump {
    /// Whether a node lies behind the place. The end always does.
    pub(super) after: Vec<bool>,
    /// The same step under an integral, from [`Grid::step`].
    pub(super) step: Vec<f64>,
    /// The change of every probe, `[component * count + probe]`.
    pub(super) probes: Probes,
}

/// Input of the solution of one cell in one lane.
pub(super) struct Problem<'a> {
    pub(super) layout: &'a Layout,
    pub(super) grid: &'a Grid,
    /// Samples at the nodes after the start.
    pub(super) samples: &'a [&'a SampleValues],
    /// `dx/dt` at every node.
    pub(super) slopes: &'a [f64],
    pub(super) checks: &'a [Check<'a>],
    pub(super) lane: usize,
    pub(super) lanes: usize,
    /// Start values, and their errors from the boundary and from earlier cells.
    pub(super) start: &'a [Complex],
    pub(super) inherited: &'a [f64],
    pub(super) earlier: &'a [f64],
    /// The same errors as [`Probes`] at the start.
    pub(super) probes: &'a Probes,
    /// What rounding has taken from these solutions so far, `[component * PROBES + probe]`, see
    /// [`State::lose`].
    pub(super) lost: &'a Probes,
    /// Changes of the errors between two nodes.
    pub(super) jumps: &'a [Jump],
    pub(super) carried: Carried,
    /// Number of the cell, for signs of its own.
    pub(super) cell: usize,
    /// Working bits.
    pub(super) bits: u32,
    /// Relative error of the samples.
    pub(super) sample_error: f64,
    /// Factor on the defects at the checks, from [`Grid::gaps`].
    pub(super) gaps: f64,
    /// Factor on what the cell itself adds to the errors, for false poles in it.
    pub(super) own_factor: f64,
    /// Whether the growth of errors is tested: the zeros of the denominators are known, or the
    /// caller has stated that no singular point is near.
    pub(super) growth_tested: bool,
    /// Factorise in long arithmetic from the start.
    pub(super) long: bool,
    /// Its cancellation is looked at between blocks and corrections.
    pub(super) context: &'a RunContext,
}

/// The solution of one cell in one lane; index `component * nodes + node`.
#[derive(Clone, Debug)]
pub(super) struct Solution {
    pub(super) values: Vector,
    /// Absolute errors from the boundary's errors.
    pub(super) inherited: Vec<f64>,
    /// Absolute errors from the defects, the samples and earlier cells.
    pub(super) defect: Vec<f64>,
    /// Sum of the moduli of the last three Chebyshev coefficients, by component.
    pub(super) tail: Vec<f64>,
    /// Largest modulus over the nodes, by component.
    pub(super) scale: Vec<f64>,
    /// Largest change over the cell that the functions of earlier blocks can cause, by
    /// component: the integral of the moduli of their terms.
    pub(super) driven: Vec<f64>,
    /// The growth of errors that the points leave open in every block, without
    /// [`Problem::jumps`] only.
    pub(super) open: Vec<Open>,
    /// The probes at every node, `[(component * nodes + node) * count + probe]`;
    /// dropped when the next cell has its start.
    pub(super) probes: Probes,
    /// What rounding takes from the probes, `[(component * nodes + node) * PROBES + probe]`; empty
    /// with [`Problem::jumps`] and if the growth of errors is not tested.
    pub(super) lost: Probes,
    pub(super) work: Work,
}

/// Real and imaginary parts of solutions of the equations for errors with
/// weights, `[component * count + probe]`: first those for the errors of the
/// boundary, then [`PROBES`] for all others; see [`Carried`].
pub(super) type Probes = [Vec<f64>; 2];

/// The probes at the start of the way for errors of the boundary.
pub(super) fn first_probes(errors: &[f64], carried: Carried) -> Probes {
    let real = errors
        .iter()
        .enumerate()
        .flat_map(|(component, error)| {
            (0..carried.count()).map(move |probe| match carried {
                Carried { boundary, .. } if probe >= boundary => 0.0,
                Carried { sum: true, .. } => error * f64::from(u8::from(probe == component)),
                _ => error * weight(Origin::Boundary, 0, component, 0, probe),
            })
        })
        .collect::<Vec<_>>();
    let imaginary = vec![0.0; real.len()];
    [real, imaginary]
}

/// Seed of the weights of the probes. It is fixed, so that a transport can be
/// repeated bit by bit.
pub(super) const PROBE_SEED: u64 = 0x636f_6c6c_6f63_0001;

/// What an error of a probe comes from; every kind has its own weights.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Origin {
    Boundary,
    Defect,
    Sample,
    Tail,
    Zero,
    Rounding,
}

/// Weight of one error in one probe: a sign times a number between 1/2 and 3/2, both
/// from a hash of the place and a fixed seed. With signs alone two equal errors would cancel
/// exactly in every probe for one pair of functions in `2^PROBES`.
pub(super) fn weight(
    origin: Origin,
    cell: usize,
    component: usize,
    node: usize,
    probe: usize,
) -> f64 {
    let mut state = PROBE_SEED;
    for part in [origin as usize, cell, component, node, probe] {
        // One step of SplitMix64 for every part, so that no two places coincide.
        state = (state ^ part as u64).wrapping_add(0x9e37_79b9_7f4a_7c15);
        state = (state ^ (state >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        state = (state ^ (state >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        state ^= state >> 31;
    }
    let size = 0.5 + (state >> 12) as f64 / (1_u64 << 52) as f64;
    if state & 1 == 0 { size } else { -size }
}

/// Factor from the last three of `n` coefficients, `tail` in sum, to the rest of the
/// series behind them. Coefficients that fall by `q` leave `q / (1 - q)` times the
/// last one, which matters below 0.3 digits per point.
fn remainder(tail: f64, scale: f64, n: usize) -> f64 {
    let q = (tail / scale).powf(1.0 / n as f64);
    if q < 1.0 {
        (0.5 / (1.0 - q)).clamp(1.0, n as f64)
    } else {
        1.0
    }
}

/// Largest part of the errors at the end of a cell that the points may leave open.
pub(super) const LARGEST_OPEN: f64 = 0.1;
/// Sets of errors of all functions, with weights, that test how blocks drive each other.
const TESTS: usize = 4;
fn size(value: Pair) -> f64 {
    value.0.hypot(value.1)
}

fn plus(a: Pair, b: Pair) -> Pair {
    (a.0 + b.0, a.1 + b.1)
}

fn times(a: Pair, b: Pair) -> Pair {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn by(a: Pair, factor: f64) -> Pair {
    (a.0 * factor, a.1 * factor)
}

/// Maximum that keeps a failure visible.
pub(super) fn worse(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::INFINITY
    } else {
        a.max(b)
    }
}

/// `error / scale`, zero for an exact zero.
pub(super) fn ratio(error: f64, scale: f64) -> f64 {
    if error == 0.0 { 0.0 } else { error / scale }
}

/// How much of the growth of errors in a cell its points leave open, see [`State::open`].
#[derive(Clone, Debug)]
pub(super) struct Open {
    /// The largest change of the errors at the end that the points do not show, over these
    /// errors.
    pub(super) largest: f64,
    /// By node: the change from there that the rounding of binary64 numbers can hide, over the
    /// largest one that is allowed; at the end its own rounding. Infinite if they cannot tell at
    /// all.
    pub(super) hidden: Vec<f64>,
}

impl Open {
    fn new(nodes: usize) -> Self {
        Self {
            largest: 0.0,
            hidden: vec![0.0; nodes],
        }
    }

    fn or(&self, other: &Self) -> Self {
        let hidden = self.hidden.iter().zip(&other.hidden);
        Self {
            largest: worse(self.largest, other.largest),
            hidden: hidden.map(|(a, b)| worse(*a, *b)).collect(),
        }
    }
}

/// `a b^-1` for matrices of `m` rows, or `None` if `b` has no inverse.
fn quotient(a: &[Pair], b: &[Pair], m: usize) -> Option<Vec<Pair>> {
    // Elimination in the columns of both.
    let (mut a, mut b) = (a.to_vec(), b.to_vec());
    let mut order = Vec::with_capacity(m);
    for row in 0..m {
        let left = (0..m).filter(|column| !order.contains(column));
        let pivot = left.max_by(|&i, &j| size(b[row * m + i]).total_cmp(&size(b[row * m + j])))?;
        let value = b[row * m + pivot];
        let square = value.0 * value.0 + value.1 * value.1;
        if !(square > 0.0 && square.is_finite()) {
            return None;
        }
        let inverse = (value.0 / square, -value.1 / square);
        for matrix in [&mut a, &mut b] {
            for line in matrix.chunks_mut(m) {
                line[pivot] = times(line[pivot], inverse);
            }
        }
        for column in (0..m).filter(|column| *column != pivot) {
            let factor = b[row * m + column];
            for matrix in [&mut a, &mut b] {
                for line in matrix.chunks_mut(m) {
                    let change = times(factor, line[pivot]);
                    line[column] = (line[column].0 - change.0, line[column].1 - change.1);
                }
            }
        }
        order.push(pivot);
    }
    // Now the column `order[row]` of `b` is the unit vector `row`.
    let sorted = a
        .chunks(m)
        .flat_map(|line| order.iter().map(|&column| line[column]));
    Some(sorted.collect())
}

/// Solve one cell in one lane. `K` words, `W = K + 2`.
pub(super) fn solve<const K: usize, const W: usize>(problem: &Problem<'_>) -> Result<Solution> {
    let mut state = State::<K, W>::new(problem);
    for block in &problem.layout.blocks {
        state.block_alone(block)?;
    }
    Ok(state.solution())
}

/// Solve one cell in up to eight lanes, whose problems differ in the lane only. A block
/// that the batch refuses is solved in one lane after the other.
#[cfg(target_arch = "x86_64")]
pub(super) fn solve_together<const K: usize, const W: usize>(
    problems: &[Problem<'_>],
    batch: Batch,
) -> Result<Vec<Solution>> {
    let mut states = problems.iter().map(State::<K, W>::new).collect::<Vec<_>>();
    let problem = &problems[0];
    // The test of the growth of errors needs the factors of every lane.
    let alone = problem.long || problem.growth_tested && problem.jumps.is_empty();
    let derivative = (!alone)
        .then(|| batch.derivative(problem.grid, problem.bits))
        .flatten();
    for block in &problem.layout.blocks {
        problem.context.cancellation.check()?;
        let solved = derivative.as_ref().and_then(|derivative| {
            // Unused lanes repeat the last one.
            let state = |lane: usize| &states[lane.min(states.len() - 1)];
            let equations = Equations {
                block,
                grid: problem.grid,
                samples: problem.samples,
                lane: std::array::from_fn(|lane| state(lane).problem.lane),
                lanes: problem.lanes,
                bits: problem.bits,
            };
            let right = (0..batch::LANES)
                .map(|lane| state(lane).right_hand_side(block))
                .collect::<Vec<_>>();
            batch.solve(&equations, derivative, &right)
        });
        let Some(solved) = solved else {
            for state in &mut states {
                state.block_alone(block)?;
            }
            continue;
        };
        let scales = &solved.factors.scales;
        let mut rights = Vec::with_capacity(states.len());
        for (state, values) in states.iter_mut().zip(&solved.values) {
            state.take(block, values, solved.corrections);
            let defects = state.sizes_and_defects(block);
            rights.push(state.errors_right(block, scales, &defects));
        }
        // Real and imaginary parts next to each other, unless the latter are zero.
        let imaginary = |right: &(Probes, Vec<f64>)| right.0[1].iter().any(|&x| x != 0.0);
        let parts = 1 + usize::from(rights.iter().any(imaginary));
        let count = problem.carried.count();
        let length = rights[0].0[0].len();
        let mut together = vec![Eight::default(); length * parts];
        for (lane, (right, _)) in rights.iter().enumerate() {
            for (part, right) in right.iter().enumerate().take(parts) {
                let rows = together.chunks_exact_mut(parts * count);
                for (to, from) in rows.zip(right.chunks_exact(count)) {
                    for (to, from) in to[part * count..].iter_mut().zip(from) {
                        to.0[lane] = *from;
                    }
                }
            }
        }
        batch.substitute(&solved.factors, &mut together, parts * count);
        for (lane, (state, (right, least))) in states.iter_mut().zip(&mut rights).enumerate() {
            for (part, right) in right.iter_mut().enumerate().take(parts) {
                let rows = together.chunks_exact(parts * count);
                for (from, to) in rows.zip(right.chunks_exact_mut(count)) {
                    for (from, to) in from[part * count..].iter().zip(to) {
                        *to = from.0[lane];
                    }
                }
            }
            state.take_errors(block, right, least);
        }
    }
    Ok(states.into_iter().map(State::solution).collect())
}

struct State<'a, const K: usize, const W: usize> {
    problem: &'a Problem<'a>,
    values: Vector,
    /// Values at the points of the checks.
    checked: Vec<Vector>,
    /// Real and imaginary parts of the propagated random errors:
    /// `[(component * n + node) * count + probe]`, first those of the
    /// boundary, then the others.
    errors: Probes,
    inherited: Vec<f64>,
    defect: Vec<f64>,
    tail: Vec<f64>,
    scale: Vec<f64>,
    driven: Vec<f64>,
    open: Vec<Open>,
    /// What rounding takes from the propagated errors, see [`State::lose`].
    lost: Probes,
    /// Errors that show what a block does to those after it, `[(component * n + node) * TESTS +
    /// test]`.
    tests: Vec<Pair>,
    work: Work,
}

impl<'a, const K: usize, const W: usize> State<'a, K, W> {
    fn new(problem: &'a Problem<'a>) -> Self {
        let n = problem.grid.len();
        let dimension = problem.start.len();
        let mut state = Self {
            values: Vector::new(K, dimension * n),
            checked: problem
                .checks
                .iter()
                .map(|_| Vector::new(K, dimension))
                .collect(),
            errors: [
                vec![0.0; dimension * n * problem.carried.count()],
                vec![0.0; dimension * n * problem.carried.count()],
            ],
            inherited: vec![0.0; dimension * n],
            defect: vec![0.0; dimension * n],
            tail: vec![0.0; dimension],
            scale: vec![0.0; dimension],
            driven: vec![0.0; dimension],
            open: Vec::new(),
            lost: match problem.growth_tested && problem.jumps.is_empty() {
                true => [(); 2].map(|()| vec![0.0; dimension * n * PROBES]),
                false => Probes::default(),
            },
            tests: match problem.growth_tested && problem.jumps.is_empty() {
                true => vec![(0.0, 0.0); dimension * n * TESTS],
                false => Vec::new(),
            },
            work: Work::default(),
            problem,
        };
        for (component, value) in problem.start.iter().enumerate() {
            state.values.set(component * n, value);
        }
        state
    }

    fn solution(self) -> Solution {
        Solution {
            values: self.values,
            inherited: self.inherited,
            defect: self.defect,
            tail: self.tail,
            scale: self.scale,
            driven: self.driven,
            open: self.open,
            probes: self.errors,
            lost: self.lost,
            work: self.work,
        }
    }

    /// Solve a block and carry the errors through it.
    fn block_alone(&mut self, block: &Block) -> Result<()> {
        let factorisation = self.block(block)?;
        let defects = self.sizes_and_defects(block);
        let ([mut real, mut imaginary], least) =
            self.errors_right(block, &factorisation.scales, &defects);
        factorisation.solve(&mut real, &mut imaginary, self.problem.carried.count());
        self.take_errors(block, &[real, imaginary], &least);
        // It does not depend on the jumps, and a cell is solved without them first.
        if self.problem.growth_tested && self.problem.jumps.is_empty() {
            let open = self.open(block, &factorisation);
            self.open.push(open);
            self.lose(block, &factorisation);
        }
        Ok(())
    }

    /// Store the solution of a block, `[(node - 1) * functions + function]`.
    #[cfg(target_arch = "x86_64")]
    fn take(&mut self, block: &Block, values: &Vector, corrections: usize) {
        let (n, m) = (self.problem.grid.len(), block.components.len());
        for row in 0..values.real.len() {
            let place = block.components[row % m] * n + row / m + 1;
            self.values.real.copy(place, &values.real, row);
            self.values.imaginary.copy(place, &values.imaginary, row);
        }
        self.work.corrections = self.work.corrections.max(corrections);
    }

    /// Solve a block and return its factorised equations.
    fn block(&mut self, block: &Block) -> Result<Factorisation> {
        let singular = || {
            Error::Numerical(
                "the collocation equations are singular at the working precision".into(),
            )
        };
        let unknowns = (self.problem.grid.len() - 1) * block.components.len();
        if unknowns > MAX_UNKNOWNS {
            return Err(Error::Limit(format!(
                "a coupled block has {unknowns} unknowns in one cell, more than {MAX_UNKNOWNS}"
            )));
        }
        let mut long = self.problem.long;
        loop {
            self.problem.context.cancellation.check()?;
            let factorisation = Factorisation::new(
                block,
                self.problem.grid,
                self.problem.samples,
                self.problem.lane,
                self.problem.lanes,
                long,
            );
            if let Some(factorisation) = factorisation
                && let Some(corrections) = self.correct(block, &factorisation)
            {
                self.work.corrections = self.work.corrections.max(corrections);
                self.work.long_blocks += usize::from(long);
                return Ok(factorisation);
            }
            if long {
                return Err(singular());
            }
            long = true;
        }
    }

    /// Right-hand side of a block: the start values and the blocks before it.
    fn right_hand_side(&self, block: &Block) -> Vector {
        let problem = self.problem;
        let (n, m) = (problem.grid.len(), block.components.len());
        let mut result = Vector::new(K, (n - 1) * m);
        let (mut real, mut imaginary) = (Vec::new(), Vec::new());
        for i in 1..n {
            let mut outside = block.outside.iter().peekable();
            for (c, &component) in block.components.iter().enumerate() {
                real.clear();
                imaginary.clear();
                for (part, y) in [
                    (&mut real, &self.values.real),
                    (&mut imaginary, &self.values.imaginary),
                ] {
                    part.push(Product {
                        a: &problem.grid.derivative,
                        i: i * n,
                        b: y,
                        j: component * n,
                        negate: true,
                    });
                }
                while let Some(&&(_, column, entry)) = outside.peek().filter(|e| e.0 == c) {
                    outside.next();
                    entry_products(
                        problem.samples[i - 1],
                        entry * problem.lanes + problem.lane,
                        &self.values,
                        column * n + i,
                        false,
                        &mut real,
                        &mut imaginary,
                    );
                }
                let row = (i - 1) * m + c;
                long_sum::<K, W>(&real, &mut result.real, row);
                long_sum::<K, W>(&imaginary, &mut result.imaginary, row);
            }
        }
        result
    }

    /// Corrections until every component of the block is good to the working
    /// bits; `None` if they gain too little.
    fn correct(&mut self, block: &Block, factorisation: &Factorisation) -> Option<usize> {
        let problem = self.problem;
        let (n, m) = (problem.grid.len(), block.components.len());
        let size = factorisation.size;
        let bits = problem.bits as i32;
        for &component in &block.components {
            for node in 1..n {
                self.values.real.clear(component * n + node);
                self.values.imaginary.clear(component * n + node);
            }
        }
        let mut residual = self.right_hand_side(block);
        if let Factors::Long(matrix) = &factorisation.factors {
            // Corrections in binary64 would lose what the long factors keep.
            let mut x = factorisation
                .order
                .iter()
                .map(|&row| {
                    let value = Complex::with_val(matrix[0].prec(), residual.get(row));
                    value >> factorisation.scales[row]
                })
                .collect::<Vec<_>>();
            substitute_long(matrix, &mut x);
            for (row, value) in x.iter().enumerate() {
                let place = block.components[row % m] * n + row / m + 1;
                self.values.set(place, value);
            }
            return Some(1);
        }
        let mut one = Words::new(K, 1);
        one.set_binary64(0, 1.0, 0);
        let mut delta = Vector::new(1, size);
        let (mut real, mut imaginary) = (vec![0.0; size], vec![0.0; size]);
        let mut previous = i32::MAX;
        for count in 0..MAX_CORRECTIONS {
            // Common exponent of the scaled residual.
            let largest = (0..size)
                .map(|row| {
                    residual
                        .exponent(row)
                        .saturating_sub(factorisation.scales[row])
                })
                .max()?;
            if largest < i32::MIN / 8 {
                return Some(count);
            }
            if previous != i32::MAX && previous - largest < LEAST_GAIN {
                return None;
            }
            previous = largest;
            for row in 0..size {
                let shift = factorisation.scales[row] + largest;
                real[row] = residual.real.binary64(row, shift);
                imaginary[row] = residual.imaginary.binary64(row, shift);
            }
            factorisation.solve(&mut real, &mut imaginary, 1);
            if !real.iter().chain(&imaginary).all(|x| x.is_finite()) {
                return None;
            }
            for row in 0..size {
                delta.real.set_binary64(row, real[row], largest);
                delta.imaginary.set_binary64(row, imaginary[row], largest);
            }
            // y += delta
            let mut done = true;
            let mut sizes = vec![(i32::MIN / 4, i32::MIN / 4); m];
            for (c, &component) in block.components.iter().enumerate() {
                for node in 1..n {
                    let (row, place) = ((node - 1) * m + c, component * n + node);
                    for (y, d) in [
                        (&mut self.values.real, &delta.real),
                        (&mut self.values.imaginary, &delta.imaginary),
                    ] {
                        let top = y.exponent(place).max(d.exponent(row) + 1);
                        let mut sum = Sum::<K, W>::below(top);
                        sum.add(y, place, false);
                        sum.add_short(&one, 0, d, row, false);
                        sum.store(y, place);
                    }
                    sizes[c].0 = sizes[c].0.max(self.values.exponent(place));
                    sizes[c].1 = sizes[c].1.max(delta.exponent(row));
                }
            }
            let whole = sizes.iter().map(|s| s.0).max()?;
            for &(value, change) in &sizes {
                done &= change <= value - bits || change <= whole - bits - 64;
            }
            if done {
                return Some(count + 1);
            }
            self.subtract(block, &delta, &mut residual);
        }
        None
    }

    /// `residual -= M delta` for the equations `M` of a block.
    fn subtract(&self, block: &Block, delta: &Vector, residual: &mut Vector) {
        let problem = self.problem;
        let (n, m) = (problem.grid.len(), block.components.len());
        let derivative = &problem.grid.derivative;
        // The entries of a row with the part of the correction they multiply.
        let mut entries: Vec<[Product<'_>; 2]> = Vec::new();
        for i in 1..n {
            let sample = problem.samples[i - 1];
            let mut inside = block.inside.iter().peekable();
            for c in 0..m {
                let row = (i - 1) * m + c;
                entries.clear();
                while let Some(&&(_, column, entry)) = inside.peek().filter(|e| e.0 == c) {
                    inside.next();
                    let index = entry * problem.lanes + problem.lane;
                    let j = (i - 1) * m + column;
                    let product = |a, b, negate| Product {
                        a,
                        i: index,
                        b,
                        j,
                        negate,
                    };
                    if !sample.real.is_zero(index) {
                        entries.push([
                            product(&sample.real, &delta.real, false),
                            product(&sample.real, &delta.imaginary, false),
                        ]);
                    }
                    if let Some(a) = sample.imaginary.as_ref().filter(|a| !a.is_zero(index)) {
                        entries.push([
                            product(a, &delta.imaginary, true),
                            product(a, &delta.real, false),
                        ]);
                    }
                }
                for (part, (r, d)) in [
                    (&mut residual.real, &delta.real),
                    (&mut residual.imaginary, &delta.imaginary),
                ]
                .into_iter()
                .enumerate()
                {
                    let mut top = r.exponent(row);
                    for j in 1..n {
                        let product = largest_product(derivative, i * n + j, d, (j - 1) * m + c);
                        top = top.max(product);
                    }
                    for product in &entries {
                        let p = &product[part];
                        top = top.max(largest_product(p.a, p.i, p.b, p.j));
                    }
                    let mut sum = Sum::<K, W>::below(top);
                    sum.add(r, row, false);
                    for j in 1..n {
                        sum.add_short(derivative, i * n + j, d, (j - 1) * m + c, true);
                    }
                    for product in &entries {
                        let p = &product[part];
                        sum.add_short(p.a, p.i, p.b, p.j, p.negate);
                    }
                    sum.store(r, row);
                }
            }
        }
    }

    /// Sizes, last coefficients and defects at the checks of a block that has been solved;
    /// the defects are returned.
    fn sizes_and_defects(&mut self, block: &Block) -> Vec<f64> {
        let problem = self.problem;
        let (grid, lanes, lane) = (problem.grid, problem.lanes, problem.lane);
        let (n, m) = (grid.len(), block.components.len());
        let mut part = Words::new(K, 1);
        // sum_j row_j y_j for a row over the nodes.
        let mut along = |row: &Words, offset: usize, y: &Words, component: usize| {
            let products = (0..n)
                .map(|j| Product {
                    a: row,
                    i: offset + j,
                    b: y,
                    j: component * n + j,
                    negate: false,
                })
                .collect::<Vec<_>>();
            long_sum::<K, W>(&products, &mut part, 0);
            part.float(0)
        };
        for &component in &block.components {
            self.scale[component] = (0..n)
                .map(|node| self.values.modulus(component * n + node))
                .fold(0.0, f64::max);
            self.tail[component] = (0..3.min(n))
                .map(|row| {
                    let re = along(&grid.coefficients, row * n, &self.values.real, component);
                    let im = along(
                        &grid.coefficients,
                        row * n,
                        &self.values.imaginary,
                        component,
                    );
                    re.to_f64().hypot(im.to_f64())
                })
                .sum();
            self.tail[component] *= remainder(self.tail[component], self.scale[component], n);
            for (check, values) in problem.checks.iter().zip(&mut self.checked) {
                let real = along(&check.values, 0, &self.values.real, component);
                values.real.set(component, &real);
                let imaginary = along(&check.values, 0, &self.values.imaginary, component);
                values.imaginary.set(component, &imaginary);
            }
        }
        // Defects of dy/dt at the checks.
        let mut defects = vec![0.0_f64; m];
        for (check, values) in problem.checks.iter().zip(&self.checked) {
            let mut sums = (0..m)
                .map(|_| (Vec::new(), Vec::new()))
                .collect::<Vec<(Vec<Product<'_>>, Vec<Product<'_>>)>>();
            for (c, &component) in block.components.iter().enumerate() {
                for j in 0..n {
                    let product = |b| Product {
                        a: &check.derivatives,
                        i: j,
                        b,
                        j: component * n + j,
                        negate: false,
                    };
                    sums[c].0.push(product(&self.values.real));
                    sums[c].1.push(product(&self.values.imaginary));
                }
            }
            let inside = block
                .inside
                .iter()
                .map(|&(c, column, entry)| (c, block.components[column], entry));
            for (c, column, entry) in inside.chain(block.outside.iter().copied()) {
                let (real, imaginary) = &mut sums[c];
                let index = entry * lanes + lane;
                entry_products(check.sample, index, values, column, true, real, imaginary);
            }
            for (defect, (real, imaginary)) in defects.iter_mut().zip(&sums) {
                let mut value = Vector::new(K, 1);
                long_sum::<K, W>(real, &mut value.real, 0);
                long_sum::<K, W>(imaginary, &mut value.imaginary, 0);
                *defect = defect.max(value.modulus(0) * check.slope * problem.gaps);
            }
        }
        defects
    }

    /// How much of the growth of errors in a block the points leave open, for errors that are
    /// in the block already and for those that come from the functions before it.
    ///
    /// Errors are solutions of the equations too, and they can need many more points than the
    /// solution, which is the only one that the number of points follows. Take one solution
    /// `Y_j` for an error of each function `j` of the block at the start. What their
    /// polynomials leave of the equations at the checks, `r`, acts like further errors on
    /// the way, and an error at a node `i` changes the end by `Y(end) Y(i)^-1` times itself.
    /// This is compared with the errors that the start makes at the end. The same is done with
    /// the last coefficients of the derivatives that [`TESTS`] sets of errors of the functions
    /// before the block cause in it, and with what is left of their equations at the checks.
    /// What these add to the equations is not smooth by itself next to a pole at which all
    /// solutions are regular: the block takes the pole away.
    ///
    /// Binary64 numbers do not show the growth from a node at which some solution cannot be told
    /// from zero, or is so small that their rounding becomes a visible part of the end from
    /// there, see [`Open::hidden`]. An end that is not ten times larger than its own rounding is
    /// nothing but rounding for this test, and for the next cell, which starts there: errors that
    /// fall that far need a shorter cell.
    ///
    /// Not for a source of which nobody says what lies between the points: a pole on the way at which
    /// the true solution is regular and the others are not is refused there, and looks like
    /// growth without end here.
    fn open(&mut self, block: &Block, factorisation: &Factorisation) -> Open {
        let problem = self.problem;
        let grid = problem.grid;
        let (n, m) = (grid.len(), block.components.len());
        let width = m + TESTS;
        let places = grid.places();
        let value = |sample: &SampleValues, entry: usize| -> Pair {
            let index = entry * problem.lanes + problem.lane;
            let imaginary = sample.imaginary.as_ref();
            (
                sample.real.binary64(index, 0),
                imaginary.map_or(0.0, |b| b.binary64(index, 0)),
            )
        };
        // `dy/dt` from the functions before the block, by function, test and node.
        let mut driven = vec![(0.0, 0.0); m * TESTS * n];
        for &(c, column, entry) in &block.outside {
            for i in 1..n {
                let a = by(value(problem.samples[i - 1], entry), problem.slopes[i]);
                let tests = &self.tests[(column * n + i) * TESTS..][..TESTS];
                for (test, error) in tests.iter().enumerate() {
                    let sum = &mut driven[(c * TESTS + test) * n + i];
                    *sum = plus(*sum, times(a, *error));
                }
            }
        }
        // The last coefficients of a function that is known at all nodes but the start: of the
        // function times the position, which is zero there.
        let last = |row: &[Pair]| {
            let coefficient = |which: usize| {
                let terms = row.iter().zip(&places).enumerate().skip(1);
                let terms = terms.map(|(j, (value, t))| {
                    by(*value, grid.coefficients.binary64(which * n + j, 0) * t)
                });
                size(terms.fold((0.0, 0.0), plus))
            };
            (0..3.min(n)).map(coefficient).sum::<f64>()
        };
        let rounding = scaled(1.0, 2 - problem.bits as i32);
        let known = block.components.iter().map(|&c| {
            let known = problem.inherited[c] + problem.earlier[c];
            known + self.scale[c] * rounding
        });
        let mut known = known.collect::<Vec<_>>();
        let mut largest = known.iter().copied().fold(0.0, f64::max);
        if largest == 0.0 {
            largest = driven.iter().map(|value| size(*value)).fold(0.0, f64::max);
        }
        if largest == 0.0 {
            return Open::new(n);
        }
        // A function that is exactly zero.
        known
            .iter_mut()
            .filter(|known| **known == 0.0)
            .for_each(|known| *known = largest);
        let mut right = [(); 2].map(|()| vec![0.0; factorisation.size * width]);
        for i in 1..n {
            for (c, known) in known.iter().enumerate() {
                let row = (i - 1) * m + c;
                let scale = -factorisation.scales[row];
                let start = -grid.derivative.binary64(i * n, 0) * known;
                right[0][row * width + c] = scaled(start, scale);
                for test in 0..TESTS {
                    let value = by(driven[(c * TESTS + test) * n + i], 1.0 / problem.slopes[i]);
                    right[0][row * width + m + test] = scaled(value.0, scale);
                    right[1][row * width + m + test] = scaled(value.1, scale);
                }
            }
        }
        let [re, im] = &mut right;
        factorisation.solve(re, im, width);
        // By node and function: `Y`, and the solutions for errors from outside that start at 0.
        let mut nodes = vec![vec![(0.0, 0.0); m * width]];
        for (c, known) in known.iter().enumerate() {
            nodes[0][c * width + c].0 = *known;
        }
        for i in 1..n {
            let range = (i - 1) * m * width..i * m * width;
            let pairs = re[range.clone()].iter().zip(&im[range]);
            nodes.push(pairs.map(|(a, b)| (*a, *b)).collect());
        }
        // The sums of the moduli of the rows of `Y`.
        let sums = |matrix: &[Pair]| {
            let row = |row: &[Pair]| row[..m].iter().map(|value| size(*value)).sum();
            matrix.chunks(width).map(row).collect::<Vec<f64>>()
        };
        // In units of the largest values, by function.
        let mut scales = vec![0.0_f64; m];
        for values in &nodes {
            for (scale, sum) in scales.iter_mut().zip(sums(values)) {
                *scale = scale.max(sum);
            }
        }
        for matrix in &mut nodes {
            for (row, scale) in matrix.chunks_mut(width).zip(&scales) {
                row.iter_mut()
                    .for_each(|value| *value = by(*value, 1.0 / scale));
            }
        }
        // The derivatives of the solutions for errors from outside, and the terms in them.
        let mut largest = vec![0.0_f64; m];
        for (c, scale) in scales.iter().enumerate() {
            for value in &mut driven[c * TESTS * n..][..TESTS * n] {
                *value = by(*value, 1.0 / scale);
                largest[c] = largest[c].max(size(*value));
            }
        }
        for (i, matrix) in nodes.iter().enumerate().skip(1) {
            for &(c, column, entry) in &block.inside {
                let a = by(value(problem.samples[i - 1], entry), problem.slopes[i]);
                let a = by(a, scales[column] / scales[c]);
                for test in 0..TESTS {
                    let term = times(a, matrix[column * width + m + test]);
                    let sum = &mut driven[(c * TESTS + test) * n + i];
                    *sum = plus(*sum, term);
                    largest[c] = largest[c].max(size(term));
                }
            }
        }
        let driven_rest = |rows: &[Pair]| {
            rows.chunks(n)
                .map(|row| last(row) * n as f64)
                .fold(0.0, f64::max)
        };
        let driven_rests = driven
            .chunks(TESTS * n)
            .map(driven_rest)
            .collect::<Vec<_>>();
        let combined = |nodes: &[Vec<Pair>], factors: &mut dyn Iterator<Item = f64>| {
            let mut result = vec![(0.0, 0.0); m * width];
            for (values, factor) in nodes.iter().zip(factors) {
                for (sum, value) in result.iter_mut().zip(values) {
                    *sum = plus(*sum, by(*value, factor));
                }
            }
            result
        };
        let of_words = |words: &'_ Words, offset: usize| {
            (0..n)
                .map(|j| words.binary64(offset + j, 0))
                .collect::<Vec<_>>()
        };
        // What is left of the equations, and what binary64 numbers alone leave of it.
        let rests = |nodes: &[Vec<Pair>]| {
            let mut rests = vec![0.0; m];
            for row in 0..3.min(n) {
                let factors = of_words(&grid.coefficients, row * n);
                let tails = sums(&combined(nodes, &mut factors.into_iter()));
                rests
                    .iter_mut()
                    .zip(tails)
                    .for_each(|(rest, tail)| *rest += tail * n as f64);
            }
            let mut noise = vec![f64::EPSILON * (n * n) as f64; m];
            let mut from_outside = [(); 2].map(|()| vec![0.0_f64; m]);
            for check in problem.checks {
                let weights = of_words(&check.values, 0);
                let values = combined(nodes, &mut weights.iter().copied());
                let mut left = combined(nodes, &mut of_words(&check.derivatives, 0).into_iter());
                let (mut largest, mut terms) = (vec![0.0; m], vec![0.0_f64; m]);
                for &(c, column, entry) in &block.inside {
                    let a = by(value(check.sample, entry), scales[column] / scales[c]);
                    for j in 0..m {
                        let change = times(a, values[column * width + j]);
                        let left = &mut left[c * width + j];
                        *left = plus(*left, by(change, -1.0));
                    }
                    largest[c] += size(a);
                    for test in m..width {
                        let change = times(a, values[column * width + test]);
                        let left = &mut left[c * width + test];
                        *left = plus(*left, by(change, -1.0));
                        terms[c] = terms[c].max(size(change));
                    }
                }
                for &(c, column, entry) in &block.outside {
                    let a = by(value(check.sample, entry), 1.0 / scales[c]);
                    for test in 0..TESTS {
                        let errors = self.tests[column * n * TESTS + test..].iter();
                        let error = errors.step_by(TESTS).zip(&weights);
                        let error = error.fold((0.0, 0.0), |sum, (error, weight)| {
                            plus(sum, by(*error, *weight))
                        });
                        let change = times(a, error);
                        let left = &mut left[c * width + m + test];
                        *left = plus(*left, by(change, -1.0));
                        terms[c] = terms[c].max(size(change));
                    }
                }
                for (c, row) in left.chunks(width).enumerate() {
                    let of_block = row[..m].iter().map(|value| size(*value)).sum::<f64>();
                    let others = row[m..].iter().map(|value| size(*value));
                    let others = others.fold(0.0, f64::max);
                    let scale = check.slope * problem.gaps;
                    rests[c] = f64::max(rests[c], of_block * scale);
                    from_outside[0][c] = f64::max(from_outside[0][c], others * scale);
                    let rounding = f64::EPSILON * 10.0 * n as f64 * check.slope;
                    noise[c] = f64::max(noise[c], rounding * largest[c]);
                    from_outside[1][c] = f64::max(from_outside[1][c], rounding * terms[c]);
                }
            }
            (rests, noise, from_outside)
        };
        // What they do to the end, which is the first node behind the start.
        let square = |matrix: &[Pair]| {
            matrix
                .chunks(width)
                .flat_map(|row| row[..m].to_vec())
                .collect::<Vec<_>>()
        };
        let largest_change = |nodes: &[Vec<Pair>], rests: &[f64], noise: &[f64], ends: &[f64]| {
            let seen = rests.iter().zip(noise);
            let seen = seen.map(|(rest, noise)| if *rest > 10.0 * noise { *rest } else { 0.0 });
            let seen = seen.collect::<Vec<_>>();
            let end = square(&nodes[1]);
            let mut open = Open::new(n);
            for (i, matrix) in nodes.iter().enumerate().filter(|(i, _)| *i != 1) {
                // At the start nothing can hide behind the noise.
                let rests = if i == 0 { rests } else { &seen };
                let Some(growth) = quotient(&end, &square(matrix), m) else {
                    open.hidden[i] = f64::INFINITY;
                    continue;
                };
                // What the rounding can hide, next to the end and to its own rounding. At the
                // start nothing is hidden.
                for ((row, end), own) in growth.chunks(m).zip(ends).zip(noise) {
                    let change = row.iter().zip(noise).map(|(a, noise)| size(*a) * noise);
                    let change = change.sum::<f64>();
                    let allowed = LARGEST_OPEN * (end + 100.0 * m as f64 * own);
                    if i > 0 {
                        open.hidden[i] = worse(open.hidden[i], ratio(change, allowed));
                    }
                }
                for (row, end) in growth.chunks(m).zip(ends) {
                    let change = row.iter().zip(rests).map(|(a, rest)| size(*a) * rest);
                    open.largest = worse(open.largest, ratio(change.sum(), *end));
                }
            }
            open
        };
        let mut ends = sums(&nodes[1]);
        let (left, noise, from_outside) = rests(&nodes);
        let mut inside = largest_change(&nodes, &left, &noise, &ends);
        let own = noise.iter().zip(&ends);
        let own = own.map(|(noise, end)| ratio(*noise, LARGEST_OPEN * end));
        inside.hidden[1] = own.fold(0.0, worse);
        // The errors of this block for those after it.
        for (i, matrix) in nodes.iter().enumerate() {
            for (c, (&component, row)) in block
                .components
                .iter()
                .zip(matrix.chunks(width))
                .enumerate()
            {
                for test in 0..TESTS {
                    let mut error = row[m + test];
                    for (j, value) in row[..m].iter().enumerate() {
                        let start = block.components[j];
                        let weight = weight(Origin::Boundary, problem.cell, start, 0, test);
                        error = plus(error, by(*value, weight));
                    }
                    self.tests[(component * n + i) * TESTS + test] = by(error, scales[c]);
                }
            }
        }
        for (end, row) in ends.iter_mut().zip(nodes[1].chunks(width)) {
            *end += row[m..]
                .iter()
                .map(|value| size(*value))
                .fold(0.0, f64::max);
        }
        let noise = largest
            .iter()
            .map(|largest| f64::EPSILON * 10.0 * n as f64 * largest);
        let noise = noise.collect::<Vec<_>>();
        let [others, rounding] = &from_outside;
        let larger = |a: &[f64], b: &[f64]| {
            let pairs = a.iter().zip(b).map(|(a, b)| f64::max(*a, *b));
            pairs.collect::<Vec<_>>()
        };
        let (rests, noise) = (larger(&driven_rests, others), larger(&noise, rounding));
        let outside = largest_change(&nodes, &rests, &noise, &ends);
        inside.or(&outside)
    }

    /// Carry with weights through a block what rounding takes from the solutions that carry the
    /// errors: what it took before, and what it takes at every node of this cell.
    ///
    /// These solutions are solved for in binary64 numbers. An error can fall below the rounding of
    /// a larger one and grow again afterwards, many cells later, and in a combination of functions
    /// none of which is small. Then the stated error is made of rounding, and no single cell shows
    /// it, but this does at the end of the way. The equations of a node are taken to be solved up to
    /// `f64::EPSILON` times the moduli of their terms.
    fn lose(&mut self, block: &Block, factorisation: &Factorisation) {
        let problem = self.problem;
        let (grid, lanes, lane) = (problem.grid, problem.lanes, problem.lane);
        let (n, m) = (grid.len(), block.components.len());
        let mut right = [(); 2].map(|()| vec![0.0; factorisation.size * PROBES]);
        for &component in &block.components {
            for (lost, start) in self.lost.iter_mut().zip(problem.lost) {
                lost[component * n * PROBES..][..PROBES]
                    .copy_from_slice(&start[component * PROBES..][..PROBES]);
            }
        }
        for i in 1..n {
            let sample = problem.samples[i - 1];
            let value = |entry: usize| -> Pair {
                let index = entry * lanes + lane;
                let imaginary = sample.imaginary.as_ref();
                (
                    sample.real.binary64(index, 0),
                    imaginary.map_or(0.0, |b| b.binary64(index, 0)),
                )
            };
            let errors = |place: usize| self.inherited[place] + self.defect[place];
            // The moduli of the terms of the equations, by function.
            let mut terms = vec![0.0; m];
            for (sum, component) in terms.iter_mut().zip(&block.components) {
                for j in 0..n {
                    let factor = grid.derivative.binary64(i * n + j, 0).abs();
                    *sum += factor * errors(component * n + j);
                }
            }
            for &(c, column, entry) in &block.inside {
                terms[c] += size(value(entry)) * errors(block.components[column] * n + i);
            }
            for &(c, column, entry) in &block.outside {
                let (a, place) = (value(entry), column * n + i);
                terms[c] += size(a) * errors(place);
                let row = ((i - 1) * m + c) * PROBES;
                for probe in 0..PROBES {
                    let place = place * PROBES + probe;
                    let change = times(a, (self.lost[0][place], self.lost[1][place]));
                    right[0][row + probe] += change.0;
                    right[1][row + probe] += change.1;
                }
            }
            let coupling = grid.derivative.binary64(i * n, 0);
            for (c, (&component, terms)) in block.components.iter().zip(terms).enumerate() {
                let row = ((i - 1) * m + c) * PROBES;
                for probe in 0..PROBES {
                    let place = component * n * PROBES + probe;
                    let weight = weight(Origin::Rounding, problem.cell, component, i, probe);
                    let own = f64::EPSILON * terms * weight;
                    right[0][row + probe] += own - coupling * self.lost[0][place];
                    right[1][row + probe] -= coupling * self.lost[1][place];
                }
            }
        }
        for part in &mut right {
            for (values, scale) in part.chunks_mut(PROBES).zip(&factorisation.scales) {
                values
                    .iter_mut()
                    .for_each(|value| *value = scaled(*value, -scale));
            }
        }
        let [re, im] = &mut right;
        factorisation.solve(re, im, PROBES);
        for (c, &component) in block.components.iter().enumerate() {
            for node in 1..n {
                let from = ((node - 1) * m + c) * PROBES;
                let to = (component * n + node) * PROBES;
                self.lost[0][to..to + PROBES].copy_from_slice(&re[from..from + PROBES]);
                self.lost[1][to..to + PROBES].copy_from_slice(&im[from..from + PROBES]);
            }
        }
    }

    /// Carry errors with weights through a block: those of the boundary, and
    /// Errors with weights are carried through a block: those of the boundary, and
    /// those of earlier cells, defects, samples and rounding. The probes go
    /// through all cells as solutions of the equations; the factor for errors
    /// that add up enters the stated errors only, once and not in every cell.
    ///
    /// These are the right-hand sides, whose rows are multiplied by the scales of the
    /// factors, and the least error of every function.
    fn errors_right(
        &mut self,
        block: &Block,
        scales: &[i32],
        defects: &[f64],
    ) -> (Probes, Vec<f64>) {
        let problem = self.problem;
        let (carried, count) = (problem.carried, problem.carried.count());
        let (grid, lanes, lane) = (problem.grid, problem.lanes, problem.lane);
        let (n, m) = (grid.len(), block.components.len());
        let size = scales.len();
        let rounding = scaled(1.0, 2 - problem.bits as i32);
        // The error of a function next to 2^-1022 has no binary64 number any more. It
        // counts as the smallest one, since zero stands for an exact value.
        let least = |component: usize| {
            let scale = self.scale[component];
            let lost = scale > 0.0 && scale * rounding < f64::MIN_POSITIVE;
            if lost { f64::MIN_POSITIVE } else { 0.0 }
        };
        let least = block
            .components
            .iter()
            .map(|&c| least(c))
            .collect::<Vec<_>>();
        let mut right = [vec![0.0; size * count], vec![0.0; size * count]];
        for (c, &component) in block.components.iter().enumerate() {
            for (errors, start) in self.errors.iter_mut().zip(problem.probes) {
                errors[component * n * count..][..count]
                    .copy_from_slice(&start[component * count..][..count]);
            }
            self.inherited[component * n] = problem.inherited[component];
            self.defect[component * n] = problem.earlier[component];
            for i in 1..n {
                let row = (i - 1) * m + c;
                let mut whole = 0.0;
                for j in 0..n {
                    whole += grid.derivative.binary64(i * n + j, 0).abs();
                }
                let own = defects[c] / problem.slopes[i] + whole * self.scale[component] * rounding;
                let own = own.max(least[c]) * problem.own_factor;
                let coupling = grid.derivative.binary64(i * n, 0);
                for probe in 0..count {
                    let mut value = -coupling * self.errors[0][component * n * count + probe];
                    if probe >= carried.boundary {
                        let own_probe = probe - carried.boundary + PROBES;
                        value +=
                            own * weight(Origin::Defect, problem.cell, component, i, own_probe);
                    }
                    right[0][row * count + probe] = value;
                    right[1][row * count + probe] =
                        -coupling * self.errors[1][component * n * count + probe];
                }
            }
        }
        for i in 1..n {
            let sample = problem.samples[i - 1];
            let entry_value = |entry: usize| -> Pair {
                let index = entry * lanes + lane;
                let imaginary = sample.imaginary.as_ref();
                (
                    sample.real.binary64(index, 0),
                    imaginary.map_or(0.0, |b| b.binary64(index, 0)),
                )
            };
            let mut sample_errors = vec![0.0; m];
            for &(c, column, entry) in &block.inside {
                let (a, b) = entry_value(entry);
                let y = self.values.modulus(block.components[column] * n + i);
                sample_errors[c] += a.hypot(b) * y;
            }
            // An entry times the errors `from` that it multiplies.
            let mut drive = |c: usize, (a, b): Pair, from: &Probes, place: usize| {
                let row = ((i - 1) * m + c) * count;
                let range = place * count..(place + 1) * count;
                let from = from[0][range.clone()].iter().zip(&from[1][range]);
                let [re, im] = &mut right;
                let into = re[row..row + count]
                    .iter_mut()
                    .zip(&mut im[row..row + count]);
                for ((x, y), (u, v)) in into.zip(from) {
                    *x += a * u - b * v;
                    *y += a * v + b * u;
                }
            };
            let mut outside = vec![0.0; m];
            for &(c, column, entry) in &block.outside {
                let (a, b) = entry_value(entry);
                let place = column * n + i;
                let y = self.values.pair(place);
                outside[c] += a.hypot(b) * y.0.hypot(y.1);
                drive(c, (a, b), &self.errors, place);
            }
            // The errors are the jumps plus a smooth rest, for which this is solved. Those
            // of the functions outside contain the jumps already, but as they are at a
            // node and not as they are under an integral.
            for jump in problem.jumps {
                let step = jump.step[i];
                let inside = block.inside.iter();
                let inside = inside.map(|&(c, j, entry)| (c, block.components[j], entry, step));
                let change = step - f64::from(u8::from(jump.after[i]));
                let outside = block.outside.iter();
                let outside = outside.map(|&(c, column, entry)| (c, column, entry, change));
                for (c, column, entry, factor) in inside.chain(outside) {
                    let (a, b) = entry_value(entry);
                    drive(c, (a * factor, b * factor), &jump.probes, column);
                }
            }
            for (c, &component) in block.components.iter().enumerate() {
                sample_errors[c] += outside[c];
                let driven = &mut self.driven[component];
                *driven = driven.max(outside[c] * problem.slopes[i]);
            }
            for (error, (c, &component)) in sample_errors
                .iter()
                .zip(block.components.iter().enumerate())
            {
                let row = (i - 1) * m + c;
                for probe in 0..PROBES {
                    right[0][row * count + carried.boundary + probe] += error
                        * problem.sample_error
                        * weight(Origin::Sample, problem.cell, component, i, PROBES + probe);
                }
            }
        }
        for row in 0..size {
            for part in &mut right {
                for value in &mut part[row * count..(row + 1) * count] {
                    *value = scaled(*value, -scales[row]);
                }
            }
        }
        (right, least)
    }

    /// Store the solutions for the right-hand sides of [`Self::errors_right`].
    fn take_errors(&mut self, block: &Block, [re, im]: &Probes, least: &[f64]) {
        let problem = self.problem;
        let (carried, count) = (problem.carried, problem.carried.count());
        let (n, m) = (problem.grid.len(), block.components.len());
        for (c, &component) in block.components.iter().enumerate() {
            for node in 1..n {
                let row = ((node - 1) * m + c) * count;
                let place = component * n + node;
                for probe in 0..count {
                    let (mut a, mut b) = (re[row + probe], im[row + probe]);
                    for jump in problem.jumps.iter().filter(|jump| jump.after[node]) {
                        a += jump.probes[0][component * count + probe];
                        b += jump.probes[1][component * count + probe];
                    }
                    self.errors[0][place * count + probe] = a;
                    self.errors[1][place * count + probe] = b;
                }
                let [re, im] = [0, 1].map(|part| &self.errors[part][place * count..][..count]);
                let moduli = re.iter().zip(im).map(|(a, b)| a.hypot(*b));
                let [inherited, own] = carried.errors(moduli);
                self.inherited[place] = inherited;
                self.defect[place] = own.max(least[c]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_growth_that_is_no_number_counts_as_infinite() {
        let known = Open {
            largest: 0.01,
            hidden: vec![0.5, 0.0],
        };
        let lost = Open {
            largest: ratio(f64::INFINITY, f64::INFINITY),
            hidden: vec![0.0, ratio(f64::NAN, 1.0)],
        };
        for both in [known.or(&lost), lost.or(&known)] {
            assert_eq!(both.largest, f64::INFINITY);
            assert_eq!(both.hidden, [0.5, f64::INFINITY]);
        }
    }

    /// Column after column over the whole matrix, without panels.
    fn plain(a: &mut [f64], b: &mut [f64], order: &mut [usize], complex: bool) {
        let n = order.len();
        let size = |x: f64, y: f64| if complex { x * x + y * y } else { x.abs() };
        for c in 0..n {
            let mut pivot = c;
            for i in c + 1..n {
                let value = |row: usize| size(a[row * n + c], b[row * n + c]);
                if value(i) > value(pivot) {
                    pivot = i;
                }
            }
            order.swap(c, pivot);
            if pivot != c {
                for j in 0..n {
                    a.swap(c * n + j, pivot * n + j);
                    b.swap(c * n + j, pivot * n + j);
                }
            }
            let (x, y) = (a[c * n + c], b[c * n + c]);
            let inverse = if complex { size(x, y) } else { x }.recip();
            for i in c + 1..n {
                let (u, v) = (a[i * n + c], b[i * n + c]);
                let (f, g) = if complex {
                    let (p, q) = (x * inverse, -y * inverse);
                    (u * p - v * q, u * q + v * p)
                } else {
                    (u * inverse, 0.0)
                };
                (a[i * n + c], b[i * n + c]) = (f, g);
                for j in c + 1..n {
                    let (u, v) = (a[c * n + j], b[c * n + j]);
                    a[i * n + j] -= if complex { f * u - g * v } else { f * u };
                    b[i * n + j] -= f * v + g * u;
                }
            }
        }
    }

    #[test]
    fn panels_do_not_change_the_bits_of_the_factors() {
        // Sizes with one panel, and with several and a rest.
        for n in [1, 37, SMALL, SMALL + 9, SMALL + 2 * PANEL + STRIP] {
            for complex in [false, true] {
                let entry = |k: usize, part: u64| {
                    let seed = 2 * k as u64 + part;
                    weight(Origin::Defect, 0, k, part as usize, 0).signum()
                        * (1.0 + (seed.wrapping_mul(2_654_435_761) % 1000) as f64)
                };
                let mut a = (0..n * n).map(|k| entry(k, 0)).collect::<Vec<_>>();
                let mut b = (0..n * n)
                    .map(|k| if complex { entry(k, 1) } else { 0.0 })
                    .collect::<Vec<_>>();
                let (mut x, mut y) = (a.clone(), b.clone());
                let (mut order, mut expected) = ([0, 1].map(|_| (0..n).collect::<Vec<_>>())).into();
                assert!(if complex {
                    factorise([&mut a, &mut b], &mut order)
                } else {
                    factorise([&mut a], &mut order)
                });
                plain(&mut x, &mut y, &mut expected, complex);
                assert!(order == expected && a == x && (!complex || b == y), "{n}");
            }
        }
    }

    #[test]
    fn weights_do_not_cancel_for_any_pair_of_errors() {
        // Expected: with the factor the estimate of a sum of two equal errors is
        // never below 2, for every pair of 40 functions and both signs.
        let sums = |origin, a, b, sign: f64| {
            (0..PROBES)
                .map(|p| {
                    let x = weight(origin, 0, a, 0, p);
                    let y = weight(origin, 0, b, 0, p);
                    assert!((0.5..1.5).contains(&x.abs()));
                    (x + sign * y).abs()
                })
                .fold(0.0, f64::max)
        };
        for origin in [
            Origin::Boundary,
            Origin::Defect,
            Origin::Sample,
            Origin::Tail,
            Origin::Zero,
        ] {
            for a in 0..40 {
                for b in 0..a {
                    for sign in [1.0, -1.0] {
                        let estimate = PROBE_FACTOR * sums(origin, a, b, sign);
                        assert!(estimate >= 2.0, "{origin:?} {a} {b} {sign}: {estimate}");
                    }
                }
            }
        }
    }
}
