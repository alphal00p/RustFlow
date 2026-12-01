//! Propagation of error bounds along a connection with `A_0 != 0`.
//!
//! An error of the solution obeys `err' = A err + defect`, componentwise in the
//! epsilon order and the row. Its bounds are propagated in the order of the
//! dependencies: epsilon order by epsilon order, and within one epsilon order
//! along the strongly connected blocks of `A_0`. Couplings to lower epsilon orders
//! and to earlier blocks are sources, bounded through the integrals of their moduli
//! over a chart, which keeps the nilpotent structure of a connection in epsilon
//! form exactly. Within a block the error grows:
//!
//! - in a block of one component by the exponential of the integral of the real
//!   part of its diagonal entry, as Gronwall's inequality gives it;
//! - in a larger block by its propagator `U(m, s)`, the solution of
//!   `dU/dm = A_0 U` with `U(s, s) = 1`. Gronwall's inequality for the moduli of the
//!   entries would lose every cancellation between them, and an elliptic block at
//!   the scale of a light mass, whose entries are large while its solutions vary
//!   slowly, would get a bound like `exp(1000)`. The propagator is computed instead,
//!   with its signs, from the series of the block, and bounded together with its
//!   inverse through the moduli of their Taylor coefficients. Its arithmetic is
//!   the fastest one that keeps the cancellations: entries of the size `k` that
//!   cancel to one need about `k^3` roundings to be small.
//!
//! The moduli of Taylor coefficients also lose cancellations, of a solution that turns
//! or grows within the step, and an error that arises in a step is bounded as if it
//! arose at the worst point of it. Both cost a factor that grows exponentially with
//! the step; [`StepGrowth::load`] tells how much shorter a step keeps it moderate.
//!
//! Taking moduli of the propagators at the end of every chart would still multiply
//! those bounds chart by chart. The errors that entered a block in one chart are
//! therefore kept apart, each with the product of the later propagators.
use super::limbs::{Limbs, Wide};
use super::real::*;
use super::*;

/// Contributions of earlier charts that a block of `size` components keeps
/// apart: fewer for a large block, whose products cost more.
fn max_contributions(size: usize) -> usize {
    (5_000 / (size * size * size)).clamp(2, 48)
}

/// Strongly connected blocks of the couplings of `A_0`, each after the blocks
/// that it depends on.
#[derive(Debug)]
pub(super) struct Blocks {
    pub(super) blocks: Vec<Vec<usize>>,
    /// Block of every row.
    pub(super) block_of: Vec<usize>,
}

impl Blocks {
    /// `depends[i]` lists the columns coupled to row `i`.
    pub(super) fn new(depends: &[Vec<usize>]) -> Self {
        // Tarjan's algorithm with an explicit stack; a component is complete
        // only after the components reachable from it.
        const UNSEEN: usize = usize::MAX;
        let n = depends.len();
        let mut index = vec![UNSEEN; n];
        let mut low = vec![0; n];
        let mut on_stack = vec![false; n];
        let mut stack = Vec::new();
        let mut next = 0;
        let mut blocks = Vec::new();
        let mut block_of = vec![0; n];
        for root in 0..n {
            if index[root] != UNSEEN {
                continue;
            }
            let mut calls = vec![(root, 0_usize)];
            while let Some(&mut (node, ref mut edge)) = calls.last_mut() {
                if index[node] == UNSEEN {
                    index[node] = next;
                    low[node] = next;
                    next += 1;
                    stack.push(node);
                    on_stack[node] = true;
                }
                if let Some(&target) = depends[node].get(*edge) {
                    *edge += 1;
                    if index[target] == UNSEEN {
                        calls.push((target, 0));
                    } else if on_stack[target] {
                        low[node] = low[node].min(index[target]);
                    }
                    continue;
                }
                calls.pop();
                if let Some(&(parent, _)) = calls.last() {
                    low[parent] = low[parent].min(low[node]);
                }
                if low[node] == index[node] {
                    let mut block = Vec::new();
                    loop {
                        let member = stack.pop().expect("component on the stack");
                        on_stack[member] = false;
                        block_of[member] = blocks.len();
                        block.push(member);
                        if member == node {
                            break;
                        }
                    }
                    block.sort_unstable();
                    blocks.push(block);
                }
            }
        }
        Self { blocks, block_of }
    }
}

/// Bounds of one nonzero position of the connection over one step.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct PositionBound {
    /// Integral of the modulus over the step.
    pub(super) integral: f64,
    /// Supremum of the modulus over the step, times its length.
    pub(super) supremum: f64,
    /// Upper bound of the integral of the real part over the whole step.
    pub(super) signed_integral: f64,
    /// Upper bound of the supremum of the real part, times the length.
    pub(super) signed_supremum: f64,
}

/// Bounds of the series of one coupling over one step.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct CouplingBound {
    /// Sum of the moduli of its terms at the end of the step.
    pub(super) sum: f64,
    /// Bound of what its series leaves out, anywhere in the step.
    pub(super) neglected: f64,
    /// Bound of the rounding of its series, anywhere in the step.
    pub(super) rounding: f64,
    /// Both together: the difference between the entry and its series.
    pub(super) uncertain: f64,
}

/// Numbers of a propagator. Propagators only serve error bounds, which include
/// their own errors, so binary64 arithmetic serves where it keeps the cancellations
/// of a block, and double-double arithmetic otherwise, at any working precision.
pub(super) trait Number:
    Copy
    + std::ops::Add<Output = Self>
    + std::ops::Sub<Output = Self>
    + std::ops::Mul<Output = Self>
    + std::ops::Div<Output = Self>
    + std::ops::Neg<Output = Self>
    + std::ops::AddAssign
    + std::ops::SubAssign
{
    fn of(x: f64) -> Self;
    fn rounded(x: DoubleFloat) -> Self;
    fn exact(self) -> DoubleFloat;
    /// The modulus, at least `f64::MIN_POSITIVE` for a nonzero number.
    fn magnitude(self) -> f64;
    /// Rounding of one operation on numbers of a magnitude.
    fn operation(magnitude: f64) -> f64;
    /// Rounding of [`Self::exact`] for numbers of a magnitude.
    fn storage(magnitude: f64) -> f64;
}

impl Number for f64 {
    fn of(x: f64) -> Self {
        x
    }
    fn rounded(x: DoubleFloat) -> Self {
        RealLike::to_f64(&x)
    }
    fn exact(self) -> DoubleFloat {
        DoubleFloat::from(self)
    }
    fn magnitude(self) -> f64 {
        super::super::arithmetic::normal_up(self.abs())
    }
    fn operation(magnitude: f64) -> f64 {
        super::super::arithmetic::scaled_up(magnitude, -51)
    }
    fn storage(_: f64) -> f64 {
        0.0
    }
}

impl Number for DoubleFloat {
    fn of(x: f64) -> Self {
        DoubleFloat::from(x)
    }
    fn rounded(x: DoubleFloat) -> Self {
        x
    }
    fn exact(self) -> DoubleFloat {
        self
    }
    fn magnitude(self) -> f64 {
        RealArithmetic::magnitude(DoubleDouble, &self)
    }
    fn operation(magnitude: f64) -> f64 {
        RealArithmetic::operation(DoubleDouble, magnitude)
    }
    fn storage(_: f64) -> f64 {
        0.0
    }
}

impl<const L: usize> Number for Limbs<L> {
    fn of(x: f64) -> Self {
        Limbs::from_f64(x)
    }
    fn rounded(x: DoubleFloat) -> Self {
        Limbs::of_double(x)
    }
    /// The nearest double-double number.
    fn exact(self) -> DoubleFloat {
        RealArithmetic::to_double(LimbArithmetic::<L>, &self)
    }
    fn magnitude(self) -> f64 {
        RealArithmetic::magnitude(LimbArithmetic::<L>, &self)
    }
    fn operation(magnitude: f64) -> f64 {
        RealArithmetic::operation(LimbArithmetic::<L>, magnitude)
    }
    fn storage(magnitude: f64) -> f64 {
        RealArithmetic::operation(DoubleDouble, magnitude)
    }
}

/// A complex matrix of a block, row by row.
type Matrix<T> = Vec<(T, T)>;

/// The propagator of one block over one step.
#[derive(Clone)]
pub(super) struct Propagator {
    size: usize,
    /// Taylor coefficients of `U(m, 0)` in the chart variable.
    series: Vec<Matrix<DoubleFloat>>,
    /// `U(span, 0)`.
    whole: Matrix<DoubleFloat>,
    /// Sums of the moduli of the terms of `U(m, 0)` at the end of the step.
    sums: Vec<f64>,
    /// Bound of `|U(span, s)|` for every `s` of the step.
    late: Vec<f64>,
    /// Bound of `|U(m, s)|` for all `s <= m` of the step.
    any: Vec<f64>,
    /// Bound of the error of the computed `U(m, 0)`, anywhere in the step.
    error: Vec<f64>,
    /// How far the moduli exceed the propagator itself, see [`StepGrowth::load`].
    load: f64,
}

/// Growth of the error bounds of one block over one step.
pub(super) enum BlockGrowth {
    /// No diagonal entry: the bound only collects sources.
    None,
    /// Growth over the whole step and largest growth over a part of it.
    Scalar {
        whole: f64,
        largest: f64,
    },
    /// The same as matrices of moduli, row by row.
    Gronwall {
        whole: Vec<f64>,
        largest: Vec<f64>,
    },
    Propagator(Box<Propagator>),
}

/// Factor that covers the binary64 rounding of one product or sum of bounds.
const UP: f64 = 1.0 + 4.0 * f64::EPSILON;

/// Minimum of two bounds that keeps a NaN instead of dropping it.
fn nan_min(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}

fn modulus<T: Number>(value: &(T, T)) -> f64 {
    f64::hypot(value.0.magnitude(), value.1.magnitude())
}

fn zeros<T: Number>(size: usize) -> Matrix<T> {
    vec![(T::of(0.0), T::of(0.0)); size * size]
}

fn identity<T: Number>(size: usize) -> Matrix<T> {
    let mut result = zeros(size);
    for i in 0..size {
        result[i * (size + 1)].0 = T::of(1.0);
    }
    result
}

fn matrix_product<T: Number>(size: usize, a: &Matrix<T>, b: &Matrix<T>) -> Matrix<T> {
    let mut result = zeros(size);
    add_matrix_product(size, &mut result, a, b);
    result
}

/// `sum += a b`.
fn add_matrix_product<T: Number>(size: usize, sum: &mut Matrix<T>, a: &Matrix<T>, b: &Matrix<T>) {
    for i in 0..size {
        for k in 0..size {
            let (x, y) = a[i * size + k];
            let (real, imaginary) = (x.magnitude() != 0.0, y.magnitude() != 0.0);
            if !real && !imaginary {
                continue;
            }
            for j in 0..size {
                let (u, v) = b[k * size + j];
                let target = &mut sum[i * size + j];
                if real {
                    target.0 += x * u;
                    target.1 += x * v;
                }
                if imaginary {
                    target.0 -= y * v;
                    target.1 += y * u;
                }
            }
        }
    }
}

/// Powers of two that make the sums of the rows and of the columns of a
/// nonnegative matrix similar: `matrix[i][j] scales[j] / scales[i]` is balanced.
/// The components of a block may differ in size by many orders of magnitude.
fn balance(matrix: &[f64], size: usize) -> Vec<f64> {
    let mut scales = vec![1.0_f64; size];
    for _ in 0..64 {
        let mut changed = false;
        for i in 0..size {
            let (mut row, mut column) = (0.0, 0.0);
            for j in (0..size).filter(|&j| j != i) {
                row += matrix[i * size + j] * scales[j] / scales[i];
                column += matrix[j * size + i] * scales[i] / scales[j];
            }
            if !(row > 0.0 && column > 0.0 && row.is_finite() && column.is_finite()) {
                continue;
            }
            // Scaling component i by f divides its row and multiplies its
            // column by f.
            let exponent = (0.5 * (row / column).log2()).round();
            if exponent != 0.0 && exponent.abs() < 500.0 {
                let scale = scales[i] * power_of_two(exponent as i32);
                if scale.is_normal() {
                    scales[i] = scale;
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    scales
}

/// Largest shift of the diagonal of a block, see [`gronwall`].
const LARGEST_SHIFT: f64 = 600.0;

/// Upper bound of `exp(x)`, positive also below the binary64 range: what one step
/// diminishes a later one can amplify.
fn exponential_up(x: f64) -> f64 {
    let value = x.exp() * UP;
    if value < f64::MIN_POSITIVE {
        f64::MIN_POSITIVE
    } else {
        value
    }
}

/// Upper bound of the exponential of a matrix with nonnegative entries.
fn exponential(matrix: &[f64], size: usize) -> Vec<f64> {
    let scales = balance(matrix, size);
    let balanced = (0..size * size)
        .map(|index| matrix[index] * scales[index % size] / scales[index / size])
        .collect::<Vec<_>>();
    let norm = (0..size)
        .map(|i| balanced[i * size..(i + 1) * size].iter().sum::<f64>())
        .fold(0.0, nan_max);
    if !(norm < 700.0) {
        return vec![
            if norm.is_nan() {
                f64::NAN
            } else {
                f64::INFINITY
            };
            size * size
        ];
    }
    // exp(M) = exp(M / 2^s)^(2^s) with a norm of at most one half.
    let mut halvings = 0;
    let mut scale = 1.0;
    while norm * scale > 0.5 {
        scale *= 0.5;
        halvings += 1;
    }
    let scaled = balanced.iter().map(|x| x * scale).collect::<Vec<_>>();
    let product = |a: &[f64], b: &[f64]| nonnegative_product(a, b, size);
    let mut result = (0..size * size)
        .map(|index| if index % (size + 1) == 0 { 1.0 } else { 0.0 })
        .collect::<Vec<_>>();
    let mut term = result.clone();
    for n in 1..=18 {
        term = product(&term, &scaled);
        for value in &mut term {
            *value = *value / n as f64 * UP;
        }
        for (sum, value) in result.iter_mut().zip(&term) {
            *sum = (*sum + value) * UP;
        }
    }
    // Every entry of the neglected terms is at most `sum_(n > 18) 2^-n / n!`,
    // below 2^-75; the entries of an irreducible block are all reached.
    for value in &mut result {
        *value += f64::from_bits((1023 - 75) << 52);
    }
    for _ in 0..halvings {
        result = product(&result, &result);
    }
    (0..size * size)
        .map(|index| {
            let value = mul_up(result[index], scales[index / size]);
            div_up(value, scales[index % size])
        })
        .collect()
}

/// Upper bound of the product of two nonnegative matrices.
fn nonnegative_product(a: &[f64], b: &[f64], size: usize) -> Vec<f64> {
    let mut result = vec![0.0; size * size];
    for i in 0..size {
        for j in 0..size {
            let mut sum = 0.0;
            for k in 0..size {
                sum += mul_up(a[i * size + k], b[k * size + j]);
            }
            result[i * size + j] = sum * UP * UP;
        }
    }
    result
}

/// Entry by entry sum of nonnegative matrices.
fn sum_of(matrices: &[Vec<f64>], size: usize) -> Vec<f64> {
    (0..size * size)
        .map(|index| matrices.iter().map(|matrix| matrix[index]).sum::<f64>() * UP)
        .collect()
}

/// Largest `|G|` in the weighted norm for which the geometric series of `G` is
/// summed.
const LARGEST_CORRECTION: f64 = 0.25;
/// Natural logarithm of the factor by which the growth bounds of a block may exceed
/// its signed growth within one step: `10^3`. A bound through moduli alone may reach
/// `10^6`: its steps get shorter than anything else asks for.
const GROWTH_LIMIT: f64 = 6.907_755_278_982_137;
const MODULI_LIMIT: f64 = 2.0 * GROWTH_LIMIT;
/// The same for the terms of a propagator at the end of the step against their sum.
const CANCELLATION_LIMIT: f64 = 2.0 * GROWTH_LIMIT;
/// Relative error of a block's propagator that needs no higher order, and the
/// one that suffices in binary64 arithmetic. A propagator of the size `k` is needed
/// to `CANCELLATION_SHARE / k^2` at least: its error enters as a new one after a
/// product of the size `k`, and is carried to the end by another one.
const BLOCK_ACCURACY: f64 = 1e-13;
const BINARY64_ACCURACY: f64 = 1e-7;
const CANCELLATION_SHARE: f64 = 1e-2;
/// Smallest block whose propagator is tried in binary64 arithmetic.
const BINARY64_SIZE: usize = 4;
/// Smallest Taylor order of a block's propagator, and how far it may exceed the
/// order of the chart.
const BLOCK_ORDERS: (usize, usize) = (8, 64);
/// Products of complex numbers of one double-double propagator beyond which
/// Gronwall's bound is used instead; binary64 ones may take more, and fixed-size
/// multiprecision ones less.
const BLOCK_WORK: usize = 8_000_000;
const BINARY64_WORK: usize = 25 * BLOCK_WORK;
const WIDE_WORK: usize = BLOCK_WORK / 8;

/// The norm of a nonnegative matrix in which the weights multiply the columns and
/// divide the rows.
fn weighted_norm(matrix: &[f64], weights: &[f64]) -> f64 {
    let size = weights.len();
    (0..size)
        .map(|i| {
            (0..size)
                .map(|j| mul_up(matrix[i * size + j], weights[j] / weights[i]))
                .sum::<f64>()
                * UP
        })
        .fold(0.0, nan_max)
}

/// Upper bound of `sum_n G^n` for a small nonnegative matrix in a weighted norm.
/// `None` unless the norm is at most [`LARGEST_CORRECTION`].
fn geometric_series(g: &[f64], weights: &[f64]) -> Option<Vec<f64>> {
    let size = weights.len();
    let norm = weighted_norm(g, weights);
    if !(norm <= LARGEST_CORRECTION) {
        return None;
    }
    // The first terms entry by entry, twice as many each time: the weighted norm of
    // the others says little about an entry between components of different sizes.
    let mut sum = (0..size * size)
        .map(|index| if index % (size + 1) == 0 { 1.0 } else { 0.0 })
        .collect::<Vec<_>>();
    let mut power = g.to_vec();
    let mut rest = norm;
    for _ in 0..7 {
        let more = nonnegative_product(&power, &sum, size);
        for (sum, more) in sum.iter_mut().zip(more) {
            *sum = (*sum + more) * UP;
        }
        rest = mul_up(rest, rest);
        if rest <= 1e-60 {
            break;
        }
        power = nonnegative_product(&power, &power, size);
    }
    let rest = rest / (1.0 - norm) * UP;
    for (index, sum) in sum.iter_mut().enumerate() {
        let ratio = weights[index / size] / weights[index % size];
        *sum = (*sum + mul_up(rest, ratio)) * UP;
    }
    Some(sum)
}

/// Taylor coefficients of the propagator of a block from the center of a chart
/// and of its inverse.
struct PropagatorSeries<T> {
    series: Vec<Matrix<T>>,
    inverse: Vec<Matrix<T>>,
}

impl<T: Number> PropagatorSeries<T> {
    /// Extend both through `order` for a polynomial connection.
    fn extend(&mut self, size: usize, connection: &[Matrix<T>], order: usize) {
        if self.series.is_empty() {
            self.series.push(identity(size));
            self.inverse.push(identity(size));
        }
        for k in self.series.len() - 1..order {
            let (mut next, mut next_inverse) = (zeros(size), zeros(size));
            for (l, a) in connection.iter().enumerate().take(k + 1) {
                // dU/dm = A U and dV/dm = -V A.
                add_matrix_product(size, &mut next, a, &self.series[k - l]);
                add_matrix_product(size, &mut next_inverse, &self.inverse[k - l], a);
            }
            let divisor = T::of((k + 1) as f64);
            for value in &mut next {
                *value = (value.0 / divisor, value.1 / divisor);
            }
            for value in &mut next_inverse {
                *value = (-(value.0 / divisor), -(value.1 / divisor));
            }
            self.series.push(next);
            self.inverse.push(next_inverse);
        }
    }
}

/// Why a propagator is not at hand.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Failure {
    /// It would take too long.
    Work,
    /// The step is too long for its Taylor polynomials, whose terms add up to the
    /// exponential of this number by moduli.
    Length(f64),
    /// The chart's Taylor order is too low: the neglected terms of the entries.
    Order,
    /// Its arithmetic has too few bits for the cancellations of the block.
    Arithmetic,
    /// The entries of the block have too few digits for them.
    Entries,
}

/// Why the Taylor polynomials of one order do not give a propagator.
enum Shortage {
    /// They have not converged.
    Truncation(f64),
    Final(Failure),
}

/// What limits the accuracy of a propagator.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Limit {
    /// Its Taylor order.
    Order,
    /// Its arithmetic.
    Arithmetic,
    /// The uncertainty of the entries of the block.
    Entries,
}

/// A propagator, its relative error, and what limits it unless it suffices.
struct Computed {
    propagator: Propagator,
    reached: f64,
    limit: Option<Limit>,
}

/// The diagonal block of one strongly connected block of `A_0` in a chart.
struct BlockSeries<'a> {
    size: usize,
    /// The coefficients in the chart variable, each a matrix.
    double: Vec<Matrix<DoubleFloat>>,
    /// The same with more bits.
    wide: &'a dyn Fn() -> Vec<Matrix<Wide>>,
    /// Bounds of the neglected terms of every entry over the step, and of the
    /// rounding of the others.
    neglected: Vec<f64>,
    rounding: Vec<f64>,
    /// Length of the step, and over the distance of the nearest singular point.
    h: DoubleFloat,
    span: f64,
    ratio: f64,
}

impl Propagator {
    /// In the fastest arithmetic that keeps the cancellations of the block.
    fn new(block: &BlockSeries<'_>) -> std::result::Result<Self, Failure> {
        let size = block.size;
        let expensive = size * size * size * BLOCK_ORDERS.0 * BLOCK_ORDERS.0 > BLOCK_WORK;
        let mut best: Option<Computed> = None;
        let mut wide = Vec::new();
        let first = if size >= BINARY64_SIZE { 0 } else { 1 };
        for arithmetic in first..4 {
            let result = match arithmetic {
                0 => {
                    let series = block
                        .double
                        .iter()
                        .map(|matrix| {
                            matrix
                                .iter()
                                .map(|(x, y)| (RealLike::to_f64(x), RealLike::to_f64(y)))
                                .collect()
                        })
                        .collect::<Vec<Matrix<f64>>>();
                    Self::best::<f64>(block, &series, BINARY64_ACCURACY, BINARY64_WORK)
                }
                1 => {
                    let series = &block.double;
                    Self::best::<DoubleFloat>(block, series, BLOCK_ACCURACY, BLOCK_WORK)
                }
                2 => {
                    wide = (block.wide)();
                    let series = wide
                        .iter()
                        .map(|matrix| {
                            matrix
                                .iter()
                                .map(|(x, y)| (Limbs::<4>::of_size(x), Limbs::<4>::of_size(y)))
                                .collect()
                        })
                        .collect::<Vec<Matrix<Limbs<4>>>>();
                    Self::best::<Limbs<4>>(block, &series, BLOCK_ACCURACY, WIDE_WORK)
                }
                _ => Self::best::<Wide>(block, &wide, BLOCK_ACCURACY, WIDE_WORK),
            };
            match result {
                Ok(computed) => {
                    let limit = computed.limit;
                    if best
                        .as_ref()
                        .is_none_or(|best| computed.reached < best.reached)
                    {
                        best = Some(computed);
                    }
                    if limit != Some(Limit::Arithmetic) || (arithmetic == 0 && expensive) {
                        break;
                    }
                }
                Err(Failure::Arithmetic) => {}
                Err(failure) => {
                    return best.map(|best| best.propagator).ok_or(failure);
                }
            }
        }
        best.map(|best| best.propagator).ok_or(Failure::Arithmetic)
    }

    /// The propagator at the lowest Taylor order that gives a relative error,
    /// or the best one within the limit of the work.
    fn best<T: Number>(
        block: &BlockSeries<'_>,
        connection: &[Matrix<T>],
        accuracy: f64,
        work: usize,
    ) -> std::result::Result<Computed, Failure> {
        let size = block.size;
        let (lowest, beyond) = BLOCK_ORDERS;
        let highest = connection.len() + beyond;
        let digits = -accuracy.log10() + 1.0;
        let estimate = (digits / -block.ratio.max(1e-300).log10()).ceil();
        let mut order = (1 + estimate.clamp(0.0, 1e3) as usize).clamp(lowest, highest);
        let mut taylor = PropagatorSeries {
            series: Vec::new(),
            inverse: Vec::new(),
        };
        let mut best: Option<Computed> = None;
        let mut failure = Failure::Work;
        loop {
            if size * size * size * order * order > work {
                return best.ok_or(failure);
            }
            taylor.extend(size, connection, order);
            match Self::of_series(block, connection, &taylor, accuracy) {
                Ok(computed) => {
                    let better = best
                        .as_ref()
                        .is_none_or(|best| computed.reached < 0.1 * best.reached);
                    let last = computed.limit != Some(Limit::Order);
                    if better || (last && computed.limit.is_none()) {
                        best = Some(computed);
                    }
                    if last || !better {
                        return best.ok_or(failure);
                    }
                }
                Err(Shortage::Truncation(size)) => failure = Failure::Length(size),
                Err(Shortage::Final(failure)) => return best.ok_or(failure),
            }
            if order == highest {
                return best.ok_or(failure);
            }
            order = (order + order.div_ceil(2)).min(highest);
        }
    }

    /// The propagator from its Taylor polynomials.
    ///
    /// Let `U_c(m)` and `V_c(s)` be the computed polynomials of the propagator from
    /// the center and of its inverse. Their product `P(m, s) = U_c(m) V_c(s)` obeys
    /// `dP/dm = A P + d(m) V_c(s)` with the defect `d = dU_c/dm - A U_c`, and
    /// `P(s, s) = 1 + r(s)`. Hence the exact
    /// `U(m, s) (1 + r(s)) = P(m, s) - int_s^m U(m, t) d(t) V_c(s) dt`, and with
    /// bounds `R` of `r`, `D` of the integral of `d` and `W` of `V_c` over the step
    /// `|U| <= |P| + |U| G`, `G = R + D W`: the sums of the moduli of the terms of `P`,
    /// times `(1 - G)^-1`, bound the propagator. Where `G` is not small, its largest
    /// part tells why: the series of the propagator have not converged at this order,
    /// or the rounding or the entries are not as accurate as the block cancels.
    fn of_series<T: Number>(
        block: &BlockSeries<'_>,
        connection: &[Matrix<T>],
        taylor: &PropagatorSeries<T>,
        accuracy: f64,
    ) -> std::result::Result<Computed, Shortage> {
        let (size, span) = (block.size, block.span);
        let operation = T::operation;
        let PropagatorSeries { series, inverse } = taylor;
        let order = series.len() - 1;
        // Of all coefficients of A too: those beyond the order belong to the defect.
        let powers = span_powers(span, connection.len().max(order + 1));
        let powers = &powers[..];
        // U at the end of the step, by Horner's rule.
        let h = T::rounded(block.h);
        let mut whole = zeros::<T>(size);
        for coefficient in series.iter().rev() {
            for (value, c) in whole.iter_mut().zip(coefficient) {
                *value = (value.0 * h + c.0, value.1 * h + c.1);
            }
        }
        let product = |a: &[f64], b: &[f64]| nonnegative_product(a, b, size);
        // Moduli of the terms at the end of the step.
        let terms = |matrices: &[Matrix<T>]| {
            matrices
                .iter()
                .zip(powers)
                .map(|(matrix, &power)| {
                    matrix
                        .iter()
                        .map(|x| mul_up(modulus(x), power))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        let (a_terms, u_terms, v_terms) = (terms(connection), terms(series), terms(inverse));
        let sums = sum_of(&u_terms, size);
        let inverse_sums = sum_of(&v_terms, size);
        // Terms that cancel within the step: a shorter one keeps them. The components
        // may differ in size by many orders of magnitude: the norms balance them.
        let ends = whole.iter().map(modulus).collect::<Vec<_>>();
        let weights = balance(&sums, size);
        let length = weighted_norm(&sums, &weights).ln();
        if !(length - weighted_norm(&ends, &weights).max(1.0).ln() <= CANCELLATION_LIMIT) {
            return Err(Shortage::Final(Failure::Length(length)));
        }
        // One entry of a coefficient is a sum of at most `2 size order` products
        // of real numbers, each with two operations.
        let operations = (8 * size * order + 32) as f64;
        // The defect of the polynomial U: the products of the coefficients that
        // the recurrence leaves out, its rounding, and the uncertainty of A.
        let mut rest = vec![0.0; size * size];
        let mut left = vec![0.0; size * size];
        // Coefficients of A from `order` on, if any.
        for terms in a_terms.iter().skip(order) {
            for (sum, term) in rest.iter_mut().zip(terms) {
                *sum = (*sum + term) * UP;
            }
        }
        for (k, u) in u_terms.iter().enumerate() {
            // Sums of the moduli of A_l with l >= order - k.
            if k > 0
                && let Some(terms) = a_terms.get(order - k)
            {
                for (sum, term) in rest.iter_mut().zip(terms) {
                    *sum = (*sum + term) * UP;
                }
            }
            for (sum, term) in left.iter_mut().zip(product(&rest, u)) {
                *sum = (*sum + term) * UP;
            }
        }
        // The same by its causes, over the step.
        let over_step = |values: Vec<f64>| {
            values
                .into_iter()
                .map(|x| mul_up(x, span) * UP)
                .collect::<Vec<_>>()
        };
        let causes = [
            over_step(left),
            over_step(
                product(&rest, &sums)
                    .into_iter()
                    .map(|x| operation(operations * x))
                    .collect(),
            ),
            over_step(product(&block.neglected, &sums)),
            over_step(product(&block.rounding, &sums)),
        ];
        let defect = sum_of(&causes, size);
        // The products of all coefficients: their moduli bound P, and their sums
        // by degree, which vanish but for rounding, give r.
        let mut any = vec![0.0; size * size];
        let mut beyond = vec![0.0; size * size];
        let mut deviation = vec![0.0; size * size];
        let mut unit = vec![zeros::<T>(size); order + 1];
        for (k, u) in series.iter().enumerate() {
            for (l, v) in inverse.iter().enumerate() {
                let entries = matrix_product(size, u, v);
                let power = mul_up(powers[k], powers[l]);
                for (index, x) in entries.iter().enumerate() {
                    let term = mul_up(modulus(x), power);
                    any[index] = (any[index] + term) * UP;
                    if k + l > order {
                        beyond[index] = (beyond[index] + term) * UP;
                    } else {
                        let sum = &mut unit[k + l][index];
                        *sum = (sum.0 + x.0, sum.1 + x.1);
                    }
                }
            }
        }
        for (degree, (sums, power)) in unit.iter().zip(powers).enumerate() {
            for (index, sum) in sums.iter().enumerate() {
                let one = degree == 0 && index % (size + 1) == 0;
                let real = if one { sum.0 - T::of(1.0) } else { sum.0 };
                let term = mul_up(modulus(&(real, sum.1)), *power);
                deviation[index] = (deviation[index] + term) * UP;
            }
        }
        let both = product(&sums, &inverse_sums);
        for ((deviation, any), both) in deviation.iter_mut().zip(&mut any).zip(&both) {
            let rounding = operation(operations * both);
            *deviation = (*deviation + rounding) * UP;
            *any = (*any + rounding) * UP;
        }
        let [truncation, arithmetic, neglected, entries] =
            causes.map(|cause| product(&cause, &inverse_sums));
        let parts = [
            sum_of(&[truncation, beyond], size),
            sum_of(&[arithmetic, deviation], size),
            neglected,
            entries,
        ];
        let g = sum_of(&parts, size);
        let weights = balance(&any, size);
        let shares = parts.each_ref().map(|part| weighted_norm(part, &weights));
        let Some(correction) = geometric_series(&g, &weights) else {
            let large = |part: usize| !(shares[part] <= LARGEST_CORRECTION / 8.0);
            return Err(if large(0) {
                Shortage::Truncation(length)
            } else if large(2) {
                Shortage::Final(Failure::Order)
            } else if large(3) {
                Shortage::Final(Failure::Entries)
            } else {
                Shortage::Final(Failure::Arithmetic)
            });
        };
        let mut late = both
            .iter()
            .map(|both| operation(operations * both))
            .collect::<Vec<_>>();
        for (v, &power) in inverse.iter().zip(powers) {
            for (sum, x) in late.iter_mut().zip(matrix_product(size, &whole, v)) {
                *sum = (*sum + mul_up(modulus(&x), power)) * UP;
            }
        }
        let late = product(&late, &correction);
        let any = product(&any, &correction);
        let error = product(&any, &defect)
            .iter()
            .zip(&sums)
            .map(|(error, sum)| (error + operation(operations * sum) + T::storage(4.0 * sum)) * UP)
            .collect::<Vec<_>>();
        let reached = error
            .iter()
            .zip(&any)
            .map(|(error, any)| if *error == 0.0 { 0.0 } else { error / any })
            .fold(0.0, nan_max);
        let extent = weighted_norm(&any, &weights);
        let wanted = accuracy.min(CANCELLATION_SHARE / (extent * extent));
        let limit = if reached <= wanted {
            None
        } else if shares[0] >= shares[1] && shares[0] >= shares[2] + shares[3] {
            Some(Limit::Order)
        } else if weighted_norm(&error, &weights) <= wanted * extent {
            // Only entries far below the others err by more.
            None
        } else if shares[1] >= shares[2] + shares[3] {
            Some(Limit::Arithmetic)
        } else {
            Some(Limit::Entries)
        };
        let exact = |matrix: &Matrix<T>| {
            matrix
                .iter()
                .map(|(x, y)| (x.exact(), y.exact()))
                .collect::<Vec<_>>()
        };
        let load = {
            let weights = balance(&any, size);
            let growth = weighted_norm(&ends, &weights).max(1.0);
            (weighted_norm(&any, &weights) / growth).ln() / GROWTH_LIMIT
        };
        let propagator = Self {
            size,
            series: series.iter().map(&exact).collect(),
            whole: exact(&whole),
            sums,
            late,
            any,
            error,
            load,
        };
        if propagator.is_finite() {
            Ok(Computed {
                propagator,
                reached,
                limit,
            })
        } else {
            Err(Shortage::Final(Failure::Length(length)))
        }
    }

    fn is_finite(&self) -> bool {
        self.late
            .iter()
            .chain(&self.any)
            .chain(&self.error)
            .chain(&self.sums)
            .all(|x| x.is_finite())
    }

    /// Carry a product of earlier propagators across the step: the product at
    /// its end, and bounds over the step.
    fn carried(&self, earlier: &Matrix<DoubleFloat>, powers: &[f64]) -> Carried {
        let size = self.size;
        let operation = <DoubleFloat as Number>::operation;
        let product = |a: &[f64], b: &[f64]| nonnegative_product(a, b, size);
        let moduli = earlier.iter().map(modulus).collect::<Vec<_>>();
        let operations = (8 * size * self.series.len() + 32) as f64;
        let deviation = product(&self.error, &moduli)
            .iter()
            .zip(product(&self.sums, &moduli))
            .map(|(error, rounding)| (error + operation(operations * rounding)) * UP)
            .collect::<Vec<_>>();
        let mut suprema = deviation.clone();
        for (u, power) in self.series.iter().zip(powers) {
            for (sum, x) in suprema.iter_mut().zip(matrix_product(size, u, earlier)) {
                *sum = (*sum + mul_up(modulus(&x), *power)) * UP;
            }
        }
        let end = matrix_product(size, &self.whole, earlier);
        Carried {
            ends: end.iter().map(modulus).collect(),
            end,
            deviation,
            suprema,
        }
    }
}

/// A product of propagators at the end of a step.
struct Carried {
    end: Matrix<DoubleFloat>,
    /// Moduli of the product at the end of the step, bounds of its error, and
    /// bounds of the exact product anywhere in the step.
    ends: Vec<f64>,
    deviation: Vec<f64>,
    suprema: Vec<f64>,
}

/// Bounds over one step, in the form the propagation needs.
pub(super) struct StepGrowth {
    integrals: Vec<f64>,
    blocks: Vec<BlockGrowth>,
    /// Powers of the length of the step, enough for every propagator.
    powers: Vec<f64>,
    /// Largest growth factor of any block.
    pub(super) largest: f64,
    /// How much shorter a step keeps the bounds close to the growth that they bound:
    /// the ratio of the logarithm of their excess over it to the one that a step may
    /// have. Both grow with the length of the step: at a load of two, half the step
    /// has one.
    pub(super) load: f64,
    /// Whether the entries of a block need the terms that the chart's Taylor order
    /// neglects.
    pub(super) order: bool,
    /// Whether a block cancels beyond the digits of its entries.
    pub(super) imprecise: bool,
}

/// Largest row sum of a nonnegative matrix.
fn largest_row(matrix: &[f64], size: usize) -> f64 {
    (0..size)
        .map(|i| matrix[i * size..(i + 1) * size].iter().sum::<f64>())
        .fold(0.0, nan_max)
}

/// Bounds of Gronwall type of one block: the exponentials of the comparison
/// matrix of the suprema of the moduli, with the suprema of the real parts on
/// the diagonal. Also the logarithm of a bound of their size.
fn gronwall(
    blocks: &Blocks,
    connection: &ExactConnection,
    rows: &[Range<usize>],
    positions: &[PositionBound],
    index: usize,
) -> (BlockGrowth, f64) {
    let block = &blocks.blocks[index];
    let size = block.len();
    let mut whole = vec![0.0; size * size];
    let mut largest = vec![0.0; size * size];
    for (i, &row) in block.iter().enumerate() {
        for position in rows[row].clone() {
            let exact = &connection.positions[position];
            if exact.order != 0 {
                break;
            }
            let Ok(j) = block.binary_search(&exact.column) else {
                continue;
            };
            let bound = &positions[position];
            if i == j {
                whole[i * size + j] = bound.signed_supremum;
                largest[i * size + j] = nan_max(bound.signed_supremum, 0.0);
            } else {
                whole[i * size + j] = bound.supremum;
                largest[i * size + j] = bound.supremum;
            }
        }
    }
    // A diagonal below zero is shifted out of the exponential, as far as the exponential
    // of the shift is a binary64 number; what remains below zero counts as zero.
    let shift = (0..size).map(|i| -whole[i * (size + 1)]).fold(0.0, nan_max);
    let shift = nan_min(shift, LARGEST_SHIFT);
    let mut diagonal = 0.0;
    for i in 0..size {
        let entry = &mut whole[i * (size + 1)];
        *entry = nan_max(*entry + shift, 0.0);
        diagonal = nan_max(diagonal, *entry);
    }
    // With the rounding of the shifted diagonal.
    let factor = exponential_up(-shift) * (1.0 + f64::EPSILON * diagonal);
    let exponent = weighted_norm(&largest, &balance(&largest, size));
    let growth = BlockGrowth::Gronwall {
        whole: exponential(&whole, size)
            .into_iter()
            .map(|x| mul_up(x, factor) * UP)
            .collect(),
        largest: exponential(&largest, size),
    };
    (growth, exponent)
}

/// The largest integral over a step of the moduli of a strongly connected block, in
/// the norm that balances its components: how much a block can change them.
pub(super) fn extent(
    blocks: &Blocks,
    connection: &ExactConnection,
    rows: &[Range<usize>],
    positions: &[PositionBound],
) -> f64 {
    blocks
        .blocks
        .iter()
        .map(|block| {
            let size = block.len();
            let mut moduli = vec![0.0; size * size];
            for (i, &row) in block.iter().enumerate() {
                for position in rows[row].clone() {
                    let exact = &connection.positions[position];
                    if exact.order != 0 {
                        break;
                    }
                    if let Ok(j) = block.binary_search(&exact.column) {
                        moduli[i * size + j] = positions[position].supremum;
                    }
                }
            }
            weighted_norm(&moduli, &balance(&moduli, size))
        })
        .fold(0.0, nan_max)
}

/// What [`StepGrowth::new`] needs of a chart.
pub(super) struct ChartView<'a> {
    pub(super) rows: &'a [Range<usize>],
    pub(super) couplings: &'a [Coupling],
    /// The series of a coupling in double-double numbers, and with more bits.
    pub(super) series: &'a dyn Fn(usize) -> Vec<DoubleFloat>,
    pub(super) wide: &'a dyn Fn(usize) -> Vec<Wide>,
    pub(super) bounds: &'a [CouplingBound],
    pub(super) order: usize,
    /// Length of the step in the chart variable, and over the distance of the
    /// nearest singular point.
    pub(super) h: DoubleFloat,
    pub(super) span: f64,
    pub(super) ratio: f64,
}

impl ChartView<'_> {
    /// The propagator of a block of several components; `None` for entries outside
    /// its range.
    fn propagator(
        &self,
        blocks: &Blocks,
        index: usize,
    ) -> Option<std::result::Result<Propagator, Failure>> {
        let block = &blocks.blocks[index];
        let size = block.len();
        // The couplings of the block with their places in its matrix.
        let mut inside = Vec::new();
        for (i, &row) in block.iter().enumerate() {
            for coupling_index in self.rows[row].clone() {
                let coupling = &self.couplings[coupling_index];
                if coupling.order != 0 {
                    break;
                }
                if blocks.block_of[coupling.column] != index {
                    continue;
                }
                let j = block.binary_search(&coupling.column).ok()?;
                inside.push((i * size + j, coupling_index, coupling.imaginary));
            }
        }
        let mut double = vec![zeros::<DoubleFloat>(size); self.order];
        let mut neglected = vec![0.0; size * size];
        let mut rounding = vec![0.0; size * size];
        for &(place, coupling, imaginary) in &inside {
            let bound = &self.bounds[coupling];
            neglected[place] += bound.neglected;
            rounding[place] += bound.rounding;
            for (matrix, value) in double.iter_mut().zip((self.series)(coupling)) {
                let modulus = value.magnitude();
                if modulus < PROPAGATOR_RANGE.0 {
                    rounding[place] += modulus;
                    continue;
                }
                if !(modulus <= PROPAGATOR_RANGE.1) {
                    return None;
                }
                let target = &mut matrix[place];
                if imaginary {
                    target.1 = value;
                } else {
                    target.0 = value;
                }
            }
        }
        let wide = || {
            let mut matrices = vec![zeros::<Wide>(size); self.order];
            for &(place, coupling, imaginary) in &inside {
                for (matrix, value) in matrices.iter_mut().zip((self.wide)(coupling)) {
                    // Every one that is dropped here has been above, too.
                    if value.magnitude() < 0.5 * PROPAGATOR_RANGE.0 {
                        continue;
                    }
                    let target = &mut matrix[place];
                    if imaginary {
                        target.1 = value;
                    } else {
                        target.0 = value;
                    }
                }
            }
            matrices
        };
        Some(Propagator::new(&BlockSeries {
            size,
            double,
            wide: &wide,
            neglected,
            rounding,
            h: self.h,
            span: self.span,
            ratio: self.ratio,
        }))
    }
}

/// Moduli outside `[2^-500, 2^500]` do not enter a propagator: products of two
/// numbers below would lose bits, and products of two above overflow.
const PROPAGATOR_RANGE: (f64, f64) = (power_of_two_constant(-500), power_of_two_constant(500));

const fn power_of_two_constant(exponent: i32) -> f64 {
    f64::from_bits(((1023 + exponent) as u64) << 52)
}

impl StepGrowth {
    /// `positions` holds the bounds of every position, in the order of the
    /// connection.
    pub(super) fn new(
        blocks: &Blocks,
        connection: &ExactConnection,
        rows: &[Range<usize>],
        positions: &[PositionBound],
        chart: &ChartView<'_>,
    ) -> Self {
        let mut largest_growth = 1.0_f64;
        let mut load = 0.0_f64;
        let (mut order, mut imprecise) = (false, false);
        let mut longest = 0;
        let block_growth = blocks
            .blocks
            .iter()
            .enumerate()
            .map(|(index, block)| {
                let size = block.len();
                let growth = if size == 1 {
                    let row = block[0];
                    let diagonal = rows[row].clone().find(|&position| {
                        let exact = &connection.positions[position];
                        exact.order == 0 && exact.column == row
                    });
                    let Some(diagonal) = diagonal else {
                        return BlockGrowth::None;
                    };
                    // Both bound the integral of the real part over any part
                    // of the step; a NaN is kept.
                    let bound = &positions[diagonal];
                    let largest = nan_min(nan_max(bound.signed_supremum, 0.0), bound.integral);
                    let whole = nan_min(bound.signed_integral, largest);
                    // An error that arises at the end of the step is bounded as if it
                    // arose at its start.
                    load = nan_max(load, largest / GROWTH_LIMIT);
                    BlockGrowth::Scalar {
                        whole: exponential_up(whole),
                        largest: exponential_up(largest),
                    }
                } else {
                    match chart.propagator(blocks, index) {
                        Some(Ok(propagator)) => {
                            load = nan_max(load, propagator.load);
                            BlockGrowth::Propagator(Box::new(propagator))
                        }
                        failed => {
                            let (growth, exponent) =
                                gronwall(blocks, connection, rows, positions, index);
                            // Where the bound through moduli is moderate, it serves.
                            if !(exponent <= MODULI_LIMIT) {
                                match failed {
                                    Some(Err(Failure::Order)) => order = true,
                                    Some(Err(Failure::Arithmetic | Failure::Entries)) => {
                                        imprecise = true;
                                    }
                                    // At least half the step.
                                    Some(Err(Failure::Length(length))) => {
                                        let shorter = nan_max(2.0 * length / GROWTH_LIMIT, 2.0);
                                        load = nan_max(load, shorter);
                                    }
                                    _ => load = nan_max(load, exponent / MODULI_LIMIT),
                                }
                            }
                            growth
                        }
                    }
                };
                largest_growth = match &growth {
                    BlockGrowth::None => largest_growth,
                    BlockGrowth::Scalar { largest, .. } => nan_max(largest_growth, *largest),
                    BlockGrowth::Gronwall { largest, .. } => {
                        nan_max(largest_growth, largest_row(largest, size))
                    }
                    BlockGrowth::Propagator(propagator) => {
                        longest = longest.max(propagator.series.len());
                        nan_max(largest_growth, largest_row(&propagator.any, size))
                    }
                };
                growth
            })
            .collect();
        Self {
            integrals: positions.iter().map(|bound| bound.integral).collect(),
            blocks: block_growth,
            powers: span_powers(chart.span, longest),
            largest: largest_growth,
            load,
            order,
            imprecise,
        }
    }

    /// Bounds of the modulus of every position, integrated over the step.
    pub(super) fn integrals(&self) -> &[f64] {
        &self.integrals
    }

    /// Bounds of the growth, to the end of the step and to any later point of
    /// it, of errors that arise in a block anywhere in the step: matrices of
    /// moduli, row by row; `None` without growth.
    pub(super) fn arising(&self, block: usize) -> Option<(&[f64], &[f64])> {
        match &self.blocks[block] {
            BlockGrowth::None => None,
            BlockGrowth::Scalar { largest, .. } => {
                let largest = std::slice::from_ref(largest);
                Some((largest, largest))
            }
            BlockGrowth::Gronwall { largest, .. } => Some((largest, largest)),
            BlockGrowth::Propagator(propagator) => Some((&propagator.late, &propagator.any)),
        }
    }

    /// Bounds at the end of the step of errors that are bounded by `start` at
    /// its start, without any new ones, all taken componentwise.
    pub(super) fn carry(
        &self,
        blocks: &Blocks,
        connection: &ExactConnection,
        rows: &[Range<usize>],
        start: &[f64],
    ) -> Vec<f64> {
        let n = blocks.block_of.len();
        let mut ends = vec![0.0; start.len()];
        let mut suprema = vec![0.0; start.len()];
        for e in 0..start.len() / n {
            for (index, block) in blocks.blocks.iter().enumerate() {
                let size = block.len();
                let sources = block
                    .iter()
                    .map(|&row| {
                        let mut source = 0.0;
                        for position in rows[row].clone() {
                            let exact = &connection.positions[position];
                            if exact.order > e {
                                break;
                            }
                            if exact.order == 0 && blocks.block_of[exact.column] == index {
                                continue;
                            }
                            source += mul_up(
                                self.integrals[position],
                                suprema[(e - exact.order) * n + exact.column],
                            );
                        }
                        source
                    })
                    .collect::<Vec<_>>();
                let starts = block
                    .iter()
                    .map(|&row| start[e * n + row])
                    .collect::<Vec<_>>();
                // Growth of the start to the end and to any point of the step,
                // and of the sources to the end and to any later point.
                let one = [1.0];
                let (whole, over, late, any): (Vec<f64>, Vec<f64>, &[f64], &[f64]) =
                    match &self.blocks[index] {
                        BlockGrowth::None => (vec![1.0], vec![1.0], &one, &one),
                        BlockGrowth::Scalar { whole, largest } => {
                            let largest = std::slice::from_ref(largest);
                            (vec![*whole], largest.to_vec(), largest, largest)
                        }
                        BlockGrowth::Gronwall { whole, largest } => {
                            (whole.clone(), largest.clone(), largest, largest)
                        }
                        BlockGrowth::Propagator(propagator) => (
                            propagator
                                .whole
                                .iter()
                                .zip(&propagator.error)
                                .map(|(x, error)| (modulus(x) + error) * UP)
                                .collect(),
                            propagator
                                .sums
                                .iter()
                                .zip(&propagator.error)
                                .map(|(sum, error)| (sum + error) * UP)
                                .collect(),
                            &propagator.late,
                            &propagator.any,
                        ),
                    };
                for (i, &row) in block.iter().enumerate() {
                    let (mut end, mut supremum) = (0.0, 0.0);
                    for j in 0..size {
                        let entry = i * size + j;
                        end += mul_up(whole[entry], starts[j]) + mul_up(late[entry], sources[j]);
                        supremum += mul_up(over[entry], starts[j]) + mul_up(any[entry], sources[j]);
                    }
                    ends[e * n + row] = end * UP * UP;
                    suprema[e * n + row] = supremum * UP * UP;
                }
            }
        }
        ends
    }

    /// Whether every bound is finite.
    pub(super) fn is_finite(&self) -> bool {
        self.largest.is_finite()
            && self.integrals.iter().all(|x| x.is_finite())
            && self.blocks.iter().all(|growth| match growth {
                BlockGrowth::None => true,
                BlockGrowth::Scalar { whole, largest } => whole.is_finite() && largest.is_finite(),
                BlockGrowth::Gronwall { whole, largest } => {
                    whole.iter().chain(largest).all(|x| x.is_finite())
                }
                BlockGrowth::Propagator(propagator) => propagator.is_finite(),
            })
    }
}

/// Errors that entered a block at one time.
struct Contribution {
    /// Product of the computed propagators since then. What it deviates from
    /// the exact one has entered as later errors.
    product: Matrix<DoubleFloat>,
    /// Bounds of the errors then, by epsilon order and member of the block,
    /// with and without the inherited boundary errors.
    errors: [Vec<f64>; 2],
}

/// Componentwise error bounds along the path, with and without the inherited
/// boundary errors.
pub(super) struct ErrorState {
    pub(super) bounds: [Vec<f64>; 2],
    /// Of every block with more than one component.
    contributions: Vec<Vec<Contribution>>,
}

impl ErrorState {
    pub(super) fn new(blocks: &Blocks, bounds: [Vec<f64>; 2]) -> Self {
        let n = blocks.block_of.len();
        let contributions = blocks
            .blocks
            .iter()
            .map(|block| {
                if block.len() == 1 {
                    return Vec::new();
                }
                let size = block.len();
                vec![Contribution {
                    product: identity(size),
                    errors: [0, 1].map(|version: usize| {
                        let bound: &Vec<f64> = &bounds[version];
                        (0..bound.len() / n)
                            .flat_map(|e| block.iter().map(move |&row| bound[e * n + row]))
                            .collect()
                    }),
                }]
            })
            .collect();
        Self {
            bounds,
            contributions,
        }
    }

    /// Carry the bounds across one step. `local` are the errors that arise in
    /// the step. Returns the bounds at its end of those errors alone.
    pub(super) fn propagate(
        &mut self,
        blocks: &Blocks,
        connection: &ExactConnection,
        rows: &[Range<usize>],
        local: &[f64],
        growth: &StepGrowth,
    ) -> Vec<f64> {
        let n = blocks.block_of.len();
        let size_of_bounds = local.len();
        let count = size_of_bounds / n;
        // The propagators applied to what earlier charts contributed.
        let mut applied = Vec::with_capacity(blocks.blocks.len());
        for (contributions, growth_of) in self.contributions.iter().zip(&growth.blocks) {
            let BlockGrowth::Propagator(propagator) = growth_of else {
                applied.push(Vec::new());
                continue;
            };
            applied.push(
                contributions
                    .iter()
                    .map(|contribution| propagator.carried(&contribution.product, &growth.powers))
                    .collect::<Vec<_>>(),
            );
        }
        let mut entered = blocks
            .blocks
            .iter()
            .map(|block| {
                let size = if block.len() == 1 {
                    0
                } else {
                    block.len() * count
                };
                [vec![0.0; size], vec![0.0; size]]
            })
            .collect::<Vec<_>>();
        // With and without the inherited errors, and the errors of this step
        // alone, which start from zero.
        let mut fresh = vec![0.0; size_of_bounds];
        #[allow(clippy::needless_range_loop)] // It indexes more than what enters.
        for version in 0..3 {
            // Suprema of the bounds over the step, for the couplings.
            let mut suprema = vec![0.0; size_of_bounds];
            let mut sources = Vec::new();
            for e in 0..count {
                for (index, (block, growth_of)) in
                    blocks.blocks.iter().zip(&growth.blocks).enumerate()
                {
                    sources.clear();
                    for &row in block {
                        let mut source = local[e * n + row];
                        for position in rows[row].clone() {
                            let exact = &connection.positions[position];
                            if exact.order > e {
                                break;
                            }
                            if exact.order == 0 && blocks.block_of[exact.column] == index {
                                continue;
                            }
                            source += mul_up(
                                growth.integrals[position],
                                suprema[(e - exact.order) * n + exact.column],
                            );
                        }
                        sources.push(source);
                    }
                    let bound = match version {
                        2 => &mut fresh,
                        _ => &mut self.bounds[version],
                    };
                    match growth_of {
                        BlockGrowth::None => {
                            for (&row, &source) in block.iter().zip(&sources) {
                                let end = bound[e * n + row] + source;
                                bound[e * n + row] = end;
                                suprema[e * n + row] = end;
                            }
                        }
                        BlockGrowth::Scalar { whole, largest } => {
                            let target = e * n + block[0];
                            let start = bound[target];
                            suprema[target] = mul_up(*largest, start + sources[0]) * UP;
                            bound[target] =
                                (mul_up(*whole, start) + mul_up(*largest, sources[0])) * UP;
                        }
                        BlockGrowth::Gronwall { whole, largest } => {
                            let size = block.len();
                            let starts = block
                                .iter()
                                .map(|&row| bound[e * n + row])
                                .collect::<Vec<_>>();
                            for (i, &row) in block.iter().enumerate() {
                                let mut supremum = 0.0;
                                let mut end = 0.0;
                                for j in 0..size {
                                    let growth = largest[i * size + j];
                                    supremum += mul_up(growth, starts[j] + sources[j]);
                                    end += mul_up(whole[i * size + j], starts[j])
                                        + mul_up(growth, sources[j]);
                                }
                                suprema[e * n + row] = supremum * UP * UP;
                                bound[e * n + row] = end * UP * UP;
                            }
                        }
                        BlockGrowth::Propagator(propagator) => {
                            let size = block.len();
                            for (i, &row) in block.iter().enumerate() {
                                let mut supremum = 0.0;
                                let mut enters = 0.0;
                                for (j, &source) in sources.iter().enumerate() {
                                    supremum += mul_up(propagator.any[i * size + j], source);
                                    enters += mul_up(propagator.late[i * size + j], source);
                                }
                                let mut end = 0.0;
                                if version < 2 {
                                    for (contribution, carried) in
                                        self.contributions[index].iter().zip(&applied[index])
                                    {
                                        let errors =
                                            &contribution.errors[version][e * size..(e + 1) * size];
                                        for (j, &error) in errors.iter().enumerate() {
                                            end += mul_up(carried.ends[i * size + j], error);
                                            enters +=
                                                mul_up(carried.deviation[i * size + j], error);
                                            supremum +=
                                                mul_up(carried.suprema[i * size + j], error);
                                        }
                                    }
                                    entered[index][version][e * size + i] = enters * UP * UP;
                                }
                                end += enters;
                                bound[e * n + row] = end * UP * UP;
                                suprema[e * n + row] = supremum * UP * UP;
                            }
                        }
                    }
                }
            }
        }
        for (index, block) in blocks.blocks.iter().enumerate() {
            let size = block.len();
            if size == 1 {
                continue;
            }
            if matches!(growth.blocks[index], BlockGrowth::Gronwall { .. }) {
                // The bounds at the end of the step as one contribution.
                self.contributions[index] = vec![Contribution {
                    product: identity(size),
                    errors: [0, 1].map(|version: usize| {
                        let bounds = &self.bounds[version];
                        (0..count)
                            .flat_map(|e| block.iter().map(move |&row| bounds[e * n + row]))
                            .collect()
                    }),
                }];
                continue;
            }
            for (contribution, carried) in self.contributions[index]
                .iter_mut()
                .zip(std::mem::take(&mut applied[index]))
            {
                contribution.product = carried.end;
            }
            self.contributions[index].push(Contribution {
                product: identity(size),
                errors: std::mem::take(&mut entered[index]),
            });
            let most = max_contributions(size);
            if self.contributions[index].len() > most {
                // The older half as one bound of the present errors.
                let old = self.contributions[index]
                    .drain(..most.div_ceil(2))
                    .collect::<Vec<_>>();
                let mut errors = [vec![0.0; size * count], vec![0.0; size * count]];
                for contribution in &old {
                    for i in 0..size {
                        for j in 0..size {
                            let factor = modulus(&contribution.product[i * size + j]) * UP;
                            for e in 0..count {
                                for (errors, source) in errors.iter_mut().zip(&contribution.errors)
                                {
                                    errors[e * size + i] +=
                                        mul_up(factor, source[e * size + j]) * UP;
                                }
                            }
                        }
                    }
                }
                self.contributions[index].insert(
                    0,
                    Contribution {
                        product: identity(size),
                        errors,
                    },
                );
            }
        }
        fresh
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blocks_follow_their_dependencies() {
        // 0 <-> 2, 1 -> 0, 3 -> 3, 4 -> 1, 5 -> 4 -> 5
        let depends = [vec![2], vec![0], vec![0], vec![3], vec![1, 5], vec![4]];
        let blocks = Blocks::new(&depends);
        let mut sorted = blocks.blocks.clone();
        sorted.sort();
        assert_eq!(sorted, [vec![0, 2], vec![1], vec![3], vec![4, 5]]);
        for (row, columns) in depends.iter().enumerate() {
            for &column in columns {
                assert!(blocks.block_of[column] <= blocks.block_of[row]);
            }
        }
        // A chain deeper than a recursive search could follow.
        let n = 200_000;
        let chain = (0..n)
            .map(|i| if i == 0 { Vec::new() } else { vec![i - 1] })
            .collect::<Vec<_>>();
        let blocks = Blocks::new(&chain);
        assert_eq!(blocks.blocks.len(), n);
        assert!((1..n).all(|i| blocks.block_of[i - 1] < blocks.block_of[i]));
    }

    #[test]
    fn exponentials_bound_the_exact_ones() {
        for (a, b, c, d) in [
            (0.0, 1.0, 1.0, 0.0),
            (0.3, 1e6, 1e-6, 0.2),
            (0.3, 1e30, 2e-30, 0.2),
            (2.0, 1e-40, 3e41, 0.0),
            (3.0, 2.0, 7.0, 1.0),
            (1e-9, 1e-12, 1e-11, 1e-3),
        ] {
            let bound = exponential(&[a, b, c, d], 2);
            // exp(M) for a 2x2 matrix in closed form.
            let half: f64 = (a + d) / 2.0;
            let difference = (a - d) / 2.0;
            let root: f64 = (difference * difference + b * c).sqrt();
            let (cosh, sinh) = (
                root.cosh(),
                if root == 0.0 { 1.0 } else { root.sinh() / root },
            );
            let exact = [
                cosh + difference * sinh,
                b * sinh,
                c * sinh,
                cosh - difference * sinh,
            ]
            .map(|x| x * half.exp());
            for (bound, exact) in bound.iter().zip(exact) {
                assert!(*bound >= exact * (1.0 - 1e-13), "{bound} {exact}");
                assert!(*bound <= exact * (1.0 + 1e-9) + 1e-20, "{bound} {exact}");
            }
        }
        assert!(exponential(&[1e3, 1.0, 1.0, 1.0], 2)[0].is_infinite());
        assert!(exponential(&[f64::NAN, 0.0, 0.0, 1.0], 2)[0].is_nan());
        // Entries below the binary64 range stay positive.
        for matrix in [[0.0, 1e-300, 1e300, 0.0], [0.0, 1e-200, 0.0, 600.0]] {
            let bound = exponential(&matrix, 2);
            assert!(bound.iter().all(|&x| x >= f64::MIN_POSITIVE), "{bound:?}");
        }
        for x in [-700.0, -708.0, -720.0, -745.0, -746.0, -800.0, -1e300] {
            let bound = exponential_up(x);
            assert!(bound >= f64::MIN_POSITIVE && bound >= x.exp());
        }
        assert!(exponential_up(f64::NAN).is_nan());
    }

    /// The propagator over a unit step of the constant block with the entries
    /// `x`, `x^2 - 1/4`, `-1`, `-x`, whose square is one quarter, with bounds of the
    /// rounding of its entries relative to them.
    fn cancelling(x: f64, rounding: f64) -> std::result::Result<Propagator, Failure> {
        let order = 40;
        let (one, quarter) = (Wide::of(1.0), Wide::of(0.25));
        let wide = Wide::of(x);
        let entries = [wide, wide * wide - quarter, -one, -wide];
        let matrices = |zero: (Wide, Wide)| {
            let mut connection = vec![vec![zero; 4]; order];
            connection[0] = entries.map(|entry| (entry, zero.0)).to_vec();
            connection
        };
        let zero = (Wide::of(0.0), Wide::of(0.0));
        let double = matrices(zero)
            .iter()
            .map(|matrix| matrix.iter().map(|(x, y)| (x.exact(), y.exact())).collect())
            .collect();
        Propagator::new(&BlockSeries {
            size: 2,
            double,
            wide: &|| matrices(zero),
            neglected: vec![0.0; 4],
            rounding: entries.map(|entry| rounding * entry.magnitude()).to_vec(),
            h: DoubleFloat::from(1.0),
            span: 1.0,
            ratio: 0.25,
        })
    }

    /// The propagator of a constant matrix is its exponential; a nearly nilpotent
    /// one with large entries keeps a bound of their size, in an arithmetic that
    /// keeps their cancellations.
    #[test]
    fn propagators_keep_the_cancellation_of_a_block() {
        let (cosh, sinh) = (0.5_f64.cosh(), 0.5_f64.sinh() * 2.0);
        for x in [1e3, 1e6, 1e9, 1e12, 1e16] {
            let propagator = cancelling(x, 0.0).unwrap();
            for (index, a) in [x, x * x - 0.25, -1.0, -x].into_iter().enumerate() {
                let exact = if index % 3 == 0 { cosh } else { 0.0 } + a * sinh;
                let value = modulus(&propagator.whole[index]);
                assert!((value - exact.abs()).abs() < 1e-12 * exact.abs().max(1.0));
                // U(m, s) = U(m - s): its moduli on [0, 1].
                let largest = cosh + a.abs() * sinh;
                assert!(propagator.any[index] >= exact.abs());
                assert!(
                    propagator.any[index] <= 4.0 * largest,
                    "{x} {}",
                    propagator.any[index]
                );
                assert!(propagator.late[index] >= exact.abs());
                assert!(propagator.late[index] <= 4.0 * largest);
                assert!(propagator.error[index] < 1e-9 * largest);
            }
            assert!(propagator.load < 0.5, "{x} {}", propagator.load);
        }
        // Over many steps the bounds of the kept products do not multiply.
        let x = 1000.0;
        let propagator = cancelling(x, 0.0).unwrap();
        let powers = span_powers(1.0, 200);
        let mut product = identity(2);
        for step in 1..=20 {
            let carried = propagator.carried(&product, &powers);
            let (end, over) = (carried.ends[1], carried.suprema[1]);
            let t = f64::from(step);
            let exact = (x * x - 0.25) * (0.5 * t).sinh() * 2.0;
            assert!((end / exact - 1.0).abs() < 1e-6, "{end} {exact}");
            assert!(over >= end * (1.0 - 1e-12) && over < 4.0 * end);
            product = carried.end;
        }
        // Entries that are not known as accurately as they cancel.
        assert!(cancelling(1e6, 1e-30).is_ok());
        assert_eq!(cancelling(1e12, 1e-30).err(), Some(Failure::Entries));
    }

    /// `dU/dm = A U` with the entry `(first + 1) m^first` of `A` alone: whatever the
    /// Taylor order of the propagator is, its bounds know the entry.
    #[test]
    fn propagators_know_the_terms_beyond_their_order() {
        let number = |x: f64| (DoubleFloat::from(x), DoubleFloat::from(0.0));
        for first in [0, 4, 11, 22, 39] {
            for (ratio, span) in [(0.0, 1.0), (0.03, 1.0), (0.1, 1.0), (0.25, 1.0), (0.1, 0.5)] {
                let mut double = vec![vec![number(0.0); 4]; 40];
                double[first][2] = number(first as f64 + 1.0);
                let propagator = Propagator::new(&BlockSeries {
                    size: 2,
                    double,
                    wide: &|| unreachable!("the rounding is not the reason"),
                    neglected: vec![0.0; 4],
                    rounding: vec![0.0; 4],
                    h: DoubleFloat::from(span),
                    span,
                    ratio,
                })
                .unwrap();
                let exact = power_of_two(if span < 1.0 { -1 } else { 0 }).powi(first as i32 + 1);
                // A term of the defect is not integrated.
                let most = 4.0 * (first as f64 + 1.0);
                for bound in [propagator.late[2], propagator.any[2]] {
                    assert!(
                        bound >= exact && bound < most * exact,
                        "{first} {bound} {exact}"
                    );
                }
                let value = modulus(&propagator.whole[2]);
                let error = (value - exact).abs();
                assert!(error <= propagator.error[2], "{first} {value} {exact}");
            }
        }
    }

    /// A solution that turns many times within the step loses its size in the
    /// moduli of its terms: the load tells how much shorter the step should be.
    #[test]
    fn propagators_of_long_steps_ask_for_shorter_ones() {
        let rotation = |k: f64, span: f64| {
            let order = 40;
            let number = |x: f64| (DoubleFloat::from(x), DoubleFloat::from(0.0));
            let mut double = vec![vec![number(0.0); 4]; order];
            double[0] = [0.0, k, -k, 0.0].map(number).to_vec();
            Propagator::new(&BlockSeries {
                size: 2,
                double,
                wide: &|| unreachable!("the rounding is not the reason"),
                neglected: vec![0.0; 4],
                rounding: vec![0.0; 4],
                h: DoubleFloat::from(span),
                span,
                ratio: 0.0,
            })
        };
        assert!(rotation(1.0, 1.0).unwrap().load < 0.5);
        let load = rotation(8.0, 1.0).unwrap().load;
        // The moduli exceed the propagator by exp(16).
        assert!((2.0..3.0).contains(&load), "{load}");
        assert!(rotation(8.0, 0.25).unwrap().load < 1.0);
        assert!(matches!(
            rotation(400.0, 1.0).err(),
            Some(Failure::Length(length)) if length > 20.0
        ));
    }
}
