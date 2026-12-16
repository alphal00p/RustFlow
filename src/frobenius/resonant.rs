//! Resonant Frobenius orders: the exact rank structure of their systems and
//! the zero tests of their numerical solves.
//!
//! At a resonant order `k` of the exponent `lambda` the recurrence solves
//! `S x = b`, where `S = S(M, count)` has `count` copies of the singular
//! `M = (lambda + k) I - R` on its diagonal and `(l + 1) I` from log `l + 1`
//! into log `l`, with as few logarithms `count` as make it consistent; the
//! unknowns without a pivot of the reduced row echelon form are zero.
//!
//! Every decision of that solve is whether a number is zero: a pivot of the
//! elimination, or a remainder of the right-hand side in a row without a
//! pivot. On values rounded at `p` an analytic zero comes out as a residue
//! of the rounding, about the unit roundoff times the uncancelled terms it
//! was formed from, which can exceed any fixed tolerance: on the zero end of
//! a 62-master system at 90 digits (`|M|` near `10^14`) an analytic zero
//! pivot came out at `10^-77`, above the former tolerance `10^-(bits/4)` =
//! `10^-78`, while true pivots of the same matrix are as small as
//! `10^-15`. The solver divided by the residue and returned a basis with
//! 19 correct digits and no error.
//!
//! - **Exact structure** ([`ResonantStructure`]). When `R` and `lambda` are
//!   rational numbers (a residue at a fixed regulator sample: every sampled
//!   reduction system), `S` is a matrix of rational numbers. Its pivot
//!   columns, an original row for each, and a basis of its left null space
//!   are computed exactly, once per preparation, shift and `count`. The
//!   numerical solve then never divides by an analytic zero: it solves the
//!   exactly nonsingular square system of the pivot rows and columns, and
//!   `b` is consistent when every left null vector `w` annihilates it,
//!   `|w b|` compared with `sum_j |w_j b_j|`.
//! - **Majorants** ([`solve_any`]), for every other residue (parameters,
//!   exponents that are not rational): the elimination carries for every
//!   entry the sum of the magnitudes it was formed from, and compares each
//!   pivot and remainder with its own majorant rather than with a constant.
//!
//! A magnitude is zero at most `2^(-bits/2)` times its tight scale, a value
//! above both `2^(-bits/4)` times its tight scale and `2^(-3*bits/4)` times
//! its forward-error majorant, and undecided in between
//! ([`Bounds::decide_remainder`]): an undecided test returns
//! [`Error::InsufficientPrecision`], never a basis. A retry at more
//! precision moves the zero bound below the rounding and the value bound
//! below any fixed value, so it decides. Endpoint (`strict`) evaluations
//! take the same tests: an exact-zero test on rounded values takes every
//! residue for a value.
use super::*;
use std::sync::Arc;

/// Bits of the majorants: magnitudes, not values.
const MAJORANT_BITS: u32 = 53;

pub(crate) fn low(x: &Float) -> Float {
    Float::with_val(MAJORANT_BITS, x.as_raw())
}

/// The outcome of a zero test.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Decision {
    Zero,
    Value,
    Undecided,
}

/// A square system read entry by entry: a matrix held whole, or the
/// log-coupled system of a resonant order read in place ([`LogCoupled`]).
pub(crate) trait Entries {
    /// The number of rows and columns.
    fn size(&self) -> usize;
    fn entry(&self, row: usize, column: usize) -> &C;
}

impl Entries for [Vec<C>] {
    fn size(&self) -> usize {
        self.len()
    }
    fn entry(&self, row: usize, column: usize) -> &C {
        &self[row][column]
    }
}

impl Entries for Vec<Vec<C>> {
    fn size(&self) -> usize {
        self.len()
    }
    fn entry(&self, row: usize, column: usize) -> &C {
        &self[row][column]
    }
}

/// `S(m, count)`, the system of a resonant order with `count` logarithms,
/// read in place: `count` diagonal copies of the `n`-by-`n` matrix `m =
/// (lambda + k) I - R`, the copy of logarithm `l` coupled to that of
/// logarithm `l + 1` by `(l + 1) I`, every other entry zero. A solve that
/// only reads entries reads them here, without the `(n count)^2` copies of
/// [`Self::dense`].
pub(crate) struct LogCoupled<'a, S> {
    m: &'a [Vec<S>],
    count: usize,
    /// `l + 1` for the coupling of logarithm `l`.
    couplings: Vec<S>,
    zero: S,
}

impl<'a, S: Clone> LogCoupled<'a, S> {
    /// `S(m, count)` with the coupling `coupling(l + 1)` of logarithm `l`
    /// and the zero `zero`.
    pub(crate) fn new(m: &'a [Vec<S>], count: usize, coupling: impl Fn(usize) -> S, zero: S) -> Self {
        Self {
            m,
            count,
            couplings: (1..count).map(coupling).collect(),
            zero,
        }
    }

    pub(crate) fn order(&self) -> usize {
        self.m.len() * self.count
    }

    /// The entry in `row` and `column`.
    pub(crate) fn value(&self, row: usize, column: usize) -> &S {
        let n = self.m.len();
        let (log, i) = (row / n, row % n);
        let (other, j) = (column / n, column % n);
        if log == other {
            &self.m[i][j]
        } else if other == log + 1 && i == j {
            &self.couplings[log]
        } else {
            &self.zero
        }
    }

    /// The system held whole.
    pub(crate) fn dense(&self) -> Vec<Vec<S>> {
        let n = self.m.len();
        let size = self.order();
        let mut system = vec![vec![self.zero.clone(); size]; size];
        for l in 0..self.count {
            for i in 0..n {
                for j in 0..n {
                    system[l * n + i][l * n + j] = self.m[i][j].clone();
                }
                if l + 1 < self.count {
                    system[l * n + i][(l + 1) * n + i] = self.couplings[l].clone();
                }
            }
        }
        system
    }
}

impl Entries for LogCoupled<'_, C> {
    fn size(&self) -> usize {
        self.order()
    }
    fn entry(&self, row: usize, column: usize) -> &C {
        self.value(row, column)
    }
}

/// The relative bounds of the zero tests at `p`: at most `zero` times its
/// tight scale a magnitude is zero, above `value` times its tight scale and
/// `forward` times its forward-error majorant it is a value. `noise` bounds
/// rows that already cancelled to rounding noise during their own RHS
/// assembly, leaving a `2^(bits/8)` undecided band below `forward`.
///
/// Note on multi-order error propagation: per-row `rhs_scales` bound the
/// single-order RHS assembly cancellation (`sum_j |A_j| |c_{k-j}|`) rather
/// than cumulative conditioning loss carried in `c_{k-j}` from earlier
/// orders; cumulative accuracy relies on working guard precision, the
/// `2^(bits/8)` undecided band, and downstream defect/endpoint checks.
pub(crate) struct Bounds {
    bits: u32,
    zero: Float,
    value: Float,
    forward: Float,
    noise: Float,
}

impl Bounds {
    pub(crate) fn new(p: Precision) -> Self {
        let two = p.i(2);
        Self {
            bits: p.bits,
            zero: low(&p.powi(&two, -i64::from(p.bits / 2)).re),
            value: low(&p.powi(&two, -i64::from(p.bits / 4)).re),
            forward: low(&p.powi(&two, -i64::from(3 * p.bits / 4)).re),
            noise: low(&p.powi(&two, -i64::from(7 * p.bits / 8)).re),
        }
    }

    /// The tight per-row right-hand-side scale of a row whose value has
    /// magnitude `norm` and whose assembly terms sum in magnitude to `scale`.
    /// When the row already cancelled to rounding noise of its own assembly
    /// (`norm <= 2^(-7*bits/8) * scale`), its own assembly scale `scale` is
    /// the tight zero scale; between `2^(-7*bits/8) * scale` and
    /// `2^(-3*bits/4) * scale` a single-row test stays `Undecided`; otherwise
    /// `norm` is kept so that cancellation upstream cannot mask a later
    /// inconsistency.
    pub(crate) fn row_tight(&self, norm: &Float, scale: &Float) -> Float {
        if *norm <= scale.clone() * &self.noise {
            scale.clone()
        } else {
            norm.clone()
        }
    }

    /// Whether `magnitude` clears the forward-error safety floor
    /// `2^(-3*bits/4) * upper_scale` (`2^(bits/4)` above unit roundoff).
    pub(crate) fn clears_forward(&self, magnitude: &Float, upper_scale: &Float) -> bool {
        *magnitude > upper_scale.clone() * &self.forward
    }

    /// Whether `magnitude` is certified zero against its tight scale.
    pub(crate) fn is_zero(&self, magnitude: &Float, tight_scale: &Float) -> bool {
        magnitude.is_zero() || *magnitude <= tight_scale.clone() * &self.zero
    }

    /// `magnitude` against a tight lower scale `tight_scale` (for the zero
    /// test) and a conservative upper forward-error scale `upper_scale` (for
    /// the value test). Decides `Zero` only when `magnitude` is at most
    /// `2^(-bits/2)` times `tight_scale`, and `Value` only when it exceeds
    /// both `2^(-bits/4)` times `tight_scale` and `2^(-3*bits/4)` times
    /// `upper_scale` (still `2^(bits/4)` above the `upper_scale * 2^-bits`
    /// rounding floor); everything in between is `Undecided` and asks for
    /// more precision.
    pub(crate) fn decide_remainder(
        &self,
        magnitude: &Float,
        tight_scale: &Float,
        upper_scale: &Float,
    ) -> Decision {
        if self.is_zero(magnitude, tight_scale) {
            Decision::Zero
        } else if *magnitude > tight_scale.clone() * &self.value
            && self.clears_forward(magnitude, upper_scale)
        {
            Decision::Value
        } else {
            Decision::Undecided
        }
    }

    /// The error of an undecided test: more precision decides it.
    pub(crate) fn undecided(&self, what: &str) -> Error {
        Error::InsufficientPrecision {
            minimum_bits: self.bits.saturating_add((self.bits / 2).max(64)),
            context: format!(
                "a resonant Frobenius {what} is neither a rounding residue nor a value at {} bits",
                self.bits
            ),
        }
    }
}

/// The reduced system of a Gauss-Jordan elimination with majorants.
struct Reduced {
    /// The pivot columns, by pivot row.
    pivots: Vec<usize>,
    /// The right-hand side, reduced.
    b: Vec<C>,
    /// Tight per-row backward scales of the reduced right-hand side.
    mb_tight: Vec<Float>,
    /// The worst decision on the remainders of the rows without a pivot.
    remainder: Decision,
    /// Whether a column was left without a pivot only because a candidate
    /// was undecided.
    undecided_column: bool,
}

/// The initial majorants of an elimination, and whether its matrix is
/// exactly full column rank (`nonsingular`).
///
/// Every entry carries two nonnegative scales `tight <= forward`:
/// - `m_tight` / `mb_tight` track the tight per-row backward magnitude
///   (initial `|a_ij| (+ |shift|)` and `|b_i|`, or `rhs_scales[i]` when a row
///   already cancelled to rounding noise of its own assembly, updated by
///   dividing by `|v|` and adding `|f|` times the pivot row). A number is
///   decided `Zero` only against this tight scale, so neither a large
///   neighbour row (`||b||_inf`), nor uncancelled upstream terms, nor
///   forward-error amplification can ever swallow a genuine nonzero entry as
///   zero.
/// - `m_forward` / `mb_forward` track first-order forward error (including
///   pivot-error propagation and multiplier error `m_f |y| + |f| m_y`, plus
///   RHS assembly scales or `||b||_inf`). A number is decided `Value` only
///   when it clears both `2^(-bits/4) * tight` and `2^(-3*bits/4) * forward`,
///   so amplified rounding noise is never accepted as a pivot or
///   inconsistency.
///
/// Anything in between is `Undecided` and triggers a precision retry.
#[derive(Clone)]
pub(crate) struct Start {
    m_tight: Vec<Vec<Float>>,
    m_forward: Vec<Vec<Float>>,
    mb_tight: Vec<Float>,
    mb_forward: Vec<Float>,
    nonsingular: bool,
}

/// Initial majorants of `a x = b` with `a` entries of `S(M, count)`, `M =
/// shift I - R`: each entry's magnitude, plus `|shift|` where
/// `diagonal(i, j)` (an entry `shift - R_ii`, which cancels to a residue of
/// the rounding at a resonance and is not its own scale). For the
/// right-hand side, `mb_forward[i]` starts at `max(|b_i|, rhs_scales[i])`
/// when per-row assembly majorants are supplied (with `mb_tight[i]` kept at
/// `|b_i|` unless the row already cancelled to rounding noise of its own
/// assembly), or at `||b||_inf` (with `mb_tight[i] = |b_i|`) when `solve_any`
/// is called directly.
fn majorants(
    p: Precision,
    a: &[Vec<C>],
    b: &[C],
    shift: &Float,
    rhs_scales: Option<&[Float]>,
    diagonal: impl Fn(usize, usize) -> bool,
    nonsingular: bool,
) -> Start {
    let m_tight = matrix_majorants(p, a, shift, diagonal);
    let m_forward = m_tight.clone();
    let (mb_tight, mb_forward) = rhs_majorants(p, b, rhs_scales);
    Start {
        m_tight,
        m_forward,
        mb_tight,
        mb_forward,
        nonsingular,
    }
}

/// The matrix part of [`majorants`]: `m_tight`, which `m_forward` starts
/// equal to.
fn matrix_majorants(
    p: Precision,
    a: &[Vec<C>],
    shift: &Float,
    diagonal: impl Fn(usize, usize) -> bool,
) -> Vec<Vec<Float>> {
    let shift = low(shift);
    a.iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, v)| {
                    let magnitude = low(&p.norm(v));
                    if diagonal(i, j) {
                        magnitude + &shift
                    } else {
                        magnitude
                    }
                })
                .collect()
        })
        .collect()
}

/// The right-hand-side part of [`majorants`]: `(mb_tight, mb_forward)`.
fn rhs_majorants(p: Precision, b: &[C], rhs_scales: Option<&[Float]>) -> (Vec<Float>, Vec<Float>) {
    let per_row: Vec<Float> = b.iter().map(|v| low(&p.norm(v))).collect();
    let b_inf = per_row
        .iter()
        .fold(low(&p.real(0)), |m, v| if *v > m { v.clone() } else { m });
    let bounds = Bounds::new(p);
    match rhs_scales {
        Some(scales) if scales.len() == b.len() => {
            let forward: Vec<Float> = per_row
                .iter()
                .zip(scales)
                .map(|(norm, s)| if *s > *norm { s.clone() } else { norm.clone() })
                .collect();
            let tight: Vec<Float> = per_row
                .iter()
                .zip(&forward)
                .map(|(norm, f)| bounds.row_tight(norm, f))
                .collect();
            (tight, forward)
        }
        _ => (per_row, vec![b_inf; b.len()]),
    }
}

/// The pivot of column `col` among `row..`: the largest magnitude decided to
/// be a value, and whether a candidate was undecided. In an exactly
/// full-column-rank matrix (`nonsingular`), ties prefer the earlier row (the
/// exact pivot rows are placed first) and without a `Value` candidate the
/// largest `Undecided` magnitude that still clears the forward-error floor
/// `2^(-3*bits/4) * forward` is taken (never a candidate that could be pure
/// amplified rounding noise); otherwise ties prefer the last maximal entry.
pub(super) fn choose(
    bounds: &Bounds,
    norms: &[Float],
    tight: &[&Float],
    forward: &[&Float],
    nonsingular: bool,
) -> (Option<usize>, bool) {
    let (mut best, mut fallback, mut undecided_noise) = (None::<usize>, None::<usize>, false);
    for (i, ((norm, t), f)) in norms.iter().zip(tight).zip(forward).enumerate() {
        let slot = match bounds.decide_remainder(norm, t, f) {
            Decision::Zero => continue,
            Decision::Undecided => {
                if nonsingular && !bounds.clears_forward(norm, f) {
                    undecided_noise = true;
                    continue;
                }
                &mut fallback
            }
            Decision::Value => &mut best,
        };
        let better = match *slot {
            None => true,
            Some(b) if nonsingular => *norm > norms[b],
            Some(b) => *norm >= norms[b],
        };
        if better {
            *slot = Some(i);
        }
    }
    match (best, fallback) {
        (Some(best), _) => (Some(best), fallback.is_some() || undecided_noise),
        (None, Some(fallback)) if nonsingular => (Some(fallback), false),
        (None, fallback) => (None, fallback.is_some() || undecided_noise),
    }
}

pub(crate) fn worst(a: Decision, b: Decision) -> Decision {
    match (a, b) {
        (Decision::Value, _) | (_, Decision::Value) => Decision::Value,
        (Decision::Undecided, _) | (_, Decision::Undecided) => Decision::Undecided,
        _ => Decision::Zero,
    }
}

/// Gauss-Jordan elimination of `a x = b` (`rows >= cols`) with forward-error
/// majorants: each column's pivot is the largest remaining entry decided a
/// value against its majorant; a column whose remaining entries are all zero
/// has none.
fn reduce_allocating(
    p: Precision,
    mut a: Vec<Vec<C>>,
    mut b: Vec<C>,
    start: Start,
    context: &RunContext,
) -> Result<Reduced> {
    let rows = b.len();
    let cols = a.first().map_or(0, Vec::len);
    let bounds = Bounds::new(p);
    let Start {
        mut m_tight,
        mut m_forward,
        mut mb_tight,
        mut mb_forward,
        nonsingular,
    } = start;
    let mut row = 0;
    let mut pivots = Vec::new();
    let mut undecided_column = false;
    for col in 0..cols {
        if row == rows {
            break;
        }
        context.cancellation.check()?;
        let norms = a[row..].iter().map(|r| p.norm(&r[col])).collect::<Vec<_>>();
        let tight = m_tight[row..].iter().map(|r| &r[col]).collect::<Vec<_>>();
        let forward = m_forward[row..].iter().map(|r| &r[col]).collect::<Vec<_>>();
        let (best, undecided) = choose(&bounds, &norms, &tight, &forward, nonsingular);
        let Some(offset) = best else {
            undecided_column |= undecided;
            continue;
        };
        let pivot = row + offset;
        a.swap(row, pivot);
        b.swap(row, pivot);
        m_tight.swap(row, pivot);
        m_forward.swap(row, pivot);
        mb_tight.swap(row, pivot);
        mb_forward.swap(row, pivot);
        let v = a[row][col].clone();
        let size = low(&p.norm(&v));
        let pivot_mf_v = m_forward[row][col].clone();
        let mut pivot_abs = Vec::with_capacity(cols - col);
        for j in col..cols {
            a[row][j] = p.div(&a[row][j], &v);
            let abs_q = low(&p.norm(&a[row][j]));
            m_tight[row][j] = m_tight[row][j].clone() / &size;
            m_forward[row][j] =
                (m_forward[row][j].clone() + &(pivot_mf_v.clone() * &abs_q)) / &size;
            pivot_abs.push(abs_q);
        }
        b[row] = p.div(&b[row], &v);
        let pivot_abs_b = low(&p.norm(&b[row]));
        mb_tight[row] = mb_tight[row].clone() / &size;
        mb_forward[row] = (mb_forward[row].clone() + &(pivot_mf_v * &pivot_abs_b)) / &size;
        for i in 0..rows {
            if i != row && a[i][col] != p.zero() {
                let f = a[i][col].clone();
                let norm_f = p.norm(&f);
                if bounds.is_zero(&norm_f, &m_tight[i][col]) {
                    a[i][col] = p.zero();
                    continue;
                }
                let abs_f = low(&norm_f);
                let mf_f = m_forward[i][col].clone();
                for j in col..cols {
                    a[i][j] = p.sub(&a[i][j], &p.mul(&f, &a[row][j]));
                    m_tight[i][j] = m_tight[i][j].clone() + &(abs_f.clone() * &m_tight[row][j]);
                    let df_y = mf_f.clone() * &pivot_abs[j - col];
                    let f_dy = abs_f.clone() * &m_forward[row][j];
                    m_forward[i][j] = m_forward[i][j].clone() + &df_y + &f_dy;
                }
                b[i] = p.sub(&b[i], &p.mul(&f, &b[row]));
                mb_tight[i] = mb_tight[i].clone() + &(abs_f.clone() * &mb_tight[row]);
                let df_b = mf_f * &pivot_abs_b;
                mb_forward[i] = mb_forward[i].clone() + &df_b + &(abs_f * &mb_forward[row]);
            }
        }
        pivots.push(col);
        row += 1;
    }
    let remainder = if nonsingular {
        Decision::Zero
    } else {
        (row..rows).fold(Decision::Zero, |w, i| {
            worst(
                w,
                bounds.decide_remainder(&p.norm(&b[i]), &mb_tight[i], &mb_forward[i]),
            )
        })
    };
    Ok(Reduced {
        pivots,
        b,
        mb_tight,
        remainder,
        undecided_column,
    })
}

/// [`reduce_allocating`] with every quotient and update in reusable
/// registers ([`crate::numeric::kernel`] replicas of the same operations,
/// in the same order), so only norms, majorants and multipliers are
/// allocated. `None` when an entry is not a finite value of exactly the
/// working precision.
#[cfg(feature = "native")]
fn reduce_registers(
    p: Precision,
    entries: &[Vec<C>],
    rhs: &[C],
    start: Start,
    context: &RunContext,
) -> Option<Result<Reduced>> {
    use crate::numeric::kernel::{Kernel, Raw};
    let load = |value: &C| {
        let mut register = Raw::zero(p);
        register.load(value).then_some(register)
    };
    let mut a = entries
        .iter()
        .map(|row| row.iter().map(load).collect::<Option<Vec<_>>>())
        .collect::<Option<Vec<_>>>()?;
    let mut b = rhs.iter().map(load).collect::<Option<Vec<_>>>()?;
    let rows = b.len();
    let cols = a.first().map_or(0, Vec::len);
    if a.len() != rows || a.iter().any(|row| row.len() != cols) {
        return None;
    }
    let bounds = Bounds::new(p);
    let Start {
        mut m_tight,
        mut m_forward,
        mut mb_tight,
        mut mb_forward,
        nonsingular,
    } = start;
    let mut kernel = Kernel::new(p);
    let mut quotient = Raw::zero(p);
    let mut row = 0;
    let mut pivots = Vec::new();
    let mut undecided_column = false;
    for col in 0..cols {
        if row == rows {
            break;
        }
        if let Err(error) = context.cancellation.check() {
            return Some(Err(error));
        }
        let norms = a[row..]
            .iter()
            .map(|r: &Vec<Raw>| p.norm(&r[col].to_complex()))
            .collect::<Vec<_>>();
        let tight = m_tight[row..].iter().map(|r| &r[col]).collect::<Vec<_>>();
        let forward = m_forward[row..].iter().map(|r| &r[col]).collect::<Vec<_>>();
        let (best, undecided) = choose(&bounds, &norms, &tight, &forward, nonsingular);
        let Some(offset) = best else {
            undecided_column |= undecided;
            continue;
        };
        let pivot = row + offset;
        a.swap(row, pivot);
        b.swap(row, pivot);
        m_tight.swap(row, pivot);
        m_forward.swap(row, pivot);
        mb_tight.swap(row, pivot);
        mb_forward.swap(row, pivot);
        // Each entry of the pivot row is divided by the pivot's value before
        // the division: the pivot itself last.
        let v = a[row][col].to_complex();
        let size = low(&p.norm(&v));
        let pivot_mf_v = m_forward[row][col].clone();
        let mut pivot_abs = Vec::with_capacity(cols - col);
        for j in col..cols {
            kernel.div(&mut quotient, &a[row][j], &v);
            std::mem::swap(&mut a[row][j], &mut quotient);
            let abs_q = low(&p.norm(&a[row][j].to_complex()));
            m_tight[row][j] = m_tight[row][j].clone() / &size;
            m_forward[row][j] =
                (m_forward[row][j].clone() + &(pivot_mf_v.clone() * &abs_q)) / &size;
            pivot_abs.push(abs_q);
        }
        kernel.div(&mut quotient, &b[row], &v);
        std::mem::swap(&mut b[row], &mut quotient);
        let pivot_abs_b = low(&p.norm(&b[row].to_complex()));
        mb_tight[row] = mb_tight[row].clone() / &size;
        mb_forward[row] = (mb_forward[row].clone() + &(pivot_mf_v * &pivot_abs_b)) / &size;
        let pivot_row = std::mem::take(&mut a[row]);
        let pivot_mt = std::mem::take(&mut m_tight[row]);
        let pivot_mf = std::mem::take(&mut m_forward[row]);
        let pivot_mb_tight = mb_tight[row].clone();
        let pivot_mb_forward = mb_forward[row].clone();
        let (pivot_b, b_rest) = {
            let (head, tail) = b.split_at_mut(row);
            let (pivot_b, tail) = tail.split_first_mut().expect("pivot row");
            (pivot_b as &Raw, (head, tail))
        };
        for (i, ((current, tight_row), fwd_row)) in a
            .iter_mut()
            .zip(m_tight.iter_mut())
            .zip(m_forward.iter_mut())
            .enumerate()
        {
            if i == row || current[col].is_zero() {
                continue;
            }
            let f = current[col].to_complex();
            let norm_f = p.norm(&f);
            if bounds.is_zero(&norm_f, &tight_row[col]) {
                current[col] = Raw::zero(p);
                continue;
            }
            let abs_f = low(&norm_f);
            let mf_f = fwd_row[col].clone();
            for (entry, upper) in current[col..].iter_mut().zip(&pivot_row[col..]) {
                kernel.mul_sub(entry, &f, upper);
            }
            for (entry, upper) in tight_row[col..].iter_mut().zip(&pivot_mt[col..]) {
                *entry = entry.clone() + &(abs_f.clone() * upper);
            }
            for ((entry, upper), abs_y) in fwd_row[col..]
                .iter_mut()
                .zip(&pivot_mf[col..])
                .zip(&pivot_abs)
            {
                let df_y = mf_f.clone() * abs_y;
                let f_dy = abs_f.clone() * upper;
                *entry = entry.clone() + &df_y + &f_dy;
            }
            let target = if i < row {
                &mut b_rest.0[i]
            } else {
                &mut b_rest.1[i - row - 1]
            };
            kernel.mul_sub(target, &f, pivot_b);
            mb_tight[i] = mb_tight[i].clone() + &(abs_f.clone() * &pivot_mb_tight);
            let df_b = mf_f * &pivot_abs_b;
            mb_forward[i] = mb_forward[i].clone() + &df_b + &(abs_f * &pivot_mb_forward);
        }
        a[row] = pivot_row;
        m_tight[row] = pivot_mt;
        m_forward[row] = pivot_mf;
        pivots.push(col);
        row += 1;
    }
    let remainder = if nonsingular {
        Decision::Zero
    } else {
        (row..rows).fold(Decision::Zero, |w, i| {
            worst(
                w,
                bounds.decide_remainder(&p.norm(&b[i].to_complex()), &mb_tight[i], &mb_forward[i]),
            )
        })
    };
    Some(Ok(Reduced {
        pivots,
        b: b.into_iter().map(Raw::into_complex).collect(),
        mb_tight,
        remainder,
        undecided_column,
    }))
}

fn reduce(
    p: Precision,
    a: Vec<Vec<C>>,
    b: Vec<C>,
    start: Start,
    context: &RunContext,
) -> Result<Reduced> {
    #[cfg(feature = "native")]
    let start = match reduce_registers(p, &a, &b, start.clone(), context) {
        Some(reduced) => return reduced,
        None => start,
    };
    reduce_allocating(p, a, b, start, context)
}

/// One pivot of an [`Elimination`], as it acts on a right-hand side: the row
/// it is swapped into, its value and majorants, and each row it eliminates
/// with that row's multiplier and the multiplier's majorants, in order.
#[cfg(feature = "native")]
struct Step {
    row: usize,
    pivot: usize,
    value: C,
    size: Float,
    forward: Float,
    updates: Vec<Update>,
}

#[cfg(feature = "native")]
struct Update {
    row: usize,
    factor: C,
    tight: Float,
    forward: Float,
}

/// The elimination [`reduce_registers`] performs on an exactly
/// full-column-rank matrix, recorded without its right-hand side.
///
/// Every decision of that elimination (each pivot, each multiplier, each
/// multiplier dropped as a zero) reads only the matrix and its majorants,
/// never the right-hand side, so one elimination serves every right-hand
/// side of the same matrix: [`Self::apply`] repeats on `b` and its
/// majorants exactly the operations, in the same order, that
/// [`reduce_registers`] performs on them, at a cost linear in the
/// multipliers rather than cubic.
///
/// The elimination itself skips the structural zeros of the matrix: an
/// entry whose value and both majorants are zero. An update by such a
/// pivot-row entry leaves every nonzero real or imaginary part it reaches
/// unchanged (`x - f 0` is `x`) and every majorant (`m + |f| 0` is `m`):
/// skipping it changes at most the sign of a zero part. Each row keeps the
/// set of its columns that may be nonzero (a superset: a row updated by a
/// pivot row takes that row's set), and only those entries are visited.
///
/// So every pivot, every multiplier dropped as a zero, every majorant and
/// every nonzero real or imaginary part of the result is identical, bit for
/// bit, to `reduce_registers` on the same matrix and right-hand side; a zero
/// part is zero in both, its sign possibly not the same (the dense
/// elimination flips signs of zeros it subtracts zeros from, and such a
/// zero can later sit in the imaginary part of a real multiplier). No
/// decision reads the sign of a zero: every zero test compares magnitudes.
#[cfg(feature = "native")]
pub(crate) struct Elimination {
    rows: usize,
    pivots: Vec<usize>,
    undecided_column: bool,
    steps: Vec<Step>,
    updates: usize,
}

/// A majorant of an [`Elimination`]: a nonnegative magnitude of
/// [`MAJORANT_BITS`] bits, held as [`reduce_registers`] holds it (`Float`)
/// or in binary64 (`f64`). Each operation rounds as `Float`'s operators
/// round two such values: to nearest at 53 bits (their shortcuts for a zero
/// or unit operand return the exact result, and a sum of nonnegative terms
/// keeps all 53 bits). Binary64 rounds alike, bit for bit, while every value
/// is zero or a finite binary64 number of at least [`SMALLEST_DOUBLE`]; an
/// operation that leaves that range clears `exact`, and the elimination is
/// then taken in `Float`.
#[cfg(feature = "native")]
trait Majorant: Clone {
    /// `x`, or `None` if this representation does not hold it exactly.
    fn exact(x: Float) -> Option<Self>;
    /// The value as a `Float` of [`MAJORANT_BITS`] bits.
    fn as_float(&self) -> std::borrow::Cow<'_, Float>;
    fn vanishes(&self) -> bool;
    fn times(self, other: &Self, exact: &mut bool) -> Self;
    fn plus(self, other: &Self, exact: &mut bool) -> Self;
    fn over(self, other: &Self, exact: &mut bool) -> Self;
}

#[cfg(feature = "native")]
impl Majorant for Float {
    fn exact(x: Float) -> Option<Self> {
        Some(x)
    }
    fn as_float(&self) -> std::borrow::Cow<'_, Float> {
        std::borrow::Cow::Borrowed(self)
    }
    fn vanishes(&self) -> bool {
        self.as_raw().is_zero()
    }
    fn times(self, other: &Self, _: &mut bool) -> Self {
        self * other
    }
    fn plus(self, other: &Self, _: &mut bool) -> Self {
        self + other
    }
    fn over(self, other: &Self, _: &mut bool) -> Self {
        self / other
    }
}

/// The least nonzero binary64 majorant held as exact ([`Majorant`]),
/// `2^-1000`. Binary64 rounds as a 53-bit `Float` only where the exact
/// result lies in its normal range: below `2^-1022` it rounds to the
/// coarser subnormal grid, and an exact result just below `2^-1022` can
/// round up to the normal `2^-1022` where `Float` (whose exponent range is
/// far wider) keeps 53 bits of it. A binary64 result of at least `2^-1000`
/// was rounded from an exact value of more than `2^-1001`, far inside the
/// normal range, so it is the value `Float` would have rounded to;
/// `is_normal` alone admits a result rounded up across `2^-1022`.
#[cfg(feature = "native")]
const SMALLEST_DOUBLE: f64 = f64::from_bits(((1023 - 1000) as u64) << 52);

/// Whether the binary64 result `x` of an operation on majorants is the
/// value a 53-bit `Float` holds: finite and at least [`SMALLEST_DOUBLE`].
#[cfg(feature = "native")]
fn in_double_range(x: f64) -> bool {
    x.is_finite() && x >= SMALLEST_DOUBLE
}

/// `x` in binary64 where that is exact and binary64 rounds as a 53-bit
/// `Float` ([`Majorant`]): a nonnegative value of [`MAJORANT_BITS`] bits,
/// zero or finite and at least [`SMALLEST_DOUBLE`].
#[cfg(feature = "native")]
fn double(x: &Float) -> Option<f64> {
    let raw = x.as_raw();
    if raw.prec() != MAJORANT_BITS || raw.is_sign_negative() {
        return None;
    }
    if raw.is_zero() {
        return Some(0.0);
    }
    // A finite nonzero value is in [2^(exponent - 1), 2^exponent): at least
    // `SMALLEST_DOUBLE` = 2^-1000 from exponent -999 on, and finite in
    // binary64 up to exponent 1024.
    let exponent = raw.get_exp()?;
    (-999..=1024).contains(&exponent).then(|| raw.to_f64())
}

#[cfg(feature = "native")]
impl Majorant for f64 {
    fn exact(x: Float) -> Option<Self> {
        double(&x)
    }
    fn as_float(&self) -> std::borrow::Cow<'_, Float> {
        std::borrow::Cow::Owned(Float::with_val(MAJORANT_BITS, *self))
    }
    fn vanishes(&self) -> bool {
        *self == 0.0
    }
    fn times(self, other: &Self, exact: &mut bool) -> Self {
        let product = self * other;
        *exact &= in_double_range(product) || (product == 0.0 && (self == 0.0 || *other == 0.0));
        product
    }
    fn plus(self, other: &Self, exact: &mut bool) -> Self {
        let sum = self + other;
        *exact &= in_double_range(sum) || (sum == 0.0 && self == 0.0 && *other == 0.0);
        sum
    }
    fn over(self, other: &Self, exact: &mut bool) -> Self {
        let quotient = self / other;
        *exact &= in_double_range(quotient) || (quotient == 0.0 && self == 0.0 && *other != 0.0);
        quotient
    }
}

#[cfg(feature = "native")]
impl Elimination {
    /// [`reduce_registers`] on `entries` and the matrix majorants of
    /// [`matrix_majorants`] (`m_forward` starts equal to `m_tight`), of a
    /// matrix that is exactly full column rank, without a right-hand side.
    /// `None` when an entry is not a finite value of exactly the working
    /// precision, as for `reduce_registers`.
    ///
    /// The majorants are carried in binary64 where that rounds as `Float`
    /// does ([`Majorant`]), and in `Float` otherwise: the same values either
    /// way, at a fraction of the cost of allocating every intermediate.
    fn new(
        p: Precision,
        entries: &[Vec<C>],
        m_tight: Vec<Vec<Float>>,
        context: &RunContext,
    ) -> Option<Result<Self>> {
        let doubles = m_tight
            .iter()
            .map(|row| row.iter().map(double).collect::<Option<Vec<_>>>())
            .collect::<Option<Vec<_>>>();
        if let Some(doubles) = doubles {
            match Self::eliminate(p, entries, doubles, context)? {
                Ok(Some(elimination)) => return Some(Ok(elimination)),
                Ok(None) => {}
                Err(error) => return Some(Err(error)),
            }
        }
        Some(
            Self::eliminate(p, entries, m_tight, context)?
                .map(|elimination| elimination.expect("Float majorants hold every value")),
        )
    }

    /// [`Self::new`] with majorants of type `M`; `Ok(None)` when an
    /// operation on them leaves the range where `M` rounds as `Float` does.
    fn eliminate<M: Majorant>(
        p: Precision,
        entries: &[Vec<C>],
        mut m_tight: Vec<Vec<M>>,
        context: &RunContext,
    ) -> Option<Result<Option<Self>>> {
        use crate::numeric::kernel::{Kernel, Raw};
        let load = |value: &C| {
            let mut register = Raw::zero(p);
            register.load(value).then_some(register)
        };
        let mut a = entries
            .iter()
            .map(|row| row.iter().map(load).collect::<Option<Vec<_>>>())
            .collect::<Option<Vec<_>>>()?;
        let rows = a.len();
        let cols = a.first().map_or(0, Vec::len);
        if a.iter().any(|row| row.len() != cols) || m_tight.len() != rows {
            return None;
        }
        let mut m_forward = m_tight.clone();
        // The columns of each row that may be nonzero, as bit sets.
        let words = cols.div_ceil(64);
        let mut support = (0..rows)
            .map(|i| {
                let mut set = vec![0_u64; words];
                for j in 0..cols {
                    if !a[i][j].is_zero() || !m_tight[i][j].vanishes() {
                        set[j / 64] |= 1_u64 << (j % 64);
                    }
                }
                set
            })
            .collect::<Vec<_>>();
        let has = |set: &[u64], j: usize| set[j / 64] & (1_u64 << (j % 64)) != 0;
        let bounds = Bounds::new(p);
        let mut kernel = Kernel::new(p);
        let mut quotient = Raw::zero(p);
        let mut exact = true;
        let mut row = 0;
        let mut pivots = Vec::new();
        let mut undecided_column = false;
        let mut steps = Vec::new();
        let mut updates = 0;
        for col in 0..cols {
            if !exact {
                return Some(Ok(None));
            }
            if row == rows {
                break;
            }
            if let Err(error) = context.cancellation.check() {
                return Some(Err(error));
            }
            // The candidates without `col` in their set are zeros: `choose`
            // passes over them.
            let candidates = (row..rows)
                .filter(|&r| has(&support[r], col))
                .collect::<Vec<_>>();
            let norms = candidates
                .iter()
                .map(|&r| p.norm(&a[r][col].to_complex()))
                .collect::<Vec<_>>();
            let tight = candidates
                .iter()
                .map(|&r| m_tight[r][col].as_float())
                .collect::<Vec<_>>();
            let forward = candidates
                .iter()
                .map(|&r| m_forward[r][col].as_float())
                .collect::<Vec<_>>();
            let (best, undecided) = choose(
                &bounds,
                &norms,
                &tight.iter().map(AsRef::as_ref).collect::<Vec<_>>(),
                &forward.iter().map(AsRef::as_ref).collect::<Vec<_>>(),
                true,
            );
            drop((tight, forward));
            let Some(offset) = best else {
                undecided_column |= undecided;
                continue;
            };
            let pivot = candidates[offset];
            a.swap(row, pivot);
            m_tight.swap(row, pivot);
            m_forward.swap(row, pivot);
            support.swap(row, pivot);
            let v = a[row][col].to_complex();
            let size_float = low(&p.norm(&v));
            let Some(size) = M::exact(size_float.clone()) else {
                return Some(Ok(None));
            };
            let pivot_mf_v = m_forward[row][col].clone();
            // The pivot row's columns from `col` on that may be nonzero.
            let columns = (col..cols)
                .filter(|&j| has(&support[row], j))
                .collect::<Vec<_>>();
            let mut pivot_abs = Vec::with_capacity(columns.len());
            for &j in &columns {
                kernel.div(&mut quotient, &a[row][j], &v);
                std::mem::swap(&mut a[row][j], &mut quotient);
                let Some(abs_q) = M::exact(low(&p.norm(&a[row][j].to_complex()))) else {
                    return Some(Ok(None));
                };
                m_tight[row][j] = m_tight[row][j].clone().over(&size, &mut exact);
                m_forward[row][j] = m_forward[row][j]
                    .clone()
                    .plus(&pivot_mf_v.clone().times(&abs_q, &mut exact), &mut exact)
                    .over(&size, &mut exact);
                pivot_abs.push(abs_q);
            }
            let pivot_row = std::mem::take(&mut a[row]);
            let pivot_mt = std::mem::take(&mut m_tight[row]);
            let pivot_mf = std::mem::take(&mut m_forward[row]);
            let pivot_support = std::mem::take(&mut support[row]);
            let mut step = Step {
                row,
                pivot,
                value: v,
                size: size_float,
                forward: pivot_mf_v.as_float().into_owned(),
                updates: Vec::new(),
            };
            for i in 0..rows {
                if i == row || !has(&support[i], col) || a[i][col].is_zero() {
                    continue;
                }
                let current = &mut a[i];
                let f = current[col].to_complex();
                let norm_f = p.norm(&f);
                if bounds.is_zero(&norm_f, &m_tight[i][col].as_float()) {
                    current[col] = Raw::zero(p);
                    continue;
                }
                let abs_f_float = low(&norm_f);
                let Some(abs_f) = M::exact(abs_f_float.clone()) else {
                    return Some(Ok(None));
                };
                let mf_f = m_forward[i][col].clone();
                let (tight_row, fwd_row) = (&mut m_tight[i], &mut m_forward[i]);
                for (&j, abs_y) in columns.iter().zip(&pivot_abs) {
                    kernel.mul_sub(&mut current[j], &f, &pivot_row[j]);
                    tight_row[j] = tight_row[j]
                        .clone()
                        .plus(&abs_f.clone().times(&pivot_mt[j], &mut exact), &mut exact);
                    let df_y = mf_f.clone().times(abs_y, &mut exact);
                    let f_dy = abs_f.clone().times(&pivot_mf[j], &mut exact);
                    fwd_row[j] = fwd_row[j]
                        .clone()
                        .plus(&df_y, &mut exact)
                        .plus(&f_dy, &mut exact);
                }
                // The updated row may be nonzero wherever the pivot row may.
                let set = &mut support[i];
                for (w, word) in pivot_support.iter().enumerate().skip(col / 64) {
                    set[w] |= if w == col / 64 {
                        word & (u64::MAX << (col % 64))
                    } else {
                        *word
                    };
                }
                step.updates.push(Update {
                    row: i,
                    factor: f,
                    tight: abs_f_float,
                    forward: mf_f.as_float().into_owned(),
                });
            }
            updates += step.updates.len();
            a[row] = pivot_row;
            m_tight[row] = pivot_mt;
            m_forward[row] = pivot_mf;
            support[row] = pivot_support;
            steps.push(step);
            pivots.push(col);
            row += 1;
        }
        if !exact {
            return Some(Ok(None));
        }
        Some(Ok(Some(Self {
            rows,
            pivots,
            undecided_column,
            steps,
            updates,
        })))
    }

    /// [`reduce_registers`] of the recorded matrix with the right-hand side
    /// `rhs` and its majorants ([`rhs_majorants`]): the same operations on
    /// them, in the same order, as that elimination. `None` when an entry of
    /// `rhs` is not a finite value of exactly the working precision.
    fn apply(
        &self,
        p: Precision,
        rhs: &[C],
        mut mb_tight: Vec<Float>,
        mut mb_forward: Vec<Float>,
        context: &RunContext,
    ) -> Option<Result<Reduced>> {
        use crate::numeric::kernel::{Kernel, Raw};
        if rhs.len() != self.rows || mb_tight.len() != self.rows || mb_forward.len() != self.rows {
            return None;
        }
        let mut b = rhs
            .iter()
            .map(|value| {
                let mut register = Raw::zero(p);
                register.load(value).then_some(register)
            })
            .collect::<Option<Vec<_>>>()?;
        let mut kernel = Kernel::new(p);
        let mut quotient = Raw::zero(p);
        for step in &self.steps {
            if let Err(error) = context.cancellation.check() {
                return Some(Err(error));
            }
            let row = step.row;
            b.swap(row, step.pivot);
            mb_tight.swap(row, step.pivot);
            mb_forward.swap(row, step.pivot);
            kernel.div(&mut quotient, &b[row], &step.value);
            std::mem::swap(&mut b[row], &mut quotient);
            let pivot_abs_b = low(&p.norm(&b[row].to_complex()));
            mb_tight[row] = mb_tight[row].clone() / &step.size;
            mb_forward[row] =
                (mb_forward[row].clone() + &(step.forward.clone() * &pivot_abs_b)) / &step.size;
            let pivot_mb_tight = mb_tight[row].clone();
            let pivot_mb_forward = mb_forward[row].clone();
            let (head, tail) = b.split_at_mut(row);
            let (pivot_b, tail) = tail.split_first_mut().expect("pivot row");
            let pivot_b = &*pivot_b;
            for update in &step.updates {
                let i = update.row;
                let target = if i < row {
                    &mut head[i]
                } else {
                    &mut tail[i - row - 1]
                };
                kernel.mul_sub(target, &update.factor, pivot_b);
                mb_tight[i] = mb_tight[i].clone() + &(update.tight.clone() * &pivot_mb_tight);
                let df_b = update.forward.clone() * &pivot_abs_b;
                mb_forward[i] =
                    mb_forward[i].clone() + &df_b + &(update.tight.clone() * &pivot_mb_forward);
            }
        }
        Some(Ok(Reduced {
            pivots: self.pivots.clone(),
            b: b.into_iter().map(Raw::into_complex).collect(),
            mb_tight,
            remainder: Decision::Zero,
            undecided_column: self.undecided_column,
        }))
    }

    /// An estimate of the bytes this elimination holds.
    fn bytes(&self, p: Precision) -> u128 {
        let value = crate::series_limits::complex_bytes(p);
        let majorant = 64;
        (self.steps.len() as u128) * (value + 2 * majorant + 64)
            + (self.updates as u128) * (value + 2 * majorant + 8)
    }
}

/// The solution of a reduction with the unknowns without a pivot zero:
/// `Error::Numerical` for an inconsistent right-hand side, so that the
/// caller adds a logarithm, and `InsufficientPrecision` when a remainder or
/// a pivot candidate is undecided.
fn solution(p: Precision, reduced: Reduced, n: usize) -> Result<(Vec<C>, Vec<Float>)> {
    let bounds = Bounds::new(p);
    // An undecided pivot candidate first: a pivot there could make the
    // system consistent, so no remainder is read without it.
    if reduced.undecided_column {
        return Err(bounds.undecided("pivot"));
    }
    match reduced.remainder {
        Decision::Value => {
            return Err(Error::Numerical(
                "inconsistent resonant Frobenius recurrence".into(),
            ));
        }
        Decision::Undecided => return Err(bounds.undecided("remainder")),
        Decision::Zero => {}
    }
    let mut result = vec![p.zero(); n];
    let mut scales = vec![low(&p.real(0)); n];
    for ((value, scale), &j) in reduced
        .b
        .into_iter()
        .zip(reduced.mb_tight)
        .zip(&reduced.pivots)
    {
        result[j] = value;
        scales[j] = scale;
    }
    Ok((result, scales))
}

/// RREF with free unknowns set to zero, at resonances without an exact
/// structure: `a` is `S(M, count)` with `M = shift I - R`, every zero test
/// against the tested number's majorant.
pub(crate) fn solve_any(
    p: Precision,
    a: Vec<Vec<C>>,
    b: Vec<C>,
    shift: &Float,
    context: &RunContext,
) -> Result<Vec<C>> {
    solve_any_with_scales_and_bounds(p, a, b, shift, None, context).map(|(x, _)| x)
}

/// [`solve_any`] with optional per-row right-hand-side assembly majorants.
#[cfg(test)]
pub(crate) fn solve_any_with_scales(
    p: Precision,
    a: Vec<Vec<C>>,
    b: Vec<C>,
    shift: &Float,
    rhs_scales: Option<&[Float]>,
    context: &RunContext,
) -> Result<Vec<C>> {
    solve_any_with_scales_and_bounds(p, a, b, shift, rhs_scales, context).map(|(x, _)| x)
}

/// [`solve_any_with_scales`], also returning each unknown's tight backward
/// scale from the Gauss-Jordan elimination (`0` for free unknowns).
pub(crate) fn solve_any_with_scales_and_bounds(
    p: Precision,
    a: Vec<Vec<C>>,
    b: Vec<C>,
    shift: &Float,
    rhs_scales: Option<&[Float]>,
    context: &RunContext,
) -> Result<(Vec<C>, Vec<Float>)> {
    let n = b.len();
    let start = majorants(p, &a, &b, shift, rhs_scales, |i, j| i == j, false);
    solution(p, reduce(p, a, b, start, context)?, n)
}

/// [`solve_any`] on allocating values.
#[cfg(test)]
pub(crate) fn solve_any_allocating(
    p: Precision,
    a: Vec<Vec<C>>,
    b: Vec<C>,
    shift: &Float,
    context: &RunContext,
) -> Result<Vec<C>> {
    let n = b.len();
    let start = majorants(p, &a, &b, shift, None, |i, j| i == j, false);
    solution(p, reduce_allocating(p, a, b, start, context)?, n).map(|(x, _)| x)
}

/// The exact rank structure of one resonant system `S(M, count)`.
#[derive(Debug)]
pub(crate) struct ResonantStructure {
    pub(crate) size: usize,
    /// `(column, row)` of each pivot: the pivot columns of the reduced row
    /// echelon form of `S`, increasing, each with the original row that
    /// eliminated it. The square system of these rows and columns is
    /// nonsingular.
    pub(crate) pivots: Vec<(usize, usize)>,
    /// A basis of the left null space, `w S = 0`, as sparse vectors.
    pub(crate) null: Vec<Vec<(usize, Rational)>>,
}

/// A row of the exact elimination: its remaining entries, by column, and
/// the combination of original rows it is.
struct Row {
    entries: Vec<(usize, Rational)>,
    combination: Vec<(usize, Rational)>,
}

/// `a - f b` of sparse vectors sorted by index, dropping exact zeros.
fn subtract(
    a: &[(usize, Rational)],
    f: &Rational,
    b: &[(usize, Rational)],
) -> Vec<(usize, Rational)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        let (index, value) = match (a.get(i), b.get(j)) {
            (Some(x), Some(y)) if x.0 == y.0 => {
                i += 1;
                j += 1;
                (x.0, &x.1 - &(f * &y.1))
            }
            (Some(x), Some(y)) if x.0 < y.0 => {
                i += 1;
                (x.0, x.1.clone())
            }
            (Some(x), None) => {
                i += 1;
                (x.0, x.1.clone())
            }
            (_, Some(y)) => {
                j += 1;
                (y.0, &Rational::zero() - &(f * &y.1))
            }
            (None, None) => unreachable!(),
        };
        if !value.is_zero() {
            out.push((index, value));
        }
    }
    out
}

/// The size of a rational number, for the choice of exact pivots.
fn height(q: &Rational) -> u64 {
    q.numerator().significant_bits() + q.denominator().significant_bits()
}

impl ResonantStructure {
    /// The structure of `S(m, count)`, by sparse Gaussian elimination over
    /// the rational numbers. Each column takes as pivot the remaining row
    /// with fewest entries (then smallest pivot height) among those nonzero
    /// there: every nonzero is exact, so the choice affects only the cost.
    /// The pivot columns of an echelon form are those of the reduced form,
    /// whatever the row choices.
    pub(crate) fn new(m: &[Vec<Rational>], count: usize, context: &RunContext) -> Result<Self> {
        let n = m.len();
        let size = n
            .checked_mul(count)
            .ok_or_else(|| Error::Limit("Frobenius resonant dimension overflow".into()))?;
        let mut rows = Vec::with_capacity(size);
        for l in 0..count {
            for (i, row) in m.iter().enumerate() {
                let mut entries = row
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| !v.is_zero())
                    .map(|(j, v)| (l * n + j, v.clone()))
                    .collect::<Vec<_>>();
                if l + 1 < count {
                    entries.push(((l + 1) * n + i, Rational::from((l + 1) as i64)));
                }
                rows.push(Row {
                    entries,
                    combination: vec![(l * n + i, Rational::one())],
                });
            }
        }
        // Every remaining row is zero in the columns already passed.
        let mut remaining = (0..size).collect::<Vec<_>>();
        let mut pivots = Vec::new();
        for column in 0..size {
            context.cancellation.check()?;
            let candidates = remaining
                .iter()
                .copied()
                .filter(|&r| rows[r].entries.first().is_some_and(|e| e.0 == column))
                .collect::<Vec<_>>();
            let Some(&pivot) = candidates
                .iter()
                .min_by_key(|&&r| (rows[r].entries.len(), height(&rows[r].entries[0].1)))
            else {
                continue;
            };
            let entries = std::mem::take(&mut rows[pivot].entries);
            let combination = std::mem::take(&mut rows[pivot].combination);
            for &r in &candidates {
                if r == pivot {
                    continue;
                }
                let f = &rows[r].entries[0].1 / &entries[0].1;
                let row = &mut rows[r];
                row.entries = subtract(&row.entries, &f, &entries);
                row.combination = subtract(&row.combination, &f, &combination);
            }
            rows[pivot].entries = entries;
            rows[pivot].combination = combination;
            remaining.retain(|&r| r != pivot);
            pivots.push((column, pivot));
        }
        let null = remaining
            .into_iter()
            .map(|r| {
                debug_assert!(rows[r].entries.is_empty());
                std::mem::take(&mut rows[r].combination)
            })
            .collect();
        Ok(Self { size, pivots, null })
    }

    /// The solution of `S x = b`, `system` the rounded `S`. `b` is
    /// consistent when every left null vector `w` annihilates it, `|w b|`
    /// decided against `sum_j |w_j| max(|b_j|, rhs_scales[j])`; then the
    /// unknowns at the columns without a pivot are zero and the tall
    /// full-column-rank system `S[:, pivots] x_pivots = b` is solved by
    /// partial pivoting over all rows ([`reduce`]). `Error::Numerical` when
    /// `b` is inconsistent; `InsufficientPrecision` when a consistency test
    /// is undecided, or no pivot candidate of the full-column-rank system is
    /// above the zero bound.
    #[cfg(test)]
    pub(crate) fn solve(
        &self,
        p: Precision,
        system: &[Vec<C>],
        rhs: &[C],
        shift: &Float,
        context: &RunContext,
    ) -> Result<Vec<C>> {
        self.solve_with_scales(p, system, rhs, shift, None, context)
    }

    #[cfg(test)]
    pub(crate) fn solve_with_scales(
        &self,
        p: Precision,
        system: &[Vec<C>],
        rhs: &[C],
        shift: &Float,
        rhs_scales: Option<&[Float]>,
        context: &RunContext,
    ) -> Result<Vec<C>> {
        self.solve_with_scales_and_bounds(p, system, rhs, shift, rhs_scales, context)
            .map(|(x, _)| x)
    }

    pub(crate) fn solve_with_scales_and_bounds(
        &self,
        p: Precision,
        system: &[Vec<C>],
        rhs: &[C],
        shift: &Float,
        rhs_scales: Option<&[Float]>,
        context: &RunContext,
    ) -> Result<(Vec<C>, Vec<Float>)> {
        if system.len() != self.size || rhs.len() != self.size {
            return Err(Error::Numerical("resonant structure dimension".into()));
        }
        self.consistency(p, rhs, rhs_scales, context)?;
        let row_order = self.row_order();
        self.solve_consistent(p, system, rhs, shift, rhs_scales, &row_order, context)
    }

    /// [`Self::solve_with_scales_and_bounds`] with the elimination of
    /// `system` taken from `factors`, or recorded there by the first solve
    /// of `system` ([`Elimination`]): the same decisions, the same errors
    /// and the same values (bit for bit but for the sign of a zero part), at
    /// the cost of the consistency test and a replay of the multipliers on
    /// `rhs` for every further column.
    #[cfg(feature = "native")]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn solve_factored<E: Entries + ?Sized>(
        self: &Arc<Self>,
        factors: &ResonantFactors,
        p: Precision,
        system: &E,
        rhs: &[C],
        shift: &Float,
        rhs_scales: Option<&[Float]>,
        context: &RunContext,
    ) -> Result<(Vec<C>, Vec<Float>)> {
        if system.size() != self.size || rhs.len() != self.size {
            return Err(Error::Numerical("resonant structure dimension".into()));
        }
        self.consistency(p, rhs, rhs_scales, context)?;
        let row_order = self.row_order();
        let Some(elimination) = factors.elimination(self, p, system, shift, &row_order, context)?
        else {
            return self.solve_consistent(p, system, rhs, shift, rhs_scales, &row_order, context);
        };
        let (b, reordered_scales) = self.reordered_rhs(rhs, rhs_scales, &row_order);
        let (mb_tight, mb_forward) = rhs_majorants(p, &b, reordered_scales.as_deref());
        match elimination.apply(p, &b, mb_tight, mb_forward, context) {
            Some(reduced) => self.solution(p, reduced?),
            None => self.solve_consistent(p, system, rhs, shift, rhs_scales, &row_order, context),
        }
    }

    /// Whether `rhs` is consistent: every left null vector `w` annihilates
    /// it, `|w b|` decided against `sum_j |w_j| max(|b_j|, rhs_scales[j])`.
    /// `Error::Numerical` when it is not, `InsufficientPrecision` when a
    /// test is undecided.
    fn consistency(
        &self,
        p: Precision,
        rhs: &[C],
        rhs_scales: Option<&[Float]>,
        context: &RunContext,
    ) -> Result<()> {
        let bounds = Bounds::new(p);
        let mut consistency = Decision::Zero;
        for w in &self.null {
            context.cancellation.check()?;
            let (mut sum, mut scale_tight, mut scale_forward) =
                (p.zero(), low(&p.real(0)), low(&p.real(0)));
            for (j, q) in w {
                let wq = p.rational(q);
                let w_abs = low(&p.norm(&wq));
                let product = p.mul(&wq, &rhs[*j]);
                let norm = low(&p.norm(&rhs[*j]));
                let bound = match rhs_scales {
                    Some(scales) if *j < scales.len() && scales[*j] > norm => &scales[*j],
                    _ => &norm,
                };
                let tight = w_abs.clone() * &bounds.row_tight(&norm, bound);
                let forward = w_abs * bound;
                scale_tight = scale_tight + &tight;
                scale_forward = scale_forward + &forward;
                sum = p.add(&sum, &product);
            }
            consistency = worst(
                consistency,
                bounds.decide_remainder(&p.norm(&sum), &scale_tight, &scale_forward),
            );
        }
        match consistency {
            Decision::Value => Err(Error::Numerical(
                "inconsistent resonant Frobenius recurrence".into(),
            )),
            Decision::Undecided => Err(bounds.undecided("consistency test")),
            Decision::Zero => Ok(()),
        }
    }

    /// The exact pivot rows first, followed by the remaining rows: partial
    /// pivoting chooses across all rows of the full-column-rank system
    /// `S[:, pivots]` while ties stay on the exact pivot rows.
    fn row_order(&self) -> Vec<usize> {
        let mut is_pivot_row = vec![false; self.size];
        let mut row_order = Vec::with_capacity(self.size);
        for &(_, r) in &self.pivots {
            is_pivot_row[r] = true;
            row_order.push(r);
        }
        for r in 0..self.size {
            if !is_pivot_row[r] {
                row_order.push(r);
            }
        }
        row_order
    }

    /// `rhs` and its assembly majorants in `row_order`.
    fn reordered_rhs(
        &self,
        rhs: &[C],
        rhs_scales: Option<&[Float]>,
        row_order: &[usize],
    ) -> (Vec<C>, Option<Vec<Float>>) {
        let b = row_order.iter().map(|&row| rhs[row].clone()).collect::<Vec<_>>();
        let reordered_scales = rhs_scales
            .filter(|scales| scales.len() == self.size)
            .map(|scales| {
                row_order
                    .iter()
                    .map(|&row| scales[row].clone())
                    .collect::<Vec<_>>()
            });
        (b, reordered_scales)
    }

    /// `S[row_order, pivots]`.
    fn pivot_system<E: Entries + ?Sized>(&self, system: &E, row_order: &[usize]) -> Vec<Vec<C>> {
        row_order
            .iter()
            .map(|&row| {
                self.pivots
                    .iter()
                    .map(|&(column, _)| system.entry(row, column).clone())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    }

    /// Whether `(r, c)` of [`Self::pivot_system`] is a diagonal entry of
    /// `S`, `shift - R_ii`.
    fn diagonal(&self, row_order: &[usize], r: usize, c: usize) -> bool {
        row_order[r] == self.pivots[c].0
    }

    /// The solve of a consistent `rhs`: the unknowns at the columns without
    /// a pivot are zero and the tall full-column-rank system `S[:, pivots]
    /// x_pivots = b` is solved by partial pivoting over all rows
    /// ([`reduce`]).
    #[allow(clippy::too_many_arguments)]
    fn solve_consistent<E: Entries + ?Sized>(
        &self,
        p: Precision,
        system: &E,
        rhs: &[C],
        shift: &Float,
        rhs_scales: Option<&[Float]>,
        row_order: &[usize],
        context: &RunContext,
    ) -> Result<(Vec<C>, Vec<Float>)> {
        let a = self.pivot_system(system, row_order);
        let (b, reordered_scales) = self.reordered_rhs(rhs, rhs_scales, row_order);
        let start = majorants(
            p,
            &a,
            &b,
            shift,
            reordered_scales.as_deref(),
            |r, c| self.diagonal(row_order, r, c),
            true,
        );
        let reduced = reduce(p, a, b, start, context)?;
        self.solution(p, reduced)
    }

    /// The unknowns of a reduction of [`Self::pivot_system`], `InsufficientPrecision`
    /// when a pivot of the exactly nonsingular system was not decided.
    fn solution(&self, p: Precision, reduced: Reduced) -> Result<(Vec<C>, Vec<Float>)> {
        if reduced.pivots.len() != self.pivots.len() {
            return Err(Bounds::new(p).undecided("pivot of an exactly nonsingular system"));
        }
        let mut result = vec![p.zero(); self.size];
        let mut scales = vec![low(&p.real(0)); self.size];
        for ((value, scale), &k) in reduced
            .b
            .into_iter()
            .zip(reduced.mb_tight)
            .zip(&reduced.pivots)
        {
            result[self.pivots[k].0] = value;
            scales[self.pivots[k].0] = scale;
        }
        Ok((result, scales))
    }
}

/// The most bytes the eliminations of [`ResonantFactors`] may hold at once
/// in one evaluation, the recorded systems included, whatever the system
/// ([`factor_cache_limit`]).
#[cfg(feature = "native")]
pub(crate) const FACTOR_CACHE_BYTES: u128 = 256 << 20;

/// The dense one-logarithm eliminations of its own system that an
/// evaluation's [`ResonantFactors`] may hold ([`factor_cache_limit`]).
#[cfg(feature = "native")]
pub(crate) const FACTOR_CACHE_SYSTEMS: u128 = 16;

/// The bytes the [`ResonantFactors`] of an evaluation of an `n`-component
/// system at `p` may hold: [`FACTOR_CACHE_SYSTEMS`] eliminations of a dense
/// `n x n` system with its recorded entries (charged `2 n^2` values each;
/// [`Elimination::bytes`] and the recorded entries come to about
/// `n^2 (3/2 value + 76)` bytes), at most [`FACTOR_CACHE_BYTES`].
///
/// The governor's estimates of a numerical Frobenius evaluation include this
/// limit (`governor::estimate::basis` and `stream`), so the cache is part of
/// the working set an evaluation reserves: sixteen concurrent evaluations
/// of a 148-master system hold at most sixteen times 255 MiB, all of it
/// reserved, and a small system keeps a proportionally small cache. At
/// 1016 bits a 142- or 148-master system's limit is 235 or 255 MiB, about
/// the 256 MiB every evaluation held before.
#[cfg(feature = "native")]
pub(crate) fn factor_cache_limit(n: usize, p: Precision) -> u128 {
    let value = crate::series_limits::complex_bytes(p);
    (n as u128)
        .saturating_mul(n as u128)
        .saturating_mul(2 * value)
        .saturating_mul(FACTOR_CACHE_SYSTEMS)
        .min(FACTOR_CACHE_BYTES)
}

/// The eliminations of the resonant systems with an exact structure that
/// one evaluation has solved, so that every further column solving the
/// same system replays its elimination ([`Elimination`]) instead of
/// eliminating it again: the columns of an eigenspace at an order, and the
/// eigenspaces whose exponents differ by an integer at the orders where
/// they meet.
///
/// An elimination is reused only for a system equal to the one it was
/// recorded from: the same structure (the same exact shift and `count`),
/// precision and shift majorant, and every entry of `S[:, pivots]` equal and
/// of the working precision, which each reuse compares. It is held for the
/// evaluation that owns the cache, and dropped with it, within the cache's
/// limit (the least recently used is dropped first): an evaluation's
/// [`factor_cache_limit`], which its governor reservation includes.
#[cfg(feature = "native")]
pub(crate) struct ResonantFactors {
    limit: u128,
    cached: std::cell::RefCell<Vec<Factored>>,
    bytes: std::cell::Cell<u128>,
    stats: std::cell::Cell<FactorStats>,
}

/// The work of a [`ResonantFactors`].
#[cfg(feature = "native")]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct FactorStats {
    /// Solves that replayed a recorded elimination.
    pub(crate) hits: usize,
    /// Eliminations recorded.
    pub(crate) eliminations: usize,
    /// Solves of systems whose entries do not load at the working
    /// precision: the allocating elimination of every column.
    pub(crate) bypassed: usize,
    /// Recorded eliminations dropped for the byte limit.
    pub(crate) evicted: usize,
}

#[cfg(feature = "native")]
struct Factored {
    structure: Arc<ResonantStructure>,
    bits: u32,
    shift: Float,
    /// The nonzero entries of `S[row_order, pivots]`, by row and column.
    system: Vec<Vec<(usize, C)>>,
    elimination: Arc<Elimination>,
    bytes: u128,
}

#[cfg(feature = "native")]
impl Default for ResonantFactors {
    fn default() -> Self {
        Self::new(FACTOR_CACHE_BYTES)
    }
}

#[cfg(feature = "native")]
impl ResonantFactors {
    pub(crate) fn new(limit: u128) -> Self {
        Self {
            limit,
            cached: Default::default(),
            bytes: Default::default(),
            stats: Default::default(),
        }
    }

    /// The cache of one evaluation of an `n`-component system at `p`,
    /// within [`factor_cache_limit`].
    pub(crate) fn for_system(n: usize, p: Precision) -> Self {
        #[cfg(test)]
        if let Some(limit) = FACTOR_CACHE_LIMIT.with(std::cell::Cell::get) {
            return Self::new(limit);
        }
        Self::new(factor_cache_limit(n, p))
    }

    /// The byte limit it holds its eliminations within.
    #[cfg(test)]
    pub(crate) fn limit(&self) -> u128 {
        self.limit
    }

    /// The work done so far; read by the tests.
    #[cfg(test)]
    pub(crate) fn stats(&self) -> FactorStats {
        self.stats.get()
    }

    fn count(&self, f: impl FnOnce(&mut FactorStats)) {
        let mut stats = self.stats.get();
        f(&mut stats);
        self.stats.set(stats);
    }

    /// The elimination of `system` solved through `structure`: recorded,
    /// or recorded now. `None` when an entry is not a finite value of
    /// exactly the working precision (the solve then takes the allocating
    /// elimination, as [`reduce`] does).
    fn elimination<E: Entries + ?Sized>(
        &self,
        structure: &Arc<ResonantStructure>,
        p: Precision,
        system: &E,
        shift: &Float,
        row_order: &[usize],
        context: &RunContext,
    ) -> Result<Option<Arc<Elimination>>> {
        let shift_majorant = low(shift);
        let loads = |value: &C| {
            value.re.prec() == p.bits
                && value.im.prec() == p.bits
                && value.re.is_finite()
                && value.im.is_finite()
        };
        // The entries of `S[row_order, pivots]`, read in place.
        let entry = |r: usize, c: usize| system.entry(row_order[r], structure.pivots[c].0);
        let (rows, cols) = (row_order.len(), structure.pivots.len());
        {
            let mut cached = self.cached.borrow_mut();
            let found = cached.iter().position(|f| {
                Arc::ptr_eq(&f.structure, structure)
                    && f.bits == p.bits
                    && f.shift == shift_majorant
                    && f.system.len() == rows
                    && f.system.iter().enumerate().all(|(r, nonzeros)| {
                        let mut stored = nonzeros.iter().peekable();
                        (0..cols).all(|c| {
                            let value = entry(r, c);
                            if !loads(value) {
                                return false;
                            }
                            match stored.peek() {
                                Some((column, recorded)) if *column == c => {
                                    stored.next();
                                    value == recorded
                                }
                                _ => value.re.is_zero() && value.im.is_zero(),
                            }
                        })
                    })
            });
            if let Some(index) = found {
                // The most recently used last.
                let factored = cached.remove(index);
                let elimination = factored.elimination.clone();
                cached.push(factored);
                self.count(|s| s.hits += 1);
                return Ok(Some(elimination));
            }
        }
        let a = structure.pivot_system(system, row_order);
        if !a.iter().flatten().all(loads) {
            self.count(|s| s.bypassed += 1);
            return Ok(None);
        }
        let m_tight =
            matrix_majorants(p, &a, shift, |r, c| structure.diagonal(row_order, r, c));
        let Some(elimination) = Elimination::new(p, &a, m_tight, context) else {
            self.count(|s| s.bypassed += 1);
            return Ok(None);
        };
        let elimination = Arc::new(elimination?);
        self.count(|s| s.eliminations += 1);
        let recorded = a
            .into_iter()
            .map(|row| {
                row.into_iter()
                    .enumerate()
                    .filter(|(_, value)| !(value.re.is_zero() && value.im.is_zero()))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let bytes = elimination.bytes(p)
            + recorded
                .iter()
                .map(|row| row.len() as u128 * (crate::series_limits::complex_bytes(p) + 8) + 24)
                .sum::<u128>();
        if bytes > self.limit {
            return Ok(Some(elimination));
        }
        let mut cached = self.cached.borrow_mut();
        while self.bytes.get() + bytes > self.limit && !cached.is_empty() {
            let dropped = cached.remove(0);
            self.bytes.set(self.bytes.get() - dropped.bytes);
            self.count(|s| s.evicted += 1);
        }
        self.bytes.set(self.bytes.get() + bytes);
        #[cfg(test)]
        FACTOR_CACHE_PEAK.with(|peak| peak.set(peak.get().max(self.bytes.get())));
        cached.push(Factored {
            structure: structure.clone(),
            bits: p.bits,
            shift: shift_majorant,
            system: recorded,
            elimination: elimination.clone(),
            bytes,
        });
        Ok(Some(elimination))
    }
}

/// The exact data of the resonant orders of one preparation: its residue,
/// if rational, and the structures built so far, by shift and `count`.
#[derive(Default)]
pub(crate) struct ResonantCache {
    residue: std::sync::OnceLock<Option<Arc<Vec<Vec<Rational>>>>>,
    structures: std::sync::Mutex<ahash::HashMap<(String, usize), Arc<ResonantStructure>>>,
}

impl Clone for ResonantCache {
    fn clone(&self) -> Self {
        // Derived data: a clone rebuilds it.
        Self::default()
    }
}

impl std::fmt::Debug for ResonantCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("ResonantCache")
    }
}

impl PreparedFrobenius {
    /// The residue of the normal system as rational numbers, if it is one.
    fn rational_residue(&self) -> Option<Arc<Vec<Vec<Rational>>>> {
        self.resonant
            .residue
            .get_or_init(|| {
                let residue = self.normal.residue().ok()?;
                algebra::rational_eigen::read(&residue).map(Arc::new)
            })
            .clone()
    }

    /// Whether the resonant orders of eigenspace `space` have exact
    /// structures: its exponent and the residue are rational numbers.
    pub(crate) fn exact_resonances(&self, space: usize) -> bool {
        exact_resonances()
            && Rational::try_from(self.eigenspaces[space].exponent.as_view()).is_ok()
            && self.rational_residue().is_some()
    }

    /// The exact structure of the resonant system of the exponent of
    /// eigenspace `space` at order `k` with `count` logarithms, when the
    /// residue and the exponent are rational numbers.
    pub(crate) fn resonant_structure(
        &self,
        space: usize,
        k: usize,
        count: usize,
        context: &RunContext,
    ) -> Result<Option<Arc<ResonantStructure>>> {
        if !exact_resonances() {
            return Ok(None);
        }
        let Ok(lambda) = Rational::try_from(self.eigenspaces[space].exponent.as_view()) else {
            return Ok(None);
        };
        let Some(residue) = self.rational_residue() else {
            return Ok(None);
        };
        let shift = &lambda + &Rational::from(k as i64);
        let key = (shift.to_string(), count);
        if let Some(found) = self.resonant.structures.lock().unwrap().get(&key) {
            return Ok(Some(found.clone()));
        }
        let m = residue
            .iter()
            .enumerate()
            .map(|(i, row)| {
                row.iter()
                    .enumerate()
                    .map(|(j, r)| {
                        if i == j {
                            &shift - r
                        } else {
                            &Rational::zero() - r
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let structure = Arc::new(ResonantStructure::new(&m, count, context)?);
        Ok(Some(
            self.resonant
                .structures
                .lock()
                .unwrap()
                .entry(key)
                .or_insert(structure)
                .clone(),
        ))
    }
}

#[cfg(test)]
thread_local! {
    /// Whether resonant orders take the exact structure where it exists.
    /// Off, the tests reach the majorant solve on rational residues.
    pub(crate) static EXACT_RESONANCES: std::cell::Cell<bool> = const { std::cell::Cell::new(true) };
}

fn exact_resonances() -> bool {
    #[cfg(test)]
    return EXACT_RESONANCES.with(std::cell::Cell::get);
    #[cfg(not(test))]
    true
}

#[cfg(test)]
thread_local! {
    /// Whether resonant orders with an exact structure reuse eliminations
    /// ([`ResonantFactors`]). Off, every column eliminates its system, as
    /// the reference the reuse is compared with.
    pub(crate) static FACTORED_RESONANCES: std::cell::Cell<bool> = const { std::cell::Cell::new(true) };
}

/// Whether resonant solves with an exact structure reuse eliminations.
#[cfg(feature = "native")]
pub(crate) fn factored_resonances() -> bool {
    #[cfg(test)]
    return FACTORED_RESONANCES.with(std::cell::Cell::get);
    #[cfg(not(test))]
    true
}

#[cfg(all(test, feature = "native"))]
thread_local! {
    /// The limit of the [`ResonantFactors`] of the evaluations on this
    /// thread, in place of [`factor_cache_limit`] (`None`: that limit).
    pub(crate) static FACTOR_CACHE_LIMIT: std::cell::Cell<Option<u128>> =
        const { std::cell::Cell::new(None) };
    /// The most bytes any [`ResonantFactors`] on this thread held.
    pub(crate) static FACTOR_CACHE_PEAK: std::cell::Cell<u128> = const { std::cell::Cell::new(0) };
}

#[cfg(all(test, feature = "native"))]
thread_local! {
    /// The work of every [`ResonantFactors`] dropped on this thread.
    pub(crate) static DROPPED_FACTOR_STATS: std::cell::Cell<FactorStats> = const {
        std::cell::Cell::new(FactorStats { hits: 0, eliminations: 0, bypassed: 0, evicted: 0 })
    };
}

#[cfg(all(test, feature = "native"))]
impl Drop for ResonantFactors {
    fn drop(&mut self) {
        let own = self.stats.get();
        DROPPED_FACTOR_STATS.with(|total| {
            let mut sum = total.get();
            sum.hits += own.hits;
            sum.eliminations += own.eliminations;
            sum.bypassed += own.bypassed;
            sum.evicted += own.evicted;
            total.set(sum);
        });
    }
}

#[cfg(all(test, feature = "native"))]
#[path = "resonant_factor_tests.rs"]
mod factor_tests;
