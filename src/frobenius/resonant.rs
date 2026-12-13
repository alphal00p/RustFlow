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
    let shift = low(shift);
    let m_tight: Vec<Vec<Float>> = a
        .iter()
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
        .collect();
    let m_forward = m_tight.clone();
    let per_row: Vec<Float> = b.iter().map(|v| low(&p.norm(v))).collect();
    let b_inf = per_row
        .iter()
        .fold(low(&p.real(0)), |m, v| if *v > m { v.clone() } else { m });
    let bounds = Bounds::new(p);
    let (mb_tight, mb_forward) = match rhs_scales {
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
    };
    Start {
        m_tight,
        m_forward,
        mb_tight,
        mb_forward,
        nonsingular,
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
            Decision::Value => {
                return Err(Error::Numerical(
                    "inconsistent resonant Frobenius recurrence".into(),
                ));
            }
            Decision::Undecided => return Err(bounds.undecided("consistency test")),
            Decision::Zero => {}
        }
        // Place the exact pivot rows first, followed by the remaining rows:
        // partial pivoting chooses across all rows of the full-column-rank
        // system `S[:, pivots]` while ties stay on the exact pivot rows.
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
        let a = row_order
            .iter()
            .map(|&row| {
                self.pivots
                    .iter()
                    .map(|&(column, _)| system[row][column].clone())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let b = row_order.iter().map(|&row| rhs[row].clone()).collect::<Vec<_>>();
        let reordered_scales = rhs_scales
            .filter(|scales| scales.len() == self.size)
            .map(|scales| {
                row_order
                    .iter()
                    .map(|&row| scales[row].clone())
                    .collect::<Vec<_>>()
            });
        let start = majorants(
            p,
            &a,
            &b,
            shift,
            reordered_scales.as_deref(),
            |r, c| row_order[r] == self.pivots[c].0,
            true,
        );
        let reduced = reduce(p, a, b, start, context)?;
        if reduced.pivots.len() != self.pivots.len() {
            return Err(bounds.undecided("pivot of an exactly nonsingular system"));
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
