//! The numerical Frobenius recurrence of a real system in fixed-width
//! arithmetic ([`crate::numeric::fixed`]).
//!
//! At a real parameter sample every coefficient of the recurrence is real:
//! the polynomial rows, the residue, the exponents, the leading vectors and
//! the basis transformation. The MPFR recurrence then carries exactly zero
//! imaginary parts through every complex operation, and allocates every
//! value. This recurrence keeps the coefficients as [`Real`] numbers of the
//! working width instead and forms each value as a sum of exact products
//! rounded once ([`Acc`]):
//!
//! - the right-hand side of row `i`, log `l`, order `k`: the row's numerator
//!   terms `a_j c_{k-j,l}[column]` and its denominator terms `-b_j d` with the
//!   derivative term `d = round((lambda + k - j) c_{k-j,l}[i] + (l + 1)
//!   c_{k-j,l+1}[i])`, as [`super::fixed_rhs`] sums them;
//! - in the same register, the triangular solve's `-(l + 1) next_{l+1}[i]`,
//!   the off-block terms `-M_ij x_j` and the unit-lower forward terms
//!   `-L_rs y_s` of `M = (lambda + k) I - R`, factored per diagonal block
//!   with MPFR's partial pivoting ([`Self::factor`]); one rounding gives
//!   `y_r`;
//! - the back substitution `t_r = round(y_r - sum_{s > r} U_rs x_s)` and the
//!   quotient `x_r = round(t_r · round(1 / U_rr))`;
//! - each transformed entry, over all the normal orders that reach it, in
//!   one register per entry, rounded once when final.
//!
//! Every sum of `T` exact products of stored operands rounded once has the
//! one-norm error bound of the module, `(1 + (1 + u)(L + 1) T 2^-62) u
//! sum |a| |b|` with `u = 2^-p`, at most `2u sum |a| |b|` at the sizes
//! checked here ([`MAX_SUM_WORK`]). The MPFR registers round every product
//! and every partial sum, a bound of about `(T + 1) u sum |a| |b|`. The
//! quotient `round(t · round(1 / U_rr))` of a rounded numerator `t` takes
//! two more roundings, the second through the sum of one product:
//! `|x̂ - t / U_rr| <= (2 + u + (1 + u)^2 (L + 1) 2^-62) u |t / U_rr|`, at
//! most `3u |t / U_rr|`, where MPFR's correctly rounded division takes one,
//! `u |t / U_rr|`. No code reads this bound: the accuracy of a basis is
//! accounted afterwards, by its defect check and check points. So every
//! coefficient has an error bound of the same form and size as the MPFR
//! recurrence's, and the values differ from it in the last bits.
//!
//! Zeros: a sum without nonzero products is an exact zero, so every
//! structurally zero coefficient (no term reaches it) stays an exact zero,
//! as in MPFR. A sum of nonzero products that cancels is exact here and
//! rounded per product there, so an accidental exact zero of either can be
//! a nonzero below the rounding in the other. This recurrence serves only
//! the domains with fixed-width sums (streamed bases and the full bases of
//! the ordinary flow, see [`super::fixed_rhs`]): none of their readers
//! decides by such a zero.
//!
//! The decisions of the recurrence are those of the MPFR one: resonance
//! (exact or at the domain's tolerance) is the same test; a resonant order
//! with an exact structure ([`super::super::resonant`]) is solved by the
//! MPFR solve of that structure from the rounded right-hand side, and one
//! without by the same zero tests against majorants ([`eliminate`]); the
//! factorization pivots on MPFR values; a trailing logarithm row is dropped
//! when every entry is zero against the order's largest magnitude (the same
//! relative test as [`super::recurrence`]).
//!
//! The recurrence applies when every input is real and converts exactly at
//! `L = ceil(p / 64)` limbs (2 to 16) with exponents inside
//! [`MAX_OPERAND_EXPONENT`]; otherwise the MPFR recurrence runs and the sink
//! has seen nothing. A solved coefficient outside that exponent range (far
//! beyond any series the admission lets through) restarts the sink, which
//! then receives the MPFR recurrence; a sink that cannot restart gets an
//! error.

use super::*;
use crate::frobenius::resonant::{Bounds, Decision, low, worst};
use crate::frobenius::stream::{BasisSink, RealRows};
use crate::numeric::fixed::{Acc, MAX_OPERAND_EXPONENT, MAX_SUM_WORK, Real};
use rug::Float as Mpfr;
use std::collections::VecDeque;

/// The result of [`run`].
pub(super) enum Outcome {
    /// The sink received the whole basis.
    Done,
    /// The recurrence does not apply; the sink has seen nothing.
    NotReal,
    /// A value left the fixed-width range and the sink restarted.
    Restarted,
}

/// `x` at `L` limbs if it is real, converts exactly and has an exponent
/// inside [`MAX_OPERAND_EXPONENT`].
fn real_of<const L: usize>(x: &C) -> Option<Real<L>> {
    if !x.im.is_zero() {
        return None;
    }
    let value = Real::<L>::from_mpfr(x.re.as_raw())?;
    in_range(&value).then_some(value)
}

fn in_range<const L: usize>(x: &Real<L>) -> bool {
    x.is_zero() || x.e.unsigned_abs() <= MAX_OPERAND_EXPONENT as u64
}

/// A positive integer exactly.
fn integer<const L: usize>(v: u64) -> Real<L> {
    debug_assert!(v > 0);
    let shift = v.leading_zeros();
    let mut m = [0u64; L];
    m[L - 1] = v << shift;
    Real {
        m,
        e: 64 - i64::from(shift),
        neg: 0,
    }
}

/// `round(x · y)`.
#[inline]
fn product<const L: usize, const A: usize>(x: &Real<L>, y: &Real<L>, bits: u32) -> Real<L> {
    let mut sum = Acc::<A>::default();
    sum.add_product(x, y, false);
    sum.round(bits)
}

/// `|x|` against `|y|`, exactly.
fn magnitude_cmp<const L: usize>(x: &Real<L>, y: &Real<L>) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    match (x.is_zero(), y.is_zero()) {
        (true, true) => return Ordering::Equal,
        (true, false) => return Ordering::Less,
        (false, true) => return Ordering::Greater,
        _ => {}
    }
    if x.e != y.e {
        return x.e.cmp(&y.e);
    }
    for i in (0..L).rev() {
        if x.m[i] != y.m[i] {
            return x.m[i].cmp(&y.m[i]);
        }
    }
    Ordering::Equal
}

/// `round(x - f y)`.
#[inline]
fn eliminated<const L: usize, const A: usize>(x: &Real<L>, f: &Real<L>, y: &Real<L>, bits: u32) -> Real<L> {
    let mut sum = Acc::<A>::default();
    sum.add_real(x, false);
    sum.add_product(f, y, true);
    sum.round(bits)
}

/// [`super::resonant_next`] on real values: the system of `m = (lambda + k)
/// I - R` coupled through the logarithms (`(l + 1)` from log `l + 1` into
/// log `l`), with `extra` more logarithms than `rhs` until it is consistent,
/// solved as [`super::super::solve_any`] solves it: for resonant orders
/// without an exact structure ([`super::super::resonant`]). Column by
/// column, the pivot is the last of the largest magnitudes decided a value
/// against its majorant ([`Bounds::decide`]); a column whose remaining
/// entries are all zero has no pivot; the system is inconsistent when the
/// remainder of a row without a pivot is a value; an undecided remainder,
/// or a column left without a pivot because of an undecided entry, is
/// `InsufficientPrecision`; unknowns without a pivot are zero. Every update
/// `round(a - f b)` sums its two terms exactly and rounds once; a pivot row
/// is multiplied by the rounded reciprocal of its pivot, where the MPFR
/// solver divides (correctly rounded, two roundings here). The majorants
/// take the MPFR solver's operations on the magnitudes of these values.
#[allow(clippy::too_many_arguments)]
fn resonant<const L: usize, const A: usize>(
    domain: &NumericalDomain<'_>,
    m: &[Vec<Real<L>>],
    shift: &Float,
    rhs: &[Vec<Real<L>>],
    rhs_scales: &[Vec<Float>],
    logs: usize,
    n: usize,
    bits: u32,
    context: &RunContext,
) -> std::result::Result<(Vec<Vec<Real<L>>>, Vec<Vec<Float>>), Stop> {
    for extra in 0..=n {
        context.cancellation.check()?;
        let count = logs + extra;
        let size = n
            .checked_mul(count)
            .ok_or_else(|| Error::Limit("Frobenius resonant dimension overflow".into()))?;
        domain.preflight_matrix(size)?;
        let mut a = vec![Real::<L>::ZERO; size * size];
        for l in 0..count {
            for i in 0..n {
                let row = (l * n + i) * size;
                a[row + l * n..row + (l + 1) * n].copy_from_slice(&m[i]);
                if l + 1 < count {
                    a[row + (l + 1) * n + i] = integer::<L>(l as u64 + 1);
                }
            }
        }
        let mut b = vec![Real::<L>::ZERO; size];
        for (l, row) in rhs.iter().enumerate() {
            b[l * n..(l + 1) * n].copy_from_slice(row);
        }
        let mut scales = vec![Float::with_val(53, 0); size];
        for (l, row) in rhs_scales.iter().enumerate() {
            scales[l * n..(l + 1) * n].clone_from_slice(row);
        }
        if let Some((flat, out_scales)) =
            eliminate::<L, A>(&mut a, &mut b, Some(&scales), size, bits, shift, context)?
        {
            let values = flat.chunks(n).map(<[Real<L>]>::to_vec).collect();
            let out_scales = out_scales.chunks(n).map(<[Float]>::to_vec).collect();
            return Ok((values, out_scales));
        }
    }
    Err(Stop::Failed(Error::Numerical(
        "resonant recurrence did not close with sufficient logarithms".into(),
    )))
}

/// `|x|` as a majorant.
fn magnitude<const L: usize>(x: &Real<L>, bits: u32) -> Float {
    let mut value = x.to_mpfr(bits);
    value.abs_mut();
    Float::from_raw(value)
}

/// The Gauss-Jordan elimination of [`resonant`] on the row-major `size`
/// square `a` and `b`: the solution and each unknown's tight backward scale,
/// or `None` when inconsistent.
fn eliminate<const L: usize, const A: usize>(
    a: &mut [Real<L>],
    b: &mut [Real<L>],
    rhs_scales: Option<&[Float]>,
    size: usize,
    bits: u32,
    shift: &Float,
    context: &RunContext,
) -> std::result::Result<Option<(Vec<Real<L>>, Vec<Float>)>, Stop> {
    let checked = |x: Real<L>| if in_range(&x) { Ok(x) } else { Err(Stop::Range) };
    let bounds = Bounds::new(Precision { bits });
    // The diagonal of `S(M, count)` holds `shift - R_ii` (see [`super::super::resonant`]).
    let shift = low(shift);
    let mut m_tight = a
        .iter()
        .enumerate()
        .map(|(index, v)| {
            let magnitude = low(&magnitude(v, bits));
            if index / size == index % size {
                magnitude + &shift
            } else {
                magnitude
            }
        })
        .collect::<Vec<_>>();
    let mut m_forward = m_tight.clone();
    let per_row: Vec<Float> = b.iter().map(|v| low(&magnitude(v, bits))).collect();
    let b_inf = per_row
        .iter()
        .fold(Float::with_val(53, 0), |m, v| if *v > m { v.clone() } else { m });
    let (mut mb_tight, mut mb_forward) = match rhs_scales {
        Some(scales) if scales.len() == size => {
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
        _ => (per_row, vec![b_inf; size]),
    };
    let mut row = 0;
    let mut pivots = Vec::new();
    let mut undecided_column = false;
    for col in 0..size {
        if row == size {
            break;
        }
        context.cancellation.check()?;
        // The last of the largest magnitudes decided a value, as the MPFR
        // solver picks it.
        let mut pivot = None::<usize>;
        let mut undecided = false;
        for r in row..size {
            let x = &a[r * size + col];
            match bounds.decide_remainder(
                &magnitude(x, bits),
                &m_tight[r * size + col],
                &m_forward[r * size + col],
            ) {
                Decision::Zero => {}
                Decision::Undecided => undecided = true,
                Decision::Value => {
                    if pivot.is_none_or(|p| magnitude_cmp(x, &a[p * size + col]).is_ge()) {
                        pivot = Some(r);
                    }
                }
            }
        }
        let Some(pivot) = pivot else {
            undecided_column |= undecided;
            continue;
        };
        if pivot != row {
            for j in 0..size {
                a.swap(row * size + j, pivot * size + j);
                m_tight.swap(row * size + j, pivot * size + j);
                m_forward.swap(row * size + j, pivot * size + j);
            }
            b.swap(row, pivot);
            mb_tight.swap(row, pivot);
            mb_forward.swap(row, pivot);
        }
        let v = a[row * size + col];
        let size_v = low(&magnitude(&v, bits));
        let pivot_mf_v = m_forward[row * size + col].clone();
        let mut inverse = Mpfr::with_val(bits, 1);
        inverse /= &v.to_mpfr(bits);
        let reciprocal = real_of_mpfr::<L>(&inverse).ok_or(Stop::Range)?;
        let mut pivot_abs = Vec::with_capacity(size - col);
        a[row * size + col] = integer::<L>(1);
        let one_low = Float::with_val(53, 1);
        m_tight[row * size + col] = m_tight[row * size + col].clone() / &size_v;
        m_forward[row * size + col] = (m_forward[row * size + col].clone() + &pivot_mf_v) / &size_v;
        pivot_abs.push(one_low);
        for j in col + 1..size {
            let x = a[row * size + j];
            if !x.is_zero() {
                a[row * size + j] = checked(product::<L, A>(&x, &reciprocal, bits))?;
            }
            let abs_q = low(&magnitude(&a[row * size + j], bits));
            m_tight[row * size + j] = m_tight[row * size + j].clone() / &size_v;
            m_forward[row * size + j] =
                (m_forward[row * size + j].clone() + &(pivot_mf_v.clone() * &abs_q)) / &size_v;
            pivot_abs.push(abs_q);
        }
        if !b[row].is_zero() {
            b[row] = checked(product::<L, A>(&b[row], &reciprocal, bits))?;
        }
        let pivot_abs_b = low(&magnitude(&b[row], bits));
        mb_tight[row] = mb_tight[row].clone() / &size_v;
        mb_forward[row] = (mb_forward[row].clone() + &(pivot_mf_v * &pivot_abs_b)) / &size_v;
        for i in 0..size {
            let f = a[i * size + col];
            if i == row || f.is_zero() {
                continue;
            }
            let norm_f = magnitude(&f, bits);
            if bounds.is_zero(&norm_f, &m_tight[i * size + col]) {
                a[i * size + col] = Real::ZERO;
                continue;
            }
            let abs_f = low(&norm_f);
            let mf_f = m_forward[i * size + col].clone();
            for j in col + 1..size {
                let y = a[row * size + j];
                if !y.is_zero() {
                    a[i * size + j] = checked(eliminated::<L, A>(&a[i * size + j], &f, &y, bits))?;
                }
                m_tight[i * size + j] =
                    m_tight[i * size + j].clone() + &(abs_f.clone() * &m_tight[row * size + j]);
                let df_y = mf_f.clone() * &pivot_abs[j - col];
                let f_dy = abs_f.clone() * &m_forward[row * size + j];
                m_forward[i * size + j] = m_forward[i * size + j].clone() + &df_y + &f_dy;
            }
            if !b[row].is_zero() {
                b[i] = checked(eliminated::<L, A>(&b[i], &f, &b[row], bits))?;
            }
            mb_tight[i] = mb_tight[i].clone() + &(abs_f.clone() * &mb_tight[row]);
            let df_b = mf_f * &pivot_abs_b;
            mb_forward[i] = mb_forward[i].clone() + &df_b + &(abs_f * &mb_forward[row]);
            a[i * size + col] = Real::ZERO;
        }
        pivots.push(col);
        row += 1;
    }
    if undecided_column {
        return Err(Stop::Failed(bounds.undecided("pivot")));
    }
    let remainder = (row..size).fold(Decision::Zero, |w, i| {
        worst(
            w,
            bounds.decide_remainder(&magnitude(&b[i], bits), &mb_tight[i], &mb_forward[i]),
        )
    });
    match remainder {
        Decision::Value => return Ok(None),
        Decision::Undecided => return Err(Stop::Failed(bounds.undecided("remainder"))),
        Decision::Zero => {}
    }
    let mut result = vec![Real::<L>::ZERO; size];
    let mut out_scales = vec![Float::with_val(53, 0); size];
    for (i, &j) in pivots.iter().enumerate() {
        result[j] = b[i];
        out_scales[j] = mb_tight[i].clone();
    }
    Ok(Some((result, out_scales)))
}

/// `x` exactly at `L` limbs inside [`MAX_OPERAND_EXPONENT`].
fn real_of_mpfr<const L: usize>(x: &Mpfr) -> Option<Real<L>> {
    let value = Real::<L>::from_mpfr(x)?;
    in_range(&value).then_some(value)
}

fn to_complex<const L: usize>(x: &Real<L>, bits: u32, zero: &Float) -> Option<C> {
    x.fits(bits)
        .then(|| C::new(Float::from_raw(x.to_mpfr(bits)), zero.clone()))
}

/// One polynomial row's terms of positive power.
struct Row<const L: usize> {
    entries: Vec<(usize, Vec<(usize, Real<L>)>)>,
    denominator: Vec<(usize, Real<L>)>,
}

/// One diagonal block of `M = shift I - R` factored at one order.
struct Block<const L: usize> {
    /// The block's unknowns, in column order.
    unknowns: Vec<usize>,
    /// Row `r` of the factors is the equation of unknown `unknowns[rows[r]]`.
    rows: Vec<usize>,
    /// `lu[r][s]`: the unit-lower factor below the diagonal, the upper on and
    /// above it.
    lu: Vec<Vec<Real<L>>>,
    /// `round(1 / U_rr)`.
    reciprocal: Vec<Real<L>>,
}

/// The shift-independent parts of `M = shift I - R`: as
/// [`crate::numeric::ShiftedResidue`], on real MPFR values.
struct Residue<const L: usize> {
    /// Per block, its unknowns and the negated entries `-R` among them.
    blocks: Vec<(Vec<usize>, Vec<Vec<Mpfr>>)>,
    /// Per row, the nonzero `-R_ij` of earlier blocks.
    predecessors: Vec<Vec<(usize, Real<L>)>>,
    invalid_order: bool,
}

impl<const L: usize> Residue<L> {
    fn new(residue: &[Vec<Mpfr>], blocks: &[Vec<usize>]) -> Option<Self> {
        let n = residue.len();
        let mut owners = vec![usize::MAX; n];
        for (k, block) in blocks.iter().enumerate() {
            for &i in block {
                owners[i] = k;
            }
        }
        let invalid_order = residue.iter().enumerate().any(|(i, row)| {
            row.iter()
                .enumerate()
                .any(|(j, a)| owners[j] > owners[i] && !a.is_zero())
        });
        let blocks = blocks
            .iter()
            .map(|block| {
                let entries = block
                    .iter()
                    .map(|&i| block.iter().map(|&j| -residue[i][j].clone()).collect())
                    .collect();
                (block.clone(), entries)
            })
            .collect();
        let mut predecessors = Vec::with_capacity(n);
        for (i, row) in residue.iter().enumerate() {
            let mut kept = Vec::new();
            for (j, value) in row.iter().enumerate() {
                if owners[j] < owners[i] && !value.is_zero() {
                    let negated = Real::<L>::from_mpfr(&-value.clone())?;
                    if !in_range(&negated) {
                        return None;
                    }
                    kept.push((j, negated));
                }
            }
            predecessors.push(kept);
        }
        Some(Self {
            blocks,
            predecessors,
            invalid_order,
        })
    }

    /// The blocks of `shift I - R`, each with MPFR's partially pivoted LU
    /// (the pivot of largest magnitude, the last of equal ones), in real
    /// MPFR arithmetic at `bits`. `None` when a factor leaves the
    /// fixed-width range.
    fn factor(&self, shift: &Mpfr, bits: u32) -> Result<Option<Vec<Block<L>>>> {
        if self.invalid_order {
            return Err(Error::Numerical("invalid triangular block order".into()));
        }
        let mut factored = Vec::with_capacity(self.blocks.len());
        for (unknowns, entries) in &self.blocks {
            let size = unknowns.len();
            let mut lu = entries.clone();
            for (r, row) in lu.iter_mut().enumerate() {
                row[r] = Mpfr::with_val(bits, &row[r] + shift);
            }
            let mut rows = (0..size).collect::<Vec<_>>();
            for k in 0..size {
                let mut pivot = k;
                for i in k + 1..size {
                    if lu[i][k].cmp_abs(&lu[pivot][k]) != Some(std::cmp::Ordering::Less) {
                        pivot = i;
                    }
                }
                if lu[pivot][k].is_zero() {
                    return Err(Error::Numerical("singular Frobenius block".into()));
                }
                lu.swap(k, pivot);
                rows.swap(k, pivot);
                for i in k + 1..size {
                    if lu[i][k].is_zero() {
                        continue;
                    }
                    let quotient = Mpfr::with_val(bits, &lu[i][k] / &lu[k][k]);
                    for j in k + 1..size {
                        let update = Mpfr::with_val(bits, &quotient * &lu[k][j]);
                        lu[i][j] = Mpfr::with_val(bits, &lu[i][j] - &update);
                    }
                    lu[i][k] = quotient;
                }
            }
            let mut fixed = Vec::with_capacity(size);
            let mut reciprocal = Vec::with_capacity(size);
            for (r, row) in lu.iter().enumerate() {
                let mut converted = Vec::with_capacity(size);
                for value in row {
                    let Some(value) = Real::<L>::from_mpfr(value).filter(in_range) else {
                        return Ok(None);
                    };
                    converted.push(value);
                }
                fixed.push(converted);
                let mut inverse = Mpfr::with_val(bits, 1);
                inverse /= &row[r];
                let Some(inverse) = Real::<L>::from_mpfr(&inverse).filter(in_range) else {
                    return Ok(None);
                };
                reciprocal.push(inverse);
            }
            factored.push(Block {
                unknowns: unknowns.clone(),
                rows,
                lu: fixed,
                reciprocal,
            });
        }
        Ok(Some(factored))
    }
}

/// One column of a lane: its first basis index, its latest normal orders
/// (`[order][log][component]`, at most the rows' depth of them, newest
/// last), its logarithm count, and its pending transformed orders.
struct State<const L: usize, const A: usize> {
    start: usize,
    window: VecDeque<Vec<Vec<Real<L>>>>,
    logs: usize,
    pending: VecDeque<Pending<A>>,
}

/// A transformed order still receiving terms: its logarithm rows of
/// registers.
struct Pending<const A: usize> {
    rows: Vec<Registers<A>>,
}

type Registers<const A: usize> = Vec<Acc<A>>;

/// The fixed-width inputs of one evaluation.
struct Setup<const L: usize> {
    n: usize,
    bits: u32,
    rows: Vec<Row<L>>,
    depth: usize,
    residue: Residue<L>,
    /// The residue as MPFR values, for the resonant systems.
    residue_c: Vec<Vec<C>>,
    terms: Vec<(usize, usize, i64, Real<L>)>,
    low: i64,
    /// The distinct shifts of the terms, as offsets from `low`.
    shifts: Vec<usize>,
    span: usize,
    /// Per eigenspace: its exponent and its columns' leading rows.
    spaces: Vec<(C, Vec<Vec<Vec<Real<L>>>>)>,
}

/// Run the recurrence of `prepared` into `sink` if it applies.
#[allow(clippy::too_many_arguments)]
pub(super) fn run(
    prepared: &PreparedFrobenius,
    domain: &NumericalDomain<'_>,
    order: usize,
    context: &RunContext,
    terms: &TransformTerms<C>,
    sink: &mut dyn BasisSink,
) -> Result<Outcome> {
    #[cfg(test)]
    if hooks::OFF.with(std::cell::Cell::get) {
        return Ok(Outcome::NotReal);
    }
    macro_rules! widths {
        ($($l:literal => $a:literal),*) => {
            match (domain.p.bits as usize).div_ceil(64) {
                $($l => run_width::<$l, $a>(prepared, domain, order, context, terms, sink),)*
                _ => Ok(Outcome::NotReal),
            }
        };
    }
    widths!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18)
}

fn setup<const L: usize>(
    prepared: &PreparedFrobenius,
    domain: &NumericalDomain<'_>,
    order: usize,
    context: &RunContext,
    terms: &TransformTerms<C>,
) -> Result<Option<Setup<L>>> {
    let p = domain.p;
    let n = prepared.normal.matrix.len();
    domain.preflight(n, order)?;
    let Some(rows) = domain.polynomial_rows(&prepared.normal, context)? else {
        return Ok(None);
    };
    if rows.len() > n {
        return Ok(None);
    }
    let mut residue_c = vec![vec![p.zero(); n]; n];
    for (i, row) in rows.iter().enumerate() {
        for (column, coefficients) in &row.entries {
            if *column >= n {
                return Ok(None);
            }
            residue_c[i][*column] = coefficients[0].clone();
        }
    }
    let mut residue = Vec::with_capacity(n);
    for row in &residue_c {
        let mut values = Vec::with_capacity(n);
        for value in row {
            if real_of::<L>(value).is_none() {
                return Ok(None);
            }
            values.push(value.re.as_raw().clone());
        }
        residue.push(values);
    }
    let Some(residue) = Residue::<L>::new(&residue, &prepared.blocks) else {
        return Ok(None);
    };
    let sparse = sparse_rows(p, &rows);
    let mut converted = Vec::with_capacity(sparse.len());
    let mut depth = 0;
    let mut most_terms = 0usize;
    for row in &sparse {
        let mut entries = Vec::with_capacity(row.entries.len());
        let mut count = row.denominator.len();
        for (column, powers) in &row.entries {
            let mut kept = Vec::with_capacity(powers.len());
            for (j, value) in powers {
                let Some(value) = real_of::<L>(value) else {
                    return Ok(None);
                };
                depth = depth.max(*j);
                kept.push((*j, value));
            }
            count += powers.len();
            entries.push((*column, kept));
        }
        let mut denominator = Vec::with_capacity(row.denominator.len());
        for (j, value) in &row.denominator {
            let Some(value) = real_of::<L>(value) else {
                return Ok(None);
            };
            depth = depth.max(*j);
            denominator.push((*j, value));
        }
        most_terms = most_terms.max(count);
        converted.push(Row {
            entries,
            denominator,
        });
    }
    // One right-hand-side register takes every term of its row once per
    // order it reads, the logarithm coupling, the predecessors and the
    // block's forward terms; a back-substitution or transformed register
    // fewer than `n` or every transformation term over the span.
    let work = (L as u128 + 1)
        * (most_terms as u128 + 2 * n as u128 + 2 + (terms.terms.len() as u128) * (terms.span() as u128 + 1));
    if work > MAX_SUM_WORK {
        return Ok(None);
    }
    let mut fixed_terms = Vec::with_capacity(terms.terms.len());
    let mut shifts = Vec::new();
    for (i, j, shift, value) in &terms.terms {
        let Some(value) = real_of::<L>(value) else {
            return Ok(None);
        };
        if *i >= n || *j >= n {
            return Ok(None);
        }
        let offset = (shift - terms.low) as usize;
        if !shifts.contains(&offset) {
            shifts.push(offset);
        }
        fixed_terms.push((*i, *j, *shift, value));
    }
    let mut spaces = Vec::with_capacity(prepared.eigenspaces.len());
    for space in &prepared.eigenspaces {
        let Ok(exponent) = domain.evaluate(&space.exponent) else {
            return Ok(None);
        };
        if real_of::<L>(&exponent).is_none() {
            return Ok(None);
        }
        let mut columns = Vec::with_capacity(space.leading.len());
        for vector in &space.leading {
            let mut logs = Vec::with_capacity(vector.len());
            for log in vector {
                if log.len() != n {
                    return Ok(None);
                }
                let mut values = Vec::with_capacity(n);
                for entry in log {
                    let Ok(value) = domain.evaluate(entry) else {
                        return Ok(None);
                    };
                    let Some(value) = real_of::<L>(&value) else {
                        return Ok(None);
                    };
                    values.push(value);
                }
                logs.push(values);
            }
            if logs.is_empty() {
                return Ok(None);
            }
            columns.push(logs);
        }
        spaces.push((exponent, columns));
    }
    Ok(Some(Setup {
        n,
        bits: p.bits,
        rows: converted,
        depth,
        residue,
        residue_c,
        terms: fixed_terms,
        low: terms.low,
        shifts,
        span: terms.span(),
        spaces,
    }))
}

/// Why a column stopped early.
#[cfg_attr(test, derive(Debug))]
enum Stop {
    Failed(Error),
    /// A value left the fixed-width range.
    Range,
}

impl From<Error> for Stop {
    fn from(error: Error) -> Self {
        Stop::Failed(error)
    }
}

fn run_width<const L: usize, const A: usize>(
    prepared: &PreparedFrobenius,
    domain: &NumericalDomain<'_>,
    order: usize,
    context: &RunContext,
    terms: &TransformTerms<C>,
    sink: &mut dyn BasisSink,
) -> Result<Outcome> {
    let Some(setup) = setup::<L>(prepared, domain, order, context, terms)? else {
        return Ok(Outcome::NotReal);
    };
    match recurrence::<L, A>(prepared, domain, &setup, order, context, sink) {
        Ok(()) => {
            #[cfg(test)]
            hooks::RUNS.with(|runs| runs.set(runs.get() + 1));
            Ok(Outcome::Done)
        }
        Err(Stop::Failed(error)) => Err(error),
        Err(Stop::Range) => {
            if sink.restart() {
                Ok(Outcome::Restarted)
            } else {
                Err(Error::Numerical(
                    "a Frobenius coefficient left the fixed-width exponent range".into(),
                ))
            }
        }
    }
}

/// The emitting half: transform normal order `k` of a column into its
/// pending orders and hand the finished one to the sink.
fn emit<const L: usize, const A: usize>(
    setup: &Setup<L>,
    state: &mut State<L, A>,
    k: usize,
    normal: &[Vec<Real<L>>],
    words: &mut Vec<u64>,
    sink: &mut dyn BasisSink,
) -> std::result::Result<(), Stop> {
    let n = setup.n;
    let width = setup.span + 1;
    while state.pending.len() < width {
        state.pending.push_back(Pending {
            rows: vec![vec![Acc::<A>::default(); n]],
        });
    }
    for (l, row) in normal.iter().enumerate() {
        for &offset in &setup.shifts {
            let rows = &mut state.pending[offset].rows;
            if rows.len() < l + 1 {
                rows.resize_with(l + 1, || vec![Acc::<A>::default(); n]);
            }
        }
        for (i, j, shift, value) in &setup.terms {
            let x = &row[*j];
            if x.is_zero() {
                continue;
            }
            state.pending[(shift - setup.low) as usize].rows[l][*i].add_product(value, x, false);
        }
    }
    let finished = state.pending.pop_front().expect("a pending transformed order");
    send(setup, state.start, k, &finished.rows, words, sink)
}

/// Round a finished order and hand it to the sink in fixed-width form
/// ([`BasisSink::real_order`]), every value checked to convert exactly.
fn send<const L: usize, const A: usize>(
    setup: &Setup<L>,
    column: usize,
    k: usize,
    rows: &[Registers<A>],
    words: &mut Vec<u64>,
    sink: &mut dyn BasisSink,
) -> std::result::Result<(), Stop> {
    words.clear();
    for registers in rows {
        debug_assert_eq!(registers.len(), setup.n);
        for register in registers {
            let value: Real<L> = register.round(setup.bits);
            if !in_range(&value) || !value.fits(setup.bits) {
                return Err(Stop::Range);
            }
            words.extend_from_slice(&value.m);
            words.push(value.e as u64);
            words.push(value.neg);
        }
    }
    sink.real_order(column, k, &RealRows::new(L, setup.bits, setup.n, rows.len(), words))?;
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn recurrence<const L: usize, const A: usize>(
    prepared: &PreparedFrobenius,
    domain: &NumericalDomain<'_>,
    setup: &Setup<L>,
    order: usize,
    context: &RunContext,
    sink: &mut dyn BasisSink,
) -> std::result::Result<(), Stop> {
    let n = setup.n;
    let rational = prepared
        .eigenspaces
        .iter()
        .map(|space| RationalExponent::read(&space.exponent))
        .collect::<Vec<_>>();
    // The first column of each eigenspace.
    let mut starts = Vec::with_capacity(prepared.eigenspaces.len());
    let mut columns = 0;
    for space in &prepared.eigenspaces {
        starts.push(columns);
        columns += space.leading.len();
    }
    let eigenspace = |index: usize,
                      domain: &NumericalDomain<'_>,
                      words: &mut Vec<u64>,
                      sink: &mut dyn BasisSink| {
        eigenspace::<L, A>(
            prepared,
            domain,
            setup,
            &rational,
            index,
            starts[index],
            order,
            context,
            words,
            sink,
        )
    };
    // Spare sample workers of the fit may evaluate eigenspaces ahead;
    // every eigenspace reaches `sink` in order, with the calls the serial
    // recurrence makes ([`lanes`]).
    let lanes = lanes::Lanes {
        prepared,
        setup_n: n,
        limbs: L,
        bits: setup.bits,
        order,
        span: setup.span,
        context,
    };
    lanes::eigenspaces(&lanes, domain, &eigenspace, sink)?;
    if columns != n {
        return Err(Stop::Failed(Error::Numerical(
            "incomplete Frobenius eigenspaces".into(),
        )));
    }
    Ok(())
}

/// The columns of eigenspace `index`, whose first column is `first_column`,
/// into `sink`, as [`recurrence`] evaluates them.
#[allow(clippy::too_many_arguments)]
fn eigenspace<const L: usize, const A: usize>(
    prepared: &PreparedFrobenius,
    domain: &NumericalDomain<'_>,
    setup: &Setup<L>,
    rational: &[Option<RationalExponent>],
    index: usize,
    first_column: usize,
    order: usize,
    context: &RunContext,
    words: &mut Vec<u64>,
    sink: &mut dyn BasisSink,
) -> std::result::Result<(), Stop> {
    let p = domain.p;
    let n = setup.n;
    let bits = setup.bits;
    let zero_real = p.real(0);
    #[cfg(test)]
    if hooks::PANIC_AT.with(std::cell::Cell::get) == Some(index) {
        panic!("eigenspace {index} panicked");
    }
    let space = &prepared.eigenspaces[index];
    let (exponent, leading) = &setup.spaces[index];
    {
        context.cancellation.check()?;
        let mut resonances = Vec::new();
        let mut resonance_at = |k: usize| -> Result<bool> {
            if let Some(&resonant) = resonances.get(k - 1) {
                return Ok(resonant);
            }
            let resonant = prepared.recurrence_resonance(domain, rational, index, k)?;
            resonances.push(resonant);
            Ok(resonant)
        };
        // `round(lambda + m)`, as the MPFR right-hand side forms it.
        let mut weights: Vec<Real<L>> = Vec::with_capacity(order + 1);
        let mut weight = |m: usize| -> std::result::Result<Real<L>, Stop> {
            while weights.len() <= m {
                let value = p.add(exponent, &p.i(weights.len() as i64));
                weights.push(real_of::<L>(&value).ok_or(Stop::Range)?);
            }
            Ok(weights[m])
        };
        let stepped = space.leading.len() > 1;
        let lanes: Vec<Vec<usize>> = if stepped {
            vec![(0..space.leading.len()).collect()]
        } else {
            (0..space.leading.len()).map(|column| vec![column]).collect()
        };
        for lane in lanes {
            let mut states: Vec<State<L, A>> = Vec::with_capacity(lane.len());
            let mut failure = None;
            for &column in &lane {
                let state = (|| -> std::result::Result<State<L, A>, Stop> {
                    context.cancellation.check()?;
                    let mut rows = leading[column].clone();
                    while rows.len() > 1 && rows.last().unwrap().iter().all(Real::is_zero) {
                        rows.pop();
                    }
                    let logs = rows.len();
                    domain.preflight_column(n, order, logs)?;
                    let mut state = State {
                        start: first_column + column,
                        window: VecDeque::new(),
                        logs,
                        pending: VecDeque::new(),
                    };
                    emit::<L, A>(setup, &mut state, 0, &rows, words, sink)?;
                    state.window.push_back(rows);
                    Ok(state)
                })();
                match state {
                    Ok(state) => states.push(state),
                    Err(Stop::Range) => return Err(Stop::Range),
                    Err(stop) => {
                        failure = Some(stop);
                        break;
                    }
                }
            }
            for k in 1..=order {
                if states.is_empty() {
                    break;
                }
                let mut solver: Option<Vec<Block<L>>> = None;
                let mut singular: Option<Vec<Vec<C>>> = None;
                let mut singular_fixed: Option<Vec<Vec<Real<L>>>> = None;
                for c in 0..states.len() {
                    let state = &mut states[c];
                    let step = (|| -> std::result::Result<(), Stop> {
                        context.cancellation.check()?;
                        let resonance = resonance_at(k)?;
                        let logs = state.logs;
                        let rhs = right_hand_side::<L, A>(setup, &state.window, k, logs, &mut weight)?;
                        let mut next: Vec<Vec<Real<L>>>;
                        let mut resonant_scales: Option<Vec<Vec<Float>>> = None;
                        // A resonant order with an exact structure takes the MPFR
                        // solve of that structure (resonant orders are few); so
                        // does every resonant order of a strict domain.
                        if resonance
                            && (domain.strict
                                || hooks::mpfr_resonance()
                                || prepared.exact_resonances(index))
                        {
                            let m = singular.get_or_insert_with(|| {
                                let shift = p.add(exponent, &p.i(k as i64));
                                let mut matrix = setup
                                    .residue_c
                                    .iter()
                                    .map(|row| row.iter().map(|v| p.neg(v)).collect::<Vec<_>>())
                                    .collect::<Vec<_>>();
                                for (i, row) in matrix.iter_mut().enumerate() {
                                    row[i] = p.add(&row[i], &shift);
                                }
                                matrix
                            });
                            let mut rounded = Vec::with_capacity(logs);
                            for registers in &rhs {
                                let mut values = Vec::with_capacity(n);
                                for register in registers {
                                    let value: Real<L> = register.round(bits);
                                    values.push(to_complex(&value, bits, &zero_real).ok_or(Stop::Range)?);
                                }
                                rounded.push(values);
                            }
                            let structure =
                                |count| prepared.resonant_structure(index, k, count, context);
                            let shift = p.add(exponent, &p.i(k as i64));
                            let rhs_scales = right_hand_side_scales::<L>(
                                setup, &state.window, k, logs, &mut weight,
                            )?;
                            let (solved, scales) = resonant_next(
                                domain,
                                m,
                                &shift,
                                &rounded,
                                Some(&rhs_scales),
                                logs,
                                n,
                                &structure,
                                context,
                            )?;
                            next = Vec::with_capacity(solved.len());
                            for row in &solved {
                                let mut values = Vec::with_capacity(n);
                                for value in row {
                                    values.push(real_of::<L>(value).ok_or(Stop::Range)?);
                                }
                                next.push(values);
                            }
                            resonant_scales = scales;
                        } else if resonance {
                            if singular_fixed.is_none() {
                                // `(lambda + k) I - R` as the MPFR solver forms it.
                                let shift = p.add(exponent, &p.i(k as i64));
                                let mut matrix = Vec::with_capacity(n);
                                for (i, row) in setup.residue_c.iter().enumerate() {
                                    let mut values = Vec::with_capacity(n);
                                    for (j, v) in row.iter().enumerate() {
                                        let entry = if i == j { p.add(&p.neg(v), &shift) } else { p.neg(v) };
                                        values.push(real_of::<L>(&entry).ok_or(Stop::Range)?);
                                    }
                                    matrix.push(values);
                                }
                                singular_fixed = Some(matrix);
                            }
                            let m = singular_fixed.as_ref().unwrap();
                            let mut rounded = Vec::with_capacity(logs);
                            for registers in &rhs {
                                let mut values = Vec::with_capacity(n);
                                for register in registers {
                                    let value: Real<L> = register.round(bits);
                                    if !in_range(&value) {
                                        return Err(Stop::Range);
                                    }
                                    values.push(value);
                                }
                                rounded.push(values);
                            }
                            let shift = p.norm(&p.add(exponent, &p.i(k as i64)));
                            let rhs_scales = right_hand_side_scales::<L>(
                                setup, &state.window, k, logs, &mut weight,
                            )?;
                            let (solved, scales) = resonant::<L, A>(
                                domain,
                                m,
                                &shift,
                                &rounded,
                                &rhs_scales,
                                logs,
                                n,
                                bits,
                                context,
                            )?;
                            next = solved;
                            resonant_scales = Some(scales);
                            hooks::resonant();
                        } else {
                            if solver.is_none() {
                                let shift = p.add(exponent, &p.i(k as i64));
                                solver = Some(
                                    setup
                                        .residue
                                        .factor(shift.re.as_raw(), bits)?
                                        .ok_or(Stop::Range)?,
                                );
                            }
                            let blocks = solver.as_ref().unwrap();
                            next = vec![Vec::new(); logs];
                            for l in (0..logs).rev() {
                                let solved = solve::<L, A>(
                                    setup,
                                    blocks,
                                    &rhs[l],
                                    next.get(l + 1).filter(|_| l + 1 < logs).map(|v| (v.as_slice(), l + 1)),
                                )?;
                                next[l] = solved;
                            }
                        }
                        // Never trim a logarithm that this resonant order just
                        // added after certifying an inconsistency.
                        let min_logs = if resonance && next.len() > logs {
                            next.len()
                        } else {
                            1
                        };
                        let bounds = Bounds::new(Precision { bits });
                        let mut popped: Option<Vec<Real<L>>> = None;
                        while next.len() > min_logs {
                            let last_idx = next.len() - 1;
                            let last = &next[last_idx];
                            if last.iter().all(Real::is_zero) {
                                popped = next.pop();
                                continue;
                            }
                            if domain.strict {
                                break;
                            }
                            let trim = if resonance {
                                resonant_scales.as_ref().is_some_and(|scales| {
                                    last.iter()
                                        .zip(&scales[last_idx])
                                        .all(|(v, s)| bounds.is_zero(&magnitude(v, bits), s))
                                })
                            } else {
                                let mut all_zero = true;
                                for i in 0..n {
                                    let mut acc = rhs[last_idx][i];
                                    let mut scale = right_hand_side_row_scale::<L>(
                                        setup,
                                        &state.window,
                                        k,
                                        last_idx,
                                        i,
                                        &mut weight,
                                    )?;
                                    if let Some(upper) = &popped
                                        && !upper[i].is_zero()
                                    {
                                        acc.add_product(
                                            &integer::<L>((last_idx + 1) as u64),
                                            &upper[i],
                                            true,
                                        );
                                        scale = scale
                                            + &(Float::with_val(53, (last_idx + 1) as u64)
                                                * &low(&magnitude(&upper[i], bits)));
                                    }
                                    let value: Real<L> = acc.round(bits);
                                    if !value.is_zero()
                                        && !bounds.is_zero(&magnitude(&value, bits), &scale)
                                    {
                                        all_zero = false;
                                        break;
                                    }
                                }
                                all_zero
                            };
                            if !trim {
                                break;
                            }
                            popped = next.pop();
                        }
                        state.logs = state.logs.max(next.len());
                        domain.preflight_column(n, order, state.logs)?;
                        emit::<L, A>(setup, state, k, &next, words, sink)?;
                        #[cfg(test)]
                        if hooks::RANGE_AT.with(std::cell::Cell::get) == Some(k) {
                            return Err(Stop::Range);
                        }
                        state.window.push_back(next);
                        while state.window.len() > setup.depth.max(1) {
                            state.window.pop_front();
                        }
                        Ok(())
                    })();
                    match step {
                        Ok(()) => {}
                        // The sink restarts: nothing more is sent.
                        Err(Stop::Range) => return Err(Stop::Range),
                        Err(stop) => {
                            states.truncate(c);
                            failure = Some(stop);
                            break;
                        }
                    }
                }
            }
            for state in &mut states {
                // The orders past the last normal one, as in the full
                // transformation.
                let last = order + 1;
                let pending = std::mem::take(&mut state.pending);
                for (offset, rows) in pending.into_iter().enumerate() {
                    send::<L, A>(setup, state.start, last + offset, &rows.rows, words, sink)?;
                }
                sink.column(state.start)?;
            }
            if let Some(stop) = failure {
                return Err(stop);
            }
        }
    }
    Ok(())
}

/// The right-hand-side registers of order `k`, `[log][row]`, with the
/// terms of [`super::fixed_rhs`].
fn right_hand_side<const L: usize, const A: usize>(
    setup: &Setup<L>,
    window: &VecDeque<Vec<Vec<Real<L>>>>,
    k: usize,
    logs: usize,
    weight: &mut dyn FnMut(usize) -> std::result::Result<Real<L>, Stop>,
) -> std::result::Result<Vec<Registers<A>>, Stop> {
    let n = setup.n;
    let bits = setup.bits;
    let mut sums = vec![vec![Acc::<A>::default(); n]; logs];
    // Order `k - j` is `window[len - j]`.
    let available = window.len();
    let at = |j: usize| -> Option<&Vec<Vec<Real<L>>>> {
        (j >= 1 && j <= available).then(|| &window[available - j])
    };
    for (i, row) in setup.rows.iter().enumerate() {
        for (column, terms) in &row.entries {
            for (j, value) in terms {
                if *j > k {
                    break;
                }
                let Some(previous) = at(*j) else {
                    continue;
                };
                for (l, previous) in previous.iter().enumerate() {
                    let c = &previous[*column];
                    if !c.is_zero() {
                        sums[l][i].add_product(value, c, false);
                    }
                }
            }
        }
        for (j, value) in &row.denominator {
            if *j > k {
                break;
            }
            let Some(previous) = at(*j) else {
                continue;
            };
            let w = weight(k - j)?;
            for l in 0..previous.len() {
                let mut derivative = Acc::<A>::default();
                derivative.add_product(&w, &previous[l][i], false);
                if let Some(next) = previous.get(l + 1) {
                    derivative.add_product(&integer::<L>((l + 1) as u64), &next[i], false);
                }
                let d: Real<L> = derivative.round(bits);
                if !in_range(&d) {
                    return Err(Stop::Range);
                }
                sums[l][i].add_product(value, &d, true);
            }
        }
    }
    Ok(sums)
}

/// Per-row assembly majorants of [`right_hand_side`] for resonant orders.
fn right_hand_side_scales<const L: usize>(
    setup: &Setup<L>,
    window: &VecDeque<Vec<Vec<Real<L>>>>,
    k: usize,
    logs: usize,
    weight: &mut dyn FnMut(usize) -> std::result::Result<Real<L>, Stop>,
) -> std::result::Result<Vec<Vec<Float>>, Stop> {
    let n = setup.n;
    let bits = setup.bits;
    let mut scales = vec![vec![Float::with_val(53, 0); n]; logs];
    let available = window.len();
    let at = |j: usize| -> Option<&Vec<Vec<Real<L>>>> {
        (j >= 1 && j <= available).then(|| &window[available - j])
    };
    for (i, row) in setup.rows.iter().enumerate() {
        for (column, terms) in &row.entries {
            for (j, value) in terms {
                if *j > k {
                    break;
                }
                let Some(previous) = at(*j) else {
                    continue;
                };
                let mv = low(&magnitude(value, bits));
                for (l, previous) in previous.iter().enumerate() {
                    let c = &previous[*column];
                    if !c.is_zero() {
                        let term = mv.clone() * &low(&magnitude(c, bits));
                        scales[l][i] = scales[l][i].clone() + &term;
                    }
                }
            }
        }
        for (j, value) in &row.denominator {
            if *j > k {
                break;
            }
            let Some(previous) = at(*j) else {
                continue;
            };
            let mv = low(&magnitude(value, bits));
            let w = weight(k - j)?;
            let mw = low(&magnitude(&w, bits));
            for l in 0..previous.len() {
                let mut d_scale = mw.clone() * &low(&magnitude(&previous[l][i], bits));
                if let Some(next) = previous.get(l + 1) {
                    let log_term =
                        Float::with_val(53, (l + 1) as u64) * &low(&magnitude(&next[i], bits));
                    d_scale = d_scale + &log_term;
                }
                let term = mv.clone() * &d_scale;
                scales[l][i] = scales[l][i].clone() + &term;
            }
        }
    }
    Ok(scales)
}

/// Single-row, single-log assembly majorant of [`right_hand_side`].
fn right_hand_side_row_scale<const L: usize>(
    setup: &Setup<L>,
    window: &VecDeque<Vec<Vec<Real<L>>>>,
    k: usize,
    l: usize,
    i: usize,
    weight: &mut dyn FnMut(usize) -> std::result::Result<Real<L>, Stop>,
) -> std::result::Result<Float, Stop> {
    let bits = setup.bits;
    let mut scale = Float::with_val(53, 0);
    let available = window.len();
    let at = |j: usize| -> Option<&Vec<Vec<Real<L>>>> {
        (j >= 1 && j <= available).then(|| &window[available - j])
    };
    let row = &setup.rows[i];
    for (column, terms) in &row.entries {
        for (j, value) in terms {
            if *j > k {
                break;
            }
            let Some(previous) = at(*j).and_then(|p| p.get(l)) else {
                continue;
            };
            let c = &previous[*column];
            if !c.is_zero() {
                let term = low(&magnitude(value, bits)) * &low(&magnitude(c, bits));
                scale = scale + &term;
            }
        }
    }
    for (j, value) in &row.denominator {
        if *j > k {
            break;
        }
        let Some(previous) = at(*j) else {
            continue;
        };
        let Some(previous_row) = previous.get(l) else {
            continue;
        };
        let mv = low(&magnitude(value, bits));
        let w = weight(k - j)?;
        let mut d_scale = low(&magnitude(&w, bits)) * &low(&magnitude(&previous_row[i], bits));
        if let Some(next_log) = previous.get(l + 1) {
            let log_term =
                Float::with_val(53, (l + 1) as u64) * &low(&magnitude(&next_log[i], bits));
            d_scale = d_scale + &log_term;
        }
        let term = mv * &d_scale;
        scale = scale + &term;
    }
    Ok(scale)
}

/// Solve `M x = rhs - (l + 1) next` blockwise, with `next` the solution of
/// logarithm `l + 1` when there is one.
fn solve<const L: usize, const A: usize>(
    setup: &Setup<L>,
    blocks: &[Block<L>],
    rhs: &[Acc<A>],
    next: Option<(&[Real<L>], usize)>,
) -> std::result::Result<Vec<Real<L>>, Stop> {
    let bits = setup.bits;
    let mut out = vec![Real::<L>::ZERO; setup.n];
    let coupling = next.map(|(values, l)| (values, integer::<L>(l as u64)));
    let mut forward: Vec<Real<L>> = Vec::new();
    for block in blocks {
        let size = block.unknowns.len();
        forward.clear();
        for r in 0..size {
            let i = block.unknowns[block.rows[r]];
            let mut sum = rhs[i];
            if let Some((values, factor)) = &coupling {
                sum.add_product(factor, &values[i], true);
            }
            for (j, coefficient) in &setup.residue.predecessors[i] {
                let x = &out[*j];
                if !x.is_zero() {
                    sum.add_product(coefficient, x, true);
                }
            }
            for (s, y) in forward.iter().enumerate() {
                sum.add_product(&block.lu[r][s], y, true);
            }
            let y: Real<L> = sum.round(bits);
            if !in_range(&y) {
                return Err(Stop::Range);
            }
            forward.push(y);
        }
        for r in (0..size).rev() {
            let numerator = if r + 1 < size {
                let mut sum = Acc::<A>::default();
                sum.add_real(&forward[r], false);
                for s in r + 1..size {
                    sum.add_product(&block.lu[r][s], &out[block.unknowns[s]], true);
                }
                sum.round(bits)
            } else {
                forward[r]
            };
            let x = product::<L, A>(&numerator, &block.reciprocal[r], bits);
            if !in_range(&x) {
                return Err(Stop::Range);
            }
            out[block.unknowns[r]] = x;
        }
    }
    Ok(out)
}

/// Test switches of the fixed-width recurrence, per thread: `OFF` sends
/// every evaluation to the MPFR recurrence, `RUNS` counts completed
/// fixed-width runs, `RANGE_AT` makes order `k` leave the range,
/// `MPFR_RESONANCE` solves resonant orders with the MPFR solver and
/// `RESONANT` counts the fixed-width resonant solves.
pub(crate) mod hooks {
    #[cfg(test)]
    use std::cell::Cell;
    #[cfg(test)]
    thread_local! {
        pub(crate) static OFF: Cell<bool> = const { Cell::new(false) };
        pub(crate) static RUNS: Cell<usize> = const { Cell::new(0) };
        pub(crate) static RANGE_AT: Cell<Option<usize>> = const { Cell::new(None) };
        pub(crate) static MPFR_RESONANCE: Cell<bool> = const { Cell::new(false) };
        pub(crate) static RESONANT: Cell<usize> = const { Cell::new(0) };
        /// A board whose helpers evaluate eigenspaces ahead (`lanes`), in
        /// place of the fit's.
        pub(crate) static LANE_BOARD: std::cell::RefCell<Option<std::sync::Arc<crate::native::parallel::Board>>> =
            const { std::cell::RefCell::new(None) };
        /// The least number of components for which eigenspaces are
        /// offered, in place of `lanes::MIN_COMPONENTS`.
        pub(crate) static LANE_MIN_COMPONENTS: Cell<Option<usize>> = const { Cell::new(None) };
        /// The helpers' recordings this thread handed on.
        pub(crate) static LANES_REPLAYED: Cell<usize> = const { Cell::new(0) };
        /// An eigenspace whose evaluation panics.
        pub(crate) static PANIC_AT: Cell<Option<usize>> = const { Cell::new(None) };
        /// An eigenspace whose pricing or charge on a helper panics (`lanes`).
        pub(crate) static CHARGE_PANIC_AT: Cell<Option<usize>> = const { Cell::new(None) };
        /// How long the evaluating thread sleeps before each eigenspace it
        /// evaluates itself (`lanes`).
        pub(crate) static LANE_OWNER_PAUSE: Cell<Option<std::time::Duration>> = const { Cell::new(None) };
        /// An eigenspace the evaluating thread waits, once and at most a
        /// minute, for a helper to take before it hands on any (`lanes`).
        pub(crate) static LANE_OWNER_AWAITS: Cell<Option<usize>> = const { Cell::new(None) };
    }

    #[inline]
    pub(crate) fn mpfr_resonance() -> bool {
        #[cfg(test)]
        return MPFR_RESONANCE.with(Cell::get);
        #[cfg(not(test))]
        false
    }

    #[inline]
    pub(crate) fn resonant() {
        #[cfg(test)]
        RESONANT.with(|count| count.set(count.get() + 1));
    }
}

#[path = "real_lanes.rs"]
mod lanes;

#[cfg(test)]
#[path = "real_recurrence_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "real_recurrence_width_tests.rs"]
mod width_tests;
