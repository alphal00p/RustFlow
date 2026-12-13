//! The certificate's translated source rows and high-order tails in
//! fixed-width midpoint-radius arithmetic ([`crate::numeric::fixed_ball`]).
//!
//! For every row this translates the exact source (denominator, its factors
//! and the entries) to the chart center with [`fixed_ball::shift`], and sums
//! the tail `T_s = Σ_i D_i (j + 1) P_{j+1} - Σ_entries Σ_i A_i P_j` at
//! `i + j - N = s` (the same terms as `accumulate_tail`) in one
//! [`BallSum`] per power. Only magnitudes of the tail are used, so it keeps
//! the one-norm bounds `|T_s|₁ <= upper` and `>= lower` instead of balls.
//! The stored solution coefficients `P_j` are exact; the derivative weights
//! `(j + 1) P_{j+1}` are balls of one rounded product.
//!
//! A tail sum receives at most one product per source coefficient of its
//! row, and the storage limit of the admission (at least 1,008 bytes per
//! source coefficient against 64 MiB) keeps the coefficients of a system
//! below 2^17. With at most 17 limbs, `(L + 1) · 2 · products` stays below
//! 2^23, far inside both the exact `Mag::integer` range (2^53) and the
//! accumulator's [`MAX_SUM_WORK`](crate::numeric::fixed::MAX_SUM_WORK).
use super::{BallRow, MAJORANT_BITS};
use crate::numeric::fixed::Complex;
use crate::numeric::fixed_ball::{self, Ball, BallSum, Mag};
use crate::ode::source::ExactPolynomialRow;
use crate::{CancellationToken, ComplexFloat as C, Precision, Result};
use symbolica::domains::float::{ComplexBall, Float};

/// One row of the certificate from the fixed path.
#[derive(Default)]
pub(super) struct FixedRow {
    pub(super) expanded: Vec<ComplexBall>,
    pub(super) factors: Vec<Vec<ComplexBall>>,
    pub(super) entries: Vec<Vec<ComplexBall>>,
    /// Upper bounds on `|T_s|₁` at the working precision, for every power
    /// below the longest translated polynomial.
    pub(super) tail_upper: Vec<Float>,
    /// Lower bounds on `|T_s|₁` at [`MAJORANT_BITS`], rounded down, when
    /// requested.
    pub(super) tail_lower: Vec<Float>,
}

/// Every row of the certificate from the fixed path, or `None` where the
/// fixed form does not apply (the caller then uses the MPFR balls): a width
/// outside 2 to 16 limbs, an operand wider than the working limbs, an
/// exponent outside the fixed kernel's guard, or a value outside MPFR's
/// exponent range.
#[allow(clippy::too_many_arguments)]
pub(super) fn rows(
    p: Precision,
    exact: &[ExactPolynomialRow],
    balls: &[BallRow],
    center: &C,
    coefficients: &[Vec<C>],
    order: usize,
    max_source_len: usize,
    lower: bool,
    cancellation: &CancellationToken,
) -> Result<Option<Vec<FixedRow>>> {
    macro_rules! widths {
        ($($l:literal => $a:literal),*) => {
            match (p.bits as usize).div_ceil(64) {
                $($l => rows_width::<$l, $a>(
                    p, exact, balls, center, coefficients, order, max_source_len, lower,
                    cancellation,
                ),)*
                _ => Ok(None),
            }
        };
    }
    widths!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18)
}

#[allow(clippy::too_many_arguments)]
fn rows_width<const L: usize, const A: usize>(
    p: Precision,
    exact: &[ExactPolynomialRow],
    balls: &[BallRow],
    center: &C,
    coefficients: &[Vec<C>],
    order: usize,
    max_source_len: usize,
    lower: bool,
    cancellation: &CancellationToken,
) -> Result<Option<Vec<FixedRow>>> {
    let bits = p.bits;
    let n = exact.len();
    let Some(c) = Complex::<L>::from_mpfr(center.re.as_raw(), center.im.as_raw()) else {
        return Ok(None);
    };
    let stored = |z: &C| {
        let b = Ball::<L> {
            c: Complex::from_mpfr(z.re.as_raw(), z.im.as_raw())?,
            r: [Mag::ZERO; 2],
        };
        b.guarded().then_some(b)
    };
    // The suffix of P from power `start`, exact, and the derivative weights
    // `(j + 1) P_{j+1}` from the same power, as balls: a source coefficient
    // of power `i < max_source_len` meets the powers `j >= N - i`.
    let start = order.saturating_sub(max_source_len.max(1) - 1);
    let mut solution = Vec::with_capacity((order + 1 - start) * n);
    for power in &coefficients[start..=order] {
        for z in power {
            let Some(b) = stored(z) else {
                return Ok(None);
            };
            solution.push((b.c, b.norms()));
        }
    }
    let mut derivative = Vec::with_capacity((order - start) * n);
    for j in start..order {
        for &(value, _) in &solution[(j + 1 - start) * n..(j + 2 - start) * n] {
            let b = Ball::<L>::of_multiple::<A>(&value, j as u64 + 1);
            if !b.guarded() {
                return Ok(None);
            }
            derivative.push((b.c, b.norms()));
        }
    }
    let translate = |a: &[ComplexBall]| -> Option<Vec<Ball<L>>> {
        let mut v = a
            .iter()
            .map(Ball::of_complex_ball)
            .collect::<Option<Vec<_>>>()?;
        fixed_ball::shift::<L, A>(&mut v, &c, bits)?;
        Some(v)
    };
    let to_balls = |a: &[Ball<L>]| -> Option<Vec<ComplexBall>> {
        a.iter().map(|b| b.to_complex_ball(bits)).collect()
    };
    let mut rows = Vec::with_capacity(n);
    for (index, (row, source)) in exact.iter().zip(balls).enumerate() {
        cancellation.check()?;
        let Some(expanded) = translate(&source.denominator) else {
            return Ok(None);
        };
        let Some(factors) = source
            .factors
            .iter()
            .map(|a| translate(a))
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(None);
        };
        let Some(entries) = source
            .entries
            .iter()
            .map(|a| translate(a))
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(None);
        };
        let length = entries
            .iter()
            .map(Vec::len)
            .fold(expanded.len(), usize::max);
        // One sum per power below the longest translated polynomial of the
        // row: a term `i + j - N` has `i` below that length and `j <= N`.
        let mut tail = vec![BallSum::<A>::default(); length];
        // `+ D_i (j + 1) P_{j+1}` for derivative powers `j` up to `N - 1`.
        for (i, a) in expanded.iter().enumerate() {
            let norms = a.norms();
            for j in start.max(order.saturating_sub(i))..order {
                let (w, w_norms) = &derivative[(j - start) * n + index];
                tail[i + j - order].add(&a.c, norms, w, *w_norms, false);
            }
        }
        // `- A_i P_j` for the entry's column and powers `j` up to `N`.
        for ((column, _), polynomial) in row.entries.iter().zip(&entries) {
            for (i, a) in polynomial.iter().enumerate() {
                let norms = a.norms();
                for j in start.max(order.saturating_sub(i))..=order {
                    let (b, b_norms) = &solution[(j - start) * n + column];
                    tail[i + j - order].add(&a.c, norms, b, *b_norms, true);
                }
            }
        }
        let mut tail_upper = Vec::with_capacity(length);
        let mut tail_lower = Vec::with_capacity(if lower { length } else { 0 });
        for sum in &tail {
            let Some(upper) = sum.upper::<L>().to_mpfr(bits) else {
                return Ok(None);
            };
            tail_upper.push(Float::from_raw(upper));
            if lower {
                let Some(value) = sum.lower::<L>(MAJORANT_BITS) else {
                    return Ok(None);
                };
                tail_lower.push(Float::from_raw(value));
            }
        }
        let (Some(expanded), Some(factors), Some(entries)) = (
            to_balls(&expanded),
            factors
                .iter()
                .map(|a| to_balls(a))
                .collect::<Option<Vec<_>>>(),
            entries
                .iter()
                .map(|a| to_balls(a))
                .collect::<Option<Vec<_>>>(),
        ) else {
            return Ok(None);
        };
        rows.push(FixedRow {
            expanded,
            factors,
            entries,
            tail_upper,
            tail_lower,
        });
    }
    Ok(Some(rows))
}
