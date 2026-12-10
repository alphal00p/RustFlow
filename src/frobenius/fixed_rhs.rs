//! The right-hand sides of the numerical Frobenius recurrence in fixed-width
//! arithmetic ([`crate::numeric::fixed`]).
//!
//! Each right-hand side entry of order `k` and logarithm `l` is the sum, over
//! the row's numerator terms of power `j <= k`, of `a_j · c_{k-j}` (the row
//! coefficient times a stored coefficient of an earlier order), minus the
//! sum, over the denominator terms, of `b_j · d` with the derivative term
//! `d = (exponent + k - j) c_{k-j, l} + (l + 1) c_{k-j, l+1}`. These are the
//! products and operands of [`super::numerical_polynomial_rhs`]: the
//! derivative terms are still formed and rounded in MPFR, and only the sums
//! of products change. Each sum is accumulated in an `(L + 2)`-limb register
//! and rounded once to the working precision, so with `T` real products its
//! one-norm error is at most `(1 + (1 + u)(L + 1) T 2^-62) u Σ |a|₁ |b|₁`,
//! `u = 2^-p` (see the module). The MPFR registers round every product and every partial
//! sum, a bound of about `(T + 1) u Σ |a|₁ |b|₁`; the values differ from them
//! in the last bits but are never less accurate.
//!
//! A sum of exact products keeps what MPFR's rounded products can cancel:
//! `-7 - 3 · round(-7/3)` is an exact zero in the MPFR registers, where the
//! rounded product is `-7`, and a nonzero below the rounding here. So only
//! domains none of whose readers decides by an exact zero use it (the
//! domain's `fixed_sums`): the streamed bases and the full bases of the
//! ordinary flow, whose every decision on a coefficient is a magnitude test
//! against a tolerance, a check at the working precision or a comparison
//! with a refined basis. A strict domain decides log truncation and resonant
//! closure by exact zeros, and a basis read by the sealed endpoint
//! projection has its divergent buckets skipped only when they are exactly
//! empty: both keep the MPFR registers. Exact zeros among the stored
//! coefficients are skipped as before, and an entry without products is an
//! exact positive zero.
//!
//! `None` sends the caller to the MPFR registers: a width outside 2 to 16
//! limbs, an operand that is not finite, is wider than the working limbs or
//! has an exponent beyond [`MAX_OPERAND_EXPONENT`] in magnitude (exponents
//! are unchecked `i64` sums, and zero is stored as `i64::MIN`), rows whose
//! sums could exceed [`MAX_SUM_WORK`], or a sum outside MPFR's exponent
//! range. Every sum starts from operands converted from MPFR, so no chain of
//! fixed-width sums is longer than one.

use super::*;
use crate::numeric::fixed::{Complex, ComplexAcc, MAX_OPERAND_EXPONENT, MAX_SUM_WORK};

/// One polynomial row's nonzero terms of positive power at `L` limbs, in the
/// order of [`SparseRow`].
struct Row<const L: usize> {
    entries: Vec<(usize, Vec<(usize, Complex<L>)>)>,
    denominator: Vec<(usize, Complex<L>)>,
}

/// The rows of one evaluation converted once, at the width of its precision.
pub(super) struct Rows<const L: usize> {
    rows: Vec<Row<L>>,
    /// The highest power any row reads.
    depth: usize,
}

/// `value` exactly at `L` limbs, or `None` when it does not fit or a part's
/// exponent exceeds [`MAX_OPERAND_EXPONENT`] in magnitude.
fn convert<const L: usize>(value: &C) -> Option<Complex<L>> {
    Complex::from_mpfr(value.re.as_raw(), value.im.as_raw()).filter(|z| {
        [&z.re, &z.im]
            .into_iter()
            .all(|x| x.is_zero() || x.e.unsigned_abs() <= MAX_OPERAND_EXPONENT as u64)
    })
}

impl<const L: usize> Rows<L> {
    fn new(rows: &[SparseRow]) -> Option<Self> {
        let terms = |terms: &[(usize, C)]| -> Option<Vec<(usize, Complex<L>)>> {
            terms
                .iter()
                .map(|(j, value)| Some((*j, convert(value)?)))
                .collect()
        };
        let mut depth = 0;
        let mut converted = Vec::with_capacity(rows.len());
        for row in rows {
            let mut entries = Vec::with_capacity(row.entries.len());
            for (column, powers) in &row.entries {
                depth = depth.max(powers.last().map_or(0, |(j, _)| *j));
                entries.push((*column, terms(powers)?));
            }
            depth = depth.max(row.denominator.last().map_or(0, |(j, _)| *j));
            // A sum takes at most every numerator and denominator term of
            // its row once, two real products per register each.
            let terms_per_sum = row
                .entries
                .iter()
                .map(|(_, powers)| powers.len())
                .sum::<usize>()
                + row.denominator.len();
            if 2 * (L as u128 + 1) * terms_per_sum as u128 > MAX_SUM_WORK {
                return None;
            }
            converted.push(Row {
                entries,
                denominator: terms(&row.denominator)?,
            });
        }
        Some(Self {
            rows: converted,
            depth,
        })
    }

    /// [`super::numerical_polynomial_rhs`] with fixed-width sums; `A = L + 2`.
    #[allow(clippy::too_many_arguments)]
    fn rhs<const A: usize>(
        &self,
        p: Precision,
        coefficients: &[Vec<Vec<C>>],
        k: usize,
        exponent: &C,
        n: usize,
        logs: usize,
    ) -> Option<Vec<Vec<C>>> {
        let bits = p.bits;
        // The stored coefficients of orders `k - j`, `1 <= j <= depth`,
        // converted when first read: slot `(j - 1, l, column)`.
        let depth = self.depth.min(k);
        let slot = |j: usize, l: usize, column: usize| ((j - 1) * logs + l) * n + column;
        let mut previous = vec![Complex::<L>::ZERO; depth * logs * n];
        let mut converted = vec![false; depth * logs * n];
        let mut weights: Vec<Option<C>> = vec![None; k + 1];
        let mut sums = vec![ComplexAcc::<A>::default(); logs];
        let mut rhs = vec![Vec::with_capacity(n); logs];
        for (i, row) in self.rows.iter().enumerate() {
            for sum in &mut sums {
                sum.clear();
            }
            for (column, terms) in &row.entries {
                for (j, value) in terms {
                    let j = *j;
                    if j > k {
                        break;
                    }
                    for (l, order) in coefficients[k - j].iter().enumerate() {
                        let s = slot(j, l, *column);
                        if !converted[s] {
                            previous[s] = convert(&order[*column])?;
                            converted[s] = true;
                        }
                        let c = &previous[s];
                        if !(c.re.is_zero() && c.im.is_zero()) {
                            sums[l].mul_add(value, c, false);
                        }
                    }
                }
            }
            for (j, value) in &row.denominator {
                let j = *j;
                if j > k {
                    break;
                }
                let order = &coefficients[k - j];
                let weight =
                    weights[j].get_or_insert_with(|| p.add(exponent, &p.i((k - j) as i64)));
                for (l, previous_row) in order.iter().enumerate() {
                    let mut derivative = p.mul(weight, &previous_row[i]);
                    if let Some(next_log) = order.get(l + 1) {
                        derivative = p.add(&derivative, &p.scale(&next_log[i], (l + 1) as i64, 1));
                    }
                    sums[l].mul_add(value, &convert(&derivative)?, true);
                }
            }
            for (destination, sum) in rhs.iter_mut().zip(&sums) {
                let value: Complex<L> = sum.round(bits);
                if !value.fits(bits) {
                    return None;
                }
                destination.push(C::new(
                    Float::from_raw(value.re.to_mpfr(bits)),
                    Float::from_raw(value.im.to_mpfr(bits)),
                ));
            }
        }
        // Rows beyond the system's (none in a well-formed recurrence) stay zero.
        for destination in &mut rhs {
            destination.resize(n, p.zero());
        }
        Some(rhs)
    }
}

macro_rules! widths {
    ($($v:ident => $l:literal, $a:literal),*) => {
        /// [`Rows`] at the width of the evaluation's precision.
        pub(super) enum FixedRows {
            $($v(Rows<$l>),)*
        }

        impl FixedRows {
            /// The rows at `ceil(p / 64)` limbs, or `None` when that width is
            /// outside 2 to 16 limbs or a coefficient does not convert.
            pub(super) fn new(p: Precision, rows: &[SparseRow]) -> Option<Self> {
                match (p.bits as usize).div_ceil(64) {
                    $($l => Rows::<$l>::new(rows).map(Self::$v),)*
                    _ => None,
                }
            }

            /// The right-hand side of order `k`, or `None` for the MPFR
            /// registers (see the module).
            pub(super) fn rhs(
                &self,
                p: Precision,
                coefficients: &[Vec<Vec<C>>],
                k: usize,
                exponent: &C,
                n: usize,
                logs: usize,
            ) -> Option<Vec<Vec<C>>> {
                match self {
                    $(Self::$v(rows) => rows.rhs::<$a>(p, coefficients, k, exponent, n, logs),)*
                }
            }
        }
    };
}

widths!(L2 => 2, 4, L3 => 3, 5, L4 => 4, 6, L5 => 5, 7, L6 => 6, 8, L7 => 7, 9, L8 => 8, 10,
    L9 => 9, 11, L10 => 10, 12, L11 => 11, 13, L12 => 12, 14, L13 => 13, 15, L14 => 14, 16,
    L15 => 15, 17, L16 => 16, 18);

#[cfg(test)]
#[path = "fixed_rhs_tests.rs"]
mod tests;
