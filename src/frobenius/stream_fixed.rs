//! The streamed digest's sums over real orders in fixed-width arithmetic
//! ([`crate::numeric::fixed`]).
//!
//! The real recurrence ([`super::super::recurrence`]) hands every order of a
//! real column over as exact fixed-width values ([`RealRows`]), rounded at
//! the basis precision `p` (`L = ceil(p / 64)` limbs). A digest request
//! evaluated at precision `q` (`M = ceil(q / 64)` limbs, `L <= M <= 16`)
//! keeps its per-component sums in [`Acc`] registers of `M + 2` limbs
//! instead of MPFR registers:
//!
//! - a point request adds `t v_i` to component `i`, where `t = z^(lambda +
//!   k) log(z)^l` is the request's MPFR term power at `q` bits and `v_i` the
//!   real coefficient: two real products, one per part of `t`;
//! - a source-defect request adds `f a_i` and `f b_i` to its solution and
//!   `theta` sums (`f = z^lambda z^k log(z)^l`), where `b_i = round((lambda
//!   + k) a_i + (l + 1) a_{l+1,i})` is one rounding of its two exact
//!   products at `q` bits (MPFR rounds the product and the sum), and `s
//!   |a_i|`, `s |b_i|` to its no-cancellation majorants (`s = r^k lr^l`),
//!   which a read multiplies by the column's weight `w` once.
//!
//! Each register is rounded once, to nearest at `q` bits, when it is read.
//! A sum of `T` products then has the module's bound `(1 + (1 + u)(M + 1) T
//! 2^-62) u Σ |t|₁ |v|` (`u = 2^-q`, one-norm for the complex sums), at most
//! `2u Σ |t|₁ |v|` within [`MAX_SUM_WORK`]; the MPFR registers round every
//! product and every partial sum, about `(T + 1) u Σ |t|₁ |v|`. The
//! majorants sum nonnegative terms and are read as `round(round(Σ s |a|) w)`
//! where the MPFR registers accumulate `round(round(round(s |a|) w) + ...)`:
//! the same quantity within a few units of `q` bits, relative, and it only
//! scales the rounding noise that the defect check allows
//! ([`super::super::defect::defect_rows`]).
//!
//! A sum that no nonzero product reaches is an exact zero, as in MPFR. The
//! readers of these sums are those of the streamed bases (the matching's
//! solves and comparisons, the source-defect check), which already read
//! fixed-width coefficients.
//!
//! Fallback, term by term: a term whose scalars have no exact `M`-limb form
//! inside [`MAX_OPERAND_EXPONENT`] (a complex `lambda + k` or an infinite
//! majorant scale for a defect), whose `b` would leave that range, or that
//! would take a register past [`MAX_SUM_WORK`] products, goes to the
//! request's MPFR registers from the coefficients converted to MPFR values,
//! as in the MPFR digest; a read adds both parts. A request narrower than
//! the basis (`M < L`), outside 2 to 16 limbs, or a defect column whose
//! weight is not finite takes the MPFR registers for every term.

use super::*;
use crate::numeric::fixed::{Acc, MAX_OPERAND_EXPONENT, MAX_SUM_WORK, Real, ZERO};

/// Run `$body` with the constants `$m` (limbs) and `$a` (register limbs,
/// `$m + 2`) for a width of 2 to 16 limbs, or `$other`.
macro_rules! with_width {
    ($limbs:expr, ($m:ident, $a:ident) => $body:expr, _ => $other:expr) => {
        match $limbs {
            2 => { const $m: usize = 2; const $a: usize = 4; $body }
            3 => { const $m: usize = 3; const $a: usize = 5; $body }
            4 => { const $m: usize = 4; const $a: usize = 6; $body }
            5 => { const $m: usize = 5; const $a: usize = 7; $body }
            6 => { const $m: usize = 6; const $a: usize = 8; $body }
            7 => { const $m: usize = 7; const $a: usize = 9; $body }
            8 => { const $m: usize = 8; const $a: usize = 10; $body }
            9 => { const $m: usize = 9; const $a: usize = 11; $body }
            10 => { const $m: usize = 10; const $a: usize = 12; $body }
            11 => { const $m: usize = 11; const $a: usize = 13; $body }
            12 => { const $m: usize = 12; const $a: usize = 14; $body }
            13 => { const $m: usize = 13; const $a: usize = 15; $body }
            14 => { const $m: usize = 14; const $a: usize = 16; $body }
            15 => { const $m: usize = 15; const $a: usize = 17; $body }
            16 => { const $m: usize = 16; const $a: usize = 18; $body }
            _ => $other,
        }
    };
}

/// One order of a real column as exact fixed-width values: `logs` rows of
/// `n` values, each `limbs` significand words (least significant first),
/// its exponent and its sign mask, as [`Real`] holds them. Every value is
/// rounded at `bits` and converts to an MPFR number of that precision
/// exactly, inside MPFR's exponent range and [`MAX_OPERAND_EXPONENT`].
pub(crate) struct RealRows<'a> {
    limbs: usize,
    bits: u32,
    n: usize,
    logs: usize,
    words: &'a [u64],
}

impl<'a> RealRows<'a> {
    /// The rows of `words`, whose values must satisfy the type's conditions.
    pub(crate) fn new(limbs: usize, bits: u32, n: usize, logs: usize, words: &'a [u64]) -> Self {
        assert!((2..=16).contains(&limbs) && (bits as usize).div_ceil(64) == limbs);
        assert_eq!(words.len(), logs * n * (limbs + 2));
        Self {
            limbs,
            bits,
            n,
            logs,
            words,
        }
    }

    pub(crate) fn limbs(&self) -> usize {
        self.limbs
    }

    pub(crate) fn bits(&self) -> u32 {
        self.bits
    }

    pub(crate) fn n(&self) -> usize {
        self.n
    }

    pub(crate) fn logs(&self) -> usize {
        self.logs
    }

    pub(crate) fn words(&self) -> &'a [u64] {
        self.words
    }

    #[inline]
    fn offset(&self, l: usize, i: usize) -> usize {
        (l * self.n + i) * (self.limbs + 2)
    }

    /// Whether value `(l, i)` is zero.
    #[inline]
    pub(crate) fn is_zero(&self, l: usize, i: usize) -> bool {
        self.words[self.offset(l, i) + self.limbs] == ZERO as u64
    }

    /// Value `(l, i)` at `M >= limbs` limbs, exactly.
    #[inline]
    fn value<const M: usize>(&self, l: usize, i: usize) -> Real<M> {
        let at = self.offset(l, i);
        let limbs = self.limbs;
        debug_assert!(limbs <= M);
        let mut m = [0u64; M];
        m[M - limbs..].copy_from_slice(&self.words[at..at + limbs]);
        Real {
            m,
            e: self.words[at + limbs] as i64,
            neg: self.words[at + limbs + 1],
        }
    }

    /// Value `(l, i)` as an MPFR number of precision `bits`, exactly.
    pub(crate) fn complex(&self, l: usize, i: usize) -> C {
        let bits = self.bits;
        let re = with_width!(self.limbs, (M, _A) => self.value::<M>(l, i).to_mpfr(bits),
            _ => unreachable!("a real row has 2 to 16 limbs"));
        C::new(Float::from_raw(re), Precision { bits }.real(0))
    }

    /// Every value as MPFR numbers of precision `bits`, exactly.
    pub(crate) fn to_complex(&self) -> Vec<Vec<C>> {
        (0..self.logs)
            .map(|l| (0..self.n).map(|i| self.complex(l, i)).collect())
            .collect()
    }
}

/// An order kept in [`RealRows`] form: its log count and words.
pub(super) struct RealOrder {
    pub(super) limbs: usize,
    pub(super) bits: u32,
    pub(super) logs: usize,
    pub(super) words: Vec<u64>,
}

impl RealOrder {
    pub(super) fn rows(&self, n: usize) -> RealRows<'_> {
        RealRows::new(self.limbs, self.bits, n, self.logs, &self.words)
    }
}

fn in_range<const M: usize>(x: &Real<M>) -> bool {
    x.is_zero() || x.e.unsigned_abs() <= MAX_OPERAND_EXPONENT as u64
}

/// `x` at `M` limbs, exactly and inside [`MAX_OPERAND_EXPONENT`].
fn real_of<const M: usize>(x: &Float) -> Option<Real<M>> {
    let value = Real::<M>::from_mpfr(x.as_raw())?;
    in_range(&value).then_some(value)
}

/// A positive integer exactly.
fn integer<const M: usize>(v: u64) -> Real<M> {
    debug_assert!(v > 0);
    let shift = v.leading_zeros();
    let mut m = [0u64; M];
    m[M - 1] = v << shift;
    Real {
        m,
        e: 64 - i64::from(shift),
        neg: 0,
    }
}

fn magnitude<const M: usize>(x: &Real<M>) -> Real<M> {
    Real { neg: 0, ..*x }
}

/// The register rounded at `bits`, as an MPFR number.
fn read<const M: usize, const A: usize>(sum: &Acc<A>, bits: u32) -> Result<Float> {
    let value: Real<M> = sum.round(bits);
    if !value.fits(bits) {
        return Err(Error::Numerical(
            "a streamed Frobenius sum left the exponent range".into(),
        ));
    }
    Ok(Float::from_raw(value.to_mpfr(bits)))
}

/// The fixed-width sums of one column of a point request.
pub(super) trait PointLane {
    /// Add `t · rows[l][i]` to component `i` of the low sums, or of the high
    /// ones. `false`, with nothing added, when `t` has no exact form at the
    /// request's width inside the operand range or a register is full.
    fn add(&mut self, high: bool, t: &C, rows: &RealRows<'_>, l: usize) -> bool;
    /// Component `i` of the low or high sums, rounded at the request's
    /// precision.
    fn get(&self, high: bool, i: usize) -> Result<C>;
}

struct PointRegisters<const M: usize, const A: usize> {
    bits: u32,
    n: usize,
    /// Low and high sums: per component, the real and imaginary registers.
    sums: [Vec<[Acc<A>; 2]>; 2],
    terms: [u128; 2],
}

/// The point sums of a request at `bits` over rows of `limbs` limbs, or
/// `None` when the fixed form does not apply.
pub(super) fn point_lane(bits: u32, n: usize, limbs: usize) -> Option<Box<dyn PointLane>> {
    let width = (bits as usize).div_ceil(64);
    crate::path_ledger::count(if limbs <= width && (2..=16).contains(&width) {
        crate::path_ledger::Path::LaneFixed
    } else {
        crate::path_ledger::Path::LaneMpfr
    });
    if limbs > width {
        return None;
    }
    with_width!(width, (M, A) => Some(Box::new(PointRegisters::<M, A> {
        bits,
        n,
        sums: [Vec::new(), Vec::new()],
        terms: [0; 2],
    }) as Box<dyn PointLane>), _ => None)
}

impl<const M: usize, const A: usize> PointLane for PointRegisters<M, A> {
    fn add(&mut self, high: bool, t: &C, rows: &RealRows<'_>, l: usize) -> bool {
        let h = usize::from(high);
        debug_assert!(rows.limbs <= M && rows.n == self.n);
        let (Some(re), Some(im)) = (real_of::<M>(&t.re), real_of::<M>(&t.im)) else {
            return false;
        };
        if (M as u128 + 1) * (self.terms[h] + 1) > MAX_SUM_WORK {
            return false;
        }
        self.terms[h] += 1;
        let sums = &mut self.sums[h];
        if sums.is_empty() {
            *sums = vec![[Acc::default(); 2]; self.n];
        }
        for (i, sum) in sums.iter_mut().enumerate() {
            if rows.is_zero(l, i) {
                continue;
            }
            let v = rows.value::<M>(l, i);
            sum[0].add_product(&re, &v, false);
            sum[1].add_product(&im, &v, false);
        }
        true
    }

    fn get(&self, high: bool, i: usize) -> Result<C> {
        let bits = self.bits;
        match self.sums[usize::from(high)].get(i) {
            Some(sum) => Ok(C::new(read::<M, A>(&sum[0], bits)?, read::<M, A>(&sum[1], bits)?)),
            None => Ok(Precision { bits }.zero()),
        }
    }
}

/// The fixed-width sums of one column of a source-defect request.
pub(super) trait DefectLane {
    /// Add log row `l` of one order: `f a` and `f b` to the solution and
    /// `theta` sums, `s |a|` and `s |b|` to the majorant sums, with `b =
    /// round(shift a + (l + 1) a_{l+1})`. `false`, with nothing added, when
    /// a scalar has no exact form at the request's width inside the operand
    /// range (a complex `shift`), a `b` leaves that range, or a register is
    /// full.
    fn add(&mut self, factor: &C, size: &Float, shift: &C, rows: &RealRows<'_>, l: usize) -> bool;
    /// Component `i` of the solution sums.
    fn y(&self, i: usize) -> Result<C>;
    /// Component `i` of the `theta` sums.
    fn theta(&self, i: usize) -> Result<C>;
    /// Component `i` of the majorant sums `Σ s |a|` and `Σ s |b|`, before
    /// the column's weight.
    fn majorants(&self, i: usize) -> Result<(Float, Float)>;
}

struct DefectRegisters<const M: usize, const A: usize> {
    bits: u32,
    n: usize,
    /// Per component: solution re and im, `theta` re and im, the two
    /// majorants.
    sums: Vec<[Acc<A>; 6]>,
    /// The `b` of the row being added.
    b: Vec<Real<M>>,
    terms: u128,
}

/// The source-defect sums of a request at `bits` over rows of `limbs`
/// limbs, or `None` when the fixed form does not apply.
pub(super) fn defect_lane(bits: u32, n: usize, limbs: usize) -> Option<Box<dyn DefectLane>> {
    let width = (bits as usize).div_ceil(64);
    crate::path_ledger::count(if limbs <= width && (2..=16).contains(&width) {
        crate::path_ledger::Path::LaneFixed
    } else {
        crate::path_ledger::Path::LaneMpfr
    });
    if limbs > width {
        return None;
    }
    with_width!(width, (M, A) => Some(Box::new(DefectRegisters::<M, A> {
        bits,
        n,
        sums: Vec::new(),
        b: vec![Real::ZERO; n],
        terms: 0,
    }) as Box<dyn DefectLane>), _ => None)
}

impl<const M: usize, const A: usize> DefectLane for DefectRegisters<M, A> {
    fn add(&mut self, factor: &C, size: &Float, shift: &C, rows: &RealRows<'_>, l: usize) -> bool {
        debug_assert!(rows.limbs <= M && rows.n == self.n);
        if !shift.im.is_zero() {
            return false;
        }
        let (Some(f_re), Some(f_im), Some(s), Some(shift)) = (
            real_of::<M>(&factor.re),
            real_of::<M>(&factor.im),
            real_of::<M>(size),
            real_of::<M>(&shift.re),
        ) else {
            return false;
        };
        if (M as u128 + 1) * (self.terms + 1) > MAX_SUM_WORK {
            return false;
        }
        let bits = self.bits;
        let weight = integer::<M>(l as u64 + 1);
        let next = l + 1 < rows.logs;
        for i in 0..self.n {
            let mut sum = Acc::<A>::default();
            if !rows.is_zero(l, i) {
                sum.add_product(&shift, &rows.value::<M>(l, i), false);
            }
            if next && !rows.is_zero(l + 1, i) {
                sum.add_product(&weight, &rows.value::<M>(l + 1, i), false);
            }
            let b: Real<M> = sum.round(bits);
            if !in_range(&b) {
                return false;
            }
            self.b[i] = b;
        }
        self.terms += 1;
        if self.sums.is_empty() {
            self.sums = vec![[Acc::default(); 6]; self.n];
        }
        for (i, sum) in self.sums.iter_mut().enumerate() {
            if !rows.is_zero(l, i) {
                let a = rows.value::<M>(l, i);
                sum[0].add_product(&f_re, &a, false);
                sum[1].add_product(&f_im, &a, false);
                sum[4].add_product(&s, &magnitude(&a), false);
            }
            let b = &self.b[i];
            if !b.is_zero() {
                sum[2].add_product(&f_re, b, false);
                sum[3].add_product(&f_im, b, false);
                sum[5].add_product(&s, &magnitude(b), false);
            }
        }
        true
    }

    fn y(&self, i: usize) -> Result<C> {
        self.pair(i, 0)
    }

    fn theta(&self, i: usize) -> Result<C> {
        self.pair(i, 2)
    }

    fn majorants(&self, i: usize) -> Result<(Float, Float)> {
        let bits = self.bits;
        match self.sums.get(i) {
            Some(sum) => Ok((read::<M, A>(&sum[4], bits)?, read::<M, A>(&sum[5], bits)?)),
            None => Ok((Precision { bits }.real(0), Precision { bits }.real(0))),
        }
    }
}

impl<const M: usize, const A: usize> DefectRegisters<M, A> {
    fn pair(&self, i: usize, at: usize) -> Result<C> {
        let bits = self.bits;
        match self.sums.get(i) {
            Some(sum) => Ok(C::new(read::<M, A>(&sum[at], bits)?, read::<M, A>(&sum[at + 1], bits)?)),
            None => Ok(Precision { bits }.zero()),
        }
    }
}

#[cfg(test)]
#[path = "stream_fixed_tests.rs"]
pub(crate) mod tests;
