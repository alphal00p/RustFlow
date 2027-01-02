//! A coupled block solved in eight lanes at once.
//!
//! The lanes differ in the values of the samples only, so their equations are
//! factorised together with the same exchanges of rows. The corrections are integers
//! of 51 bits in units of their function, and solution and residual are long numbers in
//! fixed point: every product is exact, and a correction is added to the solution and
//! taken from the residual as the same number. The factors decide how fast this
//! converges and not what it converges to.
//!
//! Real equations only. [`Batch::solve`] gives `None` for everything it does not do, and
//! for every doubt; then the lanes are solved one after the other by [`super::solver`].
use super::SampleValues;
use super::arithmetic::Words;
use super::grid::Grid;
use super::solver::{Block, LEAST_GAIN, MAX_CORRECTIONS, Vector};
use std::arch::x86_64::*;

/// Lanes of one vector.
pub(super) const LANES: usize = 8;
const LIMB: usize = 52;
const MASK: u64 = (1 << LIMB) - 1;
/// Bits of a correction below the largest one of its function.
const SHORT: i32 = 50;
/// Bits that sums of products need above their largest term.
const ROOM: i32 = 12;
/// Exponent that stands for zero.
const NOTHING: i32 = -100_000;
/// Columns that a factorisation finishes before it changes those to their right.
const PANEL: usize = 32;
/// Terms of one sum, for which the accumulators have the room.
const MOST_TERMS: usize = 500;
/// Largest number of equations here: 1 GiB of factors.
const MOST_UNKNOWNS: usize = 4096;

/// One number in every lane.
#[repr(C, align(64))]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Eight(pub(super) [f64; LANES]);

#[repr(C, align(64))]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Whole([u64; LANES]);

/// The proof that the processor has the instructions.
#[derive(Clone, Copy, Debug)]
pub(super) struct Batch(());

/// Equations of one block in eight lanes.
pub(super) struct Equations<'a> {
    pub(super) block: &'a Block,
    pub(super) grid: &'a Grid,
    pub(super) samples: &'a [&'a SampleValues],
    /// The lanes of the samples that are solved here, and their number there.
    pub(super) lane: [usize; LANES],
    pub(super) lanes: usize,
    pub(super) bits: u32,
}

/// Factors with row exchanges, the same for all lanes.
pub(super) struct Factors {
    size: usize,
    matrix: Vec<Eight>,
    /// One over the diagonal.
    inverse: Vec<Eight>,
    /// Row `i` of the factors is row `order[i]` of the equations.
    order: Vec<usize>,
    /// Row `i` of the equations was multiplied by `2^-scales[i]`.
    pub(super) scales: Vec<i32>,
    /// The factors with twice the digits, instead of `matrix` and `inverse`.
    double: Option<Double>,
}

/// A number in every lane as the sum of two.
type Pair = [Eight; 2];

struct Double {
    matrix: Vec<Pair>,
    inverse: Vec<Pair>,
}

/// The solution of a block, `[(node - 1) * functions + function]` by lane.
pub(super) struct Solved {
    pub(super) factors: Factors,
    pub(super) values: Vec<Vector>,
    pub(super) corrections: usize,
}

/// The matrix of the derivative in fixed point, for all blocks of a cell.
pub(super) struct Derivative {
    limbs: usize,
    nodes: usize,
    /// Of `D_ij + 2^(top bit)`, `[(i * nodes + j) * limbs + limb]`.
    numbers: Vec<u64>,
    /// Exponent of the largest entry of every row, without the start.
    tops: Vec<i32>,
    /// Sums over `j >= 1` of the numbers, times half a unit of the corrections.
    sums: Vec<u64>,
}

macro_rules! by_limbs {
    ($limbs:expr, $self:ident . $f:ident ( $($argument:expr),* $(,)? )) => {
        match $limbs {
            3 => $self.$f::<3, 4>($($argument),*),
            4 => $self.$f::<4, 5>($($argument),*),
            5 => $self.$f::<5, 6>($($argument),*),
            6 => $self.$f::<6, 7>($($argument),*),
            7 => $self.$f::<7, 8>($($argument),*),
            _ => None,
        }
    };
}

/// Limbs with which sums are good to more than the working bits, or 0.
fn limbs_for(bits: u32) -> usize {
    let limbs = (bits as usize + 46).div_ceil(LIMB).max(3);
    if limbs <= 7 { limbs } else { 0 }
}

/// 64 bits of a number from bit `at` on.
#[inline(always)]
fn bits_at(mantissa: &[u64], at: i64) -> u64 {
    let (word, shift) = (at.div_euclid(64), at.rem_euclid(64) as u32);
    let part = |word: i64| {
        let word = usize::try_from(word).ok();
        word.and_then(|word| mantissa.get(word)).map_or(0, |&w| w)
    };
    (part(word) >> shift) | ((part(word + 1) << 1) << (63 - shift))
}

/// `value * 2^place` cut to an integer, as limbs of a number in two's complement.
#[inline(always)]
fn fixed(words: &Words, index: usize, place: i32, mut out: impl FnMut(usize, u64), limbs: usize) {
    if words.is_zero(index) {
        return (0..limbs).for_each(|limb| out(limb, 0));
    }
    let mantissa = words.mantissa(index);
    let low = 64 * mantissa.len() as i64 - i64::from(words.exponent(index)) - i64::from(place);
    let negative = words.is_negative(index);
    let mut carry = u64::from(negative);
    for limb in 0..limbs {
        let mut part = bits_at(mantissa, low + (LIMB * limb) as i64) & MASK;
        if negative {
            part = (part ^ MASK) + carry;
            carry = part >> LIMB;
            part &= MASK;
        }
        out(limb, part);
    }
}

/// Store the number of `limbs` limbs in two's complement, the highest one with its
/// sign, times `2^-place`.
fn store(limbs: &[u64], place: i32, target: &mut Words, index: usize) {
    let negative = (limbs[limbs.len() - 1] as i64) < 0;
    let mut words = [0_u64; 9];
    let mut carry = u64::from(negative);
    for (limb, &part) in limbs.iter().enumerate() {
        let mut part = part & MASK;
        if negative {
            part = (part ^ MASK) + carry;
            carry = part >> LIMB;
            part &= MASK;
        }
        let (word, shift) = (limb * LIMB / 64, limb * LIMB % 64);
        words[word] |= part << shift;
        words[word + 1] |= (part >> 1) >> (63 - shift);
    }
    let Some(last) = words.iter().rposition(|&word| word != 0) else {
        return target.clear(index);
    };
    let length = 64 * (last as i64 + 1) - i64::from(words[last].leading_zeros());
    target.put(index, negative, length as i32 - place, |from_top| {
        bits_at(&words, length - 64 * (from_top as i64 + 1))
    });
}

impl Batch {
    /// Ask the processor.
    pub(super) fn detect() -> Option<Self> {
        (is_x86_feature_detected!("avx512f")
            && is_x86_feature_detected!("avx512dq")
            && is_x86_feature_detected!("avx512ifma"))
        .then_some(Self(()))
    }

    /// `None` if the sums would not be good enough.
    pub(super) fn derivative(self, grid: &Grid, bits: u32) -> Option<Derivative> {
        let (limbs, n) = (limbs_for(bits), grid.len());
        if limbs == 0 || n > MOST_TERMS {
            return None;
        }
        let mut result = Derivative {
            limbs,
            nodes: n,
            numbers: vec![0; n * n * limbs],
            tops: vec![NOTHING; n],
            sums: vec![0; n * (limbs + 1)],
        };
        for i in 1..n {
            let top = (1..n).map(|j| grid.derivative.exponent(i * n + j)).max()?;
            let top = top.max(NOTHING);
            result.tops[i] = top;
            let place = (LIMB * limbs) as i32 - ROOM - top;
            let mut sums = vec![0; limbs];
            for j in 1..n {
                let numbers = &mut result.numbers[(i * n + j) * limbs..][..limbs];
                let out = |limb: usize, part| numbers[limb] = part;
                fixed(&grid.derivative, i * n + j, place, out, limbs);
                numbers[limbs - 1] ^= 1 << (LIMB - 1);
                sums.iter_mut().zip(numbers).for_each(|(s, x)| *s += *x);
            }
            let row = &mut result.sums[i * (limbs + 1)..][..limbs + 1];
            for (limb, sum) in sums.into_iter().enumerate() {
                row[limb] += (sum & 1) << (LIMB - 1);
                row[limb + 1] += sum >> 1;
            }
        }
        Some(result)
    }

    /// Solve a block for the right-hand sides, one per lane.
    pub(super) fn solve(
        self,
        equations: &Equations<'_>,
        derivative: &Derivative,
        right: &[Vector],
    ) -> Option<Solved> {
        let block = equations.block;
        let real = equations.samples.iter().all(|sample| {
            sample.imaginary.as_ref().is_none_or(|words| {
                block.inside.iter().all(|&(_, _, entry)| {
                    let mut lanes = equations.lane.iter();
                    lanes.all(|lane| words.is_zero(entry * equations.lanes + lane))
                })
            })
        });
        let size = (derivative.nodes - 1) * block.components.len();
        if !real || size > MOST_UNKNOWNS || block.components.len() > MOST_TERMS {
            return None;
        }
        // SAFETY: the processor has the instructions, or `self` would not exist.
        let factors = unsafe { equations.factorise() }?;
        by_limbs!(
            derivative.limbs,
            self.correct(equations, derivative, right, factors)
        )
    }

    /// The factors for [`Self::solve_with`], under the conditions of [`Self::solve`], on demand
    /// with twice the digits of a number of 64 bits.
    pub(super) fn factors(
        self,
        equations: &Equations<'_>,
        derivative: &Derivative,
        double: bool,
    ) -> Option<Factors> {
        let size = (derivative.nodes - 1) * equations.block.components.len();
        let real = equations.samples.iter().all(|s| s.imaginary.is_none());
        if !real || size > MOST_UNKNOWNS || equations.block.components.len() > MOST_TERMS {
            return None;
        }
        // SAFETY: the processor has the instructions, or `self` would not exist.
        unsafe {
            if double {
                equations.factorise_double()
            } else {
                equations.factorise()
            }
        }
    }

    /// Solve a block with its factors, which come back with the solution.
    pub(super) fn solve_with(
        self,
        equations: &Equations<'_>,
        derivative: &Derivative,
        right: &[Vector],
        factors: Factors,
    ) -> Option<Solved> {
        by_limbs!(
            derivative.limbs,
            self.correct(equations, derivative, right, factors)
        )
    }

    fn correct<const L: usize, const R: usize>(
        self,
        equations: &Equations<'_>,
        derivative: &Derivative,
        right: &[Vector],
        factors: Factors,
    ) -> Option<Solved> {
        // SAFETY: as in `solve`.
        unsafe { equations.correct::<L, R>(derivative, right, factors) }
    }

    /// Solve for `count` right-hand sides in every lane, `[row * count + k]`, whose rows
    /// were already multiplied by the scales.
    pub(super) fn substitute(self, factors: &Factors, right: &mut Vec<Eight>, count: usize) {
        assert_eq!(right.len(), factors.size * count);
        let mut x = Vec::with_capacity(right.len());
        for &row in &factors.order {
            x.extend_from_slice(&right[row * count..(row + 1) * count]);
        }
        // SAFETY: as in `solve`.
        unsafe { factors.solve(&mut x, &mut vec![], count) };
        *right = x;
    }
}

#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn load(from: &Eight) -> __m512d {
    // SAFETY: 64 bytes on a multiple of 64.
    unsafe { _mm512_load_pd(from.0.as_ptr()) }
}

#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn keep(to: &mut Eight, value: __m512d) {
    // SAFETY: 64 bytes on a multiple of 64.
    unsafe { _mm512_store_pd(to.0.as_mut_ptr(), value) }
}

#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn load_whole(from: &Whole) -> __m512i {
    // SAFETY: 64 bytes on a multiple of 64.
    unsafe { _mm512_load_si512(from.0.as_ptr().cast()) }
}

#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn keep_whole(to: &mut Whole, value: __m512i) {
    // SAFETY: 64 bytes on a multiple of 64.
    unsafe { _mm512_store_si512(to.0.as_mut_ptr().cast(), value) }
}

/// Bring limbs back to 52 bits; the highest one keeps the sign.
#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn carry<const R: usize>(x: &mut [__m512i; R]) {
    let mask = _mm512_set1_epi64(MASK as i64);
    for limb in 0..R - 1 {
        x[limb + 1] = _mm512_add_epi64(x[limb + 1], _mm512_srai_epi64::<52>(x[limb]));
        x[limb] = _mm512_and_si512(x[limb], mask);
    }
}

/// `x / 2^by` rounded down, for a number after [`carry`] and `by >= 0`.
#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn lower<const R: usize>(mut x: [__m512i; R], by: __m512i) -> [__m512i; R] {
    let mask = _mm512_set1_epi64(MASK as i64);
    let sign = _mm512_srai_epi64::<63>(x[R - 1]);
    let fill = _mm512_and_si512(sign, mask);
    x[R - 1] = _mm512_and_si512(x[R - 1], mask);
    let by = _mm512_min_epi64(by, _mm512_set1_epi64((LIMB * R) as i64 + 51));
    // The quotient by 52 of numbers below 1024.
    let limbs = _mm512_srli_epi64::<16>(_mm512_mullo_epi64(by, _mm512_set1_epi64(1261)));
    let rest = _mm512_sub_epi64(by, _mm512_mullo_epi64(limbs, _mm512_set1_epi64(52)));
    let mut step = 1;
    while step <= R {
        let moved = _mm512_test_epi64_mask(limbs, _mm512_set1_epi64(step as i64));
        for limb in 0..R {
            let from = if limb + step < R {
                x[limb + step]
            } else {
                fill
            };
            x[limb] = _mm512_mask_mov_epi64(x[limb], moved, from);
        }
        step *= 2;
    }
    let up = _mm512_sub_epi64(_mm512_set1_epi64(52), rest);
    for limb in 0..R {
        let above = if limb + 1 < R { x[limb + 1] } else { fill };
        let low = _mm512_srlv_epi64(x[limb], rest);
        x[limb] = _mm512_and_si512(_mm512_or_si512(low, _mm512_sllv_epi64(above, up)), mask);
    }
    x[R - 1] = _mm512_or_si512(x[R - 1], _mm512_andnot_si512(mask, sign));
    x
}

/// Exponent `e` with `|x| < 2^e`, or [`NOTHING`].
#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn exponents(x: __m512d) -> [i32; LANES] {
    let mut all = Eight::default();
    keep(&mut all, _mm512_getexp_pd(x));
    all.0
        .map(|e| if e.is_finite() { e as i32 + 1 } else { NOTHING })
}

impl Equations<'_> {
    fn index(&self, entry: usize, lane: usize) -> usize {
        entry * self.lanes + self.lane[lane]
    }

    /// `None` for a vanishing pivot.
    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    /// Exponents of the largest entries of the rows.
    fn scales(&self) -> Option<Vec<i32>> {
        let (n, m) = (self.grid.len(), self.block.components.len());
        let size = (n - 1) * m;
        let derivative = &self.grid.derivative;
        let mut scales = Vec::with_capacity(size);
        for i in 1..n {
            let top = (1..n).map(|j| derivative.exponent(i * n + j)).max()?;
            scales.extend(std::iter::repeat_n(top, m));
            for &(row, _, entry) in &self.block.inside {
                let scale = &mut scales[(i - 1) * m + row];
                for lane in 0..LANES {
                    let exponent = self.samples[i - 1].real.exponent(self.index(entry, lane));
                    *scale = (*scale).max(exponent);
                }
            }
        }
        Some(scales)
    }

    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn factorise_double(&self) -> Option<Factors> {
        let (n, m) = (self.grid.len(), self.block.components.len());
        let size = (n - 1) * m;
        let derivative = &self.grid.derivative;
        let scales = self.scales()?;
        let mut matrix = vec![Pair::default(); size * size];
        for i in 1..n {
            for c in 0..m {
                let row = (i - 1) * m + c;
                for j in 1..n {
                    let value = pair(derivative, i * n + j, scales[row]);
                    matrix[row * size + (j - 1) * m + c] = value.map(|x| Eight([x; LANES]));
                }
            }
            for &(c, column, entry) in &self.block.inside {
                let row = (i - 1) * m + c;
                let place = &mut matrix[row * size + (i - 1) * m + column];
                for lane in 0..LANES {
                    let real = &self.samples[i - 1].real;
                    let entry = pair(real, self.index(entry, lane), scales[row]);
                    let (sum, rest) = two_sum(place[0].0[lane], -entry[0]);
                    place[0].0[lane] = sum;
                    place[1].0[lane] += rest - entry[1];
                }
            }
        }
        let mut factors = Factors {
            size,
            matrix: vec![],
            inverse: vec![],
            order: (0..size).collect(),
            scales,
            double: None,
        };
        factors.reduce_double(matrix).then_some(factors)
    }

    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn factorise(&self) -> Option<Factors> {
        let (n, m) = (self.grid.len(), self.block.components.len());
        let size = (n - 1) * m;
        let derivative = &self.grid.derivative;
        let scales = self.scales()?;
        let mut matrix = vec![Eight::default(); size * size];
        for i in 1..n {
            for c in 0..m {
                let row = (i - 1) * m + c;
                for j in 1..n {
                    let value = derivative.binary64(i * n + j, scales[row]);
                    matrix[row * size + (j - 1) * m + c] = Eight([value; LANES]);
                }
            }
            for &(c, column, entry) in &self.block.inside {
                let row = (i - 1) * m + c;
                let place = &mut matrix[row * size + (i - 1) * m + column];
                for (lane, value) in place.0.iter_mut().enumerate() {
                    let real = &self.samples[i - 1].real;
                    *value -= real.binary64(self.index(entry, lane), scales[row]);
                }
            }
        }
        let mut factors = Factors {
            size,
            matrix,
            inverse: vec![Eight::default(); size],
            order: (0..size).collect(),
            scales,
            double: None,
        };
        factors.reduce().then_some(factors)
    }

    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn correct<const L: usize, const R: usize>(
        &self,
        derivative: &Derivative,
        right: &[Vector],
        factors: Factors,
    ) -> Option<Solved> {
        let (n, m) = (derivative.nodes, self.block.components.len());
        let (size, bits) = (factors.size, self.bits as i32);
        let inside = &self.block.inside;
        let part = |lane: usize, part: usize| {
            let right: &Vector = &right[lane];
            if part == 0 {
                &right.real
            } else {
                &right.imaginary
            }
        };
        // Real right-hand sides have real solutions.
        let zero = (0..LANES).all(|lane| (0..size).all(|row| part(lane, 1).is_zero(row)));
        let parts = if zero { 1 } else { 2 };
        // Exponent of the scaled right-hand side.
        let mut whole = [NOTHING; LANES];
        for (lane, whole) in whole.iter_mut().enumerate() {
            for row in 0..size {
                for p in 0..parts {
                    let exponent = part(lane, p).exponent(row);
                    *whole = (*whole).max(exponent.saturating_sub(factors.scales[row]));
                }
            }
        }
        let zeros = whole.map(|w| w <= NOTHING / 2);
        let whole = whole.map(|w| if w <= NOTHING / 2 { 0 } else { w });
        let mut b = vec![Eight::default(); size * parts];
        // What the numbers of `b` miss, for factors with more digits.
        let double = factors.double.is_some();
        let mut b_rest = vec![Eight::default(); if double { size * parts } else { 0 }];
        for row in 0..size {
            for p in 0..parts {
                for lane in 0..LANES {
                    let shift = factors.scales[row] + whole[lane];
                    if double {
                        let [value, rest] = pair(part(lane, p), row, shift);
                        b[row * parts + p].0[lane] = value;
                        b_rest[row * parts + p].0[lane] = rest;
                    } else {
                        b[row * parts + p].0[lane] = part(lane, p).binary64(row, shift);
                    }
                }
            }
        }
        let mut x = factors.ordered(&b, parts);
        factors.solve(&mut x, &mut factors.ordered(&b_rest, parts), parts);
        // Units of the functions from the first solution: `|y| < 2^(unit - 1)`.
        let mut units = vec![[NOTHING; LANES]; m];
        for (c, units) in units.iter_mut().enumerate() {
            let mut largest = _mm512_setzero_pd();
            for row in (c..size).step_by(m) {
                for p in 0..parts {
                    let size = _mm512_abs_pd(load(&x[row * parts + p]));
                    largest = _mm512_max_pd(largest, size);
                }
            }
            *units = exponents(largest);
        }
        for lane in 0..LANES {
            let largest = units.iter().map(|unit| unit[lane]).max()?;
            let largest = if largest == NOTHING { 0 } else { largest };
            // Functions far below the others are as good as those.
            for unit in &mut units {
                unit[lane] = unit[lane].max(largest - 64) + 1 + whole[lane];
            }
        }
        // Unit of every row, and its equations in fixed point.
        let mut tops = vec![[NOTHING; LANES]; size];
        for (row, tops) in tops.iter_mut().enumerate() {
            for (lane, top) in tops.iter_mut().enumerate() {
                *top = derivative.tops[row / m + 1] + units[row % m][lane];
                for p in 0..parts {
                    *top = (*top).max(part(lane, p).exponent(row));
                }
            }
        }
        for i in 1..n {
            for &(c, column, entry) in inside {
                let tops = &mut tops[(i - 1) * m + c];
                for (lane, top) in tops.iter_mut().enumerate() {
                    let exponent = self.samples[i - 1].real.exponent(self.index(entry, lane));
                    *top = (*top).max(exponent + units[column][lane]);
                }
            }
        }
        let count = inside.len();
        let long = (LIMB * L) as i32;
        let mut numbers = vec![Whole::default(); (n - 1) * count * L];
        let mut sums = vec![Whole::default(); size * R];
        for i in 1..n {
            for (e, &(c, column, entry)) in inside.iter().enumerate() {
                let row = (i - 1) * m + c;
                let numbers = &mut numbers[((i - 1) * count + e) * L..][..L];
                for lane in 0..LANES {
                    let place = long - ROOM + units[column][lane] - tops[row][lane];
                    let out = |limb: usize, part| numbers[limb].0[lane] = part;
                    let index = self.index(entry, lane);
                    fixed(&self.samples[i - 1].real, index, place, out, L);
                    numbers[L - 1].0[lane] ^= 1 << (LIMB - 1);
                    for (limb, number) in numbers.iter().enumerate() {
                        sums[row * R + limb].0[lane] += number.0[lane];
                    }
                }
            }
        }
        // Times half a unit of the corrections.
        for row in 0..size {
            for lane in 0..LANES {
                let mut above = 0;
                for limb in 0..R {
                    let sum = &mut sums[row * R + limb].0[lane];
                    let own = *sum;
                    *sum = ((own & 1) << (LIMB - 1)) + above;
                    above = own >> 1;
                }
            }
        }
        // The residual in units of 2^-place.
        let places = tops
            .iter()
            .map(|tops| tops.map(|top| long - ROOM + SHORT - top))
            .collect::<Vec<_>>();
        let mut residual = vec![Whole::default(); size * parts * R];
        let mut scales = vec![Eight::default(); size];
        for row in 0..size {
            for lane in 0..LANES {
                let place = places[row][lane];
                scales[row].0[lane] = f64::from(-place - factors.scales[row] - whole[lane]);
                for p in 0..parts {
                    let residual = &mut residual[(row * parts + p) * R..][..R];
                    let out = |limb: usize, part| residual[limb].0[lane] = part;
                    fixed(part(lane, p), row, place, out, R);
                    let top = &mut residual[R - 1].0[lane];
                    *top = ((*top << (64 - LIMB)) as i64 >> (64 - LIMB)) as u64;
                }
            }
        }
        // The solution in units of 2^(unit - 52 L).
        let mut values = vec![Whole::default(); size * parts * R];
        // Corrections plus half of their range, `[(function * parts + part) * n + node]`.
        let mut delta = vec![Whole::default(); m * parts * n];
        let half = _mm512_set1_epi64(1 << (LIMB - 1));
        let one = _mm512_set1_epi64(1);
        let mut previous = [i32::MAX; LANES];
        let mut done = zeros;
        for corrections in 1..=MAX_CORRECTIONS {
            // Largest correction in units of its function.
            let mut largest = _mm512_setzero_pd();
            let mut wrong = _mm512_setzero_pd();
            for (c, units) in units.iter().enumerate() {
                let shift = Eight(std::array::from_fn(|l| f64::from(whole[l] - units[l])));
                let shift = load(&shift);
                for row in (c..size).step_by(m) {
                    for x in &mut x[row * parts..(row + 1) * parts] {
                        let value = _mm512_scalef_pd(load(x), shift);
                        keep(x, value);
                        largest = _mm512_max_pd(largest, _mm512_abs_pd(value));
                        // Zero, unless a number is not finite.
                        wrong = _mm512_fmadd_pd(value, _mm512_setzero_pd(), wrong);
                    }
                }
            }
            if _mm512_cmp_pd_mask::<_CMP_EQ_OQ>(wrong, _mm512_setzero_pd()) != 0xff {
                return None;
            }
            let gains = exponents(largest);
            for lane in 0..LANES {
                let slow = previous[lane] != i32::MAX && previous[lane] - gains[lane] < LEAST_GAIN;
                if gains[lane] > -1 || slow && !done[lane] {
                    return None;
                }
                done[lane] |= gains[lane] < -bits;
            }
            previous = gains;
            let up = Eight(gains.map(|gain| f64::from(SHORT - gain)));
            let up = load(&up);
            let down = Whole(gains.map(|gain| i64::from(-gain) as u64));
            let down = load_whole(&down);
            // y += delta
            let place = _mm512_add_epi64(down, _mm512_set1_epi64(i64::from(SHORT)));
            for row in 0..size {
                for p in 0..parts {
                    let value = _mm512_scalef_pd(load(&x[row * parts + p]), up);
                    let value = _mm512_cvtpd_epi64(value);
                    let to = &mut delta[(row % m * parts + p) * n + row / m + 1];
                    keep_whole(to, _mm512_add_epi64(value, half));
                    let mut change = [_mm512_setzero_si512(); R];
                    change[R - 1] = value;
                    let change = lower(change, place);
                    let values = &mut values[(row * parts + p) * R..][..R];
                    let mut sum: [__m512i; R] = std::array::from_fn(|limb| {
                        _mm512_add_epi64(load_whole(&values[limb]), change[limb])
                    });
                    carry(&mut sum);
                    for (to, from) in values.iter_mut().zip(sum) {
                        keep_whole(to, from);
                    }
                }
            }
            if done == [true; LANES] {
                let mut result = right
                    .iter()
                    .map(|vector| Vector::new(vector.real.words(), size))
                    .collect::<Vec<_>>();
                let mut limbs = [0; R];
                for (lane, vector) in result.iter_mut().enumerate() {
                    for row in 0..size {
                        let place = long - units[row % m][lane];
                        let into = [&mut vector.real, &mut vector.imaginary];
                        for (p, into) in into.into_iter().enumerate().take(parts) {
                            let values = &values[(row * parts + p) * R..][..R];
                            limbs
                                .iter_mut()
                                .zip(values)
                                .for_each(|(l, v)| *l = v.0[lane]);
                            store(&limbs, place, into, row);
                        }
                    }
                }
                return Some(Solved {
                    factors,
                    values: result,
                    corrections,
                });
            }
            // residual -= M delta
            for i in 1..n {
                let mut first = 0;
                for c in 0..m {
                    let row = (i - 1) * m + c;
                    let last = first + inside[first..].partition_point(|entry| entry.0 == c);
                    let shift = Whole(std::array::from_fn(|lane| {
                        let top = derivative.tops[i] + units[c][lane];
                        i64::from(tops[row][lane] - top) as u64
                    }));
                    let shift = _mm512_add_epi64(load_whole(&shift), down);
                    for p in 0..parts {
                        // Products with the low and with the high bits of the results.
                        let mut low = [_mm512_setzero_si512(); L];
                        let mut high = [_mm512_setzero_si512(); L];
                        let mut total = _mm512_setzero_si512();
                        let deltas = &delta[(c * parts + p) * n..][1..n];
                        let entries = &derivative.numbers[(i * n + 1) * L..][..(n - 1) * L];
                        for (delta, entry) in deltas.iter().zip(entries.as_chunks::<L>().0) {
                            let delta = load_whole(delta);
                            total = _mm512_add_epi64(total, delta);
                            for limb in 0..L {
                                let factor = _mm512_set1_epi64(entry[limb] as i64);
                                low[limb] = _mm512_madd52lo_epu64(low[limb], delta, factor);
                                high[limb] = _mm512_madd52hi_epu64(high[limb], delta, factor);
                            }
                        }
                        let mut sum = [_mm512_setzero_si512(); R];
                        for limb in 0..R {
                            let own = derivative.sums[i * R + limb];
                            sum[limb] = _mm512_set1_epi64((own as i64).wrapping_neg());
                        }
                        let total =
                            _mm512_sub_epi64(total, _mm512_set1_epi64((n as i64 - 1) << 51));
                        finish::<L, R>(&mut sum, &low, &high, total, one);
                        let first_sum = lower(sum, shift);

                        let mut low = [_mm512_setzero_si512(); L];
                        let mut high = [_mm512_setzero_si512(); L];
                        let mut total = _mm512_setzero_si512();
                        for (e, &(_, column, _)) in (first..last).zip(&inside[first..last]) {
                            let entry = &numbers[((i - 1) * count + e) * L..][..L];
                            let delta = load_whole(&delta[(column * parts + p) * n + i]);
                            total = _mm512_add_epi64(total, delta);
                            for limb in 0..L {
                                let factor = load_whole(&entry[limb]);
                                low[limb] = _mm512_madd52lo_epu64(low[limb], delta, factor);
                                high[limb] = _mm512_madd52hi_epu64(high[limb], delta, factor);
                            }
                        }
                        let mut sum: [__m512i; R] = std::array::from_fn(|limb| {
                            let own = load_whole(&sums[row * R + limb]);
                            _mm512_sub_epi64(_mm512_setzero_si512(), own)
                        });
                        let half = _mm512_set1_epi64(((last - first) as i64) << 51);
                        let total = _mm512_sub_epi64(total, half);
                        finish::<L, R>(&mut sum, &low, &high, total, one);
                        let second_sum = lower(sum, down);

                        let own = &mut residual[(row * parts + p) * R..][..R];
                        let mut sum: [__m512i; R] = std::array::from_fn(|limb| {
                            let change = _mm512_sub_epi64(second_sum[limb], first_sum[limb]);
                            _mm512_add_epi64(load_whole(&own[limb]), change)
                        });
                        carry(&mut sum);
                        let scale = load(&scales[row]);
                        let unit = _mm512_set1_pd((1_u64 << LIMB) as f64);
                        let mut value = _mm512_cvtepi64_pd(sum[R - 1]);
                        if double {
                            let mut rest = _mm512_setzero_pd();
                            for limb in (0..R - 1).rev() {
                                let next = _mm512_cvtepi64_pd(sum[limb]);
                                let sum = tidy([_mm512_mul_pd(value, unit), next]);
                                value = sum[0];
                                rest = _mm512_fmadd_pd(rest, unit, sum[1]);
                            }
                            let to = &mut b_rest[row * parts + p];
                            keep(to, _mm512_scalef_pd(rest, scale));
                        } else {
                            for limb in (0..R - 1).rev() {
                                let next = _mm512_cvtepi64_pd(sum[limb]);
                                value = _mm512_fmadd_pd(value, unit, next);
                            }
                        }
                        keep(&mut b[row * parts + p], _mm512_scalef_pd(value, scale));
                        for (to, from) in own.iter_mut().zip(sum) {
                            keep_whole(to, from);
                        }
                    }
                    first = last;
                }
            }
            x = factors.ordered(&b, parts);
            factors.solve(&mut x, &mut factors.ordered(&b_rest, parts), parts);
        }
        None
    }
}

/// The sum of the products of shifted numbers without the shifts. `sum` has already the
/// part for the shift of the corrections; `total` is the sum of the corrections.
#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn finish<const L: usize, const R: usize>(
    sum: &mut [__m512i; R],
    low: &[__m512i; L],
    high: &[__m512i; L],
    total: __m512i,
    one: __m512i,
) {
    for limb in 0..L {
        sum[limb] = _mm512_add_epi64(sum[limb], low[limb]);
        sum[limb + 1] = _mm512_add_epi64(sum[limb + 1], high[limb]);
    }
    let odd = _mm512_slli_epi64::<51>(_mm512_and_si512(total, one));
    sum[L - 1] = _mm512_sub_epi64(sum[L - 1], odd);
    sum[L] = _mm512_sub_epi64(sum[L], _mm512_srai_epi64::<1>(total));
    carry(sum);
}

/// A number over `2^shift` as the sum of two.
fn pair(words: &Words, index: usize, shift: i32) -> [f64; 2] {
    let value = words.binary64(index, shift);
    if value == 0.0 {
        return [0.0; 2];
    }
    let whole = words.float(index) >> shift;
    [value, (whole - value).to_f64()]
}

/// The sum and what its rounding misses.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let other = sum - a;
    (sum, (a - (sum - other)) + (b - other))
}

/// The same value with a second part below the last place of the first.
#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn tidy([a, b]: [__m512d; 2]) -> [__m512d; 2] {
    let sum = _mm512_add_pd(a, b);
    let other = _mm512_sub_pd(sum, a);
    let rest = _mm512_sub_pd(a, _mm512_sub_pd(sum, other));
    [sum, _mm512_add_pd(rest, _mm512_sub_pd(b, other))]
}

#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn load_pair(from: &Pair) -> [__m512d; 2] {
    [load(&from[0]), load(&from[1])]
}

#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn keep_pair(to: &mut Pair, value: [__m512d; 2]) {
    let value = tidy(value);
    keep(&mut to[0], value[0]);
    keep(&mut to[1], value[1]);
}

/// `a b` with the digits of two numbers.
#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn times(a: [__m512d; 2], b: [__m512d; 2]) -> [__m512d; 2] {
    let product = _mm512_mul_pd(a[0], b[0]);
    let rest = _mm512_fmsub_pd(a[0], b[0], product);
    let rest = _mm512_fmadd_pd(a[1], b[0], rest);
    [product, _mm512_fmadd_pd(a[0], b[1], rest)]
}

/// `x - a b`; the second part of the result gathers the roundings.
#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn less(x: [__m512d; 2], a: [__m512d; 2], b: [__m512d; 2]) -> [__m512d; 2] {
    let [product, rest] = times(a, b);
    let difference = _mm512_sub_pd(x[0], product);
    let other = _mm512_sub_pd(difference, x[0]);
    let missed = _mm512_sub_pd(x[0], _mm512_sub_pd(difference, other));
    let missed = _mm512_sub_pd(missed, _mm512_add_pd(product, other));
    [difference, _mm512_add_pd(x[1], _mm512_sub_pd(missed, rest))]
}

impl Factors {
    /// Rows `[row * count + k]` of the equations in the order of the factors.
    fn ordered(&self, rows: &[Eight], count: usize) -> Vec<Eight> {
        let mut all = Vec::with_capacity(rows.len());
        if !rows.is_empty() {
            for &row in &self.order {
                all.extend_from_slice(&rows[row * count..(row + 1) * count]);
            }
        }
        all
    }

    /// Solve in place for rows in the order of the factors. `rest` is what the numbers of `x`
    /// miss, or empty.
    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn solve(&self, x: &mut [Eight], rest: &mut Vec<Eight>, count: usize) {
        match &self.double {
            Some(double) => {
                rest.resize(x.len(), Eight::default());
                double.substitute(x, rest, count);
            }
            None => self.substitute(x, count),
        }
    }

    /// As [`Self::reduce`], with numbers of twice the digits.
    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn reduce_double(&mut self, mut a: Vec<Pair>) -> bool {
        const COLUMNS: usize = 4;
        let n = self.size;
        let mut inverses = vec![Pair::default(); n];
        let mut packed = [[Pair::default(); COLUMNS]; PANEL];
        for first in (0..n).step_by(PANEL) {
            let last = (first + PANEL).min(n);
            for c in first..last {
                let mut pivot = (c, 0.0);
                for i in c..n {
                    let size = _mm512_reduce_min_pd(_mm512_abs_pd(load(&a[i * n + c][0])));
                    if size > pivot.1 {
                        pivot = (i, size);
                    }
                }
                if pivot.1 == 0.0 {
                    return false;
                }
                if pivot.0 != c {
                    self.order.swap(c, pivot.0);
                    let (above, below) = a.split_at_mut(pivot.0 * n);
                    above[c * n..(c + 1) * n].swap_with_slice(&mut below[..n]);
                }
                let own = load_pair(&a[c * n + c]);
                let one = _mm512_set1_pd(1.0);
                let inverse = _mm512_div_pd(one, own[0]);
                let missing = _mm512_fnmadd_pd(inverse, own[0], one);
                let missing = _mm512_fnmadd_pd(inverse, own[1], missing);
                let inverse = tidy([inverse, _mm512_mul_pd(missing, inverse)]);
                keep_pair(&mut inverses[c], inverse);
                if !inverses[c]
                    .iter()
                    .all(|x| x.0.iter().all(|x| x.is_finite()))
                {
                    return false;
                }
                let (above, below) = a.split_at_mut((c + 1) * n);
                let pivot = &above[c * n..][c + 1..last];
                for row in below.chunks_exact_mut(n) {
                    let factor = tidy(times(load_pair(&row[c]), inverse));
                    keep_pair(&mut row[c], factor);
                    for (x, u) in row[c + 1..last].iter_mut().zip(pivot) {
                        keep_pair(x, less(load_pair(x), factor, load_pair(u)));
                    }
                }
            }
            for start in (last..n).step_by(COLUMNS) {
                let end = (start + COLUMNS).min(n);
                for i in first + 1..last {
                    let (above, below) = a.split_at_mut(i * n);
                    for k in first..i {
                        let factor = load_pair(&below[k]);
                        let pivot = &above[k * n..][start..end];
                        for (x, u) in below[start..end].iter_mut().zip(pivot) {
                            keep_pair(x, less(load_pair(x), factor, load_pair(u)));
                        }
                    }
                }
                for (k, packed) in packed.iter_mut().enumerate().take(last - first) {
                    let row = (first + k) * n;
                    packed[..end - start].copy_from_slice(&a[row + start..row + end]);
                }
                for row in a[last * n..].chunks_exact_mut(n) {
                    let (factors, rest) = row.split_at_mut(last);
                    let rest = &mut rest[start - last..end - last];
                    let mut x = [[_mm512_setzero_pd(); 2]; COLUMNS];
                    x.iter_mut()
                        .zip(&*rest)
                        .for_each(|(x, r)| *x = load_pair(r));
                    for (factor, pivot) in factors[first..].iter().zip(&packed) {
                        let factor = load_pair(factor);
                        for column in 0..COLUMNS {
                            x[column] = less(x[column], factor, load_pair(&pivot[column]));
                        }
                    }
                    rest.iter_mut().zip(x).for_each(|(r, x)| keep_pair(r, x));
                }
            }
        }
        self.double = Some(Double {
            matrix: a,
            inverse: inverses,
        });
        true
    }

    /// Factorise in place with the same row exchanges in all lanes.
    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn reduce(&mut self) -> bool {
        let n = self.size;
        let a = &mut self.matrix;
        let mut packed = vec![Eight::default(); PANEL * LANES];
        for first in (0..n).step_by(PANEL) {
            let last = (first + PANEL).min(n);
            for c in first..last {
                let mut pivot = (c, 0.0);
                for i in c..n {
                    let size = _mm512_reduce_min_pd(_mm512_abs_pd(load(&a[i * n + c])));
                    if size > pivot.1 {
                        pivot = (i, size);
                    }
                }
                if pivot.1 == 0.0 {
                    return false;
                }
                if pivot.0 != c {
                    self.order.swap(c, pivot.0);
                    let (above, below) = a.split_at_mut(pivot.0 * n);
                    above[c * n..(c + 1) * n].swap_with_slice(&mut below[..n]);
                }
                let inverse = _mm512_div_pd(_mm512_set1_pd(1.0), load(&a[c * n + c]));
                keep(&mut self.inverse[c], inverse);
                if !self.inverse[c].0.iter().all(|x| x.is_finite()) {
                    return false;
                }
                let (above, below) = a.split_at_mut((c + 1) * n);
                let pivot = &above[c * n..][c + 1..last];
                for row in below.chunks_exact_mut(n) {
                    let factor = _mm512_mul_pd(load(&row[c]), inverse);
                    keep(&mut row[c], factor);
                    for (x, u) in row[c + 1..last].iter_mut().zip(pivot) {
                        keep(x, _mm512_fnmadd_pd(factor, load(u), load(x)));
                    }
                }
            }
            // The rows of the panel, and then all below, eight columns at a time.
            for start in (last..n).step_by(LANES) {
                let end = (start + LANES).min(n);
                for i in first + 1..last {
                    let (above, below) = a.split_at_mut(i * n);
                    for k in first..i {
                        let factor = load(&below[k]);
                        let pivot = &above[k * n..][start..end];
                        for (x, u) in below[start..end].iter_mut().zip(pivot) {
                            keep(x, _mm512_fnmadd_pd(factor, load(u), load(x)));
                        }
                    }
                }
                for (k, packed) in packed
                    .chunks_exact_mut(LANES)
                    .enumerate()
                    .take(last - first)
                {
                    packed[..end - start]
                        .copy_from_slice(&a[(first + k) * n + start..(first + k) * n + end]);
                }
                for row in a[last * n..].chunks_exact_mut(n) {
                    let (factors, rest) = row.split_at_mut(last);
                    let rest = &mut rest[start - last..end - last];
                    let mut x = [_mm512_setzero_pd(); LANES];
                    x.iter_mut().zip(&*rest).for_each(|(x, r)| *x = load(r));
                    let packed = packed.as_chunks::<LANES>().0;
                    for (factor, pivot) in factors[first..].iter().zip(packed) {
                        let factor = load(factor);
                        for column in 0..LANES {
                            x[column] = _mm512_fnmadd_pd(factor, load(&pivot[column]), x[column]);
                        }
                    }
                    rest.iter_mut().zip(x).for_each(|(r, x)| keep(r, x));
                }
            }
        }
        true
    }

    /// `x` has the order of the factors.
    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn substitute(&self, x: &mut [Eight], count: usize) {
        let n = self.size;
        for i in 0..n {
            let (done, rest) = x.split_at_mut(i * count);
            take_products(&self.matrix[i * n..][..i], done, &mut rest[..count], count);
        }
        for i in (0..n).rev() {
            let (rest, done) = x.split_at_mut((i + 1) * count);
            let row = &mut rest[i * count..];
            take_products(&self.matrix[i * n..][i + 1..n], done, row, count);
            let inverse = load(&self.inverse[i]);
            for x in row {
                keep(x, _mm512_mul_pd(load(x), inverse));
            }
        }
    }
}

impl Double {
    /// `x + rest` has the order of the factors.
    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn substitute(&self, x: &mut [Eight], rest: &mut [Eight], count: usize) {
        let n = self.inverse.len();
        let sum =
            |i: usize, k: usize, from: std::ops::Range<usize>, x: &[Eight], rest: &[Eight]| {
                let at = |j: usize| [load(&x[j * count + k]), load(&rest[j * count + k])];
                let mut value = at(i);
                for (j, factor) in from.clone().zip(&self.matrix[i * n..][from]) {
                    value = less(value, load_pair(factor), at(j));
                }
                tidy(value)
            };
        for i in 0..n {
            for k in 0..count {
                let value = sum(i, k, 0..i, x, rest);
                keep(&mut x[i * count + k], value[0]);
                keep(&mut rest[i * count + k], value[1]);
            }
        }
        for i in (0..n).rev() {
            let inverse = load_pair(&self.inverse[i]);
            for k in 0..count {
                let value = tidy(times(sum(i, k, i + 1..n, x, rest), inverse));
                keep(&mut x[i * count + k], value[0]);
                keep(&mut rest[i * count + k], value[1]);
            }
        }
    }
}

/// `row[k] -= sum_j factors[j] others[j * count + k]`.
#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
#[inline]
fn take_products(factors: &[Eight], others: &[Eight], row: &mut [Eight], count: usize) {
    if count <= 2 {
        // Four sums that do not wait for each other.
        for (k, x) in row.iter_mut().enumerate() {
            let mut sums = [_mm512_setzero_pd(); 4];
            let (fours, rest) = factors.as_chunks::<4>();
            let used = fours.len() * 4;
            for (fours, others) in fours.iter().zip(others.chunks_exact(4 * count)) {
                for (s, sum) in sums.iter_mut().enumerate() {
                    *sum = _mm512_fmadd_pd(load(&fours[s]), load(&others[s * count + k]), *sum);
                }
            }
            let mut value = load(x);
            for (factor, others) in rest.iter().zip(others[used * count..].chunks_exact(count)) {
                value = _mm512_fnmadd_pd(load(factor), load(&others[k]), value);
            }
            let sum = _mm512_add_pd(
                _mm512_add_pd(sums[0], sums[1]),
                _mm512_add_pd(sums[2], sums[3]),
            );
            keep(x, _mm512_sub_pd(value, sum));
        }
        return;
    }
    let (eights, rest) = row.as_chunks_mut::<LANES>();
    let done = eights.len() * LANES;
    for (start, eight) in (0..).step_by(LANES).zip(eights) {
        let mut sums = [_mm512_setzero_pd(); LANES];
        sums.iter_mut().zip(&*eight).for_each(|(s, x)| *s = load(x));
        for (factor, others) in factors.iter().zip(others.chunks_exact(count)) {
            let factor = load(factor);
            let others = &others[start..start + LANES];
            for k in 0..LANES {
                sums[k] = _mm512_fnmadd_pd(factor, load(&others[k]), sums[k]);
            }
        }
        eight.iter_mut().zip(sums).for_each(|(x, s)| keep(x, s));
    }
    for (k, x) in (done..).zip(rest) {
        let mut value = load(x);
        for (factor, others) in factors.iter().zip(others.chunks_exact(count)) {
            value = _mm512_fnmadd_pd(load(factor), load(&others[k]), value);
        }
        keep(x, value);
    }
}

#[cfg(test)]
mod tests {
    use super::super::BlockPattern;
    use super::super::arithmetic::{dispatch, words_for};
    use super::super::grid::{Cell, Map, free_points};
    use super::super::solver::{
        Carried, Layout, Origin, PROBES, Problem, Solution, first_probes, solve, solve_together,
        weight,
    };
    use super::*;
    use crate::RunContext;
    use rug::{Complex, Float, Rational};

    /// A number of `bits` bits that is given by its place.
    fn number(bits: u32, a: usize, b: usize, c: usize) -> Float {
        let mut sum = Float::new(bits);
        for part in (0..bits as usize / 50 + 1).rev() {
            sum >>= 50;
            sum += weight(Origin::Sample, a, b, c, part);
        }
        sum
    }

    /// Blocks of 1, 3, 2 and 5 functions that differ in size by up to `2^spread`. The
    /// solutions of a cell in all lanes together and one after the other.
    fn both(bits: u32, lanes: usize, spread: i32, complex: bool) -> [Vec<Solution>; 2] {
        let sizes = [1, 3, 2, 5];
        let dimension: usize = sizes.iter().sum();
        let mut entries = vec![];
        let mut start = 0;
        for size in sizes {
            for row in start..start + size {
                // All of the block, and some of those before it.
                let before = (0..start).filter(|column| (row + column) % 3 != 0);
                entries.extend(
                    before
                        .chain(start..start + size)
                        .map(|c| (row as u32, c as u32)),
                );
            }
            start += size;
        }
        let pattern = BlockPattern::new(dimension, entries.clone()).unwrap();
        let cell = Cell {
            from: Rational::new(),
            to: Rational::from(1),
            map: Map::Linear,
        };
        let mut nodes = vec![cell.from.clone()];
        nodes.extend(free_points(&cell, 14));
        let words = words_for(bits).unwrap();
        let grid = Grid::new(&cell, &nodes, words);
        // A function of size 2^s needs entries of size 2^(s_row - s_column).
        let size = |function: usize| -(function as i32 * 7 % 11) * spread / 10;
        let samples = (1..nodes.len())
            .map(|node| {
                let mut sample = SampleValues::new(entries.len(), lanes, bits).unwrap();
                for (entry, &(row, column)) in entries.iter().enumerate() {
                    for lane in 0..lanes {
                        let smooth = number(bits, entry, 0, 0)
                            + number(bits, entry, 1, 0) * &nodes[node]
                            + number(bits, entry, 2, lane) / 100u32;
                        let value = smooth << (size(row as usize) - size(column as usize));
                        if complex {
                            let value = Complex::with_val(bits, (&value, &value));
                            sample.set(entry, lane, &value).unwrap();
                        } else {
                            sample.set_real(entry, lane, &value).unwrap();
                        }
                    }
                }
                sample
            })
            .collect::<Vec<_>>();
        let samples = samples.iter().collect::<Vec<_>>();
        let first = (0..lanes)
            .map(|lane| {
                let value = |function: usize| {
                    let part = |p: usize| number(bits, 900 + p, function, lane) << size(function);
                    // The third lane has real values and the fourth none.
                    match lane {
                        2 => Complex::with_val(bits, part(0)),
                        3 => Complex::new(bits),
                        _ => Complex::with_val(bits, (part(0), part(1))),
                    }
                };
                (0..dimension).map(value).collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let carried = Carried {
            boundary: PROBES,
            sum: false,
        };
        let errors = vec![1e-30; dimension];
        let (none, slopes) = (vec![0.0; dimension], vec![1.0; nodes.len()]);
        let probes = first_probes(&errors, carried);
        let lost = [(); 2].map(|()| vec![0.0; dimension * PROBES]);
        let (layout, context) = (Layout::new(&pattern), RunContext::default());
        let problems = (0..lanes)
            .map(|lane| Problem {
                layout: &layout,
                grid: &grid,
                samples: &samples,
                slopes: &slopes,
                checks: &[],
                lane,
                lanes,
                start: &first[lane],
                inherited: &errors,
                earlier: &none,
                probes: &probes,
                lost: &lost,
                jumps: &[],
                carried,
                cell: 0,
                bits,
                sample_error: super::super::arithmetic::scaled(1.0, 1 - bits as i32),
                gaps: 1.0,
                own_factor: 1.0,
                growth_tested: false,
                long: false,
                context: &context,
            })
            .collect::<Vec<_>>();
        let batch = Batch::detect().expect("asked before");
        let mut together = vec![];
        for problems in problems.chunks(LANES) {
            together.extend(dispatch!(words, solve_together(problems, batch)).unwrap());
        }
        let alone = problems.iter();
        let alone = alone.map(|problem| dispatch!(words, solve(problem)).unwrap());
        [together, alone.collect()]
    }

    #[test]
    fn lanes_together_and_one_after_the_other_have_the_same_solution() {
        if Batch::detect().is_none() {
            return;
        }
        for (bits, lanes, spread) in [
            (60, 8, 0),
            (100, 8, 40),
            (145, 8, 0),
            (145, 5, 100),
            (145, 11, 300),
            (200, 1, 40),
            (300, 8, 40),
            // More than the batch does: left to the other way.
            (500, 8, 40),
        ] {
            let [together, alone] = both(bits, lanes, spread, false);
            assert_eq!(together.len(), lanes);
            for (lane, (a, b)) in together.iter().zip(&alone).enumerate() {
                let nodes = a.defect.len() / a.scale.len();
                for place in 0..a.defect.len() {
                    let scale = b.scale[place / nodes];
                    let (x, y) = (a.values.get(place), b.values.get(place));
                    if lane == 3 {
                        assert!(x.is_zero() && y.is_zero());
                        continue;
                    }
                    let error = Complex::with_val(bits, x - y).abs().real().to_f64() / scale;
                    let allowed = 2_f64.powi(12 - bits as i32);
                    assert!(error <= allowed, "{bits} {lanes} {spread} {lane}: {error}");
                    for (a, b) in [(&a.inherited, &b.inherited), (&a.defect, &b.defect)] {
                        let (a, b) = (a[place], b[place]);
                        assert!((a - b).abs() <= 1e-6 * b, "{bits} {lane}: {a} for {b}");
                    }
                }
            }
        }
    }

    #[test]
    fn complex_equations_are_left_to_the_other_way() {
        if Batch::detect().is_none() {
            return;
        }
        let [together, alone] = both(145, 8, 40, true);
        for (a, b) in together.iter().zip(&alone) {
            for place in 0..a.defect.len() {
                assert_eq!(a.values.get(place), b.values.get(place));
            }
            assert_eq!((&a.inherited, &a.defect), (&b.inherited, &b.defect));
        }
    }

    #[test]
    fn numbers_in_fixed_point_come_back() {
        for bits in [120, 190, 250] {
            let mut words = Words::new(words_for(bits).unwrap(), 2);
            for case in 0..200 {
                let value = number(bits, 7, case, 0) >> (case as u32 % 90);
                words.set(0, &value);
                let mut limbs = [0; 8];
                let place = 380 - 60;
                fixed(&words, 0, place, |limb, part| limbs[limb] = part, 8);
                // The highest limb with its sign.
                limbs[7] = ((limbs[7] << 12) as i64 >> 12) as u64;
                store(&limbs, place, &mut words, 1);
                let error = Float::with_val(64, words.float(1) - words.float(0)).abs();
                assert!(error <= Float::with_val(64, 1) >> place, "{bits} {case}");
            }
        }
    }
}
