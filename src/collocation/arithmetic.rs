//! Long inner products of the block solver.
//!
//! [`Words`] keeps numbers as machine words with a sign and a binary exponent.
//! [`Sum`] adds exact products in fixed point below the largest exponent of the
//! sum, so a result does not depend on the order of its terms. Everything the
//! solver knows about long arithmetic is in this file; another kernel replaces
//! it without a change elsewhere.
use rug::{Float, Integer, integer::Order};

/// Exponent of zero.
const ZERO: i32 = i32::MIN / 4;

/// Word counts the kernels are compiled for; [`dispatch`] knows the same list.
const SIZES: [usize; 8] = [2, 3, 4, 5, 6, 8, 12, 16];

/// Words for numbers of `bits` bits, if there is a kernel.
pub(super) fn words_for(bits: u32) -> Option<usize> {
    let needed = bits.div_ceil(64) as usize;
    SIZES.into_iter().find(|&size| size >= needed)
}

/// Call `$f::<K, W>` for the word count `$words` and `W = K + 2`.
macro_rules! dispatch {
    ($words:expr, $f:ident ( $($argument:expr),* $(,)? )) => {
        match $words {
            2 => $f::<2, 4>($($argument),*),
            3 => $f::<3, 5>($($argument),*),
            4 => $f::<4, 6>($($argument),*),
            5 => $f::<5, 7>($($argument),*),
            6 => $f::<6, 8>($($argument),*),
            8 => $f::<8, 10>($($argument),*),
            12 => $f::<12, 14>($($argument),*),
            16 => $f::<16, 18>($($argument),*),
            other => unreachable!("no kernel for {other} words"),
        }
    };
}
pub(super) use dispatch;

/// Numbers `+- 0.m * 2^exponent` with `m` of a fixed number of words, least
/// significant first, whose highest bit is set.
#[derive(Clone, Debug, Default)]
pub(super) struct Words {
    words: usize,
    mantissa: Vec<u64>,
    exponent: Vec<i32>,
    negative: Vec<bool>,
}

impl Words {
    /// `length` zeros.
    pub(super) fn new(words: usize, length: usize) -> Self {
        Self {
            words,
            mantissa: vec![0; words * length],
            exponent: vec![ZERO; length],
            negative: vec![false; length],
        }
    }

    pub(super) fn len(&self) -> usize {
        self.exponent.len()
    }

    pub(super) fn words(&self) -> usize {
        self.words
    }

    pub(super) fn is_zero(&self, index: usize) -> bool {
        self.exponent[index] == ZERO
    }

    /// `e` with `2^(e - 1) <= |value| < 2^e`; far below every exponent for zero.
    pub(super) fn exponent(&self, index: usize) -> i32 {
        self.exponent[index]
    }

    fn set_parts(&mut self, index: usize, negative: bool, exponent: i32) {
        self.negative[index] = negative;
        self.exponent[index] = exponent;
    }

    /// Store a finite number, truncated to the words here.
    pub(super) fn set(&mut self, index: usize, value: &Float) {
        debug_assert!(value.is_finite());
        let Some((mut integer, exponent)) = value.to_integer_exp().filter(|(m, _)| *m != 0) else {
            return self.clear(index);
        };
        let negative = integer < 0;
        let bits = integer.significant_bits();
        integer <<= bits.next_multiple_of(64) - bits;
        let digits = integer.as_abs().to_digits::<u64>(Order::Lsf);
        let target = &mut self.mantissa[index * self.words..(index + 1) * self.words];
        let kept = digits.len().min(self.words);
        target.fill(0);
        target[self.words - kept..].copy_from_slice(&digits[digits.len() - kept..]);
        self.set_parts(index, negative, exponent + bits as i32);
    }

    pub(super) fn is_negative(&self, index: usize) -> bool {
        self.negative[index]
    }

    pub(super) fn mantissa(&self, index: usize) -> &[u64] {
        &self.mantissa[index * self.words..(index + 1) * self.words]
    }

    pub(super) fn spoil(&mut self, index: usize, word: usize, bit: u32) {
        self.mantissa[index * self.words + word] ^= 1 << bit;
    }

    /// Store `+- 0.m * 2^exponent`, with the words of `m` by their number from the top.
    pub(super) fn put(
        &mut self,
        index: usize,
        negative: bool,
        exponent: i32,
        word: impl Fn(usize) -> u64,
    ) {
        let target = &mut self.mantissa[index * self.words..(index + 1) * self.words];
        for (from_top, target) in target.iter_mut().rev().enumerate() {
            *target = word(from_top);
        }
        debug_assert!(target.last().is_some_and(|top| top >> 63 == 1));
        self.set_parts(index, negative, exponent);
    }

    /// Store the number `from[other]`, of the same number of words.
    pub(super) fn copy(&mut self, index: usize, from: &Self, other: usize) {
        let words = self.words;
        self.mantissa[index * words..(index + 1) * words]
            .copy_from_slice(&from.mantissa[other * words..(other + 1) * words]);
        self.set_parts(index, from.negative[other], from.exponent[other]);
    }

    pub(super) fn clear(&mut self, index: usize) {
        self.exponent[index] = ZERO;
        self.negative[index] = false;
    }

    /// Store `value * 2^shift`.
    pub(super) fn set_binary64(&mut self, index: usize, value: f64, shift: i32) {
        if value == 0.0 {
            return self.clear(index);
        }
        let (mantissa, exponent) = split(value);
        let end = (index + 1) * self.words;
        self.mantissa[index * self.words..end].fill(0);
        self.mantissa[end - 1] = mantissa;
        self.set_parts(index, value < 0.0, exponent + shift);
    }

    /// The number as `m * 2^shift` with `m` rounded towards zero to binary64;
    /// zero below its range.
    pub(super) fn binary64(&self, index: usize, shift: i32) -> f64 {
        if self.is_zero(index) {
            return 0.0;
        }
        let top = self.mantissa[(index + 1) * self.words - 1] >> 11;
        let value = scaled(top as f64, self.exponent[index] - shift - 53);
        if self.negative[index] { -value } else { value }
    }

    pub(super) fn float(&self, index: usize) -> Float {
        let bits = 64 * self.words as u32;
        if self.is_zero(index) {
            return Float::new(bits);
        }
        let digits = &self.mantissa[index * self.words..(index + 1) * self.words];
        let mut value = Float::with_val(bits, Integer::from_digits(digits, Order::Lsf));
        value <<= self.exponent[index] - bits as i32;
        if self.negative[index] { -value } else { value }
    }

    #[inline(always)]
    fn array<const K: usize>(&self, index: usize) -> &[u64; K] {
        self.mantissa[index * K..(index + 1) * K]
            .try_into()
            .expect("K words")
    }
}

/// Mantissa with the highest bit set and exponent of a finite nonzero number.
fn split(value: f64) -> (u64, i32) {
    let bits = value.abs().to_bits();
    let (field, fraction) = ((bits >> 52) as i32, bits & ((1 << 52) - 1));
    if field == 0 {
        let zeros = fraction.leading_zeros();
        (fraction << zeros, -1074 + 64 - zeros as i32)
    } else {
        ((fraction | (1 << 52)) << 11, field - 1022)
    }
}

/// `value * 2^exponent` without an intermediate overflow.
pub(super) fn scaled(value: f64, exponent: i32) -> f64 {
    let power = |e: i32| f64::from_bits(((e + 1023) as u64) << 52);
    match exponent {
        -1000..=1000 => value * power(exponent),
        1001.. => value * power(1000) * power((exponent - 1000).min(1000)),
        _ => value * power(-1000) * power((exponent + 1000).max(-1000)),
    }
}

/// A fixed-point sum of products: two's complement words, least significant
/// first. The highest word holds signs and carries only.
pub(super) struct Sum<const K: usize, const W: usize> {
    limbs: [u64; W],
    top: i32,
}

impl<const K: usize, const W: usize> Sum<K, W> {
    /// An empty sum of terms below `2^top`.
    #[inline(always)]
    pub(super) fn below(top: i32) -> Self {
        Self { limbs: [0; W], top }
    }

    /// Add `+- p[..=K]` whose first bit stands for `2^(exponent - 1)`.
    #[inline(always)]
    fn add_words(&mut self, p: &[u64; W], exponent: i32, negative: bool) {
        let distance = (self.top - exponent) as u32;
        let (skip, shift) = ((distance / 64) as usize, distance % 64);
        if skip > K {
            return;
        }
        let part = |m: usize| {
            let low = p[m + skip];
            let high = if m + skip < K { p[m + skip + 1] } else { 0 };
            // Two steps: a shift by 64 is not defined.
            (low >> shift) | ((high << 1) << (63 - shift))
        };
        if negative {
            let mut borrow = false;
            for m in 0..=K - skip {
                let (a, first) = self.limbs[m].overflowing_sub(part(m));
                let (a, second) = a.overflowing_sub(borrow as u64);
                self.limbs[m] = a;
                borrow = first | second;
            }
            for limb in &mut self.limbs[K + 1 - skip..] {
                let (a, next) = limb.overflowing_sub(borrow as u64);
                *limb = a;
                borrow = next;
            }
        } else {
            let mut carry = false;
            for m in 0..=K - skip {
                let (a, first) = self.limbs[m].overflowing_add(part(m));
                let (a, second) = a.overflowing_add(carry as u64);
                self.limbs[m] = a;
                carry = first | second;
            }
            for limb in &mut self.limbs[K + 1 - skip..] {
                let (a, next) = limb.overflowing_add(carry as u64);
                *limb = a;
                carry = next;
            }
        }
    }

    /// Add the number `a[i]`, negated on request.
    #[inline(always)]
    pub(super) fn add(&mut self, a: &Words, i: usize, negate: bool) {
        if a.is_zero(i) {
            return;
        }
        let mut p = [0; W];
        p[1..=K].copy_from_slice(a.array::<K>(i));
        self.add_words(&p, a.exponent[i], a.negative[i] != negate);
    }

    /// Add the product `a[i] b[j]` of numbers of `K` words and one word.
    #[inline(always)]
    pub(super) fn add_short(&mut self, a: &Words, i: usize, b: &Words, j: usize, negate: bool) {
        let exponent = a.exponent[i] + b.exponent[j];
        if self.top - exponent > 64 * (K as i32 + 1) {
            return;
        }
        let (x, y) = (a.array::<K>(i), b.mantissa[j]);
        let mut p = [0; W];
        let mut carry = 0;
        for m in 0..K {
            let t = u128::from(x[m]) * u128::from(y) + u128::from(carry);
            p[m] = t as u64;
            carry = (t >> 64) as u64;
        }
        p[K] = carry;
        self.add_words(&p, exponent, (a.negative[i] != b.negative[j]) != negate);
    }

    /// Add the product `a[i] b[j]` of numbers of `K` words each, cut below its
    /// first `K + 1` words.
    #[inline(always)]
    pub(super) fn add_long(&mut self, a: &Words, i: usize, b: &Words, j: usize, negate: bool) {
        let exponent = a.exponent[i] + b.exponent[j];
        if self.top - exponent > 64 * (K as i32 + 1) {
            return;
        }
        let (x, y) = (a.array::<K>(i), b.array::<K>(j));
        let mut low = [0_u64; K];
        let mut high = [0_u64; K];
        for (n, &factor) in y.iter().enumerate() {
            let mut carry = 0;
            for m in 0..K {
                let place = if m + n < K {
                    &mut low[m + n]
                } else {
                    &mut high[m + n - K]
                };
                let t =
                    u128::from(x[m]) * u128::from(factor) + u128::from(*place) + u128::from(carry);
                *place = t as u64;
                carry = (t >> 64) as u64;
            }
            high[n] = carry;
        }
        let mut p = [0; W];
        p[0] = low[K - 1];
        p[1..=K].copy_from_slice(&high);
        self.add_words(&p, exponent, (a.negative[i] != b.negative[j]) != negate);
    }

    /// Store the sum, truncated to `K` words.
    #[inline(always)]
    pub(super) fn store(&self, target: &mut Words, index: usize) {
        if self.top < ZERO / 2 {
            // Every product had a factor zero.
            return target.clear(index);
        }
        let negative = self.limbs[W - 1] >> 63 == 1;
        let mut limbs = self.limbs;
        if negative {
            let mut carry = true;
            for limb in &mut limbs {
                let (a, next) = (!*limb).overflowing_add(carry as u64);
                *limb = a;
                carry = next;
            }
        }
        let Some(last) = limbs.iter().rposition(|&limb| limb != 0) else {
            return target.clear(index);
        };
        let shift = limbs[last].leading_zeros();
        for m in 0..K {
            // Word `K - 1 - m` of the result from the words `last - m`, `last - m - 1`.
            let word = |back: usize| if last >= back { limbs[last - back] } else { 0 };
            target.mantissa[index * K + K - 1 - m] =
                (word(m) << shift) | ((word(m + 1) >> 1) >> (63 - shift));
        }
        // Bit 63 of word `K` stands for 2^(top - 1).
        let exponent = self.top - 64 * (K as i32 - last as i32) - shift as i32;
        target.set_parts(index, negative, exponent);
    }
}

/// `target[0] = sum_k values[places[k]] coefficients[first + k]` for coefficients
/// of one word; returns a bound of the exponent of the largest term.
pub(super) fn combination<const K: usize, const W: usize>(
    values: &Words,
    places: &[u32],
    coefficients: &Words,
    first: usize,
    target: &mut Words,
) -> i32 {
    let terms = || places.iter().zip(first..);
    let top = terms()
        .map(|(&place, k)| largest_product(values, place as usize, coefficients, k))
        .max()
        .unwrap_or(ZERO);
    let mut sum = Sum::<K, W>::below(top);
    for (&place, k) in terms() {
        sum.add_short(values, place as usize, coefficients, k, false);
    }
    sum.store(target, 0);
    top
}

/// A bound of the exponent of `a[i] b[j]`, for [`Sum::below`].
#[inline(always)]
pub(super) fn largest_product(a: &Words, i: usize, b: &Words, j: usize) -> i32 {
    a.exponent[i] + b.exponent[j]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sum<const K: usize, const W: usize>(
        a: &Words,
        b: &Words,
        short: bool,
        order: &[usize],
    ) -> Float {
        let top = order
            .iter()
            .map(|&i| largest_product(a, i, b, i))
            .max()
            .unwrap();
        let mut s = Sum::<K, W>::below(top);
        for &i in order {
            if short {
                s.add_short(a, i, b, i, i % 3 == 0);
            } else {
                s.add_long(a, i, b, i, i % 3 == 0);
            }
        }
        let mut out = Words::new(K, 1);
        s.store(&mut out, 0);
        out.float(0)
    }

    #[test]
    fn products_agree_with_mpfr_in_every_size_and_order() {
        let mut state = rug::rand::RandState::new();
        state.seed(&Integer::from(7));
        for words in SIZES {
            let bits = 64 * words as u32;
            for short in [true, false] {
                let n = 40;
                let (mut a, mut b) = (
                    Words::new(words, n),
                    Words::new(if short { 1 } else { words }, n),
                );
                let mut exact = Float::with_val(4 * bits + 4000, 0);
                for i in 0..n {
                    let mut number = |bits: u32| {
                        let mut x = Float::with_val(bits, Float::random_bits(&mut state)) - 0.5;
                        x <<= (state.bits(7) as i32) - 64;
                        x
                    };
                    let (x, y) = (number(bits), number(if short { 53 } else { bits }));
                    a.set(i, &x);
                    if short {
                        b.set_binary64(i, y.to_f64(), 0);
                        assert_eq!(b.float(i), y);
                    } else {
                        b.set(i, &y);
                    }
                    assert_eq!(a.float(i), x);
                    let p = Float::with_val(2 * bits, &x * &y);
                    if i % 3 == 0 { exact -= p } else { exact += p }
                }
                let forward = (0..n).collect::<Vec<_>>();
                let backward = (0..n).rev().collect::<Vec<_>>();
                let first = dispatch!(words, sum(&a, &b, short, &forward));
                let second = dispatch!(words, sum(&a, &b, short, &backward));
                assert_eq!(first, second);
                let error = Float::with_val(64, &first - &exact).abs();
                assert!(error <= Float::with_val(64, exact.clone().abs()) >> (bits as i32 - 24));
            }
        }
    }

    #[test]
    fn binary64_images_are_exact() {
        for value in [1.0, -0.75, 3e-310, 1e300, -5e-324] {
            let mut w = Words::new(2, 1);
            w.set_binary64(0, value, 5);
            assert_eq!(w.binary64(0, 5), value);
        }
        let mut s = Sum::<2, 4>::below(0);
        let mut a = Words::new(2, 1);
        a.set(0, &Float::with_val(100, 0.3));
        s.add(&a, 0, false);
        s.add(&a, 0, true);
        s.store(&mut a, 0);
        assert!(a.is_zero(0));
    }
}
