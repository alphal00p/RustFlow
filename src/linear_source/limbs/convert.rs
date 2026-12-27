//! Between numbers of arbitrary precision and limbs in lanes.
use super::*;
use rug::{Float, Integer, integer::Order};

/// Numbers with an exponent per lane: `limbs / 2^(52 K) * 2^exponent`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Number<const K: usize> {
    pub limbs: [Lanes; K],
    pub exponent: [i32; LANES],
}

/// Exponent of zero: far below every other one, and safe in differences.
pub(crate) const NO_EXPONENT: i32 = i32::MIN / 4;

impl<const K: usize> Number<K> {
    pub(crate) fn zero() -> Self {
        Self {
            limbs: [Lanes::default(); K],
            exponent: [NO_EXPONENT; LANES],
        }
    }

    /// The same number in every lane.
    pub(crate) fn same(value: &Float) -> Self {
        let mut out = Self::zero();
        out.set(0, value);
        Self {
            limbs: out.limbs.map(|limb| Lanes([limb.0[0]; LANES])),
            exponent: [out.exponent[0]; LANES],
        }
    }

    pub(crate) fn new(values: &[Float; LANES]) -> Self {
        let mut out = Self::zero();
        for (l, value) in values.iter().enumerate() {
            out.set(l, value);
        }
        out
    }

    /// Set a lane that is zero to the nearest number below `value`.
    fn set(&mut self, l: usize, value: &Float) {
        let Some((mut integer, scale)) = value.to_integer_exp() else {
            return;
        };
        if integer == 0 {
            return;
        }
        // Leave the sign bit free.
        let length = LIMB_BITS as i32 * K as i32;
        let up = length - 1 - integer.significant_bits() as i32;
        if up >= 0 {
            integer <<= up as u32;
        } else {
            integer >>= up.unsigned_abs();
        }
        for (out, limb) in self.limbs.iter_mut().zip(split(integer, K)) {
            out.0[l] = limb;
        }
        let top = &mut self.limbs[K - 1].0[l];
        *top = (*top ^ SIGN).wrapping_sub(SIGN);
        self.exponent[l] = scale - up + length;
    }
}

/// Limbs of 52 bits of an integer in two's complement.
fn split(mut integer: Integer, limbs: usize) -> Vec<u64> {
    let length = LIMB_BITS * limbs as u32;
    if integer < 0 {
        integer += Integer::from(1) << length;
    }
    let words = integer.to_digits::<u64>(Order::Lsf);
    let word = |i: usize| words.get(i).copied().unwrap_or(0);
    (0..limbs)
        .map(|i| {
            let (at, bit) = (i * LIMB_BITS as usize / 64, i * LIMB_BITS as usize % 64);
            let pair = u128::from(word(at)) | u128::from(word(at + 1)) << 64;
            (pair >> bit) as u64 & LIMB_MASK
        })
        .collect()
}

/// The integer in one lane of limbs of 52 bits below a signed top.
pub(crate) fn join(limbs: &[Lanes], lane: usize) -> Integer {
    let (top, low) = limbs.split_last().expect("a number has limbs");
    let mut words = [0_u64; MAX_LIMBS + 2];
    for (i, limb) in low.iter().enumerate() {
        let (at, bit) = (i * LIMB_BITS as usize / 64, i * LIMB_BITS as usize % 64);
        let pair = u128::from(limb.0[lane]) << bit;
        words[at] |= pair as u64;
        words[at + 1] |= (pair >> 64) as u64;
    }
    let low_part = Integer::from_digits(&words, Order::Lsf);
    (Integer::from(top.0[lane] as i64) << (LIMB_BITS * low.len() as u32)) + low_part
}

/// Add a number to an entry of the working row whose unit is `2^unit` for the
/// full range, `unit >= exponent`.
#[inline(always)]
pub(crate) fn add_number<V: Vector, const K: usize, const N: usize>(
    v: V,
    number: &Number<K>,
    unit: &[i32; LANES],
    out: &mut [Lanes; N],
) {
    let shift: [u32; LANES] = std::array::from_fn(|l| {
        let by = unit[l] - number.exponent[l];
        debug_assert!(by >= 0);
        (by.max(0) as u32).min(LIMB_BITS * N as u32)
    });
    let mut x = [v.splat(0); N];
    for i in 0..K {
        x[N - K + i] = v.load(&number.limbs[i]);
    }
    lower_limbs(v, &mut x, &shift.map(|by| by / LIMB_BITS));
    lower(
        v,
        &mut x,
        v.load(&lanes(|l| u64::from(shift[l] % LIMB_BITS))),
    );
    for (out, x) in out.iter_mut().zip(x) {
        let sum = v.add(v.load(out), x);
        v.store(out, sum);
    }
}
