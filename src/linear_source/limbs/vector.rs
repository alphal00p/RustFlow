//! Eight 64-bit lanes: the few operations that these kernels are written in, with
//! AVX-512, with AVX2 and in portable Rust.
//!
//! Every operation is one of integers with an exactly defined result, so all
//! versions, and with them all kernels, give the same bits. The products are
//! those of `VPMADD52LUQ` and `VPMADD52HUQ`: the factors are the low 52 bits of
//! each lane, and the low or high 52 bits of the 104-bit product are added to a
//! 64-bit accumulator.

/// Lanes of one vector.
pub(crate) const LANES: usize = 8;
/// Bits of one limb.
pub(crate) const LIMB_BITS: u32 = 52;
/// The bits of one limb.
pub(crate) const LIMB_MASK: u64 = (1 << LIMB_BITS) - 1;

/// One vector in memory.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[repr(C, align(64))]
pub(crate) struct Lanes(pub [u64; LANES]);

/// Vector operations. A value of the implementing type is the proof that the
/// processor has them. Masks hold one bit per lane.
pub(crate) trait Vector: Copy {
    type V: Copy;

    fn load(self, from: &Lanes) -> Self::V;
    fn store(self, to: &mut Lanes, v: Self::V);
    fn splat(self, x: u64) -> Self::V;
    fn add(self, a: Self::V, b: Self::V) -> Self::V;
    fn sub(self, a: Self::V, b: Self::V) -> Self::V;
    fn and(self, a: Self::V, b: Self::V) -> Self::V;
    fn or(self, a: Self::V, b: Self::V) -> Self::V;
    fn xor(self, a: Self::V, b: Self::V) -> Self::V;
    /// `a - b` in the lanes of the mask, `a` in the others.
    fn sub_where(self, mask: u8, a: Self::V, b: Self::V) -> Self::V;
    /// `b` in the lanes of the mask, `a` in the others.
    fn select(self, mask: u8, a: Self::V, b: Self::V) -> Self::V;
    /// Lanes in which `a & b` is not zero.
    fn test(self, a: Self::V, b: Self::V) -> u8;
    /// Shift by 52 bits that keeps the sign.
    fn carry(self, a: Self::V) -> Self::V;
    /// Shift by 63 bits that keeps the sign: 0 or all bits.
    fn sign(self, a: Self::V) -> Self::V;
    /// Shift to lower bits by a number below 64 per lane.
    fn lower(self, a: Self::V, by: Self::V) -> Self::V;
    /// Shift to higher bits by a number below 64 per lane.
    fn raise(self, a: Self::V, by: Self::V) -> Self::V;
    /// Add the low 52 bits of the product of the low 52 bits.
    fn add_low(self, sum: Self::V, a: Self::V, b: Self::V) -> Self::V;
    /// Add the high 52 bits of the product of the low 52 bits.
    fn add_high(self, sum: Self::V, a: Self::V, b: Self::V) -> Self::V;
    /// Bring numbers into the cache that will be used soon.
    #[inline(always)]
    fn prefetch(self, _numbers: &[Lanes]) {}
}

/// The operations in portable Rust.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Portable;

#[inline(always)]
fn each(f: impl Fn(usize) -> u64) -> [u64; LANES] {
    super::array(f)
}

impl Vector for Portable {
    type V = [u64; LANES];

    #[inline(always)]
    fn load(self, from: &Lanes) -> Self::V {
        from.0
    }
    #[inline(always)]
    fn store(self, to: &mut Lanes, v: Self::V) {
        to.0 = v;
    }
    #[inline(always)]
    fn splat(self, x: u64) -> Self::V {
        [x; LANES]
    }
    #[inline(always)]
    fn add(self, a: Self::V, b: Self::V) -> Self::V {
        each(|l| a[l].wrapping_add(b[l]))
    }
    #[inline(always)]
    fn sub(self, a: Self::V, b: Self::V) -> Self::V {
        each(|l| a[l].wrapping_sub(b[l]))
    }
    #[inline(always)]
    fn and(self, a: Self::V, b: Self::V) -> Self::V {
        each(|l| a[l] & b[l])
    }
    #[inline(always)]
    fn or(self, a: Self::V, b: Self::V) -> Self::V {
        each(|l| a[l] | b[l])
    }
    #[inline(always)]
    fn xor(self, a: Self::V, b: Self::V) -> Self::V {
        each(|l| a[l] ^ b[l])
    }
    #[inline(always)]
    fn sub_where(self, mask: u8, a: Self::V, b: Self::V) -> Self::V {
        each(|l| a[l].wrapping_sub(if mask >> l & 1 == 1 { b[l] } else { 0 }))
    }
    #[inline(always)]
    fn select(self, mask: u8, a: Self::V, b: Self::V) -> Self::V {
        each(|l| if mask >> l & 1 == 1 { b[l] } else { a[l] })
    }
    #[inline(always)]
    fn test(self, a: Self::V, b: Self::V) -> u8 {
        (0..LANES).fold(0, |mask, l| mask | u8::from(a[l] & b[l] != 0) << l)
    }
    #[inline(always)]
    fn carry(self, a: Self::V) -> Self::V {
        each(|l| (a[l] as i64 >> LIMB_BITS) as u64)
    }
    #[inline(always)]
    fn sign(self, a: Self::V) -> Self::V {
        each(|l| (a[l] as i64 >> 63) as u64)
    }
    #[inline(always)]
    fn lower(self, a: Self::V, by: Self::V) -> Self::V {
        each(|l| a[l] >> (by[l] & 63))
    }
    #[inline(always)]
    fn raise(self, a: Self::V, by: Self::V) -> Self::V {
        each(|l| a[l] << (by[l] & 63))
    }
    #[inline(always)]
    fn add_low(self, sum: Self::V, a: Self::V, b: Self::V) -> Self::V {
        each(|l| sum[l].wrapping_add(product(a[l], b[l]) as u64 & LIMB_MASK))
    }
    #[inline(always)]
    fn add_high(self, sum: Self::V, a: Self::V, b: Self::V) -> Self::V {
        each(|l| sum[l].wrapping_add((product(a[l], b[l]) >> LIMB_BITS) as u64))
    }
}

#[inline(always)]
fn product(a: u64, b: u64) -> u128 {
    u128::from(a & LIMB_MASK) * u128::from(b & LIMB_MASK)
}

/// With the instructions of AVX-512.
#[cfg(target_arch = "x86_64")]
pub(crate) mod avx512 {
    use super::{LANES, LIMB_BITS, Lanes, Vector};
    use crate::wide::avx512::*;
    include!("native.rs");
}

/// With those of AVX2.
#[cfg(target_arch = "x86_64")]
#[allow(unused_unsafe)]
pub(crate) mod avx2 {
    use super::{LANES, LIMB_BITS, Lanes, Vector};
    use crate::wide::avx2::*;
    include!("native.rs");
}
