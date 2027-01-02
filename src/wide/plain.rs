//! Eight 64-bit lanes in ordinary Rust, under the names of the AVX-512 intrinsics that
//! the kernels use, with the same bits. For processors without AVX2, and for others than
//! x86-64. A product and a sum are rounded once, as `f64::mul_add` does everywhere; where
//! the processor has no instruction for it, this is slow.
#![allow(non_camel_case_types, clippy::missing_safety_doc)]
pub(crate) use super::array;
use super::{exponent_of, scaled};
pub(crate) use crate::linear_source::NATIVE_PLAIN as NATIVE;
pub(crate) use featured_plain as featured;

#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
pub(crate) struct __m512i([u64; 8]);
#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
pub(crate) struct __m512d([f64; 8]);
#[derive(Clone, Copy, Debug)]
#[repr(C, align(32))]
pub(crate) struct __m256i([i32; 8]);

pub(crate) const _CMP_EQ_OQ: i32 = 0;
pub(crate) const _CMP_LE_OQ: i32 = 18;
pub(crate) const _MM_HINT_T0: i32 = 3;
pub(crate) const _MM_HINT_T1: i32 = 2;

const LIMB: u64 = (1 << 52) - 1;

/// The same function on all lanes.
macro_rules! each {
    ($($name:ident($($x:ident),*) -> $kind:ident = $lane:expr;)*) => {$(
        #[inline(always)]
        pub(crate) fn $name($($x: $kind),*) -> $kind {
            $kind(array(|l| ($lane)($($x.0[l]),*)))
        }
    )*};
}

/// The same with the bit of a mask; where it is not set, the lane of `from` stays.
macro_rules! each_where {
    ($($name:ident -> $kind:ident = $lane:expr;)*) => {$(
        #[inline(always)]
        pub(crate) fn $name(from: $kind, mask: u8, a: $kind, b: $kind) -> $kind {
            $kind(array(|l| {
                if mask >> l & 1 == 1 { ($lane)(a.0[l], b.0[l]) } else { from.0[l] }
            }))
        }
    )*};
}

#[inline(always)]
fn product(a: u64, b: u64) -> u128 {
    u128::from(a & LIMB) * u128::from(b & LIMB)
}

each! {
    _mm512_add_epi64(a, b) -> __m512i = |a: u64, b| a.wrapping_add(b);
    _mm512_sub_epi64(a, b) -> __m512i = |a: u64, b| a.wrapping_sub(b);
    _mm512_mullo_epi64(a, b) -> __m512i = |a: u64, b| a.wrapping_mul(b);
    _mm512_and_si512(a, b) -> __m512i = |a, b| a & b;
    _mm512_or_si512(a, b) -> __m512i = |a, b| a | b;
    _mm512_xor_si512(a, b) -> __m512i = |a, b| a ^ b;
    _mm512_andnot_si512(a, b) -> __m512i = |a: u64, b| !a & b;
    _mm512_srlv_epi64(a, by) -> __m512i = |a: u64, by| if by < 64 { a >> by } else { 0 };
    _mm512_sllv_epi64(a, by) -> __m512i = |a: u64, by| if by < 64 { a << by } else { 0 };
    _mm512_srav_epi64(a, by) -> __m512i = |a: u64, by: u64| (a as i64 >> by.min(63)) as u64;
    _mm512_max_epi64(a, b) -> __m512i = |a, b| (a as i64).max(b as i64) as u64;
    _mm512_min_epi64(a, b) -> __m512i = |a, b| (a as i64).min(b as i64) as u64;
    _mm512_min_epu64(a, b) -> __m512i = |a: u64, b| a.min(b);
    _mm512_lzcnt_epi64(a) -> __m512i = |a: u64| u64::from(a.leading_zeros());
    _mm512_madd52lo_epu64(sum, a, b) -> __m512i =
        |sum: u64, a, b| sum.wrapping_add(product(a, b) as u64 & LIMB);
    _mm512_madd52hi_epu64(sum, a, b) -> __m512i =
        |sum: u64, a, b| sum.wrapping_add((product(a, b) >> 52) as u64);
    _mm512_add_pd(a, b) -> __m512d = |a: f64, b| a + b;
    _mm512_sub_pd(a, b) -> __m512d = |a: f64, b| a - b;
    _mm512_mul_pd(a, b) -> __m512d = |a: f64, b| a * b;
    _mm512_div_pd(a, b) -> __m512d = |a: f64, b| a / b;
    // The second one if they cannot be compared.
    _mm512_max_pd(a, b) -> __m512d = |a: f64, b| if a > b { a } else { b };
    _mm512_fmadd_pd(a, b, c) -> __m512d = |a: f64, b, c| a.mul_add(b, c);
    _mm512_fnmadd_pd(a, b, c) -> __m512d = |a: f64, b, c| (-a).mul_add(b, c);
    _mm512_fmsub_pd(a, b, c) -> __m512d = |a: f64, b, c: f64| a.mul_add(b, -c);
    _mm512_abs_pd(a) -> __m512d = |a: f64| a.abs();
    _mm512_getexp_pd(a) -> __m512d = exponent_of;
    _mm512_scalef_pd(a, by) -> __m512d = scale;
    _mm256_add_epi32(a, b) -> __m256i = |a: i32, b| a.wrapping_add(b);
    _mm256_sub_epi32(a, b) -> __m256i = |a: i32, b| a.wrapping_sub(b);
    _mm256_max_epi32(a, b) -> __m256i = |a: i32, b| a.max(b);
}

each_where! {
    _mm512_mask_add_epi64 -> __m512i = |a: u64, b| a.wrapping_add(b);
    _mm512_mask_sub_epi64 -> __m512i = |a: u64, b| a.wrapping_sub(b);
    _mm512_mask_xor_epi64 -> __m512i = |a: u64, b| a ^ b;
    _mm512_mask_sub_pd -> __m512d = |a: f64, b| a - b;
    _mm512_mask_mul_pd -> __m512d = |a: f64, b| a * b;
}

/// `a * 2^by` for integers `by`.
#[inline(always)]
fn scale(a: f64, by: f64) -> f64 {
    if by.abs() <= 1000.0 {
        a * f64::from_bits(((by as i64 + 1023) as u64) << 52)
    } else {
        scaled(a, by)
    }
}

/// One bit for every lane.
#[inline(always)]
fn mask(f: impl Fn(usize) -> bool) -> u8 {
    (0..8).fold(0, |mask, l| mask | u8::from(f(l)) << l)
}

#[inline(always)]
pub(crate) fn _mm512_setzero_si512() -> __m512i {
    __m512i([0; 8])
}
#[inline(always)]
pub(crate) fn _mm512_set1_epi64(x: i64) -> __m512i {
    __m512i([x as u64; 8])
}
#[inline(always)]
pub(crate) fn _mm512_setzero_pd() -> __m512d {
    __m512d([0.0; 8])
}
#[inline(always)]
pub(crate) fn _mm512_set1_pd(x: f64) -> __m512d {
    __m512d([x; 8])
}
#[inline(always)]
pub(crate) unsafe fn _mm512_load_si512(from: *const __m512i) -> __m512i {
    unsafe { *from }
}
#[inline(always)]
pub(crate) unsafe fn _mm512_store_si512(to: *mut __m512i, x: __m512i) {
    unsafe { *to = x }
}
#[inline(always)]
pub(crate) unsafe fn _mm512_load_pd(from: *const f64) -> __m512d {
    unsafe { *from.cast() }
}
#[inline(always)]
pub(crate) unsafe fn _mm512_store_pd(to: *mut f64, x: __m512d) {
    unsafe { *to.cast() = x }
}
#[inline(always)]
pub(crate) fn _mm512_castsi512_pd(x: __m512i) -> __m512d {
    __m512d(x.0.map(f64::from_bits))
}
#[inline(always)]
pub(crate) fn _mm512_srli_epi64<const BY: u32>(a: __m512i) -> __m512i {
    __m512i(a.0.map(|a| a >> BY))
}
#[inline(always)]
pub(crate) fn _mm512_slli_epi64<const BY: u32>(a: __m512i) -> __m512i {
    __m512i(a.0.map(|a| a << BY))
}
#[inline(always)]
pub(crate) fn _mm512_srai_epi64<const BY: u32>(a: __m512i) -> __m512i {
    __m512i(a.0.map(|a| (a as i64 >> BY) as u64))
}
#[inline(always)]
pub(crate) fn _mm512_mask_mov_epi64(from: __m512i, mask: u8, a: __m512i) -> __m512i {
    __m512i(array(|l| {
        if mask >> l & 1 == 1 {
            a.0[l]
        } else {
            from.0[l]
        }
    }))
}
/// Reads all eight numbers; the callers pass whole vectors.
#[inline(always)]
pub(crate) unsafe fn _mm512_maskz_load_epi64(mask: u8, from: *const i64) -> __m512i {
    _mm512_mask_mov_epi64(_mm512_setzero_si512(), mask, unsafe { *from.cast() })
}
/// Reads all eight numbers; the callers pass whole vectors.
#[inline(always)]
pub(crate) unsafe fn _mm512_maskz_load_pd(mask: u8, from: *const f64) -> __m512d {
    _mm512_castsi512_pd(unsafe { _mm512_maskz_load_epi64(mask, from.cast()) })
}
#[inline(always)]
pub(crate) fn _mm512_testn_epi64_mask(a: __m512i, b: __m512i) -> u8 {
    mask(|l| a.0[l] & b.0[l] == 0)
}
#[inline(always)]
pub(crate) fn _mm512_test_epi64_mask(a: __m512i, b: __m512i) -> u8 {
    mask(|l| a.0[l] & b.0[l] != 0)
}
#[inline(always)]
pub(crate) fn _mm512_cmpneq_epi64_mask(a: __m512i, b: __m512i) -> u8 {
    mask(|l| a.0[l] != b.0[l])
}
#[inline(always)]
pub(crate) fn _mm512_cmpgt_epu64_mask(a: __m512i, b: __m512i) -> u8 {
    mask(|l| a.0[l] > b.0[l])
}
#[inline(always)]
pub(crate) fn _mm512_cmplt_epu64_mask(a: __m512i, b: __m512i) -> u8 {
    mask(|l| a.0[l] < b.0[l])
}
#[inline(always)]
pub(crate) fn _mm512_movepi64_mask(a: __m512i) -> u8 {
    mask(|l| a.0[l] >> 63 == 1)
}
/// The two comparisons that the kernels need.
#[inline(always)]
pub(crate) fn _mm512_cmp_pd_mask<const HOW: i32>(a: __m512d, b: __m512d) -> u8 {
    const { assert!(HOW == _CMP_EQ_OQ || HOW == _CMP_LE_OQ) }
    if HOW == _CMP_EQ_OQ {
        mask(|l| a.0[l] == b.0[l])
    } else {
        mask(|l| a.0[l] <= b.0[l])
    }
}
#[inline(always)]
pub(crate) fn _mm512_cvtepi32_epi64(a: __m256i) -> __m512i {
    __m512i(a.0.map(|a| i64::from(a) as u64))
}
#[inline(always)]
pub(crate) fn _mm512_cvtepi64_pd(a: __m512i) -> __m512d {
    __m512d(a.0.map(|a| a as i64 as f64))
}
/// What does not fit gives the smallest integer, as the instruction does.
#[inline(always)]
pub(crate) fn _mm512_cvttpd_epi64(a: __m512d) -> __m512i {
    let limit = (1_u64 << 63) as f64;
    let fits = |a: f64| a >= -limit && a < limit;
    __m512i(a.0.map(|a| if fits(a) { a as i64 as u64 } else { 1 << 63 }))
}
/// Rounded to the nearest, halves to the even one.
#[inline(always)]
pub(crate) fn _mm512_cvtpd_epi64(a: __m512d) -> __m512i {
    _mm512_cvttpd_epi64(__m512d(a.0.map(f64::round_ties_even)))
}
#[inline(always)]
pub(crate) fn _mm512_reduce_min_pd(a: __m512d) -> f64 {
    let least = |a: f64, b: f64| if a < b { a } else { b };
    let four: [f64; 4] = array(|l| least(a.0[l], a.0[l + 4]));
    least(least(four[0], four[2]), least(four[1], four[3]))
}
#[inline(always)]
pub(crate) fn _mm256_set1_epi32(x: i32) -> __m256i {
    __m256i([x; 8])
}
#[inline(always)]
pub(crate) unsafe fn _mm256_loadu_si256(from: *const __m256i) -> __m256i {
    unsafe { from.read_unaligned() }
}
#[inline(always)]
pub(crate) unsafe fn _mm256_storeu_si256(to: *mut __m256i, x: __m256i) {
    unsafe { to.write_unaligned(x) }
}
/// A hint, which nobody takes here.
#[inline(always)]
pub(crate) unsafe fn _mm_prefetch<const HINT: i32>(_: *const i8) {}
