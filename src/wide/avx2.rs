//! Eight 64-bit lanes as two vectors of AVX2, under the names of the AVX-512
//! intrinsics that the kernels use. Every function gives the same bits as the
//! instruction whose name it has, for all arguments that the kernels can have; where
//! the arguments are restricted, it says so.
//!
//! The functions are compiled for AVX2 themselves. With `inline(always)` and without the
//! instructions, as a method of a trait has to be, every instruction in them could stay a
//! call. All callers run only with a [`Way`](super::Way) that says so.
#![allow(non_camel_case_types, clippy::missing_safety_doc, unused_unsafe)]

pub(crate) use super::array;
use super::{exponent_of, scaled};
pub(crate) use crate::linear_source::NATIVE_2 as NATIVE;
pub(crate) use featured_avx2 as featured;
pub(crate) use std::arch::x86_64::*;

#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
pub(crate) struct __m512i(__m256i, __m256i);
#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
pub(crate) struct __m512d(__m256d, __m256d);

const LIMB: i64 = (1 << 52) - 1;

/// The same function on both halves.
macro_rules! both {
    ($($name:ident($($x:ident),*) -> $kind:ident = $half:expr;)*) => {$(
        #[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
        pub(crate) fn $name($($x: $kind),*) -> $kind {
            // SAFETY: see the head of the file.
            #[allow(clippy::redundant_closure_call)]
            unsafe {
                let half = $half;
                $kind(half($($x.0),*), half($($x.1),*))
            }
        }
    )*};
}

both! {
    _mm512_add_epi64(a, b) -> __m512i = |a, b| _mm256_add_epi64(a, b);
    _mm512_sub_epi64(a, b) -> __m512i = |a, b| _mm256_sub_epi64(a, b);
    _mm512_and_si512(a, b) -> __m512i = |a, b| _mm256_and_si256(a, b);
    _mm512_or_si512(a, b) -> __m512i = |a, b| _mm256_or_si256(a, b);
    _mm512_xor_si512(a, b) -> __m512i = |a, b| _mm256_xor_si256(a, b);
    _mm512_andnot_si512(a, b) -> __m512i = |a, b| _mm256_andnot_si256(a, b);
    _mm512_srlv_epi64(a, by) -> __m512i = |a, by| _mm256_srlv_epi64(a, by);
    _mm512_sllv_epi64(a, by) -> __m512i = |a, by| _mm256_sllv_epi64(a, by);
    _mm512_srav_epi64(a, by) -> __m512i = |a, by| {
        // Shifts by 64 and more give the sign: of `a ^ sign` nothing is left then.
        let sign = negative(a);
        _mm256_xor_si256(_mm256_srlv_epi64(_mm256_xor_si256(a, sign), by), sign)
    };
    _mm512_max_epi64(a, b) -> __m512i = |a, b| _mm256_blendv_epi8(b, a, _mm256_cmpgt_epi64(a, b));
    _mm512_min_epi64(a, b) -> __m512i = |a, b| _mm256_blendv_epi8(a, b, _mm256_cmpgt_epi64(a, b));
    _mm512_min_epu64(a, b) -> __m512i = |a, b| _mm256_blendv_epi8(a, b, above(a, b));
    _mm512_mullo_epi64(a, b) -> __m512i = |a, b| {
        let cross = _mm256_add_epi64(
            _mm256_mul_epu32(_mm256_srli_epi64::<32>(a), b),
            _mm256_mul_epu32(a, _mm256_srli_epi64::<32>(b)),
        );
        _mm256_add_epi64(_mm256_mul_epu32(a, b), _mm256_slli_epi64::<32>(cross))
    };
    _mm512_add_pd(a, b) -> __m512d = |a, b| _mm256_add_pd(a, b);
    _mm512_sub_pd(a, b) -> __m512d = |a, b| _mm256_sub_pd(a, b);
    _mm512_mul_pd(a, b) -> __m512d = |a, b| _mm256_mul_pd(a, b);
    _mm512_div_pd(a, b) -> __m512d = |a, b| _mm256_div_pd(a, b);
    _mm512_max_pd(a, b) -> __m512d = |a, b| _mm256_max_pd(a, b);
    _mm512_fmadd_pd(a, b, c) -> __m512d = |a, b, c| _mm256_fmadd_pd(a, b, c);
    _mm512_fnmadd_pd(a, b, c) -> __m512d = |a, b, c| _mm256_fnmadd_pd(a, b, c);
    _mm512_fmsub_pd(a, b, c) -> __m512d = |a, b, c| _mm256_fmsub_pd(a, b, c);
    _mm512_abs_pd(a) -> __m512d = |a| _mm256_andnot_pd(_mm256_set1_pd(-0.0), a);
}

/// All bits of the lanes that are negative as signed numbers.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
unsafe fn negative(a: __m256i) -> __m256i {
    unsafe { _mm256_cmpgt_epi64(_mm256_setzero_si256(), a) }
}

/// All bits of the lanes in which `a > b` without signs.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
unsafe fn above(a: __m256i, b: __m256i) -> __m256i {
    unsafe {
        let top = _mm256_set1_epi64x(i64::MIN);
        _mm256_cmpgt_epi64(_mm256_xor_si256(a, top), _mm256_xor_si256(b, top))
    }
}

/// The highest bit of every lane.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
unsafe fn tops(a: __m256i, b: __m256i) -> u8 {
    unsafe {
        let low = _mm256_movemask_pd(_mm256_castsi256_pd(a));
        (low | _mm256_movemask_pd(_mm256_castsi256_pd(b)) << 4) as u8
    }
}

/// All bits of the lanes of the mask.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
unsafe fn lanes_of(mask: u8) -> [__m256i; 2] {
    unsafe {
        let all = _mm256_set1_epi64x(i64::from(mask));
        let bits = [
            _mm256_setr_epi64x(1, 2, 4, 8),
            _mm256_setr_epi64x(16, 32, 64, 128),
        ];
        let half = |bit| _mm256_cmpeq_epi64(_mm256_and_si256(all, bit), bit);
        [half(bits[0]), half(bits[1])]
    }
}

/// The low 52 bits as a number.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
unsafe fn real_of(a: __m256i) -> __m256d {
    unsafe {
        let one = _mm256_set1_pd((1_u64 << 52) as f64);
        let limb = _mm256_and_si256(a, _mm256_set1_epi64x(LIMB));
        _mm256_sub_pd(
            _mm256_castsi256_pd(_mm256_or_si256(limb, _mm256_castpd_si256(one))),
            one,
        )
    }
}

/// The high part of the product of the low 52 bits, rounded to the nearest integer, as
/// the low 52 bits of a vector, and the signed rest plus `2^51` as those of another one.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
unsafe fn product(a: __m256i, b: __m256i) -> (__m256i, __m256i) {
    unsafe {
        let (a, b) = (real_of(a), real_of(b));
        let unit = _mm256_set1_pd((1_u128 << 104) as f64);
        // A multiple of 2^52: the last place of numbers from 2^104 to 2^105.
        let high = _mm256_fmadd_pd(a, b, unit);
        let rest = _mm256_fmsub_pd(a, b, _mm256_sub_pd(high, unit));
        // From -2^51 to 2^51, so the sum has the exponent of 2^52.
        let rest = _mm256_add_pd(rest, _mm256_set1_pd(1.5 * (1_u64 << 52) as f64));
        (_mm256_castpd_si256(high), _mm256_castpd_si256(rest))
    }
}

both! {
    _mm512_madd52lo_epu64(sum, a, b) -> __m512i = |sum, a, b| {
        let rest = _mm256_xor_si256(product(a, b).1, _mm256_set1_epi64x(1 << 51));
        _mm256_add_epi64(sum, _mm256_and_si256(rest, _mm256_set1_epi64x(LIMB)))
    };
    _mm512_madd52hi_epu64(sum, a, b) -> __m512i = |sum, a, b| {
        let (high, rest) = product(a, b);
        // The bits of the sum 2^52 + 2^51 + rest grow with it.
        let middle = _mm256_castpd_si256(_mm256_set1_pd(1.5 * (1_u64 << 52) as f64));
        let borrow = _mm256_cmpgt_epi64(middle, rest);
        let high = _mm256_sub_epi64(high, _mm256_castpd_si256(_mm256_set1_pd((1_u128 << 104) as f64)));
        _mm256_add_epi64(sum, _mm256_add_epi64(high, borrow))
    };
}

#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_setzero_si512() -> __m512i {
    _mm512_set1_epi64(0)
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_set1_epi64(x: i64) -> __m512i {
    let all = unsafe { _mm256_set1_epi64x(x) };
    __m512i(all, all)
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_setzero_pd() -> __m512d {
    _mm512_set1_pd(0.0)
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_set1_pd(x: f64) -> __m512d {
    let all = unsafe { _mm256_set1_pd(x) };
    __m512d(all, all)
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) unsafe fn _mm512_load_si512(from: *const __m512i) -> __m512i {
    unsafe { *from }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) unsafe fn _mm512_store_si512(to: *mut __m512i, x: __m512i) {
    unsafe { *to = x }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) unsafe fn _mm512_load_pd(from: *const f64) -> __m512d {
    unsafe { *from.cast() }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) unsafe fn _mm512_store_pd(to: *mut f64, x: __m512d) {
    unsafe { *to.cast() = x }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_castsi512_pd(x: __m512i) -> __m512d {
    unsafe { __m512d(_mm256_castsi256_pd(x.0), _mm256_castsi256_pd(x.1)) }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_srli_epi64<const BY: u32>(a: __m512i) -> __m512i {
    unsafe {
        let by = _mm_cvtsi64_si128(i64::from(BY));
        __m512i(_mm256_srl_epi64(a.0, by), _mm256_srl_epi64(a.1, by))
    }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_slli_epi64<const BY: u32>(a: __m512i) -> __m512i {
    unsafe {
        let by = _mm_cvtsi64_si128(i64::from(BY));
        __m512i(_mm256_sll_epi64(a.0, by), _mm256_sll_epi64(a.1, by))
    }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_srai_epi64<const BY: u32>(a: __m512i) -> __m512i {
    unsafe {
        if BY >= 63 {
            return __m512i(negative(a.0), negative(a.1));
        }
        // With 2^63 added the shift is one without signs.
        let move_up = _mm256_set1_epi64x(i64::MIN);
        let back = _mm256_set1_epi64x(1 << (63 - BY));
        let by = _mm_cvtsi64_si128(i64::from(BY));
        let half = |a| _mm256_sub_epi64(_mm256_srl_epi64(_mm256_xor_si256(a, move_up), by), back);
        __m512i(half(a.0), half(a.1))
    }
}

// Masks: one bit per lane.

#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_mask_mov_epi64(from: __m512i, mask: u8, a: __m512i) -> __m512i {
    unsafe {
        let [low, high] = lanes_of(mask);
        __m512i(
            _mm256_blendv_epi8(from.0, a.0, low),
            _mm256_blendv_epi8(from.1, a.1, high),
        )
    }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
fn select(from: __m512d, mask: u8, a: __m512d) -> __m512d {
    unsafe {
        let [low, high] = lanes_of(mask);
        let (low, high) = (_mm256_castsi256_pd(low), _mm256_castsi256_pd(high));
        __m512d(
            _mm256_blendv_pd(from.0, a.0, low),
            _mm256_blendv_pd(from.1, a.1, high),
        )
    }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_mask_sub_epi64(from: __m512i, mask: u8, a: __m512i, b: __m512i) -> __m512i {
    _mm512_mask_mov_epi64(from, mask, _mm512_sub_epi64(a, b))
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_mask_add_epi64(from: __m512i, mask: u8, a: __m512i, b: __m512i) -> __m512i {
    _mm512_mask_mov_epi64(from, mask, _mm512_add_epi64(a, b))
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_mask_xor_epi64(from: __m512i, mask: u8, a: __m512i, b: __m512i) -> __m512i {
    _mm512_mask_mov_epi64(from, mask, _mm512_xor_si512(a, b))
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_mask_sub_pd(from: __m512d, mask: u8, a: __m512d, b: __m512d) -> __m512d {
    select(from, mask, _mm512_sub_pd(a, b))
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_mask_mul_pd(from: __m512d, mask: u8, a: __m512d, b: __m512d) -> __m512d {
    select(from, mask, _mm512_mul_pd(a, b))
}
/// Reads all eight numbers; the callers pass whole vectors.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) unsafe fn _mm512_maskz_load_epi64(mask: u8, from: *const i64) -> __m512i {
    unsafe {
        let [low, high] = lanes_of(mask);
        let x: __m512i = *from.cast();
        __m512i(_mm256_and_si256(x.0, low), _mm256_and_si256(x.1, high))
    }
}
/// Reads all eight numbers; the callers pass whole vectors.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) unsafe fn _mm512_maskz_load_pd(mask: u8, from: *const f64) -> __m512d {
    _mm512_castsi512_pd(unsafe { _mm512_maskz_load_epi64(mask, from.cast()) })
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_testn_epi64_mask(a: __m512i, b: __m512i) -> u8 {
    unsafe {
        let none = _mm256_setzero_si256();
        let half = |a, b| _mm256_cmpeq_epi64(_mm256_and_si256(a, b), none);
        tops(half(a.0, b.0), half(a.1, b.1))
    }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_test_epi64_mask(a: __m512i, b: __m512i) -> u8 {
    !_mm512_testn_epi64_mask(a, b)
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_cmpneq_epi64_mask(a: __m512i, b: __m512i) -> u8 {
    unsafe { !tops(_mm256_cmpeq_epi64(a.0, b.0), _mm256_cmpeq_epi64(a.1, b.1)) }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_cmpgt_epu64_mask(a: __m512i, b: __m512i) -> u8 {
    unsafe { tops(above(a.0, b.0), above(a.1, b.1)) }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_cmplt_epu64_mask(a: __m512i, b: __m512i) -> u8 {
    _mm512_cmpgt_epu64_mask(b, a)
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_movepi64_mask(a: __m512i) -> u8 {
    unsafe { tops(a.0, a.1) }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_cmp_pd_mask<const HOW: i32>(a: __m512d, b: __m512d) -> u8 {
    unsafe {
        let low = _mm256_movemask_pd(_mm256_cmp_pd::<HOW>(a.0, b.0));
        (low | _mm256_movemask_pd(_mm256_cmp_pd::<HOW>(a.1, b.1)) << 4) as u8
    }
}

// Conversions.

#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_cvtepi32_epi64(a: __m256i) -> __m512i {
    unsafe {
        let (low, high) = (_mm256_castsi256_si128(a), _mm256_extracti128_si256::<1>(a));
        __m512i(_mm256_cvtepi32_epi64(low), _mm256_cvtepi32_epi64(high))
    }
}
/// Signed integers, rounded once: the high part is exact, the sum is the rounding.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_cvtepi64_pd(a: __m512i) -> __m512d {
    unsafe {
        let low_unit = _mm256_set1_pd((1_u64 << 52) as f64);
        // 2^84 + 2^63: the high half with its sign turned, in units 2^32.
        let high_unit = _mm256_set1_pd(((1_u128 << 84) + (1 << 63)) as f64);
        let both_units = _mm256_set1_pd(((1_u128 << 84) + (1 << 63) + (1 << 52)) as f64);
        let half = |a: __m256i| {
            let low = _mm256_blend_epi32::<0b1010_1010>(a, _mm256_castpd_si256(low_unit));
            let high = _mm256_xor_si256(_mm256_srli_epi64::<32>(a), _mm256_castpd_si256(high_unit));
            let high = _mm256_sub_pd(_mm256_castsi256_pd(high), both_units);
            _mm256_add_pd(high, _mm256_castsi256_pd(low))
        };
        __m512d(half(a.0), half(a.1))
    }
}

/// A function of single numbers, for what is rare or has no instruction.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
fn each<A: Copy, B: Copy>(a: &[A; 8], f: impl Fn(A) -> B) -> [B; 8] {
    array(|l| f(a[l]))
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
fn reals(a: __m512d) -> [f64; 8] {
    unsafe { std::mem::transmute(a) }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
fn from_reals(a: [f64; 8]) -> __m512d {
    unsafe {
        __m512d(
            _mm256_loadu_pd(a.as_ptr()),
            _mm256_loadu_pd(a.as_ptr().add(4)),
        )
    }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
fn whole(a: __m512i) -> [i64; 8] {
    unsafe { std::mem::transmute(a) }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
fn from_whole(a: [i64; 8]) -> __m512i {
    unsafe {
        let from = a.as_ptr().cast::<__m256i>();
        __m512i(_mm256_loadu_si256(from), _mm256_loadu_si256(from.add(1)))
    }
}

#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_lzcnt_epi64(a: __m512i) -> __m512i {
    from_whole(each(&whole(a), |x| i64::from(x.leading_zeros())))
}
/// What does not fit gives the smallest integer, as the instruction does.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
fn integer(x: f64) -> i64 {
    unsafe { _mm_cvttsd_si64(_mm_set_sd(x)) }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_cvttpd_epi64(a: __m512d) -> __m512i {
    from_whole(each(&reals(a), |x| integer(x)))
}
/// Rounded to the nearest, halves to the even one.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_cvtpd_epi64(a: __m512d) -> __m512i {
    unsafe {
        let half = |x| _mm256_round_pd::<{ _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC }>(x);
        _mm512_cvttpd_epi64(__m512d(half(a.0), half(a.1)))
    }
}
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_reduce_min_pd(a: __m512d) -> f64 {
    unsafe {
        let a = _mm256_min_pd(a.0, a.1);
        let a = _mm_min_pd(_mm256_castpd256_pd128(a), _mm256_extractf128_pd::<1>(a));
        _mm_cvtsd_f64(_mm_min_sd(a, _mm_permute_pd::<1>(a)))
    }
}
/// The exponent as a number; minus infinity for zero, and infinity or NaN as they are.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_getexp_pd(a: __m512d) -> __m512d {
    from_reals(each(&reals(a), exponent_of))
}
/// `a * 2^by` for integers `by`. If `|by|` is larger than 1000 the product goes in
/// steps, of which at most the last one rounds.
#[inline]
#[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
pub(crate) fn _mm512_scalef_pd(a: __m512d, by: __m512d) -> __m512d {
    unsafe {
        let limit = _mm256_set1_pd(1000.0);
        let none = _mm256_set1_pd(-0.0);
        let large = |by| _mm256_cmp_pd::<_CMP_NLE_UQ>(_mm256_andnot_pd(none, by), limit);
        if _mm256_movemask_pd(_mm256_or_pd(large(by.0), large(by.1))) != 0 {
            let (a, by) = (reals(a), reals(by));
            return from_reals(array(|l| scaled(a[l], by[l])));
        }
        // `by + 1023` is made an integer in the lowest bits by adding 2^52.
        let bias = _mm256_set1_pd((1_u64 << 52) as f64 + 1023.0);
        let half = |a, by| {
            let bits = _mm256_slli_epi64::<52>(_mm256_castpd_si256(_mm256_add_pd(by, bias)));
            _mm256_mul_pd(a, _mm256_castsi256_pd(bits))
        };
        __m512d(half(a.0, by.0), half(a.1, by.1))
    }
}
