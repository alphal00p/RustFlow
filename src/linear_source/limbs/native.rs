// Included by the modules `avx512` and `avx2` of `vector.rs`, see `src/wide/mod.rs`.

/// The operations with the instructions of this module. The methods become single
/// instructions only inside a function that is compiled for these instructions, and only
/// such a function may use the value.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Native;

// SAFETY of every block: the processor has the instructions, or nobody may use a
// `Native`; loads and stores go through references to 64 bytes.
impl Vector for Native {
    type V = __m512i;

    #[inline(always)]
    fn load(self, from: &Lanes) -> Self::V {
        unsafe { _mm512_load_si512(from.0.as_ptr().cast()) }
    }
    #[inline(always)]
    fn store(self, to: &mut Lanes, v: Self::V) {
        const { assert!(size_of::<Lanes>() == 8 * LANES && align_of::<Lanes>() == 64) }
        unsafe { _mm512_store_si512(to.0.as_mut_ptr().cast(), v) }
    }
    #[inline(always)]
    fn splat(self, x: u64) -> Self::V {
        unsafe { _mm512_set1_epi64(x as i64) }
    }
    #[inline(always)]
    fn add(self, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_add_epi64(a, b) }
    }
    #[inline(always)]
    fn sub(self, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_sub_epi64(a, b) }
    }
    #[inline(always)]
    fn and(self, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_and_si512(a, b) }
    }
    #[inline(always)]
    fn or(self, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_or_si512(a, b) }
    }
    #[inline(always)]
    fn xor(self, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_xor_si512(a, b) }
    }
    #[inline(always)]
    fn sub_where(self, mask: u8, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_mask_sub_epi64(a, mask, a, b) }
    }
    #[inline(always)]
    fn select(self, mask: u8, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_mask_mov_epi64(a, mask, b) }
    }
    #[inline(always)]
    fn test(self, a: Self::V, b: Self::V) -> u8 {
        unsafe { _mm512_test_epi64_mask(a, b) }
    }
    #[inline(always)]
    fn carry(self, a: Self::V) -> Self::V {
        unsafe { _mm512_srai_epi64::<LIMB_BITS>(a) }
    }
    #[inline(always)]
    fn sign(self, a: Self::V) -> Self::V {
        unsafe { _mm512_srai_epi64::<63>(a) }
    }
    #[inline(always)]
    fn lower(self, a: Self::V, by: Self::V) -> Self::V {
        unsafe { _mm512_srlv_epi64(a, _mm512_and_si512(by, _mm512_set1_epi64(63))) }
    }
    #[inline(always)]
    fn raise(self, a: Self::V, by: Self::V) -> Self::V {
        unsafe { _mm512_sllv_epi64(a, _mm512_and_si512(by, _mm512_set1_epi64(63))) }
    }
    #[inline(always)]
    fn add_low(self, sum: Self::V, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_madd52lo_epu64(sum, a, b) }
    }
    #[inline(always)]
    fn add_high(self, sum: Self::V, a: Self::V, b: Self::V) -> Self::V {
        unsafe { _mm512_madd52hi_epu64(sum, a, b) }
    }
    #[inline(always)]
    fn prefetch(self, numbers: &[Lanes]) {
        for number in numbers {
            unsafe { _mm_prefetch::<_MM_HINT_T0>(number.0.as_ptr().cast()) }
        }
    }
}
