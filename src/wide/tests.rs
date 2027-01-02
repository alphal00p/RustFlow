//! Every function against the instruction whose name it has; where the processor has no
//! AVX-512, those for AVX2 against the plain ones.
use super::Way;

const CASES: u64 = 20_000;

fn next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let x = (*state ^ (*state >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    let x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Integers of all sizes, and those next to the edges of a limb.
fn integer(state: &mut u64) -> u64 {
    let (x, how) = (next(state), next(state));
    match how % 8 {
        0 => 0,
        1 => u64::MAX,
        2 => (1 << 52) - 1 - (x & 3),
        3 => (1 << 51) + (x & 3) - 1,
        4 => 1 << (x & 63),
        5 => (x as i64 >> (how >> 8 & 63)) as u64,
        _ => x >> (how >> 8 & 63),
    }
}

/// Numbers with exponents of the size `range` around one, some of them zero.
fn number(state: &mut u64, range: u64) -> f64 {
    let (x, how) = (next(state), next(state));
    let exponent = 1023 - range + how % (2 * range);
    let bits = x & ((1 << 63) | ((1 << 52) - 1)) | exponent << 52;
    if how >> 60 == 0 {
        0.0
    } else {
        f64::from_bits(bits)
    }
}

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct At([u64; 8]);

macro_rules! same {
    ($ours:ident $real:ident $seed:ident, $($name:ident$(::<$by:literal>)?($($x:ident: $kind:ident),*) -> $out:ident;)*) => {$(
        $(let $x = At(std::array::from_fn(|_| same!(@make $kind $seed)));)*
        let ours = same!(@back $out $ours::$name$(::<$by>)?($(same!(@give $kind $ours $x)),*));
        let theirs = same!(@back $out $real::$name$(::<$by>)?($(same!(@give $kind $real $x)),*));
        assert_eq!(ours, theirs, "{} {:x?}", stringify!($name), [$($x.0),*]);
    )*};
    (@make whole $seed:ident) => { integer(&mut $seed) };
    (@make shift $seed:ident) => { next(&mut $seed) % 70 };
    (@make small $seed:ident) => { number(&mut $seed, 60).to_bits() };
    (@make wide $seed:ident) => { number(&mut $seed, 1022).to_bits() };
    (@make power $seed:ident) => { ((next(&mut $seed) % 4401) as f64 - 2200.0).to_bits() };
    (@make mask $seed:ident) => { next(&mut $seed) };
    (@give whole $m:ident $x:ident) => { std::mem::transmute::<At, $m::__m512i>($x) };
    (@give shift $m:ident $x:ident) => { std::mem::transmute::<At, $m::__m512i>($x) };
    (@give small $m:ident $x:ident) => { std::mem::transmute::<At, $m::__m512d>($x) };
    (@give wide $m:ident $x:ident) => { std::mem::transmute::<At, $m::__m512d>($x) };
    (@give power $m:ident $x:ident) => { std::mem::transmute::<At, $m::__m512d>($x) };
    (@give mask $m:ident $x:ident) => { $x.0[0] as u8 };
    (@back vector $value:expr) => { std::mem::transmute::<_, At>($value).0 };
    (@back mask $value:expr) => { u64::from($value) };
    (@back real $value:expr) => { $value.to_bits() };
}

/// `$ours` against `$real`, in a function for the instructions of both.
macro_rules! compared {
    ($test:ident, $ours:ident, $real:ident, $features:literal) => {
        #[target_feature(enable = $features)]
        unsafe fn $test(mut seed: u64) {
            use super::{$ours, $real};
            unsafe {
                same! { $ours $real seed,
                    _mm512_add_epi64(a: whole, b: whole) -> vector;
                    _mm512_sub_epi64(a: whole, b: whole) -> vector;
                    _mm512_and_si512(a: whole, b: whole) -> vector;
                    _mm512_or_si512(a: whole, b: whole) -> vector;
                    _mm512_xor_si512(a: whole, b: whole) -> vector;
                    _mm512_andnot_si512(a: whole, b: whole) -> vector;
                    _mm512_srlv_epi64(a: whole, b: shift) -> vector;
                    _mm512_sllv_epi64(a: whole, b: shift) -> vector;
                    _mm512_srav_epi64(a: whole, b: shift) -> vector;
                    _mm512_max_epi64(a: whole, b: whole) -> vector;
                    _mm512_min_epi64(a: whole, b: whole) -> vector;
                    _mm512_min_epu64(a: whole, b: whole) -> vector;
                    _mm512_mullo_epi64(a: whole, b: whole) -> vector;
                    _mm512_madd52lo_epu64(s: whole, a: whole, b: whole) -> vector;
                    _mm512_madd52hi_epu64(s: whole, a: whole, b: whole) -> vector;
                    _mm512_srli_epi64::<50>(a: whole) -> vector;
                    _mm512_slli_epi64::<17>(a: whole) -> vector;
                    _mm512_srai_epi64::<2>(a: whole) -> vector;
                    _mm512_srai_epi64::<52>(a: whole) -> vector;
                    _mm512_srai_epi64::<63>(a: whole) -> vector;
                    _mm512_lzcnt_epi64(a: whole) -> vector;
                    _mm512_cvtepi64_pd(a: whole) -> vector;
                    _mm512_mask_mov_epi64(a: whole, m: mask, b: whole) -> vector;
                    _mm512_mask_sub_epi64(a: whole, m: mask, b: whole, c: whole) -> vector;
                    _mm512_mask_add_epi64(a: whole, m: mask, b: whole, c: whole) -> vector;
                    _mm512_mask_xor_epi64(a: whole, m: mask, b: whole, c: whole) -> vector;
                    _mm512_test_epi64_mask(a: whole, b: whole) -> mask;
                    _mm512_testn_epi64_mask(a: whole, b: whole) -> mask;
                    _mm512_cmpneq_epi64_mask(a: whole, b: whole) -> mask;
                    _mm512_cmpgt_epu64_mask(a: whole, b: whole) -> mask;
                    _mm512_cmplt_epu64_mask(a: whole, b: whole) -> mask;
                    _mm512_movepi64_mask(a: whole) -> mask;
                    _mm512_add_pd(a: small, b: small) -> vector;
                    _mm512_sub_pd(a: small, b: small) -> vector;
                    _mm512_mul_pd(a: wide, b: wide) -> vector;
                    _mm512_div_pd(a: wide, b: wide) -> vector;
                    _mm512_max_pd(a: wide, b: wide) -> vector;
                    _mm512_fmadd_pd(a: small, b: small, c: small) -> vector;
                    _mm512_fnmadd_pd(a: small, b: small, c: small) -> vector;
                    _mm512_fmsub_pd(a: small, b: small, c: small) -> vector;
                    _mm512_abs_pd(a: wide) -> vector;
                    _mm512_mask_sub_pd(a: small, m: mask, b: small, c: small) -> vector;
                    _mm512_mask_mul_pd(a: small, m: mask, b: small, c: small) -> vector;
                    _mm512_reduce_min_pd(a: wide) -> real;
                    _mm512_getexp_pd(a: wide) -> vector;
                    _mm512_cvttpd_epi64(a: small) -> vector;
                    _mm512_cvtpd_epi64(a: small) -> vector;
                    _mm512_castsi512_pd(a: whole) -> vector;
                }
                // Powers that are integers, also those far beyond the exponents that exist.
                same! { $ours $real seed, _mm512_scalef_pd(a: wide, b: power) -> vector; }
                let half = At(std::array::from_fn(|_| integer(&mut seed)));
                let from = std::ptr::from_ref(&half);
                let ours: At = std::mem::transmute($ours::_mm512_cvtepi32_epi64(*from.cast()));
                let theirs: At = std::mem::transmute($real::_mm512_cvtepi32_epi64(*from.cast()));
                assert_eq!(ours.0, theirs.0);
                let x = At(std::array::from_fn(|_| next(&mut seed)));
                let (from, mask) = (x.0.as_ptr(), next(&mut seed) as u8);
                let ours: At =
                    std::mem::transmute($ours::_mm512_maskz_load_epi64(mask, from.cast()));
                let theirs: At =
                    std::mem::transmute($real::_mm512_maskz_load_epi64(mask, from.cast()));
                assert_eq!(ours.0, theirs.0);
                let (a, b) = (number(&mut seed, 2), number(&mut seed, 2));
                let [x, y] = [a, b].map(|x| $ours::_mm512_set1_pd(x));
                let [v, w] = [a, b].map(|x| $real::_mm512_set1_pd(x));
                for (ours, theirs) in [
                    (
                        $ours::_mm512_cmp_pd_mask::<{ $ours::_CMP_LE_OQ }>(x, y),
                        $real::_mm512_cmp_pd_mask::<{ $real::_CMP_LE_OQ }>(v, w),
                    ),
                    (
                        $ours::_mm512_cmp_pd_mask::<{ $ours::_CMP_EQ_OQ }>(x, x),
                        $real::_mm512_cmp_pd_mask::<{ $real::_CMP_EQ_OQ }>(v, v),
                    ),
                ] {
                    assert_eq!(ours, theirs);
                }
            }
        }
    };
}

compared!(
    avx2_as_avx512,
    avx2,
    avx512,
    "avx512f,avx512dq,avx512cd,avx512ifma,avx2,fma"
);
compared!(
    plain_as_avx512,
    plain,
    avx512,
    "avx512f,avx512dq,avx512cd,avx512ifma"
);
compared!(avx2_as_plain, avx2, plain, "avx2,fma,bmi2,lzcnt");

#[test]
fn every_function_gives_the_bits_of_its_instruction() {
    let all = Way::all();
    let first = all[0];
    for seed in (0..CASES).map(|seed| seed.wrapping_mul(0x1234_5678_9abc_def1)) {
        // SAFETY: the processor has the instructions.
        unsafe {
            match first {
                Way::Avx512(_) => {
                    avx2_as_avx512(seed);
                    plain_as_avx512(seed);
                }
                Way::Avx2(_) => avx2_as_plain(seed),
                Way::Plain => {}
            }
        }
    }
}

#[test]
fn the_ways_have_the_names_of_the_variable() {
    let all = Way::all();
    assert!(
        all.iter()
            .rev()
            .zip(["plain", "avx2", "avx512"])
            .all(|(way, name)| {
                // Processors with AVX-512 have AVX2.
                way.name() == name
            })
    );
    assert!(all.contains(&Way::best()));
}
