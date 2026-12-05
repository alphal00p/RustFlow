//! Bit-for-bit agreement of the register kernels with the allocating formulas.
use super::kernel::{Kernel, Raw, copy, integer_is_exact};
use super::*;

/// Same precision, sign bit (including zeros and NaN) and value.
fn same_float(a: &Float, b: &Float) -> bool {
    a.prec() == b.prec()
        && a.as_raw().is_sign_negative() == b.as_raw().is_sign_negative()
        && a.as_raw().is_nan() == b.as_raw().is_nan()
        && (a.as_raw().is_nan() || a.as_raw() == b.as_raw())
}

fn assert_same(actual: &ComplexFloat, expected: &ComplexFloat, context: &str) {
    assert!(
        same_float(&actual.re, &expected.re) && same_float(&actual.im, &expected.im),
        "{context}: {actual:?} != {expected:?}"
    );
}

/// The original `Precision::scale`, independent of its native fast paths.
fn reference_scale(p: Precision, a: &ComplexFloat, n: i64, d: i64) -> ComplexFloat {
    if n == 1 && d != 0 && p.finite(a) {
        return p.div(a, &p.i(d));
    }
    p.div(&p.mul(a, &p.i(n)), &p.i(d))
}

/// A NaN whose sign bit is set. Rug's negation and clone do not set it.
fn negative_nan(bits: u32) -> Float {
    let mut nan = rug::Float::with_val(bits, f64::NAN);
    // SAFETY: an initialized Rug NaN; only its sign field changes.
    unsafe { (*nan.as_raw_mut()).sign = -1 };
    assert!(nan.is_nan() && nan.is_sign_negative());
    Float::from_raw(nan)
}

fn negative_nan_part(a: &ComplexFloat) -> bool {
    [&a.re, &a.im]
        .into_iter()
        .any(|x| x.as_raw().is_nan() && x.as_raw().is_sign_negative())
}

fn values(p: Precision) -> Vec<ComplexFloat> {
    let storage = Precision {
        bits: p.bits.saturating_mul(2).max(8),
    };
    let real = |x: f64| Float::with_val(p.bits, x);
    let mut reals = vec![
        real(0.0),
        real(-0.0),
        real(1.0),
        real(-3.0),
        real(f64::INFINITY),
        real(f64::NEG_INFINITY),
        real(f64::NAN),
        negative_nan(p.bits),
        storage.rational(&Rational::from((1, 3))).re,
        storage.rational(&Rational::from((-22, 7))).re,
    ];
    if rug::float::exp_max() > 64 {
        // Products of these overflow or underflow in the default range, and
        // the higher-precision ones exercise mixed-precision rounding.
        let max = rug::float::exp_max();
        let min = rug::float::exp_min();
        reals.push(Float::from_raw(
            rug::Float::with_val(storage.bits, 3) << (max - 3),
        ));
        reals.push(Float::from_raw(
            -(rug::Float::with_val(storage.bits, 5) >> (-(min + 2))),
        ));
    } else {
        reals.push(Float::from_raw(
            rug::Float::with_val(storage.bits, 3) << (rug::float::exp_max() - 3),
        ));
        reals.push(Float::from_raw(
            rug::Float::with_val(storage.bits, 1) << (rug::float::exp_min() + 1),
        ));
    }
    let mut out = Vec::new();
    for (i, re) in reals.iter().enumerate() {
        for im in reals.iter().skip(i % 3).step_by(3) {
            // `copy` keeps the NaN sign that `clone` would drop.
            out.push(ComplexFloat::new(
                Float::from_raw(copy(re.as_raw())),
                Float::from_raw(copy(im.as_raw())),
            ));
        }
    }
    assert!(out.iter().any(negative_nan_part) && out.iter().any(|a| {
        [&a.re, &a.im].into_iter().any(|x| x.as_raw().is_nan() && !x.as_raw().is_sign_negative())
    }));
    out
}

fn check_precision(p: Precision) {
    let values = values(p);
    let mut kernel = Kernel::new(p);
    let mut out = Raw::zero(p);
    let mut negative_nan_operations = 0;
    let mut public_mul_scale_hits = 0;
    let mut public_div_scale_hits = 0;
    for a in &values {
        for b in &values {
            if negative_nan_part(a) || negative_nan_part(b) {
                // Each of div, mul_add, mul_sub and horner below sees it.
                negative_nan_operations += 1;
            }
            kernel.div(&mut out, a, b);
            assert_same(&out.to_complex(), &p.div(a, b), "div");
            let mut sum = Raw::zero(p);
            let mut expected = p.zero();
            for (x, y) in [(a, b), (b, a), (a, a)] {
                kernel.mul_add(&mut sum, x, y);
                expected = p.add(&expected, &p.mul(x, y));
                assert_same(&sum.to_complex(), &expected, "mul_add");
                kernel.mul_sub(&mut sum, y, b);
                expected = p.sub(&expected, &p.mul(y, b));
                assert_same(&sum.to_complex(), &expected, "mul_sub");
            }
            let mut acc = Raw::zero(p);
            let mut expected = p.zero();
            for addend in [a, b, a] {
                kernel.horner(&mut acc, b, addend);
                expected = p.add(&p.mul(&expected, b), addend);
                assert_same(&acc.to_complex(), &expected, "horner");
            }
        }
        for k in [-7i64, -1, 1, 2, 3, 150, 1 << 40, i64::MAX, i64::MIN] {
            for (n, d) in [(k, 1), (1, k)] {
                let before = native_scale_hits();
                let actual = p.scale(a, n, d);
                let hit = native_scale_hits() - before;
                let expect_hit = p.finite(a)
                    && ((n == 1 && integer_is_exact(p.bits, d))
                        || (d == 1 && integer_is_exact(p.bits, n)));
                assert_eq!(
                    hit,
                    usize::from(expect_hit),
                    "public scale({n}, {d}) dispatch at {} bits",
                    p.bits
                );
                if hit == 1 {
                    if n == 1 {
                        public_div_scale_hits += 1;
                    } else {
                        public_mul_scale_hits += 1;
                    }
                }
                assert_same(
                    &actual,
                    &reference_scale(p, a, n, d),
                    &format!("scale({n}, {d}) at {} bits", p.bits),
                );
            }
            if kernel.scale_integer(&mut out, a, k) {
                assert_same(&out.to_complex(), &reference_scale(p, a, k, 1), "scale_integer");
            } else {
                assert!(
                    !p.finite(a)
                        || !integer_is_exact(p.bits, k)
                        || !p.finite(&reference_scale(p, a, k, 1))
                );
            }
        }
        for (n, d) in [(0, 1), (2, 3), (1, 0), (0, 0), (-5, 7)] {
            let before = native_scale_hits();
            let actual = p.scale(a, n, d);
            assert_eq!(
                native_scale_hits() - before,
                0,
                "general scale({n}, {d}) unexpectedly used native fast path"
            );
            assert_same(&actual, &reference_scale(p, a, n, d), "general scale");
        }
    }
    assert!(negative_nan_operations > 0, "no negative NaN reached the kernels");
    if rug::float::exp_min() <= 1 && rug::float::exp_max() >= 64 {
        assert!(
            public_div_scale_hits > 0 && public_mul_scale_hits > 0,
            "public Precision::scale did not exercise both native paths at {} bits",
            p.bits
        );
    } else {
        assert_eq!(
            public_div_scale_hits + public_mul_scale_hits,
            0,
            "public Precision::scale used native fast path outside [1, 64] exponent range"
        );
    }
}

#[test]
fn register_kernels_match_allocating_formulas() {
    for bits in [1, 2, 53, 63, 64, 65, 201, 933, 1040] {
        check_precision(Precision { bits });
    }
}

#[test]
fn register_kernels_match_in_narrow_exponent_ranges() {
    use std::ffi::{c_int, c_long};
    unsafe extern "C" {
        fn mpfr_buildopt_tls_p() -> c_int;
        fn mpfr_set_emin(exponent: c_long) -> c_int;
        fn mpfr_set_emax(exponent: c_long) -> c_int;
    }
    // SAFETY: a query without pointers. Narrow only thread-local limits.
    if unsafe { mpfr_buildopt_tls_p() } == 0 {
        return;
    }
    // A fresh thread, so the narrowed limits never reach another test.
    std::thread::spawn(|| {
        for (min, max) in [(-40, 40), (-8, 3), (-3, 0), (0, 70), (2, 80), (-1000, 63)] {
            // SAFETY: ordered limits on this short-lived thread only.
            unsafe {
                assert_eq!(mpfr_set_emin(-1_000_000), 0);
                assert_eq!(mpfr_set_emax(1_000_000), 0);
                assert_eq!(mpfr_set_emin(min), 0);
                assert_eq!(mpfr_set_emax(max), 0);
            }
            for bits in [2, 53, 201] {
                check_precision(Precision { bits });
            }
            for k in [1i64, 2, 3, 63] {
                assert_eq!(integer_is_exact(201, k), min <= 1 && max >= 64);
            }
        }
    })
    .join()
    .unwrap();
}
