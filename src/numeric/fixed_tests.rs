//! The fixed-width kernel against exact rational arithmetic: the proven error
//! bound of every rounded sum, and correctly rounded conversions and quotients.
use super::fixed::{Acc, Complex, ComplexAcc, MAX_LIMBS, Real, div_small};
use rug::{Float as Mpfr, Integer, Rational, float::Round, ops::AssignRound};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// A random `bits`-bit value with binary exponent in `[lo, hi]`, or zero with
/// probability `zero`/1000. `full` sets every significand bit (a carry chain).
fn random(rng: &mut Rng, bits: u32, lo: i32, hi: i32, zero: u64, full: bool) -> Mpfr {
    if zero > 0 && rng.below(1000) < zero {
        return Mpfr::with_val(bits, 0);
    }
    let limbs = bits.div_ceil(64);
    let mut m = Integer::new();
    for _ in 0..limbs {
        m <<= 64;
        m += rng.next();
    }
    m >>= 64 * limbs - bits;
    if full {
        m = (Integer::from(1) << bits) - 1u32;
    }
    m.set_bit(bits - 1, true);
    if rng.below(2) == 1 {
        m = -m;
    }
    let e = lo + rng.below((hi - lo + 1) as u64) as i32;
    Mpfr::with_val(bits, &m) >> (bits as i32 - e)
}

fn exact(x: &Mpfr) -> Rational {
    x.to_rational().unwrap()
}

/// `(L + 1) T 2^(2 - 64(L+1)) (1 + u) Σ|xy| + u |S|`, the module's bound.
fn bound(limbs: usize, bits: u32, terms: usize, abs: &Rational, sum: &Rational) -> Rational {
    let u = Rational::from((1, Integer::from(1) << bits));
    let small = Rational::from((
        Integer::from((limbs as u64 + 1) * terms as u64 * 4),
        Integer::from(1) << (64 * (limbs as u32 + 1)),
    ));
    u.clone() * sum.clone().abs() + small * abs * (Rational::from(1) + u)
}

fn sums<const L: usize, const A: usize>(bits: u32, cases: usize, seed: u64) {
    let mut rng = Rng(seed);
    for case in 0..cases {
        let terms = 1 + rng.below(80) as usize;
        let (lo, hi, zero) = match case % 6 {
            0 => (-3, 3, 0),
            1 => (-400, 400, 100),
            2 => (-30_000, 30_000, 300),
            3 => (0, 0, 0),
            4 => (-1_000_000, -999_990, 20),
            _ => (-70, 70, 50),
        };
        let full = case % 11 == 0;
        let mut operands = (0..terms)
            .map(|_| {
                (
                    random(&mut rng, bits, lo, hi, zero, full),
                    random(&mut rng, bits, lo, hi, zero, full),
                    rng.below(2) == 1,
                )
            })
            .collect::<Vec<_>>();
        if case % 5 == 0 {
            // Exact cancellation, and a tiny survivor next to it.
            let mirror = operands
                .iter()
                .map(|(x, y, s)| (x.clone(), y.clone(), !s))
                .collect::<Vec<_>>();
            operands.extend(mirror);
            operands.push((
                random(&mut rng, bits, lo - 2000, lo - 1990, 0, false),
                random(&mut rng, bits, 0, 0, 0, false),
                false,
            ));
        }
        let mut acc = Acc::<A>::default();
        let (mut sum, mut abs) = (Rational::new(), Rational::new());
        for (x, y, negate) in &operands {
            acc.add_product(
                &Real::<L>::from_mpfr(x).unwrap(),
                &Real::<L>::from_mpfr(y).unwrap(),
                *negate,
            );
            let product = exact(x) * exact(y);
            abs += product.clone().abs();
            if *negate {
                sum -= product;
            } else {
                sum += product;
            }
        }
        let rounded: Real<L> = acc.round(bits);
        assert!(rounded.fits(bits), "L={L} bits={bits} case {case}");
        let error = (exact(&rounded.to_mpfr(bits)) - &sum).abs();
        assert!(
            error <= bound(L, bits, operands.len(), &abs, &sum),
            "error bound, L={L} bits={bits} case {case}"
        );
        if sum == 0 {
            // An exact zero sum is exact.
            assert!(rounded.is_zero(), "L={L} bits={bits} case {case}");
        }
    }
}

fn quotients<const L: usize>(bits: u32, cases: usize, seed: u64) {
    let mut rng = Rng(seed);
    for case in 0..cases {
        let x = random(&mut rng, bits, -500, 500, 10, case % 13 == 0);
        let d = match case % 4 {
            0 => 1 + rng.below(u64::MAX - 1),
            1 => u64::MAX - rng.below(4),
            _ => 1 + rng.below(600),
        };
        let fixed = Real::<L>::from_mpfr(&x).unwrap();
        let quotient = div_small(&fixed, d, bits);
        assert!(quotient.fits(bits));
        let quotient = quotient.to_mpfr(bits);
        let mut reference = Mpfr::new(bits);
        reference.assign_round(&x / &Integer::from(d), Round::Nearest);
        assert_eq!(quotient, reference, "L={L} bits={bits} d={d}");
    }
}

fn round_trip<const L: usize>(bits: u32, seed: u64) {
    let mut rng = Rng(seed);
    for _ in 0..200 {
        let x = random(&mut rng, bits, -2_000_000, 2_000_000, 50, false);
        let fixed = Real::<L>::from_mpfr(&x).unwrap();
        assert!(fixed.fits(bits));
        assert_eq!(fixed.to_mpfr(bits), x);
        assert_eq!(fixed.to_mpfr(bits).prec(), bits);
    }
    // Wider values than the limbs, and nonfinite values, are refused.
    assert!(Real::<L>::from_mpfr(&Mpfr::with_val(64 * L as u32 + 1, 1)).is_none());
    assert!(Real::<L>::from_mpfr(&Mpfr::with_val(bits, f64::NAN)).is_none());
    assert!(Real::<L>::from_mpfr(&Mpfr::with_val(bits, f64::INFINITY)).is_none());
    // A narrower value converts exactly, and fits any wider precision.
    let narrow = random(&mut rng, 70.min(bits), -3, 3, 0, false);
    let fixed = Real::<L>::from_mpfr(&narrow).unwrap();
    assert_eq!(fixed.to_mpfr(bits), narrow);
}

macro_rules! widths {
    ($($l:literal => $a:literal : $($bits:literal),*;)*) => {$(
        $(
            sums::<$l, $a>($bits, 600, 0x9E37_79B9_7F4A_7C15 ^ $bits);
            quotients::<$l>($bits, 600, 0xD1B5_4A32_D192_ED03 ^ $bits);
            round_trip::<$l>($bits, 0x8CB9_2BA7_2F3D_8DD7 ^ $bits);
        )*
    )*};
}

#[test]
fn rounded_sums_meet_the_proven_bound_at_every_width() {
    widths!(
        2 => 4: 65, 100, 128;
        3 => 5: 129, 192;
        4 => 6: 200, 256;
        5 => 7: 300, 320;
        6 => 8: 322, 384;
        7 => 9: 386, 414, 448;
        8 => 10: 449, 489, 512;
        9 => 11: 530, 576;
        10 => 12: 600, 640;
        11 => 13: 700;
        12 => 14: 768;
        13 => 15: 800;
        14 => 16: 896;
        15 => 17: 950;
        16 => 18: 1001, 1024;
    );
    assert_eq!(MAX_LIMBS, 16);
}

#[test]
fn complex_sums_meet_the_one_norm_bound() {
    const L: usize = 8;
    let bits = 489;
    let mut rng = Rng(42);
    for case in 0..400 {
        let terms = 1 + rng.below(60) as usize;
        let (lo, hi) = if case % 2 == 0 { (-5, 5) } else { (-300, 300) };
        let mut acc = ComplexAcc::<10>::default();
        let (mut re, mut im, mut abs) = (Rational::new(), Rational::new(), Rational::new());
        for _ in 0..terms {
            let parts = (0..4)
                .map(|i| {
                    // Some purely real or purely imaginary factors.
                    if case % 3 == 0 && i % 2 == 1 {
                        Mpfr::with_val(bits, 0)
                    } else {
                        random(&mut rng, bits, lo, hi, 50, false)
                    }
                })
                .collect::<Vec<_>>();
            let negate = rng.below(2) == 1;
            let a = Complex::<L>::from_mpfr(&parts[0], &parts[1]).unwrap();
            let b = Complex::<L>::from_mpfr(&parts[2], &parts[3]).unwrap();
            acc.mul_add(&a, &b, negate);
            let (ar, ai, br, bi) = (
                exact(&parts[0]),
                exact(&parts[1]),
                exact(&parts[2]),
                exact(&parts[3]),
            );
            let sign = if negate { -1 } else { 1 };
            re += Rational::from(sign) * (ar.clone() * &br - ai.clone() * &bi);
            im += Rational::from(sign) * (ar.clone() * &bi + ai.clone() * &br);
            abs += (ar.abs() + ai.abs()) * (br.abs() + bi.abs());
        }
        let rounded: Complex<L> = acc.round(bits);
        let error = (exact(&rounded.re.to_mpfr(bits)) - &re).abs()
            + (exact(&rounded.im.to_mpfr(bits)) - &im).abs();
        // (1 + (L + 1) T 2^-62) u Σ|a|₁|b|₁, with T = 4 terms per product.
        let u = Rational::from((1, Integer::from(1) << bits));
        let slack = Rational::from((
            Integer::from((L as u64 + 1) * 4 * terms as u64),
            Integer::from(1) << 62,
        ));
        assert!(
            error <= (Rational::from(1) + slack) * u * &abs,
            "case {case}"
        );
    }
}

/// Nanoseconds per complex multiply-add of `terms`-term sums at `bits`, for the
/// MPFR kernel (`numeric::kernel`, each product and sum rounded) and the
/// fixed-width accumulator (one rounding per sum, conversions excluded).
fn time_sums<const L: usize, const A: usize>(bits: u32, terms: usize) -> (f64, f64) {
    use super::kernel::{Kernel, Raw};
    use crate::{ComplexFloat, Precision};
    use symbolica::domains::float::{Complex as SymbolicaComplex, Float};
    let p = Precision { bits };
    let mut rng = Rng(u64::from(bits) * 7919 + terms as u64);
    let value = |rng: &mut Rng| {
        let re = random(rng, bits, -40, 40, 0, false);
        let im = random(rng, bits, -40, 40, 0, false);
        SymbolicaComplex::new(Float::from_raw(re), Float::from_raw(im))
    };
    let count = 4096 / terms * terms;
    let a: Vec<ComplexFloat> = (0..count).map(|_| value(&mut rng)).collect();
    let b: Vec<ComplexFloat> = (0..count).map(|_| value(&mut rng)).collect();
    let fixed = |z: &ComplexFloat| Complex::<L>::from_mpfr(z.re.as_raw(), z.im.as_raw()).unwrap();
    let fa: Vec<Complex<L>> = a.iter().map(fixed).collect();
    let fb: Vec<Complex<L>> = b.iter().map(fixed).collect();
    let mut kernel = Kernel::new(p);
    let mut sum = Raw::zero(p);
    let mut acc = ComplexAcc::<A>::default();
    let mut sink = 0u64;
    let (mut mpfr, mut fast) = (f64::INFINITY, f64::INFINITY);
    for _ in 0..5 {
        let start = std::time::Instant::now();
        for (x, y) in a.chunks(terms).zip(b.chunks(terms)) {
            sum.set_zero();
            for (x, y) in x.iter().zip(y) {
                kernel.mul_add(&mut sum, x, y);
            }
            sink ^= u64::from(sum.is_zero());
        }
        mpfr = mpfr.min(start.elapsed().as_nanos() as f64 / count as f64);
        let start = std::time::Instant::now();
        for (x, y) in fa.chunks(terms).zip(fb.chunks(terms)) {
            acc.clear();
            for (x, y) in x.iter().zip(y) {
                acc.mul_add(x, y, false);
            }
            sink ^= acc.round::<L>(bits).re.m[0];
        }
        fast = fast.min(start.elapsed().as_nanos() as f64 / count as f64);
    }
    std::hint::black_box(sink);
    (mpfr, fast)
}

#[test]
#[ignore = "benchmark: run explicitly, one thread"]
fn fixed_and_mpfr_sums_per_width() {
    macro_rules! widths {
        ($($l:literal => $a:literal @ $bits:literal),*) => {{$({
            for terms in [8, 30] {
                let (mpfr, fixed) = time_sums::<$l, $a>($bits, terms);
                println!(
                    "limbs {:2} bits {:4} terms {terms:2}: mpfr {mpfr:6.1} ns, fixed {fixed:6.1} ns per complex term ({:.2}x)",
                    $l, $bits, mpfr / fixed
                );
            }
        })*}};
    }
    widths!(4 => 6 @ 249, 5 => 7 @ 300, 6 => 8 @ 380, 7 => 9 @ 415, 8 => 10 @ 462,
        9 => 11 @ 545, 10 => 12 @ 640, 11 => 13 @ 674, 12 => 14 @ 768, 14 => 16 @ 840, 16 => 18 @ 1024)
}
