//! Adversarial checks of the fixed-width kernel against exact rational
//! arithmetic, at every width: the short product, the register model, the
//! single rounding (sticky bits and ties), and the quotient by an integer.
use super::*;
use rug::{Integer, Rational, float::Round, integer::Order};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn pow2(k: i64) -> Rational {
    if k >= 0 {
        Rational::from(Integer::from(1) << k as u32)
    } else {
        Rational::from((Integer::from(1), Integer::from(1) << (-k) as u32))
    }
}

fn integer(limbs: &[u64]) -> Integer {
    Integer::from_digits(limbs, Order::Lsf)
}

fn value<const L: usize>(x: &Real<L>) -> Rational {
    if x.is_zero() {
        return Rational::new();
    }
    let v = Rational::from(integer(&x.m)) * pow2(x.e - 64 * L as i64);
    if x.neg != 0 { -v } else { v }
}

/// The register's exact content: two's complement times its last-bit weight.
fn register<const A: usize>(acc: &Acc<A>) -> Rational {
    if acc.scale == ZERO {
        return Rational::new();
    }
    let mut w = integer(&acc.w);
    if acc.w[A - 1] >> 63 != 0 {
        w -= Integer::from(1) << (64 * A as u32);
    }
    Rational::from(w) * pow2(acc.scale - 64 * (A as i64 - 1))
}

/// Significand patterns chosen to stress carries, skipped columns and ties.
fn pattern<const L: usize>(rng: &mut Rng, bits: u32) -> [u64; L] {
    let mut m = [0u64; L];
    match rng.below(9) {
        0 => m = [!0; L],
        1 => {}
        2 => m[0] = 1,
        3 => {
            for w in m.iter_mut() {
                *w = rng.next();
            }
        }
        4 => {
            for (i, w) in m.iter_mut().enumerate() {
                *w = if i % 2 == 0 { !0 } else { 0 };
            }
        }
        5 => {
            for w in m.iter_mut().take(L - 1) {
                *w = !0;
            }
        }
        6 => {
            // All ones within `bits`, as a stored value at the working precision.
            m = [!0; L];
            let cut = 64 * L - bits as usize;
            for (i, w) in m.iter_mut().enumerate() {
                if 64 * (i + 1) <= cut {
                    *w = 0;
                } else if 64 * i < cut {
                    *w &= !((1u64 << (cut - 64 * i)) - 1);
                }
            }
        }
        7 => {
            for w in m.iter_mut() {
                *w = rng.next() | rng.next() | rng.next();
            }
        }
        _ => {
            for w in m.iter_mut() {
                *w = rng.next() & rng.next() & rng.next();
            }
        }
    }
    m[L - 1] |= 1 << 63;
    m
}

fn operand<const L: usize>(rng: &mut Rng, bits: u32, e: i64) -> Real<L> {
    Real {
        m: pattern::<L>(rng, bits),
        e,
        neg: if rng.below(2) == 1 { !0 } else { 0 },
    }
}

/// The short product against the exact one: never above it, and below it by
/// less than the documented `(L - 2 + 2^-60) 2^(64(L-1))`.
fn short_products<const L: usize, const A: usize>() {
    let mut rng = Rng(0xA5A5_0000 + L as u64);
    for _ in 0..4000 {
        let ba = 64 * L as u32 - rng.below(64) as u32;
        let bb = 64 * L as u32 - rng.below(64) as u32;
        let a = pattern::<L>(&mut rng, ba);
        let b = pattern::<L>(&mut rng, bb);
        let h: [u64; A] = mul_high::<L, A>(&a, &b);
        let short = integer(&h) << (64 * (L as u32 - 2));
        let exact = integer(&a) * integer(&b);
        assert!(short <= exact, "L={L}: short product above the exact one");
        let lost = Rational::from(exact - short);
        let allowed = (Rational::from(L as u32 - 2) + pow2(-60)) * pow2(64 * (L as i64 - 1));
        assert!(
            lost < allowed || (L == 2 && lost == 0),
            "L={L}: skipped columns lose more than documented"
        );
        if L == 2 {
            assert!(lost == 0);
        }
    }
}

struct Tally {
    sum: Rational,
    abs: Rational,
    terms: u64,
}

fn add<const L: usize, const A: usize>(
    acc: &mut Acc<A>,
    tally: &mut Tally,
    x: &Real<L>,
    y: &Real<L>,
    negate: bool,
) {
    acc.add_product(x, y, negate);
    let product = value(x) * value(y);
    if product != 0 {
        tally.terms += 1;
    }
    tally.abs += product.clone().abs();
    if negate {
        tally.sum -= product;
    } else {
        tally.sum += product;
    }
}

/// Check one finished accumulator; returns the error in units of `u Σ|xy|`.
fn check<const L: usize, const A: usize>(
    acc: &Acc<A>,
    tally: &Tally,
    bits: u32,
    what: &str,
) -> f64 {
    let stored = register(acc);
    // The register is within (L + 1) T last bits of the exact sum.
    if acc.scale != ZERO {
        let ulp = pow2(acc.scale - 64 * (L as i64 + 1));
        let drift = (stored.clone() - &tally.sum).abs();
        assert!(
            drift < Rational::from((L as u64 + 1) * tally.terms.max(1)) * &ulp,
            "{what}: L={L} bits={bits}: register drift"
        );
        // The largest product is at least a quarter of the register's scale.
        assert!(
            tally.abs >= pow2(acc.scale - 2),
            "{what}: L={L}: scale above the products"
        );
    } else {
        assert!(tally.sum == 0 && tally.abs == 0);
    }
    // The single rounding is the correct nearest-even rounding of the register.
    let rounded: Real<L> = acc.round(bits);
    let reference = Mpfr::with_val_round(bits, &stored, Round::Nearest).0;
    if stored == 0 {
        assert!(
            rounded.is_zero(),
            "{what}: L={L} bits={bits}: zero register"
        );
    } else {
        assert!(!rounded.is_zero() && rounded.m[L - 1] >> 63 == 1);
        assert!(
            value(&rounded) == reference.to_rational().unwrap(),
            "{what}: L={L} bits={bits}: not the nearest-even rounding of the register"
        );
        // Nothing survives below the working precision.
        let cut = 64 * L - bits as usize;
        assert!((integer(&rounded.m) & ((Integer::from(1) << cut as u32) - 1u32)) == 0);
    }
    // The module's final bound and the certificate's charge.
    let u = pow2(-i64::from(bits));
    let error = (value(&rounded) - &tally.sum).abs();
    let slack = Rational::from((
        Integer::from((L as u64 + 1) * tally.terms),
        Integer::from(1) << 62,
    ));
    assert!(
        error <= u.clone() * tally.sum.clone().abs() + slack * &u * &tally.abs,
        "{what}: L={L} bits={bits}: module bound"
    );
    assert!(
        error <= Rational::from(2) * &u * &tally.abs,
        "{what}: L={L} bits={bits}: 2u charge"
    );
    if tally.abs == 0 {
        0.0
    } else {
        (error / (u * &tally.abs)).to_f64()
    }
}

fn precisions(limbs: usize) -> [u32; 4] {
    let top = 64 * limbs as u32;
    [top - 63, top - 31, top - 1, top]
}

/// Sums whose product exponents sit at and around every register boundary.
fn spreads<const L: usize, const A: usize>() -> f64 {
    let mut rng = Rng(0x5EED_0000 + L as u64);
    let register_bits = 64 * (A as i64 - 1);
    let offsets = [
        0,
        1,
        2,
        62,
        63,
        64,
        65,
        127,
        128,
        129,
        64 * L as i64 - 1,
        64 * L as i64,
        64 * L as i64 + 1,
        register_bits - 65,
        register_bits - 64,
        register_bits - 63,
        register_bits - 2,
        register_bits - 1,
        register_bits,
        register_bits + 1,
        register_bits + 63,
        register_bits + 64,
        register_bits + 65,
        64 * A as i64,
        64 * A as i64 + 1,
        200 * A as i64,
    ];
    let mut worst = 0.0f64;
    for bits in precisions(L) {
        for case in 0..1500 {
            let terms = 1 + rng.below(if case % 50 == 0 { 400 } else { 12 }) as usize;
            let base = rng.below(2001) as i64 - 1000;
            let mut acc = Acc::<A>::default();
            let mut tally = Tally {
                sum: Rational::new(),
                abs: Rational::new(),
                terms: 0,
            };
            let mut kept: Vec<(Real<L>, Real<L>, bool)> = Vec::new();
            for _ in 0..terms {
                let offset = offsets[rng.below(offsets.len() as u64) as usize];
                let total = base - offset;
                let ex = rng.below(4001) as i64 - 2000;
                let mut x = operand::<L>(&mut rng, bits, ex);
                let mut y = operand::<L>(&mut rng, bits, total - ex);
                if rng.below(25) == 0 {
                    x = Real::ZERO;
                }
                if rng.below(25) == 0 {
                    y = Real::ZERO;
                }
                let negate = rng.below(2) == 1;
                add(&mut acc, &mut tally, &x, &y, negate);
                kept.push((x, y, negate));
            }
            match case % 4 {
                // Cancel everything, leaving only what the register dropped.
                0 => {
                    for (x, y, negate) in kept.iter().rev() {
                        add(&mut acc, &mut tally, x, y, !negate);
                    }
                }
                // Cancel all but the last bit of the largest operand.
                1 => {
                    for (x, y, negate) in &kept {
                        let mut near = *y;
                        if !near.is_zero() {
                            near.m[0] ^= 1;
                        }
                        add(&mut acc, &mut tally, x, &near, !negate);
                    }
                }
                _ => {}
            }
            worst = worst.max(check::<L, A>(&acc, &tally, bits, "spread"));
        }
    }
    worst
}

/// Many equal-sign all-ones products (carries into the headroom limb), then
/// the same with alternating signs.
fn long_sums<const L: usize, const A: usize>() {
    let bits = 64 * L as u32;
    let ones = Real::<L> {
        m: [!0; L],
        e: 5,
        neg: 0,
    };
    for alternate in [false, true] {
        let mut acc = Acc::<A>::default();
        let mut tally = Tally {
            sum: Rational::new(),
            abs: Rational::new(),
            terms: 0,
        };
        for t in 0..3000 {
            add(&mut acc, &mut tally, &ones, &ones, alternate && t % 2 == 1);
        }
        // One more, far smaller, so that the sum is not a multiple of a square.
        let small = Real::<L> {
            m: [!0; L],
            e: -64 * L as i64 + 3,
            neg: !0,
        };
        add(&mut acc, &mut tally, &ones, &small, false);
        check::<L, A>(&acc, &tally, bits, "long");
        check::<L, A>(&acc, &tally, bits - 17, "long");
    }
}

/// Exact halfway cases: the register holds the sum exactly, so the result
/// must be MPFR's nearest-even rounding of the exact sum.
fn ties<const L: usize, const A: usize>() {
    let mut rng = Rng(0x71E5_0000 + L as u64);
    let one = Real::<L> {
        m: {
            let mut m = [0; L];
            m[L - 1] = 1 << 63;
            m
        },
        e: 1,
        neg: 0,
    };
    for bits in precisions(L) {
        for case in 0..400 {
            // m: `bits` significant bits, then the tie as a second product
            // half a unit in the last place below it (plus, sometimes, one
            // more bit far below, which breaks the tie).
            let mut m = [0u64; L];
            for w in m.iter_mut() {
                *w = match case % 3 {
                    0 => !0,
                    1 => rng.next(),
                    _ => 0,
                };
            }
            let cut = 64 * L - bits as usize;
            for (i, w) in m.iter_mut().enumerate() {
                if 64 * (i + 1) <= cut {
                    *w = 0;
                } else if 64 * i < cut {
                    *w &= !((1u64 << (cut - 64 * i)) - 1);
                }
            }
            m[L - 1] |= 1 << 63;
            if case % 2 == 0 {
                // An odd last kept bit.
                m[cut / 64] |= 1 << (cut % 64);
            }
            let negative = case % 5 == 0;
            let x = Real::<L> {
                m,
                e: 0,
                neg: if negative { !0 } else { 0 },
            };
            let half = Real::<L> {
                m: one.m,
                e: -i64::from(bits),
                neg: x.neg,
            };
            let mut acc = Acc::<A>::default();
            let mut tally = Tally {
                sum: Rational::new(),
                abs: Rational::new(),
                terms: 0,
            };
            add(&mut acc, &mut tally, &x, &one, false);
            add(&mut acc, &mut tally, &half, &one, false);
            let breaker = case % 7;
            if breaker == 1 || breaker == 2 {
                // Still inside the register: 100 bits below the tie when it fits.
                let below = (64 * L as i64 + 62 - i64::from(bits)).min(100).max(1);
                let tiny = Real::<L> {
                    m: one.m,
                    e: -i64::from(bits) - below,
                    neg: if breaker == 1 { x.neg } else { !x.neg },
                };
                add(&mut acc, &mut tally, &tiny, &one, false);
            }
            // The register holds these sums exactly.
            assert!(
                register(&acc) == tally.sum,
                "tie: L={L} bits={bits}: register not exact"
            );
            let rounded: Real<L> = acc.round(bits);
            let reference = Mpfr::with_val_round(bits, &tally.sum, Round::Nearest).0;
            assert!(
                value(&rounded) == reference.to_rational().unwrap(),
                "tie: L={L} bits={bits} case {case}"
            );
            assert!(rounded.fits(bits));
            assert!(rounded.to_mpfr(bits) == reference);
        }
    }
}

/// Quotients by every small divisor and by the extremes, against MPFR.
fn quotients<const L: usize>() {
    let mut rng = Rng(0xD1F0_0000 + L as u64);
    for bits in precisions(L) {
        let check = |x: &Real<L>, d: u64| {
            // Division by one returns its operand, which the recurrence has
            // already rounded to the working precision.
            if d == 1 && !x.fits(bits) {
                return;
            }
            let q = div_small(x, d, bits);
            let exact = value(x) / Rational::from(d);
            let reference = Mpfr::with_val_round(bits, &exact, Round::Nearest).0;
            assert!(
                value(&q) == reference.to_rational().unwrap(),
                "quotient: L={L} bits={bits} d={d}"
            );
            assert!(q.fits(bits) && q.to_mpfr(bits) == reference);
            // Within u of the exact quotient, half of the certificate's 2u.
            assert!((value(&q) - &exact).abs() <= pow2(-i64::from(bits)) * exact.abs());
        };
        for d in 1..=1100u64 {
            for _ in 0..3 {
                let e = rng.below(41) as i64 - 20;
                check(&operand::<L>(&mut rng, bits, e), d);
            }
        }
        for d in [
            u64::MAX,
            u64::MAX - 1,
            1 << 63,
            (1 << 63) + 1,
            (1 << 63) - 1,
            1 << 32,
            (1 << 32) + 1,
            (1 << 32) - 1,
            3,
            5,
            7,
            255,
            256,
            257,
            10_000,
            65_536,
        ] {
            for _ in 0..200 {
                check(&operand::<L>(&mut rng, bits, 3), d);
            }
        }
        // Exact ties of the quotient: x = d (2q + 1) with 2q + 1 one bit wider
        // than the working precision.
        if bits as usize + 5 <= 64 * L {
            for d in [3u64, 5, 7, 6, 12] {
                for _ in 0..100 {
                    let mut q = Integer::from(1) << bits;
                    for i in 0..bits.div_ceil(64) {
                        q ^= Integer::from(rng.next()) << (64 * i);
                    }
                    q.keep_bits_mut(bits + 1);
                    q.set_bit(bits, true);
                    q.set_bit(0, true);
                    let product = q * d;
                    let length = product.significant_bits();
                    let shifted = product << (64 * L as u32 - length);
                    let digits = shifted.to_digits::<u64>(Order::Lsf);
                    let mut m = [0u64; L];
                    m[..digits.len()].copy_from_slice(&digits);
                    check(
                        &Real::<L> {
                            m,
                            e: 0,
                            neg: if rng.below(2) == 0 { 0 } else { !0 },
                        },
                        d,
                    );
                }
            }
        }
    }
}

macro_rules! every_width {
    ($f:ident) => {{
        $f::<2, 4>();
        $f::<3, 5>();
        $f::<4, 6>();
        $f::<5, 7>();
        $f::<6, 8>();
        $f::<7, 9>();
        $f::<8, 10>();
        $f::<9, 11>();
        $f::<10, 12>();
        $f::<11, 13>();
        $f::<12, 14>();
        $f::<13, 15>();
        $f::<14, 16>();
        $f::<15, 17>();
        $f::<16, 18>();
    }};
}

#[test]
fn short_product_loses_only_the_documented_columns() {
    every_width!(short_products);
}

#[test]
fn register_and_rounding_at_every_boundary() {
    let mut worst = 0.0f64;
    macro_rules! run {
        ($($l:literal => $a:literal),*) => {$( worst = worst.max(spreads::<$l, $a>()); )*};
    }
    run!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18);
    println!("largest error in units of u sum|xy|: {worst}");
    assert!(worst <= 1.0 + 1e-9);
}

#[test]
fn long_sums_use_the_headroom_limb() {
    every_width!(long_sums);
}

#[test]
fn halfway_sums_round_to_even() {
    every_width!(ties);
}

#[test]
fn quotients_match_mpfr_for_every_small_divisor() {
    quotients::<2>();
    quotients::<3>();
    quotients::<4>();
    quotients::<5>();
    quotients::<6>();
    quotients::<7>();
    quotients::<8>();
    quotients::<9>();
    quotients::<10>();
    quotients::<11>();
    quotients::<12>();
    quotients::<13>();
    quotients::<14>();
    quotients::<15>();
    quotients::<16>();
}

/// Adding a stored value is the register update of a product with one, bit
/// for bit, at every alignment: first, above, below and far below the
/// register, positive and negative, and after any earlier sum.
fn real_additions<const L: usize, const A: usize>() {
    let one = Real::<L> { m: { let mut m = [0; L]; m[L - 1] = 1 << 63; m }, e: 1, neg: 0 };
    assert_eq!(value(&one), Rational::from(1));
    let mut rng = Rng(0xfeed_0000 + L as u64);
    for _ in 0..4000 {
        let bits = 1 + rng.below(64 * L as u64) as u32;
        let (mut a, mut b) = (Acc::<A>::default(), Acc::<A>::default());
        for _ in 0..rng.below(4) {
            let (ex, ey) = (rng.below(400) as i64 - 200, rng.below(400) as i64 - 200);
            let (x, y) = (operand::<L>(&mut rng, bits, ex), operand::<L>(&mut rng, bits, ey));
            let negate = rng.below(2) == 1;
            a.add_product(&x, &y, negate);
            b.add_product(&x, &y, negate);
        }
        let e = rng.below(1200) as i64 - 600;
        let x = if rng.below(10) == 0 { Real::ZERO } else { operand::<L>(&mut rng, bits, e) };
        let negate = rng.below(2) == 1;
        a.add_real(&x, negate);
        b.add_product(&x, &one, negate);
        assert_eq!((a.w, a.scale), (b.w, b.scale), "{x:?}");
        assert_eq!(a.ulp_exponent(), (a.scale != ZERO).then(|| a.scale - 64 * (A as i64 - 1)));
    }
}

#[test]
fn adding_a_value_is_a_product_with_one() {
    every_width!(real_additions);
}
