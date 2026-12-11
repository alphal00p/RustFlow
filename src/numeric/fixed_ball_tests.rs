//! Checks of the outward-rounded magnitudes and the fixed-width ball shift
//! against exact rational arithmetic: every bound must hold, at every width,
//! for cancellation, huge and tiny exponents and the largest source degree.
use super::*;
use rug::{Integer, Rational};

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
    fn signed(&mut self, n: i64) -> i64 {
        self.below(2 * n as u64 + 1) as i64 - n
    }
}

fn pow2(k: i64) -> Rational {
    if k >= 0 {
        Rational::from(Integer::from(1) << k as u32)
    } else {
        Rational::from((Integer::from(1), Integer::from(1) << (-k) as u32))
    }
}

fn mag(x: Mag) -> Rational {
    if x.is_zero() {
        return Rational::new();
    }
    assert!((1.0..2.0).contains(&x.m), "unnormalized {x:?}");
    Rational::from_f64(x.m).unwrap() * pow2(x.e)
}

fn exact(x: &Mpfr) -> Rational {
    x.to_rational().unwrap()
}

fn random_mag(rng: &mut Rng, spread: i64) -> Mag {
    if rng.below(10) == 0 {
        return Mag::ZERO;
    }
    let m = 1.0 + (rng.next() >> 12) as f64 / (1u64 << 52) as f64;
    Mag {
        m,
        e: rng.signed(spread),
    }
}

/// A finite value of exactly `bits` significand bits (or fewer, for the
/// sparse patterns) with exponent `e`, of random sign.
fn float(rng: &mut Rng, bits: u32, e: i64) -> Mpfr {
    let limbs = (bits as usize).div_ceil(64);
    let mut digits = vec![0u64; limbs];
    match rng.below(6) {
        0 => digits.fill(!0),
        1 => {}
        2 => digits[0] = 1,
        _ => digits.iter_mut().for_each(|w| *w = rng.next()),
    }
    let mut n = Integer::from_digits(&digits, rug::integer::Order::Lsf);
    n.keep_bits_mut(bits);
    n.set_bit(bits - 1, true);
    let mut x = Mpfr::with_val(bits, &n);
    x <<= (e - i64::from(bits)) as i32;
    if rng.below(2) == 1 {
        x = -x;
    }
    x
}

#[test]
fn magnitudes_round_up_and_stay_within_two_units() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let slack = Rational::from(1) + pow2(-51);
    for round in 0..200_000 {
        let spread = if round % 3 == 0 { 3000 } else { 60 };
        let (a, b) = (random_mag(&mut rng, spread), random_mag(&mut rng, spread));
        let sum = mag(a) + mag(b);
        let got = mag(a.add(b));
        assert!(got >= sum, "{a:?} + {b:?} = {got} < {sum}");
        assert!(got <= sum.clone() * &slack || mag(a).min(mag(b)) * pow2(1000) < sum);
        let product = mag(a) * mag(b);
        let got = mag(a.mul(b));
        assert!(got >= product && got <= product * &slack, "{a:?} * {b:?}");
        let k = rng.signed(5000);
        assert_eq!(mag(a.scale(k)), mag(a) * pow2(k));
    }
    // A gap beyond the exact scaling still bounds the sum.
    for gap in [999, 1000, 1001, 1022, 1023, 1100, 1 << 30] {
        let (a, b) = (
            Mag { m: 1.0, e: 0 },
            Mag {
                m: 2.0f64.next_down(),
                e: -gap,
            },
        );
        let got = mag(a.add(b));
        assert!(got > mag(a) + mag(b) && got <= Rational::from(1) + pow2(-51));
    }
    assert_eq!(
        mag(Mag::integer(1 << 53)),
        Rational::from(Integer::from(1) << 53)
    );
    assert_eq!(mag(Mag::integer(3 * 17)), Rational::from(51));
}

#[test]
fn magnitudes_of_stored_values_bound_them() {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    let slack = Rational::from(1) + pow2(-52);
    for _ in 0..20_000 {
        let bits = 2 + rng.below(1100) as u32;
        let e = rng.signed(100_000);
        let x = float(&mut rng, bits, e);
        let v = exact(&x).abs();
        let m = mag(Mag::of_mpfr(&x).unwrap());
        assert!(m > v && m <= v.clone() * &slack, "{x}");
        macro_rules! widths {
            ($($l:literal),*) => {$(
                if bits <= 64 * $l {
                    let r = Real::<$l>::from_mpfr(&x).unwrap();
                    assert_eq!(mag(Mag::of_real(&r)), m);
                }
            )*};
        }
        widths!(2, 3, 5, 8, 13, 16);
        // Back to MPFR, rounded up at any working precision.
        let p = 2 + rng.below(1100) as u32;
        let up = Mag::of_mpfr(&x).unwrap().to_mpfr(p).unwrap();
        assert_eq!(up.prec(), p);
        assert!(
            exact(&up) >= m
                && exact(&up) <= m.clone() * (Rational::from(1) + pow2(1 - i64::from(p)))
        );
    }
    assert!(Mag::of_mpfr(&Mpfr::with_val(64, f64::INFINITY)).is_none());
    assert!(Mag::of_mpfr(&Mpfr::with_val(64, f64::NAN)).is_none());
    assert_eq!(Mag::of_mpfr(&Mpfr::new(64)), Some(Mag::ZERO));
    assert!(
        Mag {
            m: 1.0,
            e: i64::from(rug::float::exp_max())
        }
        .to_mpfr(64)
        .is_none()
    );
    assert!(
        Mag {
            m: 1.0,
            e: i64::from(rug::float::exp_min()) - 2
        }
        .to_mpfr(64)
        .is_none()
    );
    assert!(Mag::ZERO.to_mpfr(64).unwrap().is_zero());
}

type Gauss = (Rational, Rational);

fn ball_parts(z: &ComplexBall) -> [(Rational, Rational); 2] {
    [&z.re, &z.im].map(|part| (exact(part.center.as_raw()), exact(part.radius.as_raw())))
}

/// Check that the output balls contain the exact translation of every point
/// of the input boxes: the translation of the centers, plus the largest
/// deviation of the linear map over the box, which is attained at a corner.
fn check_enclosure(input: &[ComplexBall], c: &Gauss, output: &[ComplexBall]) -> Rational {
    let n = input.len();
    assert_eq!(output.len(), n);
    let parts = input.iter().map(ball_parts).collect::<Vec<_>>();
    // Powers of c and binomials.
    let mut powers: Vec<Gauss> = vec![(Rational::from(1), Rational::new())];
    for k in 1..n {
        let (a, b) = &powers[k - 1];
        powers.push((
            Rational::from(a * &c.0) - Rational::from(b * &c.1),
            Rational::from(a * &c.1) + Rational::from(b * &c.0),
        ));
    }
    let mut worst = Rational::new();
    for k in 0..n {
        let (mut re, mut im) = (Rational::new(), Rational::new());
        let (mut dev_re, mut dev_im) = (Rational::new(), Rational::new());
        for j in k..n {
            let binomial = Rational::from(Integer::from(j).binomial(k as u32));
            let [(xr, rr), (xi, ri)] = &parts[j];
            let (wr, wi) = &powers[j - k];
            re += (Rational::from(xr * wr) - Rational::from(xi * wi)) * &binomial;
            im += (Rational::from(xr * wi) + Rational::from(xi * wr)) * &binomial;
            dev_re += (Rational::from(rr * wr.clone().abs())
                + Rational::from(ri * wi.clone().abs()))
                * &binomial;
            dev_im += (Rational::from(rr * wi.clone().abs())
                + Rational::from(ri * wr.clone().abs()))
                * &binomial;
        }
        let [(or, orad), (oi, oirad)] = ball_parts(&output[k]);
        let need_re = Rational::from(&re - &or).abs() + &dev_re;
        let need_im = Rational::from(&im - &oi).abs() + &dev_im;
        assert!(
            need_re <= orad,
            "re of t^{k}: need {need_re}, radius {orad}"
        );
        assert!(
            need_im <= oirad,
            "im of t^{k}: need {need_im}, radius {oirad}"
        );
        // Report how much of the radius is slack, relative to the value.
        let scale = Rational::from(re.clone().abs() + im.clone().abs() + &dev_re + &dev_im);
        if scale > 0 {
            let slack = Rational::from(&orad - &need_re) + Rational::from(&oirad - &need_im);
            let ratio = slack / scale;
            if ratio > worst {
                worst = ratio;
            }
        }
    }
    worst
}

fn complex_ball(re: Mpfr, re_radius: Mpfr, im: Mpfr, im_radius: Mpfr) -> ComplexBall {
    ComplexBall::new(
        RealBall {
            center: Float::from_raw(re),
            radius: Float::from_raw(re_radius),
        },
        RealBall {
            center: Float::from_raw(im),
            radius: Float::from_raw(im_radius),
        },
    )
}

/// A random source polynomial of `degree` at `bits`, with radii of zero, a
/// unit or many units, and exponents around `e`.
fn source(rng: &mut Rng, bits: u32, degree: usize, e: i64, real: bool) -> Vec<ComplexBall> {
    (0..=degree)
        .map(|_| {
            let part = |rng: &mut Rng| {
                if rng.below(8) == 0 {
                    return (Mpfr::new(bits), Mpfr::new(bits));
                }
                let at = e + rng.signed(40);
                let x = float(rng, bits, at);
                let radius = match rng.below(3) {
                    0 => Mpfr::new(bits),
                    1 => Mpfr::with_val(bits, x.clone().abs() >> bits),
                    _ => Mpfr::with_val(bits, x.clone().abs() >> (bits / 2)),
                };
                (x, radius)
            };
            let (re, rr) = part(rng);
            let (im, ri) = if real {
                (Mpfr::new(bits), Mpfr::new(bits))
            } else {
                part(rng)
            };
            complex_ball(re, rr, im, ri)
        })
        .collect()
}

/// The coefficients of `(x - c)^degree · (1 + x)` at `bits` (exact when they
/// fit), whose translation by `c` cancels to `t^degree (1 + c + t)`.
fn cancelling(bits: u32, degree: usize, c: &Gauss) -> Vec<ComplexBall> {
    let mut poly: Vec<Gauss> = vec![(Rational::from(1), Rational::new())];
    for _ in 0..degree {
        let mut next = vec![(Rational::new(), Rational::new()); poly.len() + 1];
        for (k, (a, b)) in poly.iter().enumerate() {
            next[k + 1].0 += a;
            next[k + 1].1 += b;
            next[k].0 -= Rational::from(a * &c.0) - Rational::from(b * &c.1);
            next[k].1 -= Rational::from(a * &c.1) + Rational::from(b * &c.0);
        }
        poly = next;
    }
    let mut times = vec![(Rational::new(), Rational::new()); poly.len() + 1];
    for (k, (a, b)) in poly.iter().enumerate() {
        times[k].0 += a;
        times[k].1 += b;
        times[k + 1].0 += a;
        times[k + 1].1 += b;
    }
    times
        .iter()
        .map(|(a, b)| {
            let ball = |x: &Rational| {
                let lower = Mpfr::with_val_round(bits, x, Round::Down).0;
                let upper = Mpfr::with_val_round(bits, x, Round::Up).0;
                let center = Mpfr::with_val(bits, &lower + &upper) >> 1u32;
                let radius = Mpfr::with_val_round(bits, &upper - &center, Round::Up).0;
                (center, radius)
            };
            let (re, rr) = ball(a);
            let (im, ri) = ball(b);
            complex_ball(re, rr, im, ri)
        })
        .collect()
}

fn widths() -> Vec<u32> {
    // Every limb count from 2 to 16, at a full and a partial top limb.
    (2..=16u32)
        .flat_map(|l| [64 * l, 64 * l - 1 - (l * 37) % 60])
        .collect()
}

#[test]
fn shift_encloses_the_exact_translation_at_every_width() {
    let mut rng = Rng(0x1234_5678_9abc_def1);
    let mut worst = Rational::new();
    for bits in widths() {
        for round in 0..24 {
            let degree = match round % 4 {
                0 => 24,
                1 => 1,
                _ => rng.below(25) as usize,
            };
            // Ordinary, huge and tiny exponents for the source and the center.
            let (e, ce) = match round % 6 {
                0 | 1 => (rng.signed(8), rng.signed(3)),
                2 => (3000 + rng.signed(50), rng.signed(3)),
                3 => (-3000 + rng.signed(50), -40 + rng.signed(10)),
                4 => (rng.signed(8), 120 + rng.signed(10)),
                _ => (rng.signed(8), -120 + rng.signed(10)),
            };
            let real = round % 5 == 0;
            let input = source(&mut rng, bits, degree, e, real);
            let cr = float(&mut rng, bits, ce);
            let ci = if real || round % 7 == 0 {
                Mpfr::new(bits)
            } else {
                float(&mut rng, bits, ce)
            };
            let output = shift_balls(bits, &input, &cr, &ci).expect("fixed shift");
            let ratio = check_enclosure(&input, &(exact(&cr), exact(&ci)), &output);
            if ratio > worst {
                worst = ratio;
            }
            if real {
                // A real source about a real center stays exactly real.
                assert!(
                    output
                        .iter()
                        .all(|z| z.im.center.as_raw().is_zero() && z.im.radius.as_raw().is_zero())
                );
            }
        }
    }
    println!(
        "largest radius slack relative to the value: {}",
        worst.to_f64()
    );
}

#[test]
fn shift_encloses_total_cancellation() {
    let mut rng = Rng(0x0bad_cafe_dead_beef);
    let mut worst = 0.0f64;
    for bits in widths() {
        for degree in [1, 2, 7, 16, 23] {
            // Short centers make the expanded coefficients exact at most widths.
            let c = (
                Rational::from((rng.signed(1 << 20), 1 << 12)),
                Rational::from((rng.signed(1 << 20), 1 << 14)),
            );
            let input = cancelling(bits, degree, &c);
            let cr = Mpfr::with_val(bits, &c.0);
            let ci = Mpfr::with_val(bits, &c.1);
            assert_eq!((exact(&cr), exact(&ci)), c);
            let output = shift_balls(bits, &input, &cr, &ci).expect("fixed shift");
            check_enclosure(&input, &c, &output);
            // Exactly representable inputs: the cancelled coefficients are
            // enclosed by a few units of the magnitudes the shift sums,
            // `M_k = Σ_j binom(j, k) |a_j|₁ |c|₁^(j-k)`, however small the
            // exact value.
            if input
                .iter()
                .all(|z| z.re.radius.as_raw().is_zero() && z.im.radius.as_raw().is_zero())
            {
                let size = |z: &ComplexBall| {
                    exact(z.re.center.as_raw()).abs() + exact(z.im.center.as_raw()).abs()
                };
                let c_size = Rational::from(c.0.clone().abs() + c.1.clone().abs());
                for (k, z) in output[..degree].iter().enumerate() {
                    let mut sum = Rational::new();
                    let mut power = Rational::from(1);
                    for (j, a) in input.iter().enumerate().skip(k) {
                        let binomial = Rational::from(Integer::from(j).binomial(k as u32));
                        sum += size(a) * &power * binomial;
                        power *= &c_size;
                    }
                    let [(re, rr), (im, ri)] = ball_parts(z);
                    let spread = re.abs() + rr + im.abs() + ri;
                    let units = (spread / (sum * pow2(-i64::from(bits)))).to_f64();
                    worst = worst.max(units);
                    assert!(
                        units <= 4.0 * (degree * degree) as f64,
                        "{bits} bits, t^{k} of {degree}: {units} units"
                    );
                }
            }
        }
    }
    println!("largest cancelled spread in units of u M_k: {worst}");
}

#[test]
fn shift_declines_outside_the_fixed_form() {
    let mut rng = Rng(77);
    let input = source(&mut rng, 128, 5, 0, false);
    let c = float(&mut rng, 128, 1);
    let zero = Mpfr::new(128);
    assert!(shift_balls(128, &input, &c, &zero).is_some());
    // One limb, or more than sixteen.
    let narrow = source(&mut rng, 64, 5, 0, false);
    assert!(shift_balls(64, &narrow, &float(&mut rng, 64, 1), &Mpfr::new(64)).is_none());
    let wide = source(&mut rng, 1025, 5, 0, false);
    assert!(shift_balls(1025, &wide, &float(&mut rng, 1025, 1), &Mpfr::new(1025)).is_none());
    // A center or coefficient wider than the working limbs.
    assert!(shift_balls(128, &input, &float(&mut rng, 129, 1), &zero).is_none());
    let mut widened = input.clone();
    widened[2].re.center = Float::from_raw(float(&mut rng, 200, 0));
    assert!(shift_balls(128, &widened, &c, &zero).is_none());
    // A top coefficient wider than the result precision, though it fits the limbs.
    let mut top = input.clone();
    top[5].im.center = Float::from_raw(float(&mut rng, 128, 0));
    assert!(shift_balls(100, &top, &c, &zero).is_none());
    // Nonfinite values.
    let mut infinite = input.clone();
    infinite[0].re.radius = Float::from_raw(Mpfr::with_val(128, f64::INFINITY));
    assert!(shift_balls(128, &infinite, &c, &zero).is_none());
    infinite = input.clone();
    infinite[1].im.center = Float::from_raw(Mpfr::with_val(128, f64::NAN));
    assert!(shift_balls(128, &infinite, &c, &zero).is_none());
    // Exponents at and beyond the fixed kernel's guard.
    let guard = MAX_OPERAND_EXPONENT;
    let mut huge = input.clone();
    huge[0].re.center = Float::from_raw(float(&mut rng, 128, guard + 1));
    assert!(shift_balls(128, &huge, &c, &zero).is_none());
    // A guarded coefficient whose translation would leave the guard.
    let mut edge = input.clone();
    edge[4].re.center = Float::from_raw(float(&mut rng, 128, guard - 2));
    let big = float(&mut rng, 128, 40);
    assert!(shift_balls(128, &edge, &big, &zero).is_none());
    // Within the guard it still encloses.
    let mut fine = input.clone();
    fine[4].re.center = Float::from_raw(float(&mut rng, 128, 2000));
    let output = shift_balls(128, &fine, &c, &zero).unwrap();
    check_enclosure(&fine, &(exact(&c), Rational::new()), &output);
    // A constant source is returned unchanged in value.
    let constant = source(&mut rng, 128, 0, 0, false);
    let output = shift_balls(128, &constant, &c, &zero).unwrap();
    check_enclosure(&constant, &(exact(&c), Rational::new()), &output);
}

fn value<const L: usize>(x: &Real<L>) -> Rational {
    if x.is_zero() {
        return Rational::new();
    }
    let m = Integer::from_digits(&x.m, rug::integer::Order::Lsf);
    let v = Rational::from(m) * pow2(x.e - 64 * L as i64);
    if x.neg != 0 { -v } else { v }
}

fn random_ball<const L: usize>(
    rng: &mut Rng,
    bits: u32,
    e: i64,
    radius: bool,
) -> (Ball<L>, [Rational; 4]) {
    let part = |rng: &mut Rng| {
        if rng.below(9) == 0 {
            return Real::<L>::ZERO;
        }
        let at = e + rng.signed(30);
        Real::<L>::from_mpfr(&float(rng, bits, at)).unwrap()
    };
    let c = Complex {
        re: part(rng),
        im: part(rng),
    };
    let mut r = [Mag::ZERO; 2];
    if radius {
        for (k, part) in [c.re, c.im].iter().enumerate() {
            r[k] = match rng.below(4) {
                0 => Mag::ZERO,
                1 => Mag::of_real(part).scale(-i64::from(bits)),
                2 => Mag::of_real(part).scale(-i64::from(bits) / 3),
                _ => random_mag(rng, 20).scale(e - 40),
            };
        }
    }
    let exact = [value(&c.re), value(&c.im), mag(r[0]), mag(r[1])];
    (Ball { c, r }, exact)
}

/// A point of the ball: its center moved by `s_k` times each radius.
fn point(ball: &[Rational; 4], s: [i32; 2]) -> (Rational, Rational) {
    (
        Rational::from(&ball[0] + Rational::from(s[0]) * &ball[2]),
        Rational::from(&ball[1] + Rational::from(s[1]) * &ball[3]),
    )
}

fn ball_sums<const L: usize, const A: usize>() -> f64 {
    let mut rng = Rng(0x5eed_0000 + L as u64);
    let mut worst = 0.0f64;
    for round in 0..60 {
        let bits = 64 * L as u32 - (rng.below(64) as u32) * (round % 2);
        let terms = match round % 5 {
            0 => 1,
            1 => 700,
            _ => 1 + rng.below(60) as usize,
        };
        let mut sum = BallSum::<A>::default();
        let mut balls = Vec::with_capacity(terms);
        for t in 0..terms {
            // Spread exponents widely, or cancel the previous term exactly.
            let e = match round % 4 {
                0 => rng.signed(6),
                1 => rng.signed(3000),
                2 => {
                    if t % 3 == 0 {
                        2000
                    } else {
                        -2000 + rng.signed(50)
                    }
                }
                _ => rng.signed(200),
            };
            let (wide, eb_at, narrow) = (rng.below(3) != 0, rng.signed(10), rng.below(3) == 0);
            let (a, ea) = random_ball::<L>(&mut rng, bits, e, wide);
            let (b, eb) = random_ball::<L>(&mut rng, bits, eb_at, narrow);
            let negate = rng.below(2) == 1;
            sum.add(&a.c, a.norms(), &b.c, b.norms(), negate);
            balls.push((ea.clone(), eb.clone(), negate));
            if round % 3 == 2 && t + 1 < terms {
                // The same product with the other sign: an exact cancellation.
                sum.add(&a.c, a.norms(), &b.c, b.norms(), !negate);
                balls.push((ea, eb, !negate));
            }
        }
        let upper = mag(sum.upper::<L>());
        let lower = exact(&sum.lower::<L>(96).unwrap());
        // The center sum and random corners of every ball.
        for corner in 0..12 {
            let mut re = Rational::new();
            let mut im = Rational::new();
            for (a, b, negate) in &balls {
                let pick = |rng: &mut Rng| {
                    if corner == 0 {
                        [0, 0]
                    } else {
                        [rng.below(3) as i32 - 1, rng.below(3) as i32 - 1]
                    }
                };
                let (ar, ai) = point(a, pick(&mut rng));
                let (br, bi) = point(b, pick(&mut rng));
                let (pr, pi) = (
                    Rational::from(&ar * &br) - Rational::from(&ai * &bi),
                    Rational::from(&ar * &bi) + Rational::from(&ai * &br),
                );
                if *negate {
                    re -= pr;
                    im -= pi;
                } else {
                    re += pr;
                    im += pi;
                }
            }
            let norm = re.abs() + im.abs();
            assert!(
                norm <= upper,
                "{L} limbs, round {round}: |z| {} > upper {}",
                norm.to_f64(),
                upper.to_f64()
            );
            assert!(
                norm >= lower,
                "{L} limbs, round {round}: |z| {} < lower {}",
                norm.to_f64(),
                lower.to_f64()
            );
            // How tight the bracket is, for sums without exact cancellation.
            if corner == 0 && norm > 0 && round % 3 != 2 {
                let spread = Rational::from(&upper - &lower) / &norm;
                worst = worst.max(spread.to_f64());
            }
        }
    }
    worst
}

#[test]
fn ball_sums_bracket_every_sum_of_values_in_the_balls() {
    let mut spreads = Vec::new();
    macro_rules! run {
        ($($l:literal => $a:literal),*) => {$( spreads.push(ball_sums::<$l, $a>()); )*};
    }
    run!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18);
    println!("largest (upper - lower) / |sum| over the widths: {spreads:?}");
}

#[test]
fn integer_multiples_enclose_the_exact_product() {
    fn check<const L: usize, const A: usize>(rng: &mut Rng) {
        for _ in 0..500 {
            let bits = 64 * L as u32 - rng.below(70.min(64 * L as u64 - 1)) as u32;
            let at = rng.signed(5000);
            let (x, ex) = random_ball::<L>(rng, bits, at, false);
            let k = match rng.below(4) {
                0 => 1 + rng.below(300),
                1 => 1u64 << rng.below(63),
                2 => u64::MAX >> rng.below(63),
                _ => rng.next() | 1,
            };
            let b = Ball::<L>::of_multiple::<A>(&x.c, k);
            let [re, im, rr, ri] = [value(&b.c.re), value(&b.c.im), mag(b.r[0]), mag(b.r[1])];
            let k = Rational::from(k);
            assert!((Rational::from(&ex[0] * &k) - &re).abs() <= rr);
            assert!((Rational::from(&ex[1] * &k) - &im).abs() <= ri);
            // A product of at most 64L bits by k is exact, or within 2^-60.
            let size = Rational::from(&ex[0] * &k).abs() + Rational::from(&ex[1] * &k).abs();
            assert!(Rational::from(&rr + &ri) <= size * pow2(-(64 * L as i64) + 4));
        }
    }
    let mut rng = Rng(0xabcdef);
    macro_rules! run {
        ($($l:literal => $a:literal),*) => {$( check::<$l, $a>(&mut rng); )*};
    }
    run!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18);
}

#[path = "fixed_ball_cancellation_tests.rs"]
mod cancellation;
