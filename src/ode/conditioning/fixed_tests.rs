//! The fixed-width conditioning evaluation against exact dyadic arithmetic
//! and the MPFR ball evaluation: every enclosure holds at 2 to 16 limbs,
//! under cancellation and over huge and tiny exponents, the checked digits
//! match the MPFR path, and every case the fixed form cannot hold falls back
//! to it.
use super::*;
use rug::Integer;
use std::cmp::Ordering;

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

/// An exact dyadic `m 2^e`.
#[derive(Clone, Debug)]
struct Dyadic {
    m: Integer,
    e: i64,
}

impl Dyadic {
    fn zero() -> Self {
        Self {
            m: Integer::new(),
            e: 0,
        }
    }

    fn of(x: &Float) -> Self {
        // MPFR gives a zero its minimum exponent.
        if x.as_raw().is_zero() {
            return Self::zero();
        }
        let (m, e) = x.as_raw().to_integer_exp().expect("a finite value");
        Self { m, e: i64::from(e) }
    }

    fn add(&self, other: &Self) -> Self {
        if other.m.is_zero() {
            return self.clone();
        }
        if self.m.is_zero() {
            return other.clone();
        }
        let e = self.e.min(other.e);
        Self {
            m: (self.m.clone() << (self.e - e) as u32) + (other.m.clone() << (other.e - e) as u32),
            e,
        }
    }

    fn neg(&self) -> Self {
        Self {
            m: -self.m.clone(),
            e: self.e,
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            m: self.m.clone() * &other.m,
            e: self.e + other.e,
        }
    }

    /// `|self| <= bound` for a nonnegative `bound`.
    fn within(&self, bound: &Self) -> bool {
        if self.m.is_zero() {
            return true;
        }
        if bound.m.is_zero() {
            return false;
        }
        let e = self.e.min(bound.e);
        let a = self.m.clone().abs() << (self.e - e) as u32;
        let b = bound.m.clone() << (bound.e - e) as u32;
        a.cmp(&b) != Ordering::Greater
    }
}

type Gaussian = (Dyadic, Dyadic);

fn exact(z: &C) -> Gaussian {
    (Dyadic::of(&z.re), Dyadic::of(&z.im))
}

fn multiply(a: &Gaussian, b: &Gaussian) -> Gaussian {
    (
        a.0.mul(&b.0).add(&a.1.mul(&b.1).neg()),
        a.0.mul(&b.1).add(&a.1.mul(&b.0)),
    )
}

fn horner(a: &[Gaussian], z: &Gaussian) -> Gaussian {
    a.iter()
        .rev()
        .fold((Dyadic::zero(), Dyadic::zero()), |s, x| {
            let t = multiply(&s, z);
            (t.0.add(&x.0), t.1.add(&x.1))
        })
}

/// `x + σ |x| 2^-min(bits, q)` for a random sign `σ` or zero, a point of the
/// one-unit perturbation of a stored part of precision `q`.
fn corner(rng: &mut Rng, x: &Float, bits: u32) -> Dyadic {
    let value = Dyadic::of(x);
    let shift = i64::from(bits.min(x.prec()));
    let unit = Dyadic {
        m: value.m.clone().abs(),
        e: value.e - shift,
    };
    match rng.below(3) {
        0 => value.add(&unit),
        1 => value.add(&unit.neg()),
        _ => value,
    }
}

fn perturbed(rng: &mut Rng, z: &C, bits: u32) -> Gaussian {
    (corner(rng, &z.re, bits), corner(rng, &z.im, bits))
}

fn contains(ball: &ComplexBall, v: &Gaussian) -> bool {
    let part = |b: &RealBall, x: &Dyadic| {
        x.add(&Dyadic::of(&b.center).neg())
            .within(&Dyadic::of(&b.radius))
    };
    part(&ball.re, &v.0) && part(&ball.im, &v.1)
}

/// A value of `bits` significant bits (all ones, a single bit or random) of
/// magnitude in `[2^(e - 1), 2^e)`, of either sign.
fn float(rng: &mut Rng, bits: u32, e: i64) -> Float {
    let limbs = (bits as usize).div_ceil(64);
    let mut digits = vec![0u64; limbs];
    match rng.below(6) {
        0 => digits.fill(!0),
        1 => {}
        _ => digits.iter_mut().for_each(|w| *w = rng.next()),
    }
    let mut n = Integer::from_digits(&digits, rug::integer::Order::Lsf);
    n.keep_bits_mut(bits);
    n.set_bit(bits - 1, true);
    let mut x = rug::Float::with_val(bits, &n);
    x <<= (e - i64::from(bits)) as i32;
    if rng.below(2) == 1 {
        x = -x;
    }
    Float::from_raw(x)
}

fn complex(rng: &mut Rng, bits: u32, e: i64, real: bool) -> C {
    let part = |rng: &mut Rng| {
        if rng.below(8) == 0 {
            Float::with_val(bits, 0)
        } else {
            let jitter = rng.below(9) as i64 - 4;
            float(rng, bits, e + jitter)
        }
    };
    let re = part(rng);
    let im = if real {
        Float::with_val(bits, 0)
    } else {
        part(rng)
    };
    C::new(re, im)
}

/// Taylor-like coefficients `[power][polynomial]`, of magnitude about
/// `2^(-decay k)` at power `k`.
fn coefficients(
    rng: &mut Rng,
    bits: u32,
    n: usize,
    degree: usize,
    decay: i64,
    real: bool,
) -> Vec<Vec<C>> {
    (0..=degree)
        .map(|k| {
            (0..n)
                .map(|_| complex(rng, bits, -decay * k as i64, real))
                .collect()
        })
        .collect()
}

fn forced_mpfr(p: Precision, coefficients: &[Vec<C>]) -> ConditioningChart {
    FORCE_MPFR_CONDITIONING.with(|force| force.set(true));
    let chart = ConditioningChart::new(p, coefficients);
    FORCE_MPFR_CONDITIONING.with(|force| force.set(false));
    let chart = chart.unwrap();
    assert!(chart.fixed.is_none());
    chart
}

fn radius(ball: &ComplexBall) -> f64 {
    ball.re.radius.to_f64() + ball.im.radius.to_f64()
}

/// The fixed balls contain the exact value at the stored centers and at
/// random corners of the perturbation boxes, for 2 to 16 limbs at full and
/// partial top limbs, degrees up to 189, coefficients spread over
/// `2^±3400`, real and complex polynomials and steps; and their radii stay
/// within a few units of the MPFR balls'.
#[test]
fn fixed_balls_enclose_every_perturbed_value() {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    let (mut lowest, mut highest) = (f64::INFINITY, 0.0f64);
    for bits in [80, 128, 129, 249, 415, 462, 640, 1024] {
        let p = Precision { bits };
        for degree in [0, 1, 6, 40, 189] {
            for decay in [0, 18, -18] {
                for real in [false, true] {
                    let a = coefficients(&mut rng, bits, 2, degree, decay, real);
                    let real_step = real && rng.below(2) == 0;
                    let step = complex(&mut rng, bits, decay - 1, real_step);
                    let fixed = native::fixed_polynomials(bits, &a).expect("a fixed form");
                    let balls = fixed.evaluate(bits, &step).expect("a fixed evaluation");
                    let mpfr = forced_mpfr(p, &a).mpfr_balls(p, &step);
                    for (i, (ball, other)) in balls.iter().zip(&mpfr).enumerate() {
                        let polynomial = a.iter().map(|row| exact(&row[i])).collect::<Vec<_>>();
                        assert!(
                            contains(ball, &horner(&polynomial, &exact(&step))),
                            "{bits} bits, degree {degree}, decay {decay}, real {real}"
                        );
                        for _ in 0..3 {
                            let corners = a
                                .iter()
                                .map(|row| perturbed(&mut rng, &row[i], bits))
                                .collect::<Vec<_>>();
                            let z = perturbed(&mut rng, &step, bits);
                            assert!(
                                contains(ball, &horner(&corners, &z)),
                                "{bits} bits, degree {degree}, decay {decay}, real {real}"
                            );
                        }
                        let (fixed, mpfr) = (radius(ball), radius(other));
                        if mpfr > 0.0 {
                            lowest = lowest.min(fixed / mpfr);
                            highest = highest.max(fixed / mpfr);
                        } else {
                            assert_eq!(fixed, 0.0);
                        }
                    }
                }
            }
        }
    }
    // The fixed step charges `u |c'|` for its rounding even when the result
    // is exact (a zero step, say), where the MPFR interval adds nothing.
    println!("fixed / MPFR radius: {lowest} to {highest}");
    assert!(highest <= 2.0 + 1e-12, "{highest}");
}

/// `(1 - z)^d w` expanded at 415 bits and evaluated next to its root, where
/// every power cancels, at exponents near `2^±3000`.
#[test]
fn fixed_balls_enclose_total_cancellation() {
    let bits = 415;
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    for d in [3usize, 17, 60] {
        for scale in [0i32, 3000, -3000] {
            let mut binomial = Integer::from(1);
            let w = complex(&mut rng, bits, 0, false);
            let a = (0..=d)
                .map(|k| {
                    if k > 0 {
                        binomial = binomial.clone() * (d + 1 - k) as u32 / k as u32;
                    }
                    let mut b = rug::Float::with_val(bits, &binomial) << scale;
                    if k % 2 == 1 {
                        b = -b;
                    }
                    let b = Float::from_raw(b);
                    vec![C::new(b.clone() * &w.re, b * &w.im)]
                })
                .collect::<Vec<_>>();
            for gap in [1i32, 40, 200] {
                let near = Float::from_raw(
                    rug::Float::with_val(bits, 1) + (rug::Float::with_val(bits, 1) >> gap),
                );
                let step = C::new(
                    near,
                    Float::from_raw(rug::Float::with_val(bits, 1) >> (gap + 3)),
                );
                let fixed = native::fixed_polynomials(bits, &a).expect("a fixed form");
                let balls = fixed.evaluate(bits, &step).expect("a fixed evaluation");
                let polynomial = a.iter().map(|row| exact(&row[0])).collect::<Vec<_>>();
                assert!(contains(&balls[0], &horner(&polynomial, &exact(&step))));
                for _ in 0..4 {
                    let corners = a
                        .iter()
                        .map(|row| perturbed(&mut rng, &row[0], bits))
                        .collect::<Vec<_>>();
                    let z = perturbed(&mut rng, &step, bits);
                    assert!(
                        contains(&balls[0], &horner(&corners, &z)),
                        "d {d}, scale {scale}, gap {gap}"
                    );
                }
            }
        }
    }
}

/// On Taylor-like charts the fixed and MPFR checks report the same digits
/// or precision demand, or ones a digit or a bit apart: the two enclosures
/// differ only in their roundings.
#[test]
fn fixed_and_mpfr_checks_agree() {
    let mut rng = Rng(0x6a09_e667_f3bc_c909);
    let (mut compared, mut different) = (0, 0);
    for bits in [128, 249, 415, 462, 1024] {
        let p = Precision { bits };
        for decay in [0, 18, -18] {
            for real in [false, true] {
                let a = coefficients(&mut rng, bits, 6, 189, decay, real);
                let real_step = real && rng.below(2) == 0;
                let step = complex(&mut rng, bits, decay - 1, real_step);
                let chart = ConditioningChart::new(p, &a).unwrap();
                assert!(chart.fixed.is_some());
                let mpfr = forced_mpfr(p, &a);
                let centers = chart.mpfr_balls(p, &step);
                for offset in [0, 20, 60, 100, 300] {
                    let values = centers
                        .iter()
                        .map(|b| {
                            let shift = Float::from_raw(rug::Float::with_val(bits, 1) >> offset);
                            C::new(b.re.center.clone() + shift, b.im.center.clone())
                        })
                        .collect::<Vec<_>>();
                    for digits in [10, 20, 40] {
                        let fixed = chart.check(p, &step, &values, digits);
                        let other = mpfr.check(p, &step, &values, digits);
                        let demand = |result: &Result<u32>| match result {
                            Err(Error::InsufficientPrecision { minimum_bits, .. }) => *minimum_bits,
                            other => panic!("{other:?}"),
                        };
                        let gap = match (&fixed, &other) {
                            (Ok(a), Ok(b)) => a.abs_diff(*b),
                            _ => demand(&fixed).abs_diff(demand(&other)),
                        };
                        assert!(
                            gap <= 1,
                            "{bits} bits, decay {decay}: {fixed:?} against {other:?}"
                        );
                        different += usize::from(gap > 0);
                        compared += 1;
                    }
                }
            }
        }
    }
    println!("{different} of {compared} checks one digit or bit apart");
    assert_eq!(compared, 5 * 3 * 2 * 5 * 3);
}

/// A part wider than the working limbs, a one-limb or seventeen-limb
/// precision, a wide step, or a check at another precision leaves the
/// evaluation to the MPFR balls, rebuilt exactly from the fixed form.
#[test]
fn unsupported_cases_fall_back_to_mpfr_balls() {
    let mut rng = Rng(0xbb67_ae85_84ca_a73b);
    let bits = 100;
    let p = Precision { bits };
    let mut a = coefficients(&mut rng, bits, 3, 12, 4, false);
    let step = complex(&mut rng, bits, 3, false);
    // Seeds narrower than the working precision keep their own units.
    a[0][1] = C::new(float(&mut rng, 40, 2), Float::with_val(16, 0));
    let chart = ConditioningChart::new(p, &a).unwrap();
    let fixed = chart.fixed.as_ref().expect("a fixed form");
    let rebuilt = fixed.coefficients();
    for (row, original) in rebuilt.iter().zip(&a) {
        for (x, y) in row.iter().zip(original) {
            for (x, y) in [(&x.re, &y.re), (&x.im, &y.im)] {
                assert_eq!(x.prec(), y.prec());
                assert_eq!(x.as_raw(), y.as_raw());
            }
        }
    }
    let mpfr = forced_mpfr(p, &a);
    let values = mpfr
        .mpfr_balls(p, &step)
        .iter()
        .map(|b| C::new(b.re.center.clone(), b.im.center.clone()))
        .collect::<Vec<_>>();
    let check = |chart: &ConditioningChart, p: Precision, step: &C| {
        chart.check(p, step, &values, 20).map_err(|e| e.to_string())
    };
    // A step wider than the working limbs.
    let wide = C::new(float(&mut rng, 200, 3), float(&mut rng, 200, 3));
    assert!(fixed.evaluate(bits, &wide).is_none());
    assert_eq!(check(&chart, p, &wide), check(&mpfr, p, &wide));
    // A check at another precision.
    let other = Precision { bits: 140 };
    assert!(fixed.evaluate(140, &step).is_none());
    assert_eq!(check(&chart, other, &step), check(&mpfr, other, &step));
    // A coefficient wider than the working limbs.
    let mut wide_coefficients = a.clone();
    wide_coefficients[3][2] = C::new(float(&mut rng, 200, -9), float(&mut rng, 7, -9));
    assert!(
        ConditioningChart::new(p, &wide_coefficients)
            .unwrap()
            .fixed
            .is_none()
    );
    // Widths outside 2 to 16 limbs.
    for bits in [64, 1025] {
        let a = coefficients(&mut rng, bits, 2, 5, 1, false);
        assert!(native::fixed_polynomials(bits, &a).is_none());
        assert!(
            ConditioningChart::new(Precision { bits }, &a)
                .unwrap()
                .fixed
                .is_none()
        );
    }
}
