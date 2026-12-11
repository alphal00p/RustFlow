//! The fixed-width Taylor sums of `evaluate_taylor` and of the point-defect
//! derivative against exact dyadic sums and against the MPFR kernel: every
//! result is within the a priori Horner bound, the errors are on average no
//! larger than the kernel's, and every case the fixed form cannot hold is
//! left to the kernel.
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

    fn integer(k: u64) -> Self {
        Self {
            m: Integer::from(k),
            e: 0,
        }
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

    fn abs(&self) -> Self {
        Self {
            m: self.m.clone().abs(),
            e: self.e,
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            m: self.m.clone() * &other.m,
            e: self.e + other.e,
        }
    }

    fn scale(&self, k: i64) -> Self {
        Self {
            m: self.m.clone(),
            e: self.e + k,
        }
    }

    fn cmp(&self, other: &Self) -> Ordering {
        let e = self.e.min(other.e);
        let a = self.m.clone() << (self.e - e) as u32;
        let b = other.m.clone() << (other.e - e) as u32;
        a.cmp(&b)
    }

    fn log2(&self) -> f64 {
        if self.m.is_zero() {
            return f64::NEG_INFINITY;
        }
        let bits = self.m.significant_bits();
        let top = (self.m.clone().abs() >> bits.saturating_sub(53)).to_f64();
        top.log2() + f64::from(bits.saturating_sub(53)) + self.e as f64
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

fn one_norm(z: &Gaussian) -> Dyadic {
    z.0.abs().add(&z.1.abs())
}

/// The exact sum and `Σ |c_k|₁ |h|₁^k` over the same terms.
fn exact_sum(coefficients: &[Vec<C>], i: usize, h: &C, derivative: bool) -> (Gaussian, Dyadic) {
    let point = exact(h);
    let radius = one_norm(&point);
    let first = usize::from(derivative);
    let mut sum = (Dyadic::zero(), Dyadic::zero());
    let mut scale = Dyadic::zero();
    for (k, row) in coefficients.iter().enumerate().skip(first).rev() {
        let mut c = exact(&row[i]);
        if derivative {
            let k = Dyadic::integer(k as u64);
            c = (c.0.mul(&k), c.1.mul(&k));
        }
        let t = multiply(&sum, &point);
        sum = (t.0.add(&c.0), t.1.add(&c.1));
        scale = scale.mul(&radius).add(&one_norm(&c));
    }
    (sum, scale)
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

fn mpfr_sums(p: Precision, coefficients: &[Vec<C>], h: &C, derivative: bool) -> Vec<C> {
    FORCE_MPFR_HORNER.with(|force| force.set(true));
    let sums = if derivative {
        derivatives(p, coefficients, h)
    } else {
        evaluate_taylor(p, coefficients, h).0
    };
    FORCE_MPFR_HORNER.with(|force| force.set(false));
    sums
}

/// The MPFR kernel's derivative sums of `residual_is_small`.
fn derivatives(p: Precision, coefficients: &[Vec<C>], h: &C) -> Vec<C> {
    if let Some(fixed) = fixed_taylor(p, coefficients, h, true) {
        return fixed;
    }
    use crate::numeric::kernel::{Kernel, Raw};
    let mut kernel = Kernel::new(p);
    let (mut sum, mut scaled) = (Raw::zero(p), Raw::zero(p));
    (0..coefficients[0].len())
        .map(|i| {
            sum.set_zero();
            for k in (1..coefficients.len()).rev() {
                let coefficient = &coefficients[k][i];
                if kernel.scale_integer(&mut scaled, coefficient, k as i64) {
                    kernel.horner(&mut sum, h, &scaled);
                } else {
                    kernel.horner(&mut sum, h, &p.scale(coefficient, k as i64, 1));
                }
            }
            sum.to_complex()
        })
        .collect()
}

fn error(computed: &C, exact: &Gaussian) -> Dyadic {
    let (re, im) = (Dyadic::of(&computed.re), Dyadic::of(&computed.im));
    let (re, im) = (re.add(&exact.0.neg()).abs(), im.add(&exact.1.neg()).abs());
    if re.cmp(&im) == Ordering::Less {
        im
    } else {
        re
    }
}

/// Values and derivatives at 2 to 16 limbs (full and partial top limbs),
/// degrees up to 189, coefficients spread over `2^±3400`, real and complex:
/// the fixed sums stay within `2 (N + 1) u Σ |c_k|₁ |h|₁^k` of the exact sum
/// (one rounding per step), and their errors are on average no larger than
/// the kernel's.
#[test]
fn fixed_taylor_sums_are_within_the_horner_bound() {
    let mut rng = Rng(0x510e_527f_ade6_82d1);
    let mut worst = f64::NEG_INFINITY;
    // Sums of `log2 (error / (u Σ |c_k|₁ |h|₁^k))`, fixed and kernel, each at
    // least -80 (an exact result).
    let (mut totals, mut count) = ([0.0f64; 2], 0);
    for bits in [80, 128, 129, 249, 415, 462, 640, 1024] {
        let p = Precision { bits };
        for degree in [0, 1, 6, 40, 189] {
            for decay in [0, 18, -18] {
                for real in [false, true] {
                    let a = coefficients(&mut rng, bits, 3, degree, decay, real);
                    let real_step = real && rng.below(2) == 0;
                    let h = complex(&mut rng, bits, decay - 1, real_step);
                    for derivative in [false, true] {
                        let fixed = fixed_taylor(p, &a, &h, derivative).expect("a fixed sum");
                        let mpfr = mpfr_sums(p, &a, &h, derivative);
                        for i in 0..3 {
                            let (sum, scale) = exact_sum(&a, i, &h, derivative);
                            let terms = (a.len() + 1) as i64;
                            let bound = scale
                                .mul(&Dyadic::integer(2 * terms as u64))
                                .scale(-i64::from(bits));
                            let e = error(&fixed[i], &sum);
                            assert!(
                                e.cmp(&bound) != Ordering::Greater,
                                "{bits} bits, degree {degree}, decay {decay}, derivative {derivative}"
                            );
                            let kernel = error(&mpfr[i], &sum);
                            if !scale.m.is_zero() {
                                let relative = |e: &Dyadic| {
                                    (e.log2() - scale.log2() + f64::from(bits)).max(-80.0)
                                };
                                worst = worst.max(relative(&e));
                                totals[0] += relative(&e);
                                totals[1] += relative(&kernel);
                                count += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    let [fixed, kernel] = totals.map(|t| t / f64::from(count));
    println!(
        "largest fixed error 2^{worst:.2} u Σ |c_k|₁ |h|₁^k; mean log2 of the relative \
         error: fixed {fixed:.2}, kernel {kernel:.2}, over {count} sums"
    );
    // One rounding per step instead of three per part: no larger on average.
    assert!(fixed <= kernel, "{fixed} against {kernel}");
}

/// A width outside 2 to 16 limbs, a coefficient or point wider than the
/// working limbs, or a nonfinite value is left to the kernel, whose results
/// `evaluate_taylor` then returns bit for bit.
#[test]
fn unsupported_taylor_sums_fall_back_to_the_kernel() {
    let mut rng = Rng(0x9b05_688c_2b3e_6c1f);
    let same = |a: &[C], b: &[C]| {
        a.len() == b.len()
            && a.iter().zip(b).all(|(x, y)| {
                x.re.as_raw() == y.re.as_raw()
                    && x.im.as_raw() == y.im.as_raw()
                    && x.re.prec() == y.re.prec()
                    && x.im.prec() == y.im.prec()
            })
    };
    for bits in [64, 1025] {
        let p = Precision { bits };
        let a = coefficients(&mut rng, bits, 2, 9, 1, false);
        let h = complex(&mut rng, bits, 0, false);
        assert!(fixed_taylor(p, &a, &h, false).is_none());
        assert!(same(
            &evaluate_taylor(p, &a, &h).0,
            &mpfr_sums(p, &a, &h, false)
        ));
    }
    let bits = 200;
    let p = Precision { bits };
    let mut a = coefficients(&mut rng, bits, 2, 9, 1, false);
    let h = complex(&mut rng, bits, 0, false);
    assert!(fixed_taylor(p, &a, &h, false).is_some());
    let wide = complex(&mut rng, 300, 0, false);
    assert!(fixed_taylor(p, &a, &wide, true).is_none());
    assert!(same(
        &evaluate_taylor(p, &a, &wide).0,
        &mpfr_sums(p, &a, &wide, false)
    ));
    a[4][1] = complex(&mut rng, 300, -4, false);
    assert!(fixed_taylor(p, &a, &h, false).is_none());
    assert!(same(
        &evaluate_taylor(p, &a, &h).0,
        &mpfr_sums(p, &a, &h, false)
    ));
    let mut infinite = coefficients(&mut rng, bits, 2, 3, 1, false);
    infinite[2][0] = C::new(
        Float::with_val(bits, f64::INFINITY),
        Float::with_val(bits, 0),
    );
    assert!(fixed_taylor(p, &infinite, &h, false).is_none());
    assert!(fixed_taylor(p, &infinite, &h, true).is_none());
}
