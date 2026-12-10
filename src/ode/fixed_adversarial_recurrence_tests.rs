//! The fixed-width recurrence on hand-built rows (all-ones significands, wide
//! exponent spreads, leading cancellation) against exact rational sums of the
//! stored values, and against what the recurrence certificate charges:
//! `gamma = 2(M + 2)u` per sum and `2u` per division.
use super::{NormalizedTaylorRow, PolynomialRow, fixed_recurrence};
use crate::{ComplexFloat as C, Precision};
use rug::{Float as Mpfr, Integer, Rational, float::Round};
use symbolica::domains::float::Float;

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

fn real(rng: &mut Rng, bits: u32, exponent: i32) -> Float {
    let mut m = match rng.below(5) {
        0 => (Integer::from(1) << bits) - 1u32,
        1 => Integer::from(1) << (bits - 1),
        2 => (Integer::from(1) << (bits - 1)) + 1u32,
        _ => {
            let mut m = Integer::new();
            for _ in 0..bits.div_ceil(64) {
                m <<= 64;
                m += rng.next();
            }
            m.keep_bits_mut(bits);
            m.set_bit(bits - 1, true);
            m
        }
    };
    if rng.below(2) == 1 {
        m = -m;
    }
    Float::from_raw(Mpfr::with_val(bits, &m) << (exponent - bits as i32))
}

fn complex(rng: &mut Rng, bits: u32, spread: i32) -> C {
    let zero = || Float::from_raw(Mpfr::new(bits));
    let e = |rng: &mut Rng| rng.below(2 * spread as u64 + 1) as i32 - spread;
    match rng.below(8) {
        0 => C::new(zero(), zero()),
        1 => {
            let e = e(rng);
            C::new(real(rng, bits, e), zero())
        }
        2 => {
            let e = e(rng);
            C::new(zero(), real(rng, bits, e))
        }
        _ => {
            let (a, b) = (e(rng), e(rng));
            C::new(real(rng, bits, a), real(rng, bits, b))
        }
    }
}

fn exact(x: &Float) -> Rational {
    x.as_raw().to_rational().unwrap()
}

fn one_norm(z: &C) -> Rational {
    exact(&z.re).abs() + exact(&z.im).abs()
}

fn run(bits: u32, channels: usize, spread: i32, seed: u64) -> (usize, f64) {
    let p = Precision { bits };
    let n = 3;
    let order = 14;
    let mut rng = Rng(seed);
    let size = n * channels;
    // A seed wider than the working precision where the limbs have room.
    let wide = (bits + 40).min(64 * bits.div_ceil(64));
    let mut values: Vec<C> = (0..size)
        .map(|i| complex(&mut rng, if i == 2 { wide } else { bits }, spread))
        .collect();
    // Equal seeds for the cancelling entries of row 0.
    values[0] = C::new(real(&mut rng, bits, 3), real(&mut rng, bits, -2));
    values[1] = values[0].clone();
    let limbs = bits.div_ceil(64) as i32;
    let rows = (0..n)
        .map(|i| {
            let mut denominator = vec![p.i(1)];
            for _ in 0..3 {
                denominator.push(complex(&mut rng, bits, spread));
            }
            let mut entries = Vec::new();
            for column in 0..size {
                if rng.below(4) == 0 && !(i == 0 && column < 2) {
                    continue;
                }
                let length = 1 + rng.below(4) as usize;
                entries.push((
                    column,
                    (0..length)
                        .map(|_| complex(&mut rng, bits, spread))
                        .collect::<Vec<_>>(),
                ));
            }
            if i == 0 {
                // a y_0 - a y_1 cancels exactly at k = 0, leaving terms that
                // sit at, just inside and just below the register's last bit.
                let a = C::new(real(&mut rng, bits, 40), real(&mut rng, bits, 39));
                entries[0].1 = vec![a.clone(), complex(&mut rng, bits, 2)];
                entries[1].1 = vec![p.neg(&a), complex(&mut rng, bits, 2)];
                for (slot, drop) in [(2usize, 64 * (limbs + 1) - 3), (3, 64 * (limbs + 1) + 2)] {
                    if let Some(entry) = entries.get_mut(slot) {
                        let e = 40 - drop;
                        entry.1 =
                            vec![C::new(real(&mut rng, bits, e), real(&mut rng, bits, e - 1))];
                    }
                }
            }
            NormalizedTaylorRow {
                polynomials: PolynomialRow {
                    denominator,
                    entries,
                },
                divisor: p.i(1),
            }
        })
        .collect::<Vec<_>>();
    let (y, q) = fixed_recurrence(p, &rows, n, channels, order, &values)
        .expect("the fixed kernel must take these rows");
    assert_eq!(y[0], values);
    let u = Rational::from((1, Integer::from(1) << bits));
    let (mut checked, mut worst) = (0usize, 0.0f64);
    for k in 0..order {
        for e in 0..channels {
            for (i, row) in rows.iter().enumerate() {
                let row = &row.polynomials;
                let out = e * n + i;
                let (mut re, mut im, mut mass) =
                    (Rational::new(), Rational::new(), Rational::new());
                let mut real_products = 0u64;
                let mut add = |a: &C, b: &C, sign: i32| {
                    let (ar, ai, br, bi) = (exact(&a.re), exact(&a.im), exact(&b.re), exact(&b.im));
                    re += Rational::from(sign) * (ar.clone() * &br - ai.clone() * &bi);
                    im += Rational::from(sign) * (ar * &bi + ai * &br);
                    mass += one_norm(a) * one_norm(b);
                    real_products += 2;
                };
                // The certificate's operation count for this row.
                let mut operations = row.denominator.len() - 1;
                for (column, polynomial) in &row.entries {
                    operations += polynomial.len();
                    let shift = column / n;
                    if shift > e {
                        continue;
                    }
                    let source = (e - shift) * n + column % n;
                    for (l, a) in polynomial.iter().enumerate().take(k + 1) {
                        add(a, &y[k - l][source], 1);
                    }
                }
                for (l, d) in row.denominator.iter().enumerate().skip(1).take(k) {
                    add(d, &q[k - l][out], -1);
                }
                let stored = &q[k][out];
                assert!(stored.re.as_raw().prec() == bits && stored.im.as_raw().prec() == bits);
                let error = (exact(&stored.re) - &re).abs() + (exact(&stored.im) - &im).abs();
                // The module's bound, with T real products per accumulator.
                let slack = Rational::from((
                    Integer::from((limbs as u64 + 1) * real_products),
                    Integer::from(1) << 62,
                ));
                assert!(
                    error <= (Rational::from(1) + slack) * &u * &mass,
                    "bits {bits} k {k} out {out}: module bound"
                );
                // The certificate's charge for the sum.
                let gamma = Rational::from(2 * (operations as u64 + 2)) * &u;
                assert!(error <= gamma * &mass, "bits {bits} k {k} out {out}: gamma");
                if mass != 0 {
                    worst = worst.max((error / (u.clone() * &mass)).to_f64());
                }
                // The division: MPFR's correctly rounded quotient, within the
                // certificate's 2u of the stored derivative.
                let next = &y[k + 1][out];
                for (a, b) in [(&next.re, &stored.re), (&next.im, &stored.im)] {
                    let quotient = exact(b) / Rational::from(k as u64 + 1);
                    let reference = Mpfr::with_val_round(bits, &quotient, Round::Nearest).0;
                    assert!(a.as_raw().prec() == bits && *a.as_raw() == reference);
                    assert!(
                        (exact(a) * Rational::from(k as u64 + 1) - exact(b)).abs()
                            <= Rational::from(2) * &u * exact(b).abs()
                    );
                }
                checked += 1;
            }
        }
    }
    (checked, worst)
}

#[test]
fn hand_built_rows_stay_within_the_certificate_charge() {
    let mut total = 0;
    let mut worst = 0.0f64;
    for bits in [
        65, 100, 127, 128, 129, 150, 191, 192, 193, 256, 415, 462, 502, 588, 640, 704, 832, 840,
        960, 961, 1000, 1023, 1024,
    ] {
        for (channels, spread, seed) in [
            (1, 3, 1u64),
            (1, 90, 2),
            (2, 40, 3),
            (2, 700, 4),
            (1, 5000, 5),
        ] {
            let (checked, w) = run(bits, channels, spread, seed ^ (u64::from(bits) << 8));
            total += checked;
            worst = worst.max(w);
        }
    }
    println!("checked {total} coefficients; largest error {worst} u sum");
    assert!(worst <= 1.0 + 1e-9);
}

/// The fixed-width analogue of `rounded_cancellation_leaves_a_low_degree_defect`:
/// with 2^200 in place of 2^80 the unit term lies below the last bit of the
/// four-limb register at 80 bits, so the fixed kernel itself returns zero for
/// 2^200 + 1 - 2^200. The certificate must still report the defect of one.
#[test]
fn a_term_below_the_register_is_inside_the_certificate_charge() -> crate::Result<()> {
    use super::{DifferentialSystem, recurrence::Certificate};
    use symbolica::prelude::*;
    let p = Precision { bits: 80 };
    let x = symbol!("fixed_adversarial_recurrence::x");
    let big = Atom::num(2).pow(200);
    let zero = Atom::num(0);
    let system = DifferentialSystem {
        variable: x,
        matrix: vec![
            vec![big.clone(), Atom::num(1), -big],
            vec![zero.clone(); 3],
            vec![zero; 3],
        ],
    }
    .compile(p, &Default::default())?;
    let values = vec![p.i(1); 3];
    let rows = system.normalized_rows(&p.zero(), 1)?;
    assert!(fixed_recurrence(p, &rows, 3, 1, 1, &values).is_some());
    let generated = system.taylor_recurrence(&p.zero(), &values, 1, 1)?;
    // The exact derivative is one; the register dropped it.
    assert_eq!(generated.derivative[0][0], p.zero());
    let certificate = Certificate::new(
        p,
        &system.exact_source_rows,
        &p.zero(),
        &generated,
        &crate::CancellationToken::default(),
    )?
    .expect("fixture must be admissible");
    let huge = Float::from_raw(Mpfr::with_val(80, 1) << 400);
    let bounds = certificate
        .certify(p, &p.i(1), &values, &huge)
        .expect("a huge budget admits the bound");
    println!("bound {} for a defect of one", bounds[0]);
    assert!(bounds[0] >= p.real(1));
    // And a budget below the true defect is refused.
    let half = Float::from_raw(Mpfr::with_val(80, 0.5));
    assert!(certificate.certify(p, &p.i(1), &values, &half).is_none());
    Ok(())
}

/// Operands whose exponents could carry a later sum out of `i64`, and orders
/// long enough to chain smaller ones that far, decline the fixed kernel.
#[test]
fn extreme_exponents_and_orders_decline_the_fixed_kernel() {
    let p = Precision { bits: 130 };
    let scaled = |shifts: u32| {
        let mut x = Mpfr::with_val(p.bits, 1.5);
        for _ in 0..shifts {
            x <<= 1u32 << 20;
        }
        assert!(x.is_finite());
        C::new(Float::from_raw(x), Float::from_raw(Mpfr::new(p.bits)))
    };
    let rows = |a: C| {
        vec![NormalizedTaylorRow {
            polynomials: PolynomialRow {
                denominator: vec![p.i(1)],
                entries: vec![(0, vec![a])],
            },
            divisor: p.i(1),
        }]
    };
    let one = vec![p.i(1)];
    // 1.5 * 2^(63 * 2^20) lies inside the limit of 2^26 = 64 * 2^20, and its
    // square, the second derivative coefficient, inside MPFR's range.
    assert!(fixed_recurrence(p, &rows(scaled(63)), 1, 1, 2, &one).is_some());
    // 1.5 * 2^(64 * 2^20) has the exponent 2^26 + 1: beyond it, as a row
    // coefficient or as a seed.
    assert!(fixed_recurrence(p, &rows(scaled(64)), 1, 1, 2, &one).is_none());
    assert!(fixed_recurrence(p, &rows(p.i(1)), 1, 1, 2, &[scaled(64)]).is_none());
    // An order beyond 2^16 declines before any work.
    assert!(fixed_recurrence(p, &rows(p.i(1)), 1, 1, (1 << 16) + 1, &one).is_none());
    assert!(fixed_recurrence(p, &rows(p.i(1)), 1, 1, 2, &one).is_some());
}
