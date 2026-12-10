//! The fixed-width Taylor recurrence against the per-coefficient bound that
//! the recurrence certificate assumes of its generator: every stored
//! derivative coefficient lies within `u Σ|a|₁|b|₁` (up to the module's
//! `(L + 1) T 2^-62` term) of the exact sum of products of the stored values,
//! and every stored Taylor coefficient is that derivative divided by `k + 1`,
//! correctly rounded.
use super::*;
use rug::Float as Mpfr;

/// A deterministic generator of small rationals and test values.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }

    fn small(&mut self, range: i64) -> i64 {
        (self.next() % (2 * range as u64 + 1)) as i64 - range
    }
}

/// An `n`-dimensional system with complex, rational entries whose poles lie
/// at `1`, `-2`, `±i√5` and `3 ± i`, about half of the entries nonzero.
fn dense_system(p: Precision, n: usize, seed: u64) -> CompiledSystem {
    let x = Atom::var(symbol!("fixed_recurrence_x"));
    let i = Atom::var(crate::family::imaginary_parameter());
    let denominators = [
        &x - Atom::num(1),
        &x + Atom::num(2),
        &x * &x + Atom::num(5),
        (&x - Atom::num(3)).pow(2) + Atom::num(1),
        Atom::num(1),
    ];
    let mut rng = Lcg(seed);
    let matrix = (0..n)
        .map(|_| {
            (0..n)
                .map(|_| {
                    if rng.next() % 2 == 0 {
                        return Atom::new();
                    }
                    let mut numerator = Atom::num(rng.small(9));
                    for power in 1..=(rng.next() % 4) as i64 {
                        let c = Atom::num(rng.small(7)) + &i * Atom::num(rng.small(3));
                        numerator = numerator + c * x.clone().pow(Atom::num(power));
                    }
                    let d = &denominators[(rng.next() % 5) as usize];
                    numerator / d.clone().pow(Atom::num(1 + (rng.next() % 2) as i64))
                })
                .collect()
        })
        .collect();
    DifferentialSystem {
        variable: symbol!("fixed_recurrence_x"),
        matrix,
    }
    .compile(p, &Default::default())
    .unwrap()
}

/// Two components coupled across three channels (`A_0`, `A_1`, `A_2`).
fn channel_system(p: Precision) -> CompiledSystem {
    let x = symbol!("fixed_channel_x");
    let matrices = [
        vec![
            vec![parse!("1/(fixed_channel_x-1)"), Atom::one()],
            vec![Atom::new(), parse!("fixed_channel_x")],
        ],
        vec![
            vec![Atom::new(), parse!("1/(fixed_channel_x+2)^2")],
            vec![parse!("fixed_channel_x^3"), Atom::new()],
        ],
        vec![
            vec![
                parse!("(fixed_channel_x+1)/(fixed_channel_x-1)"),
                Atom::new(),
            ],
            vec![Atom::one(), Atom::num(2)],
        ],
    ];
    let rows = (0..2)
        .map(|i| matrices.iter().flat_map(|m| m[i].clone()).collect())
        .collect::<Vec<Vec<Atom>>>();
    compile_rows(x, &rows, p, &Default::default()).unwrap()
}

/// Values of widely spread magnitudes, with exact and signed zeros, one value
/// wider than the working precision (where its last limb has room), and a
/// purely imaginary one.
fn spread_values(p: Precision, size: usize, rng: &mut Lcg) -> Vec<C> {
    (0..size)
        .map(|index| {
            let part = |rng: &mut Lcg| {
                let mantissa = Mpfr::with_val(p.bits, rng.small(1 << 30)) / (rng.next() | 1);
                let scale = Mpfr::with_val(p.bits, Mpfr::i_exp(1, rng.small(200) as i32));
                Float::from_raw(mantissa * scale)
            };
            let zero = || Float::from_raw(Mpfr::new(p.bits));
            match index % 7 {
                0 => p.zero(),
                1 => C::new(Float::from_raw(-Mpfr::new(p.bits)), zero()),
                2 => {
                    // Wider than the working precision, within its limbs.
                    let limbs = p.bits.div_ceil(64);
                    let wide = Precision {
                        bits: (p.bits + 37).min(64 * limbs),
                    };
                    wide.rational(&Rational::from((rng.small(1000), 3)))
                }
                3 => C::new(zero(), part(rng)),
                _ => C::new(part(rng), part(rng)),
            }
        })
        .collect()
}

/// Check every stored coefficient of the fixed-width recurrence against the
/// exact sums of products of the stored values, and return how many were
/// checked together with the largest observed error in units of `u Σ`.
fn check_operation_bound(
    system: &CompiledSystem,
    center: &C,
    values: &[C],
    order: usize,
    channels: usize,
) -> (usize, f64) {
    let p = system.p;
    let n = system.dimension();
    let rows = system.normalized_rows(center, order).unwrap();
    let Some((y, q)) = fixed_recurrence(p, &rows, n, channels, order, values) else {
        let describe = |z: &C| {
            format!(
                "{}/{} {:?}/{:?}",
                z.re.as_raw().prec(),
                z.im.as_raw().prec(),
                z.re.as_raw().get_exp(),
                z.im.as_raw().get_exp()
            )
        };
        let rows = rows
            .iter()
            .flat_map(|row| {
                let row = &row.polynomials;
                row.denominator
                    .iter()
                    .chain(row.entries.iter().flat_map(|(_, c)| c))
            })
            .map(describe)
            .collect::<Vec<_>>();
        panic!(
            "bits {} declined; values {:?}; rows {:?}",
            p.bits,
            values.iter().map(describe).collect::<Vec<_>>(),
            &rows[..rows.len().min(40)]
        );
    };
    // Products of stored values are exact at twice the widest operand, and
    // the sums below lose at most `T 2^-wide` of their magnitude.
    let wide = 4 * (p.bits + 64) + 64;
    let exact = |value: &Float| Mpfr::with_val(wide, value.as_raw());
    let one_norm = |z: &C| exact(&z.re).abs() + exact(&z.im).abs();
    let (mut checked, mut worst) = (0, 0.0f64);
    for k in 0..order {
        for e in 0..channels {
            for (i, row) in rows.iter().enumerate() {
                let row = &row.polynomials;
                let out = e * n + i;
                let mut re = Mpfr::with_val(wide, 0);
                let mut im = Mpfr::with_val(wide, 0);
                let mut mass = Mpfr::with_val(wide, 0);
                let mut terms = 0u32;
                let mut add = |a: &C, b: &C, subtract: bool| {
                    let (ar, ai, br, bi) = (exact(&a.re), exact(&a.im), exact(&b.re), exact(&b.im));
                    let real = Mpfr::with_val(wide, &ar * &br) - Mpfr::with_val(wide, &ai * &bi);
                    let imaginary =
                        Mpfr::with_val(wide, &ar * &bi) + Mpfr::with_val(wide, &ai * &br);
                    if subtract {
                        re -= real;
                        im -= imaginary;
                    } else {
                        re += real;
                        im += imaginary;
                    }
                    mass += one_norm(a) * one_norm(b);
                    terms += 4;
                };
                for (column, polynomial) in &row.entries {
                    let shift = column / n;
                    if shift > e {
                        continue;
                    }
                    let source = (e - shift) * n + column % n;
                    for (l, a) in polynomial.iter().enumerate().take(k + 1) {
                        add(a, &y[k - l][source], false);
                    }
                }
                for (l, d) in row.denominator.iter().enumerate().skip(1).take(k) {
                    add(d, &q[k - l][out], true);
                }
                let stored = &q[k][out];
                assert!(stored.re.as_raw().prec() == p.bits && stored.im.as_raw().prec() == p.bits);
                let error = (exact(&stored.re) - re).abs() + (exact(&stored.im) - im).abs();
                // u Σ|a|₁|b|₁ (1 + (L + 1) T 2^-62), and the reference's own
                // rounding below T 2^-wide Σ.
                let limbs = p.bits.div_ceil(64);
                let slack = f64::from((limbs + 1) * terms) * 2f64.powi(-62)
                    + f64::from(terms) * 2f64.powi(p.bits as i32 - wide as i32 + 2);
                let bound = Mpfr::with_val(wide, &mass >> p.bits) * (1.0 + slack);
                assert!(
                    error <= bound,
                    "bits {} k {k} output {out}: error {error:.3e} above {bound:.3e}",
                    p.bits
                );
                if mass != 0 {
                    worst = worst.max((error / Mpfr::with_val(wide, &mass >> p.bits)).to_f64());
                }
                // The Taylor coefficient is the stored derivative divided by
                // `k + 1` with MPFR's rounding, bit for bit.
                let expected = p.scale(stored, 1, (k + 1) as i64);
                let actual = &y[k + 1][out];
                for (a, b) in [(&actual.re, &expected.re), (&actual.im, &expected.im)] {
                    let (a, b) = (a.as_raw(), b.as_raw());
                    assert!(a.prec() == b.prec() && a == b);
                    assert_eq!(a.is_sign_negative(), b.is_sign_negative());
                }
                checked += 1;
            }
        }
    }
    assert_eq!(y[0], values);
    (checked, worst)
}

#[test]
fn fixed_recurrence_meets_the_certificate_operation_bound_at_every_width() {
    let mut rng = Lcg(0x5eed);
    let mut total = 0;
    for bits in [
        65, 100, 128, 160, 201, 249, 256, 300, 320, 380, 414, 489, 545, 640, 933, 1024,
    ] {
        let p = Precision { bits };
        let limbs = bits.div_ceil(64);
        let system = dense_system(p, 6, u64::from(bits));
        let values = spread_values(p, 6, &mut rng);
        let order = if limbs > 9 { 24 } else { 48 };
        let mut worst = 0.0f64;
        for center in [
            p.zero(),
            p.rational(&Rational::from((1, 3))),
            p.parse("0.875", "0").unwrap(),
            p.parse("-0.5", "0.75").unwrap(),
        ] {
            let (checked, w) = check_operation_bound(&system, &center, &values, order, 1);
            total += checked;
            worst = worst.max(w);
        }
        // The channel system couples the outputs of earlier channels.
        let channels = channel_system(p);
        let values = spread_values(p, 6, &mut rng);
        for center in [p.zero(), p.parse("0.375", "0.25").unwrap()] {
            let (checked, w) = check_operation_bound(&channels, &center, &values, order, 3);
            total += checked;
            worst = worst.max(w);
        }
        // Rounding is at most `u Σ` per component of the one-norm; a bound
        // that held only loosely would show here.
        assert!(worst <= 2.0, "bits {bits}: worst {worst}");
    }
    assert!(total > 20_000, "{total}");
}

#[test]
fn taylor_recurrence_uses_the_fixed_path_and_falls_back_to_mpfr() {
    let mut rng = Lcg(7);
    for bits in [53, 64, 201, 489] {
        let p = Precision { bits };
        let system = dense_system(p, 5, 3);
        let values = spread_values(p, 5, &mut rng);
        let center = p.rational(&Rational::from((1, 5)));
        let rows = system.normalized_rows(&center, 30).unwrap();
        let fixed = fixed_recurrence(p, &rows, 5, 1, 30, &values);
        let generated = system.taylor_recurrence(&center, &values, 30, 1).unwrap();
        let mpfr = system
            .taylor_recurrence_with(&center, &values, 30, 1, false)
            .unwrap();
        match fixed {
            // One limb is below the supported widths.
            None => {
                assert!(bits <= 64);
                assert_eq!(generated.coefficients, mpfr.coefficients);
            }
            Some((coefficients, derivative)) => {
                assert!(bits > 64);
                assert_eq!(generated.coefficients, coefficients);
                assert_eq!(generated.derivative, derivative);
                // The two generators differ in rounding only.
                for (a, b) in coefficients
                    .iter()
                    .flatten()
                    .zip(mpfr.coefficients.iter().flatten())
                {
                    assert!(p.close(a, b, bits / 5), "{a} versus {b}");
                }
            }
        }
    }
    // A seed wider than the working limbs, a nonfinite seed, and results
    // outside MPFR's exponent range all take the MPFR kernel.
    let p = Precision { bits: 128 };
    let system = dense_system(p, 4, 11);
    let center = p.zero();
    let rows = system.normalized_rows(&center, 12).unwrap();
    let mut values = spread_values(p, 4, &mut rng);
    values[3] = Precision { bits: 200 }.rational(&Rational::from((1, 3)));
    assert!(fixed_recurrence(p, &rows, 4, 1, 12, &values).is_none());
    values[3] = C::new(
        Float::from_raw(Mpfr::with_val(128, f64::INFINITY)),
        Float::from_raw(Mpfr::new(128)),
    );
    assert!(fixed_recurrence(p, &rows, 4, 1, 12, &values).is_none());
    for exponent in [rug::float::exp_max() - 1, rug::float::exp_min() + 1] {
        let huge = Float::from_raw(Mpfr::with_val(128, Mpfr::i_exp(3, exponent - 2)));
        let values = vec![C::new(huge.clone(), huge); 4];
        let reference = system
            .taylor_recurrence_with(&center, &values, 12, 1, false)
            .unwrap();
        let leaves_range = reference.coefficients.iter().flatten().any(|z| {
            !p.finite(z)
                || (z.re.is_zero() != values[0].re.is_zero())
                || z.re
                    .as_raw()
                    .get_exp()
                    .is_some_and(|e| e <= rug::float::exp_min() + 1)
        });
        assert!(
            leaves_range,
            "the test values must leave the exponent range"
        );
        assert!(fixed_recurrence(p, &rows, 4, 1, 12, &values).is_none());
        let generated = system.taylor_recurrence(&center, &values, 12, 1).unwrap();
        assert_eq!(
            format!("{:?}", generated.coefficients),
            format!("{:?}", reference.coefficients)
        );
    }
}
