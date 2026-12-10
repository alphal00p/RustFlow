use super::*;
use crate::numeric::block_solve_tests::assert_identical;
use rug::Float as R;

/// `3 · 2^e`, whose MPFR exponent is `e + 2`.
fn power_of_two(p: Precision, e: i64) -> C {
    let mut x = R::with_val(p.bits, 3);
    x <<= i32::try_from(e).unwrap();
    C::new(Float::from_raw(x), p.zero().im)
}

fn infinite(p: Precision) -> C {
    C::new(
        Float::from_raw(R::with_val(p.bits, rug::float::Special::Infinity)),
        p.zero().im,
    )
}

/// A pseudo-random coefficient: zeros of either sign, and otherwise a small
/// rational scaled by `2^e` with `|e| <= spread`, so that the products of a
/// sum are aligned differently in the accumulator and some fall below it.
fn entry(p: Precision, seed: &mut u64, spread: i64) -> C {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    let r = (*seed >> 33) as i64;
    match r % 7 {
        0 => p.zero(),
        1 => p.neg(&p.zero()),
        _ => {
            let value = p.scale(
                &p.complex(r % 97 - 48, (r / 97) % 89 - 44),
                1,
                2 * (r % 13) + 3,
            );
            let e = (r / 8633) % (2 * spread + 1) - spread;
            p.mul(&value, &p.powi(&p.i(2), e))
        }
    }
}

/// Rows with every third column absent, a four-term denominator and six
/// numerator powers, and nine earlier orders with one to three logarithms.
fn system(
    p: Precision,
    seed: u64,
    n: usize,
    spread: i64,
) -> (Vec<RecurrenceRow<C>>, Vec<Vec<Vec<C>>>) {
    let mut seed = seed;
    let mut rows = Vec::new();
    for i in 0..n {
        let denominator = (0..4).map(|_| entry(p, &mut seed, spread)).collect();
        let mut entries = Vec::new();
        for column in (0..n).filter(|column| (column + i) % 3 != 0) {
            entries.push((
                column,
                (0..6).map(|_| entry(p, &mut seed, spread)).collect(),
            ));
        }
        rows.push(RecurrenceRow {
            denominator,
            entries,
        });
    }
    let coefficients = (0..9)
        .map(|k| {
            (0..1 + k % 3)
                .map(|_| (0..n).map(|_| entry(p, &mut seed, spread)).collect())
                .collect::<Vec<Vec<C>>>()
        })
        .collect();
    (rows, coefficients)
}

fn nonzero_part(x: &Float) -> bool {
    !crate::numeric::exactly_zero(x)
}

/// `|z|₁ = |re| + |im|` at `bits`.
fn one_norm(bits: u32, re: &R, im: &R) -> R {
    R::with_val(bits, re.abs_ref()) + R::with_val(bits, im.abs_ref())
}

/// The exact products of each right-hand side entry: `(a, b, subtract)`,
/// with the derivative terms formed in MPFR at `p` as the recurrence does.
fn products(
    p: Precision,
    rows: &[RecurrenceRow<C>],
    coefficients: &[Vec<Vec<C>>],
    k: usize,
    exponent: &C,
    logs: usize,
) -> Vec<Vec<Vec<(C, C, bool)>>> {
    let mut out = vec![vec![Vec::new(); rows.len()]; logs];
    for (i, row) in rows.iter().enumerate() {
        for (column, polynomial) in &row.entries {
            for (j, a) in polynomial.iter().enumerate().skip(1).take(k) {
                if !(nonzero_part(&a.re) || nonzero_part(&a.im)) {
                    continue;
                }
                for (l, order) in coefficients[k - j].iter().enumerate() {
                    out[l][i].push((a.clone(), order[*column].clone(), false));
                }
            }
        }
        for (j, b) in row.denominator.iter().enumerate().skip(1).take(k) {
            if !(nonzero_part(&b.re) || nonzero_part(&b.im)) {
                continue;
            }
            let order = &coefficients[k - j];
            let weight = p.add(exponent, &p.i((k - j) as i64));
            for (l, previous) in order.iter().enumerate() {
                let mut derivative = p.mul(&weight, &previous[i]);
                if let Some(next) = order.get(l + 1) {
                    derivative = p.add(&derivative, &p.scale(&next[i], (l + 1) as i64, 1));
                }
                out[l][i].push((b.clone(), derivative, true));
            }
        }
    }
    out
}

#[test]
fn fixed_sums_stay_within_one_rounding_of_the_exact_sum() {
    // Two to sixteen limbs, including the production widths.
    for bits in [100, 128, 233, 249, 300, 380, 415, 462, 700, 1000, 1024] {
        let p = Precision { bits };
        let limbs = (bits as usize).div_ceil(64);
        // Products of `bits`-bit operands are exact at `2 bits`; the
        // reference sum rounds each partial sum at `hi` bits.
        let hi = 2 * bits + 256;
        for (seed, spread) in [(u64::from(bits) + 3, 0), (u64::from(bits) + 5, 40)] {
            let n = 5;
            let (rows, coefficients) = system(p, seed, n, spread);
            let sparse = sparse_rows(p, &rows);
            let fixed = fixed_rhs::FixedRows::new(p, &sparse).expect("2 to 16 limbs convert");
            let exponent = p.scale(&p.complex(-3, 5), 1, 7);
            for k in 1..coefficients.len() {
                let logs = coefficients[..k].iter().map(Vec::len).max().unwrap();
                let actual = fixed
                    .rhs(p, &coefficients[..k], k, &exponent, n, logs)
                    .expect("finite sums in range");
                let terms = products(p, &rows, &coefficients[..k], k, &exponent, logs);
                for l in 0..logs {
                    for i in 0..n {
                        let mut re = R::with_val(hi, 0);
                        let mut im = R::with_val(hi, 0);
                        let mut scale = R::with_val(hi, 0);
                        for (a, b, subtract) in &terms[l][i] {
                            let (ar, ai) = (a.re.as_raw(), a.im.as_raw());
                            let (br, bi) = (b.re.as_raw(), b.im.as_raw());
                            // Exact: the operands have at most `bits` bits.
                            let pr = R::with_val(hi, ar * br) - R::with_val(hi, ai * bi);
                            let pi = R::with_val(hi, ar * bi) + R::with_val(hi, ai * br);
                            if *subtract {
                                re -= pr;
                                im -= pi;
                            } else {
                                re += pr;
                                im += pi;
                            }
                            scale += one_norm(hi, ar, ai) * one_norm(hi, br, bi);
                        }
                        let t = 4 * terms[l][i].len() as u32;
                        // (1 + (1 + u)(L + 1) T 2^-62) u Σ|a|₁|b|₁ with
                        // u = 2^-bits, plus the reference's rounding of its
                        // partial sums.
                        let one_plus_u = R::with_val(hi, 1) + (R::with_val(hi, 1) >> bits);
                        let factor = R::with_val(hi, 1)
                            + ((one_plus_u * R::with_val(hi, (limbs as u32 + 1) * t)) >> 62u32);
                        let fixed_bound = (factor * &scale) >> bits;
                        let reference_bound = (R::with_val(hi, 2 * t + 2) * &scale) >> (hi - 4);
                        let bound = fixed_bound + reference_bound;
                        let error = one_norm(
                            hi,
                            &(R::with_val(hi, actual[l][i].re.as_raw()) - &re),
                            &(R::with_val(hi, actual[l][i].im.as_raw()) - &im),
                        );
                        assert!(
                            error <= bound,
                            "bits {bits}, spread {spread}, k {k}, l {l}, row {i}: error {error} above {bound}"
                        );
                        if terms[l][i].is_empty() {
                            assert!(actual[l][i] == p.zero(), "an empty sum is zero");
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn strict_domains_and_unconvertible_operands_keep_the_registers() {
    let exponent_of = |p: Precision| p.scale(&p.complex(-3, 5), 1, 7);
    let registers = |p: Precision,
                     rows: &[RecurrenceRow<C>],
                     sparse: &[SparseRow],
                     coefficients: &[Vec<Vec<C>>],
                     k: usize,
                     logs: usize| {
        numerical_polynomial_rhs(
            p,
            rows.len(),
            sparse,
            coefficients,
            k,
            &exponent_of(p),
            5,
            logs,
        )
    };
    let selected = |p: Precision,
                    fixed_sums: bool,
                    rows: &[RecurrenceRow<C>],
                    sparse: &[SparseRow],
                    coefficients: &[Vec<Vec<C>>],
                    k: usize,
                    logs: usize| {
        let fixed = std::cell::OnceCell::new();
        let rhs = rhs_for_domain(
            p,
            fixed_sums,
            &fixed,
            rows.len(),
            sparse,
            coefficients,
            k,
            &exponent_of(p),
            5,
            logs,
        );
        (rhs, fixed.get().map(Option::is_some))
    };
    // A domain without fixed sums (a strict one, or a basis read by an
    // exact-zero test) at a fixed width: the registers, rows never
    // converted. One with them: the fixed-width sums.
    let p = Precision { bits: 249 };
    let (rows, coefficients) = system(p, 17, 5, 20);
    let sparse = sparse_rows(p, &rows);
    let fixed = fixed_rhs::FixedRows::new(p, &sparse).unwrap();
    for k in 1..coefficients.len() {
        let logs = coefficients[..k].iter().map(Vec::len).max().unwrap();
        let expected = registers(p, &rows, &sparse, &coefficients[..k], k, logs);
        let (strict, converted) = selected(p, false, &rows, &sparse, &coefficients[..k], k, logs);
        assert_eq!(converted, None);
        for (a, e) in strict.iter().zip(&expected) {
            assert_identical(a, e);
        }
        let (loose, converted) = selected(p, true, &rows, &sparse, &coefficients[..k], k, logs);
        assert_eq!(converted, Some(true));
        let direct = fixed
            .rhs(p, &coefficients[..k], k, &exponent_of(p), 5, logs)
            .unwrap();
        for (a, e) in loose.iter().zip(&direct) {
            assert_identical(a, e);
        }
    }
    // One limb and seventeen limbs have no kernel.
    for bits in [64, 1100] {
        let p = Precision { bits };
        let (rows, coefficients) = system(p, 19, 5, 20);
        let sparse = sparse_rows(p, &rows);
        assert!(fixed_rhs::FixedRows::new(p, &sparse).is_none());
        let (rhs, converted) = selected(p, true, &rows, &sparse, &coefficients[..4], 4, 3);
        assert_eq!(converted, Some(false));
        for (a, e) in rhs
            .iter()
            .zip(&registers(p, &rows, &sparse, &coefficients[..4], 4, 3))
        {
            assert_identical(a, e);
        }
    }
    // A stored coefficient wider than the working limbs, not finite, or with
    // an exponent beyond `MAX_OPERAND_EXPONENT` either way: that order takes
    // the registers. Row 0 reads order 3 at order 4 through its first
    // entry's power-one term.
    let p = Precision { bits: 249 };
    let limit = crate::numeric::fixed::MAX_OPERAND_EXPONENT;
    for case in 0..4 {
        let wide = case != 1;
        let (mut rows, mut coefficients) = system(p, 23, 5, 20);
        rows[0].entries[0].1[1] = p.complex(1, 1);
        let column = rows[0].entries[0].0;
        let sparse = sparse_rows(p, &rows);
        let fixed = fixed_rhs::FixedRows::new(p, &sparse).unwrap();
        let q = Precision { bits: 600 };
        coefficients[3][0][column] = match case {
            0 => q.scale(&q.complex(1, 1), 1, 3),
            1 => infinite(p),
            // `3 · 2^e` has MPFR exponent `e + 2`.
            2 => power_of_two(p, limit - 1),
            _ => power_of_two(p, -limit - 3),
        };
        let logs = coefficients[..4].iter().map(Vec::len).max().unwrap();
        assert!(
            fixed
                .rhs(p, &coefficients[..4], 4, &exponent_of(p), 5, logs)
                .is_none()
        );
        if wide {
            let (rhs, _) = selected(p, true, &rows, &sparse, &coefficients[..4], 4, logs);
            for (a, e) in rhs
                .iter()
                .zip(&registers(p, &rows, &sparse, &coefficients[..4], 4, logs))
            {
                assert_identical(a, e);
            }
        }
    }
    // A row coefficient that is not finite, or whose exponent is beyond the
    // limit, leaves the rows unconverted; one at the limit converts.
    for (value, converts) in [
        (infinite(p), false),
        (power_of_two(p, limit - 1), false),
        (power_of_two(p, limit - 2), true),
        (power_of_two(p, -limit - 2), true),
        (power_of_two(p, -limit - 3), false),
    ] {
        let (mut rows, _) = system(p, 29, 5, 20);
        rows[1].denominator[2] = value;
        let sparse = sparse_rows(p, &rows);
        assert_eq!(fixed_rhs::FixedRows::new(p, &sparse).is_some(), converts);
    }
}
