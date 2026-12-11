//! The fixed-width digest sums against exact sums (every register within
//! the module's bound), their declines (nothing added), and streamed point
//! values against sums 256 bits wider over the same coefficients.
use super::*;
use crate::numeric::fixed::{MAX_OPERAND_EXPONENT, Real};
use rug::Float as Mpfr;

/// Precision of the exact reference sums: products of two 1024-bit values
/// with exponents within `±SPREAD` sum exactly.
const EXACT: u32 = 1 << 13;
const SPREAD: i64 = 200;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// A random value with `bits` significand bits at `L` limbs and an exponent
/// within `±spread`; one in eight is zero.
fn random<const L: usize>(rng: &mut Rng, bits: u32, spread: i64) -> Real<L> {
    if rng.below(8) == 0 {
        return Real::ZERO;
    }
    let mut m = [0u64; L];
    for w in &mut m {
        *w = rng.next();
    }
    m[L - 1] |= 1 << 63;
    for b in 0..64 * L - bits as usize {
        m[b / 64] &= !(1u64 << (b % 64));
    }
    Real {
        m,
        e: rng.below(2 * spread as u64 + 1) as i64 - spread,
        neg: if rng.next() & 1 == 1 { !0 } else { 0 },
    }
}

/// A nonzero [`random`] value.
fn nonzero<const L: usize>(rng: &mut Rng, bits: u32, spread: i64) -> Real<L> {
    loop {
        let x = random::<L>(rng, bits, spread);
        if !x.is_zero() {
            return x;
        }
    }
}

fn exact<const L: usize>(x: &Real<L>, bits: u32) -> Mpfr {
    Mpfr::with_val(EXACT, x.to_mpfr(bits))
}

fn float<const L: usize>(x: &Real<L>, bits: u32) -> Float {
    Float::from_raw(x.to_mpfr(bits))
}

fn packed<const L: usize>(rows: &[Vec<Real<L>>]) -> Vec<u64> {
    let mut out = Vec::new();
    for row in rows {
        for value in row {
            out.extend_from_slice(&value.m);
            out.push(value.e as u64);
            out.push(value.neg);
        }
    }
    out
}

fn high(x: &Float) -> Mpfr {
    Mpfr::with_val(EXACT, x.as_raw())
}

/// `(1 + (1 + u)(M + 1) T 2^-62) u`, rounded up.
fn factor(q: u32, m: usize, terms: usize) -> Mpfr {
    let u = Mpfr::with_val(EXACT, Mpfr::i_exp(1, -(q as i32)));
    let register = Mpfr::with_val(EXACT, (m as u64 + 1) * terms as u64) * Mpfr::with_val(EXACT, Mpfr::i_exp(1, -62));
    (Mpfr::with_val(EXACT, 1) + (Mpfr::with_val(EXACT, 1) + &u) * register) * u
}

/// Point sums of `terms` random rows at basis precision `p` (`L` limbs) and
/// request precision `q` (`M` limbs): within the bound of the exact sums,
/// low and high apart.
fn point_sums<const L: usize, const M: usize>(rng: &mut Rng, p: u32, q: u32) {
    let n = 5;
    let logs = 2;
    let mut lane = point_lane(q, n, L).expect("the fixed form applies");
    let mut sums = vec![[Mpfr::new(EXACT), Mpfr::new(EXACT)]; 2 * n];
    let mut scale = vec![Mpfr::new(EXACT); 2 * n];
    let mut counts = [0usize; 2];
    for step in 0..40 {
        let high = step % 3 == 2;
        let rows = (0..logs)
            .map(|_| (0..n).map(|_| random::<L>(rng, p, SPREAD)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let words = packed(&rows);
        let real = RealRows::new(L, p, n, logs, &words);
        for l in 0..logs {
            let (re, im) = (random::<M>(rng, q, SPREAD), random::<M>(rng, q, SPREAD));
            let t = C::new(float(&re, q), float(&im, q));
            assert!(lane.add(high, &t, &real, l));
            counts[usize::from(high)] += 1;
            for (i, v) in rows[l].iter().enumerate() {
                let slot = usize::from(high) * n + i;
                let v = exact(v, p);
                sums[slot][0] += exact(&re, q) * &v;
                sums[slot][1] += exact(&im, q) * &v;
                scale[slot] += (exact(&re, q).abs() + exact(&im, q).abs()) * v.abs();
            }
        }
    }
    for h in [false, true] {
        for i in 0..n {
            let slot = usize::from(h) * n + i;
            let value = lane.get(h, i).expect("in range");
            let error = (high(&value.re) - &sums[slot][0]).abs() + (high(&value.im) - &sums[slot][1]).abs();
            let bound = factor(q, M, counts[usize::from(h)]) * &scale[slot];
            assert!(error <= bound, "p {p}, q {q}, sum {slot}: {error} above {bound}");
            assert_eq!(value.re.prec(), q);
        }
    }
}

/// Defect sums: the solution and majorant sums within the bound of the
/// exact ones, `theta` and its majorant within the bound plus the
/// propagated error of each rounded `b`.
fn defect_sums<const L: usize, const M: usize>(rng: &mut Rng, p: u32, q: u32) {
    let n = 4;
    let mut lane = defect_lane(q, n, L).expect("the fixed form applies");
    let zero = || Mpfr::new(EXACT);
    let (mut y, mut theta) = (vec![[zero(), zero()]; n], vec![[zero(), zero()]; n]);
    let (mut y_scale, mut theta_scale, mut theta_extra) = (vec![zero(); n], vec![zero(); n], vec![zero(); n]);
    let (mut y_major, mut theta_major, mut theta_major_extra) = (vec![zero(); n], vec![zero(); n], vec![zero(); n]);
    let mut count = 0;
    for _ in 0..30 {
        let logs = 1 + rng.below(3) as usize;
        let rows = (0..logs)
            .map(|_| (0..n).map(|_| random::<L>(rng, p, SPREAD)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let words = packed(&rows);
        let real = RealRows::new(L, p, n, logs, &words);
        let shift = random::<M>(rng, q, 8);
        for l in 0..logs {
            let (re, im) = (random::<M>(rng, q, SPREAD), random::<M>(rng, q, SPREAD));
            let size = Real::<M> { neg: 0, ..random::<M>(rng, q, SPREAD) };
            let f = C::new(float(&re, q), float(&im, q));
            let shift_c = C::new(float(&shift, q), Precision { bits: q }.real(0));
            assert!(lane.add(&f, &float(&size, q), &shift_c, &real, l));
            count += 1;
            let (f_re, f_im, s) = (exact(&re, q), exact(&im, q), exact(&size, q));
            let f_norm = f_re.clone().abs() + f_im.clone().abs();
            for i in 0..n {
                let a = exact(&rows[l][i], p);
                let next = rows.get(l + 1).map_or_else(zero, |row| exact(&row[i], p));
                let (bx, by) = (exact(&shift, q) * &a, Mpfr::with_val(EXACT, l + 1) * &next);
                let b = Mpfr::with_val(EXACT, &bx + &by);
                // |b̂ - b| <= u |b| + (1 + u)(M + 1) 2 2^-62 u Σ |products|.
                let b_bound = Mpfr::with_val(EXACT, Mpfr::i_exp(1, -(q as i32))) * b.clone().abs()
                    + (factor(q, M, 2) - Mpfr::with_val(EXACT, Mpfr::i_exp(1, -(q as i32))))
                        * (bx.abs() + by.abs());
                y[i][0] += f_re.clone() * &a;
                y[i][1] += f_im.clone() * &a;
                y_scale[i] += f_norm.clone() * a.clone().abs();
                y_major[i] += s.clone() * a.clone().abs();
                theta[i][0] += f_re.clone() * &b;
                theta[i][1] += f_im.clone() * &b;
                theta_scale[i] += f_norm.clone() * (b.clone().abs() + &b_bound);
                theta_extra[i] += f_norm.clone() * &b_bound;
                theta_major[i] += s.clone() * b.clone().abs();
                theta_major_extra[i] += s.clone() * &b_bound;
            }
        }
    }
    let k = factor(q, M, count);
    for i in 0..n {
        let value = lane.y(i).expect("in range");
        let error = (high(&value.re) - &y[i][0]).abs() + (high(&value.im) - &y[i][1]).abs();
        assert!(error <= k.clone() * &y_scale[i], "y {i}: {error}");
        let value = lane.theta(i).expect("in range");
        let error = (high(&value.re) - &theta[i][0]).abs() + (high(&value.im) - &theta[i][1]).abs();
        assert!(error <= k.clone() * &theta_scale[i] + &theta_extra[i], "theta {i}: {error}");
        let (a, b) = lane.majorants(i).expect("in range");
        let error = (high(&a) - &y_major[i]).abs();
        assert!(error <= k.clone() * &y_major[i], "y majorant {i}: {error}");
        let error = (high(&b) - &theta_major[i]).abs();
        let bound = k.clone() * (theta_major[i].clone() + &theta_major_extra[i]) + &theta_major_extra[i];
        assert!(error <= bound, "theta majorant {i}: {error}");
    }
}

#[test]
fn fixed_digest_sums_are_within_their_bound_of_the_exact_sums() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    for _ in 0..4 {
        point_sums::<2, 2>(&mut rng, 65, 128);
        point_sums::<2, 2>(&mut rng, 128, 128);
        point_sums::<2, 3>(&mut rng, 128, 192);
        point_sums::<5, 6>(&mut rng, 300, 364);
        point_sums::<7, 8>(&mut rng, 415, 479);
        point_sums::<4, 16>(&mut rng, 250, 1024);
        point_sums::<16, 16>(&mut rng, 1000, 1024);
        defect_sums::<2, 2>(&mut rng, 128, 128);
        defect_sums::<5, 6>(&mut rng, 300, 364);
        defect_sums::<7, 7>(&mut rng, 415, 415);
        defect_sums::<16, 16>(&mut rng, 1024, 1024);
    }
}

#[test]
fn exact_cancellations_and_structural_zeros_are_exact_zeros() {
    const L: usize = 4;
    let (p, q, n) = (250, 250, 3);
    let mut rng = Rng(7);
    let v = nonzero::<L>(&mut rng, p, 40);
    let minus = Real { neg: !v.neg, ..v };
    // Component 0 cancels exactly, component 1 is never reached, component
    // 2 keeps one term.
    let rows = vec![vec![v, Real::ZERO, v], vec![minus, Real::ZERO, Real::ZERO]];
    let words = packed(&rows);
    let real = RealRows::new(L, p, n, 2, &words);
    let t = C::new(float(&nonzero::<L>(&mut rng, q, 40), q), Precision { bits: q }.real(0));
    let mut lane = point_lane(q, n, L).expect("applies");
    assert!(lane.add(false, &t, &real, 0) && lane.add(false, &t, &real, 1));
    for i in [0, 1] {
        let value = lane.get(false, i).unwrap();
        assert!(value.re.is_zero() && value.im.is_zero(), "component {i}");
    }
    assert!(!lane.get(false, 2).unwrap().re.is_zero());
    let untouched = lane.get(true, 0).unwrap();
    assert!(untouched.re.is_zero() && untouched.im.is_zero());
}

#[test]
fn terms_the_fixed_form_cannot_hold_are_declined_with_nothing_added() {
    const L: usize = 3;
    let (p, q, n) = (180, 180, 2);
    let mut rng = Rng(11);
    let one = Real::<L> { e: 1, ..nonzero::<L>(&mut rng, p, 0) };
    let rows = vec![vec![one, one]];
    let words = packed(&rows);
    let real = RealRows::new(L, p, n, 1, &words);
    let qp = Precision { bits: q };
    let value = |e: i64| float(&Real::<L> { e, ..one }, q);
    // A term power beyond the operand range.
    let mut lane = point_lane(q, n, L).unwrap();
    assert!(!lane.add(false, &C::new(value(MAX_OPERAND_EXPONENT + 1), qp.real(0)), &real, 0));
    assert!(lane.get(false, 0).unwrap().re.is_zero());
    // A complex shift, an infinite majorant scale, a factor beyond the
    // range, and a `b` that would leave it.
    let mut lane = defect_lane(q, n, L).unwrap();
    let f = C::new(value(3), value(-2));
    let shift = C::new(value(2), qp.real(0));
    let size = value(0);
    assert!(!lane.add(&f, &size, &C::new(value(2), value(1)), &real, 0));
    let infinite = Float::from_raw(Mpfr::with_val(q, rug::float::Special::Infinity));
    assert!(!lane.add(&f, &infinite, &shift, &real, 0));
    assert!(!lane.add(&C::new(value(-MAX_OPERAND_EXPONENT - 1), qp.real(0)), &size, &shift, &real, 0));
    let edge = Real::<L> { e: MAX_OPERAND_EXPONENT, ..one };
    let words_edge = packed(&[vec![edge, edge]]);
    let edge_rows = RealRows::new(L, p, n, 1, &words_edge);
    assert!(!lane.add(&f, &size, &C::new(value(MAX_OPERAND_EXPONENT), qp.real(0)), &edge_rows, 0));
    for i in 0..n {
        assert!(lane.y(i).unwrap().re.is_zero() && lane.theta(i).unwrap().re.is_zero());
        let (a, b) = lane.majorants(i).unwrap();
        assert!(a.is_zero() && b.is_zero());
    }
    // And a term that fits is added.
    assert!(lane.add(&f, &size, &shift, &real, 0));
    assert!(!lane.y(0).unwrap().re.is_zero());
    // Widths: a request narrower than the basis or outside 2 to 16 limbs.
    assert!(point_lane(128, n, 3).is_none() && defect_lane(128, n, 3).is_none());
    assert!(point_lane(64, n, 1).is_none() && point_lane(1025, n, 16).is_none());
    assert!(point_lane(1024, n, 16).is_some() && defect_lane(65, n, 2).is_some());
}

/// `e` with `|x| < 2^e`, or `None` for zero.
fn exponent(x: &Float) -> Option<i64> {
    x.as_raw().get_exp().map(i64::from)
}

/// Asserts that `values[i][j]`, component `i` of column `j` summed at
/// precision `q` over orders `orders` of `basis` at `z`, is within `2^(e -
/// q + 4 + 2 bitlen(T))` of the sum at `q + 256` bits over the same
/// coefficients, where `e` is the exponent of its largest term `|z^(lambda_j
/// + k) log(z)^l c|` and `T` its number of terms; a sum of zero terms must
/// be an exact zero. The MPFR digest meets the same bound: its term powers
/// carry about `k` roundings and its sums `T`.
pub(crate) fn assert_point_sums(
    label: &str,
    q: Precision,
    values: &[Vec<C>],
    basis: &FrobeniusBasis,
    z: &C,
    parameters: &ahash::HashMap<Atom, C>,
    orders: std::ops::Range<usize>,
) {
    let high = Precision { bits: q.bits + 256 };
    let lift = |v: &C| C::new(high.real(0) + &v.re, high.real(0) + &v.im);
    let wide = parameters
        .iter()
        .map(|(k, v)| (k.clone(), lift(v)))
        .collect::<ahash::HashMap<_, _>>();
    let z = lift(z);
    let log = high.log(&z);
    let n = values.len();
    for (j, column) in basis.columns.iter().enumerate() {
        let lambda = high.eval(&column.exponent, &wide).expect("the exponent evaluates");
        let mut sums = vec![high.zero(); n];
        let mut largest: Vec<Option<i64>> = vec![None; n];
        let mut terms = 0usize;
        for k in orders.clone() {
            let Some(rows) = column.coefficients.get(k) else {
                break;
            };
            let power = high.exp(&high.mul(&high.add(&lambda, &high.i(k as i64)), &log));
            let mut logpower = high.i(1);
            for row in rows {
                let t = high.mul(&power, &logpower);
                for (i, c) in row.iter().enumerate() {
                    let term = high.mul(&t, &lift(c));
                    sums[i] = high.add(&sums[i], &term);
                    if let Some(e) = exponent(&high.norm(&term)) {
                        largest[i] = Some(largest[i].map_or(e, |m| m.max(e)));
                    }
                }
                logpower = high.mul(&logpower, &log);
                terms += 1;
            }
        }
        let slack = 4 + 2 * i64::from(usize::BITS - terms.max(1).leading_zeros());
        for i in 0..n {
            let value = &values[i][j];
            match largest[i] {
                None => assert!(
                    value.re.is_zero() && value.im.is_zero(),
                    "{label}: column {j} component {i} has no term"
                ),
                Some(e) => {
                    let error = high.norm(&high.sub(&lift(value), &sums[i]));
                    if let Some(error) = exponent(&error) {
                        let bound = e - i64::from(q.bits) + slack;
                        assert!(
                            error <= bound,
                            "{label}: column {j} component {i}: error 2^{error} above 2^{bound}"
                        );
                    }
                }
            }
        }
    }
}

/// One digest of a fixture's stream: point values below and from a cut and
/// a source-defect report, as bits.
fn digest_bits(
    prepared: &PreparedFrobenius,
    system: &DifferentialSystem,
    p: Precision,
    values: &ahash::HashMap<Atom, C>,
) -> Result<Option<Vec<String>>> {
    let context = RunContext::default();
    let order = 20;
    let Some(stream) = prepared.stream(p, values, order, &context)? else {
        return Ok(None);
    };
    let z = C::new(p.real(1) / 7, p.real(1) / 11);
    let compiled = system.compile(p, values)?;
    let top = crate::frobenius::defect::DefectRows::top_orders_at_origin(&compiled.polynomial_rows);
    let w = Precision { bits: p.bits + 64 };
    let mut digest = Digest::new(
        stream.exponents(),
        2,
        vec![
            PointRequest {
                precision: p,
                parameters: values.clone(),
                z: z.clone(),
                cut: Some(order / 2),
            },
            PointRequest {
                precision: w,
                parameters: values.clone(),
                z: z.clone(),
                cut: None,
            },
        ],
        vec![DefectRequest {
            precision: p,
            parameters: values.clone(),
            z: z.clone(),
            top,
        }],
    );
    stream.run(&mut digest)?;
    let rows = crate::frobenius::defect::DefectRows::at_origin(p, &compiled.polynomial_rows);
    let constants = vec![p.i(1); digest.exponents.len()];
    let report = digest.defect(0, &rows, &constants, &p.tolerance(20))?;
    let (low, high) = digest.split(0)?;
    let mut out = Vec::new();
    for value in low.iter().chain(&high).chain(&digest.matrix(1)?).flatten() {
        out.push(format!("{:?} {:?}", value.re.as_raw().to_string_radix(16, None), value.im.as_raw().to_string_radix(16, None)));
    }
    for row in &report.rows {
        for x in [&row.residual, &row.omitted, &row.budget, &row.noise] {
            out.push(x.as_raw().to_string_radix(16, None));
        }
    }
    Ok(Some(out))
}

#[test]
fn every_thread_sums_the_same_bits() -> Result<()> {
    let context = RunContext::default();
    let p = Precision::decimal(45)?;
    let mut compared = 0;
    for (system, parameter) in super::super::tests::systems() {
        let prepared = system.prepare_frobenius(&context)?;
        for values in super::super::tests::samples(parameter, p) {
            let Ok(Some(expected)) = digest_bits(&prepared, &system, p, &values) else {
                continue;
            };
            std::thread::scope(|scope| {
                let handles = (0..4)
                    .map(|_| scope.spawn(|| digest_bits(&prepared, &system, p, &values)))
                    .collect::<Vec<_>>();
                for handle in handles {
                    let bits = handle.join().expect("no panic").expect("digests").expect("streams");
                    assert_eq!(bits, expected);
                }
            });
            compared += 1;
        }
    }
    assert!(compared > 5);
    Ok(())
}
