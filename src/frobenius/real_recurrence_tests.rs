//! The fixed-width real recurrence against the MPFR one and a reference
//! 256 bits wider: the same structure (columns, exponents, orders and
//! logarithm rows), every coefficient within the error the MPFR recurrence
//! itself shows of the reference scale, structural zeros kept exact, the
//! MPFR path for every domain without fixed-width sums and for complex
//! samples, a restart that hands the sink the MPFR basis bit for bit, and
//! the same bits on every thread.
use super::*;
use crate::frobenius::stream::{Digest, PointRequest};

fn systems() -> Vec<(DifferentialSystem, Option<Symbol>)> {
    let mut systems = crate::frobenius::reuse_tests::fixtures();
    systems.extend(super::super::stepped_tests::fixtures());
    systems
}

fn samples(parameter: Option<Symbol>, p: Precision) -> Vec<ahash::HashMap<Atom, C>> {
    super::super::stepped_tests::samples(parameter, p)
}

fn runs() -> usize {
    hooks::RUNS.with(std::cell::Cell::get)
}

fn same(a: &C, b: &C) -> bool {
    a.re == b.re && a.im == b.im && a.re.prec() == b.re.prec() && a.im.prec() == b.im.prec()
}

fn same_basis(a: &FrobeniusBasis, b: &FrobeniusBasis) -> bool {
    a.columns.len() == b.columns.len()
        && a.columns.iter().zip(&b.columns).all(|(x, y)| {
            x.exponent == y.exponent
                && x.coefficients.len() == y.coefficients.len()
                && x.coefficients.iter().zip(&y.coefficients).all(|(r, s)| {
                    r.len() == s.len()
                        && r.iter().zip(s).all(|(u, v)| {
                            u.len() == v.len() && u.iter().zip(v).all(|(a, b)| same(a, b))
                        })
                })
        })
}

/// `e` with `|x| < 2^e`, or `None` for zero.
fn exponent(x: &Float) -> Option<i64> {
    x.as_raw().get_exp().map(i64::from)
}

/// Every coefficient of `fast` (and, as a check of the bound, of `mpfr`)
/// within `2^(13 - p) (k + 1) S_k` of `reference`, where `S_k` is the
/// largest reference magnitude of the column through order `k`; exact
/// zeros of both `mpfr` and `reference` exact in `fast`.
fn assert_accurate(
    label: &str,
    p: Precision,
    high: Precision,
    fast: &FrobeniusBasis,
    mpfr: &FrobeniusBasis,
    reference: &FrobeniusBasis,
) {
    let lift = |v: &C| C::new(high.real(0) + &v.re, high.real(0) + &v.im);
    assert_eq!(fast.columns.len(), reference.columns.len(), "{label}");
    for (c, ((f, m), r)) in fast
        .columns
        .iter()
        .zip(&mpfr.columns)
        .zip(&reference.columns)
        .enumerate()
    {
        assert_eq!(f.exponent, m.exponent, "{label}: column {c} exponent");
        assert_eq!(f.coefficients.len(), m.coefficients.len(), "{label}: column {c} orders");
        let mut scale: Option<i64> = None;
        for (k, ((fk, mk), rk)) in f
            .coefficients
            .iter()
            .zip(&m.coefficients)
            .zip(&r.coefficients)
            .enumerate()
        {
            assert_eq!(fk.len(), mk.len(), "{label}: column {c} order {k} logarithms");
            for row in rk {
                for value in row {
                    if let Some(e) = exponent(&high.norm(value)) {
                        scale = Some(scale.map_or(e, |s| s.max(e)));
                    }
                }
            }
            let Some(scale) = scale else {
                for row in fk {
                    assert!(row.iter().all(|v| v.re.is_zero() && v.im.is_zero()), "{label}");
                }
                continue;
            };
            let log2 = (usize::BITS - (k + 1).leading_zeros()) as i64;
            let bound = scale - i64::from(p.bits) + 13 + log2;
            for (l, row) in fk.iter().enumerate() {
                for (i, value) in row.iter().enumerate() {
                    let expected = rk.get(l).map_or_else(|| high.zero(), |row| row[i].clone());
                    for (name, actual) in [("fixed", value), ("mpfr", &mk[l][i])] {
                        let error = high.norm(&high.sub(&lift(actual), &expected));
                        if let Some(e) = exponent(&error) {
                            assert!(
                                e <= bound,
                                "{label}: {name} column {c} order {k} log {l} row {i}: error 2^{e} above 2^{bound}"
                            );
                        }
                    }
                    let zero = |v: &C| v.re.is_zero() && v.im.is_zero();
                    if zero(&mk[l][i]) && zero(&expected) {
                        assert!(zero(value), "{label}: column {c} order {k} log {l} row {i} is a structural zero");
                    }
                    assert!(value.im.is_zero(), "{label}: a real basis");
                }
            }
        }
    }
}

#[test]
fn real_bases_agree_with_a_wider_reference_as_closely_as_the_mpfr_recurrence() -> Result<()> {
    let context = RunContext::default();
    let mut checked = 0;
    for (index, (system, parameter)) in systems().into_iter().enumerate() {
        let prepared = system.prepare_frobenius(&context)?;
        for (digits, order) in [(30, 6), (40, 24), (100, 40)] {
            let p = Precision::decimal(digits)?;
            let high = Precision {
                bits: p.bits + 256,
            };
            for (values, wide) in samples(parameter, p).into_iter().zip(samples(parameter, high)) {
                let label = format!("system {index}, {digits} digits, order {order}, {values:?}");
                let before = runs();
                let fast = prepared.evaluate_with_fixed_sums(p, &values, order, &context);
                let mpfr = prepared.evaluate(p, &values, order, &context);
                match (fast, mpfr) {
                    (Ok(fast), Ok(mpfr)) => {
                        assert_eq!(runs(), before + 1, "{label}: the fixed-width recurrence ran");
                        let reference = prepared.evaluate(high, &wide, order, &context)?;
                        assert_accurate(&label, p, high, &fast, &mpfr, &reference);
                        checked += 1;
                    }
                    (Err(fast), Err(mpfr)) => {
                        assert_eq!(fast.to_string(), mpfr.to_string(), "{label}")
                    }
                    (fast, mpfr) => panic!(
                        "{label}: the paths disagree on success: {:?} against {:?}",
                        fast.err().map(|e| e.to_string()),
                        mpfr.err().map(|e| e.to_string())
                    ),
                }
            }
        }
    }
    assert!(checked >= 20, "{checked} bases checked");
    Ok(())
}

#[test]
fn domains_without_fixed_sums_and_complex_samples_keep_the_mpfr_recurrence() -> Result<()> {
    let context = RunContext::default();
    let p = Precision::decimal(40)?;
    let mut complex = 0;
    for (system, parameter) in systems() {
        let prepared = system.prepare_frobenius(&context)?;
        let Some(values) = samples(parameter, p).into_iter().next() else {
            continue;
        };
        // Plain and endpoint evaluations (read by exact-zero tests) never
        // take the fixed-width recurrence.
        let before = runs();
        let plain = prepared.evaluate(p, &values, 12, &context);
        let strict = prepared.evaluate_endpoint(p, &values, 12, &context);
        assert_eq!(runs(), before);
        // With it switched off, the same evaluations give the same bits.
        hooks::OFF.with(|off| off.set(true));
        let plain_off = prepared.evaluate(p, &values, 12, &context);
        let strict_off = prepared.evaluate_endpoint(p, &values, 12, &context);
        hooks::OFF.with(|off| off.set(false));
        for (a, b) in [(plain, plain_off), (strict, strict_off)] {
            match (a, b) {
                (Ok(a), Ok(b)) => assert!(same_basis(&a, &b)),
                (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
                _ => panic!("the switch changed an outcome"),
            }
        }
        // A complex sample is not real: the MPFR recurrence serves it.
        if let Some(e) = parameter {
            let values = ahash::HashMap::from_iter([(
                Atom::var(e),
                C::new(p.real(1) / 3, p.real(1) / 5),
            )]);
            let before = runs();
            let fixed = prepared.evaluate_with_fixed_sums(p, &values, 12, &context);
            assert_eq!(runs(), before, "a complex sample declines");
            hooks::OFF.with(|off| off.set(true));
            let off = prepared.evaluate_with_fixed_sums(p, &values, 12, &context);
            hooks::OFF.with(|off| off.set(false));
            match (fixed, off) {
                (Ok(a), Ok(b)) => assert!(same_basis(&a, &b)),
                (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
                _ => panic!("a declined evaluation changed its outcome"),
            }
            complex += 1;
        }
    }
    assert!(complex > 0);
    Ok(())
}

#[test]
fn a_value_out_of_range_restarts_the_sink_on_the_mpfr_recurrence() -> Result<()> {
    let context = RunContext::default();
    let p = Precision::decimal(50)?;
    let order = 16;
    let mut restarted = 0;
    for (system, parameter) in systems() {
        let prepared = system.prepare_frobenius(&context)?;
        for values in samples(parameter, p) {
            hooks::OFF.with(|off| off.set(true));
            let mpfr = prepared.evaluate_with_fixed_sums(p, &values, order, &context);
            let stream = prepared.stream(p, &values, order, &context)?;
            let mpfr_digest = stream.map(|stream| {
                let z = C::new(p.real(1) / 7, p.real(1) / 11);
                let mut digest = Digest::new(
                    stream.exponents(),
                    4,
                    vec![PointRequest {
                        precision: p,
                        parameters: values.clone(),
                        z,
                        cut: None,
                    }],
                    Vec::new(),
                );
                stream.run(&mut digest).map(|()| digest)
            });
            hooks::OFF.with(|off| off.set(false));
            hooks::RANGE_AT.with(|at| at.set(Some(3)));
            let before = runs();
            let fixed = prepared.evaluate_with_fixed_sums(p, &values, order, &context);
            let stream = prepared.stream(p, &values, order, &context)?;
            let fixed_digest = stream.map(|stream| {
                let z = C::new(p.real(1) / 7, p.real(1) / 11);
                let mut digest = Digest::new(
                    stream.exponents(),
                    4,
                    vec![PointRequest {
                        precision: p,
                        parameters: values.clone(),
                        z,
                        cut: None,
                    }],
                    Vec::new(),
                );
                stream.run(&mut digest).map(|()| digest)
            });
            hooks::RANGE_AT.with(|at| at.set(None));
            assert_eq!(runs(), before, "no fixed-width run completed");
            match (fixed, mpfr) {
                (Ok(a), Ok(b)) => {
                    assert!(same_basis(&a, &b), "the restarted basis is the MPFR one");
                    restarted += 1;
                }
                (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
                _ => panic!("a restart changed an outcome"),
            }
            match (fixed_digest, mpfr_digest) {
                (Some(Ok(mut a)), Some(Ok(mut b))) => {
                    let (x, y) = (a.matrix(0)?, b.matrix(0)?);
                    assert!(
                        x.iter().flatten().zip(y.iter().flatten()).all(|(u, v)| same(u, v)),
                        "the restarted digest is the MPFR one"
                    );
                    assert!(same_basis(&a.prefix(p), &b.prefix(p)));
                }
                (Some(Err(a)), Some(Err(b))) => assert_eq!(a.to_string(), b.to_string()),
                (None, None) => {}
                _ => panic!("a restart changed a stream's outcome"),
            }
        }
    }
    assert!(restarted > 0);
    Ok(())
}

#[test]
fn every_thread_computes_the_same_bits() -> Result<()> {
    let context = RunContext::default();
    let p = Precision::decimal(60)?;
    for (system, parameter) in systems() {
        let prepared = system.prepare_frobenius(&context)?;
        for values in samples(parameter, p) {
            let Ok(expected) = prepared.evaluate_with_fixed_sums(p, &values, 20, &context) else {
                continue;
            };
            std::thread::scope(|scope| {
                let handles = (0..4)
                    .map(|_| {
                        scope.spawn(|| {
                            let context = RunContext::default();
                            prepared.evaluate_with_fixed_sums(p, &values, 20, &context)
                        })
                    })
                    .collect::<Vec<_>>();
                for handle in handles {
                    let basis = handle.join().expect("no panic").expect("evaluates");
                    assert!(same_basis(&basis, &expected));
                }
            });
        }
    }
    Ok(())
}

#[test]
fn the_block_solve_matches_the_mpfr_block_solve() -> Result<()> {
    // A block lower-triangular `R` with blocks of sizes 1, 3 and 2, whose
    // shifted matrices are well conditioned; the fixed-width factor and
    // solve against MPFR's `ShiftedResidue` on random right-hand sides.
    let p = Precision { bits: 300 };
    const L: usize = 5;
    const A: usize = 7;
    let blocks = vec![vec![0], vec![1, 2, 3], vec![4, 5]];
    let n = 6;
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        p.rational(&Rational::from(((seed % 2001) as i64 - 1000, 1 + (seed >> 32) as i64 % 97)))
    };
    let owner = |i: usize| blocks.iter().position(|b| b.contains(&i)).unwrap();
    let residue = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if owner(j) <= owner(i) { next() } else { p.zero() })
                .collect::<Vec<C>>()
        })
        .collect::<Vec<_>>();
    let real = residue
        .iter()
        .map(|row| row.iter().map(|v| v.re.as_raw().clone()).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let fixed = Residue::<L>::new(&real, &blocks).expect("converts");
    let mpfr = crate::numeric::ShiftedResidue::new(p, &residue, &blocks);
    let setup = Setup::<L> {
        n,
        bits: p.bits,
        rows: Vec::new(),
        depth: 0,
        residue: fixed,
        residue_c: Vec::new(),
        terms: Vec::new(),
        low: 0,
        shifts: Vec::new(),
        span: 0,
        tolerance: integer::<L>(1),
        spaces: Vec::new(),
    };
    for k in 1..12 {
        let shift = p.add(&p.rational(&Rational::from((-7, 3))), &p.i(40 * k));
        let blocks = setup
            .residue
            .factor(shift.re.as_raw(), p.bits)?
            .expect("in range");
        let solver = mpfr.factor(&shift)?;
        let rhs = (0..n).map(|_| next()).collect::<Vec<_>>();
        let registers = rhs
            .iter()
            .map(|v| {
                let mut sum = Acc::<A>::default();
                sum.add_real(&real_of::<L>(v).unwrap(), false);
                sum
            })
            .collect::<Vec<_>>();
        let x = solve::<L, A>(&setup, &blocks, &registers, None).map_err(|_| Error::Numerical("range".into()))?;
        let y = solver.solve(&rhs);
        let size = y.iter().map(|v| p.norm(v)).fold(p.real(0), |a, b| if a > b { a } else { b });
        for (a, b) in x.iter().zip(&y) {
            let a = C::new(Float::from_raw(a.to_mpfr(p.bits)), p.real(0));
            let error = p.norm(&p.sub(&a, b));
            assert!(error <= size.clone() * p.tolerance(85), "order {k}: {error:?}");
        }
    }
    Ok(())
}

#[test]
fn magnitudes_compare_exactly_and_integers_convert_exactly() {
    const L: usize = 4;
    let bits = 256;
    let p = Precision { bits };
    for v in [1u64, 2, 3, 7, 1 << 40, u64::MAX] {
        let x = integer::<L>(v);
        let expected = Real::<L>::from_mpfr(&rug::Float::with_val(bits, v)).unwrap();
        assert_eq!(x, expected, "{v}");
    }
    let values = ["0", "1", "-1", "1e-30", "-1e-30", "3.5e-30", "1e-31", "7e100", "-7e100", "7.0000001e100"];
    for a in values {
        for b in values {
            let (x, t) = (p.parse(a, "0").unwrap(), p.parse(b, "0").unwrap());
            if t.re <= p.real(0) {
                continue;
            }
            let (fx, ft) = (real_of::<L>(&x).unwrap(), real_of::<L>(&t).unwrap());
            assert_eq!(below(&fx, &ft), p.norm(&x) < t.re, "|{a}| < {b}");
        }
    }
}
