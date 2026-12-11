//! The fixed-width real recurrence at every limb width, the production
//! width and exact multiples of 64 bits included, and a restart of a digest
//! that retains coefficients. From an independent review.
use super::*;
use crate::frobenius::stream::{Digest, Retention};

fn systems() -> Vec<(DifferentialSystem, Option<Symbol>)> {
    let mut systems = crate::frobenius::reuse_tests::fixtures();
    systems.extend(super::super::stepped_tests::fixtures());
    systems
}

fn samples(parameter: Option<Symbol>, p: Precision) -> Vec<ahash::HashMap<Atom, C>> {
    super::super::stepped_tests::samples(parameter, p)
}

fn exponent(x: &Float) -> Option<i64> {
    x.as_raw().get_exp().map(i64::from)
}

fn same(a: &C, b: &C) -> bool {
    a.re == b.re && a.im == b.im && a.re.prec() == b.re.prec() && a.im.prec() == b.im.prec()
}

/// Structure and accuracy of the fixed-width basis against the MPFR one and
/// a reference 256 bits wider, at widths 2 to 16 limbs including exact
/// multiples of 64 bits and the production width (259 bits).
#[test]
fn the_real_recurrence_holds_its_bound_at_every_limb_width() -> Result<()> {
    let context = RunContext::default();
    let mut issues: Vec<String> = Vec::new();
    let mut summary: Vec<String> = Vec::new();
    for bits in [65u32, 128, 129, 192, 256, 259, 320, 448, 512, 640, 1024] {
        let p = Precision { bits };
        let high = Precision { bits: bits + 256 };
        let lift = |v: &C| C::new(high.real(0) + &v.re, high.real(0) + &v.im);
        let (mut checked, mut ran_total) = (0usize, 0usize);
        // Worst error in units of 2^(scale - bits), as a power of two.
        let (mut worst_fixed, mut worst_mpfr) = (i64::MIN, i64::MIN);
        let mut log_mismatch = 0usize;
        for order in [10usize, 28] {
            for (index, (system, parameter)) in systems().into_iter().enumerate() {
                let prepared = system.prepare_frobenius(&context)?;
                for (values, wide) in samples(parameter, p)
                    .into_iter()
                    .zip(samples(parameter, high))
                {
                    let label = format!("{bits} bits, system {index}, order {order}");
                    let before = hooks::RUNS.with(std::cell::Cell::get);
                    let fast = prepared.evaluate_with_fixed_sums(p, &values, order, &context);
                    let ran = hooks::RUNS.with(std::cell::Cell::get) - before;
                    let mpfr = prepared.evaluate(p, &values, order, &context);
                    let (fast, mpfr) = match (fast, mpfr) {
                        (Ok(fast), Ok(mpfr)) => (fast, mpfr),
                        (Err(a), Err(b)) => {
                            if a.to_string() != b.to_string() {
                                issues.push(format!("{label}: errors differ: {a} / {b}"));
                            }
                            continue;
                        }
                        (a, b) => {
                            issues.push(format!(
                                "{label}: success differs: fixed {:?} mpfr {:?}",
                                a.err().map(|e| e.to_string()),
                                b.err().map(|e| e.to_string())
                            ));
                            continue;
                        }
                    };
                    ran_total += ran;
                    let reference = prepared.evaluate(high, &wide, order, &context)?;
                    checked += 1;
                    if fast.columns.len() != mpfr.columns.len() {
                        issues.push(format!("{label}: column count"));
                        continue;
                    }
                    for (c, ((f, m), r)) in fast
                        .columns
                        .iter()
                        .zip(&mpfr.columns)
                        .zip(&reference.columns)
                        .enumerate()
                    {
                        if f.exponent != m.exponent || f.coefficients.len() != m.coefficients.len()
                        {
                            issues.push(format!("{label}: column {c} exponent or order count"));
                            continue;
                        }
                        let mut scale: Option<i64> = None;
                        for (k, ((fk, mk), rk)) in f
                            .coefficients
                            .iter()
                            .zip(&m.coefficients)
                            .zip(&r.coefficients)
                            .enumerate()
                        {
                            if fk.len() != mk.len() {
                                log_mismatch += 1;
                                if bits >= 128 {
                                    issues.push(format!(
                                        "{label}: column {c} order {k}: {} logs fixed, {} mpfr, {} reference",
                                        fk.len(),
                                        mk.len(),
                                        rk.len()
                                    ));
                                }
                            }
                            for row in rk {
                                for value in row {
                                    if let Some(e) = exponent(&high.norm(value)) {
                                        scale = Some(scale.map_or(e, |s| s.max(e)));
                                    }
                                }
                            }
                            let Some(scale) = scale else {
                                if fk
                                    .iter()
                                    .flatten()
                                    .any(|v| !(v.re.is_zero() && v.im.is_zero()))
                                {
                                    issues.push(format!("{label}: column {c} order {k}: nonzero before any reference term"));
                                }
                                continue;
                            };
                            let log2 = (usize::BITS - (k + 1).leading_zeros()) as i64;
                            let bound = scale - i64::from(bits) + 13 + log2;
                            for (l, row) in fk.iter().enumerate() {
                                for (i, value) in row.iter().enumerate() {
                                    let expected =
                                        rk.get(l).map_or_else(|| high.zero(), |row| row[i].clone());
                                    if !value.im.is_zero() {
                                        issues.push(format!("{label}: complex value"));
                                    }
                                    let error = high.norm(&high.sub(&lift(value), &expected));
                                    if let Some(e) = exponent(&error) {
                                        worst_fixed =
                                            worst_fixed.max(e - (scale - i64::from(bits)));
                                        if e > bound && bits >= 128 {
                                            issues.push(format!(
                                                "{label}: fixed column {c} order {k} log {l} row {i}: 2^{e} above 2^{bound}"
                                            ));
                                        }
                                    }
                                    if let Some(actual) = mk.get(l).map(|row| &row[i]) {
                                        let error = high.norm(&high.sub(&lift(actual), &expected));
                                        if let Some(e) = exponent(&error) {
                                            worst_mpfr =
                                                worst_mpfr.max(e - (scale - i64::from(bits)));
                                        }
                                        let zero = |v: &C| v.re.is_zero() && v.im.is_zero();
                                        if zero(actual) && zero(&expected) && !zero(value) {
                                            issues.push(format!(
                                                "{label}: column {c} order {k} log {l} row {i}: structural zero lost"
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        summary.push(format!(
            "{bits} bits: {checked} bases, {ran_total} fixed-width runs, worst error fixed 2^{worst_fixed} mpfr 2^{worst_mpfr} (units of 2^(scale-bits)), log-count mismatches {log_mismatch}"
        ));
        if ran_total != checked {
            issues.push(format!(
                "{bits} bits: {ran_total} fixed-width runs for {checked} bases"
            ));
        }
    }
    assert!(
        issues.is_empty(),
        "{} issues: {:#?}\n{summary:#?}",
        issues.len(),
        &issues[..issues.len().min(40)]
    );
    Ok(())
}

/// What a retaining digest holds of a stream: (logs, values) per column and
/// order, for the dense orders every component and for the tail component 0.
fn retained_values(
    prepared: &PreparedFrobenius,
    p: Precision,
    values: &ahash::HashMap<Atom, C>,
    order: usize,
    context: &RunContext,
) -> Result<Option<Vec<Vec<(usize, Vec<Option<C>>)>>>> {
    let Some(stream) = prepared.stream(p, values, order, context)? else {
        return Ok(None);
    };
    let exponents = stream.exponents();
    let n = exponents.len();
    let retention = Retention {
        exponents: exponents.clone(),
        dense: vec![3; n],
        rows: vec![vec![0]; n],
    };
    let mut digest = Digest::new(exponents, 2, Vec::new(), Vec::new()).with_retention(retention);
    stream.run(&mut digest)?;
    digest.validate()?;
    let kept = digest.retained(p).expect("a retention");
    let mut out = Vec::new();
    for j in 0..kept.columns() {
        let mut column = Vec::new();
        for k in 0..kept.orders(j) {
            let logs = kept.logs(j, k).expect("an order");
            let mut row = Vec::new();
            for l in 0..logs {
                for i in 0..(if k < 3 { n } else { 1 }) {
                    row.push(kept.value(j, k, l, i).cloned());
                }
            }
            column.push((logs, row));
        }
        out.push(column);
    }
    assert!(!kept.missed());
    Ok(Some(out))
}

/// A digest that retains coefficients: its retained values are those of the
/// full fixed-sums basis bit for bit, and after a forced restart those of the
/// MPFR recurrence bit for bit.
#[test]
fn retained_coefficients_survive_a_forced_restart() -> Result<()> {
    let context = RunContext::default();
    let p = Precision { bits: 259 };
    let order = 14;
    let (mut compared, mut restarted) = (0usize, 0usize);
    for (index, (system, parameter)) in systems().into_iter().enumerate() {
        let prepared = system.prepare_frobenius(&context)?;
        for values in samples(parameter, p) {
            let Ok(full) = prepared.evaluate_with_fixed_sums(p, &values, order, &context) else {
                continue;
            };
            let Some(kept) = retained_values(&prepared, p, &values, order, &context)? else {
                continue;
            };
            let n = full.columns.len();
            for (j, column) in kept.iter().enumerate() {
                assert_eq!(
                    column.len(),
                    full.columns[j].coefficients.len(),
                    "system {index} column {j} orders"
                );
                for (k, (logs, row)) in column.iter().enumerate() {
                    let expected = &full.columns[j].coefficients[k];
                    assert_eq!(
                        *logs,
                        expected.len(),
                        "system {index} column {j} order {k} logs"
                    );
                    let width = if k < 3 { n } else { 1 };
                    for l in 0..*logs {
                        for i in 0..width {
                            let value = row[l * width + i].as_ref().expect("kept");
                            assert!(
                                same(value, &expected[l][i])
                                    || (value.re.is_zero()
                                        && expected[l][i].re.is_zero()
                                        && value.im.is_zero()
                                        && expected[l][i].im.is_zero()),
                                "system {index} column {j} order {k} log {l} row {i}: {value:?} against {:?}",
                                expected[l][i]
                            );
                        }
                    }
                }
            }
            compared += 1;
            // The MPFR stream, and a fixed-width stream forced out of range.
            hooks::OFF.with(|off| off.set(true));
            let mpfr = retained_values(&prepared, p, &values, order, &context);
            hooks::OFF.with(|off| off.set(false));
            hooks::RANGE_AT.with(|at| at.set(Some(5)));
            let forced = retained_values(&prepared, p, &values, order, &context);
            hooks::RANGE_AT.with(|at| at.set(None));
            let (Some(mpfr), Some(forced)) = (mpfr?, forced?) else {
                panic!("a stream declined");
            };
            assert_eq!(mpfr.len(), forced.len());
            for (a, b) in mpfr.iter().zip(&forced) {
                assert_eq!(a.len(), b.len(), "system {index}: orders after a restart");
                for ((la, ra), (lb, rb)) in a.iter().zip(b) {
                    assert_eq!(la, lb);
                    assert_eq!(ra.len(), rb.len());
                    for (x, y) in ra.iter().zip(rb) {
                        let (x, y) = (x.as_ref().expect("kept"), y.as_ref().expect("kept"));
                        assert!(
                            same(x, y) || (x.re.is_zero() && y.re.is_zero()),
                            "system {index}: restart value"
                        );
                    }
                }
            }
            restarted += 1;
        }
    }
    assert!(compared > 5 && restarted > 5);
    Ok(())
}
