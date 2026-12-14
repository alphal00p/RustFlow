use super::*;

#[test]
fn weighted_endpoint_preserves_pole_cancellation_across_distinct_exponents() -> Result<()> {
    let epsilon = symbol!("projection_prefix_tests::epsilon");
    let eta = symbol!("projection_prefix_tests::eta");
    let parameter = symbol!("projection_prefix_tests::a");
    let z = Atom::var(eta);
    for digits in [30, 60, 100] {
        let p = Precision::decimal(digits + 12)?;
        let column = |exponent, rows: [[i64; 3]; 3]| FrobeniusColumn {
            exponent: Atom::num(exponent),
            coefficients: rows
                .into_iter()
                .map(|row| vec![row.into_iter().map(|v| p.i(v)).collect()])
                .collect(),
        };
        let basis = FrobeniusBasis {
            columns: vec![
                column(0, [[1, 1, 0], [0, -1, 0], [0, 0, 0]]),
                column(-1, [[0, 0, 0], [2, 2, 0], [0, -3, 0]]),
                column(0, [[3, 3, 0], [0, -5, 0], [0, 0, 0]]),
            ],
            precision: p,
        };
        let parameters = ahash::HashMap::from_iter([(
            Atom::var(parameter),
            p.rational(&Rational::from((3, 7))),
        )]);
        let weights = [
            1 / (&z * (1 - Atom::var(parameter) * &z)),
            -1 / &z,
            Atom::new(),
        ];
        // The matched functions are y0=14, y1=14-22*eta, y2=0.
        // Their weighted limit is 14*a+22=28, after cancelling 14/eta.
        let value = project_limit(
            &basis,
            &[p.i(1), p.i(2), p.i(3)],
            &weights,
            epsilon,
            eta,
            &parameters,
        )?;
        assert!(p.close(&value, &p.i(28), digits));
    }
    Ok(())
}

/// Columns y_A = 1 + log(eta) and y_B = log(eta) with constants S and
/// residual - S: the log(eta) coefficient of the limit is `residual`, the
/// finite part S.
fn log_cancellation(p: Precision, s: &C, residual: &C) -> Result<C> {
    log_cancellation_with_ceiling(p, s, residual, None)
}

fn log_cancellation_with_ceiling(
    p: Precision,
    s: &C,
    residual: &C,
    ceiling_digits: Option<u32>,
) -> Result<C> {
    let epsilon = symbol!("projection_scale_tests::epsilon");
    let eta = symbol!("projection_scale_tests::eta");
    let column = |logs: [[i64; 2]; 2]| FrobeniusColumn {
        exponent: Atom::num(0),
        coefficients: vec![
            logs.into_iter()
                .map(|row| row.into_iter().map(|v| p.i(v)).collect())
                .collect(),
        ],
    };
    let basis = FrobeniusBasis {
        columns: vec![column([[1, 0], [1, 0]]), column([[0, 0], [1, 0]])],
        precision: p,
    };
    project_limit_with_ceiling(
        &basis,
        &[s.clone(), p.sub(residual, s)],
        &[Atom::num(1), Atom::new()],
        epsilon,
        eta,
        &ahash::HashMap::default(),
        ceiling_digits,
    )
}

/// Columns y_A = 1/eta + 1 and y_B = 1/eta with constants `a` and `b`: the
/// 1/eta coefficient of the limit is a + b, the finite part a.
fn pole_cancellation(p: Precision, a: &C, b: &C) -> Result<C> {
    pole_cancellation_with_ceiling(p, a, b, None)
}

fn pole_cancellation_with_ceiling(
    p: Precision,
    a: &C,
    b: &C,
    ceiling_digits: Option<u32>,
) -> Result<C> {
    let epsilon = symbol!("projection_pole_tests::epsilon");
    let eta = symbol!("projection_pole_tests::eta");
    let column = |finite: i64| FrobeniusColumn {
        exponent: Atom::num(-1),
        coefficients: vec![vec![vec![p.i(1), p.i(0)]], vec![vec![p.i(finite), p.i(0)]]],
    };
    let basis = FrobeniusBasis {
        columns: vec![column(1), column(0)],
        precision: p,
    };
    project_limit_with_ceiling(
        &basis,
        &[a.clone(), b.clone()],
        &[Atom::num(1), Atom::new()],
        epsilon,
        eta,
        &ahash::HashMap::default(),
        ceiling_digits,
    )
}

/// astra-v85's counterexample, stated against `project_limit` alone: at 236
/// bits, 10^48 and 1 - 10^48 on 1/eta (or on log(eta)) leave the exact unit
/// coefficient 1, inside the relative band tolerance * S = 10. No finite part
/// may be returned. (`0f10aa57` returned Ok(10^48) for both.)
#[test]
fn astra_unit_pole_counterexample_is_rejected_at_236_bits() -> Result<()> {
    let p = Precision::decimal(66)?;
    assert_eq!(p.bits, 236);
    let big = p.powi(&p.i(10), 48);
    let pole = pole_cancellation(p, &big, &p.sub(&p.i(1), &big));
    assert!(pole.is_err(), "unit 1/eta pole accepted: {pole:?}");
    let log = log_cancellation(p, &big, &p.i(1));
    assert!(log.is_err(), "unit log(eta) accepted: {log:?}");
    Ok(())
}

fn indeterminate_bits(result: Result<C>) -> u32 {
    match result {
        Err(Error::InsufficientPrecision {
            minimum_bits,
            context,
        }) if context.starts_with(ENDPOINT_CANCELLATION_CONTEXT) => minimum_bits,
        other => panic!("expected an indeterminate endpoint cancellation, got {other:?}"),
    }
}

/// astra-v85 counterexample: at 236 bits the exactly representable constants
/// 10^48 and 1 - 10^48 leave the exact unit pole 1/eta (and, separately, a
/// unit log(eta)). The relative band tolerance * S = 10 contains it, so a
/// relative-only test returns the finite part 10^48 despite the divergence.
/// It must never be accepted: indeterminate at 236 bits, and rejected as a
/// genuine divergence at the precision the hint asks for.
#[test]
fn unit_pole_under_large_cancellation_is_never_accepted() -> Result<()> {
    let p = Precision::decimal(66)?;
    assert_eq!(p.bits, 236);
    let ten = p.i(10);
    let big = p.powi(&ten, 48);
    let rest = p.sub(&p.i(1), &big);
    // Both constants and their sum are exact at this precision.
    assert_eq!(p.add(&big, &rest), p.i(1));
    let tolerance = p.tolerance(p.bits / 5);
    assert!(p.norm(&p.i(1)) <= tolerance.clone() * p.norm(&big));
    assert!(p.norm(&p.i(1)) > tolerance);
    let pole = |p: Precision| {
        let ten = p.i(10);
        let big = p.powi(&ten, 48);
        pole_cancellation(p, &big, &p.sub(&p.i(1), &big))
    };
    // A log(eta) residual of 1 from contributions 10^48: the same control.
    let log = |p: Precision| {
        let ten = p.i(10);
        log_cancellation(p, &p.powi(&ten, 48), &p.i(1))
    };
    for case in [&pole as &dyn Fn(Precision) -> Result<C>, &log] {
        let minimum_bits = indeterminate_bits(case(p));
        assert!(minimum_bits > p.bits);
        let mut digits = 66;
        let mut q = p;
        // Follow the precision hints exactly as PreparedFlow::evaluate does.
        for _ in 0..4 {
            match case(q) {
                Err(Error::InsufficientPrecision { minimum_bits, .. }) => {
                    digits = Precision::refinement_digits(digits, minimum_bits)?;
                    q = Precision::decimal(digits)?;
                }
                Err(error) => {
                    assert!(
                        error
                            .to_string()
                            .contains("uncancelled physical endpoint divergence"),
                        "{error}"
                    );
                    break;
                }
                Ok(value) => panic!("unit pole accepted at {} bits: {value:?}", q.bits),
            }
        }
        assert!(q.bits > p.bits);
        assert!(case(q).is_err_and(|e| matches!(e, Error::Numerical(_))));
    }
    // Exact cancellation of the same large constants is accepted at 236 bits.
    let value = pole_cancellation(p, &big, &p.neg(&big))?;
    assert!(p.close(&value, &big, 60));
    Ok(())
}

/// Rounding residuals of large cancelling terms shrink with the working
/// precision; a genuine divergence does not. A residual inside the relative
/// band is reported as indeterminate with a precision hint, and the same
/// rounding at the hinted precision cancels below the absolute tolerance.
#[test]
fn endpoint_rounding_in_the_relative_band_escalates_precision_then_cancels() -> Result<()> {
    for digits in [30, 60, 120] {
        let p = Precision::decimal(digits)?;
        let accuracy = i64::from(p.bits / 5);
        let ten = p.i(10);
        let s = p.powi(&ten, 8);
        // Rounding residual of terms of size 1e8, three digits inside the
        // relative band and above the absolute tolerance.
        let lost = 3 + accuracy - (f64::from(p.bits) * std::f64::consts::LOG10_2) as i64;
        let rounding = |q: Precision| {
            let ten = q.i(10);
            let exponent = (f64::from(q.bits) * std::f64::consts::LOG10_2) as i64 + lost;
            q.mul(&q.powi(&ten, 8), &q.powi(&ten, -exponent))
        };
        assert!(p.norm(&rounding(p)) > p.tolerance(p.bits / 5));
        let minimum_bits = indeterminate_bits(log_cancellation(p, &s, &rounding(p)));
        let q = Precision::decimal(Precision::refinement_digits(digits, minimum_bits)?)?;
        assert!(q.bits >= minimum_bits);
        let s = q.powi(&q.i(10), 8);
        let value = log_cancellation(q, &s, &rounding(q))?;
        assert!(q.close(&value, &s, digits / 2));
        // The same rounding as an inverse-power coefficient.
        let value = pole_cancellation(q, &s, &q.sub(&rounding(q), &s))?;
        assert!(q.close(&value, &s, digits / 2));
    }
    Ok(())
}

#[test]
fn genuine_or_small_scale_endpoint_divergences_are_still_rejected() -> Result<()> {
    for digits in [30, 60, 120] {
        let p = Precision::decimal(digits)?;
        let accuracy = i64::from(p.bits / 5);
        let ten = p.i(10);
        // A divergence of the size of its terms.
        let s = p.powi(&ten, 8);
        let divergent = p.mul(&s, &p.powi(&ten, -3));
        let error = log_cancellation(p, &s, &divergent).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("uncancelled physical endpoint divergence"),
            "{error}"
        );
        // Relative residual just above the tolerance.
        let above = p.mul(&s, &p.powi(&ten, 2 - accuracy));
        assert!(log_cancellation(p, &s, &above).is_err());
        // Below unit scale the absolute tolerance still applies.
        let small = p.powi(&ten, -2);
        let residual = p.powi(&ten, 2 - accuracy);
        assert!(log_cancellation(p, &small, &residual).is_err());
        // And an exact cancellation is accepted at any scale.
        let value = log_cancellation(p, &s, &p.zero())?;
        assert!(p.close(&value, &s, digits));
    }
    Ok(())
}

/// M8266 FamBeam s01100111 (bank7 dual fit at digits 10): in a 19-master
/// boundary flow requested at 30 digits (guard 24, 236 working bits), log(eta)
/// residuals near 2e-43 of contributions near 1e6 lie in the relative band but
/// above the working tolerance 1e-47. They are limited by the accuracy of the
/// inputs: retried at 302 bits they only shrink to 1.1e-44, outside the
/// narrower band, and the sample failed as a "genuine divergence". The
/// absolute ceiling of the requested digits (10^-30) accepts them at the
/// working precision, without a retry.
#[test]
fn input_limited_residual_in_the_band_is_accepted_below_the_requested_accuracy() -> Result<()> {
    let p = Precision::decimal(66)?;
    assert_eq!(p.bits, 236);
    let s = p.mul(&p.i(1073), &p.powi(&p.i(10), 3));
    let residual = p.mul(&p.i(19), &p.powi(&p.i(10), -44));
    // Without a ceiling: indeterminate, then rejected at the retry precision
    // where the input-limited residual is outside the band.
    indeterminate_bits(log_cancellation(p, &s, &residual));
    let q = Precision::decimal(86)?;
    let retried = q.mul(&q.i(11), &q.powi(&q.i(10), -45));
    let s_q = q.mul(&q.i(1073), &q.powi(&q.i(10), 3));
    assert!(log_cancellation(q, &s_q, &retried).is_err_and(|e| matches!(e, Error::Numerical(_))));
    // With the requested digits as ceiling: accepted at the working precision.
    let value = log_cancellation_with_ceiling(p, &s, &residual, Some(30))?;
    assert!(p.close(&value, &s, 40));
    // A residual in the band above the ceiling still asks for more precision.
    let above = p.powi(&p.i(10), -28);
    let s_big = p.powi(&p.i(10), 20);
    let minimum_bits =
        indeterminate_bits(log_cancellation_with_ceiling(p, &s_big, &above, Some(30)));
    assert!(minimum_bits > p.bits);
    Ok(())
}

/// The ceiling never admits astra-v85's unit pole: it is indeterminate at 236
/// bits, and following the precision hints ends in a genuine-divergence
/// error, never a finite part.
#[test]
fn unit_pole_is_never_accepted_under_the_requested_accuracy_ceiling() -> Result<()> {
    let base = Precision::decimal(66)?;
    let case = |p: Precision| {
        let big = p.powi(&p.i(10), 48);
        (
            pole_cancellation_with_ceiling(p, &big, &p.sub(&p.i(1), &big), Some(10)),
            log_cancellation_with_ceiling(p, &big, &p.i(1), Some(10)),
        )
    };
    let mut digits = 66;
    let mut q = base;
    let mut rejected = false;
    for _ in 0..6 {
        let (pole, log) = case(q);
        assert!(
            pole.is_err() && log.is_err(),
            "unit pole accepted at {} bits",
            q.bits
        );
        match pole {
            Err(Error::InsufficientPrecision {
                minimum_bits,
                context,
            }) => {
                assert!(context.starts_with(ENDPOINT_CANCELLATION_CONTEXT));
                assert!(minimum_bits > q.bits);
                digits = Precision::refinement_digits(digits, minimum_bits)?;
                q = Precision::decimal(digits)?;
            }
            Err(Error::Numerical(message)) => {
                assert!(message.contains("uncancelled physical endpoint divergence"));
                rejected = true;
                break;
            }
            other => panic!("unexpected {other:?}"),
        }
    }
    assert!(rejected && q.bits > base.bits);
    Ok(())
}
