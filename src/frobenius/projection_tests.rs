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
    project_limit(
        &basis,
        &[s.clone(), p.sub(residual, s)],
        &[Atom::num(1), Atom::new()],
        epsilon,
        eta,
        &ahash::HashMap::default(),
    )
}

#[test]
fn endpoint_cancellation_is_judged_relative_to_the_cancelling_terms() -> Result<()> {
    for digits in [30, 60, 120] {
        let p = Precision::decimal(digits)?;
        let accuracy = i64::from(p.bits / 5);
        let ten = p.i(10);
        let s = p.powi(&ten, 8);
        // Rounding residual of terms of size 1e8, three digits inside the
        // tolerance: above the absolute tolerance, accepted relative to S.
        let rounding = p.mul(&s, &p.powi(&ten, -accuracy - 3));
        assert!(p.norm(&rounding) > p.tolerance(p.bits / 5));
        let value = log_cancellation(p, &s, &rounding)?;
        assert!(p.close(&value, &s, digits / 2));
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
