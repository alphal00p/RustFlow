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

#[test]
fn arithmetic_precision_does_not_tighten_the_physical_endpoint_constraint() {
    let nominal = Precision::decimal(60).unwrap();
    let p = Precision::decimal(220).unwrap();
    let residual = C::new(p.tolerance(80), p.real(0));
    let basis = FrobeniusBasis {
        precision: p,
        columns: vec![
            FrobeniusColumn {
                exponent: Atom::num(-1),
                coefficients: vec![vec![vec![p.i(1), p.zero()]], vec![vec![p.i(1), p.zero()]]],
            },
            FrobeniusColumn {
                exponent: Atom::num(-1),
                coefficients: vec![vec![vec![p.i(-1), p.zero()]], vec![vec![p.zero(), p.i(1)]]],
            },
        ],
    };
    let project = |constants: &[C], check_digits| {
        project_limit_at_digits(
            &basis,
            constants,
            &[Atom::num(1), Atom::new()],
            symbol!("guard_endpoint_test_eps"),
            symbol!("guard_endpoint_test_eta"),
            &ahash::HashMap::default(),
            check_digits,
        )
    };
    let cancelling = [p.i(1), p.add(&p.i(1), &residual)];
    assert_eq!(project(&cancelling, nominal.bits / 5).unwrap(), p.i(1));
    assert!(matches!(
        project(&cancelling, p.bits / 5),
        Err(Error::Numerical(_))
    ));
    assert!(matches!(
        project(&[p.i(1), p.zero()], nominal.bits / 5),
        Err(Error::Numerical(_))
    ));
}

/// A constant master with a tiny divergent weight is a nonzero divergence,
/// not a cancelled pole: 10^-100/eta on y = 1 at 50 check digits.
#[test]
fn a_tiny_uncancelled_divergent_weight_is_never_discarded() -> Result<()> {
    let eta = symbol!("projection_divergence_tests::eta");
    let p = Precision::decimal(120)?;
    let basis = FrobeniusBasis {
        precision: p,
        columns: vec![FrobeniusColumn {
            exponent: Atom::num(0),
            coefficients: vec![vec![vec![p.i(1)]], vec![vec![p.zero()]]],
        }],
    };
    let weight =
        Atom::num(Rational::from((Integer::one(), Integer::from(10).pow(100)))) / Atom::var(eta);
    let projected = project_limit_terms(
        &basis,
        &[p.i(1)],
        None,
        std::slice::from_ref(&weight),
        symbol!("projection_divergence_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
    )?;
    let divergence = projected.divergence.expect("a genuine divergence");
    // Nothing cancelled: not a precision limit to retry.
    assert!(divergence.cancelled_digits < 1.0, "{divergence:?}");
    assert!(matches!(
        project_limit_at_digits(
            &basis,
            &[p.i(1)],
            &[weight],
            symbol!("projection_divergence_tests::eps"),
            eta,
            &ahash::HashMap::default(),
            50,
        ),
        Err(Error::Numerical(_))
    ));
    Ok(())
}

/// A divergent bucket fed only by a numerically zero constant (input noise
/// at the scale of the largest constant) is still a cancelled zero.
#[test]
fn a_numerically_zero_constant_on_a_divergent_weight_is_accepted() -> Result<()> {
    let eta = symbol!("projection_divergence_tests::eta");
    let p = Precision::decimal(120)?;
    // y0 = c0 eta + c1 with c = (1, 1e-80); weight 1/eta on y0.
    let basis = FrobeniusBasis {
        precision: p,
        columns: vec![
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.zero(), p.zero()]], vec![vec![p.i(1), p.zero()]]],
            },
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.i(1), p.zero()]], vec![vec![p.zero(), p.zero()]]],
            },
        ],
    };
    let tiny = C::new(p.tolerance(80), p.real(0));
    let weights = [Atom::num(1) / Atom::var(eta), Atom::new()];
    let projected = project_limit_terms(
        &basis,
        &[p.i(1), tiny.clone()],
        None,
        &weights,
        symbol!("projection_divergence_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
    )?;
    assert!(projected.divergence.is_none(), "{:?}", projected.divergence);
    assert!(p.close(&projected.value, &p.i(1), 100));
    // The same divergent amplitude on its own is a genuine divergence.
    let alone = project_limit_terms(
        &basis,
        &[p.zero(), tiny],
        None,
        &weights,
        symbol!("projection_divergence_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
    )?;
    assert!(alone.divergence.is_some());
    Ok(())
}
