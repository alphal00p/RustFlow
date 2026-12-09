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
        Err(Error::Accuracy(_))
    ));
    assert!(matches!(
        project(&[p.i(1), p.zero()], nominal.bits / 5),
        Err(Error::Accuracy(_))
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
        None,
    )?;
    assert_eq!(projected.divergences.len(), 1);
    let divergence = &projected.divergences[0];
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
        Err(Error::Accuracy(_))
    ));
    Ok(())
}

/// A divergent bucket fed only by a constant at the working precision's
/// rounding, relative to the largest constant, is a cancelled zero; one
/// fed by a constant far above that rounding (`10^-80` at 120 digits) is
/// ambiguous: not cancelled, not within the constants' own uncertainty,
/// but within what constants imprecise at the check tolerance could leave.
#[test]
fn a_numerically_zero_constant_on_a_divergent_weight_is_accepted() -> Result<()> {
    let eta = symbol!("projection_divergence_tests::eta");
    let p = Precision::decimal(120)?;
    // y0 = c0 eta + c1 with c = (1, c1); weight 1/eta on y0.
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
    let weights = [Atom::num(1) / Atom::var(eta), Atom::new()];
    let project = |constants: &[C], reference: Option<&[C]>| {
        project_limit_terms(
            &basis,
            constants,
            reference,
            &weights,
            symbol!("projection_divergence_tests::eps"),
            eta,
            &ahash::HashMap::default(),
            50,
            None,
        )
    };
    // Rounding at the working precision: 2^(8 - bits).
    let rounding = C::new(p.powi(&p.i(2), 8 - i64::from(p.bits)).re, p.real(0));
    let projected = project(&[p.i(1), rounding.clone()], None)?;
    assert!(
        projected.divergences.is_empty(),
        "{:?}",
        projected.divergences
    );
    assert!(p.close(&projected.value, &p.i(1), 100));
    // A constant that changed by as much under truncation is within its
    // own uncertainty.
    let tiny = C::new(p.tolerance(80), p.real(0));
    let truncated = [p.i(1), p.zero()];
    let projected = project(&[p.i(1), tiny.clone()], Some(&truncated))?;
    assert!(
        projected.divergences.is_empty(),
        "{:?}",
        projected.divergences
    );
    // Without that evidence, 10^-80 is ambiguous.
    let projected = project(&[p.i(1), tiny.clone()], None)?;
    assert_eq!(projected.divergences.len(), 1);
    let ambiguous = &projected.divergences[0];
    assert!(ambiguous.ambiguous, "{ambiguous:?}");
    assert!((ambiguous.amplitude_digits + 80.0).abs() < 1e-6);
    assert_eq!(ambiguous.bucket, (Rational::from(-1), 0));
    // The same divergent amplitude on its own is a genuine divergence.
    let alone = project(&[p.zero(), tiny], None)?;
    assert_eq!(alone.divergences.len(), 1);
    assert!(!alone.divergences[0].ambiguous);
    Ok(())
}

/// Two constant masters with amplitudes `(10^-100, 1)` and weights
/// `(1/eta, 1)`: at 50 check digits the pole `10^-100/eta` is below the
/// tolerance relative to the unit constant, but nothing cancelled it and
/// at 150 digits it is far above the constants' rounding. It is never
/// returned as the finite value `1`.
#[test]
fn a_lone_tiny_divergent_constant_beside_a_larger_one_is_not_discarded() -> Result<()> {
    let eta = symbol!("projection_divergence_tests::eta");
    let p = Precision::decimal(150)?;
    let identity = |i: usize| FrobeniusColumn {
        exponent: Atom::num(0),
        coefficients: vec![
            vec![(0..2).map(|j| p.i(i64::from(i == j))).collect()],
            vec![vec![p.zero(), p.zero()]],
        ],
    };
    let basis = FrobeniusBasis {
        precision: p,
        columns: vec![identity(0), identity(1)],
    };
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [C::new(p.tolerance(100), p.real(0)), p.i(1)];
    let projected = project_limit_terms(
        &basis,
        &constants,
        Some(&constants),
        &weights,
        symbol!("projection_divergence_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
        None,
    )?;
    assert_eq!(projected.divergences.len(), 1);
    let divergence = &projected.divergences[0];
    assert!(divergence.ambiguous, "{divergence:?}");
    assert!(divergence.cancelled_digits < 1.0);
    // The same basis at more bits leaves the bucket where it was: a tiny
    // constant is not the basis's rounding.
    let fine_precision = Precision::decimal(300)?;
    let fine = FrobeniusBasis {
        precision: fine_precision,
        columns: vec![
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![
                    vec![vec![fine_precision.i(1), fine_precision.zero()]],
                    vec![vec![fine_precision.zero(), fine_precision.zero()]],
                ],
            },
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![
                    vec![vec![fine_precision.zero(), fine_precision.i(1)]],
                    vec![vec![fine_precision.zero(), fine_precision.zero()]],
                ],
            },
        ],
    };
    let refine = || -> Result<&FrobeniusBasis> { Ok(&fine) };
    let refined = project_limit_terms(
        &basis,
        &constants,
        Some(&constants),
        &weights,
        symbol!("projection_divergence_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
        Some(&refine),
    )?;
    assert!(
        refined.divergences.len() == 1 && refined.divergences[0].ambiguous,
        "{:?}",
        refined.divergences
    );
    // The sealed wrapper has no retry: an accuracy failure, not `1`.
    let sealed = project_limit_at_digits(
        &basis,
        &constants,
        &weights,
        symbol!("projection_divergence_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
    );
    assert!(matches!(sealed, Err(Error::Accuracy(_))), "{sealed:?}");
    Ok(())
}

/// An analytically zero endpoint basis entry is left at the rounding of the
/// recurrence and transformation that built it (`S 2^-bits` for summands of
/// size `S`). On a divergent weight it looks like a pole of a large constant,
/// beyond what noise in the constants could leave. On the same basis at more
/// bits it shrinks, and the projection accepts it as zero; an entry that does
/// not shrink stays a divergence.
#[test]
fn rounding_level_basis_entries_on_divergent_weights_shrink_on_a_refined_basis() -> Result<()> {
    let eta = symbol!("projection_refined_tests::eta");
    let basis_at = |p: Precision, entry: C| FrobeniusBasis {
        precision: p,
        columns: vec![
            FrobeniusColumn {
                exponent: Atom::num(-1),
                coefficients: vec![
                    vec![vec![p.zero(), p.zero()]],
                    vec![vec![entry, p.i(3)]],
                    vec![vec![p.zero(), p.i(7)]],
                ],
            },
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.zero(), p.i(1)]], vec![vec![p.zero(), p.zero()]]],
            },
        ],
    };
    // Summands of size 10^8 cancelled to their rounding.
    let rounding = |p: Precision| {
        C::new(
            p.powi(&p.i(2), -i64::from(p.bits)).re * p.powi(&p.i(10), 8).re,
            p.real(0),
        )
    };
    let p = Precision::decimal(150)?;
    let basis = basis_at(p, rounding(p));
    // Component 0 with weight 1/eta: the column's order-1 entry lands at
    // eta^-1, its order-2 entry at eta^0.
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [C::new(p.powi(&p.i(10), 7).re, p.real(0)), p.i(1)];
    let project = |refined: Option<RefinedBasis<'_>>| {
        project_limit_terms(
            &basis,
            &constants,
            Some(&constants),
            &weights,
            symbol!("projection_refined_tests::eps"),
            eta,
            &ahash::HashMap::default(),
            50,
            refined,
        )
    };
    let coarse = project(None)?;
    assert_eq!(coarse.divergences.len(), 1);
    let divergence = &coarse.divergences[0];
    assert!(!divergence.ambiguous, "{divergence:?}");
    let fine_precision = Precision::decimal(250)?;
    let fine = basis_at(fine_precision, rounding(fine_precision));
    let refine = || -> Result<&FrobeniusBasis> { Ok(&fine) };
    let refined = project(Some(&refine))?;
    assert!(refined.divergences.is_empty(), "{:?}", refined.divergences);
    // Finite part: 3 c_0 from the order-1 entry of component 1, plus c_1.
    assert!(p.close(&refined.value, &p.i(30_000_001), 100));
    // A genuine tiny entry is the same at every precision: still divergent.
    let genuine = basis_at(
        fine_precision,
        C::new(rounding(p).re, fine_precision.real(0)),
    );
    let refine = || -> Result<&FrobeniusBasis> { Ok(&genuine) };
    let persistent = project(Some(&refine))?;
    assert!(
        persistent
            .divergences
            .iter()
            .any(|d| d.bucket.0 == Rational::from(-1))
    );
    Ok(())
}

/// Every failing divergent bucket of a target is reported, so an earlier
/// ambiguous bucket at a deeper pole never hides a later genuine pole.
#[test]
fn all_divergent_buckets_of_a_target_are_reported() -> Result<()> {
    let eta = symbol!("projection_multi_bucket_tests::eta");
    let p = Precision::decimal(150)?;
    let z = Atom::var(eta);
    // Component 0 has constant 10^-80 with weight 1/eta^2 (ambiguous at 50
    // check digits alongside unit constant 1); component 1 has constant 1
    // with weight 1/eta (genuine O(1) pole).
    let basis = FrobeniusBasis {
        precision: p,
        columns: vec![
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![
                    vec![vec![p.i(1), p.zero()]],
                    vec![vec![p.zero(), p.zero()]],
                    vec![vec![p.zero(), p.zero()]],
                ],
            },
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![
                    vec![vec![p.zero(), p.i(1)]],
                    vec![vec![p.zero(), p.i(5)]],
                    vec![vec![p.zero(), p.zero()]],
                ],
            },
        ],
    };
    let weights = [Atom::num(1) / z.pow(2), Atom::num(1) / &z];
    let constants = [C::new(p.tolerance(80), p.real(0)), p.i(1)];
    let projected = project_limit_terms(
        &basis,
        &constants,
        Some(&constants),
        &weights,
        symbol!("projection_multi_bucket_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
        None,
    )?;
    assert_eq!(
        projected.divergences.len(),
        2,
        "{:?}",
        projected.divergences
    );
    assert_eq!(projected.divergences[0].bucket, (Rational::from(-2), 0));
    assert!(projected.divergences[0].ambiguous);
    assert_eq!(projected.divergences[1].bucket, (Rational::from(-1), 0));
    assert!(!projected.divergences[1].ambiguous);
    let err = project_limit_at_digits(
        &basis,
        &constants,
        &weights,
        symbol!("projection_multi_bucket_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
    )
    .expect_err("genuine pole must fail");
    assert!(
        err.to_string().contains("uncancelled") && err.to_string().contains("-1"),
        "{err}"
    );
    Ok(())
}

/// The refined-basis shrink acceptance is capped by the check ceiling
/// `tol * max(scale, 1)`: a coarse bucket above the ceiling is never
/// accepted even if it shrinks on a higher-precision basis.
#[test]
fn refined_basis_does_not_accept_a_bucket_above_the_check_ceiling() -> Result<()> {
    let eta = symbol!("projection_refined_ceiling_tests::eta");
    let basis_at = |p: Precision, entry: C| FrobeniusBasis {
        precision: p,
        columns: vec![
            FrobeniusColumn {
                exponent: Atom::num(-1),
                coefficients: vec![
                    vec![vec![p.zero(), p.zero()]],
                    vec![vec![entry, p.i(1)]],
                    vec![vec![p.zero(), p.zero()]],
                ],
            },
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.zero(), p.i(1)]], vec![vec![p.zero(), p.zero()]]],
            },
        ],
    };
    let p = Precision::decimal(150)?;
    let fine_precision = Precision::decimal(250)?;
    // At 50 check digits with finite scale ~ 2, ceiling is ~ 2e-50.
    // A coarse bucket of 1e-40 exceeds the ceiling even though the refined
    // basis shrinks it to 1e-100 (well below 2^-(extra/2) * 1e-40).
    let basis = basis_at(p, C::new(p.tolerance(40), p.real(0)));
    let fine = basis_at(
        fine_precision,
        C::new(fine_precision.tolerance(100), fine_precision.real(0)),
    );
    let refine = || -> Result<&FrobeniusBasis> { Ok(&fine) };
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [p.i(1), p.i(1)];
    let projected = project_limit_terms(
        &basis,
        &constants,
        Some(&constants),
        &weights,
        symbol!("projection_refined_ceiling_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
        Some(&refine),
    )?;
    assert_eq!(
        projected.divergences.len(),
        1,
        "{:?}",
        projected.divergences
    );
    assert!(!projected.divergences[0].ambiguous);
    assert_eq!(projected.divergences[0].bucket, (Rational::from(-1), 0));
    Ok(())
}
