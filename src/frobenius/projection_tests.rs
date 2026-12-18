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
    let refine = |_: u32| -> Result<&FrobeniusBasis> { Ok(&fine) };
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
    let refine = |_: u32| -> Result<&FrobeniusBasis> { Ok(&fine) };
    let refined = project(Some(&refine))?;
    assert!(refined.divergences.is_empty(), "{:?}", refined.divergences);
    // Finite part: 3 c_0 from the order-1 entry of component 1, plus c_1.
    assert!(p.close(&refined.value, &p.i(30_000_001), 100));
    // A genuine tiny entry is the same at every precision: still divergent.
    let genuine = basis_at(
        fine_precision,
        C::new(rounding(p).re, fine_precision.real(0)),
    );
    let refine = |_: u32| -> Result<&FrobeniusBasis> { Ok(&genuine) };
    let persistent = project(Some(&refine))?;
    assert!(
        persistent
            .divergences
            .iter()
            .any(|d| d.bucket.0 == Rational::from(-1))
    );
    Ok(())
}

/// The fixed-width sums can leave an analytically zero entry far below its
/// precision's rounding (D2603's 36-master boundary flow: 1.36e-312 at 518
/// bits, 3.66e-235 at 777). The first refinement then grows the bucket, and
/// it is judged between the two refinements: zero if it shrank by at least
/// half the bits added between them. An entry the second refinement leaves
/// as it was stays a divergence, and so does one with no second refinement
/// or one the first did not double.
#[test]
fn a_rounding_below_its_precision_is_judged_between_two_refinements() -> Result<()> {
    let eta = symbol!("projection_twice_refined_tests::eta");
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
    // Summands of size 10^8 cancelled to `2^-bits` of them.
    let rounding = |p: Precision, bits: u32| {
        C::new(
            p.powi(&p.i(2), -i64::from(bits)).re * p.powi(&p.i(10), 8).re,
            p.real(0),
        )
    };
    let p = Precision::decimal(150)?;
    // At `p`, the square of its rounding; at each refinement, its own.
    let basis = basis_at(p, rounding(p, 2 * p.bits));
    let first = Precision {
        bits: p.bits + p.bits / 2,
    };
    let second = Precision {
        bits: p.bits + 2 * (p.bits / 2),
    };
    let once = basis_at(first, rounding(first, first.bits));
    let twice = basis_at(second, rounding(second, second.bits));
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [C::new(p.powi(&p.i(10), 7).re, p.real(0)), p.i(1)];
    let project = |refined: Option<RefinedBasis<'_>>| {
        project_limit_terms(
            &basis,
            &constants,
            Some(&constants),
            &weights,
            symbol!("projection_twice_refined_tests::eps"),
            eta,
            &ahash::HashMap::default(),
            50,
            refined,
        )
    };
    let divergent = |limit: &ProjectedLimit| {
        limit
            .divergences
            .iter()
            .any(|d| d.bucket.0 == Rational::from(-1))
    };
    // The first refinement alone (asked again for the second): the bucket
    // grew, and stays a divergence.
    let asked = std::cell::RefCell::new(Vec::new());
    let first_only = |level: u32| -> Result<&FrobeniusBasis> {
        asked.borrow_mut().push(level);
        Ok(&once)
    };
    assert!(divergent(&project(Some(&first_only))?));
    assert_eq!(*asked.borrow(), vec![1, 2]);
    // Both refinements: it shrank by 257 bits between them, zero.
    let both = |level: u32| -> Result<&FrobeniusBasis> { Ok(if level == 1 { &once } else { &twice }) };
    let refined = project(Some(&both))?;
    assert!(refined.divergences.is_empty(), "{:?}", refined.divergences);
    assert!(p.close(&refined.value, &p.i(30_000_001), 100));
    // A second refinement that leaves it as it was: still divergent.
    let steady = basis_at(second, C::new(rounding(first, first.bits).re, second.real(0)));
    let unchanged = |level: u32| -> Result<&FrobeniusBasis> { Ok(if level == 1 { &once } else { &steady }) };
    assert!(divergent(&project(Some(&unchanged))?));
    // One the first refinement left within a factor of two (half as large
    // again) never asks for the second, and stays divergent.
    let asked = std::cell::RefCell::new(Vec::new());
    let grown = basis_at(
        first,
        C::new(rounding(p, 2 * p.bits).re * first.real(3) / first.real(2), first.real(0)),
    );
    let little = |level: u32| -> Result<&FrobeniusBasis> {
        asked.borrow_mut().push(level);
        Ok(&grown)
    };
    assert!(divergent(&project(Some(&little))?));
    assert_eq!(*asked.borrow(), vec![1]);
    // A bucket the first refinement settles never asks for the second.
    let asked = std::cell::RefCell::new(Vec::new());
    let settled = basis_at(second, rounding(second, second.bits));
    let coarse = basis_at(p, rounding(p, p.bits));
    let single = |level: u32| -> Result<&FrobeniusBasis> {
        asked.borrow_mut().push(level);
        Ok(&settled)
    };
    let projected = project_limit_terms(
        &coarse,
        &constants,
        Some(&constants),
        &weights,
        symbol!("projection_twice_refined_tests::eps"),
        eta,
        &ahash::HashMap::default(),
        50,
        Some(&single),
    )?;
    assert!(projected.divergences.is_empty(), "{:?}", projected.divergences);
    assert_eq!(*asked.borrow(), vec![1]);
    Ok(())
}

/// D2603's 109-master single-mass flow: an analytically zero entry at about
/// the cube of its precision's rounding (1.5e-458 at 518 bits) that the
/// first refinement shrank by 60 bits, not the half of its added bits the
/// check asks (9.0e-477 at 777 on the fixed-width sums). A bucket the first
/// refinement changed by more than a factor of two either way is judged
/// between the two refinements: zero if it shrank by at least half the bits
/// added between them, a divergence if the second left it as it was. One
/// the first refinement left within a factor of two never asks for the
/// second.
#[test]
fn a_bucket_the_first_refinement_shrank_too_little_is_judged_between_two_refinements() -> Result<()> {
    let eta = symbol!("projection_partly_refined_tests::eta");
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
    // Summands of size 10^8 cancelled to `2^-bits` of them.
    let rounding = |p: Precision, bits: u32| {
        C::new(
            p.powi(&p.i(2), -i64::from(bits)).re * p.powi(&p.i(10), 8).re,
            p.real(0),
        )
    };
    let p = Precision::decimal(150)?;
    let first = Precision {
        bits: p.bits + p.bits / 2,
    };
    let second = Precision {
        bits: p.bits + 2 * (p.bits / 2),
    };
    // At `p`, the cube of its rounding; 60 bits less on the first
    // refinement, the square of its rounding on the second.
    let basis = basis_at(p, rounding(p, 3 * p.bits));
    let once = basis_at(first, rounding(first, 3 * p.bits + 60));
    let twice = basis_at(second, rounding(second, 2 * second.bits));
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [C::new(p.powi(&p.i(10), 7).re, p.real(0)), p.i(1)];
    let project = |refined: Option<RefinedBasis<'_>>| {
        project_limit_terms(
            &basis,
            &constants,
            Some(&constants),
            &weights,
            symbol!("projection_partly_refined_tests::eps"),
            eta,
            &ahash::HashMap::default(),
            50,
            refined,
        )
    };
    let divergent = |limit: &ProjectedLimit| {
        limit
            .divergences
            .iter()
            .any(|d| d.bucket.0 == Rational::from(-1))
    };
    // The first refinement alone: 60 bits are not half of its added bits.
    let asked = std::cell::RefCell::new(Vec::new());
    let first_only = |level: u32| -> Result<&FrobeniusBasis> {
        asked.borrow_mut().push(level);
        Ok(&once)
    };
    assert!(divergent(&project(Some(&first_only))?));
    assert_eq!(*asked.borrow(), vec![1, 2]);
    // Both refinements: it shrank by far more than half the bits between them.
    let asked = std::cell::RefCell::new(Vec::new());
    let both = |level: u32| -> Result<&FrobeniusBasis> {
        asked.borrow_mut().push(level);
        Ok(if level == 1 { &once } else { &twice })
    };
    let refined = project(Some(&both))?;
    assert!(refined.divergences.is_empty(), "{:?}", refined.divergences);
    assert!(p.close(&refined.value, &p.i(30_000_001), 100));
    assert_eq!(*asked.borrow(), vec![1, 2]);
    // A second refinement that leaves it as it was: still divergent.
    let steady = basis_at(second, rounding(second, 3 * p.bits + 60));
    let unchanged = |level: u32| -> Result<&FrobeniusBasis> { Ok(if level == 1 { &once } else { &steady }) };
    assert!(divergent(&project(Some(&unchanged))?));
    // One the first refinement shrank by less than a factor of two (by a
    // third) never asks for the second, and stays divergent.
    let asked = std::cell::RefCell::new(Vec::new());
    let little = basis_at(
        first,
        C::new(rounding(first, 3 * p.bits).re * first.real(2) / first.real(3), first.real(0)),
    );
    let slight = |level: u32| -> Result<&FrobeniusBasis> {
        asked.borrow_mut().push(level);
        Ok(if level == 1 { &little } else { &twice })
    };
    assert!(divergent(&project(Some(&slight))?));
    assert_eq!(*asked.borrow(), vec![1]);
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
    let refine = |_: u32| -> Result<&FrobeniusBasis> { Ok(&fine) };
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

/// `y0 = c0 eta + c1 f` on the weight `1/eta`: the finite part is `c0`
/// and the `eta^-1` bucket is `c1 f`.
fn zero_constant_basis(p: Precision, f: i64) -> FrobeniusBasis {
    FrobeniusBasis {
        precision: p,
        columns: vec![
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.zero(), p.zero()]], vec![vec![p.i(1), p.zero()]]],
            },
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.i(f), p.zero()]], vec![vec![p.zero(), p.zero()]]],
            },
        ],
    }
}

/// Endpoint constants matched from values accurate to the evaluation's
/// working precision (not to its arithmetic precision) carry that accuracy:
/// an analytically zero constant below it is zero, one above it stays
/// ambiguous with a retry sized from the accuracy, and the same tiny
/// amplitude alone is still a genuine divergence.
#[test]
fn a_constant_below_the_accuracy_target_is_zero_and_above_it_stays_ambiguous() -> Result<()> {
    let eta = symbol!("projection_accuracy_tests::eta");
    let eps = symbol!("projection_accuracy_tests::eps");
    let p = Precision::decimal(150)?;
    let accuracy = Precision::decimal(60)?.bits;
    let basis = zero_constant_basis(p, 1);
    let weights = [Atom::num(1) / Atom::var(eta), Atom::new()];
    let project = |constants: &[C], accuracy: Option<u32>| {
        project_limit_terms_at_accuracy(
            &basis,
            constants,
            None,
            &weights,
            eps,
            eta,
            &ahash::HashMap::default(),
            50,
            None,
            accuracy,
        )
    };
    let below = C::new(p.tolerance(80), p.real(0));
    // Exact constants: 10^-80 is far above the 150-digit rounding.
    let exact = project(&[p.i(1), below.clone()], None)?;
    assert!(exact.divergences.len() == 1 && exact.divergences[0].ambiguous);
    // An accuracy at or above the basis precision changes nothing.
    let same = project(&[p.i(1), below.clone()], Some(p.bits + 100))?;
    assert!(same.divergences.len() == 1 && same.divergences[0].ambiguous);
    // At a 60-digit working precision, 10^-80 cannot be told from zero.
    let accepted = project(&[p.i(1), below.clone()], Some(accuracy))?;
    assert!(
        accepted.divergences.is_empty(),
        "{:?}",
        accepted.divergences
    );
    assert!(p.close(&accepted.value, &p.i(1), 100));
    // 10^-55 is above the working precision: still ambiguous, and its retry
    // asks for the digits above the target, not for the check digits.
    let above = C::new(p.tolerance(55), p.real(0));
    let ambiguous = project(&[p.i(1), above.clone()], Some(accuracy))?;
    assert!(ambiguous.divergences.len() == 1 && ambiguous.divergences[0].ambiguous);
    let excess = ambiguous.divergences[0].excess_digits;
    assert!(excess > 3.0 && excess < 8.0, "{excess}");
    let arithmetic = project(&[p.i(1), above], None)?;
    assert!(arithmetic.divergences[0].excess_digits > 49.0);
    // The same tiny amplitude as the only constant is a genuine divergence.
    let alone = project(&[p.zero(), below], Some(accuracy))?;
    assert!(alone.divergences.len() == 1 && !alone.divergences[0].ambiguous);
    Ok(())
}

/// The working precision never discards a tiny divergent weight on a nonzero
/// constant (`10^-100/eta` on `y = 1`), keeps `(10^-100, 1)` on
/// `(1/eta, 1)` ambiguous whenever the target resolves `10^-100`, and is
/// capped at the check ceiling.
#[test]
fn the_accuracy_target_keeps_tiny_weights_and_resolvable_constants_divergent() -> Result<()> {
    let eta = symbol!("projection_accuracy_tests::eta");
    let eps = symbol!("projection_accuracy_tests::eps");
    let p = Precision::decimal(150)?;
    // A tiny weight: its own uncertainty scales with the weight.
    let single = FrobeniusBasis {
        precision: p,
        columns: vec![FrobeniusColumn {
            exponent: Atom::num(0),
            coefficients: vec![vec![vec![p.i(1)]], vec![vec![p.zero()]]],
        }],
    };
    let tiny_weight =
        Atom::num(Rational::from((Integer::one(), Integer::from(10).pow(100)))) / Atom::var(eta);
    for digits in [20, 60, 120] {
        let projected = project_limit_terms_at_accuracy(
            &single,
            &[p.i(1)],
            None,
            std::slice::from_ref(&tiny_weight),
            eps,
            eta,
            &ahash::HashMap::default(),
            50,
            None,
            Some(Precision::decimal(digits)?.bits),
        )?;
        assert_eq!(projected.divergences.len(), 1);
        assert!(!projected.divergences[0].ambiguous);
        assert!(projected.divergences[0].cancelled_digits < 1.0);
    }
    // A lone tiny constant beside a larger one.
    let identity = |i: usize| FrobeniusColumn {
        exponent: Atom::num(0),
        coefficients: vec![
            vec![(0..2).map(|j| p.i(i64::from(i == j))).collect()],
            vec![vec![p.zero(), p.zero()]],
        ],
    };
    let pair = FrobeniusBasis {
        precision: p,
        columns: vec![identity(0), identity(1)],
    };
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [C::new(p.tolerance(100), p.real(0)), p.i(1)];
    let project = |accuracy: u32| {
        project_limit_terms_at_accuracy(
            &pair,
            &constants,
            Some(&constants),
            &weights,
            eps,
            eta,
            &ahash::HashMap::default(),
            50,
            None,
            Some(accuracy),
        )
    };
    for digits in [102, 120] {
        let resolved = project(Precision::decimal(digits)?.bits)?;
        assert!(resolved.divergences.len() == 1 && resolved.divergences[0].ambiguous);
        assert!(resolved.divergences[0].cancelled_digits < 1.0);
    }
    // At 98 digits, 10^-100 is just below the working precision.
    assert!(
        project(Precision::decimal(98)?.bits)?
            .divergences
            .is_empty()
    );
    // An evaluation accurate to 60 digits cannot resolve 10^-100; its
    // finite value 1 is the same whether that constant is 0 or 10^-100.
    let unresolved = project(Precision::decimal(60)?.bits)?;
    assert!(
        unresolved.divergences.is_empty(),
        "{:?}",
        unresolved.divergences
    );
    assert!(p.close(&unresolved.value, &p.i(1), 100));
    // A coarse target is capped at the ceiling: 10^-45 at 50 check digits
    // is above it and remains a definite divergence.
    let coarse = project_limit_terms_at_accuracy(
        &zero_constant_basis(p, 1),
        &[p.i(1), C::new(p.tolerance(45), p.real(0))],
        None,
        &[Atom::num(1) / Atom::var(eta), Atom::new()],
        eps,
        eta,
        &ahash::HashMap::default(),
        50,
        None,
        Some(Precision::decimal(10)?.bits),
    )?;
    assert!(coarse.divergences.len() == 1 && !coarse.divergences[0].ambiguous);
    Ok(())
}

/// D144 at `da02de85` (sector protocol, first fit grid): 124 working
/// digits, 160 arithmetic guard digits, 85 check digits. An analytically
/// zero endpoint constant left at `~10^-131` of the largest one, on a
/// pole factor of `7.4 10^5`, gives a `~10^-125` bucket that no arithmetic
/// retry shrinks. Judged by the arithmetic rounding it was ambiguous with
/// an 85-digit excess; judged by the working precision it is zero.
#[test]
fn an_analytically_zero_constant_at_the_transport_accuracy_is_zero() -> Result<()> {
    let eta = symbol!("projection_accuracy_tests::eta");
    let eps = symbol!("projection_accuracy_tests::eps");
    let p = Precision::decimal(124 + 160)?;
    let accuracy = Precision::decimal(124)?.bits;
    let check_digits = accuracy / 5;
    assert_eq!(check_digits, 85);
    let basis = zero_constant_basis(p, 740_000);
    let weights = [Atom::num(1) / Atom::var(eta), Atom::new()];
    let constants = [p.i(1), C::new(p.tolerance(131), p.real(0))];
    let project = |accuracy: Option<u32>| {
        project_limit_terms_at_accuracy(
            &basis,
            &constants,
            Some(&constants),
            &weights,
            eps,
            eta,
            &ahash::HashMap::default(),
            check_digits,
            None,
            accuracy,
        )
    };
    let before = project(None)?;
    assert!(before.divergences.len() == 1 && before.divergences[0].ambiguous);
    assert!(before.divergences[0].excess_digits > 84.0);
    let after = project(Some(accuracy))?;
    assert!(after.divergences.is_empty(), "{:?}", after.divergences);
    assert!(p.close(&after.value, &p.i(1), 120));
    Ok(())
}

/// The basis of the refined-check tests below: the column of exponent -1
/// puts `entry` (component 0, order 1, logarithm power 0) and `log` (the
/// same at logarithm power 1, when given) into the `eta^-1` buckets of the
/// weight `1/eta`.
fn refined_check_basis(p: Precision, entry: C, log: Option<C>) -> FrobeniusBasis {
    let mut order_one = vec![vec![entry, p.i(3)]];
    if let Some(log) = log {
        order_one.push(vec![log, p.zero()]);
    }
    FrobeniusBasis {
        precision: p,
        columns: vec![
            FrobeniusColumn {
                exponent: Atom::num(-1),
                coefficients: vec![vec![vec![p.zero(), p.zero()]], order_one, vec![vec![p.zero(), p.i(7)]]],
            },
            FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.zero(), p.i(1)]], vec![vec![p.zero(), p.zero()]]],
            },
        ],
    }
}

/// `2^-bits` of summands of size 10^8 at `p`.
fn refined_check_rounding(p: Precision, bits: u32) -> C {
    C::new(p.powi(&p.i(2), -i64::from(bits)).re * p.powi(&p.i(10), 8).re, p.real(0))
}

/// Review E9 L3 (a): the second refinement is built only for a bucket the
/// first left within the check ceiling. One the first refinement lifted
/// above it (by more than a factor of two) is a divergence at once; one it
/// grew as much within the ceiling asks for the second refinement.
#[test]
fn a_bucket_the_first_refinement_lifts_above_the_ceiling_never_asks_for_the_second() -> Result<()> {
    let eta = symbol!("projection_refined_gate_tests::eta");
    let eps = symbol!("projection_refined_gate_tests::eps");
    let p = Precision::decimal(150)?;
    let first = Precision { bits: p.bits + p.bits / 2 };
    let second = Precision { bits: p.bits + 2 * (p.bits / 2) };
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [C::new(p.powi(&p.i(10), 7).re, p.real(0)), p.i(1)];
    let small = |q: Precision, exponent: i64| C::new(q.powi(&q.i(10), exponent).re, q.real(0));
    // At `p` the bucket is 10^7 10^-60 = 10^-53, within the ceiling of about
    // 3 10^-43 (50 check digits of the finite part's scale, 3 10^7).
    let basis = refined_check_basis(p, small(p, -60), None);
    // The second refinement would settle it.
    let settled = refined_check_basis(second, small(second, -300), None);
    let divergent = |limit: &ProjectedLimit| limit.divergences.iter().any(|d| d.bucket == (Rational::from(-1), 0));
    for (exponent, above) in [(-40, true), (-56, false)] {
        // The first refinement grows it to 10^7 10^exponent: 10^-33 is
        // above the ceiling, 10^-49 within it; both by more than two.
        let grown = refined_check_basis(first, small(first, exponent), None);
        let asked = std::cell::RefCell::new(Vec::new());
        let refine = |level: u32| -> Result<&FrobeniusBasis> {
            asked.borrow_mut().push(level);
            Ok(if level == 1 { &grown } else { &settled })
        };
        let projected = project_limit_terms(
            &basis,
            &constants,
            Some(&constants),
            &weights,
            eps,
            eta,
            &ahash::HashMap::default(),
            50,
            Some(&refine),
        )?;
        if above {
            assert!(divergent(&projected), "{:?}", projected.divergences);
            assert_eq!(*asked.borrow(), vec![1], "never asks for the second refinement");
        } else {
            // Within the ceiling the shrink is judged between the two
            // refinements, and the second settles it.
            assert!(projected.divergences.is_empty(), "{:?}", projected.divergences);
            assert_eq!(*asked.borrow(), vec![1, 2]);
        }
    }
    Ok(())
}

/// Review E9 L3 (b): a genuine entry `V` below the rounding of the basis at
/// `p` (which shows its rounding there, about `2^-p` of its summands) is
/// resolved by the first refinement (`F ~ V`), which changes the bucket by
/// far more than a factor of two without shrinking it by half its added
/// bits; the second refinement resolves it again (`G ~ V`), so it did not
/// shrink between the two refinements and stays a divergence.
#[test]
fn a_genuine_entry_below_the_rounding_at_p_stays_a_divergence_on_two_refinements() -> Result<()> {
    let eta = symbol!("projection_refined_genuine_tests::eta");
    let eps = symbol!("projection_refined_genuine_tests::eps");
    let p = Precision::decimal(150)?;
    let first = Precision { bits: p.bits + p.bits / 2 };
    let second = Precision { bits: p.bits + 2 * (p.bits / 2) };
    // `V = 2^-(p + 100)` of the summands: below the rounding at `p`, above
    // that of either refinement.
    let genuine = |q: Precision| refined_check_rounding(q, p.bits + 100);
    let basis = refined_check_basis(p, refined_check_rounding(p, p.bits), None);
    let once = refined_check_basis(first, genuine(first), None);
    let twice = refined_check_basis(
        second,
        C::new(genuine(second).re * (second.real(1) + second.powi(&second.i(2), -200).re), second.real(0)),
        None,
    );
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [C::new(p.powi(&p.i(10), 7).re, p.real(0)), p.i(1)];
    let asked = std::cell::RefCell::new(Vec::new());
    let refine = |level: u32| -> Result<&FrobeniusBasis> {
        asked.borrow_mut().push(level);
        Ok(if level == 1 { &once } else { &twice })
    };
    let projected = project_limit_terms(
        &basis,
        &constants,
        Some(&constants),
        &weights,
        eps,
        eta,
        &ahash::HashMap::default(),
        50,
        Some(&refine),
    )?;
    assert!(
        projected.divergences.iter().any(|d| d.bucket == (Rational::from(-1), 0)),
        "{:?}",
        projected.divergences
    );
    assert_eq!(*asked.borrow(), vec![1, 2]);
    // An analytically zero entry, at each basis's own rounding, is accepted
    // on the same two refinements' judgement of its shrink.
    let zero_once = refined_check_basis(first, refined_check_rounding(first, p.bits + 100), None);
    let zero_twice = refined_check_basis(second, refined_check_rounding(second, second.bits + 100), None);
    let zero = |level: u32| -> Result<&FrobeniusBasis> { Ok(if level == 1 { &zero_once } else { &zero_twice }) };
    let accepted = project_limit_terms(
        &basis,
        &constants,
        Some(&constants),
        &weights,
        eps,
        eta,
        &ahash::HashMap::default(),
        50,
        Some(&zero),
    )?;
    assert!(accepted.divergences.is_empty(), "{:?}", accepted.divergences);
    Ok(())
}

/// Review E9 L1: a refined basis is compared bucket by bucket only if it has
/// the structure of the basis (its columns' exponents and components); one
/// of another structure settles no bucket. The same entries on a refined
/// basis of the same structure that shrank are accepted, and so is a bucket
/// whose only entry sits in a trailing logarithm row the refined basis
/// trimmed (the recurrence trims one only once it is certified zero).
#[test]
fn a_refined_basis_of_another_structure_never_settles_a_bucket() -> Result<()> {
    let eta = symbol!("projection_refined_structure_tests::eta");
    let eps = symbol!("projection_refined_structure_tests::eps");
    let p = Precision::decimal(150)?;
    let fine = Precision::decimal(250)?;
    let weights = [Atom::num(1) / Atom::var(eta), Atom::num(1)];
    let constants = [C::new(p.powi(&p.i(10), 7).re, p.real(0)), p.i(1)];
    let project = |basis: &FrobeniusBasis, refined: &FrobeniusBasis| {
        let refine = |_: u32| -> Result<&FrobeniusBasis> { Ok(refined) };
        project_limit_terms(
            basis,
            &constants,
            Some(&constants),
            &weights,
            eps,
            eta,
            &ahash::HashMap::default(),
            50,
            Some(&refine),
        )
    };
    let at = |power: i64, log: usize| (Rational::from(power), log);
    // A rounding-level entry at logarithm power 1 (and none at power 0).
    let basis = refined_check_basis(p, p.zero(), Some(refined_check_rounding(p, p.bits)));
    let coarse = project(&basis, &basis)?;
    assert!(coarse.divergences.iter().any(|d| d.bucket == at(-1, 1)), "{:?}", coarse.divergences);
    // Shrunk on a refined basis of the same structure: zero.
    let shrunk = refined_check_basis(fine, fine.zero(), Some(refined_check_rounding(fine, fine.bits)));
    let settled = project(&basis, &shrunk)?;
    assert!(settled.divergences.is_empty(), "{:?}", settled.divergences);
    // A refined basis that trimmed that logarithm row as certified zero: the
    // bucket has no term there, an exact zero.
    let without = refined_check_basis(fine, fine.zero(), None);
    let trimmed = project(&basis, &without)?;
    assert!(trimmed.divergences.is_empty(), "{:?}", trimmed.divergences);
    // ... but not when it also has entries of other components.
    let mut trimmed_unlike = without.clone();
    trimmed_unlike.columns[0].coefficients[1][0].pop();
    let unlike_trimmed = project(&basis, &trimmed_unlike)?;
    assert!(unlike_trimmed.divergences.iter().any(|d| d.bucket == at(-1, 1)), "{:?}", unlike_trimmed.divergences);
    // A refined basis whose entries have other components: not compared.
    let mut other = shrunk.clone();
    other.columns[0].coefficients[1][1].pop();
    let unlike = project(&basis, &other)?;
    assert!(unlike.divergences.iter().any(|d| d.bucket == at(-1, 1)), "{:?}", unlike.divergences);
    // ... and one whose columns have other exponents.
    let mut shifted = shrunk.clone();
    shifted.columns[1].exponent = Atom::num(1);
    let moved = project(&basis, &shifted)?;
    assert!(moved.divergences.iter().any(|d| d.bucket == at(-1, 1)), "{:?}", moved.divergences);
    Ok(())
}
