//! Contract tests 1-7 and the supporting rules, ported to the v2 API
//! (complete inventory, one joint system, per-operation boxes, exact tolerance).

use super::support;
use crate::endpoint_cert::*;
use support::*;

/// Two columns `eta^-1` with series order 1 (the `k = 1` term is the finite part).
fn two_pole_inventory() -> ExpectedInventory {
    inventory(vec![col("c0", "-1", 0, 1), col("c1", "-1", 0, 1)])
}

// ---------------------------------------------------------------- test 1
#[test]
fn t1_exact_pole_cancellation_with_valid_witness_is_certified_zero() {
    let p = 128;
    let inv = two_pole_inventory();
    // d(eta^-1) = 3 c0 - 3 c1, finite = 5/7 c0.
    let data = exact(
        &inv,
        &[(0, 0, 0, 0, "3"), (1, 0, 0, 0, "-3"), (0, 1, 0, 0, "5/7")],
    );
    let sys = system(
        &inv,
        vec![
            row(&["1", "-1"], "0", "region symmetry"),
            row(&["0", "1"], "2/3", "exact boundary"),
        ],
    );
    let consts = constants(&["2/3", "2/3"], Some(30), p);
    for witness in [Some(vec![g("3"), g("0")]), None] {
        let (mut modes, finite) = evidence(
            &inv,
            &data,
            Some(&sys),
            &consts,
            &ErrorBudget::inside_boxes(),
            p,
        );
        assert_eq!(modes.len(), 1);
        assert_eq!(modes[0].summands, 2);
        modes[0].witness = witness;
        match run(&inv, Some(&data), Some(&sys), modes, finite) {
            EndpointDecision::CertifiedZero {
                finite_parts,
                reports,
            } => {
                assert!(finite_parts[&0].contains_gauss(&g("10/21")).unwrap());
                assert!(matches!(
                    reports[0].verdict,
                    ModeVerdict::WitnessZero { .. }
                ));
            }
            other => panic!("{other:?}"),
        }
    }
}

// ---------------------------------------------------------------- test 2
#[test]
fn t2_exact_zero_power_log_cancellation_with_valid_witness_is_certified_zero() {
    let p = 160;
    let inv = inventory(vec![col("c0", "0", 1, 0), col("c1", "0", 1, 0)]);
    let key = InventoryKey::new(BigRat::zero(), 1, 0);
    assert_eq!(
        inv.divergent().keys().cloned().collect::<Vec<_>>(),
        vec![key.clone()]
    );
    // d(log) = c0 + i c1 - (1+i)/2 over Q(i); finite = c0.
    let mut data = exact(
        &inv,
        &[(0, 0, 1, 0, "1"), (1, 0, 1, 0, "0,1"), (0, 0, 0, 0, "1")],
    );
    data.inhomogeneous.insert(key.clone(), g("-1/2,-1/2"));
    let sys = system(
        &inv,
        vec![
            row(&["1", "0"], "1/2", "exact a"),
            row(&["0", "1"], "1/2", "exact b"),
        ],
    );
    let form = data.affine_form(&inv, &key).unwrap();
    assert_eq!(
        sys.membership(&form).unwrap(),
        Membership::Zero {
            y: vec![g("1"), g("0,1")]
        }
    );
    let consts = constants(&["1/2", "1/2"], Some(30), p);
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&sys),
        &consts,
        &ErrorBudget::inside_boxes(),
        p,
    );
    assert!(modes[0].value.contains_zero());
    let d = run(&inv, Some(&data), Some(&sys), modes, finite);
    assert!(d.is_certified_zero(), "{d:?}");
}

// ---------------------------------------------------------------- test 3
#[test]
fn t3_unit_pole_under_ten_to_48_cancellation_is_never_certified_zero() {
    let p = 236;
    let big = "1000000000000000000000000000000000000000000000000";
    let one_minus = format!("-{}", "9".repeat(48)); // 1 - 10^48
    let inv = two_pole_inventory();
    let data = exact(&inv, &[(0, 0, 0, 0, big), (1, 0, 0, 0, &one_minus)]);
    let consts = constants(&["1", "1"], None, p);
    // (a) no exact evidence: the per-operation enclosure is exactly 1.
    let (modes, finite) = evidence(&inv, &data, None, &consts, &ErrorBudget::inside_boxes(), p);
    assert!(modes[0].value.contains_gauss(&g("1")).unwrap() && modes[0].value.excludes_zero());
    assert!(modes[0].value.re.rad.is_zero());
    let d = run(&inv, None, None, modes, finite);
    assert!(
        matches!(
            d,
            EndpointDecision::CertifiedDivergent {
                proof: DivergenceProof::EnclosureExcludesZero,
                ..
            }
        ),
        "{d:?}"
    );
    // (b) exact identities c0 = c1 = 1 determine d = 1 exactly.
    let sys = system(
        &inv,
        vec![
            row(&["1", "0"], "1", "exact a"),
            row(&["0", "1"], "1", "exact b"),
        ],
    );
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&sys),
        &consts,
        &ErrorBudget::inside_boxes(),
        p,
    );
    match run(&inv, Some(&data), Some(&sys), modes.clone(), finite.clone()) {
        EndpointDecision::CertifiedDivergent {
            proof: DivergenceProof::ExactNonzero { value },
            ..
        } => {
            assert_eq!(value, g("1"))
        }
        other => panic!("{other:?}"),
    }
    // (c) a producer claiming cancellation with the only possible y fails exactly.
    let y = vec![g(big), g(&one_minus)];
    let form = data.affine_form(&inv, &pole(0)).unwrap();
    assert_eq!(
        sys.verify_witness(&form, &y),
        Err(WitnessError::NonzeroConstant {
            value: Box::new(g("1"))
        })
    );
    let mut bad = modes;
    bad[0].witness = Some(y);
    let d = run(&inv, Some(&data), Some(&sys), bad, finite);
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::InvalidWitness(_),
            ..
        }
    ));
}

// ---------------------------------------------------------------- test 4
#[test]
fn t4_tiny_exact_nonzero_pole_is_indeterminate_coarse_then_divergent_never_zero() {
    // -(1 - 10^-80) = -(10^80 - 1) / 10^80 exactly; true pole coefficient 1e-80.
    let tiny = format!("-{}/1{}", "9".repeat(80), "0".repeat(80));
    let inv = two_pole_inventory();
    let data = exact(&inv, &[(0, 0, 0, 0, "1"), (1, 0, 0, 0, &tiny)]);
    let evaluate = |s: &RetrySettings| {
        let bits = s.working_bits;
        let consts = constants(&["1", "1"], None, bits);
        // Only exact-data conversion and the per-operation rounding enter the boxes.
        let (modes, finite) = evidence(
            &inv,
            &data,
            None,
            &consts,
            &ErrorBudget::inside_boxes(),
            bits,
        );
        run(&inv, None, None, modes, finite)
    };
    let at = |bits| {
        evaluate(&RetrySettings {
            attempt: 0,
            working_bits: bits,
            boundary_digits: 0,
            series_order: 0,
        })
    };
    assert!(matches!(at(128), EndpointDecision::Indeterminate { .. }));
    // Explicit 400-bit check.
    match &at(400) {
        EndpointDecision::CertifiedDivergent { reports, .. } => {
            assert!(reports[0].enclosure.contains_gauss(&g("1e-80")).unwrap());
            assert!(reports[0].enclosure.excludes_zero());
        }
        other => panic!("{other:?}"),
    }
    // Recorded retry trajectory: guard digits budget precision only.
    let policy = RetryPolicy::new(100, 128, 38, 48, 3, 16).unwrap();
    assert_eq!(policy.cap_bits(), 461);
    let (action, trail) = policy.run(evaluate);
    let bits: Vec<(u32, &str)> = trail.iter().map(|(s, l)| (s.working_bits, *l)).collect();
    assert_eq!(
        bits,
        vec![
            (128, "Indeterminate"),
            (239, "Indeterminate"),
            (350, "CertifiedDivergent")
        ]
    );
    assert_eq!(action, NextAction::RejectDivergent);
    eprintln!("t4 trajectory: {bits:?} -> {action:?}");
    // With no retry budget the value is withheld at the cap, not accepted.
    let none = RetryPolicy::new(100, 128, 38, 48, 0, 16).unwrap();
    assert_eq!(
        none.next(&at(128), 0),
        NextAction::Withhold {
            attempts: 0,
            cause: WithholdCause::CapExhausted
        }
    );
}

// ---------------------------------------------------------------- test 5
#[test]
fn t5_rank_deficient_inconsistent_boundary_system_fails_closed() {
    let p = 128;
    let inv = two_pole_inventory();
    let data = exact(&inv, &[(0, 0, 0, 0, "1"), (1, 0, 0, 0, "1")]);
    let bad = system(
        &inv,
        vec![
            row(&["1", "1"], "1", "identity a"),
            row(&["2", "2"], "3", "identity b"),
        ],
    );
    assert_eq!(
        bad.validate(),
        Err(WitnessError::InconsistentBoundary {
            rank_a: 1,
            rank_ah: 2
        })
    );
    let consts = constants(&["1/2", "1/2"], Some(40), p);
    for witness in [None, Some(vec![g("1"), g("0")])] {
        let (mut modes, finite) = evidence(
            &inv,
            &data,
            Some(&bad),
            &consts,
            &ErrorBudget::inside_boxes(),
            p,
        );
        modes[0].witness = witness;
        let d = run(&inv, Some(&data), Some(&bad), modes, finite);
        assert!(
            matches!(
                d,
                EndpointDecision::ConflictFailClosed {
                    reason: FailClosedReason::BoundaryRejected(
                        WitnessError::InconsistentBoundary { .. }
                    ),
                    ..
                }
            ),
            "{d:?}"
        );
    }
    // Rank deficient but consistent: w = (1, 0) outside the row space is not certified.
    let deficient = system(
        &inv,
        vec![
            row(&["1", "1"], "1", "identity a"),
            row(&["2", "2"], "2", "identity b"),
        ],
    );
    assert_eq!(deficient.validate().unwrap().nullity, 1);
    let data_x = exact(&inv, &[(0, 0, 0, 0, "1")]);
    let (modes, finite) = evidence(
        &inv,
        &data_x,
        Some(&deficient),
        &constants(&["0", "1"], Some(40), p),
        &ErrorBudget::unknown(),
        p,
    );
    let d = run(&inv, Some(&data_x), Some(&deficient), modes, finite);
    assert!(matches!(d, EndpointDecision::Indeterminate { .. }), "{d:?}");
    // A circular premise ("d = 0") is refused.
    let mut circular = deficient.clone();
    circular.rows.push(BoundaryRow {
        kind: RowKind::EndpointFinitenessAssumption,
        ..row(&["1", "0"], "0", "the limit is finite")
    });
    assert_eq!(
        circular.validate(),
        Err(WitnessError::CircularPremise { row: 2 })
    );
}

// ---------------------------------------------------------------- test 6
#[test]
fn t6_corrupted_witness_is_rejected() {
    let p = 128;
    let inv = two_pole_inventory();
    let data = exact(&inv, &[(0, 0, 0, 0, "3"), (1, 0, 0, 0, "-3")]);
    let sys = system(
        &inv,
        vec![
            row(&["1", "-1"], "0", "region symmetry"),
            row(&["0", "1"], "2/3", "exact boundary"),
        ],
    );
    let consts = constants(&["2/3", "2/3"], Some(29), p);
    let form = data.affine_form(&inv, &pole(0)).unwrap();
    assert_eq!(
        sys.verify_witness(&form, &[g("4"), g("0")]),
        Err(WitnessError::RowCombinationMismatch { column: 0 })
    );
    assert!(matches!(
        sys.verify_witness(&form, &[g("3")]),
        Err(WitnessError::DimensionMismatch { .. })
    ));
    // b corrupted: y A = w but y h + b != 0.
    let mut shifted = data.clone();
    shifted.inhomogeneous.insert(pole(0), g("1/5"));
    for (d_in, y) in [
        (&data, vec![g("4"), g("0")]),
        (&shifted, vec![g("3"), g("0")]),
    ] {
        let (mut modes, finite) = evidence(
            &inv,
            d_in,
            Some(&sys),
            &consts,
            &ErrorBudget::inside_boxes(),
            p,
        );
        modes[0].witness = Some(y);
        let d = run(&inv, Some(d_in), Some(&sys), modes, finite);
        assert!(
            matches!(
                d,
                EndpointDecision::ConflictFailClosed {
                    reason: FailClosedReason::InvalidWitness(_),
                    ..
                }
            ),
            "{d:?}"
        );
    }
    // A witness without exact data cannot be checked: fail closed.
    let (mut modes, finite) = evidence(
        &inv,
        &data,
        Some(&sys),
        &consts,
        &ErrorBudget::inside_boxes(),
        p,
    );
    modes[0].witness = Some(vec![g("3"), g("0")]);
    let d = run(&inv, None, Some(&sys), modes, finite);
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::WitnessWithoutExactData,
            ..
        }
    ));
    // Transcendental input: unresolved, never certified.
    let mut tsys = sys.clone();
    tsys.transcendental_inputs.push("zeta3 (numerical)".into());
    assert!(matches!(
        tsys.verify_witness(&form, &[g("3"), g("0")]),
        Err(WitnessError::TranscendentalUnresolved { .. })
    ));
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&tsys),
        &consts,
        &ErrorBudget::inside_boxes(),
        p,
    );
    let d = run(&inv, Some(&data), Some(&tsys), modes, finite);
    assert!(matches!(d, EndpointDecision::Indeterminate { .. }), "{d:?}");
}

// ---------------------------------------------------------------- test 7
#[test]
fn t7_valid_witness_against_enclosure_excluding_zero_fails_closed() {
    let p = 200;
    let inv = two_pole_inventory();
    let data = exact(&inv, &[(0, 0, 0, 0, "3"), (1, 0, 0, 0, "-3")]);
    let sys = system(
        &inv,
        vec![
            row(&["1", "-1"], "0", "region symmetry"),
            row(&["0", "1"], "2/3", "exact boundary"),
        ],
    );
    // Numerical constants inconsistent with the identities by 1e-20 (radius 1e-30).
    let mut consts = constants(&["2/3", "2/3"], Some(30), p);
    consts[1] = CBall::from_gauss(&(&g("2/3") + &g("1e-20")), p)
        .unwrap()
        .inflate(&Mag::pow10_neg_up(30).unwrap())
        .unwrap();
    let (mut modes, finite) = evidence(
        &inv,
        &data,
        Some(&sys),
        &consts,
        &ErrorBudget::inside_boxes(),
        p,
    );
    assert!(modes[0].value.excludes_zero());
    modes[0].witness = Some(vec![g("3"), g("0")]);
    let d = run(&inv, Some(&data), Some(&sys), modes, finite);
    assert!(
        matches!(
            d,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::WitnessEnclosureConflict,
                ..
            }
        ),
        "{d:?}"
    );
}

// ------------------------------------------------------- supporting rules
#[test]
fn witness_with_finite_part_over_budget_is_indeterminate() {
    let p = 128;
    let inv = two_pole_inventory();
    let data = exact(
        &inv,
        &[(0, 0, 0, 0, "3"), (1, 0, 0, 0, "-3"), (0, 1, 0, 0, "1")],
    );
    let sys = system(&inv, vec![row(&["1", "-1"], "0", "region symmetry")]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&sys),
        &constants(&["2/3", "2/3"], Some(10), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    let d = run(&inv, Some(&data), Some(&sys), modes, finite);
    assert!(
        matches!(
            d,
            EndpointDecision::Indeterminate {
                reason: IndeterminateReason::FinitePartOverBudget { eps: 0 },
                ..
            }
        ),
        "{d:?}"
    );
}

#[test]
fn true_zero_without_witness_is_withheld_at_cap_not_accepted() {
    let inv = two_pole_inventory();
    let data = exact(&inv, &[(0, 0, 0, 0, "1"), (1, 0, 0, 0, "-1")]);
    let policy = RetryPolicy::new(24, 236, 38, 48, 3, 16).unwrap();
    let mut calls = 0;
    let (action, trail) = policy.run(|s| {
        calls += 1;
        // Constants known only to the boundary digits; no exact data passed.
        let consts = constants(&["1", "1"], Some(s.boundary_digits), s.working_bits);
        let (modes, finite) = evidence(
            &inv,
            &data,
            None,
            &consts,
            &ErrorBudget::inside_boxes(),
            s.working_bits,
        );
        run(&inv, None, None, modes, finite)
    });
    assert_eq!(
        action,
        NextAction::Withhold {
            attempts: 3,
            cause: WithholdCause::CapExhausted
        }
    );
    assert_eq!(calls, 4);
    assert!(
        trail
            .windows(2)
            .all(|w| w[0].0.working_bits < w[1].0.working_bits),
        "precision rises on every retry"
    );
    assert_eq!(trail.last().unwrap().0.working_bits, policy.cap_bits());
}

#[test]
fn malformed_evidence_lists_fail_closed() {
    let p = 64;
    let inv = two_pole_inventory();
    let data = exact(&inv, &[(0, 0, 0, 0, "1")]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        None,
        &constants(&["0", "0"], None, p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    let mut dup = modes.clone();
    dup.push(modes[0].clone());
    let d = run(&inv, None, None, dup, finite.clone());
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::DuplicateMode,
            ..
        }
    ));
    let mut extra = modes.clone();
    extra[0].key = InventoryKey::new(BigRat::from_i64(-3), 0, 0);
    let d = run(&inv, None, None, extra, finite.clone());
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::ExtraKey,
            ..
        }
    ));
    // A divergent key with no exact data and an exactly-zero box is still not certified.
    let d = run(&inv, None, None, modes, finite);
    assert!(matches!(d, EndpointDecision::Indeterminate { .. }), "{d:?}");
}
