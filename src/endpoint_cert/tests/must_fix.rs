//! Regression tests for every `must_fix` item of the independent review
//! (`mf1_*` .. `mf5_*`). Each test names the defect it pins.

use super::support;
use crate::endpoint_cert::projection::evaluate;
use crate::endpoint_cert::solve::{approximate_inverse_f64, solve, verified_solve};
use crate::endpoint_cert::*;
use std::collections::BTreeMap;
use support::*;

// =============================================================== must_fix #1

/// frobenius.rs 932-935: a column whose numerical constant is zero was skipped
/// before its key was formed. A true 1e-80 constant with estimate 0 and
/// uncertainty 1e-79 multiplying eta^-1 disappeared, and an empty mode list was
/// accepted. The inventory is built from exact data, so the key exists; the
/// filtered evidence is rejected, and the honest evidence is indeterminate.
#[test]
fn mf1_numerically_zero_constant_cannot_remove_a_key() {
    let p = 128;
    let inv = inventory(vec![col("c-tiny", "-1", 0, 1), col("c-fin", "0", 0, 0)]);
    assert!(inv.divergent().contains_key(&pole(0)));
    let data = exact(&inv, &[(0, 0, 0, 0, "1"), (1, 0, 0, 0, "1")]);
    let mut consts = constants(&["0", "1"], None, p);
    consts[0] = consts[0].inflate(&Mag::pow10_neg_up(79).unwrap()).unwrap();
    let (modes, finite) = evidence(&inv, &data, None, &consts, &ErrorBudget::inside_boxes(), p);
    // A producer that filters by midpoint hands in no divergent modes.
    let d = run(&inv, Some(&data), None, vec![], finite.clone());
    assert!(
        matches!(
            d,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::MissingKey,
                ..
            }
        ),
        "{d:?}"
    );
    // The complete evidence keeps the key: no witness, box contains zero.
    let d = run(&inv, Some(&data), None, modes, finite);
    assert!(
        matches!(
            d,
            EndpointDecision::Indeterminate {
                reason: IndeterminateReason::DivergentModesUnresolved { .. },
                ..
            }
        ),
        "{d:?}"
    );
}

#[test]
fn mf1_omission_of_a_whole_key_fails_closed() {
    let p = 128;
    let inv = inventory(vec![col("c0", "-2", 0, 2)]);
    assert_eq!(inv.divergent().len(), 2); // eta^-2 and eta^-1
    let data = exact(&inv, &[]);
    let (mut modes, finite) = evidence(
        &inv,
        &data,
        None,
        &constants(&["1"], None, p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    modes.retain(|m| m.key != pole(0));
    let d = run(&inv, Some(&data), None, modes, finite);
    match d {
        EndpointDecision::ConflictFailClosed {
            key,
            reason: FailClosedReason::MissingKey,
        } => {
            assert_eq!(key, Some(pole(0)))
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn mf1_omission_of_one_summand_fails_closed() {
    let p = 128;
    let full = inventory(vec![col("c0", "-1", 0, 1), col("c1", "-1", 0, 1)]);
    let data = exact(&full, &[(0, 0, 0, 0, "1"), (1, 0, 0, 0, "-1")]);
    let (modes, finite) = evidence(
        &full,
        &data,
        None,
        &constants(&["1", "1"], None, p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    // (a) evidence that summed one term fewer.
    let mut short = modes.clone();
    short[0].summands -= 1;
    let d = run(&full, Some(&data), None, short, finite.clone());
    assert!(
        matches!(
            d,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::ShortEvidence {
                    expected: 2,
                    found: 1
                },
                ..
            }
        ),
        "{d:?}"
    );
    // (b) evidence computed from an inventory that lost a column is stale.
    let partial = inventory(vec![col("c0", "-1", 0, 1)]);
    let pdata = exact(&partial, &[(0, 0, 0, 0, "1")]);
    let (pmodes, _) = evidence(
        &partial,
        &pdata,
        None,
        &constants(&["1"], None, p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    let mut stale = modes.clone();
    stale[0].inventory_id = pmodes[0].inventory_id.clone();
    stale[0].key_digest = pmodes[0].key_digest.clone();
    let d = run(&full, Some(&data), None, stale, finite.clone());
    assert!(
        matches!(
            d,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::StaleEvidence { .. },
                ..
            }
        ),
        "{d:?}"
    );
    // (c) an exact datum missing for a summand cannot silently drop it from w.
    let mut holes = data.clone();
    holes.coeffs.remove(&CoeffIndex {
        column: 1,
        k: 0,
        log: 0,
        eps: 0,
    });
    assert!(matches!(
        holes.affine_form(&full, &pole(0)),
        Err(BindingError::MissingCoefficient(_))
    ));
    let d = run(&full, Some(&holes), None, modes.clone(), finite.clone());
    assert!(
        matches!(
            d,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::Binding(_),
                ..
            }
        ),
        "{d:?}"
    );
    // (d) an extra coefficient outside the specification is rejected.
    let mut extra = data.clone();
    extra.coeffs.insert(
        CoeffIndex {
            column: 0,
            k: 7,
            log: 0,
            eps: 0,
        },
        g("1"),
    );
    let d = run(&full, Some(&extra), None, modes, finite);
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::Binding(BindingError::ExtraCoefficient(_)),
            ..
        }
    ));
}

/// Weight with an eps^-1 pole times a column whose constant has orders 0..1.
fn eps_spec(target: (i64, i64), constant_eps: (i64, i64)) -> ExpansionSpec {
    let mut c = col("c0", "-1", 0, 1);
    c.series_eps = (0, 1);
    c.constant_eps = constant_eps;
    let weights = vec![
        WeightTerm {
            power: 0,
            log: 0,
            eps_order: -1,
            coeff: g("1"),
        },
        WeightTerm {
            power: 0,
            log: 0,
            eps_order: 0,
            coeff: g("2"),
        },
    ];
    spec(vec![c], weights, target)
}

#[test]
fn mf1_omission_of_one_eps_order_fails_closed() {
    // Complete: target eps^-1..eps^0, constant orders 0..1.
    let inv = ExpectedInventory::build(&eps_spec((-1, 0), (0, 1))).unwrap();
    let keys: Vec<_> = inv.divergent().keys().cloned().collect();
    assert_eq!(keys, vec![pole(-1), pole(0)]);
    // eps^0 gets w_-1 X_0 c_1, w_-1 X_1 c_0 and w_0 X_0 c_0.
    assert_eq!(inv.divergent()[&pole(0)].len(), 3);
    assert_eq!(inv.unknowns().len(), 2);
    // A target range that starts after the weight pole would hide eps^-1.
    assert!(matches!(
        ExpectedInventory::build(&eps_spec((0, 0), (0, 1))),
        Err(InventoryError::UnrequestedEpsPole {
            eps: -1,
            target_lo: 0,
            ..
        })
    ));
    // A constant range that stops at order 0 loses w_-1 * c_1 at eps^0.
    assert!(matches!(
        ExpectedInventory::build(&eps_spec((-1, 0), (0, 0))),
        Err(InventoryError::ShortEpsRange {
            what: "constant epsilon orders",
            needed: 1,
            available: 0,
            ..
        })
    ));
    // Evidence that omits the eps^-1 order fails closed.
    let p = 128;
    let data = exact(&inv, &[(0, 0, 0, 0, "1")]);
    let (mut modes, finite) = evidence(
        &inv,
        &data,
        None,
        &constants(&["1", "0"], None, p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    modes.retain(|m| m.key.eps != -1);
    let d = run(&inv, Some(&data), None, modes, finite);
    assert!(
        matches!(
            d,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::MissingKey,
                ..
            }
        ),
        "{d:?}"
    );
}

#[test]
fn mf1_short_series_prefix_is_rejected() {
    let r = ExpectedInventory::build(&spec(vec![col("c0", "-2", 0, 1)], unit_weight(), (0, 0)));
    assert!(
        matches!(r, Err(InventoryError::ShortPrefix { available: 1, .. })),
        "{r:?}"
    );
    // A weight eta^-1 raises the needed prefix of an eta^-1 column to 2.
    let w = vec![WeightTerm {
        power: -1,
        log: 0,
        eps_order: 0,
        coeff: g("1"),
    }];
    assert!(matches!(
        ExpectedInventory::build(&spec(vec![col("c0", "-1", 0, 1)], w, (0, 0))),
        Err(InventoryError::ShortPrefix { .. })
    ));
    assert!(matches!(
        ExpectedInventory::build(&spec(vec![], unit_weight(), (0, 0))),
        Err(InventoryError::EmptyBasis)
    ));
    assert!(matches!(
        ExpectedInventory::build(&spec(vec![col("c0", "0", 0, 0)], vec![], (0, 0))),
        Err(InventoryError::EmptyTarget)
    ));
}

#[test]
fn mf1_regulator_dependent_powers_are_kept_and_withheld() {
    let mut c = col("c-reg", "-1", 0, 1);
    c.exponent = ColumnExponent::Exact(RegulatedExponent {
        constant: q("-1"),
        eps_coeff: q("1"),
    });
    let inv = ExpectedInventory::build(&spec(vec![c, col("c0", "0", 0, 0)], unit_weight(), (0, 0)))
        .unwrap();
    assert_eq!(
        inv.regulator_dependent().len(),
        2,
        "both series powers of the eps-dependent column are kept"
    );
    let p = 128;
    let data = exact(&inv, &[(1, 0, 0, 0, "1")]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        None,
        &constants(&["1", "1"], None, p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    let d = run(&inv, Some(&data), None, modes, finite);
    assert!(
        matches!(
            d,
            EndpointDecision::Indeterminate {
                reason: IndeterminateReason::UnsupportedRegulatorPower { summands: 2 },
                ..
            }
        ),
        "{d:?}"
    );
    let policy = RetryPolicy::new(24, 236, 38, 48, 3, 16).unwrap();
    assert_eq!(
        policy.next(&d, 0),
        NextAction::Withhold {
            attempts: 0,
            cause: WithholdCause::NotRetryable
        }
    );
    // An exponent known at one numerical sample only is refused outright.
    let mut s = col("c-s", "-1", 0, 1);
    s.exponent = ColumnExponent::SampledOnly(q("-1"));
    assert!(matches!(
        ExpectedInventory::build(&spec(vec![s], unit_weight(), (0, 0))),
        Err(InventoryError::UnsupportedExponent { .. })
    ));
}

/// Inventory with eta^-2 (d1 = c) and eta^-1 (d2 = c - 1).
fn c0_c1_setup() -> (ExpectedInventory, ExactColumnData) {
    let inv = inventory(vec![col("c", "-2", 0, 2)]);
    let mut data = exact(&inv, &[(0, 0, 0, 0, "1"), (0, 1, 0, 0, "1")]);
    data.inhomogeneous.insert(pole(0), g("-1"));
    (inv, data)
}

#[test]
fn mf1_jointly_inconsistent_c0_c1_systems_fail_closed() {
    let p = 128;
    let (inv, data) = c0_c1_setup();
    let s0 = system(&inv, vec![row(&["1"], "0", "boundary value c = 0")]);
    let s1 = system(&inv, vec![row(&["1"], "1", "boundary value c = 1")]);
    let consts = constants(&["0"], Some(30), p);
    // Evidence for eta^-2 bound to S0, for eta^-1 bound to S1.
    let (m0, finite) = evidence(
        &inv,
        &data,
        Some(&s0),
        &consts,
        &ErrorBudget::inside_boxes(),
        p,
    );
    let (m1, _) = evidence(
        &inv,
        &data,
        Some(&s1),
        &constants(&["1"], Some(30), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    let k2 = InventoryKey::new(q("-2"), 0, 0);
    let mixed: Vec<ModeEvidence> = m0
        .iter()
        .filter(|m| m.key == k2)
        .cloned()
        .chain(m1.iter().filter(|m| m.key == pole(0)).cloned())
        .collect();
    let d = run(&inv, Some(&data), Some(&s0), mixed, finite.clone());
    assert!(
        matches!(
            d,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::MismatchedSystem { .. },
                ..
            }
        ),
        "{d:?}"
    );
    // The single joint system with both conditions is inconsistent.
    let joint = system(
        &inv,
        vec![
            row(&["1"], "0", "boundary value c = 0"),
            row(&["1"], "1", "boundary value c = 1"),
        ],
    );
    let (mj, fj) = evidence(
        &inv,
        &data,
        Some(&joint),
        &consts,
        &ErrorBudget::inside_boxes(),
        p,
    );
    let d = run(&inv, Some(&data), Some(&joint), mj, fj);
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
    // Under S0 alone the second key is exactly -1: a proven divergence.
    let d = run(&inv, Some(&data), Some(&s0), m0, finite);
    match d {
        EndpointDecision::CertifiedDivergent {
            key,
            proof: DivergenceProof::ExactNonzero { value },
            ..
        } => {
            assert_eq!(key, pole(0));
            assert_eq!(value, g("-1"));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn mf1_joint_validation_runs_even_without_divergent_modes() {
    let p = 128;
    let inv = inventory(vec![col("c0", "0", 0, 0)]);
    assert!(inv.divergent().is_empty());
    let data = exact(&inv, &[(0, 0, 0, 0, "1")]);
    let bad = system(&inv, vec![row(&["1"], "0", "a"), row(&["1"], "1", "b")]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&bad),
        &constants(&["0"], Some(30), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    assert!(modes.is_empty());
    let d = run(&inv, Some(&data), Some(&bad), modes, finite);
    assert!(
        matches!(
            d,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::BoundaryRejected(_),
                ..
            }
        ),
        "{d:?}"
    );
    // The proven-empty divergent inventory (complete traversal) releases.
    let good = system(&inv, vec![row(&["1"], "0", "a")]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&good),
        &constants(&["0"], Some(30), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    assert!(run(&inv, Some(&data), Some(&good), modes, finite).is_certified_zero());
}

#[test]
fn mf1_structural_zero_with_empty_asserted_rows_passes_and_free_directions_stay_free() {
    let p = 128;
    let inv = inventory(vec![col("c0", "-1", 0, 1), col("c1", "-1", 0, 1)]);
    assert_eq!(
        inv.divergent()[&pole(0)].len(),
        2,
        "the key has nonempty dependencies"
    );
    // X entries of the pole are exactly zero: w = 0, b = 0. Finite = 5/7 c0.
    let data = exact(&inv, &[(0, 1, 0, 0, "5/7")]);
    let sys = system(&inv, vec![]);
    assert_eq!(
        sys.validate().unwrap().nullity,
        2,
        "both directions are free"
    );
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&sys),
        &constants(&["7/5", "123"], Some(40), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    match run(&inv, Some(&data), Some(&sys), modes.clone(), finite.clone()) {
        EndpointDecision::CertifiedZero {
            reports,
            finite_parts,
        } => {
            assert_eq!(reports[0].verdict, ModeVerdict::WitnessZero { y: vec![] });
            assert!(finite_parts[&0].contains_gauss(&g("1")).unwrap());
        }
        other => panic!("{other:?}"),
    }
    // Evidence bound to the (empty) system id cannot be replayed without it...
    let d = run(&inv, Some(&data), None, modes, finite);
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::MismatchedSystem { .. },
            ..
        }
    ));
    // ...but evidence produced with no system at all is certified the same way.
    let (modes, finite) = evidence(
        &inv,
        &data,
        None,
        &constants(&["7/5", "123"], Some(40), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    assert!(run(&inv, Some(&data), None, modes, finite).is_certified_zero());
}

#[test]
fn mf1_independent_identity_coinciding_with_the_target_is_accepted() {
    let p = 128;
    let inv = inventory(vec![col("c0", "-1", 0, 1), col("c1", "-1", 0, 1)]);
    let data = exact(
        &inv,
        &[(0, 0, 0, 0, "3"), (1, 0, 0, 0, "-3"), (0, 1, 0, 0, "1")],
    );
    // A reviewed region-absence identity whose row equals w exactly.
    let mut r = row(&["3", "-3"], "0", "region absent by power counting");
    r.kind = RowKind::RegionAbsence;
    let sys = system(&inv, vec![r]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&sys),
        &constants(&["1/2", "1/2"], Some(30), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    let d = run(&inv, Some(&data), Some(&sys), modes, finite);
    assert!(d.is_certified_zero(), "{d:?}");
}

#[test]
fn mf1_stale_and_mismatched_evidence_fail_closed() {
    let p = 128;
    let (inv, data) = c0_c1_setup();
    let s0 = system(&inv, vec![row(&["1"], "0", "c = 0")]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&s0),
        &constants(&["0"], Some(30), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    // A system edited after the evidence was produced.
    let mut edited = s0.clone();
    edited.rows[0].derivation.source_ref = "c = 0 (revised)".into();
    let d = run(
        &inv,
        Some(&data),
        Some(&edited),
        modes.clone(),
        finite.clone(),
    );
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::MismatchedSystem { .. },
            ..
        }
    ));
    // A system for another basis.
    let mut other = s0.clone();
    other.basis_id = "basis-U".into();
    let d = run(
        &inv,
        Some(&data),
        Some(&other),
        modes.clone(),
        finite.clone(),
    );
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::SystemBinding("basis id"),
            ..
        }
    ));
    // Exact data for another sample.
    let mut wrong = data.clone();
    wrong.sample_id = "sample-U".into();
    let d = run(&inv, Some(&wrong), Some(&s0), modes.clone(), finite.clone());
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::Binding(BindingError::SampleMismatch { .. }),
            ..
        }
    ));
    // Missing finite part.
    let d = run(&inv, Some(&data), Some(&s0), modes, vec![]);
    assert!(matches!(
        d,
        EndpointDecision::ConflictFailClosed {
            reason: FailClosedReason::MissingFinitePart { eps: 0 },
            ..
        }
    ));
}

// =============================================================== must_fix #2

fn u236() -> Dyadic {
    Dyadic::pow2(-236).unwrap()
}
fn real(d: &Dyadic) -> Ball {
    Ball::exact(d.clone())
}

/// The 97-term counterexample terms, in summation order.
fn ninety_seven() -> Vec<Dyadic> {
    let u = u236();
    let mut t = vec![Dyadic::from_i64(1); 32];
    t.extend(std::iter::repeat_n(
        u.mul(&Dyadic::from_i64(32)).unwrap(),
        32,
    ));
    t.extend(std::iter::repeat_n(Dyadic::from_i64(-1), 32));
    t.push(u.mul(&Dyadic::from_i64(-1024)).unwrap());
    t
}

#[test]
fn mf2_ninety_seven_term_counterexample_contains_zero() {
    let p = 236;
    let terms = ninety_seven();
    assert_eq!(terms.len(), 97);
    let exact = terms.iter().fold(Dyadic::zero(), |a, t| a.add(t).unwrap());
    assert!(exact.is_zero(), "exact sum is 0");
    let mut acc = Ball::zero();
    for t in &terms {
        acc = acc.add(&real(t), p).unwrap();
    }
    let u = u236();
    // Each 32 + 32u truncates to 32 (round to even would too): computed -1024u.
    assert_eq!(acc.mid, u.mul(&Dyadic::from_i64(-1024)).unwrap());
    assert!(
        acc.contains_zero(),
        "per-operation boxes contain the exact 0: {acc}"
    );
    assert!(acc.contains_rat(&BigRat::zero()).unwrap());
    // v1: 4 N S 2^-p = 388 u < 1024 u falsely excludes zero.
    let v1 = Mag::from_abs(&u.mul(&Dyadic::from_i64(4 * 97)).unwrap()).unwrap();
    assert!(
        Ball {
            mid: acc.mid.clone(),
            rad: v1
        }
        .excludes_zero(),
        "the v1 radius is unsound"
    );
    // Omitting the last term: computed 0 hides the exact 1024u.
    let mut acc96 = Ball::zero();
    for t in &terms[..96] {
        acc96 = acc96.add(&real(t), p).unwrap();
    }
    assert!(acc96.mid.is_zero());
    assert!(
        acc96
            .contains_rat(&u.mul(&Dyadic::from_i64(1024)).unwrap().to_rat().unwrap())
            .unwrap()
    );
}

#[test]
fn mf2_ninety_seven_terms_through_the_projection_never_falsely_reject() {
    let p = 236;
    let terms = ninety_seven();
    let cols: Vec<ColumnSpec> = (0..97)
        .map(|j| col(&format!("c{j:03}"), "-1", 0, 1))
        .collect();
    let inv = inventory(cols);
    let mut data = exact(&inv, &[]);
    for (j, t) in terms.iter().enumerate() {
        let v = t.to_rat().unwrap();
        data.coeffs.insert(
            CoeffIndex {
                column: j,
                k: 0,
                log: 0,
                eps: 0,
            },
            GaussRat::real(v),
        );
    }
    let consts: Vec<CBall> = vec![CBall::from_gauss(&g("1"), p).unwrap(); 97];
    let boxes = ColumnBoxes::from_exact(&data, p).unwrap();
    let none = BTreeMap::new();
    let (modes, finite) = evaluate(
        &inv,
        &boxes,
        &consts,
        &none,
        &ErrorBudget::inside_boxes(),
        &ErrorBudget::inside_boxes(),
        None,
        p,
    )
    .unwrap();
    assert!(modes[0].value.contains_zero());
    // Without exact data: indeterminate, never a false divergence.
    assert!(matches!(
        run(&inv, None, None, modes, finite),
        EndpointDecision::Indeterminate { .. }
    ));
    // With exact boundary values c_j = 1 the pole cancels exactly (d = sum X_j = 0):
    // the true finite target is released. Under the v1 radius the enclosure would
    // have excluded zero and the witness would have been a false conflict.
    let rows = (0..97)
        .map(|j| {
            let mut a = vec!["0"; 97];
            a[j] = "1";
            row(&a, "1", &format!("exact boundary value c{j:03} = 1"))
        })
        .collect();
    let sys = system(&inv, rows);
    let (modes, finite) = evaluate(
        &inv,
        &boxes,
        &consts,
        &none,
        &ErrorBudget::inside_boxes(),
        &ErrorBudget::inside_boxes(),
        Some(sys.id()),
        p,
    )
    .unwrap();
    let d = run(&inv, Some(&data), Some(&sys), modes, finite);
    assert!(d.is_certified_zero(), "{d:?}");
}

#[test]
fn mf2_complex_cancellation_and_amplification_are_enclosed() {
    let p = 24;
    let z = GaussRat::new(q("1/3"), q("2/7"));
    let w = GaussRat::new(q("-5/11"), q("1/13"));
    let (zb, wb) = (
        CBall::from_gauss(&z, p).unwrap(),
        CBall::from_gauss(&w, p).unwrap(),
    );
    let prod = zb.mul(&wb, p).unwrap();
    assert!(prod.contains_gauss(&(&z * &w)).unwrap());
    // z w - z w: exact cancellation; the box keeps every rounding error.
    let diff = prod.sub(&zb.mul(&wb, p).unwrap(), p).unwrap();
    assert!(diff.contains_zero() && !diff.re.rad.is_zero());
    // (1+i)(1-i) - 2 = 0 from inexact boxes.
    let a = CBall::from_gauss(&g("1,1"), p)
        .unwrap()
        .inflate(&Mag::pow10_neg_up(5).unwrap())
        .unwrap();
    let b = CBall::from_gauss(&g("1,-1"), p).unwrap();
    let c = a
        .mul(&b, p)
        .unwrap()
        .sub(&CBall::from_gauss(&g("2"), p).unwrap(), p)
        .unwrap();
    assert!(c.contains_zero());
    // Amplification: 1e30/3 - 1e30/3 + 1/3 at 24 bits keeps a huge radius.
    let e30_3 = q(&format!("1{}/3", "0".repeat(30)));
    let near = q(&"3".repeat(30));
    let big = CBall::from_gauss(&GaussRat::real(e30_3.clone()), p).unwrap();
    let third = CBall::from_gauss(&GaussRat::real(q("1/3")), p).unwrap();
    let s = big
        .sub(
            &CBall::from_gauss(&GaussRat::real(near.clone()), p).unwrap(),
            p,
        )
        .unwrap()
        .add(&third, p)
        .unwrap();
    assert!(
        s.contains_gauss(&GaussRat::real(&(&e30_3 - &near) + &q("1/3")))
            .unwrap()
    );
    assert!(
        s.re.rad.to_rat().unwrap().unwrap() > q("1"),
        "amplified error is reported, not hidden"
    );
    // Rigorous modulus upper bound (never a nearest norm).
    let m = prod.abs_upper_modulus().unwrap().to_rat().unwrap().unwrap();
    assert!(&m * &m >= (&z * &w).norm_sq());
}

fn mat(entries: &[&[&str]], p: u32) -> Vec<Vec<CBall>> {
    entries
        .iter()
        .map(|r| {
            r.iter()
                .map(|x| CBall::from_gauss(&g(x), p).unwrap())
                .collect()
        })
        .collect()
}

#[test]
fn mf2_near_singular_verified_solve_succeeds_with_q_below_one() {
    let p = 200;
    let m = mat(&[&["1", "1"], &["1", "1.00000001"]], p);
    let v: Vec<CBall> = [q("2"), q("2.00000001")]
        .iter()
        .map(|x| {
            CBall::real(Ball::from_rat(x, p).unwrap())
                .inflate(&Mag::pow10_neg_up(20).unwrap())
                .unwrap()
        })
        .collect();
    let sol = solve(&m, &v, p).unwrap();
    assert!(sol.q_upper.lt_one());
    for c in &sol.c {
        assert!(c.contains_gauss(&g("1")).unwrap());
    }
    // Amplification: input radius 1e-20, condition ~4e8: the bound is >> 1e-20.
    assert!(sol.error_bound.to_rat().unwrap().unwrap() > q("1e-13"));
    // A vertex of the input box: its exact solution lies in the enclosure.
    let (v0, v1) = (&q("2") + &q("1e-20"), &q("2.00000001") - &q("1e-20"));
    let det = q("0.00000001");
    let c1 = (&v1 - &v0).div(&det).unwrap();
    let c0 = &v0 - &c1;
    assert!(sol.c[0].re.contains_rat(&c0).unwrap() && sol.c[1].re.contains_rat(&c1).unwrap());
    // A complex system.
    let mc = mat(&[&["2,1", "0,1"], &["1", "3,-1"]], p);
    let exact_c = [g("1,-1"), g("1/2,1/3")];
    let vc: Vec<CBall> = (0..2)
        .map(|i| {
            let r = [g(["2,1", "1"][i]), g(["0,1", "3,-1"][i])];
            CBall::from_gauss(&(&(&r[0] * &exact_c[0]) + &(&r[1] * &exact_c[1])), p).unwrap()
        })
        .collect();
    let sol = solve(&mc, &vc, p).unwrap();
    assert!(
        sol.c[0].contains_gauss(&exact_c[0]).unwrap()
            && sol.c[1].contains_gauss(&exact_c[1]).unwrap()
    );
}

#[test]
fn mf2_verified_solve_fails_closed_when_q_is_not_below_one() {
    let p = 128;
    let m = mat(&[&["1", "0"], &["0", "1"]], p);
    let v = mat(&[&["1", "1"]], p).remove(0);
    // R = 0 gives ||I - R M|| = 1.
    let zero = vec![vec![(0.0, 0.0); 2]; 2];
    assert!(matches!(
        verified_solve(&m, &v, &zero, &[(1.0, 0.0), (1.0, 0.0)], p),
        Err(SolveError::NotContracting { .. })
    ));
    // An exactly singular midpoint has no approximate inverse.
    assert!(approximate_inverse_f64(&mat(&[&["1", "1"], &["1", "1"]], p)).is_none());
    assert!(matches!(
        solve(&mat(&[&["1", "1"], &["1", "1"]], p), &v, p),
        Err(SolveError::NoApproximateInverse | SolveError::NotContracting { .. })
    ));
    // A box so wide that it contains singular matrices.
    let mut wide = m.clone();
    wide[0][0] = wide[0][0].inflate(&Mag::pow2(0).unwrap()).unwrap();
    assert!(matches!(
        solve(&wide, &v, p),
        Err(SolveError::NotContracting { .. })
    ));
    // Unbounded inputs are refused.
    let mut unb = m.clone();
    unb[1][1] = CBall::unbounded();
    assert!(matches!(solve(&unb, &v, p), Err(SolveError::Unbounded(_))));
}

// =============================================================== must_fix #3

fn finite_box(re_rad: Mag, im_rad: Mag) -> CBall {
    CBall {
        re: Ball {
            mid: Dyadic::from_i64(1),
            rad: re_rad,
        },
        im: Ball {
            mid: Dyadic::zero(),
            rad: im_rad,
        },
    }
}

#[test]
fn mf3_exact_boundary_equality_and_one_ulp_over() {
    let t = Mag::pow2(-47).unwrap();
    let tol = |n| Tolerance::new(t.to_rat().unwrap().unwrap(), n).unwrap();
    for n in [NormKind::Modulus, NormKind::ComponentMax] {
        assert_eq!(
            tol(n)
                .check(&finite_box(t.clone(), Mag::zero()), &Mag::zero())
                .unwrap(),
            FiniteCheck::Within
        );
        let over = t.add(&Mag::pow2(-111).unwrap()).unwrap();
        assert_eq!(
            tol(n)
                .check(&finite_box(over, Mag::zero()), &Mag::zero())
                .unwrap(),
            FiniteCheck::Over
        );
    }
    // v1: radius Mag::pow10_neg(14) (rounded up) passed against itself. 10^-14 is not dyadic.
    let r = Mag::pow10_neg_up(14).unwrap();
    assert!(r.to_rat().unwrap().unwrap() > q("1e-14"));
    let t14 = Tolerance::pow10_neg(14, NormKind::ComponentMax).unwrap();
    assert_eq!(
        t14.check(&finite_box(r, Mag::zero()), &Mag::zero())
            .unwrap(),
        FiniteCheck::Over
    );
    // The extra budget is part of the radius.
    assert_eq!(
        t14.check(
            &finite_box(Mag::zero(), Mag::zero()),
            &Mag::pow10_neg_up(14).unwrap()
        )
        .unwrap(),
        FiniteCheck::Over
    );
}

#[test]
fn mf3_component_max_versus_modulus() {
    // Both components at 0.8 * tol: within the component-max norm, outside the modulus budget.
    let r = Mag::from_rat_up(&q("4/5")).unwrap();
    let b = finite_box(r.clone(), r);
    let one = q("1");
    assert_eq!(
        Tolerance::new(one.clone(), NormKind::ComponentMax)
            .unwrap()
            .check(&b, &Mag::zero())
            .unwrap(),
        FiniteCheck::Within
    );
    assert_eq!(
        Tolerance::new(one, NormKind::Modulus)
            .unwrap()
            .check(&b, &Mag::zero())
            .unwrap(),
        FiniteCheck::Over
    );
    assert!(b.radius_modulus_up().unwrap().to_rat().unwrap().unwrap() > q("1.13"));
}

#[test]
fn mf3_infinite_budgets_and_radii_are_rejected() {
    let t = Tolerance::pow10_neg(14, NormKind::Modulus).unwrap();
    assert_eq!(
        t.check(&finite_box(Mag::infinite(), Mag::zero()), &Mag::zero())
            .unwrap(),
        FiniteCheck::Unbounded
    );
    assert_eq!(
        t.check(&finite_box(Mag::zero(), Mag::zero()), &Mag::infinite())
            .unwrap(),
        FiniteCheck::Unbounded
    );
    assert!(
        !Mag::infinite().le(&Mag::infinite()),
        "inf <= inf never passes"
    );
    assert!(Tolerance::new(BigRat::zero(), NormKind::Modulus).is_err());
    assert!(Tolerance::new(q("-1e-14"), NormKind::Modulus).is_err());
    // Through certify: an unknown finite budget blocks even a regular case.
    let p = 128;
    let inv = inventory(vec![col("c0", "0", 0, 0)]);
    let data = exact(&inv, &[(0, 0, 0, 0, "1")]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        None,
        &constants(&["1"], None, p),
        &ErrorBudget::unknown(),
        p,
    );
    let d = run(&inv, Some(&data), None, modes.clone(), finite.clone());
    assert!(
        matches!(
            d,
            EndpointDecision::Indeterminate {
                reason: IndeterminateReason::FinitePartUnbounded { eps: 0 },
                ..
            }
        ),
        "{d:?}"
    );
    // And the rounded-up 1e-14 radius is over the exact 1e-14 budget.
    let mut f = finite;
    f[0].budget = ErrorBudget {
        boundary: Mag::pow10_neg_up(14).unwrap(),
        ..ErrorBudget::inside_boxes()
    };
    let d = run(&inv, Some(&data), None, modes, f);
    assert!(
        matches!(
            d,
            EndpointDecision::Indeterminate {
                reason: IndeterminateReason::FinitePartOverBudget { .. },
                ..
            }
        ),
        "{d:?}"
    );
}

// =============================================================== must_fix #4

#[test]
fn mf4_huge_decimal_exponent_is_an_error_not_one() {
    assert!(matches!(
        BigRat::parse("1e-4294967296"),
        Err(ArithError::Limit { .. })
    ));
    assert!(matches!(
        GaussRat::parse("1e-4294967296,0"),
        Err(ArithError::Limit { .. })
    ));
    // v1 parsed it as exactly 1, so "1 - 1e-4294967296" vanished.
    assert_ne!(BigRat::parse("1e-4294967296").ok(), Some(BigRat::one()));
}

#[test]
fn mf4_signed_powers_are_widened_before_adding() {
    let e = shifted_exponent(&BigRat::zero(), i64::MIN, -1);
    assert!(ModeKey::new(e.clone(), 0).is_divergent());
    assert_eq!(e.to_string(), "-9223372036854775809");
    let e = shifted_exponent(&BigRat::from_i64(i64::MIN), i64::MAX, 1);
    assert!(ModeKey::new(e, 0).is_finite_part());
    // Through the inventory: lambda = i64::MIN, weight eta^(i64::MAX), k = 0, 1.
    let mut c = col("c-min", "0", 0, 1);
    c.exponent = ColumnExponent::Exact(RegulatedExponent {
        constant: BigRat::from_i64(i64::MIN),
        eps_coeff: BigRat::zero(),
    });
    let w = vec![WeightTerm {
        power: i64::MAX,
        log: 0,
        eps_order: 0,
        coeff: g("1"),
    }];
    let inv = ExpectedInventory::build(&spec(vec![c.clone()], w, (0, 0))).unwrap();
    assert_eq!(
        inv.divergent().keys().cloned().collect::<Vec<_>>(),
        vec![pole(0)]
    );
    assert_eq!(
        inv.finite()[&0].len(),
        1,
        "k = 1 is the finite part, not a divergent mode"
    );
    // A weight eta^(i64::MIN) needs an impossible prefix: a controlled error.
    let w = vec![WeightTerm {
        power: i64::MIN,
        log: 0,
        eps_order: 0,
        coeff: g("1"),
    }];
    assert!(matches!(
        ExpectedInventory::build(&spec(vec![col("c0", "0", 0, 1)], w, (0, 0))),
        Err(InventoryError::ShortPrefix { .. })
    ));
    // Epsilon orders near the i64 limits are rejected, never wrapped.
    let w = vec![WeightTerm {
        power: 0,
        log: 0,
        eps_order: i64::MAX,
        coeff: g("1"),
    }];
    let mut c = col("c0", "0", 0, 0);
    c.constant_eps = (1, 1);
    assert!(ExpectedInventory::build(&spec(vec![c], w, (i64::MAX - 1, i64::MAX))).is_err());
}

#[test]
fn mf4_f64_interval_nan_and_indeterminate_forms() {
    assert!(matches!(
        F64Interval::point(f64::NAN),
        Err(ArithError::InvalidFloat(_))
    ));
    assert!(F64Interval::new(0.0, f64::NAN).is_err());
    assert!(F64Interval::new(1.0, 0.0).is_err());
    let zero = F64Interval::point(0.0).unwrap();
    let inf = F64Interval::point(f64::INFINITY).unwrap();
    let prod = zero * inf;
    assert!(
        prod.is_entire() && prod.contains_zero(),
        "0 * inf widens to the whole line"
    );
    let s = inf + F64Interval::point(f64::NEG_INFINITY).unwrap();
    assert!(s.is_entire());
    // Overflow stays an enclosure.
    let big = F64Interval::point(f64::MAX).unwrap();
    let o = big + big;
    assert!(o.lo() == f64::MAX && o.hi() == f64::INFINITY);
}

#[test]
fn mf4_checked_interval_reciprocal_and_division() {
    let a = F64Interval::new(1.0, 2.0).unwrap();
    let b = F64Interval::new(3.0, 7.0).unwrap();
    let d = a.checked_div(b).unwrap();
    assert!(d.lo() <= 1.0 / 7.0 && 2.0 / 3.0 <= d.hi());
    assert!(d.lo() < 1.0 / 7.0 && 2.0 / 3.0 < d.hi(), "outward");
    let r = F64Interval::new(-4.0, -2.0).unwrap().recip().unwrap();
    assert!(r.lo() <= -0.5 && -0.25 <= r.hi());
    for z in [
        F64Interval::new(-1.0, 1.0).unwrap(),
        F64Interval::point(0.0).unwrap(),
        F64Interval::new(0.0, 3.0).unwrap(),
    ] {
        assert!(matches!(z.recip(), Err(ArithError::DivisionByZero(_))));
        assert!(a.checked_div(z).is_err());
    }
}

#[test]
fn mf4_dyadic_and_retry_domains_are_guarded() {
    assert!(Dyadic::pow2(i64::MAX).is_err());
    let big = Dyadic::pow2(crate::endpoint_cert::arith::MAX_EXP).unwrap();
    assert!(matches!(big.mul(&big), Err(ArithError::Limit { .. })));
    assert!(Ball::from_rat(&q("1/3"), 0).is_err());
    assert!(RetryPolicy::new(u32::MAX, u32::MAX, 0, 0, 3, 16).is_err());
    assert!(
        Mag::from_abs(&big)
            .unwrap()
            .mul(&Mag::from_abs(&big).unwrap())
            .is_err()
    );
}

// ============================================================ re-review MF-R1

/// Re-review MF-R1: `WeightTerm.log` was unbounded and the log degree was the
/// unchecked u32 sum `l + w.log`. With `max_log = 1`, `w.log = u32::MAX` and
/// `X[0,0,1,0] = 1` the mode `c0 log(eta)^(2^32)` is purely divergent; with
/// overflow checks off, `l = 1` wrapped to log degree 0 and the mode became the
/// finite part (CertifiedZero with no identity); with checks on it panicked.
/// The build is now a controlled error in every profile.
#[test]
fn mf_r1_weight_log_overflow_is_rejected() {
    let w = vec![WeightTerm {
        power: 0,
        log: u32::MAX,
        eps_order: 0,
        coeff: g("1"),
    }];
    let built = std::panic::catch_unwind(|| {
        ExpectedInventory::build(&spec(vec![col("c0", "0", 1, 0)], w, (0, 0)))
    });
    match built.expect("inventory build must not panic") {
        Err(InventoryError::TooLarge {
            what: "weight log degree",
            value,
            limit,
        }) => {
            assert_eq!(value, u64::from(u32::MAX));
            assert_eq!(limit, u64::from(crate::endpoint_cert::inventory::MAX_LOG));
        }
        other => panic!("{other:?}"),
    }
    // The first value past the cap is refused as well.
    let w = vec![WeightTerm {
        power: 0,
        log: crate::endpoint_cert::inventory::MAX_LOG + 1,
        eps_order: 0,
        coeff: g("1"),
    }];
    assert!(matches!(
        ExpectedInventory::build(&spec(vec![col("c0", "0", 1, 0)], w, (0, 0))),
        Err(InventoryError::TooLarge {
            what: "weight log degree",
            ..
        })
    ));
}

/// Policy at the cap: `w.log <= MAX_LOG` and `c.max_log <= MAX_LOG` are both
/// accepted, so log degrees up to `2 MAX_LOG` occur and all stay divergent. The
/// counterexample shape with an in-range weight log is never CertifiedZero.
#[test]
fn mf_r1_weight_log_at_the_cap_keeps_every_log_mode_divergent() {
    let max = crate::endpoint_cert::inventory::MAX_LOG;
    let w = vec![WeightTerm {
        power: 0,
        log: max,
        eps_order: 0,
        coeff: g("1"),
    }];
    let inv = ExpectedInventory::build(&spec(vec![col("c0", "0", max, 0)], w, (0, 0))).unwrap();
    let logs: Vec<u32> = inv.divergent().keys().map(|k| k.mode.log).collect();
    assert_eq!(logs, (max..=2 * max).collect::<Vec<_>>());
    // Every requested eps order has a finite entry; none may receive a log mode.
    assert_eq!(inv.finite().keys().copied().collect::<Vec<_>>(), vec![0]);
    assert!(
        inv.finite()[&0].is_empty(),
        "no log mode may reach the finite part"
    );
    // max_log = 1, w.log = MAX_LOG, X[0,0,1,0] = 1, c0 = 1 +- 1e-20, no rows.
    let p = 128;
    let w = vec![WeightTerm {
        power: 0,
        log: max,
        eps_order: 0,
        coeff: g("1"),
    }];
    let inv = ExpectedInventory::build(&spec(vec![col("c0", "0", 1, 0)], w, (0, 0))).unwrap();
    assert!(inv.finite()[&0].is_empty());
    let data = exact(&inv, &[(0, 0, 1, 0, "1")]);
    let sys = system(&inv, vec![]);
    let (modes, finite) = evidence(
        &inv,
        &data,
        Some(&sys),
        &constants(&["1"], Some(20), p),
        &ErrorBudget::inside_boxes(),
        p,
    );
    let d = run(&inv, Some(&data), Some(&sys), modes, finite);
    assert!(!d.is_certified_zero(), "{d:?}");
}

// =============================================================== must_fix #5

#[test]
fn mf5_divergence_and_conflict_are_terminal_and_never_retried() {
    let p = 236;
    let inv = inventory(vec![col("c0", "-1", 0, 1)]);
    let data = exact(&inv, &[(0, 0, 0, 0, "1")]);
    let policy = RetryPolicy::new(24, p, 38, 48, 3, 16).unwrap();
    let mut calls = 0;
    let (action, trail) = policy.run(|s| {
        calls += 1;
        let (modes, finite) = evidence(
            &inv,
            &data,
            None,
            &constants(&["1"], None, s.working_bits),
            &ErrorBudget::inside_boxes(),
            s.working_bits,
        );
        run(&inv, None, None, modes, finite)
    });
    assert_eq!(
        (action, calls, trail.len()),
        (NextAction::RejectDivergent, 1, 1)
    );
    // A conflict is terminal too.
    let sys = system(&inv, vec![row(&["1"], "0", "c = 0")]);
    let mut calls = 0;
    let (action, _) = policy.run(|s| {
        calls += 1;
        let (mut modes, finite) = evidence(
            &inv,
            &data,
            Some(&sys),
            &constants(&["1"], None, s.working_bits),
            &ErrorBudget::inside_boxes(),
            s.working_bits,
        );
        modes[0].witness = Some(vec![g("1")]);
        run(&inv, Some(&data), Some(&sys), modes, finite)
    });
    assert_eq!((action, calls), (NextAction::FailClosed, 1));
}

#[test]
fn mf5_immutable_schedule_distinguishes_cap_from_fresh_requests() {
    let policy = RetryPolicy::new(24, 236, 38, 48, 3, 16).unwrap();
    let ind = EndpointDecision::Indeterminate {
        reason: IndeterminateReason::DivergentModesUnresolved { keys: vec![] },
        reports: vec![],
    };
    // Fresh precision request from the immutable initial schedule.
    match policy.next(&ind, 0) {
        NextAction::Retry(s) => {
            assert_eq!(
                (s.attempt, s.working_bits, s.boundary_digits, s.series_order),
                (1, 262, 46, 64)
            )
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(
        policy.next(&ind, 3),
        NextAction::Withhold {
            attempts: 3,
            cause: WithholdCause::CapExhausted
        }
    );
    assert_eq!(
        policy.next(&ind, u32::MAX),
        NextAction::Withhold {
            attempts: u32::MAX,
            cause: WithholdCause::CapExhausted
        }
    );
    let unavailable = EndpointDecision::inventory_unavailable("replay");
    assert_eq!(
        policy.next(&unavailable, 0),
        NextAction::Withhold {
            attempts: 0,
            cause: WithholdCause::NotRetryable
        }
    );
    // The schedule never depends on what an evaluation returned.
    let (_, trail) = policy.run(|_| ind.clone());
    let bits: Vec<u32> = trail.iter().map(|(s, _)| s.working_bits).collect();
    assert_eq!(bits, vec![236, 262, 289, 316]);
    assert_eq!(policy.cap_bits(), 316);
}
