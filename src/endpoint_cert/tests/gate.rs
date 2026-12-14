//! The RustFlow gate: exact specification from a Frobenius basis, decisions
//! from boxed mode values, and the mapping onto terminal errors. Every gate
//! here carries its own policy; nothing is process-wide.

use crate::endpoint_cert::ball::{Ball, CBall};
use crate::endpoint_cert::decision::{DivergenceProof, EndpointDecision, IndeterminateReason};
use crate::endpoint_cert::inventory::{ColumnExponent, InventoryKey};
use crate::endpoint_cert::rational::BigRat;
use crate::endpoint_cert::rustflow::{
    CertMode, EndpointGate, EndpointPolicy, ExponentProvenance, expansion_spec, parse_mode,
    reason_kind, release,
};
use crate::frobenius::{FrobeniusBasis, FrobeniusColumn};
use crate::{ComplexFloat as C, Error, Precision};
use std::collections::BTreeMap;
use symbolica::prelude::*;

fn symbols() -> (Symbol, Symbol) {
    (
        symbol!("endpoint_gate_tests::epsilon"),
        symbol!("endpoint_gate_tests::eta"),
    )
}

/// One-component columns `(exponent, series length, logs per power)`.
fn basis(p: Precision, columns: &[(Atom, usize, usize)]) -> FrobeniusBasis {
    FrobeniusBasis {
        columns: columns
            .iter()
            .map(|(exponent, len, logs)| FrobeniusColumn {
                exponent: exponent.clone(),
                coefficients: vec![vec![vec![p.i(1); columns.len()]; *logs]; *len],
            })
            .collect(),
        precision: p,
    }
}

fn gate(mode: CertMode) -> EndpointGate {
    EndpointGate::standalone(EndpointPolicy::new(mode).with_tolerance_digits(14), "test")
}

/// Weights for the first components; the remaining ones are zero.
fn decide(b: &FrobeniusBasis, constants: &[C], weights: &[Atom]) -> EndpointDecision {
    let (epsilon, eta) = symbols();
    let mut weights = weights.to_vec();
    weights.resize(b.columns.len(), Atom::new());
    gate(CertMode::Enforce).decide(b, constants, &weights, epsilon, eta)
}

#[test]
fn mode_names_fail_closed() {
    assert_eq!(parse_mode("off"), CertMode::Off);
    assert_eq!(parse_mode(""), CertMode::Off);
    assert_eq!(parse_mode("report"), CertMode::Report);
    assert_eq!(parse_mode("enforce"), CertMode::Enforce);
    assert_eq!(parse_mode("Report"), CertMode::Enforce);
    assert_eq!(parse_mode("relaxed"), CertMode::Enforce);
}

#[test]
fn exponents_are_read_exactly_and_regulator_dependence_is_kept() {
    let (epsilon, eta) = symbols();
    let p = Precision::decimal(40).unwrap();
    let e = Atom::var(epsilon);
    let b = basis(
        p,
        &[
            (Atom::num(-1), 3, 1),
            (Atom::num(Rational::from((1, 2))), 2, 2),
            (Atom::num(-2) * e.clone() + Atom::num(1), 2, 1),
            (e.clone() * e.clone(), 2, 1),
        ],
    );
    let (spec, _) =
        expansion_spec(&gate(CertMode::Enforce), &b, &[Atom::num(1)], epsilon, eta).unwrap();
    let exact = |c: i64, d: i64, s: i64| {
        ColumnExponent::Exact(crate::endpoint_cert::inventory::RegulatedExponent {
            constant: BigRat::parse(&format!("{c}/{d}")).unwrap(),
            eps_coeff: BigRat::from_i64(s),
        })
    };
    assert_eq!(spec.columns[0].exponent, exact(-1, 1, 0));
    assert_eq!(spec.columns[1].exponent, exact(1, 2, 0));
    assert_eq!(spec.columns[1].max_log, 1);
    assert_eq!(spec.columns[2].exponent, exact(1, 1, -2));
    assert!(matches!(
        spec.columns[3].exponent,
        ColumnExponent::Symbolic(_)
    ));
    assert_eq!(spec.columns[0].series_order, 2);
    // All weights zero: no weight term, which the checker refuses.
    let (spec, _) =
        expansion_spec(&gate(CertMode::Enforce), &b, &[Atom::new()], epsilon, eta).unwrap();
    assert!(spec.weights.is_empty());
    // A sampled flow's exponents are sampled-only, never exact.
    let sampled = gate(CertMode::Enforce)
        .with_exponents(ExponentProvenance::SampledAt(Rational::from((1, 100))));
    let (spec, _) = expansion_spec(&sampled, &b, &[Atom::num(1)], epsilon, eta).unwrap();
    assert!(matches!(
        &spec.columns[2].exponent,
        ColumnExponent::SampledOnly(v) if *v == BigRat::parse("49/50").unwrap()
    ));
    assert!(matches!(
        spec.columns[0].exponent,
        ColumnExponent::SampledOnly(_)
    ));
}

#[test]
fn a_pole_without_exact_evidence_is_withheld_never_released() {
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(-1), 2, 1), (Atom::num(0), 2, 1)]);
    // The legacy rule saw a pole coefficient far below its relative
    // tolerance; that is no evidence of an exact cancellation.
    let constants = [p.parse("1e-80", "0").unwrap(), p.i(2)];
    let decision = decide(&b, &constants, &[Atom::num(1)]);
    match &decision {
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::DivergentModesUnresolved { keys },
            reports,
        } => {
            assert_eq!(keys.len(), 1);
            // The mode value is the boxed projection, not a legacy sum.
            let report = &reports[0];
            assert_eq!(report.key, InventoryKey::new(BigRat::from_i64(-1), 0, 0));
            assert!(!report.enclosure.is_bounded());
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(
        reason_kind(&decision),
        "Indeterminate (DivergentModesUnresolved)"
    );
    let err = release(&decision, p).unwrap_err();
    assert!(err.is_terminal_endpoint(), "{err}");
    assert!(matches!(err, Error::EndpointWithheld { .. }));
}

#[test]
fn a_zero_constant_does_not_remove_a_mode_from_the_inventory() {
    // The legacy projection skipped a column whose numerical constant was
    // zero before forming its keys; the inventory traverses it anyway.
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(-2), 3, 2), (Atom::num(0), 1, 1)]);
    match decide(&b, &[p.zero(), p.i(5)], &[Atom::num(1)]) {
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::DivergentModesUnresolved { keys },
            ..
        } => {
            // eta^-2, eta^-2 log, eta^-1, eta^-1 log and the log of eta^0.
            assert_eq!(keys.len(), 5, "{keys:?}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_regular_endpoint_without_error_budgets_is_not_released() {
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(0), 2, 1), (Atom::num(1), 2, 1)]);
    let decision = decide(&b, &[p.i(7), p.i(1)], &[Atom::num(1)]);
    assert!(matches!(
        decision,
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::FinitePartUnbounded { eps: 0 },
            ..
        }
    ));
    assert!(matches!(
        release(&decision, p),
        Err(Error::EndpointWithheld { .. })
    ));
}

#[test]
fn regulator_dependent_powers_are_withheld() {
    let (epsilon, _) = symbols();
    let p = Precision::decimal(40).unwrap();
    let b = basis(
        p,
        &[
            (Atom::num(0), 2, 1),
            (Atom::num(-1) * Atom::var(epsilon), 2, 1),
        ],
    );
    let decision = decide(&b, &[p.i(1), p.i(1)], &[Atom::num(1)]);
    assert!(matches!(
        decision,
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::UnsupportedRegulatorPower { .. },
            ..
        }
    ));
}

#[test]
fn a_short_series_prefix_or_symbolic_exponent_has_no_inventory() {
    let (epsilon, eta) = symbols();
    let p = Precision::decimal(40).unwrap();
    let unavailable = |d: &EndpointDecision| {
        matches!(
            d,
            EndpointDecision::Indeterminate {
                reason: IndeterminateReason::InventoryUnavailable { .. },
                ..
            }
        )
    };
    // eta^-3 needs powers 0..=3; only 0..=1 exist.
    let b = basis(p, &[(Atom::num(-3), 2, 1)]);
    assert!(unavailable(&decide(&b, &[p.i(1)], &[Atom::num(1)])));
    // A weight pole deepens the requirement: eta^-1 * eta^-1 needs power 2.
    let b = basis(p, &[(Atom::num(-1), 2, 1)]);
    let weight = Atom::num(1) / Atom::var(eta);
    let (spec, _) = expansion_spec(
        &gate(CertMode::Enforce),
        &b,
        std::slice::from_ref(&weight),
        epsilon,
        eta,
    )
    .unwrap();
    assert_eq!(spec.weights[0].power, -1);
    assert!(unavailable(&decide(&b, &[p.i(1)], &[weight])));
    // More than 64 log powers: refused, never wrapped into the finite part.
    let b = basis(p, &[(Atom::num(0), 1, 70)]);
    assert!(unavailable(&decide(&b, &[p.i(1)], &[Atom::num(1)])));
}

#[test]
fn weights_are_specialized_exactly_at_the_regulator_sample() {
    let (epsilon, eta) = symbols();
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(0), 3, 1)]);
    let e = Atom::var(epsilon);
    let third = Atom::num(Rational::from((1, 3)));
    // (eps - 1/3)/eta + 1: a pole at a generic sample, none at eps = 1/3.
    let weight = (e.clone() - third.clone()) / Atom::var(eta) + Atom::num(1);
    let at = |q: (i64, i64)| gate(CertMode::Enforce).at_sample(&Rational::from(q));
    let (spec, _) =
        expansion_spec(&at((1, 5)), &b, std::slice::from_ref(&weight), epsilon, eta).unwrap();
    assert_eq!(spec.weights[0].power, -1);
    let (spec, _) =
        expansion_spec(&at((1, 3)), &b, std::slice::from_ref(&weight), epsilon, eta).unwrap();
    assert_eq!(spec.weights[0].power, 0);
    // A denominator vanishing at the sample is refused, never divided by.
    let weight = Atom::num(1) / ((e.clone() - third) * Atom::var(eta) + Atom::num(1));
    assert!(expansion_spec(&at((1, 5)), &b, std::slice::from_ref(&weight), epsilon, eta).is_ok());
    let weight = Atom::num(1) / (e.clone() - Atom::num(Rational::from((1, 3))));
    assert!(expansion_spec(&at((1, 3)), &b, std::slice::from_ref(&weight), epsilon, eta).is_err());
    // Without a sample a regulator-dependent weight has no exact value.
    assert!(
        expansion_spec(
            &gate(CertMode::Enforce),
            &b,
            std::slice::from_ref(&weight),
            epsilon,
            eta
        )
        .is_err()
    );
    // Another free symbol is not an exact number.
    let weight = Atom::var(symbol!("endpoint_gate_tests::mass")) + Atom::num(1);
    assert!(expansion_spec(&at((1, 5)), &b, &[weight], epsilon, eta).is_err());
}

#[test]
fn folded_columns_follow_the_weight_support() {
    // Two components; target weights (1, eta^-1): Y = X_0 + eta^-1 X_1.
    let (epsilon, eta) = symbols();
    let p = Precision::decimal(40).unwrap();
    let column = FrobeniusColumn {
        exponent: Atom::num(0),
        coefficients: vec![
            vec![vec![p.i(2), p.i(3)]],
            vec![vec![p.i(5), p.i(7)]],
            vec![vec![p.i(11), p.i(13)]],
        ],
    };
    let b = FrobeniusBasis {
        columns: vec![column.clone(), column],
        precision: p,
    };
    let weights = [Atom::num(1), Atom::num(1) / Atom::var(eta)];
    let decision = gate(CertMode::Enforce).decide(&b, &[p.i(1), p.zero()], &weights, epsilon, eta);
    match &decision {
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::DivergentModesUnresolved { keys },
            reports,
        } => {
            // eta^-1 from the second weight; folded coefficient y_0 = 3.
            assert_eq!(keys, &[InventoryKey::new(BigRat::from_i64(-1), 0, 0)]);
            let mid = reports[0].enclosure.re.mid.to_rat().unwrap();
            assert_eq!(mid, BigRat::from_i64(3));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn terminal_outcomes_map_to_terminal_errors_and_only_a_certificate_releases() {
    let p = Precision::decimal(40).unwrap();
    let key = InventoryKey::new(BigRat::from_i64(-1), 0, 0);
    let divergent = EndpointDecision::CertifiedDivergent {
        key,
        proof: DivergenceProof::EnclosureExcludesZero,
        reports: vec![],
    };
    let err = release(&divergent, p).unwrap_err();
    assert!(matches!(err, Error::CertifiedDivergence { .. }));
    assert!(err.is_terminal_endpoint());
    assert!(
        err.to_string()
            .starts_with("certified endpoint divergence at ")
    );
    let three = CBall::real(Ball::from_rat(&BigRat::from_i64(3), p.bits).unwrap());
    let zero = EndpointDecision::CertifiedZero {
        finite_parts: BTreeMap::from([(0, three)]),
        reports: vec![],
    };
    assert_eq!(release(&zero, p).unwrap(), p.i(3));
    // A certificate without the eps^0 finite part never becomes a zero.
    let empty = EndpointDecision::CertifiedZero {
        finite_parts: BTreeMap::new(),
        reports: vec![],
    };
    assert!(matches!(
        release(&empty, p),
        Err(Error::EndpointConflict { .. })
    ));
    for legacy in [
        Error::Numerical("x".into()),
        Error::Accuracy("x".into()),
        Error::InsufficientPrecision {
            minimum_bits: 1,
            context: "x".into(),
        },
    ] {
        assert!(!legacy.is_terminal_endpoint());
    }
}

#[test]
fn a_projection_without_flow_digits_needs_an_explicit_tolerance() {
    let (epsilon, eta) = symbols();
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(0), 2, 1)]);
    let gate = EndpointGate::standalone(EndpointPolicy::new(CertMode::Enforce), "test");
    match gate.decide(&b, &[p.i(1)], &[Atom::num(1)], epsilon, eta) {
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::InventoryUnavailable { why },
            ..
        } => assert!(why.contains("no exact tolerance"), "{why}"),
        other => panic!("{other:?}"),
    }
    // The legacy physical_limit API under an enforcing policy withholds.
    let enforce =
        EndpointGate::standalone(EndpointPolicy::new(CertMode::Enforce), "physical_limit");
    assert!(matches!(
        b.physical_limit_with(&[p.i(1)], epsilon, &enforce),
        Err(Error::EndpointWithheld { .. })
    ));
}
