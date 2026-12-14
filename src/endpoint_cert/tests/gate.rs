//! The RustFlow gate: exact specification from a Frobenius basis, decisions
//! on computed mode values, and the mapping onto terminal errors. These tests
//! never change the process-wide mode.

use crate::endpoint_cert::decision::{DivergenceProof, EndpointDecision, IndeterminateReason};
use crate::endpoint_cert::inventory::{ColumnExponent, InventoryKey};
use crate::endpoint_cert::rational::BigRat;
use crate::endpoint_cert::rustflow::{
    CertMode, certify_terms, expansion_spec, parse_mode, reason_kind, release,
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
                coefficients: vec![vec![vec![p.i(1)]; *logs]; *len],
            })
            .collect(),
        precision: p,
    }
}

fn terms(p: Precision, list: &[((i64, i64), usize, i64)]) -> BTreeMap<(Rational, usize), C> {
    list.iter()
        .map(|((n, d), log, v)| ((Rational::from((*n, *d)), *log), p.i(*v)))
        .collect()
}

fn decide(
    b: &FrobeniusBasis,
    weights: &[Atom],
    t: &BTreeMap<(Rational, usize), C>,
) -> EndpointDecision {
    let (epsilon, eta) = symbols();
    let spec = expansion_spec(b, weights, epsilon, eta).unwrap().unwrap();
    certify_terms(&spec, t, b.precision.bits, 14)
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
    let spec = expansion_spec(&b, &[Atom::num(1)], epsilon, eta)
        .unwrap()
        .unwrap();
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
    // All weights zero: the target is exactly zero, nothing to certify.
    assert!(
        expansion_spec(&b, &[Atom::new()], epsilon, eta)
            .unwrap()
            .is_none()
    );
}

#[test]
fn a_pole_without_exact_evidence_is_withheld_never_released() {
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(-1), 2, 1), (Atom::num(0), 2, 1)]);
    // The legacy rule saw a pole coefficient far below its relative
    // tolerance; that is no evidence of an exact cancellation.
    let mut t = terms(p, &[((0, 1), 0, 2)]);
    t.insert((Rational::from(-1), 0), p.parse("1e-80", "0").unwrap());
    let decision = decide(&b, &[Atom::num(1)], &t);
    match &decision {
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::DivergentModesUnresolved { keys },
            ..
        } => assert_eq!(keys.len(), 1),
        other => panic!("{other:?}"),
    }
    assert_eq!(
        reason_kind(&decision),
        "Indeterminate (DivergentModesUnresolved)"
    );
    let err = release(&decision, p.i(2)).unwrap_err();
    assert!(err.is_terminal_endpoint(), "{err}");
    assert!(matches!(err, Error::EndpointWithheld { .. }));
}

#[test]
fn a_zero_constant_does_not_remove_a_mode_from_the_inventory() {
    // The legacy projection skipped a column whose numerical constant was
    // zero before forming its keys; the inventory traverses it anyway.
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(-2), 3, 2), (Atom::num(0), 1, 1)]);
    let t = terms(p, &[((0, 1), 0, 5)]);
    match decide(&b, &[Atom::num(1)], &t) {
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
    let t = terms(p, &[((0, 1), 0, 7)]);
    let decision = decide(&b, &[Atom::num(1)], &t);
    assert!(matches!(
        decision,
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::FinitePartUnbounded { eps: 0 },
            ..
        }
    ));
    assert!(matches!(
        release(&decision, p.i(7)),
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
    let decision = decide(&b, &[Atom::num(1)], &terms(p, &[((0, 1), 0, 1)]));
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
    // eta^-3 needs powers 0..=3; only 0..=1 exist.
    let b = basis(p, &[(Atom::num(-3), 2, 1)]);
    let decision = decide(&b, &[Atom::num(1)], &BTreeMap::new());
    assert!(matches!(
        decision,
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::InventoryUnavailable { .. },
            ..
        }
    ));
    // A weight pole deepens the requirement: eta^-1 * eta^-1 needs power 2.
    let b = basis(p, &[(Atom::num(-1), 2, 1)]);
    let spec = expansion_spec(&b, &[Atom::num(1) / Atom::var(eta)], epsilon, eta)
        .unwrap()
        .unwrap();
    assert_eq!(spec.weights[0].power, -1);
    assert!(matches!(
        certify_terms(&spec, &BTreeMap::new(), p.bits, 14),
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::InventoryUnavailable { .. },
            ..
        }
    ));
    // More than 64 log powers: refused, never wrapped into the finite part.
    let b = basis(p, &[(Atom::num(0), 1, 70)]);
    assert!(matches!(
        decide(&b, &[Atom::num(1)], &BTreeMap::new()),
        EndpointDecision::Indeterminate {
            reason: IndeterminateReason::InventoryUnavailable { .. },
            ..
        }
    ));
}

#[test]
fn terminal_outcomes_map_to_terminal_errors() {
    let p = Precision::decimal(40).unwrap();
    let key = InventoryKey::new(BigRat::from_i64(-1), 0, 0);
    let divergent = EndpointDecision::CertifiedDivergent {
        key,
        proof: DivergenceProof::EnclosureExcludesZero,
        reports: vec![],
    };
    let err = release(&divergent, p.zero()).unwrap_err();
    assert!(matches!(err, Error::CertifiedDivergence { .. }));
    assert!(err.is_terminal_endpoint());
    assert!(
        err.to_string()
            .starts_with("certified endpoint divergence at ")
    );
    let zero = EndpointDecision::CertifiedZero {
        finite_parts: BTreeMap::new(),
        reports: vec![],
    };
    assert!(release(&zero, p.i(3)).is_ok());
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
