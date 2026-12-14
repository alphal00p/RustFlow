//! Regression tests for the integration defects of the endpoint gate found in
//! the independent review (OBJ-B1..B4, B6). Written against the API of
//! 8909d6cf, where the certification mode and tolerance are process-wide:
//! every test here changes that global state, so run them one at a time
//! (`--test-threads 1`, filter `endpoint_cert::tests::isolation`). On
//! 8909d6cf they reproduce the defects and fail.

use crate::endpoint_cert::rustflow::{self as gate, CertMode};
use crate::frobenius::{FrobeniusBasis, FrobeniusColumn, project_limit};
use crate::{
    ComplexFloat as C, Error, FlowOptions, Integral, IntegralFamily, KinematicPoint, Precision,
    PreparedFlow, Propagator, RunContext, RustRedBackend,
};
use std::sync::{Arc, Barrier};
use symbolica::prelude::*;

fn symbols() -> (Symbol, Symbol) {
    (
        symbol!("endpoint_isolation_tests::epsilon"),
        symbol!("endpoint_isolation_tests::eta"),
    )
}

/// One-component columns `(exponent, series length)` with unit coefficients.
fn basis(p: Precision, columns: &[(Atom, usize)]) -> FrobeniusBasis {
    FrobeniusBasis {
        columns: columns
            .iter()
            .map(|(exponent, len)| FrobeniusColumn {
                exponent: exponent.clone(),
                coefficients: vec![vec![vec![p.i(1)]]; *len],
            })
            .collect(),
        precision: p,
    }
}

fn project(b: &FrobeniusBasis, constants: &[C], weights: &[Atom]) -> crate::Result<C> {
    let (epsilon, eta) = symbols();
    project_limit(
        b,
        constants,
        weights,
        epsilon,
        eta,
        &ahash::HashMap::default(),
    )
}

fn withheld() -> Error {
    Error::EndpointWithheld {
        cause: "test".into(),
        reason: "test".into(),
    }
}

fn tadpole(name: &str) -> IntegralFamily {
    IntegralFamily {
        name: name.into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator {
            constant: Atom::num(-2),
            scalar_products: vec![Atom::num(1)],
        }],
        physical_propagators: 1,
        epsilon: symbol!("endpoint_isolation_tests::eps"),
        dimension: 4,
    }
}

fn scratch(tag: &str) -> std::path::PathBuf {
    std::env::temp_dir().join(format!(
        "endpoint-isolation-{tag}-{}-{:?}",
        std::process::id(),
        std::thread::current().id()
    ))
}

/// OBJ-B1: a completed sample checkpointed by an `off` run must not be
/// replayed as `Ok` when the same sample is requested under `enforce`.
#[test]
fn checkpoint_written_off_is_not_replayed_under_enforce() {
    let directory = scratch("checkpoint");
    let family = tadpole("endpoint_isolation_checkpoint");
    let integrals = [Integral(vec![1])];
    let epsilon = Rational::from((1, 100));
    let options = FlowOptions {
        sample_cache_directory: Some(directory.clone()),
        ..Default::default()
    };
    let backend = RustRedBackend::default();
    let p = Precision::decimal(options.digits + options.guard_digits).unwrap();
    let legacy = vec![p.rational(&Rational::from((1, 3)))];
    gate::set_mode(CertMode::Off);
    let first = crate::sample_checkpoint::evaluate(
        &family,
        &integrals,
        &epsilon,
        &options,
        &backend,
        None,
        || Ok(legacy.clone()),
    )
    .unwrap();
    assert_eq!(first, legacy);
    gate::set_mode(CertMode::Enforce);
    let enforced = crate::sample_checkpoint::evaluate(
        &family,
        &integrals,
        &epsilon,
        &options,
        &backend,
        None,
        || Err(withheld()),
    );
    gate::set_mode(CertMode::Off);
    let _ = std::fs::remove_dir_all(&directory);
    assert!(
        matches!(enforced, Err(Error::EndpointWithheld { .. })),
        "an off-mode checkpoint was released under enforce: {enforced:?}"
    );
}

fn ft_bubble() -> IntegralFamily {
    IntegralFamily {
        name: "endpoint_isolation_ft_bubble".into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        external_gram: vec![vec![Atom::num(-2)]],
        propagators: vec![
            Propagator {
                constant: Atom::num(-1),
                scalar_products: vec![Atom::num(1), Atom::new()],
            },
            Propagator {
                constant: Atom::num(-5),
                scalar_products: vec![Atom::num(1), Atom::num(2)],
            },
        ],
        physical_propagators: 2,
        epsilon: symbol!("endpoint_isolation_tests::ft_eps"),
        dimension: 4,
    }
}

/// OBJ-B1: the FT value memo must not serve an `off` value to an `enforce`
/// request of the same evaluator.
#[test]
fn ft_memo_written_off_is_not_replayed_under_enforce() {
    let family = ft_bubble();
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let ft = crate::ft::FtEvaluator::new(&backend, &context);
    let options = FlowOptions::default();
    let eps = Rational::from((1, 10));
    let target = Integral(vec![1, 1]);
    gate::set_mode(CertMode::Off);
    ft.evaluate(&family, &target, &eps, &options).unwrap();
    gate::set_mode(CertMode::Enforce);
    let enforced = ft.evaluate(&family, &target, &eps, &options);
    gate::set_mode(CertMode::Off);
    assert!(
        matches!(&enforced, Err(e) if e.is_terminal_endpoint()),
        "an off-mode FT memo value was released under enforce: {enforced:?}"
    );
}

/// OBJ-B2: a short series prefix under `enforce` is a terminal withhold, not
/// a retryable `Error::Accuracy` raised by the legacy loop before the gate.
#[test]
fn short_prefix_under_enforce_is_terminal() {
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(-3), 2)]);
    gate::set_mode(CertMode::Enforce);
    let result = project(&b, &[p.i(1)], &[Atom::num(1)]);
    gate::set_mode(CertMode::Off);
    assert!(
        matches!(&result, Err(e) if e.is_terminal_endpoint()),
        "{result:?}"
    );
}

/// OBJ-B2: a complex exponent under `enforce` reaches the gate (terminal
/// withhold), not an early `Error::Unsupported`.
#[test]
fn complex_exponent_under_enforce_is_terminal() {
    let p = Precision::decimal(40).unwrap();
    let exponent = Atom::num(symbolica::domains::float::Complex::new(
        Rational::from(-1),
        Rational::from(1),
    ));
    let b = basis(p, &[(exponent, 3)]);
    gate::set_mode(CertMode::Enforce);
    let result = project(&b, &[p.i(1)], &[Atom::num(1)]);
    gate::set_mode(CertMode::Off);
    assert!(
        matches!(&result, Err(e) if e.is_terminal_endpoint()),
        "{result:?}"
    );
}

/// OBJ-B6: an all-zero weight vector under `enforce` is not released as an
/// exact zero without passing the certificate (here: a complex exponent
/// that the inventory refuses).
#[test]
fn zero_weights_under_enforce_are_not_released_unchecked() {
    let p = Precision::decimal(40).unwrap();
    let exponent = Atom::num(symbolica::domains::float::Complex::new(
        Rational::from(-1),
        Rational::from(1),
    ));
    let b = basis(p, &[(exponent, 3)]);
    gate::set_mode(CertMode::Enforce);
    let result = project(&b, &[p.i(1)], &[Atom::new()]);
    gate::set_mode(CertMode::Off);
    assert!(
        matches!(&result, Err(e) if e.is_terminal_endpoint()),
        "{result:?}"
    );
}

/// OBJ-B3: a flow prepared at one rational regulator sample knows its
/// endpoint exponents only at that sample; `lift_exponents` guesses their
/// epsilon dependence. Under `enforce` the projection must refuse them as
/// sampled-only (no inventory), not certify against a guessed exact exponent.
#[test]
fn sampled_flow_exponents_are_not_taken_as_exact() {
    let family = tadpole("endpoint_isolation_sampled");
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let options = FlowOptions::default();
    let epsilon = Rational::from((1, 100));
    let flow = PreparedFlow::new_at_epsilon(
        &family,
        &[Integral(vec![1])],
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
        &epsilon,
    )
    .unwrap();
    gate::set_mode(CertMode::Enforce);
    let result = flow.evaluate(
        &epsilon,
        &options,
        &crate::boundary::OneLoopBoundary,
        &context,
    );
    gate::set_mode(CertMode::Off);
    match result {
        Err(Error::EndpointWithheld { reason, .. }) => {
            assert!(reason.contains("sampled"), "{reason}")
        }
        other => panic!("{other:?}"),
    }
}

/// OBJ-B4: the exact tolerance is the flow's requested accuracy
/// `10^-options.digits`, not a process-wide default of 14 digits.
#[test]
fn gate_tolerance_follows_the_flow_digits() {
    let options = FlowOptions {
        digits: 30,
        ..Default::default()
    };
    let family = tadpole("endpoint_isolation_digits");
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let flow = PreparedFlow::new(
        &family,
        &[Integral(vec![1])],
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
    )
    .unwrap();
    gate::set_mode(CertMode::Report);
    let value = flow.evaluate(
        &Rational::from((1, 10)),
        &options,
        &crate::boundary::OneLoopBoundary,
        &context,
    );
    gate::set_mode(CertMode::Off);
    assert!(value.is_ok(), "{value:?}");
    assert_eq!(gate::tolerance_digits(), options.digits);
}

/// OBJ-B4: two flows running at the same time with different modes each
/// get their own: an `off` flow keeps the legacy rule while an `enforce`
/// flow withholds.
#[test]
fn concurrent_flows_keep_their_own_mode() {
    let p = Precision::decimal(40).unwrap();
    let b = Arc::new(basis(p, &[(Atom::num(-1), 3)]));
    let barrier = Arc::new(Barrier::new(2));
    let run = |mode: CertMode, order: usize| {
        let b = b.clone();
        let barrier = barrier.clone();
        std::thread::spawn(move || {
            // The off flow configures first, the enforce flow second; both
            // then project.
            if order == 1 {
                barrier.wait();
            }
            gate::set_mode(mode);
            if order == 0 {
                barrier.wait();
            }
            let barrier2 = barrier.clone();
            barrier2.wait();
            let p = b.precision;
            project(&b, &[p.i(1)], &[Atom::num(1)])
        })
    };
    let off = run(CertMode::Off, 0);
    let enforce = run(CertMode::Enforce, 1);
    let off = off.join().unwrap();
    let enforce = enforce.join().unwrap();
    gate::set_mode(CertMode::Off);
    assert!(
        matches!(enforce, Err(Error::EndpointWithheld { .. })),
        "{enforce:?}"
    );
    assert!(
        matches!(&off, Err(Error::Numerical(m)) if m.contains("uncancelled")),
        "the off flow did not keep the legacy rule: {off:?}"
    );
}

/// Control (passes before and after): `report` keeps the legacy value and
/// the legacy error bit for bit.
#[test]
fn report_keeps_legacy_values_and_errors() {
    let p = Precision::decimal(40).unwrap();
    let regular = basis(p, &[(Atom::num(0), 3), (Atom::num(1), 2)]);
    let divergent = basis(p, &[(Atom::num(-1), 3)]);
    let constants = [p.parse("1.25", "-0.5").unwrap(), p.i(3)];
    gate::set_mode(CertMode::Off);
    let legacy = project(&regular, &constants, &[Atom::num(1), Atom::num(2)]).unwrap();
    let legacy_error = project(&divergent, &[p.i(1)], &[Atom::num(1)]).unwrap_err();
    gate::set_mode(CertMode::Report);
    let reported = project(&regular, &constants, &[Atom::num(1), Atom::num(2)]).unwrap();
    let reported_error = project(&divergent, &[p.i(1)], &[Atom::num(1)]).unwrap_err();
    gate::set_mode(CertMode::Off);
    assert_eq!(legacy, reported);
    assert_eq!(legacy_error.to_string(), reported_error.to_string());
}
