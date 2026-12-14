//! Regression tests for the integration defects of the endpoint gate found in
//! the independent review (OBJ-B1..B4, B6). The previous commit adds the
//! same scenarios against the process-wide mode API of 8909d6cf, where they
//! fail; here each flow carries its own [`EndpointPolicy`], so these tests
//! run in parallel with everything else.

use crate::endpoint_cert::rustflow::{CertMode, EndpointGate, EndpointPolicy};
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
                coefficients: vec![vec![vec![p.i(1); columns.len()]]; *len],
            })
            .collect(),
        precision: p,
    }
}

fn options(mode: CertMode) -> FlowOptions {
    FlowOptions {
        endpoint: EndpointPolicy::new(mode),
        ..Default::default()
    }
}

fn project(
    b: &FrobeniusBasis,
    constants: &[C],
    weights: &[Atom],
    options: &FlowOptions,
) -> crate::Result<C> {
    let (epsilon, eta) = symbols();
    project_limit(
        b,
        constants,
        weights,
        epsilon,
        eta,
        &ahash::HashMap::default(),
        &EndpointGate::for_flow(options),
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

/// OBJ-B1: a completed sample checkpointed by an `off` run is not replayed
/// under `enforce` or `report`; two enforcing policies that differ only in
/// their tolerance do not share samples; `off` keys are those of earlier
/// releases (an off checkpoint is still found).
#[test]
fn checkpoint_written_off_is_not_replayed_under_enforce() {
    let directory = scratch("checkpoint");
    let family = tadpole("endpoint_isolation_checkpoint");
    let integrals = [Integral(vec![1])];
    let epsilon = Rational::from((1, 100));
    let backend = RustRedBackend::default();
    let with = |mode: CertMode, tolerance: Option<u32>| FlowOptions {
        sample_cache_directory: Some(directory.clone()),
        endpoint: EndpointPolicy {
            tolerance_digits: tolerance,
            ..EndpointPolicy::new(mode)
        },
        ..Default::default()
    };
    let off = with(CertMode::Off, None);
    let p = Precision::decimal(off.digits + off.guard_digits).unwrap();
    let legacy = vec![p.rational(&Rational::from((1, 3)))];
    let run = |options: &FlowOptions, compute: &dyn Fn() -> crate::Result<Vec<C>>| {
        crate::sample_checkpoint::evaluate(
            &family, &integrals, &epsilon, options, &backend, None, compute,
        )
    };
    assert_eq!(run(&off, &|| Ok(legacy.clone())).unwrap(), legacy);
    // Warm off checkpoint, then enforce and report: both recompute.
    let enforced = run(&with(CertMode::Enforce, None), &|| Err(withheld()));
    let reported = run(&with(CertMode::Report, None), &|| Err(Error::Cancelled));
    // An enforce sample at another tolerance is a different request.
    let at_20 = with(CertMode::Enforce, Some(20));
    let at_30 = with(CertMode::Enforce, Some(30));
    let certified = vec![p.rational(&Rational::from((2, 3)))];
    run(&at_20, &|| Ok(certified.clone())).unwrap();
    let at_30_result = run(&at_30, &|| Err(Error::Cancelled));
    let at_20_again = run(&at_20, &|| unreachable!());
    // The off checkpoint is still the legacy entry.
    let off_again = run(&off, &|| unreachable!());
    let _ = std::fs::remove_dir_all(&directory);
    assert!(
        matches!(enforced, Err(Error::EndpointWithheld { .. })),
        "an off-mode checkpoint was released under enforce: {enforced:?}"
    );
    assert!(matches!(reported, Err(Error::Cancelled)), "{reported:?}");
    assert!(
        matches!(at_30_result, Err(Error::Cancelled)),
        "{at_30_result:?}"
    );
    assert_eq!(at_20_again.unwrap(), certified);
    assert_eq!(off_again.unwrap(), legacy);
}

/// The off-mode `Debug` of `FlowOptions` (which keys sample checkpoints) is
/// exactly the derived format of the struct before the policy field existed.
#[test]
fn off_mode_option_keys_are_unchanged() {
    // The struct as derived before the policy field existed.
    #[derive(Debug)]
    #[allow(dead_code)]
    struct FlowOptions<'a> {
        digits: &'a dyn std::fmt::Debug,
        guard_digits: &'a dyn std::fmt::Debug,
        arithmetic_guard_digits: &'a dyn std::fmt::Debug,
        series_order: &'a dyn std::fmt::Debug,
        pade: &'a dyn std::fmt::Debug,
        residual_arithmetic: &'a dyn std::fmt::Debug,
        boundary_error_strategy: &'a dyn std::fmt::Debug,
        local_coordinate: &'a dyn std::fmt::Debug,
        max_steps: &'a dyn std::fmt::Debug,
        step_size_strategy: &'a dyn std::fmt::Debug,
        max_precision_attempts: &'a dyn std::fmt::Debug,
        max_boundary_attempts: &'a dyn std::fmt::Debug,
        workers: &'a dyn std::fmt::Debug,
        dimension: &'a dyn std::fmt::Debug,
        recursion: &'a dyn std::fmt::Debug,
        mass_mode: &'a dyn std::fmt::Debug,
        prescription: &'a dyn std::fmt::Debug,
        refine_basis: &'a dyn std::fmt::Debug,
        skip_reduction: &'a dyn std::fmt::Debug,
        sampled_reduction: &'a dyn std::fmt::Debug,
        cache_directory: &'a dyn std::fmt::Debug,
        sample_cache_directory: &'a dyn std::fmt::Debug,
        reuse_samples: &'a dyn std::fmt::Debug,
        plan_cache: &'a dyn std::fmt::Debug,
    }
    let o = crate::FlowOptions {
        sample_cache_directory: Some("samples".into()),
        endpoint: EndpointPolicy::new(CertMode::Off),
        ..Default::default()
    };
    let legacy = FlowOptions {
        digits: &o.digits,
        guard_digits: &o.guard_digits,
        arithmetic_guard_digits: &o.arithmetic_guard_digits,
        series_order: &o.series_order,
        pade: &o.pade,
        residual_arithmetic: &o.residual_arithmetic,
        boundary_error_strategy: &o.boundary_error_strategy,
        local_coordinate: &o.local_coordinate,
        max_steps: &o.max_steps,
        step_size_strategy: &o.step_size_strategy,
        max_precision_attempts: &o.max_precision_attempts,
        max_boundary_attempts: &o.max_boundary_attempts,
        workers: &o.workers,
        dimension: &o.dimension,
        recursion: &o.recursion,
        mass_mode: &o.mass_mode,
        prescription: &o.prescription,
        refine_basis: &o.refine_basis,
        skip_reduction: &o.skip_reduction,
        sampled_reduction: &o.sampled_reduction,
        cache_directory: &o.cache_directory,
        sample_cache_directory: &o.sample_cache_directory,
        reuse_samples: &o.reuse_samples,
        plan_cache: &o.plan_cache,
    };
    assert_eq!(format!("{o:?}"), format!("{legacy:?}"));
    assert_eq!(format!("{o:#?}"), format!("{legacy:#?}"));
    let enforce = crate::FlowOptions {
        endpoint: EndpointPolicy::new(CertMode::Enforce),
        ..o.clone()
    };
    let text = format!("{enforce:?}");
    assert!(
        text.contains("enforce:tolerance=1e-20:norm=modulus"),
        "{text}"
    );
    assert!(text.contains(crate::endpoint_cert::rustflow::CERTIFICATE_PROVENANCE));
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

/// OBJ-B1: the FT value memo does not serve an `off` value to an `enforce`
/// request of the same evaluator.
#[test]
fn ft_memo_written_off_is_not_replayed_under_enforce() {
    let family = ft_bubble();
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let ft = crate::ft::FtEvaluator::new(&backend, &context);
    let eps = Rational::from((1, 10));
    let target = Integral(vec![1, 1]);
    ft.evaluate(&family, &target, &eps, &options(CertMode::Off))
        .unwrap();
    let enforce = options(CertMode::Enforce);
    let enforced = ft.evaluate(&family, &target, &eps, &enforce);
    assert!(
        matches!(&enforced, Err(e) if e.is_terminal_endpoint()),
        "an off-mode FT memo value was released under enforce: {enforced:?}"
    );
    let s = enforce.endpoint.statistics.snapshot();
    assert!(s.projections >= 1, "{s:?}");
    assert!(s.sites.keys().all(|k| k.contains("FT endpoint")), "{s:?}");
}

/// OBJ-B2: under `enforce` a short series prefix is a terminal withhold, not
/// a retryable `Error::Accuracy` from the legacy loop; under `report` the
/// decision is recorded first and the legacy error is kept.
#[test]
fn short_prefix_is_decided_before_the_legacy_loop() {
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(-3), 2)]);
    let enforce = options(CertMode::Enforce);
    let result = project(&b, &[p.i(1)], &[Atom::num(1)], &enforce);
    assert!(
        matches!(&result, Err(e) if e.is_terminal_endpoint()),
        "{result:?}"
    );
    let report = options(CertMode::Report);
    let legacy = project(&b, &[p.i(1)], &[Atom::num(1)], &options(CertMode::Off));
    let reported = project(&b, &[p.i(1)], &[Atom::num(1)], &report);
    assert!(matches!(legacy, Err(Error::Accuracy(_))), "{legacy:?}");
    assert_eq!(
        legacy.unwrap_err().to_string(),
        reported.unwrap_err().to_string()
    );
    let s = report.endpoint.statistics.snapshot();
    assert_eq!(s.projections, 1);
    assert_eq!(
        s.reasons.keys().collect::<Vec<_>>(),
        ["Indeterminate (InventoryUnavailable)"]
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
    let result = project(&b, &[p.i(1)], &[Atom::num(1)], &options(CertMode::Enforce));
    assert!(
        matches!(&result, Err(e) if e.is_terminal_endpoint()),
        "{result:?}"
    );
}

/// OBJ-B6: an all-zero weight vector under `enforce` is not released as an
/// exact zero without the certificate (whose inventory refuses an empty
/// target until a joint boundary system can be validated for it).
#[test]
fn zero_weights_under_enforce_are_not_released_unchecked() {
    let p = Precision::decimal(40).unwrap();
    let exponent = Atom::num(symbolica::domains::float::Complex::new(
        Rational::from(-1),
        Rational::from(1),
    ));
    for b in [basis(p, &[(exponent, 3)]), basis(p, &[(Atom::num(0), 3)])] {
        let result = project(&b, &[p.i(1)], &[Atom::new()], &options(CertMode::Enforce));
        assert!(
            matches!(&result, Err(e) if e.is_terminal_endpoint()),
            "{result:?}"
        );
    }
}

/// OBJ-B3: a flow prepared at one rational regulator sample knows its
/// endpoint exponents only at that sample. Under `enforce` the projection
/// refuses them as sampled-only, instead of certifying against the exponent
/// `lift_exponents` guessed; the symbolic-regulator flow reaches the
/// (unbounded) finite part instead.
#[test]
fn sampled_flow_exponents_are_not_taken_as_exact() {
    let family = tadpole("endpoint_isolation_sampled");
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let enforce = options(CertMode::Enforce);
    let epsilon = Rational::from((1, 100));
    let sampled = PreparedFlow::new_at_epsilon(
        &family,
        &[Integral(vec![1])],
        &KinematicPoint::default(),
        &backend,
        &enforce,
        &context,
        &epsilon,
    )
    .unwrap();
    match sampled.evaluate(
        &epsilon,
        &enforce,
        &crate::boundary::OneLoopBoundary,
        &context,
    ) {
        Err(Error::EndpointWithheld { reason, .. }) => {
            assert!(reason.contains("one sample only"), "{reason}")
        }
        other => panic!("{other:?}"),
    }
    let symbolic = PreparedFlow::new(
        &family,
        &[Integral(vec![1])],
        &KinematicPoint::default(),
        &backend,
        &enforce,
        &context,
    )
    .unwrap();
    match symbolic.evaluate(
        &epsilon,
        &enforce,
        &crate::boundary::OneLoopBoundary,
        &context,
    ) {
        Err(Error::EndpointWithheld { reason, .. }) => {
            assert!(reason.contains("unbounded radius"), "{reason}")
        }
        other => panic!("{other:?}"),
    }
}

/// OBJ-B4: the exact tolerance is the flow's requested accuracy
/// `10^-options.digits` (or its explicit override), never a process-wide
/// default; each flow counts only its own decisions.
#[test]
fn gate_tolerance_and_statistics_belong_to_the_flow() {
    let family = tadpole("endpoint_isolation_digits");
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let run = |options: &FlowOptions| {
        PreparedFlow::new(
            &family,
            &[Integral(vec![1])],
            &KinematicPoint::default(),
            &backend,
            options,
            &context,
        )
        .unwrap()
        .evaluate(
            &Rational::from((1, 10)),
            options,
            &crate::boundary::OneLoopBoundary,
            &context,
        )
    };
    let thirty = FlowOptions {
        digits: 30,
        ..options(CertMode::Report)
    };
    let override_25 = FlowOptions {
        digits: 30,
        endpoint: EndpointPolicy::new(CertMode::Report).with_tolerance_digits(25),
        ..Default::default()
    };
    let off = options(CertMode::Off);
    let a = run(&thirty).unwrap();
    let b = run(&override_25).unwrap();
    let legacy = run(&FlowOptions {
        digits: 30,
        ..off.clone()
    })
    .unwrap();
    // Report keeps the legacy value bit for bit.
    assert_eq!(a, legacy);
    assert_eq!(b, legacy);
    let s30 = thirty.endpoint.statistics.snapshot();
    let s25 = override_25.endpoint.statistics.snapshot();
    assert_eq!(
        s30.tolerance_digits.iter().copied().collect::<Vec<_>>(),
        [30]
    );
    assert_eq!(
        s25.tolerance_digits.iter().copied().collect::<Vec<_>>(),
        [25]
    );
    assert_eq!(s30.projections, s25.projections);
    assert!(s30.projections >= 1);
    assert_eq!(off.endpoint.statistics.snapshot().projections, 0);
    assert_eq!(s30.sites.keys().collect::<Vec<_>>(), ["target"]);
}

/// OBJ-B4: two flows running at the same time with different policies each
/// keep their own: the `off` flow keeps the legacy rule while the `enforce`
/// flow withholds, and only the enforcing flow counts a decision.
#[test]
fn concurrent_flows_keep_their_own_policy() {
    let p = Precision::decimal(40).unwrap();
    let b = Arc::new(basis(p, &[(Atom::num(-1), 3)]));
    let barrier = Arc::new(Barrier::new(2));
    let run = |options: FlowOptions| {
        let b = b.clone();
        let barrier = barrier.clone();
        std::thread::spawn(move || {
            barrier.wait();
            let p = b.precision;
            let result = project(&b, &[p.i(1)], &[Atom::num(1)], &options);
            (result, options.endpoint.statistics.snapshot())
        })
    };
    let off = run(options(CertMode::Off));
    let enforce = run(options(CertMode::Enforce));
    let (off, off_stats) = off.join().unwrap();
    let (enforce, enforce_stats) = enforce.join().unwrap();
    assert!(
        matches!(enforce, Err(Error::EndpointWithheld { .. })),
        "{enforce:?}"
    );
    assert!(
        matches!(&off, Err(Error::Numerical(m)) if m.contains("uncancelled")),
        "the off flow did not keep the legacy rule: {off:?}"
    );
    assert_eq!(off_stats.projections, 0);
    assert_eq!(enforce_stats.projections, 1);
}

/// `report` keeps the legacy value and the legacy error bit for bit, and
/// records one decision per projection.
#[test]
fn report_keeps_legacy_values_and_errors() {
    let p = Precision::decimal(40).unwrap();
    let regular = basis(p, &[(Atom::num(0), 3), (Atom::num(1), 2)]);
    let divergent = basis(p, &[(Atom::num(-1), 3)]);
    let constants = [p.parse("1.25", "-0.5").unwrap(), p.i(3)];
    let off = options(CertMode::Off);
    let report = options(CertMode::Report);
    let weights = [Atom::num(1), Atom::num(2)];
    let legacy = project(&regular, &constants, &weights, &off).unwrap();
    let legacy_error = project(&divergent, &[p.i(1)], &[Atom::num(1)], &off).unwrap_err();
    let reported = project(&regular, &constants, &weights, &report).unwrap();
    let reported_error = project(&divergent, &[p.i(1)], &[Atom::num(1)], &report).unwrap_err();
    assert_eq!(legacy, reported);
    assert_eq!(legacy_error.to_string(), reported_error.to_string());
    let s = report.endpoint.statistics.snapshot();
    assert_eq!(s.projections, 2);
    assert_eq!(s.indeterminate, 2);
}

/// A recursive boundary sub-flow reports its depth: a withhold there is not
/// a decision about the requested target.
#[test]
fn boundary_sub_flows_are_named_in_withholds() {
    let parent = options(CertMode::Enforce);
    let child = parent.endpoint.child();
    assert_eq!(parent.endpoint.site(), "target");
    assert_eq!(child.site(), "recursive boundary depth 1");
    assert!(child.statistics.same(&parent.endpoint.statistics));
    let p = Precision::decimal(40).unwrap();
    let b = basis(p, &[(Atom::num(0), 2)]);
    let child_options = FlowOptions {
        endpoint: child,
        ..Default::default()
    };
    match project(&b, &[p.i(1)], &[Atom::num(1)], &child_options) {
        Err(Error::EndpointWithheld { cause, .. }) => {
            assert!(cause.contains("recursive boundary depth 1"), "{cause}")
        }
        other => panic!("{other:?}"),
    }
}
