//! Stage call counts of complete physical transports: every stage is entered
//! once per leaf operation, so the counts follow from the transport's own
//! diagnostics.
use std::collections::BTreeMap;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{CanonicalAlgebraicSystem, SquareRoot};
use symbolica_amflow::kinematics::KinematicSystem;
use symbolica_amflow::physical_transport::PhysicalTransport;
use symbolica_amflow::stage_timing::{Stage, StageTimes, collect};
use symbolica_amflow::transport_cache::*;
use symbolica_amflow::*;

fn policy() -> impl TransportCost {
    ScaledDistance {
        scales: BTreeMap::new(),
        admissible: |_: &CachedBoundary, _: &CachedPoint| Ok(true),
    }
}

fn print(label: &str, times: &StageTimes) {
    for (stage, seconds, calls) in times.stages() {
        eprintln!("{label}: {:>22} {calls:>5} {seconds:.4}", stage.name());
    }
    for pass in times.passes() {
        eprintln!("{label}: pass {pass:?}");
    }
}

/// Stage totals partition the collected time.
fn assert_partition(times: &StageTimes) {
    let sum: f64 = times.stages().map(|(_, seconds, _)| seconds).sum();
    assert!(sum <= times.total_seconds() + 1e-9);
    assert!((sum + times.unattributed_seconds() - times.total_seconds()).abs() < 1e-6);
}

#[test]
fn rational_transport_enters_each_leaf_stage_once_per_operation() -> Result<()> {
    let s = symbol!("stage_timing_rational::s");
    let system = KinematicSystem {
        epsilon: symbol!("stage_timing_rational::eps"),
        derivatives: BTreeMap::from([(
            s,
            vec![vec![parse!(
                "(1+stage_timing_rational::eps)/stage_timing_rational::s"
            )]],
        )]),
    };
    let engine = PhysicalTransport::new(
        system,
        &[parse!("stage_timing_rational::I")],
        &Atom::num(1),
        Prescription::PlusI0,
        "positive real s, principal logarithm",
    )?;
    let p = Precision::decimal(60)?;
    // The epsilon^0 coefficient alone: an ordinary system Y' = Y/s, the case
    // that the fundamental-matrix admission supports.
    let coefficients = vec![vec![p.i(1)]];
    let mut cache = RustFlowCache::default();
    cache.insert(CachedBoundary {
        identity: engine.identity().clone(),
        point: CachedPoint::Exact(BTreeMap::from([(s, Atom::num(1))])),
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 0)?,
        coefficients,
        accuracy: BoundaryAccuracy::supplied(
            40,
            p.bits,
            vec![vec![p.tolerance(45)]],
            "Y(s=1)=1 for Y=s",
        )?,
    })?;
    let options = FlowOptions {
        digits: 16,
        guard_digits: 14,
        boundary_error_strategy: BoundaryErrorStrategy::FundamentalMatrix,
        ..Default::default()
    };
    let (result, times) = collect(|| {
        engine.evaluate_to(
            &mut cache,
            &BTreeMap::from([(s, Atom::num(3))]),
            EpsilonRange::new(0, 0)?,
            &options,
            &RunContext::default(),
            &policy(),
        )
    });
    let result = result?;
    print("rational", &times);
    let diagnostics = &result.transport.as_ref().unwrap().diagnostics;
    eprintln!("rational diagnostics: {diagnostics:?}");
    assert_partition(&times);
    let passes = times.passes().len() as u64;
    assert_eq!(passes, 2);
    assert!(times.passes().iter().all(|pass| pass.completed));
    assert!(diagnostics.fundamental_boundary_charts > 0);
    assert_eq!(times.calls(Stage::SourceSelection), 1);
    assert_eq!(times.calls(Stage::PathAdmission), 1);
    assert_eq!(times.calls(Stage::Pullback), 1);
    // A rational connection has no exact preparation.
    assert_eq!(times.calls(Stage::ExactPreparation), 0);
    // The route's pole check, one compilation per profile and the one of the
    // uncertainty admission.
    assert_eq!(times.calls(Stage::Compilation), passes + 2);
    assert_eq!(times.calls(Stage::KernelSeries), 0);
    // One solution recurrence per chart; the fundamental-matrix recurrences
    // belong to the uncertainty admission.
    assert_eq!(
        times.calls(Stage::Recurrence),
        times.calls(Stage::ResidualChart)
    );
    // One chart per accepted step: a rejected trial halves the step on the
    // same chart. The diagnostics describe the last profile; both profiles
    // take four steps on this path, without rejected trials.
    assert_eq!(diagnostics.rejected_steps, 0);
    assert_eq!(
        times.calls(Stage::Recurrence),
        diagnostics.steps as u64 * passes
    );
    assert_eq!(times.calls(Stage::ProfileComparison), passes - 1);
    assert_eq!(times.calls(Stage::UncertaintyAdmission), 1);
    Ok(())
}

#[test]
fn canonical_transport_enters_each_leaf_stage_once_per_operation() -> Result<()> {
    let eps = symbol!("stage_timing_canonical::eps");
    let s = symbol!("stage_timing_canonical::s");
    let r = symbol!("stage_timing_canonical::r");
    let system = CanonicalAlgebraicSystem::new(
        eps,
        &[s],
        &[Atom::var(s) + Atom::var(r) + 1],
        &[vec![vec![Atom::one()]]],
        vec![SquareRoot {
            symbol: r,
            radicand: Atom::var(s),
        }],
    )?;
    let flow = RustFlow::new_canonical(
        system,
        &[Atom::var(symbol!("stage_timing_canonical::I"))],
        &Atom::one(),
        Prescription::PlusI0,
        "positive real s; no additional monodromy",
    )?;
    let germ = RootGerm {
        sheets: BTreeMap::from([(r, RootSheet::Principal)]),
    };
    let p = Precision::decimal(60)?;
    let mut bank = RustFlowCache::default();
    bank.insert(CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(BTreeMap::from([(s, Atom::num(1))]))
            .with_root_germ(germ.clone())?,
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 2)?,
        coefficients: vec![vec![p.i(1)], vec![p.zero()], vec![p.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            40,
            p.bits,
            vec![vec![p.tolerance(45)]; 3],
            "exact independent normalization Y(source)=1",
        )?,
    })?;
    let options = FlowOptions {
        digits: 16,
        guard_digits: 14,
        series_order: 48,
        ..Default::default()
    };
    let (result, times) = collect(|| {
        flow.evaluate_to(
            &mut bank,
            &BTreeMap::from([(s, Atom::num(4))]),
            Some(&germ),
            EpsilonRange::new(0, 2)?,
            &options,
            &RunContext::default(),
            &policy(),
        )
    });
    let result = result?;
    print("canonical", &times);
    let diagnostics = &result.transport.as_ref().unwrap().diagnostics;
    eprintln!("canonical diagnostics: {diagnostics:?}");
    assert_partition(&times);
    let passes = times.passes().len() as u64;
    assert_eq!(passes, 2);
    assert_eq!(times.calls(Stage::SourceSelection), 1);
    assert_eq!(times.calls(Stage::PathAdmission), 1);
    assert_eq!(times.calls(Stage::Pullback), 1);
    assert_eq!(times.calls(Stage::ExactPreparation), 1);
    // The route's pole check and one compilation per profile; the last
    // profile's compilation is reused by the uncertainty admission.
    assert_eq!(times.calls(Stage::Compilation), passes + 1);
    // Root series, solution recurrence and residual chart once per chart, and
    // one chart per accepted step: a rejected trial halves the step on the
    // same chart. The diagnostics describe the last profile; both profiles
    // take nine steps on this path, and the last one's rejected trials build
    // no chart.
    let charts = times.calls(Stage::KernelSeries);
    assert!(diagnostics.rejected_steps > 0);
    assert_eq!(charts, diagnostics.steps as u64 * passes);
    assert_eq!(times.calls(Stage::Recurrence), charts);
    assert_eq!(times.calls(Stage::ResidualChart), charts);
    assert_eq!(times.calls(Stage::ProfileComparison), passes - 1);
    assert_eq!(times.calls(Stage::UncertaintyAdmission), 1);
    Ok(())
}
