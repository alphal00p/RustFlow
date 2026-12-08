use symbolica_amflow::{local_coordinates::LocalCoordinate, symbolica::prelude::*, *};

#[test]
fn bracketed_identity_uses_fewer_charts_for_polynomial_solution() -> Result<()> {
    let p = Precision::decimal(70)?;
    let x = symbol!("bracket_polynomial::x");
    let system = DifferentialSystem {
        variable: x,
        matrix: vec![vec![Atom::num(2) / (Atom::num(1) + Atom::var(x))]],
    }
    .compile(p, &Default::default())?;
    let boundary = BoundaryData {
        point: p.zero(),
        values: vec![p.i(1)],
    };
    let mut results = Vec::new();
    for strategy in [StepSizeStrategy::Halving, StepSizeStrategy::Bracketed] {
        let answer = system.transport(
            &boundary,
            &[p.i(100)],
            &FlowOptions {
                step_size_strategy: strategy,
                local_coordinate: LocalCoordinate::Identity,
                digits: 40,
                guard_digits: 20,
                series_order: 12,
                max_steps: 3000,
                ..Default::default()
            },
            &RunContext::default(),
        )?;
        assert_eq!(answer.point, p.i(100));
        assert!(p.close(&answer.values[0], &p.i(10201), 45));
        assert_eq!(
            answer.diagnostics.predicate_evaluations,
            answer.diagnostics.steps
                + answer.diagnostics.rejected_steps
                + answer.diagnostics.superseded_successes
        );
        results.push(answer);
    }
    assert!(p.close(&results[0].values[0], &results[1].values[0], 45));
    eprintln!(
        "halving_charts={} bracketed_charts={}",
        results[0].diagnostics.steps, results[1].diagnostics.steps
    );
    assert!(results[1].diagnostics.steps < results[0].diagnostics.steps);
    Ok(())
}

#[test]
fn predicted_identity_uses_fewer_predicates_for_an_analytic_solution() -> Result<()> {
    // y' = y / (2 (1 + x)), y(0) = 1: y = sqrt(1 + x) has a branch point at -1,
    // so every chart has a genuine Taylor tail.
    let p = Precision::decimal(70)?;
    let x = symbol!("predicted_sqrt::x");
    let system = DifferentialSystem {
        variable: x,
        matrix: vec![vec![
            Atom::num(1) / (Atom::num(2) * (Atom::num(1) + Atom::var(x))),
        ]],
    }
    .compile(p, &Default::default())?;
    let boundary = BoundaryData {
        point: p.zero(),
        values: vec![p.i(1)],
    };
    let exact = p.i(101).sqrt();
    let mut results = Vec::new();
    for strategy in [StepSizeStrategy::Halving, StepSizeStrategy::Predicted] {
        let answer = system.transport(
            &boundary,
            &[p.i(100)],
            &FlowOptions {
                step_size_strategy: strategy,
                local_coordinate: LocalCoordinate::Identity,
                digits: 40,
                guard_digits: 20,
                series_order: 40,
                max_steps: 3000,
                ..Default::default()
            },
            &RunContext::default(),
        )?;
        assert_eq!(answer.point, p.i(100));
        assert!(p.close(&answer.values[0], &exact, 45));
        assert_eq!(
            answer.diagnostics.predicate_evaluations,
            answer.diagnostics.steps + answer.diagnostics.rejected_steps
        );
        results.push(answer);
    }
    let (halving, predicted) = (&results[0].diagnostics, &results[1].diagnostics);
    eprintln!(
        "halving charts={} predicates={}; predicted charts={} predicates={}",
        halving.steps,
        halving.predicate_evaluations,
        predicted.steps,
        predicted.predicate_evaluations
    );
    // The tail margin buys a few more, shorter charts, but each first
    // proposal passes instead of being halved from the pole cap.
    assert!(predicted.rejected_steps < halving.rejected_steps);
    assert!(predicted.predicate_evaluations < halving.predicate_evaluations);
    assert!(p.close(&results[0].values[0], &results[1].values[0], 45));
    Ok(())
}
