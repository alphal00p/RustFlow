use symbolica::prelude::*;
use symbolica_amflow::{
    BoundaryData, DifferentialSystem, Error, FlowOptions, Precision, Result, RunContext,
    StepSizeStrategy,
};

fn attempt(digits: u32, guard_digits: u32, max_steps: usize) -> Result<()> {
    attempt_with(digits, guard_digits, max_steps, StepSizeStrategy::Halving)
}

fn attempt_with(
    digits: u32,
    guard_digits: u32,
    max_steps: usize,
    step_size_strategy: StepSizeStrategy,
) -> Result<()> {
    let p = Precision::decimal(digits + guard_digits)?;
    let system = DifferentialSystem {
        variable: symbol!("continuation_budget::x"),
        matrix: vec![vec![Atom::one()]],
    };
    system.compile(p, &Default::default())?.transport(
        &BoundaryData {
            point: p.zero(),
            values: vec![p.i(1)],
        },
        &[p.i(1)],
        &FlowOptions {
            digits,
            guard_digits,
            series_order: 8,
            max_steps,
            step_size_strategy,
            ..Default::default()
        },
        &RunContext::default(),
    )?;
    Ok(())
}

#[test]
fn rejected_step_exhaustion_is_a_limit_not_an_accuracy_failure() {
    match attempt(20, 20, 1) {
        Err(Error::Limit(message)) => assert!(message.contains("0 accepted, 1 rejected")),
        other => panic!("expected exhausted continuation budget, got {other:?}"),
    }
}

#[test]
fn unresolved_tail_with_available_budget_remains_an_accuracy_failure() {
    match attempt(300, 50, 1000) {
        Err(Error::Accuracy(message)) => assert!(message.contains("32 local rejections")),
        other => panic!("expected a truncation accuracy failure, got {other:?}"),
    }
}

#[test]
fn predicted_tiny_steps_exhaust_the_budget_as_a_limit() {
    // Order 8 cannot meet 350 digits beyond a tiny radius. The halving policy
    // reports 32 local rejections; a tail-predicted proposal starts inside
    // that radius instead, so the step budget runs out first. Both are
    // failures: neither strategy accepts an unresolved Taylor tail.
    match attempt_with(300, 50, 1000, StepSizeStrategy::Predicted) {
        Err(Error::Limit(message)) => assert!(message.contains("budget"), "{message}"),
        other => panic!("expected exhausted continuation budget, got {other:?}"),
    }
}
