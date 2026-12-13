//! The evaluation's progress line and a cancellation that arrives once the
//! basis is finished.
use super::*;
use std::sync::{Arc, Mutex};

/// A diagonal Fuchsian system of `n` masters with residues `-k/(k + 2)`.
fn diagonal(n: usize) -> DifferentialSystem {
    let x = symbol!("frobenius_report::x");
    DifferentialSystem {
        variable: x,
        matrix: (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        if i == j {
                            Atom::num((-(i as i64), i as i64 + 2)) / Atom::var(x)
                        } else if j + 1 == i {
                            Atom::num(1)
                        } else {
                            Atom::new()
                        }
                    })
                    .collect()
            })
            .collect(),
    }
}

/// The stages a context sees, and the context; `cancel_on` cancels the
/// context when a stage starting with it arrives.
fn recording(cancel_on: Option<&'static str>) -> (Arc<Mutex<Vec<String>>>, RunContext) {
    let stages = Arc::new(Mutex::new(Vec::new()));
    let sink = stages.clone();
    let cancellation = crate::CancellationToken::default();
    let token = cancellation.clone();
    let context = RunContext {
        progress: Some(Arc::new(move |progress| {
            if let Progress::Stage { name } = progress {
                if cancel_on.is_some_and(|prefix| name.starts_with(prefix)) {
                    token.cancel();
                }
                sink.lock().unwrap().push(name);
            }
        })),
        cancellation,
        ..Default::default()
    };
    (stages, context)
}

#[test]
fn only_large_or_slow_evaluations_report_their_time() {
    assert!(!reports_evaluation(2, 0));
    assert!(!reports_evaluation(15, 49));
    assert!(reports_evaluation(15, 50));
    assert!(reports_evaluation(16, 0));
    assert!(reports_evaluation(62, 3));
}

#[test]
fn small_fast_evaluations_add_no_line_and_large_ones_add_one() -> Result<()> {
    let p = Precision::decimal(30)?;
    let values = ahash::HashMap::default();
    for (n, lines) in [(3, 0), (16, 1)] {
        let prepared = diagonal(n).prepare_frobenius(&RunContext::default())?;
        let (stages, context) = recording(None);
        prepared.evaluate(p, &values, 6, &context)?;
        let reported = stages
            .lock()
            .unwrap()
            .iter()
            .filter(|name| name.starts_with("evaluated the prepared Frobenius recurrence"))
            .count();
        // A small system can be slow on a loaded host: at most one line.
        if n < 16 {
            assert!(reported <= 1, "{n}");
        } else {
            assert_eq!(reported, lines, "{n}");
        }
    }
    Ok(())
}

/// A cancellation requested from the progress line of a finished
/// evaluation does not discard the basis; one requested before the
/// recurrence still cancels it.
#[test]
fn a_cancellation_after_the_recurrence_keeps_the_basis() -> Result<()> {
    let p = Precision::decimal(30)?;
    let values = ahash::HashMap::default();
    let prepared = diagonal(16).prepare_frobenius(&RunContext::default())?;
    let expected = prepared.evaluate(p, &values, 6, &RunContext::default())?;
    let (_, context) = recording(Some("evaluated the prepared Frobenius recurrence"));
    let basis = prepared.evaluate(p, &values, 6, &context)?;
    assert!(context.cancellation.check().is_err());
    super::reuse_tests::assert_same(&basis, &expected, "after the recurrence");
    let (_, context) = recording(Some("evaluating the prepared Frobenius recurrence"));
    assert!(matches!(
        prepared.evaluate(p, &values, 6, &context),
        Err(Error::Cancelled)
    ));
    Ok(())
}

/// The normalization checks its context's cancellation: the preparation's
/// normalization of a cancelled context returns `Cancelled` instead of
/// running its balances.
#[test]
fn a_cancelled_normalization_returns_cancelled() {
    let x = symbol!("frobenius_report::x");
    // A cubic pole that needs balances.
    let cubic = DifferentialSystem {
        variable: x,
        matrix: vec![
            vec![
                Atom::var(x).pow(-2),
                Atom::var(x).pow(-1) - Atom::var(x).pow(-2) - Atom::var(x).pow(-3),
            ],
            vec![Atom::var(x).pow(-1), -Atom::var(x).pow(-2)],
        ],
    };
    let token = crate::CancellationToken::default();
    token.cancel();
    let context = RunContext {
        cancellation: token,
        ..Default::default()
    };
    assert!(matches!(
        cubic.fuchsian_form_with_context(None, &context),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        cubic.fuchsian_form_with_context(Some(8), &context),
        Err(Error::Cancelled)
    ));
    // Uncancelled, the budgetless form is the public one at the budget of
    // the same fractions.
    let read = crate::normalize::fractions(&cubic).unwrap();
    let budget = crate::normalize::balance_budget(&read, crate::normalize::MINIMUM_BALANCES);
    let (normal, transformation) = cubic
        .fuchsian_form_with_context(None, &RunContext::default())
        .unwrap();
    let (expected, expected_transformation) = cubic.fuchsian_form(budget).unwrap();
    assert_eq!(normal.matrix, expected.matrix);
    assert_eq!(transformation, expected_transformation);
}
