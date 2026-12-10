//! Probes of the shared exact-row cell: a barrier-released first use
//! from many threads, a cancelled first use, a clone, and complex rational
//! resonance decisions against the numerical test.
use super::recurrence::{RationalDifference, RationalExponent};
use super::*;
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Barrier};

#[test]
fn concurrent_first_use_keeps_one_row_set() -> Result<()> {
    let context = RunContext::default();
    for (index, (system, _)) in super::reuse_tests::fixtures().into_iter().enumerate() {
        for _ in 0..8 {
            let shared = system.prepare_frobenius(&context)?;
            let barrier = Barrier::new(32);
            let rows = std::thread::scope(|scope| {
                let jobs = (0..32)
                    .map(|_| {
                        scope.spawn(|| {
                            barrier.wait();
                            shared.exact_rows(&context)
                        })
                    })
                    .collect::<Vec<_>>();
                jobs.into_iter().map(|job| job.join().unwrap()).collect::<Result<Vec<_>>>()
            })?;
            let kept = shared.rows.0.get().expect("a stored row set");
            for row in &rows {
                assert!(Arc::ptr_eq(row, kept), "system {index}: a thread kept its own rows");
            }
            // A clone shares the stored rows; a fresh preparation builds equal ones.
            let clone = shared.clone();
            assert!(Arc::ptr_eq(clone.rows.0.get().unwrap(), kept));
            let fresh = system.prepare_frobenius(&context)?.exact_rows(&context)?;
            assert_eq!(fresh.source_values, kept.source_values);
            assert_eq!(fresh.condition_values, kept.condition_values);
            assert_eq!(format!("{:?}", fresh.prepared), format!("{:?}", kept.prepared), "system {index}");
        }
    }
    Ok(())
}

#[test]
fn cancelled_first_use_stores_nothing() -> Result<()> {
    let context = RunContext::default();
    let (system, parameter) = super::reuse_tests::fixtures().swap_remove(2);
    let shared = system.prepare_frobenius(&context)?;
    let flag = Arc::new(AtomicBool::new(true));
    let cancelled = RunContext {
        cancellation: crate::CancellationToken::from_flag(flag),
        ..Default::default()
    };
    assert!(shared.exact_rows(&cancelled).is_err());
    assert!(shared.rows.0.get().is_none(), "a cancelled build stored rows");
    let p = Precision::decimal(40)?;
    let values = ahash::HashMap::from_iter([(
        Atom::var(parameter.unwrap()),
        p.rational(&Rational::from((3, 8))),
    )]);
    assert!(shared.evaluate(p, &values, 8, &cancelled).is_err());
    assert!(shared.rows.0.get().is_none());
    let after = shared.evaluate(p, &values, 8, &context)?;
    let fresh = system.prepare_frobenius(&context)?.evaluate(p, &values, 8, &context)?;
    super::reuse_tests::assert_same(&after, &fresh, "after a cancelled first use");
    Ok(())
}

/// Complex rational exponents: `Far` must imply the numerical test is false,
/// at the lowest precisions the shortcut is used.
#[test]
fn complex_rational_differences() -> Result<()> {
    let parts = [(0, 1), (1, 1), (-3, 1), (1, 2), (1, 1024), (-1, 1024), (1, 1025), (1023, 1048576), (7, 3)];
    let values = ahash::HashMap::default();
    let (mut far, mut near, mut zero) = (0, 0, 0);
    for &are in &parts {
        for &aim in &parts {
            for &bre in &parts[..5] {
                for &bim in &parts {
                    let number = |re: (i64, i64), im: (i64, i64)| {
                        Atom::num(Rational::from(re)) + Atom::num(Rational::from(im)) * parse!("𝑖")
                    };
                    let (left, right) = (number(are, aim), number(bre, bim));
                    let (Some(a), Some(b)) = (RationalExponent::read(&left), RationalExponent::read(&right)) else {
                        panic!("{left} or {right} is not read as a complex rational");
                    };
                    for order in [0usize, 1, 3] {
                        let exact = (&left + Atom::num(order as i64) - &right).together().cancel();
                        match a.shifted_difference(order, &b) {
                            RationalDifference::Zero => {
                                assert!(exact.is_zero());
                                zero += 1;
                            }
                            RationalDifference::Far => {
                                assert!(!exact.is_zero());
                                for bits in [16, 17, 19, 20, 53, 402] {
                                    let p = Precision { bits };
                                    assert!(
                                        p.norm(&p.eval(&exact, &values)?) >= p.tolerance(p.bits / 4),
                                        "{left} + {order} - {right} at {bits} bits"
                                    );
                                }
                                far += 1;
                            }
                            RationalDifference::Near => {
                                assert!(!exact.is_zero());
                                near += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    eprintln!("complex differences: {zero} zero, {far} far, {near} near");
    assert!(zero > 10 && far > 1000 && near > 10);
    Ok(())
}
