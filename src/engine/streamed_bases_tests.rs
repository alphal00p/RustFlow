//! The streamed endpoint and check bases answer their consumers as the
//! full basis does: the same orders and prefix, the same point values bit
//! for bit with the MPFR digest sums (within their bound with the
//! fixed-width sums of real orders, and at real coordinates in `(0, 1]`,
//! where the full basis takes its real Horner form), including after a
//! retreat to another point, and a source-defect decision that agrees away
//! from the rounding level.
use super::*;
use crate::frobenius::stream::tests::{
    assert_point_sums, assert_points, fixed_terms, same_matrix, samples, systems, with_mpfr_digest,
};

#[test]
fn a_streamed_endpoint_answers_like_the_full_basis() -> Result<()> {
    with_mpfr_digest(|| endpoint(false))
}

#[test]
fn a_streamed_endpoint_with_fixed_width_sums_answers_within_their_bound() -> Result<()> {
    endpoint(true)
}

fn endpoint(fixed: bool) -> Result<()> {
    let context = RunContext::default();
    let mut passes = 0;
    for (index, (system, parameter)) in systems().into_iter().enumerate() {
        let prepared = system.prepare_frobenius(&context)?;
        let (digits, order) = (50, 20);
        let p = Precision::decimal(digits)?;
        for values in samples(parameter, p) {
            let label = format!("system {index}, {values:?}");
            let full = prepared.evaluate_with_fixed_sums(p, &values, order, &context)?;
            let compiled = system.compile(p, &values)?;
            let top = DefectRows::top_orders_at_origin(&compiled.polynomial_rows);
            let rows = DefectRows::at_origin(p, &compiled.polynomial_rows);
            let point = C::new(p.real(1) / 7, p.real(1) / 11);
            let nearer = C::new(p.real(1) / 13, p.real(-1) / 17);
            let before = fixed_terms();
            let streamed = StreamedEndpoint::new(
                &prepared,
                p,
                &values,
                order,
                &context,
                top,
                &point,
                |_| Ok(()),
                |_| 2,
            )?
            .expect("a complex point streams");
            let orders = full.orders()?;
            assert_eq!(streamed.orders()?, orders, "{label}");
            let span = orders - (order + 1);
            for (x, y) in streamed.prefix.columns.iter().zip(&full.columns) {
                assert_eq!(x.exponent, y.exponent, "{label}");
                assert_eq!(x.coefficients.len(), (3 + span).min(orders), "{label}");
                for (u, v) in x.coefficients.iter().zip(&y.coefficients) {
                    assert!(same_matrix(u, v), "{label}");
                }
            }
            // The first point, a retreat to a nearer one at a lower cut, and
            // back: each streams the same coefficients again.
            for (at, cut) in [
                (&point, truncated_powers(orders)),
                (&nearer, truncated_powers(orders) / 2),
                (&point, truncated_powers(orders)),
            ] {
                let (a, b) = streamed.split(at, &values, cut)?;
                let (c, d) = full.split(at, &values, cut)?;
                assert_points(fixed, &label, p, &a, &c, &full, at, &values, 0..cut);
                assert_points(fixed, &label, p, &b, &d, &full, at, &values, cut..orders);
                assert_eq!(fixed_terms() > before, fixed, "{label}: the fixed-width sums ran");
                let ones = vec![p.i(1); full.columns.len()];
                let constants = full.match_values(at, &ones, &values)?;
                for tolerance in [p.tolerance(digits / 2), p.tolerance(4)] {
                    let e = full.deficit(&rows, &values, &constants, at, &tolerance);
                    let s = streamed.deficit(&rows, &values, &constants, at, &tolerance);
                    match (&e, &s) {
                        (Ok(e), Ok(s)) if e.abs() > 1.0 || s.abs() > 1.0 => {
                            assert_eq!(*e > 0.0, *s > 0.0, "{label}: {e} {s}");
                        }
                        _ => assert_eq!(e.is_ok(), s.is_ok(), "{label}: {e:?} {s:?}"),
                    }
                }
                passes += 1;
            }
            // The defect is read at the latest matching point only.
            assert!(
                streamed
                    .deficit(&rows, &values, &vec![p.i(1); full.columns.len()], &nearer, &p.tolerance(4))
                    .is_err()
            );
            // A real coordinate streams: its values within their bound of
            // the exact sum (as the full basis' Horner values), and the same
            // defect decision away from the rounding level.
            let real = C::new(p.real(1) / 2, p.real(0));
            let at_real = StreamedEndpoint::new(
                &prepared,
                p,
                &values,
                order,
                &context,
                top,
                &real,
                |_| Ok(()),
                |_| 2,
            )?
            .expect("a real coordinate streams");
            let cut = truncated_powers(orders);
            let (a, b) = at_real.split(&real, &values, cut)?;
            let (c, d) = full.split(&real, &values, cut)?;
            for (sums, range) in [(&a, 0..cut), (&b, cut..orders), (&c, 0..cut), (&d, cut..orders)] {
                assert_point_sums(&label, p, sums, &full, &real, &values, range);
            }
            let ones = vec![p.i(1); full.columns.len()];
            let constants = full.match_values(&real, &ones, &values)?;
            for tolerance in [p.tolerance(digits / 2), p.tolerance(4)] {
                let e = full.deficit(&rows, &values, &constants, &real, &tolerance);
                let s = at_real.deficit(&rows, &values, &constants, &real, &tolerance);
                match (&e, &s) {
                    (Ok(e), Ok(s)) if e.abs() > 1.0 || s.abs() > 1.0 => {
                        assert_eq!(*e > 0.0, *s > 0.0, "{label}: {e} {s}");
                    }
                    _ => assert_eq!(e.is_ok(), s.is_ok(), "{label}: {e:?} {s:?}"),
                }
            }
            // An exponent that does not lift keeps the full basis.
            let kept = |point: &C, fails: bool| {
                StreamedEndpoint::new(
                    &prepared,
                    p,
                    &values,
                    order,
                    &context,
                    top,
                    point,
                    |_| if fails { Err(Error::Numerical("unlifted".into())) } else { Ok(()) },
                    |_| 2,
                )
                .map(|s| s.is_none())
            };
            assert!(kept(&point, true)?, "{label}");
            assert!(kept(&real, true)?, "{label}");
        }
    }
    assert!(passes > 30);
    Ok(())
}

#[test]
fn streamed_check_points_are_the_full_basis_values() -> Result<()> {
    with_mpfr_digest(|| check_points(false))
}

#[test]
fn streamed_check_points_with_fixed_width_sums_are_within_their_bound() -> Result<()> {
    check_points(true)
}

fn check_points(fixed: bool) -> Result<()> {
    let context = RunContext::default();
    let mut compared = 0;
    for (index, (system, parameter)) in systems().into_iter().enumerate() {
        let prepared = system.prepare_frobenius(&context)?;
        let (digits, order) = (40, 16);
        let p = Precision::decimal(digits)?;
        let w = Precision { bits: p.bits + 96 };
        for values in samples(parameter, p) {
            let label = format!("system {index}, {values:?}");
            let wide = values
                .iter()
                .map(|(k, v)| (k.clone(), C::new(w.real(0) + &v.re, w.real(0) + &v.im)))
                .collect::<ahash::HashMap<_, _>>();
            let z = [(1, 7, 1, 11), (-1, 5, 1, 9), (1, 3, -1, 4), (0, 1, 1, 8)]
                .map(|(a, b, c, d)| C::new(w.real(a) / b, w.real(c) / d));
            let streamed =
                stream_points(&prepared, p, &values, order, &context, &z, w, &wide, |_| Ok(()))?
                    .expect("complex points stream");
            let mut basis = prepared.evaluate_with_fixed_sums(p, &values, order, &context)?;
            basis.precision = w;
            let orders = basis.orders()?;
            let full = CheckBasis::Full { basis: basis.clone(), _charge: None };
            assert_eq!(streamed.exponents(), full.exponents(), "{label}");
            for (i, z) in z.iter().enumerate() {
                let label = format!("{label}, point {i}");
                let (a, b) = (streamed.matrix(i, z, &wide)?, full.matrix(i, z, &wide)?);
                assert_points(fixed, &label, w, &a, &b, &basis, z, &wide, 0..orders);
                compared += 1;
            }
            // Real coordinates stream, within the bound of the exact sum.
            let real = [C::new(w.real(1) / 2, w.real(0)), C::new(w.real(1), w.real(0))];
            let at_real =
                stream_points(&prepared, p, &values, order, &context, &real, w, &wide, |_| Ok(()))?
                    .expect("real points stream");
            for (i, z) in real.iter().enumerate() {
                let label = format!("{label}, real point {i}");
                assert_point_sums(&label, w, &at_real.matrix(i, z, &wide)?, &basis, z, &wide, 0..orders);
                assert_point_sums(&label, w, &full.matrix(i, z, &wide)?, &basis, z, &wide, 0..orders);
                compared += 1;
            }
            let none = |z: &[C], fails: bool| {
                stream_points(&prepared, p, &values, order, &context, z, w, &wide, |_| {
                    if fails { Err(Error::Numerical("unlifted".into())) } else { Ok(()) }
                })
                .map(|s| s.is_none())
            };
            assert!(none(&z, true)?, "{label}");
            assert!(none(&real, true)?, "{label}");
        }
    }
    assert!(compared > 40);
    Ok(())
}

/// Review E6 H1: every pass of a streamed endpoint and the stream of check
/// points are admitted as Frobenius streams, and what they keep (the
/// endpoint's prefix and latest digest, the points' digest) stays charged
/// for what it holds until it is dropped. Governed streams give the same
/// values as ungoverned ones.
#[test]
fn endpoint_and_check_streams_are_admitted_and_their_digests_charged() -> Result<()> {
    use crate::governor::{Phase, estimate};
    let dags = crate::reduction::SymbolicDags::for_workers(
        2,
        crate::MemoryBudget {
            bytes: 1 << 30,
            source: crate::MemoryBudgetSource::Request,
        },
    );
    let ungoverned = RunContext::default();
    let context = ungoverned.with_symbolic_dags(&dags);
    let governor = dags.governor();
    let streams = || governor.stats().admissions[Phase::FrobeniusStream as usize];
    let (system, parameter) = systems().into_iter().next().expect("a system");
    let prepared = system.prepare_frobenius(&ungoverned)?;
    let (digits, order) = (50, 20);
    let p = Precision::decimal(digits)?;
    let values = samples(parameter, p).into_iter().next().expect("a sample");
    let compiled = system.compile(p, &values)?;
    let top = DefectRows::top_orders_at_origin(&compiled.polynomial_rows);
    let point = C::new(p.real(1) / 7, p.real(1) / 11);
    let nearer = C::new(p.real(1) / 13, p.real(-1) / 17);
    let endpoint = |context| {
        StreamedEndpoint::new(&prepared, p, &values, order, context, top, &point, |_| Ok(()), |_| 2)
            .map(|s| s.expect("a complex point streams"))
    };
    let reference = endpoint(&ungoverned)?;
    assert_eq!((streams(), governor.reserved()), (0, 0));
    let streamed = endpoint(&context)?;
    let held = |s: &StreamedEndpoint<'_>| {
        estimate::retained(s.prefix_values + s.latest.borrow().2.held_values(), p)
    };
    assert_eq!(streamed.prefix_values, held_values(&streamed.prefix));
    assert!(streamed.prefix_values > 0);
    assert_eq!(streams(), 1);
    assert_eq!(governor.reserved(), held(&streamed), "the prefix and digest are charged");
    assert_eq!(governor.stats().charges, 1);
    let orders = reference.orders()?;
    for (pass, (at, cut)) in [
        (&nearer, truncated_powers(orders) / 2),
        (&point, truncated_powers(orders)),
    ]
    .into_iter()
    .enumerate()
    {
        let (a, b) = streamed.split(at, &values, cut)?;
        let (c, d) = reference.split(at, &values, cut)?;
        assert!(same_matrix(&a, &c) && same_matrix(&b, &d), "pass {pass}");
        // Each retreat is admitted and replaces the charge of the latest
        // digest; the charge stays one.
        assert_eq!(streams(), 2 + pass);
        assert_eq!(governor.reserved(), held(&streamed), "pass {pass}");
        assert_eq!(governor.stats().charges, 1);
    }
    drop(streamed);
    assert_eq!(governor.reserved(), 0, "the endpoint's charge ends with it");
    // Check points are held at their wider precision.
    let w = Precision { bits: p.bits + 96 };
    let wide = values
        .iter()
        .map(|(k, v)| (k.clone(), C::new(w.real(0) + &v.re, w.real(0) + &v.im)))
        .collect::<ahash::HashMap<_, _>>();
    let z = [(1, 7, 1, 11), (-1, 5, 1, 9)].map(|(a, b, c, d)| C::new(w.real(a) / b, w.real(c) / d));
    let check = |context| {
        stream_points(&prepared, p, &values, order, context, &z, w, &wide, |_| Ok(()))
            .map(|s| s.expect("complex points stream"))
    };
    let reference = check(&ungoverned)?;
    let checked = check(&context)?;
    assert_eq!(streams(), 4);
    let CheckBasis::Points { digest, .. } = &checked else {
        panic!("a streamed check basis");
    };
    assert_eq!(governor.reserved(), estimate::retained(digest.held_values(), w));
    for (i, z) in z.iter().enumerate() {
        assert!(same_matrix(&checked.matrix(i, z, &wide)?, &reference.matrix(i, z, &wide)?));
    }
    drop(checked);
    assert_eq!(governor.reserved(), 0, "the points' charge ends with them");
    assert_eq!(governor.stats().charges, 2);
    // A full regenerated basis held past its admission is charged for what
    // it holds until it is dropped (Review E7 L6).
    let basis = prepared.evaluate_with_fixed_sums(p, &values, order, &ungoverned)?;
    let bytes = estimate::retained(held_values(&basis), p);
    assert!(bytes > 0);
    let full = CheckBasis::full(basis.clone(), &context);
    assert_eq!(governor.reserved(), bytes);
    assert_eq!(governor.stats().charges, 3);
    assert_eq!(full.exponents(), CheckBasis::Full { basis, _charge: None }.exponents());
    drop(full);
    assert_eq!(governor.reserved(), 0, "the full basis's charge ends with it");
    assert!(matches!(CheckBasis::full(prepared.evaluate(p, &values, order, &ungoverned)?, &ungoverned), CheckBasis::Full { _charge: None, .. }));
    Ok(())
}

/// The values a refined endpoint basis is admitted for
/// ([`values_through`] of the endpoint basis): exactly those of its orders
/// through the order it is evaluated to, and at least those of the
/// transformation's span past it, whose log powers the endpoint basis's
/// later orders bound; every value of a whole basis.
#[test]
fn a_refined_basis_holds_the_values_its_endpoint_counts() -> Result<()> {
    let context = RunContext::default();
    let mut compared = 0;
    for (index, (system, parameter)) in systems().into_iter().enumerate() {
        let prepared = system.prepare_frobenius(&context)?;
        let (digits, order) = (50, 20);
        let p = Precision::decimal(digits)?;
        for values in samples(parameter, p) {
            let label = format!("system {index}, {values:?}");
            let full = prepared.evaluate_with_fixed_sums(p, &values, order, &context)?;
            let orders = full.orders()?;
            let span = orders - (order + 1);
            assert_eq!(values_through(&full, orders), held_values(&full), "{label}");
            for refined_order in [0, 3, 8] {
                let refined = prepared.evaluate_with_fixed_sums(p, &values, refined_order, &context)?;
                let through = refined_order + 1;
                assert_eq!(
                    values_through(&refined, through),
                    values_through(&full, through),
                    "{label}, order {refined_order}"
                );
                assert!(
                    held_values(&refined) <= values_through(&full, through + span),
                    "{label}, order {refined_order}"
                );
                compared += 1;
            }
            // Orders past the basis's own count with its last order's.
            let last = full
                .columns
                .iter()
                .map(|column| column.coefficients.last().map_or(0, |rows| rows.iter().map(Vec::len).sum::<usize>()))
                .sum::<usize>() as u128;
            assert_eq!(values_through(&full, orders + 5), held_values(&full) + 5 * last, "{label}");
        }
    }
    assert!(compared > 10);
    Ok(())
}

/// Review E9 M-1: a full endpoint basis (a flow whose endpoint does not
/// stream) is admitted while it is evaluated and then charged for what it
/// holds, so the refined bases its projection asks for queue for the budget
/// as a streamed endpoint's do. Held as a running admission, as before, it
/// made each refinement nested: admitted at once beside it, whatever the
/// budget held.
#[test]
fn refinements_of_a_full_endpoint_basis_queue_for_the_budget() -> Result<()> {
    use crate::governor::{Phase, estimate};
    use std::sync::atomic::{AtomicBool, Ordering};
    let budget = 1usize << 30;
    let dags = crate::reduction::SymbolicDags::for_workers(
        2,
        crate::MemoryBudget {
            bytes: budget,
            source: crate::MemoryBudgetSource::Request,
        },
    );
    let ungoverned = RunContext::default();
    let context = ungoverned.with_symbolic_dags(&dags);
    let governor = dags.governor();
    let (system, parameter) = systems().into_iter().next().expect("a system");
    let prepared = system.prepare_frobenius(&ungoverned)?;
    let (digits, order) = (50, 20);
    let p = Precision::decimal(digits)?;
    let fine = Precision { bits: p.bits + p.bits / 2 };
    let values = samples(parameter, p).into_iter().next().expect("a sample");
    let n = system.matrix.len();
    let until = |done: &dyn Fn() -> bool| {
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(30);
        while !done() {
            assert!(std::time::Instant::now() < deadline, "timed out");
            std::thread::sleep(std::time::Duration::from_millis(2));
        }
    };
    // The endpoint basis, admitted and evaluated as the engine does: above
    // a tiny admission, as a production endpoint's (hundreds of MB) is,
    // whose admission makes this thread's later ones nested while it runs.
    let admitted = crate::governor::admit_in(&context, Phase::FrobeniusBasis, || {
        estimate::basis(n, n, order + 1, p).max(2 * crate::governor::TINY_ADMISSION)
    })?;
    assert!(crate::governor::holds_admission());
    let basis = prepared.evaluate_with_fixed_sums(p, &values, order, &ungoverned)?;
    let refined_values = values_through(&basis, 4);
    // Kept as a running admission (before Review E9 M-1): a refinement is
    // nested, admitted at once beside it without a look at the budget.
    let nested = governor.stats().nested;
    let beside = admit_refined(&context, refined_values, n, fine)?.expect("governed");
    assert!(!beside.waited());
    assert_eq!(governor.stats().nested, nested + 1);
    drop(beside);
    // Charged for what it holds once built.
    let charge = charge_full_endpoint(admitted, &basis);
    assert!(charge.is_some());
    assert!(!crate::governor::holds_admission());
    let held = estimate::retained(held_values(&basis), p);
    assert!(held > 0);
    assert_eq!(governor.reserved(), held, "the basis is charged for what it holds");
    // Another worker's phase takes the whole budget: the refinement waits
    // for it, and is admitted once it ends.
    let released = AtomicBool::new(false);
    std::thread::scope(|scope| -> Result<()> {
        let (taken_tx, taken_rx) = std::sync::mpsc::channel();
        let (release_tx, release_rx) = std::sync::mpsc::channel::<()>();
        let other = scope.spawn(move || {
            let reservation = governor
                .admit(Phase::Transport, || budget, &RunContext::default().cancellation)
                .expect("admitted next to a charge");
            taken_tx.send(()).expect("the test waits");
            release_rx.recv().expect("released");
            drop(reservation);
        });
        taken_rx.recv().expect("the other phase runs");
        let released = &released;
        let watcher = scope.spawn(move || {
            until(&|| governor.waiting() == 1);
            released.store(true, Ordering::SeqCst);
            release_tx.send(()).expect("the other phase waits");
        });
        let nested = governor.stats().nested;
        let refinement = admit_refined(&context, refined_values, n, fine)?.expect("governed");
        assert!(refinement.waited(), "the refinement queued for the budget");
        assert!(released.load(Ordering::SeqCst), "admitted only after the other phase ended");
        assert_eq!(governor.stats().nested, nested, "not nested");
        // Kept, it is charged for what it holds too.
        let refined = prepared.evaluate_refined(p, &values, 4, &ungoverned)?;
        let refined_charge = charge_full_endpoint(Some(refinement), &refined).expect("a charge");
        assert_eq!(refined_charge.bytes(), estimate::retained(held_values(&refined), p));
        assert_eq!(governor.reserved(), held + refined_charge.bytes());
        drop(refined_charge);
        other.join().expect("the other phase");
        watcher.join().expect("the watcher");
        Ok(())
    })?;
    drop(charge);
    assert_eq!(governor.reserved(), 0, "every charge ends with what it covers");
    Ok(())
}
