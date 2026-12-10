//! The streamed endpoint basis answers its consumers as the
//! full basis does: the same orders, prefix and point values bit for bit,
//! including after a retreat to another point, and a source-defect
//! decision that agrees away from the rounding level.
use super::*;
use crate::frobenius::stream::tests::{same_matrix, samples, systems};

#[test]
fn a_streamed_endpoint_answers_like_the_full_basis() -> Result<()> {
    let context = RunContext::default();
    let mut passes = 0;
    for (index, (system, parameter)) in systems().into_iter().enumerate() {
        let prepared = system.prepare_frobenius(&context)?;
        let (digits, order) = (50, 20);
        let p = Precision::decimal(digits)?;
        for values in samples(parameter, p) {
            let label = format!("system {index}, {values:?}");
            let full = prepared.evaluate(p, &values, order, &context)?;
            let compiled = system.compile(p, &values)?;
            let top = DefectRows::top_orders_at_origin(&compiled.polynomial_rows);
            let rows = DefectRows::at_origin(p, &compiled.polynomial_rows);
            let point = C::new(p.real(1) / 7, p.real(1) / 11);
            let nearer = C::new(p.real(1) / 13, p.real(-1) / 17);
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
                assert!(same_matrix(&a, &c) && same_matrix(&b, &d), "{label}");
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
            // A real unit coordinate or an exponent that does not lift keeps
            // the full basis.
            let real = C::new(p.real(1) / 2, p.real(0));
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
            assert!(kept(&real, false)?, "{label}");
            assert!(kept(&point, true)?, "{label}");
        }
    }
    assert!(passes > 30);
    Ok(())
}
