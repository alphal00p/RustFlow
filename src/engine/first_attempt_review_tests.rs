//! First-attempt guard sizing and the matching room: properties an
//! independent review of both checked, and the inputs it found.
use super::infinity_match::{gaining_candidates, matching_candidates, matching_room};
use super::*;

// ------------------------------------------------------------ matching room

/// The candidates planned from the moved radius are at `ratio` and `4
/// ratio` matching radii whatever the unmoved outer start is, so an outer
/// start within `8 ratio` had a retreat within a factor two of the start or
/// beyond it. `gaining_candidates` drops it and always keeps the sized
/// match.
#[test]
fn moved_candidates_start_nearer_than_the_unmoved_outer_start() -> Result<()> {
    let p = Precision::decimal(80)?;
    let path = [p.complex(-1, -2)];
    let os = p.real(1);
    let mut rooms = 0;
    for ratio in [8_i64, 16, 22] {
        for outer in [2, 3, 4, 8, 9, 16]
            .map(|k| k * ratio)
            .into_iter()
            .chain([4 * ratio - 1])
        {
            let start = p.complex(0, -outer);
            let Some(room) = matching_room(p, &start, &path, &os, ratio) else {
                continue;
            };
            rooms += 1;
            let moved = ComplexFloat::new(p.real(0), -room);
            let planned = matching_candidates(p, &moved, &path, &os, ratio);
            assert_eq!(planned.len(), 2, "ratio {ratio}, outer {outer}");
            let kept = gaining_candidates(p, &start, planned)
                .iter()
                .map(|candidate| p.norm(&candidate.start).to_f64())
                .collect::<Vec<_>>();
            assert!(
                !kept.is_empty(),
                "ratio {ratio}, outer {outer}: the sized match is dropped"
            );
            // The matching point is on the contour, just off the ray.
            assert!(
                (ratio as f64..1.02 * ratio as f64).contains(&kept[0]),
                "ratio {ratio}, outer {outer}: {kept:?}"
            );
            for radius in &kept[1..] {
                assert!(
                    2.0 * radius < outer as f64,
                    "ratio {ratio}, outer {outer}: {kept:?}"
                );
            }
            // The retreat at four ratios survives only beyond eight ratios.
            assert_eq!(
                kept.len() == 2,
                outer > 8 * ratio,
                "ratio {ratio}, outer {outer}"
            );
        }
    }
    assert_eq!(rooms, 21);
    Ok(())
}

/// The room window and the unmoved candidates are those of the code before
/// 08999c6c for every start that has a candidate: `matching_room` declines.
#[test]
fn holds_a_start_with_any_candidate_is_never_moved() -> Result<()> {
    let p = Precision::decimal(80)?;
    let path = [p.complex(-1, -2)];
    let os = p.real(1);
    for ratio in [8_i64, 9, 16, 22, 31, 64, 200] {
        for outer in (1..=4000).map(|k| k * 7 + 1) {
            let start = p.complex(0, -outer);
            let own = matching_candidates(p, &start, &path, &os, ratio);
            let room = matching_room(p, &start, &path, &os, ratio);
            assert!(
                own.is_empty() || room.is_none(),
                "ratio {ratio} outer {outer}"
            );
            if let Some(room) = room {
                assert!(room > p.norm(&start), "ratio {ratio} outer {outer}");
            }
        }
    }
    Ok(())
}

// ------------------------------------------------- first-attempt guard sizing

fn production_options() -> FlowOptions {
    FlowOptions {
        digits: 20,
        guard_digits: 53,
        ..FlowOptions::default()
    }
}
/// The estimate may at most double the working precision: the guard is
/// capped at the working digits, whatever the factor sum. Uncapped it was
/// 378 digits for a factor of `10^400` and overflowed the precision of the
/// evaluation for `10^2000000`.
#[test]
fn the_first_attempt_guard_is_capped_at_the_working_digits() -> Result<()> {
    let options = production_options();
    let working = options.digits + options.guard_digits;
    for factor_digits in [10.0, 400.0, 5_000.0, 2.0e6, f64::MAX] {
        let guard = transport_profile::divergent_bucket_guard(&options, factor_digits)?;
        assert!(
            guard <= working,
            "factor digits {factor_digits}: guard {guard}"
        );
        let mut sized = options.clone();
        sized.arithmetic_guard_digits = guard;
        sized.validate()?;
        Precision::decimal(sized.digits + sized.guard_digits + sized.arithmetic_guard_digits)?;
    }
    // Below the cap the rule is the excess over the working precision.
    let check = transport_profile::endpoint_check_digits(&options)?;
    assert_eq!(
        transport_profile::divergent_bucket_guard(&options, 30.0)?,
        (30.0 + f64::from(check) - f64::from(working)).ceil() as u32
    );
    assert_eq!(
        transport_profile::divergent_bucket_guard(&options, 400.0)?,
        working
    );
    Ok(())
}

/// digits the retry after the unsized attempt asked for, for the same hint,
/// and for strictly more than the sized attempt had.
#[test]
fn holds_a_retry_after_a_sized_attempt_is_never_below_the_unsized_retry() -> Result<()> {
    for (digits, guard_digits) in [(20_u32, 53_u32), (20, 0), (30, 53), (60, 53), (200, 40)] {
        let options = FlowOptions {
            digits,
            guard_digits,
            ..FlowOptions::default()
        };
        let nominal = digits + guard_digits;
        for guard in [0_u32, 1, 4, 11, 18, 49, 50, 51, 76, 120, 400] {
            let mut sized = options.clone();
            sized.arithmetic_guard_digits = guard;
            let pt =
                Precision::decimal(transport_profile::transport_digits(&sized, nominal + guard))?;
            let unsized_pt =
                Precision::decimal(transport_profile::transport_digits(&options, nominal))?;
            assert!(pt.bits >= unsized_pt.bits);
            // The check digits and the divergent-bucket floor do not move.
            assert_eq!(
                crate::ode::transport_check_digits(pt, &sized),
                crate::ode::transport_check_digits(unsized_pt, &options)
            );
            assert_eq!(
                transport_profile::working_precision(&sized)?.bits,
                transport_profile::working_precision(&options)?.bits
            );
            assert_eq!(
                transport_profile::endpoint_check_digits(&sized)?,
                transport_profile::endpoint_check_digits(&options)?
            );
            for excess in [0.0, 0.5, 9.2, 30.0, 100.0] {
                let hint = |bits: u32| {
                    bits.saturating_add(transport_profile::bits_for_digits(excess + 8.0))
                };
                let after_sized = transport_profile::retry_options(&sized, hint(pt.bits))?;
                let after_unsized =
                    transport_profile::retry_options(&options, hint(unsized_pt.bits))?;
                assert!(
                    after_sized.arithmetic_guard_digits >= after_unsized.arithmetic_guard_digits,
                    "{digits}+{guard_digits} guard {guard} excess {excess}"
                );
                assert!(after_sized.arithmetic_guard_digits > guard);
                assert_eq!(
                    (
                        after_sized.digits,
                        after_sized.guard_digits,
                        after_sized.series_order
                    ),
                    (options.digits, options.guard_digits, options.series_order)
                );
            }
        }
    }
    Ok(())
}
fn sunset() -> IntegralFamily {
    IntegralFamily {
        name: "first_attempt_review_sunset".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            crate::Propagator::quadratic(&[1, 0], &[], Atom::num(3), &[]).unwrap(),
            crate::Propagator::quadratic(&[0, 1], &[], Atom::new(), &[]).unwrap(),
            crate::Propagator::quadratic(&[1, 1], &[], Atom::new(), &[]).unwrap(),
        ],
        physical_propagators: 3,
        epsilon: symbol!("review_e_sunset::eps"),
        dimension: 4,
    }
}

fn sunset_flow(
    backend: &crate::RustRedBackend,
    options: &FlowOptions,
    context: &RunContext,
) -> Result<PreparedFlow> {
    PreparedFlow::new(
        &sunset(),
        &[Integral(vec![1, 1, 1])],
        &KinematicPoint::default(),
        backend,
        options,
        context,
    )
}

/// The unsized evaluation loop of 572a410f: `evaluate_with` without the
/// first-attempt rule.
fn evaluate_unsized(
    flow: &PreparedFlow,
    eps: &Rational,
    options: &FlowOptions,
    boundary: &dyn BoundaryProvider,
    context: &RunContext,
) -> Result<Vec<ComplexFloat>> {
    let mut current = options.clone();
    let ambiguity = Ambiguity::default();
    for retry in 0.. {
        ambiguity
            .retry
            .set(retry < transport_profile::LOCAL_PRECISION_RETRIES);
        match flow.evaluate_once(eps, &current, boundary, context, None, Some(&ambiguity)) {
            Err(Error::InsufficientPrecision { minimum_bits, .. })
                if retry < transport_profile::LOCAL_PRECISION_RETRIES =>
            {
                current = transport_profile::retry_options(&current, minimum_bits)?;
            }
            result => return result.map(|(values, _)| values),
        }
    }
    unreachable!()
}

/// A flow without divergent buckets is not sized, and its sized-rule
/// evaluation is the unsized one bit for bit: the estimate leaves no state
/// that the evaluation reads. Evaluated in both orders on fresh flows, so
/// the order of the endpoint and infinity preparations is covered too.
#[test]
fn holds_an_unsized_flow_is_bit_identical_with_the_estimate() -> Result<()> {
    let eps = Rational::from((1, 10));
    let options = FlowOptions {
        mass_mode: MassMode::Propagators(vec![0]),
        ..Default::default()
    };
    let backend = crate::RustRedBackend::default();
    let context = RunContext::default();
    let provider = || crate::recursive::RecursiveBoundary::new(&backend, &options, &context);
    // Estimate first (the reviewed order of preparations).
    let flow = sunset_flow(&backend, &options, &context)?;
    assert!(
        flow.first_attempt_options(&eps, &options, &context)?
            .is_none()
    );
    let with_rule = flow.evaluate(&eps, &options, &provider(), &context)?;
    // Never estimated: a fresh flow evaluated by the unsized loop.
    let fresh = sunset_flow(&backend, &options, &context)?;
    let without_rule = evaluate_unsized(&fresh, &eps, &options, &provider(), &context)?;
    assert_eq!(with_rule, without_rule);
    // And estimated only after an evaluation.
    assert!(
        fresh
            .first_attempt_options(&eps, &options, &context)?
            .is_none()
    );
    assert_eq!(
        fresh.evaluate(&eps, &options, &provider(), &context)?,
        without_rule
    );
    Ok(())
}

/// A single pole `K/eta` in a weight of a real flow is not sized, whatever
/// `K`: the same weight multiplies the next series coefficient into the
/// finite part, so `F_b / F_0` does not see `K`. The sized and the unsized
/// evaluation report the same divergence.
#[test]
fn holds_a_single_large_pole_on_a_real_flow_is_not_sized() -> Result<()> {
    let eps = Rational::from((1, 10));
    let options = FlowOptions {
        mass_mode: MassMode::Propagators(vec![0]),
        ..Default::default()
    };
    let backend = crate::RustRedBackend::default();
    let context = RunContext::default();
    let provider = || crate::recursive::RecursiveBoundary::new(&backend, &options, &context);
    let mut flow = sunset_flow(&backend, &options, &context)?;
    let master = flow.reduced.basis[0].clone();
    let pole = Atom::num(Integer::from(10).pow(400)) / Atom::var(flow.system.variable);
    let weight = flow.reduced.targets[0].entry(master).or_default();
    *weight = &*weight + &pole;
    assert!(
        flow.first_attempt_options(&eps, &options, &context)?
            .is_none()
    );
    let unsized_error =
        evaluate_unsized(&flow, &eps, &options, &provider(), &context).expect_err("a genuine pole");
    let sized_error = flow
        .evaluate(&eps, &options, &provider(), &context)
        .expect_err("a genuine pole");
    assert!(
        matches!(unsized_error, Error::Accuracy(_)),
        "{unsized_error}"
    );
    assert_eq!(unsized_error.to_string(), sized_error.to_string());
    Ok(())
}

/// The estimate on a flow, end to end. Its system is replaced by the
/// constant and regulated sectors of the author's unit test and its target
/// by `K/eta + 3` on the constant sector, whose series ends at its first
/// term: the bucket's factor is `K` against a finite part of 3.
///
/// Uncapped, `K = 10^400` sized the first attempt with some 380 guard
/// digits, and with `K = 10^2000000` the sized options passed `validate`
/// and the evaluation failed at once with `InvalidInput("precision
/// overflow")` before any of its own work or checks: the rule decided how
/// the evaluation fails. Capped, both get the working digits and the
/// evaluation ends as the unsized one does.
#[test]
fn an_enormous_estimate_does_not_decide_how_the_evaluation_fails() -> Result<()> {
    let eps = Rational::from((1, 1000));
    let options = FlowOptions {
        mass_mode: MassMode::Propagators(vec![0]),
        ..Default::default()
    };
    let backend = crate::RustRedBackend::default();
    let context = RunContext::default();
    let provider = || crate::recursive::RecursiveBoundary::new(&backend, &options, &context);
    let toy = |exponent: u64| -> Result<PreparedFlow> {
        let mut flow = sunset_flow(&backend, &options, &context)?;
        let eta = Atom::var(flow.system.variable);
        let epsilon = Atom::var(flow.family.epsilon);
        flow.system.matrix = vec![
            vec![Atom::new(), Atom::new()],
            vec![Atom::new(), -epsilon / &eta],
        ];
        let masters = vec![Integral(vec![1, 1, 1]), Integral(vec![2, 1, 1])];
        flow.reduced.targets = vec![crate::family::LinearCombination::from([
            (
                masters[0].clone(),
                Atom::num(Integer::from(10).pow(exponent)) / &eta + Atom::num(3),
            ),
            (masters[1].clone(), Atom::num(1) / &eta),
        ])];
        flow.reduced.basis = masters;
        Ok(flow)
    };
    let working = options.digits + options.guard_digits;
    let check = transport_profile::endpoint_check_digits(&options)?;
    // The uncapped rule would ask for this many digits.
    assert!((400.0 - 3f64.log10() + f64::from(check) - f64::from(working)).ceil() > 300.0);
    for exponent in [400, 2_000_000] {
        let sized = toy(exponent)?
            .first_attempt_options(&eps, &options, &context)?
            .expect("a sized first attempt");
        assert_eq!(sized.arithmetic_guard_digits, working, "K = 10^{exponent}");
    }
    // The evaluation ends as it does without the rule.
    let sized = toy(2_000_000)?.evaluate(&eps, &options, &provider(), &context);
    let plain = evaluate_unsized(&toy(2_000_000)?, &eps, &options, &provider(), &context);
    match (&sized, &plain) {
        (Ok(_), Ok(_)) => {}
        (Err(sized), Err(plain)) => assert_eq!(sized.to_string(), plain.to_string()),
        _ => panic!("the first-attempt rule decided how the evaluation ends: {sized:?}, {plain:?}"),
    }
    Ok(())
}
