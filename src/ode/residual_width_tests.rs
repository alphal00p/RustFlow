use crate::ode::{
    CompiledSystem, DifferentialSystem, SeriesSystem, StepTrial,
    conditioning::ConditioningChart,
    integer_residual::AdaptiveResidual,
    recurrence::{Certificate, GuardDecision},
    residual::{OrdinaryResidualChart, RationalResidualChart},
    source::{ExactSourceResidual, Gaussian, bounds_fit_budget},
};
use crate::{
    ComplexFloat as C, Error, FlowDiagnostics, FlowOptions, Precision, ResidualArithmetic, Result,
    RunContext, local_coordinates::TaylorCoordinate,
};
use std::sync::Arc;
use symbolica::domains::float::RoundingDirection::Down;
use symbolica::prelude::*;

fn compile(p: Precision, variable: Symbol, matrix: Vec<Vec<Atom>>) -> Result<CompiledSystem> {
    DifferentialSystem { variable, matrix }.compile(p, &Default::default())
}

fn options() -> FlowOptions {
    FlowOptions {
        series_order: 7,
        residual_arithmetic: ResidualArithmetic::AdaptiveInteger,
        ..Default::default()
    }
}

#[test]
fn integer_local_budget_can_exceed_the_controller_budget_in_a_later_row() -> Result<()> {
    let p = Precision { bits: 32 };
    let system = compile(
        p,
        symbol!("width_budget::x"),
        vec![vec![Atom::zero(); 2]; 2],
    )?;
    let value = C::new(
        p.rational(&Rational::from((1_547_143_789_u64, 1_073_741_824_u64)))
            .re,
        p.rational(&Rational::from((1_u64, 1_073_741_824_u64))).re,
    );
    let values = [p.complex(2, 1), value];
    let tolerance = p.tolerance(5);
    let local = tolerance.mul_round(&values[1].re, p.bits, Down);
    let controller = tolerance.clone() * p.norm(&values[1]);
    assert_eq!(
        local.to_rational(),
        Rational::from((4_055_744_614_u64, 281_474_976_710_656_u64))
    );
    assert_eq!(
        controller.to_rational(),
        Rational::from((4_055_744_613_u64, 281_474_976_710_656_u64))
    );

    let context = RunContext::default();
    let center = p.zero();
    let generated = system.taylor_recurrence(&center, &values, 7, 1)?;
    let proof = Certificate::new(
        p,
        &system.exact_source_rows,
        &center,
        &generated,
        &context.cancellation,
    )?
    .unwrap();
    let step = p.scale(&p.i(1), 1, 4);
    assert!(proof.certify(p, &step, &values, &tolerance).is_some());
    assert!(matches!(
        proof.guard_legacy_arithmetic(p, &step, &values, &tolerance, &context.cancellation),
        GuardDecision::Inconclusive
    ));
    assert!(matches!(
        proof.guard_legacy_arithmetic(
            p,
            &step,
            &[values[0].clone(), p.i(1)],
            &tolerance,
            &context.cancellation
        ),
        GuardDecision::Accept(_)
    ));
    Ok(())
}

#[test]
fn masked_rejection_matches_the_original_bound_across_later_probes() -> Result<()> {
    let p = Precision { bits: 256 };
    let system = compile(
        p,
        symbol!("masked_width::x"),
        vec![vec![Atom::zero(); 2], vec![Atom::zero(), Atom::one()]],
    )?;
    let values = [p.complex(2, 1), p.complex(1, 1)];
    let tolerance = p.tolerance(30);
    let context = RunContext::default();
    let center = p.zero();
    let options = options();
    let generated = system.taylor_recurrence(&center, &values, options.series_order, 1)?;
    let proof = Certificate::new(
        p,
        &system.exact_source_rows,
        &center,
        &generated,
        &context.cancellation,
    )?
    .unwrap();
    let oversized = p.i(1);
    let GuardDecision::Reject {
        diagnostic_rows,
        witness,
        ..
    } = proof.guard_legacy_arithmetic(p, &oversized, &values, &tolerance, &context.cancellation)
    else {
        panic!("the exact high tail should force a rejection");
    };
    assert_eq!(diagnostic_rows, [1]);
    assert_eq!(witness, 1);

    let coefficients = Arc::new(generated.coefficients);
    let chart = OrdinaryResidualChart::from_recurrence(proof, &center, &coefficients, &context);
    let legacy = AdaptiveResidual::new(
        p,
        &system.exact_source_rows,
        &center,
        &coefficients,
        1,
        &context.cancellation,
    )?;
    let AdaptiveResidual::Integer {
        source: integer, ..
    } = &legacy
    else {
        panic!("the original adaptive chart should start with Integer arithmetic");
    };
    let ball = ExactSourceResidual::new(p, &system.exact_source_rows, &center, &coefficients, 1)?;
    let budget = Some((values.as_slice(), &tolerance));
    let expected = ball.defect_bounds(p, &oversized, budget)?;
    assert_eq!(legacy.defect_bounds(p, &oversized, budget)?, expected);
    let initial = chart.defect_bounds(&system, &oversized, budget, false)?;
    assert_eq!(initial, expected);
    assert_eq!(initial[1].to_string(), expected[1].to_string());

    for step in [
        p.scale(&oversized, 1, 65_536),
        p.scale(&oversized, 1, 32_768),
    ] {
        let bounds = chart.defect_bounds(&system, &step, budget, false)?;
        assert!(bounds.iter().all(|bound| *bound <= tolerance));
    }
    let out_of_guard = C::new(
        Float::from_raw(rug::Float::with_val(p.bits, 1) >> 40_000i32),
        p.real(0),
    );
    let integer_bounds = integer.defect_bounds(p, &out_of_guard, budget)?;
    assert!(bounds_fit_budget(p, &integer_bounds, &values, &tolerance));
    assert_eq!(
        legacy.defect_bounds(p, &out_of_guard, budget)?,
        integer_bounds
    );
    assert_eq!(
        chart.defect_bounds(&system, &out_of_guard, budget, false)?,
        integer_bounds
    );
    assert_eq!(
        chart.defect_bounds(&system, &oversized, budget, false)?,
        expected
    );

    context.cancellation.cancel();
    assert!(matches!(
        chart.defect_bounds(&system, &oversized, budget, false),
        Err(Error::Cancelled)
    ));
    Ok(())
}

#[test]
fn later_width_hint_takes_precedence_over_an_earlier_rejection() -> Result<()> {
    let p = Precision { bits: 1040 };
    let wide = Precision { bits: 1200 };
    let x = symbol!("late_width::x");
    let z = Atom::var(x);
    let third = Rational::from((1, 3));
    let half = Atom::num(Rational::from((1, 2)));
    let point_checks_cancel = z.clone().pow(8) * (&z - Atom::one()) * (&z - half);
    let mut system = compile(
        p,
        x,
        vec![
            vec![point_checks_cancel, Atom::zero(), Atom::zero()],
            vec![Atom::zero(); 3],
            vec![
                Atom::num(third.clone()),
                Atom::num(-third.clone()),
                Atom::zero(),
            ],
        ],
    )?;
    // Denominator clearing made both numerators integral. Keep the same
    // rational source using unit denominator to exercise genuine Ball width.
    let late = &mut system.exact_source_rows[2];
    late.denominator = vec![Gaussian::new(Rational::one(), Rational::zero())];
    late.denominator_factors.clear();
    late.entries = vec![
        (0, vec![Gaussian::new(third.clone(), Rational::zero())]),
        (1, vec![Gaussian::new(-third.clone(), Rational::zero())]),
    ];
    system.polynomial_rows[2].denominator = vec![p.i(1)];
    system.polynomial_rows[2].entries = vec![
        (0, vec![p.rational(&third)]),
        (1, vec![p.rational(&-third)]),
    ];

    let center = p.zero();
    let target = p.i(1);
    let seed = [wide.complex(1, 1), p.complex(1, 1), p.i(1)];
    let tolerance = Float::from_raw(rug::Float::with_val(p.bits, 1) >> 1200i32);
    let context = RunContext::default();
    let options = options();
    let (coefficients, chart) = system.identity_transport_chart(
        &center,
        &seed,
        options.series_order,
        &(),
        &options,
        &context,
    )?;
    assert!(matches!(chart, OrdinaryResidualChart::Recurrence(_)));
    let original_ball =
        ExactSourceResidual::new(p, &system.exact_source_rows, &center, &coefficients, 1)?;
    assert!(original_ball.defect_bounds(p, &target, None)?[0] > p.real(1));
    let legacy = OrdinaryResidualChart::Complete(RationalResidualChart::new_with_options(
        p,
        &system.exact_source_rows,
        &center,
        &coefficients,
        1,
        &options,
        &context,
    )?);
    let conditioning = ConditioningChart::new(p, &coefficients)?;
    for chart in [&legacy, &chart] {
        let trial = StepTrial {
            system: &system,
            chart,
            coordinate: &TaylorCoordinate::Identity,
            center: &center,
            delta: &target,
            target: &target,
            coefficients: &coefficients,
            tolerance: &tolerance,
            conditioning: &conditioning,
            conditioning_digits: 1,
            pade: None,
            context: &context,
            retained_bytes: 0,
        };
        match trial.evaluate(
            &target,
            &mut String::new(),
            &mut FlowDiagnostics::default(),
            false,
        ) {
            Err(Error::InsufficientPrecision {
                minimum_bits,
                context,
            }) => {
                assert_eq!(minimum_bits, 1234);
                assert_eq!(
                    context,
                    "exact-source residual enclosure in component 2 exceeds the local error budget"
                );
            }
            _ => panic!("the later native width must retain its original precision hint"),
        }
    }
    Ok(())
}
