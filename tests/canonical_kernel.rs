//! Single-pass transport through the path-independent canonical kernel.
//!
//! Every kernel result is compared with an analytic solution or with the
//! checked interface, and the difference must lie within the error the kernel
//! itself reports.
use std::collections::BTreeMap;
use symbolica::domains::float::RealLike;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{CanonicalAlgebraicSystem, KernelRequest, SquareRoot};
use symbolica_amflow::transport_cache::*;
use symbolica_amflow::{
    ComplexFloat, Error, FlowOptions, Precision, Prescription, Result, RunContext, RustFlow,
};

const NAMESPACE: &str = "canonical_kernel";

fn atom(text: &str) -> Atom {
    Atom::parse(text, NAMESPACE, Default::default()).unwrap()
}
fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => unreachable!(),
    }
}
fn point(values: &[(&str, &str)]) -> BTreeMap<Symbol, Atom> {
    values
        .iter()
        .map(|(name, value)| (symbol(name), atom(value)))
        .collect()
}
fn germ(sheets: &[(&str, RootSheet)]) -> RootGerm {
    RootGerm {
        sheets: sheets.iter().map(|(name, s)| (symbol(name), *s)).collect(),
    }
}
fn policy() -> impl TransportCost {
    ScaledDistance {
        scales: BTreeMap::new(),
        admissible: |_: &CachedBoundary, _: &CachedPoint| Ok(true),
    }
}
fn options(digits: u32, guard: u32) -> FlowOptions {
    FlowOptions {
        digits,
        guard_digits: guard,
        series_order: 64,
        ..Default::default()
    }
}

/// `dY = eps dlog(s + r + 1) Y` with `r^2 = s`: `Y = (L(s)/L(s0))^eps`.
fn logarithm_flow() -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("s")],
            &[atom("s + r + 1")],
            &[vec![vec![Atom::one()]]],
            vec![SquareRoot {
                symbol: symbol("r"),
                radicand: atom("s"),
            }],
        )?,
        &[atom("I")],
        &Atom::one(),
        Prescription::PlusI0,
        "positive real s; no additional monodromy",
    )
}

fn unit_seed(
    flow: &RustFlow<CanonicalAlgebraicSystem>,
    coordinates: BTreeMap<Symbol, Atom>,
    sheets: Option<RootGerm>,
    digits: u32,
) -> Result<CachedBoundary> {
    let p = Precision::decimal(80)?;
    let point = CachedPoint::Exact(coordinates);
    let point = match sheets {
        Some(sheets) => point.with_root_germ(sheets)?,
        None => point,
    };
    Ok(CachedBoundary {
        identity: flow.identity().clone(),
        point,
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 3)?,
        coefficients: vec![vec![p.i(1)], vec![p.zero()], vec![p.zero()], vec![p.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            digits,
            p.bits,
            vec![vec![p.real(0)]; 4],
            "exact independent normalization Y(source)=1",
        )?,
    })
}

/// `|a - b| <= allowed`, with both sides evaluated at high precision.
fn within(p: Precision, a: &ComplexFloat, b: &ComplexFloat, allowed: &Float) -> bool {
    p.norm(&p.sub(a, b)) <= *allowed
}

#[test]
fn kernel_reproduces_the_analytic_logarithm_series_in_both_arithmetics() -> Result<()> {
    let flow = logarithm_flow()?;
    let p = Precision::decimal(80)?;
    let range = EpsilonRange::new(0, 3)?;
    for (sheet, ratio) in [
        // L(9)/L(1) on the principal sheet is 13/3; with r -> -r it is 7/1.
        (RootSheet::Principal, (13, 3)),
        (RootSheet::Opposite, (7, 1)),
    ] {
        let sheets = germ(&[("r", sheet)]);
        let source = unit_seed(&flow, point(&[("s", "1")]), Some(sheets.clone()), 45)?;
        let logarithm = p.log(&p.div(&p.i(ratio.0), &p.i(ratio.1)));
        let expected = [
            p.i(1),
            logarithm.clone(),
            p.div(&p.powi(&logarithm, 2), &p.i(2)),
            p.div(&p.powi(&logarithm, 3), &p.i(6)),
        ];
        // 20 + 5 digits fit double-double arithmetic; 30 + 15 need MPFR.
        for (digits, guard, bits) in [(20, 5, 106), (30, 15, 0)] {
            let result = flow.transport_from(
                &source,
                &point(&[("s", "9")]),
                Some(&sheets),
                range,
                &options(digits, guard),
                &RunContext::default(),
            )?;
            let diagnostics = result.diagnostics.as_ref().unwrap();
            // The radicand vanishes at s = 0, one unit from the start, so
            // eight units of path cannot be one chart.
            assert!(diagnostics.steps > 1, "{diagnostics:?}");
            assert_eq!(diagnostics.precision_escalations, 0);
            if bits != 0 {
                assert_eq!(diagnostics.working_bits, bits);
            } else {
                assert!(diagnostics.working_bits > 106);
            }
            assert!(result.boundary.accuracy.verified_digits() >= digits);
            assert!(
                result
                    .boundary
                    .accuracy
                    .provenance()
                    .contains("single numerical pass")
            );
            for (order, expected) in expected.iter().enumerate() {
                let value = &result.boundary.coefficients[order][0];
                let reported = &result.transport_errors[order][0];
                assert!(
                    within(p, value, expected, reported),
                    "{sheet:?} digits {digits} order {order}: {value} vs {expected}, reported {reported}"
                );
                // The estimate is useful, not merely safe.
                assert!(reported.to_f64() < 10.0_f64.powi(-(digits as i32)));
                assert!(
                    result.boundary.accuracy.comparison_errors()[order][0] >= *reported,
                    "total error must include the transport error"
                );
            }
        }
    }
    Ok(())
}

/// Two variables, an imaginary and a real root, a phase letter, a quadratic
/// letter and noncommuting constant matrices.
fn mixed_flow() -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    let matrix = |rows: [[&str; 3]; 3]| {
        rows.iter()
            .map(|row| row.iter().map(|a| atom(a)).collect())
            .collect::<Vec<Vec<Atom>>>()
    };
    RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x"), symbol("y")],
            &[
                atom("x"),
                atom("y - x"),
                atom("(1 + u)/(1 - u)"),
                atom("v + 1"),
                atom("x^2 + y^2 + 1"),
            ],
            &[
                matrix([["1", "0", "0"], ["2", "-1", "0"], ["0", "0", "1/2"]]),
                matrix([["0", "1", "0"], ["0", "2", "0"], ["1", "0", "-1"]]),
                matrix([["0", "0", "1"], ["0", "0", "0"], ["3", "0", "0"]]),
                matrix([["1", "0", "0"], ["0", "1", "1"], ["0", "0", "0"]]),
                matrix([["0", "0", "0"], ["1/3", "0", "0"], ["0", "2", "0"]]),
            ],
            vec![
                SquareRoot {
                    symbol: symbol("u"),
                    radicand: atom("-x"),
                },
                SquareRoot {
                    symbol: symbol("v"),
                    radicand: atom("1 + x*y"),
                },
            ],
        )?,
        &[atom("J1"), atom("J2"), atom("J3")],
        &Atom::one(),
        Prescription::PlusI0,
        "x, y > 0 with y > x; explicit root germ",
    )
}

fn mixed_seed(
    flow: &RustFlow<CanonicalAlgebraicSystem>,
    sheets: &RootGerm,
    digits: u32,
) -> Result<CachedBoundary> {
    let p = Precision::decimal(80)?;
    let value = |re: (i64, i64), im: (i64, i64)| {
        p.add(
            &p.scale(&p.i(re.0), 1, re.1),
            &p.scale(&p.complex(0, im.0), 1, im.1),
        )
    };
    let coefficients = vec![
        vec![
            value((1, 1), (0, 1)),
            value((1, 2), (1, 3)),
            value((-2, 1), (0, 1)),
        ],
        vec![
            value((1, 4), (0, 1)),
            value((0, 1), (-1, 1)),
            value((3, 1), (1, 7)),
        ],
        vec![
            value((2, 3), (5, 1)),
            value((-1, 9), (0, 1)),
            value((0, 1), (2, 1)),
        ],
        vec![
            value((7, 1), (-3, 2)),
            value((1, 1), (1, 1)),
            value((-5, 4), (1, 8)),
        ],
    ];
    Ok(CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("x", "1/2"), ("y", "3/2")]))
            .with_root_germ(sheets.clone())?,
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 3)?,
        coefficients,
        accuracy: BoundaryAccuracy::supplied(
            digits,
            p.bits,
            vec![vec![p.real(0); 3]; 4],
            "exact synthetic boundary of the mixed test system",
        )?,
    })
}

#[test]
fn kernel_matches_checked_transport_within_reported_errors() -> Result<()> {
    let flow = mixed_flow()?;
    let p = Precision::decimal(120)?;
    let range = EpsilonRange::new(0, 3)?;
    let destination = point(&[("x", "3/4"), ("y", "2")]);
    for sheets in [
        germ(&[("u", RootSheet::Principal), ("v", RootSheet::Principal)]),
        germ(&[("u", RootSheet::Opposite), ("v", RootSheet::Principal)]),
        germ(&[("u", RootSheet::Principal), ("v", RootSheet::Opposite)]),
    ] {
        let source = mixed_seed(&flow, &sheets, 50)?;
        let mut bank = RustFlowCache::default();
        bank.insert(source.clone())?;
        let checked = flow.evaluate_to(
            &mut bank,
            &destination,
            Some(&sheets),
            range,
            &FlowOptions {
                digits: 32,
                guard_digits: 30,
                series_order: 64,
                ..Default::default()
            },
            &RunContext::default(),
            &policy(),
        )?;
        for (digits, guard) in [(16, 8), (20, 5), (30, 12)] {
            let result = flow.transport_from(
                &source,
                &destination,
                Some(&sheets),
                range,
                &options(digits, guard),
                &RunContext::default(),
            )?;
            let diagnostics = result.diagnostics.as_ref().unwrap();
            assert_eq!(
                diagnostics.working_bits == 106,
                digits + guard <= 27,
                "{diagnostics:?}"
            );
            assert!(result.boundary.accuracy.verified_digits() >= digits);
            assert_eq!(result.boundary.point.root_germ(), Some(&sheets));
            for order in 0..4 {
                for component in 0..3 {
                    // Both routes start from the same exact boundary, so only
                    // the two transport errors separate them.
                    let allowed = result.transport_errors[order][component].clone()
                        + &checked.boundary.accuracy.comparison_errors()[order][component];
                    assert!(
                        within(
                            p,
                            &result.boundary.coefficients[order][component],
                            &checked.boundary.coefficients[order][component],
                            &allowed
                        ),
                        "{sheets:?} digits {digits} order {order} component {component}"
                    );
                    assert!(
                        result.transport_errors[order][component].to_f64()
                            < 10.0_f64.powi(-(digits as i32)) * 100.0
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn inherited_boundary_uncertainty_is_propagated_and_can_fail_the_request() -> Result<()> {
    let flow = mixed_flow()?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("u", RootSheet::Principal), ("v", RootSheet::Principal)]);
    let destination = point(&[("x", "3/4"), ("y", "2")]);
    let run = |digits: u32, source: &CachedBoundary| {
        flow.transport_from(
            source,
            &destination,
            Some(&sheets),
            range,
            &options(digits, 6),
            &RunContext::default(),
        )
    };
    let precise = run(16, &mixed_seed(&flow, &sheets, 50)?)?;
    let coarse = run(16, &mixed_seed(&flow, &sheets, 22)?)?;
    // Identical values, hence identical transports; only the evidence differs.
    assert_eq!(precise.boundary.coefficients, coarse.boundary.coefficients);
    assert_eq!(precise.transport_errors, coarse.transport_errors);
    let diagnostics = coarse.diagnostics.as_ref().unwrap();
    assert!(diagnostics.amplification >= 1.0);
    assert!((diagnostics.inherited_error - 1e-22).abs() < 1e-30);
    for (order, row) in coarse
        .boundary
        .accuracy
        .comparison_errors()
        .iter()
        .enumerate()
    {
        for (component, error) in row.iter().enumerate() {
            assert!(*error > precise.boundary.accuracy.comparison_errors()[order][component]);
            // Never below the boundary's own floor of 10^-22, and at least
            // the transport error alone.
            assert!(error.to_f64() >= 0.99e-22);
            assert!(*error >= coarse.transport_errors[order][component]);
        }
    }
    assert!(coarse.boundary.accuracy.verified_digits() <= 22);
    assert!(coarse.boundary.accuracy.verified_digits() >= 16);
    assert_eq!(coarse.boundary.accuracy.input_verified_digits(), 22);
    // A boundary that does not support the request is refused before any
    // work, and one that loses it to error growth after the transport.
    assert!(matches!(
        run(20, &mixed_seed(&flow, &sheets, 18)?),
        Err(Error::Accuracy(_))
    ));
    assert!(matches!(
        run(22, &mixed_seed(&flow, &sheets, 22)?),
        Err(Error::Accuracy(_))
    ));
    Ok(())
}

#[test]
fn kernel_rejects_singular_paths_wrong_sheets_and_foreign_boundaries() -> Result<()> {
    let flow = mixed_flow()?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("u", RootSheet::Principal), ("v", RootSheet::Principal)]);
    let source = mixed_seed(&flow, &sheets, 50)?;
    let run = |destination: &[(&str, &str)], sheets: Option<&RootGerm>| {
        flow.transport_from(
            &source,
            &point(destination),
            sheets,
            range,
            &options(16, 8),
            &RunContext::default(),
        )
    };
    // The segment crosses x = 0, the zero of a letter and of a radicand.
    assert!(matches!(
        run(&[("x", "-1/2"), ("y", "3/2")], Some(&sheets)),
        Err(Error::Unsupported(_))
    ));
    // The destination lies exactly on the letter y - x.
    assert!(matches!(
        run(&[("x", "1"), ("y", "1")], Some(&sheets)),
        Err(Error::Unsupported(_))
    ));
    // The segment crosses y = 0, where the norm x y of the letter v + 1
    // vanishes although the letter itself does not on this sheet.
    assert!(matches!(
        run(&[("x", "1/2"), ("y", "-7/2")], Some(&sheets)),
        Err(Error::Unsupported(_))
    ));
    // A real straight path cannot change a sheet.
    assert!(matches!(
        run(
            &[("x", "3/4"), ("y", "2")],
            Some(&germ(&[
                ("u", RootSheet::Opposite),
                ("v", RootSheet::Principal)
            ]))
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        run(&[("x", "3/4"), ("y", "2")], None),
        Err(Error::InvalidInput(_))
    ));
    // A germ that does not name exactly the registered roots is reported as
    // such, not as a change of sheet along the path.
    match run(
        &[("x", "3/4"), ("y", "2")],
        Some(&germ(&[
            ("u", RootSheet::Principal),
            ("w", RootSheet::Principal),
        ])),
    ) {
        Err(Error::InvalidInput(message)) => assert!(
            message.contains("must name exactly the registered roots"),
            "{message}"
        ),
        other => panic!("{other:?}"),
    }
    // A boundary of another identity is refused.
    let other = logarithm_flow()?;
    assert!(matches!(
        other.transport_from(
            &source,
            &point(&[("s", "2")]),
            Some(&germ(&[("r", RootSheet::Principal)])),
            range,
            &options(16, 8),
            &RunContext::default(),
        ),
        Err(Error::InvalidInput(_))
    ));
    // An exact-coordinate request returns the boundary itself.
    let hit = run(&[("x", "1/2"), ("y", "3/2")], Some(&sheets))?;
    assert!(hit.diagnostics.is_none());
    assert_eq!(hit.boundary.coefficients, source.coefficients);
    // Cancellation is honoured.
    let context = RunContext::default();
    context.cancellation.cancel();
    assert!(matches!(
        flow.transport_from(
            &source,
            &point(&[("x", "3/4"), ("y", "2")]),
            Some(&sheets),
            range,
            &options(16, 8),
            &context,
        ),
        Err(Error::Cancelled)
    ));
    Ok(())
}

#[test]
fn shared_flow_transports_concurrently_and_deterministically() -> Result<()> {
    let flow = mixed_flow()?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("u", RootSheet::Principal), ("v", RootSheet::Principal)]);
    let source = mixed_seed(&flow, &sheets, 50)?;
    let destinations = [
        point(&[("x", "3/4"), ("y", "2")]),
        point(&[("x", "5/8"), ("y", "7/4")]),
        point(&[("x", "1/3"), ("y", "5/3")]),
        point(&[("x", "9/16"), ("y", "25/16")]),
    ];
    let run = |destination: &BTreeMap<Symbol, Atom>| {
        flow.transport_from(
            &source,
            destination,
            Some(&sheets),
            range,
            &options(16, 8),
            &RunContext::default(),
        )
    };
    let sequential = destinations.iter().map(run).collect::<Result<Vec<_>>>()?;
    // One flow and one boundary by shared reference; no bank and no lock.
    let concurrent = std::thread::scope(|scope| {
        let handles = destinations
            .iter()
            .map(|destination| scope.spawn(move || run(destination)))
            .collect::<Vec<_>>();
        handles
            .into_iter()
            .map(|handle| handle.join().unwrap())
            .collect::<Result<Vec<_>>>()
    })?;
    for (a, b) in sequential.iter().zip(&concurrent) {
        assert_eq!(a.boundary.coefficients, b.boundary.coefficients);
        assert_eq!(
            a.boundary.accuracy.comparison_errors(),
            b.boundary.accuracy.comparison_errors()
        );
    }
    Ok(())
}

#[test]
fn single_pass_evaluation_selects_from_a_shared_bank_and_falls_back() -> Result<()> {
    let flow = logarithm_flow()?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let p = Precision::decimal(80)?;
    // An exact but poorly attested boundary next to the destination, and a
    // well attested one farther away. Both are Y = (L(s)/3)^eps.
    let boundary = |s: &str, ratio: (i64, i64), digits: u32| -> Result<CachedBoundary> {
        let logarithm = p.log(&p.div(&p.i(ratio.0), &p.i(ratio.1)));
        let mut seed = unit_seed(&flow, point(&[("s", s)]), Some(sheets.clone()), digits)?;
        seed.coefficients = vec![
            vec![p.i(1)],
            vec![logarithm.clone()],
            vec![p.div(&p.powi(&logarithm, 2), &p.i(2))],
            vec![p.div(&p.powi(&logarithm, 3), &p.i(6))],
        ];
        Ok(seed)
    };
    let mut bank = RustFlowCache::default();
    bank.insert(boundary("4", (7, 3), 20)?)?;
    bank.insert(boundary("1", (3, 3), 45)?)?;
    let entries = bank.len();
    let evaluate = |digits: u32| {
        flow.evaluate_single_pass(
            &bank,
            &point(&[("s", "25/4")]),
            Some(&sheets),
            range,
            &options(digits, 5),
            &RunContext::default(),
            &policy(),
        )
    };
    // L(25/4) = 25/4 + 5/2 + 1 = 39/4, so the ratio to L(1) = 3 is 13/4.
    let logarithm = p.log(&p.div(&p.i(13), &p.i(4)));
    let near = evaluate(16)?;
    assert_eq!(near.boundary_attempts.len(), 1);
    assert_eq!(
        near.starting_point.restart_coordinates()?,
        point(&[("s", "4")])
    );
    // At 20 digits the near boundary's own 20 digits do not survive the
    // growth of its uncertainty; the far boundary is tried next and accepted.
    let far = evaluate(20)?;
    assert_eq!(far.boundary_attempts.len(), 2);
    assert!(matches!(
        far.boundary_attempts[0].outcome,
        symbolica_amflow::physical_transport::BoundaryAttemptOutcome::AccuracyRejected { .. }
    ));
    assert_eq!(
        far.starting_point.restart_coordinates()?,
        point(&[("s", "1")])
    );
    for result in [&near, &far] {
        assert!(within(
            p,
            &result.boundary.coefficients[1][0],
            &logarithm,
            &result.boundary.accuracy.comparison_errors()[1][0]
        ));
    }
    // The shared bank is only read.
    assert_eq!(bank.len(), entries);
    // No compatible boundary at all is the usual typed error.
    assert!(matches!(
        flow.evaluate_single_pass(
            &RustFlowCache::default(),
            &point(&[("s", "25/4")]),
            Some(&sheets),
            range,
            &options(16, 5),
            &RunContext::default(),
            &policy(),
        ),
        Err(Error::IncompleteReduction(_))
    ));
    Ok(())
}

#[test]
fn rejected_steps_are_halved_inside_their_chart() -> Result<()> {
    // dY = 4 eps dlog(s) Y: at epsilon order 8 the solution is
    // (4 log(s/s0))^8 / 8!. One step from the start its value is far below
    // one, while its Taylor coefficients, measured on the distance to the
    // logarithmic point s = 0, are of order 10^3. The order chosen from the
    // step ratio alone is then too small: the first proposal fails the local
    // budget and is halved inside the same chart. The system has no roots.
    let flow = RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("s")],
            &[atom("s")],
            &[vec![vec![atom("4")]]],
            vec![],
        )?,
        &[atom("K")],
        &Atom::one(),
        Prescription::PlusI0,
        "positive real s",
    )?;
    let p = Precision::decimal(80)?;
    let range = EpsilonRange::new(0, 8)?;
    let mut coefficients = vec![vec![p.zero()]; 9];
    coefficients[0][0] = p.i(1);
    let source = CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("s", "1")])),
        kind: PointKind::Physical,
        range,
        coefficients,
        accuracy: BoundaryAccuracy::supplied(
            45,
            p.bits,
            vec![vec![p.real(0)]; 9],
            "exact independent normalization Y(source)=1",
        )?,
    };
    let result = flow.transport_from(
        &source,
        &point(&[("s", "9")]),
        None,
        range,
        &options(16, 8),
        &RunContext::default(),
    )?;
    let diagnostics = result.diagnostics.as_ref().unwrap();
    assert!(diagnostics.rejected_steps > 0, "{diagnostics:?}");
    assert!(result.boundary.point.root_germ().is_none());
    let logarithm = p.mul(&p.i(4), &p.log(&p.i(9)));
    let mut expected = p.i(1);
    for order in 0..9 {
        if order > 0 {
            expected = p.div(&p.mul(&expected, &logarithm), &p.i(order as i64));
        }
        assert!(
            within(
                p,
                &result.boundary.coefficients[order][0],
                &expected,
                &result.transport_errors[order][0]
            ),
            "order {order}: {} vs {expected}, reported {}",
            result.boundary.coefficients[order][0],
            result.transport_errors[order][0]
        );
    }
    Ok(())
}

#[test]
fn kernel_boundaries_chain_and_enter_a_checked_bank() -> Result<()> {
    let flow = mixed_flow()?;
    let p = Precision::decimal(120)?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("u", RootSheet::Principal), ("v", RootSheet::Principal)]);
    let source = mixed_seed(&flow, &sheets, 50)?;
    let middle = point(&[("x", "5/8"), ("y", "7/4")]);
    let destination = point(&[("x", "3/4"), ("y", "2")]);
    let run = |from: &CachedBoundary, to: &BTreeMap<Symbol, Atom>| {
        flow.transport_from(
            from,
            to,
            Some(&sheets),
            range,
            &options(16, 8),
            &RunContext::default(),
        )
    };
    let direct = run(&source, &destination)?;
    let first = run(&source, &middle)?;
    let second = run(&first.boundary, &destination)?;
    // The second hop inherits the first hop's estimate and its accuracy cap.
    assert!(
        second.boundary.accuracy.verified_digits() <= first.boundary.accuracy.verified_digits()
    );
    assert_eq!(
        second.boundary.accuracy.input_verified_digits(),
        first.boundary.accuracy.verified_digits()
    );
    for order in 0..4 {
        for component in 0..3 {
            // The middle point lies on the direct segment, so both routes
            // integrate the same equation.
            let allowed = second.boundary.accuracy.comparison_errors()[order][component].clone()
                + &direct.boundary.accuracy.comparison_errors()[order][component];
            assert!(within(
                p,
                &second.boundary.coefficients[order][component],
                &direct.boundary.coefficients[order][component],
                &allowed
            ));
        }
    }
    // A bank accepts the estimated boundary, and the checked interface can
    // start from it; the estimate's provenance stays visible downstream.
    let mut bank = RustFlowCache::default();
    bank.insert(first.boundary.clone())?;
    let checked = flow.evaluate_to(
        &mut bank,
        &destination,
        Some(&sheets),
        range,
        &FlowOptions {
            digits: 16,
            guard_digits: 20,
            series_order: 48,
            ..Default::default()
        },
        &RunContext::default(),
        &policy(),
    )?;
    assert!(
        checked
            .boundary
            .accuracy
            .provenance()
            .contains("single numerical pass of the canonical kernel")
    );
    assert!(
        checked.boundary.accuracy.verified_digits() <= first.boundary.accuracy.verified_digits()
    );
    for order in 0..4 {
        for component in 0..3 {
            let allowed = checked.boundary.accuracy.comparison_errors()[order][component].clone()
                + &direct.boundary.accuracy.comparison_errors()[order][component];
            assert!(within(
                p,
                &checked.boundary.coefficients[order][component],
                &direct.boundary.coefficients[order][component],
                &allowed
            ));
        }
    }
    Ok(())
}

/// One letter `1000 - x - y` with `x` fixed: `Y = (u / u0)^eps` for
/// `u = 1000 - x - y`, so the coefficients are `log(u / u0)^k / k!`.
fn cancelling_flow(root: bool) -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    // With `root`, the letter is multiplied by `1 + r + w`, `r^2 = x`,
    // `w^2 = x + 1`, which is constant along the paths below. That letter is
    // not of the shape `P + Q m` with one root monomial `m`, so its value is
    // evaluated in the working arithmetic, with the cancellation of
    // `1000 - x - y` estimated.
    let (letter, roots) = if root {
        (
            "(1000 - x - y)*(1 + r + w)",
            vec![
                SquareRoot {
                    symbol: symbol("r"),
                    radicand: atom("x"),
                },
                SquareRoot {
                    symbol: symbol("w"),
                    radicand: atom("x + 1"),
                },
            ],
        )
    } else {
        ("1000 - x - y", vec![])
    };
    RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x"), symbol("y")],
            &[atom(letter)],
            &[vec![vec![Atom::one()]]],
            roots,
        )?,
        &[atom("U")],
        &Atom::one(),
        Prescription::PlusI0,
        "x > 1 and x + y < 1000; explicit root germ",
    )
}

fn check_logarithm_series(
    p: Precision,
    result: &symbolica_amflow::physical_transport::KernelTransport,
    ratio: &ComplexFloat,
) {
    let logarithm = p.log(ratio);
    let mut expected = p.i(1);
    for order in 0..4 {
        if order > 0 {
            expected = p.div(&p.mul(&expected, &logarithm), &p.i(order as i64));
        }
        let value = &result.boundary.coefficients[order][0];
        let reported = &result.transport_errors[order][0];
        assert!(
            within(p, value, &expected, reported),
            "order {order}: {value} vs {expected}, reported {reported}"
        );
    }
}

#[test]
fn exact_letter_values_keep_near_singular_destinations_in_double_double() -> Result<()> {
    // u = 1000 - x - y falls from 1 to 10^-8 at x = 600: the letter value is
    // a difference of numbers of order 10^3 that is ten orders of magnitude
    // smaller. Evaluated in double-double arithmetic its rounding would
    // exceed a 10^-24 budget long before the destination. The kernel restricts
    // root-free letters exactly to the segment and rounds their values and
    // derivatives at each exact chart center once, so it stays in
    // double-double arithmetic without relaxing its budget.
    let flow = cancelling_flow(false)?;
    let p = Precision::decimal(80)?;
    let range = EpsilonRange::new(0, 3)?;
    let source = unit_seed(&flow, point(&[("x", "600"), ("y", "399")]), None, 45)?;
    let result = flow.transport_from(
        &source,
        &point(&[("x", "600"), ("y", "400 - 1/100000000")]),
        None,
        range,
        &options(16, 8),
        &RunContext::default(),
    )?;
    let diagnostics = result.diagnostics.as_ref().unwrap();
    assert_eq!(diagnostics.working_bits, 106, "{diagnostics:?}");
    assert_eq!(diagnostics.precision_escalations, 0);
    assert_eq!(diagnostics.budget_relaxations, 0);
    assert_eq!(diagnostics.budget_digits, 24);
    // About eight charts per decade of approach.
    assert!(diagnostics.steps > 40, "{diagnostics:?}");
    assert!(result.boundary.accuracy.verified_digits() >= 16);
    check_logarithm_series(p, &result, &p.div(&p.i(1), &p.i(100_000_000)));
    Ok(())
}

#[test]
fn rounding_beyond_the_budget_relaxes_it_in_double_double_or_escalates() -> Result<()> {
    // The same approach, u from 1 to 10^-4, with the letter multiplied by
    // 1 + r + w: its value contains registered roots and is evaluated in the
    // working arithmetic, where the cancellation of 1000 - x - y costs up to
    // seven digits of the 30 that double-double arithmetic holds.
    let flow = cancelling_flow(true)?;
    let p = Precision::decimal(80)?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
    let source = unit_seed(
        &flow,
        point(&[("x", "600"), ("y", "399")]),
        Some(sheets.clone()),
        45,
    )?;
    let destination = point(&[("x", "600"), ("y", "400 - 1/10000")]);
    let run = |digits: u32, guard: u32| {
        flow.transport_from(
            &source,
            &destination,
            Some(&sheets),
            range,
            &options(digits, guard),
            &RunContext::default(),
        )
    };
    let ratio = p.div(&p.i(1), &p.i(10_000));
    // At 16 + 8 digits rounding exceeds the 10^-24 budget, but 16 digits
    // stay reachable: the run is repeated in double-double arithmetic with a
    // budget one digit above the rounding estimate.
    let relaxed = run(16, 8)?;
    let diagnostics = relaxed.diagnostics.as_ref().unwrap();
    assert_eq!(diagnostics.working_bits, 106, "{diagnostics:?}");
    assert_eq!(diagnostics.precision_escalations, 0, "{diagnostics:?}");
    assert!(diagnostics.budget_relaxations >= 1, "{diagnostics:?}");
    assert!(diagnostics.budget_digits < 24 && diagnostics.budget_digits >= 17);
    assert!(relaxed.boundary.accuracy.verified_digits() >= 16);
    check_logarithm_series(p, &relaxed, &ratio);
    // At 24 + 3 digits no relaxed double-double budget keeps 24 digits
    // reachable, so the arithmetic is escalated to MPFR as before.
    let escalated = run(24, 3)?;
    let diagnostics = escalated.diagnostics.as_ref().unwrap();
    assert!(diagnostics.working_bits > 106, "{diagnostics:?}");
    assert_eq!(diagnostics.precision_escalations, 1, "{diagnostics:?}");
    assert_eq!(diagnostics.budget_digits, 27);
    assert!(escalated.boundary.accuracy.verified_digits() >= 24);
    check_logarithm_series(p, &escalated, &ratio);
    Ok(())
}

/// `dY = eps dlog(letter) Y` with `r^2 = x` on the principal sheet.
fn conjugate_flow(letter: &str) -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x")],
            &[atom(letter)],
            &[vec![vec![Atom::one()]]],
            vec![SquareRoot {
                symbol: symbol("r"),
                radicand: atom("x"),
            }],
        )?,
        &[atom("C")],
        &Atom::one(),
        Prescription::PlusI0,
        "0 < x < 1 on the principal sheet; explicit root germ",
    )
}

#[test]
fn cancelling_root_letters_are_evaluated_through_their_exact_norm() -> Result<()> {
    // 1 - r falls from 1/2 at x = 1/4 to 10^-12 at x = (1 - 10^-12)^2: its
    // value is a difference of numbers of order one that is twelve orders of
    // magnitude smaller. Evaluated in the working arithmetic, its rounding
    // would exceed the budget of a 16-digit request near the destination. The
    // kernel uses dlog(1 - r) = dlog(1 - x) - dlog(1 + r) there, with 1 - x
    // restricted exactly to the segment, in the numerator and in the
    // denominator of a letter alike.
    let p = Precision::decimal(80)?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let destination = point(&[("x", "(1 - 1/1000000000000)^2")]);
    // L(x1) / L(x0) = 10^-12 / (1/2).
    let ratio = p.div(&p.i(2), &p.i(1_000_000_000_000));
    for (letter, ratio) in [
        ("1 - r", ratio.clone()),
        ("1/(1 - r)", p.div(&p.i(1), &ratio)),
    ] {
        let flow = conjugate_flow(letter)?;
        let source = unit_seed(&flow, point(&[("x", "1/4")]), Some(sheets.clone()), 45)?;
        for (digits, guard) in [(16, 4), (16, 8)] {
            let result = flow.transport_from(
                &source,
                &destination,
                Some(&sheets),
                range,
                &options(digits, guard),
                &RunContext::default(),
            )?;
            let diagnostics = result.diagnostics.as_ref().unwrap();
            assert_eq!(diagnostics.working_bits, 106, "{letter}: {diagnostics:?}");
            assert_eq!(diagnostics.precision_escalations, 0, "{diagnostics:?}");
            assert_eq!(diagnostics.budget_relaxations, 0, "{diagnostics:?}");
            assert_eq!(diagnostics.budget_digits, digits + guard);
            // About eight charts per decade of approach.
            assert!(diagnostics.steps > 80, "{diagnostics:?}");
            assert!(result.boundary.accuracy.verified_digits() >= digits);
            check_logarithm_series(p, &result, &ratio);
        }
    }
    Ok(())
}

#[test]
fn destinations_very_close_to_a_branch_point_keep_finite_error_accounts() -> Result<()> {
    // L = s + r + 1 with r^2 = s, transported from s = 1 to s = 10^-10: every
    // chart is a disk around a center at distance R from the branch point
    // s = 0, and R falls to 10^-10. Expanded in the segment parameter the
    // Taylor coefficients of a chart grow like R^-k and leave the binary64
    // range at about order 36; each chart is therefore expanded in its own
    // step, and the transport stays in double-double arithmetic.
    let flow = logarithm_flow()?;
    let p = Precision::decimal(80)?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let source = unit_seed(&flow, point(&[("s", "1")]), Some(sheets.clone()), 45)?;
    for (digits, guard) in [(16, 4), (16, 8), (20, 6)] {
        let result = flow.transport_from(
            &source,
            &point(&[("s", "1/10000000000")]),
            Some(&sheets),
            range,
            &options(digits, guard),
            &RunContext::default(),
        )?;
        let diagnostics = result.diagnostics.as_ref().unwrap();
        assert_eq!(diagnostics.working_bits, 106, "{diagnostics:?}");
        assert_eq!(diagnostics.precision_escalations, 0, "{diagnostics:?}");
        assert!(diagnostics.series_order > 36, "{diagnostics:?}");
        assert!(result.boundary.accuracy.verified_digits() >= digits);
        // L(10^-10) = 1 + 10^-5 + 10^-10 and L(1) = 3.
        let ratio = p.div(
            &p.add(&p.i(1), &p.scale(&p.i(100_001), 1, 10_000_000_000)),
            &p.i(3),
        );
        check_logarithm_series(p, &result, &ratio);
    }
    Ok(())
}

#[test]
fn kernel_boundaries_are_chained_without_the_uniform_floor() -> Result<()> {
    let flow = mixed_flow()?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("u", RootSheet::Principal), ("v", RootSheet::Principal)]);
    let source = mixed_seed(&flow, &sheets, 50)?;
    let run = |from: &CachedBoundary, to: &[(&str, &str)]| {
        flow.transport_from(
            from,
            &point(to),
            Some(&sheets),
            range,
            &options(16, 8),
            &RunContext::default(),
        )
    };
    let first = run(&source, &[("x", "5/8"), ("y", "7/4")])?;
    assert_eq!(source.accuracy.evidence(), EvidenceKind::Supplied);
    assert_eq!(
        first.boundary.accuracy.evidence(),
        EvidenceKind::KernelEstimate
    );
    assert!(first.boundary.accuracy.is_kernel_estimate());
    assert_eq!(first.boundary.accuracy.kernel_hops(), 1);
    let digits = first.boundary.accuracy.verified_digits();
    let worst = first
        .boundary
        .accuracy
        .comparison_errors()
        .iter()
        .flatten()
        .zip(first.boundary.coefficients.iter().flatten())
        .map(|(error, value)| {
            error.to_f64()
                / Precision::decimal(40)
                    .unwrap()
                    .norm(value)
                    .to_f64()
                    .max(1.0)
        })
        .fold(0.0_f64, f64::max);
    // A kernel result advertises two digits fewer than its estimate supports.
    assert!(worst < 10.0_f64.powi(-(digits as i32)) / 10.0);
    let second = run(&first.boundary, &[("x", "3/4"), ("y", "2")])?;
    let inherited = second.diagnostics.as_ref().unwrap().inherited_error;
    // Its own per-coefficient estimates are inherited as they are ...
    assert!(
        (inherited - worst).abs() <= 1e-6 * worst,
        "{inherited:e} {worst:e}"
    );
    // ... while the same numbers with supplied evidence keep the floor
    // 10^-verified_digits of the checked interface, whatever their provenance
    // says: the evidence kind is typed, not read from the text.
    for provenance in [
        "the same values with supplied evidence",
        "single numerical pass of the canonical kernel; forged",
    ] {
        let mut supplied = first.boundary.clone();
        supplied.accuracy = BoundaryAccuracy::supplied(
            digits,
            first.boundary.accuracy.working_bits(),
            first.boundary.accuracy.comparison_errors().to_vec(),
            provenance,
        )?;
        assert!(!supplied.accuracy.is_kernel_estimate());
        let floored = run(&supplied, &[("x", "3/4"), ("y", "2")])?;
        let inherited = floored.diagnostics.as_ref().unwrap().inherited_error;
        assert!(
            inherited >= 10.0_f64.powi(-(digits as i32)),
            "{provenance}: {inherited:e}"
        );
        assert_eq!(second.boundary.coefficients, floored.boundary.coefficients);
    }
    // An exact-coordinate hit of a kernel boundary keeps the kind and the hop
    // count, so the hop after it still inherits without the floor.
    let hit = run(&first.boundary, &[("x", "5/8"), ("y", "7/4")])?;
    assert!(hit.diagnostics.is_none());
    assert!(hit.boundary.accuracy.is_kernel_estimate());
    assert_eq!(hit.boundary.accuracy.kernel_hops(), 1);
    let after_hit = run(&hit.boundary, &[("x", "3/4"), ("y", "2")])?;
    assert_eq!(
        after_hit.diagnostics.as_ref().unwrap().inherited_error,
        second.diagnostics.as_ref().unwrap().inherited_error
    );
    assert_eq!(after_hit.boundary.accuracy.kernel_hops(), 2);
    assert_eq!(
        after_hit.boundary.coefficients,
        second.boundary.coefficients
    );
    Ok(())
}

#[test]
fn kernel_chains_record_their_length_and_origin_with_bounded_provenance() -> Result<()> {
    let flow = mixed_flow()?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("u", RootSheet::Principal), ("v", RootSheet::Principal)]);
    let source = mixed_seed(&flow, &sheets, 50)?;
    let origin = source.accuracy.provenance().to_owned();
    // Ten hops of 1/40 in x and 1/20 in y from (1/2, 3/2) to (3/4, 2).
    let mut boundary = source;
    let mut lengths = Vec::new();
    for hop in 1..=10_u32 {
        let x = format!("{}/40", 20 + hop);
        let y = format!("{}/20", 30 + hop);
        let result = flow.transport_from(
            &boundary,
            &point(&[("x", &x), ("y", &y)]),
            Some(&sheets),
            range,
            &options(16, 8),
            &RunContext::default(),
        )?;
        boundary = result.boundary;
        let accuracy = &boundary.accuracy;
        assert!(accuracy.is_kernel_estimate());
        assert_eq!(accuracy.kernel_hops(), hop);
        assert!(accuracy.verified_digits() >= 16);
        let provenance = accuracy.provenance();
        assert!(provenance.starts_with("single numerical pass of the canonical kernel"));
        assert!(provenance.contains(&format!("kernel hop {hop} from the origin")));
        assert!(provenance.ends_with(&format!("origin: {origin}")));
        // The origin appears once: intermediate provenances are not nested.
        assert_eq!(provenance.matches(origin.as_str()).count(), 1);
        lengths.push(provenance.len());
    }
    // Only the hop number grows: from one digit to two at the tenth hop.
    assert!(
        lengths.iter().all(|&length| length <= lengths[0] + 1),
        "{lengths:?}"
    );
    // A checked transport records recomputed evidence, and a kernel hop from
    // it starts a new chain with the checked provenance as its origin.
    let mut bank = RustFlowCache::default();
    bank.insert(mixed_seed(&flow, &sheets, 50)?)?;
    let checked = flow.evaluate_to(
        &mut bank,
        &point(&[("x", "4/5"), ("y", "41/20")]),
        Some(&sheets),
        range,
        &FlowOptions {
            digits: 16,
            guard_digits: 20,
            series_order: 48,
            ..Default::default()
        },
        &RunContext::default(),
        &policy(),
    )?;
    assert_eq!(
        checked.boundary.accuracy.evidence(),
        EvidenceKind::Recomputed
    );
    let restarted = flow.transport_from(
        &checked.boundary,
        &point(&[("x", "33/40"), ("y", "21/10")]),
        Some(&sheets),
        range,
        &options(16, 8),
        &RunContext::default(),
    )?;
    assert_eq!(restarted.boundary.accuracy.kernel_hops(), 1);
    assert!(restarted.boundary.accuracy.provenance().ends_with(&format!(
        "origin: {}",
        checked.boundary.accuracy.provenance()
    )));
    Ok(())
}

#[test]
fn hopeless_inherited_errors_fail_without_multiprecision_after_a_relaxed_run() -> Result<()> {
    // The relaxed double-double approach of the rounding test above, from a
    // boundary whose own 16 digits, amplified along the path, cannot give 16
    // digits at the destination. Multiprecision arithmetic changes nothing in
    // that share, so the request fails after the double-double runs instead
    // of repeating the whole path in MPFR.
    let flow = cancelling_flow(true)?;
    let range = EpsilonRange::new(0, 3)?;
    let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
    let destination = point(&[("x", "600"), ("y", "400 - 1/10000")]);
    let seed = |digits: u32| {
        unit_seed(
            &flow,
            point(&[("x", "600"), ("y", "399")]),
            Some(sheets.clone()),
            digits,
        )
    };
    let run = |source: &CachedBoundary, digits: u32, guard: u32| {
        let started = std::time::Instant::now();
        let result = flow.transport_from(
            source,
            &destination,
            Some(&sheets),
            range,
            &options(digits, guard),
            &RunContext::default(),
        );
        (result, started.elapsed().as_secs_f64())
    };
    // Errors of 10^-16 plus the floor of 16 claimed digits: the inherited
    // error alone is 2 10^-16 at the start.
    let mut coarse = seed(16)?;
    coarse.accuracy = BoundaryAccuracy::supplied(
        16,
        coarse.accuracy.working_bits(),
        vec![vec![Float::with_val(coarse.accuracy.working_bits(), 1e-16)]; 4],
        "unit boundary known to 16 digits",
    )?;
    // Fastest of three calls each, against noise on a loaded host.
    let mut hopeless_seconds = f64::INFINITY;
    for _ in 0..3 {
        let (hopeless, seconds) = run(&coarse, 16, 8);
        hopeless_seconds = hopeless_seconds.min(seconds);
        let Err(Error::Accuracy(message)) = hopeless else {
            panic!("expected an accuracy failure, got {hopeless:?}");
        };
        assert!(
            message.contains("multiprecision arithmetic was not tried"),
            "{message}"
        );
    }
    // The same path in MPFR, as the hopeless request ran before this check.
    let mut mpfr_seconds = f64::INFINITY;
    let precise = seed(45)?;
    for _ in 0..3 {
        let (escalated, seconds) = run(&precise, 24, 3);
        mpfr_seconds = mpfr_seconds.min(seconds);
        let diagnostics = escalated?.diagnostics.unwrap();
        assert!(diagnostics.working_bits > 106, "{diagnostics:?}");
    }
    // The relaxed double-double runs cost a fraction of one MPFR run; the
    // times are printed, not compared, since wall-clock comparisons on a
    // shared host can fail spuriously. The message above shows that no
    // multiprecision run was made.
    println!("hopeless request {hopeless_seconds:.4} s, MPFR transport {mpfr_seconds:.4} s");
    // A boundary that supports the request still succeeds on the relaxed run.
    let (relaxed, _) = run(&precise, 16, 8);
    assert!(relaxed?.diagnostics.unwrap().budget_relaxations >= 1);
    Ok(())
}

// ---------------------------------------------------------------------------
// Review follow-up (PR #34)
// ---------------------------------------------------------------------------

/// A flow without roots on one variable `x`.
fn plain_flow(
    letters: &[&str],
    matrices: &[Vec<Vec<&str>>],
    conditions: &[&str],
) -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    let matrices = matrices
        .iter()
        .map(|m| {
            m.iter()
                .map(|row| row.iter().map(|value| atom(value)).collect())
                .collect()
        })
        .collect::<Vec<Vec<Vec<Atom>>>>();
    let dimension = matrices[0].len();
    RustFlow::with_canonical_conditions(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x")],
            &letters.iter().map(|l| atom(l)).collect::<Vec<_>>(),
            &matrices,
            vec![],
        )?,
        &(0..dimension)
            .map(|i| atom(&format!("J{i}")))
            .collect::<Vec<_>>(),
        &Atom::one(),
        Prescription::PlusI0,
        "real x on the segment",
        &conditions.iter().map(|c| atom(c)).collect::<Vec<_>>(),
    )
}

#[test]
fn reported_errors_cover_the_growth_of_rows_peaking_in_different_parts() -> Result<()> {
    // Review finding 1: dY = eps (M1 dlog(1 - x) + M2 dlog(1 - x^2)) Y on
    // [0, 1/4] with (M1)_21 = -35 and (M2)_12 = -155. Both entries integrate
    // to about 10, but row 0 peaks at the end and row 1 at the start, so an
    // error grows by 76.14 at the second epsilon order (by quadrature
    // below), more than the 61.76 of a Dyson bound from the larger integral.
    let flow = plain_flow(
        &["1 - x", "1 - x^2"],
        &[
            vec![vec!["0", "0"], vec!["-35", "0"]],
            vec![vec!["0", "-155"], vec!["0", "0"]],
        ],
        &[],
    )?;
    let kernel = flow.system().kernel()?;
    let p = Precision::decimal(40)?;
    let steps = 200_000;
    let h = 0.25 / steps as f64;
    let (mut ia, mut ib, mut iiab, mut iiba) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for k in 0..steps {
        let x = (k as f64 + 0.5) * h;
        let (a, b) = (310.0 * x / (1.0 - x * x), 35.0 / (1.0 - x));
        iiab += a * (ib + b * h / 2.0) * h;
        iiba += b * (ia + a * h / 2.0) * h;
        ia += a * h;
        ib += b * h;
    }
    let growth = (1.0 + ia + iiab).max(1.0 + ib + iiba);
    assert!((growth - 76.14).abs() < 0.01, "{growth}");
    // Unit boundary values with complete errors delta on every coefficient.
    let delta = 1e-14;
    let values = vec![vec![p.i(1), p.i(1)], vec![p.zero(); 2], vec![p.zero(); 2]];
    let errors = vec![vec![Float::with_val(p.bits, delta); 2]; 3];
    let source = point(&[("x", "0")]);
    let destination = point(&[("x", "1/4")]);
    let options = options(10, 6);
    let solution = kernel.transport(
        &KernelRequest::new(&source, &destination, None, &values, &errors, 20)
            .with_complete_errors(true),
        &options,
        &RunContext::default(),
    )?;
    let diagnostics = &solution.diagnostics;
    assert!(diagnostics.amplification >= growth, "{diagnostics:?}");
    // The same boundary shifted by +delta everywhere: by linearity the
    // difference is the propagated perturbation, with all signs aligned.
    let step = ComplexFloat::new(Float::with_val(p.bits, delta), p.real(0));
    let shifted = values
        .iter()
        .map(|row| row.iter().map(|v| p.add(v, &step)).collect())
        .collect::<Vec<Vec<ComplexFloat>>>();
    let zero_errors = vec![vec![p.tolerance(60); 2]; 3];
    let other = kernel.transport(
        &KernelRequest::new(&source, &destination, None, &shifted, &zero_errors, 20)
            .with_complete_errors(true),
        &options,
        &RunContext::default(),
    )?;
    let difference = p
        .norm(&p.sub(&other.coefficients[2][0], &solution.coefficients[2][0]))
        .to_f64();
    assert!(
        (difference / delta - growth).abs() < 0.05 * growth,
        "{difference:e}"
    );
    for (order, row) in solution.errors.iter().enumerate() {
        for (component, error) in row.iter().enumerate() {
            let difference = p
                .norm(&p.sub(
                    &other.coefficients[order][component],
                    &solution.coefficients[order][component],
                ))
                .to_f64();
            assert!(
                difference <= error.to_f64(),
                "({order}, {component}): {difference:e} > {:e}",
                error.to_f64()
            );
        }
    }
    Ok(())
}

#[test]
fn destinations_next_to_a_singular_point_beyond_the_end_are_reached() -> Result<()> {
    // Review finding 2: the letter x - c with c = 1 + 2^-60 vanishes beyond
    // the destination x = 1, closer to it than binary64 resolves near 1.
    let flow = plain_flow(&["x - 1 - 1/1152921504606846976"], &[vec![vec!["1"]]], &[])?;
    let p = Precision::decimal(60)?;
    let source = CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("x", "0")])),
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 1)?,
        coefficients: vec![vec![p.i(1)], vec![p.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            30,
            p.bits,
            vec![vec![p.real(0)]; 2],
            "exact normalization",
        )?,
    };
    let result = flow.transport_from(
        &source,
        &point(&[("x", "1")]),
        None,
        EpsilonRange::new(0, 1)?,
        &FlowOptions {
            max_steps: 2000,
            ..options(16, 4)
        },
        &RunContext::default(),
    )?;
    // Y_1 = log((x - c)/(0 - c)) = log(2^-60 / (1 + 2^-60)).
    let c = p.add(&p.i(1), &p.powi(&p.i(2), -60));
    let expected = p.log(&p.div(&p.sub(&c, &p.i(1)), &c));
    assert!(within(
        p,
        &result.boundary.coefficients[1][0],
        &expected,
        &result.boundary.accuracy.comparison_errors()[1][0]
    ));
    assert!(result.diagnostics.unwrap().steps > 100);
    Ok(())
}

#[test]
fn segments_tangent_to_a_cubic_surface_are_transported() -> Result<()> {
    // Review finding 3: y - x^3 restricted to the tangent line y = 12 x - 16
    // between x = -1 and x = 0 is -(l - 3)^2 (l + 3), with a double zero
    // outside the segment.
    let flow = RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x"), symbol("y")],
            &[atom("y - x^3")],
            &[vec![vec![Atom::one()]]],
            vec![],
        )?,
        &[atom("I")],
        &Atom::one(),
        Prescription::PlusI0,
        "real x, y",
    )?;
    let p = Precision::decimal(60)?;
    let source = CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("x", "-1"), ("y", "-28")])),
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 1)?,
        coefficients: vec![vec![p.i(1)], vec![p.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            30,
            p.bits,
            vec![vec![p.real(0)]; 2],
            "exact normalization",
        )?,
    };
    let result = flow.transport_from(
        &source,
        &point(&[("x", "0"), ("y", "-16")]),
        None,
        EpsilonRange::new(0, 1)?,
        &options(16, 4),
        &RunContext::default(),
    )?;
    let expected = p.log(&p.div(&p.i(16), &p.i(27)));
    assert!(within(
        p,
        &result.boundary.coefficients[1][0],
        &expected,
        &result.boundary.accuracy.comparison_errors()[1][0]
    ));
    Ok(())
}

#[test]
fn malformed_boundaries_and_errors_are_rejected_before_any_transport() -> Result<()> {
    // Review finding 4: the fields of a cached boundary are public, and the
    // kernel must not accept NaN or negative errors.
    let flow = logarithm_flow()?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let range = EpsilonRange::new(0, 3)?;
    let good = unit_seed(&flow, point(&[("s", "1")]), Some(sheets.clone()), 40)?;
    let transport = |source: &CachedBoundary| {
        flow.transport_from(
            source,
            &point(&[("s", "2")]),
            Some(&sheets),
            range,
            &options(16, 4),
            &RunContext::default(),
        )
    };
    assert!(transport(&good).is_ok());
    // Fewer coefficients than the range declares.
    let mut short = good.clone();
    short.coefficients.truncate(2);
    assert!(matches!(transport(&short), Err(Error::InvalidInput(_))));
    // A coefficient row of the wrong dimension.
    let mut wide = good.clone();
    let extra = wide.coefficients[1][0].clone();
    wide.coefficients[1].push(extra);
    assert!(matches!(transport(&wide), Err(Error::InvalidInput(_))));
    // A NaN coefficient.
    let p = Precision::decimal(80)?;
    let mut nan = good.clone();
    nan.coefficients[1][0] = ComplexFloat::new(Float::with_val(p.bits, f64::NAN), p.real(0));
    assert!(matches!(transport(&nan), Err(Error::InvalidInput(_))));
    // An exact-coordinate hit validates the boundary as well.
    let hit = flow.transport_from(
        &short,
        &point(&[("s", "1")]),
        Some(&sheets),
        range,
        &options(16, 4),
        &RunContext::default(),
    );
    assert!(matches!(hit, Err(Error::InvalidInput(_))));
    // Second review follow-up: an exact hit runs no kernel, so the evidence
    // of the boundary it returns is validated per coefficient. A NaN
    // coefficient, errors far beyond the claimed digits and a coefficient
    // stored below the declared working precision are rejected there too.
    let exact_hit = |source: &CachedBoundary| {
        flow.transport_from(
            source,
            &point(&[("s", "1")]),
            Some(&sheets),
            range,
            &options(16, 4),
            &RunContext::default(),
        )
    };
    let returned = exact_hit(&good)?;
    assert!(returned.diagnostics.is_none());
    returned.boundary.validate()?;
    assert!(matches!(exact_hit(&nan), Err(Error::InvalidInput(_))));
    let mut loose = good.clone();
    loose.accuracy = BoundaryAccuracy::supplied(
        40,
        p.bits,
        vec![vec![Float::with_val(p.bits, 1e-5)]; 4],
        "errors far beyond the claimed digits",
    )?;
    assert!(matches!(exact_hit(&loose), Err(Error::Accuracy(_))));
    let mut coarse = good.clone();
    coarse.coefficients[1][0] = ComplexFloat::new(Float::with_val(53, 0.5), Float::with_val(53, 0));
    assert!(matches!(exact_hit(&coarse), Err(Error::InvalidInput(_))));
    // Third review follow-up: the kernel path enforces the same invariants.
    // It used to accept these sources and export boundaries that passed
    // CachedBoundary::validate, with the source's claimed digits: a
    // coefficient stored at 53 bits, the review's 10-bit approximation of
    // 1/3 (at 16/4 and 30/10), and errors of 1e-5 against 40 claimed digits
    // at a request of 3 digits, which those errors meet.
    assert!(matches!(transport(&coarse), Err(Error::InvalidInput(_))));
    let mut third = good.clone();
    third.coefficients[0][0] =
        ComplexFloat::new(Float::with_val(10, 1) / 3_u32, Float::with_val(10, 0));
    for (digits, guard) in [(16, 4), (30, 10)] {
        let result = flow.transport_from(
            &third,
            &point(&[("s", "2")]),
            Some(&sheets),
            range,
            &options(digits, guard),
            &RunContext::default(),
        );
        assert!(
            matches!(result, Err(Error::InvalidInput(_))),
            "{digits}/{guard}: {result:?}"
        );
    }
    let result = flow.transport_from(
        &loose,
        &point(&[("s", "2")]),
        Some(&sheets),
        range,
        &options(3, 4),
        &RunContext::default(),
    );
    assert!(matches!(result, Err(Error::Accuracy(_))), "{result:?}");
    // Only the requested orders are read: a coarse coefficient beyond them
    // does not reject the source.
    let mut beyond = good.clone();
    beyond.coefficients[3][0] = ComplexFloat::new(Float::with_val(53, 0), Float::with_val(53, 0));
    flow.transport_from(
        &beyond,
        &point(&[("s", "2")]),
        Some(&sheets),
        EpsilonRange::new(0, 2)?,
        &options(16, 4),
        &RunContext::default(),
    )?;
    assert!(matches!(transport(&beyond), Err(Error::InvalidInput(_))));
    // The kernel itself: negative and NaN errors, NaN coefficients.
    let kernel = flow.system().kernel()?;
    let values = vec![vec![p.i(1)], vec![p.zero()], vec![p.zero()], vec![p.zero()]];
    let source = point(&[("s", "1")]);
    let destination = point(&[("s", "2")]);
    let request = |values: &[Vec<ComplexFloat>], errors: &[Vec<Float>]| {
        kernel.transport(
            &KernelRequest::new(&source, &destination, Some(&sheets), values, errors, 40)
                .with_complete_errors(true),
            &options(16, 4),
            &RunContext::default(),
        )
    };
    let mut errors = vec![vec![p.real(0)]; 4];
    assert!(request(&values, &errors).is_ok());
    errors[2][0] = Float::with_val(p.bits, -1e-30);
    assert!(matches!(
        request(&values, &errors),
        Err(Error::InvalidInput(_))
    ));
    errors[2][0] = Float::with_val(p.bits, f64::NAN);
    assert!(matches!(
        request(&values, &errors),
        Err(Error::InvalidInput(_))
    ));
    let mut bad = values.clone();
    bad[3][0] = ComplexFloat::new(p.real(0), Float::with_val(p.bits, f64::NAN));
    assert!(matches!(
        request(&bad, &vec![vec![p.real(0)]; 4]),
        Err(Error::InvalidInput(_))
    ));
    Ok(())
}

#[test]
fn exact_hits_on_singular_points_are_refused() -> Result<()> {
    // Third review follow-up: an exact-coordinate hit runs no kernel, so the
    // domain test of the point runs there. A source on a letter zero, on a
    // zero of the norm of a root letter or on a branch point is refused, as
    // the kernel path refuses it.
    let range = EpsilonRange::new(0, 3)?;
    let hit = |flow: &RustFlow<CanonicalAlgebraicSystem>,
               at: &str,
               sheets: Option<RootGerm>|
     -> Result<Result<symbolica_amflow::physical_transport::KernelTransport>> {
        let source = unit_seed(flow, point(&[("s", at)]), sheets.clone(), 40)?;
        Ok(flow.transport_from(
            &source,
            &point(&[("s", at)]),
            sheets.as_ref(),
            range,
            &options(16, 4),
            &RunContext::default(),
        ))
    };
    let linear = RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("s")],
            &[atom("s - 1"), atom("s + 3")],
            &[vec![vec![Atom::one()]], vec![vec![Atom::one()]]],
            vec![],
        )?,
        &[atom("I")],
        &Atom::one(),
        Prescription::PlusI0,
        "real s",
    )?;
    hit(&linear, "2", None)??.boundary.validate()?;
    assert!(matches!(
        hit(&linear, "1", None)?,
        Err(Error::InvalidInput(_))
    ));
    let root = RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("s")],
            &[atom("2 + r")],
            &[vec![vec![Atom::one()]]],
            vec![SquareRoot {
                symbol: symbol("r"),
                radicand: atom("s - 4"),
            }],
        )?,
        &[atom("I")],
        &Atom::one(),
        Prescription::PlusI0,
        "real s above the branch point",
    )?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    hit(&root, "5", Some(sheets.clone()))??
        .boundary
        .validate()?;
    // s = 8 is a zero of the norm 8 - s of the letter 2 + r; s = 4 is the
    // branch point.
    for at in ["8", "4"] {
        assert!(matches!(
            hit(&root, at, Some(sheets.clone()))?,
            Err(Error::InvalidInput(_))
        ));
    }
    Ok(())
}

#[test]
fn caller_conditions_are_tested_along_the_whole_segment() -> Result<()> {
    // Review finding 8: x - 1/2 is a condition of the identity only, not a
    // letter, so the kernel itself does not know it.
    let flow = plain_flow(&["x + 1"], &[vec![vec!["1"]]], &["x - 1/2"])?;
    let p = Precision::decimal(60)?;
    let source = CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("x", "0")])),
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 1)?,
        coefficients: vec![vec![p.i(1)], vec![p.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            30,
            p.bits,
            vec![vec![p.real(0)]; 2],
            "exact normalization",
        )?,
    };
    let to = |x: &str| {
        flow.transport_from(
            &source,
            &point(&[("x", x)]),
            None,
            EpsilonRange::new(0, 1)?,
            &options(16, 4),
            &RunContext::default(),
        )
    };
    assert!(to("1/4").is_ok());
    // Both ends satisfy the condition, the segment crosses x = 1/2.
    assert!(matches!(to("1"), Err(Error::Unsupported(_))));
    // A destination on the condition's surface.
    assert!(to("1/2").is_err());
    Ok(())
}

#[test]
fn single_pass_evaluation_skips_sources_off_the_real_line() -> Result<()> {
    // Review finding 8: a bank may hold sources that the real straight
    // kernel cannot start from; they are skipped, not fatal.
    let flow = plain_flow(&["x + 1"], &[vec![vec!["1"]]], &[])?;
    let p = Precision::decimal(60)?;
    let seed = |coordinates: CachedPoint| -> Result<CachedBoundary> {
        Ok(CachedBoundary {
            identity: flow.identity().clone(),
            point: coordinates,
            kind: PointKind::Physical,
            range: EpsilonRange::new(0, 1)?,
            coefficients: vec![vec![p.i(1)], vec![p.zero()]],
            accuracy: BoundaryAccuracy::supplied(
                30,
                p.bits,
                vec![vec![p.real(0)]; 2],
                "exact normalization",
            )?,
        })
    };
    let mut bank = RustFlowCache::default();
    // A complex source next to the destination, a real one farther away.
    bank.insert(seed(CachedPoint::Exact(point(&[("x", "1 + 1/100 𝑖")])))?)?;
    bank.insert(seed(CachedPoint::Exact(point(&[("x", "0")])))?)?;
    let result = flow.evaluate_single_pass(
        &bank,
        &point(&[("x", "1")]),
        None,
        EpsilonRange::new(0, 1)?,
        &options(16, 4),
        &RunContext::default(),
        &policy(),
    )?;
    assert_eq!(result.boundary_attempts.len(), 1);
    assert_eq!(
        result.starting_point.restart_coordinates()?,
        point(&[("x", "0")])
    );
    // Y_1 = log(2).
    assert!(within(
        p,
        &result.boundary.coefficients[1][0],
        &p.log(&p.i(2)),
        &result.boundary.accuracy.comparison_errors()[1][0]
    ));
    Ok(())
}

#[test]
fn kernel_evidence_survives_the_binary_cache_and_old_json_reads_as_supplied() -> Result<()> {
    // Review finding 9: version 9 of the binary bank keeps the evidence kind,
    // the hop count and the origin; evidence serialized before the field
    // existed reads as supplied and keeps the uniform floor.
    let flow = logarithm_flow()?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let range = EpsilonRange::new(0, 3)?;
    let source = unit_seed(&flow, point(&[("s", "1")]), Some(sheets.clone()), 40)?;
    let origin = source.accuracy.provenance().to_owned();
    let first = flow.transport_from(
        &source,
        &point(&[("s", "2")]),
        Some(&sheets),
        range,
        &options(16, 4),
        &RunContext::default(),
    )?;
    let mut bank = RustFlowCache::default();
    bank.insert(first.boundary.clone())?;
    let directory = std::env::temp_dir().join(format!(
        "canonical-kernel-evidence-{}-{:?}",
        std::process::id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&directory).unwrap();
    bank.save(&directory)?;
    let loaded = RustFlowCache::load(&directory);
    std::fs::remove_dir_all(&directory).unwrap();
    let loaded = loaded?;
    assert_eq!(loaded.len(), 1);
    let stored = &loaded.entries()[0];
    assert_eq!(stored.accuracy.evidence(), EvidenceKind::KernelEstimate);
    assert_eq!(stored.accuracy.kernel_hops(), 1);
    assert_eq!(
        stored.accuracy.provenance(),
        first.boundary.accuracy.provenance()
    );
    // The next hop continues the chain from the stored origin.
    let second = flow.transport_from(
        stored,
        &point(&[("s", "3")]),
        Some(&sheets),
        range,
        &options(16, 4),
        &RunContext::default(),
    )?;
    assert_eq!(second.boundary.accuracy.kernel_hops(), 2);
    assert!(
        second
            .boundary
            .accuracy
            .provenance()
            .ends_with(&format!("origin: {origin}"))
    );
    // The kernel's errors are complete: no floor on the next hop.
    let inherited = second.diagnostics.as_ref().unwrap().inherited_error;
    assert!(
        inherited < 10f64.powi(-(stored.accuracy.verified_digits() as i32)),
        "{inherited:e}"
    );
    // JSON written before the evidence field existed.
    let mut json = serde_json::to_value(&first.boundary.accuracy).unwrap();
    assert_eq!(json["evidence"]["KernelEstimate"]["hops"], 1);
    json.as_object_mut().unwrap().remove("evidence");
    let old: BoundaryAccuracy = serde_json::from_value(json).unwrap();
    assert_eq!(old.evidence(), EvidenceKind::Supplied);
    assert_eq!(old.kernel_hops(), 0);
    let mut supplied = first.boundary.clone();
    supplied.accuracy = old;
    let floored = flow.transport_from(
        &supplied,
        &point(&[("s", "3")]),
        Some(&sheets),
        range,
        &options(16, 4),
        &RunContext::default(),
    )?;
    let inherited = floored.diagnostics.as_ref().unwrap().inherited_error;
    assert!(
        inherited >= 10f64.powi(-(supplied.accuracy.verified_digits() as i32)),
        "{inherited:e}"
    );
    assert_eq!(floored.boundary.accuracy.kernel_hops(), 1);
    Ok(())
}

#[test]
fn complex_zeros_next_to_the_segment_do_not_obstruct_it() -> Result<()> {
    // Review finding 3: the irreducible cubic
    // 10^61 ((2x - 1)^2 + 4 10^-60)(x + 5) + 1 has its complex zeros at
    // 1/2 +- 1.002e-30 i. No real zero lies on the segment from 0 to 1, which
    // Sturm's theorem decides exactly; the former numerical test, an imaginary
    // part below 10^-(digits + 8) = 10^-24, refused the path.
    let letter = "4*10^61 x^3 + 16*10^61 x^2 + (40 - 19*10^61) x + 5*10^61 + 201";
    let flow = plain_flow(&[letter], &[vec![vec!["1"]]], &[])?;
    let p = Precision::decimal(80)?;
    let source = CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("x", "0")])),
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 1)?,
        coefficients: vec![vec![p.i(1)], vec![p.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            30,
            p.bits,
            vec![vec![p.real(0)]; 2],
            "exact normalization",
        )?,
    };
    let result = flow.transport_from(
        &source,
        &point(&[("x", "1")]),
        None,
        EpsilonRange::new(0, 1)?,
        &FlowOptions {
            max_steps: 5000,
            ..options(16, 4)
        },
        &RunContext::default(),
    )?;
    // Y_1 = log(P(1) / P(0)) with P(1) = 6 10^61 + 241, P(0) = 5 10^61 + 201.
    let ten = p.powi(&p.i(10), 61);
    let expected = p.log(&p.div(
        &p.add(&p.mul(&p.i(6), &ten), &p.i(241)),
        &p.add(&p.mul(&p.i(5), &ten), &p.i(201)),
    ));
    assert!(within(
        p,
        &result.boundary.coefficients[1][0],
        &expected,
        &result.boundary.accuracy.comparison_errors()[1][0]
    ));
    // The path passes within 10^-30 of the zeros, in many short charts.
    assert!(result.diagnostics.unwrap().steps > 200);
    Ok(())
}

// ---------------------------------------------------------------------------
// Second review follow-up (PR #34): the constant content of radicands
// ---------------------------------------------------------------------------

/// `dY = eps dlog(letter) Y` on one variable `x` with one registered root
/// `r^2 = radicand`.
fn root_letter_flow(letter: &str, radicand: &str) -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x")],
            &[atom(letter)],
            &[vec![vec![Atom::one()]]],
            vec![SquareRoot {
                symbol: symbol("r"),
                radicand: atom(radicand),
            }],
        )?,
        &[atom("R")],
        &Atom::one(),
        Prescription::PlusI0,
        "real x on the segment; explicit root germ",
    )
}

/// A Gaussian rational `n_re / d_re + i n_im / d_im`.
type Gaussian = ((i64, i64), (i64, i64));

fn real(n: i64, d: i64) -> Gaussian {
    ((n, d), (0, 1))
}

fn gaussian_value(p: Precision, ((n, d), (m, e)): Gaussian) -> ComplexFloat {
    p.add(
        &p.scale(&p.i(n), 1, d),
        &p.mul(&p.complex(0, 1), &p.scale(&p.i(m), 1, e)),
    )
}

/// `sum_k coefficients[k] x^k`.
fn polynomial_value(p: Precision, coefficients: &[ComplexFloat], x: &ComplexFloat) -> ComplexFloat {
    coefficients
        .iter()
        .rev()
        .fold(p.zero(), |sum, c| p.add(&p.mul(&sum, x), c))
}

/// Exact solution of `dY = eps dlog(L) Y`, `Y(x0) = 1`, with `r^2 = R(x)`
/// and `L = a(x) + b(x) r`, along the real segment from `x0` to `x1`:
/// `Y_1(x1) = log(L(x1) / L(x0))` on the branch that follows the path, and
/// `Y_k = Y_1^k / k!`.
struct ContinuedLogarithm {
    /// `Y_1(x1)`.
    logarithm: ComplexFloat,
    /// Sheet of the continued root at `x1`.
    sheet: RootSheet,
    /// Smallest of `|R|`, `|L|` and `|a - b r|` at the visited points, each
    /// relative to its largest value there: small when the path passes
    /// close to a zero of the radicand or of the letter on either sheet.
    nearness: f64,
}

/// The reference of `ContinuedLogarithm` in 80-digit arithmetic. The root
/// starts on `sheet` and is continued over 256 pieces of the segment, each
/// time on the sign of the principal root nearest to the previous value; the
/// logarithm is the sum of the principal logarithms of the ratios of
/// consecutive letter values. A piece on which either choice is not clear
/// (the root changes by more than a quarter of its size, or the letter's
/// argument by more than 1/2) is bisected, up to 2^-40 of the segment.
/// Returns `None` when that does not resolve it: a zero of `R` or `L` on the
/// path. `radicand` evaluates `R`, a polynomial or a rational function.
fn continued_logarithm(
    p: Precision,
    radicand: &dyn Fn(&ComplexFloat) -> ComplexFloat,
    a: &[ComplexFloat],
    b: &[ComplexFloat],
    (x0, x1): (&ComplexFloat, &ComplexFloat),
    sheet: RootSheet,
) -> Option<ContinuedLogarithm> {
    struct State {
        x: ComplexFloat,
        r: ComplexFloat,
        letter: ComplexFloat,
    }
    let half = p.scale(&p.i(1), 1, 2);
    let sqrt = |value: &ComplexFloat| p.pow(value, &half);
    let mut moduli = [(f64::INFINITY, 0.0_f64); 3];
    // Values at `x` on the sheet of `r`, recorded for the nearness measure.
    let mut visit = |x: &ComplexFloat, r: &ComplexFloat| -> ComplexFloat {
        let (av, bv) = (polynomial_value(p, a, x), polynomial_value(p, b, x));
        let letter = p.add(&av, &p.mul(&bv, r));
        let other = p.sub(&av, &p.mul(&bv, r));
        for (modulus, value) in moduli.iter_mut().zip([&radicand(x), &letter, &other]) {
            let size = p.norm(value).to_f64();
            *modulus = (modulus.0.min(size), modulus.1.max(size));
        }
        letter
    };
    // Continue from `from` to `x`, bisecting while the step is unclear.
    fn advance(
        p: Precision,
        radicand: &dyn Fn(&ComplexFloat) -> ComplexFloat,
        sqrt: &dyn Fn(&ComplexFloat) -> ComplexFloat,
        visit: &mut dyn FnMut(&ComplexFloat, &ComplexFloat) -> ComplexFloat,
        from: State,
        x: ComplexFloat,
        depth: u32,
        logarithm: &mut ComplexFloat,
    ) -> Option<State> {
        let principal = sqrt(&radicand(&x));
        let near = p.norm(&p.sub(&principal, &from.r)).to_f64();
        let far = p.norm(&p.add(&principal, &from.r)).to_f64();
        let clear_root = near.min(far) * 4.0 < near.max(far);
        let r = if near < far {
            principal
        } else {
            p.neg(&principal)
        };
        if clear_root {
            let letter = visit(&x, &r);
            let step = p.log(&p.div(&letter, &from.letter));
            if p.finite(&step) && step.im.to_f64().abs() <= 0.5 {
                *logarithm = p.add(logarithm, &step);
                return Some(State { x, r, letter });
            }
        }
        if depth == 0 {
            return None;
        }
        let middle = p.scale(&p.add(&from.x, &x), 1, 2);
        let middle = advance(p, radicand, sqrt, visit, from, middle, depth - 1, logarithm)?;
        advance(p, radicand, sqrt, visit, middle, x, depth - 1, logarithm)
    }
    let mut r = sqrt(&radicand(x0));
    if sheet == RootSheet::Opposite {
        r = p.neg(&r);
    }
    let letter = visit(x0, &r);
    let mut state = State {
        x: x0.clone(),
        r,
        letter,
    };
    let mut logarithm = p.zero();
    const PIECES: i64 = 256;
    for k in 1..=PIECES {
        let x = p.add(x0, &p.scale(&p.sub(x1, x0), k, PIECES));
        state = advance(p, radicand, &sqrt, &mut visit, state, x, 40, &mut logarithm)?;
    }
    let principal = sqrt(&radicand(x1));
    let sheet = if p.norm(&p.sub(&principal, &state.r)) < p.norm(&p.add(&principal, &state.r)) {
        RootSheet::Principal
    } else {
        RootSheet::Opposite
    };
    let nearness = moduli
        .iter()
        .map(|(smallest, largest)| smallest / largest)
        .fold(f64::INFINITY, f64::min);
    Some(ContinuedLogarithm {
        logarithm,
        sheet,
        nearness,
    })
}

/// `|value - Y_1^order / order!| <= allowed` for every order of a scalar
/// result, with the largest ratio of the actual to the allowed error.
fn logarithm_series_error(
    p: Precision,
    coefficients: &[Vec<ComplexFloat>],
    allowed: &[Vec<Float>],
    logarithm: &ComplexFloat,
) -> std::result::Result<f64, String> {
    let mut expected = p.i(1);
    let mut worst = 0.0_f64;
    for (order, (row, allowed)) in coefficients.iter().zip(allowed).enumerate() {
        if order > 0 {
            expected = p.div(&p.mul(&expected, logarithm), &p.i(order as i64));
        }
        let error = p.norm(&p.sub(&row[0], &expected));
        if error > allowed[0] {
            return Err(format!(
                "order {order}: {} vs exact {expected}, error {error:.3e} above the reported {:.3e}",
                row[0], allowed[0]
            ));
        }
        worst = worst.max(error.to_f64() / allowed[0].to_f64());
    }
    Ok(worst)
}

#[test]
fn radicands_with_constant_denominators_keep_their_constant_factor() -> Result<()> {
    // Second review follow-up, found by the verifier's randomized search
    // against exact references: the kernel stored every radicand without
    // its constant denominator and continued r = sqrt(4 x + 1) for
    // r^2 = x + 1/4. For 3 + r from x = 0 to 1 it returned 0.26928 with an
    // error estimate of 4e-25, against the exact log((3 + sqrt(5)/2) / (7/2))
    // = 0.16261. With 2 r - x - 3 and r^2 = x + 2^-7 the rescaled letter had
    // a zero on the segment that the singular polynomials, built from the
    // registered radicand, did not contain, and the transport failed.
    let p = Precision::decimal(80)?;
    let range = EpsilonRange::new(0, 3)?;
    let cases: [(&str, &str, Vec<Gaussian>, [Gaussian; 2], [Gaussian; 1]); 8] = [
        (
            "3 + r",
            "x + 1/4",
            vec![real(1, 4), real(1, 1)],
            [real(3, 1), real(0, 1)],
            [real(1, 1)],
        ),
        (
            "3 + r",
            "(4*x + 1)/4",
            vec![real(1, 4), real(1, 1)],
            [real(3, 1), real(0, 1)],
            [real(1, 1)],
        ),
        (
            "3 + r",
            "x/9 + 1",
            vec![real(1, 1), real(1, 9)],
            [real(3, 1), real(0, 1)],
            [real(1, 1)],
        ),
        (
            "3 + r",
            "1 - x/2",
            vec![real(1, 1), real(-1, 2)],
            [real(3, 1), real(0, 1)],
            [real(1, 1)],
        ),
        // A negative radicand: r = i sqrt(1 - x/2) on the principal sheet.
        (
            "3 + r",
            "(2 - x)/(-2)",
            vec![real(-1, 1), real(1, 2)],
            [real(3, 1), real(0, 1)],
            [real(1, 1)],
        ),
        (
            "2*r - x - 3",
            "x + 2^-7",
            vec![real(1, 128), real(1, 1)],
            [real(-3, 1), real(-1, 1)],
            [real(2, 1)],
        ),
        // A Gaussian constant content.
        (
            "3 + r",
            "(x + 𝑖)/4",
            vec![((0, 1), (1, 4)), real(1, 4)],
            [real(3, 1), real(0, 1)],
            [real(1, 1)],
        ),
        // An integer radicand, as in the Higgs+jet systems, was never
        // affected.
        (
            "3 + r",
            "4*x + 1",
            vec![real(1, 1), real(4, 1)],
            [real(3, 1), real(0, 1)],
            [real(1, 1)],
        ),
    ];
    let checked_options = FlowOptions {
        digits: 16,
        guard_digits: 14,
        series_order: 64,
        ..Default::default()
    };
    for (letter, radicand, coefficients, a, b) in cases {
        let flow = root_letter_flow(letter, radicand)?;
        let coefficients = coefficients
            .into_iter()
            .map(|c| gaussian_value(p, c))
            .collect::<Vec<_>>();
        let a = a.map(|c| gaussian_value(p, c));
        let b = b.map(|c| gaussian_value(p, c));
        let destination = point(&[("x", "1")]);
        for sheet in [RootSheet::Principal, RootSheet::Opposite] {
            let case = format!("{letter}, r^2 = {radicand}, {sheet:?}");
            let ContinuedLogarithm {
                logarithm,
                sheet: destination_sheet,
                ..
            } = continued_logarithm(
                p,
                &|x| polynomial_value(p, &coefficients, x),
                &a,
                &b,
                (&p.i(0), &p.i(1)),
                sheet,
            )
            .expect("a path without zeros");
            let source_germ = germ(&[("r", sheet)]);
            let target_germ = germ(&[("r", destination_sheet)]);
            let source = unit_seed(&flow, point(&[("x", "0")]), Some(source_germ), 45)?;
            for (digits, guard) in [(16, 4), (30, 10)] {
                let result = flow.transport_from(
                    &source,
                    &destination,
                    Some(&target_germ),
                    range,
                    &options(digits, guard),
                    &RunContext::default(),
                )?;
                assert!(result.boundary.accuracy.verified_digits() >= digits);
                logarithm_series_error(
                    p,
                    &result.boundary.coefficients,
                    &result.transport_errors,
                    &logarithm,
                )
                .unwrap_or_else(|message| panic!("{case}, {digits}/{guard}: {message}"));
            }
            // The bank route of the kernel and the checked interface agree.
            let mut bank = RustFlowCache::default();
            bank.insert(source.clone())?;
            let single = flow.evaluate_single_pass(
                &bank,
                &destination,
                Some(&target_germ),
                range,
                &options(16, 4),
                &RunContext::default(),
                &policy(),
            )?;
            logarithm_series_error(
                p,
                &single.boundary.coefficients,
                &single.transport_errors,
                &logarithm,
            )
            .unwrap_or_else(|message| panic!("{case}, single pass: {message}"));
            let checked = flow.evaluate_to(
                &mut bank,
                &destination,
                Some(&target_germ),
                range,
                &checked_options,
                &RunContext::default(),
                &policy(),
            )?;
            logarithm_series_error(
                p,
                &checked.boundary.coefficients,
                checked.boundary.accuracy.comparison_errors(),
                &logarithm,
            )
            .unwrap_or_else(|message| panic!("{case}, checked: {message}"));
            for order in 0..4 {
                let allowed = single.transport_errors[order][0].clone()
                    + &checked.boundary.accuracy.comparison_errors()[order][0];
                assert!(
                    within(
                        p,
                        &single.boundary.coefficients[order][0],
                        &checked.boundary.coefficients[order][0],
                        &allowed
                    ),
                    "{case}: kernel and checked transport differ at order {order}"
                );
            }
        }
    }
    Ok(())
}

/// Deterministic SplitMix64 generator for the randomized test.
struct SplitMix(u64);

impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    /// Uniform in `low..=high`.
    fn range(&mut self, low: i64, high: i64) -> i64 {
        low + (self.next() % (high - low + 1) as u64) as i64
    }
    fn chance(&mut self, numerator: u64, denominator: u64) -> bool {
        self.next() % denominator < numerator
    }
    /// A rational with a small numerator and a denominator that is often
    /// not one.
    fn fraction(&mut self, nonzero: bool) -> (i64, i64) {
        const DENOMINATORS: [i64; 11] = [1, 1, 2, 3, 4, 5, 7, 9, 16, 27, 128];
        let numerator = loop {
            let n = self.range(-9, 9);
            if n != 0 || !nonzero {
                break n;
            }
        };
        let d = DENOMINATORS[self.range(0, DENOMINATORS.len() as i64 - 1) as usize];
        (numerator, d)
    }
}

fn fraction_text((n, d): (i64, i64)) -> String {
    format!("({n}/{d})")
}

fn gaussian_text(((n, d), (m, e)): Gaussian) -> String {
    format!("({} + {}*𝑖)", fraction_text((n, d)), fraction_text((m, e)))
}

/// Number of cases of `random_root_letters_stay_within_their_reported_errors`,
/// 300 unless `RUSTFLOW_RANDOM_RADICAND_CASES` is set.
fn random_cases() -> usize {
    std::env::var("RUSTFLOW_RANDOM_RADICAND_CASES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(300)
}

#[test]
fn random_root_letters_stay_within_their_reported_errors() -> Result<()> {
    // Second review follow-up: a property test over rational and Gaussian
    // rational radicands of degree one and two with small denominators,
    // letters a(x) + b(x) r linear in the root, random real segments and
    // both start sheets, at 16/4 and 16/8 (double-double) and 30/10 (MPFR).
    // Every completed transport must lie within its reported transport
    // error of the exact continued logarithm (the boundary is exact). More
    // cases: RUSTFLOW_RANDOM_RADICAND_CASES=2000 cargo test --release
    // --test canonical_kernel random_root_letters -- --nocapture.
    let p = Precision::decimal(80)?;
    let range = EpsilonRange::new(0, 2)?;
    let mut random = SplitMix(0x5eed_0f_ad1c_a2d5);
    let cases = random_cases();
    let (mut completed, mut crossing, mut near, mut accuracy, mut starts_on_zero) = (0, 0, 0, 0, 0);
    let logarithm_of = |reference: &ContinuedLogarithm| reference.logarithm.clone();
    let mut worst = 0.0_f64;
    for case in 0..cases {
        let gaussian = random.chance(1, 2);
        let degree = random.range(1, 2) as usize;
        let mut radicand = (0..=degree)
            .map(|k| {
                let re = random.fraction(k == degree && !gaussian);
                let im = if gaussian && random.chance(1, 2) {
                    random.fraction(false)
                } else {
                    (0, 1)
                };
                (re, im)
            })
            .collect::<Vec<Gaussian>>();
        if gaussian && radicand.iter().all(|(_, (m, _))| *m == 0) {
            radicand[0].1 = random.fraction(true);
        }
        let ((n, _), (m, _)) = radicand[degree];
        if n == 0 && m == 0 {
            radicand[degree].0 = random.fraction(true);
        }
        let optional = |random: &mut SplitMix, chance: u64| {
            if random.chance(1, chance) {
                random.fraction(false)
            } else {
                (0, 1)
            }
        };
        let a = [random.fraction(false), optional(&mut random, 2)];
        let b = [random.fraction(true), optional(&mut random, 3)];
        let x0 = random.range(-8, 16);
        let x1 = loop {
            let x1 = random.range(-8, 16);
            if (x1 - x0).abs() >= 2 {
                break x1;
            }
        };
        let sheet = if random.chance(1, 2) {
            RootSheet::Principal
        } else {
            RootSheet::Opposite
        };
        let (digits, guard) = [(16, 4), (16, 8), (30, 10)][random.range(0, 2) as usize];
        let radicand_text = radicand
            .iter()
            .enumerate()
            .map(|(k, &c)| format!("{} * x^{k}", gaussian_text(c)))
            .collect::<Vec<_>>()
            .join(" + ");
        let letter_text = format!(
            "{} + {} * x + ({} + {} * x) * r",
            fraction_text(a[0]),
            fraction_text(a[1]),
            fraction_text(b[0]),
            fraction_text(b[1])
        );
        let label = format!(
            "case {case}: L = {letter_text}, r^2 = {radicand_text}, x {}/8 -> {}/8, {sheet:?}, {digits}/{guard}",
            x0, x1
        );
        let coefficients = radicand
            .iter()
            .map(|&c| gaussian_value(p, c))
            .collect::<Vec<_>>();
        let a_values = a.map(|(n, d)| p.scale(&p.i(n), 1, d));
        let b_values = b.map(|(n, d)| p.scale(&p.i(n), 1, d));
        let x0_value = p.scale(&p.i(x0), 1, 8);
        // A start on a zero of the radicand or of the letter on either sheet
        // is not a valid boundary point.
        let norm_at_start = {
            let (av, bv) = (
                polynomial_value(p, &a_values, &x0_value),
                polynomial_value(p, &b_values, &x0_value),
            );
            let rv = polynomial_value(p, &coefficients, &x0_value);
            [
                rv.clone(),
                p.sub(&p.mul(&av, &av), &p.mul(&p.mul(&bv, &bv), &rv)),
            ]
        };
        if norm_at_start
            .iter()
            .any(|value| p.norm(value).to_f64() < 1e-60)
        {
            starts_on_zero += 1;
            continue;
        }
        let reference = continued_logarithm(
            p,
            &|x| polynomial_value(p, &coefficients, x),
            &a_values,
            &b_values,
            (&x0_value, &p.scale(&p.i(x1), 1, 8)),
            sheet,
        );
        let flow = root_letter_flow(&letter_text, &radicand_text)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        let source = CachedBoundary {
            identity: flow.identity().clone(),
            point: CachedPoint::Exact(point(&[("x", &format!("{x0}/8"))]))
                .with_root_germ(germ(&[("r", sheet)]))?,
            kind: PointKind::Physical,
            range,
            coefficients: vec![vec![p.i(1)], vec![p.zero()], vec![p.zero()]],
            accuracy: BoundaryAccuracy::supplied(
                45,
                p.bits,
                vec![vec![p.real(0)]; 3],
                "exact normalization",
            )?,
        };
        let destination_sheet = reference.as_ref().map_or(sheet, |r| r.sheet);
        let result = flow.transport_from(
            &source,
            &point(&[("x", &format!("{x1}/8"))]),
            Some(&germ(&[("r", destination_sheet)])),
            range,
            &options(digits, guard),
            &RunContext::default(),
        );
        let Some(reference) = reference else {
            // The reference meets a zero of the radicand or of the letter on
            // the path, which the kernel must refuse.
            match result {
                Err(Error::Unsupported(_) | Error::Accuracy(_)) => crossing += 1,
                Ok(_) => panic!("{label}: transported through a zero of the radicand or letter"),
                Err(error) => panic!("{label}: {error}"),
            }
            continue;
        };
        match result {
            Ok(result) => {
                completed += 1;
                let ratio = logarithm_series_error(
                    p,
                    &result.boundary.coefficients,
                    &result.transport_errors,
                    &logarithm_of(&reference),
                )
                .unwrap_or_else(|message| panic!("{label}: {message}"));
                worst = worst.max(ratio);
            }
            // The segment meets a zero on the other sheet: the letter's
            // conjugate a - b r, or its norm, vanishes there.
            Err(Error::Unsupported(_)) if reference.nearness < 1e-2 => near += 1,
            Err(Error::Accuracy(_)) => accuracy += 1,
            // A wrong sheet, a refused regular path or any other error.
            Err(error) => panic!(
                "{label}: {error} (nearness of a zero {:.2e})",
                reference.nearness
            ),
        }
    }
    eprintln!(
        "{cases} cases: {completed} completed within their reported errors (largest true/reported error {worst:.3e}); refused: {crossing} crossing a zero of R or L, {near} meeting a zero of a - b r, {accuracy} accuracy; {starts_on_zero} starting on a zero"
    );
    assert!(completed * 10 >= cases * 6, "too few completed cases");
    Ok(())
}

// ---------------------------------------------------------------------------
// Third review follow-up (PR #34)
// ---------------------------------------------------------------------------

/// The unit boundary `Y = (1, 0)` at `x = 0` of a scalar `plain_flow`.
fn plain_seed(flow: &RustFlow<CanonicalAlgebraicSystem>, digits: u32) -> Result<CachedBoundary> {
    let p = Precision::decimal(digits + 20)?;
    Ok(CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("x", "0")])),
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 1)?,
        coefficients: vec![vec![p.i(1)], vec![p.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            digits,
            p.bits,
            vec![vec![p.real(0)]; 2],
            "exact normalization",
        )?,
    })
}

#[test]
fn steps_below_the_binary64_normal_range_are_errors_not_panics() -> Result<()> {
    // Finding 2: a singular point at a subnormal distance from the start
    // (x + 10^-323 at 16/4), or a step limit below the binary64 range (x +
    // 10^-280 at 200/80 with series order 8, where the step is 10^-327),
    // made the first proposed step round to zero, and the chart divided by
    // it. A distance of 10^-310 is subnormal too.
    for (letter, digits, guard, order) in [
        ("x + 1/10^323", 16, 4, 64),
        ("x + 1/10^280", 200, 80, 8),
        ("x + 1/10^310", 16, 4, 64),
    ] {
        let flow = plain_flow(&[letter], &[vec![vec!["1"]]], &[])?;
        let source = plain_seed(&flow, digits + guard)?;
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            flow.transport_from(
                &source,
                &point(&[("x", "1")]),
                None,
                EpsilonRange::new(0, 1)?,
                &FlowOptions {
                    series_order: order,
                    ..options(digits, guard)
                },
                &RunContext::default(),
            )
        }));
        assert!(
            matches!(result, Ok(Err(Error::Numerical(_)))),
            "{letter} at {digits}/{guard}: {result:?}"
        );
    }
    // A singular point 10^-303 before the start: the first steps, about
    // 2.5 10^-304, are normal but lie below 2^-1000, where the step rounding
    // used to return NaN (a conversion error). They grow by a quarter per
    // chart, about 3,100 charts to x = 1.
    let flow = plain_flow(&["x + 1/10^303"], &[vec![vec!["1"]]], &[])?;
    let result = flow.transport_from(
        &plain_seed(&flow, 30)?,
        &point(&[("x", "1")]),
        None,
        EpsilonRange::new(0, 1)?,
        &FlowOptions {
            max_steps: 5000,
            ..options(16, 4)
        },
        &RunContext::default(),
    )?;
    // Y_1 = log((1 + 10^-303) / 10^-303).
    let p = Precision::decimal(320)?;
    let tiny = p.powi(&p.i(10), -303);
    let expected = p.log(&p.div(&p.add(&p.i(1), &tiny), &tiny));
    assert!(
        within(
            p,
            &result.boundary.coefficients[1][0],
            &expected,
            &result.boundary.accuracy.comparison_errors()[1][0]
        ),
        "{} vs {expected}",
        result.boundary.coefficients[1][0]
    );
    assert!(result.diagnostics.unwrap().steps > 3000);
    Ok(())
}

#[test]
fn complex_zeros_within_the_quadratic_rounding_of_the_segment_do_not_obstruct_it() -> Result<()> {
    // Finding 3: the complex zeros of (2x - 1)^2 + 4 10^-80 (1/2 +- 10^-40 i)
    // and of (3x - 1)^2 + 10^-78 ((1 +- 10^-39 i)/3) were computed from a
    // discriminant rounded at 256 bits, which cancelled to a double real
    // zero on the segment.
    let p = Precision::decimal(120)?;
    let ten = |k: i64| p.powi(&p.i(10), k);
    for (letter, destination, value) in [
        (
            "(2*x - 1)^2 + 4/10^80",
            "3/4",
            Box::new(|x: &ComplexFloat| {
                let u = p.sub(&p.mul(&p.i(2), x), &p.i(1));
                p.add(&p.mul(&u, &u), &p.mul(&p.i(4), &ten(-80)))
            }) as Box<dyn Fn(&ComplexFloat) -> ComplexFloat>,
        ),
        (
            "(3*x - 1)^2 + 1/10^78",
            "1",
            Box::new(|x: &ComplexFloat| {
                let u = p.sub(&p.mul(&p.i(3), x), &p.i(1));
                p.add(&p.mul(&u, &u), &ten(-78))
            }),
        ),
    ] {
        let flow = plain_flow(&[letter], &[vec![vec!["1"]]], &[])?;
        let result = flow.transport_from(
            &plain_seed(&flow, 30)?,
            &point(&[("x", destination)]),
            None,
            EpsilonRange::new(0, 1)?,
            &FlowOptions {
                max_steps: 5000,
                ..options(16, 4)
            },
            &RunContext::default(),
        )?;
        // The letter is positive on the segment: Y_1 = log(L(x1) / L(0)).
        let x1 = match destination {
            "1" => p.i(1),
            _ => p.scale(&p.i(3), 1, 4),
        };
        let expected = p.log(&p.div(&value(&x1), &value(&p.i(0))));
        assert!(
            within(
                p,
                &result.boundary.coefficients[1][0],
                &expected,
                &result.boundary.accuracy.comparison_errors()[1][0]
            ),
            "{letter}: {} vs {expected}",
            result.boundary.coefficients[1][0]
        );
        // The path passes within 10^-39 of the zeros, in many short charts.
        assert!(result.diagnostics.unwrap().steps > 200, "{letter}");
    }
    Ok(())
}

/// Transports `Y = 1` at `x0` along `x0 -> x1` for the letter `a + b r` with
/// `r^2 = radicand`, from `sheet`, at 16/4 and 30/10, and compares every
/// order with the exact continued logarithm. Returns the destination sheet.
#[allow(clippy::too_many_arguments)]
fn check_root_letter(
    p: Precision,
    letter: &str,
    radicand: &str,
    value: &dyn Fn(&ComplexFloat) -> ComplexFloat,
    a: &[ComplexFloat],
    b: &[ComplexFloat],
    (x0, x1): (&str, &str),
    sheet: RootSheet,
) -> Result<RootSheet> {
    let flow = root_letter_flow(letter, radicand)?;
    let range = EpsilonRange::new(0, 3)?;
    let at = |text: &str| -> ComplexFloat {
        let (n, d) = text.split_once('/').unwrap_or((text, "1"));
        p.scale(&p.i(n.parse().unwrap()), 1, d.parse().unwrap())
    };
    let case = format!("{letter}, r^2 = {radicand}, {x0} -> {x1}, {sheet:?}");
    let reference = continued_logarithm(p, value, a, b, (&at(x0), &at(x1)), sheet)
        .unwrap_or_else(|| panic!("{case}: a path without zeros"));
    let source = unit_seed(&flow, point(&[("x", x0)]), Some(germ(&[("r", sheet)])), 45)?;
    for (digits, guard) in [(16, 4), (30, 10)] {
        let result = flow.transport_from(
            &source,
            &point(&[("x", x1)]),
            Some(&germ(&[("r", reference.sheet)])),
            range,
            &options(digits, guard),
            &RunContext::default(),
        )?;
        assert!(result.boundary.accuracy.verified_digits() >= digits);
        let worst = logarithm_series_error(
            p,
            &result.boundary.coefficients,
            &result.transport_errors,
            &reference.logarithm,
        )
        .unwrap_or_else(|message| panic!("{case}, {digits}/{guard}: {message}"));
        eprintln!("{case}, {digits}/{guard}: largest true/reported error {worst:.3e}");
    }
    Ok(reference.sheet)
}

#[test]
fn radicands_with_polynomial_denominators_follow_the_exact_logarithm() -> Result<()> {
    // Finding 5: radicands that are rational functions, real and Gaussian,
    // on both sheets, against the exact logarithm of the continued letter.
    let p = Precision::decimal(80)?;
    let i = p.complex(0, 1);
    let quarter = p.scale(&p.i(1), 1, 4);
    let real = |x: &ComplexFloat| p.div(&p.add(x, &quarter), &p.add(&p.mul(&p.i(4), x), &p.i(4)));
    let gaussian = |x: &ComplexFloat| {
        p.div(
            &p.add(x, &p.scale(&i, 1, 2)),
            &p.add(&p.add(&p.mul(&p.i(3), x), &p.i(2)), &i),
        )
    };
    for sheet in [RootSheet::Principal, RootSheet::Opposite] {
        for (letter, a, b) in [
            ("3 + r", vec![p.i(3)], vec![p.i(1)]),
            ("2*r - x - 3", vec![p.i(-3), p.i(-1)], vec![p.i(2)]),
        ] {
            check_root_letter(
                p,
                letter,
                "(x + 1/4)/(4*x + 4)",
                &real,
                &a,
                &b,
                ("0", "1"),
                sheet,
            )?;
            check_root_letter(
                p,
                letter,
                "(x + 𝑖/2)/(3*x + 2 + 𝑖)",
                &gaussian,
                &a,
                &b,
                ("0", "1"),
                sheet,
            )?;
        }
    }
    Ok(())
}

#[test]
fn complex_radicand_germs_flip_across_the_negative_real_axis() -> Result<()> {
    // Finding 5: r^2 = -1/4 + (1/2 - x) i crosses the negative real axis at
    // x = 1/2, where the principal root jumps; the continued root ends on
    // the opposite sheet, and the destination germ must say so.
    let p = Precision::decimal(80)?;
    let i = p.complex(0, 1);
    let value = |x: &ComplexFloat| {
        p.add(
            &p.scale(&p.i(-1), 1, 4),
            &p.mul(&i, &p.sub(&p.scale(&p.i(1), 1, 2), x)),
        )
    };
    for (sheet, flipped) in [
        (RootSheet::Principal, RootSheet::Opposite),
        (RootSheet::Opposite, RootSheet::Principal),
    ] {
        let reached = check_root_letter(
            p,
            "3 + r",
            "-1/4 + (1/2 - x)*𝑖",
            &value,
            &[p.i(3)],
            &[p.i(1)],
            ("0", "1"),
            sheet,
        )?;
        assert_eq!(reached, flipped);
    }
    // Requesting the unflipped germ is refused.
    let flow = root_letter_flow("3 + r", "-1/4 + (1/2 - x)*𝑖")?;
    let source = unit_seed(
        &flow,
        point(&[("x", "0")]),
        Some(germ(&[("r", RootSheet::Principal)])),
        45,
    )?;
    let result = flow.transport_from(
        &source,
        &point(&[("x", "1")]),
        Some(&germ(&[("r", RootSheet::Principal)])),
        EpsilonRange::new(0, 3)?,
        &options(16, 4),
        &RunContext::default(),
    );
    assert!(matches!(result, Err(Error::InvalidInput(_))), "{result:?}");
    Ok(())
}

// ---------------------------------------------------------------------------
// Fourth review follow-up (PR #34)
// ---------------------------------------------------------------------------

/// A scalar boundary at `x = 0` with one coefficient per epsilon order, its
/// errors and its claimed digits, stored at `bits`.
fn scalar_seed(
    flow: &RustFlow<CanonicalAlgebraicSystem>,
    values: &[ComplexFloat],
    errors: &[Float],
    digits: u32,
    bits: u32,
) -> Result<CachedBoundary> {
    let p = Precision { bits };
    Ok(CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("x", "0")])),
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, values.len() as i32 - 1)?,
        coefficients: values.iter().map(|value| vec![p.round(value)]).collect(),
        accuracy: BoundaryAccuracy::supplied(
            digits,
            bits,
            errors
                .iter()
                .map(|error| vec![Float::with_val(bits, error.as_raw())])
                .collect(),
            "supplied test boundary",
        )?,
    })
}

/// `Y(x1)` of `dY = eps dlog(x + c) Y` from `Y(0)`: with
/// `lambda = log((x1 + c) / c)`, `Y_k(x1) = sum_j lambda^j / j! Y_{k-j}(0)`.
fn shifted_logarithm(
    p: Precision,
    c: &ComplexFloat,
    x1: &ComplexFloat,
    start: &[ComplexFloat],
) -> Vec<ComplexFloat> {
    let lambda = p.log(&p.div(&p.add(x1, c), c));
    (0..start.len())
        .map(|k| {
            let mut term = p.i(1);
            let mut sum = p.zero();
            for j in 0..=k {
                if j > 0 {
                    term = p.div(&p.mul(&term, &lambda), &p.i(j as i64));
                }
                sum = p.add(&sum, &p.mul(&term, &start[k - j]));
            }
            sum
        })
        .collect()
}

/// Every coefficient of a scalar result lies within its reported error of
/// `expected`; the largest ratio of true to reported error.
fn covered(
    p: Precision,
    label: &str,
    values: &[Vec<ComplexFloat>],
    errors: &[Vec<Float>],
    expected: &[ComplexFloat],
) -> f64 {
    let mut worst = 0.0_f64;
    for (order, ((value, error), expected)) in values.iter().zip(errors).zip(expected).enumerate() {
        let difference = p.norm(&p.sub(&value[0], expected));
        assert!(
            difference <= error[0],
            "{label}, order {order}: true error {:e} exceeds the reported {:e}",
            difference.to_f64(),
            error[0].to_f64()
        );
        let (difference, error) = (difference.to_f64(), error[0].to_f64());
        if difference.is_normal() && error.is_normal() {
            worst = worst.max(difference / error);
        }
    }
    worst
}

/// `dY = eps dlog(1/10^20 + r - w) Y` with `r^2 = x`, `w^2 = x + 10^-15`: the
/// letter is a difference of two roots that agree to about 15 digits, so its
/// value is evaluated in the working arithmetic with that cancellation.
fn cancelling_roots_flow() -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x")],
            &[atom("1/10^20 + r - w")],
            &[vec![vec![Atom::one()]]],
            vec![
                SquareRoot {
                    symbol: symbol("r"),
                    radicand: atom("x"),
                },
                SquareRoot {
                    symbol: symbol("w"),
                    radicand: atom("x + 1/10^15"),
                },
            ],
        )?,
        &[atom("U")],
        &Atom::one(),
        Prescription::PlusI0,
        "1 <= x <= 2 on the principal sheets; explicit root germ",
    )
}

#[test]
fn rounding_estimates_survive_working_precisions_beyond_1023_bits() -> Result<()> {
    // Finding 1: the relative rounding unit 2^(1 - bits) was computed with
    // powi, which returns zero from 1024 bits on (and 2^(1 - bits) is below
    // the binary64 range from 1076 bits on), so every rounding estimate
    // vanished and the exact norm of a root letter was never used.
    let reference = Precision::decimal(1000)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let third = reference.scale(&reference.i(1), 1, 3);
    let stored = Precision::decimal(700)?;
    let zero_errors = |count: usize| vec![Float::with_val(stored.bits, 0); count];
    let one = point(&[("x", "1")]);
    // (a) L = x + 10^50, Y = (1, 10^305 + 1/3) with 600 claimed digits, at
    // 50/10 with 250 arithmetic guard digits (1073 bits). The second
    // coefficient carries a rounding error of about 10^305 2^-1073.
    let flow = plain_flow(&["x + 10^50"], &[vec![vec!["1"]]], &[])?;
    let values = vec![stored.i(1), stored.round(&reference.add(&ten(305), &third))];
    let expected = shifted_logarithm(reference, &ten(50), &reference.i(1), &values);
    let wide = FlowOptions {
        arithmetic_guard_digits: 250,
        ..options(50, 10)
    };
    let result = flow.transport_from(
        &scalar_seed(&flow, &values, &zero_errors(2), 600, stored.bits)?,
        &one,
        None,
        EpsilonRange::new(0, 1)?,
        &wide,
        &RunContext::default(),
    )?;
    assert_eq!(result.diagnostics.as_ref().unwrap().working_bits, 1073);
    covered(
        reference,
        "x + 10^50 from a supplied source at 1073 bits",
        &result.boundary.coefficients,
        result.boundary.accuracy.comparison_errors(),
        &expected,
    );
    // The same through the kernel with complete zero errors (no floor).
    let rows = values.iter().map(|v| vec![v.clone()]).collect::<Vec<_>>();
    let errors = vec![vec![Float::with_val(stored.bits, 0)]; 2];
    let source = point(&[("x", "0")]);
    let kernel = flow.system().kernel()?;
    let solution = kernel.transport(
        &KernelRequest::new(&source, &one, None, &rows, &errors, 600).with_complete_errors(true),
        &wide,
        &RunContext::default(),
    )?;
    covered(
        reference,
        "x + 10^50 with complete errors at 1073 bits",
        &solution.coefficients,
        &solution.errors,
        &expected,
    );
    // (b) An O(1) boundary: Y = (1/3, 0) for L = x + 10000 at 200/80 with
    // 20 arithmetic guard digits (1040 bits); the rounding of 1/3 there is
    // about 1.4e-314, below the binary64 normal range.
    let flow = plain_flow(&["x + 10000"], &[vec![vec!["1"]]], &[])?;
    let values = vec![stored.round(&third), stored.zero()];
    let rows = values.iter().map(|v| vec![v.clone()]).collect::<Vec<_>>();
    let expected = shifted_logarithm(reference, &ten(4), &reference.i(1), &values);
    let narrow = FlowOptions {
        arithmetic_guard_digits: 20,
        ..options(200, 80)
    };
    let solution = flow.system().kernel()?.transport(
        &KernelRequest::new(&source, &one, None, &rows, &errors, 600).with_complete_errors(true),
        &narrow,
        &RunContext::default(),
    )?;
    assert_eq!(solution.diagnostics.working_bits, 1040);
    covered(
        reference,
        "x + 10000 at 1040 bits",
        &solution.coefficients,
        &solution.errors,
        &expected,
    );
    // (c) The escalation of the arithmetic leaves 1023 bits: at 150/10 the
    // cancellation of 1/10^20 + r - w exceeds the budget at 575 bits, and the
    // retry runs at 1173 bits, where U = (10^250 + 1/3, 10^250 + 1/7) is
    // rounded by about 10^250 2^-1173 (3.7e-104 in U_0, reported as zero
    // before). With U_1 = 0 the weights of the two orders differ by 10^250,
    // the weighted growth bound overflows, and the componentwise bound alone
    // is reported (before: a nonfinite error account).
    let flow = cancelling_roots_flow()?;
    let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
    let two = point(&[("x", "2")]);
    let half = reference.scale(&reference.i(1), 1, 2);
    let letter = |x: i64| {
        let x = reference.i(x);
        reference.sub(
            &reference.add(&ten(-20), &reference.pow(&x, &half)),
            &reference.pow(&reference.add(&x, &ten(-15)), &half),
        )
    };
    let lambda = reference.log(&reference.div(&letter(2), &letter(1)));
    let seventh = reference.scale(&reference.i(1), 1, 7);
    for second in [reference.add(&ten(250), &seventh), reference.zero()] {
        let values = vec![
            stored.round(&reference.add(&ten(250), &third)),
            stored.round(&second),
        ];
        let rows = values.iter().map(|v| vec![v.clone()]).collect::<Vec<_>>();
        let solution = flow.system().kernel()?.transport(
            &KernelRequest::new(&one, &two, Some(&sheets), &rows, &errors, 600)
                .with_complete_errors(true),
            &options(150, 10),
            &RunContext::default(),
        )?;
        assert!(
            solution.diagnostics.working_bits > 1100
                && solution.diagnostics.precision_escalations >= 1,
            "{:?}",
            solution.diagnostics
        );
        let expected = vec![
            values[0].clone(),
            reference.add(&values[1], &reference.mul(&lambda, &values[0])),
        ];
        covered(
            reference,
            "cancelling roots after an escalation",
            &solution.coefficients,
            &solution.errors,
            &expected,
        );
    }
    // (d) The exact norm of a root letter above 1023 bits: 1 - r with
    // r^2 = x from 1 - 10^-250 to 1 - 10^-251 at 200/80 with 20 arithmetic
    // guard digits needs dlog(1 - r) = dlog(1 - x) - dlog(1 + r).
    let flow = conjugate_flow("1 - r")?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let start = point(&[("x", "1 - 1/10^250")]);
    let s = Precision::decimal(300)?;
    let seed = CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(start).with_root_germ(sheets.clone())?,
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 3)?,
        coefficients: vec![vec![s.i(1)], vec![s.zero()], vec![s.zero()], vec![s.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            280,
            s.bits,
            vec![vec![s.real(0)]; 4],
            "exact normalization",
        )?,
    };
    let result = flow.transport_from(
        &seed,
        &point(&[("x", "1 - 1/10^251")]),
        Some(&sheets),
        EpsilonRange::new(0, 3)?,
        &FlowOptions {
            arithmetic_guard_digits: 20,
            series_order: 500,
            ..options(200, 80)
        },
        &RunContext::default(),
    )?;
    assert_eq!(result.diagnostics.as_ref().unwrap().working_bits, 1040);
    let value = |x: &ComplexFloat| reference.sub(&reference.i(1), &reference.pow(x, &half));
    let ratio = reference.div(
        &value(&reference.sub(&reference.i(1), &ten(-251))),
        &value(&reference.sub(&reference.i(1), &ten(-250))),
    );
    let logarithm = reference.log(&ratio);
    let mut expected = vec![reference.i(1)];
    for order in 1..4 {
        let next = reference.div(
            &reference.mul(&expected[order - 1], &logarithm),
            &reference.i(order as i64),
        );
        expected.push(next);
    }
    covered(
        reference,
        "1 - r through its exact norm at 1040 bits",
        &result.boundary.coefficients,
        result.boundary.accuracy.comparison_errors(),
        &expected,
    );
    Ok(())
}

#[test]
fn supplied_floors_and_tiny_errors_survive_binary64_underflow() -> Result<()> {
    // Finding 2: the floor 10^-verified_digits of supplied evidence was
    // computed with powi (zero from 309 digits on, and -(digits as i32)
    // overflows above i32::MAX), tiny errors were converted to binary64
    // without a lower bound, and the quotients error / weight underflowed, so
    // that the weighted bound won the minimum with an erased error.
    let reference = Precision::decimal(1000)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let stored = Precision::decimal(700)?;
    let flow = plain_flow(&["x + 10^50"], &[vec![vec!["1"]]], &[])?;
    let lambda = reference.log(&reference.add(&reference.i(1), &ten(-50)));
    let one = point(&[("x", "1")]);
    // 100 and 60 digits, each with 350 arithmetic guard digits (1571 and
    // 1438 bits).
    let wide = |digits: u32| FlowOptions {
        arithmetic_guard_digits: 350,
        ..options(digits, 10)
    };
    let run = |values: &[ComplexFloat], errors: &[Float], claim: u32, digits: u32| {
        flow.transport_from(
            &scalar_seed(&flow, values, errors, claim, stored.bits)?,
            &one,
            None,
            EpsilonRange::new(0, 1)?,
            &wide(digits),
            &RunContext::default(),
        )
    };
    // (a) A 309-digit source Y = (10^290, -10^290 lambda + 5e-70): the second
    // coefficient lies 5e-70 from the true -10^290 lambda, within its claim
    // 10^-309 10^240, and the true transported Y_1 is zero. Its floor,
    // propagated, misses 100 digits on the scale one of the destination
    // (before: an Ok with zero errors); 60 digits are met, with errors that
    // cover the 5e-70.
    let tiny = reference.mul(&reference.i(5), &ten(-70));
    let values = vec![
        stored.round(&ten(290)),
        stored.round(&reference.add(&reference.neg(&reference.mul(&ten(290), &lambda)), &tiny)),
    ];
    let zero_errors = vec![Float::with_val(stored.bits, 0); 2];
    let refused = run(&values, &zero_errors, 309, 100);
    assert!(matches!(refused, Err(Error::Accuracy(_))), "{refused:?}");
    let result = run(&values, &zero_errors, 309, 60)?;
    covered(
        reference,
        "309-digit source",
        &result.boundary.coefficients,
        result.boundary.accuracy.comparison_errors(),
        &[ten(290), reference.zero()],
    );
    // (b) A 325-digit source Y = (10^290 + 10^-35, Y_1) with the error
    // 10^-35 of its first coefficient: the true boundary may be (10^290,
    // Y_1). With Y_1 = -10^290 lambda both weights are large and the
    // weighted bound won the minimum with the erased error (before: an Ok
    // at 100 digits with zero errors, true errors 1e-35 and 1e-85); with
    // Y_1 = 0 the weights differ by 10^290 and the weighted bound overflows
    // (before: a nonfinite error account).
    let errors = vec![
        Float::with_val(stored.bits, ten(-35).re.as_raw()),
        Float::with_val(stored.bits, 0),
    ];
    let leading = stored.round(&reference.add(&ten(290), &ten(-35)));
    for (second, digits) in [
        (reference.neg(&reference.mul(&ten(290), &lambda)), 60),
        (reference.zero(), 100),
    ] {
        let values = vec![leading.clone(), stored.round(&second)];
        let result = run(&values, &errors, 325, digits)?;
        covered(
            reference,
            "325-digit source with an explicit error",
            &result.boundary.coefficients,
            result.boundary.accuracy.comparison_errors(),
            &[
                ten(290),
                reference.add(&values[1], &reference.mul(&lambda, &ten(290))),
            ],
        );
    }
    let values = vec![
        leading,
        stored.round(&reference.neg(&reference.mul(&ten(290), &lambda))),
    ];
    let refused = run(&values, &errors, 325, 100);
    assert!(matches!(refused, Err(Error::Accuracy(_))), "{refused:?}");
    // (c) A zero boundary whose first coefficient may be 10^-330 (complete
    // errors, so no floor), in double-double and multiprecision arithmetic.
    let kernel = flow.system().kernel()?;
    let source = point(&[("x", "0")]);
    let rows = vec![vec![stored.zero()], vec![stored.zero()]];
    let errors = vec![
        vec![Float::with_val(stored.bits, ten(-330).re.as_raw())],
        vec![Float::with_val(stored.bits, 0)],
    ];
    for settings in [options(16, 4), options(100, 10)] {
        let solution = kernel.transport(
            &KernelRequest::new(&source, &one, None, &rows, &errors, 320)
                .with_complete_errors(true),
            &settings,
            &RunContext::default(),
        )?;
        covered(
            reference,
            "zero boundary with an error of 10^-330",
            &solution.coefficients,
            &solution.errors,
            &[ten(-330), reference.mul(&lambda, &ten(-330))],
        );
    }
    // (d) Claimed digits beyond i32::MAX, through the kernel directly: the
    // floor is the binary64 resolution of the error accounts, not zero
    // (2^31 digits, before) and not ten (u32::MAX digits, whose negation
    // wrapped to one).
    let third = reference.scale(&reference.i(1), 1, 3);
    let values = vec![stored.round(&third), stored.zero()];
    let rows = values.iter().map(|v| vec![v.clone()]).collect::<Vec<_>>();
    let zero_rows = vec![vec![Float::with_val(stored.bits, 0)]; 2];
    let expected = shifted_logarithm(reference, &ten(50), &reference.i(1), &values);
    for digits in [309, 1 << 31, u32::MAX] {
        let solution = kernel.transport(
            &KernelRequest::new(&source, &one, None, &rows, &zero_rows, digits),
            &wide(100),
            &RunContext::default(),
        )?;
        covered(
            reference,
            &format!("{digits} claimed digits"),
            &solution.coefficients,
            &solution.errors,
            &expected,
        );
    }
    Ok(())
}

/// A boundary at `at` with one coefficient per epsilon order, zero errors
/// and `claim` digits, stored at `bits`.
fn seed_at(
    flow: &RustFlow<CanonicalAlgebraicSystem>,
    at: &BTreeMap<Symbol, Atom>,
    sheets: Option<RootGerm>,
    values: &[ComplexFloat],
    claim: u32,
    bits: u32,
) -> Result<CachedBoundary> {
    let p = Precision { bits };
    let point = CachedPoint::Exact(at.clone());
    Ok(CachedBoundary {
        identity: flow.identity().clone(),
        point: match sheets {
            Some(sheets) => point.with_root_germ(sheets)?,
            None => point,
        },
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, values.len() as i32 - 1)?,
        coefficients: values.iter().map(|value| vec![p.round(value)]).collect(),
        accuracy: BoundaryAccuracy::supplied(
            claim,
            bits,
            vec![vec![Float::with_val(bits, 0)]; values.len()],
            "supplied test boundary",
        )?,
    })
}

/// A scalar two-order transport from `from` to `to` through
/// `CanonicalKernel::transport` (complete zero errors) and through
/// `transport_from` (a claim of the requested digits plus five), each within
/// its reported errors of `expected`; the working bits and escalations of
/// both.
#[allow(clippy::too_many_arguments)]
fn covered_both_ways(
    reference: Precision,
    label: &str,
    flow: &RustFlow<CanonicalAlgebraicSystem>,
    from: &BTreeMap<Symbol, Atom>,
    to: &BTreeMap<Symbol, Atom>,
    sheets: Option<RootGerm>,
    values: &[ComplexFloat],
    expected: &[ComplexFloat],
    settings: &FlowOptions,
) -> Result<[(u32, usize); 2]> {
    let stored = Precision::decimal(700)?;
    let kernel = flow.system().kernel()?;
    let rows = values
        .iter()
        .map(|v| vec![stored.round(v)])
        .collect::<Vec<_>>();
    let errors = vec![vec![Float::with_val(stored.bits, 0)]; values.len()];
    let solution = kernel.transport(
        &KernelRequest::new(from, to, sheets.as_ref(), &rows, &errors, 600)
            .with_complete_errors(true),
        settings,
        &RunContext::default(),
    )?;
    covered(
        reference,
        &format!("{label}, kernel"),
        &solution.coefficients,
        &solution.errors,
        expected,
    );
    let result = flow.transport_from(
        &seed_at(
            flow,
            from,
            sheets.clone(),
            values,
            settings.digits + 5,
            stored.bits,
        )?,
        to,
        sheets.as_ref(),
        EpsilonRange::new(0, values.len() as i32 - 1)?,
        settings,
        &RunContext::default(),
    )?;
    covered(
        reference,
        &format!("{label}, transport_from"),
        &result.boundary.coefficients,
        result.boundary.accuracy.comparison_errors(),
        expected,
    );
    let diagnostics = result.diagnostics.as_ref().unwrap();
    Ok([
        (
            solution.diagnostics.working_bits,
            solution.diagnostics.precision_escalations,
        ),
        (diagnostics.working_bits, diagnostics.precision_escalations),
    ])
}

/// Both entry points of [`covered_both_ways`] ran in MPFR arithmetic: from
/// the start when `from_start`, after a double-double run otherwise.
fn ran_in_multiprecision(label: &str, outcome: [(u32, usize); 2], from_start: bool) {
    for (bits, escalations) in outcome {
        assert!(
            bits > 106 && (escalations == 0) == from_start,
            "{label}: {bits} bits after {escalations} escalations"
        );
    }
}

#[test]
fn constants_outside_the_double_double_range_start_in_multiprecision() -> Result<()> {
    // Verification of the fourth follow-up: double-double numbers hold a
    // constant below 2^-969 with a subnormal low part and a constant below
    // 2^-1075 as zero; the error model does not see that rounding, and the
    // differential defect, recomputed from the same rounded constants,
    // cannot see it either. With a large boundary coefficient the previous
    // head returned Ok with errors far below the true ones (first case:
    // reported 5.4e-29 against 6.9e-16, beyond the 16 requested digits;
    // then 2.8e-19 against 4.5e-19, 4.0e-24 against 7.0e-24, and 5.4e-33
    // against 6.9e-26). These kernels start in MPFR arithmetic, where every
    // case is covered.
    let reference = Precision::decimal(1400)?;
    let stored = Precision::decimal(700)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let source = point(&[("x", "0")]);
    let destination = point(&[("x", "1")]);
    for (letter, shift, constant, magnitude, digits, guard) in [
        ("x + 1/1000", (1, 1000), 324, 308, 16, 4),
        ("x + 1", (1, 1), 305, 305, 16, 4),
        ("x + 1", (1, 1), 321, 300, 20, 5),
        ("x + 1", (1, 1), 330, 305, 24, 3),
    ] {
        let label = format!("{letter}, constant 10^-{constant}, Y_0 = 10^{magnitude}");
        let flow = plain_flow(
            &[letter],
            &[vec![vec![format!("1/10^{constant}").as_str()]]],
            &[],
        )?;
        let shift = reference.scale(&reference.i(shift.0), 1, shift.1);
        let lambda = reference.log(&reference.div(&reference.add(&shift, &reference.i(1)), &shift));
        let values = [stored.round(&ten(magnitude)), stored.zero()];
        let expected = [
            values[0].clone(),
            reference.mul(&reference.mul(&ten(-constant), &lambda), &values[0]),
        ];
        for (bits, escalations) in covered_both_ways(
            reference,
            &label,
            &flow,
            &source,
            &destination,
            None,
            &values,
            &expected,
            &options(digits, guard),
        )? {
            assert!(bits > 106 && escalations == 0, "{label}: {bits} bits");
        }
    }
    // A constant beyond the binary64 range has no binary64 error account in
    // either arithmetic: refused, as before.
    let flow = plain_flow(&["x + 1"], &[vec![vec!["10^310"]]], &[])?;
    let rows = vec![vec![stored.i(1)], vec![stored.zero()]];
    let errors = vec![vec![Float::with_val(stored.bits, 0)]; 2];
    let refused = flow.system().kernel()?.transport(
        &KernelRequest::new(&source, &destination, None, &rows, &errors, 600)
            .with_complete_errors(true),
        &options(16, 4),
        &RunContext::default(),
    );
    assert!(matches!(refused, Err(Error::Numerical(_))), "{refused:?}");
    Ok(())
}

#[test]
fn double_double_runs_restart_in_multiprecision_below_its_range() -> Result<()> {
    // Audit of the fifth follow-up: every other number that double-double
    // arithmetic imports or forms where the error model relies on its
    // relative precision. Each case below returned Ok on the head before the
    // fifth follow-up with errors below the true ones (true against
    // reported): a segment of length 10^-300, whose letter restriction has
    // derivative coefficients below 2^-969 (5.7e-25 against 5.3e-30); a
    // letter x + 10^299, whose logarithmic derivative lies below 2^-969
    // (7.7e-25 against 5.3e-29); a constant of 10^-200 times the logarithmic
    // derivative 10^-100 of x + 10^100 (5.7e-17 against 5.3e-22 on a
    // coefficient of 3.3e7); and the root letter 10^290 x + r at x =
    // 10^-300, whose rounded coordinate and direction carry no relative
    // precision (5.0e-25 against 1.1e-29). Since the sixth follow-up the
    // boundary values, constant and coefficient of these cases lie outside
    // the double-double domain [2^-400, 2^400], so they run in MPFR
    // arithmetic from the start; with the boundary value 1/3 the first two
    // restart in MPFR at the first chart, where the restriction's derivative
    // coefficients and the letter value leave the domain.
    let reference = Precision::decimal(1400)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let third = |k: i64| reference.scale(&ten(k), 1, 3);
    let zero = point(&[("x", "0")]);
    let one = point(&[("x", "1")]);
    let log1p = |k: i64| reference.log(&reference.add(&reference.i(1), &ten(-k)));
    for settings in [options(16, 4), options(24, 3)] {
        for magnitude in [300, 0] {
            // A short segment.
            let flow = plain_flow(&["x + 1"], &[vec![vec!["1"]]], &[])?;
            let values = [third(magnitude), reference.zero()];
            let expected = [values[0].clone(), reference.mul(&log1p(300), &values[0])];
            let to = point(&[("x", "1/10^300")]);
            let label = format!("segment of length 10^-300, Y_0 = 10^{magnitude}/3");
            ran_in_multiprecision(
                &label,
                covered_both_ways(
                    reference, &label, &flow, &zero, &to, None, &values, &expected, &settings,
                )?,
                magnitude > 0,
            );
            // A letter with a huge constant term.
            let flow = plain_flow(&["x + 10^299"], &[vec![vec!["1"]]], &[])?;
            let expected = [values[0].clone(), reference.mul(&log1p(299), &values[0])];
            let label = format!("x + 10^299, Y_0 = 10^{magnitude}/3");
            ran_in_multiprecision(
                &label,
                covered_both_ways(
                    reference, &label, &flow, &zero, &one, None, &values, &expected, &settings,
                )?,
                magnitude > 0,
            );
        }
        // A small constant times a small logarithmic derivative.
        let flow = plain_flow(&["x + 10^100"], &[vec![vec!["1/10^200"]]], &[])?;
        let values = [third(308), reference.zero()];
        let expected = [
            values[0].clone(),
            reference.mul(&reference.mul(&ten(-200), &log1p(100)), &values[0]),
        ];
        ran_in_multiprecision(
            "10^-200 dlog(x + 10^100)",
            covered_both_ways(
                reference,
                "10^-200 dlog(x + 10^100)",
                &flow,
                &zero,
                &one,
                None,
                &values,
                &expected,
                &settings,
            )?,
            true,
        );
        // A root letter at a coordinate below the double-double range.
        let flow = root_letter_flow("10^290*x + r", "x + 1")?;
        let sheets = germ(&[("r", RootSheet::Principal)]);
        let half = reference.scale(&reference.i(1), 1, 2);
        let letter = |x: &ComplexFloat| {
            reference.add(
                &reference.mul(&ten(290), x),
                &reference.pow(&reference.add(x, &reference.i(1)), &half),
            )
        };
        let lambda = reference.log(&reference.div(
            &letter(&reference.scale(&ten(-300), 3, 1)),
            &letter(&ten(-300)),
        ));
        let values = [third(10), reference.zero()];
        let expected = [values[0].clone(), reference.mul(&lambda, &values[0])];
        ran_in_multiprecision(
            "10^290 x + r at x = 10^-300",
            covered_both_ways(
                reference,
                "10^290 x + r at x = 10^-300",
                &flow,
                &point(&[("x", "1/10^300")]),
                &point(&[("x", "3/10^300")]),
                Some(sheets),
                &values,
                &expected,
                &settings,
            )?,
            true,
        );
    }
    Ok(())
}

#[test]
fn letter_values_that_cancel_to_zero_are_resolved_with_more_precision() -> Result<()> {
    // Verification of the fourth follow-up (nit): a letter value that cancels
    // to exactly zero in the working arithmetic was refused as a chart center
    // on a singular point of a letter, although the exact segment decision
    // excludes every letter zero from the segment. It now repeats the run
    // with more precision: 1/10^200 + r - w with w^2 = x + 10^-150 in
    // double-double arithmetic, and 1/10^300 + r - w with w^2 = x + 10^-250
    // from 150 digits on.
    let reference = Precision::decimal(1400)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let half = reference.scale(&reference.i(1), 1, 2);
    for (constant, shift, settings) in [
        (200_i64, 150_i64, options(16, 4)),
        (300, 250, options(150, 10)),
    ] {
        let flow = RustFlow::new_canonical(
            CanonicalAlgebraicSystem::new(
                symbol("eps"),
                &[symbol("x")],
                &[atom(&format!("1/10^{constant} + r - w"))],
                &[vec![vec![Atom::one()]]],
                vec![
                    SquareRoot {
                        symbol: symbol("r"),
                        radicand: atom("x"),
                    },
                    SquareRoot {
                        symbol: symbol("w"),
                        radicand: atom(&format!("x + 1/10^{shift}")),
                    },
                ],
            )?,
            &[atom("U")],
            &Atom::one(),
            Prescription::PlusI0,
            "1 <= x <= 2 on the principal sheets; explicit root germ",
        )?;
        let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
        let letter = |x: i64| {
            let x = reference.i(x);
            reference.sub(
                &reference.add(&ten(-constant), &reference.pow(&x, &half)),
                &reference.pow(&reference.add(&x, &ten(-shift)), &half),
            )
        };
        let lambda = reference.log(&reference.div(&letter(2), &letter(1)));
        let values = [reference.scale(&reference.i(1), 1, 3), reference.zero()];
        let expected = [values[0].clone(), reference.mul(&lambda, &values[0])];
        let label = format!("1/10^{constant} + r - w, w^2 = x + 10^-{shift}");
        for (_, escalations) in covered_both_ways(
            reference,
            &label,
            &flow,
            &point(&[("x", "1")]),
            &point(&[("x", "2")]),
            Some(sheets),
            &values,
            &expected,
            &settings,
        )? {
            assert!(escalations >= 1, "{label}");
        }
    }
    Ok(())
}

#[test]
fn supplied_floors_beyond_307_digits_are_rounded_upward() -> Result<()> {
    // Verification of the fourth follow-up: beyond 307 digits the absolute
    // floor 10^-digits max(1, |c|) was formed by round-to-nearest decimal
    // steps, up to 6.5e-16 relative below the exact floor; where the floor
    // dominates, the reported error fell below the true one (claim 330:
    // true 3.333e-91 above the reported 3.333e-91; claim 400: true
    // 3.333e-111 above the reported value). The floor is now the exact
    // product rounded upward. x + 10^50 on [0, 1], Y = (10^290 / 3, -2/7),
    // the truth moved by the full claimed floor.
    let reference = Precision::decimal(1400)?;
    let stored = Precision::decimal(700)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let flow = plain_flow(&["x + 10^50"], &[vec![vec!["1"]]], &[])?;
    let kernel = flow.system().kernel()?;
    let source = point(&[("x", "0")]);
    let destination = point(&[("x", "1")]);
    let values = [
        stored.round(&reference.scale(&ten(290), 1, 3)),
        stored.round(&reference.scale(&reference.i(-2), 1, 7)),
    ];
    let rows = values.iter().map(|v| vec![v.clone()]).collect::<Vec<_>>();
    let zero_errors = vec![vec![Float::with_val(stored.bits, 0)]; 2];
    for claim in [330_u32, 400, 500] {
        let shift = |value: &ComplexFloat| {
            let norm = reference.norm(value);
            let scale = if norm > reference.real(1) {
                norm
            } else {
                reference.real(1)
            };
            reference.add(
                value,
                &ComplexFloat::new(scale * ten(-i64::from(claim)).re, reference.real(0)),
            )
        };
        let truth = values.iter().map(shift).collect::<Vec<_>>();
        let expected = shifted_logarithm(reference, &ten(50), &reference.i(1), &truth);
        for (digits, arithmetic) in [(100, 350), (270, 400)] {
            let settings = FlowOptions {
                arithmetic_guard_digits: arithmetic,
                series_order: 160,
                ..options(digits, 10)
            };
            let label = format!("claim {claim}, {digits}/10+{arithmetic}");
            let solution = kernel.transport(
                &KernelRequest::new(&source, &destination, None, &rows, &zero_errors, claim),
                &settings,
                &RunContext::default(),
            )?;
            covered(
                reference,
                &format!("{label}, kernel"),
                &solution.coefficients,
                &solution.errors,
                &expected,
            );
            let result = flow.transport_from(
                &scalar_seed(
                    &flow,
                    &values,
                    &[
                        Float::with_val(stored.bits, 0),
                        Float::with_val(stored.bits, 0),
                    ],
                    claim,
                    stored.bits,
                )?,
                &destination,
                None,
                EpsilonRange::new(0, 1)?,
                &settings,
                &RunContext::default(),
            )?;
            covered(
                reference,
                &format!("{label}, transport_from"),
                &result.boundary.coefficients,
                result.boundary.accuracy.comparison_errors(),
                &expected,
            );
        }
    }
    Ok(())
}

/// Cases of the precision and magnitude sweep; all of them with
/// `RUSTFLOW_PRECISION_SWEEP=full`.
fn full_sweep() -> bool {
    std::env::var("RUSTFLOW_PRECISION_SWEEP").is_ok_and(|value| value == "full")
}

/// Whether a number is zero or lies in the double-double domain
/// `[2^-400, 2^400]`, measured as the kernel measures a boundary coefficient:
/// by its larger component in binary64.
fn inside_domain(value: &ComplexFloat) -> bool {
    let size = value.re.to_f64().abs().max(value.im.to_f64().abs());
    (value.re.is_zero() && value.im.is_zero())
        || (2.0_f64.powi(-400)..=2.0_f64.powi(400)).contains(&size)
}

#[test]
fn reported_errors_cover_true_errors_across_precisions_and_magnitudes() -> Result<()> {
    // dY = eps c dlog(x + 7/3) Y from x = 0 to 1/8, four orders, from double-
    // double to 2,300 bits (digits plus guard digits up to the kernel's 280,
    // arithmetic guard digits up to 400) and coefficients from 10^-300 to
    // 10^300, with three kinds of evidence: complete errors of 10^-330
    // relative (below the binary64 range of a quotient by the weight), a
    // supplied claim of the requested digits plus five with zero errors, and
    // a supplied claim of 600 digits with zero errors (a floor below the
    // binary64 range). The constant c is one, and in the fifth follow-up also
    // 10^-330 and 10^-305 (below the double-double range: MPFR from the
    // start), 10^-150, 10^100 and 10^300 (whose higher orders mostly leave
    // the binary64 range: refused); in the sixth follow-up also 2^-395 and
    // 2^-401, just inside and just outside the double-double domain
    // [2^-400, 2^400], and coefficients of 10^-121, 10^-120, 10^120 and
    // 10^121 at its edges. The true boundary is the stored one moved by its
    // full error or floor; every completed transport must lie within its
    // reported errors of the exact transport of that boundary. A request
    // that fits double-double arithmetic runs in MPFR from the start when a
    // constant or an error lies outside the domain, or a boundary
    // coefficient that is not below the domain with an error in it, and
    // otherwise in double-double arithmetic or, after a double-double run,
    // in MPFR.
    let reference = Precision::decimal(1300)?;
    let stored = Precision::decimal(700)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let c = reference.scale(&reference.i(7), 1, 3);
    let x1 = reference.scale(&reference.i(1), 1, 8);
    let source = point(&[("x", "0")]);
    let destination = point(&[("x", "1/8")]);
    let settings: [(u32, u32, u32); 12] = [
        (16, 4, 0),
        (16, 8, 0),
        (24, 3, 0),
        (30, 10, 0),
        (60, 20, 0),
        (100, 20, 0),
        (150, 50, 0),
        (200, 80, 0),
        (200, 80, 20),
        (270, 10, 0),
        (100, 10, 350),
        (270, 10, 400),
    ];
    let magnitudes = [-300_i64, -150, -121, -120, -30, 0, 30, 120, 121, 150, 300];
    let bases = [(1, 3), (-2, 7), (5, 11), (1, 13)];
    // (constant, its value, inside the double-double domain)
    let constants: [(&str, ComplexFloat, bool); 8] = [
        ("1", reference.i(1), true),
        ("1/10^330", ten(-330), false),
        ("1/10^305", ten(-305), false),
        ("1/10^150", ten(-150), false),
        ("10^100", ten(100), true),
        ("10^300", ten(300), false),
        ("1/2^395", reference.powi(&reference.i(2), -395), true),
        ("1/2^401", reference.powi(&reference.i(2), -401), false),
    ];
    let mut summary = Vec::new();
    for (k, (constant, factor, constant_inside)) in constants.iter().enumerate() {
        let flow = plain_flow(&["x + 7/3"], &[vec![vec![*constant]]], &[])?;
        let kernel = flow.system().kernel()?;
        let (mut completed, mut refused, mut worst) = (0, Vec::new(), 0.0_f64);
        for (i, &(digits, guard, arithmetic)) in settings.iter().enumerate() {
            let options = FlowOptions {
                arithmetic_guard_digits: arithmetic,
                series_order: if digits + guard > 100 { 400 } else { 160 },
                ..options(digits, guard)
            };
            for (j, &magnitude) in magnitudes.iter().enumerate() {
                // By default one constant besides one per setting and
                // magnitude, and one shape and kind of evidence.
                if !full_sweep() && k > 0 && k != 1 + (i + 3 * j) % (constants.len() - 1) {
                    continue;
                }
                for shape in 0..3 {
                    for evidence in 0..4 {
                        if !full_sweep() && (shape != (i + j) % 3 || evidence != (i + 2 * j) % 4) {
                            continue;
                        }
                        // Shape 0 scales every order, 1 the leading order only,
                        // 2 every order but the leading one.
                        let values = bases
                            .iter()
                            .enumerate()
                            .map(|(order, &(n, d))| {
                                let base = reference.scale(&reference.i(n), 1, d);
                                let scaled = match shape {
                                    0 => true,
                                    1 => order == 0,
                                    _ => order > 0,
                                };
                                let value = if scaled {
                                    reference.mul(&base, &ten(magnitude))
                                } else {
                                    base
                                };
                                stored.round(&value)
                            })
                            .collect::<Vec<_>>();
                        let scale = |value: &ComplexFloat| {
                            let norm = reference.norm(value);
                            if norm > reference.real(1) {
                                norm
                            } else {
                                reference.real(1)
                            }
                        };
                        // Complete errors of 10^-330, claims of the request's
                        // digits plus five and of 600 digits, and complete
                        // errors of the request's digits plus five.
                        let complete = evidence == 0 || evidence == 3;
                        let (claim, relative) = match evidence {
                            0 => (330, 330),
                            1 => (digits + 5, digits + 5),
                            2 => (600, 600),
                            _ => (600, digits + 5),
                        };
                        // The full error or floor, with one sign everywhere.
                        let shifts = values
                            .iter()
                            .map(|value| scale(value) * ten(-i64::from(relative)).re)
                            .collect::<Vec<_>>();
                        let truth = values
                            .iter()
                            .zip(&shifts)
                            .map(|(value, shift)| {
                                reference.add(
                                    value,
                                    &ComplexFloat::new(shift.clone(), reference.real(0)),
                                )
                            })
                            .collect::<Vec<_>>();
                        let expected = scaled_logarithm(reference, factor, &c, &x1, &truth);
                        let label = format!(
                            "c = {constant}, {digits}/{guard}+{arithmetic}, 10^{magnitude}, shape {shape}, evidence {evidence}"
                        );
                        let outcome = if complete {
                            let rows = values.iter().map(|v| vec![v.clone()]).collect::<Vec<_>>();
                            let errors = shifts
                                .iter()
                                .map(|shift| vec![Float::with_val(stored.bits, shift.as_raw())])
                                .collect::<Vec<_>>();
                            kernel
                                .transport(
                                    &KernelRequest::new(
                                        &source,
                                        &destination,
                                        None,
                                        &rows,
                                        &errors,
                                        claim,
                                    )
                                    .with_complete_errors(true),
                                    &options,
                                    &RunContext::default(),
                                )
                                .map(|solution| {
                                    let bits = solution.diagnostics.working_bits;
                                    let escalations = solution.diagnostics.precision_escalations;
                                    (solution.coefficients, solution.errors, bits, escalations)
                                })
                        } else {
                            let zero_errors = vec![Float::with_val(stored.bits, 0); 4];
                            flow.transport_from(
                                &scalar_seed(&flow, &values, &zero_errors, claim, stored.bits)?,
                                &destination,
                                None,
                                EpsilonRange::new(0, 3)?,
                                &options,
                                &RunContext::default(),
                            )
                            .map(|result| {
                                let errors = result.boundary.accuracy.comparison_errors().to_vec();
                                let diagnostics = result.diagnostics.unwrap();
                                (
                                    result.boundary.coefficients,
                                    errors,
                                    diagnostics.working_bits,
                                    diagnostics.precision_escalations,
                                )
                            })
                        };
                        match outcome {
                            Ok((coefficients, errors, bits, escalations)) => {
                                completed += 1;
                                worst = worst.max(covered(
                                    reference,
                                    &label,
                                    &coefficients,
                                    &errors,
                                    &expected,
                                ));
                                // The arithmetic of a request that fits
                                // double-double arithmetic: a coefficient
                                // below the domain is admitted when its own
                                // error, or the floor of its claim, lies in
                                // the domain.
                                let in_domain = |size: f64| {
                                    (2.0_f64.powi(-400)..=2.0_f64.powi(400)).contains(&size)
                                };
                                let inside = *constant_inside
                                    && values.iter().zip(&shifts).all(|(value, shift)| {
                                        inside_domain(value)
                                            || reference.norm(value).to_f64() < 1.0
                                                && in_domain(shift.to_f64())
                                    })
                                    && (!complete
                                        || shifts.iter().all(|shift| in_domain(shift.to_f64())));
                                if digits + guard + arithmetic <= 27 {
                                    assert!(
                                        if inside {
                                            bits == 106 || escalations > 0
                                        } else {
                                            bits > 106 && escalations == 0
                                        },
                                        "{label}: {bits} bits after {escalations} escalations"
                                    );
                                }
                            }
                            Err(
                                error @ (Error::Accuracy(_)
                                | Error::Numerical(_)
                                | Error::InsufficientPrecision { .. }),
                            ) => refused.push(format!("{label}: {error}")),
                            Err(error) => panic!("{label}: {error:?}"),
                        }
                    }
                }
            }
        }
        eprintln!(
            "c = {constant}: {completed} completed, {} refused, largest true/reported error {worst:.3e}",
            refused.len()
        );
        for line in &refused {
            eprintln!("  refused: {line}");
        }
        summary.push((constant, completed, refused.len()));
    }
    // With c = 1 as before, and with the small constants, at least eight
    // completions per refusal.
    for &(constant, completed, refused) in summary[..4].iter().chain(&summary[6..]) {
        assert!(
            completed >= 8 * refused,
            "c = {constant}: {completed} {refused}"
        );
    }
    Ok(())
}

/// `Y(x1)` of `dY = eps factor dlog(x + c) Y` from `Y(0)`: with
/// `lambda = factor log((x1 + c) / c)`,
/// `Y_k(x1) = sum_j lambda^j / j! Y_{k-j}(0)`.
fn scaled_logarithm(
    p: Precision,
    factor: &ComplexFloat,
    c: &ComplexFloat,
    x1: &ComplexFloat,
    start: &[ComplexFloat],
) -> Vec<ComplexFloat> {
    let lambda = p.mul(factor, &p.log(&p.div(&p.add(x1, c), c)));
    (0..start.len())
        .map(|k| {
            let mut term = p.i(1);
            let mut sum = p.zero();
            for j in 0..=k {
                if j > 0 {
                    term = p.div(&p.mul(&term, &lambda), &p.i(j as i64));
                }
                sum = p.add(&sum, &p.mul(&term, &start[k - j]));
            }
            sum
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Sixth review follow-up (PR #34): one double-double domain
// ---------------------------------------------------------------------------

/// `Y(x1)` of `dY = eps M dlog(L) Y` for a constant matrix `M` from `Y(x0)`:
/// with `lambda = log(L(x1) / L(x0))`,
/// `Y_k(x1) = sum_j lambda^j / j! M^j Y_{k-j}(x0)`.
fn matrix_logarithm(
    p: Precision,
    m: &[Vec<ComplexFloat>],
    lambda: &ComplexFloat,
    start: &[Vec<ComplexFloat>],
) -> Vec<Vec<ComplexFloat>> {
    let n = m.len();
    let apply = |v: &[ComplexFloat]| -> Vec<ComplexFloat> {
        (0..n)
            .map(|i| (0..n).fold(p.zero(), |sum, j| p.add(&sum, &p.mul(&m[i][j], &v[j]))))
            .collect()
    };
    (0..start.len())
        .map(|k| {
            let mut total = vec![p.zero(); n];
            for j in 0..=k {
                let mut v = start[k - j].clone();
                let mut factor = p.i(1);
                for t in 0..j {
                    v = apply(&v);
                    factor = p.div(&p.mul(&factor, lambda), &p.i(t as i64 + 1));
                }
                for (total, v) in total.iter_mut().zip(&v) {
                    *total = p.add(total, &p.mul(&factor, v));
                }
            }
            total
        })
        .collect()
}

/// Every coefficient of a result lies within its reported error of
/// `expected`.
fn covered_matrix(
    p: Precision,
    label: &str,
    values: &[Vec<ComplexFloat>],
    errors: &[Vec<Float>],
    expected: &[Vec<ComplexFloat>],
) {
    for (order, ((row, error_row), expected_row)) in
        values.iter().zip(errors).zip(expected).enumerate()
    {
        for (i, ((value, error), expected)) in
            row.iter().zip(error_row).zip(expected_row).enumerate()
        {
            let difference = p.norm(&p.sub(value, expected));
            assert!(
                difference <= *error,
                "{label}, order {order}, component {i}: true error {:.4e} exceeds the reported {:.4e}",
                difference.as_raw(),
                error.as_raw()
            );
        }
    }
}

#[test]
fn powers_lifted_by_large_letter_coefficients_run_in_multiprecision() -> Result<()> {
    // Verification of the fifth follow-up, first blocker: in double-double
    // arithmetic the powers of an accurate coordinate were formed below
    // 2^-969 (subnormal low part) or 2^-1075 (zero) and then multiplied by a
    // large letter coefficient, so that a term which had lost its precision,
    // or vanished, entered the letter value. L = 10^290 x^2 + r with r^2 = x
    // on [1, 2] 10^-190 returned Ok with a reported error of 1.4e-24 against
    // a true one of 0.347; on [1, 2] 10^-195 and 10^-200, and 10^300 x^3 + r
    // on [1, 2] 10^-125, the true errors were 1.9e-3, 6.1e-11 and 4.9e-13
    // against 1.3e-24. These letter coefficients lie outside the double-
    // double domain, so the kernels run in MPFR arithmetic from the start.
    let reference = Precision::decimal(1400)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let half = reference.scale(&reference.i(1), 1, 2);
    let sheets = germ(&[("r", RootSheet::Principal)]);
    for (coefficient, power, start, magnitude) in [
        (290_i64, 2_i64, 190_i64, 0_i64),
        (290, 2, 195, 0),
        (290, 2, 200, 0),
        (300, 3, 125, 0),
        (300, 3, 125, 200),
    ] {
        let flow = root_letter_flow(&format!("10^{coefficient}*x^{power} + r"), "x")?;
        let letter = |x: &ComplexFloat| {
            reference.add(
                &reference.mul(&ten(coefficient), &reference.powi(x, power)),
                &reference.pow(x, &half),
            )
        };
        let (a, b) = (ten(-start), reference.mul(&reference.i(2), &ten(-start)));
        let lambda = reference.log(&reference.div(&letter(&b), &letter(&a)));
        let values = [reference.scale(&ten(magnitude), 1, 3), reference.zero()];
        let expected = [values[0].clone(), reference.mul(&lambda, &values[0])];
        for settings in [options(16, 4), options(24, 3)] {
            let label = format!(
                "10^{coefficient} x^{power} + r on [1, 2] 10^-{start}, Y_0 = 10^{magnitude}/3, {}/{}",
                settings.digits, settings.guard_digits
            );
            let outcome = covered_both_ways(
                reference,
                &label,
                &flow,
                &point(&[("x", &format!("1/10^{start}"))]),
                &point(&[("x", &format!("2/10^{start}"))]),
                Some(sheets.clone()),
                &values,
                &expected,
                &settings,
            )?;
            ran_in_multiprecision(&label, outcome, true);
        }
    }
    Ok(())
}

#[test]
fn divisions_by_letter_values_beyond_the_domain_run_in_multiprecision() -> Result<()> {
    // Verification of the fifth follow-up, second blocker: double-double
    // division multiplies the dividend by the reciprocal of the divisor, and
    // for a letter value above 2^969 that reciprocal has a subnormal low
    // part. L = 10^300 x + r with r^2 = x on [1, 1 + 10^-280] at 24 + 3
    // digits, Y = (10^300 / 3, 0), returned Ok with a reported error of
    // 5.3e-10 against a true one of 5.7e-5, beyond the requested digits; the
    // root-free 10^300 x + 1 on [1, 1 + 10^-291] at 16 + 4 digits gave
    // 5.7e-16 against 5.3e-21, and likewise on [1, 1 + 10^-285] and
    // [1, 1 + 10^-290]. Such letter values, and the root letter's
    // coefficient and the boundary value 10^300 / 3, lie outside the
    // double-double domain: MPFR arithmetic from the start, or after the
    // first chart for the root-free letter with the boundary value 1/3.
    let reference = Precision::decimal(1400)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let half = reference.scale(&reference.i(1), 1, 2);
    let sheets = germ(&[("r", RootSheet::Principal)]);
    for (root, gap, magnitude, digits, guard) in [
        (true, 280_i64, 300_i64, 24, 3),
        (true, 280, 300, 16, 4),
        (false, 291, 300, 16, 4),
        (false, 285, 300, 16, 4),
        (false, 290, 300, 16, 4),
        (false, 291, 300, 24, 3),
        (false, 291, 0, 16, 4),
        (false, 285, 0, 24, 3),
    ] {
        let (flow, sheets) = if root {
            (root_letter_flow("10^300*x + r", "x")?, Some(sheets.clone()))
        } else {
            (
                plain_flow(&["10^300*x + 1"], &[vec![vec!["1"]]], &[])?,
                None,
            )
        };
        let letter = |x: &ComplexFloat| {
            let tail = if root {
                reference.pow(x, &half)
            } else {
                reference.i(1)
            };
            reference.add(&reference.mul(&ten(300), x), &tail)
        };
        let b = reference.add(&reference.i(1), &ten(-gap));
        let lambda = reference.log(&reference.div(&letter(&b), &letter(&reference.i(1))));
        let values = [reference.scale(&ten(magnitude), 1, 3), reference.zero()];
        let expected = [values[0].clone(), reference.mul(&lambda, &values[0])];
        let label = format!(
            "10^300 x + {} on [1, 1 + 10^-{gap}], Y_0 = 10^{magnitude}/3, {digits}/{guard}",
            if root { "r" } else { "1" }
        );
        let outcome = covered_both_ways(
            reference,
            &label,
            &flow,
            &point(&[("x", "1")]),
            &point(&[("x", &format!("1 + 1/10^{gap}"))]),
            sheets,
            &values,
            &expected,
            &options(digits, guard),
        )?;
        ran_in_multiprecision(&label, outcome, root || magnitude > 0);
    }
    Ok(())
}

#[test]
fn boundary_coefficients_beyond_the_domain_run_in_multiprecision() -> Result<()> {
    // Verification of the fifth follow-up, third blocker: a boundary
    // coefficient below 2^-1075 was imported into double-double arithmetic
    // as zero, its series and local estimate were zero, and with complete
    // zero errors nothing carried the lost value. dY = eps 10^300 dlog(x +
    // 1/1000) Y with Y = (10^-330, 0, 0) from 0 to 1 at 16 + 4 digits
    // returned Y(1) = 0 with errors 0 (true values 1e-330, 6.9e-30 and
    // 2.4e271); the 2-D M = [[1, 10^305], [0, 1]] with Y = ((1/3, 10^-325),
    // (0, 0)) reported 2.7e-23 against a true error of 6.9e-20. Boundary
    // values outside the double-double domain select MPFR arithmetic from
    // the start. There, the coefficient of 10^-330 carries the binary64 floor
    // of the error accounts, 2.2e-308, which the constant 10^300 (or 10^305)
    // amplifies beyond the requested digits: both reproducers are refused
    // with Error::Accuracy instead of the wrong Ok. With the constant 10^100
    // the same boundary value is transported in MPFR and covered, and a
    // value just inside the domain stays in double-double arithmetic.
    let reference = Precision::decimal(1400)?;
    let stored = Precision::decimal(700)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let source = point(&[("x", "0")]);
    let destination = point(&[("x", "1")]);
    let lambda = reference.log(&reference.i(1001));
    let run = |flow: &RustFlow<CanonicalAlgebraicSystem>, values: &[Vec<ComplexFloat>]| {
        let rows = values
            .iter()
            .map(|row| row.iter().map(|v| stored.round(v)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let errors = vec![vec![Float::with_val(stored.bits, 0); rows[0].len()]; rows.len()];
        flow.system().kernel()?.transport(
            &KernelRequest::new(&source, &destination, None, &rows, &errors, 600)
                .with_complete_errors(true),
            &options(16, 4),
            &RunContext::default(),
        )
    };
    // (constant, its exponent, Y_0 exponent, the expected arithmetic, or
    // None for a refusal)
    for (constant, exponent, value, double_double) in [
        ("10^300", 300_i64, -330_i64, None),
        ("10^100", 100, -330, Some(false)),
        ("10^100", 100, -121, Some(false)),
        ("10^100", 100, -120, Some(true)),
    ] {
        let flow = plain_flow(&["x + 1/1000"], &[vec![vec![constant]]], &[])?;
        let values = vec![
            vec![ten(value)],
            vec![reference.zero()],
            vec![reference.zero()],
        ];
        let expected = matrix_logarithm(reference, &[vec![ten(exponent)]], &lambda, &values);
        let label = format!("{constant} dlog(x + 1/1000), Y_0 = 10^{value}");
        match (run(&flow, &values), double_double) {
            (Ok(solution), Some(double_double)) => {
                covered_matrix(
                    reference,
                    &label,
                    &solution.coefficients,
                    &solution.errors,
                    &expected,
                );
                let diagnostics = &solution.diagnostics;
                assert!(
                    (diagnostics.working_bits == 106) == double_double
                        && diagnostics.precision_escalations == 0,
                    "{label}: {diagnostics:?}"
                );
            }
            (Err(Error::Accuracy(_)), None) => {}
            (outcome, _) => panic!("{label}: {outcome:?}"),
        }
    }
    let flow = plain_flow(
        &["x + 1/1000"],
        &[vec![vec!["1", "10^305"], vec!["0", "1"]]],
        &[],
    )?;
    let values = vec![
        vec![reference.scale(&reference.i(1), 1, 3), ten(-325)],
        vec![reference.zero(), reference.zero()],
    ];
    let outcome = run(&flow, &values);
    assert!(matches!(outcome, Err(Error::Accuracy(_))), "{outcome:?}");
    Ok(())
}

/// `sum_j lambda^j / j! start_{k-j}` for every epsilon order `k`: the transport
/// of a scalar `dY = eps c dlog(L) Y` with `lambda = c log(L(x1) / L(x0))`.
fn scalar_logarithm(
    p: Precision,
    lambda: &ComplexFloat,
    start: &[ComplexFloat],
) -> Vec<ComplexFloat> {
    matrix_logarithm(
        p,
        &[vec![p.i(1)]],
        lambda,
        &start.iter().map(|v| vec![v.clone()]).collect::<Vec<_>>(),
    )
    .into_iter()
    .map(|mut row| row.remove(0))
    .collect()
}

/// Where a transport of the domain test runs.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Run {
    /// In double-double arithmetic throughout.
    DoubleDouble,
    /// In MPFR arithmetic, chosen before any double-double run.
    FromTheStart,
    /// In MPFR arithmetic after a double-double run met a number outside the
    /// domain at a chart.
    Restarted,
}

#[test]
fn double_double_domain_edges_choose_the_arithmetic_within_reported_errors() -> Result<()> {
    // Sixth follow-up: double-double arithmetic keeps every number it
    // imports or forms in the domain [2^-400, 2^400] (or exactly zero). For
    // every kind of number, a case just inside the domain, which runs in
    // double-double arithmetic, and cases just outside, which run in MPFR
    // arithmetic from the start (numbers of the system and of the request)
    // or after the first chart that forms them; at 16 + 4 and 24 + 3 digits,
    // through `CanonicalKernel::transport` with complete zero errors and
    // through `transport_from` with a claim of the requested digits plus
    // five. A coefficient of the solution below the domain selects MPFR
    // arithmetic with zero errors, while the claim's floor, which lies in
    // the domain and above it, keeps it in double-double arithmetic. Every
    // result lies within its reported errors of the exact transport.
    let reference = Precision::decimal(1400)?;
    let stored = Precision::decimal(700)?;
    let two = |k: i64| reference.powi(&reference.i(2), k);
    let half = reference.scale(&reference.i(1), 1, 2);
    let sqrt = |x: &ComplexFloat| reference.pow(x, &half);
    let rational = |n: i64, d: i64| reference.scale(&reference.i(1), n, d);
    let log_ratio = |a: &ComplexFloat, b: &ComplexFloat| reference.log(&reference.div(b, a));
    let third = rational(1, 3);
    let minus_two_sevenths = rational(-2, 7);
    // log((1/8 + 7/3) / (7/3)) of the letter x + 7/3 from 0 to 1/8.
    let shifted = reference.log(&rational(59, 56));
    let sheets = germ(&[("r", RootSheet::Principal)]);
    // Every case with the arithmetic of both entry points.
    let mut cases = Vec::new();
    let both = |run: Run| [run, run];
    let plain = |letter: &str, constant: &str| plain_flow(&[letter], &[vec![vec![constant]]], &[]);
    // Constants: c dlog(x + 7/3) on [0, 1/8], whose logarithmic derivative
    // has size 3/56 (2^-4.2); 2^-400 is inside, but its product with that
    // size is not.
    for (constant, value, run) in [
        ("1/2^395", two(-395), Run::DoubleDouble),
        ("1/2^400", two(-400), Run::Restarted),
        ("1/2^401", two(-401), Run::FromTheStart),
        ("2^398", two(398), Run::DoubleDouble),
        ("2^401", two(401), Run::FromTheStart),
    ] {
        cases.push((
            format!("constant {constant}"),
            plain("x + 7/3", constant)?,
            ("0".to_string(), "1/8".to_string()),
            None,
            vec![third.clone(), minus_two_sevenths.clone()],
            reference.mul(&value, &shifted),
            both(run),
        ));
    }
    // Boundary values.
    for (label, values, run) in [
        (
            "2^-400",
            vec![two(-400), minus_two_sevenths.clone()],
            both(Run::DoubleDouble),
        ),
        (
            "2^-401",
            vec![two(-401), minus_two_sevenths.clone()],
            [Run::FromTheStart, Run::DoubleDouble],
        ),
        (
            "2^400",
            vec![two(400), minus_two_sevenths.clone()],
            both(Run::DoubleDouble),
        ),
        (
            "2^401",
            vec![two(401), minus_two_sevenths.clone()],
            both(Run::FromTheStart),
        ),
        (
            "0",
            vec![reference.zero(), minus_two_sevenths.clone()],
            both(Run::DoubleDouble),
        ),
        (
            "second order 2^-401",
            vec![third.clone(), two(-401)],
            [Run::FromTheStart, Run::DoubleDouble],
        ),
        (
            "second order 2^-1080",
            vec![third.clone(), two(-1080)],
            [Run::FromTheStart, Run::DoubleDouble],
        ),
        (
            "second order -2^401",
            vec![third.clone(), reference.neg(&two(401))],
            both(Run::FromTheStart),
        ),
    ] {
        cases.push((
            format!("boundary value {label}"),
            plain("x + 7/3", "1")?,
            ("0".to_string(), "1/8".to_string()),
            None,
            values,
            shifted.clone(),
            run,
        ));
    }
    // Coefficients at the end of a chart: 2^-390 and 2^399 dlog-transported
    // stay inside, 2^-399 times the chart's 0.052 falls below the domain and
    // 2^399 times 64 times it rises above.
    for (constant, factor, magnitude, run) in [
        ("1", 1, -390, both(Run::DoubleDouble)),
        ("1", 1, -399, [Run::Restarted, Run::DoubleDouble]),
        ("8", 8, 399, both(Run::DoubleDouble)),
        ("64", 64, 399, both(Run::Restarted)),
    ] {
        cases.push((
            format!("chart end, constant {constant}, Y_0 = 2^{magnitude}"),
            plain("x + 7/3", constant)?,
            ("0".to_string(), "1/8".to_string()),
            None,
            vec![two(magnitude), reference.zero()],
            reference.mul(&reference.i(factor), &shifted),
            run,
        ));
    }
    // Coordinates of a letter with a root: x + r with r^2 = x on
    // [1, 2] 2^-k, whose chart direction is a quarter of the segment's
    // (the branch point at zero limits the step).
    for (k, run) in [
        (390, Run::DoubleDouble),
        (399, Run::Restarted),
        (401, Run::FromTheStart),
    ] {
        let (a, b) = (two(-k), reference.mul(&reference.i(2), &two(-k)));
        let letter = |x: &ComplexFloat| reference.add(x, &sqrt(x));
        cases.push((
            format!("coordinates of x + r, r^2 = x, on [1, 2] 2^-{k}"),
            root_letter_flow("x + r", "x")?,
            (format!("1/2^{k}"), format!("2/2^{k}")),
            Some(sheets.clone()),
            vec![third.clone(), minus_two_sevenths.clone()],
            log_ratio(&letter(&a), &letter(&b)),
            both(run),
        ));
    }
    // Powers of a coordinate: x^2 + r with r^2 = x + 1 on [1, 2] 2^-k.
    for (k, run) in [(199, Run::DoubleDouble), (201, Run::Restarted)] {
        let (a, b) = (two(-k), reference.mul(&reference.i(2), &two(-k)));
        let letter = |x: &ComplexFloat| {
            reference.add(
                &reference.mul(x, x),
                &sqrt(&reference.add(x, &reference.i(1))),
            )
        };
        cases.push((
            format!("powers in x^2 + r, r^2 = x + 1, on [1, 2] 2^-{k}"),
            root_letter_flow("x^2 + r", "x + 1")?,
            (format!("1/2^{k}"), format!("2/2^{k}")),
            Some(sheets.clone()),
            vec![third.clone(), minus_two_sevenths.clone()],
            log_ratio(&letter(&a), &letter(&b)),
            both(run),
        ));
    }
    // Letter coefficients: a x + r with r^2 = x + 1 on [1, 2]; with
    // a = 2^400 the letter value leaves the domain after the first chart.
    for (k, run) in [
        (398, Run::DoubleDouble),
        (400, Run::Restarted),
        (401, Run::FromTheStart),
    ] {
        let letter = |x: &ComplexFloat| {
            reference.add(
                &reference.mul(&two(k), x),
                &sqrt(&reference.add(x, &reference.i(1))),
            )
        };
        cases.push((
            format!("coefficient 2^{k} in 2^{k} x + r, r^2 = x + 1"),
            root_letter_flow(&format!("2^{k}*x + r"), "x + 1")?,
            ("1".to_string(), "2".to_string()),
            Some(sheets.clone()),
            vec![third.clone(), minus_two_sevenths.clone()],
            log_ratio(&letter(&reference.i(1)), &letter(&reference.i(2))),
            both(run),
        ));
    }
    // Letter values and their reciprocals: x + K on [1, 2], and x on
    // [1, 2] 2^-k.
    for (k, run) in [(398, Run::DoubleDouble), (401, Run::Restarted)] {
        let letter = |x: &ComplexFloat| reference.add(x, &two(k));
        cases.push((
            format!("letter value x + 2^{k}"),
            plain(&format!("x + 2^{k}"), "1")?,
            ("1".to_string(), "2".to_string()),
            None,
            vec![third.clone(), minus_two_sevenths.clone()],
            log_ratio(&letter(&reference.i(1)), &letter(&reference.i(2))),
            both(run),
        ));
    }
    for (k, run) in [(390, Run::DoubleDouble), (401, Run::Restarted)] {
        cases.push((
            format!("letter value x on [1, 2] 2^-{k}"),
            plain("x", "1")?,
            (format!("1/2^{k}"), format!("2/2^{k}")),
            None,
            vec![third.clone(), minus_two_sevenths.clone()],
            reference.log(&reference.i(2)),
            both(run),
        ));
    }
    // Radicands: the letter r with r^2 = x + K on [1, 2].
    for (k, run) in [(398, Run::DoubleDouble), (401, Run::Restarted)] {
        let letter = |x: &ComplexFloat| sqrt(&reference.add(x, &two(k)));
        cases.push((
            format!("radicand x + 2^{k} of the letter r"),
            root_letter_flow("r", &format!("x + 2^{k}"))?,
            ("1".to_string(), "2".to_string()),
            Some(sheets.clone()),
            vec![third.clone(), minus_two_sevenths.clone()],
            log_ratio(&letter(&reference.i(1)), &letter(&reference.i(2))),
            both(run),
        ));
    }
    let mut counts = BTreeMap::new();
    for (label, flow, (from, to), sheets, values, lambda, runs) in &cases {
        let expected = scalar_logarithm(reference, lambda, values);
        for settings in [options(16, 4), options(24, 3)] {
            let label = format!("{label}, {}/{}", settings.digits, settings.guard_digits);
            let outcomes = covered_both_ways(
                reference,
                &label,
                flow,
                &point(&[("x", from.as_str())]),
                &point(&[("x", to.as_str())]),
                sheets.clone(),
                values,
                &expected,
                &settings,
            )?;
            for ((bits, escalations), run) in outcomes.into_iter().zip(runs) {
                let observed = match (bits, escalations) {
                    (106, 0) => Run::DoubleDouble,
                    (_, 0) => Run::FromTheStart,
                    _ => Run::Restarted,
                };
                assert!(
                    observed == *run && (bits > 106) == (*run != Run::DoubleDouble),
                    "{label}: {bits} bits after {escalations} escalations, expected {run:?}"
                );
                *counts.entry(format!("{run:?}")).or_insert(0) += 1;
            }
        }
    }
    // Errors of the boundary coefficients, through the kernel with complete
    // errors: the true boundary is moved by the full error.
    let flow = plain("x + 7/3", "1")?;
    let kernel = flow.system().kernel()?;
    for (value, error, run) in [
        (third.clone(), two(-400), Run::DoubleDouble),
        (third.clone(), two(-401), Run::FromTheStart),
        (third.clone(), reference.zero(), Run::DoubleDouble),
        (two(-401), two(-400), Run::DoubleDouble),
        (two(-401), two(-401), Run::FromTheStart),
        (two(-700), two(-100), Run::DoubleDouble),
        (two(-1080), two(-400), Run::DoubleDouble),
        (two(-1080), two(-401), Run::FromTheStart),
        (two(401), two(300), Run::FromTheStart),
    ] {
        let rows = vec![
            vec![stored.round(&value)],
            vec![stored.round(&minus_two_sevenths)],
        ];
        let errors = vec![
            vec![Float::with_val(stored.bits, error.re.as_raw())],
            vec![Float::with_val(stored.bits, 0)],
        ];
        let truth = [reference.add(&value, &error), minus_two_sevenths.clone()];
        let expected = scalar_logarithm(reference, &shifted, &truth);
        for settings in [options(16, 4), options(24, 3)] {
            let label = format!(
                "value {:e}, error {:e}, {}/{}",
                value.re.to_f64(),
                error.re.to_f64(),
                settings.digits,
                settings.guard_digits
            );
            let solution = kernel.transport(
                &KernelRequest::new(
                    &point(&[("x", "0")]),
                    &point(&[("x", "1/8")]),
                    None,
                    &rows,
                    &errors,
                    600,
                )
                .with_complete_errors(true),
                &settings,
                &RunContext::default(),
            )?;
            covered(
                reference,
                &label,
                &solution.coefficients,
                &solution.errors,
                &expected,
            );
            let diagnostics = &solution.diagnostics;
            assert!(
                (diagnostics.working_bits == 106) == (run == Run::DoubleDouble)
                    && diagnostics.precision_escalations == 0,
                "{label}: {diagnostics:?}"
            );
            *counts.entry(format!("{run:?}")).or_insert(0) += 1;
        }
    }
    eprintln!("double-double domain edges: {counts:?}");
    Ok(())
}

#[test]
fn solution_coefficients_below_their_errors_stay_in_double_double() -> Result<()> {
    // Sixth follow-up: stored boundaries hold numerical zeros (those of the
    // Higgs+jet grids are about 10^-200, known to 10^-26), and numbers of
    // true value zero are formed from them. A coefficient of the solution
    // below the double-double domain keeps the run in double-double
    // arithmetic when its own error bound lies in the domain, where it
    // dwarfs the absolute losses of such numbers; the true boundary is the
    // stored one moved by the full error. dY = eps c dlog(x + 7/3) Y on
    // [0, 1/8] with Y = (10^-k, 0, 0), known to 10^-26: for c = 10^-60 every
    // order is below the domain, but the error bound of the second order
    // (10^-86) is in it and that of the third (10^-146) is not.
    let reference = Precision::decimal(1400)?;
    let stored = Precision::decimal(700)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let shifted = reference.log(&reference.scale(&reference.i(1), 59, 56));
    for (constant, exponent, value, orders, double_double) in [
        ("1", 0_i64, 200_i64, 3_usize, true),
        ("1", 0, 330, 3, true),
        ("1/10^60", -60, 200, 2, true),
        ("1/10^60", -60, 200, 3, false),
        ("10^60", 60, 200, 2, true),
        ("1/10^110", -110, 200, 2, false),
    ] {
        let flow = plain_flow(&["x + 7/3"], &[vec![vec![constant]]], &[])?;
        let mut truth = vec![reference.zero(); orders];
        truth[0] = reference.add(&ten(-value), &ten(-26));
        let rows = (0..orders)
            .map(|k| {
                vec![if k == 0 {
                    stored.round(&ten(-value))
                } else {
                    stored.zero()
                }]
            })
            .collect::<Vec<_>>();
        let errors = (0..orders)
            .map(|k| {
                vec![if k == 0 {
                    Float::with_val(stored.bits, ten(-26).re.as_raw())
                } else {
                    Float::with_val(stored.bits, 0)
                }]
            })
            .collect::<Vec<_>>();
        let lambda = reference.mul(&ten(exponent), &shifted);
        let expected = scalar_logarithm(reference, &lambda, &truth);
        // The error of the constant 10^60 misses any digits of the request.
        for settings in [options(16, 4), options(24, 1)] {
            let outcome = flow.system().kernel()?.transport(
                &KernelRequest::new(
                    &point(&[("x", "0")]),
                    &point(&[("x", "1/8")]),
                    None,
                    &rows,
                    &errors,
                    600,
                )
                .with_complete_errors(true),
                &settings,
                &RunContext::default(),
            );
            let label = format!(
                "c = {constant}, Y_0 = 10^-{value}, {orders} orders, {}/{}",
                settings.digits, settings.guard_digits
            );
            match outcome {
                Ok(solution) => {
                    covered(
                        reference,
                        &label,
                        &solution.coefficients,
                        &solution.errors,
                        &expected,
                    );
                    let diagnostics = &solution.diagnostics;
                    assert!(
                        (diagnostics.working_bits == 106) == double_double
                            && (diagnostics.precision_escalations == 0) == double_double,
                        "{label}: {diagnostics:?}"
                    );
                }
                Err(Error::Accuracy(_)) if constant == "10^60" => {}
                Err(error) => panic!("{label}: {error:?}"),
            }
        }
    }
    Ok(())
}

/// A scalar `dY = eps sum_a c_a dlog(L_a) Y` on several variables with
/// registered roots.
fn scalar_flow(
    variables: &[&str],
    letters: &[(&str, &str)],
    roots: &[(&str, &str)],
) -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &variables.iter().map(|v| symbol(v)).collect::<Vec<_>>(),
            &letters.iter().map(|(l, _)| atom(l)).collect::<Vec<_>>(),
            &letters
                .iter()
                .map(|(_, c)| vec![vec![atom(c)]])
                .collect::<Vec<_>>(),
            roots
                .iter()
                .map(|(root, radicand)| SquareRoot {
                    symbol: symbol(root),
                    radicand: atom(radicand),
                })
                .collect(),
        )?,
        &[atom("Z")],
        &Atom::one(),
        Prescription::PlusI0,
        "real segment; explicit root germ",
    )
}

#[test]
fn products_that_vanish_by_truncation_stay_in_double_double() -> Result<()> {
    // Sixth follow-up: the connection is recomputed at the ends and middles
    // of the steps to first order only, where a product x y at x = y = 0 is
    // exactly zero by truncation. Such a product is no number outside the
    // domain: the transport of x y - x^2 + r + s (r^2 = x + 5, s^2 = y + 7;
    // two roots, so evaluated numerically) to the origin, along which the
    // letter is r + s, stays in double-double arithmetic.
    let reference = Precision::decimal(1400)?;
    let half = reference.scale(&reference.i(1), 1, 2);
    let sqrt = |n: i64| reference.pow(&reference.i(n), &half);
    let sheets = germ(&[("r", RootSheet::Principal), ("s", RootSheet::Principal)]);
    let flow = scalar_flow(
        &["x", "y"],
        &[("x*y - x^2 + r + s", "1")],
        &[("r", "x + 5"), ("s", "y + 7")],
    )?;
    let lambda = reference.log(&reference.div(
        &reference.add(&sqrt(5), &sqrt(7)),
        &reference.add(&sqrt(6), &sqrt(8)),
    ));
    let values = [
        reference.scale(&reference.i(1), 1, 3),
        reference.scale(&reference.i(1), -2, 7),
    ];
    let expected = scalar_logarithm(reference, &lambda, &values);
    for settings in [options(16, 4), options(24, 3)] {
        for (bits, escalations) in covered_both_ways(
            reference,
            "x y - x^2 + r + s to the origin",
            &flow,
            &point(&[("x", "1"), ("y", "1")]),
            &point(&[("x", "0"), ("y", "0")]),
            Some(sheets.clone()),
            &values,
            &expected,
            &settings,
        )? {
            assert!(bits == 106 && escalations == 0, "{bits} {escalations}");
        }
    }
    Ok(())
}

#[test]
fn derivative_terms_that_cancel_enter_the_letter_rounding() -> Result<()> {
    // Sixth follow-up: the rounding estimate of a letter part with roots was
    // the cancellation of the terms of its value times the size of its
    // computed derivative. Where the terms of the derivative cancel and
    // those of the value do not, the computed derivative is noise, or zero
    // although the exact one is not, and the estimate followed it. Letters
    // K + roots + 10^b x - 10^b y along x = l / 3, y = l / 3 (1 + 10^-b),
    // whose exact derivative is -1/3, returned Ok at 16 + 4 digits with true
    // errors of 4.3e-7 (b = 30) and, the connection being zero to all digits,
    // 1.4e-2 (b = 40) against reported 9.0e-31, and at 40 + 10 digits in MPFR
    // arithmetic of 1.4e-2 (b = 70) against 5.6e-63. So did a root whose
    // radicand is the quotient of two nearly equal polynomials. The estimate
    // now includes the rounding of every term of the derivative
    // coefficients.
    let reference = Precision::decimal(1400)?;
    let half = reference.scale(&reference.i(1), 1, 2);
    let sqrt = |x: &ComplexFloat| reference.pow(x, &half);
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let rational = |n: i64, d: i64| reference.scale(&reference.i(1), n, d);
    let log_ratio = |a: &ComplexFloat, b: &ComplexFloat| reference.log(&reference.div(b, a));
    let values = [rational(1, 3), rational(-2, 7)];
    let check = |label: &str,
                 flow: &RustFlow<CanonicalAlgebraicSystem>,
                 from: &BTreeMap<Symbol, Atom>,
                 to: &BTreeMap<Symbol, Atom>,
                 sheets: &RootGerm,
                 lambda: &ComplexFloat|
     -> Result<()> {
        for start in [values.clone(), [rational(1, 3), reference.zero()]] {
            let expected = scalar_logarithm(reference, lambda, &start);
            for settings in [options(16, 4), options(24, 3), options(40, 10)] {
                covered_both_ways(
                    reference,
                    &format!("{label}, {}/{}", settings.digits, settings.guard_digits),
                    flow,
                    from,
                    to,
                    Some(sheets.clone()),
                    &start,
                    &expected,
                    &settings,
                )?;
            }
        }
        Ok(())
    };
    // Roots constant and varying along the segment; conjugate-shaped with one
    // root, and not with two.
    for b in [5_i64, 10, 20, 30, 33, 40, 60, 119] {
        let end = [
            rational(1, 3),
            reference.add(&rational(1, 3), &reference.scale(&ten(-b), 1, 3)),
        ];
        for (constant, roots) in [
            (1000_i64, &[("r", "z + 10"), ("s", "z + 12")][..]),
            (5, &[("r", "z + 10")][..]),
            (500, &[("r", "x + 1000"), ("s", "y + 1200")][..]),
        ] {
            let names = roots.iter().map(|(name, _)| *name).collect::<Vec<_>>();
            let letter = format!("{constant} + {} + 10^{b}*x - 10^{b}*y", names.join(" + "));
            let flow = scalar_flow(&["x", "y", "z"], &[(&letter, "1")], roots)?;
            let value = |x: &ComplexFloat, y: &ComplexFloat, drop: &ComplexFloat| {
                roots.iter().fold(
                    reference.sub(&reference.i(constant), drop),
                    |sum, (_, radicand)| {
                        let root = match *radicand {
                            "z + 10" => sqrt(&reference.i(11)),
                            "z + 12" => sqrt(&reference.i(13)),
                            "x + 1000" => sqrt(&reference.add(x, &reference.i(1000))),
                            _ => sqrt(&reference.add(y, &reference.i(1200))),
                        };
                        reference.add(&sum, &root)
                    },
                )
            };
            let zero = reference.zero();
            let lambda = log_ratio(
                &value(&zero, &zero, &zero),
                &value(&end[0], &end[1], &rational(1, 3)),
            );
            let sheets = germ(
                &names
                    .iter()
                    .map(|name| (*name, RootSheet::Principal))
                    .collect::<Vec<_>>(),
            );
            check(
                &letter,
                &flow,
                &point(&[("x", "0"), ("y", "0"), ("z", "1")]),
                &point(&[
                    ("x", "1/3"),
                    ("y", &format!("1/3 + 1/(3*10^{b})")),
                    ("z", "1"),
                ]),
                &sheets,
                &lambda,
            )?;
        }
    }
    // A product whose first-order terms cancel: 500 + x y + r + s on x =
    // 1 + d, y = 1 - d with d = 10^-10 l / 3: the letter changes by -d^2.
    let d = reference.scale(&ten(-10), 1, 3);
    let flow = scalar_flow(
        &["x", "y", "z"],
        &[("500 + x*y + r + s", "1")],
        &[("r", "z + 10"), ("s", "z + 12")],
    )?;
    let start = reference.add(
        &reference.i(501),
        &reference.add(&sqrt(&reference.i(11)), &sqrt(&reference.i(13))),
    );
    let sheets = germ(&[("r", RootSheet::Principal), ("s", RootSheet::Principal)]);
    check(
        "500 + x y + r + s at its stationary point",
        &flow,
        &point(&[("x", "1"), ("y", "1"), ("z", "1")]),
        &point(&[
            ("x", "1 + 1/(3*10^10)"),
            ("y", "1 - 1/(3*10^10)"),
            ("z", "1"),
        ]),
        &sheets,
        &log_ratio(&start, &reference.sub(&start, &reference.mul(&d, &d))),
    )?;
    // r^2 = (x + 1) / (x + 1 + 10^-b).
    let sheets = germ(&[("r", RootSheet::Principal)]);
    for b in [20_i64, 33, 60, 100] {
        let radicand = format!("(x + 1)/(x + 1 + 1/10^{b})");
        for (letter, shift) in [("r", 0_i64), ("r + 2", 2)] {
            let flow = root_letter_flow(letter, &radicand)?;
            let value = |x: &ComplexFloat| {
                let x = reference.add(x, &reference.i(1));
                reference.add(
                    &sqrt(&reference.div(&x, &reference.add(&x, &ten(-b)))),
                    &reference.i(shift),
                )
            };
            for (from, to) in [((0, 1), (1, 1)), ((1, 3), (4, 3))] {
                check(
                    &format!("{letter}, r^2 = {radicand}, from {from:?}"),
                    &flow,
                    &point(&[("x", &format!("{}/{}", from.0, from.1))]),
                    &point(&[("x", &format!("{}/{}", to.0, to.1))]),
                    &sheets,
                    &log_ratio(
                        &value(&rational(from.0, from.1)),
                        &value(&rational(to.0, to.1)),
                    ),
                )?;
            }
        }
    }
    Ok(())
}

#[test]
fn errors_are_propagated_by_the_rounding_of_cancelling_entries() -> Result<()> {
    // Sixth follow-up: an entry of the connection whose letters cancel below
    // the working precision, dlog(x + 1 + 2^-b) - dlog(x + 1) from 1/3 to
    // 4/3, is zero in the working arithmetic. Its rounding estimate entered
    // the first order, but not the propagation of errors to the next ones,
    // which used the computed connection alone: a second order of 10^-74 and
    // the first order of an inherited error of 10^-22 (10^-59) returned with
    // reported errors of exactly zero.
    let reference = Precision::decimal(1400)?;
    let stored = Precision::decimal(700)?;
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let rational = |n: i64, d: i64| reference.scale(&reference.i(1), n, d);
    for b in [100_i64, 120, 200, 260, 390] {
        let flow = plain_flow(
            &[&format!("2^{b}*x + 2^{b} + 1"), "x + 1"],
            &[vec![vec!["1"]], vec![vec!["-1"]]],
            &[],
        )?;
        let shift = reference.powi(&reference.i(2), -b);
        let ratio = |x: &ComplexFloat| {
            let x = reference.add(x, &reference.i(1));
            reference.div(&reference.add(&x, &shift), &x)
        };
        let lambda =
            reference.log(&reference.div(&ratio(&rational(4, 3)), &ratio(&rational(1, 3))));
        for settings in [options(16, 4), options(24, 3), options(40, 10)] {
            // (Y_0, its error)
            for (value, error) in [
                (rational(1, 3), reference.zero()),
                (reference.zero(), ten(-i64::from(settings.digits) - 6)),
            ] {
                let mut rows = vec![vec![stored.zero()]; 4];
                rows[0][0] = stored.round(&value);
                let mut errors = vec![vec![Float::with_val(stored.bits, 0)]; 4];
                errors[0][0] = Float::with_val(stored.bits, error.re.as_raw());
                let mut truth = vec![reference.zero(); 4];
                truth[0] = reference.add(&stored.round(&value), &error);
                let solution = flow.system().kernel()?.transport(
                    &KernelRequest::new(
                        &point(&[("x", "1/3")]),
                        &point(&[("x", "4/3")]),
                        None,
                        &rows,
                        &errors,
                        600,
                    )
                    .with_complete_errors(true),
                    &settings,
                    &RunContext::default(),
                )?;
                covered(
                    reference,
                    &format!(
                        "shift 2^-{b}, {}/{}, error {:e}",
                        settings.digits,
                        settings.guard_digits,
                        error.re.to_f64()
                    ),
                    &solution.coefficients,
                    &solution.errors,
                    &scalar_logarithm(reference, &lambda, &truth),
                );
            }
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Seventh review follow-up (PR #34): exact sheets at the ends of the segment,
// factor counts in the letter rounding, wide zeros
// ---------------------------------------------------------------------------

/// The unit boundary `Y = (1, 0, 0, 0)` at `x = 0` on the root sheet `sheet`,
/// stored at `digits + 20` digits with a claim of `digits`.
fn deep_unit_seed(
    flow: &RustFlow<CanonicalAlgebraicSystem>,
    sheet: RootSheet,
    digits: u32,
) -> Result<CachedBoundary> {
    let p = Precision::decimal(digits + 20)?;
    Ok(CachedBoundary {
        identity: flow.identity().clone(),
        point: CachedPoint::Exact(point(&[("x", "0")])).with_root_germ(germ(&[("r", sheet)]))?,
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 3)?,
        coefficients: vec![vec![p.i(1)], vec![p.zero()], vec![p.zero()], vec![p.zero()]],
        accuracy: BoundaryAccuracy::supplied(
            digits,
            p.bits,
            vec![vec![p.real(0)]; 4],
            "exact independent normalization Y(source)=1",
        )?,
    })
}

/// `dY = eps dlog(a + b r) Y` with `r^2 = radicand`, `Y(0) = 1`, from `x = 0`
/// on `sheet` to `x = 1`, at every `(digits, guard)` of `settings`: through
/// `transport_from` (supplied evidence of 15 more digits) and through
/// `CanonicalKernel::transport` (complete zero errors), each reaching the
/// sheet of the continued root and lying within its reported errors of the
/// continued logarithm. Returns that sheet and the working bits of the
/// kernel transports.
#[allow(clippy::too_many_arguments)]
fn check_root_letter_ends(
    p: Precision,
    letter: &str,
    radicand: &str,
    value: &dyn Fn(&ComplexFloat) -> ComplexFloat,
    a: &[ComplexFloat],
    b: &[ComplexFloat],
    sheet: RootSheet,
    settings: &[(u32, u32)],
) -> Result<(RootSheet, Vec<u32>)> {
    let flow = root_letter_flow(letter, radicand)?;
    let range = EpsilonRange::new(0, 3)?;
    let case = format!("{letter}, r^2 = {radicand}, {sheet:?}");
    let reference = continued_logarithm(p, value, a, b, (&p.zero(), &p.i(1)), sheet)
        .unwrap_or_else(|| panic!("{case}: a path without zeros"));
    let reached = germ(&[("r", reference.sheet)]);
    let (from, to) = (point(&[("x", "0")]), point(&[("x", "1")]));
    let stored = Precision::decimal(200)?;
    let rows = (0..4)
        .map(|k| vec![if k == 0 { stored.i(1) } else { stored.zero() }])
        .collect::<Vec<_>>();
    let zeros = vec![vec![Float::with_val(stored.bits, 0)]; 4];
    let kernel = flow.system().kernel()?;
    let mut bits = Vec::new();
    for &(digits, guard) in settings {
        let settings = options(digits, guard);
        let label = format!("{case}, {digits}/{guard}");
        let result = flow.transport_from(
            &deep_unit_seed(&flow, sheet, digits + 15)?,
            &to,
            Some(&reached),
            range,
            &settings,
            &RunContext::default(),
        )?;
        assert!(
            result.boundary.accuracy.verified_digits() >= digits,
            "{label}"
        );
        let worst = logarithm_series_error(
            p,
            &result.boundary.coefficients,
            &result.transport_errors,
            &reference.logarithm,
        )
        .unwrap_or_else(|message| panic!("{label}, transport_from: {message}"));
        let solution = kernel.transport(
            &KernelRequest::new(&from, &to, Some(&germ(&[("r", sheet)])), &rows, &zeros, 600)
                .with_complete_errors(true),
            &settings,
            &RunContext::default(),
        )?;
        assert_eq!(solution.germ.as_ref(), Some(&reached), "{label}, kernel");
        let kernel_worst = logarithm_series_error(
            p,
            &solution.coefficients,
            &solution.errors,
            &reference.logarithm,
        )
        .unwrap_or_else(|message| panic!("{label}, kernel: {message}"));
        eprintln!(
            "{label}: {} bits, largest true/reported error {worst:.3e} and {kernel_worst:.3e}",
            solution.diagnostics.working_bits
        );
        bits.push(solution.diagnostics.working_bits);
    }
    Ok((reference.sheet, bits))
}

#[test]
fn root_sheets_at_the_ends_follow_the_exact_radicand_values() -> Result<()> {
    // Seventh follow-up (fourth review, blocker): the sheet of every root at
    // the source and the germ at the destination were decided by the
    // principal square root of the radicand rounded to the working
    // arithmetic, and for a rational radicand divided there. The principal
    // root jumps across the negative real axis, so a radicand next to it, or
    // on it, rounded to the other side: an imaginary part of -2^-1080 that
    // vanishes in double-double arithmetic, the rounding noise of a complex
    // division whose exact value is negative real, or an imaginary part of
    // 2^-121 relative that the division at 106 or 176 bits loses. The
    // transport then ran on the other sheet, and the differential defect,
    // recomputed on that sheet, did not see it: `Ok` with true errors of 0.07
    // to 0.3 against reported 1e-24 to 1e-44, or the wrong destination germ.
    // The sheets at both ends now come from the exact Gaussian rational
    // values of the radicands; a double-double run whose rounded value loses
    // a component (each component must be zero or in the domain) restarts in
    // MPFR arithmetic.
    let p = Precision::decimal(120)?;
    let i = p.complex(0, 1);
    let two = |k: i64| p.powi(&p.i(2), k);
    // n / d with a positive zero imaginary part: the references' logarithm
    // takes the side of the negative real axis from the sign of a zero.
    let rational = |n: i64, d: i64| p.div(&p.i(n), &p.i(d));
    let (a, b) = ([p.i(2)], [p.i(1)]);
    let both = [RootSheet::Principal, RootSheet::Opposite];
    let other = |sheet: RootSheet| match sheet {
        RootSheet::Principal => RootSheet::Opposite,
        RootSheet::Opposite => RootSheet::Principal,
    };
    // r^2 = -1 - x - i/2^1080 stays just below the negative real axis.
    let below = |x: &ComplexFloat| p.sub(&p.sub(&p.i(-1), x), &p.mul(&i, &two(-1080)));
    for sheet in both {
        let (reached, bits) = check_root_letter_ends(
            p,
            "2 + r",
            "-1 - x - 𝑖/2^1080",
            &below,
            &a,
            &b,
            sheet,
            &[(16, 4), (30, 10)],
        )?;
        assert_eq!(reached, sheet);
        // Double-double arithmetic cannot hold the imaginary part.
        assert!(bits.iter().all(|&bits| bits > 106), "{bits:?}");
    }
    // r^2 = -1 + (1 - x - x/2^1080) i crosses the negative real axis 2^-1080
    // before the destination, so the continued root ends on the other sheet.
    let crossing = |x: &ComplexFloat| {
        p.add(
            &p.i(-1),
            &p.mul(&i, &p.sub(&p.sub(&p.i(1), x), &p.mul(x, &two(-1080)))),
        )
    };
    for sheet in both {
        let (reached, _) = check_root_letter_ends(
            p,
            "2 + r",
            "-1 + (1 - x - x/2^1080)*𝑖",
            &crossing,
            &a,
            &b,
            sheet,
            &[(16, 4), (30, 10)],
        )?;
        assert_eq!(reached, other(sheet));
    }
    // Rational radicands c (1 + x) / (d (1 + 2x) + x (x - 1)) with c / d
    // negative real, so that both ends lie exactly on the negative real
    // axis, where the principal root is +i sqrt|r^2|. The references divide
    // by the real 1 + 2x at both ends, exactly as the radicands are.
    for (radicand, ratio, d) in [
        (
            "((-1/7 + 𝑖/5)*(1 + x))/((1 - 7*𝑖/5)*(1 + 2*x) + x*(x - 1))",
            rational(-1, 7),
            p.sub(&p.i(1), &p.scale(&i, 7, 5)),
        ),
        (
            "((-1/5 - 𝑖/7)*(1 + x))/((1 + 5*𝑖/7)*(1 + 2*x) + x*(x - 1))",
            rational(-1, 5),
            p.add(&p.i(1), &p.scale(&i, 5, 7)),
        ),
    ] {
        let value = |x: &ComplexFloat| {
            let shifted = p.add(
                &p.add(&p.i(1), &p.scale(x, 2, 1)),
                &p.div(&p.mul(x, &p.sub(x, &p.i(1))), &d),
            );
            p.div(&p.mul(&ratio, &p.add(&p.i(1), x)), &shifted)
        };
        for sheet in both {
            let (reached, _) = check_root_letter_ends(
                p,
                "2 + r",
                radicand,
                &value,
                &a,
                &b,
                sheet,
                &[(16, 4), (30, 10)],
            )?;
            assert_eq!(reached, sheet, "{radicand}");
        }
    }
    // r^2 = (-1 + i)(1 + x) / ((1 - i)(1 + 2x) - i/2^b) = -(1 + x) / (1 + 2x
    // + 2^-(b+1) - i 2^-(b+1)) lies below the negative real axis, by 2^-(b+1)
    // relative, on the whole segment.
    for (power, settings) in [(120_i64, [(16, 4), (50, 10)]), (200, [(30, 10), (80, 10)])] {
        let epsilon = two(-power - 1);
        let value = |x: &ComplexFloat| {
            let denominator = p.sub(
                &p.add(&p.add(&p.i(1), &p.scale(x, 2, 1)), &epsilon),
                &p.mul(&i, &epsilon),
            );
            p.div(&p.neg(&p.add(&p.i(1), x)), &denominator)
        };
        for sheet in both {
            let (reached, _) = check_root_letter_ends(
                p,
                "2 + r",
                &format!("((-1 + 𝑖)*(1 + x))/((1 - 𝑖)*(1 + 2*x) - 𝑖/2^{power})"),
                &value,
                &a,
                &b,
                sheet,
                &settings,
            )?;
            assert_eq!(reached, sheet, "2^-{power}");
        }
    }
    Ok(())
}

#[test]
fn letter_rounding_counts_the_rounded_factors_of_every_term() -> Result<()> {
    // Seventh follow-up (fourth review, finding 2): the rounding estimate of
    // a letter part with roots scaled the moduli of its terms by a fixed
    // number of rounding units, whatever the number of rounded factors of a
    // term. The rounding of each coordinate moves x^P by P times that, and
    // the derivative coefficients of x^P - y^P by up to P - 1 times more.
    // Where x and y round to the same number, x^P - y^P is zero in the
    // working arithmetic at every point, and the defect cannot see its true
    // value and slope: the reported error of Y = (1, 0) transported along
    // the review's segments fell short by (P - 1)/8 in MPFR and (P - 1)/32 in
    // double-double arithmetic (true/reported 1.9 at P = 16 in MPFR, 1.1 at
    // P = 36 in double-double). The terms now enter the estimate with their
    // factor counts. Along the review's segments the exact restriction of the
    // letter's norm has a degree up to 2P: with x moving alone its zeros are
    // not resolved by the root finder from P = 40 on (Error::Numerical), and
    // its exact segment decision takes tens of seconds from P = 36 on; with x
    // and y moving together the transports complete within their errors up to
    // P = 64 in double-double and P = 80 in MPFR. Segments along which x and y stay
    // fixed, and the letter moves through u or w, reach P = 64 at the cost of
    // a quadratic norm: x^P - y^P
    // times a moving u (its derivative coefficients) and x^P - y^P plus a
    // moving w (its value). Letter parts evaluated numerically (a radicand
    // with a denominator) and of the shape P + Q m (a polynomial radicand).
    let reference = Precision::decimal(1400)?;
    let two = |k: i64| reference.powi(&reference.i(2), k);
    let ten = |k: i64| reference.powi(&reference.i(10), k);
    let rational = |n: i64, d: i64| reference.scale(&reference.i(1), n, d);
    let half = rational(1, 2);
    let sqrt = |x: &ComplexFloat| reference.pow(x, &half);
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let values = [reference.i(1), reference.zero()];
    // Coordinates x0 = c + o and y0 = c - o that round to the same number:
    // at 209 bits (MPFR at 40 + 10 digits) and at 106 bits.
    let pair = |center: (&str, ComplexFloat), offset: (&str, ComplexFloat)| {
        [
            (
                format!("{} + {}", center.0, offset.0),
                reference.add(&center.1, &offset.1),
            ),
            (
                format!("{} - {}", center.0, offset.0),
                reference.sub(&center.1, &offset.1),
            ),
        ]
    };
    let mpfr_offset = reference.mul(&reference.i(511), &two(-218));
    let dd_offset = reference.mul(&reference.i(511), &two(-116));
    let mpfr_one = pair(
        ("1 + 1/2^200", reference.add(&reference.i(1), &two(-200))),
        ("511/2^218", mpfr_offset.clone()),
    );
    let dd_one = pair(
        (
            "1 + 9/2^56",
            reference.add(&reference.i(1), &reference.mul(&reference.i(9), &two(-56))),
        ),
        ("511/2^116", dd_offset.clone()),
    );
    let mpfr_three_halves = pair(("3/2", rational(3, 2)), ("511/2^218", mpfr_offset));
    let dd_three_halves = pair(("3/2", rational(3, 2)), ("511/2^116", dd_offset));
    let z = ("1".to_owned(), reference.i(1));
    let moved = |p: &(String, ComplexFloat), text: &str, value: &ComplexFloat| {
        (format!("{} + {text}", p.0), reference.add(&p.1, value))
    };
    for (radicand, root, part) in [
        ("(z + 10)/(z + 11)", sqrt(&rational(11, 12)), "numerical"),
        ("z + 10", sqrt(&reference.i(11)), "P + Q m"),
    ] {
        for power in [16_i64, 24, 36, 48, 64] {
            // (label, letter, its variables, start, end, settings, the
            // letter's value at a point)
            type Value<'a> = Box<dyn Fn(&[(String, ComplexFloat)]) -> ComplexFloat + 'a>;
            let difference = move |point: &[(String, ComplexFloat)]| {
                reference.sub(
                    &reference.powi(&point[0].1, power),
                    &reference.powi(&point[1].1, power),
                )
            };
            let plus_root =
                |term: ComplexFloat| reference.add(&reference.add(&reference.i(1), &root), &term);
            let mut cases: Vec<(
                String,
                String,
                Vec<&str>,
                Vec<(String, ComplexFloat)>,
                Vec<(String, ComplexFloat)>,
                FlowOptions,
                Value,
            )> = Vec::new();
            if power <= 36 {
                let scaled: Value =
                    Box::new(|point| plus_root(reference.mul(&ten(-10), &difference(point))));
                let plain: Value = Box::new(|point| plus_root(difference(point)));
                cases.push((
                    "x and y moving, MPFR".into(),
                    format!("1 + r + (x^{power} - y^{power})/10^10"),
                    vec!["x", "y", "z"],
                    vec![mpfr_one[0].clone(), mpfr_one[1].clone(), z.clone()],
                    vec![
                        moved(&mpfr_one[0], "1/2^40", &two(-40)),
                        moved(&mpfr_one[1], "1/2^40", &two(-40)),
                        z.clone(),
                    ],
                    options(40, 10),
                    scaled,
                ));
                cases.push((
                    "x and y moving, double-double".into(),
                    format!("1 + r + x^{power} - y^{power}"),
                    vec!["x", "y", "z"],
                    vec![dd_one[0].clone(), dd_one[1].clone(), z.clone()],
                    vec![
                        moved(&dd_one[0], "1/10^12", &ten(-12)),
                        moved(&dd_one[1], "1/10^12", &ten(-12)),
                        z.clone(),
                    ],
                    options(16, 4),
                    plain,
                ));
            }
            if power <= 24 {
                let scaled: Value =
                    Box::new(|point| plus_root(reference.mul(&ten(-10), &difference(point))));
                cases.push((
                    "x moving, MPFR".into(),
                    format!("1 + r + (x^{power} - y^{power})/10^10"),
                    vec!["x", "y", "z"],
                    vec![
                        mpfr_three_halves[0].clone(),
                        mpfr_three_halves[1].clone(),
                        z.clone(),
                    ],
                    vec![
                        moved(&mpfr_three_halves[0], "1/2^40", &two(-40)),
                        mpfr_three_halves[1].clone(),
                        z.clone(),
                    ],
                    options(40, 10),
                    scaled,
                ));
            }
            for (label, start, settings, letter, scale) in [
                (
                    "u moving, MPFR",
                    &mpfr_one,
                    options(40, 10),
                    format!("1 + r + (x^{power} - y^{power})*u/10^10"),
                    ten(-10),
                ),
                (
                    "u moving, double-double",
                    &dd_one,
                    options(16, 4),
                    format!("1 + r + (x^{power} - y^{power})*u"),
                    reference.i(1),
                ),
            ] {
                let value: Value = Box::new(move |point| {
                    plus_root(
                        reference.mul(&scale, &reference.mul(&difference(point), &point[3].1)),
                    )
                });
                cases.push((
                    label.into(),
                    letter,
                    vec!["x", "y", "z", "u"],
                    vec![
                        start[0].clone(),
                        start[1].clone(),
                        z.clone(),
                        ("1".into(), reference.i(1)),
                    ],
                    vec![
                        start[0].clone(),
                        start[1].clone(),
                        z.clone(),
                        ("2".into(), reference.i(2)),
                    ],
                    settings,
                    value,
                ));
            }
            for (label, start, settings) in [
                ("w moving, MPFR", &mpfr_three_halves, options(40, 10)),
                ("w moving, double-double", &dd_three_halves, options(16, 4)),
            ] {
                let value: Value =
                    Box::new(|point| plus_root(reference.add(&difference(point), &point[3].1)));
                cases.push((
                    label.into(),
                    format!("1 + r + x^{power} - y^{power} + w"),
                    vec!["x", "y", "z", "w"],
                    vec![
                        start[0].clone(),
                        start[1].clone(),
                        z.clone(),
                        ("0".into(), reference.zero()),
                    ],
                    vec![
                        start[0].clone(),
                        start[1].clone(),
                        z.clone(),
                        ("1".into(), reference.i(1)),
                    ],
                    settings,
                    value,
                ));
            }
            for (label, letter, variables, start, end, settings, value) in cases {
                let at = |point: &[(String, ComplexFloat)]| {
                    variables
                        .iter()
                        .zip(point)
                        .map(|(variable, (text, _))| (symbol(variable), atom(text)))
                        .collect::<BTreeMap<_, _>>()
                };
                let lambda = reference.log(&reference.div(&value(&end), &value(&start)));
                covered_both_ways(
                    reference,
                    &format!("{label}, P = {power}, {part}"),
                    &scalar_flow(&variables, &[(&letter, "1")], &[("r", radicand)])?,
                    &at(&start),
                    &at(&end),
                    Some(sheets.clone()),
                    &values,
                    &scalar_logarithm(reference, &lambda, &values),
                    &settings,
                )?;
            }
        }
    }
    Ok(())
}

#[test]
fn letter_estimates_that_vanish_with_wide_exponents_stay_zero() -> Result<()> {
    // Seventh follow-up (fourth review, finding 3): the transport of
    // dY = eps (dlog(w + 1) + dlog(10^200 x - 10^200 y + (r + s)/10^200)) Y,
    // r^2 = z + 1, s^2 = z + 2, along w, a plain logarithm of 2, failed with a
    // nonfinite error account. The second letter, constant along the segment,
    // is stored as 10^400 x - 10^400 y + r + s: the sizes of its terms exceed
    // binary64, and infinity times the zero sizes of its constant factors was
    // a NaN; a zero rounding estimate also kept the exponents of its factors,
    // which beyond 2^1023 made its binary64 value zero times infinity. Both
    // are zero now.
    let reference = Precision::decimal(1400)?;
    let rational = |n: i64, d: i64| reference.scale(&reference.i(1), n, d);
    let flow = scalar_flow(
        &["w", "x", "y", "z"],
        &[
            ("w + 1", "1"),
            ("10^200*x - 10^200*y + (r + s)/10^200", "1"),
        ],
        &[("r", "z + 1"), ("s", "z + 2")],
    )?;
    let sheets = germ(&[("r", RootSheet::Principal), ("s", RootSheet::Principal)]);
    let values = [rational(1, 3), rational(-2, 7)];
    let expected = scalar_logarithm(reference, &reference.log(&reference.i(2)), &values);
    for settings in [options(16, 4), options(30, 10)] {
        covered_both_ways(
            reference,
            &format!(
                "constant letter cancelling to 10^-200, {}/{}",
                settings.digits, settings.guard_digits
            ),
            &flow,
            &point(&[("w", "0"), ("x", "1"), ("y", "1"), ("z", "1")]),
            &point(&[("w", "1"), ("x", "1"), ("y", "1"), ("z", "1")]),
            Some(sheets.clone()),
            &values,
            &expected,
            &settings,
        )?;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Truncation over the whole step
// ---------------------------------------------------------------------------

/// A polynomial in `x` with exact rational coefficients, constant term first.
#[derive(Clone, Debug)]
struct Exact(Vec<Rational>);

impl Exact {
    fn constant(value: Rational) -> Self {
        Self(vec![value])
    }

    /// `x - root`.
    fn root(root: &Rational) -> Self {
        Self(vec![-root.clone(), Rational::one()])
    }

    /// `x^k`.
    fn power(k: usize) -> Self {
        let mut coefficients = vec![Rational::zero(); k + 1];
        coefficients[k] = Rational::one();
        Self(coefficients)
    }

    fn times(&self, other: &Self) -> Self {
        let mut result = vec![Rational::zero(); self.0.len() + other.0.len() - 1];
        for (i, a) in self.0.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in other.0.iter().enumerate() {
                result[i + j] = &result[i + j] + &(a * b);
            }
        }
        Self(result)
    }

    fn plus(&self, other: &Self) -> Self {
        let zero = Rational::zero();
        Self(
            (0..self.0.len().max(other.0.len()))
                .map(|k| self.0.get(k).unwrap_or(&zero) + other.0.get(k).unwrap_or(&zero))
                .collect(),
        )
    }

    fn scaled(&self, factor: &Rational) -> Self {
        Self(self.0.iter().map(|c| c * factor).collect())
    }

    fn value(&self, x: &Rational) -> Rational {
        self.0
            .iter()
            .rev()
            .fold(Rational::zero(), |sum, c| &(&sum * x) + c)
    }

    fn text(&self) -> String {
        let terms = self
            .0
            .iter()
            .enumerate()
            .filter(|(_, c)| !c.is_zero())
            .map(|(k, c)| format!("({c})*x^{k}"))
            .collect::<Vec<_>>();
        if terms.is_empty() {
            "0".into()
        } else {
            terms.join(" + ")
        }
    }
}

/// `10^k` exactly.
fn ten_to(k: i64) -> Rational {
    let power = Rational::from(10).pow(k.unsigned_abs());
    if k < 0 { power.inv() } else { power }
}

/// `2^-k` exactly.
fn half_to(k: u64) -> Rational {
    Rational::from(2).pow(k).inv()
}

/// One letter of a scalar test system: `polynomial`, or `1 / polynomial`
/// when `inverted`, with its constant.
#[derive(Clone, Debug)]
struct ScalarLetter {
    polynomial: Exact,
    inverted: bool,
    constant: Rational,
}

impl ScalarLetter {
    fn new(polynomial: Exact, constant: Rational) -> Self {
        Self {
            polynomial,
            inverted: false,
            constant,
        }
    }

    fn text(&self) -> String {
        if self.inverted {
            format!("1/({})", self.polynomial.text())
        } else {
            self.polynomial.text()
        }
    }
}

/// `dY = eps sum_a constant_a dlog(letter_a) Y` in one component and the
/// variable `x`.
fn scalar_letters_flow(
    letters: &[ScalarLetter],
    roots: &[(&str, &str)],
) -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    let texts = letters
        .iter()
        .map(|letter| (letter.text(), format!("{}", letter.constant)))
        .collect::<Vec<_>>();
    scalar_flow(
        &["x"],
        &texts
            .iter()
            .map(|(letter, constant)| (letter.as_str(), constant.as_str()))
            .collect::<Vec<_>>(),
        roots,
    )
}

/// `sum_a constant_a log(letter_a(x1) / letter_a(x0))` for root-free letters
/// that keep their sign between `x0` and `x1`.
fn letters_logarithm(
    p: Precision,
    letters: &[ScalarLetter],
    x0: &Rational,
    x1: &Rational,
) -> ComplexFloat {
    letters.iter().fold(p.zero(), |sum, letter| {
        let ratio = &letter.polynomial.value(x1) / &letter.polynomial.value(x0);
        let logarithm = p.log(&p.rational(&ratio));
        let logarithm = if letter.inverted {
            p.neg(&logarithm)
        } else {
            logarithm
        };
        p.add(&sum, &p.mul(&p.rational(&letter.constant), &logarithm))
    })
}

/// The kernel's options for these tests: the default series order 80, as in
/// the reproducers of the verification that found these cases.
fn truncation_options(digits: u32, guard: u32) -> FlowOptions {
    FlowOptions {
        digits,
        guard_digits: guard,
        ..Default::default()
    }
}

/// What one call returned: the largest ratio of a true to a reported error,
/// whether a coefficient lies outside its reported error or misses the
/// verified digits advertised, the working bits, the accepted and rejected
/// steps and the largest series order.
#[derive(Clone, Debug)]
struct Checked {
    ratio: f64,
    wrong: bool,
    bits: u32,
    steps: usize,
    rejected: usize,
    order: usize,
}

/// Whether every coefficient lies within `10^-digits max(1, |expected|)` of
/// its expected value, as advertised verified digits claim.
fn digits_hold(
    p: Precision,
    values: &[Vec<ComplexFloat>],
    expected: &[Vec<ComplexFloat>],
    digits: u32,
) -> bool {
    let one = Float::with_val(p.bits, 1);
    let allowed = 10f64.powi(-(digits.min(307) as i32));
    values.iter().zip(expected).all(|(values, expected)| {
        values.iter().zip(expected).all(|(value, expected)| {
            let modulus = p.norm(expected);
            let scale = if modulus > one { modulus } else { one.clone() };
            error_quotient(p, &p.norm(&p.sub(value, expected)), &scale) <= allowed
        })
    })
}

/// `a / b` in binary64, also where either leaves its range.
fn error_quotient(p: Precision, a: &Float, b: &Float) -> f64 {
    let (x, y) = (a.to_f64(), b.to_f64());
    if x.is_normal() && y.is_normal() {
        return x / y;
    }
    if x == 0.0 && *a <= Float::with_val(p.bits, 0) {
        return 0.0;
    }
    let zero = Float::with_val(p.bits, 0);
    let quotient = p.div(
        &ComplexFloat::new(a.clone(), zero.clone()),
        &ComplexFloat::new(b.clone(), zero),
    );
    let quotient = quotient.re.to_f64();
    if quotient.is_nan() {
        f64::INFINITY
    } else {
        quotient
    }
}

/// The largest ratio of the true to the reported error of a scalar result,
/// and whether a coefficient lies outside its reported error.
fn against_expected(
    p: Precision,
    values: &[Vec<ComplexFloat>],
    errors: &[Vec<Float>],
    expected: &[ComplexFloat],
) -> (f64, bool) {
    let mut ratio = 0.0_f64;
    let mut wrong = false;
    for ((value, error), expected) in values.iter().zip(errors).zip(expected) {
        let difference = p.norm(&p.sub(&value[0], expected));
        wrong |= difference > error[0];
        ratio = ratio.max(error_quotient(p, &difference, &error[0]));
    }
    (ratio, wrong)
}

/// A scalar transport of `start` from `x0` to `x1` through
/// `CanonicalKernel::transport` (complete zero errors) and through
/// `RustFlow::transport_from` (60 claimed digits, zero errors), each compared
/// with the exact `expected`.
#[allow(clippy::too_many_arguments)]
fn scalar_calls(
    reference: Precision,
    flow: &RustFlow<CanonicalAlgebraicSystem>,
    x0: &Rational,
    x1: &Rational,
    sheets: Option<RootGerm>,
    start: &[ComplexFloat],
    expected: &[ComplexFloat],
    settings: &FlowOptions,
) -> Result<[std::result::Result<Checked, Error>; 2]> {
    let from = point(&[("x", &format!("{x0}"))]);
    let to = point(&[("x", &format!("{x1}"))]);
    let kernel = flow.system().kernel()?;
    let rows = start
        .iter()
        .map(|value| vec![reference.round(value)])
        .collect::<Vec<_>>();
    let zero_errors = vec![vec![Float::with_val(reference.bits, 0)]; start.len()];
    let direct = kernel
        .transport(
            &KernelRequest::new(&from, &to, sheets.as_ref(), &rows, &zero_errors, 600)
                .with_complete_errors(true),
            settings,
            &RunContext::default(),
        )
        .map(|solution| {
            let (ratio, wrong) = against_expected(
                reference,
                &solution.coefficients,
                &solution.errors,
                expected,
            );
            let digits = solution.verified_digits;
            Checked {
                ratio,
                wrong: wrong
                    || !digits_hold(reference, &solution.coefficients, &column(expected), digits),
                bits: solution.working_bits,
                steps: solution.diagnostics.steps,
                rejected: solution.diagnostics.rejected_steps,
                order: solution.diagnostics.series_order,
            }
        });
    let seed = seed_at(flow, &from, sheets.clone(), start, 60, reference.bits)?;
    let through_flow = flow
        .transport_from(
            &seed,
            &to,
            sheets.as_ref(),
            EpsilonRange::new(0, start.len() as i32 - 1)?,
            settings,
            &RunContext::default(),
        )
        .map(|result| {
            let errors = result.boundary.accuracy.comparison_errors();
            let (ratio, wrong) =
                against_expected(reference, &result.boundary.coefficients, errors, expected);
            let digits = result.boundary.accuracy.verified_digits();
            let diagnostics = result.diagnostics.unwrap_or_default();
            Checked {
                ratio,
                wrong: wrong
                    || !digits_hold(
                        reference,
                        &result.boundary.coefficients,
                        &column(expected),
                        digits,
                    ),
                bits: diagnostics.working_bits,
                steps: diagnostics.steps,
                rejected: diagnostics.rejected_steps,
                order: diagnostics.series_order,
            }
        });
    Ok([direct, through_flow])
}

/// `1 + kappa x^k (x - h/2)^2 (x - beta)` with `beta = h (k + 5) / (k + 4)`:
/// the derivative of the added polynomial vanishes at `h / 2` and at `h`,
/// the middle and the end of a step from zero to `h`, and the polynomial
/// vanishes to order `k` at zero.
fn hidden_letter(k: usize, kappa: &Rational, h: &Rational) -> Exact {
    let beta = h * &Rational::from((k as i64 + 5, k as i64 + 4));
    let middle = h * &Rational::from((1, 2));
    let added = Exact::power(k)
        .times(&Exact::root(&middle))
        .times(&Exact::root(&middle))
        .times(&Exact::root(&beta))
        .scaled(kappa);
    Exact::constant(Rational::one()).plus(&added)
}

/// The tail beyond degree `n - 1` of `d/dx log(1 - (x/c)^period)` at `x`:
/// that series has terms of degrees `period j + period - 1` only.
fn lacunary_tail(period: u64, n: u64, x: &Rational, c: &Rational) -> Rational {
    let mut j = 0;
    while period * j + period - 1 < n {
        j += 1;
    }
    let u = (x / c).pow(period);
    let one = Rational::one();
    let factor = &(&Rational::from(-(period as i64)) * &x.pow(period - 1)) / &c.pow(period);
    &(&factor * &u.pow(j)) / &(&one - &u)
}

/// Constants of the letters `1 - (x/c)^P_a` whose combined connection has a
/// tail beyond degree `n - 1` that vanishes at `h` and at `h / 2`, scaled so
/// that the leading terms of `Y_1(h)` sum to one in modulus (the construction
/// of the verification that found the case).
fn lacunary_constants(periods: [u64; 3], n: u64, h: &Rational, c: &Rational) -> [Rational; 3] {
    let half = h * &Rational::from((1, 2));
    let a = periods.map(|period| lacunary_tail(period, n, h, c));
    let b = periods.map(|period| lacunary_tail(period, n, &half, c));
    let cross = |i: usize, j: usize| &(&a[i] * &b[j]) - &(&a[j] * &b[i]);
    let g = [cross(1, 2), cross(2, 0), cross(0, 1)];
    let lead = g
        .iter()
        .zip(periods)
        .fold(Rational::zero(), |sum, (g, period)| {
            &sum - &(g * &(h / c).pow(period))
        });
    let scale = lead.abs().inv();
    g.map(|g| &g * &scale)
}

/// `1 - (x/c)^period`.
fn lacunary_letter(period: u64, c: &Rational) -> Exact {
    Exact::constant(Rational::one())
        .plus(&Exact::power(period as usize).scaled(&-c.pow(period).inv()))
}

#[test]
fn connections_hidden_at_the_tested_points_are_not_reported_as_exact() -> Result<()> {
    // Found by an independent verification: dY = eps 10^52 dlog(L) Y with
    // L = 1 + x^15 (x - 1/2)^2 (x - 20/19) / 2^210 on [0, 1]. The added
    // polynomial vanishes to order 15 at zero and has a vanishing derivative
    // at the end and the middle of the one-chart step, so the kernel's series
    // (order 9 at 16 + 4, 14 at 30 + 10) were zero and so was the defect at
    // the two points where it was tested. Main 74e24c53 returned Y_1 = 0 with
    // 25 (double-double) and 46 (MPFR) verified digits and a reported error of
    // 1e-60 (transport_from, the supplied floor) or exactly 0.0
    // (CanonicalKernel::transport), against Y_1 = -7.996e-14. The degree-84
    // letter 1 + x^81 (x - 1/2)^2 (x - 86/85) / 2^190 with the constant 10^46
    // (zeros 4.8 away, orders 34 and 64) failed the same way, and so did the
    // constant one with the boundary value 10^52.
    let reference = Precision { bits: 704 };
    for (k, kappa, constant, boundary) in [(15, 210, 52, 0), (81, 190, 46, 0), (15, 210, 0, 52)] {
        let letter = hidden_letter(k, &half_to(kappa), &Rational::one());
        let letters = [ScalarLetter::new(letter, ten_to(constant))];
        let flow = scalar_letters_flow(&letters, &[])?;
        let (x0, x1) = (Rational::zero(), Rational::one());
        let lambda = letters_logarithm(reference, &letters, &x0, &x1);
        if (k, constant) == (15, 52) {
            // The exact value that the verification recorded.
            let recorded = reference.parse(
                "-7.996267575376672629451151384894279708817655438837848393e-14",
                "0",
            )?;
            assert!(within(
                reference,
                &lambda,
                &recorded,
                &Float::with_val(reference.bits, 1e-68)
            ));
        }
        let start = [reference.rational(&ten_to(boundary)), reference.zero()];
        let expected = scalar_logarithm(reference, &lambda, &start);
        for (digits, guard) in [(16, 4), (30, 10)] {
            let calls = scalar_calls(
                reference,
                &flow,
                &x0,
                &x1,
                None,
                &start,
                &expected,
                &truncation_options(digits, guard),
            )?;
            for (call, outcome) in ["CanonicalKernel::transport", "transport_from"]
                .into_iter()
                .zip(calls)
            {
                let label = format!(
                    "x^{k} hidden by 2^-{kappa}, constant 10^{constant}, Y_0 = 10^{boundary}, {digits}/{guard}, {call}"
                );
                let checked = outcome.unwrap_or_else(|error| panic!("{label}: {error}"));
                println!("{label}: {checked:?}");
                assert!(!checked.wrong, "{label}: {checked:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn lacunary_entries_are_bounded_beyond_their_last_terms() -> Result<()> {
    // Found by the same verification: dY = eps sum_a gamma_a dlog(1 - (x/4)^P_a) Y
    // on [0, 63/64], one chart of order 71 at 30 + 10 (38 at 16 + 4). With
    // the periods 20, 40 and 80 the last six Taylor terms of Y_1 vanish, and
    // the constants make the tail of the connection beyond the order vanish
    // at the end and the middle of the step. Main 74e24c53 returned Ok at
    // 30 + 10 reporting 7.4e-51 against a true error of 1.29e-50 (the exact
    // integral of the neglected tail); with the periods 8, 16 and 24 the
    // truncation share was 1,350 times too small and only the rounding share
    // covered the true error.
    let reference = Precision { bits: 704 };
    let (h, c) = (Rational::from((63, 64)), Rational::from(4));
    for (periods, order) in [
        ([20, 40, 80], 71),
        ([8, 16, 24], 71),
        ([20, 40, 80], 38),
        ([8, 16, 24], 38),
    ] {
        let constants = lacunary_constants(periods, order, &h, &c);
        let letters = periods
            .iter()
            .zip(&constants)
            .map(|(&period, constant)| {
                ScalarLetter::new(lacunary_letter(period, &c), constant.clone())
            })
            .collect::<Vec<_>>();
        let flow = scalar_letters_flow(&letters, &[])?;
        let x0 = Rational::zero();
        let lambda = letters_logarithm(reference, &letters, &x0, &h);
        if (periods, order) == ([20, 40, 80], 71) {
            // The exact value that the verification recorded.
            let recorded = reference.parse(
                "-1.000000000000663760292799124895597708348128892359816115272893",
                "0",
            )?;
            assert!(within(
                reference,
                &lambda,
                &recorded,
                &Float::with_val(reference.bits, 1e-58)
            ));
        }
        let start = [reference.i(1), reference.zero()];
        let expected = scalar_logarithm(reference, &lambda, &start);
        for (digits, guard) in [(16, 4), (30, 10)] {
            let calls = scalar_calls(
                reference,
                &flow,
                &x0,
                &h,
                None,
                &start,
                &expected,
                &truncation_options(digits, guard),
            )?;
            for (call, outcome) in ["CanonicalKernel::transport", "transport_from"]
                .into_iter()
                .zip(calls)
            {
                let label = format!(
                    "periods {periods:?} built for order {order}, {digits}/{guard}, {call}"
                );
                let checked = outcome.unwrap_or_else(|error| panic!("{label}: {error}"));
                println!("{label}: {checked:?}");
                assert!(!checked.wrong, "{label}: {checked:?}");
            }
        }
    }
    Ok(())
}

/// Number of cases of
/// `adversarial_truncation_sweep_stays_within_reported_errors`, 30 unless
/// `RUSTFLOW_TRUNCATION_CASES` is set.
fn truncation_cases() -> usize {
    std::env::var("RUSTFLOW_TRUNCATION_CASES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(30)
}

/// Counts of one family of the adversarial sweep.
#[derive(Debug, Default)]
struct SweepCounts {
    transports: usize,
    completed: usize,
    refused: BTreeMap<String, usize>,
    wrong: Vec<String>,
    worst: f64,
    worst_label: String,
    double_double: usize,
    steps: usize,
    rejected: usize,
    order: usize,
}

impl SweepCounts {
    fn record(&mut self, label: &str, outcome: std::result::Result<Checked, Error>) {
        if std::env::var("RUSTFLOW_TRUNCATION_VERBOSE").is_ok() {
            println!("outcome {label}: {outcome:?}");
        }
        self.transports += 1;
        match outcome {
            Ok(checked) => {
                self.completed += 1;
                self.steps += checked.steps;
                self.rejected += checked.rejected;
                self.order = self.order.max(checked.order);
                if checked.bits <= 107 {
                    self.double_double += 1;
                }
                if checked.wrong {
                    self.wrong.push(format!("{label}: {checked:?}"));
                }
                if checked.ratio > self.worst {
                    self.worst = checked.ratio;
                    self.worst_label = format!("{label}: {checked:?}");
                }
            }
            Err(error) => {
                let kind = format!("{error:?}");
                let kind = kind.split('(').next().unwrap_or("").to_string();
                *self.refused.entry(kind).or_default() += 1;
            }
        }
    }
}

/// A small positive rational `n / d` with `d` a power of two.
fn dyadic(random: &mut SplitMix, low: i64, high: i64, denominator: i64) -> Rational {
    Rational::from((random.range(low, high), denominator))
}

#[test]
fn adversarial_truncation_sweep_stays_within_reported_errors() -> Result<()> {
    // A randomized sweep (fixed seed) of scalar systems built against the
    // local error estimate, each transported from an exact boundary through
    // both entry points and compared with its exact value at 704 bits:
    //   0. letters 1 + kappa x^k (x - h/2)^2 (x - beta) whose added part
    //      vanishes to a random order k at the start and has a vanishing
    //      derivative at the middle and the end of [0, h], in the numerator
    //      or the denominator, with zeros 1.6 to 1000 times h away and a
    //      constant that makes the hidden value 10^-18 to 10^-1, sometimes
    //      next to an ordinary letter;
    //   1. lacunary letters 1 - (x/c)^P with three random periods, with the
    //      constants of the verification's construction for the order
    //      the kernel takes (probed with the same letters), or random ones;
    //   2. letters of high degree: hidden parts of degree 40 to 100, and
    //      powers of quadratics, whose complex zeros have multiplicities two
    //      to six;
    //   3. near-singular segments: an ordinary letter with its zero 10^-1 to
    //      10^-10 beyond the destination next to a hidden or lacunary one;
    //   4. tiny and huge magnitudes: families 0 and 1 with constants and
    //      boundary values scaled by 10^+-40 to 10^+-250;
    //   5. letters with a registered root, 1 + kappa x^k (x - h/2)^2 (x - beta) r
    //      with r^2 = 1 + x and 1 + h a square, beta making the derivative of
    //      the added part vanish at h.
    // Two to four epsilon orders, settings from double-double 16 + 4 to MPFR
    // 50 + 10. Every completed transport must lie within its reported errors;
    // refusals are counted. More cases: RUSTFLOW_TRUNCATION_CASES=1200 cargo
    // test --release --test canonical_kernel adversarial_truncation -- --nocapture;
    // RUSTFLOW_TRUNCATION_CASE=<n> transports case n alone, and
    // RUSTFLOW_TRUNCATION_VERBOSE prints every outcome.
    let reference = Precision { bits: 704 };
    let mut random = SplitMix(0x7a11_5eed_c0de_0b5e);
    let cases = truncation_cases();
    // One case of the sequence alone, for its diagnosis.
    let only = std::env::var("RUSTFLOW_TRUNCATION_CASE")
        .ok()
        .and_then(|value| value.parse::<usize>().ok());
    let mut families: [SweepCounts; 6] = Default::default();
    let settings_list = [(16, 4), (16, 8), (20, 6), (30, 10), (50, 10)];
    for case in 0..cases {
        let family = case % 6;
        let orders = random.range(2, 4) as usize;
        let mut boundary_scale = Rational::one();
        let mut roots: Vec<(&str, &str)> = Vec::new();
        let mut sheets = None;
        let x0 = Rational::zero();
        let (letters, x1, label) = match family {
            0 | 4 => {
                let k = random.range(8, 40) as usize;
                let h = dyadic(&mut random, 2, 16, 8);
                // Zeros of the letter about 10^u h away.
                let u = random.range(20, 300) as f64 / 100.0;
                let exponent = ((k + 3) as f64 * (u * 10f64.log2() + h.to_f64().log2()))
                    .round()
                    .max(1.0) as u64;
                let kappa = half_to(exponent);
                let letter = hidden_letter(k, &kappa, &h);
                let hidden = (&letter.value(&h) - &Rational::one()).abs().to_f64();
                let target = random.range(-18, -1);
                let size = if hidden > 0.0 { hidden.log10() } else { -300.0 };
                let mut constant = ten_to(target - size.round() as i64);
                if random.chance(1, 2) {
                    constant = -constant;
                }
                let mut letters = vec![ScalarLetter {
                    polynomial: letter,
                    inverted: random.chance(1, 3),
                    constant,
                }];
                if random.chance(1, 2) {
                    let a = &h * &dyadic(&mut random, 2, 50, 1);
                    letters.push(ScalarLetter::new(
                        Exact::root(&-a),
                        Rational::from((random.range(-3, 3), 4)),
                    ));
                }
                let label = format!("hidden k = {k}, h = {h}, kappa = 2^-{exponent}");
                (letters, h, label)
            }
            1 => {
                let mut periods = [8_u64, 12, 16, 20, 24, 32, 40, 60, 80];
                for i in (1..periods.len()).rev() {
                    periods.swap(i, random.range(0, i as i64) as usize);
                }
                let mut chosen = [periods[0], periods[1], periods[2]];
                chosen.sort_unstable();
                let c = Rational::from([2, 4, 8][random.range(0, 2) as usize]);
                let h = &c * &dyadic(&mut random, 6, 63, 256);
                let probe_letters = chosen
                    .iter()
                    .map(|&period| ScalarLetter::new(lacunary_letter(period, &c), Rational::one()))
                    .collect::<Vec<_>>();
                let (digits, guard) = settings_list[random.range(0, 4) as usize];
                let constructed = random.chance(3, 4);
                let constants = if constructed {
                    // The order of the kernel's first chart for these letters.
                    let probe = scalar_letters_flow(&probe_letters, &[])?;
                    let zero = vec![vec![Float::with_val(reference.bits, 0)]; 2];
                    let rows = vec![vec![reference.i(1)], vec![reference.zero()]];
                    let order = probe
                        .system()
                        .kernel()?
                        .transport(
                            &KernelRequest::new(
                                &point(&[("x", "0")]),
                                &point(&[("x", &format!("{h}"))]),
                                None,
                                &rows,
                                &zero,
                                600,
                            )
                            .with_complete_errors(true),
                            &truncation_options(digits, guard),
                            &RunContext::default(),
                        )
                        .map(|solution| solution.diagnostics.series_order)
                        .unwrap_or(40);
                    lacunary_constants(chosen, order as u64, &h, &c)
                } else {
                    chosen.map(|_| Rational::from((random.range(-9, 9), random.range(1, 9))))
                };
                let letters = chosen
                    .iter()
                    .zip(constants)
                    .map(|(&period, constant)| {
                        ScalarLetter::new(lacunary_letter(period, &c), constant)
                    })
                    .collect::<Vec<_>>();
                let label = format!(
                    "lacunary {chosen:?}, c = {c}, h = {h}, {}",
                    if constructed { "constructed" } else { "random" }
                );
                (letters, h, label)
            }
            2 => {
                let h = dyadic(&mut random, 4, 16, 8);
                if random.chance(1, 2) {
                    // A hidden part of high degree.
                    let k = random.range(40, 97) as usize;
                    let u = random.range(10, 100) as f64 / 100.0;
                    let exponent = ((k + 3) as f64 * (u * 10f64.log2() + h.to_f64().log2()))
                        .round()
                        .max(1.0) as u64;
                    let letter = hidden_letter(k, &half_to(exponent), &h);
                    let hidden = (&letter.value(&h) - &Rational::one()).abs().to_f64();
                    let size = if hidden > 0.0 { hidden.log10() } else { -300.0 };
                    let constant = ten_to(random.range(-16, -2) - size.round() as i64);
                    let label = format!("high degree k = {k}, h = {h}, kappa = 2^-{exponent}");
                    (vec![ScalarLetter::new(letter, constant)], h, label)
                } else {
                    // (x^2 - 2 a x + a^2 + b^2)^m: zeros of multiplicity m
                    // at a +- i b. At high multiplicities the recurrence of
                    // the logarithmic derivative amplifies its rounding by up
                    // to about k^(m-1) / (m-1)! at order k, which the letters'
                    // rounding estimate does not cover and the defect usually
                    // sees (m = 27 on [0, 5/8] is the documented exception,
                    // on the kernel before this test too): not a truncation.
                    let m = random.range(2, 6) as usize;
                    let a = &h * &dyadic(&mut random, -8, 24, 8);
                    let b = &h * &dyadic(&mut random, 2, 12, 8);
                    let quadratic = Exact(vec![
                        &(&a * &a) + &(&b * &b),
                        &Rational::from(-2) * &a,
                        Rational::one(),
                    ]);
                    let mut letter = Exact::constant(Rational::one());
                    for _ in 0..m {
                        letter = letter.times(&quadratic);
                    }
                    let constant = Rational::from((random.range(-9, 9), random.range(1, 4)));
                    let label = format!("clustered ({a} +- {b} i)^{m}, h = {h}");
                    (vec![ScalarLetter::new(letter, constant)], h, label)
                }
            }
            3 => {
                let h = dyadic(&mut random, 4, 16, 8);
                let gap = random.range(1, 10);
                let near = ScalarLetter::new(
                    Exact::root(&(&h + &ten_to(-gap))),
                    Rational::from((random.range(1, 5), 4)),
                );
                let other = if random.chance(1, 2) {
                    let k = random.range(8, 30) as usize;
                    let exponent = ((k + 3) as f64 * (1.0 + h.to_f64().log2()))
                        .round()
                        .max(1.0) as u64;
                    let letter = hidden_letter(k, &half_to(exponent), &h);
                    let hidden = (&letter.value(&h) - &Rational::one()).abs().to_f64();
                    let size = if hidden > 0.0 { hidden.log10() } else { -300.0 };
                    ScalarLetter::new(letter, ten_to(random.range(-12, -2) - size.round() as i64))
                } else {
                    let period = [8_u64, 16, 20, 40][random.range(0, 3) as usize];
                    ScalarLetter::new(
                        lacunary_letter(period, &(&h * &Rational::from(4))),
                        Rational::from((random.range(1, 9), 1)),
                    )
                };
                let label = format!("near singular 10^-{gap} beyond h = {h}");
                (vec![near, other], h, label)
            }
            _ => {
                // A root letter; 1 + h is the square of q.
                let q = [(3, 2), (2, 1), (5, 4), (7, 4), (5, 2)][random.range(0, 4) as usize];
                let q = Rational::from(q);
                let h = &(&q * &q) - &Rational::one();
                let k = random.range(8, 24) as usize;
                // derivative of kappa x^k (x - h/2)^2 (x - beta) sqrt(1 + x)
                // vanishing at h
                let inverse = &(&Rational::from(k as i64 + 4) / &h)
                    + &(&Rational::one() / &(&Rational::from(2) * &(&Rational::one() + &h)));
                let beta = &h + &inverse.inv();
                let middle = &h * &Rational::from((1, 2));
                let u = random.range(30, 200) as f64 / 100.0;
                let exponent = ((k + 3) as f64 * (u * 10f64.log2() + h.to_f64().log2()))
                    .round()
                    .max(1.0) as u64;
                let added = Exact::power(k)
                    .times(&Exact::root(&middle))
                    .times(&Exact::root(&middle))
                    .times(&Exact::root(&beta))
                    .scaled(&half_to(exponent));
                let hidden = (&added.value(&h) * &q).abs().to_f64();
                let size = if hidden > 0.0 { hidden.log10() } else { -300.0 };
                let constant = ten_to(random.range(-16, -2) - size.round() as i64);
                roots.push(("r", "1 + x"));
                sheets = Some(germ(&[("r", RootSheet::Principal)]));
                // The letter is 1 + added * r; its value at h is rational.
                let label = format!("root letter k = {k}, h = {h}, kappa = 2^-{exponent}");
                let letter = ScalarLetter {
                    polynomial: added,
                    inverted: false,
                    constant,
                };
                (vec![letter], h, label)
            }
        };
        let mut letters = letters;
        if family == 4 {
            // Constants and boundary values scaled by 10^+-40 to 10^+-250.
            let mut exponent = || {
                let sign = if random.chance(1, 2) { 1 } else { -1 };
                sign * random.range(40, 250)
            };
            boundary_scale = ten_to(exponent());
            let scale = ten_to(exponent());
            for letter in &mut letters {
                letter.constant = &letter.constant * &scale;
            }
        }
        // The system and the exact logarithm; the root letter of family 5 is
        // 1 + polynomial * r, with r = q at h.
        let (flow, lambda) = if family == 5 {
            let letter = &letters[0];
            let text = format!("1 + ({}) * r", letter.polynomial.text());
            let constant = format!("{}", letter.constant);
            let flow = scalar_flow(&["x"], &[(text.as_str(), constant.as_str())], &roots);
            let target = &Rational::one() + &x1;
            let q = [(3, 2), (2, 1), (5, 4), (7, 4), (5, 2)]
                .into_iter()
                .map(Rational::from)
                .find(|q| q * q == target)
                .expect("1 + h is a square");
            let value = &Rational::one() + &(&letter.polynomial.value(&x1) * &q);
            let lambda = reference.mul(
                &reference.rational(&letter.constant),
                &reference.log(&reference.rational(&value)),
            );
            (flow, lambda)
        } else {
            let flow = scalar_letters_flow(&letters, &roots);
            (flow, letters_logarithm(reference, &letters, &x0, &x1))
        };
        let flow = match flow {
            Ok(flow) => flow,
            Err(error) => {
                families[family].record(&label, Err(error));
                continue;
            }
        };
        let mut start = vec![reference.rational(&boundary_scale)];
        for _ in 1..orders {
            start.push(if random.chance(1, 2) {
                reference.zero()
            } else {
                reference.mul(
                    &reference.rational(&boundary_scale),
                    &reference.rational(&Rational::from((random.range(-9, 9), random.range(1, 9)))),
                )
            });
        }
        let expected = scalar_logarithm(reference, &lambda, &start);
        let count = 1 + usize::from(random.chance(1, 3));
        for _ in 0..count {
            let (digits, guard) = settings_list[random.range(0, 4) as usize];
            if only.is_some_and(|only| only != case) {
                continue;
            }
            let calls = scalar_calls(
                reference,
                &flow,
                &x0,
                &x1,
                sheets.clone(),
                &start,
                &expected,
                &truncation_options(digits, guard),
            )?;
            for (call, outcome) in ["kernel", "transport_from"].into_iter().zip(calls) {
                families[family].record(
                    &format!("case {case}: {label}, {orders} orders, {digits}/{guard}, {call}"),
                    outcome,
                );
            }
        }
    }
    let names = [
        "hidden at the tested points",
        "lacunary",
        "high degree",
        "near-singular segments",
        "tiny and huge magnitudes",
        "root letters",
    ];
    let mut wrong = Vec::new();
    for (name, counts) in names.iter().zip(&families) {
        println!(
            "{name}: {} transports, {} completed ({} in double-double, {} charts, {} rejected steps, orders up to {}), refused {:?}, {} wrong, largest true/reported {:.3e} ({})",
            counts.transports,
            counts.completed,
            counts.double_double,
            counts.steps,
            counts.rejected,
            counts.order,
            counts.refused,
            counts.wrong.len(),
            counts.worst,
            counts.worst_label
        );
        wrong.extend(counts.wrong.iter().cloned());
    }
    for line in wrong.iter().take(40) {
        println!("wrong: {line}");
    }
    assert!(wrong.is_empty(), "{} wrong results", wrong.len());
    Ok(())
}

/// `dY = eps sum_a M_a dlog(letter_a) Y` with constant matrices `M_a` in the
/// given variables, with registered roots.
fn matrix_flow(
    variables: &[&str],
    letters: &[&str],
    matrices: &[Vec<Vec<&str>>],
    roots: &[(&str, &str)],
) -> Result<RustFlow<CanonicalAlgebraicSystem>> {
    let matrices = matrices
        .iter()
        .map(|m| {
            m.iter()
                .map(|row| row.iter().map(|value| atom(value)).collect())
                .collect()
        })
        .collect::<Vec<Vec<Vec<Atom>>>>();
    let dimension = matrices[0].len();
    RustFlow::new_canonical(
        CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &variables.iter().map(|v| symbol(v)).collect::<Vec<_>>(),
            &letters.iter().map(|l| atom(l)).collect::<Vec<_>>(),
            &matrices,
            roots
                .iter()
                .map(|(root, radicand)| SquareRoot {
                    symbol: symbol(root),
                    radicand: atom(radicand),
                })
                .collect(),
        )?,
        &(0..dimension)
            .map(|i| atom(&format!("M{i}")))
            .collect::<Vec<_>>(),
        &Atom::one(),
        Prescription::PlusI0,
        "real segment; explicit root germ",
    )
}

/// The largest ratio of the true to the reported error over all
/// coefficients (epsilon order, then component), and whether one lies
/// outside its reported error.
fn rows_against_expected(
    p: Precision,
    values: &[Vec<ComplexFloat>],
    errors: &[Vec<Float>],
    expected: &[Vec<ComplexFloat>],
) -> (f64, bool) {
    let mut ratio = 0.0_f64;
    let mut wrong = false;
    for ((values, errors), expected) in values.iter().zip(errors).zip(expected) {
        for ((value, error), expected) in values.iter().zip(errors).zip(expected) {
            let difference = p.norm(&p.sub(value, expected));
            wrong |= difference > *error;
            ratio = ratio.max(error_quotient(p, &difference, error));
        }
    }
    (ratio, wrong)
}

/// [`scalar_calls`] for several components: `start` and `expected` are
/// indexed by epsilon order and then by component, and the boundary of
/// `transport_from` claims `claim` digits.
#[allow(clippy::too_many_arguments)]
fn rows_calls(
    reference: Precision,
    flow: &RustFlow<CanonicalAlgebraicSystem>,
    from: &BTreeMap<Symbol, Atom>,
    to: &BTreeMap<Symbol, Atom>,
    sheets: Option<RootGerm>,
    start: &[Vec<ComplexFloat>],
    expected: &[Vec<ComplexFloat>],
    settings: &FlowOptions,
    claim: u32,
) -> Result<[std::result::Result<Checked, Error>; 2]> {
    let kernel = flow.system().kernel()?;
    let rows = start
        .iter()
        .map(|row| row.iter().map(|value| reference.round(value)).collect())
        .collect::<Vec<Vec<_>>>();
    let zero_errors = start
        .iter()
        .map(|row| vec![Float::with_val(reference.bits, 0); row.len()])
        .collect::<Vec<_>>();
    let direct = kernel
        .transport(
            &KernelRequest::new(from, to, sheets.as_ref(), &rows, &zero_errors, 600)
                .with_complete_errors(true),
            settings,
            &RunContext::default(),
        )
        .map(|solution| {
            let (ratio, wrong) = rows_against_expected(
                reference,
                &solution.coefficients,
                &solution.errors,
                expected,
            );
            let digits = solution.verified_digits;
            Checked {
                ratio,
                wrong: wrong || !digits_hold(reference, &solution.coefficients, expected, digits),
                bits: solution.working_bits,
                steps: solution.diagnostics.steps,
                rejected: solution.diagnostics.rejected_steps,
                order: solution.diagnostics.series_order,
            }
        });
    let point = CachedPoint::Exact(from.clone());
    let seed = CachedBoundary {
        identity: flow.identity().clone(),
        point: match sheets.clone() {
            Some(sheets) => point.with_root_germ(sheets)?,
            None => point,
        },
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, start.len() as i32 - 1)?,
        coefficients: rows,
        accuracy: BoundaryAccuracy::supplied(
            claim,
            reference.bits,
            zero_errors,
            "supplied test boundary",
        )?,
    };
    let through_flow = flow
        .transport_from(
            &seed,
            to,
            sheets.as_ref(),
            EpsilonRange::new(0, start.len() as i32 - 1)?,
            settings,
            &RunContext::default(),
        )
        .map(|result| {
            let errors = result.boundary.accuracy.comparison_errors();
            let (ratio, wrong) =
                rows_against_expected(reference, &result.boundary.coefficients, errors, expected);
            let digits = result.boundary.accuracy.verified_digits();
            let diagnostics = result.diagnostics.unwrap_or_default();
            Checked {
                ratio,
                wrong: wrong
                    || !digits_hold(reference, &result.boundary.coefficients, expected, digits),
                bits: diagnostics.working_bits,
                steps: diagnostics.steps,
                rejected: diagnostics.rejected_steps,
                order: diagnostics.series_order,
            }
        });
    Ok([direct, through_flow])
}

/// Both calls of [`rows_calls`] or [`scalar_calls`] completed within their
/// reported errors; their outcomes are printed.
fn both_covered(label: &str, calls: [std::result::Result<Checked, Error>; 2]) -> [Checked; 2] {
    let [direct, through_flow] = calls;
    let check = |call: &str, outcome: std::result::Result<Checked, Error>| {
        let label = format!("{label}, {call}");
        let checked = outcome.unwrap_or_else(|error| panic!("{label}: {error}"));
        println!("{label}: {checked:?}");
        assert!(!checked.wrong, "{label}: {checked:?}");
        checked
    };
    [
        check("CanonicalKernel::transport", direct),
        check("transport_from", through_flow),
    ]
}

/// Each call of [`rows_calls`] or [`scalar_calls`] was refused or completed
/// within its reported errors; the outcomes are printed.
fn covered_or_refused(label: &str, calls: [std::result::Result<Checked, Error>; 2]) {
    for (call, outcome) in ["CanonicalKernel::transport", "transport_from"]
        .into_iter()
        .zip(calls)
    {
        let label = format!("{label}, {call}");
        match outcome {
            Ok(checked) => {
                println!("{label}: {checked:?}");
                assert!(!checked.wrong, "{label}: {checked:?}");
            }
            Err(error) => println!("{label}: refused: {error}"),
        }
    }
}

/// The principal sheet of every named root.
fn principal(roots: &[&str]) -> RootGerm {
    germ(
        &roots
            .iter()
            .map(|root| (*root, RootSheet::Principal))
            .collect::<Vec<_>>(),
    )
}

/// `p(m) = m^40 (2 m - 1)^2 (44 m - 45)` and `int_0^1 p(m) / (9 + m) dm`,
/// from the exact quotient of `p` by `m + 9` and its remainder `p(-9)`.
fn hidden_chain_integral(p: Precision) -> ComplexFloat {
    let quadratic = Exact(vec![Rational::one(), Rational::from(-4), Rational::from(4)]);
    let polynomial = Exact::power(40)
        .times(&quadratic)
        .times(&Exact(vec![Rational::from(-45), Rational::from(44)]));
    // Synthetic division by m + 9: p = (m + 9) q + p(-9).
    let n = polynomial.0.len() - 1;
    let mut quotient = vec![Rational::zero(); n];
    let mut carry = Rational::zero();
    for k in (1..=n).rev() {
        let value = &polynomial.0[k] + &carry;
        carry = &value * &Rational::from(-9);
        quotient[k - 1] = value;
    }
    let remainder = &polynomial.0[0] + &carry;
    assert_eq!(remainder, polynomial.value(&Rational::from(-9)));
    let integral = quotient
        .iter()
        .enumerate()
        .fold(Rational::zero(), |sum, (k, c)| {
            &sum + &(c / &Rational::from(k as i64 + 1))
        });
    p.add(
        &p.rational(&integral),
        &p.mul(
            &p.rational(&remainder),
            &p.log(&p.rational(&Rational::from((10, 9)))),
        ),
    )
}

#[test]
fn tail_coefficients_below_the_double_double_range_are_not_lost() -> Result<()> {
    // Astra's first finding on PR #37 and B1 of its independent
    // verification: the coefficients of a root-free letter beyond the series
    // order, which bound its tail, were rounded without the double-double
    // domain test. With h = 2^-28 and m = x / h, the letter
    // L1 = 1 + x^40 (2 m - 1)^2 (44 m - 45) on [0, h] adds 2^-1120 p(m) to
    // one: in double-double arithmetic its coefficients beyond the order
    // vanished, the letter looked constant, and the chain
    // A -> B -> C with the constants 2^399 (L1 for B <- A, L2 = 9 + m for
    // C <- B) and A^(0) = 2^398 returned C^(2) = 0 +- 0 with 25 verified
    // digits at 16 + 4 against 2^76 int_0^1 p(m) / (9 + m) dm = -3.281893e20.
    // The coefficients now restart the transport in MPFR arithmetic, where
    // the remainder of the tail is formed from the quotients scaled to one:
    // with the binary64 underflow slack in their place, 2^1196 of
    // constants and boundary turned it into an estimate of 1.4e29, and the
    // run at 30 + 30 that main completes was refused (the verification's
    // m4).
    let reference = Precision { bits: 2048 };
    let flow = matrix_flow(
        &["x"],
        &["1 + x^40*(2*x*2^28 - 1)^2*(44*x*2^28 - 45)", "9 + x*2^28"],
        &[
            vec![
                vec!["0", "0", "0"],
                vec!["2^399", "0", "0"],
                vec!["0", "0", "0"],
            ],
            vec![
                vec!["0", "0", "0"],
                vec!["0", "0", "0"],
                vec!["0", "2^399", "0"],
            ],
        ],
        &[],
    )?;
    let zero = reference.zero();
    let a = reference.powi(&reference.i(2), 398);
    // B^(1)(h) = 2^797 log(1 - 2^-1120); C^(2)(h) = 2^1196 int log(L1) dlog(L2),
    // whose terms beyond the first in log(1 + u) are 2^-1114 smaller.
    let b = reference.mul(
        &reference.powi(&reference.i(2), 797),
        &reference.log(&reference.sub(&reference.i(1), &reference.rational(&half_to(1120)))),
    );
    let c = reference.mul(
        &reference.powi(&reference.i(2), 76),
        &hidden_chain_integral(reference),
    );
    let recorded = reference.parse("-3.281893e20", "0")?;
    assert!(within(
        reference,
        &c,
        &recorded,
        &Float::with_val(reference.bits, 1e15)
    ));
    let start = vec![
        vec![a.clone(), zero.clone(), zero.clone()],
        vec![zero.clone(); 3],
        vec![zero.clone(); 3],
    ];
    let expected = vec![
        vec![a, zero.clone(), zero.clone()],
        vec![zero.clone(), b, zero.clone()],
        vec![zero.clone(), zero, c],
    ];
    let (from, to) = (point(&[("x", "0")]), point(&[("x", "1/2^28")]));
    // Below 30 + 30 the bound of B's truncation, multiplied by 2^399 in C,
    // misses the requested digits: those transports are refused. The source
    // of `transport_from` claims 300 digits, whose floor, carried by the
    // constants, leaves 30.
    for (digits, guard) in [(16, 4), (16, 8), (30, 10), (30, 30)] {
        let calls = rows_calls(
            reference,
            &flow,
            &from,
            &to,
            None,
            &start,
            &expected,
            &truncation_options(digits, guard),
            300,
        )?;
        let label = format!("hidden chain, {digits}/{guard}");
        if (digits, guard) == (30, 30) {
            for checked in both_covered(&label, calls) {
                assert!(checked.bits > 106, "{checked:?}");
            }
        } else {
            covered_or_refused(&label, calls);
        }
    }
    // The verification's scalar form: L = 1 + x^40 (2^31 x - 1)^2
    // (44 2^30 x - 45) on [0, 2^-30], whose value at the end is 1 - 2^-1200,
    // with the constant and the boundary value 10^120, and with both one.
    let middle = half_to(31);
    let end = &half_to(30) * &Rational::from((45, 44));
    let letter = Exact::constant(Rational::one()).plus(
        &Exact::power(40)
            .times(&Exact::root(&middle))
            .times(&Exact::root(&middle))
            .times(&Exact::root(&end))
            .scaled(&Rational::from(2).pow(62))
            .scaled(&Rational::from(44 * (1_i64 << 30))),
    );
    assert_eq!(
        letter.value(&half_to(30)),
        &Rational::one() - &half_to(1200)
    );
    for scale in [120, 0] {
        let letters = [ScalarLetter::new(letter.clone(), ten_to(scale))];
        let flow = scalar_letters_flow(&letters, &[])?;
        let (x0, x1) = (Rational::zero(), half_to(30));
        let lambda = letters_logarithm(reference, &letters, &x0, &x1);
        let start = [reference.rational(&ten_to(scale)), reference.zero()];
        let expected = scalar_logarithm(reference, &lambda, &start);
        for (digits, guard) in [(16, 4), (16, 8)] {
            let calls = scalar_calls(
                reference,
                &flow,
                &x0,
                &x1,
                None,
                &start,
                &expected,
                &truncation_options(digits, guard),
            )?;
            covered_or_refused(
                &format!("hidden on [0, 2^-30], 10^{scale}, {digits}/{guard}"),
                calls,
            );
        }
    }
    Ok(())
}

/// `sqrt(value)` on the principal branch.
fn principal_sqrt(p: Precision, value: &ComplexFloat) -> ComplexFloat {
    p.pow(value, &p.rational(&Rational::from((1, 2))))
}

#[test]
fn varying_roots_are_expanded_beyond_their_order_of_vanishing() -> Result<()> {
    // Astra's second finding on PR #37: with r^2 = 1 + 2^-95 x^36
    // (2 x - 1)^2 (40 x - 41) on the principal sheet over [0, 1], the letter
    // L = 1 + (r - 1)^2 differs from one by about (r^2 - 1)^2 / 4, from the
    // degree 72 on, and its derivative vanishes at both points where the
    // defect is tested. Expanded to the chart's order 64 at 30 + 10, the
    // part showed only zeros: Y_1 = 0 with 79 verified digits, reported
    // 4.59e-82, against 10^55 log(L(1)) = 0.00159309191. With the exponents
    // 22 and 62, the factor 26 x - 27 and Y_0 = 10^28 the same happened at
    // 16 + 4. The norm of L - L(0) bounds its order of vanishing by twice
    // the degree of r^2 (78 and 50), and the part is expanded beyond it.
    let reference = Precision { bits: 2048 };
    for (k, e, factor, boundary, digits, guard) in [
        (36, 95, "(40*x - 41)", 55, 30, 10),
        (22, 62, "(26*x - 27)", 28, 16, 4),
    ] {
        let radicand = format!("1 + x^{k}*(2*x - 1)^2*{factor}/2^{e}");
        let flow = scalar_flow(&["x"], &[("1 + (r - 1)^2", "1")], &[("r", &radicand)])?;
        // L(0) = 1, and r(1) = sqrt(1 - 2^-e) on the principal sheet.
        let root = principal_sqrt(
            reference,
            &reference.sub(&reference.i(1), &reference.rational(&half_to(e))),
        );
        let shifted = reference.sub(&root, &reference.i(1));
        let lambda =
            reference.log(&reference.add(&reference.i(1), &reference.mul(&shifted, &shifted)));
        let start = [reference.rational(&ten_to(boundary)), reference.zero()];
        let expected = scalar_logarithm(reference, &lambda, &start);
        if k == 36 {
            let recorded = reference.parse("0.00159309191", "0")?;
            assert!(within(
                reference,
                &expected[1],
                &recorded,
                &Float::with_val(reference.bits, 1e-11)
            ));
        }
        let calls = scalar_calls(
            reference,
            &flow,
            &Rational::zero(),
            &Rational::one(),
            Some(principal(&["r"])),
            &start,
            &expected,
            &truncation_options(digits, guard),
        )?;
        both_covered(
            &format!("1 + (r - 1)^2 with x^{k} / 2^{e}, {digits}/{guard}"),
            calls,
        );
    }
    Ok(())
}

#[test]
fn constant_roots_written_as_quotients_give_polynomial_letters() -> Result<()> {
    // Astra's fourth finding: along z = 0 the radicand (5 + x)/(5 + x + z)
    // is the constant one, which the lengths of its restrictions did not
    // show, so 5 + (1 + x) r took the estimated tail of a letter with a
    // varying root; its endpoint, log(7/6), was right. The exact ratio of
    // the restrictions now makes it a polynomial of degree one there (the
    // unit test `letter_parts_take_their_shapes_from_their_restricted_factors`
    // asserts the shape). Along x = z the root varies.
    let reference = Precision { bits: 704 };
    let flow = scalar_flow(
        &["x", "z"],
        &[("5 + (1 + x)*r", "1")],
        &[("r", "(5 + x)/(5 + x + z)")],
    )?;
    let six_sevenths = principal_sqrt(reference, &reference.rational(&Rational::from((6, 7))));
    for (to, lambda) in [
        (
            [("x", "1"), ("z", "0")],
            reference.log(&reference.rational(&Rational::from((7, 6)))),
        ),
        (
            [("x", "1"), ("z", "1")],
            reference.log(&reference.div(
                &reference.add(
                    &reference.i(5),
                    &reference.mul(&reference.i(2), &six_sevenths),
                ),
                &reference.i(6),
            )),
        ),
    ] {
        let start = [reference.i(1), reference.zero()];
        let expected = scalar_logarithm(reference, &lambda, &start);
        for (digits, guard) in [(16, 4), (30, 10)] {
            let calls = rows_calls(
                reference,
                &flow,
                &point(&[("x", "0"), ("z", "0")]),
                &point(&to),
                Some(principal(&["r"])),
                &start
                    .iter()
                    .map(|value| vec![value.clone()])
                    .collect::<Vec<_>>(),
                &expected
                    .iter()
                    .map(|value| vec![value.clone()])
                    .collect::<Vec<_>>(),
                &truncation_options(digits, guard),
                60,
            )?;
            both_covered(&format!("5 + (1 + x) r to {to:?}, {digits}/{guard}"), calls);
        }
    }
    Ok(())
}

#[test]
fn stationary_variables_do_not_lengthen_the_expansion_of_a_root() -> Result<()> {
    // Astra's fifth finding: L = 2 + (1 + z^4096) r with r^2 = 1 + x/4, from
    // (0, 0) to (1, 0) at 16 + 4 with a unit boundary. The first version of
    // this PR expanded the root to the total degree of the letter, 4096 in
    // z, which does not move: one step of order 38, 31.0 million
    // instructions on main and 3.05 billion with it. The lengths now come
    // from the restricted factors (asserted by the unit test
    // `letter_parts_take_their_shapes_from_their_restricted_factors`).
    let reference = Precision { bits: 704 };
    let flow = scalar_flow(
        &["x", "z"],
        &[("2 + (1 + z^4096)*r", "1")],
        &[("r", "1 + x/4")],
    )?;
    let root = principal_sqrt(reference, &reference.rational(&Rational::from((5, 4))));
    let lambda =
        reference.log(&reference.div(&reference.add(&reference.i(2), &root), &reference.i(3)));
    let start = [reference.i(1), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    for (digits, guard) in [(16, 4), (30, 10)] {
        let started = std::time::Instant::now();
        let calls = rows_calls(
            reference,
            &flow,
            &point(&[("x", "0"), ("z", "0")]),
            &point(&[("x", "1"), ("z", "0")]),
            Some(principal(&["r"])),
            &start
                .iter()
                .map(|value| vec![value.clone()])
                .collect::<Vec<_>>(),
            &expected
                .iter()
                .map(|value| vec![value.clone()])
                .collect::<Vec<_>>(),
            &truncation_options(digits, guard),
            60,
        )?;
        for checked in both_covered(&format!("2 + (1 + z^4096) r, {digits}/{guard}"), calls) {
            assert_eq!(checked.steps, 1, "{checked:?}");
        }
        println!("{digits}/{guard}: {:.2} s", started.elapsed().as_secs_f64());
    }
    Ok(())
}

/// Number of cases of
/// `adversarial_root_and_range_sweep_stays_within_reported_errors`, 25
/// unless `RUSTFLOW_ROOT_SWEEP_CASES` is set.
fn root_sweep_cases() -> usize {
    std::env::var("RUSTFLOW_ROOT_SWEEP_CASES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(25)
}

/// `log10 |value|` of a nonzero number, also beyond the binary64 range.
fn decimal_exponent(p: Precision, value: &ComplexFloat) -> f64 {
    let modulus = p.norm(value);
    let (mantissa, exponent) = (
        modulus.to_f64(),
        modulus.as_raw().get_exp().map_or(0, i64::from),
    );
    if mantissa.is_normal() {
        mantissa.log10()
    } else {
        // `modulus = m 2^exponent` with `m` in [1/2, 1).
        exponent as f64 * 2f64.log10()
    }
}

#[test]
fn adversarial_root_and_range_sweep_stays_within_reported_errors() -> Result<()> {
    // The families of the reviews of PR #37 (Astra, the independent
    // verification and Gemini), randomized with a fixed seed. Every case is
    // transported through both entry points and compared with its exact value
    // at 2,048 bits:
    //   0. letters 1 + x^k (2 x / h - 1)^2 (c x / h - c - 1) on [0, h],
    //      h = 2^-a with a from 20 to 34 and k from 24 to 48: the added part,
    //      -2^-ak at the end, lies below the binary64 range, and constants
    //      and boundary values, in the double-double domain or beyond it,
    //      bring the result to 10^-18 to 10^2;
    //   1. letters 1 + beta (r - 1)^n, n = 2 or 3, with r^2 = 1 + 2^-e x^k
    //      (2 x - 1)^2 ((k + 4) x - k - 5): the logarithmic derivative
    //      vanishes to the order n k - 1 at zero and at the middle and the end
    //      of [0, 1];
    //   2. letters 1 + ((P + 10) - P x) r^P / 2^e with r^2 = 1 + x/4 and even
    //      or odd powers P from 8 to 64, whose derivative vanishes at one;
    //   3. letters c0 + (c1 + x) r with r^2 = (a + x)/(a + x + z), along z = 0,
    //      where the root is constant, and along segments where z moves;
    //   4. letters 3 + (1 + z^K) r with r^2 = 1 + x/4 along a constant z, K
    //      from 64 to 1024;
    //   5. letters y (2^a + x^k (x - 1/2)^2 (x - (k + 5)/(k + 4))) along
    //      y = 2^-(a + b), a from 600 to 900 and b from 350 to 410: a value in or
    //      below the double-double domain and the rest of the letter far below
    //      the binary64 range;
    //   6. the chain of Gemini's second finding (see `underflow_chain`) with
    //      the exponents p, p + 4, p + 8 from 72, s = 2^960 to 2^1010 and
    //      constants down to 2^-680, at 40 + 10 digits;
    //   7. letters 1 - r^(2q) with r^2 = 1/(4 - x), three exponents q from 8
    //      to 40, and constants that make the connection's remainder beyond
    //      the order 8, 12 or 16 vanish at 47/128 and 47/64 (see
    //      `rational_root_flow`);
    //   8. constants 2^m beyond the binary64 range, m from 1030 to 1300, with
    //      letters 2^a + 2048 x (x - 1/16)(x - 1/32) whose logarithmic
    //      derivative they lift to at most 2^1000.
    // And, from the second round of Astra's review, with a seed of their own:
    //   9. singular points b = 2^-e from the path, e from 20 to 300: the
    //      letters (x - a + i b)/(x - a - i b) with a next to the end,
    //      (x - a)^2 + b^2 with a inside, x - 1 - b and the cubic
    //      (x - 1)(x^2 + 1) - 2 b;
    //  10. nearly lacunary root letters r, r^3 and 2 + r with
    //      r^2 = 1 + 2^-e x + (x/c)^q, e from 10 to 200;
    //  11. letters c0 + (z x^k + w) r along z = 0 and c0 + ((x - z) x^k + w) r
    //      along x = z, with w = 0 or 1 and r^2 = 1 + x/b: groups that vanish
    //      along the path;
    //  12. radicands ((b + x) p(x) + z)/(b + x) along z = 0, polynomials there,
    //      with p = 1 + 2^-e x + (x/c)^q, e from 10 to 200, in the letters r^2,
    //      r and 2 + r;
    //  13. letters 1 + r (y^a x^j + y^b x^K) with r^2 = 4 y along y = 1/4,
    //      polynomials with a constant root of degree K from 16 to 64.
    // Two or three epsilon orders, settings from double-double 16 + 4 to
    // MPFR 50 + 10. More cases: RUSTFLOW_ROOT_SWEEP_CASES=500 cargo test
    // --release --test canonical_kernel adversarial_root -- --nocapture;
    // RUSTFLOW_ROOT_SWEEP_CASE=<n> transports case n alone, and
    // RUSTFLOW_TRUNCATION_VERBOSE prints every outcome.
    let reference = Precision { bits: 2048 };
    let mut random = SplitMix(0x2e7e_a57a_5eed_0037);
    let cases = root_sweep_cases();
    let only = std::env::var("RUSTFLOW_ROOT_SWEEP_CASE")
        .ok()
        .and_then(|value| value.parse::<usize>().ok());
    let mut families: [SweepCounts; 14] = Default::default();
    let settings_list = [(16, 4), (16, 8), (20, 6), (30, 10), (50, 10)];
    let at = |x: &Rational| point(&[("x", &format!("{x}"))]);
    let five_fourths = principal_sqrt(reference, &reference.rational(&Rational::from((5, 4))));
    for case in 0..cases {
        let family = case % 9;
        let orders = random.range(2, 3) as usize;
        let target = random.range(-18, 2);
        if family == 6 {
            let p = random.range(72, 84) as u64;
            let top = random.range(960, 1010);
            let scale = random.range(600, 680) as u64;
            if only.is_some_and(|only| only != case) {
                continue;
            }
            let (flow, start, expected) =
                underflow_chain(reference, [p, p + 4, p + 8], top, scale)?;
            let settings = FlowOptions {
                digits: 40,
                guard_digits: 10,
                arithmetic_guard_digits: 320,
                series_order: 90,
                ..Default::default()
            };
            let calls = rows_calls(
                reference,
                &flow,
                &at(&Rational::zero()),
                &at(&Rational::from((1, 2))),
                None,
                &start,
                &expected,
                &settings,
                120,
            )?;
            for (call, outcome) in ["kernel", "transport_from"].into_iter().zip(calls) {
                families[family].record(
                    &format!("case {case}: chain p = {p}, s = 2^{top}, 2^-{scale}, 40/10, {call}"),
                    outcome,
                );
            }
            continue;
        }
        // The flow, the ends of the segment, the sheets, the exact logarithm
        // of the connection along it (constants included) and a label; the
        // boundary value follows from `target`.
        let (flow, from, to, sheets, lambda, label) = match family {
            0 => {
                let a = random.range(20, 34);
                let k = random.range(24, 48) as usize;
                let c = random.range(2, 50);
                let h = half_to(a as u64);
                let middle = &h * &Rational::from((1, 2));
                let end = &h * &Rational::from((c + 1, c));
                let factor = &Rational::from(4 * c) / &h.pow(3);
                let letter = Exact::constant(Rational::one()).plus(
                    &Exact::power(k)
                        .times(&Exact::root(&middle))
                        .times(&Exact::root(&middle))
                        .times(&Exact::root(&end))
                        .scaled(&factor),
                );
                assert_eq!(letter.value(&h), &Rational::one() - &h.pow(k as u64));
                // Half of the scale goes into the constant.
                let hidden = (a * k as i64) as f64 * 2f64.log10();
                let mut constant = ten_to(((target as f64 + hidden) / 2.0).round() as i64);
                if random.chance(1, 2) {
                    constant = -constant;
                }
                let letters = [ScalarLetter {
                    polynomial: letter,
                    inverted: random.chance(1, 3),
                    constant,
                }];
                let flow = scalar_letters_flow(&letters, &[])?;
                let lambda = letters_logarithm(reference, &letters, &Rational::zero(), &h);
                let label = format!("hidden on [0, 2^-{a}], k = {k}, c = {c}");
                (flow, at(&Rational::zero()), at(&h), None, lambda, label)
            }
            1 => {
                let k = random.range(4, 30);
                let e = random.range(20, 120) as u64;
                let beta = Rational::from((random.range(1, 8), random.range(1, 4)));
                let power = random.range(2, 3);
                let radicand = format!("1 + x^{k}*(2*x - 1)^2*({}*x - {})/2^{e}", k + 4, k + 5);
                let letter = format!("1 + ({beta})*(r - 1)^{power}");
                let flow = scalar_flow(&["x"], &[(&letter, "1")], &[("r", &radicand)])?;
                let root = principal_sqrt(
                    reference,
                    &reference.sub(&reference.i(1), &reference.rational(&half_to(e))),
                );
                let shifted = reference.sub(&root, &reference.i(1));
                let lambda = reference.log(&reference.add(
                    &reference.i(1),
                    &reference.mul(&reference.rational(&beta), &reference.powi(&shifted, power)),
                ));
                let label = format!("1 + {beta} (r - 1)^{power}, x^{k} / 2^{e}");
                let sheets = Some(principal(&["r"]));
                (
                    flow,
                    at(&Rational::zero()),
                    at(&Rational::one()),
                    sheets,
                    lambda,
                    label,
                )
            }
            2 => {
                let power = random.range(8, 64);
                let e = (power / 2 + random.range(4, 16)) as u64;
                let letter = format!("1 + ({} - {power}*x)*r^{power}/2^{e}", power + 10);
                let flow = scalar_flow(&["x"], &[(&letter, "1")], &[("r", "1 + x/4")])?;
                let kappa = reference.rational(&half_to(e));
                let end = reference.add(
                    &reference.i(1),
                    &reference.mul(
                        &reference.mul(&kappa, &reference.i(10)),
                        &reference.powi(&five_fourths, power),
                    ),
                );
                let start = reference.add(
                    &reference.i(1),
                    &reference.mul(&kappa, &reference.i(power + 10)),
                );
                let lambda = reference.log(&reference.div(&end, &start));
                let label = format!("r^{power} / 2^{e}");
                let sheets = Some(principal(&["r"]));
                (
                    flow,
                    at(&Rational::zero()),
                    at(&Rational::one()),
                    sheets,
                    lambda,
                    label,
                )
            }
            3 => {
                let a = random.range(2, 9);
                let (c0, c1) = (random.range(1, 9), random.range(1, 9));
                let letter = format!("{c0} + ({c1} + x)*r");
                let radicand = format!("({a} + x)/({a} + x + z)");
                let flow = scalar_flow(&["x", "z"], &[(&letter, "1")], &[("r", &radicand)])?;
                let (z0, z1) = if random.chance(1, 2) {
                    (0, 0)
                } else {
                    (random.range(0, 2), random.range(0, 2))
                };
                let (z0, z1) = (Rational::from((z0, 2)), Rational::from((z1, 2)));
                let root = |x: i64, z: &Rational| {
                    let x = Rational::from(x);
                    let a = &Rational::from(a) + &x;
                    principal_sqrt(reference, &reference.rational(&(&a / &(&a + z))))
                };
                let value = |x: i64, z: &Rational| {
                    reference.add(
                        &reference.i(c0),
                        &reference.mul(&reference.i(c1 + x), &root(x, z)),
                    )
                };
                let lambda = reference.log(&reference.div(&value(1, &z1), &value(0, &z0)));
                let label = format!("{letter}, r^2 = {radicand}, z from {z0} to {z1}");
                (
                    flow,
                    point(&[("x", "0"), ("z", &format!("{z0}"))]),
                    point(&[("x", "1"), ("z", &format!("{z1}"))]),
                    Some(principal(&["r"])),
                    lambda,
                    label,
                )
            }
            5 => {
                let k = random.range(8, 24);
                let a = random.range(600, 900) as u64;
                let b = random.range(350, 410) as u64;
                let letter = format!("y*(2^{a} + x^{k}*(x - 1/2)^2*(x - {}/{}))", k + 5, k + 4);
                // L(1) / L(0) = 1 - 2^-a / (4 (k + 4)).
                let ratio = &Rational::one() - &(&half_to(a) / &Rational::from(4 * (k + 4)));
                let hidden = a as f64 * 2f64.log10() + ((4 * (k + 4)) as f64).log10();
                let mut constant = ten_to(((target as f64 + hidden) / 2.0).round() as i64);
                if random.chance(1, 2) {
                    constant = -constant;
                }
                let flow = scalar_flow(&["x", "y"], &[(&letter, &format!("{constant}"))], &[])?;
                let lambda = reference.mul(
                    &reference.rational(&constant),
                    &reference.log(&reference.rational(&ratio)),
                );
                let y = format!("{}", half_to(a + b));
                let label = format!("y-scaled, k = {k}, 2^{a}, y = 2^-{}", a + b);
                (
                    flow,
                    point(&[("x", "0"), ("y", &y)]),
                    point(&[("x", "1"), ("y", &y)]),
                    None,
                    lambda,
                    label,
                )
            }
            7 => {
                let first = random.range(8, 24) as u64;
                let second = first + random.range(1, 8) as u64;
                let third = second + random.range(1, 8) as u64;
                let order = [8, 12, 16][random.range(0, 2) as usize];
                let end = Rational::from((47, 64));
                let sign = if random.chance(1, 2) { -1.0 } else { 1.0 };
                let (flow, lambda) = rational_root_flow(
                    reference,
                    [first, second, third],
                    order,
                    &Rational::from((47, 128)),
                    &end,
                    sign * 10f64.powi(target as i32),
                )?;
                let label = format!("1 - r^(2q), q = {first}, {second}, {third}, order {order}");
                let sheets = Some(principal(&["r"]));
                (flow, at(&Rational::zero()), at(&end), sheets, lambda, label)
            }
            8 => {
                let a = random.range(100, 300);
                let m = random.range(1030, 1300).min(a + 980);
                let letter = format!("2^{a} + 2048*x*(x - 1/16)*(x - 1/32)");
                let flow = scalar_flow(&["x"], &[(&letter, &format!("2^{m}"))], &[])?;
                // L(1/8) / L(0) = 1 + (3/2) 2^-a.
                let ratio = &Rational::one() + &(&Rational::from((3, 2)) * &half_to(a as u64));
                let lambda = reference.mul(
                    &reference.powi(&reference.i(2), m),
                    &reference.log(&reference.rational(&ratio)),
                );
                let label = format!("constant 2^{m}, letter 2^{a} + ...");
                let end = Rational::from((1, 8));
                (flow, at(&Rational::zero()), at(&end), None, lambda, label)
            }
            _ => {
                let power = random.range(64, 1024) as u64;
                let z = [(0, 1), (1, 2), (1, 1), (-1, 1), (3, 4)][random.range(0, 4) as usize];
                let z = Rational::from(z);
                let letter = format!("3 + (1 + z^{power})*r");
                let flow = scalar_flow(&["x", "z"], &[(&letter, "1")], &[("r", "1 + x/4")])?;
                let factor = reference.rational(&(&Rational::one() + &z.pow(power)));
                let end = reference.add(&reference.i(3), &reference.mul(&factor, &five_fourths));
                let start = reference.add(&reference.i(3), &factor);
                let lambda = reference.log(&reference.div(&end, &start));
                let label = format!("3 + (1 + z^{power}) r along z = {z}");
                let z = format!("{z}");
                (
                    flow,
                    point(&[("x", "0"), ("z", &z)]),
                    point(&[("x", "1"), ("z", &z)]),
                    Some(principal(&["r"])),
                    lambda,
                    label,
                )
            }
        };
        // A boundary value that brings the first order to about 10^target.
        let boundary = if family == 8 {
            // A boundary of one: the logarithm itself is up to 2^1000, and a
            // boundary that brought it to 10^target would lie below 10^-280.
            reference.i(1)
        } else if family == 0 || lambda == reference.zero() {
            let scale = if family == 0 {
                let hidden = decimal_exponent(reference, &lambda);
                (target as f64 - hidden).round() as i64
            } else {
                0
            };
            reference.rational(&ten_to(scale))
        } else {
            let size = decimal_exponent(reference, &lambda);
            reference.rational(&ten_to((target as f64 - size).round() as i64))
        };
        let mut start = vec![boundary];
        start.resize(orders, reference.zero());
        let expected = scalar_logarithm(reference, &lambda, &start);
        let rows = |values: &[ComplexFloat]| {
            values
                .iter()
                .map(|value| vec![value.clone()])
                .collect::<Vec<_>>()
        };
        let count = 1 + usize::from(random.chance(1, 3));
        for _ in 0..count {
            let (digits, guard) = settings_list[random.range(0, 4) as usize];
            if only.is_some_and(|only| only != case) {
                continue;
            }
            let calls = rows_calls(
                reference,
                &flow,
                &from,
                &to,
                sheets.clone(),
                &rows(&start),
                &rows(&expected),
                &truncation_options(digits, guard),
                60,
            )?;
            for (call, outcome) in ["kernel", "transport_from"].into_iter().zip(calls) {
                families[family].record(
                    &format!("case {case}: {label}, {orders} orders, {digits}/{guard}, {call}"),
                    outcome,
                );
            }
        }
    }
    // The families of the second round of reviews, with a seed of their own,
    // so that the cases above stay those of the first round.
    let mut random = SplitMix(0x2e7e_a57a_5eed_0038);
    let p_at_one = |e: u64, c: i64, q: u64| {
        // p(1) = 1 + 2^-e + c^-q.
        &(&Rational::one() + &half_to(e)) + &Rational::from(c).pow(q).inv()
    };
    for round in 0..cases {
        let case = cases + round;
        let family = 9 + round % 5;
        let orders = random.range(2, 3) as usize;
        let target = random.range(-18, 2);
        let mut max_steps = 1000;
        let (flow, from, to, sheets, lambda, label) = match family {
            9 => {
                let e = random.range(20, 300) as u64;
                let b = half_to(e);
                let constant = Rational::from((random.range(1, 9), random.range(1, 8)));
                let shape = random.range(0, 3);
                let (letter, lambda) = match shape {
                    0 | 1 => {
                        // a next to the end or inside the segment.
                        let a = if shape == 0 {
                            &Rational::one()
                                - &(&Rational::from(random.range(1, 40)) * &half_to(e - 4))
                        } else {
                            Rational::from((random.range(1, 15), 16))
                        };
                        let (re, im) = (reference.rational(&a), reference.rational(&b));
                        let lambda = if shape == 0 {
                            // (x - a + i b)/(x - a - i b): the principal
                            // logarithms of both parts are continuous along
                            // the path, in the upper and the lower half-plane.
                            let ib = reference.mul(&reference.complex(0, 1), &im);
                            let change = |sign: &ComplexFloat| {
                                let at = |x: i64| {
                                    reference.log(
                                        &reference.add(&reference.sub(&reference.i(x), &re), sign),
                                    )
                                };
                                reference.sub(&at(1), &at(0))
                            };
                            reference.sub(&change(&ib), &change(&reference.neg(&ib)))
                        } else {
                            // (x - a)^2 + b^2, positive on the path.
                            let value = |x: i64| {
                                let shifted = reference.sub(&reference.i(x), &re);
                                reference.add(
                                    &reference.mul(&shifted, &shifted),
                                    &reference.mul(&im, &im),
                                )
                            };
                            reference.log(&reference.div(&value(1), &value(0)))
                        };
                        let letter = if shape == 0 {
                            format!("(x - ({a}) + 𝑖*({b}))/(x - ({a}) - 𝑖*({b}))")
                        } else {
                            format!("(x - ({a}))^2 + ({b})^2")
                        };
                        (letter, lambda)
                    }
                    2 => {
                        // x - 1 - b, its zero b beyond the end.
                        let ratio = &b / &(&Rational::one() + &b);
                        (
                            format!("x - 1 - ({b})"),
                            reference.log(&reference.rational(&ratio)),
                        )
                    }
                    _ => {
                        // (x - 1)(x^2 + 1) - 2 b, negative on the path, its
                        // real zero about b beyond the end.
                        let twice = &b * &Rational::from(2);
                        let ratio = &twice / &(&Rational::one() + &twice);
                        (
                            format!("(x - 1)*(x^2 + 1) - 2*({b})"),
                            reference.log(&reference.rational(&ratio)),
                        )
                    }
                };
                let flow = scalar_flow(&["x"], &[(&letter, &format!("{constant}"))], &[])?;
                let lambda = reference.mul(&reference.rational(&constant), &lambda);
                // About 8 log10(1/b) charts on each side of a zero.
                max_steps = 5000;
                let label = format!("{constant} dlog({letter})");
                (
                    flow,
                    at(&Rational::zero()),
                    at(&Rational::one()),
                    None,
                    lambda,
                    label,
                )
            }
            10 => {
                let e = random.range(10, 200) as u64;
                let q = random.range(5, 12) as u64;
                let c = random.range(2, 6);
                let radicand = format!("1 + x/2^{e} + (x/{c})^{q}");
                let power = [1, 3][random.range(0, 1) as usize];
                let shifted = random.chance(1, 3);
                let letter = if shifted {
                    "2 + r".to_string()
                } else {
                    format!("r^{power}")
                };
                let flow = scalar_flow(&["x"], &[(&letter, "1")], &[("r", &radicand)])?;
                let end = reference.rational(&p_at_one(e, c, q));
                let lambda = if shifted {
                    let root = principal_sqrt(reference, &end);
                    reference.log(
                        &reference.div(&reference.add(&reference.i(2), &root), &reference.i(3)),
                    )
                } else {
                    reference.div(
                        &reference.mul(&reference.i(power), &reference.log(&end)),
                        &reference.i(2),
                    )
                };
                let label = format!("{letter}, r^2 = {radicand}");
                (
                    flow,
                    at(&Rational::zero()),
                    at(&Rational::one()),
                    Some(principal(&["r"])),
                    lambda,
                    label,
                )
            }
            11 => {
                let k = random.range(64, 1024);
                let c0 = random.range(2, 9);
                let b = random.range(2, 8);
                let w = random.range(0, 1);
                // Along z = 0, or with the factor x - z along x = z.
                let diagonal = random.chance(1, 3);
                let factor = if diagonal { "(x - z)" } else { "z" };
                let letter = format!("{c0} + ({factor}*x^{k} + {w})*r");
                let flow = scalar_flow(
                    &["x", "z"],
                    &[(&letter, "1")],
                    &[("r", &format!("1 + x/{b}"))],
                )?;
                // Along z = 0: c0, or c0 + r.
                let lambda = if w == 0 {
                    reference.zero()
                } else {
                    let root =
                        principal_sqrt(reference, &reference.rational(&Rational::from((b + 1, b))));
                    reference.log(&reference.div(
                        &reference.add(&reference.i(c0), &root),
                        &reference.i(c0 + 1),
                    ))
                };
                let (path, end) = if diagonal {
                    ("x = z", "1")
                } else {
                    ("z = 0", "0")
                };
                let label = format!("{letter}, r^2 = 1 + x/{b} along {path}");
                (
                    flow,
                    point(&[("x", "0"), ("z", "0")]),
                    point(&[("x", "1"), ("z", end)]),
                    Some(principal(&["r"])),
                    lambda,
                    label,
                )
            }
            12 => {
                let e = random.range(10, 200) as u64;
                let q = random.range(5, 12) as u64;
                let c = random.range(2, 6);
                let b = random.range(2, 12);
                let radicand = format!("(({b} + x)*(1 + x/2^{e} + (x/{c})^{q}) + z)/({b} + x)");
                let letter = ["r^2", "r", "2 + r"][random.range(0, 2) as usize];
                let flow = scalar_flow(&["x", "z"], &[(letter, "1")], &[("r", &radicand)])?;
                let end = reference.rational(&p_at_one(e, c, q));
                let lambda = match letter {
                    "r^2" => reference.log(&end),
                    "r" => reference.div(&reference.log(&end), &reference.i(2)),
                    _ => reference.log(&reference.div(
                        &reference.add(&reference.i(2), &principal_sqrt(reference, &end)),
                        &reference.i(3),
                    )),
                };
                let label = format!("{letter}, r^2 = {radicand} along z = 0");
                (
                    flow,
                    point(&[("x", "0"), ("z", "0")]),
                    point(&[("x", "1"), ("z", "0")]),
                    Some(principal(&["r"])),
                    lambda,
                    label,
                )
            }
            _ => {
                // 1 + r (y^a x^j + y^b x^K) with r^2 = 4 y along y = 1/4:
                // 1 + 4^-a x^j + 4^-b x^K, whose zeros lie at least
                // 2^(2 b / K) >= 2^(1/2) away.
                let big = random.range(16, 64);
                let j = random.range(2, big / 2);
                let b = random.range(big / 4 + 1, big);
                let a = b + random.range(1, 40);
                let letter = format!("1 + r*(y^{a}*x^{j} + y^{b}*x^{big})");
                let flow = scalar_flow(&["x", "y"], &[(&letter, "1")], &[("r", "4*y")])?;
                let quarter = Rational::from((1, 4));
                let end = &(&Rational::one() + &quarter.pow(a as u64)) + &quarter.pow(b as u64);
                let lambda = reference.log(&reference.rational(&end));
                let label = format!("{letter}, r^2 = 4 y along y = 1/4");
                (
                    flow,
                    point(&[("x", "0"), ("y", "1/4")]),
                    point(&[("x", "1"), ("y", "1/4")]),
                    Some(principal(&["r"])),
                    lambda,
                    label,
                )
            }
        };
        let boundary = if lambda == reference.zero() {
            reference.i(1)
        } else {
            let size = decimal_exponent(reference, &lambda);
            reference.rational(&ten_to((target as f64 - size).round() as i64))
        };
        let mut start = vec![boundary];
        start.resize(orders, reference.zero());
        let expected = scalar_logarithm(reference, &lambda, &start);
        let rows = |values: &[ComplexFloat]| {
            values
                .iter()
                .map(|value| vec![value.clone()])
                .collect::<Vec<_>>()
        };
        let count = 1 + usize::from(random.chance(1, 3));
        for _ in 0..count {
            let (digits, guard) = settings_list[random.range(0, 4) as usize];
            if only.is_some_and(|only| only != case) {
                continue;
            }
            let settings = FlowOptions {
                max_steps,
                ..truncation_options(digits, guard)
            };
            let calls = rows_calls(
                reference,
                &flow,
                &from,
                &to,
                sheets.clone(),
                &rows(&start),
                &rows(&expected),
                &settings,
                60,
            )?;
            for (call, outcome) in ["kernel", "transport_from"].into_iter().zip(calls) {
                families[family].record(
                    &format!("case {case}: {label}, {orders} orders, {digits}/{guard}, {call}"),
                    outcome,
                );
            }
        }
    }
    let names = [
        "below the binary64 range",
        "roots of high contact",
        "powers of roots",
        "constant quotients",
        "stationary high powers",
        "scaled by a second variable",
        "products below the binary64 range",
        "powers of roots with rational radicands",
        "constants beyond the binary64 range",
        "singular points next to the path",
        "nearly lacunary roots",
        "groups vanishing along the path",
        "radicands divisible along the path",
        "polynomials with a constant root",
    ];
    let mut wrong = Vec::new();
    for (name, counts) in names.iter().zip(&families) {
        println!(
            "{name}: {} transports, {} completed ({} in double-double, {} charts, {} rejected steps, orders up to {}), refused {:?}, {} wrong, largest true/reported {:.3e} ({})",
            counts.transports,
            counts.completed,
            counts.double_double,
            counts.steps,
            counts.rejected,
            counts.order,
            counts.refused,
            counts.wrong.len(),
            counts.worst,
            counts.worst_label
        );
        wrong.extend(counts.wrong.iter().cloned());
    }
    for line in wrong.iter().take(40) {
        println!("wrong: {line}");
    }
    assert!(wrong.is_empty(), "{} wrong results", wrong.len());
    Ok(())
}

#[test]
fn powers_of_roots_are_reduced_or_expanded_beyond_their_order_of_vanishing() -> Result<()> {
    // Astra's third finding on PR #37 and B2 of its independent
    // verification: a letter with a high power of a registered root was
    // expanded to the chart's order only, where its terms still grow, and
    // the observed tail continued them with a decay capped at 0.9. With
    // r^2 = 1 + x/4 on the principal sheet, L = 1 + 2^-111 (21 - 20 x) r^200,
    // whose derivative vanishes at one, and Y_0 = 10^22, the kernel returned
    // 0.000234920035 +- 0.00247064548 at 2 + 0 (order 8) against
    // 0.0189091401, 7.56 times its reported error; the verification found
    // the same for r^240 to r^640. An even power is now reduced to a
    // polynomial and restricted exactly (an odd one is expanded beyond the
    // bound of its order of vanishing, see the unit test
    // `letter_parts_take_their_shapes_from_their_restricted_factors` and the
    // powers of roots of
    // `adversarial_root_and_range_sweep_stays_within_reported_errors`). Most
    // of the time of each transport, about a minute, goes to the zeros of the
    // letter's singular polynomial, of degree 101.
    let reference = Precision { bits: 2048 };
    let five_fourths = principal_sqrt(reference, &reference.rational(&Rational::from((5, 4))));
    let (power, (a, b), e) = (200, (21, 20), 111);
    let letter = format!("1 + ({a} - {b}*x)*r^{power}/2^{e}");
    let flow = scalar_flow(&["x"], &[(&letter, "1")], &[("r", "1 + x/4")])?;
    let kappa = reference.rational(&half_to(e));
    let end = reference.add(
        &reference.i(1),
        &reference.mul(
            &reference.mul(&kappa, &reference.i(a - b)),
            &reference.powi(&five_fourths, power),
        ),
    );
    let start = reference.add(&reference.i(1), &reference.mul(&kappa, &reference.i(a)));
    let lambda = reference.log(&reference.div(&end, &start));
    let start = [reference.rational(&ten_to(22)), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    let recorded = reference.parse("0.0189091401", "0")?;
    assert!(within(
        reference,
        &expected[1],
        &recorded,
        &Float::with_val(reference.bits, 1e-10)
    ));
    let calls = scalar_calls(
        reference,
        &flow,
        &Rational::zero(),
        &Rational::one(),
        Some(principal(&["r"])),
        &start,
        &expected,
        &truncation_options(2, 0),
    )?;
    both_covered(&format!("{letter}, 2/0"), calls);
    Ok(())
}

/// One component per epsilon order.
fn column(values: &[ComplexFloat]) -> Vec<Vec<ComplexFloat>> {
    values.iter().map(|value| vec![value.clone()]).collect()
}

/// A binary64 number as an exact dyadic rational.
fn dyadic_of(value: f64) -> Rational {
    let bits = value.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i64;
    let fraction = (bits & ((1 << 52) - 1)) as i64;
    let (mantissa, exponent) = if exponent == 0 {
        (fraction, -1074)
    } else {
        (fraction | (1 << 52), exponent - 1075)
    };
    let mantissa = Rational::from(if value < 0.0 { -mantissa } else { mantissa });
    if exponent < 0 {
        &mantissa * &half_to(exponent.unsigned_abs())
    } else {
        &mantissa * &Rational::from(2).pow(exponent as u64)
    }
}

#[test]
fn letters_scaled_below_the_double_double_range_by_a_second_variable() -> Result<()> {
    // Gemini's first finding on PR #37 (Astra's first, the verification's
    // B1): L = y (76 2^750 + 76 x^15 (x - 1/2)^2 (x - 20/19)) along
    // y = 2^-1149 / 76 from x = 0 to 1 restricts to 2^-399 plus terms of about
    // 2^-1149 beyond the order 8. In double-double arithmetic those vanished,
    // and with the constant 2^390 and Y_0 = 2^390 the kernel returned Y_1 = 0
    // with 25 verified digits at 16 + 4 and 20 + 6 against
    // 2^780 log(1 - 2^-750 / 76) = -1.412818e7. They now restart the
    // transport in MPFR arithmetic.
    let reference = Precision { bits: 2048 };
    let flow = scalar_flow(
        &["x", "y"],
        &[("y*(76*2^750 + 76*x^15*(x - 1/2)^2*(x - 20/19))", "2^390")],
        &[],
    )?;
    let two_390 = reference.powi(&reference.i(2), 390);
    let ratio = &Rational::one() - &(&half_to(750) / &Rational::from(76));
    let lambda = reference.mul(&two_390, &reference.log(&reference.rational(&ratio)));
    let start = [two_390, reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    let recorded = reference.parse("-1.412818e7", "0")?;
    assert!(within(
        reference,
        &expected[1],
        &recorded,
        &Float::with_val(reference.bits, 1e2)
    ));
    let y = format!("{}", &half_to(1149) / &Rational::from(76));
    for (digits, guard) in [(16, 4), (20, 6), (30, 10)] {
        let calls = rows_calls(
            reference,
            &flow,
            &point(&[("x", "0"), ("y", &y)]),
            &point(&[("x", "1"), ("y", &y)]),
            None,
            &column(&start),
            &column(&expected),
            &truncation_options(digits, guard),
            60,
        )?;
        for checked in both_covered(&format!("y-scaled letter, {digits}/{guard}"), calls) {
            assert!(checked.bits > 107, "{checked:?}");
        }
    }
    Ok(())
}

/// `d/dx log(1 - (x/8)^p)` at `x`.
fn power_letter_derivative(p: u64, x: &Rational) -> Rational {
    let t = x / &Rational::from(8);
    let numerator = &(&Rational::from(-(p as i64)) / &Rational::from(8)) * &t.pow(p - 1);
    &numerator / &(&Rational::one() - &t.pow(p))
}

/// The four-component chain of Gemini's second finding on PR #37 (see
/// `products_of_moduli_below_the_binary64_range_are_formed_with_wide_exponents`)
/// with the letters `1 - (x/8)^p` of `exponents` for `u -> v`, `s = 2^top`
/// at the start and the last of those constants `2^-scale`: the flow, the
/// boundary at zero and the exact values at one half.
#[allow(clippy::type_complexity)]
fn underflow_chain(
    reference: Precision,
    exponents: [u64; 3],
    top: i64,
    scale: u64,
) -> Result<(
    RustFlow<CanonicalAlgebraicSystem>,
    Vec<Vec<ComplexFloat>>,
    Vec<Vec<ComplexFloat>>,
)> {
    let at = |x: Rational| exponents.map(|p| power_letter_derivative(p, &x));
    let (a, b) = (at(Rational::from((1, 8))), at(Rational::from((1, 4))));
    let cross = [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ];
    let normalization = &half_to(scale) / &cross[2];
    let constants = cross
        .iter()
        .map(|c| format!("{}", c * &normalization))
        .collect::<Vec<_>>();
    let empty = || vec![vec!["0"; 4]; 4];
    let mut matrices = vec![empty(), empty()];
    matrices[0][3][3] = "2^50";
    matrices[1][1][0] = "2^54";
    for constant in &constants {
        let mut matrix = empty();
        matrix[2][1] = constant;
        matrices.push(matrix);
    }
    let flow = matrix_flow(
        &["x"],
        &[
            "1 - (x/2)^96",
            "1 + (x/8)^9",
            &format!("1 - (x/8)^{}", exponents[0]),
            &format!("1 - (x/8)^{}", exponents[1]),
            &format!("1 - (x/8)^{}", exponents[2]),
        ],
        &matrices,
        &[],
    )?;
    // u = 2^1054 log(1 + (x/8)^9) at the first order, w = 2^50 log(L_w) and
    // its square over two; v at the second order is the integral of the
    // u -> v entry times u, termwise from the series of both: with t = x/8,
    // dlog(1 - t^p)/dx = -(p/8) sum_j t^(pj-1), log(1 + t^9) =
    // sum_k (-1)^(k+1) t^(9k) / k, and int_0^(1/2) t^n dx = 8 16^-(n+1) / (n + 1).
    let sixteenth = Rational::from((1, 16));
    let mut v = Rational::zero();
    for (p, constant) in exponents.iter().zip(&cross) {
        let constant = constant * &normalization;
        for j in 1..=2_u64 {
            for k in 1..=16_u64 {
                let n = p * j + 9 * k;
                let term = &(&sixteenth.pow(n) / &Rational::from((k * n) as i64))
                    * &Rational::from(*p as i64);
                let term = if k % 2 == 1 { -term } else { term };
                v = &v + &(&constant * &term);
            }
        }
    }
    let two = |k: i64| reference.powi(&reference.i(2), k);
    let v = reference.mul(&reference.rational(&v), &two(top + 54));
    let u = reference.mul(
        &two(top + 54),
        &reference.log(&reference.rational(&(&Rational::one() + &sixteenth.pow(9)))),
    );
    let w = reference.mul(
        &two(50),
        &reference.log(&reference.rational(&(&Rational::one() - &Rational::from((1, 4)).pow(96)))),
    );
    let ww = reference.div(&reference.mul(&w, &w), &reference.i(2));
    let zero = reference.zero();
    let start = vec![
        vec![two(top), zero.clone(), zero.clone(), reference.i(1)],
        vec![zero.clone(); 4],
        vec![zero.clone(); 4],
    ];
    let expected = vec![
        vec![two(top), zero.clone(), zero.clone(), reference.i(1)],
        vec![zero.clone(), u, zero.clone(), w],
        vec![zero.clone(), zero.clone(), v, ww],
    ];
    Ok((flow, start, expected))
}

#[test]
fn products_of_moduli_below_the_binary64_range_are_formed_with_wide_exponents() -> Result<()> {
    // Gemini's second finding on PR #37: on a halved step every modulus of
    // the connection and of the solution lay in the binary64 range, but the
    // plain products |a_l| (1/2)^l of the connection's moduli with the powers
    // of the step, about 10^-326, vanished before suffixes of the solution
    // of up to 10^300 multiplied them. The chain s -> u -> v, w on [0, 1/2]:
    // L_w = 1 - (x/2)^96 (w -> w, 2^50) rejects the first proposed step from
    // x = 0; L_1 = 1 + (x/8)^9 (s -> u, 2^54); the letters 1 - (x/8)^p,
    // p = 80, 84, 88 (u -> v) with constants that make that entry vanish at
    // 1/8 and 1/4, the middle and the end of the halved step; s = 2^1000 and
    // w = 1 at 40 + 10 digits with 320 arithmetic guard digits and series
    // order 90. v at 1/2 came back with a reported error of 4.739e-44
    // against a true one of 2.406e-25, 47 verified digits of which 30 held.
    let reference = Precision { bits: 2048 };
    let (flow, start, expected) = underflow_chain(reference, [80, 84, 88], 1000, 646)?;
    let recorded = reference.parse("-8.856502e5", "0")?;
    assert!(within(
        reference,
        &expected[2][2],
        &recorded,
        &Float::with_val(reference.bits, 1.0)
    ));
    let settings = FlowOptions {
        digits: 40,
        guard_digits: 10,
        arithmetic_guard_digits: 320,
        series_order: 90,
        ..Default::default()
    };
    let calls = rows_calls(
        reference,
        &flow,
        &point(&[("x", "0")]),
        &point(&[("x", "1/2")]),
        None,
        &start,
        &expected,
        &settings,
        120,
    )?;
    covered_or_refused("underflowing products, 40/10", calls);
    Ok(())
}

#[test]
fn powers_of_differences_of_roots_are_expanded_beyond_their_order_of_vanishing() -> Result<()> {
    // Gemini's third finding on PR #37 (Astra's second): on the principal
    // sheet over [0, 1], dY = eps M dlog(L) Y from Y_0 = 1, with
    //   r^2 = 1 + x^20 (x - 1/2)^2 (x - 25/24) / 2^50 and L = 2 - 2 r + r^2
    //   = 1 + (r - 1)^2, whose logarithmic derivative starts at x^39:
    //   M = 2^60 at 16 + 4 in double-double (Y_1 = 0 reported against
    //   2.467162e-17, 8.865e9 times the error) and M = 2^90 in MPFR
    //   (1.560e23 times);
    //   r^2 = 1 + x^25 (x - 1/2)^2 (x - 30/29) / 2^65 and L = r^3 - 3 r^2 + 3 r
    //   = 1 + (r - 1)^3, starting at x^74, M = 2^180, at 16 + 4 and 30 + 10
    //   (1.430e47 and 1.288e63 times).
    let reference = Precision { bits: 2048 };
    for (k, e, end, letter, power, constants) in [
        (
            20,
            50,
            (25, 24),
            "2 - 2*r + r^2",
            2_i64,
            [60, 90].as_slice(),
        ),
        (25, 65, (30, 29), "r^3 - 3*r^2 + 3*r", 3, [180].as_slice()),
    ] {
        let radicand = format!("1 + x^{k}*(x - 1/2)^2*(x - {}/{})/2^{e}", end.0, end.1);
        // r(1)^2 = 1 + (1/4) (1 - end) / 2^e.
        let at_one = &Rational::one()
            + &(&(&(&Rational::one() - &Rational::from(end)) / &Rational::from(4)) * &half_to(e));
        let root = principal_sqrt(reference, &reference.rational(&at_one));
        let difference = reference.powi(&reference.sub(&root, &reference.i(1)), power);
        let logarithm = reference.log(&reference.add(&reference.i(1), &difference));
        for &m in constants {
            let constant = format!("2^{m}");
            let flow = scalar_flow(&["x"], &[(letter, &constant)], &[("r", &radicand)])?;
            let lambda = reference.mul(&reference.powi(&reference.i(2), m), &logarithm);
            if m == 60 {
                let recorded = reference.parse("2.467162e-17", "0")?;
                assert!(within(
                    reference,
                    &lambda,
                    &recorded,
                    &Float::with_val(reference.bits, 1e-23)
                ));
            }
            let start = [reference.i(1), reference.zero()];
            let expected = scalar_logarithm(reference, &lambda, &start);
            for (digits, guard) in [(16, 4), (30, 10)] {
                let calls = scalar_calls(
                    reference,
                    &flow,
                    &Rational::zero(),
                    &Rational::one(),
                    Some(principal(&["r"])),
                    &start,
                    &expected,
                    &truncation_options(digits, guard),
                )?;
                both_covered(&format!("{letter}, 2^{m}, {digits}/{guard}"), calls);
            }
        }
    }
    Ok(())
}

/// The Taylor coefficients at zero, to `n` terms, and the value at `x` of
/// `d/dx log(1 - (4 - x)^-q)`, the logarithmic derivative of `1 - r^(2q)`
/// with `r^2 = 1/(4 - x)`.
fn rational_root_letter(q: u64, n: usize, x: &Rational) -> (Vec<Rational>, Rational) {
    // (4 - x)^-s = 4^-s sum_m binomial(s + m - 1, m) (x/4)^m.
    let power_series = |s: u64, length: usize| {
        let mut coefficients = Vec::with_capacity(length);
        let mut binomial = Rational::one();
        let base = &Rational::from(4).pow(s).inv();
        for m in 0..length as u64 {
            if m > 0 {
                binomial =
                    &(&binomial * &Rational::from((s + m - 1) as i64)) / &Rational::from(m as i64);
            }
            coefficients.push(&(&binomial * base) / &Rational::from(4).pow(m));
        }
        coefficients
    };
    let q_rational = Rational::from(q as i64);
    let numerator = power_series(q + 1, n)
        .into_iter()
        .map(|c| &-q_rational.clone() * &c)
        .collect::<Vec<_>>();
    let mut denominator = power_series(q, n)
        .into_iter()
        .map(|c| -c)
        .collect::<Vec<_>>();
    denominator[0] = &denominator[0] + &Rational::one();
    let mut series: Vec<Rational> = Vec::with_capacity(n);
    for m in 0..n {
        let mut value = numerator[m].clone();
        for j in 1..=m {
            value = &value - &(&denominator[j] * &series[m - j]);
        }
        series.push(&value / &denominator[0]);
    }
    let base = &Rational::from(4) - x;
    let value = &(&-q_rational * &base.pow(q + 1).inv()) / &(&Rational::one() - &base.pow(q).inv());
    (series, value)
}

/// Gemini's fourth construction on PR #37 (see
/// `growing_terms_of_powers_of_roots_with_rational_radicands_are_not_continued`):
/// the letters `1 - r^(2q)` for `q` in `exponents` with `r^2 = 1/(4 - x)`, and
/// constants that make the remainder of the connection beyond the order
/// `order` vanish at `middle` and `end`, scaled so that `Y_1(end)` is about
/// `target` from `Y_0 = 1`: the flow and `Y_1(end)`.
fn rational_root_flow(
    reference: Precision,
    exponents: [u64; 3],
    order: usize,
    middle: &Rational,
    end: &Rational,
    target: f64,
) -> Result<(RustFlow<CanonicalAlgebraicSystem>, ComplexFloat)> {
    let remainder = |q: u64, x: &Rational| {
        let (series, value) = rational_root_letter(q, order, x);
        let truncated = series
            .iter()
            .rev()
            .fold(Rational::zero(), |sum, c| &(&sum * x) + c);
        &value - &truncated
    };
    let (a, b) = (
        exponents.map(|q| remainder(q, middle)),
        exponents.map(|q| remainder(q, end)),
    );
    let cross = [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ];
    // Scaled to Y_1 of about `target` by a binary64 factor.
    let logarithm = |q: u64| {
        let at = |x: &Rational| &Rational::one() - &(&Rational::from(4) - x).pow(q).inv();
        reference.log(&reference.rational(&(&at(end) / &at(&Rational::zero()))))
    };
    let unscaled = exponents
        .iter()
        .zip(&cross)
        .fold(reference.zero(), |sum, (&q, c)| {
            reference.add(&sum, &reference.mul(&reference.rational(c), &logarithm(q)))
        });
    let factor = dyadic_of(target / unscaled.re.to_f64());
    let constants = cross.map(|c| &c * &factor);
    let lambda = exponents
        .iter()
        .zip(&constants)
        .fold(reference.zero(), |sum, (&q, c)| {
            reference.add(&sum, &reference.mul(&reference.rational(c), &logarithm(q)))
        });
    let texts = constants.map(|c| format!("{c}"));
    let flow = scalar_flow(
        &["x"],
        &[
            (&format!("1 - r^{}", 2 * exponents[0]), &texts[0]),
            (&format!("1 - r^{}", 2 * exponents[1]), &texts[1]),
            (&format!("1 - r^{}", 2 * exponents[2]), &texts[2]),
        ],
        &[("r", "1/(4 - x)")],
    )?;
    Ok((flow, lambda))
}

#[test]
fn growing_terms_of_powers_of_roots_with_rational_radicands_are_not_continued() -> Result<()> {
    // Gemini's fourth finding on PR #37 (Astra's third, B2 of the
    // verification), on the kernel's own observed tail: with r^2 = 1/(4 - x)
    // on the principal sheet, the letters 1 - r^192, 1 - r^204 and 1 - r^240
    // have poles of the orders 97 to 121 at x = 4, so that their terms on
    // [0, 47/64] (ratio 0.245) grow up to about the twentieth; with
    // constants that make the connection's remainder beyond the order 8
    // vanish at 47/128 and 47/64 and Y_1 = -7.3107e-4, the kernel returned
    // 3.5850e-6 at 2 + 0 with 3.305e-4 reported, 2.2 times too little. The
    // parts are now expanded beyond the bound of their order of vanishing.
    let reference = Precision { bits: 2048 };
    let end = Rational::from((47, 64));
    let (flow, lambda) = rational_root_flow(
        reference,
        [96, 102, 120],
        8,
        &Rational::from((47, 128)),
        &end,
        -7.3107e-4,
    )?;
    let start = [reference.i(1), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    let calls = scalar_calls(
        reference,
        &flow,
        &Rational::zero(),
        &end,
        Some(principal(&["r"])),
        &start,
        &expected,
        &truncation_options(2, 0),
    )?;
    covered_or_refused("1 - r^(2q), r^2 = 1/(4 - x), 2/0", calls);
    Ok(())
}

#[test]
fn constants_beyond_the_binary64_range_keep_their_moduli() -> Result<()> {
    // Gemini's fifth finding on PR #37: the constants' moduli were binary64
    // numbers, so that in MPFR arithmetic the constant 2^1184 had an infinite
    // modulus, and every transport aborted with a nonfinite error account,
    // although 2^1184 dlog(L) with L = 2^180 + 2048 x (x - 1/16)(x - 1/32)
    // stays below 2^1015. A bound beyond the binary64 range also aborted
    // instead of shortening the step.
    let reference = Precision { bits: 2048 };
    let flow = scalar_flow(
        &["x"],
        &[("2^180 + 2048*x*(x - 1/16)*(x - 1/32)", "2^1184")],
        &[],
    )?;
    // L(1/8) / L(0) = 1 + (3/2) 2^-180.
    let ratio = &Rational::one() + &(&Rational::from((3, 2)) * &half_to(180));
    let lambda = reference.mul(
        &reference.powi(&reference.i(2), 1184),
        &reference.log(&reference.rational(&ratio)),
    );
    let start = [reference.i(1), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    for (digits, guard) in [(16, 4), (30, 10)] {
        let calls = scalar_calls(
            reference,
            &flow,
            &Rational::zero(),
            &Rational::from((1, 8)),
            None,
            &start,
            &expected,
            &truncation_options(digits, guard),
        )?;
        both_covered(&format!("constant 2^1184, {digits}/{guard}"), calls);
    }
    Ok(())
}

#[test]
fn distances_to_singular_points_next_to_the_path_are_lower_bounds() -> Result<()> {
    // Astra's first finding on the second round of PR #37: the scalar
    // dY = eps 2^-8 dlog(L) Y with L = (x - a + i b)/(x - a - i b),
    // a = 1 - 22 2^-262 and b = 2^-266, over [0, 1] from Y_0 = 1, Y_1 = 0.
    // The path passes b from the zero and the pole of L. Their distances from
    // the chart centers next to them were computed from zeros rounded to 256
    // bits, up to 41 percent too long, and the tails of the polynomial parts
    // that rely on them too small: at 3 + 0 digits, order 8 and 16,000
    // steps, Im Y_1 = -0.001092372532 +- 0.00005670655 after 2,776 steps,
    // against -0.024521498064 (main also returned it outside its error). The
    // zeros of linear restrictions are now exact.
    let reference = Precision { bits: 1024 };
    let flow = scalar_flow(
        &["x"],
        &[(
            "(x - 1 + 22/2^262 + 𝑖/2^266)/(x - 1 + 22/2^262 - 𝑖/2^266)",
            "1/256",
        )],
        &[],
    )?;
    let a = reference.rational(&(&Rational::one() - &(&Rational::from(22) * &half_to(262))));
    let b = reference.rational(&half_to(266));
    let ib = reference.mul(&reference.complex(0, 1), &b);
    let one = reference.i(1);
    // The principal logarithms of x - a + i b and of x - a - i b are
    // continuous along the path, in the upper and the lower half-plane.
    let change = |sign: &ComplexFloat| {
        let at = |x: &ComplexFloat| reference.log(&reference.add(&reference.sub(x, &a), sign));
        reference.sub(&at(&one), &at(&reference.zero()))
    };
    let lambda = reference.div(
        &reference.sub(&change(&ib), &change(&reference.neg(&ib))),
        &reference.i(256),
    );
    let recorded = reference.parse("0", "-0.024521498064")?;
    assert!(within(
        reference,
        &lambda,
        &recorded,
        &Float::with_val(reference.bits, 1e-12)
    ));
    let start = [reference.i(1), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    for (digits, guard, order) in [(3, 0, 8), (16, 4, 0), (30, 10, 0)] {
        let mut settings = truncation_options(digits, guard);
        if order > 0 {
            settings.series_order = order;
            settings.max_steps = 16_000;
        }
        let calls = scalar_calls(
            reference,
            &flow,
            &Rational::zero(),
            &Rational::one(),
            None,
            &start,
            &expected,
            &settings,
        )?;
        both_covered(
            &format!("(x - a + i b)/(x - a - i b), {digits}/{guard}"),
            calls,
        );
    }
    Ok(())
}

#[test]
fn nearly_lacunary_root_letters_are_continued_from_their_bursts() -> Result<()> {
    // Astra's third finding on the second round of PR #37: L = r with
    // r^2 = 1 + 2^-100 x + (x/4)^9 on the principal sheet over [0, 1], from a
    // unit boundary at 16 + 4. Its logarithmic derivative falls by bursts nine
    // apart, with terms far below them in between; the burst at index 35 of
    // the order-38 expansion, compared with those, grew faster than one half
    // per term, and all eight halvings were refused at the start. Main
    // covered the endpoint in one step (true over reported error 7.32e-5).
    // The last significant term before the burst, at index 26, now gives the
    // decay.
    let reference = Precision { bits: 2048 };
    let flow = scalar_flow(&["x"], &[("r", "1")], &[("r", "1 + x/2^100 + (x/4)^9")])?;
    let end = &(&Rational::one() + &half_to(100)) + &Rational::from(4).pow(9).inv();
    let lambda = reference.div(&reference.log(&reference.rational(&end)), &reference.i(2));
    let start = [reference.i(1), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    for (digits, guard) in [(16, 4), (30, 10)] {
        let calls = scalar_calls(
            reference,
            &flow,
            &Rational::zero(),
            &Rational::one(),
            Some(principal(&["r"])),
            &start,
            &expected,
            &truncation_options(digits, guard),
        )?;
        both_covered(
            &format!("r, r^2 = 1 + 2^-100 x + (x/4)^9, {digits}/{guard}"),
            calls,
        );
    }
    Ok(())
}

#[test]
fn groups_that_vanish_along_the_path_leave_a_constant_letter() -> Result<()> {
    // Astra's fourth finding on the second round of PR #37: L = 2 + z x^512 r
    // with r^2 = 1 + x/4, from (0, 0) to (1, 0) at 16 + 4. Along z = 0 the
    // letter is the constant two, so the boundary is transported unchanged;
    // its group with the root kept the degree 512 of x^512, and a constant
    // showed no term beyond the order to tell it from a part that varies:
    // every halving was refused. Main returned the exact result in one step.
    // Gemini's second finding adds 2 + (x - y) x^512 r along x = y.
    let reference = Precision { bits: 704 };
    let start = [reference.i(1), reference.zero()];
    for (letter, other, end) in [
        ("2 + z*x^512*r", "z", "0"),
        ("2 + (x - y)*x^512*r", "y", "1"),
    ] {
        let flow = scalar_flow(&["x", other], &[(letter, "1")], &[("r", "1 + x/4")])?;
        for (digits, guard) in [(16, 4), (30, 10)] {
            let calls = rows_calls(
                reference,
                &flow,
                &point(&[("x", "0"), (other, "0")]),
                &point(&[("x", "1"), (other, end)]),
                Some(principal(&["r"])),
                &column(&start),
                &column(&start),
                &truncation_options(digits, guard),
                60,
            )?;
            for checked in both_covered(&format!("{letter}, {digits}/{guard}"), calls) {
                assert_eq!((checked.steps, checked.rejected), (1, 0), "{checked:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn radicands_divisible_along_the_path_give_polynomial_letters() -> Result<()> {
    // Astra's fifth finding on the second round of PR #37: along z = 0 the
    // radicand r^2 = ((8 + x)(1 + 2^-100 x + (x/4)^9) + z)/(8 + x) is the
    // polynomial 1 + 2^-100 x + (x/4)^9, which the test for a constant
    // quotient missed, so L = r^2 took the estimated tail of an algebraic
    // part and was refused at 16 + 4 from x = 0 to 1 (main covered it, true
    // over reported error 7.32e-5). Exact division now restricts it exactly.
    let reference = Precision { bits: 2048 };
    let flow = scalar_flow(
        &["x", "z"],
        &[("r^2", "1")],
        &[("r", "((8 + x)*(1 + x/2^100 + (x/4)^9) + z)/(8 + x)")],
    )?;
    let end = &(&Rational::one() + &half_to(100)) + &Rational::from(4).pow(9).inv();
    let lambda = reference.log(&reference.rational(&end));
    let start = [reference.i(1), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    for (digits, guard) in [(16, 4), (30, 10)] {
        let calls = rows_calls(
            reference,
            &flow,
            &point(&[("x", "0"), ("z", "0")]),
            &point(&[("x", "1"), ("z", "0")]),
            Some(principal(&["r"])),
            &column(&start),
            &column(&expected),
            &truncation_options(digits, guard),
            60,
        )?;
        both_covered(
            &format!("r^2 divisible along z = 0, {digits}/{guard}"),
            calls,
        );
    }
    Ok(())
}

#[test]
fn linear_zeros_next_to_the_path_keep_exact_distances() -> Result<()> {
    // Gemini's first finding on the second round of PR #37: three letters
    // x - (a_k + i b_k) with a_k = 1/2 + 2^-257 + k 2^-300 and
    // b_k = (k / 100) 2^-258 (or k / 10), k = 1, 2, 3, over [0, 1]. Their
    // zeros, rounded to 256 bits, lay up to four times farther from a chart
    // center rounded to 256 bits than they are, and with constants that
    // cancel the defect at the two tested points of that chart the kernel
    // returned 292 times too small an error at 16 + 4 and 37 times at 2 + 0
    // (main 292 and 75 times). The zeros of linear restrictions are now exact,
    // and the distances from them exact up to their rounding down, whatever
    // the constants.
    let reference = Precision { bits: 2048 };
    for (tenths, scaled) in [(false, 18), (false, 1), (true, 18), (true, 1)] {
        let letters = (1..=3)
            .map(|k| {
                let width = if tenths { 10 } else { 100 };
                format!("x - (1/2 + 1/2^257 + {k}/2^300) - 𝑖*{k}/({width}*2^258)")
            })
            .collect::<Vec<_>>();
        let constants = [1, 4, 3].map(|c| format!("{c}/10^{scaled}"));
        let flow = scalar_flow(
            &["x"],
            &letters
                .iter()
                .zip(&constants)
                .map(|(letter, constant)| (letter.as_str(), constant.as_str()))
                .collect::<Vec<_>>(),
            &[],
        )?;
        // Each letter lies in the lower half-plane along the path, where the
        // principal logarithm is continuous.
        let mut lambda = reference.zero();
        for (k, c) in [(1, 1), (2, 4), (3, 3)] {
            let a =
                &(&Rational::from((1, 2)) + &half_to(257)) + &(&Rational::from(k) * &half_to(300));
            let width = if tenths { 10 } else { 100 };
            let b = &Rational::from((k, width)) * &half_to(258);
            let zero = reference.add(
                &reference.rational(&a),
                &reference.mul(&reference.complex(0, 1), &reference.rational(&b)),
            );
            let at = |x: i64| reference.log(&reference.sub(&reference.i(x), &zero));
            let constant =
                reference.div(&reference.i(c), &reference.powi(&reference.i(10), scaled));
            lambda = reference.add(
                &lambda,
                &reference.mul(&constant, &reference.sub(&at(1), &at(0))),
            );
        }
        let start = [reference.i(1), reference.zero()];
        let expected = scalar_logarithm(reference, &lambda, &start);
        let (digits, guard) = if scaled == 18 { (16, 4) } else { (2, 0) };
        let calls = scalar_calls(
            reference,
            &flow,
            &Rational::zero(),
            &Rational::one(),
            None,
            &start,
            &expected,
            &FlowOptions {
                max_steps: 5000,
                ..truncation_options(digits, guard)
            },
        )?;
        both_covered(
            &format!(
                "x - (a_k + i b_k), b_k in {}, {digits}/{guard}",
                if tenths { "tenths" } else { "hundredths" }
            ),
            calls,
        );
    }
    Ok(())
}

#[test]
fn short_steps_scale_the_observed_decay_of_long_expansions() -> Result<()> {
    // Gemini's third finding on the second round of PR #37: the terms of an
    // expanded root letter were formed with powers of the step raised to the
    // floor of the binary64 range, which a halved step reaches from the
    // index 256 on (1/16 per halving): beyond it their observed decay no
    // longer fell with the step. dY = eps dlog(2 + x^260 r) Y with
    // r^2 = 1 + x/4 from Y_0 = 2^1000 at 30 + 10 took 168 steps and 736
    // rejected ones (main 129 and 545).
    let reference = Precision { bits: 2048 };
    let flow = scalar_flow(&["x"], &[("2 + x^260*r", "1")], &[("r", "1 + x/4")])?;
    let root = principal_sqrt(reference, &reference.rational(&Rational::from((5, 4))));
    let lambda =
        reference.log(&reference.div(&reference.add(&reference.i(2), &root), &reference.i(2)));
    let start = [reference.powi(&reference.i(2), 1000), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    let calls = scalar_calls(
        reference,
        &flow,
        &Rational::zero(),
        &Rational::one(),
        Some(principal(&["r"])),
        &start,
        &expected,
        &truncation_options(30, 10),
    )?;
    both_covered("2 + x^260 r from 2^1000, 30/10", calls);
    Ok(())
}

#[test]
fn truncation_bounds_beyond_the_binary64_range_shorten_the_step() -> Result<()> {
    // Gemini's fourth finding on the second round of PR #37: a whole-step
    // bound that overflowed binary64 on the first attempt ended the run with
    // a nonfinite account, before the order raise and the halvings. On
    // [0, 1/4]: the cancelling pair 2^550 dlog(1 + (x/2)^16) -
    // 2^550 dlog(1 + (x/2)^16 + (x/2)^40) from 2^550, about 10^295 at the end
    // (main refused it at 2 + 0 after its halvings), and L = 1 + (x/2)^20
    // with the constant 2^560 from Y_0 = 2^522 at 2 + 0 and 2^523 at 16 + 4.
    let reference = Precision { bits: 2048 };
    let quarter = Rational::from((1, 4));
    let eighth = |k: u64| Rational::from((1, 8)).pow(k);
    let single = scalar_flow(&["x"], &[("1 + (x/2)^20", "2^560")], &[])?;
    let lambda = reference.mul(
        &reference.powi(&reference.i(2), 560),
        &reference.log(&reference.rational(&(&Rational::one() + &eighth(20)))),
    );
    for (boundary, digits, guard) in [(522, 2, 0), (523, 16, 4)] {
        let start = [reference.powi(&reference.i(2), boundary), reference.zero()];
        let expected = scalar_logarithm(reference, &lambda, &start);
        let calls = scalar_calls(
            reference,
            &single,
            &Rational::zero(),
            &quarter,
            None,
            &start,
            &expected,
            &truncation_options(digits, guard),
        )?;
        // Its value, about 2^1022, leaves no room for the binary64 accounts
        // of the defect (main ends it with a nonfinite account too).
        covered_or_refused(
            &format!("1 + (x/2)^20, 2^560 from 2^{boundary}, {digits}/{guard}"),
            calls,
        );
    }
    let pair = scalar_flow(
        &["x"],
        &[
            ("1 + (x/2)^16", "2^550"),
            ("1 + (x/2)^16 + (x/2)^40", "-2^550"),
        ],
        &[],
    )?;
    let ratio =
        &(&Rational::one() + &eighth(16)) / &(&(&Rational::one() + &eighth(16)) + &eighth(40));
    let lambda = reference.mul(
        &reference.powi(&reference.i(2), 550),
        &reference.log(&reference.rational(&ratio)),
    );
    let start = [reference.powi(&reference.i(2), 550), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    for (digits, guard) in [(2, 0), (30, 10)] {
        let calls = scalar_calls(
            reference,
            &pair,
            &Rational::zero(),
            &quarter,
            None,
            &start,
            &expected,
            &truncation_options(digits, guard),
        )?;
        for call in &calls {
            assert!(!matches!(call, Err(Error::Numerical(_))), "{call:?}");
        }
        if digits == 30 {
            both_covered(&format!("cancelling pair 2^550, {digits}/{guard}"), calls);
        } else {
            covered_or_refused(&format!("cancelling pair 2^550, {digits}/{guard}"), calls);
        }
    }
    Ok(())
}

#[test]
fn constants_below_the_binary64_range_keep_their_moduli() -> Result<()> {
    // Gemini's sixth finding on the second round of PR #37: a constant of
    // 2^-1184 had the modulus 2^-1022, the floor of the binary64 range, which
    // lifted the tails of its entry by 2^162: dY = eps 2^-1184 dlog(4 - x) Y
    // from Y_0 = 2^1010 at 30 + 10 and the order 24 took 23 steps.
    let reference = Precision { bits: 2048 };
    let flow = scalar_flow(&["x"], &[("4 - x", "2^-1184")], &[])?;
    let lambda = reference.mul(
        &reference.rational(&half_to(1184)),
        &reference.log(&reference.rational(&Rational::from((3, 4)))),
    );
    let start = [reference.powi(&reference.i(2), 1010), reference.zero()];
    let expected = scalar_logarithm(reference, &lambda, &start);
    let calls = scalar_calls(
        reference,
        &flow,
        &Rational::zero(),
        &Rational::one(),
        None,
        &start,
        &expected,
        &FlowOptions {
            series_order: 24,
            ..truncation_options(30, 10)
        },
    )?;
    both_covered("2^-1184 dlog(4 - x) from 2^1010, 30/10, order 24", calls);
    Ok(())
}

#[test]
fn root_letters_with_a_burst_above_a_faster_mode_complete() -> Result<()> {
    // Gemini's confirmation review of PR #37 (third round): elementary root
    // letters whose logarithmic derivative has a lacunary mode, bursts every
    // four or more terms, next to a faster-decaying one, such as the pole of
    // 2 + x or a term x/1000. A burst at the third-last index rises above the
    // trough of the faster mode in the block before it, so the cube root of
    // the ratio of the two blocks read as growth, and every halving was
    // refused; main completes them in one to five steps. The decay now comes
    // from the previous burst where the last block rises. Unit boundary,
    // principal sheet, both entry points.
    let reference = Precision { bits: 2048 };
    let q = |n: i64, d: i64| Rational::from((n, d));
    let root = |value: &Rational| principal_sqrt(reference, &reference.rational(value));
    let product = |a: &Rational, b: &ComplexFloat| reference.mul(&reference.rational(a), b);
    // (letter, radicand, end, L(0), L(end), digits, guard, series order)
    let quarter = q(1, 4);
    let cases = vec![
        (
            "(2 + x)*r",
            "1 + x^4",
            quarter.clone(),
            reference.i(2),
            product(&q(9, 4), &root(&q(257, 256))),
            16,
            4,
            80,
        ),
        (
            "(2 + x)*r",
            "1 + x^4",
            q(1, 1),
            reference.i(2),
            product(&q(3, 1), &root(&q(2, 1))),
            16,
            4,
            80,
        ),
        (
            "r",
            "(2 + x)*(1 + x^4)",
            quarter.clone(),
            root(&q(2, 1)),
            root(&(&q(9, 4) * &q(257, 256))),
            16,
            4,
            80,
        ),
        (
            "r",
            "(2 + x)*(1 + x^4)",
            q(1, 1),
            root(&q(2, 1)),
            root(&q(6, 1)),
            16,
            4,
            80,
        ),
        (
            "(3 + x)*r",
            "1 + x^7",
            quarter.clone(),
            reference.i(3),
            product(&q(13, 4), &root(&(&q(1, 1) + &q(1, 4).pow(7)))),
            12,
            6,
            48,
        ),
        (
            "(2 + x)*r",
            "1 + x^6",
            quarter.clone(),
            reference.i(2),
            product(&q(9, 4), &root(&(&q(1, 1) + &q(1, 4).pow(6)))),
            16,
            4,
            80,
        ),
        (
            "r",
            "(7 + x)*(256 + x^4)",
            q(1, 1),
            root(&q(7 * 256, 1)),
            root(&q(8 * 257, 1)),
            16,
            4,
            80,
        ),
        (
            "r",
            "1 + x/1000 + (x/4)^9",
            q(1, 1),
            reference.i(1),
            root(&(&(&q(1, 1) + &q(1, 1000)) + &q(1, 4).pow(9))),
            16,
            4,
            80,
        ),
        (
            "r",
            "1 + x/10000 + (x/4)^6",
            q(1, 1),
            reference.i(1),
            root(&(&(&q(1, 1) + &q(1, 10000)) + &q(1, 4).pow(6))),
            16,
            4,
            80,
        ),
    ];
    let start = [reference.i(1), reference.zero()];
    for (letter, radicand, end, first, value, digits, guard, order) in cases {
        let flow = scalar_flow(&["x"], &[(letter, "1")], &[("r", radicand)])?;
        let lambda = reference.log(&reference.div(&value, &first));
        let expected = scalar_logarithm(reference, &lambda, &start);
        let calls = scalar_calls(
            reference,
            &flow,
            &Rational::zero(),
            &end,
            Some(principal(&["r"])),
            &start,
            &expected,
            &FlowOptions {
                series_order: order,
                ..truncation_options(digits, guard)
            },
        )?;
        both_covered(
            &format!("{letter}, r^2 = {radicand} to {end}, {digits}/{guard}, order {order}"),
            calls,
        );
    }
    // The same mode next to a vanishing group: 1 + x/1000 + (x/4)^9 + z r
    // along z = 0.
    let flow = scalar_flow(
        &["x", "z"],
        &[("1 + x/1000 + (x/4)^9 + z*r", "1")],
        &[("r", "1 + x/4")],
    )?;
    let lambda = reference.log(&reference.rational(&(&(&q(1, 1) + &q(1, 1000)) + &q(1, 4).pow(9))));
    let expected = scalar_logarithm(reference, &lambda, &start);
    let calls = rows_calls(
        reference,
        &flow,
        &point(&[("x", "0"), ("z", "0")]),
        &point(&[("x", "1"), ("z", "0")]),
        Some(principal(&["r"])),
        &column(&start),
        &column(&expected),
        &truncation_options(16, 4),
        60,
    )?;
    both_covered("1 + x/1000 + (x/4)^9 + z r along z = 0, 16/4", calls);
    Ok(())
}

#[test]
fn root_letters_with_three_modes_on_consecutive_terms_complete() -> Result<()> {
    // Gemini's confirmation review of PR #37 (fourth round): letters whose
    // logarithmic derivative has three modes falling at different rates, the
    // pole of 2 + x and two root factors, whose terms at the end of an
    // expansion can rise over three consecutive indices while an earlier term
    // of the last six, carried by one half per term, still reaches the last.
    // The refusal of such a rise, added in the fourth round for growth after a
    // decay or a gap, refused every halving; main completes them in one to six
    // steps. It now applies only where the rise ends the block and no earlier
    // term of the last six covers it. Unit boundary, principal sheets, both
    // entry points.
    let reference = Precision { bits: 2048 };
    let q = |n: i64, d: i64| Rational::from((n, d));
    let root = |value: &Rational| principal_sqrt(reference, &reference.rational(value));
    let times = |a: &Rational, b: &ComplexFloat| reference.mul(&reference.rational(a), b);
    let quarter = q(1, 4);
    let power = |k: u64| quarter.pow(k);
    // r^2 = (9 + 4 x^2)(1 + x^5) at 1/4 and at 1.
    let first = &q(37, 4) * &(&q(1, 1) + &power(5));
    // (letter, roots, end, L(0), L(end), digits, guard, series order)
    let cases = vec![
        (
            "(2 + x)*r",
            vec![("r", "(9 + 4*x^2)*(1 + x^5)")],
            quarter.clone(),
            reference.i(6),
            times(&q(9, 4), &root(&first)),
            12,
            6,
            48,
        ),
        (
            "(2 + x)*r",
            vec![("r", "(9 + 4*x^2)*(1 + x^5)")],
            q(1, 1),
            reference.i(6),
            times(&q(3, 1), &root(&q(26, 1))),
            12,
            6,
            48,
        ),
        (
            "r",
            vec![("r", "(2 + x)*(9 + 4*x^2)*(1 + x^5)")],
            quarter.clone(),
            root(&q(18, 1)),
            root(&(&q(9, 4) * &first)),
            12,
            6,
            48,
        ),
        (
            "r",
            vec![("r", "(2 + x)*(9 + 4*x^2)*(1 + x^5)")],
            q(1, 1),
            root(&q(18, 1)),
            root(&q(78, 1)),
            12,
            6,
            48,
        ),
        (
            "(2 + x)*r1*r2",
            vec![("r1", "9 + 4*x^2"), ("r2", "1 + x^5")],
            quarter.clone(),
            reference.i(6),
            times(&q(9, 4), &root(&first)),
            12,
            6,
            48,
        ),
        (
            "(2 + x)*r",
            vec![("r", "(81 + 16*x^4)*(1 + x^3)")],
            quarter.clone(),
            reference.i(18),
            times(&q(9, 4), &root(&(&q(1297, 16) * &q(65, 64)))),
            16,
            8,
            80,
        ),
        (
            "(2 + x)*r",
            vec![("r", "(9 + 4*x^2)*(1 + x^7)")],
            quarter.clone(),
            reference.i(6),
            times(&q(9, 4), &root(&(&q(37, 4) * &(&q(1, 1) + &power(7))))),
            12,
            6,
            48,
        ),
        (
            "(3 + x)*r",
            vec![("r", "(1 + x^6)*(4 + x^2)*(2187 + 128*x^7)")],
            quarter.clone(),
            times(&q(3, 1), &root(&q(4 * 2187, 1))),
            times(
                &q(13, 4),
                &root(
                    &(&(&(&q(1, 1) + &power(6)) * &q(65, 16))
                        * &(&q(2187, 1) + &(&q(128, 1) * &power(7)))),
                ),
            ),
            12,
            6,
            48,
        ),
        (
            "(2 + x)*r",
            vec![("r", "(243 + 32*x^5)*(1 + x^6)")],
            quarter.clone(),
            times(&q(2, 1), &root(&q(243, 1))),
            times(
                &q(9, 4),
                &root(&(&(&q(243, 1) + &q(1, 32)) * &(&q(1, 1) + &power(6)))),
            ),
            16,
            4,
            80,
        ),
        (
            "(9 + 4*x)*r",
            vec![("r", "(243 + 32*x^5)*(1 + x^4)")],
            quarter.clone(),
            times(&q(9, 1), &root(&q(243, 1))),
            times(
                &q(10, 1),
                &root(&(&(&q(243, 1) + &q(1, 32)) * &q(257, 256))),
            ),
            16,
            4,
            80,
        ),
    ];
    let start = [reference.i(1), reference.zero()];
    for (letter, roots, end, initial, value, digits, guard, order) in cases {
        let flow = scalar_flow(&["x"], &[(letter, "1")], &roots)?;
        let names = roots.iter().map(|(name, _)| *name).collect::<Vec<_>>();
        let lambda = reference.log(&reference.div(&value, &initial));
        let expected = scalar_logarithm(reference, &lambda, &start);
        let calls = scalar_calls(
            reference,
            &flow,
            &Rational::zero(),
            &end,
            Some(principal(&names)),
            &start,
            &expected,
            &FlowOptions {
                series_order: order,
                ..truncation_options(digits, guard)
            },
        )?;
        both_covered(
            &format!("{letter}, {roots:?} to {end}, {digits}/{guard}, order {order}"),
            calls,
        );
    }
    Ok(())
}
