//! Collocation transport: exact solutions, planted faults and other engines.
#![cfg(feature = "native")]
#[path = "common/collocation.rs"]
mod common;
use common::*;
use rug::{Complex, Float, Rational, ops::Pow};
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::Mutex;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{AlgebraicKinematicSystem, SquareRoot};
use symbolica_amflow::collocation::*;
use symbolica_amflow::kinematics::KinematicSystem;
use symbolica_amflow::patch_kernel::{
    PatchSpec, PlannedPath, RationalSystem, Transport, TransportConfig, TransportOutcome,
};
use symbolica_amflow::{Error, RunContext};

/// The systems of the tests: 0, 12, 36 and 52 false poles, those of the last at
/// distances down to 0.01 from the way.
fn systems() -> Vec<Mixed> {
    let far = || (q(-1, 2), q(13, 5));
    let near = |r: i64| (q(r, 10), q(1, 100));
    vec![
        Mixed::new(6, far(), 0, vec![], 1),
        Mixed::new(6, far(), 2, vec![], 2),
        Mixed::new(6, far(), 6, vec![], 3),
        Mixed::new(4, far(), 11, vec![near(3), near(5), near(8), near(9)], 4),
    ]
}

/// `(violations, functions, largest true / stated error)` against the exact
/// solution at `x`.
fn compare(system: &Mixed, result: &LaneBoundary, x: &Rational) -> (usize, usize, f64) {
    let (mut violations, mut count, mut worst) = (0, 0, 0.0_f64);
    for (lane, value) in result.lanes.values.iter().enumerate() {
        for (c, exact) in system.exact(x, value).iter().enumerate() {
            let error = difference(&result.values[lane][c], exact);
            violations += usize::from(error > result.errors[lane][c]);
            worst = worst.max(error / result.errors[lane][c]);
            count += 1;
        }
    }
    (violations, count, worst)
}

#[test]
fn false_poles_do_not_limit_the_transport() {
    // Expected: the target is met, no true error above the stated one.
    let lanes = lanes(3);
    for system in systems() {
        let source = system.source(system.walls());
        let start = system.start(&source, &lanes, 60);
        let result = run(&source, &start, &point(1), &options(24)).unwrap();
        let (violations, count, worst) = compare(&system, &result.boundary, &q(1, 1));
        let report = &result.report;
        println!(
            "{} false poles: {} samples, {:.2} digits per point, {} corrections, true/stated {worst:.1e}, met {}",
            system.poles(),
            report.samples,
            report.digits_per_point,
            report.corrections,
            report.target_met
        );
        assert!(report.target_met, "{report:?}");
        assert_eq!((violations, count), (0, 3 * system.n));
        for (lane, scales) in system.scales(&lanes).iter().enumerate() {
            let exact = system.exact(&q(1, 1), &lanes.values[lane]);
            for ((value, exact), scale) in
                result.boundary.values[lane].iter().zip(&exact).zip(scales)
            {
                assert!(difference(value, exact) <= 1e-24 * scale);
            }
        }
    }
}

#[test]
fn a_false_pole_on_the_way_is_harmless_also_at_a_node() {
    // Expected: as without it, with the node moved a little.
    let ends = (q(-1, 2), q(13, 5));
    let regular = Mixed::new(4, ends.clone(), 1, vec![], 5);
    let source = regular.source(regular.walls());
    let start = regular.start(&source, &lanes(1), 60);
    let node = plan(&source, &start, &point(1), &options(20))
        .unwrap()
        .points(0)[3]
        .clone();
    assert!(node > 0 && node < 1);
    let system = Mixed::new(4, ends, 1, vec![(node.clone(), Rational::new())], 5);
    assert!(system.matrix(&node, &q(1, 101)).is_none());
    let source = system.source(system.walls());
    let start = system.start(&source, &lanes(1), 60);
    let plan = plan(&source, &start, &point(1), &options(20)).unwrap();
    assert!(plan.points(0).contains(&node));
    let result = transport(&source, &start, &plan, &RunContext::default()).unwrap();
    assert!(result.report.target_met, "{:?}", result.report);
    assert_eq!(compare(&system, &result.boundary, &q(1, 1)).0, 0);
}

#[test]
fn events_inside_the_line_come_from_the_same_solution() {
    let lanes = lanes(2);
    let system = &systems()[2];
    let source = system.source(system.walls());
    let start = system.start(&source, &lanes, 60);
    let result = run(&source, &start, &point(1), &options(24)).unwrap();
    let mut violations = 0;
    for k in 0..=40 {
        let x = q(k, 40);
        let inside = result.solution.at(&x).unwrap();
        assert_eq!(inside.point, point(x.clone()));
        violations += compare(system, &inside, &x).0;
        for (lane, scales) in system.scales(&lanes).iter().enumerate() {
            let exact = system.exact(&x, &lanes.values[lane]);
            for ((value, exact), scale) in inside.values[lane].iter().zip(&exact).zip(scales) {
                assert!(difference(value, exact) <= 1e-22 * scale, "x = {x}");
            }
        }
    }
    assert_eq!(violations, 0);
    assert!(result.solution.at(&q(41, 40)).is_err());
}

/// A deterministic sign, from a counter.
fn sign(counter: u64) -> i32 {
    let mixed = (counter + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let mixed = (mixed ^ (mixed >> 29)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    if (mixed ^ (mixed >> 32)) & 1 == 0 {
        1
    } else {
        -1
    }
}

/// A declared wall next to the way at which the solution is regular. It makes
/// the planner divide the way.
fn beside(place: Rational, distance: Rational) -> Wall {
    Wall {
        name: "beside".into(),
        form: (Atom::var(parameter()) - Atom::num(place)).pow(2)
            + Atom::num(Rational::from(&distance * &distance)),
    }
}

/// Random relative errors 1e-22 of the start values or of the samples of 40
/// systems; none of the 200 values may lie outside its stated error.
fn random_errors_are_covered(in_samples: bool, divided: bool) {
    let lanes = lanes(1);
    let error = |counter| Float::with_val(BITS, 1e-22) * sign(counter) + 1u32;
    let (mut violations, mut count, mut worst, mut cells) = (0, 0, 0.0_f64, 0);
    let mut samples = 0;
    for seed in 0..40 {
        let system = Mixed::new(5, (q(-1, 3), q(7, 5)), seed % 5, vec![], 100 + seed as u32);
        let mut walls = system.walls();
        if divided {
            walls.push(beside(q(1, 2), q(1, 4)));
        }
        let source = system.faulty_source(walls, move |x, _, matrix| {
            if !in_samples {
                return 0;
            }
            let place = x.to_f64().to_bits();
            for (index, entry) in matrix.iter_mut().flatten().enumerate() {
                *entry *= error(place ^ ((index as u64) << 52) ^ index as u64);
            }
            // 2^-73 instead of the 2^-125 of 24 + 10 digits.
            52
        });
        let mut start = system.start(&source, &lanes, if in_samples { 60 } else { 22 });
        if !in_samples {
            for (index, value) in start.values[0].iter_mut().enumerate() {
                *value *= error((seed * 5 + index) as u64);
            }
        }
        let plan = plan(&source, &start, &point(1), &options(20)).unwrap();
        let result = transport(&source, &start, &plan, &RunContext::default()).unwrap();
        let (above, functions, ratio) = compare(&system, &result.boundary, &q(1, 1));
        violations += above;
        count += functions;
        worst = worst.max(ratio);
        cells = cells.max(result.report.cells);
        samples = samples.max(result.report.samples);
    }
    println!(
        "in samples {in_samples}, {cells} cells, {samples} samples: {violations} of {count} above the stated errors, largest ratio {worst:.2}"
    );
    assert_eq!((violations, count), (0, 200));
    assert_eq!(cells > 1, divided);
    // Samples that cannot become better are no reason to divide a cell: at most
    // two passes with all points. The first version took 2126 and 5687 samples.
    let all = options(20).max_points + options(20).check_points;
    assert!(cells <= 3 && samples <= 2 * all * cells);
}

// Expected of the next four: the factor 8 on the largest of four random solves,
// fixed before these tests, covers the true error of every function.

#[test]
fn stated_errors_cover_random_errors_of_start_values() {
    random_errors_are_covered(false, false);
}

#[test]
fn stated_errors_cover_random_errors_of_samples() {
    random_errors_are_covered(true, false);
}

#[test]
fn stated_errors_cover_random_errors_of_start_values_over_several_cells() {
    random_errors_are_covered(false, true);
}

#[test]
fn stated_errors_cover_random_errors_of_samples_over_several_cells() {
    random_errors_are_covered(true, true);
}

/// The source and the exact start of the decaying solution of `y'' = k^2 y`.
fn decay(k: i64, walls: Vec<Wall>) -> (SampleSource, LaneBoundary) {
    let pattern = BlockPattern::new(2, vec![(0, 1), (1, 0)]).unwrap();
    let source = SampleSource::new(
        "decay",
        pattern,
        walls,
        move |_: &Line, _: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
            out.set_real(0, 0, &Float::with_val(bits, 1))?;
            out.set_real(1, 0, &Float::with_val(bits, k * k))?;
            Ok(SampleReport::default())
        },
    );
    let start = vec![vec![
        Complex::with_val(BITS, 1),
        Complex::with_val(BITS, -k),
    ]];
    let mut start = LaneBoundary::supplied(&source, point(0), lanes(1), start, 60);
    start.errors = vec![vec![0.0; 2]];
    (source, start)
}

#[test]
fn exact_input_reaches_many_digits_over_several_cells() {
    // Expected: exact samples and start values give 32 digits, also where the
    // other solution grows by exp(40) and the way has several cells. The first
    // version stated defects of 2e-28 and 2e-31 here, with true errors below
    // 1e-40: a cell did not know how much the rest of the way enlarges its
    // error, and the factor of the estimate entered in every cell.
    let check = |result: &LaneTransport, cells: usize| {
        let report = &result.report;
        println!(
            "{} cells, {} samples, {} bits, defect {:?}",
            report.cells, report.samples, report.working_bits, report.defect
        );
        assert!(report.target_met && report.cells >= cells, "{report:?}");
    };
    let (source, start) = decay(40, vec![beside(q(1, 2), q(1, 20))]);
    let result = run(&source, &start, &point(1), &options(32)).unwrap();
    check(&result, 4);
    let exact = Complex::with_val(BITS, Float::with_val(BITS, -40).exp());
    assert!(difference(&result.boundary.values[0][0], &exact) <= result.boundary.errors[0][0]);

    let system = &systems()[3];
    let mut walls = system.walls();
    walls.extend([beside(q(1, 4), q(1, 50)), beside(q(3, 4), q(1, 50))]);
    let source = system.source(walls);
    let mut start = system.start(&source, &lanes(1), 60);
    start.errors = vec![vec![0.0; system.n]];
    let result = run(&source, &start, &point(1), &options(32)).unwrap();
    check(&result, 8);
    assert_eq!(compare(system, &result.boundary, &q(1, 1)).0, 0);
}

#[test]
fn the_reserve_of_one_transport_plans_the_next() {
    // Expected: with the reserve that a transport to 24 digits reports, and three
    // digits for the unevenness of the errors, the first points are enough for
    // 16, 24 and 32 digits; with 20 digits less they are not. (The
    // report is up to 13 digits too large where rounding stopped the gain.)
    for system in systems() {
        let source = system.source(system.walls());
        let mut start = system.start(&source, &lanes(1), 60);
        start.errors = vec![vec![0.0; system.n]];
        let transport = |digits, reserve_digits| {
            let options = CollocationOptions {
                reserve_digits,
                ..options(digits)
            };
            let first = plan(&source, &start, &point(1), &options)
                .unwrap()
                .points(0);
            let report = run(&source, &start, &point(1), &options).unwrap().report;
            assert!(report.target_met);
            (report, first.len())
        };
        let needed = transport(24, 9).0.reserve_digits;
        let reserve = needed.ceil() as u32 + 3;
        for digits in [16, 24, 32] {
            let (report, first) = transport(digits, reserve);
            println!(
                "{} false poles, {digits} digits: reserve {needed:.1}, {first} points planned, {} taken",
                system.poles(),
                report.samples
            );
            assert_eq!(report.samples, first);
            let (report, first) = transport(digits, reserve.saturating_sub(20));
            assert!(reserve < 20 || report.samples > first);
        }
    }
}

#[test]
fn a_cell_with_too_few_points_is_divided() {
    // Expected: the target is met for every limit of points, unless all 16 cells
    // are used, and then the report asks for more points.
    // An earlier version stopped at nine of these limits with the target missed,
    // when the last coefficients were small and the defects still fell.
    let mut met = 0;
    for system in &systems()[1..] {
        let source = system.source(system.walls());
        let mut start = system.start(&source, &lanes(1), 60);
        start.errors = vec![vec![0.0; system.n]];
        for max_points in (24..=48).step_by(2) {
            let options = CollocationOptions {
                max_points,
                ..options(20)
            };
            let report = run(&source, &start, &point(1), &options).unwrap().report;
            if report.target_met {
                assert_eq!(report.shortfall, None);
                met += 1;
            } else {
                assert_eq!(report.cells, 16, "{max_points} points: {report:?}");
                assert_eq!(report.shortfall, Some(Shortfall::Points));
            }
        }
    }
    println!("target met for {met} of 39 limits");
    assert!(met >= 38);
}

#[test]
fn a_missed_target_says_what_helps() {
    // Expected: every kind of failure is named, and what the name asks for cures
    // it.
    let system = &systems()[3];
    let source = system.source(system.walls());
    let mut exact = system.start(&source, &lanes(1), 60);
    exact.errors = vec![vec![0.0; system.n]];
    let shortfall = |source: &SampleSource, start: &LaneBoundary, options: &CollocationOptions| {
        run(source, start, &point(1), options).map(|result| result.report)
    };

    // Start values.
    let start = system.start(&source, &lanes(1), 18);
    let report = shortfall(&source, &start, &options(20)).unwrap();
    assert_eq!(report.shortfall, Some(Shortfall::StartValues));
    let digits = report.start_digits.unwrap().ceil() as u32 + 1;
    let start = system.start(&source, &lanes(1), digits);
    assert!(shortfall(&source, &start, &options(20)).unwrap().target_met);

    // Points: one cell may not be divided and has a few points too few.
    let few = |max_points| CollocationOptions {
        max_points,
        max_cells: 1,
        ..options(20)
    };
    let missed = (40..=66)
        .filter_map(|points| shortfall(&source, &exact, &few(points)).ok())
        .filter(|report| !report.target_met)
        .collect::<Vec<_>>();
    assert!(!missed.is_empty());
    for report in &missed {
        assert_eq!(report.shortfall, Some(Shortfall::Points), "{report:?}");
    }
    assert!(shortfall(&source, &exact, &few(120)).unwrap().target_met);
    let divided = CollocationOptions {
        max_cells: 16,
        ..few(40)
    };
    assert!(shortfall(&source, &exact, &divided).unwrap().target_met);

    // Samples: errors of 1e-21 that the supplier does not mention.
    let noisy = system.faulty_source(system.walls(), |x, _, matrix| {
        for (index, entry) in matrix.iter_mut().flatten().enumerate() {
            let counter = x.to_f64().to_bits() ^ ((index as u64) << 52) ^ index as u64;
            *entry *= Float::with_val(BITS, 1e-21) * sign(counter) + 1u32;
        }
        0
    });
    let report = shortfall(&noisy, &exact, &options(20)).unwrap();
    assert_eq!(report.shortfall, Some(Shortfall::Samples), "{report:?}");
}

#[test]
fn an_error_of_a_sample_names_its_point() {
    let source = SampleSource::new(
        "failing",
        BlockPattern::new(1, vec![(0, 0)]).unwrap(),
        vec![],
        |_: &Line, _: &LaneSet, x: &Rational, bits, out: &mut SampleValues| {
            if *x == 1 {
                return Err(Error::Numerical("no value".into()));
            }
            out.set_real(0, 0, &Float::new(bits))?;
            Ok(SampleReport::default())
        },
    );
    let start = LaneBoundary::supplied(
        &source,
        point(0),
        lanes(1),
        vec![vec![Complex::with_val(BITS, 1)]],
        60,
    );
    let error = run(&source, &start, &point(1), &options(20)).unwrap_err();
    assert!(
        error.to_string().contains("sample at x = 1: no value"),
        "{error}"
    );
}

#[test]
fn too_few_guard_digits_are_replaced() {
    // Expected: without guard digits the growth of the rounding errors costs the
    // target; the repetition with longer numbers meets it.
    let system = &systems()[3];
    let source = system.source(system.walls());
    let start = system.start(&source, &lanes(1), 60);
    let options = CollocationOptions {
        guard_digits: 0,
        ..options(24)
    };
    let result = run(&source, &start, &point(1), &options).unwrap();
    println!("{} bits", result.report.working_bits);
    assert!(result.report.target_met);
    assert_eq!(result.report.growth.len(), system.n);
    assert_eq!(compare(system, &result.boundary, &q(1, 1)).0, 0);
}

#[test]
fn guard_digits_are_added_although_the_start_values_miss_the_target() {
    // Expected: without guard digits rounding costs more than start values that are a little
    // worse than the target. The repetition with longer numbers leaves only their error, and
    // what is stated covers the true one.
    let system = &systems()[3];
    let source = system.source(system.walls());
    let options = CollocationOptions {
        guard_digits: 0,
        ..options(24)
    };
    for digits in 20..=30 {
        let start = system.start(&source, &lanes(1), digits);
        let result = run(&source, &start, &point(1), &options).unwrap();
        let report = &result.report;
        let largest = |errors: &[f64]| errors.iter().copied().fold(0.0, f64::max);
        let (own, inherited) = (largest(&report.defect), largest(&report.inherited));
        println!("{digits} digits: own {own:.1e}, inherited {inherited:.1e}");
        assert!(own <= inherited.max(1e-24), "{digits} digits: {report:?}");
        assert!(matches!(
            report.shortfall,
            None | Some(Shortfall::StartValues)
        ));
        assert_eq!(compare(system, &result.boundary, &q(1, 1)).0, 0);
    }
}

#[test]
fn a_small_solution_next_to_a_growing_one_needs_long_factors() {
    // y_1' = y_2, y_2' = 1600 y_1 with y_1 = exp(-40 x); the other solution grows
    // by exp(40) = 2e17. Expected: binary64 factors do not suffice, the long ones
    // do, and the growth is reported. In one cell the points do not show how errors grow
    // between them: no target without the statement `nothing_nearer`, and a refusal with it.
    // More cells show it.
    let pattern = BlockPattern::new(2, vec![(0, 1), (1, 0)]).unwrap();
    let source = SampleSource::new(
        "decay",
        pattern,
        vec![],
        |_: &Line, _: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
            out.set_real(0, 0, &Float::with_val(bits, 1))?;
            out.set_real(1, 0, &Float::with_val(bits, 1600))?;
            Ok(SampleReport::default())
        },
    );
    let start = vec![vec![
        Complex::with_val(BITS, 1),
        Complex::with_val(BITS, -40),
    ]];
    let start = LaneBoundary::supplied(&source, point(0), lanes(1), start, 60);
    let options = |max_cells, nothing_nearer| CollocationOptions {
        guard_digits: 30,
        max_cells,
        nothing_nearer,
        ..options(20)
    };
    let refused = run(&source, &start, &point(1), &options(1, Some(0.2))).unwrap_err();
    assert!(
        matches!(&refused, Error::Accuracy(why) if why.contains("how the errors grow")),
        "{refused}"
    );
    for (max_cells, nothing_nearer) in [(1, None), (16, Some(0.2))] {
        let options = options(max_cells, nothing_nearer);
        let result = run(&source, &start, &point(1), &options).unwrap();
        let report = &result.report;
        println!("{report:?}");
        let stated = nothing_nearer.is_some();
        assert_eq!(report.target_met, stated);
        assert_eq!(report.error_growth == ErrorGrowth::Tested, stated);
        let shortfall = (!stated).then_some(Shortfall::ClosePoles);
        assert_eq!(report.shortfall, shortfall);
        assert!(stated || report.long_blocks > 0);
        assert!(
            report
                .growth
                .iter()
                .all(|growth| (1e16..1e20).contains(growth))
        );
        let exact = Complex::with_val(BITS, Float::with_val(BITS, -40).exp());
        let error = difference(&result.boundary.values[0][0], &exact);
        assert!(error <= result.boundary.errors[0][0] && error < 1e-20);
    }
}

#[test]
fn the_digits_of_the_start_are_known_in_advance() {
    let system = &systems()[1];
    let source = system.source(system.walls());
    let start = system.start(&source, &lanes(1), 60);
    let plan = plan(&source, &start, &point(1), &options(24)).unwrap();
    let context = RunContext::default();
    let early = required_start_digits(&source, &start, &plan, &context).unwrap();
    let late = transport(&source, &start, &plan, &context)
        .unwrap()
        .report
        .start_digits;
    assert!((early - late.unwrap()).abs() < 0.7, "{early} {late:?}");
}

/// `Y = (1, 1 + 1e-12 w)` with `w = ((x - 2/5)^2 + d^2)^(1/4)`: a true branch
/// point of the size `1e-12` at the distance `d` from the way.
fn small_branch_point(distance: Rational) -> (SampleSource, LaneBoundary, Complex) {
    let square = |x: &Rational| {
        let u = x.clone() - q(2, 5);
        Rational::from(&u * &u) + Rational::from(&distance * &distance)
    };
    let value = |x: Rational| {
        let w = Float::with_val(BITS, square(&x)).sqrt().sqrt();
        Complex::with_val(BITS, w * Float::with_val(BITS, 1e-12) + 1u32)
    };
    let (first, last) = (value(Rational::new()), value(q(1, 1)));
    let d = distance.clone();
    let pattern = BlockPattern::new(2, vec![(1, 0), (1, 1)]).unwrap();
    let source = SampleSource::new(
        "small branch point",
        pattern,
        vec![],
        move |_: &Line, _: &LaneSet, x: &Rational, bits, out: &mut SampleValues| {
            let u = x.clone() - q(2, 5);
            let r = Rational::from(&u * &u) + Rational::from(&d * &d);
            if r == 0 {
                return Ok(SampleReport {
                    pole: true,
                    ..Default::default()
                });
            }
            let slope = Float::with_val(bits, u / (r * 2));
            out.set_real(1, 0, &slope)?;
            out.set_real(0, 0, &-slope)?;
            Ok(SampleReport::default())
        },
    );
    let one = Complex::with_val(BITS, 1);
    let start = LaneBoundary::supplied(&source, point(0), lanes(1), vec![vec![one, first]], 60);
    (source, start, last)
}

#[test]
fn a_small_true_branch_point_on_the_way_is_refused() {
    // Expected: no convergence and a refusal, whatever the number of cells.
    let (source, start, _) = small_branch_point(Rational::new());
    for max_cells in [1, 16] {
        let options = CollocationOptions {
            max_cells,
            ..options(20)
        };
        let error = run(&source, &start, &point(1), &options).unwrap_err();
        assert!(matches!(error, Error::Accuracy(_)), "{error}");
    }
    // Below its size the solution shows nothing. `options` states that no singular point is near,
    // which is not true here, and the growth of errors shows it. Without the statement there is a
    // result, and no target.
    let error = run(&source, &start, &point(1), &options(8)).unwrap_err();
    assert!(matches!(error, Error::Accuracy(_)), "{error}");
    let options = CollocationOptions {
        nothing_nearer: None,
        ..options(8)
    };
    let result = run(&source, &start, &point(1), &options).unwrap();
    assert!(!result.report.target_met);
    assert_eq!(result.report.shortfall, Some(Shortfall::ClosePoles));
}

#[test]
fn a_true_branch_point_next_to_the_way_is_refused_or_resolved() {
    // Expected: without a division of the way a refusal; with it the target may
    // be met, but then the value must be right.
    for distance in [q(1, 1000), q(1, 30)] {
        let (source, start, last) = small_branch_point(distance);
        for max_cells in [1, 16] {
            let options = CollocationOptions {
                max_cells,
                ..options(20)
            };
            match run(&source, &start, &point(1), &options) {
                Err(Error::Accuracy(_)) => {}
                Err(error) => panic!("{error}"),
                Ok(result) => {
                    let error = difference(&result.boundary.values[0][1], &last);
                    println!(
                        "{max_cells} cells allowed, {} used: {error:.1e}",
                        result.report.cells
                    );
                    assert!(error <= result.boundary.errors[0][1]);
                    assert!(!result.report.target_met || error < 1e-20);
                }
            }
        }
    }
}

#[test]
fn a_wall_on_the_way_is_refused_by_name_and_without_it_by_convergence() {
    let system = Mixed::new(3, (q(-1, 2), q(13, 5)), 1, vec![], 6);
    let source = system.source(system.walls());
    let start = system.start(&source, &lanes(1), 60);
    for target in [q(3, 1), q(13, 5)] {
        let error = plan(&source, &start, &point(target), &options(20)).unwrap_err();
        assert!(error.to_string().contains("wall b"), "{error}");
    }
    let blind = system.source(vec![]);
    let error = run(&blind, &start, &point(3), &options(20)).unwrap_err();
    assert!(matches!(error, Error::Accuracy(_)), "{error}");
}

#[test]
fn one_wrong_entry_at_one_point_is_covered_by_the_stated_error() {
    // Expected: a change by 1e-15 at the end, which every plan uses, is never
    // hidden: the way is refused, or the stated error covers the change.
    let system = &systems()[1];
    let good = system.source(system.walls());
    let start = system.start(&good, &lanes(1), 60);
    for place in [
        q(1, 1),
        plan(&good, &start, &point(1), &options(20))
            .unwrap()
            .points(0)[7]
            .clone(),
    ] {
        let bad = system.faulty_source(system.walls(), move |x, _, matrix| {
            if *x == place {
                matrix[2][3] *= Float::with_val(BITS, 1e-15) + 1u32;
            }
            0
        });
        for max_cells in [1, 16] {
            let options = CollocationOptions {
                max_cells,
                ..options(20)
            };
            match run(&bad, &start, &point(1), &options) {
                Err(Error::Accuracy(_)) => {}
                Err(error) => panic!("{error}"),
                Ok(result) => {
                    let (violations, _, worst) = compare(system, &result.boundary, &q(1, 1));
                    println!("met {}, true/stated {worst:.1e}", result.report.target_met);
                    assert_eq!(violations, 0);
                }
            }
        }
    }
}

#[test]
fn lanes_exchanged_at_one_point_are_seen_and_everywhere_are_not() {
    // Expected: at one point no convergence or an error that covers the change;
    // everywhere target_met with the solution of the other lane's equations. The
    // documentation states this limit.
    let system = &systems()[1];
    let good = system.source(system.walls());
    let lanes = lanes(2);
    let start = system.start(&good, &lanes, 60);
    let place = plan(&good, &start, &point(1), &options(20))
        .unwrap()
        .points(0)[7]
        .clone();
    let undisturbed = run(&good, &start, &point(1), &options(20)).unwrap().report;
    for (everywhere, max_cells) in [(false, 1), (false, 16), (true, 16)] {
        let (values, place, own) = (lanes.values.clone(), place.clone(), system.clone());
        let bad = system.faulty_source(system.walls(), move |x, lane, matrix| {
            if everywhere || *x == place {
                *matrix = own.matrix(x, &values[1 - lane]).expect("no pole");
            }
            0
        });
        let options = CollocationOptions {
            max_cells,
            ..options(20)
        };
        // Both lanes start at x = 0 from the same values.
        match run(&bad, &start, &point(1), &options) {
            Err(Error::Accuracy(message)) => {
                println!("everywhere {everywhere}, {max_cells} cells: {message}");
                assert!(!everywhere);
            }
            Err(error) => panic!("{error}"),
            Ok(result) => {
                let (violations, _, worst) = compare(system, &result.boundary, &q(1, 1));
                let report = &result.report;
                println!(
                    "everywhere {everywhere}, {max_cells} cells: {} samples instead of {}, met {}, true/stated {worst:.1e}",
                    report.samples, undisturbed.samples, report.target_met
                );
                assert_eq!(violations > 0, everywhere);
                if everywhere {
                    assert!(report.target_met);
                } else {
                    // Seen: the way was divided, which leaves the point out.
                    assert!(!report.target_met || report.samples > undisturbed.samples);
                }
            }
        }
    }
}

#[test]
fn a_wrong_start_value_is_seen_from_a_second_start_only() {
    // Expected: target_met, although the end is wrong by about 1e-15. The
    // documentation states this limit.
    let system = &systems()[1];
    let source = system.source(system.walls());
    let mut start = system.start(&source, &lanes(1), 60);
    start.values[0][0] *= Float::with_val(BITS, 1e-15) + 1u32;
    let wrong = run(&source, &start, &point(1), &options(20)).unwrap();
    assert!(wrong.report.target_met);
    assert!(compare(system, &wrong.boundary, &q(1, 1)).0 > 0);
    let second = system.boundary(&source, &lanes(1), &q(-1, 4), 60);
    let right = run(&source, &second, &point(1), &options(20)).unwrap();
    assert!(right.report.target_met);
    let seen = (0..system.n).any(|c| {
        difference(&right.boundary.values[0][c], &wrong.boundary.values[0][c])
            > 100.0 * (right.boundary.errors[0][c] + wrong.boundary.errors[0][c])
    });
    assert!(seen);
}

#[test]
fn values_of_other_equations_points_or_lanes_are_refused() {
    let system = &systems()[0];
    let source = system.source(system.walls());
    let lanes = lanes(2);
    let start = system.start(&source, &lanes, 60);
    let plan = plan(&source, &start, &point(1), &options(10)).unwrap();
    let refused = |start: &LaneBoundary| {
        matches!(
            transport(&source, start, &plan, &RunContext::default()),
            Err(Error::InvalidInput(_))
        )
    };
    assert!(!refused(&start));
    let mut exchanged = start.clone();
    exchanged.values.swap(0, 1);
    exchanged.errors.swap(0, 1);
    exchanged.lanes.values.swap(0, 1);
    assert!(refused(&exchanged));
    let mut elsewhere = start.clone();
    elsewhere.point = point(q(1, 9));
    assert!(refused(&elsewhere));
    let mut other = start.clone();
    other.identity.push('x');
    assert!(refused(&other));
    let mut short = start.clone();
    short.values[1].pop();
    assert!(refused(&short));
    let mut broken = start.clone();
    broken.errors[0][0] = f64::NAN;
    assert!(refused(&broken));
}

#[test]
fn errors_that_grow_after_a_good_cell_are_made_smaller_there() {
    // y = e^(-k x) of y'' = k^2 y, with y_1' = u^7 y_2 and u = x + 1/5, start
    // values exact. The error of the first cell grows with e^(k x) in the second.
    // Expected: 32 digits of the largest modulus on the way, which is that of the
    // start, however good the first cell was without the growth.
    for k in [33, 36] {
        let pattern = BlockPattern::new(2, vec![(0, 1), (1, 0), (1, 1)]).unwrap();
        let source = SampleSource::new(
            "growth",
            pattern,
            vec![],
            move |_: &Line, _: &LaneSet, x: &Rational, bits, out: &mut SampleValues| {
                let u = Float::with_val(bits + 60, x + q(1, 5));
                let power = Float::with_val(bits + 60, rug::ops::Pow::pow(&u, 7));
                out.set_real(0, 0, &power)?;
                out.set_real(1, 0, &(Float::with_val(bits + 60, k * k) / &power))?;
                out.set_real(2, 0, &(Float::with_val(bits + 60, -7) / &u))?;
                Ok(SampleReport::default())
            },
        );
        let exact = |x: i64| {
            let u = Float::with_val(BITS, q(5 * x + 1, 5));
            let y = Float::with_val(BITS, -k * x).exp();
            let slope =
                Float::with_val(BITS, &y * -k) / Float::with_val(BITS, rug::ops::Pow::pow(&u, 7));
            [y, slope].map(|v| Complex::with_val(BITS, v))
        };
        let start = vec![exact(0).to_vec()];
        let mut start = LaneBoundary::supplied(&source, point(0), lanes(1), start, 60);
        start.errors = vec![vec![0.0; 2]];
        let result = run(&source, &start, &point(1), &options(32)).unwrap();
        assert!(result.report.reserve_digits.is_finite());
        assert!(result.report.target_met, "k = {k}: {:?}", result.report);
        for (c, exact) in exact(1).iter().enumerate() {
            let error = difference(&result.boundary.values[0][c], exact);
            assert!(error <= result.boundary.errors[0][c], "k = {k}, {c}");
            let largest = start.values[0][c].real().to_f64().abs();
            assert!(error <= 1e-32 * largest, "k = {k}, {c}");
        }
    }
}

#[test]
fn functions_of_very_different_size_keep_their_relative_digits() {
    // Expected: with the functions multiplied by 2^(+-400) the same relative
    // values; every number has its own exponent.
    let system = &systems()[1];
    let powers = [400, -400, 0, 250, -120, 399];
    let source = system.faulty_source(system.walls(), move |_, _, matrix| {
        for (row, a) in matrix.iter_mut().zip(powers) {
            for (entry, b) in row.iter_mut().zip(powers) {
                *entry <<= a - b;
            }
        }
        0
    });
    let mut start = system.start(&source, &lanes(1), 60);
    for (value, power) in start.values[0].iter_mut().zip(powers) {
        *value <<= power;
    }
    for (error, power) in start.errors[0].iter_mut().zip(powers) {
        *error *= 2_f64.powi(power);
    }
    let result = run(&source, &start, &point(1), &options(20)).unwrap();
    assert!(result.report.long_blocks == 0);
    let exact = system.exact(&q(1, 1), &q(1, 101));
    let scales = &system.scales(&lanes(1))[0];
    for (c, power) in powers.into_iter().enumerate() {
        let value = Complex::with_val(BITS, &result.boundary.values[0][c] >> power);
        assert!(difference(&value, &exact[c]) < 1e-20 * scales[c], "{c}");
    }
}

#[test]
fn every_number_of_threads_gives_the_same_bits() {
    let system = &systems()[3];
    let source = system.source(system.walls());
    let start = system.start(&source, &lanes(4), 40);
    let results = [1, 2, 5].map(|threads| {
        let options = CollocationOptions {
            threads,
            ..options(24)
        };
        run(&source, &start, &point(1), &options).unwrap()
    });
    for other in &results[1..] {
        assert_eq!(other.boundary.values, results[0].boundary.values);
        assert_eq!(other.boundary.errors, results[0].boundary.errors);
        assert_eq!(other.report, results[0].report);
        let x = q(3, 7);
        let [a, b] = [other, &results[0]].map(|r| r.solution.at(&x).unwrap());
        assert_eq!((a.values, a.errors), (b.values, b.errors));
    }
}

/// A supplier that takes the points it is asked for in groups, the last first.
struct Grouped<'a> {
    source: &'a SampleSource,
    size: usize,
    calls: Mutex<Vec<usize>>,
}

struct GroupedLine<'a> {
    line: Box<dyn LineConnection + 'a>,
    source: &'a Grouped<'a>,
}

impl ConnectionSource for Grouped<'_> {
    fn identity(&self) -> &str {
        self.source.identity()
    }
    fn dimension(&self) -> usize {
        self.source.dimension()
    }
    fn walls(&self) -> &[Wall] {
        self.source.walls()
    }
    fn on_line<'a>(
        &'a self,
        line: &Line,
        lanes: &LaneSet,
    ) -> symbolica_amflow::Result<Box<dyn LineConnection + 'a>> {
        Ok(Box::new(GroupedLine {
            line: self.source.on_line(line, lanes)?,
            source: self,
        }))
    }
}

impl LineConnection for GroupedLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        self.line.pattern()
    }
    fn sample(
        &self,
        _: &Rational,
        _: u32,
        _: &mut SampleValues,
    ) -> symbolica_amflow::Result<SampleReport> {
        panic!("the transport asks for all points of a level together")
    }
    fn sample_many(
        &self,
        points: &[Rational],
        bits: u32,
        _: usize,
        _: &RunContext,
        out: &mut [SampleValues],
    ) -> symbolica_amflow::Result<Vec<SampleReport>> {
        self.source.calls.lock().unwrap().push(points.len());
        let mut reports = vec![SampleReport::default(); points.len()];
        let size = self.source.size;
        let groups = points.chunks(size).zip(out.chunks_mut(size));
        for ((points, out), reports) in groups.zip(reports.chunks_mut(size)).rev() {
            for ((x, out), report) in points.iter().zip(out).zip(reports) {
                *report = self.line.sample(x, bits, out)?;
            }
        }
        Ok(reports)
    }
}

#[test]
fn every_division_of_the_points_gives_the_same_bits() {
    // Expected: the same bits for groups of 1, 3 and 8 as from single samples,
    // one call for the start, one for the first level, and one of one point for a
    // pole at a node.
    let system = &systems()[3];
    let lanes = lanes(3);
    let good = system.source(system.walls());
    let start = system.start(&good, &lanes, 40);
    let first = plan(&good, &start, &point(1), &options(24))
        .unwrap()
        .points(0);
    for pole in [None, Some(first[5].clone())] {
        let source = match pole.clone() {
            None => system.source(system.walls()),
            Some(pole) => system.source_with_pole(system.walls(), pole),
        };
        let single = run(&source, &start, &point(1), &options(24)).unwrap();
        for size in [1, 3, 8] {
            let grouped = Grouped {
                source: &source,
                size,
                calls: Mutex::default(),
            };
            let result = run(&grouped, &start, &point(1), &options(24)).unwrap();
            assert_eq!(result.boundary.values, single.boundary.values);
            assert_eq!(result.boundary.errors, single.boundary.errors);
            assert_eq!(result.report, single.report);
            let calls = grouped.calls.into_inner().unwrap();
            // The test of the start for a pole comes first.
            assert_eq!(calls[0], 1);
            assert_eq!(calls[1], first.len());
            assert_eq!(calls.get(2) == Some(&1), pole.is_some());
        }
    }
}

#[test]
fn stored_samples_choose_the_points() {
    let system = &systems()[1];
    let source = system.source(system.walls());
    let start = system.start(&source, &lanes(2), 60);
    let options = options(20);
    let plan = plan(&source, &start, &point(1), &options).unwrap();
    let line = Line {
        from: point(0),
        to: point(1),
    };
    // In any order, and some more than the transport needs.
    let mut points = plan.points(10);
    points.sort_unstable();
    let table = TabulatedSource::record(&source, &line, &lanes(2), points, 160).unwrap();
    let result = run(&table, &start, &point(1), &options).unwrap();
    assert!(result.report.target_met);
    assert_eq!(compare(system, &result.boundary, &q(1, 1)).0, 0);
    // Another line, other lanes and more bits than stored.
    assert!(run(&table, &start, &point(q(1, 2)), &options).is_err());
    let exchanged = LaneSet {
        values: lanes(2).values.into_iter().rev().collect(),
        ..lanes(2)
    };
    let other = system.start(&source, &exchanged, 60);
    assert!(run(&table, &other, &point(1), &options).is_err());
    let more = CollocationOptions {
        digits: 50,
        ..options.clone()
    };
    assert!(matches!(
        run(&table, &start, &point(1), &more),
        Err(Error::Accuracy(_))
    ));
    let few = TabulatedSource::record(
        &source,
        &line,
        &lanes(2),
        plan.points(0)[..12].to_vec(),
        160,
    );
    assert!(!run(&few.unwrap(), &start, &point(1), &options).is_ok_and(|r| r.report.target_met));
}

fn atom(text: &str) -> Atom {
    Atom::parse(text, "collocation_test", Default::default()).unwrap()
}

fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => panic!("{text}"),
    }
}

#[test]
fn several_variables_and_a_pole_in_the_lane_parameter() {
    // F = s^eps (1 + s + t)^(1 / (10 eps)), Y = (F, t F, s F + t).
    let (s, t) = (symbol("s"), symbol("t"));
    let matrix = |rows: [[&str; 4]; 4]| {
        rows.iter()
            .map(|row| row.iter().map(|e| atom(e)).collect())
            .collect::<Vec<Vec<Atom>>>()
    };
    let ds = "eps/s+1/(10*eps*(1+s+t))";
    let dt = "1/(10*eps*(1+s+t))";
    let whole = format!("1+s*({ds})");
    let part = format!("s*({dt})");
    let system = KinematicSystem {
        epsilon: lane_parameter(),
        derivatives: BTreeMap::from([
            (
                s,
                matrix([
                    [ds, "0", "0", "0"],
                    ["0", ds, "0", "0"],
                    [&whole, "0", "0", "0"],
                    ["0", "0", "0", "0"],
                ]),
            ),
            (
                t,
                matrix([
                    [dt, "0", "0", "0"],
                    ["1", dt, "0", "0"],
                    [&part, "0", "0", "1"],
                    ["0", "0", "0", "0"],
                ]),
            ),
        ]),
    };
    let walls = [("s", "s"), ("sum", "1+s+t")].map(|(name, form)| Wall {
        name: name.into(),
        form: atom(form),
    });
    let source = ExplicitSource::from_kinematic(&system, walls.into(), 1).unwrap();
    let place = |a: Rational, b: Rational| ExactPoint::real([(s, a), (t, b)]);
    let exact = |a: Rational, b: Rational, eps: &Rational| {
        let f = |x: &Rational| Float::with_val(BITS, x);
        let sum = Rational::from(&a + &b) + 1;
        let power = Rational::from(eps * 10).recip();
        let value = (f(&a).ln() * eps + f(&sum).ln() * power).exp();
        let second = Float::with_val(BITS, &value * &b);
        let third = Float::with_val(BITS, &value * &a) + &b;
        [value, second, third, Float::with_val(BITS, 1)]
            .map(|x| Complex::with_val(BITS, x))
            .to_vec()
    };
    let lanes = LaneSet {
        parameter: lane_parameter(),
        values: vec![q(1, 7), q(-1, 11), q(3, 100)],
    };
    let values = |a: Rational, b: Rational| {
        lanes
            .values
            .iter()
            .map(|eps| exact(a.clone(), b.clone(), eps))
            .collect::<Vec<_>>()
    };
    let start = LaneBoundary::supplied(
        &source,
        place(q(1, 3), q(2, 1)),
        lanes.clone(),
        values(q(1, 3), q(2, 1)),
        60,
    );
    let result = run(&source, &start, &place(q(5, 2), q(-1, 2)), &options(25)).unwrap();
    assert!(result.report.target_met, "{:?}", result.report);
    for (lane, exact) in values(q(5, 2), q(-1, 2)).iter().enumerate() {
        for (c, exact) in exact.iter().enumerate() {
            assert!(
                difference(&result.boundary.values[lane][c], exact)
                    <= result.boundary.errors[lane][c] + 1e-60
            );
        }
    }
    // A wall in two variables, met between two allowed points.
    let error = plan(&source, &start, &place(q(-1, 5), q(2, 1)), &options(25)).unwrap_err();
    assert!(error.to_string().contains("wall s"), "{error}");
    let complex = Line {
        from: start.point.clone(),
        to: ExactPoint(BTreeMap::from([
            (s, (q(-1, 1), q(1, 1))),
            (t, (q(1, 1), q(-1, 3))),
        ])),
    };
    let result = run(&source, &start, &complex.to, &options(25)).unwrap();
    assert!(result.report.target_met);
    let log = |re: Rational, im: Rational| Complex::with_val(BITS, (re, im)).ln();
    for (lane, eps) in lanes.values.iter().enumerate() {
        let power = Rational::from(eps * 10).recip();
        let sum = log(q(-1, 1), q(1, 1)) * eps + log(q(1, 1), q(2, 3)) * power;
        assert!(
            difference(&result.boundary.values[lane][0], &sum.exp())
                <= result.boundary.errors[lane][0]
        );
    }
}

#[test]
fn square_roots_take_their_principal_values_and_are_walls() {
    // Y = (1, eps log((1 + r) / (1 - r))), r = sqrt(s).
    let s = symbol("s");
    let root = symbol("r");
    let system = AlgebraicKinematicSystem {
        epsilon: lane_parameter(),
        derivatives: BTreeMap::from([(
            s,
            vec![
                vec![Atom::new(), Atom::new()],
                vec![atom("eps/(r*(1-s))"), Atom::new()],
            ],
        )]),
        roots: vec![SquareRoot {
            symbol: root,
            radicand: atom("s"),
        }],
    };
    let walls = vec![Wall {
        name: "one".into(),
        form: atom("1-s"),
    }];
    let source = ExplicitSource::from_algebraic(&system, walls, 1).unwrap();
    assert_eq!(source.walls().len(), 2);
    let place = |a: Rational| ExactPoint::real([(s, a)]);
    let exact = |a: &Rational| {
        let r = Complex::with_val(BITS, a).sqrt();
        let quotient = Complex::with_val(BITS, &r + 1u32) / (Complex::with_val(BITS, -&r) + 1u32);
        vec![Complex::with_val(BITS, 1), quotient.ln() / 10u32]
    };
    let lanes = LaneSet {
        parameter: lane_parameter(),
        values: vec![q(1, 10)],
    };
    for (from, to) in [(q(1, 9), q(4, 5)), (q(-3, 1), q(-1, 7))] {
        let start = LaneBoundary::supplied(
            &source,
            place(from.clone()),
            lanes.clone(),
            vec![exact(&from)],
            60,
        );
        let result = run(&source, &start, &place(to.clone()), &options(25)).unwrap();
        assert!(result.report.target_met);
        assert!(
            difference(&result.boundary.values[0][1], &exact(&to)[1])
                <= result.boundary.errors[0][1]
        );
        let error = plan(&source, &start, &place(-to), &options(25)).unwrap_err();
        assert!(
            error.to_string().contains("branch points of the root"),
            "{error}"
        );
    }
}

/// The 27-integral system of `docs/performance.md` with exact epsilon.
fn paper_system() -> RationalSystem {
    let text = include_str!("../fixtures/performance/paper27-eta-eps-1-2700.json");
    let document: Value = serde_json::from_str(text).unwrap();
    let matrix = document["matrix"].as_array().unwrap();
    let rules = BTreeMap::from([(atom("eps"), Atom::num((1, 2700)))]);
    let rows = matrix
        .iter()
        .map(|row| {
            row.as_array()
                .unwrap()
                .iter()
                .map(|e| symbolica_amflow::family::substitute(&atom(e.as_str().unwrap()), &rules))
                .collect()
        })
        .collect::<Vec<Vec<Atom>>>();
    RationalSystem::from_matrix_atoms(&rows, symbol("eta")).unwrap()
}

#[test]
fn a_regular_segment_agrees_with_the_patch_kernel_to_thirty_digits() {
    let system = paper_system();
    let n = system.dim;
    let vector = (0..n as i64)
        .map(|j| Complex::with_val(400, (j + 1, j % 5 - 2)))
        .collect::<Vec<_>>();
    // From -512 i to -256 i with four patches of the older kernel.
    let zero = Rational::new();
    let mut centre = q(-512, 1);
    let patches = [q(96, 1), q(80, 1), q(48, 1), q(32, 1)]
        .into_iter()
        .map(|step| {
            let patch = PatchSpec {
                centre: (zero.clone(), centre.clone()),
                step: (zero.clone(), step.clone()),
                order: 160,
            };
            centre += step;
            patch
        })
        .collect();
    assert_eq!(centre, -256);
    let path = PlannedPath {
        offset: zero.clone(),
        patches,
    };
    let older = Transport::new(&system, &path, TransportConfig::generic(320)).unwrap();
    let mut state = older.initial_state(&vector).unwrap();
    let cancel = Default::default();
    let outcome = older
        .run(&mut state, 4, &vector, &cancel, None, |_| {})
        .unwrap();
    assert_eq!(outcome, TransportOutcome::Completed);

    let lanes = LaneSet {
        parameter: symbol("eps"),
        values: vec![q(1, 2700)],
    };
    let eta = symbol("eta");
    let source = ExplicitSource::from_rational(eta, lanes.clone(), vec![system], vec![]).unwrap();
    let place = |y: i64| ExactPoint(BTreeMap::from([(eta, (Rational::new(), q(y, 1)))]));
    let start = LaneBoundary::supplied(&source, place(-512), lanes, vec![vector], 60);
    let result = run(&source, &start, &place(-256), &options(32)).unwrap();
    println!("{:?}", result.report);
    assert!(result.report.target_met);
    for (value, other) in result.boundary.values[0].iter().zip(&state.y) {
        let size = Float::with_val(53, other.abs_ref()).to_f64();
        assert!(difference(value, other) <= 1e-30 * size);
    }
}

/// `dy/dx = A(x) y` in the parameter of the line, from expressions.
fn explicit(rows: &[&[&str]]) -> ExplicitSource {
    let rows = rows
        .iter()
        .map(|row| row.iter().map(|entry| atom(entry)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let system = RationalSystem::from_matrix_atoms(&rows, symbol("x")).unwrap();
    ExplicitSource::from_rational(symbol("x"), lanes(1), vec![system], vec![]).unwrap()
}

fn place(x: i64) -> ExactPoint {
    ExactPoint::real([(symbol("x"), Rational::from(x))])
}

fn real_start(source: &dyn ConnectionSource, from: ExactPoint, values: &[Float]) -> LaneBoundary {
    let values = values.iter().map(|v| Complex::with_val(BITS, v)).collect();
    LaneBoundary::supplied(source, from, lanes(1), vec![values], 60)
}

/// Carry `values` from 0 to 1.
fn carried(
    source: &ExplicitSource,
    values: &[f64],
    digits: u32,
) -> symbolica_amflow::Result<LaneTransport> {
    let values = values
        .iter()
        .map(|v| Float::with_val(BITS, v))
        .collect::<Vec<_>>();
    let start = real_start(source, place(0), &values);
    run(source, &start, &place(1), &options(digits))
}

#[test]
fn inherited_errors_of_two_functions_never_cancel() {
    // Thirty constants and the integrals of the sums of all their pairs, which
    // start from 0. Expected: errors of 25 digits of both constants show in
    // every sum, those of equal sign as well as those of opposite signs.
    let n = 30;
    let pairs = (0..n)
        .flat_map(|a| (a + 1..n).map(move |b| (a, b)))
        .collect::<Vec<_>>();
    for sign in [1, -1] {
        let entries = pairs
            .iter()
            .enumerate()
            .flat_map(|(k, &(a, b))| [(n + k as u32, a), (n + k as u32, b)])
            .collect();
        let pattern = BlockPattern::new(n as usize + pairs.len(), entries).unwrap();
        let source = SampleSource::new(
            "pairs",
            pattern,
            vec![],
            move |_: &Line, _: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
                for entry in 0..(n * (n - 1)) as usize {
                    let value = if entry % 2 == 0 { 1 } else { sign };
                    out.set_real(entry, 0, &Float::with_val(bits, value))?;
                }
                Ok(SampleReport::default())
            },
        );
        let mut values = vec![Complex::with_val(BITS, 1); n as usize];
        values.resize(n as usize + pairs.len(), Complex::new(BITS));
        let start = LaneBoundary::supplied(&source, point(0), lanes(1), vec![values], 25);
        let result = run(&source, &start, &point(1), &options(20)).unwrap();
        for (k, pair) in pairs.iter().enumerate() {
            let stated = result.boundary.errors[0][n as usize + k];
            assert!(stated >= 2e-25, "{pair:?}, sign {sign}: {stated:.1e}");
            assert!(stated <= 1e-23, "{pair:?}, sign {sign}: {stated:.1e}");
        }
    }
}

#[test]
fn the_sum_of_moduli_bounds_the_errors_of_the_start() {
    // y_3' = y_1 - y_2 and y_4' = 9 y_3 - 9 y_1. Expected: the exact sums of the
    // moduli, 2 e and (9 + 9/2 + 9/2) e at x = 1, for errors e of y_1 and y_2 and none
    // of the others.
    let source = SampleSource::new(
        "sums",
        BlockPattern::new(4, vec![(2, 0), (2, 1), (3, 0), (3, 2)]).unwrap(),
        vec![],
        |_: &Line, _: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
            for (entry, value) in [1, -1, -9, 9].into_iter().enumerate() {
                out.set_real(entry, 0, &Float::with_val(bits, value))?;
            }
            Ok(SampleReport::default())
        },
    );
    let mut start = real_start(
        &source,
        point(0),
        &[2, 1, 0, 0].map(|value| Float::with_val(BITS, value)),
    );
    let e = 1e-25;
    start.errors = vec![vec![e, e, 0.0, 0.0]];
    let options = CollocationOptions {
        start_errors: StartErrors::SumOfModuli,
        ..options(20)
    };
    let result = run(&source, &start, &point(1), &options).unwrap();
    assert!(result.report.target_met);
    // y_4 = -9 y_1 + 9/2 (y_1 - y_2): the coefficients are -9/2 and -9/2.
    for (stated, exact) in result.boundary.errors[0].iter().zip([1.0, 1.0, 2.0, 9.0]) {
        let ratio = stated / (e * exact);
        assert!((1.0..1.001).contains(&ratio), "{stated:.6e} {exact}");
    }
}

#[test]
fn a_growth_beyond_the_bits_has_no_known_error() {
    // y'' = k^2 y with y = exp(k x) on one cell. The coefficients fall, but the
    // rounding, enlarged by exp(k), makes a much smaller function of it. Expected:
    // the true error below the stated one, or a refusal.
    for (k, digits, max_points) in [
        (20, 1, 16),
        (45, 6, 30),
        (60, 3, 30),
        (60, 3, 60),
        (60, 10, 60),
    ] {
        let (source, _) = decay(k, vec![]);
        let start = [1, k].map(|value| Float::with_val(BITS, value));
        let start = real_start(&source, point(0), &start);
        let options = CollocationOptions {
            max_points,
            max_cells: 1,
            ..options(digits)
        };
        let exact = Complex::with_val(BITS, Float::with_val(BITS, k).exp());
        match run(&source, &start, &point(1), &options) {
            Ok(result) => {
                let error = difference(&result.boundary.values[0][0], &exact);
                let stated = result.boundary.errors[0][0];
                assert!(
                    error <= stated,
                    "{k} {digits} {max_points}: {error:.1e} {stated:.1e}"
                );
            }
            Err(error) => assert!(
                matches!(&error, Error::Accuracy(why) if why.contains("no error is known")),
                "{error}"
            ),
        }
    }
}

#[test]
fn stored_points_with_a_pole_are_left_out_and_reported() {
    // y_1' = (y_1 - y_2)/(x - 1/2) is regular for y_1 = x + 1/2, y_2 = 1. A function only says
    // that there is a pole at the point 1/2, which is then left out. The formula knows the zero,
    // and no stored point shows what it does. Expected: refused with the place.
    let pattern = BlockPattern::new(2, vec![(0, 0), (0, 1)]).unwrap();
    let points = SampleSource::new(
        "false pole",
        pattern,
        vec![],
        |_: &Line, _: &LaneSet, x: &Rational, bits, out: &mut SampleValues| {
            let away = Rational::from(x - q(1, 2));
            let mut report = SampleReport::default();
            report.pole = away == 0;
            if !report.pole {
                let value = Float::with_val(bits, away.recip());
                out.set_real(0, 0, &value)?;
                out.set_real(1, 0, &-value)?;
            }
            Ok(report)
        },
    );
    let formula = explicit(&[&["1/(x-1/2)", "-1/(x-1/2)"], &["0", "0"]]);
    let line = Line {
        from: place(0),
        to: place(1),
    };
    let go = |source: &dyn ConnectionSource| {
        let points = (1..=60).map(|i| q(i, 60)).collect();
        let table = TabulatedSource::record(source, &line, &lanes(1), points, 200).unwrap();
        let start = [q(1, 2), q(1, 1)].map(|value| Float::with_val(BITS, value));
        let start = real_start(&table, place(0), &start);
        run(&table, &start, &place(1), &options(8))
    };
    let result = go(&points).unwrap();
    assert!(result.report.target_met);
    assert_eq!(result.report.left_out, [q(1, 2)]);
    let exact = Complex::with_val(BITS, q(3, 2));
    assert!(difference(&result.boundary.values[0][0], &exact) <= result.boundary.errors[0][0]);
    let refused = go(&formula);
    let Err(Error::Unsupported(why)) = refused else {
        panic!("{refused:?}");
    };
    assert!(why.contains("x = 5.000000e-1"), "{why}");
}

#[test]
fn a_table_that_does_not_reach_the_end_is_refused() {
    // y' = 20 y. Expected: refused without a sample at x = 1, solved with it.
    let pattern = BlockPattern::new(1, vec![(0, 0)]).unwrap();
    let source = SampleSource::new(
        "growth of a table",
        pattern,
        vec![],
        |_: &Line, _: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
            out.set_real(0, 0, &Float::with_val(bits, 20))?;
            Ok(SampleReport::default())
        },
    );
    let line = Line {
        from: point(0),
        to: point(1),
    };
    let start = real_start(&source, point(0), &[Float::with_val(BITS, 1)]);
    let exact = Complex::with_val(BITS, Float::with_val(BITS, 20).exp());
    let table = |points: Vec<Rational>| {
        let table = TabulatedSource::record(&source, &line, &lanes(1), points, 256).unwrap();
        run(&table, &start, &point(1), &options(9))
    };
    let half = table((1..=60).map(|i| q(i, 120)).collect());
    assert!(matches!(half, Err(Error::InvalidInput(_))), "{half:?}");
    // With the end, but nothing between 0 and 1/2: no true error above the
    // stated one, whether the target is met or not.
    for points in [
        (60..=120).map(|i| q(i, 120)).collect::<Vec<_>>(),
        (1..=60).map(|i| q(i, 120)).chain([q(1, 1)]).collect(),
    ] {
        if let Ok(result) = table(points) {
            let error = difference(&result.boundary.values[0][0], &exact);
            assert!(
                error <= result.boundary.errors[0][0],
                "{error:.1e} {:?}",
                result.report
            );
        }
    }
}

#[test]
fn a_narrow_singular_pair_that_is_no_wall_is_refused_by_place() {
    // The solution rises by exp(pi) within a distance d of x = 2/5, where no
    // point lies. Expected: refused, with the place, or resolved.
    for (denominator, d) in [
        ("(x-2/5)^2+1/10^24", "1/10^12"),
        ("(x-2/5)^2+1/10^60", "1/10^30"),
        ("(x-2/5)^2+1/10^10", "1/10^5"),
        // A weak one, that changes the eleventh digit only: what follows could enlarge it, so that
        // it is refused at eight digits too.
        ("(x-2/5)^2+1/10^24", "1/10^23"),
        // Next to the end of the way, and next to its start.
        ("1+1/10^30-x", "1/10^9"),
        ("1/10^30+x", "1/10^9"),
    ] {
        let source = explicit(&[&[&format!("{d}/({denominator})")]]);
        for digits in [8, 20] {
            match carried(&source, &[1.0], digits) {
                Err(Error::Unsupported(why) | Error::Accuracy(why)) => {
                    println!("{digits} digits: {why}");
                    assert!(why.contains("denominator"), "{why}");
                }
                Ok(result) if d == "1/10^5" => {
                    // Wide enough to be resolved by a division of the way.
                    let atan = |x: f64| Float::with_val(BITS, x * 1e5).atan();
                    let exact = Complex::with_val(BITS, (atan(0.6) + atan(0.4)).exp());
                    let error = difference(&result.boundary.values[0][0], &exact);
                    assert!(error <= result.boundary.errors[0][0], "{error:.1e}");
                    assert!(result.report.target_met);
                }
                other => panic!("{denominator}, {digits} digits: {other:?}"),
            }
        }
    }
}

#[test]
fn a_weak_singular_pair_below_the_target_enters_the_errors() {
    // y' = w d / ((x - 2/5)^2 + d^2) y with y(1) = exp(w (atan + atan)). Expected: no
    // true error above the stated one, whether the target is met or not.
    for (w, d, digits) in [
        (1e-9, 1e-4, 6),
        (5.7e-9, 1e-5, 6),
        (1.4e-12, 1e-6, 10),
        (1.4e-11, 1e-3, 10),
        (8.6e-4, 1e-5, 6),
        (1e-9, 1e-30, 6),
    ] {
        let exact = |x: f64| Rational::from_f64(x).unwrap();
        let (w, d) = (exact(w), exact(d));
        let source = explicit(&[&[&format!("({w})*({d})/((x-2/5)^2+({d})^2)")]]);
        let atan = |x: Rational| Float::with_val(BITS, x / &d).atan();
        let sum = (atan(q(3, 5)) + atan(q(2, 5))) * Float::with_val(BITS, &w);
        let exact = Complex::with_val(BITS, sum.exp());
        if let Ok(result) = carried(&source, &[1.0], digits) {
            let error = difference(&result.boundary.values[0][0], &exact);
            let stated = result.boundary.errors[0][0];
            assert!(error <= stated, "{w} {d}: {error:.1e} {stated:.1e}");
        }
    }
}

#[test]
fn a_hidden_pair_that_only_errors_excite_is_refused_by_place() {
    // y' = 0 and z' = 0, s' = R d (y - z) / ((x - a)^2 + d^2), t' = b t - k s, and y = z
    // up to the error of the start: no point sees that s changes by pi R (y - z) at a, by
    // which t changes further. Expected: refused with the place for a on the whole way, also for
    // p = s + t and r = s + 2 t, whose equations are coupled.
    for coupled in [false, true] {
        for tenth in 1..20 {
            let pair = format!("10^4/10^30*x^0/((x-{tenth}/20)^2+1/10^60)");
            let minus = format!("-{pair}");
            let (one, two) = if coupled {
                (["-100017/10", "50017/10"], ["-100017/5", "50017/5"])
            } else {
                (["0", "0"], ["-5000", "17/10"])
            };
            let zero: &[&str] = &["0"; 4];
            let last: [&str; 2] = if coupled { [&pair, &minus] } else { ["0", "0"] };
            let rows = [
                [&pair, &minus, one[0], one[1]],
                [last[0], last[1], two[0], two[1]],
            ];
            let source = explicit(&[zero, zero, &rows[0], &rows[1]]);
            let start = [
                1.0,
                1.0,
                if coupled { 2.0 } else { 1.0 },
                if coupled { 3.0 } else { 1.0 },
            ];
            let start = start.iter().map(|v| Complex::with_val(BITS, *v)).collect();
            let start = LaneBoundary::supplied(&source, place(0), lanes(1), vec![start], 9);
            let result = run(&source, &start, &place(1), &options(6));
            let Err(Error::Unsupported(why)) = result else {
                panic!("coupled {coupled}, pair at {tenth}/20: {result:?}");
            };
            let place = format!("x = {:.6e}", f64::from(tenth) / 20.0);
            assert!(why.contains(&place), "{place}: {why}");
        }
    }
}

#[test]
fn slowly_falling_coefficients_leave_a_larger_rest() {
    // A singular pair next to the way that many short cells resolve with less than
    // 0.1 digits per point. Expected: the true error stays below the stated one.
    for (place, d, w, digits) in [
        (q(611, 1009), q(8, 70_000), q(1, 1), 10),
        // At a moderate distance, where the points gain 0.27 digits each.
        (q(-22, 1009), q(1, 7), q(4, 7000), 20),
        // So weak that the coefficients fall fast at first: 0.43 digits instead of 0.14.
        (q(24, 1009), q(1, 14), q(1, 100_000_000), 10),
        // The nearest place on the way is next to a point, where the defect vanishes.
        (q(134, 1009), q(2, 35), q(5, 7), 6),
        // Both poles of the pair cancel where the defect would be largest.
        (q(505, 1009), q(1, 7000), q(4, 70_000_000), 10),
        (q(2, 5), q(1, 10_000), q(1, 1), 10),
        (q(1, 3), q(1, 5000), q(1, 1), 10),
    ] {
        let source = explicit(&[&[&format!("{w}*({d})/((x-({place}))^2+({d})^2)")]]);
        let atan = |x: Rational| Float::with_val(BITS, x / &d).atan();
        let sum = atan(Rational::from(1 - &place)) + atan(place.clone());
        let exact = Complex::with_val(BITS, (sum * Float::with_val(BITS, &w)).exp());
        match carried(&source, &[1.0], digits) {
            Ok(result) => {
                let error = difference(&result.boundary.values[0][0], &exact);
                let stated = result.boundary.errors[0][0];
                println!("{place} {d}: {error:.1e} {stated:.1e} {:?}", result.report);
                assert!(error <= stated, "{place} {d}: {error:.1e} {stated:.1e}");
            }
            Err(error) => println!("{place} {d}: {error}"),
        }
    }
}

#[test]
fn zeros_of_a_large_denominator_are_found_quickly() {
    // Degree 53 with a zero on the way, and a pair at the distance 1e-12 besides.
    // Expected: every zero as often as its order, both exact places among them, in seconds.
    let far = (0..26)
        .map(|k| format!("((x-{}/97)^2+{}/53)", 13 * k % 97, 1 + 7 * k % 11))
        .collect::<Vec<_>>()
        .join("*");
    let clock = std::time::Instant::now();
    for (near, count) in [("(x-3/7)", 53), ("(x-3/7)^2*((x-2/5)^2+1/10^24)", 56)] {
        let source = explicit(&[&[&format!("1/(({far}+1/7919)*{near})")]]);
        let line = Line {
            from: place(0),
            to: place(1),
        };
        let connection = source.on_line(&line, &lanes(1)).unwrap();
        let zeros = connection.denominator_zeros().unwrap();
        assert_eq!(zeros.len(), count);
        let found = |re: Rational, im: Rational| {
            zeros.iter().any(|zero| {
                let near = |a: &Rational, b: &Rational| {
                    Rational::from(a - b).abs() < Rational::from((1, 1_i64 << 60))
                };
                near(&zero.0, &re) && near(&zero.1, &im)
            })
        };
        assert!(found(q(3, 7), Rational::new()));
        assert!(count == 53 || found(q(2, 5), q(1, 1_000_000_000_000)));
    }
    assert!(clock.elapsed().as_secs() < 20);
}

#[test]
fn a_false_pole_is_no_obstacle_but_a_narrow_pair_is_refused() {
    // y = f (exp(x) + 1) with f = x - 2/5 or (x - 2/5)^2 + d^2 is regular although its matrix
    // has poles on the way or at the distance d. Expected: solved, also with a second function
    // that mixes in; but a pair that is closer than the points to each other makes y as small
    // as the second power of the distance and is refused by name.
    for d in [None, Some(2), Some(5), Some(12)] {
        let (f, slope) = match d {
            None => ("(x-2/5)".to_string(), "1"),
            Some(d) => (format!("((x-2/5)^2+1/10^{})", 2 * d), "2*(x-2/5)"),
        };
        // y_2 = exp(x), y_1 = f y_2 + f
        let source = explicit(&[&[&format!("{slope}/{f}"), &f], &["0", "1"]]);
        let value = |x: Float| match d {
            None => x,
            Some(d) => x.square() + Float::with_val(BITS, 10).pow(-2 * d),
        };
        let f0 = value(-Float::with_val(BITS, q(2, 5)));
        let f1 = value(Float::with_val(BITS, q(3, 5)));
        let start = [Float::with_val(BITS, &f0 * 2u32), Float::with_val(BITS, 1)];
        let start = real_start(&source, place(0), &start);
        let result = run(&source, &start, &place(1), &options(20));
        if d.is_some_and(|d| d > 2) {
            let why = result.unwrap_err().to_string();
            let named = why.contains("x = 4.000000e-1") && why.contains("the power 2");
            assert!(named, "{d:?}: {why}");
            continue;
        }
        let result = result.unwrap();
        let exact = Complex::with_val(BITS, f1 * (Float::with_val(BITS, 1).exp() + 1u32));
        let error = difference(&result.boundary.values[0][0], &exact);
        assert!(result.report.target_met, "{d:?}: {:?}", result.report);
        assert_eq!(result.report.close_poles, ClosePoles::Tested);
        assert!(
            error <= result.boundary.errors[0][0] && error < 1e-20,
            "{d:?}"
        );
    }
}

/// A function whose matrix `1e-9 / (x - pole)` reports the pole.
fn reporting(pole: i64) -> SampleSource {
    SampleSource::new(
        "pole at an end",
        BlockPattern::new(1, vec![(0, 0)]).unwrap(),
        vec![],
        move |_: &Line, _: &LaneSet, x: &Rational, bits, out: &mut SampleValues| {
            if *x == pole {
                return Ok(SampleReport {
                    pole: true,
                    ..Default::default()
                });
            }
            let value = Rational::from(x - pole).recip() / 1_000_000_000;
            out.set_real(0, 0, &Float::with_val(bits, value))?;
            Ok(SampleReport::default())
        },
    )
}

/// Expected: refused, from explicit equations with the start value `value`, and from
/// a function that reports the pole.
fn refused_at(pole: i64, equation: &str, value: f64) {
    for digits in [8, 20] {
        let result = carried(&explicit(&[&[equation]]), &[value], digits);
        assert!(matches!(result, Err(Error::Unsupported(_))), "{result:?}");
        let source = reporting(pole);
        let start = real_start(&source, point(0), &[Float::with_val(BITS, 1)]);
        let result = run(&source, &start, &point(1), &options(digits));
        assert!(matches!(result, Err(Error::Unsupported(_))), "{result:?}");
    }
}

#[test]
fn a_pole_at_the_end_of_the_way_is_refused() {
    // The solution vanishes at x = 1, however small the residue is.
    refused_at(1, "-1/10^9/(1-x)", 1.0);
}

#[test]
fn a_pole_at_the_start_of_the_way_is_refused() {
    // All solutions C x start with 0.
    refused_at(0, "1/x", 0.0);
}

#[test]
fn values_whose_errors_have_no_binary64_number_are_refused() {
    // y'' = -9 y with samples that are wrong at random by 10 percent. Expected:
    // missed at the size 1, refused at the sizes 2^-1100 and 2^1100.
    let pattern = BlockPattern::new(2, vec![(0, 1), (1, 0)]).unwrap();
    let source = SampleSource::new(
        "rough oscillator",
        pattern,
        vec![],
        |_: &Line, _: &LaneSet, x: &Rational, bits, out: &mut SampleValues| {
            let error = sign(x.to_f64().to_bits());
            out.set_real(0, 0, &Float::with_val(bits, 1))?;
            out.set_real(
                1,
                0,
                &(Float::with_val(bits, 0.9 * f64::from(error)) - 9u32),
            )?;
            Ok(SampleReport::default())
        },
    );
    for power in [0, -1100, 1100] {
        let values = [Float::with_val(BITS, 1) << power, Float::new(BITS)];
        let start = real_start(&source, point(0), &values);
        let result = run(&source, &start, &point(1), &options(10));
        match (power, result) {
            (0, Ok(result)) => assert!(!result.report.target_met),
            (0, Err(Error::Accuracy(_))) | (_, Err(Error::Unsupported(_))) => {}
            // Its errors are infinite already at the start.
            (1100, Err(Error::InvalidInput(_))) => {}
            (_, other) => panic!("2^{power}: {other:?}"),
        }
    }
    // A function of the size 2^-1100 that a large one drives.
    let source = SampleSource::new(
        "small driven function",
        BlockPattern::new(2, vec![(1, 0)]).unwrap(),
        vec![],
        |_: &Line, _: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
            out.set_real(0, 0, &(Float::with_val(bits, 1) >> 1100))?;
            Ok(SampleReport::default())
        },
    );
    let start = real_start(
        &source,
        point(0),
        &[Float::with_val(BITS, 1), Float::new(BITS)],
    );
    let result = run(&source, &start, &point(1), &options(10));
    assert!(matches!(result, Err(Error::Unsupported(_))), "{result:?}");
}

#[test]
fn numbers_of_points_cells_and_threads_have_a_limit() {
    let source = explicit(&[&["1"]]);
    let start = real_start(&source, place(0), &[Float::with_val(BITS, 1)]);
    let huge = 1_000_000_000_000;
    for change in [
        |o: &mut CollocationOptions, n| o.max_points = n,
        |o: &mut CollocationOptions, n| o.check_points = n,
        |o: &mut CollocationOptions, n| o.max_cells = n,
        |o: &mut CollocationOptions, n| o.threads = n,
    ] {
        for value in [huge, usize::MAX] {
            let mut options = options(20);
            change(&mut options, value);
            let result = run(&source, &start, &place(1), &options);
            assert!(matches!(result, Err(Error::Limit(_))), "{result:?}");
        }
    }
}

#[test]
fn a_target_is_not_met_if_the_zeros_of_the_denominators_are_not_found() {
    // Two zeros of the irreducible denominator lie at the distance 10^-1100 from each other
    // next to 1/3, too close for the root finder, and the solution rises by
    // exp(pi / sqrt(2)) between them. No point sees that. Expected: refused, or no target
    // met.
    let near = "(10^100*(x-1/3)-1)^2";
    let source = explicit(&[&[&format!("10^-900/((x-1/3)^20+2*{near})")]]);
    let line = Line {
        from: place(0),
        to: place(1),
    };
    let connection = source.on_line(&line, &lanes(1)).unwrap();
    assert_eq!(connection.denominator_zeros(), None);
    if let Ok(result) = carried(&source, &[1.0], 10) {
        assert!(!result.report.target_met, "{:?}", result.report);
        assert_eq!(result.report.close_poles, ClosePoles::ZerosNotFound);
    }
}

#[test]
fn a_pole_just_outside_the_way_changes_the_solution_up_to_the_first_point() {
    // y' = w / (x + s) y and the same behind the end: y(1) = ((1 + s) / s)^w, a change by up
    // to 27 w and not by pi w. Expected: refused, or no true error above the stated one.
    let mut bad = Vec::new();
    for (w, digits) in [(3e-12, 10), (4e-13, 10), (3e-8, 6), (4e-9, 6), (2e-17, 15)] {
        for s in [2e-12, 1e-9, 1e-6, 1e-4, 1e-2] {
            let [w, s] = [w, s].map(|x| Rational::from_f64(x).unwrap());
            let long = |x: Rational| Float::with_val(BITS, x);
            let grown = long(Rational::from(&s + 1u32) / &s).ln() * long(w.clone());
            let exact = Complex::with_val(BITS, (grown.exp(), 0));
            for form in [format!("x+({s})"), format!("1+({s})-x")] {
                let source = explicit(&[&[&format!("({w})/({form})")]]);
                let Ok(result) = carried(&source, &[1.0], digits) else {
                    continue;
                };
                let error = difference(&result.boundary.values[0][0], &exact);
                let stated = result.boundary.errors[0][0];
                if error > stated {
                    bad.push(format!("{form}, {digits} digits: {error:.2e} {stated:.2e}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_supplier_without_values_at_the_start_is_refused_by_place() {
    // The matrix 1/2 (x + 1) of a supplier that sets nothing at x = 0 and reports no pole
    // there. Expected: refused as at any other point, since nobody has looked at the start.
    let pattern = BlockPattern::new(1, vec![(0, 0)]).unwrap();
    let source = SampleSource::new(
        "nothing at the start",
        pattern,
        vec![],
        |_: &Line, _: &LaneSet, x: &Rational, bits, out: &mut SampleValues| {
            if *x != 0 {
                let value = Rational::from(x + 1u32) / 2u32;
                out.set_real(0, 0, &Float::with_val(bits, value))?;
            }
            Ok(SampleReport::default())
        },
    );
    let start = real_start(&source, point(0), &[Float::with_val(BITS, 1)]);
    match run(&source, &start, &point(1), &options(10)) {
        Err(Error::InvalidInput(why)) => assert!(why.contains("x = 0"), "{why}"),
        other => panic!("{other:?}"),
    }
}
