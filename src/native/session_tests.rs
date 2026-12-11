//! Exactness and exclusion witnesses for native search reuse within one
//! reduction session (DESIGN-REVIEW §6 of Cycle 3 Lane 2).
use super::*;
use crate::reduction::{ReductionBackend, ReductionSession};
use crate::{CancellationToken, FlowOptions, KinematicPoint, PreparedFlow, Propagator};
use parametric::memo::{BatchHit, Memo};
use rustred::solver::{IntegralOrder, Term};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

fn tadpole(name: &str, mass: Atom, epsilon: Symbol) -> IntegralFamily {
    IntegralFamily {
        name: name.into(),
        loops: vec!["k".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator {
            constant: -mass,
            scalar_products: vec![Atom::num(1)],
        }],
        physical_propagators: 1,
        epsilon,
        dimension: 4,
    }
}

/// A massive bubble with symbolic masses: multi-rule batches with guards.
fn bubble(name: &str) -> IntegralFamily {
    let m = Atom::var(symbol!("session_tests::bubble_m"));
    IntegralFamily {
        name: name.into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        external_gram: vec![vec![Atom::num(-2)]],
        propagators: vec![
            Propagator {
                constant: -m.clone(),
                scalar_products: vec![Atom::num(1), Atom::new()],
            },
            Propagator {
                constant: -Atom::num(5) - m,
                scalar_products: vec![Atom::num(1), Atom::num(2)],
            },
        ],
        physical_propagators: 2,
        epsilon: symbol!("session_tests::bubble_eps"),
        dimension: 4,
    }
}

/// The portable backend supports exactly one native worker.
fn worker_counts() -> &'static [usize] {
    if cfg!(feature = "native") {
        &[1, 4]
    } else {
        &[1]
    }
}

fn plain() -> RustRedBackend {
    RustRedBackend {
        bubble_subloops: false,
        parametric_rules: false,
        symmetry_rules: false,
        ..Default::default()
    }
}

fn assert_same(actual: &Reduction, expected: &Reduction) {
    assert_eq!(actual.rules, expected.rules);
    assert_eq!(actual.residuals, expected.residuals);
    // Guards are compared as ordered lists.
    assert_eq!(actual.nonzero_conditions, expected.nonzero_conditions);
}

/// Counts fresh searches and session replays among completed batches.
fn counting(token: CancellationToken) -> (RunContext, Arc<Mutex<Vec<Progress>>>) {
    let events = Arc::new(Mutex::new(Vec::new()));
    let sink = Arc::clone(&events);
    (
        RunContext {
            cancellation: token,
            progress: Some(Arc::new(move |event| {
                if matches!(
                    event,
                    Progress::SectorReduction { .. } | Progress::SectorReduced { .. }
                ) {
                    sink.lock().unwrap().push(event);
                }
            })),
        },
        events,
    )
}

fn replays(events: &[Progress]) -> (usize, usize) {
    events
        .iter()
        .fold((0, 0), |(fresh, reused), event| match event {
            Progress::SectorReduced { seeds: 0, .. } => (fresh, reused + 1),
            Progress::SectorReduced { .. } => (fresh + 1, reused),
            _ => (fresh, reused),
        })
}

#[test]
fn custom_printed_masses_never_share_converted_rules_or_guards() {
    // Review witness: unequal symbols with the same custom printer.
    let x = symbol!(
        "session_tests::x",
        print = |_, _, _| Some("same_mass".to_owned())
    );
    let y = symbol!(
        "session_tests::y",
        print = |_, _, _| Some("same_mass".to_owned())
    );
    let epsilon_symbol = symbol!("session_tests::tadpole_eps");
    let fx = tadpole("review_tad", Atom::var(x), epsilon_symbol);
    let fy = tadpole("review_tad", Atom::var(y), epsilon_symbol);
    assert_ne!(Atom::var(x), Atom::var(y));
    assert_eq!(format!("{fx:?}"), format!("{fy:?}"));
    let backend = plain();
    let epsilon = Rational::from((1, 5));
    let targets = [Integral(vec![2])];
    let context = RunContext::default();
    let fresh_x = backend
        .reduce_at_epsilon(&fx, &targets, &epsilon, &context)
        .unwrap();
    let fresh_y = backend
        .reduce_at_epsilon(&fy, &targets, &epsilon, &context)
        .unwrap();
    assert_ne!(fresh_x.rules, fresh_y.rules);
    assert_ne!(fresh_x.nonzero_conditions, fresh_y.nonzero_conditions);

    // The explicit sampled method bypasses the flattened table.
    let session = ReductionSession::new(&backend);
    let warm_x = session
        .reduce_at_epsilon(&fx, &targets, &epsilon, &context)
        .unwrap();
    let warm_y = session
        .reduce_at_epsilon(&fy, &targets, &epsilon, &context)
        .unwrap();
    assert_same(&warm_x, &fresh_x);
    assert_same(&warm_y, &fresh_y);
    let telemetry = session.native_telemetry();
    if cfg!(windows) {
        assert_eq!(telemetry.rule_hits, 0, "{telemetry:?}");
    } else {
        assert!(telemetry.rule_hits >= 1, "{telemetry:?}");
    }

    // Symbolic closure through the flattened-rule table and the native tables.
    let fresh_x = backend.reduce(&fx, &targets, &context).unwrap();
    let fresh_y = backend.reduce(&fy, &targets, &context).unwrap();
    let session = ReductionSession::new(&backend);
    assert_same(&session.reduce(&fx, &targets, &context).unwrap(), &fresh_x);
    assert_same(&session.reduce(&fy, &targets, &context).unwrap(), &fresh_y);
    assert_same(&session.reduce(&fx, &targets, &context).unwrap(), &fresh_x);
    let telemetry = session.native_telemetry();
    if cfg!(windows) {
        assert_eq!(telemetry.rule_hits, 0, "{telemetry:?}");
    } else {
        assert!(telemetry.rule_hits >= 1, "{telemetry:?}");
    }
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn rule_bearing_batches_replay_exact_coefficients_guards_and_order() {
    let family = bubble("session_replay_bubble");
    let eta = symbol!("session_tests::bubble_m");
    let epsilon = Rational::from((1, 10));
    let targets = [
        Integral(vec![2, 1]),
        Integral(vec![1, 2]),
        Integral(vec![3, 1]),
        Integral(vec![2, 2]),
        Integral(vec![1, 3]),
    ];
    for &workers in worker_counts() {
        let backend = RustRedBackend {
            native_workers: workers,
            max_sector_batch: 2,
            ..plain()
        };
        let fresh = backend
            .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
            .unwrap();
        assert!(
            fresh
                .nonzero_conditions
                .iter()
                .any(|c| !c.derivative(eta).is_zero()),
            "the witness needs mass-dependent guards"
        );
        let session = ReductionSession::new(&backend);
        let (first_context, first_events) = counting(CancellationToken::default());
        let first = session
            .reduce_at_epsilon(&family, &targets, &epsilon, &first_context)
            .unwrap();
        let (second_context, second_events) = counting(CancellationToken::default());
        let second = session
            .reduce_at_epsilon(&family, &targets, &epsilon, &second_context)
            .unwrap();
        assert_same(&first, &fresh);
        assert_same(&second, &fresh);
        let (fresh_batches, _) = replays(&first_events.lock().unwrap());
        let (searched, reused) = replays(&second_events.lock().unwrap());
        // The identical second call replays every batch and searches none.
        assert_eq!((searched, reused), (0, fresh_batches), "workers {workers}");
        // Each replay still reports a start event before its completion; a
        // replayed completion reports no search work.
        let events = second_events.lock().unwrap();
        let starts = events
            .iter()
            .filter(|e| matches!(e, Progress::SectorReduction { .. }))
            .count();
        assert_eq!(starts, reused);
        assert!(events.iter().all(|e| matches!(
            e,
            Progress::SectorReduction { .. }
                | Progress::SectorReduced {
                    seeds: 0,
                    rows: 0,
                    exact_trace_rows: 0,
                    elapsed_ms: 0,
                    exact_ms: 0,
                    ..
                }
        )));
        if workers == 1 {
            assert!(events.chunks(2).all(|pair| matches!(
                pair,
                [
                    Progress::SectorReduction { .. },
                    Progress::SectorReduced { .. }
                ]
            )));
        }
        let telemetry = session.native_telemetry();
        assert!(telemetry.rule_hits > 0, "{telemetry:?}");
        assert!(telemetry.charged <= telemetry.limit);
    }
}

fn sunrise() -> IntegralFamily {
    let gram = vec![vec![Atom::num(7)]];
    let line = |loops: &[i64], external: &[i64], mass: i64| {
        Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
    };
    IntegralFamily {
        name: "session_tests_sunrise".into(),
        loops: vec!["k1".into(), "k2".into()],
        external: vec!["p".into()],
        external_gram: gram.clone(),
        propagators: vec![
            line(&[1, 0], &[0], 1),
            line(&[0, 1], &[0], 2),
            line(&[1, 1], &[-1], 3),
            line(&[1, 0], &[1], 0),
            line(&[0, 1], &[1], 0),
        ],
        physical_propagators: 3,
        epsilon: symbol!("session_tests::sunrise_eps"),
        dimension: 4,
    }
}

fn numeric_cases<const N: usize>(cases: &[[i16; N]]) -> Vec<CoordinateCase<N>> {
    cases
        .iter()
        .map(|case| CoordinateCase::new(case.map(Some)).unwrap())
        .collect()
}

fn run<const N: usize>(
    solver: &SectorSolver<'_, N>,
    cases: &[[i16; N]],
    depth: u32,
) -> rustred::solver::NumericResult<N> {
    solver
        .solve_numeric_cases(
            numeric_cases(cases),
            SearchOptions {
                max_depth: Some(depth),
                ..Default::default()
            },
        )
        .unwrap()
}

fn production_solver<'a, const N: usize>(
    sources: &'a SourceSystem<N>,
    sector: [bool; N],
) -> SectorSolver<'a, N> {
    SectorSolver::new(
        sources,
        sector,
        SectorConfig {
            numerical_exact_backend: NumericalExactBackend::SparseTargetOnlyFactorized,
            symbolic_exact_backend: rustred::solver::SymbolicExactBackend::SparseFactorized,
            ..Default::default()
        },
    )
    .unwrap()
}

fn admit<const N: usize>(
    memo: &parametric::memo::BoundSource<'_, N>,
    solver: &SectorSolver<'_, N>,
    cases: &[[i16; N]],
    depth: u32,
) -> usize {
    // As in production: only a closed RustRed search bracketed by clean probe
    // checks is offered for admission.
    let (solved, permit) = parametric::memo::solve_numeric_cases_checked(
        solver,
        numeric_cases(cases),
        SearchOptions {
            max_depth: Some(depth),
            ..Default::default()
        },
    );
    let solved = solved.unwrap();
    let elapsed = solved.stats.elapsed;
    let (raw, _) = raw_batch(solved).unwrap();
    let rules = raw.rules.len();
    let key = batch_key(&numeric_cases(cases));
    if let Some(permit) = permit {
        memo.batch_admit(solver.ordering(), key, raw, elapsed, permit);
    }
    rules
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn rule_free_certificates_match_the_real_solver_on_every_subset() {
    const DEPTH: u32 = 2;
    let family = sunrise();
    let epsilon = Rational::from((1, 7));
    let converted = family.convert_at_epsilon(Some(&epsilon)).unwrap();
    let sources =
        Arc::new(SourceSystem::<5>::from_family_with_lorentz(&converted.family, false).unwrap());
    let sector = [true, true, true, false, false];
    let solver = production_solver(&sources, sector);
    // Shrink a neighbourhood of the corner to a rule-free batch: every run
    // either solves a case or certifies the remainder.
    let mut parent = vec![
        [1, 1, 1, 0, 0],
        [2, 1, 1, 0, 0],
        [1, 2, 1, 0, 0],
        [1, 1, 2, 0, 0],
        [1, 1, 1, -1, 0],
        [1, 1, 1, 0, -1],
        [2, 2, 1, 0, 0],
    ];
    loop {
        let solved = run(&solver, &parent, DEPTH);
        if solved.rules.is_empty() {
            break;
        }
        parent = solved
            .residuals
            .iter()
            .map(|c| std::array::from_fn(|i| c.integral().powers()[i].value()))
            .collect();
    }
    assert!(
        parent.len() >= 3,
        "witness needs overlapping centres: {parent:?}"
    );
    let memo = Memo::default();
    let zero = Arc::from([]);
    let bound = memo
        .bind(
            converted.family.fingerprint(),
            Some(&epsilon),
            &sources,
            &zero,
            DEPTH,
        )
        .unwrap();
    assert!(bound.accepts(&sources, &solver, DEPTH));
    assert_eq!(admit(&bound, &solver, &parent, DEPTH), 0);
    let order = solver.ordering();
    let easiest = |cases: &[[i16; 5]]| {
        cases
            .iter()
            .map(|c| rustred::solver::Integral::numeric(*c).unwrap())
            .max_by(|a, b| order.compare(a, b))
            .unwrap()
    };
    let parent_easiest = easiest(&parent);
    let mut moved_cutoff = 0;
    for mask in 1..(1u32 << parent.len()) {
        let subset = parent
            .iter()
            .enumerate()
            .filter(|(i, _)| mask & (1 << i) != 0)
            .map(|(_, c)| *c)
            .collect::<Vec<_>>();
        if easiest(&subset) != parent_easiest {
            moved_cutoff += 1;
        }
        // Permuted, duplicated input: the key is normalized.
        let mut shuffled = subset.clone();
        shuffled.reverse();
        shuffled.push(subset[0]);
        let key = batch_key(&numeric_cases(&shuffled));
        // Query the certificate before observing the real outcome.
        assert!(matches!(
            bound.batch_lookup(order, &key),
            Some(BatchHit::NoRule)
        ));
        let real = run(&solver, &shuffled, DEPTH);
        assert!(real.rules.is_empty(), "{subset:?}");
        let residuals = real
            .residuals
            .iter()
            .map(|c| std::array::from_fn(|i| c.integral().powers()[i].value()))
            .collect::<Vec<[i16; 5]>>();
        assert_eq!(residuals, key.iter().rev().copied().collect::<Vec<_>>());
    }
    assert!(moved_cutoff > 0, "no subset moved the easiest-case cutoff");
    // A different order or a case outside the certificate misses.
    let mut outside = parent.clone();
    outside.push([3, 1, 1, 0, 0]);
    assert!(
        bound
            .batch_lookup(order, &batch_key(&numeric_cases(&outside)))
            .is_none()
    );
    let other = production_solver(&sources, [true, true, true, true, false]);
    assert!(
        bound
            .batch_lookup(other.ordering(), &batch_key(&numeric_cases(&parent[..1])))
            .is_none()
    );

    // Union-only: two overlapping certificates never answer a set that lies
    // in their union but in neither one.
    let memo = Memo::default();
    let bound = memo
        .bind(
            converted.family.fingerprint(),
            Some(&epsilon),
            &sources,
            &zero,
            DEPTH,
        )
        .unwrap();
    let (left, right) = (&parent[..2], &parent[1..3]);
    assert_eq!(admit(&bound, &solver, left, DEPTH), 0);
    assert_eq!(admit(&bound, &solver, right, DEPTH), 0);
    let union_only = [parent[0], parent[2]];
    assert!(
        bound
            .batch_lookup(order, &batch_key(&numeric_cases(&union_only)))
            .is_none()
    );
    assert_eq!(memo.telemetry().subset_hits, 0);
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn zero_row_and_compact_power_certificates_match_the_real_solver() {
    // One row that only reaches the zero subsectors from the corner seeds:
    // at depth zero every instantiated row is empty, so the search is
    // rule-free without a single nonempty row.
    let ctx = rustred::algebra::CoefficientContext::try_new(["a", "b"]).unwrap();
    let one = ctx.one().numerator;
    let term = |shift, coefficient| Term {
        integral: rustred::solver::Integral::symbolic(shift).unwrap(),
        coefficient,
    };
    let source = || SourceSystem::<2>::new(vec![vec![term([-1, 0], one.clone())]], [0, 1]).unwrap();
    let solver_for = |sources| {
        SectorSolver::new(
            sources,
            [true, true],
            SectorConfig {
                zero_sectors: Arc::from([[false, true], [false, false], [true, false]]),
                numerical_exact_backend: NumericalExactBackend::SparseFactorized,
                ..Default::default()
            },
        )
        .unwrap()
    };
    let local = source();
    let solver = solver_for(&local);
    let sources = Arc::new(source());
    let shared = solver_for(&sources);
    let memo = Memo::default();
    let zero = Arc::from([]);
    let bound = memo.bind("zero_rows", None, &sources, &zero, 0).unwrap();
    // Cases at the compact power boundary (63) and small values.
    let parent = [[1, 63], [1, 62], [1, 1], [1, 2]];
    let solved = run(&solver, &parent, 0);
    assert!(solved.rules.is_empty());
    // RustRed counts instantiated rows; each corner seed's only row is empty
    // (it lies entirely in a zero subsector), and none reached discovery.
    assert_eq!((solved.stats.seeds, solved.stats.rows), (4, 4));
    assert_eq!(solved.stats.exact_trace_rows, 0);
    assert_eq!(admit(&bound, &shared, &parent, 0), 0);
    for mask in 1..16u32 {
        let subset = parent
            .iter()
            .enumerate()
            .filter(|(i, _)| mask & (1 << i) != 0)
            .map(|(_, c)| *c)
            .collect::<Vec<_>>();
        let key = batch_key(&numeric_cases(&subset));
        assert!(matches!(
            bound.batch_lookup(shared.ordering(), &key),
            Some(BatchHit::NoRule)
        ));
        let real = run(&solver, &subset, 0);
        assert!(real.rules.is_empty());
        assert_eq!(real.stats.rows, real.stats.seeds);
        let residuals = real
            .residuals
            .iter()
            .map(|c| std::array::from_fn(|i| c.integral().powers()[i].value()))
            .collect::<Vec<[i16; 2]>>();
        assert_eq!(residuals, key.iter().rev().copied().collect::<Vec<_>>());
    }
}

/// Run only in a child process: it changes the process environment.
#[test]
#[ignore = "spawned by probe_point_override_never_replays_stale_batches"]
fn probe_point_override_child() {
    if std::env::var_os("RUSTFLOW_PROBE_CHILD").is_none() {
        return;
    }
    // Astra's two-row spectator fixture: the third index is a spectator.
    let ctx = rustred::algebra::CoefficientContext::try_new(["a", "b", "c", "t"]).unwrap();
    let one = ctx.one().numerator;
    let bt = &ctx.parameter("b").unwrap().numerator * &ctx.parameter("t").unwrap().numerator;
    let term = |shift, coefficient| Term {
        integral: rustred::solver::Integral::symbolic(shift).unwrap(),
        coefficient,
    };
    let sources = Arc::new(
        SourceSystem::<3>::new(
            vec![
                vec![term([1, 0, 0], one.clone()), term([0, 0, 0], &one + &bt)],
                vec![term([0, 1, 0], one.clone()), term([0, 0, 0], one.clone())],
            ],
            [0, 1, 2],
        )
        .unwrap(),
    );
    let solver = production_solver(&sources, [true; 3]);
    let parent = [[1, 1, 1], [1, 1, 2]];
    let child = [[1, 1, 1]];
    let memo = Memo::default();
    let zero = Arc::from([]);
    let set = |value: Option<&str>| match value {
        // SAFETY: this child process runs exactly one test thread.
        Some(value) => unsafe { std::env::set_var("RUSTRED_PROBE_POINT", value) },
        None => unsafe { std::env::remove_var("RUSTRED_PROBE_POINT") },
    };
    set(None);
    if cfg!(windows) {
        // On Windows both native session replay and flattened session caching
        // stay conservatively disabled until RustRed exposes probe provenance.
        assert!(memo.bind("spectator", None, &sources, &zero, 1).is_none());
        let (_, permit) = parametric::memo::solve_numeric_cases_checked(
            &solver,
            numeric_cases(&parent),
            SearchOptions {
                max_depth: Some(1),
                ..Default::default()
            },
        );
        assert!(permit.is_none());
        let tadpole_family = tadpole(
            "session_probe_child_win_tadpole",
            Atom::num(2),
            symbol!("session_tests::win_probe_eps"),
        );
        let backend = plain();
        let session = ReductionSession::new(&backend);
        let (ctx1, ev1) = counting(CancellationToken::default());
        session
            .reduce(&tadpole_family, &[Integral(vec![3])], &ctx1)
            .unwrap();
        assert!(replays(&ev1.lock().unwrap()).0 > 0);
        let (ctx2, ev2) = counting(CancellationToken::default());
        session
            .reduce(&tadpole_family, &[Integral(vec![3])], &ctx2)
            .unwrap();
        assert!(replays(&ev2.lock().unwrap()).0 > 0);
        println!("probe-point-child-ok");
        return;
    }
    let bound = memo.bind("spectator", None, &sources, &zero, 1).unwrap();
    // The seeded point solves both cases; admit that exact outcome.
    assert_eq!(admit(&bound, &solver, &parent, 1), 2);
    assert_eq!(run(&solver, &child, 1).rules.len(), 1);

    set(Some("1,1,1,0"));
    // The override's image misses every pivot. Nothing may replay, bind or
    // be admitted under it.
    assert!(memo.bind("spectator", None, &sources, &zero, 1).is_none());
    assert!(!bound.accepts(&sources, &solver, 1));
    let parent_key = batch_key(&numeric_cases(&parent));
    let child_key = batch_key(&numeric_cases(&child));
    assert!(bound.batch_lookup(solver.ordering(), &parent_key).is_none());
    assert!(bound.batch_lookup(solver.ordering(), &child_key).is_none());
    let overridden = run(&solver, &parent, 1);
    assert_eq!((overridden.rules.len(), overridden.residuals.len()), (0, 2));
    let before = memo.telemetry();
    assert_eq!(admit(&bound, &solver, &parent, 1), 0);
    assert_eq!(memo.telemetry(), before);
    let order = IntegralOrder::new([true; 3], [false; 3]);
    assert!(bound.find(&order, &[None; 3]).is_none());
    assert!(bound.find_generic(&order).is_none());

    set(None);
    // Back on the seeded point: no stale rule-free certificate answers the
    // subset (its real search has a rule), and the exact outcome replays.
    assert!(bound.batch_lookup(solver.ordering(), &child_key).is_none());
    assert_eq!(run(&solver, &child, 1).rules.len(), 1);
    match bound.batch_lookup(solver.ordering(), &parent_key) {
        Some(BatchHit::Exact(raw)) => assert_eq!(raw.rules.len(), 2),
        _ => panic!("the seeded exact outcome must replay"),
    }

    // Review transition on an empty memo: the override is absent at bind and
    // lookup, active when the closed solver wrapper runs, and cleared before
    // any admission could occur. The closed wrapper mints no permit and
    // records the override on the memo, so nothing can be admitted and the
    // subset keeps missing.
    let memo = Memo::default();
    let bound = memo.bind("spectator", None, &sources, &zero, 1).unwrap();
    assert!(bound.accepts(&sources, &solver, 1));
    assert!(bound.batch_lookup(solver.ordering(), &parent_key).is_none());
    let overrides_before = crate::native::probe_override_events();
    set(Some("1,1,1,0"));
    let (solved, permit) = parametric::memo::solve_numeric_cases_checked(
        &solver,
        numeric_cases(&parent),
        SearchOptions {
            max_depth: Some(1),
            ..Default::default()
        },
    );
    assert!(permit.is_none());
    assert!(crate::native::probe_override_events() > overrides_before);
    let (raw, _) = raw_batch(solved.unwrap()).unwrap();
    assert_eq!((raw.rules.len(), raw.residuals.len()), (0, 2));
    set(None);
    assert!(bound.batch_lookup(solver.ordering(), &child_key).is_none());
    assert_eq!(run(&solver, &child, 1).rules.len(), 1);
    assert_eq!(admit(&bound, &solver, &parent, 1), 2);
    assert!(matches!(
        bound.batch_lookup(solver.ordering(), &parent_key),
        Some(BatchHit::Exact(_))
    ));
    assert!(bound.batch_lookup(solver.ordering(), &child_key).is_none());
    assert_eq!(memo.telemetry().batches.admitted, 1);

    // Callback-driven transitions through the production native path: a
    // progress callback sets the override at each batch start and removes it
    // at completion. No batch searched under it is admitted.
    let family = bubble("session_probe_child_bubble");
    let epsilon = Rational::from((1, 10));
    let targets = [
        Integral(vec![2, 1]),
        Integral(vec![1, 2]),
        Integral(vec![3, 1]),
    ];
    let point = {
        let converted = family.convert_at_epsilon(Some(&epsilon)).unwrap();
        let sources =
            SourceSystem::<2>::from_family_with_lorentz(&converted.family, false).unwrap();
        vec!["3"; sources.coefficient_variables().len()].join(",")
    };
    for &workers in worker_counts() {
        let backend = RustRedBackend {
            native_workers: workers,
            max_sector_batch: 1,
            ..plain()
        };
        let expected = backend
            .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
            .unwrap();
        let session = ReductionSession::new(&backend);
        let point = point.clone();
        let context = RunContext {
            progress: Some(Arc::new(move |event| match event {
                // SAFETY: no worker searches while a callback runs, and this
                // child process runs exactly one test thread.
                Progress::SectorReduction { .. } => unsafe {
                    std::env::set_var("RUSTRED_PROBE_POINT", &point)
                },
                Progress::SectorReduced { .. } => unsafe {
                    std::env::remove_var("RUSTRED_PROBE_POINT")
                },
                _ => {}
            })),
            ..Default::default()
        };
        let overridden = session
            .reduce_at_epsilon(&family, &targets, &epsilon, &context)
            .unwrap();
        set(None);
        assert_eq!(
            session.native_telemetry().batches.admitted,
            0,
            "workers {workers}"
        );
        // The overridden search is still an exact reduction of every target.
        for target in &targets {
            overridden.expand(target).unwrap();
        }
        // A later clean call searches afresh (nothing stale replays) and admits.
        let clean = session
            .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
            .unwrap();
        assert_same(&clean, &expected);
        let telemetry = session.native_telemetry();
        assert_eq!(telemetry.batches.hits, 0);
        assert!(telemetry.batches.admitted > 0);
    }

    // The flattened table of `reduce` is neither read nor written under the
    // override.
    let tadpole_family = tadpole(
        "session_probe_child_tadpole",
        Atom::num(2),
        symbol!("session_tests::probe_eps"),
    );
    let tadpole_targets = [Integral(vec![3])];
    let backend = plain();
    let session = ReductionSession::new(&backend);
    let tadpole_point = {
        let converted = tadpole_family.convert().unwrap();
        let sources =
            SourceSystem::<1>::from_family_with_lorentz(&converted.family, false).unwrap();
        vec!["3"; sources.coefficient_variables().len()].join(",")
    };
    let searches = |context: &RunContext| {
        session
            .reduce(&tadpole_family, &tadpole_targets, context)
            .unwrap();
    };
    let (context, events) = counting(CancellationToken::default());
    searches(&context);
    assert!(replays(&events.lock().unwrap()).0 > 0);
    let (context, events) = counting(CancellationToken::default());
    searches(&context);
    assert_eq!(events.lock().unwrap().len(), 0, "flattened rules reused");
    set(Some(&tadpole_point));
    let (context, events) = counting(CancellationToken::default());
    searches(&context);
    set(None);
    assert!(
        replays(&events.lock().unwrap()).0 > 0,
        "override bypasses flattened rules"
    );

    // Public two-session flattened-table write regression: setting
    // `RUSTRED_PROBE_POINT=1,0,0,0` on every `SectorReduction` and clearing it
    // on every `SectorReduced` leaves the env clean at entry and exit of
    // `ReductionSession::reduce`, yet must not publish the probe-overridden
    // reduction into the flattened table.
    let flat_backend = RustRedBackend {
        max_depth: 0,
        native_workers: 1,
        ..plain()
    };
    let flat_family = bubble("session_probe_child_flat_bubble");
    let flat_targets = [
        Integral(vec![2, 1]),
        Integral(vec![1, 2]),
        Integral(vec![3, 1]),
        Integral(vec![1, 3]),
    ];
    let control = ReductionSession::new(&flat_backend);
    let warmed = ReductionSession::new(&flat_backend);
    control
        .reduce(&flat_family, &flat_targets, &RunContext::default())
        .unwrap();
    let starts = Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let starts_cb = Arc::clone(&starts);
    let cb_context = RunContext {
        progress: Some(Arc::new(move |event| match event {
            // SAFETY: single-threaded child process; no worker searches during callbacks.
            Progress::SectorReduction { .. } => {
                starts_cb.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                unsafe { std::env::set_var("RUSTRED_PROBE_POINT", "1,0,0,0") };
            }
            Progress::SectorReduced { .. } => unsafe {
                std::env::remove_var("RUSTRED_PROBE_POINT")
            },
            _ => {}
        })),
        ..Default::default()
    };
    warmed
        .reduce(&flat_family, &flat_targets, &cb_context)
        .unwrap();
    set(None);
    assert!(starts.load(std::sync::atomic::Ordering::Relaxed) >= 3);
    assert_eq!(warmed.native_telemetry().batches.admitted, 0);
    // Clean second call for `[3, 1]`: control reuses clean flattened rules;
    // the callback-warmed session must NOT have published the overridden basis,
    // so it runs a fresh clean reduction matching the bare backend (no `[1, 2]`
    // term leaked from the overridden call).
    let target = [Integral(vec![3, 1])];
    let bare_single = flat_backend
        .reduce(&flat_family, &target, &RunContext::default())
        .unwrap();
    let (ctrl_ctx, ctrl_events) = counting(CancellationToken::default());
    let ctrl_res = control.reduce(&flat_family, &target, &ctrl_ctx).unwrap();
    assert_eq!(ctrl_events.lock().unwrap().len(), 0);
    let (warm_ctx, warm_events) = counting(CancellationToken::default());
    let warm_res = warmed.reduce(&flat_family, &target, &warm_ctx).unwrap();
    assert!(
        replays(&warm_events.lock().unwrap()).0 > 0,
        "callback-overridden reduce must not populate flattened session cache"
    );
    assert_eq!(
        warm_res.expand(&target[0]).unwrap(),
        bare_single.expand(&target[0]).unwrap()
    );
    assert_eq!(warm_res.residuals, bare_single.residuals);
    assert!(
        !warm_res
            .expand(&target[0])
            .unwrap()
            .contains_key(&Integral(vec![1, 2]))
    );
    // And a subsequent clean 4-target call on a callback-warmed session
    // matches the control session's exact expansion and residuals.
    let warmed_full = ReductionSession::new(&flat_backend);
    warmed_full
        .reduce(&flat_family, &flat_targets, &cb_context)
        .unwrap();
    set(None);
    warmed_full
        .reduce(&flat_family, &flat_targets, &RunContext::default())
        .unwrap();
    let (wf_ctx, wf_events) = counting(CancellationToken::default());
    let wf_res = warmed_full.reduce(&flat_family, &target, &wf_ctx).unwrap();
    assert_eq!(wf_events.lock().unwrap().len(), 0);
    assert_eq!(
        wf_res.expand(&target[0]).unwrap(),
        ctrl_res.expand(&target[0]).unwrap()
    );
    assert_eq!(wf_res.residuals, ctrl_res.residuals);

    // Nested `ReductionSession` composition (as in `PreparedFlow::new` wrapping
    // a session): the outer session must also observe the inner callback
    // override and refuse flattened publication.
    let inner_session = ReductionSession::new(&flat_backend);
    let outer_session = ReductionSession::new(&inner_session);
    outer_session
        .reduce(&flat_family, &flat_targets, &cb_context)
        .unwrap();
    set(None);
    let (outer_ctx, outer_events) = counting(CancellationToken::default());
    let outer_res = outer_session
        .reduce(&flat_family, &target, &outer_ctx)
        .unwrap();
    assert!(
        replays(&outer_events.lock().unwrap()).0 > 0,
        "callback-overridden nested session must not publish into outer flattened cache"
    );
    assert_eq!(
        outer_res.expand(&target[0]).unwrap(),
        bare_single.expand(&target[0]).unwrap()
    );
    assert_eq!(outer_res.residuals, bare_single.residuals);
    assert!(
        !outer_res
            .expand(&target[0])
            .unwrap()
            .contains_key(&Integral(vec![1, 2]))
    );
    // Repeat with a fresh nested pair and query the inner session directly
    // first, confirming neither the outer nor the inner session published the
    // callback-overridden run.
    let inner_only = ReductionSession::new(&flat_backend);
    let outer_only = ReductionSession::new(&inner_only);
    outer_only
        .reduce(&flat_family, &flat_targets, &cb_context)
        .unwrap();
    set(None);
    let (inner_ctx, inner_events) = counting(CancellationToken::default());
    let inner_res = inner_only
        .reduce(&flat_family, &target, &inner_ctx)
        .unwrap();
    assert!(
        replays(&inner_events.lock().unwrap()).0 > 0,
        "callback-overridden nested session must not publish into inner flattened cache"
    );
    assert_eq!(
        inner_res.expand(&target[0]).unwrap(),
        bare_single.expand(&target[0]).unwrap()
    );
    assert_eq!(inner_res.residuals, bare_single.residuals);
    println!("probe-point-child-ok");
}

#[test]
fn probe_point_override_never_replays_stale_batches() {
    let output = std::process::Command::new(std::env::current_exe().unwrap())
        .args([
            "--ignored",
            "--exact",
            "native::session_tests::probe_point_override_child",
            "--test-threads=1",
            "--nocapture",
        ])
        .env("RUSTFLOW_PROBE_CHILD", "1")
        .env_remove("RUSTRED_PROBE_POINT")
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success() && stdout.contains("probe-point-child-ok"),
        "{stdout}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn cancellation_is_observed_on_hits_and_in_mixed_waves() {
    let family = bubble("session_cancel_bubble");
    let epsilon = Rational::from((1, 10));
    let first = [Integral(vec![2, 1]), Integral(vec![1, 2])];
    let more = [
        Integral(vec![2, 1]),
        Integral(vec![1, 2]),
        Integral(vec![3, 1]),
        Integral(vec![1, 3]),
        Integral(vec![2, 2]),
    ];
    for &workers in worker_counts() {
        let backend = RustRedBackend {
            native_workers: workers,
            max_sector_batch: 1,
            ..plain()
        };
        let expected = backend
            .reduce_at_epsilon(&family, &more, &epsilon, &RunContext::default())
            .unwrap();
        let session = ReductionSession::new(&backend);
        session
            .reduce_at_epsilon(&family, &first, &epsilon, &RunContext::default())
            .unwrap();
        // Cancel when the first replay completes; the wave mixes replays and
        // fresh searches of the new targets.
        let token = CancellationToken::default();
        let cancel = token.clone();
        let seen = Arc::new(AtomicUsize::new(0));
        let after = Arc::clone(&seen);
        let context = RunContext {
            cancellation: token,
            progress: Some(Arc::new(move |event| {
                if cancel.is_cancelled() {
                    after.fetch_add(1, Ordering::Relaxed);
                }
                if matches!(event, Progress::SectorReduced { seeds: 0, .. }) {
                    cancel.cancel();
                }
            })),
        };
        assert!(matches!(
            session.reduce_at_epsilon(&family, &more, &epsilon, &context),
            Err(Error::Cancelled)
        ));
        // `emit` checks the flag before delivering any later event.
        assert_eq!(seen.load(Ordering::Relaxed), 0);
        // Everything admitted remains complete and exact.
        let resumed = session
            .reduce_at_epsilon(&family, &more, &epsilon, &RunContext::default())
            .unwrap();
        assert_same(&resumed, &expected);
        // A callback cancelling on the start event also stops a replay.
        let token = CancellationToken::default();
        let cancel = token.clone();
        let context = RunContext {
            cancellation: token,
            progress: Some(Arc::new(move |event| {
                if matches!(event, Progress::SectorReduction { .. }) {
                    cancel.cancel();
                }
            })),
        };
        assert!(matches!(
            session.reduce_at_epsilon(&family, &first, &epsilon, &context),
            Err(Error::Cancelled)
        ));
    }
}

/// Populate a memo, then call with an excluded feature: nothing is looked
/// up, admitted or replayed, and the result equals a memo-free call.
#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn cuts_supplied_banks_and_providers_never_use_a_populated_session() {
    struct NoIdentities;
    impl crate::reduction::NativeIdentityProvider for NoIdentities {
        fn identity(&self) -> &str {
            "session_tests_no_identities"
        }
        fn max_calls(&self) -> usize {
            4
        }
        fn provide(
            &self,
            _: &IntegralFamily,
            _: &Integral,
            _: &RunContext,
        ) -> Result<Option<crate::reduction::NativeIdentityBank>> {
            Ok(None)
        }
    }
    let epsilon_symbol = symbol!("session_tests::excluded_eps");
    let family = tadpole("session_excluded", Atom::num(2), epsilon_symbol);
    let targets = [Integral(vec![2]), Integral(vec![3])];
    let memo = Arc::new(Memo::default());
    let plain_context = RunContext::default();
    let context = plain_context.with_native_ray_memo(&memo);
    let backend = plain();
    // Symbolic epsilon: providers require it.
    let warm = backend.reduce(&family, &targets, &context).unwrap();
    assert_same(&backend.reduce(&family, &targets, &context).unwrap(), &warm);
    let populated = memo.telemetry();
    assert!(populated.batches.admitted > 0 && populated.batches.hits > 0);

    let provided = plain()
        .with_identity_provider(Arc::new(NoIdentities))
        .unwrap();
    let fresh = provided.reduce(&family, &targets, &plain_context).unwrap();
    assert_same(
        &provided.reduce(&family, &targets, &context).unwrap(),
        &fresh,
    );
    assert_eq!(memo.telemetry(), populated);

    let coefficient = (Atom::one() - Atom::var(epsilon_symbol)) / Atom::num(2);
    let bank = crate::reduction::NativeIdentityBank::new(
        "session_tests_bank",
        &family,
        Reduction {
            rules: BTreeMap::from([(
                Integral(vec![2]),
                BTreeMap::from([(Integral(vec![1]), coefficient)]),
            )]),
            residuals: vec![Integral(vec![1])],
            nonzero_conditions: vec![],
        },
        "1111111111111111111111111111111111111111111111111111111111111111",
        Default::default(),
    )
    .unwrap();
    let seeded = plain().with_identity_bank(bank);
    let fresh = seeded.reduce(&family, &targets, &plain_context).unwrap();
    assert_same(&seeded.reduce(&family, &targets, &context).unwrap(), &fresh);
    assert_eq!(memo.telemetry(), populated);

    // Cut measures: populate with the ordinary family at a sample first.
    let gram = vec![vec![Atom::num(25)]];
    let ordinary = IntegralFamily {
        name: "session_cut_bubble".into(),
        loops: vec!["k".into()],
        external: vec!["p".into()],
        external_gram: gram.clone(),
        propagators: vec![
            Propagator::quadratic(&[1], &[0], Atom::num(1), &gram).unwrap(),
            Propagator::quadratic(&[-1], &[1], Atom::num(4), &gram).unwrap(),
        ],
        physical_propagators: 2,
        epsilon: symbol!("session_tests::cut_eps"),
        dimension: 4,
    };
    use crate::cuts::*;
    let cut = CutFamily::new(
        ordinary.clone(),
        CutMetadata::new(
            [
                CutLine {
                    propagator: 0,
                    definition: CutDefinition::PositiveEnergy {
                        momentum: MomentumRouting {
                            loops: vec![1.into()],
                            external: vec![0.into()],
                        },
                    },
                },
                CutLine {
                    propagator: 1,
                    definition: CutDefinition::PositiveEnergy {
                        momentum: MomentumRouting {
                            loops: vec![(-1).into()],
                            external: vec![1.into()],
                        },
                    },
                },
            ],
            vec![LoopPrescription::Insensitive],
        )
        .unwrap(),
    )
    .unwrap();
    let epsilon = Rational::from((1, 10));
    let cut_targets = [Integral(vec![2, 1]), Integral(vec![1, 1])];
    let memo = Arc::new(Memo::default());
    let context = plain_context.with_native_ray_memo(&memo);
    backend
        .reduce_at_epsilon(&ordinary, &cut_targets, &epsilon, &context)
        .unwrap();
    let populated = memo.telemetry();
    assert!(populated.batches.admitted > 0);
    let fresh = backend
        .reduce_cut_at_epsilon(&cut, &cut_targets, &epsilon, &plain_context)
        .unwrap();
    let with_memo = backend
        .reduce_cut_at_epsilon(&cut, &cut_targets, &epsilon, &context)
        .unwrap();
    assert_same(&with_memo, &fresh);
    assert_eq!(memo.telemetry(), populated);
}

fn same_system(a: &crate::reduction::ReducedSystem, b: &crate::reduction::ReducedSystem) {
    assert_eq!(a.basis, b.basis);
    assert_eq!(a.matrix, b.matrix);
    assert_eq!(a.targets, b.targets);
    assert_eq!(a.nonzero_conditions, b.nonzero_conditions);
    assert_eq!(a.candidates, b.candidates);
}

fn with_tables_disabled<T>(disabled: bool, run: impl FnOnce() -> T) -> T {
    parametric::memo::DISABLED.set(disabled);
    let result = run();
    parametric::memo::DISABLED.set(false);
    result
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn differential_closure_is_identical_with_and_without_session_tables() {
    let family = bubble("session_closure_bubble");
    let eta = symbol!("session_tests::closure_eta");
    let (deformed, mask) = family.deform(eta, &crate::MassMode::All).unwrap();
    let targets = [Integral(vec![2, 1]), Integral(vec![1, 1])];
    let epsilon = Rational::from((1, 10));
    for &workers in worker_counts() {
        let backend = RustRedBackend {
            native_workers: workers,
            max_sector_batch: 2,
            symmetry_rules: true,
            parametric_rules: true,
            ..Default::default()
        };
        let sampled = crate::reduction::SampledBackend {
            backend: &backend,
            epsilon: epsilon.clone(),
        };
        for backend in [&backend as &dyn ReductionBackend, &sampled] {
            let close = |disabled| {
                with_tables_disabled(disabled, || {
                    let session = ReductionSession::new(backend);
                    let system = crate::reduction::differential_system(
                        &session,
                        &deformed,
                        &targets,
                        &mask,
                        12,
                        &RunContext::default(),
                    )
                    .unwrap();
                    (system, session.native_telemetry())
                })
            };
            let (off, off_telemetry) = close(true);
            let (on, on_telemetry) = close(false);
            same_system(&on, &off);
            assert_eq!(off_telemetry.charged, 0);
            assert!(
                on_telemetry.batches.hits + on_telemetry.rays.hits > 0,
                "workers {workers}: {on_telemetry:?}"
            );
            assert!(on_telemetry.peak <= on_telemetry.limit);
        }
    }
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn prepared_flows_are_identical_with_and_without_session_tables() {
    let family = bubble("session_prepared_bubble");
    let targets = [Integral(vec![2, 1])];
    let epsilon = Rational::from((1, 10));
    let options = FlowOptions::default();
    for &workers in worker_counts() {
        let backend = RustRedBackend {
            native_workers: workers,
            symmetry_rules: true,
            parametric_rules: true,
            ..Default::default()
        };
        let prepare = |disabled, sampled: bool| {
            with_tables_disabled(disabled, || {
                let context = RunContext::default();
                let point = KinematicPoint::default();
                if sampled {
                    PreparedFlow::new_at_epsilon(
                        &family, &targets, &point, &backend, &options, &context, &epsilon,
                    )
                } else {
                    PreparedFlow::new(&family, &targets, &point, &backend, &options, &context)
                }
                .unwrap()
            })
        };
        for sampled in [false, true] {
            let off = prepare(true, sampled);
            let on = prepare(false, sampled);
            same_system(&on.reduced, &off.reduced);
            assert_eq!(on.system.matrix, off.system.matrix);
        }
    }
}

fn stage_files(directory: &std::path::Path) -> BTreeMap<String, Vec<u8>> {
    let mut files = BTreeMap::new();
    let mut pending = vec![directory.to_path_buf()];
    while let Some(path) = pending.pop() {
        for entry in std::fs::read_dir(&path).unwrap() {
            let entry = entry.unwrap().path();
            if entry.is_dir() {
                pending.push(entry);
            } else {
                files.insert(
                    entry.strip_prefix(directory).unwrap().display().to_string(),
                    std::fs::read(&entry).unwrap(),
                );
            }
        }
    }
    files
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn checkpoints_match_at_completed_boundaries_and_resume_after_a_replay() {
    let family = bubble("session_checkpoint_bubble");
    let epsilon = Rational::from((1, 10));
    let first = [Integral(vec![2, 1]), Integral(vec![1, 2])];
    let more = [
        Integral(vec![2, 1]),
        Integral(vec![1, 2]),
        Integral(vec![3, 1]),
        Integral(vec![2, 2]),
    ];
    let root = std::env::temp_dir().join(format!(
        "rustflow-session-checkpoints-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let directory = |label: &str| root.join(label);
    let backend = |label: &str| RustRedBackend {
        max_sector_batch: 1,
        checkpoints: Some(directory(label)),
        // Save after every completed batch: logical boundaries only.
        checkpoint_interval: std::time::Duration::ZERO,
        ..plain()
    };
    let populate = |memo: &Arc<Memo>| {
        plain()
            .reduce_at_epsilon(
                &family,
                &first,
                &epsilon,
                &RunContext::default().with_native_ray_memo(memo),
            )
            .unwrap();
    };
    // Memo-free reference and a call with replays write identical stages.
    let off = backend("off")
        .reduce_at_epsilon(&family, &more, &epsilon, &RunContext::default())
        .unwrap();
    let memo = Arc::new(Memo::default());
    populate(&memo);
    let hits = memo.telemetry().batches.hits;
    let on = backend("on")
        .reduce_at_epsilon(
            &family,
            &more,
            &epsilon,
            &RunContext::default().with_native_ray_memo(&memo),
        )
        .unwrap();
    assert!(memo.telemetry().batches.hits > hits);
    assert_same(&on, &off);
    assert_eq!(
        stage_files(&directory("on")),
        stage_files(&directory("off"))
    );

    // Cancel at every matched completed boundary, with and without replays.
    // Stage files and resume outcomes must agree boundary by boundary.
    let batches = stage_files(&directory("off")).len().max(1) + 8;
    let mut replayed_boundaries = 0;
    for k in 0..batches {
        let mut outcomes = Vec::new();
        for (arm, memo) in [("free", None), ("memo", Some(Arc::new(Memo::default())))] {
            let label = format!("{arm}-{k}");
            if let Some(memo) = &memo {
                populate(memo);
            }
            let attach = |context: RunContext| match &memo {
                Some(memo) => context.with_native_ray_memo(memo),
                None => context,
            };
            let token = CancellationToken::default();
            let cancel = token.clone();
            let completed = Arc::new(AtomicUsize::new(0));
            let replay = Arc::new(AtomicUsize::new(0));
            let (count, replays) = (Arc::clone(&completed), Arc::clone(&replay));
            let context = attach(RunContext {
                cancellation: token,
                progress: Some(Arc::new(move |event| {
                    if let Progress::SectorReduced { seeds, .. } = event
                        && count.fetch_add(1, Ordering::Relaxed) == k
                    {
                        replays.fetch_add(usize::from(seeds == 0), Ordering::Relaxed);
                        cancel.cancel();
                    }
                })),
            });
            let first = backend(&label).reduce_at_epsilon(&family, &more, &epsilon, &context);
            let stages = stage_files(&directory(&label));
            let resumed = backend(&label)
                .reduce_at_epsilon(&family, &more, &epsilon, &attach(RunContext::default()))
                .map(|r| {
                    more.iter()
                        .map(|t| r.expand(t).unwrap())
                        .collect::<Vec<_>>()
                })
                .map_err(|e| format!("{e:?}"));
            replayed_boundaries += replay.load(Ordering::Relaxed);
            outcomes.push((
                first.map_err(|e| format!("{e:?}")).map(|_| ()),
                stages,
                resumed,
            ));
        }
        assert_eq!(outcomes[0], outcomes[1], "boundary {k}");
    }
    assert!(
        replayed_boundaries > 0,
        "no boundary fell on a replayed batch"
    );
    std::fs::remove_dir_all(root).unwrap();
}
