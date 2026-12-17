//! A shared raw symbolic graph replayed on exact fibers reproduces fresh
//! sampled reductions, falls back on degenerate fibers, recovers leaves
//! hidden by a cancellation on the searching fiber, and is deterministic
//! under concurrent builds and replays.
use super::*;
use crate::{FlowOptions, KinematicPoint, PreparedFlow, Propagator};
use rayon::prelude::*;

/// A two-loop sunrise with three masses and two irreducible numerators.
fn sunrise() -> IntegralFamily {
    let gram = vec![vec![Atom::num(7)]];
    let line = |loops: &[i64], external: &[i64], mass: i64| {
        Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
    };
    IntegralFamily {
        name: "symbolic_dag_sunrise".into(),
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
        epsilon: symbol!("symbolic_dag_tests::eps"),
        dimension: 4,
    }
}

/// A two-mass vacuum sunset.
fn sunset() -> IntegralFamily {
    IntegralFamily {
        name: "symbolic_dag_sunset".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(-1), &[]).unwrap(),
            Propagator::quadratic(&[0, 1], &[], Atom::num(-3), &[]).unwrap(),
            Propagator::quadratic(&[1, 1], &[], Atom::new(), &[]).unwrap(),
        ],
        physical_propagators: 3,
        epsilon: symbol!("symbolic_dag_tests::eps"),
        dimension: 4,
    }
}

fn sunrise_targets() -> Vec<Integral> {
    vec![
        Integral(vec![2, 1, 1, 0, 0]),
        Integral(vec![1, 1, 1, -1, 0]),
    ]
}

fn backend() -> RustRedBackend {
    RustRedBackend {
        max_sector_batch: 2,
        symmetry_rules: true,
        parametric_rules: true,
        ..Default::default()
    }
}

fn fibers() -> Vec<Rational> {
    [
        (1, 10),
        (-1, 10),
        (3, 7),
        (-2, 13),
        (1, 160000),
        (-1, 160000),
    ]
    .map(Rational::from)
    .to_vec()
}

fn equal(a: &Atom, b: &Atom) -> bool {
    (a - b).together().cancel().is_zero()
}

fn assert_same_combination(a: &LinearCombination, b: &LinearCombination) {
    let keys = a.keys().chain(b.keys()).collect::<BTreeSet<_>>();
    for key in keys {
        let zero = Atom::new();
        let (x, y) = (a.get(key).unwrap_or(&zero), b.get(key).unwrap_or(&zero));
        assert!(equal(x, y), "{key:?}: {x} != {y}");
    }
}

/// Basis, A and T agree exactly; every guard is free of the regulator.
fn assert_same_system(shared: &PreparedFlow, fresh: &PreparedFlow) {
    assert_eq!(shared.reduced.basis, fresh.reduced.basis);
    assert_eq!(shared.reduced.matrix.len(), fresh.reduced.matrix.len());
    for (a, b) in shared.reduced.matrix.iter().zip(&fresh.reduced.matrix) {
        for (x, y) in a.iter().zip(b) {
            assert!(equal(x, y), "A: {x} != {y}");
        }
    }
    assert_eq!(shared.reduced.targets.len(), fresh.reduced.targets.len());
    for (a, b) in shared.reduced.targets.iter().zip(&fresh.reduced.targets) {
        assert_same_combination(a, b);
    }
    let epsilon = Atom::var(shared.family.epsilon);
    for guard in &shared.reduced.nonzero_conditions {
        let mut symbols = BTreeSet::new();
        crate::family::scalar_symbols(guard.as_view(), &mut symbols).unwrap();
        assert!(!symbols.contains(&epsilon), "unspecialized guard {guard}");
        assert!(!guard.is_zero());
    }
}

fn prepare(
    family: &IntegralFamily,
    targets: &[Integral],
    epsilon: &Rational,
    context: &RunContext,
) -> PreparedFlow {
    PreparedFlow::new_at_epsilon(
        family,
        targets,
        &KinematicPoint::default(),
        &backend(),
        &FlowOptions::default(),
        context,
        epsilon,
    )
    .unwrap()
}

/// The single entry of a table, for injecting a modified graph.
fn only_entry(dags: &SymbolicDags) -> Arc<DagEntry> {
    let entries = dags.entries.lock().unwrap();
    let all = entries
        .values()
        .flatten()
        .map(|(_, _, e)| e.clone())
        .collect::<Vec<_>>();
    assert_eq!(all.len(), 1);
    all[0].clone()
}

fn searched(dag: &RawDag, integral: &Integral) -> bool {
    dag.graph
        .id(integral)
        .is_some_and(|id| dag.graph.visited(id))
}

fn modify(entry: &DagEntry, change: impl FnOnce(&mut Reduction, &mut BTreeSet<Integral>)) {
    let mut snapshot = entry.snapshot.lock().unwrap();
    let dag = snapshot.take().unwrap();
    let (mut reduction, mut visited) = dag.graph.to_parts();
    change(&mut reduction, &mut visited);
    *snapshot = Some(Arc::new(RawDag::new(
        RawGraph::new(reduction, visited).unwrap(),
        dag.requests.clone(),
    )));
}

#[test]
fn one_raw_graph_replays_every_fiber_like_a_fresh_sampled_reduction() {
    let family = sunrise();
    let targets = sunrise_targets();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = RunContext::default().with_symbolic_dags(&dags);
    let plain = RunContext::default();
    for epsilon in fibers() {
        let replayed = prepare(&family, &targets, &epsilon, &shared);
        let fresh = prepare(&family, &targets, &epsilon, &plain);
        assert_same_system(&replayed, &fresh);
    }
    let stats = dags.stats();
    // One raw search, extended by differential-closure rounds only.
    assert_eq!(stats.builds, 1, "{stats:?}");
    assert_eq!(stats.fallbacks, 0, "{stats:?}");
    assert!(stats.replays >= fibers().len(), "{stats:?}");
    let extensions = stats.extensions;
    // Later fibers replay only: every closure round is already searched.
    let again = prepare(&family, &targets, &Rational::from((5, 11)), &shared);
    let fresh = prepare(&family, &targets, &Rational::from((5, 11)), &plain);
    assert_same_system(&again, &fresh);
    assert_eq!(dags.stats().extensions, extensions);
    assert_eq!(dags.stats().builds, 1);
}

#[test]
fn a_guard_vanishing_on_a_fiber_falls_back_to_a_fresh_sampled_reduction() {
    let family = sunrise();
    let targets = sunrise_targets();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = RunContext::default().with_symbolic_dags(&dags);
    let plain = RunContext::default();
    prepare(&family, &targets, &Rational::from((1, 10)), &shared);
    let entry = only_entry(&dags);
    let bad = Rational::from((2, 9));
    let eta = symbol!("symbolica_amflow::eta");
    // g(eps, eta) = (eps - 2/9) * (eta + 1) vanishes identically in eta.
    modify(&entry, |reduction, _| {
        reduction.nonzero_conditions.push(
            (Atom::var(family.epsilon) - Atom::num(bad.clone())) * (Atom::var(eta) + Atom::num(1)),
        );
    });
    let replayed = prepare(&family, &targets, &bad, &shared);
    let fresh = prepare(&family, &targets, &bad, &plain);
    assert_same_system(&replayed, &fresh);
    assert_eq!(
        replayed.reduced.nonzero_conditions,
        fresh.reduced.nonzero_conditions
    );
    assert_eq!(dags.stats().fallbacks, 1);
    // Other fibers still replay the graph.
    let good = Rational::from((-3, 10));
    assert_same_system(
        &prepare(&family, &targets, &good, &shared),
        &prepare(&family, &targets, &good, &plain),
    );
    assert_eq!(dags.stats().fallbacks, 1);
}

#[test]
fn a_denominator_vanishing_on_a_fiber_falls_back_to_a_fresh_sampled_reduction() {
    let family = sunrise();
    let targets = sunrise_targets();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = RunContext::default().with_symbolic_dags(&dags);
    let plain = RunContext::default();
    prepare(&family, &targets, &Rational::from((1, 10)), &shared);
    let entry = only_entry(&dags);
    let bad = Rational::from((4, 9));
    let mut modified = 0;
    // Every edge of every rule gets a pole at eps = 4/9. Replays on that
    // fiber must detect it instead of dividing by zero.
    modify(&entry, |reduction, _| {
        let pole = Atom::var(family.epsilon) - Atom::num(bad.clone());
        for terms in reduction.rules.values_mut() {
            for coefficient in terms.values_mut() {
                *coefficient = &*coefficient / &pole;
                modified += 1;
            }
        }
    });
    assert!(modified > 0);
    let replayed = prepare(&family, &targets, &bad, &shared);
    let fresh = prepare(&family, &targets, &bad, &plain);
    assert_same_system(&replayed, &fresh);
    assert_eq!(dags.stats().fallbacks, 1);
}

#[test]
fn a_leaf_requested_with_new_targets_is_searched_again_like_a_sampled_request() {
    let family = sunrise();
    let inner = backend();
    let profile = inner.native_dag_profile().unwrap();
    let context = RunContext::default();
    let epsilon = Rational::from((1, 10));
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = DagBackend::new(&inner, profile, epsilon.clone(), dags.clone());
    let fresh = SampledBackend {
        backend: &inner,
        epsilon,
    };
    // A master alone stays a leaf of the graph.
    let master = Integral(vec![2, 1, 1, 0, 0]);
    let alone = shared
        .reduce(&family, std::slice::from_ref(&master), &context)
        .unwrap();
    assert!(!alone.rules.contains_key(&master));
    // Requested again with another target, it is searched again with it,
    // as a sampled request (or a closure round of a session) would, so the
    // pair reduces exactly like a fresh request instead of reusing the
    // first leaf.
    let pair = vec![master.clone(), Integral(vec![1, 1, 1, -1, 0])];
    let before = dags.stats().extensions;
    let replayed = shared.reduce(&family, &pair, &context).unwrap();
    assert_eq!(dags.stats().extensions, before + 1);
    let reference = fresh.reduce(&family, &pair, &context).unwrap();
    for target in &pair {
        assert_same_combination(
            &replayed.expand(target).unwrap(),
            &reference.expand(target).unwrap(),
        );
    }
    // The same request, or one whose every target has a rule, replays only.
    shared.reduce(&family, &pair, &context).unwrap();
    shared.reduce(&family, &pair[1..], &context).unwrap();
    assert_eq!(dags.stats().extensions, before + 1);
    assert_eq!(dags.stats().builds, 1);
}

#[test]
fn a_deferring_caller_skips_a_family_another_thread_is_searching() {
    let family = sunrise();
    let inner = backend();
    let profile = inner.native_dag_profile().unwrap();
    let context = RunContext::default();
    let epsilon = Rational::from((1, 10));
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = DagBackend::new(&inner, profile, epsilon.clone(), dags.clone());
    let master = Integral(vec![2, 1, 1, 0, 0]);
    shared
        .reduce(&family, std::slice::from_ref(&master), &context)
        .unwrap();
    let pair = vec![master.clone(), Integral(vec![1, 1, 1, -1, 0])];
    let entry = only_entry(&dags);
    {
        // Another search of this family is running.
        let _building = entry.build.lock().unwrap();
        // A covered request replays without waiting, even when deferring.
        with_busy_deferral(true, || {
            shared.reduce(&family, std::slice::from_ref(&master), &context)
        })
        .unwrap();
        // One that needs a search returns at once instead of waiting.
        let busy = with_busy_deferral(true, || shared.reduce(&family, &pair, &context));
        assert!(matches!(&busy, Err(error) if is_busy_shared_graph(error)));
        assert!(!DEFER_BUSY.with(Cell::get));
        assert_eq!(dags.stats().extensions, 0);
        // A caller that does not defer waits for the running search.
        std::thread::scope(|scope| {
            let waiting = scope.spawn(|| shared.reduce(&family, &pair, &context));
            std::thread::sleep(std::time::Duration::from_millis(100));
            assert!(!waiting.is_finished());
            drop(_building);
            waiting.join().unwrap().unwrap();
        });
    }
    assert_eq!(dags.stats().extensions, 1);
    // The deferral setting is restored when the deferring call unwinds.
    let unwound = std::panic::catch_unwind(|| with_busy_deferral(true, || panic!("unwind")));
    assert!(unwound.is_err());
    assert!(!DEFER_BUSY.with(Cell::get));
}

#[test]
fn a_leaf_cancelled_on_the_searching_fiber_extends_the_graph_on_another() {
    let family = sunrise();
    let inner = backend();
    let profile = inner.native_dag_profile().unwrap();
    let context = RunContext::default();
    // A numerator integral with a rule; [2, 1, 1, 0, 0] is a master here.
    // Like every genuine pruned leaf, the hidden integral lies below the
    // target (in a two-line subsector), so its reduction cannot reach it.
    let target = Integral(vec![1, 1, 1, -1, 0]);
    let (first, second) = (Rational::from((1, 10)), Rational::from((-2, 7)));
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared =
        |epsilon: &Rational| DagBackend::new(&inner, profile, epsilon.clone(), dags.clone());
    shared(&first)
        .reduce(&family, std::slice::from_ref(&target), &context)
        .unwrap();
    let entry = only_entry(&dags);
    let built = entry.current().unwrap().unwrap();
    assert!(built.graph.contains_rule(&target));
    let hidden = [[1, 1, 0, -2, -1], [1, 1, 0, -3, -2], [2, 1, 0, -3, -3]]
        .into_iter()
        .map(|powers| Integral(powers.to_vec()))
        .find(|i| !searched(&built, i))
        .expect("an unsearched two-line integral");
    drop(built);
    // The exact reduction of the hidden integral with a symbolic regulator,
    // from an independent table: hidden - R(hidden) = 0 identically.
    let others = Arc::new(SymbolicDags::new(1, usize::MAX));
    DagBackend::new(&inner, profile, first.clone(), others.clone())
        .reduce(&family, std::slice::from_ref(&hidden), &context)
        .unwrap();
    let hidden_rules = only_entry(&others).current().unwrap().unwrap();
    let reduced_hidden = hidden_rules.graph.to_parts().0.expand(&hidden).unwrap();
    assert!(!reduced_hidden.is_empty());
    // target -> R(target) + (eps - 1/10) (hidden - R(hidden)): an exact
    // identity whose unsearched leaf cancels on the searching fiber only.
    modify(&entry, |reduction, _| {
        let weight = Atom::var(family.epsilon) - Atom::num(first.clone());
        let rule = reduction.rules.get_mut(&target).unwrap();
        let mut add = |integral: &Integral, coefficient: Atom| {
            let old = rule.remove(integral).unwrap_or_default();
            rule.insert(integral.clone(), old + coefficient);
        };
        add(&hidden, weight.clone());
        for (master, coefficient) in &reduced_hidden {
            add(master, -(&weight * coefficient));
        }
    });
    let before = dags.stats();
    // The searching fiber needs no extension.
    let at_first = shared(&first)
        .reduce(&family, std::slice::from_ref(&target), &context)
        .unwrap();
    assert_eq!(dags.stats().extensions, before.extensions);
    let fresh_first = SampledBackend {
        backend: &inner,
        epsilon: first.clone(),
    }
    .reduce(&family, std::slice::from_ref(&target), &context)
    .unwrap();
    assert_same_combination(
        &at_first.expand(&target).unwrap(),
        &fresh_first.expand(&target).unwrap(),
    );
    // Another fiber reaches the unsearched leaf, searches it and recovers
    // the exact reduction instead of returning it as a master.
    let at_second = shared(&second)
        .reduce(&family, std::slice::from_ref(&target), &context)
        .unwrap();
    assert!(dags.stats().extensions > before.extensions);
    assert!(searched(&entry.current().unwrap().unwrap(), &hidden));
    assert!(!at_second.residuals.contains(&hidden));
    let fresh_second = SampledBackend {
        backend: &inner,
        epsilon: second.clone(),
    }
    .reduce(&family, std::slice::from_ref(&target), &context)
    .unwrap();
    assert_same_combination(
        &at_second.expand(&target).unwrap(),
        &fresh_second.expand(&target).unwrap(),
    );
}

#[test]
fn concurrent_builds_and_replays_are_deterministic() {
    let jobs = [sunrise(), sunset()]
        .into_iter()
        .flat_map(|family| {
            let targets = if family.external.is_empty() {
                vec![Integral(vec![1, 1, 1]), Integral(vec![2, 1, 1])]
            } else {
                sunrise_targets()
            };
            fibers()
                .into_iter()
                .map(move |epsilon| (family.clone(), targets.clone(), epsilon))
        })
        .collect::<Vec<_>>();
    let run = |threads: usize| {
        let dags = Arc::new(SymbolicDags::new(threads.min(2), usize::MAX));
        let context = RunContext::default().with_symbolic_dags(&dags);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        // Concurrent jobs alternate families so both graphs build at once.
        let order = (0..jobs.len())
            .map(|i| {
                if i % 2 == 0 {
                    i / 2
                } else {
                    jobs.len() / 2 + i / 2
                }
            })
            .collect::<Vec<_>>();
        let flows = pool.install(|| {
            order
                .par_iter()
                .map(|&i| {
                    let (family, targets, epsilon) = &jobs[i];
                    (i, prepare(family, targets, epsilon, &context))
                })
                .collect::<Vec<_>>()
        });
        let mut flows = flows;
        flows.sort_by_key(|(i, _)| *i);
        (flows, dags.stats())
    };
    let (sequential, single) = run(1);
    let (concurrent, stats) = run(6);
    assert_eq!(stats.builds, 2, "{stats:?}");
    assert_eq!(single.builds, 2, "{single:?}");
    assert_eq!(stats.fallbacks, 0);
    for ((_, a), (_, b)) in concurrent.iter().zip(&sequential) {
        assert_eq!(a.reduced.basis, b.reduced.basis);
        assert_eq!(a.reduced.matrix, b.reduced.matrix);
        assert_eq!(a.reduced.targets, b.reduced.targets);
        assert_eq!(a.reduced.nonzero_conditions, b.reduced.nonzero_conditions);
    }
    let plain = RunContext::default();
    for ((family, targets, epsilon), (_, flow)) in jobs.iter().zip(&concurrent) {
        assert_same_system(flow, &prepare(family, targets, epsilon, &plain));
    }
}

/// Sharing leaf searches with idle workers of an attached pool reproduces
/// the serial search: the same rules, guards and searched integrals, and the
/// same prepared system, although helpers search with their own copies of
/// the sources and solvers. No other pool is created.
#[test]
fn native_searches_shared_with_idle_workers_reproduce_the_serial_graph() {
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap(),
    );
    let build = |family: &IntegralFamily, targets: &[Integral], helpers: usize| {
        let dags = Arc::new(SymbolicDags::with_helpers(1, usize::MAX, helpers));
        dags.attach_pool(&pool);
        let (context, stages) = staged(RunContext::default());
        let context = context.with_symbolic_dags(&dags);
        let flow = prepare(family, targets, &Rational::from((1, 10)), &context);
        let dag = only_entry(&dags).current().unwrap().unwrap();
        let helped = dags.board().helped.load(Ordering::Relaxed);
        let copies = dags.board().copies_built.load(Ordering::Relaxed);
        // Levels whose sectors were prepared together.
        let levels = stages
            .lock()
            .unwrap()
            .iter()
            .filter(|s| s.starts_with("level parametric preparation"))
            .count();
        (flow, dag.graph.to_parts(), helped, copies, levels)
    };
    // The sunrise has sectors with several denominator rays; the small
    // vacuum sunset may have nothing to share.
    for (family, targets, shares) in [
        (sunrise(), sunrise_targets(), true),
        (
            sunset(),
            vec![Integral(vec![2, 2, 1]), Integral(vec![1, 2, 2])],
            false,
        ),
    ] {
        let (serial_flow, (serial, serial_visited), none, no_copies, serial_levels) =
            build(&family, &targets, 0);
        let (flow, (shared, visited), helped, copies, levels) = build(&family, &targets, 3);
        assert_eq!((none, no_copies, serial_levels), (0, 0, 0));
        // The sunrise's levels have several sectors, prepared together.
        assert!(
            !shares || levels > 0,
            "{}: no level preparation",
            family.name
        );
        assert!(!shares || helped > 0, "{}: nothing was shared", family.name);
        // Helpers searched rays with their own copies of the sources.
        assert!(!shares || copies > 0, "{}: no copies", family.name);
        assert_eq!(shared.rules, serial.rules);
        assert_eq!(shared.residuals, serial.residuals);
        assert_eq!(shared.nonzero_conditions, serial.nonzero_conditions);
        assert_eq!(visited, serial_visited);
        assert_eq!(flow.reduced.basis, serial_flow.reduced.basis);
        assert_eq!(flow.reduced.matrix, serial_flow.reduced.matrix);
        assert_eq!(flow.reduced.targets, serial_flow.reduced.targets);
        assert_eq!(
            flow.reduced.nonzero_conditions,
            serial_flow.reduced.nonzero_conditions
        );
    }
}

/// The stage names a context reports, with the context.
fn staged(context: RunContext) -> (RunContext, Arc<Mutex<Vec<String>>>) {
    let stages = Arc::new(Mutex::new(Vec::new()));
    let recorded = stages.clone();
    let progress: Arc<dyn Fn(Progress) + Send + Sync> = Arc::new(move |event| {
        if let Progress::Stage { name } = event {
            recorded.lock().unwrap().push(name);
        }
    });
    (
        RunContext {
            progress: Some(progress),
            ..context
        },
        stages,
    )
}

/// A raw build decides its search frontiers from finite-field images of
/// the coefficients on its fiber, not from their exact expansion, and builds
/// the same graph: the same rules, guards and searched integrals, and the
/// same prepared system.
#[test]
fn modular_frontier_support_builds_the_exact_frontier_graph() {
    let build = |family: &IntegralFamily, targets: &[Integral], exact: bool| {
        crate::native::EXACT_RAW_SUPPORT.set(exact);
        let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
        let (context, stages) = staged(RunContext::default());
        let context = context.with_symbolic_dags(&dags);
        let flow = prepare(family, targets, &Rational::from((1, 10)), &context);
        crate::native::EXACT_RAW_SUPPORT.set(false);
        let dag = only_entry(&dags).current().unwrap().unwrap();
        let modular = stages
            .lock()
            .unwrap()
            .iter()
            .filter(|s| s.starts_with("raw frontier support") && s.contains(", support "))
            .count();
        (flow, dag.graph.to_parts(), modular)
    };
    for (family, targets) in [
        (sunrise(), sunrise_targets()),
        (
            sunset(),
            vec![Integral(vec![2, 2, 1]), Integral(vec![1, 2, 2])],
        ),
    ] {
        let (exact_flow, (exact, exact_visited), none) = build(&family, &targets, true);
        let (flow, (modular, visited), used) = build(&family, &targets, false);
        assert_eq!(none, 0);
        assert!(used > 0, "{}: no modular frontier", family.name);
        assert_eq!(modular.rules, exact.rules);
        assert_eq!(modular.residuals, exact.residuals);
        assert_eq!(modular.nonzero_conditions, exact.nonzero_conditions);
        assert_eq!(visited, exact_visited);
        assert_eq!(flow.reduced.basis, exact_flow.reduced.basis);
        assert_eq!(flow.reduced.matrix, exact_flow.reduced.matrix);
        assert_eq!(flow.reduced.targets, exact_flow.reduced.targets);
    }
}

/// A raw build prunes a frontier by its finite-field support even when the
/// frontier is larger than `max_exact_frontier`, which bounds only exact
/// coefficient expansion; zero still disables pruning. Both build the same
/// prepared system, and the pruned build searches no more integrals. (At five
/// loops the unpruned structural frontiers made up much of the closure:
/// D2302's main graph took 101,291 rules unpruned and 83,632 pruned.)
#[test]
fn raw_frontiers_above_the_exact_frontier_bound_are_pruned_by_their_support() {
    let build = |family: &IntegralFamily, targets: &[Integral], bound: usize| {
        crate::native::PRUNED_ABOVE_BOUND.set(0);
        let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
        let (context, stages) = staged(RunContext::default());
        let context = context.with_symbolic_dags(&dags);
        let flow = PreparedFlow::new_at_epsilon(
            family,
            targets,
            &KinematicPoint::default(),
            &RustRedBackend {
                max_exact_frontier: bound,
                ..backend()
            },
            &FlowOptions::default(),
            &context,
            &Rational::from((1, 10)),
        )
        .unwrap();
        let dag = only_entry(&dags).current().unwrap().unwrap();
        let pruned = stages
            .lock()
            .unwrap()
            .iter()
            .filter(|s| s.starts_with("raw frontier support") && s.contains(", support "))
            .count();
        let above = crate::native::PRUNED_ABOVE_BOUND.get();
        (flow, dag.graph.to_parts().1.len(), pruned, above)
    };
    for (family, targets) in [
        (sunrise(), sunrise_targets()),
        (
            sunset(),
            vec![Integral(vec![2, 2, 1]), Integral(vec![1, 2, 2])],
        ),
    ] {
        let (structural, structural_searched, none, none_above) = build(&family, &targets, 0);
        let (flow, searched, pruned, above) = build(&family, &targets, 1);
        // Above the bound the old rule searched the structural frontier whole.
        assert!(above > 0, "{}: no frontier above the bound was pruned", family.name);
        assert!(pruned >= above, "{}", family.name);
        assert_eq!((none, none_above), (0, 0), "{}: pruned at zero", family.name);
        assert!(searched <= structural_searched, "{}", family.name);
        assert_eq!(flow.reduced.basis, structural.reduced.basis);
        assert_eq!(flow.reduced.matrix, structural.reduced.matrix);
        assert_eq!(flow.reduced.targets, structural.reduced.targets);
    }
}

/// Every raw search of a family shares the family's search memo, whichever
/// sample (session) requests it: an extension requested by another sample
/// finds the first build's searches there. The requesting samples' session
/// memos are left to their own solves, and the family memo is released with
/// the family's graph.
#[test]
fn raw_searches_of_a_family_share_one_search_memo() {
    let family = sunrise();
    let inner = backend();
    let profile = inner.native_dag_profile().unwrap();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let sessions = [
        Arc::new(crate::native::RayMemo::default()),
        Arc::new(crate::native::RayMemo::default()),
    ];
    let request = |sample: usize, epsilon: Rational, targets: &[Integral]| {
        let context = RunContext::default().with_native_ray_memo(&sessions[sample]);
        DagBackend::new(&inner, profile, epsilon, dags.clone())
            .reduce(&family, targets, &context)
            .unwrap()
    };
    request(
        0,
        Rational::from((1, 10)),
        &[Integral(vec![2, 1, 1, -1, 0])],
    );
    let entry = only_entry(&dags);
    let memo = entry.memo.lock().unwrap().clone().expect("family memo");
    let first = memo.telemetry();
    assert!(
        first.rays.admitted + first.batches.admitted > 0,
        "{first:?}"
    );
    // Another sample extends the graph with a target of the same rays.
    request(1, Rational::from((3, 7)), &[Integral(vec![3, 1, 1, -1, 0])]);
    assert_eq!(dags.stats().extensions, 1);
    let second = memo.telemetry();
    assert!(
        second.rays.hits + second.batches.hits > first.rays.hits + first.batches.hits,
        "{second:?}"
    );
    for session in &sessions {
        assert_eq!(session.charged(), 0);
    }
    assert_eq!(entry.memo_bytes().unwrap(), memo.charged());
    // An evicted graph releases the family memo with it.
    drop(memo);
    let tight = Arc::new(SymbolicDags::new(1, 1));
    let (outer, sample) = (Rational::from((1, 10)), Rational::from((1, 5)));
    let context = RunContext::default();
    DagBackend::new(&inner, profile, outer, tight.clone())
        .reduce(&family, &[Integral(vec![2, 1, 1, -1, 0])], &context)
        .unwrap();
    DagBackend::new(&inner, profile, sample, tight.clone())
        .reduce(&sunset(), &[Integral(vec![2, 2, 1])], &context)
        .unwrap();
    let entries = tight.entries.lock().unwrap();
    let sunrise_entry = entries
        .values()
        .flatten()
        .find(|(f, _, _)| f.name == family.name)
        .map(|(_, _, e)| e.clone())
        .unwrap();
    assert!(sunrise_entry.current().unwrap().is_none());
    assert!(sunrise_entry.memo.lock().unwrap().is_none());
}

/// Idle families' search memos above the memo budget are dropped, least
/// recently searched first; the family just searched keeps its memo, and
/// both graphs stay. A later fit grid releases all memos.
#[test]
fn idle_family_memos_above_the_memo_budget_are_dropped() {
    let inner = backend();
    let profile = inner.native_dag_profile().unwrap();
    let memo_of = |dags: &SymbolicDags, name: &str| {
        let entries = dags.entries.lock().unwrap();
        let entry = entries
            .values()
            .flatten()
            .find(|(f, _, _)| f.name == name)
            .map(|(_, _, e)| e.clone())
            .unwrap();
        drop(entries);
        let memo = entry.memo.lock().unwrap().clone();
        (entry, memo)
    };
    let context = RunContext::default();
    for (budget, kept) in [(0, false), (usize::MAX, true)] {
        let mut dags = SymbolicDags::new(1, usize::MAX);
        dags.memo_budget = budget;
        let dags = Arc::new(dags);
        DagBackend::new(&inner, profile, Rational::from((1, 10)), dags.clone())
            .reduce(&sunrise(), &[Integral(vec![2, 1, 1, -1, 0])], &context)
            .unwrap();
        let (first, memo) = memo_of(&dags, &sunrise().name);
        assert!(memo.is_some_and(|memo| memo.charged() > 0));
        DagBackend::new(&inner, profile, Rational::from((1, 5)), dags.clone())
            .reduce(&sunset(), &[Integral(vec![2, 2, 1])], &context)
            .unwrap();
        let (second, memo) = memo_of(&dags, &sunset().name);
        assert!(memo.is_some_and(|memo| memo.charged() > 0));
        assert_eq!(first.memo.lock().unwrap().is_some(), kept);
        assert!(first.current().unwrap().is_some());
        assert!(second.current().unwrap().is_some());
        // A later fit grid releases every memo and keeps the graphs.
        dags.release_search_memos().unwrap();
        for entry in [&first, &second] {
            assert!(entry.memo.lock().unwrap().is_none());
            assert!(entry.current().unwrap().is_some());
        }
    }
}

/// Over the table's budget, an idle family's search memo goes before any
/// graph: with room for both graphs and the searched family's memo and
/// front-end cache but not the idle family's memo, the idle memo is dropped
/// with its family's front-end cache and both graphs stay.
#[test]
fn idle_memos_are_shed_before_graphs_are_evicted() {
    let inner = backend();
    let profile = inner.native_dag_profile().unwrap();
    let context = RunContext::default();
    let entry_of = |dags: &SymbolicDags, name: &str| {
        let entries = dags.entries.lock().unwrap();
        entries
            .values()
            .flatten()
            .find(|(f, _, _)| f.name == name)
            .map(|(_, _, e)| e.clone())
            .unwrap()
    };
    let run = |dags: &Arc<SymbolicDags>| {
        DagBackend::new(&inner, profile, Rational::from((1, 10)), dags.clone())
            .reduce(&sunrise(), &[Integral(vec![2, 1, 1, -1, 0])], &context)
            .unwrap();
        DagBackend::new(&inner, profile, Rational::from((1, 5)), dags.clone())
            .reduce(&sunset(), &[Integral(vec![2, 2, 1])], &context)
            .unwrap();
        (
            entry_of(dags, &sunrise().name),
            entry_of(dags, &sunset().name),
        )
    };
    // Unbounded: what each family holds.
    let (first, second) = run(&Arc::new(SymbolicDags::new(1, usize::MAX)));
    let graph = |entry: &Arc<DagEntry>| entry.current().unwrap().map_or(0, |dag| dag.bytes);
    let idle_memo = first.memo_bytes().unwrap();
    assert!(idle_memo > 0);
    // Both families' front-end caches are charged (Review U).
    assert!(first.family.bytes() > 0 && second.family.bytes() > 0);
    let room = graph(&first)
        + graph(&second)
        + first.predictor_bytes().unwrap()
        + second.predictor_bytes().unwrap()
        + second.memo_bytes().unwrap()
        + second.family.bytes();
    // Room for everything but the idle family's memo and front-end cache.
    let dags = Arc::new(SymbolicDags::new(1, room));
    let (first, second) = run(&dags);
    assert!(first.memo.lock().unwrap().is_none());
    assert_eq!(first.family.bytes(), 0, "the idle family's front end goes with its memo");
    assert!(first.current().unwrap().is_some());
    assert!(second.current().unwrap().is_some());
    assert!(second.memo.lock().unwrap().is_some());
    assert_eq!(dags.stats().evictions, 0);
}

/// Cancellation requested while leaf searches are shared stops the search
/// with a cancellation error and leaves no open share behind.
#[test]
fn cancellation_stops_a_shared_native_search_cleanly() {
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap(),
    );
    let dags = Arc::new(SymbolicDags::with_helpers(1, usize::MAX, 3));
    dags.attach_pool(&pool);
    let flag = Arc::new(std::sync::atomic::AtomicBool::new(false));
    let events = Arc::new(AtomicU64::new(0));
    let (trigger, count) = (flag.clone(), events.clone());
    let context = RunContext {
        cancellation: crate::CancellationToken::from_flag(flag.clone()),
        // Cancel inside the search, after it has started sharing.
        progress: Some(Arc::new(move |event| {
            if matches!(event, crate::Progress::ParametricReduction { .. })
                && count.fetch_add(1, Ordering::Relaxed) == 2
            {
                trigger.store(true, Ordering::Relaxed);
            }
        })),
    }
    .with_symbolic_dags(&dags);
    let outcome = PreparedFlow::new_at_epsilon(
        &sunrise(),
        &sunrise_targets(),
        &KinematicPoint::default(),
        &backend(),
        &FlowOptions::default(),
        &context,
        &Rational::from((1, 10)),
    );
    assert!(events.load(Ordering::Relaxed) >= 3);
    assert!(
        matches!(outcome, Err(crate::Error::Cancelled)),
        "{:?}",
        outcome.err()
    );
    assert!(!dags.board().has_offers());
}

#[test]
fn concurrent_fits_reproduce_the_single_worker_fit_bit_for_bit() {
    let family = sunset();
    let fit = |workers| {
        let options = FlowOptions {
            workers,
            ..Default::default()
        };
        crate::solve_integrals(
            &family,
            &[Integral(vec![1, 1, 1])],
            &KinematicPoint::default(),
            0,
            &options,
            &backend(),
            &RunContext::default(),
        )
        .unwrap()
        .remove(0)
    };
    let single = fit(1);
    let parallel = fit(4);
    assert_eq!(single.coefficients, parallel.coefficients);
    assert_eq!(single.verified_digits, parallel.verified_digits);
}

/// Every rule of a searched graph, replayed with certified modular
/// arithmetic, has exactly the canonical coefficients of exact replay.
#[test]
fn modular_replay_reproduces_exact_replay_atom_for_atom() {
    let family = sunrise();
    let targets = sunrise_targets();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = RunContext::default().with_symbolic_dags(&dags);
    prepare(&family, &targets, &Rational::from((1, 10)), &shared);
    let dag = only_entry(&dags).current().unwrap().unwrap();
    let (reduction, _) = dag.graph.to_parts();
    let all = reduction.rules.keys().cloned().collect::<Vec<_>>();
    assert!(all.len() > 20);
    let context = RunContext::default();
    let substitution = backend().native_dag_profile().unwrap().substitution;
    let mut modular = 0;
    for epsilon in fibers() {
        let fiber = EpsilonFiber {
            symbol: family.epsilon,
            value: epsilon.clone(),
        };
        for targets in [&all[..], &all[..all.len() / 2], &all[all.len() - 3..]] {
            let replay = |mode| {
                crate::native::replay_graph(
                    &dag.graph,
                    targets,
                    &fiber,
                    substitution,
                    &context,
                    mode,
                    crate::native::ReplayBudget::default(),
                )
                .unwrap()
            };
            let (exact, report) = replay(ReplayMode::Exact);
            assert!(!report.modular);
            let (certified, report) = replay(ReplayMode::Modular { minimum_nodes: 0 });
            assert!(report.modular, "{report}");
            modular += 1;
            match (exact, certified) {
                (RawReplay::Reduced(a), RawReplay::Reduced(b)) => {
                    assert_eq!(a.rules, b.rules, "epsilon={epsilon}");
                    assert_eq!(a.residuals, b.residuals);
                    assert_eq!(a.nonzero_conditions, b.nonzero_conditions);
                }
                (RawReplay::Uncovered(a), RawReplay::Uncovered(b)) => assert_eq!(a, b),
                _ => panic!("modular and exact replay disagree on coverage"),
            }
        }
    }
    assert_eq!(modular, 3 * fibers().len());
}

/// Every proof budget, from skipping modular replay to an unlimited proof,
/// returns the rows of exact replay; only the path differs.
#[test]
fn every_proof_budget_returns_the_exact_rows() {
    use crate::native::ReplayBudget;
    let family = sunrise();
    let targets = sunrise_targets();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = RunContext::default().with_symbolic_dags(&dags);
    prepare(&family, &targets, &Rational::from((1, 10)), &shared);
    let dag = only_entry(&dags).current().unwrap().unwrap();
    let (reduction, _) = dag.graph.to_parts();
    let all = reduction.rules.keys().cloned().collect::<Vec<_>>();
    let context = RunContext::default();
    let substitution = backend().native_dag_profile().unwrap().substitution;
    let modular = ReplayMode::Modular { minimum_nodes: 0 };
    for epsilon in fibers() {
        let fiber = EpsilonFiber {
            symbol: family.epsilon,
            value: epsilon.clone(),
        };
        let replay = |mode, budget| {
            let (replayed, report) = crate::native::replay_graph(
                &dag.graph,
                &all,
                &fiber,
                substitution,
                &context,
                mode,
                budget,
            )
            .unwrap();
            let RawReplay::Reduced(reduction) = replayed else {
                panic!("uncovered replay at epsilon={epsilon}");
            };
            (reduction, report)
        };
        let (exact, report) = replay(ReplayMode::Exact, ReplayBudget::default());
        assert!(!report.modular && !report.skipped && report.exact_seconds > 0.0);
        let (skipped, report) = replay(modular, ReplayBudget::Skip);
        assert!(
            report.skipped && !report.modular && !report.admitted,
            "{report}"
        );
        assert_eq!(report.declined, None);
        let (starved, report) = replay(modular, ReplayBudget::Work(0));
        assert!(!report.modular && !report.admitted, "{report}");
        assert_eq!(report.declined.as_deref(), Some("Proof"));
        assert!(report.proof.work > 0);
        let (proven, report) = replay(modular, ReplayBudget::Work(u128::MAX));
        assert!(report.modular && report.admitted, "{report}");
        assert!(report.modular_seconds > 0.0 && report.exact_seconds == 0.0);
        for other in [&skipped, &starved, &proven] {
            assert_eq!(exact.rules, other.rules, "epsilon={epsilon}");
            assert_eq!(exact.residuals, other.residuals);
            assert_eq!(exact.nonzero_conditions, other.nonzero_conditions);
        }
    }
}

/// The replay-cost policy: the fixed budget until the exact replay is
/// timed, then a proof only if estimated well below it or measured faster.
#[test]
fn replay_costs_admit_only_proofs_cheaper_than_exact_replay() {
    use crate::native::{ReplayBudget, ReplayCost, ReplayReport};
    let exact = |seconds| ReplayReport {
        exact_seconds: seconds,
        ..Default::default()
    };
    let declined = |seconds, work| {
        let mut report = exact(seconds);
        report.declined = Some("Proof".into());
        report.proof.work = work;
        report
    };
    let modular = |seconds| ReplayReport {
        modular: true,
        admitted: true,
        modular_seconds: seconds,
        ..Default::default()
    };
    let unknown = ReplayCost::default();
    assert_eq!(unknown.budget(), ReplayBudget::default());
    let work = |cost: &ReplayCost| match cost.budget() {
        ReplayBudget::Work(work) => work,
        ReplayBudget::Skip => 0,
    };
    // A proof estimated at 1.2 s (1e8 units) against 10 s exact is
    // attempted within 0.8 of the exact replay; at 120 s it is not.
    let mut cheap = ReplayCost::default();
    cheap.record(&declined(10.0, 100_000_000));
    assert_eq!(work(&cheap), (0.8 * 10.0 / 12e-9) as u128);
    let mut dear = ReplayCost::default();
    dear.record(&declined(10.0, 10_000_000_000));
    assert_eq!(dear.budget(), ReplayBudget::Skip);
    // A proven replay measured faster keeps its budget; slower skips.
    cheap.record(&modular(4.0));
    assert_eq!(cheap.estimate, None);
    assert_eq!(work(&cheap), (2.0 * 10.0 / 12e-9) as u128);
    let mut slow = cheap;
    slow.record(&modular(11.0));
    assert_eq!(slow.budget(), ReplayBudget::Skip);
    // An admitted replay that declined after reconstruction cost more
    // than the exact replay alone.
    let mut wasted = ReplayCost::default();
    let mut report = exact(3.0);
    report.admitted = true;
    report.modular_seconds = 0.5;
    report.declined = Some("Verification".into());
    wasted.record(&report);
    assert_eq!(wasted.modular, Some(3.5));
    assert_eq!(wasted.budget(), ReplayBudget::Skip);
    // A measured exact cost caps the proof directly: 10 ms exact admits
    // 0.8 * 10 ms of proof work, below the default for unknown costs.
    let mut small = ReplayCost::default();
    small.record(&exact(0.01));
    assert_eq!(work(&small), (0.8 * 0.01 / 12e-9) as u128);
    assert!(work(&small) < work(&unknown));
    let mut tiny = ReplayCost::default();
    tiny.record(&exact(1e-6));
    assert_eq!(work(&tiny), (0.8 * 1e-6 / 12e-9) as u128);
    // Bounds that overflow or exceed proof memory are never retried.
    for reason in ["Overflow", "ProofMemory"] {
        let mut report = declined(10.0, u128::MAX);
        report.declined = Some(reason.into());
        let mut cost = ReplayCost::default();
        cost.record(&report);
        assert_eq!(cost.budget(), ReplayBudget::Skip, "{reason}");
    }
}

/// The time an attempt spent bounding the rows counts toward its estimate:
/// bounds of 9 s against an 8 s exact replay skip later attempts even when
/// the proof itself would be cheap.
#[test]
fn bounding_time_counts_toward_a_declined_attempt() {
    use crate::native::{ReplayBudget, ReplayCost, ReplayReport};
    let mut report = ReplayReport {
        exact_seconds: 8.0,
        declined: Some("Proof".into()),
        ..Default::default()
    };
    report.proof.work = 1;
    report.proof.bounds_seconds = 9.0;
    let mut cost = ReplayCost::default();
    cost.record(&report);
    assert_eq!(cost.estimate, Some(9.0 + 12e-9));
    assert_eq!(cost.budget(), ReplayBudget::Skip);
}

/// One unmeasured modular attempt per family at a time: other replays of
/// any of its sets are deferred to exact replays (and estimated as such
/// before admission) until the claim is released; an attempt declined as
/// too dear makes the family's unmeasured sets replay exactly, which a
/// measured modular replay of the family undoes. Sets with modular
/// measurements of their own follow them.
#[test]
fn unmeasured_modular_attempts_are_single_flight_per_family() {
    use crate::native::{FamilyCost, Probe, ReplayBudget, ReplayCost, ReplayReport};
    let always = |_: ReplayBudget| true;
    let attempts = |b: ReplayBudget| matches!(b, ReplayBudget::Work(_));
    let mut family = FamilyCost::default();
    let (a, b) = (ReplayCost::default(), ReplayCost::default());
    assert_eq!(a.peek(family, attempts), ReplayBudget::default());
    assert_eq!(
        a.claim(&mut family, attempts),
        (ReplayBudget::default(), Probe::Claimed)
    );
    // Another set of the family, and the same set again, are deferred.
    assert_eq!(b.peek(family, attempts), ReplayBudget::Skip);
    assert_eq!(
        b.claim(&mut family, attempts),
        (ReplayBudget::Skip, Probe::Deferred)
    );
    assert_eq!(
        a.claim(&mut family, attempts),
        (ReplayBudget::Skip, Probe::Deferred)
    );
    // A replay that would not attempt one is neither deferred nor counted.
    assert_eq!(
        b.claim(&mut family, |_| false),
        (ReplayBudget::default(), Probe::None)
    );
    // A set whose exact replay was timed but has no modular measurement
    // still waits for the family's attempt.
    let mut timed = ReplayCost::default();
    timed.record_in(
        &mut family,
        &ReplayReport {
            exact_seconds: 10.0,
            ..Default::default()
        },
    );
    assert!(!family.declined);
    assert_eq!(
        timed.claim(&mut family, attempts),
        (ReplayBudget::Skip, Probe::Deferred)
    );
    // The attempt declines as too dear: the family's unmeasured sets
    // replay exactly from now on, without claiming.
    let mut declined = ReplayReport {
        exact_seconds: 10.0,
        declined: Some("Proof".into()),
        ..Default::default()
    };
    declined.proof.bounds_seconds = 9.0;
    let mut a = a;
    a.record_in(&mut family, &declined);
    family.probing = false;
    assert!(family.declined);
    for cost in [a, b, timed] {
        assert_eq!(cost.budget_in(family), ReplayBudget::Skip);
        assert_eq!(cost.peek(family, always), ReplayBudget::Skip);
        assert_eq!(
            cost.claim(&mut family, attempts),
            (ReplayBudget::Skip, Probe::None)
        );
    }
    assert!(!family.probing);
    // A set measured faster modularly keeps its own budget.
    let mut fast = ReplayCost::default();
    fast.record(&ReplayReport {
        exact_seconds: 10.0,
        ..Default::default()
    });
    fast.record(&ReplayReport {
        modular: true,
        admitted: true,
        modular_seconds: 2.0,
        ..Default::default()
    });
    let budget = fast.budget_in(family);
    assert!(matches!(budget, ReplayBudget::Work(_)));
    assert_eq!(fast.claim(&mut family, attempts), (budget, Probe::None));
    // Its next measured modular replay clears the family's verdict.
    fast.record_in(
        &mut family,
        &ReplayReport {
            modular: true,
            admitted: true,
            modular_seconds: 2.0,
            ..Default::default()
        },
    );
    assert!(!family.declined);
    assert_eq!(b.budget_in(family), ReplayBudget::default());
    // A cheap declined estimate does not mark the family.
    let mut cheap = ReplayCost::default();
    let mut report = declined.clone();
    report.proof.bounds_seconds = 1.0;
    cheap.record_in(&mut family, &report);
    assert!(!family.declined);
}

/// A target set measured cheaper to replay exactly skips modular replay on
/// later fibers, and still reduces like a fresh sampled reduction.
#[test]
fn measured_costs_choose_the_replay_path_on_later_fibers() {
    TEST_REPLAY.set(Some(ReplayMode::Modular { minimum_nodes: 0 }));
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    TEST_REPLAY.set(None);
    let shared = RunContext::default().with_symbolic_dags(&dags);
    let family = sunrise();
    let targets = sunrise_targets();
    let fibers = fibers();
    // The first fiber replays each request alone, the second jointly with
    // the request that followed it.
    for epsilon in &fibers[..2] {
        prepare(&family, &targets, epsilon, &shared);
    }
    let entry = only_entry(&dags);
    let recorded = entry.costs.lock().unwrap().sets.clone();
    assert!(!recorded.is_empty());
    assert!(
        recorded.values().all(|c| c.modular.is_some()),
        "{recorded:?}"
    );
    // Pretend every target set replayed far faster exactly than modularly.
    for cost in entry.costs.lock().unwrap().sets.values_mut() {
        cost.exact = Some(1e-9);
        cost.modular = Some(f64::INFINITY);
    }
    let before = dags.stats();
    for epsilon in &fibers[2..] {
        let replayed = prepare(&family, &targets, epsilon, &shared);
        let fresh = prepare(&family, &targets, epsilon, &RunContext::default());
        assert_same_system(&replayed, &fresh);
    }
    let after = dags.stats();
    // Seeded target sets replay exactly from now on; target sets first met
    // on a later fiber start from the default budget.
    let costs = entry.costs.lock().unwrap();
    for key in recorded.keys() {
        assert_eq!(
            costs.sets[key].modular,
            Some(f64::INFINITY),
            "{:?}",
            costs.sets[key]
        );
    }
    assert!(after.modular_skips > before.modular_skips, "{after:?}");
    assert_eq!(
        after.modular_skips - before.modular_skips + after.modular_replays - before.modular_replays,
        after.replays - before.replays,
        "{after:?}"
    );
}

/// Target groups replayed jointly reduce exactly as replayed one by one,
/// overlapping groups and leaves included, exactly and modularly.
#[test]
fn joint_replays_equal_replays_one_group_at_a_time() {
    use crate::native::ReplayBudget;
    let family = sunrise();
    let targets = sunrise_targets();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = RunContext::default().with_symbolic_dags(&dags);
    prepare(&family, &targets, &Rational::from((1, 10)), &shared);
    let dag = only_entry(&dags).current().unwrap().unwrap();
    let (reduction, _) = dag.graph.to_parts();
    let all = reduction.rules.keys().cloned().collect::<Vec<_>>();
    let leaf = reduction.residuals[0].clone();
    let h = all.len() / 2;
    assert!(h > 4);
    let mut tail = all[h - 3..].to_vec();
    tail.push(leaf);
    let context = RunContext::default();
    let substitution = backend().native_dag_profile().unwrap().substitution;
    for epsilon in fibers() {
        let fiber = EpsilonFiber {
            symbol: family.epsilon,
            value: epsilon.clone(),
        };
        for mode in [ReplayMode::Exact, ReplayMode::Modular { minimum_nodes: 0 }] {
            for groups in [[&all[..h], &all[h..]], [&all[..h + 3], &tail[..]]] {
                let (joint, _) = crate::native::replay_graph_groups(
                    &dag.graph,
                    &groups,
                    &fiber,
                    substitution,
                    &context,
                    mode,
                    ReplayBudget::default(),
                )
                .unwrap();
                for (group, joint) in groups.iter().zip(joint) {
                    let (alone, _) = crate::native::replay_graph(
                        &dag.graph,
                        group,
                        &fiber,
                        substitution,
                        &context,
                        mode,
                        ReplayBudget::default(),
                    )
                    .unwrap();
                    match (alone, joint) {
                        (RawReplay::Reduced(a), RawReplay::Reduced(b)) => {
                            assert_eq!(a.rules, b.rules, "epsilon={epsilon} {mode:?}");
                            assert_eq!(a.residuals, b.residuals);
                            assert_eq!(a.nonzero_conditions, b.nonzero_conditions);
                        }
                        _ => panic!("uncovered replay at epsilon={epsilon}"),
                    }
                }
            }
        }
    }
}

/// Later fibers replay a request together with the request that followed
/// it on earlier ones, and serve the latter from that joint replay; every
/// system matches a fresh sampled reduction.
#[test]
fn predicted_requests_replay_jointly_on_later_fibers() {
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = RunContext::default().with_symbolic_dags(&dags);
    let family = sunrise();
    let targets = sunrise_targets();
    for epsilon in fibers() {
        let replayed = prepare(&family, &targets, &epsilon, &shared);
        let fresh = prepare(&family, &targets, &epsilon, &RunContext::default());
        assert_same_system(&replayed, &fresh);
    }
    let stats = dags.stats();
    assert!(stats.joint_hits > 0, "{stats:?}");
    assert!(stats.joint_replays >= stats.joint_hits, "{stats:?}");
}

/// A joint replay is served only on the graph snapshot it was made on: once
/// the family's graph is replaced, the request replays again.
#[test]
fn a_joint_replay_is_served_only_on_its_own_graph_snapshot() {
    let family = sunrise();
    let inner = backend();
    let profile = inner.native_dag_profile().unwrap();
    let context = RunContext::default();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let targets = sunrise_targets();
    let fibers = fibers();
    let fiber = |k: usize| DagBackend::new(&inner, profile, fibers[k].clone(), dags.clone());
    let first = fiber(0);
    first.reduce(&family, &targets, &context).unwrap();
    let entry = only_entry(&dags);
    let (reduction, _) = entry.current().unwrap().unwrap().graph.to_parts();
    let next = reduction
        .rules
        .keys()
        .filter(|i| !targets.contains(i))
        .take(5)
        .cloned()
        .collect::<Vec<_>>();
    assert_eq!(next.len(), 5);
    first.reduce(&family, &next, &context).unwrap();
    let check = |k: usize, served: bool, replace: bool| {
        let backend = fiber(k);
        let before = dags.stats();
        backend.reduce(&family, &targets, &context).unwrap();
        assert_eq!(dags.stats().joint_replays, before.joint_replays + 1);
        if replace {
            let old = entry.current().unwrap().unwrap();
            let (reduction, visited) = old.graph.to_parts();
            let copy = RawDag::new(
                RawGraph::new(reduction, visited).unwrap(),
                old.requests.clone(),
            );
            *entry.snapshot.lock().unwrap() = Some(Arc::new(copy));
        }
        let replayed = backend.reduce(&family, &next, &context).unwrap();
        let after = dags.stats();
        assert_eq!(after.joint_hits, before.joint_hits + usize::from(served));
        assert_eq!(after.replays, before.replays + 2);
        let reference = SampledBackend {
            backend: &inner,
            epsilon: fibers[k].clone(),
        }
        .reduce(&family, &next, &context)
        .unwrap();
        for target in &next {
            assert_same_combination(
                &replayed.expand(target).unwrap(),
                &reference.expand(target).unwrap(),
            );
        }
    };
    check(1, true, false);
    check(2, false, true);
    check(3, true, false);
}

/// The compact graph converts back to the searched rules losslessly.
#[test]
fn compact_graphs_hold_the_searched_rules_losslessly_and_compactly() {
    let family = sunrise();
    let targets = sunrise_targets();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = RunContext::default().with_symbolic_dags(&dags);
    prepare(&family, &targets, &Rational::from((-2, 13)), &shared);
    let dag = only_entry(&dags).current().unwrap().unwrap();
    let (reduction, visited) = dag.graph.to_parts();
    let again = RawGraph::new(reduction.clone(), visited.clone()).unwrap();
    let (back, searched) = again.to_parts();
    assert_eq!(back.rules, reduction.rules);
    assert_eq!(back.residuals, reduction.residuals);
    assert_eq!(back.nonzero_conditions, reduction.nonzero_conditions);
    assert_eq!(searched, visited);
    assert_eq!(again.footprint(), dag.graph.footprint());
    let terms = reduction.rules.values().map(BTreeMap::len).sum::<usize>();
    assert_eq!(dag.graph.terms(), terms);
    assert!(dag.graph.distinct_coefficients() < terms);
    // Every stored atom once, plus 4-byte edges and interned integrals.
    let atoms = reduction
        .rules
        .values()
        .flat_map(|r| r.values())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .chain(&reduction.nonzero_conditions)
        .map(|a| std::mem::size_of::<Atom>() + a.as_view().get_data().len())
        .sum::<usize>();
    assert!(dag.graph.footprint() >= atoms + 8 * terms);
    assert!(dag.graph.footprint() <= atoms + 8 * terms + 64 * visited.len() + 4096);
}

/// Every test above, with certified modular replay forced on every graph.
mod modular_everywhere {
    use super::*;

    fn forced(test: fn()) {
        TEST_REPLAY.set(Some(ReplayMode::Modular { minimum_nodes: 0 }));
        test();
        TEST_REPLAY.set(None);
    }

    #[test]
    fn replays_every_fiber_like_a_fresh_sampled_reduction() {
        forced(super::one_raw_graph_replays_every_fiber_like_a_fresh_sampled_reduction);
    }

    #[test]
    fn guard_fallback() {
        forced(super::a_guard_vanishing_on_a_fiber_falls_back_to_a_fresh_sampled_reduction);
    }

    #[test]
    fn denominator_fallback() {
        forced(super::a_denominator_vanishing_on_a_fiber_falls_back_to_a_fresh_sampled_reduction);
    }

    #[test]
    fn requested_leaves() {
        forced(super::a_leaf_requested_with_new_targets_is_searched_again_like_a_sampled_request);
    }

    #[test]
    fn hidden_leaves() {
        forced(super::a_leaf_cancelled_on_the_searching_fiber_extends_the_graph_on_another);
    }

    #[test]
    fn concurrency() {
        forced(super::concurrent_builds_and_replays_are_deterministic);
    }

    #[test]
    fn concurrent_fits() {
        forced(super::concurrent_fits_reproduce_the_single_worker_fit_bit_for_bit);
    }

    #[test]
    fn joint_replays() {
        forced(super::predicted_requests_replay_jointly_on_later_fibers);
    }

    #[test]
    fn forced_tables_replay_modularly() {
        TEST_REPLAY.set(Some(ReplayMode::Modular { minimum_nodes: 0 }));
        let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
        TEST_REPLAY.set(None);
        let shared = RunContext::default().with_symbolic_dags(&dags);
        let family = sunrise();
        let targets = sunrise_targets();
        for epsilon in fibers() {
            let replayed = prepare(&family, &targets, &epsilon, &shared);
            let fresh = prepare(&family, &targets, &epsilon, &RunContext::default());
            assert_same_system(&replayed, &fresh);
        }
        let stats = dags.stats();
        assert!(stats.modular_replays > 0, "{stats:?}");
        assert_eq!(stats.modular_declines, 0, "{stats:?}");
        assert_eq!(stats.modular_replays, stats.replays, "{stats:?}");
    }
}

/// A one-loop bubble with one internal mass, as in the session tests.
fn bubble() -> IntegralFamily {
    let m = Atom::var(symbol!("symbolic_dag_tests::bubble_m"));
    IntegralFamily {
        name: "symbolic_dag_probe_bubble".into(),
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
        epsilon: symbol!("symbolic_dag_tests::eps"),
        dimension: 4,
    }
}

#[test]
#[ignore = "run in a child process by a_probe_point_override_never_reads_or_publishes_a_shared_graph"]
fn probe_point_override_dag_child() {
    if std::env::var_os("RUSTFLOW_PROBE_CHILD").is_none() {
        return;
    }
    let set = |value: Option<&str>| match value {
        // SAFETY: this child process runs exactly one test thread.
        Some(value) => unsafe { std::env::set_var("RUSTRED_PROBE_POINT", value) },
        None => unsafe { std::env::remove_var("RUSTRED_PROBE_POINT") },
    };
    set(None);
    let family = bubble();
    let inner = RustRedBackend {
        max_depth: 0,
        native_workers: 1,
        bubble_subloops: false,
        parametric_rules: false,
        symmetry_rules: false,
        ..Default::default()
    };
    let profile = inner.native_dag_profile().unwrap();
    let epsilon = Rational::from((1, 10));
    let targets = [[2, 1], [1, 2], [3, 1], [1, 3]].map(|p| Integral(p.to_vec()));
    let expected = inner
        .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
        .unwrap();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let shared = DagBackend::new(&inner, profile, epsilon.clone(), dags.clone());
    let tables = |dags: &SymbolicDags| dags.entries.lock().unwrap().values().flatten().count();
    // An override present on entry bypasses the table entirely.
    set(Some("1,0,0,0"));
    shared
        .reduce(&family, &targets, &RunContext::default())
        .unwrap();
    set(None);
    assert_eq!(tables(&dags), 0);
    assert_eq!(dags.stats().builds, 0);
    // An override set and cleared by progress callbacks around each sector
    // search leaves the environment clean at entry and exit, yet the search
    // it steered is never published.
    let starts = Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let seen = starts.clone();
    let steered = RunContext {
        progress: Some(Arc::new(move |event| match event {
            // SAFETY: single-threaded child process; no worker searches during callbacks.
            Progress::SectorReduction { .. } => {
                seen.fetch_add(1, Ordering::Relaxed);
                unsafe { std::env::set_var("RUSTRED_PROBE_POINT", "1,0,0,0") };
            }
            Progress::SectorReduced { .. } => unsafe {
                std::env::remove_var("RUSTRED_PROBE_POINT")
            },
            _ => {}
        })),
        ..Default::default()
    };
    shared.reduce(&family, &targets, &steered).unwrap();
    set(None);
    assert!(starts.load(Ordering::Relaxed) > 0);
    assert!(only_entry(&dags).current().unwrap().is_none());
    // A clean request searches again, publishes, and matches a fresh sampled
    // reduction.
    let clean = shared
        .reduce(&family, &targets, &RunContext::default())
        .unwrap();
    assert!(only_entry(&dags).current().unwrap().is_some());
    for target in &targets {
        assert_same_combination(
            &clean.expand(target).unwrap(),
            &expected.expand(target).unwrap(),
        );
    }
    // An override set by the request's own `Progress::Reduction` callback,
    // after the entry check, is seen before the warm graph (or a prefetched
    // replay) is read: the request reduces unshared, and the table and its
    // counters are untouched.
    let before = dags.stats();
    let warm = only_entry(&dags).current().unwrap().unwrap();
    let late = RunContext {
        progress: Some(Arc::new(|event| {
            if let Progress::Reduction { .. } = event {
                // SAFETY: single-threaded child process.
                unsafe { std::env::set_var("RUSTRED_PROBE_POINT", "1,0,0,0") };
            }
        })),
        ..Default::default()
    };
    let unshared = shared.reduce(&family, &targets, &late).unwrap();
    set(None);
    assert_eq!(dags.stats(), before);
    assert!(Arc::ptr_eq(
        &only_entry(&dags).current().unwrap().unwrap(),
        &warm
    ));
    for target in &targets {
        assert_same_combination(
            &unshared.expand(target).unwrap(),
            &expected.expand(target).unwrap(),
        );
    }
    println!("dag-probe-child-ok");
}

#[test]
fn a_probe_point_override_never_reads_or_publishes_a_shared_graph() {
    let output = std::process::Command::new(std::env::current_exe().unwrap())
        .args([
            "--ignored",
            "--exact",
            "reduction::symbolic_dag::tests::probe_point_override_dag_child",
            "--test-threads=1",
            "--nocapture",
        ])
        .env("RUSTFLOW_PROBE_CHILD", "1")
        .env_remove("RUSTRED_PROBE_POINT")
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success() && stdout.contains("dag-probe-child-ok"),
        "{stdout}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

/// A search started from a Rayon worker runs on a detached OS thread under
/// the caller's cooperative Symbolica budgets.
#[test]
fn a_detached_search_keeps_the_callers_budget() {
    use symbolica::utils::resources::{ResourceBudget, ResourceLimits};
    let budget = ResourceBudget::new(ResourceLimits {
        max_elapsed: Some(std::time::Duration::from_secs(3600)),
        ..Default::default()
    });
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let (inside, thread) = pool
        .install(|| {
            budget.run(|| {
                detached(|| {
                    let captured = format!("{:?}", ResourceBudget::capture_current());
                    Ok((
                        captured != "CapturedResourceBudgets([])",
                        std::thread::current().name().map(str::to_owned),
                    ))
                })
            })
        })
        .unwrap();
    assert!(inside);
    assert_eq!(thread.as_deref(), Some("rustflow-symbolic-reduction"));
}

/// Predicted next requests are charged to the table's budget, capped per
/// family, and forgotten with their family's graph.
#[test]
fn predicted_requests_are_charged_capped_and_evicted() {
    let dags = SymbolicDags::new(1, usize::MAX);
    let first = dags.entry(&sunrise(), "predictions").unwrap();
    let second = dags.entry(&bubble(), "predictions").unwrap();
    let targets = sunrise_targets();
    for k in 0..300u32 {
        let mut previous = [0u8; 32];
        previous[..4].copy_from_slice(&k.to_le_bytes());
        assert!(first.record_next_request(previous, &targets).unwrap());
    }
    let follow = first.follow.lock().unwrap();
    // The 257th prediction restarted the map: never more than the cap.
    assert!(follow.next.len() <= MAX_FOLLOW, "{}", follow.next.len());
    assert_eq!(follow.next.len(), 300 - MAX_FOLLOW);
    assert_eq!(follow.bytes, follow.next.len() * targets_bytes(&targets));
    drop(follow);
    let bytes = first.predictor_bytes().unwrap();
    assert!(bytes > 0);
    // Repeating a prediction holds no more bytes.
    let mut previous = [0u8; 32];
    previous[..4].copy_from_slice(&299u32.to_le_bytes());
    assert!(!first.record_next_request(previous, &targets).unwrap());
    assert_eq!(first.predictor_bytes().unwrap(), bytes);
    // Charged to the table: within budget they stay...
    assert_eq!(dags.evict(&second).unwrap(), (0, bytes));
    assert_eq!(first.predictor_bytes().unwrap(), bytes);
    // ...and beyond it they are evicted with the family.
    // Room for one prediction: the least recently used family's go.
    let tight = SymbolicDags::new(1, targets_bytes(&targets));
    let held = tight.entry(&sunrise(), "predictions").unwrap();
    let other = tight.entry(&bubble(), "predictions").unwrap();
    held.record_next_request([1; 32], &targets).unwrap();
    other.record_next_request([2; 32], &targets).unwrap();
    let (_, total) = tight.evict(&other).unwrap();
    assert_eq!(held.predictor_bytes().unwrap(), 0);
    assert!(held.next_request(&[1; 32]).unwrap().is_none());
    assert_eq!(total, targets_bytes(&targets));
    assert_eq!(tight.stats().bytes, total);
}

/// A backend keeps predicted reductions within its prefetch budget: one
/// larger than the budget is not kept, older ones are dropped to fit, and
/// those on evicted graphs are dropped.
#[test]
fn prefetched_reductions_are_bounded_per_backend() {
    let inner = RustRedBackend::default();
    let profile = inner.native_dag_profile().unwrap();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let mut backend = DagBackend::new(&inner, profile, Rational::from((1, 10)), dags.clone());
    let reduction = |rules: usize| Reduction {
        rules: (0..rules)
            .map(|k| {
                (
                    Integral(vec![k as i16, 1]),
                    LinearCombination::from([(Integral(vec![1, 1]), Atom::num(k as i64))]),
                )
            })
            .collect(),
        residuals: vec![Integral(vec![1, 1])],
        nonzero_conditions: Vec::new(),
    };
    let unit = reduction_bytes(&reduction(10));
    backend.prefetch_budget = 2 * unit + unit / 2;
    let families = [sunrise(), bubble()];
    let entries = families
        .iter()
        .map(|f| dags.entry(f, "prefetch").unwrap())
        .collect::<Vec<_>>();
    let graph = |rules| {
        Arc::new(RawDag::new(
            RawGraph::new(reduction(rules), BTreeSet::new()).unwrap(),
            BTreeSet::new(),
        ))
    };
    let live = graph(1);
    let prefetched = |entry: &Arc<DagEntry>, snapshot: &Arc<RawDag>, rules: usize| {
        let reduction = reduction(rules);
        Prefetched {
            entry: entry.clone(),
            key: [rules as u8; 32],
            snapshot: Arc::downgrade(snapshot),
            bytes: reduction_bytes(&reduction),
            reduction,
            report: ReplayReport::default(),
            charge: None,
        }
    };
    let held = |backend: &DagBackend<'_>| {
        let requests = backend.requests.lock().unwrap();
        requests
            .prefetched
            .iter()
            .map(|p| (p.key[0] as usize, p.bytes))
            .collect::<Vec<_>>()
    };
    // Larger than the whole budget: never kept.
    assert!(
        !backend
            .store_prefetched(prefetched(&entries[0], &live, 30))
            .unwrap()
    );
    assert!(held(&backend).is_empty());
    assert!(
        backend
            .store_prefetched(prefetched(&entries[0], &live, 10))
            .unwrap()
    );
    assert!(
        backend
            .store_prefetched(prefetched(&entries[1], &live, 10))
            .unwrap()
    );
    assert_eq!(held(&backend).len(), 2);
    // The family's own earlier prediction is replaced, and the oldest
    // other one dropped to fit.
    assert!(
        backend
            .store_prefetched(prefetched(&entries[0], &live, 12))
            .unwrap()
    );
    assert_eq!(
        held(&backend).iter().map(|h| h.0).collect::<Vec<_>>(),
        [10, 12]
    );
    assert!(held(&backend).iter().map(|h| h.1).sum::<usize>() <= backend.prefetch_budget);
    // A prediction on an evicted graph is dropped at the next store.
    let evicted = graph(2);
    assert!(
        backend
            .store_prefetched(prefetched(&entries[1], &evicted, 1))
            .unwrap()
    );
    drop(evicted);
    assert!(
        backend
            .store_prefetched(prefetched(&entries[0], &live, 2))
            .unwrap()
    );
    assert_eq!(held(&backend).iter().map(|h| h.0).collect::<Vec<_>>(), [2]);
}

/// All backends of one table (the fit's sample workers) share one prefetch
/// budget: a backend makes room by dropping only its own older predictions,
/// a prediction other backends leave no room for is not kept, and every
/// byte returns when a prediction is taken, dropped or its backend ends.
#[test]
fn prefetched_reductions_are_bounded_across_backends() {
    let inner = RustRedBackend::default();
    let profile = inner.native_dag_profile().unwrap();
    let reduction = |rules: usize| Reduction {
        rules: (0..rules)
            .map(|k| {
                (
                    Integral(vec![k as i16, 1]),
                    LinearCombination::from([(Integral(vec![1, 1]), Atom::num(k as i64))]),
                )
            })
            .collect(),
        residuals: vec![Integral(vec![1, 1])],
        nonzero_conditions: Vec::new(),
    };
    let unit = reduction_bytes(&reduction(10));
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX).with_prefetch_budget(2 * unit + unit / 2));
    let backend = |numerator| {
        DagBackend::new(
            &inner,
            profile,
            Rational::from((numerator, 10)),
            dags.clone(),
        )
    };
    let (first, second) = (backend(1), backend(2));
    let families = [sunrise(), bubble()];
    let entries = families
        .iter()
        .map(|f| dags.entry(f, "prefetch-table").unwrap())
        .collect::<Vec<_>>();
    let live = Arc::new(RawDag::new(
        RawGraph::new(reduction(1), BTreeSet::new()).unwrap(),
        BTreeSet::new(),
    ));
    let prefetched = |entry: &Arc<DagEntry>, rules: usize| {
        let reduction = reduction(rules);
        Prefetched {
            entry: entry.clone(),
            key: [rules as u8; 32],
            snapshot: Arc::downgrade(&live),
            bytes: reduction_bytes(&reduction),
            reduction,
            report: ReplayReport::default(),
            charge: None,
        }
    };
    // Within the per-backend budget, beyond the table's: never kept.
    assert!(!first.store_prefetched(prefetched(&entries[0], 30)).unwrap());
    assert_eq!(dags.prefetched_bytes(), 0);
    assert!(first.store_prefetched(prefetched(&entries[0], 10)).unwrap());
    assert!(first.store_prefetched(prefetched(&entries[1], 10)).unwrap());
    assert_eq!(dags.prefetched_bytes(), 2 * unit);
    // The second backend holds nothing of its own to drop: not kept, and
    // the first backend's predictions stay.
    assert!(
        !second
            .store_prefetched(prefetched(&entries[0], 10))
            .unwrap()
    );
    assert_eq!(dags.prefetched_bytes(), 2 * unit);
    assert_eq!(dags.stats().peak_prefetched, 2 * unit);
    // A taken prediction returns its bytes; then the second backend fits.
    *entries[1].snapshot.lock().unwrap() = Some(live.clone());
    assert!(
        first
            .take_prefetched(&entries[1], &[10; 32])
            .unwrap()
            .is_some()
    );
    assert_eq!(dags.prefetched_bytes(), unit);
    assert!(
        second
            .store_prefetched(prefetched(&entries[1], 10))
            .unwrap()
    );
    assert_eq!(dags.prefetched_bytes(), 2 * unit);
    // A backend makes room by dropping its own oldest prediction only.
    assert!(!first.store_prefetched(prefetched(&entries[1], 16)).unwrap());
    assert_eq!(dags.prefetched_bytes(), unit);
    assert!(first.store_prefetched(prefetched(&entries[0], 5)).unwrap());
    assert!(dags.prefetched_bytes() <= 2 * unit + unit / 2);
    assert!(dags.stats().peak_prefetched <= 2 * unit + unit / 2);
    // An ended backend returns everything it held.
    drop(first);
    assert_eq!(dags.prefetched_bytes(), unit);
    drop(second);
    assert_eq!(dags.prefetched_bytes(), 0);
}

/// Large replays wait for the estimated working sets of the running ones;
/// small ones never wait; a replay estimated above the whole budget runs
/// alone, and every share returns. A replay keeps its share until some
/// replay has been refused (its estimate read a second time, which happens
/// only after a check that refused it): on a loaded host the eight threads
/// could start so far apart that none ever waited.
#[test]
fn large_replays_share_a_bounded_budget() {
    use std::sync::atomic::{AtomicBool, AtomicUsize};
    let dags = SymbolicDags::new(1, usize::MAX).with_replay_budget(100);
    let context = RunContext::default();
    let running = AtomicUsize::new(0);
    let peak = AtomicUsize::new(0);
    let refused = AtomicBool::new(false);
    std::thread::scope(|scope| {
        for _ in 0..8 {
            scope.spawn(|| {
                let reads = std::cell::Cell::new(0);
                let estimate = || {
                    reads.set(reads.get() + 1);
                    if reads.get() >= 2 {
                        refused.store(true, Ordering::SeqCst);
                    }
                    30
                };
                let _permit = dags.admit_replay(LARGE_REPLAY, estimate, &context).unwrap();
                let now = running.fetch_add(1, Ordering::SeqCst) + 1;
                peak.fetch_max(now, Ordering::SeqCst);
                let deadline = std::time::Instant::now() + std::time::Duration::from_secs(60);
                while !refused.load(Ordering::SeqCst) {
                    assert!(std::time::Instant::now() < deadline, "no replay was refused");
                    std::thread::sleep(std::time::Duration::from_millis(1));
                }
                std::thread::sleep(std::time::Duration::from_millis(5));
                running.fetch_sub(1, Ordering::SeqCst);
            });
        }
    });
    assert!(peak.load(Ordering::SeqCst) <= 3);
    let stats = dags.stats();
    assert_eq!(stats.large_replays, 8);
    assert!(
        stats.peak_large_replays <= 3 && stats.replay_waits > 0,
        "{stats:?}"
    );
    // Clamped to the whole budget, it waits only for the others.
    let alone = dags
        .admit_replay(LARGE_REPLAY, || usize::MAX, &context)
        .unwrap();
    assert!(dags.governor().reserved() >= 100);
    assert!(!std::thread::scope(|scope| {
        scope
            .spawn(|| dags.admits_replay_now(LARGE_REPLAY, 1))
            .join()
            .unwrap()
    }));
    // Small replays are neither estimated nor charged.
    let small = dags
        .admit_replay(
            LARGE_REPLAY - 1,
            || panic!("a small replay is not estimated"),
            &context,
        )
        .unwrap();
    drop(small);
    drop(alone);
    assert_eq!((dags.governor().reserved(), dags.active_replays()), (0, 0));
}

/// A cancelled waiter returns `Cancelled` instead of waiting for a share,
/// and a replay that panics or fails returns its share.
#[test]
fn replay_waiters_stop_when_cancelled_and_failures_release_shares() {
    let dags = SymbolicDags::new(1, usize::MAX).with_replay_budget(100);
    let held = dags
        .admit_replay(LARGE_REPLAY, || 100, &RunContext::default())
        .unwrap();
    let token = crate::CancellationToken::default();
    let cancellable = RunContext {
        cancellation: token.clone(),
        progress: None,
    };
    std::thread::scope(|scope| {
        let waiter = scope.spawn(|| dags.admit_replay(LARGE_REPLAY, || 1, &cancellable).err());
        std::thread::sleep(std::time::Duration::from_millis(50));
        token.cancel();
        assert!(matches!(waiter.join().unwrap(), Some(Error::Cancelled)));
    });
    drop(held);
    let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _permit = dags
            .admit_replay(LARGE_REPLAY, || 60, &RunContext::default())
            .unwrap();
        panic!("replay failed");
    }));
    assert!(panicked.is_err());
    let failed = (|| -> Result<()> {
        let _permit = dags.admit_replay(LARGE_REPLAY, || 60, &RunContext::default())?;
        Err(Error::Reduction("replay failed".into()))
    })();
    assert!(failed.is_err());
    assert_eq!((dags.governor().reserved(), dags.active_replays()), (0, 0));
}

/// A worker waiting for a replay share helps with work another replay
/// offers, and is admitted once that replay ends.
#[test]
fn replay_waiters_help_offered_work() {
    let dags = SymbolicDags::with_helpers(1, usize::MAX, 2).with_replay_budget(100);
    let context = RunContext::default();
    let held = dags.admit_replay(LARGE_REPLAY, || 100, &context).unwrap();
    let waiter_id = Mutex::new(None);
    std::thread::scope(|scope| {
        let waiter = scope.spawn(|| {
            *waiter_id.lock().unwrap() = Some(std::thread::current().id());
            dags.admit_replay(LARGE_REPLAY, || 50, &context).map(drop)
        });
        std::thread::sleep(std::time::Duration::from_millis(30));
        let workers = crate::native::parallel::Workers::new(Some(dags.board()), 2);
        let items = (0..200).collect::<Vec<u64>>();
        let threads = workers.map(&items, |_| {
            std::thread::sleep(std::time::Duration::from_millis(1));
            std::thread::current().id()
        });
        let waiter_id = waiter_id.lock().unwrap().unwrap();
        assert!(threads.contains(&waiter_id));
        drop(held);
        waiter.join().unwrap().unwrap();
    });
    assert_eq!(dags.stats().replay_waits, 1);
}

/// A replay admitted after another of the same target set recorded its
/// costs uses them: here, it skips the modular attempt measured costlier.
#[test]
fn admitted_replays_use_the_costs_recorded_while_they_waited() {
    let pair = |a: i16, b: i16| Integral(vec![a, b]);
    let atom = |text: &str| Atom::parse(text, "symbolic_dag_gate", Default::default()).unwrap();
    let mut rules = BTreeMap::new();
    let chain = 5_000;
    for k in 1..chain {
        rules.insert(
            pair(1, k),
            BTreeMap::from([
                (pair(1, k - 1), atom("1")),
                (
                    pair(0, k % 4),
                    atom(["x/(x+1)", "eps", "-1/2"][k as usize % 3]),
                ),
            ]),
        );
    }
    rules.insert(pair(1, 0), BTreeMap::from([(pair(0, 0), atom("x"))]));
    let visited = rules
        .iter()
        .flat_map(|(lhs, terms)| std::iter::once(lhs).chain(terms.keys()))
        .cloned()
        .collect::<BTreeSet<_>>();
    let reduction = Reduction {
        rules,
        residuals: (0..4).map(|k| pair(0, k)).collect(),
        ..Default::default()
    };
    let graph = RawGraph::new(reduction, visited).unwrap();
    let targets = [pair(1, chain - 1), pair(1, chain - 2)];
    let key = request_key(&targets);
    let fiber = EpsilonFiber {
        symbol: atom("eps").get_symbol().unwrap(),
        value: Rational::from((1, 7)),
    };
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX).with_replay_budget(1));
    let rustred = backend();
    let backend = DagBackend::new(
        &rustred,
        rustred.native_dag_profile().unwrap(),
        fiber.value.clone(),
        dags.clone(),
    );
    let entry = DagEntry::default();
    let context = RunContext::default();
    let held = dags.admit_replay(LARGE_REPLAY, || 1, &context).unwrap();
    std::thread::scope(|scope| {
        let waiter = scope.spawn(|| {
            let prepared = crate::native::prepare_replay(&graph, &[&targets], &context).unwrap();
            assert!(prepared.retained() >= LARGE_REPLAY);
            backend
                .replay_admitted(&entry, prepared, key, &fiber, &context)
                .unwrap()
        });
        std::thread::sleep(std::time::Duration::from_millis(100));
        entry.costs.lock().unwrap().sets.insert(
            key,
            ReplayCost {
                exact: Some(1.0),
                modular: Some(2.0),
                estimate: None,
            },
        );
        drop(held);
        let (replays, report) = waiter.join().unwrap();
        assert!(report.skipped && !report.modular, "{report}");
        assert!(matches!(replays[..], [RawReplay::Reduced(_)]));
    });
    // The replay's own cost was recorded before its share returned.
    assert_ne!(entry.cost(&key).unwrap().0.exact, Some(1.0));
    assert_eq!(dags.stats().large_replays, 2);
}

/// `admits_replay_now` answers as `admit_replay` would decide.
#[test]
fn admits_replay_now_agrees_with_the_gate() {
    let dags = SymbolicDags::new(1, usize::MAX).with_replay_budget(100);
    let context = RunContext::default();
    assert!(dags.admits_replay_now(LARGE_REPLAY - 1, usize::MAX));
    // Clamped to the whole budget, which is free.
    assert!(dags.admits_replay_now(LARGE_REPLAY, usize::MAX));
    let held = dags.admit_replay(LARGE_REPLAY, || 80, &context).unwrap();
    // Asked by another worker: this one holds an admission, so its own
    // further admissions start at once.
    let elsewhere = |retained: usize, bytes: usize| {
        std::thread::scope(|scope| {
            scope
                .spawn(|| dags.admits_replay_now(retained, bytes))
                .join()
                .unwrap()
        })
    };
    assert!(elsewhere(LARGE_REPLAY, 20));
    assert!(!elsewhere(LARGE_REPLAY, 21));
    assert!(!elsewhere(LARGE_REPLAY, usize::MAX));
    assert!(elsewhere(LARGE_REPLAY - 1, usize::MAX));
    assert!(dags.admits_replay_now(LARGE_REPLAY, usize::MAX));
    drop(held);
    assert!(dags.admits_replay_now(LARGE_REPLAY, 100));
}

/// A chain graph of `chain` rules over four leaves, large enough for the
/// replay gate.
fn gated_chain(chain: i16) -> (RawGraph, [Integral; 2], EpsilonFiber) {
    let pair = |a: i16, b: i16| Integral(vec![a, b]);
    let atom = |text: &str| Atom::parse(text, "symbolic_dag_gate", Default::default()).unwrap();
    let mut rules = BTreeMap::new();
    for k in 1..chain {
        rules.insert(
            pair(1, k),
            BTreeMap::from([
                (pair(1, k - 1), atom("1")),
                (
                    pair(0, k % 4),
                    atom(["x/(x+1)", "eps", "-1/2"][k as usize % 3]),
                ),
            ]),
        );
    }
    rules.insert(pair(1, 0), BTreeMap::from([(pair(0, 0), atom("x"))]));
    let visited = rules
        .iter()
        .flat_map(|(lhs, terms)| std::iter::once(lhs).chain(terms.keys()))
        .cloned()
        .collect::<BTreeSet<_>>();
    let reduction = Reduction {
        rules,
        residuals: (0..4).map(|k| pair(0, k)).collect(),
        ..Default::default()
    };
    let fiber = EpsilonFiber {
        symbol: atom("eps").get_symbol().unwrap(),
        value: Rational::from((3, 11)),
    };
    (
        RawGraph::new(reduction, visited).unwrap(),
        [pair(1, chain - 1), pair(1, chain - 3)],
        fiber,
    )
}

/// The whole gate on a real replay: a replay that cannot be admitted at
/// once parks its layout, waits for the running one, lays its layout out
/// again and replays the same rows as a replay that never waited.
#[test]
fn a_gated_replay_parks_waits_lays_out_again_and_replays_the_same_rows() {
    let (graph, targets, fiber) = gated_chain(6_000);
    let key = request_key(&targets);
    let context = RunContext::default();
    let rustred = backend();
    let replay = |dags: &Arc<SymbolicDags>| {
        let backend = DagBackend::new(
            &rustred,
            rustred.native_dag_profile().unwrap(),
            fiber.value.clone(),
            dags.clone(),
        );
        let entry = DagEntry::default();
        let prepared = crate::native::prepare_replay(&graph, &[&targets], &context).unwrap();
        assert!(prepared.retained() >= LARGE_REPLAY);
        let parked = crate::native::PARKED.with(std::cell::Cell::get);
        let (replays, _) = backend
            .replay_admitted(&entry, prepared, key, &fiber, &context)
            .unwrap();
        let parked = crate::native::PARKED.with(std::cell::Cell::get) - parked;
        match &replays[..] {
            [RawReplay::Reduced(reduction)] => (format!("{reduction:?}"), parked),
            _ => panic!("the chain replays"),
        }
    };
    // Unhindered.
    let free = Arc::new(SymbolicDags::new(1, usize::MAX).with_replay_budget(1 << 30));
    let (expected, parked) = replay(&free);
    assert_eq!((free.stats().replay_waits, parked), (0, 0));
    // Behind a replay that holds the whole budget.
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX).with_replay_budget(100));
    let held = dags.admit_replay(LARGE_REPLAY, || 100, &context).unwrap();
    std::thread::scope(|scope| {
        let waiter = scope.spawn(|| replay(&dags));
        // It parks and waits: not admitted while the budget is held. (Wait
        // for it to ask rather than for a fixed time, which a loaded host
        // can exceed before the replay has reached the gate.)
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(60);
        while dags.governor().waiting() == 0 {
            assert!(std::time::Instant::now() < deadline, "the replay never asked for admission");
            std::thread::sleep(std::time::Duration::from_millis(2));
        }
        assert!(!waiter.is_finished());
        assert_eq!(dags.stats().large_replays, 1);
        drop(held);
        assert_eq!(waiter.join().unwrap(), (expected, 1));
    });
    let stats = dags.stats();
    assert_eq!((stats.large_replays, stats.replay_waits), (2, 1));
}

/// A family extended after its idle search memo was dropped (memo budget 0)
/// holds the same raw graph, number for number, and gives the same
/// reductions as the family extended with its memo kept (which answers part
/// of the extension from the memo); the table counts the extension that
/// repeated searches.
#[test]
fn an_extension_after_a_dropped_memo_builds_the_same_graph() {
    let inner = backend();
    let profile = inner.native_dag_profile().unwrap();
    let context = RunContext::default();
    let entry_of = |dags: &SymbolicDags, name: &str| {
        let entries = dags.entries.lock().unwrap();
        entries
            .values()
            .flatten()
            .find(|(f, _, _)| f.name == name)
            .map(|(_, _, e)| e.clone())
            .unwrap()
    };
    let first_targets = vec![
        Integral(vec![2, 1, 1, -1, 0]),
        Integral(vec![1, 2, 1, 0, -1]),
    ];
    let later_targets = vec![
        Integral(vec![3, 1, 1, -1, 0]),
        Integral(vec![2, 2, 1, -1, -1]),
        Integral(vec![1, 2, 2, 0, -1]),
        Integral(vec![2, 1, 2, -2, 0]),
    ];
    let mut seen = Vec::new();
    for budget in [0, usize::MAX] {
        let mut dags = SymbolicDags::new(1, usize::MAX);
        dags.memo_budget = budget;
        let dags = Arc::new(dags);
        let reduce = |family: &IntegralFamily, epsilon: (i64, i64), targets: &[Integral]| {
            DagBackend::new(&inner, profile, Rational::from(epsilon), dags.clone())
                .reduce(family, targets, &context)
                .unwrap()
        };
        let a = reduce(&sunrise(), (1, 10), &first_targets);
        reduce(&sunset(), (1, 5), &[Integral(vec![2, 2, 1])]);
        let first = entry_of(&dags, &sunrise().name);
        let kept = first.memo.lock().unwrap().clone();
        let hits_before = kept.as_ref().map(|memo| {
            let t = memo.telemetry();
            t.rays.hits + t.generic.hits + t.batches.hits
        });
        let extensions = dags.stats().extensions;
        let b = reduce(&sunrise(), (1, 10), &later_targets);
        assert_eq!(dags.stats().extensions, extensions + 1);
        let hits = kept.as_ref().map(|memo| {
            let t = memo.telemetry();
            t.rays.hits + t.generic.hits + t.batches.hits
        });
        let dag = first.current().unwrap().unwrap();
        seen.push((kept.is_some(), hits_before, hits, dag, a, b, dags.stats().memo_restarts));
    }
    let (dropped, kept) = (&seen[0], &seen[1]);
    assert!(!dropped.0 && kept.0);
    // The extension that started without the memo it once had is counted.
    assert_eq!((dropped.6, kept.6), (1, 0));
    // The kept memo answered part of the extension; the dropped one could not.
    assert!(kept.2.unwrap() > kept.1.unwrap(), "the extension took nothing from the memo");
    assert_eq!(dropped.3.graph, kept.3.graph);
    for (x, y) in [(&dropped.4, &kept.4), (&dropped.5, &kept.5)] {
        assert_eq!(x.rules, y.rules);
        assert_eq!(x.residuals, y.residuals);
        assert_eq!(x.nonzero_conditions, y.nonzero_conditions);
    }
}

/// A fresh search whose RHS closure outgrows `max_targets` fails with an
/// error naming the cap, where the pending integrals sit and the option that
/// raises it. The family's later requests on other fibers return that error
/// at once instead of repeating the search. (At five loops the production
/// runs of D1992, D2302 and D0434 show the same: one search, 15 repeats
/// answered from it; a five-loop banana returns its targets as residuals
/// without growing a closure, so it cannot stand in here.)
#[test]
fn a_closure_over_max_targets_fails_later_fibers_without_searching_again() {
    let (family, targets) = (sunset(), vec![Integral(vec![3, 3, 2])]);
    let inner = RustRedBackend {
        max_targets: 3,
        ..backend()
    };
    let profile = inner.native_dag_profile().unwrap();
    let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
    let request = |epsilon: (i64, i64)| {
        DagBackend::new(&inner, profile, Rational::from(epsilon), dags.clone()).reduce(
            &family,
            &targets,
            &RunContext::default(),
        )
    };
    let first = request((1, 10)).unwrap_err();
    assert!(crate::native::is_closure_limit(&first), "{first:?}");
    let message = first.to_string();
    assert!(message.contains("max_targets=3"), "{message}");
    assert!(message.contains("reduction_targets"), "{message}");
    assert!(message.contains(" lines in "), "{message}");
    assert_eq!(dags.stats().closure_limits, 1);
    let second = request((3, 7)).unwrap_err();
    assert!(crate::native::is_closure_limit(&second), "{second:?}");
    assert!(second.to_string().contains("not searched again"), "{second}");
    assert_eq!(dags.stats().closure_limits, 1);
    assert_eq!(dags.stats().closure_limit_repeats, 1);
    assert_eq!(dags.stats().builds, 0);
}

/// A raw build that reduces its targets over a bounded seed envelope first
/// prepares exactly the system of a fresh sampled reduction by the closure,
/// on every fiber; the envelope's exact rules enter the shared graph and its
/// leaves are searched by the level loop.
#[test]
fn a_bounded_closure_builds_a_raw_graph_with_the_closures_prepared_system() {
    for (family, targets) in [
        (sunrise(), sunrise_targets()),
        (
            sunset(),
            vec![Integral(vec![2, 2, 1]), Integral(vec![1, 2, 2])],
        ),
    ] {
        let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
        let (context, stages) = staged(RunContext::default());
        let context = context.with_symbolic_dags(&dags);
        let enveloped = RustRedBackend {
            envelope: Some(crate::reduction::EnvelopeOptions::default()),
            ..backend()
        };
        for epsilon in fibers() {
            let replayed = PreparedFlow::new_at_epsilon(
                &family,
                &targets,
                &KinematicPoint::default(),
                &enveloped,
                &FlowOptions::default(),
                &context,
                &epsilon,
            )
            .unwrap();
            let fresh = prepare(&family, &targets, &epsilon, &RunContext::default());
            assert_same_system(&replayed, &fresh);
        }
        let stages = stages.lock().unwrap().clone();
        let solved = stages
            .iter()
            .filter(|s| s.starts_with("envelope dots") && !s.contains(" 0 rules"))
            .count();
        assert!(solved > 0, "{}: {stages:?}", family.name);
        assert!(
            !stages.iter().any(|s| s.starts_with("envelope declined")),
            "{}: {stages:?}",
            family.name
        );
        assert_eq!(dags.stats().fallbacks, 0, "{}", family.name);
    }
}

/// Derivative extensions of a family reuse its front end (sources, zero
/// census, symmetry bank and sector census) from the family's entry, and
/// build exactly the graph a build that computes them afresh on every call
/// builds.
#[test]
fn extensions_reuse_the_family_front_end_and_build_the_same_graph() {
    let build = |fresh: bool| {
        crate::native::NO_FRONT_CACHE.set(fresh);
        let dags = Arc::new(SymbolicDags::new(1, usize::MAX));
        let (context, stages) = staged(RunContext::default());
        let context = context.with_symbolic_dags(&dags);
        let flow = prepare(&sunrise(), &sunrise_targets(), &Rational::from((1, 10)), &context);
        crate::native::NO_FRONT_CACHE.set(false);
        let entry = only_entry(&dags);
        let dag = entry.current().unwrap().unwrap();
        let stages = stages.lock().unwrap().clone();
        (flow, dag.graph.to_parts(), stages, entry.family.len(), dags.stats())
    };
    let (cached_flow, (cached, cached_visited), stages, entries, stats) = build(false);
    let (fresh_flow, (fresh, fresh_visited), fresh_stages, fresh_entries, _) = build(true);
    assert!(stats.extensions > 0, "{stats:?}");
    assert_eq!(cached.rules, fresh.rules);
    assert_eq!(cached.residuals, fresh.residuals);
    assert_eq!(cached.nonzero_conditions, fresh.nonzero_conditions);
    assert_eq!(cached_visited, fresh_visited);
    assert_eq!(cached_flow.reduced.basis, fresh_flow.reduced.basis);
    assert_eq!(cached_flow.reduced.matrix, fresh_flow.reduced.matrix);
    assert_eq!(cached_flow.reduced.targets, fresh_flow.reduced.targets);
    // Sources, zero census and bank are kept; every extension finds them.
    assert_eq!(entries, 3);
    assert_eq!(fresh_entries, 0);
    let cached_front = |stages: &[String]| {
        stages
            .iter()
            .filter(|s| s.starts_with("native front end") && s.contains("(cached)"))
            .count()
    };
    assert_eq!(cached_front(&stages), stats.extensions, "{stages:#?}");
    assert_eq!(cached_front(&fresh_stages), 0);
    // A0: every built or extended line carries its phase times.
    let summaries = stages
        .iter()
        .filter(|s| {
            s.starts_with("built the shared symbolic reduction graph")
                || s.starts_with("extended the shared symbolic reduction graph")
        })
        .collect::<Vec<_>>();
    assert_eq!(summaries.len(), stats.builds + stats.extensions);
    for line in summaries {
        assert!(line.contains("phases sources_ms=") && line.contains("census_ms="), "{line}");
    }
    assert!(stages.iter().any(|s| s.contains("(front end cached)")));
}

/// Evicting a family's graph drops its front-end cache and envelope state.
#[test]
fn evicting_a_graph_clears_its_family_cache() {
    let dags = Arc::new(SymbolicDags::new(1, 1));
    let context = RunContext::default().with_symbolic_dags(&dags);
    prepare(&sunset(), &[Integral(vec![2, 1, 1])], &Rational::from((1, 10)), &context);
    let first = only_entry(&dags);
    assert!(first.family.len() > 0);
    *first.family.envelope_state().lock().unwrap() = Some(Arc::new(1u8));
    prepare(&sunrise(), &sunrise_targets(), &Rational::from((1, 10)), &context);
    assert!(first.current().unwrap().is_none(), "the first graph is evicted");
    assert_eq!(first.family.len(), 0);
    assert!(first.family.envelope_state().lock().unwrap().is_none());
    // Built again, its line says it is a rebuild (Review E3 M4: coordinates
    // that replayed the evicted graph may hold other masters).
    let stages = Arc::new(Mutex::new(Vec::new()));
    let record = Arc::clone(&stages);
    let recording = RunContext {
        progress: Some(Arc::new(move |event| {
            if let crate::Progress::Stage { name } = event
                && name.starts_with("built the shared symbolic reduction graph")
            {
                record.lock().unwrap().push(name);
            }
        })),
        ..Default::default()
    }
    .with_symbolic_dags(&dags);
    prepare(&sunset(), &[Integral(vec![2, 1, 1])], &Rational::from((1, 7)), &recording);
    let built = stages.lock().unwrap().clone();
    let note = " (rebuilt: the table evicted the family's earlier graph, whose replays may hold other masters): ";
    assert!(built.iter().any(|s| s.contains(&first.label) && s.contains(note)), "{built:#?}");
}

/// A budget set below 4 GiB scales the retained-graph budget and the
/// concurrent searches; the default and an unbounded budget keep 4 GiB and
/// four searches.
#[test]
fn table_limits_follow_a_set_memory_budget() {
    use crate::{MemoryBudget, MemoryBudgetSource as Source};
    let budget = |bytes, source| MemoryBudget { bytes, source };
    assert_eq!(table_limits(16, budget(crate::governor::DEFAULT_BUDGET, Source::Default)), (4, 4 << 30));
    assert_eq!(table_limits(16, budget(0, Source::Request)), (4, 4 << 30));
    assert_eq!(table_limits(16, budget(8 << 30, Source::Environment)), (4, 4 << 30));
    assert_eq!(table_limits(16, budget(2 << 30, Source::Request)), (4, 2 << 30));
    assert_eq!(table_limits(16, budget(1 << 30, Source::Request)), (2, 1 << 30));
    assert_eq!(table_limits(16, budget(100 << 20, Source::Environment)), (1, 256 << 20));
    assert_eq!(table_limits(1, budget(2 << 30, Source::Request)), (1, 2 << 30));
}
