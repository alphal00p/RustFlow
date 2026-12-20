//! Compact exact replay against the expander on the same rules.
use super::*;
use crate::CancellationToken;
use std::sync::Mutex;

const NAMESPACE: &str = "graph_replay_test";

fn atom(text: &str) -> Atom {
    Atom::parse(text, NAMESPACE, Default::default()).unwrap()
}

fn eps() -> Symbol {
    atom("eps").get_symbol().unwrap()
}

fn fiber(value: (i64, i64)) -> EpsilonFiber {
    EpsilonFiber {
        symbol: eps(),
        value: Rational::from(value),
    }
}

fn i(n: i16) -> Integral {
    Integral(vec![n])
}

/// A raw graph of `rules`, every mentioned integral searched.
fn graph(rules: BTreeMap<Integral, LinearCombination>, guards: &[&str]) -> RawGraph {
    let mut visited = BTreeSet::new();
    for (lhs, terms) in &rules {
        visited.insert(lhs.clone());
        visited.extend(terms.keys().cloned());
    }
    let residuals = visited
        .iter()
        .filter(|i| !rules.contains_key(*i))
        .cloned()
        .collect();
    let reduction = Reduction {
        rules,
        residuals,
        nonzero_conditions: guards.iter().map(|g| atom(g)).collect(),
    };
    RawGraph::new(reduction, visited).unwrap()
}

/// The rows the exact expander computes from the copied rules: the
/// replay this module replaced.
pub(super) fn reference(
    graph: &RawGraph,
    targets: &[Integral],
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
    context: &RunContext,
) -> Result<ExactRows> {
    let roots = targets
        .iter()
        .filter_map(|t| graph.id(t))
        .collect::<Vec<_>>();
    let order = compact::post_order(graph, &roots, false, context)?;
    let reduction = graph.rules_of(order.iter().copied());
    let mut expander =
        Expander::on_fiber(&reduction, context, Some(fiber))?.with_substitution(substitution);
    let expansions = expander.expand_many(targets, 0)?;
    Ok(expansions
        .into_iter()
        .map(|(integral, terms)| {
            let terms = terms
                .iter()
                .map(|(i, c)| (i.clone(), coefficient_atom(c)))
                .collect::<LinearCombination>();
            (integral, terms)
        })
        .collect())
}

fn compact_rows(
    graph: &RawGraph,
    targets: &[Integral],
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
    context: &RunContext,
) -> Result<ExactRows> {
    let shape = Shape::new(graph, targets, context)?;
    let (rows, _, report) = replay_rows(
        graph,
        None,
        targets,
        &shape,
        fiber,
        substitution,
        context,
        ReplayMode::Exact,
        ReplayBudget::default(),
    )?;
    assert!(!report.modular && !report.skipped && report.declined.is_none());
    Ok(rows)
}

const BACKWARD: ExactSubstitution = ExactSubstitution::TerminalLimit(usize::MAX);
const FORWARD: ExactSubstitution = ExactSubstitution::TerminalLimit(0);
const SUBSTITUTIONS: [ExactSubstitution; 4] = [
    BACKWARD,
    FORWARD,
    ExactSubstitution::Adaptive,
    ExactSubstitution::TerminalLimit(3),
];

/// The plan events a replay emits.
fn recording() -> (RunContext, Arc<Mutex<Vec<(usize, usize, usize, bool)>>>) {
    let events = Arc::new(Mutex::new(Vec::new()));
    let sink = events.clone();
    let context = RunContext {
        cancellation: CancellationToken::default(),
        progress: Some(Arc::new(move |event| {
            if let Progress::SubstitutionPlan {
                roots,
                retained_nodes,
                terminals,
                backward,
                ..
            } = event
            {
                sink.lock()
                    .unwrap()
                    .push((roots, retained_nodes, terminals, backward));
            }
        })),
    };
    (context, events)
}

/// Compact rows equal the expander's, atom for atom, in every direction and
/// on every fiber, with the same plan events.
fn assert_matches(graph: &RawGraph, targets: &[Integral], fibers: &[(i64, i64)]) {
    for &value in fibers {
        let fiber = fiber(value);
        for substitution in SUBSTITUTIONS {
            let (context, events) = recording();
            let expected = reference(graph, targets, &fiber, substitution, &context);
            let expected_events = std::mem::take(&mut *events.lock().unwrap());
            let actual = compact_rows(graph, targets, &fiber, substitution, &context);
            let actual_events = std::mem::take(&mut *events.lock().unwrap());
            match (expected, actual) {
                (Ok(expected), Ok(actual)) => {
                    assert_eq!(expected, actual, "{substitution:?} at {value:?}");
                    assert_eq!(expected_events, actual_events, "{substitution:?}");
                }
                (Err(expected), Err(actual)) => {
                    assert_eq!(format!("{expected}"), format!("{actual}"));
                }
                (expected, actual) => {
                    panic!("{substitution:?} at {value:?}: {expected:?} vs {actual:?}")
                }
            }
        }
    }
}

fn rules(rules: &[(i16, &[(i16, &str)])]) -> BTreeMap<Integral, LinearCombination> {
    rules
        .iter()
        .map(|(lhs, terms)| {
            (
                i(*lhs),
                terms.iter().map(|(c, a)| (i(*c), atom(a))).collect(),
            )
        })
        .collect()
}

const FIBERS: [(i64, i64); 4] = [(1, 10), (-3, 7), (1, 160000), (0, 1)];

#[test]
fn constant_univariate_and_multivariate_fibers_match_the_expander() {
    // Constant once the regulator is fixed.
    let constant = graph(
        rules(&[
            (10, &[(8, "eps+1"), (9, "2/(eps-3)")]),
            (9, &[(1, "eps^2"), (2, "-1/3")]),
            (8, &[(1, "1/(eps+5)"), (9, "7")]),
        ]),
        &["eps-11"],
    );
    assert_matches(&constant, &[i(10), i(9)], &FIBERS);
    // One remaining variable.
    let univariate = graph(
        rules(&[
            (10, &[(8, "x/(x+eps)"), (9, "(x^2-1)/(x+2)")]),
            (9, &[(1, "eps*x"), (2, "1/(x-1)"), (3, "2")]),
            (8, &[(1, "1/(x+1)"), (3, "x+eps"), (9, "-x")]),
        ]),
        &["x+eps+3"],
    );
    assert_matches(&univariate, &[i(10), i(8)], &FIBERS);
    // Several.
    let multivariate = graph(
        rules(&[
            (10, &[(8, "x/(x+y+eps)"), (9, "(x*y-1)/(x+2*y)")]),
            (9, &[(1, "eps*y"), (2, "1/(x-y)"), (3, "2*x")]),
            (8, &[(1, "1/(x*y+1)"), (3, "x+eps*y"), (9, "-y")]),
        ]),
        &[],
    );
    assert_matches(&multivariate, &[i(10), i(9), i(8)], &FIBERS);
}

#[test]
fn cancellation_empty_rules_leaves_and_foreign_targets_match_the_expander() {
    let graph = graph(
        rules(&[
            // Both paths reach 1 with opposite coefficients: an empty row.
            (20, &[(11, "x"), (12, "-x")]),
            (11, &[(1, "1/(x+1)")]),
            (12, &[(1, "1/(x+1)")]),
            // Cancels only on part of its terminals.
            (21, &[(11, "x+1"), (13, "-1"), (2, "eps")]),
            (13, &[(1, "x")]),
            // Rules to zero: not retained, and parents of them only.
            (14, &[]),
            (22, &[(14, "x"), (15, "1")]),
            (15, &[]),
            (23, &[(14, "x"), (21, "1/x")]),
        ]),
        &[],
    );
    let targets = [
        i(20),
        i(21),
        i(22),
        i(23),
        i(14),
        // A leaf, a shared child requested next to its parent, and an
        // integral the graph does not know.
        i(1),
        i(11),
        i(99),
    ];
    assert_matches(&graph, &targets, &FIBERS);
    assert_matches(&graph, &[i(22)], &FIBERS);
    assert_matches(&graph, &[i(99)], &FIBERS);
    let empty = graph_of_no_rules();
    assert_matches(&empty, &[i(1), i(2)], &FIBERS);
}

fn graph_of_no_rules() -> RawGraph {
    let reduction = Reduction {
        residuals: vec![i(1)],
        ..Default::default()
    };
    RawGraph::new(reduction, BTreeSet::from([i(1)])).unwrap()
}

#[test]
fn degenerate_fibers_and_cancellation_fail_like_the_expander() {
    let graph = graph(
        rules(&[(10, &[(1, "x/(eps-1/10)"), (2, "1")]), (11, &[(2, "x")])]),
        &[],
    );
    for substitution in SUBSTITUTIONS {
        let context = RunContext::default();
        let degenerate = compact_rows(&graph, &[i(10)], &fiber((1, 10)), substitution, &context);
        assert!(
            degenerate
                .as_ref()
                .is_err_and(crate::native::is_degenerate_fiber),
            "{degenerate:?}"
        );
        assert!(
            reference(&graph, &[i(10)], &fiber((1, 10)), substitution, &context)
                .is_err_and(|e| crate::native::is_degenerate_fiber(&e))
        );
        // Off the degenerate fiber both replay.
        assert_matches(&graph, &[i(10), i(11)], &[(1, 11)]);
        let token = CancellationToken::default();
        token.cancel();
        let cancelled = RunContext {
            cancellation: token,
            progress: None,
        };
        assert!(matches!(
            compact_rows(&graph, &[i(10)], &fiber((1, 11)), substitution, &cancelled),
            Err(Error::Cancelled)
        ));
        assert!(matches!(
            replay_graph(
                &graph,
                &[i(10)],
                &fiber((1, 11)),
                substitution,
                &cancelled,
                ReplayMode::default(),
                ReplayBudget::default(),
            ),
            Err(Error::Cancelled)
        ));
    }
}

/// A deterministic pseudo-random layered DAG: `leaves` terminals, then
/// `layers` layers of `width` rules over earlier integrals, coefficients
/// drawn from `pool`.
fn random_graph(
    seed: u64,
    leaves: i16,
    layers: i16,
    width: i16,
    fan: usize,
    pool: &[&str],
) -> (RawGraph, Vec<Integral>) {
    let mut state = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut rules = BTreeMap::new();
    let mut top = Vec::new();
    for layer in 0..layers {
        let first = leaves + layer * width;
        for k in 0..width {
            let lhs = first + k;
            let mut terms = LinearCombination::new();
            if next() % 17 != 0 {
                for _ in 0..fan {
                    // Mostly the previous layer, sometimes anything earlier.
                    let child = if next() % 3 == 0 || layer == 0 {
                        (next() % first as u64) as i16
                    } else {
                        first - width + (next() % width as u64) as i16
                    };
                    let coefficient = atom(pool[(next() % pool.len() as u64) as usize]);
                    terms.insert(i(child), coefficient);
                }
            }
            rules.insert(i(lhs), terms);
            if layer == layers - 1 {
                top.push(i(lhs));
            }
        }
    }
    (graph(rules, &["x+7"]), top)
}

const UNIVARIATE: [&str; 9] = [
    "1",
    "-1",
    "2/3",
    "x",
    "1/(x+1)",
    "(eps+x)/(eps*x+2)",
    "(x-1)/(x+eps)",
    "eps",
    "-x/(x+2)",
];
const MULTIVARIATE: [&str; 7] = [
    "1",
    "-1",
    "y",
    "1/(x+y)",
    "(eps+x)/(y+2)",
    "(x-y)/(x+y+eps)",
    "x*y/(x+1)",
];

#[test]
fn random_graphs_match_the_expander_in_every_direction() {
    for seed in 0..6 {
        let (graph, top) = random_graph(seed, 12, 6, 8, 3, &UNIVARIATE);
        assert_matches(&graph, &top[..3], &FIBERS[..2]);
        assert_matches(&graph, &top, &FIBERS[2..3]);
        let (graph, top) = random_graph(seed + 100, 6, 4, 5, 2, &MULTIVARIATE);
        assert_matches(&graph, &top, &FIBERS[..1]);
    }
}

#[test]
fn shared_workers_convert_and_expand_the_same_rows() {
    let dags = Arc::new(crate::reduction::SymbolicDags::with_helpers(
        1,
        usize::MAX,
        3,
    ));
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    dags.attach_pool(&pool);
    let shared = RunContext::default().with_symbolic_dags(&dags);
    let alone = RunContext::default();
    for seed in 0..3 {
        // More coefficients than one chunk, and several forward rows.
        let (graph, top) = random_graph(seed, 40, 12, 60, 4, &UNIVARIATE);
        assert!(graph.distinct_coefficients() <= UNIVARIATE.len());
        for substitution in [BACKWARD, FORWARD] {
            let fiber = fiber((1, 160000));
            let expected = reference(&graph, &top, &fiber, substitution, &alone).unwrap();
            let actual = compact_rows(&graph, &top, &fiber, substitution, &shared).unwrap();
            assert_eq!(expected, actual);
        }
    }
    // Distinct coefficients beyond one chunk.
    let mut rules = BTreeMap::new();
    for k in 0..700i16 {
        let coefficient = atom(&format!("(x+{k})/(x+{})", k + 1));
        rules.insert(
            i(1000 + k),
            LinearCombination::from([(i(k % 5), coefficient), (i(5 + k % 3), atom("x"))]),
        );
    }
    let graph = graph(rules, &[]);
    let targets = (1000..1700).map(i).collect::<Vec<_>>();
    for substitution in [BACKWARD, FORWARD] {
        let fiber = fiber((2, 3));
        let expected = reference(&graph, &targets, &fiber, substitution, &alone).unwrap();
        let actual = compact_rows(&graph, &targets, &fiber, substitution, &shared).unwrap();
        assert_eq!(expected, actual);
    }
}

/// Within the adaptive plan's limits the compact plan chooses the same
/// direction, both directions occurring.
#[test]
fn compact_plan_chooses_the_adaptive_plans_direction() {
    let context = RunContext::default();
    let mut seen = [false; 2];
    for seed in 0..24 {
        let (graph, top) = if seed % 2 == 0 {
            // Deep and well mixed: wide rows.
            random_graph(seed, 60, 10, 30, 4, &UNIVARIATE)
        } else {
            random_graph(seed, 8, 3, 30, 2, &UNIVARIATE)
        };
        for roots in [1, 4, top.len()] {
            let targets = &top[..roots];
            let reduction = graph.rules_of(0..graph.len() as u32);
            let expander = Expander::new(&reduction, &context)
                .unwrap()
                .with_substitution(ExactSubstitution::Adaptive);
            let expected = expander.fresh_plan(targets, 0).unwrap().direction;
            let shape = Shape::new(&graph, targets, &context).unwrap();
            let (actual, _) = plan::plan(&graph, &shape, targets.len(), &context).unwrap();
            assert_eq!(
                expected.is_backward(),
                actual.is_backward(),
                "seed {seed}, {roots} roots: {expected:?} vs {actual:?}"
            );
            seen[usize::from(actual.is_backward())] = true;
        }
    }
    assert_eq!(seen, [true, true]);
}

/// Beyond the adaptive plan's node limit, which sends every replay forward,
/// a narrow graph replays backward, and the rows still match.
#[test]
fn large_narrow_graphs_replay_backward_and_match_the_forward_expander() {
    let pair = |a: i16, b: i16| Integral(vec![a, b]);
    let pool = ["1", "x/(x+1)", "1/(x+2)", "eps", "-1/2"];
    let mut rules = BTreeMap::new();
    let chain = 70_000usize;
    let node = |k: usize| pair(1 + (k / 30_000) as i16, (k % 30_000) as i16);
    for k in 1..chain {
        let mut terms = LinearCombination::from([(node(k - 1), atom("1"))]);
        terms.insert(pair(0, (k % 4) as i16), atom(pool[k % pool.len()]));
        rules.insert(node(k), terms);
    }
    rules.insert(node(0), LinearCombination::from([(pair(0, 0), atom("x"))]));
    let graph = graph(rules, &[]);
    let targets = (chain - 8..chain).map(node).collect::<Vec<_>>();
    let context = RunContext::default();
    let shape = Shape::new(&graph, &targets, &context).unwrap();
    assert!(shape.reachable > 65_536);
    let (direction, estimate) = plan::plan(&graph, &shape, targets.len(), &context).unwrap();
    assert!(direction.is_backward(), "{direction:?} {estimate:?}");
    assert!(estimate.peak_live_entries < 1000, "{estimate:?}");
    let reduction = graph.rules_of(0..graph.len() as u32);
    let expander = Expander::new(&reduction, &context)
        .unwrap()
        .with_substitution(ExactSubstitution::Adaptive);
    assert!(
        !expander
            .fresh_plan(&targets, 0)
            .unwrap()
            .direction
            .is_backward()
    );
    drop(expander);
    let fiber = fiber((1, 3));
    let expected = reference(
        &graph,
        &targets,
        &fiber,
        ExactSubstitution::Adaptive,
        &context,
    )
    .unwrap();
    let actual = compact_rows(
        &graph,
        &targets,
        &fiber,
        ExactSubstitution::Adaptive,
        &context,
    )
    .unwrap();
    assert_eq!(expected, actual);
}

/// The whole replay, groups and guards included, equals the replay that
/// copied the rules, and modular replay still agrees with both.
#[test]
fn grouped_replays_equal_the_copied_rules_replay() {
    let (graph, top) = random_graph(7, 12, 6, 8, 3, &UNIVARIATE);
    let context = RunContext::default();
    let fiber = fiber((1, 10));
    let groups = [&top[..3], &top[2..6], &top[5..]];
    for mode in [ReplayMode::Exact, ReplayMode::Modular { minimum_nodes: 0 }] {
        let (replays, report) = replay_graph_groups(
            &graph,
            &groups,
            &fiber,
            ExactSubstitution::Adaptive,
            &context,
            mode,
            ReplayBudget::Work(u128::MAX),
        )
        .unwrap();
        assert_eq!(report.modular, mode != ReplayMode::Exact, "{report}");
        for (group, replay) in groups.iter().zip(replays) {
            let rows =
                reference(&graph, group, &fiber, ExactSubstitution::Adaptive, &context).unwrap();
            let guards = fiber_guards(&graph, &fiber, &context).unwrap();
            let RawReplay::Reduced(expected) = assemble(&graph, group, rows, guards).unwrap()
            else {
                panic!("uncovered")
            };
            let RawReplay::Reduced(actual) = replay else {
                panic!("uncovered")
            };
            assert_eq!(expected.rules, actual.rules);
            assert_eq!(expected.residuals, actual.residuals);
            assert_eq!(expected.nonzero_conditions, actual.nonzero_conditions);
        }
    }
}

/// A modular attempt that declines after making the coefficients dense
/// (starved of proof work), or before (several variables), hands back
/// coefficients whose exact replay equals the copied rules' replay.
#[test]
fn declined_modular_attempts_replay_the_exact_rows() {
    let context = RunContext::default();
    let modular = ReplayMode::Modular { minimum_nodes: 0 };
    let cases = (0..4)
        .map(|seed| (random_graph(seed + 40, 12, 6, 8, 3, &UNIVARIATE), true))
        .chain((0..2).map(|seed| (random_graph(seed + 140, 6, 4, 5, 2, &MULTIVARIATE), false)));
    for ((graph, top), univariate) in cases {
        for value in [(1, 10), (-3, 7)] {
            let fiber = fiber(value);
            for substitution in [BACKWARD, FORWARD] {
                let shape = Shape::new(&graph, &top, &context).unwrap();
                let (rows, _, report) = replay_rows(
                    &graph,
                    None,
                    &top,
                    &shape,
                    &fiber,
                    substitution,
                    &context,
                    modular,
                    ReplayBudget::Work(0),
                )
                .unwrap();
                assert!(!report.modular && report.exact_seconds > 0.0, "{report}");
                let reason = report.declined.as_deref().unwrap();
                if univariate {
                    assert_eq!(reason, "Proof", "{report}");
                } else {
                    assert!(reason.ends_with("variables"), "{report}");
                }
                let expected = reference(&graph, &top, &fiber, substitution, &context).unwrap();
                assert_eq!(expected, rows, "{substitution:?} at {value:?}");
            }
        }
    }
}

/// A parked layout is laid out again identically: the replay is unchanged.
#[test]
fn parked_replays_lay_out_again_and_replay_the_same_rows() {
    let (graph, top) = random_graph(23, 12, 6, 8, 3, &UNIVARIATE);
    let context = RunContext::default();
    let fiber = fiber((1, 10));
    let groups = [&top[..3], &top[2..]];
    for mode in [ReplayMode::Exact, ReplayMode::Modular { minimum_nodes: 0 }] {
        let replay = |park: bool| {
            let mut prepared = prepare_replay(&graph, &groups, &context).unwrap();
            let estimate = (
                prepared.retained(),
                prepared.working_set(mode, ReplayBudget::Work(u128::MAX)),
            );
            if park {
                prepared.park();
                assert_eq!(
                    estimate,
                    (
                        prepared.retained(),
                        prepared.working_set(mode, ReplayBudget::Work(u128::MAX))
                    )
                );
            }
            let (replays, report) = prepared
                .replay(
                    &fiber,
                    ExactSubstitution::Adaptive,
                    &context,
                    mode,
                    ReplayBudget::Work(u128::MAX),
                )
                .unwrap();
            assert_eq!(report.modular, mode != ReplayMode::Exact, "{report}");
            replays
                .into_iter()
                .map(|r| match r {
                    RawReplay::Reduced(r) => (r.rules, r.residuals, r.nonzero_conditions),
                    RawReplay::Uncovered(_) => panic!("uncovered"),
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(replay(false), replay(true), "{mode:?}");
    }
}

/// A backward replay releases each coefficient after its last edge: one
/// coefficient shared by edges of the first and the last rank, and by
/// edges of one rank, is read by every one of them.
#[test]
fn shared_coefficients_serve_every_edge_before_release() {
    let shared = graph(
        rules(&[
            (4, &[(1, "x+eps"), (2, "x+eps"), (3, "1/(x-2)")]),
            (5, &[(4, "1/(x-2)"), (1, "7")]),
            (6, &[(5, "x+eps"), (4, "7"), (3, "x+eps")]),
            (7, &[(6, "1/(x-2)"), (2, "x+eps")]),
        ]),
        &["x+eps+3"],
    );
    assert_matches(&shared, &[i(7), i(5)], &FIBERS);
    assert_matches(&shared, &[i(4), i(7), i(6)], &FIBERS[..2]);
}

/// Coefficients with repeated, non-monic, quadratic and cancelling bases,
/// and bases that factor only on the fiber (`x^2 - eps^2`).
const FACTORED: [&str; 14] = [
    "1",
    "-3/7",
    "x",
    "1/(x+1)",
    "1/(x+1)^2",
    "(x+1)/(x-1)",
    "(x-1)/(x+1)^3",
    "1/(2*x-1)",
    "(4*x-1)/(x^2+x+1)",
    "1/(x^2-eps^2)",
    "(x^2+eps)/(x^2-4*eps^2)",
    "eps^3*x^2/(3*x+eps)^2",
    "(x^2+x+1)*(2*x-1)/(x+1)",
    "123456789012345678901234567890*eps^5/(x-eps)",
];

#[test]
fn univariate_rows_with_repeated_and_fiber_factored_bases_match_the_expander() {
    for seed in 0..8 {
        let (graph, top) = random_graph(seed + 200, 10, 6, 8, 3, &FACTORED);
        assert_matches(&graph, &top, &FIBERS[..3]);
    }
}

#[test]
fn univariate_and_generic_rows_agree_with_helpers() {
    // The same replays through the generic arithmetic, with and without
    // helpers sharing forward rows.
    for seed in 0..4 {
        let (graph, top) = random_graph(seed + 300, 12, 6, 8, 3, &FACTORED);
        for substitution in SUBSTITUTIONS {
            let context = RunContext::default();
            let fiber = fiber((1, 160000));
            let univariate = compact_rows(&graph, &top, &fiber, substitution, &context).unwrap();
            GENERIC_ROWS.with(|g| g.set(true));
            let generic = compact_rows(&graph, &top, &fiber, substitution, &context);
            GENERIC_ROWS.with(|g| g.set(false));
            assert_eq!(univariate, generic.unwrap(), "{substitution:?}");
        }
    }
}

#[test]
fn rows_that_cancel_to_zero_in_one_variable_are_empty() {
    // Each path's sum vanishes only after reduction over a common
    // denominator: 1/(x-1) - 1/(x+1) - 2/((x-1)(x+1)) = 0.
    let graph = graph(
        rules(&[
            (20, &[(11, "1"), (12, "-1"), (13, "-2")]),
            (11, &[(1, "1/(x-1)")]),
            (12, &[(1, "1/(x+1)")]),
            (13, &[(1, "1/((x-1)*(x+1))")]),
            (21, &[(20, "x"), (2, "(x-1)/(x+1)")]),
        ]),
        &[],
    );
    assert_matches(&graph, &[i(20), i(21)], &FIBERS);
}

/// One snapshot cache shared by concurrent replays of several fibers, in
/// both directions, gives every replay the rows it computes with a cache of
/// its own, whichever replay parses a chunk first; a fiber of another
/// regulator does not use the cache and replays generically.
#[test]
fn a_shared_cache_serves_concurrent_fibers_like_a_cache_of_their_own() {
    let (graph, top) = random_graph(400, 12, 6, 8, 3, &FACTORED);
    let context = RunContext::default();
    let shape = Shape::new(&graph, &top, &context).unwrap();
    let cases = [(1, 10), (-3, 7), (1, 160000)]
        .into_iter()
        .flat_map(|value| [BACKWARD, FORWARD].map(|s| (value, s)))
        .collect::<Vec<_>>();
    let own = |cache: Option<&ReplayCache>, value, substitution| {
        replay_rows(
            &graph,
            cache,
            &top,
            &shape,
            &fiber(value),
            substitution,
            &context,
            ReplayMode::Exact,
            ReplayBudget::default(),
        )
        .unwrap()
        .0
    };
    let expected = cases
        .iter()
        .map(|&(value, substitution)| own(None, value, substitution))
        .collect::<Vec<_>>();
    for round in 0..3 {
        let shared = ReplayCache::default();
        let actual = std::thread::scope(|scope| {
            let handles = cases
                .iter()
                .enumerate()
                .map(|(k, &(value, substitution))| {
                    let shared = &shared;
                    let own = &own;
                    scope.spawn(move || {
                        // Different start orders in different rounds.
                        std::thread::sleep(std::time::Duration::from_millis(
                            ((k * 7 + round * 3) % 5) as u64,
                        ));
                        own(Some(shared), value, substitution)
                    })
                })
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .map(|h| h.join().unwrap())
                .collect::<Vec<_>>()
        });
        assert_eq!(expected, actual, "round {round}");
        // The cache now belongs to `eps`: another regulator is replayed by
        // the generic arithmetic, as without a cache.
        let other = EpsilonFiber {
            symbol: atom("d").get_symbol().unwrap(),
            value: Rational::from((1, 10)),
        };
        let shared_rows = replay_rows(
            &graph,
            Some(&shared),
            &top,
            &shape,
            &other,
            BACKWARD,
            &context,
            ReplayMode::Exact,
            ReplayBudget::default(),
        )
        .unwrap()
        .0;
        assert_eq!(
            reference(&graph, &top, &other, BACKWARD, &context).unwrap(),
            shared_rows
        );
    }
}

/// Lazy backward rows make each used coefficient exactly once and equal
/// the rows of values made beforehand.
#[test]
fn lazy_backward_rows_make_each_coefficient_once() {
    for seed in 0..4 {
        let (graph, top) = random_graph(seed + 500, 12, 6, 8, 3, &FACTORED);
        let context = RunContext::default();
        let shape = Shape::new(&graph, &top, &context).unwrap();
        let ranks = shape
            .roots
            .iter()
            .filter_map(|r| shape.root_rank(*r))
            .collect::<Vec<_>>();
        let fiber = fiber((-3, 7));
        let cache = ReplayCache::default();
        compact::with_workers(&context, |workers| {
            let (symbol, fractions) =
                cache::specialize(&cache, &graph, &shape, &fiber, workers, &context)?
                    .expect("one variable");
            let variables = Arc::new(
                symbol
                    .map(PolyVariable::Symbol)
                    .into_iter()
                    .collect::<Vec<_>>(),
            );
            let (table, values) =
                univariate::values_of(fractions, &variables, workers, &context)?.expect("factored");
            let made = univariate::backward_values(&shape, &table, values, &ranks, &context)?;
            let (_, dens) = cache::denominators(&cache, &graph, &shape, &fiber, workers, &context)?
                .expect("one variable");
            let (lazy_table, denominators, ids) =
                univariate::factored(dens, &variables, workers, &context)?.expect("factored");
            assert_eq!(table.len(), lazy_table.len());
            let mut specializer = cache::Specializer::new(&cache, &graph, &fiber);
            let mut calls = vec![0u32; ids.len()];
            let lazy = univariate::backward(
                &shape,
                &lazy_table,
                ids.len(),
                |ws, c| {
                    calls[c] += 1;
                    univariate::made(
                        &lazy_table,
                        &denominators,
                        ws,
                        ids[c],
                        specializer.fraction(shape.used[c]),
                    )
                },
                &ranks,
                &context,
            )?;
            let mut read = vec![0u32; ids.len()];
            for &c in &shape.coefficient {
                read[c as usize] = 1;
            }
            assert_eq!(calls, read, "seed {seed}");
            // The same bases in the same order, so equal values.
            assert_eq!(made, lazy, "seed {seed}");
            Ok::<(), crate::Error>(())
        })
        .unwrap();
    }
}

/// Replays of one target set prepared through a snapshot's cache share
/// one layout while any of them holds it, another set has its own, a
/// layout no replay holds is dropped, and the rows are those of replays
/// that lay out alone.
#[test]
fn replays_of_one_set_share_their_layout_while_held() {
    let (graph, top) = random_graph(23, 12, 6, 8, 3, &FACTORED);
    let context = RunContext::default();
    let cache = ReplayCache::default();
    let groups = [&top[..3], &top[2..]];
    let prepare = |groups: &[&[Integral]]| {
        prepare_cached_replay(&graph, Some(&cache), groups, &context).unwrap()
    };
    let a = prepare(&groups);
    let mut b = prepare(&groups);
    let other = prepare(&[&top[..2]]);
    let shape = |p: &PreparedReplay<'_>| p.shape.clone().expect("laid out");
    assert!(Arc::ptr_eq(&shape(&a), &shape(&b)));
    assert!(!Arc::ptr_eq(&shape(&a), &shape(&other)));
    let held = Arc::downgrade(&shape(&a));
    // A parked replay laid out again shares the held layout.
    b.park();
    let rows = |p: PreparedReplay<'_>, value| {
        p.replay(
            &fiber(value),
            ExactSubstitution::Adaptive,
            &context,
            ReplayMode::Exact,
            ReplayBudget::default(),
        )
        .unwrap()
        .0
        .into_iter()
        .map(|r| match r {
            RawReplay::Reduced(r) => (r.rules, r.residuals, r.nonzero_conditions),
            RawReplay::Uncovered(_) => panic!("uncovered"),
        })
        .collect::<Vec<_>>()
    };
    let alone = |value| rows(prepare_replay(&graph, &groups, &context).unwrap(), value);
    assert_eq!(rows(b, (1, 10)), alone((1, 10)));
    assert!(held.upgrade().is_some(), "held by the other replay");
    assert_eq!(rows(a, (-3, 7)), alone((-3, 7)));
    assert!(held.upgrade().is_none(), "dropped with its last replay");
    drop(other);
    // The next replay lays out again, the same way.
    assert_eq!(rows(prepare(&groups), (1, 10)), alone((1, 10)));
}

/// Bases with equal images modulo the filter prime, a leading coefficient
/// that vanishes there, a base reducible modulo every prime, bases that
/// factor or coincide only on the fiber, and a wide coefficient. From an
/// independent review.
const FILTER_ADVERSARIES: [&str; 16] = [
    "1",
    "-3/7",
    "x",
    "1/(x-1)",
    "1/(x+4294967290)",
    "(x-1)/(x+4294967290)^2",
    "(x+4294967290)/(x-1)^2",
    "1/(4294967291*x+1)",
    "(4294967291*x+1)/(x-1)",
    "1/(x^4+1)",
    "(x^2+1)/(x^4+1)^2",
    "1/(x^2-eps^2)",
    "(x-eps)/(x+eps)^3",
    "eps*x/(x^2-2*eps*x+eps^2)",
    "(x^4+1)*(x-1)/(10*x+1)",
    "340282366920938463463374607431768211457*x/(eps*x-1)",
];

/// A base whose modular filter cannot reject a non-multiple is still
/// divided out only when it divides exactly.
#[test]
fn filter_colliding_and_fiber_factored_bases_match_the_expander() {
    for seed in 0..6 {
        let (graph, top) = random_graph(seed + 900, 10, 6, 8, 3, &FILTER_ADVERSARIES);
        assert_matches(&graph, &top, &FIBERS[..3]);
    }
}

/// Coefficients that are each in one variable, but not the same one, never
/// reach the univariate arithmetic.
#[test]
fn separately_univariate_coefficients_in_two_variables_match_the_expander() {
    let two = graph(
        rules(&[
            (10, &[(8, "1/(x+1)"), (9, "1/(y+1)")]),
            (9, &[(1, "y"), (2, "1/(y-1)")]),
            (8, &[(1, "1/(x+eps)"), (2, "x"), (9, "eps")]),
        ]),
        &[],
    );
    assert_matches(&two, &[i(10), i(8)], &FIBERS);
}

/// The word sentinel of the parsed terms, a regulator degree beyond a byte,
/// and coefficients wider than a word.
#[test]
fn parsed_term_limits_match_the_expander() {
    const LIMITS: [&str; 9] = [
        "1",
        "x",
        "-9223372036854775808*x/(x-eps)",
        "(x-9223372036854775808)/(9223372036854775807*x+eps)",
        "eps^300*x/(x+1)",
        "x^2/(eps^255*x+1)",
        "(x+eps)^7/(x-eps)^9",
        "-170141183460469231731687303715884105728/(x+2*eps)",
        "(18446744073709551616*x-1)/(x^2+eps^2)",
    ];
    for seed in 0..4 {
        let (graph, top) = random_graph(seed + 950, 8, 4, 6, 3, &LIMITS);
        assert_matches(&graph, &top, &FIBERS[..2]);
    }
}

/// Huge coefficient counts or byte footprints bypass the modular attempt
/// (cost decision only), while small graphs keep their count-based working set
/// and large-atom graphs scale with their actual retained coefficient bytes.
#[test]
fn large_coefficient_tables_skip_modular_and_scale_working_set() {
    let mode = ReplayMode::default();
    let budget = ReplayBudget::default();
    assert!(attempts_modular(
        MODULAR_MIN_NODES,
        125_000,
        16 << 20,
        true,
        mode,
        budget,
    ));
    assert!(!attempts_modular(
        MODULAR_MIN_NODES,
        MODULAR_MAX_COEFFICIENTS + 1,
        16 << 20,
        true,
        mode,
        budget,
    ));
    assert!(!attempts_modular(
        MODULAR_MIN_NODES,
        10_000,
        MODULAR_MAX_BYTES + 1,
        true,
        mode,
        budget,
    ));

    // A small graph with compact coefficients keeps the exact count-based estimate.
    let small = graph(rules(&[(2, &[(1, "1/(x+eps)")])]), &[]);
    let prepared_small = prepare_replay(&small, &[&[i(2)]], &RunContext::default()).unwrap();
    assert_eq!(
        prepared_small.working_set(ReplayMode::Exact, budget),
        (prepared_small.retained + prepared_small.used) * EXACT_UNIT_BYTES
    );

    // A graph whose coefficient atom is much larger than `EXACT_UNIT_BYTES`
    // scales `working_set` with `2 * used_bytes`.
    let big_poly = (1..=80)
        .map(|k| format!("{k}*x^{k}*eps^{}", k % 7))
        .collect::<Vec<_>>()
        .join("+");
    let big = graph(rules(&[(2, &[(1, &big_poly)])]), &[]);
    let prepared_big = prepare_replay(&big, &[&[i(2)]], &RunContext::default()).unwrap();
    assert!(prepared_big.used_bytes * 2 > (prepared_big.retained + prepared_big.used) * EXACT_UNIT_BYTES);
    assert_eq!(
        prepared_big.working_set(ReplayMode::Exact, budget),
        prepared_big.used_bytes * 2
    );

    // Above MODULAR_MAX_BYTES, exact replays charge 6x used_bytes so multi-GB
    // graphs serialize cleanly inside tight memory budgets (e.g. 24-40 GB).
    let huge_bytes = 3usize << 30;
    assert_eq!(
        replay_working_set_bytes(300_000, 300_000, huge_bytes, false),
        huge_bytes * 6
    );
    assert_eq!(
        replay_working_set_bytes(300_000, 300_000, MODULAR_MAX_BYTES, false),
        MODULAR_MAX_BYTES * 2
    );
}
