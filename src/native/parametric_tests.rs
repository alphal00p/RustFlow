use super::*;
use rustred::solver::{Case, ExceptionalConditions, Power, RuleCandidate, SectorConfig};
use std::sync::Arc;
fn native_family() -> rustred::family::IntegralFamily {
    let (family, _) = crate::benchmarks::paper_two_loop().unwrap();
    let (family, _) = family
        .deform(
            symbol!("parametric_tests::eta"),
            &crate::MassMode::Propagators(vec![4]),
        )
        .unwrap();
    family
        .convert_at_epsilon(Some(&Rational::from((1, 2700))))
        .unwrap()
        .family
}
fn permit() -> memo::ProbePermit {
    memo::test_permit().expect("tests run without a probe override")
}
pub(super) fn setup() -> SourceSystem<9> {
    SourceSystem::from_family_with_lorentz(&native_family(), false).unwrap()
}
pub(super) fn sector() -> [bool; 9] {
    [false, true, false, false, true, false, true, false, false]
}
fn polynomial(
    sources: &SourceSystem<9>,
    axis: Option<usize>,
    constant: i64,
) -> CoefficientPolynomial {
    let mut p = sources.rows()[0][0].coefficient.zero();
    let mut exponents = vec![0; p.nvars()];
    if let Some(axis) = axis {
        exponents[sources.index_variables()[axis]] = 1;
        p.append_monomial(Integer::from(1), &exponents);
        exponents.fill(0);
    }
    if constant != 0 {
        p.append_monomial(Integer::from(constant), &exponents);
    }
    p
}
fn copy<const N: usize>(rule: &SectorRule<N>) -> SectorRule<N> {
    SectorRule {
        candidate: RuleCandidate {
            case: rule.candidate.case.clone(),
            target: rule.candidate.target,
            rhs: rule.candidate.rhs.clone(),
            sources: rule.candidate.sources.clone(),
            stats: rule.candidate.stats,
        },
        exceptions: rule.exceptions.clone(),
        dispatch_policy: rule.dispatch_policy,
    }
}
pub(super) fn rule(sources: &SourceSystem<9>, delta: i16) -> SectorRule<9> {
    let case: Case<9> = CoordinateCase::new(std::array::from_fn(|i| (!sector()[i]).then_some(0)))
        .unwrap()
        .into();
    let target = case.integral();
    let mut powers = *target.powers();
    powers[1] = Power::new(true, delta).unwrap();
    let one = polynomial(sources, None, 1);
    SectorRule {
        candidate: RuleCandidate {
            case,
            target,
            rhs: vec![Term {
                integral: Integral::new(powers),
                coefficient: RationalPolynomial::from_num_den(one.clone(), one, &Z, false),
            }],
            sources: vec![],
            stats: Default::default(),
        },
        exceptions: ExceptionalConditions::default(),
        dispatch_policy: RuleDispatchPolicy::Partition,
    }
}
#[test]
fn fixed_indices_and_exception_conjunction_are_checked() {
    let sources = setup();
    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    let mut rule = rule(&sources, -1);
    rule.exceptions.branches = vec![vec![
        polynomial(&sources, Some(1), -3),
        polynomial(&sources, Some(4), -2),
    ]];
    assert!(
        apply(&rule, [0, 3, 0, 0, 2, 0, 2, 0, 0], &sources, &solver)
            .unwrap()
            .is_none()
    );
    assert!(
        apply(&rule, [0, 3, 0, 0, 3, 0, 2, 0, 0], &sources, &solver)
            .unwrap()
            .is_some()
    );
    assert!(
        apply(&rule, [-1, 3, 0, 0, 3, 0, 2, 0, 0], &sources, &solver)
            .unwrap()
            .is_none()
    );
}
#[test]
fn affine_equalities_and_original_denominators_are_checked() {
    let sources = setup();
    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    let mut rule = rule(&sources, -1);
    let equation = polynomial(&sources, Some(1), 0) - polynomial(&sources, Some(4), 0);
    rule.candidate.case = rule
        .candidate
        .case
        .intersect(&[equation], sources.index_variables(), &sector())
        .unwrap()
        .unwrap();
    rule.candidate.target = rule.candidate.case.integral();
    assert!(
        apply(&rule, [0, 3, 0, 0, 2, 0, 2, 0, 0], &sources, &solver)
            .unwrap()
            .is_none()
    );
    assert!(
        apply(&rule, [0, 3, 0, 0, 3, 0, 2, 0, 0], &sources, &solver)
            .unwrap()
            .is_some()
    );
    let zero = polynomial(&sources, Some(1), -3);
    rule.candidate.rhs[0].coefficient = RationalPolynomial {
        numerator: zero.clone(),
        denominator: zero,
    };
    assert!(
        apply(&rule, [0, 3, 0, 0, 3, 0, 2, 0, 0], &sources, &solver)
            .unwrap()
            .is_none()
    );
}
#[test]
fn parameter_denominators_survive_cancellation() {
    let sources = setup();
    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    let mut rule = rule(&sources, -1);
    let mut eta = polynomial(&sources, None, 0);
    let mut exponent = vec![0; eta.nvars()];
    exponent[0] = 1;
    eta.append_monomial(Integer::from(1), &exponent);
    rule.candidate.rhs[0].coefficient = RationalPolynomial {
        numerator: eta.clone(),
        denominator: eta.clone(),
    };
    let applied = apply(&rule, [0, 3, 0, 0, 3, 0, 2, 0, 0], &sources, &solver)
        .unwrap()
        .unwrap();
    assert!(applied.conditions.contains(&eta));
    assert_eq!(
        applied.terms[0].coefficient.numerator,
        applied.terms[0].coefficient.denominator
    );
}
#[test]
fn strict_descent_index_bounds_and_variable_maps_are_checked() {
    let sources = setup();
    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    let mut rule = rule(&sources, 1);
    assert!(apply(&rule, [0, 3, 0, 0, 3, 0, 2, 0, 0], &sources, &solver).is_err());
    assert!(apply(&rule, [0, 63, 0, 0, 3, 0, 2, 0, 0], &sources, &solver).is_err());
    let old = rule.candidate.rhs[0].coefficient.numerator.variables()[0].clone();
    rule.candidate.rhs[0].coefficient.numerator.rename_variable(
        &old,
        &symbolica::poly::PolyVariable::Symbol(symbol!("wrong_map")),
    );
    assert!(apply(&rule, [0, 3, 0, 0, 3, 0, 2, 0, 0], &sources, &solver).is_err());
}
#[test]
fn bank_is_bound_to_source_and_order() {
    let sources = setup();
    let other = setup();
    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    let mut bank = Bank::new(&sources, &solver, None);
    assert!(
        bank.try_reduce([0, 3, 0, 0, 3, 0, 2, 0, 0], &other, &solver, 3)
            .is_err()
    );
    let solver = SectorSolver::new(
        &sources,
        [true, true, false, false, true, false, true, false, false],
        SectorConfig::default(),
    )
    .unwrap();
    assert!(
        bank.try_reduce([1, 3, 0, 0, 3, 0, 2, 0, 0], &sources, &solver, 3)
            .is_err()
    );
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn memo_requires_the_same_specialized_source_and_search_domain() {
    let family = native_family();
    let epsilon = Rational::from((1, 2700));
    let other_epsilon = Rational::from((1, 2701));
    let sources = Arc::new(setup());
    let regenerated = Arc::new(setup());
    let zero = Arc::from([[false; 9]]);
    let memo = memo::Memo::default();
    let bind = |source, epsilon, zero, depth| {
        memo.bind(family.fingerprint(), Some(epsilon), source, zero, depth)
    };
    let first = bind(&sources, &epsilon, &zero, 3).unwrap();
    assert!(bind(&regenerated, &epsilon, &zero, 3).is_some());
    assert!(bind(&sources, &other_epsilon, &zero, 3).is_none());
    assert!(bind(&sources, &epsilon, &zero, 4).is_none());
    let other_zero = Arc::from([[true; 9]]);
    assert!(bind(&sources, &epsilon, &other_zero, 3).is_none());
    let mut rows = sources.rows().to_vec();
    rows.reverse();
    let reordered = Arc::new(SourceSystem::new(rows, *sources.index_variables()).unwrap());
    assert!(bind(&reordered, &epsilon, &zero, 3).is_none());

    let order = IntegralOrder::new(sector(), [false; 9]);
    let ray = *rule(&sources, -1).candidate.case.fixed();
    assert!(matches!(
        first.admit(
            &order,
            ray,
            vec![rule(&sources, -1)],
            std::time::Duration::from_millis(1),
            permit(),
        ),
        memo::Rules::Shared(_)
    ));
    let other_order = IntegralOrder::new([true; 9], [false; 9]);
    let permuted = order
        .clone()
        .with_permutation([8, 7, 6, 5, 4, 3, 2, 1, 0])
        .unwrap();
    assert!(first.find(&other_order, &ray).is_none());
    assert!(first.find(&permuted, &ray).is_none());
    assert!(
        bind(&regenerated, &epsilon, &zero, 3)
            .unwrap()
            .find(&order, &ray)
            .is_some()
    );
}

#[test]
fn generated_tadpole_ray_matches_exact_gamma_recurrence() {
    let eta = symbol!("parametric_tadpole_eta");
    let family = crate::IntegralFamily {
        name: "ray_tadpole".into(),
        loops: vec!["k".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![crate::Propagator {
            constant: -Atom::num(1) - Atom::var(eta),
            scalar_products: vec![Atom::num(1)],
        }],
        physical_propagators: 1,
        epsilon: symbol!("parametric_tadpole_eps"),
        dimension: 4,
    };
    let epsilon = Rational::from((1, 2700));
    let converted = family.convert_at_epsilon(Some(&epsilon)).unwrap();
    let sources = SourceSystem::<1>::from_family_with_lorentz(&converted.family, false).unwrap();
    let solver = SectorSolver::new(&sources, [true], SectorConfig::default()).unwrap();
    let mut bank = Bank::new(&sources, &solver, None);
    // An exhausted scalar corner remains uncovered by the formula bank.
    assert!(
        bank.try_reduce([1], &sources, &solver, 3)
            .unwrap()
            .is_none()
    );
    for n in 2..=12 {
        let applied = bank.try_reduce([n], &sources, &solver, 3).unwrap().unwrap();
        assert_eq!(applied.terms.len(), 1);
        assert_eq!(
            applied.terms[0].integral,
            Integral::numeric([n - 1]).unwrap()
        );
        let actual = crate::family::substitute(
            &applied.terms[0].coefficient.to_expression(),
            &converted.reverse,
        );
        let expected = (Atom::num(Rational::from(3) - &epsilon) - Atom::num(n))
            / (Atom::num(n - 1) * (Atom::num(1) + Atom::var(eta)));
        assert!((actual - expected).together().cancel().is_zero());
    }
    assert_eq!(bank.generated, 1);
    assert_eq!(bank.hits, 11);

    // Regenerating the source in a new solve may share the original search,
    // but a request still traverses the same guards and numeric specialization.
    let memo = memo::Memo::default();
    let zero = Arc::from([]);
    let source =
        || Arc::new(SourceSystem::<1>::from_family_with_lorentz(&converted.family, false).unwrap());
    {
        use symbolica::utils::resources::{ResourceBudget, ResourceLimits};
        let sources = source();
        let solver = SectorSolver::new(&sources, [true], SectorConfig::default()).unwrap();
        let bound = memo.bind(
            converted.family.fingerprint(),
            Some(&epsilon),
            &sources,
            &zero,
            3,
        );
        let mut bank = Bank::new(&sources, &solver, bound);
        let expired = ResourceBudget::new(ResourceLimits {
            max_elapsed: Some(std::time::Duration::ZERO),
            ..Default::default()
        });
        assert!(
            expired
                .run(|| bank.try_reduce([5], &sources, &solver, 3))
                .unwrap()
                .is_none()
        );
        assert_eq!(bank.generated, 1);
    }
    let specialize = |expected_searches| {
        let sources = source();
        let solver = SectorSolver::new(&sources, [true], SectorConfig::default()).unwrap();
        let bound = memo.bind(
            converted.family.fingerprint(),
            Some(&epsilon),
            &sources,
            &zero,
            3,
        );
        let mut bank = Bank::new(&sources, &solver, bound);
        assert!(
            bank.try_reduce([1], &sources, &solver, 3)
                .unwrap()
                .is_none()
        );
        let applied = bank.try_reduce([5], &sources, &solver, 3).unwrap().unwrap();
        assert_eq!(bank.generated, expected_searches);
        (applied.terms, applied.conditions)
    };
    let second_searches = usize::from(cfg!(windows));
    assert_eq!(specialize(1), specialize(second_searches));

    // A completed positive ray in the session must not bypass a new caller's
    // cooperative deadline or RSS scope. Use a fresh local bank for each call.
    use std::time::Duration;
    use symbolica::utils::resources::{ResourceBudget, ResourceLimits};
    let check_scoped = |budget: &ResourceBudget, expect_rule| {
        let sources = source();
        let solver = SectorSolver::new(&sources, [true], SectorConfig::default()).unwrap();
        let bound = memo.bind(
            converted.family.fingerprint(),
            Some(&epsilon),
            &sources,
            &zero,
            3,
        );
        for table in [None, bound] {
            let mut bank = Bank::new(&sources, &solver, table);
            let found = budget
                .run(|| bank.try_reduce([5], &sources, &solver, 3))
                .unwrap();
            assert_eq!(found.is_some(), expect_rule);
            assert_eq!(bank.generated, 1);
        }
    };
    check_scoped(
        &ResourceBudget::new(ResourceLimits {
            max_elapsed: Some(Duration::ZERO),
            ..Default::default()
        }),
        false,
    );
    for (rss, expect_rule) in [(16, false), (1, true)] {
        let budget = ResourceBudget::with_memory_monitor(
            ResourceLimits {
                max_process_rss_bytes: Some(8),
                ..Default::default()
            },
            move || Ok(rss),
        );
        check_scoped(&budget, expect_rule);
    }
    specialize(0);
}

#[test]
fn budget_exhausted_domain_preserves_exact_rules_and_fallbacks() {
    use crate::ReductionBackend;

    let eta = symbol!("partial_domain_bubble_eta");
    let family = crate::IntegralFamily {
        name: "partial_domain_bubble".into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        external_gram: vec![vec![Atom::num(-2)]],
        propagators: vec![
            crate::Propagator {
                constant: -Atom::num(1) - Atom::var(eta),
                scalar_products: vec![Atom::num(1), Atom::new()],
            },
            crate::Propagator {
                constant: -Atom::num(5) - Atom::var(eta),
                scalar_products: vec![Atom::num(1), Atom::num(2)],
            },
        ],
        physical_propagators: 2,
        epsilon: symbol!("partial_domain_bubble_eps"),
        dimension: 4,
    };
    let epsilon = Rational::from((1, 10));
    let converted = family.convert_at_epsilon(Some(&epsilon)).unwrap();
    let sources = SourceSystem::<2>::from_family_with_lorentz(&converted.family, false).unwrap();
    let solver = SectorSolver::new(&sources, [true; 2], SectorConfig::default()).unwrap();
    let bounded = solver.solve_domains(
        vec![CoordinateCase::new([None; 2]).unwrap().into()],
        SectorSolveOptions {
            symbolic: SearchOptions {
                max_depth: Some(3),
                ..Default::default()
            },
            numerical_depth: 3,
            max_symbolic_cases: Some(1),
            ..Default::default()
        },
    );
    assert!(matches!(bounded, Err(SectorSolveError::CaseBudget { .. })));
    // A deterministic case budget keeps the admitted prefix and may share it.
    let (partial, deterministic) = generic_rules(&solver, 3, 1);
    assert!(deterministic);
    assert_eq!(partial.len(), 1);
    assert!(!partial[0].candidate.sources.is_empty());

    // A one-case budget deliberately leaves exceptional faces uncovered.
    // Find one covered target and one genuinely reducible excluded target.
    let mut covered = None;
    let mut excluded = None;
    let mut fixed = Bank::new(&sources, &solver, None);
    for a in 1..=4 {
        for b in 1..=4 {
            let target = [a, b];
            if apply(&partial[0], target, &sources, &solver)
                .unwrap()
                .is_some()
            {
                covered.get_or_insert(target);
            } else if fixed
                .try_reduce(target, &sources, &solver, 3)
                .unwrap()
                .is_some()
            {
                excluded.get_or_insert(target);
            }
        }
    }
    let covered = covered.expect("the admitted rule did not cover a test target");
    let excluded = excluded.expect("the test did not exercise exceptional-face fallback");
    let mut bank = Bank::new(&sources, &solver, None);
    // Inject the deliberately partial two-line domain to exercise exactly the
    // same dispatch/fallback path as production's four-line generic tier.
    bank.generic = Some(memo::Rules::Local(partial.iter().map(copy).collect()));
    let direct = bank
        .try_reduce(covered, &sources, &solver, 3)
        .unwrap()
        .unwrap();
    assert_eq!((bank.domain_hits, bank.generated), (1, 0));
    let fallback = bank
        .try_reduce(excluded, &sources, &solver, 3)
        .unwrap()
        .unwrap();
    assert_eq!((bank.domain_hits, bank.generated), (1, 1));
    assert!(
        bank.try_reduce([1, 1], &sources, &solver, 3)
            .unwrap()
            .is_none()
    );
    assert_eq!(bank.missed, 1);
    assert!(direct.conditions.iter().any(|p| !p.is_constant()));

    // The same partial prefix replayed from a session behaves identically.
    let shared_sources =
        Arc::new(SourceSystem::<2>::from_family_with_lorentz(&converted.family, false).unwrap());
    let shared_solver =
        SectorSolver::new(&shared_sources, [true; 2], SectorConfig::default()).unwrap();
    let table = memo::Memo::default();
    let zero = Arc::from([]);
    let bound = table.bind(
        converted.family.fingerprint(),
        Some(&epsilon),
        &shared_sources,
        &zero,
        3,
    );
    if cfg!(windows) {
        assert!(bound.is_none());
    } else {
        let bound = bound.unwrap();
        let order = shared_solver.ordering().clone();
        assert!(matches!(
            bound.admit_generic(
                &order,
                partial.iter().map(copy).collect(),
                std::time::Duration::from_millis(1),
                permit()
            ),
            memo::Rules::Shared(_)
        ));
        let mut replayed = Bank::new(&shared_sources, &shared_solver, Some(bound));
        replayed.generic = Some(memo::Rules::Shared(bound.find_generic(&order).unwrap()));
        let again = replayed
            .try_reduce(covered, &shared_sources, &shared_solver, 3)
            .unwrap()
            .unwrap();
        assert_eq!(again.terms, direct.terms);
        assert_eq!(again.conditions, direct.conditions);
    }

    // Independently reduce both identities with the default concrete backend.
    // Its rules need not have the same RHS or choose the same local equation.
    let identities = [(covered, direct), (excluded, fallback)];
    let mut targets = std::collections::BTreeSet::new();
    for (lhs, applied) in &identities {
        targets.insert(crate::Integral(lhs.to_vec()));
        for term in &applied.terms {
            targets.insert(crate::Integral(
                term.integral.powers().iter().map(|p| p.value()).collect(),
            ));
        }
    }
    let reduction = crate::RustRedBackend::default()
        .reduce_at_epsilon(
            &family,
            &targets.into_iter().collect::<Vec<_>>(),
            &epsilon,
            &crate::RunContext::default(),
        )
        .unwrap();
    for (lhs, applied) in identities {
        let mut residual = reduction.expand(&crate::Integral(lhs.to_vec())).unwrap();
        for term in applied.terms {
            let coefficient =
                crate::family::substitute(&term.coefficient.to_expression(), &converted.reverse);
            let child = crate::Integral(term.integral.powers().iter().map(|p| p.value()).collect());
            for (master, reduced) in reduction.expand(&child).unwrap() {
                let old = residual.remove(&master).unwrap_or_default();
                residual.insert(master, old - &coefficient * reduced);
            }
        }
        assert!(residual.values().all(|c| c.together().cancel().is_zero()));
    }
}

#[test]
fn four_line_domains_are_reused_while_three_line_sectors_keep_rays() {
    let sources = setup();
    let four = [true, true, false, false, true, false, true, false, false];
    let solver = SectorSolver::new(&sources, four, SectorConfig::default()).unwrap();
    let mut bank = Bank::new(&sources, &solver, None);
    for rank in [3, 4] {
        assert!(
            bank.try_reduce([2, 2, -rank, 0, 2, 0, 2, 0, 0], &sources, &solver, 3)
                .unwrap()
                .is_some()
        );
    }
    assert_eq!((bank.domains, bank.domain_hits, bank.generated), (1, 2, 0));

    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    let mut bank = Bank::new(&sources, &solver, None);
    assert!(
        bank.try_reduce([-3, 2, 0, 0, 2, 0, 2, 0, 0], &sources, &solver, 3)
            .unwrap()
            .is_some()
    );
    assert_eq!((bank.domains, bank.domain_hits, bank.generated), (0, 0, 1));
}

/// Production lifts symbolic searches with RustRed's factorized sparse
/// backend. Its rules equal the plain sparse backend's term for term: both
/// eliminate the same rows with the same pivots, and both return canonical
/// (cancelled, normalised) rational coefficients.
#[test]
fn factorized_symbolic_lifts_give_the_sparse_lifts_rules() {
    use rustred::solver::{NumericalExactBackend, SymbolicExactBackend};
    let sources = setup();
    let four = [true, true, false, false, true, false, true, false, false];
    let rules = |symbolic_exact_backend| {
        let config = SectorConfig {
            numerical_exact_backend: NumericalExactBackend::SparseFactorized,
            symbolic_exact_backend,
            ..Default::default()
        };
        let solver = SectorSolver::new(&sources, four, config).unwrap();
        let (rules, deterministic) = generic_rules(&solver, 3, usize::MAX);
        assert!(deterministic);
        rules
            .iter()
            .map(|rule| {
                let candidate = &rule.candidate;
                format!(
                    "{:?} {:?} {:?} {:?} {:?} {:?}",
                    candidate.case,
                    candidate.target,
                    candidate.rhs,
                    candidate.sources,
                    rule.exceptions,
                    rule.dispatch_policy
                )
            })
            .collect::<Vec<_>>()
    };
    let sparse = rules(SymbolicExactBackend::Sparse);
    assert!(!sparse.is_empty());
    assert_eq!(rules(SymbolicExactBackend::SparseFactorized), sparse);
}

/// Production lifts ray searches with RustRed's target-block lift. Its rules
/// equal the factorized sparse lift's term for term: every rebuilt row is the
/// row of the eliminated system with a unit at its target and no term on a
/// forbidden column, which is the factorized lift's monic U row, and a block
/// with a dependent row falls back to the factorized lift.
#[test]
fn target_block_ray_lifts_give_the_factorized_lifts_rules() {
    use rustred::solver::{NumericalExactBackend, SymbolicExactBackend};
    let sources = setup();
    let targets = [
        [-3, 2, 0, 0, 2, 0, 2, 0, 0],
        [-2, 2, 0, 0, 2, 0, 1, 0, 0],
        [-1, 1, 0, 0, 3, 0, 2, 0, 0],
        [0, 3, 0, 0, 1, 0, 2, 0, 0],
        [0, 2, 0, -1, 2, 0, 2, 0, 0],
    ];
    let reduce = |numerical_exact_backend| {
        let config = SectorConfig {
            numerical_exact_backend,
            symbolic_exact_backend: SymbolicExactBackend::SparseFactorized,
            ..Default::default()
        };
        let solver = SectorSolver::new(&sources, sector(), config).unwrap();
        let mut bank = Bank::new(&sources, &solver, None);
        let reduced = targets
            .iter()
            .map(|&target| {
                bank.try_reduce(target, &sources, &solver, 3)
                    .unwrap()
                    .map(|applied| format!("{:?} {:?}", applied.terms, applied.conditions))
            })
            .collect::<Vec<_>>();
        assert!(bank.generated > 0);
        reduced
    };
    let factorized = reduce(NumericalExactBackend::SparseFactorized);
    assert!(factorized.iter().all(Option::is_some));
    assert_eq!(
        reduce(NumericalExactBackend::SparseTargetOnlyFactorized),
        factorized
    );
}

#[test]
fn only_complete_or_case_budget_domains_are_deterministic() {
    let sources = setup();
    for (result, shared) in [
        (Ok(()), true),
        (
            Err(SectorSolveError::CaseBudget {
                solved: 1,
                pending: 2,
            }),
            true,
        ),
        (
            Err(SectorSolveError::Numeric(SolverError::UnluckySample)),
            false,
        ),
        (
            Err(SectorSolveError::Numeric(SolverError::InvalidInput(
                "other".into(),
            ))),
            false,
        ),
    ] {
        let (admitted, deterministic) = generic_outcome::<9>(result, vec![rule(&sources, -1)]);
        assert_eq!(deterministic, shared);
        // Other failures never install a partially searched prefix.
        assert_eq!(admitted.len(), usize::from(shared));
    }
}

#[test]
#[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
fn four_line_domains_are_shared_across_banks_of_one_session() {
    let sources = Arc::new(setup());
    let four = [true, true, false, false, true, false, true, false, false];
    let table = memo::Memo::default();
    let zero = Arc::from([]);
    let targets = [[2, 2, -3, 0, 2, 0, 2, 0, 0], [2, 2, -4, 0, 2, 0, 2, 0, 0]];
    let mut outcomes = Vec::new();
    for expected_domains in [1, 0] {
        let solver = SectorSolver::new(&sources, four, SectorConfig::default()).unwrap();
        let bound = table.bind("four_line_fixture", None, &sources, &zero, 3);
        let mut bank = Bank::new(&sources, &solver, bound);
        let applied = targets
            .iter()
            .map(|t| bank.try_reduce(*t, &sources, &solver, 3).unwrap().unwrap())
            .map(|a| (a.terms, a.conditions))
            .collect::<Vec<_>>();
        assert_eq!((bank.domains, bank.domain_hits), (expected_domains, 2));
        outcomes.push(applied);
    }
    assert_eq!(outcomes[0], outcomes[1]);
    let telemetry = table.telemetry();
    assert_eq!((telemetry.generic.admitted, telemetry.generic.hits), (1, 1));
}
