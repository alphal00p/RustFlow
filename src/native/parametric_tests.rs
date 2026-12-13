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
            vec![rule(&sources, -1)].into(),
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
    bank.generic = Some(memo::Rules::Local(
        partial.iter().map(copy).collect::<Vec<_>>().into(),
    ));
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
                partial.iter().map(copy).collect::<Vec<_>>().into(),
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

/// Every rule of `plain` against its packed copy in `packed`: equal heads,
/// and every polynomial decodes to the original in an equal variable map.
fn assert_packs(plain: &[SectorRule<9>], packed: &RuleSet<9>) -> usize {
    assert_eq!(packed.len(), plain.len());
    let mut polynomials = 0;
    let same = |a: &CoefficientPolynomial, b: &CoefficientPolynomial| {
        assert_eq!(a.variables(), b.variables());
        assert_eq!(a.coefficients, b.coefficients);
        assert_eq!(a.exponents, b.exponents);
        assert_eq!(a, b);
    };
    for (rule, packed) in plain.iter().zip(packed.iter()) {
        assert!(matches!(packed, RuleRef::Packed(..)));
        assert_eq!(packed.case(), &rule.candidate.case);
        assert_eq!(packed.target(), rule.candidate.target);
        assert_eq!(packed.dispatch_policy(), rule.dispatch_policy);
        assert_eq!(packed.branch_count(), rule.exceptions.branches.len());
        for (b, branch) in rule.exceptions.branches.iter().enumerate() {
            let decoded = packed.branch(b).collect::<Vec<_>>();
            assert_eq!(decoded.len(), branch.len());
            for (p, q) in branch.iter().zip(&decoded) {
                same(p, q);
                polynomials += 1;
            }
        }
        assert_eq!(packed.rhs_len(), rule.candidate.rhs.len());
        for (j, term) in rule.candidate.rhs.iter().enumerate() {
            assert_eq!(packed.rhs_integral(j), term.integral);
            same(&term.coefficient.numerator, &packed.numerator(j));
            same(&term.coefficient.denominator, &packed.denominator(j));
            polynomials += 2;
        }
    }
    polynomials
}

/// `apply` of every rule of `plain` and of its packed copy at `target`:
/// the same error, miss, or terms and guards. Returns whether it applied.
fn assert_applies_alike(
    plain: &[SectorRule<9>],
    packed: &RuleSet<9>,
    target: [i16; 9],
    sources: &SourceSystem<9>,
    solver: &SectorSolver<'_, 9>,
) -> (usize, usize) {
    let mut outcomes = (0, 0);
    for (rule, packed) in plain.iter().zip(packed.iter()) {
        match (
            apply(rule, target, sources, solver),
            apply(packed, target, sources, solver),
        ) {
            (Ok(Some(a)), Ok(Some(b))) => {
                assert_eq!(a.terms, b.terms);
                assert_eq!(a.conditions, b.conditions);
                outcomes.0 += 1;
            }
            (Ok(None), Ok(None)) => outcomes.1 += 1,
            (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
            (a, b) => panic!(
                "plain and packed rules differ at {target:?}: {:?} / {:?}",
                a.map(|a| a.map(|a| a.terms.len())),
                b.map(|b| b.map(|b| b.terms.len()))
            ),
        }
    }
    outcomes
}

/// Packed rules hold exactly what `apply` reads: every polynomial of a
/// searched generic domain and of searched rays decodes to the original, and
/// every rule applies at every target as the rule it packs, guard for guard
/// and term for term (and is missed or refused alike).
#[test]
fn packed_rules_apply_as_the_rules_they_pack() {
    let sources = setup();
    let four = [true, true, false, false, true, false, true, false, false];
    let solver = SectorSolver::new(&sources, four, SectorConfig::default()).unwrap();
    let (domain, _) = generic_rules(&solver, 3, usize::MAX);
    assert!(!domain.is_empty());
    let packed = RuleSet::pack(domain.iter().map(copy).collect());
    eprintln!(
        "generic domain: {} rules, tables {:?}",
        domain.len(),
        packed.tables()
    );
    assert!(packed.is_packed());
    let mut polynomials = assert_packs(&domain, &packed);
    let mut outcomes = (0, 0);
    for inactive in [
        [0, 0, 0, 0, 0],
        [-1, 0, 0, 0, 0],
        [-2, -1, 0, -1, 0],
        [0, 0, -1, 0, -2],
    ] {
        for active in 0..81 {
            let a = |k: i16| 1 + (active / 3i16.pow(k as u32)) % 3;
            let target = [
                a(0),
                a(1),
                inactive[0],
                inactive[1],
                a(2),
                inactive[2],
                a(3),
                inactive[3],
                inactive[4],
            ];
            let (applied, missed) =
                assert_applies_alike(&domain, &packed, target, &sources, &solver);
            outcomes = (outcomes.0 + applied, outcomes.1 + missed);
        }
    }

    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    for target in [
        [-3, 2, 0, 0, 2, 0, 2, 0, 0],
        [-2, 2, 0, 0, 2, 0, 1, 0, 0],
        [-1, 1, 0, 0, 3, 0, 2, 0, 0],
        [0, 3, 0, 0, 1, 0, 2, 0, 0],
        [0, 2, 0, -1, 2, 0, 2, 0, 0],
    ] {
        let ray = Bank::ray_of(&solver, target);
        let (searched, _) = memo::solve_domains_checked(
            &solver,
            vec![CoordinateCase::new(ray).unwrap().into()],
            SectorSolveOptions {
                symbolic: SearchOptions {
                    max_depth: Some(3),
                    ..Default::default()
                },
                numerical_depth: 3,
                max_symbolic_cases: Some(32),
                ..Default::default()
            },
        );
        let rules = searched.unwrap().rules;
        assert!(!rules.is_empty());
        let packed = RuleSet::pack(rules.iter().map(copy).collect());
        eprintln!(
            "ray {ray:?}: {} rules, tables {:?}",
            rules.len(),
            packed.tables()
        );
        assert!(packed.is_packed());
        polynomials += assert_packs(&rules, &packed);
        for active in 0..64 {
            let a = |k: i16| 1 + (active / 4i16.pow(k as u32)) % 4;
            let mut target = target;
            (target[1], target[4], target[6]) = (a(0), a(1), a(2));
            for shifted in [false, true] {
                // A target off the ray misses on its fixed coordinates.
                let mut target = target;
                target[0] -= i16::from(shifted);
                let (applied, missed) =
                    assert_applies_alike(&rules, &packed, target, &sources, &solver);
                outcomes = (outcomes.0 + applied, outcomes.1 + missed);
            }
        }
        // The search a bank runs packs its rules the same way.
        let ((production, _), _) = Bank::search_missing_ray(&solver, &ray, 3).unwrap();
        assert!(production.is_packed());
        assert_packs(&rules, &production);
    }
    assert!(polynomials > 1000, "{polynomials}");
    assert!(outcomes.0 > 100 && outcomes.1 > 100, "{outcomes:?}");
}

/// Coefficients at the ends of the machine range and beyond, high exponents,
/// terms with several variables, polynomials in a separate copy of the
/// variable map and in another map pack and decode exactly, in an equal map
/// (and a rule in another map is refused alike); a polynomial of more than
/// 256 variables keeps its set unpacked, and such a set applies as before.
#[test]
fn extreme_terms_and_variable_maps_pack_exactly_and_wide_maps_stay_plain() {
    let sources = setup();
    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    let mut rule = rule(&sources, -1);
    let mut wide = polynomial(&sources, None, 0);
    let nvars = wide.nvars();
    let index = sources.index_variables()[1];
    for (coefficient, exponents) in [
        (Integer::from(i64::MIN), vec![(0, u16::MAX)]),
        (
            Integer::from(i64::MAX),
            vec![(0, 3), (index, 2), (nvars - 1, 1)],
        ),
        (Integer::from(-1), vec![(index, 1)]),
        (Integer::from(127), vec![]),
    ] {
        let mut e = vec![0; nvars];
        for (v, k) in exponents {
            e[v] = k;
        }
        wide.append_monomial(coefficient, &e);
    }
    rule.exceptions.branches = vec![vec![wide.clone(), polynomial(&sources, Some(4), -2)]];
    rule.candidate.rhs[0].coefficient.numerator = wide.clone();
    let rules = vec![copy(&rule), rule];
    let packed = RuleSet::pack(rules.iter().map(copy).collect());
    assert!(packed.is_packed());
    assert_eq!(assert_packs(&rules, &packed), 8);
    for target in [
        [0, 3, 0, 0, 3, 0, 2, 0, 0],
        [0, 3, 0, 0, 2, 0, 2, 0, 0],
        [-1, 3, 0, 0, 3, 0, 2, 0, 0],
    ] {
        assert_applies_alike(&rules, &packed, target, &sources, &solver);
    }

    let mut large = copy(&rules[0]);
    let wider = &wide * &polynomial(&sources, None, i64::MAX);
    large.candidate.rhs[0].coefficient.numerator = &wider * &polynomial(&sources, None, 4);
    assert!(
        large.candidate.rhs[0]
            .coefficient
            .numerator
            .coefficients
            .iter()
            .any(|c| !matches!(c, Integer::Single(_)))
    );
    let mut remapped = copy(&rules[0]);
    let mut other = wide.zero_with_new_context();
    other.coefficients = wide.coefficients.clone();
    other.exponents = wide.exponents.clone();
    remapped.exceptions.branches[0][1] = other;
    let mut renamed = copy(&rules[0]);
    let old = renamed.candidate.rhs[0].coefficient.numerator.variables()[0].clone();
    renamed.candidate.rhs[0]
        .coefficient
        .numerator
        .rename_variable(
            &old,
            &symbolica::poly::PolyVariable::Symbol(symbol!("parametric_tests::packed_renamed")),
        );
    let mixed = vec![copy(&rules[0]), large, remapped, renamed];
    let packed = RuleSet::pack(mixed.iter().map(copy).collect());
    let (maps, wide_coefficients) = packed.tables().unwrap();
    assert_eq!(maps, 2);
    assert!(wide_coefficients > 0);
    assert_packs(&mixed, &packed);
    for target in [[0, 3, 0, 0, 3, 0, 2, 0, 0], [0, 3, 0, 0, 2, 0, 2, 0, 0]] {
        assert_applies_alike(&mixed, &packed, target, &sources, &solver);
    }
    assert!(
        apply(
            packed.iter().nth(3).unwrap(),
            [0, 3, 0, 0, 3, 0, 2, 0, 0],
            &sources,
            &solver
        )
        .is_err()
    );

    let mut many = copy(&rules[0]);
    let symbols = (0..257)
        .map(|i| {
            symbolica::poly::PolyVariable::Symbol(symbol!(&format!(
                "parametric_tests::packed_wide_{i}"
            )))
        })
        .collect::<Vec<_>>();
    let mut huge = MultivariatePolynomial::new(&Z, None, Arc::new(symbols));
    huge.append_monomial(Integer::from(1), &[1; 257]);
    many.exceptions.branches[0][0] = huge;
    let plain = vec![copy(&many)];
    let unpacked = RuleSet::pack(vec![many]);
    assert!(!unpacked.is_packed());
    assert!(
        unpacked
            .iter()
            .all(|rule| matches!(rule, RuleRef::Plain(_)))
    );
    for target in [[0, 3, 0, 0, 3, 0, 2, 0, 0], [5, 3, 0, 0, 3, 0, 2, 0, 0]] {
        assert_applies_alike(&plain, &unpacked, target, &sources, &solver);
    }

    let empty = RuleSet::<9>::pack(Vec::new());
    assert!(empty.is_packed() && empty.is_empty());
}

/// Strict equality of a decoded polynomial: equal map, the same Integer
/// variant and value for every coefficient, the same exponent vector.
fn strictly_same(a: &CoefficientPolynomial, b: &CoefficientPolynomial) {
    assert_eq!(a.variables(), b.variables());
    assert_eq!(a.nvars(), b.nvars());
    assert_eq!(a.coefficients.len(), b.coefficients.len());
    for (x, y) in a.coefficients.iter().zip(&b.coefficients) {
        assert_eq!(std::mem::discriminant(x), std::mem::discriminant(y), "{x} {y}");
        assert_eq!(x, y);
    }
    assert_eq!(a.exponents, b.exponents);
}

fn strictly_same_rules(plain: &[SectorRule<9>], packed: &RuleSet<9>) -> usize {
    let mut n = 0;
    assert_eq!(plain.len(), packed.len());
    for (rule, packed) in plain.iter().zip(packed.iter()) {
        assert_eq!(packed.branch_count(), rule.exceptions.branches.len());
        for (b, branch) in rule.exceptions.branches.iter().enumerate() {
            let decoded = packed.branch(b).collect::<Vec<_>>();
            assert_eq!(decoded.len(), branch.len());
            for (p, q) in branch.iter().zip(&decoded) {
                strictly_same(p, q);
                n += 1;
            }
        }
        assert_eq!(packed.rhs_len(), rule.candidate.rhs.len());
        for (j, term) in rule.candidate.rhs.iter().enumerate() {
            assert_eq!(packed.rhs_integral(j), term.integral);
            strictly_same(&term.coefficient.numerator, &packed.numerator(j));
            strictly_same(&term.coefficient.denominator, &packed.denominator(j));
            n += 2;
        }
    }
    n
}

fn boundary_context(tag: &str, n: usize) -> CoefficientPolynomial {
    let symbols = (0..n)
        .map(|i| {
            symbolica::poly::PolyVariable::Symbol(symbol!(&format!(
                "parametric_tests::boundary_{tag}_{i}"
            )))
        })
        .collect::<Vec<_>>();
    MultivariatePolynomial::new(&Z, None, Arc::new(symbols))
}

fn boundary_coefficients() -> Vec<Integer> {
    let mut singles: Vec<i64> = vec![0, 1, -1, i64::MAX, i64::MAX - 1, i64::MIN, i64::MIN + 1];
    for bits in [6u32, 7, 13, 14, 20, 21, 27, 28, 31, 32, 34, 35, 41, 42, 48, 49, 55, 56, 62] {
        let v = 1i64 << bits;
        singles.extend([v - 1, v, v + 1, -v + 1, -v, -v - 1]);
    }
    let mut all = singles.into_iter().map(Integer::Single).collect::<Vec<_>>();
    let m = Integer::from(i64::MAX);
    let large = &(&m * &m) * &m;
    assert!(matches!(large, Integer::Large(_)));
    all.extend([
        Integer::from(i64::MAX as i128 + 1),
        Integer::from(i64::MIN as i128 - 1),
        Integer::from(i128::MAX),
        Integer::from(i128::MIN),
        large.clone(),
        -large,
    ]);
    assert!(all.iter().any(|c| matches!(c, Integer::Double(_))));
    all
}

/// Encoding boundaries: every coefficient width, both wide variants, wide
/// table indices and term counts beyond one varint byte, every exponent
/// width, terms with no and with all exponents nonzero, 0/1/255/256
/// variables, zero polynomials and empty branches.
#[test]
fn packed_boundaries_round_trip() {
    let sources = setup();
    let base = rule(&sources, -1);
    let coefficients = boundary_coefficients();
    let exps = [1u16, 2, 127, 128, 255, 256, 16383, 16384, u16::MAX - 1, u16::MAX];
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move |bound: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % bound as u64) as usize
    };
    let mut rules = Vec::new();
    let sizes = [0usize, 1, 2, 12, 255, 256];
    for &nvars in &sizes {
        let zero = boundary_context(&format!("v{nvars}"), nvars);
        assert_eq!(zero.nvars(), nvars);
        let mut polys = vec![zero.clone()];
        // One term per coefficient, sparse random exponents.
        for c in &coefficients {
            let mut p = zero.clone();
            p.coefficients.push(c.clone());
            let mut e = vec![0u16; nvars];
            for _ in 0..next(4) {
                if nvars > 0 {
                    e[next(nvars)] = exps[next(exps.len())];
                }
            }
            p.exponents.extend(e);
            polys.push(p);
        }
        // Many terms: term count and wide index beyond one varint byte.
        let mut many = zero.clone();
        for t in 0..700 {
            many.coefficients
                .push(coefficients[t % coefficients.len()].clone());
            let mut e = vec![0u16; nvars];
            if nvars > 0 {
                e[t % nvars] = exps[t % exps.len()];
                e[(t * 7 + 3) % nvars] = exps[(t / 3) % exps.len()];
            }
            many.exponents.extend(e);
        }
        polys.push(many);
        // Every exponent nonzero, and none.
        let mut full = zero.clone();
        full.coefficients.push(Integer::Single(-129));
        full.exponents
            .extend((0..nvars).map(|v| exps[v % exps.len()]));
        full.coefficients.push(Integer::Single(i64::MIN));
        full.exponents.extend(std::iter::repeat_n(u16::MAX, nvars));
        full.coefficients.push(Integer::Single(5));
        full.exponents.extend(std::iter::repeat_n(0, nvars));
        polys.push(full);
        let mut r = copy(&base);
        let reversed = polys.iter().rev().cloned().collect::<Vec<_>>();
        r.exceptions.branches = vec![polys.clone(), vec![], reversed.clone(), vec![zero.clone()]];
        r.candidate.rhs = polys
            .iter()
            .zip(&reversed)
            .map(|(n, d)| Term {
                integral: base.candidate.rhs[0].integral,
                coefficient: RationalPolynomial {
                    numerator: n.clone(),
                    denominator: d.clone(),
                },
            })
            .collect();
        rules.push(r);
    }
    // Wide-table indices beyond two varint bytes.
    {
        let zero = boundary_context("wide", 1);
        let mut p = zero.clone();
        for t in 0..20_000usize {
            p.coefficients.push(Integer::from(i64::MAX as i128 + 1 + t as i128));
            p.exponents.push((t % 65_535) as u16 + 1);
        }
        let mut r = copy(&base);
        r.exceptions.branches = vec![vec![p]];
        r.candidate.rhs.clear();
        rules.push(r);
    }
    // A rule without branches or RHS between rules that have them.
    let mut bare = copy(&base);
    bare.candidate.rhs.clear();
    rules.insert(2, bare);
    let packed = RuleSet::pack(rules.iter().map(copy).collect());
    assert!(packed.is_packed());
    let (maps, wide) = packed.tables().unwrap();
    assert_eq!(maps, sizes.len() + 1);
    assert!(wide > 16384, "{wide}");
    let n = strictly_same_rules(&rules, &packed);
    assert_packs(&rules, &packed);
    assert!(n > 2000, "{n}");
    for (rule, packed) in rules.iter().zip(packed.iter()) {
        let vars = |k: usize| rule.exceptions.branches.first().map(|b| b[k].variables().clone());
        if let Some(variables) = vars(0) {
            assert!(!packed.mismatches(variables.as_slice()));
            assert!(packed.mismatches(sources.coefficient_variables()));
        }
    }
}

/// 256 distinct variable maps pack (map index 255 round-trips); the 257th,
/// met after 256 polynomials were already encoded, keeps the set plain.
#[test]
fn sets_of_256_maps_pack_and_257_stay_plain() {
    let sources = setup();
    let base = rule(&sources, -1);
    let poly = |i: usize| {
        let mut p = boundary_context(&format!("m{i}"), 1 + i % 3);
        p.coefficients.push(Integer::Single(i as i64 - 128));
        p.exponents.extend(std::iter::repeat_n(i as u16 + 1, 1 + i % 3));
        p
    };
    // The rule's RHS denominator adds the sources' own map to `count`.
    for count in [254usize, 255, 256, 300] {
        let mut r = copy(&base);
        r.exceptions.branches = vec![(0..count).map(poly).collect()];
        // The last map is used again at the very end.
        r.candidate.rhs[0].coefficient.numerator = poly(count - 1);
        let plain = vec![copy(&r)];
        let set = RuleSet::pack(vec![r]);
        assert_eq!(set.is_packed(), count + 1 <= 256, "{count}");
        assert_eq!(set.len(), 1);
        if count + 1 <= 256 {
            assert_eq!(set.tables().unwrap().0, count + 1);
            strictly_same_rules(&plain, &set);
        } else {
            assert!(set.iter().all(|rule| matches!(rule, RuleRef::Plain(_))));
            assert_eq!(set.plain().unwrap().len(), 1);
            let kept = &set.plain().unwrap()[0];
            assert_eq!(kept.exceptions, plain[0].exceptions);
            assert_eq!(kept.candidate.rhs, plain[0].candidate.rhs);
        }
    }
}

/// A scan of a packed set finds the same first rule as a scan of the plain
/// set, on searched rays: same result, or the same miss or error.
#[test]
fn packed_sets_scan_like_plain_sets() {
    let sources = setup();
    let solver = SectorSolver::new(&sources, sector(), SectorConfig::default()).unwrap();
    let (mut applied, mut missed) = (0, 0);
    for seed in [
        [-3, 2, 0, 0, 2, 0, 2, 0, 0],
        [-1, 1, 0, 0, 3, 0, 2, 0, 0],
        [0, 2, 0, -1, 2, 0, 2, 0, 0],
    ] {
        let ray = Bank::ray_of(&solver, seed);
        let (searched, _) = memo::solve_domains_checked(
            &solver,
            vec![CoordinateCase::new(ray).unwrap().into()],
            SectorSolveOptions {
                symbolic: SearchOptions {
                    max_depth: Some(3),
                    ..Default::default()
                },
                numerical_depth: 3,
                max_symbolic_cases: Some(32),
                ..Default::default()
            },
        );
        let rules = searched.unwrap().rules;
        let plain: RuleSet<9> = rules.iter().map(copy).collect::<Vec<_>>().into();
        let packed = RuleSet::pack(rules.iter().map(copy).collect());
        assert!(packed.is_packed() && !plain.is_packed());
        // The position of the first applying rule, rule by rule.
        let first = |set: &RuleSet<9>, target| {
            set.iter()
                .position(|rule| matches!(apply(rule, target, &sources, &solver), Ok(Some(_)) | Err(_)))
        };
        for active in 0..125 {
            let a = |k: i16| 1 + (active / 5i16.pow(k as u32)) % 5;
            let mut target = seed;
            (target[1], target[4], target[6]) = (a(0), a(1), a(2));
            assert_eq!(first(&plain, target), first(&packed, target));
            match (
                apply_first(&plain, target, &sources, &solver),
                apply_first(&packed, target, &sources, &solver),
            ) {
                (Ok(Some(a)), Ok(Some(b))) => {
                    assert_eq!(a.terms, b.terms);
                    assert_eq!(a.conditions, b.conditions);
                    applied += 1;
                }
                (Ok(None), Ok(None)) => missed += 1,
                (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
                _ => panic!("plain and packed scans differ at {target:?}"),
            }
        }
    }
    assert!(applied > 50, "applied {applied}, missed {missed}");
}

/// The lazy-ray demand table: a ray counts as wanted by several targets once
/// a second, different target is recorded on it, and stays so.
#[test]
fn ray_demand_counts_a_second_distinct_target() {
    let mut demand = BTreeMap::new();
    let ray = [Some(1i16), None];
    assert!(!note_demand_in(&mut demand, ray, [1, 1]));
    assert!(!note_demand_in(&mut demand, ray, [1, 1]));
    assert!(note_demand_in(&mut demand, ray, [1, 2]));
    assert!(note_demand_in(&mut demand, ray, [1, 1]));
    assert!(!note_demand_in(&mut demand, [None, Some(2)], [1, 2]));
}
