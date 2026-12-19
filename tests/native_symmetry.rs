use std::collections::{BTreeMap, BTreeSet};
use std::sync::{
    Arc,
    atomic::{AtomicUsize, Ordering},
};
use symbolica::prelude::*;
use symbolica_amflow::*;

#[test]
fn verified_routing_runs_through_native_reduction_and_isolates_restarts() {
    let family = IntegralFamily {
        name: "native_symmetry_equal_mass_bubble".into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        external_gram: vec![vec![Atom::num(-2)]],
        propagators: vec![
            Propagator {
                constant: Atom::num(-1),
                scalar_products: vec![Atom::num(1), Atom::new()],
            },
            Propagator {
                constant: Atom::num(-3),
                scalar_products: vec![Atom::num(1), Atom::num(2)],
            },
        ],
        physical_propagators: 2,
        epsilon: symbol!("native_symmetry_bubble_eps"),
        dimension: 4,
    };
    let eta = symbol!("native_symmetry_bubble_eta");
    let (deformed, _) = family.deform(eta, &MassMode::All).unwrap();
    let epsilon = Rational::from((1, 10));
    let targets = [Integral(vec![2, 0]), Integral(vec![0, 2])];
    let directory = std::env::temp_dir().join(format!(
        "amflow-native-symmetry-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let baseline = RustRedBackend {
        checkpoints: Some(directory.clone()),
        ..Default::default()
    };
    let symmetric = RustRedBackend {
        symmetry_rules: true,
        ..baseline.clone()
    };
    assert_eq!(
        symmetric.identity(),
        baseline.identity().replacen(
            ":raw-frontier-support-v1",
            ":raw-frontier-support-v1:symmetry-v1:sector-routes-v1",
            1,
        )
    );
    let expected = baseline
        .reduce_at_epsilon(&deformed, &targets, &epsilon, &RunContext::default())
        .unwrap();
    let cached_names = || {
        std::fs::read_dir(&directory)
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .filter(|name| {
                !name
                    .to_string_lossy()
                    .starts_with("native-stage-family-v1-")
            })
            .collect::<BTreeSet<_>>()
    };
    let before = cached_names();
    assert_eq!(before.len(), 1);
    let applied = Arc::new(AtomicUsize::new(0));
    let searched = Arc::new(AtomicUsize::new(0));
    let observed_applied = Arc::clone(&applied);
    let observed_searched = Arc::clone(&searched);
    let context = RunContext {
        progress: Some(Arc::new(move |event| match event {
            Progress::SymmetryReduction { applied, .. } => {
                observed_applied.fetch_add(applied, Ordering::Relaxed);
            }
            Progress::SectorReduction { integrals, .. } => {
                observed_searched.fetch_add(integrals, Ordering::Relaxed);
            }
            _ => {}
        })),
        ..Default::default()
    };
    let actual = symmetric
        .reduce_at_epsilon(&deformed, &targets, &epsilon, &context)
        .unwrap();
    assert!(applied.load(Ordering::Relaxed) > 0, "no routing rule used");
    assert!(
        searched.load(Ordering::Relaxed) > 0,
        "no concrete fallback used"
    );
    assert!(
        actual
            .nonzero_conditions
            .iter()
            .any(|c| !c.derivative(eta).is_zero())
    );
    for target in &targets {
        // The baseline keeps both translated tadpole masters. For equal
        // masses their exact shift l -> l-p identifies I(1,0) with I(0,1).
        let mut common_basis = BTreeMap::<Integral, Atom>::new();
        for (mut integral, coefficient) in expected.expand(target).unwrap() {
            if integral == Integral(vec![1, 0]) {
                integral = Integral(vec![0, 1]);
            }
            let entry = common_basis.entry(integral).or_default();
            *entry = (&*entry + coefficient).together().cancel();
        }
        let actual = actual.expand(target).unwrap();
        assert_eq!(
            actual.keys().collect::<Vec<_>>(),
            common_basis.keys().collect::<Vec<_>>()
        );
        for (integral, coefficient) in common_basis {
            assert!(
                (&actual[&integral] - coefficient)
                    .together()
                    .cancel()
                    .is_zero()
            );
        }
    }
    let after = cached_names();
    assert_eq!(
        after.len(),
        2,
        "symmetry and baseline shared a native checkpoint"
    );
    assert!(before.is_subset(&after));
    let applied_before_restart = applied.load(Ordering::Relaxed);
    let searched_before_restart = searched.load(Ordering::Relaxed);
    let resumed = symmetric
        .reduce_at_epsilon(&deformed, &targets, &epsilon, &context)
        .unwrap();
    assert_eq!(applied.load(Ordering::Relaxed), applied_before_restart);
    assert_eq!(searched.load(Ordering::Relaxed), searched_before_restart);
    for target in &targets {
        assert_eq!(
            resumed.expand(target).unwrap(),
            actual.expand(target).unwrap()
        );
    }
    std::fs::remove_dir_all(directory).unwrap();
}

/// The sunset with one massive line has a single nonzero sector, so no two
/// nonzero sectors share a line count and the sector census is not built.
/// The reduction equals the one without symmetry rules.
#[test]
fn a_single_nonzero_sector_per_line_count_skips_the_sector_census() {
    let line = |loops: &[i64], mass: i64| {
        Propagator::quadratic(loops, &[], Atom::num(mass), &[]).unwrap()
    };
    let family = IntegralFamily {
        name: "native_symmetry_one_mass_sunset".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![line(&[1, 0], -1), line(&[0, 1], 0), line(&[1, 1], 0)],
        physical_propagators: 3,
        epsilon: symbol!("native_symmetry_one_mass_sunset_eps"),
        dimension: 3,
    };
    let epsilon = Rational::from((1, 10));
    let targets = [Integral(vec![2, 1, 1]), Integral(vec![1, 2, 1])];
    let stages = Arc::new(std::sync::Mutex::new(Vec::new()));
    let observed = Arc::clone(&stages);
    let context = RunContext {
        progress: Some(Arc::new(move |event| {
            if let Progress::Stage { name } = event
                && name.starts_with("sector census")
            {
                observed.lock().unwrap().push(name);
            }
        })),
        ..Default::default()
    };
    let symmetric = RustRedBackend {
        symmetry_rules: true,
        ..Default::default()
    };
    let actual = symmetric
        .reduce_at_epsilon(&family, &targets, &epsilon, &context)
        .unwrap();
    let stages = stages.lock().unwrap().clone();
    assert!(!stages.is_empty());
    assert!(
        stages.iter().all(|name| name.starts_with("sector census skipped")),
        "{stages:?}"
    );
    let expected = RustRedBackend::default()
        .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
        .unwrap();
    for target in &targets {
        let (actual, expected) = (actual.expand(target).unwrap(), expected.expand(target).unwrap());
        assert_eq!(actual.keys().collect::<Vec<_>>(), expected.keys().collect::<Vec<_>>());
        for (integral, coefficient) in expected {
            assert!((&actual[&integral] - coefficient).together().cancel().is_zero());
        }
    }
}

/// Reduce `targets` once without symmetry rules and once with sector census
/// routes enabled, then express the extra unrouted masters through the routed
/// reduction and assert exact algebraic equality for every target and master.
fn assert_routed_reduction_matches_unrouted(
    family: &IntegralFamily,
    targets: &[Vec<i16>],
    expect_fewer_masters: bool,
) {
    let epsilon = Rational::from((3, 17));
    let targets = targets.iter().cloned().map(Integral).collect::<Vec<_>>();
    let stages = Arc::new(std::sync::Mutex::new(Vec::new()));
    let observed = Arc::clone(&stages);
    let context = RunContext {
        progress: Some(Arc::new(move |event| {
            if let Progress::Stage { name } = event
                && name.starts_with("sector census")
            {
                observed.lock().unwrap().push(name);
            }
        })),
        ..Default::default()
    };
    let routed_backend = RustRedBackend {
        symmetry_rules: true,
        ..Default::default()
    };
    let plain = RustRedBackend::default()
        .reduce_at_epsilon(family, &targets, &epsilon, &RunContext::default())
        .unwrap();
    let routed = routed_backend
        .reduce_at_epsilon(family, &targets, &epsilon, &context)
        .unwrap();
    let stages = stages.lock().unwrap().clone();
    assert!(
        stages
            .iter()
            .any(|name| name.starts_with("sector census:")),
        "{}: expected sector census to run, stages: {stages:?}",
        family.name
    );
    let mut plain_masters = BTreeSet::new();
    let mut routed_masters = BTreeSet::new();
    for t in &targets {
        plain_masters.extend(plain.expand(t).unwrap().into_keys());
        routed_masters.extend(routed.expand(t).unwrap().into_keys());
    }
    if expect_fewer_masters {
        assert!(
            routed_masters.len() < plain_masters.len(),
            "{}: expected census routes to merge masters ({} vs {})",
            family.name,
            routed_masters.len(),
            plain_masters.len()
        );
    }
    let extra = plain_masters
        .iter()
        .filter(|m| !routed_masters.contains(*m))
        .cloned()
        .collect::<Vec<_>>();
    let through = if extra.is_empty() {
        None
    } else {
        Some(
            routed_backend
                .reduce_at_epsilon(family, &extra, &epsilon, &RunContext::default())
                .unwrap(),
        )
    };
    for t in &targets {
        let mut composed = BTreeMap::<Integral, Atom>::new();
        for (m, c) in plain.expand(t).unwrap() {
            if routed_masters.contains(&m) {
                let e = composed.entry(m).or_insert_with(Atom::new);
                *e = &*e + &c;
            } else {
                for (n, d) in through.as_ref().unwrap().expand(&m).unwrap() {
                    let e = composed.entry(n).or_insert_with(Atom::new);
                    *e = &*e + &(&c * &d);
                }
            }
        }
        let direct = routed.expand(t).unwrap();
        let keys = composed
            .keys()
            .chain(direct.keys())
            .cloned()
            .collect::<BTreeSet<_>>();
        for k in keys {
            let a = composed.get(&k).cloned().unwrap_or_else(Atom::new);
            let b = direct.get(&k).cloned().unwrap_or_else(Atom::new);
            assert!(
                (&a - &b).together().cancel().is_zero(),
                "{}: target {t:?} master {k:?} disagreed between routed and unrouted reductions",
                family.name
            );
        }
    }
}

#[test]
fn sector_census_routes_match_unrouted_reduction_on_vacuum_families() {
    let line = |loops: &[i64], mass: i64| {
        Propagator::quadratic(loops, &[], Atom::num(mass), &[]).unwrap()
    };
    // 3-loop equal-mass banana with irreducible numerators.
    let banana = IntegralFamily {
        name: "census_exact_banana3".into(),
        loops: vec!["l1".into(), "l2".into(), "l3".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            line(&[1, 0, 0], -1),
            line(&[0, 1, 0], -1),
            line(&[0, 0, 1], -1),
            line(&[1, 1, 1], -1),
            line(&[1, 1, 0], 0),
            line(&[0, 1, 1], 0),
        ],
        physical_propagators: 4,
        epsilon: symbol!("census_exact_banana3_eps"),
        dimension: 4,
    };
    assert_routed_reduction_matches_unrouted(
        &banana,
        &[
            vec![1, 1, 1, 1, -1, 0],
            vec![2, 1, 1, 1, 0, -1],
            vec![1, 1, 1, 0, -1, -1],
            vec![1, 0, 2, 1, -2, 0],
            vec![0, 1, 1, 2, 0, -1],
        ],
        true,
    );

    // 3-loop tetrahedron with mixed masses and eta on one line.
    let tetra = IntegralFamily {
        name: "census_exact_k4_eta".into(),
        loops: vec!["l1".into(), "l2".into(), "l3".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            line(&[1, 0, 0], -1),
            line(&[0, 1, -1], -1),
            line(&[0, 1, 0], -2),
            line(&[1, 0, -1], -2),
            line(&[0, 0, 1], -1),
            line(&[-1, 1, 0], -1),
        ],
        physical_propagators: 6,
        epsilon: symbol!("census_exact_k4_eta_eps"),
        dimension: 4,
    };
    let (tetra_eta, _) = tetra
        .deform(symbol!("census_exact_k4_eta"), &MassMode::Propagators(vec![0]))
        .unwrap();
    assert_routed_reduction_matches_unrouted(
        &tetra_eta,
        &[
            vec![1, 1, 1, 1, 1, 1],
            vec![1, 1, 1, 1, 1, 0],
            vec![0, 1, 1, 1, 1, 1],
            vec![1, 1, 0, 1, 1, 1],
            vec![1, 1, 1, 1, 0, 1],
            vec![1, 1, 1, 0, 1, 1],
            vec![2, 1, 1, 1, 0, -1],
            vec![1, 1, 1, 1, -1, 1],
        ],
        true,
    );
}

#[test]
fn sector_census_routes_match_unrouted_reduction_with_external_momentum() {
    // 2-loop equal-mass sunrise with external momentum p (p^2 = -2):
    // non-cut family with external momentum, so the census runs alongside
    // automorphisms and routes equivalent subsectors.
    let gram = vec![vec![Atom::num(-2)]];
    let prop = |loops: &[i64], ext: &[i64], mass: i64| {
        Propagator::quadratic(loops, ext, Atom::num(mass), &gram).unwrap()
    };
    let sunrise = IntegralFamily {
        name: "census_exact_sunrise_ext".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec!["p".into()],
        external_gram: gram.clone(),
        propagators: vec![
            prop(&[1, 0], &[0], -1),
            prop(&[0, 1], &[0], -1),
            prop(&[1, 1], &[1], -1),
            prop(&[1, 0], &[1], 0),
            prop(&[0, 1], &[1], 0),
        ],
        physical_propagators: 3,
        epsilon: symbol!("census_exact_sunrise_ext_eps"),
        dimension: 4,
    };
    assert_routed_reduction_matches_unrouted(
        &sunrise,
        &[
            vec![1, 1, 1, 0, 0],
            vec![2, 1, 1, -1, 0],
            vec![1, 2, 1, 0, -1],
            vec![1, 1, 0, 0, 0],
            vec![1, 0, 1, 0, 0],
            vec![0, 1, 1, 0, 0],
        ],
        true,
    );
}
