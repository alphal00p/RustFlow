//! A bounded closure (`RustRedBackend::envelope`) reduces the targets exactly
//! as the closure does: on a small massive family, a five-loop banana, after
//! widening a box whose nonzero face holds a leaf of the targets' own sector,
//! without widening for a master inside the box, when the widened box would
//! exceed the equation bound, and when its box exceeds the bound and it is
//! declined, and with `masters` keeping the leaves inside its box as
//! masters.
use std::sync::{Arc, Mutex};
use symbolica::prelude::*;
use symbolica_amflow::*;

fn sunrise() -> IntegralFamily {
    let gram = vec![vec![Atom::num(7)]];
    let line = |loops: &[i64], external: &[i64], mass: i64| {
        Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
    };
    IntegralFamily {
        name: "native_envelope_sunrise".into(),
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
        epsilon: symbol!("native_envelope::eps"),
        dimension: 4,
    }
}

/// The equal-mass five-loop vacuum banana: lines k1..k5 and k1+...+k5, and
/// nine irreducible numerators k_i.k_j (i < j).
fn banana() -> IntegralFamily {
    let mut propagators = Vec::new();
    for i in 0..5 {
        let mut loops = [0i64; 5];
        loops[i] = 1;
        propagators.push(Propagator::quadratic(&loops, &[], Atom::num(-1), &[]).unwrap());
    }
    propagators.push(Propagator::quadratic(&[1, 1, 1, 1, 1], &[], Atom::num(-1), &[]).unwrap());
    for (i, j) in (0..5).flat_map(|i| (i + 1..5).map(move |j| (i, j))) {
        if (i, j) == (3, 4) {
            continue;
        }
        let mut loops = [0i64; 5];
        loops[i] = 1;
        loops[j] = 1;
        propagators.push(Propagator::quadratic(&loops, &[], Atom::new(), &[]).unwrap());
    }
    IntegralFamily {
        name: "native_envelope_banana".into(),
        loops: (1..=5).map(|i| format!("k{i}")).collect(),
        external: vec![],
        external_gram: vec![],
        propagators,
        physical_propagators: 6,
        epsilon: symbol!("native_envelope::banana_eps"),
        dimension: 2,
    }
}

fn staged() -> (RunContext, Arc<Mutex<Vec<String>>>) {
    let stages = Arc::new(Mutex::new(Vec::new()));
    let recorded = Arc::clone(&stages);
    let context = RunContext {
        progress: Some(Arc::new(move |event| {
            if let Progress::Stage { name } = event
                && name.starts_with("envelope")
            {
                recorded.lock().unwrap().push(name);
            }
        })),
        ..Default::default()
    };
    (context, stages)
}

/// Envelope calls keep their boxes in one process-wide store of 16 entries,
/// the least recently used going first. A test that asserts a later call
/// extends or reuses an earlier call's box runs alone (`exclusive`), so that
/// no other test's boxes push its own out between its calls; every other
/// test holds the store `shared`, beside one another.
static KEPT_STORE: std::sync::RwLock<()> = std::sync::RwLock::new(());

fn shared() -> std::sync::RwLockReadGuard<'static, ()> {
    KEPT_STORE.read().unwrap_or_else(std::sync::PoisonError::into_inner)
}

fn exclusive() -> std::sync::RwLockWriteGuard<'static, ()> {
    KEPT_STORE.write().unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// The envelope's reduction agrees with the closure's, and the stages it
/// reported. The closure at the default search depth can keep reducible
/// integrals among its leaves (the sunrise's `[4, 1, 1, 0, 0]`), so its
/// leaves are reduced through the envelope too: the closure's identities
/// composed with those reductions must equal the envelope's exactly. The
/// closure's leaves are the envelope's own wherever both are fully reduced.
/// Returns the stages and how many closure leaves the envelope reduced.
fn reduce_both(
    family: &IntegralFamily,
    targets: &[Integral],
    envelope: EnvelopeOptions,
) -> (Vec<String>, usize) {
    let epsilon = Rational::from((1, 10));
    let closure = RustRedBackend::default()
        .reduce_at_epsilon(family, targets, &epsilon, &RunContext::default())
        .unwrap();
    let mut requested = targets.to_vec();
    for target in targets {
        for leaf in closure.expand(target).unwrap().into_keys() {
            if !requested.contains(&leaf) {
                requested.push(leaf);
            }
        }
    }
    let (context, stages) = staged();
    let enveloped = RustRedBackend {
        envelope: Some(envelope),
        ..Default::default()
    };
    assert!(enveloped.identity().contains(":envelope-v1="));
    let actual = enveloped
        .reduce_at_epsilon(family, &requested, &epsilon, &context)
        .unwrap();
    let mut reduced_leaves = std::collections::BTreeSet::new();
    for target in targets {
        let direct = actual.expand(target).unwrap();
        let mut composed = std::collections::BTreeMap::<Integral, Atom>::new();
        for (leaf, coefficient) in closure.expand(target).unwrap() {
            let through = actual.expand(&leaf).unwrap();
            if through.len() != 1 || !through.contains_key(&leaf) {
                reduced_leaves.insert(leaf.clone());
            }
            for (master, c) in through {
                let term = &coefficient * c;
                let slot = composed.entry(master).or_insert_with(Atom::new);
                *slot = (&*slot + term).together().cancel();
            }
        }
        composed.retain(|_, c| !c.is_zero());
        assert_eq!(
            direct.keys().collect::<Vec<_>>(),
            composed.keys().collect::<Vec<_>>(),
            "{target:?}"
        );
        for (master, coefficient) in &direct {
            assert!(
                (coefficient - &composed[master]).together().cancel().is_zero(),
                "{target:?} -> {master:?}"
            );
        }
    }
    (stages.lock().unwrap().clone(), reduced_leaves.len())
}

fn solved(stages: &[String]) -> usize {
    stages
        .iter()
        .filter(|s| s.starts_with("envelope dots") && !s.contains(" 0 rules"))
        .count()
}

#[test]
fn a_bounded_closure_reduces_a_massive_sunrise_like_the_closure() {
    let _kept = shared();
    let targets = [
        Integral(vec![2, 2, 1, 0, 0]),
        Integral(vec![1, 1, 1, -2, 0]),
        Integral(vec![2, 1, 1, -1, -1]),
    ];
    let (stages, reduced) = reduce_both(&sunrise(), &targets, EnvelopeOptions::default());
    assert_eq!(solved(&stages), 1, "{stages:?}");
    assert!(!stages.iter().any(|s| s.contains("declined")), "{stages:?}");
    // The closure keeps [4, 1, 1, 0, 0], which the envelope reduces.
    assert_eq!(reduced, 1);
}

#[test]
fn a_bounded_closure_reduces_a_five_loop_banana_like_the_closure() {
    let _kept = shared();
    // The closure at the default depth keeps [2, 2, 1, 1, 1, 1] itself as a
    // leaf; the envelope reduces it onto the banana's masters.
    let mut raised = vec![1i16; 6];
    raised.extend([0; 9]);
    raised[0] = 2;
    raised[1] = 2;
    let mut numerator = vec![1i16; 6];
    numerator.extend([0; 9]);
    numerator[6] = -1;
    let (stages, reduced) = reduce_both(
        &banana(),
        &[Integral(raised), Integral(numerator)],
        EnvelopeOptions::default(),
    );
    assert_eq!(solved(&stages), 1, "{stages:?}");
    assert!(reduced >= 1);
}

#[test]
fn a_leaf_on_the_box_boundary_widens_the_envelope_once() {
    let _kept = shared();
    let targets = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -1, 0])];
    // dots <= 1, rank <= 1: the sunrise's dotted top-sector masters lie on
    // the boundary; one more dot clears them.
    let options = EnvelopeOptions {
        dots: 0,
        rank: 0,
        widenings: 1,
        ..Default::default()
    };
    let (stages, _) = reduce_both(&sunrise(), &targets, options);
    assert!(
        stages.iter().any(|s| s.starts_with("envelope widened from dots <= 1, rank <= 1")),
        "{stages:?}"
    );
    assert!(
        stages.iter().any(|s| s.starts_with("envelope dots <= 2, rank <= 1")),
        "{stages:?}"
    );
}

#[test]
fn a_box_above_the_equation_bound_is_declined_and_the_closure_reduces() {
    let _kept = shared();
    let targets = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -1, 0])];
    let options = EnvelopeOptions {
        max_equations: 10,
        ..Default::default()
    };
    let (stages, _) = reduce_both(&sunrise(), &targets, options);
    assert_eq!(solved(&stages), 0, "{stages:?}");
    assert!(
        stages
            .iter()
            .any(|s| s.starts_with("envelope declined") && s.contains("max_equations = 10")),
        "{stages:?}"
    );
}

#[test]
fn a_master_inside_the_box_does_not_widen_it() {
    let _kept = shared();
    // dots <= 1, rank <= 0: the corner [1, 1, 1, 0, 0] is a leaf, but it lies
    // on no nonzero face of the box and nothing lies outside it.
    let options = EnvelopeOptions {
        dots: 1,
        rank: 0,
        widenings: 1,
        ..Default::default()
    };
    let (stages, _) = reduce_both(&sunrise(), &[Integral(vec![1, 1, 1, 0, 0])], options);
    assert!(!stages.iter().any(|s| s.starts_with("envelope widened")), "{stages:?}");
    assert!(
        stages.iter().any(|s| s.starts_with("envelope dots <= 1, rank <= 0")),
        "{stages:?}"
    );
}

#[test]
fn a_box_is_not_widened_above_the_equation_bound() {
    let _kept = shared();
    let targets = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -1, 0])];
    // The first box (288 equations) fits; the widened one (612) does not.
    let options = EnvelopeOptions {
        dots: 0,
        rank: 0,
        widenings: 1,
        max_equations: 300,
        ..Default::default()
    };
    let (stages, _) = reduce_both(&sunrise(), &targets, options);
    assert!(
        stages.iter().any(|s| s.starts_with(
            "envelope not widened from dots <= 1, rank <= 1: the next box has 612 equations, above max_equations = 300"
        )),
        "{stages:?}"
    );
    assert!(
        stages.iter().any(|s| s.starts_with("envelope dots <= 1, rank <= 1")),
        "{stages:?}"
    );
}

#[test]
fn leaves_inside_the_box_are_kept_as_masters_without_a_sector_search() {
    let _kept = shared();
    let targets = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -1, 0])];
    let options = EnvelopeOptions {
        dots: 1,
        rank: 1,
        masters: true,
        ..Default::default()
    };
    let (stages, _) = reduce_both(&sunrise(), &targets, options);
    // The targets have one dot and rank 1: the box is dots <= 2, rank <= 2,
    // checked against one more dot.
    assert!(
        stages
            .iter()
            .any(|s| s.starts_with("envelope: checking its") && s.contains("against dots <= 3, rank <= 2")),
        "{stages:?}"
    );
    assert!(stages.iter().any(|s| s.starts_with("envelope dots <= 3, rank <= 2")), "{stages:?}");
    assert!(
        stages
            .iter()
            .any(|s| s.starts_with("envelope: ") && s.contains("leaves inside its box kept as masters")),
        "{stages:?}"
    );
}

#[test]
fn symmetric_sunrise_with_symmetry_rules_bubbles_and_masters_is_exact() {
    let _kept = shared();
    let gram = vec![vec![Atom::num(7)]];
    let line = |loops: &[i64], external: &[i64], mass: i64| {
        Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
    };
    let family = IntegralFamily {
        name: "native_envelope_equal_sunrise".into(),
        loops: vec!["k1".into(), "k2".into()],
        external: vec!["p".into()],
        external_gram: gram.clone(),
        propagators: vec![
            line(&[1, 0], &[0], 1),
            line(&[0, 1], &[0], 1),
            line(&[1, 1], &[-1], 1),
            line(&[1, 0], &[1], 0),
            line(&[0, 1], &[1], 0),
        ],
        physical_propagators: 3,
        epsilon: symbol!("native_envelope::eq_eps"),
        dimension: 4,
    };
    let targets = [
        Integral(vec![2, 2, 1, 0, 0]),
        Integral(vec![1, 2, 2, -1, 0]),
        Integral(vec![2, 1, 2, 0, -1]),
        Integral(vec![1, 1, 2, -2, 0]),
    ];
    let epsilon = Rational::from((1, 10));
    for symmetry_rules in [false, true] {
        let base = RustRedBackend {
            symmetry_rules,
            ..Default::default()
        };
        let closure = base
            .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
            .unwrap();
        let mut requested = targets.to_vec();
        for t in &targets {
            for leaf in closure.expand(t).unwrap().into_keys() {
                if !requested.contains(&leaf) {
                    requested.push(leaf);
                }
            }
        }
        for masters in [false, true] {
            for widenings in [0u8, 2] {
                let (context, stages) = staged();
                let backend = RustRedBackend {
                    envelope: Some(EnvelopeOptions {
                        dots: 0,
                        rank: 0,
                        widenings,
                        masters,
                        ..Default::default()
                    }),
                    ..base.clone()
                };
                let actual = backend
                    .reduce_at_epsilon(&family, &requested, &epsilon, &context)
                    .unwrap();
                let stages = stages.lock().unwrap().clone();
                assert!(!stages.iter().any(|s| s.contains("declined")), "{stages:?}");
                for target in &targets {
                    let direct = actual.expand(target).unwrap();
                    let mut composed = std::collections::BTreeMap::<Integral, Atom>::new();
                    for (leaf, coefficient) in closure.expand(target).unwrap() {
                        for (master, c) in actual.expand(&leaf).unwrap() {
                            let term = &coefficient * c;
                            let slot = composed.entry(master).or_insert_with(Atom::new);
                            *slot = (&*slot + term).together().cancel();
                        }
                    }
                    composed.retain(|_, c| !c.is_zero());
                    assert_eq!(
                        direct.keys().collect::<Vec<_>>(),
                        composed.keys().collect::<Vec<_>>(),
                        "sym={symmetry_rules} masters={masters} widenings={widenings} {target:?}"
                    );
                    for (master, coefficient) in &direct {
                        assert!(
                            (coefficient - &composed[master])
                                .together()
                                .cancel()
                                .is_zero(),
                            "{target:?} -> {master:?}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn zero_and_nonzero_targets_and_masters_bound_are_handled_cleanly() {
    let _kept = shared();
    let family = sunrise();
    let mixed = [
        Integral(vec![1, 0, 0, 0, 0]),
        Integral(vec![0, 0, 0, -1, 0]),
        Integral(vec![2, 1, 1, 0, 0]),
    ];
    let (stages, _) = reduce_both(&family, &mixed, EnvelopeOptions::default());
    assert!(stages.iter().any(|s| s.starts_with("envelope dots")), "{stages:?}");
    let zeros = [Integral(vec![1, 0, 0, 0, 0]), Integral(vec![0, 0, 0, -1, 0])];
    let epsilon = Rational::from((1, 10));
    let actual = RustRedBackend {
        envelope: Some(EnvelopeOptions::default()),
        ..Default::default()
    }
    .reduce_at_epsilon(&family, &zeros, &epsilon, &RunContext::default())
    .unwrap();
    for z in &zeros {
        assert!(actual.expand(z).unwrap().is_empty());
    }
    let targets = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -1, 0])];
    let options = EnvelopeOptions {
        dots: 1,
        rank: 0,
        masters: true,
        max_equations: 700,
        ..Default::default()
    };
    let (stages, _) = reduce_both(&family, &targets, options);
    assert!(
        stages.iter().any(|s| s.starts_with("envelope keeps no masters")),
        "{stages:?}"
    );
    assert!(
        !stages.iter().any(|s| s.contains("kept as masters")),
        "{stages:?}"
    );
}

#[test]
fn envelope_checkpoints_and_identities_are_isolated_from_closure_and_bounds() {
    let _kept = shared();
    let family = sunrise();
    let targets = vec![
        Integral(vec![2, 2, 1, 0, 0]),
        Integral(vec![1, 1, 1, -2, 0]),
        Integral(vec![2, 1, 1, -1, -1]),
    ];
    let epsilon = Rational::from((1, 10));
    let a = RustRedBackend {
        envelope: Some(EnvelopeOptions {
            max_equations: 300,
            ..Default::default()
        }),
        ..Default::default()
    };
    let b = RustRedBackend {
        envelope: Some(EnvelopeOptions {
            max_equations: 600,
            ..Default::default()
        }),
        ..Default::default()
    };
    assert_ne!(a.identity(), b.identity());

    let directory = std::env::temp_dir().join(format!(
        "amflow-native-envelope-ckpt-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = std::fs::remove_dir_all(&directory);
    std::fs::create_dir_all(&directory).unwrap();
    let fresh = RustRedBackend::default()
        .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
        .unwrap();
    let enveloped = RustRedBackend {
        envelope: Some(EnvelopeOptions {
            masters: true,
            ..Default::default()
        }),
        checkpoints: Some(directory.clone()),
        checkpoint_interval: std::time::Duration::ZERO,
        ..Default::default()
    };
    let first = enveloped
        .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
        .unwrap();
    let files_after_envelope = std::fs::read_dir(&directory)
        .unwrap()
        .map(|e| e.unwrap().file_name())
        .collect::<std::collections::BTreeSet<_>>();
    let closure_after = RustRedBackend {
        checkpoints: Some(directory.clone()),
        checkpoint_interval: std::time::Duration::ZERO,
        ..Default::default()
    }
    .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
    .unwrap();
    let files_after_closure = std::fs::read_dir(&directory)
        .unwrap()
        .map(|e| e.unwrap().file_name())
        .collect::<std::collections::BTreeSet<_>>();
    let _ = std::fs::remove_dir_all(&directory);

    let leaves = |r: &symbolica_amflow::reduction::Reduction| {
        targets
            .iter()
            .flat_map(|t| r.expand(t).unwrap().into_keys())
            .collect::<std::collections::BTreeSet<_>>()
    };
    assert_eq!(leaves(&closure_after), leaves(&fresh));
    assert_ne!(leaves(&first), leaves(&fresh));
    assert!(files_after_closure.len() > files_after_envelope.len());
}

/// The massive sunrise with its third mass `mass`: a family no other test
/// uses when `mass` is not 3, so boxes kept between calls are this test's.
fn sunrise_with(mass: i64) -> IntegralFamily {
    let mut family = sunrise();
    let gram = vec![vec![Atom::num(7)]];
    family.propagators[2] = Propagator::quadratic(&[1, 1], &[-1], Atom::num(mass), &gram).unwrap();
    family.name = format!("native_envelope_sunrise_{mass}");
    family
}

/// The masters each target reduces onto, with their exact coefficients.
fn reductions(
    family: &IntegralFamily,
    targets: &[Integral],
    envelope: EnvelopeOptions,
) -> (Vec<std::collections::BTreeMap<Integral, Atom>>, Vec<String>) {
    let (context, stages) = staged();
    let actual = RustRedBackend {
        envelope: Some(envelope),
        ..Default::default()
    }
    .reduce_at_epsilon(family, targets, &Rational::from((1, 10)), &context)
    .unwrap();
    let out = targets.iter().map(|t| actual.expand(t).unwrap().into_iter().collect()).collect();
    (out, stages.lock().unwrap().clone())
}

#[test]
fn per_sector_boxes_reduce_like_the_closure() {
    let _kept = shared();
    let targets = [
        Integral(vec![2, 2, 1, 0, 0]),
        Integral(vec![1, 1, 1, -2, 0]),
        Integral(vec![2, 1, 1, -1, -1]),
    ];
    for masters in [false, true] {
        let options = EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings: 4,
            masters,
            per_sector: true,
            ..Default::default()
        };
        let (stages, _) = reduce_both(&sunrise(), &targets, options);
        assert!(!stages.iter().any(|s| s.contains("declined")), "{stages:?}");
        assert!(stages.iter().any(|s| s.starts_with("envelope dots") && s.contains("per sector")), "{stages:?}");
    }
    // As in the five-loop banana test: the numerator target puts rank 1 in
    // the box, without which the dotted target is irreducible there.
    let mut raised = vec![1i16; 6];
    raised.extend([0; 9]);
    raised[0] = 2;
    raised[1] = 2;
    let mut numerator = vec![1i16; 6];
    numerator.extend([0; 9]);
    numerator[6] = -1;
    let options = EnvelopeOptions {
        per_sector: true,
        masters: true,
        ..Default::default()
    };
    let (stages, reduced) = reduce_both(&banana(), &[Integral(raised), Integral(numerator)], options);
    assert_eq!(solved(&stages), 1, "{stages:?}");
    assert!(reduced >= 1);
}

#[test]
fn a_per_sector_box_widens_only_the_sectors_of_its_leaves() {
    let _kept = shared();
    let targets = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -1, 0])];
    let options = EnvelopeOptions {
        dots: 0,
        rank: 0,
        widenings: 4,
        per_sector: true,
        ..Default::default()
    };
    let (stages, _) = reduce_both(&sunrise_with(5), &targets, options);
    let widened: Vec<&String> = stages.iter().filter(|s| s.starts_with("envelope widened")).collect();
    assert!(!widened.is_empty(), "{stages:?}");
    // Every widening grows some sectors only, and each later box adds only
    // its new seeds' rows.
    assert!(widened.iter().all(|s| s.contains("sectors grow)")), "{stages:?}");
    let last = stages.iter().rfind(|s| s.starts_with("envelope dots")).unwrap();
    assert!(last.contains(" 0 outside the box, 0 on its face"), "{last}");
}

/// The per-sector `masters` check keeps the global check's masters with the
/// same exact reductions on ranked families (`sunrise_with(11)`) and on the
/// pure-scalar (`rank == 0`) five-loop banana, where its rank-1 check (D4b),
/// eliminated in the rank-first order (E1), keeps the scalar master that the
/// solvers' order trades for a rank-1 integral outside the box (D5b).
#[test]
fn per_sector_master_checks_keep_the_global_checks_masters() {
    let _kept = shared();
    let sunrise_targets = vec![
        Integral(vec![2, 2, 1, 0, 0]),
        Integral(vec![1, 2, 1, -1, 0]),
        Integral(vec![0, 2, 1, 0, 0]),
        Integral(vec![2, 0, 1, -1, 0]),
    ];
    let global = EnvelopeOptions {
        masters: true,
        ..Default::default()
    };
    let per_sector = EnvelopeOptions {
        per_sector: true,
        ..global.clone()
    };
    let (a, a_stages) = reductions(&sunrise_with(11), &sunrise_targets, global.clone());
    let (b, b_stages) = reductions(&sunrise_with(11), &sunrise_targets, per_sector.clone());
    assert!(a_stages.iter().any(|s| s.contains("kept as masters")), "{a_stages:?}");
    assert!(b_stages.iter().any(|s| s.contains("kept as masters")), "{b_stages:?}");
    for ((target, a), b) in sunrise_targets.iter().zip(&a).zip(&b) {
        assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{target:?}");
        for (master, c) in a {
            assert!((c - &b[master]).together().cancel().is_zero(), "{target:?} -> {master:?}");
        }
    }

    // Pure-scalar five-loop banana targets (`rank == 0`): the global check
    // (`rank == 0`) keeps `[2, 2, 1, 1, 1, 1]` as a master. `per_sector`'s
    // rank-1 check (D4b) would reduce it, in the solvers' order, only onto
    // the rank-1 integral `[1, 1, 1, 1, 1, 1, -1, ...]` outside the box: a
    // change of basis (D5b). In the rank-first order (E1) its rank-1 rows
    // reduce it onto no scalar integral, so it stays a master and the check
    // is taken. Both checks keep the same masters with the same reductions,
    // which match the closure.
    let mut raised = vec![1i16; 6];
    raised.extend([0; 9]);
    raised[0] = 2;
    raised[1] = 2;
    let mut subsector = raised.clone();
    subsector[5] = 0;
    let banana_targets = vec![Integral(raised), Integral(subsector)];
    let (global_out, global_stages) = reductions(&banana(), &banana_targets, global);
    assert!(global_stages.iter().any(|s| s.contains("kept as masters")), "{global_stages:?}");
    assert_eq!(global_out[0].keys().collect::<Vec<_>>(), vec![&banana_targets[0]]);
    let (ps_out, ps_stages) = reductions(&banana(), &banana_targets, per_sector.clone());
    assert!(
        ps_stages
            .iter()
            .any(|s| s.contains("rank-1 check: ") && s.contains("; rank-first: ") && s.contains("), taken")),
        "{ps_stages:?}"
    );
    assert!(ps_stages.iter().any(|s| s.contains("kept as masters")), "{ps_stages:?}");
    for ((target, a), b) in banana_targets.iter().zip(&global_out).zip(&ps_out) {
        assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{target:?}");
        for (master, c) in a {
            assert!((c - &b[master]).together().cancel().is_zero(), "{target:?} -> {master:?}");
        }
    }
    let (_, reduced) = reduce_both(&banana(), &banana_targets, per_sector);
    assert_eq!(reduced, 0);
}

/// A derivative round (the same family, targets with one more dot) extends
/// the box an earlier call kept, eliminating only the new seeds' rows, and
/// reduces exactly as the closure does; a smaller round starts afresh; the
/// same box again is reused.
#[test]
fn a_later_round_extends_or_reuses_the_box_of_an_earlier_call() {
    let _kept = exclusive();
    let family = sunrise_with(13);
    let first = [Integral(vec![1, 1, 1, 0, 0]), Integral(vec![2, 1, 1, 0, 0])];
    let second = [Integral(vec![3, 1, 1, 0, 0]), Integral(vec![2, 2, 1, -1, 0])];
    let options = EnvelopeOptions {
        rank: 1,
        per_sector: true,
        ..Default::default()
    };
    let (stages, _) = reduce_both(&family, &first, options.clone());
    assert!(!stages.iter().any(|s| s.starts_with("envelope: extending")), "{stages:?}");
    let (stages, _) = reduce_both(&family, &second, options.clone());
    assert!(stages.iter().any(|s| s.starts_with("envelope: extending a box kept")), "{stages:?}");
    assert!(!stages.iter().any(|s| s.contains("declined")), "{stages:?}");
    // A box of a higher rank bound than a call's own is not extended: it
    // would raise the call's rank bound, and its seeds at every dot.
    let (stages, _) = reduce_both(&family, &first, options);
    assert!(!stages.iter().any(|s| s.starts_with("envelope: extending")), "{stages:?}");
    // Without `per_sector`, only the very same box is reused, as it is.
    let family = sunrise_with(17);
    let options = EnvelopeOptions::default();
    let (one, _) = reductions(&family, &first, options.clone());
    let (two, stages) = reductions(&family, &first, options);
    assert!(stages.iter().any(|s| s.starts_with("envelope: reusing the box")), "{stages:?}");
    assert_eq!(one, two);
}

/// The most dots and rank of the boxes a call's envelope summaries report
/// (`envelope dots <= D, rank <= R ...`).
fn summary_bounds(stages: &[String]) -> (usize, usize) {
    let number = |s: &str, prefix: &str| -> usize {
        let rest = &s[s.find(prefix).unwrap() + prefix.len()..];
        rest.split(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap()
    };
    let summaries: Vec<&String> = stages.iter().filter(|s| s.starts_with("envelope dots <= ")).collect();
    assert!(!summaries.is_empty(), "{stages:?}");
    summaries.iter().fold((0, 0), |(d, r), s| (d.max(number(s, "dots <= ")), r.max(number(s, "rank <= "))))
}

/// Review E1 (E3): a smaller call extends the box a larger call kept when
/// that box holds the same rank bound and at most two more dots
/// (`kept::RAISED_DOTS`): `D0471`'s 157-target call eliminated afresh for
/// 168 s because a 101-target call had kept a box with more dots. Five
/// alternating `per_sector` + `masters` calls never creep: no box after the
/// larger call's holds more dots, every box has rank 0, and the masters
/// checks' rank-first states are kept and extended as well. Every call
/// reduces as the closure.
#[test]
fn alternating_calls_extend_larger_kept_boxes_without_creeping() {
    let _kept = exclusive();
    let family = sunrise_with(23);
    let small = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 2, 0, 0])];
    let large = [Integral(vec![3, 2, 1, 0, 0]), Integral(vec![2, 2, 2, 0, 0])];
    let options = EnvelopeOptions {
        dots: 0,
        rank: 0,
        masters: true,
        per_sector: true,
        ..Default::default()
    };
    let mut calls = Vec::new();
    for targets in [&small[..], &large, &small, &large, &small] {
        let (stages, _) = reduce_both(&family, targets, options.clone());
        assert!(!stages.iter().any(|s| s.contains("declined")), "{stages:?}");
        let extended = stages.iter().any(|s| s.starts_with("envelope: extending a box kept"));
        let rank_first = stages.iter().any(|s| s.contains("extending a rank-first state kept"));
        calls.push((summary_bounds(&stages), extended, rank_first, stages));
    }
    let larger = calls[1].0 .0;
    assert!(calls[0].0 .0 < larger, "{:?}", calls.iter().map(|c| c.0).collect::<Vec<_>>());
    for (index, ((dots, rank), extended, _, stages)) in calls.iter().enumerate() {
        assert_eq!(*rank, 0, "call {index}: {stages:?}");
        if index >= 1 {
            assert!(*extended, "call {index} extends the kept box: {stages:?}");
            assert!(*dots <= larger, "call {index} crept to {dots} dots: {stages:?}");
        }
    }
    assert!(calls.iter().any(|c| c.2), "no rank-first state was extended: {:?}", calls.iter().map(|c| &c.3).collect::<Vec<_>>());
}

// ---------------------------------------------------------------------------
// Review W: kept-box key completeness.

fn review_w_digest(reduction: &symbolica_amflow::reduction::Reduction) -> String {
    let mut s = String::new();
    for (target, rhs) in &reduction.rules {
        s.push_str(&format!("{target:?}->{rhs:?}\n"));
    }
    format!("{} rules, {:x}", reduction.rules.len(), {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        s.hash(&mut h);
        h.finish()
    })
}

fn review_w_run(family: &IntegralFamily, targets: &[Integral], bubble: bool, envelope: EnvelopeOptions) -> (String, Vec<String>, symbolica_amflow::reduction::Reduction) {
    let (context, stages) = staged();
    let backend = RustRedBackend {
        envelope: Some(envelope),
        bubble_subloops: bubble,
        ..Default::default()
    };
    let actual = backend.reduce_at_epsilon(family, targets, &Rational::from((1, 10)), &context).unwrap();
    (review_w_digest(&actual), stages.lock().unwrap().clone(), actual)
}

fn review_w_targets_sunrise() -> Vec<Integral> {
    vec![Integral(vec![2, 2, 1, 0, 0]), Integral(vec![1, 2, 1, -1, 0]), Integral(vec![2, 1, 1, -1, -1])]
}

fn review_w_targets_banana() -> Vec<Integral> {
    let mut raised = vec![1i16; 6];
    raised.extend([0; 9]);
    raised[0] = 2;
    raised[1] = 2;
    let mut numerator = vec![1i16; 6];
    numerator.extend([0; 9]);
    numerator[6] = -1;
    vec![Integral(raised), Integral(numerator)]
}

/// Run alone in a fresh process: the bubble-off reduction from scratch.
#[test]
#[ignore = "review W: run alone"]
fn review_w_fresh_bubble_off() {
    let _kept = exclusive();
    for (name, family, targets) in [("sunrise", sunrise_with(23), review_w_targets_sunrise()), ("banana", banana(), review_w_targets_banana())] {
        let (digest, stages, _) = review_w_run(&family, &targets, false, EnvelopeOptions::default());
        eprintln!("REVIEWW fresh-off {name}: {digest}; reused={}", stages.iter().any(|s| s.contains("reusing the box")));
    }
}

/// Run alone in a fresh process: bubble-on first, then bubble-off in the same
/// process. If the kept-box key lacks the sector orders, the second call
/// reuses the first call's box (eliminated in the bubble-permuted order).
#[test]
#[ignore = "review W: run alone"]
fn review_w_bubble_on_then_off() {
    let _kept = exclusive();
    for (name, family, targets) in [("sunrise", sunrise_with(23), review_w_targets_sunrise()), ("banana", banana(), review_w_targets_banana())] {
        let (on, _, _) = review_w_run(&family, &targets, true, EnvelopeOptions::default());
        let (digest, stages, _) = review_w_run(&family, &targets, false, EnvelopeOptions::default());
        eprintln!("REVIEWW on {name}: {on}");
        eprintln!("REVIEWW off-after-on {name}: {digest}; reused={}", stages.iter().any(|s| s.contains("reusing the box")));
    }
}

/// Two loops with a massless one-loop bubble (k1, k1 + k2) inserted in a
/// massive line: `Bubble::find` gives its sectors a tie permutation.
fn review_w_bubble_family() -> IntegralFamily {
    let gram = vec![vec![Atom::num(7)]];
    let line = |loops: &[i64], external: &[i64], mass: i64| {
        Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
    };
    IntegralFamily {
        name: "review_w_bubble".into(),
        loops: vec!["k1".into(), "k2".into()],
        external: vec!["p".into()],
        external_gram: gram.clone(),
        propagators: vec![
            line(&[1, 0], &[0], 0),
            line(&[1, 1], &[0], 0),
            line(&[0, 1], &[0], 1),
            line(&[0, 1], &[-1], 1),
            line(&[1, 0], &[-1], 0),
        ],
        physical_propagators: 4,
        epsilon: symbol!("review_w::bubble_eps"),
        dimension: 4,
    }
}

fn review_w_bubble_targets() -> Vec<Integral> {
    vec![Integral(vec![2, 1, 1, 1, 0]), Integral(vec![1, 1, 2, 1, -1]), Integral(vec![1, 2, 1, 2, 0])]
}

#[test]
#[ignore = "review W: run alone"]
fn review_w_bubble_family_fresh() {
    let _kept = exclusive();
    let f = review_w_bubble_family();
    for masters in [false, true] {
        for bubble in [false, true] {
            let options = EnvelopeOptions { masters, ..Default::default() };
            let (digest, stages, r) = review_w_run(&f, &review_w_bubble_targets(), bubble, options);
            eprintln!("REVIEWW fresh bubble={bubble} masters={masters}: {digest}; reused={}", stages.iter().any(|s| s.contains("reusing the box")));
            for (t, rhs) in &r.rules { eprintln!("REVIEWW   {t:?} -> {:?}", rhs.keys().collect::<Vec<_>>()); }
        }
    }
}

#[test]
#[ignore = "review W: run alone"]
fn review_w_bubble_family_on_then_off() {
    let _kept = exclusive();
    let f = review_w_bubble_family();
    for masters in [false, true] {
        let options = EnvelopeOptions { masters, ..Default::default() };
        let _ = review_w_run(&f, &review_w_bubble_targets(), true, options.clone());
        let (digest, stages, r) = review_w_run(&f, &review_w_bubble_targets(), false, options);
        eprintln!("REVIEWW off-after-on masters={masters}: {digest}; reused={}", stages.iter().any(|s| s.contains("reusing the box")));
        for (t, rhs) in &r.rules { eprintln!("REVIEWW   {t:?} -> {:?}", rhs.keys().collect::<Vec<_>>()); }
    }
}

/// The bubble family with the mass `mass` on its massive lines: a family no
/// other test uses when `mass` is not 1, so its kept boxes are one test's.
fn bubble_family_with(mass: i64) -> IntegralFamily {
    let mut family = review_w_bubble_family();
    let gram = vec![vec![Atom::num(7)]];
    family.propagators[2] = Propagator::quadratic(&[0, 1], &[0], Atom::num(mass), &gram).unwrap();
    family.propagators[3] = Propagator::quadratic(&[0, 1], &[-1], Atom::num(mass), &gram).unwrap();
    family.name = format!("native_envelope_bubble_{mass}");
    family
}

/// The paper's two-loop family (`benchmarks::paper_two_loop`) at `s`
/// instead of 30, with an auxiliary mass `eta`: the bubble permutation of its
/// five-line sector changes that sector's order (Review W's
/// `review_w_paper_bubble_permutation_changes_the_order`). Kept boxes are
/// keyed by the IBP rows' structure, not by symbol names, so only another `s`
/// gives another family's boxes.
fn paper_bubble_family(s: i64, eta: Symbol) -> IntegralFamily {
    let (s, t, m) = (Atom::num(s), Atom::num((-10, 3)), Atom::num(1));
    let a = s.clone() / Atom::num(2);
    let b = (&t - &m) / Atom::num(2);
    let c = (-&s - &t + &m) / Atom::num(2);
    let gram = vec![
        vec![Atom::new(), a.clone(), b.clone()],
        vec![a, Atom::new(), c.clone()],
        vec![b, c, m.clone()],
    ];
    let routing = [
        ([1, 0], [0, 0, 0], 0),
        ([1, 0], [1, 0, 0], 0),
        ([1, 0], [1, 1, 0], 0),
        ([0, 1], [0, 0, 0], 0),
        ([0, 1], [0, 0, 1], 1),
        ([0, 1], [-1, -1, 0], 0),
        ([1, 1], [0, 0, 0], 0),
        ([1, 0], [0, 0, -1], 0),
        ([0, 1], [1, 0, 0], 0),
    ];
    let family = IntegralFamily {
        name: "native_envelope_paper_tt".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec!["p1".into(), "p2".into(), "p3".into()],
        propagators: routing
            .iter()
            .map(|(l, e, m)| Propagator::quadratic(l, e, Atom::num(*m), &gram).unwrap())
            .collect(),
        external_gram: gram,
        physical_propagators: 7,
        epsilon: symbol!("native_envelope::paper_eps"),
        dimension: 4,
    };
    family.deform(eta, &MassMode::Auto).unwrap().0
}

/// Review W B1: a box kept from a call with `bubble_subloops` (sectors
/// ordered by their bubble permutations) is never reused, nor extended, by a
/// call without them, whose solvers order those sectors differently: the
/// call without them reuses and extends boxes exactly as often as the same
/// call on a fresh twin family (its own boxes of earlier native calls only);
/// a call with the same orders still reuses its box. Every reduction is the
/// closure's.
#[test]
fn a_box_kept_with_bubble_orders_is_not_reused_without_them() {
    let _kept = exclusive();
    let targets = vec![
        Integral(vec![0, 0, 2, 1, 1, 1, 1, 0, 0]),
        Integral(vec![0, 0, 1, 1, 1, 2, 1, 0, 0]),
        Integral(vec![0, 0, 1, 1, 1, 1, 1, -1, 0]),
    ];
    let epsilon = Rational::from((1, 10));
    let eta = symbol!("native_envelope::b1_eta");
    for (s, twin, per_sector) in [(41, 42, false), (43, 44, true)] {
        let family = paper_bubble_family(s, eta);
        let closure = RustRedBackend {
            bubble_subloops: false,
            ..Default::default()
        }
        .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
        .unwrap();
        let options = EnvelopeOptions {
            per_sector,
            ..Default::default()
        };
        let reused = |stages: &[String]| {
            stages
                .iter()
                .filter(|s| s.contains("reusing the box") || s.starts_with("envelope: extending a box kept"))
                .count()
        };
        let (_, fresh, _) = review_w_run(&paper_bubble_family(twin, eta), &targets, false, options.clone());
        let (_, on, _) = review_w_run(&family, &targets, true, options.clone());
        assert!(on.iter().any(|s| s.starts_with("envelope dots")), "{on:?}");
        let (_, off, actual) = review_w_run(&family, &targets, false, options.clone());
        assert_eq!(
            reused(&off),
            reused(&fresh),
            "per_sector={per_sector}: a bubble-ordered box was reused: {off:?} / fresh {fresh:?}"
        );
        assert!(!off.iter().any(|s| s.contains("declined")), "{off:?}");
        for target in &targets {
            let a = closure.expand(target).unwrap();
            let b = actual.expand(target).unwrap();
            assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{target:?}");
            for (master, c) in &a {
                assert!((c - &b[master]).together().cancel().is_zero(), "{target:?} -> {master:?}");
            }
        }
        // The same orders again: the default mode reuses the box as it is.
        if !per_sector {
            let (_, again, _) = review_w_run(&family, &targets, false, options);
            assert!(again.iter().any(|s| s.contains("reusing the box")), "{again:?}");
        }
    }
}

// ---------------------------------------------------------------------------
// Symmetry-routed `per_sector` boxes (B6).

/// The equal-mass sunrise: three lines of mass 1, so the census maps its
/// two-line sectors onto one another.
fn equal_sunrise(mass: i64) -> IntegralFamily {
    let gram = vec![vec![Atom::num(7)]];
    let line = |loops: &[i64], external: &[i64], mass: i64| {
        Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
    };
    IntegralFamily {
        name: format!("native_envelope_routed_sunrise_{mass}"),
        loops: vec!["k1".into(), "k2".into()],
        external: vec!["p".into()],
        external_gram: gram.clone(),
        propagators: vec![
            line(&[1, 0], &[0], mass),
            line(&[0, 1], &[0], mass),
            line(&[1, 1], &[-1], mass),
            line(&[1, 0], &[1], 0),
            line(&[0, 1], &[1], 0),
        ],
        physical_propagators: 3,
        epsilon: symbol!("native_envelope::routed_eps"),
        dimension: 4,
    }
}

/// The equal-mass three-loop tetrahedron (vacuum): lines k1, k2, k3,
/// k1 - k2, k2 - k3, k3 - k1, all of one mass; its sectors of equal line
/// count fall into a few classes of the tetrahedral symmetry.
fn tetrahedron(mass: i64) -> IntegralFamily {
    let lines: [[i64; 3]; 6] = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, -1, 0], [0, 1, -1], [-1, 0, 1]];
    IntegralFamily {
        name: format!("native_envelope_tetrahedron_{mass}"),
        loops: (1..=3).map(|i| format!("k{i}")).collect(),
        external: vec![],
        external_gram: vec![],
        propagators: lines
            .iter()
            .map(|l| Propagator::quadratic(l, &[], Atom::num(-mass), &[]).unwrap())
            .collect(),
        physical_propagators: 6,
        epsilon: symbol!("native_envelope::tetrahedron_eps"),
        dimension: 4,
    }
}

/// `backend` with `envelope` reduces `targets` exactly as `backend` without
/// one: every target's reduction equals the closure's composed with the
/// envelope run's reductions of the closure's leaves. Returns the stages.
fn assert_like_the_closure(
    family: &IntegralFamily,
    targets: &[Integral],
    backend: &RustRedBackend,
    envelope: EnvelopeOptions,
) -> Vec<String> {
    let epsilon = Rational::from((1, 10));
    let closure = backend
        .reduce_at_epsilon(family, targets, &epsilon, &RunContext::default())
        .unwrap();
    let mut requested = targets.to_vec();
    for t in targets {
        for leaf in closure.expand(t).unwrap().into_keys() {
            if !requested.contains(&leaf) {
                requested.push(leaf);
            }
        }
    }
    let (context, stages) = staged();
    let enveloped = RustRedBackend {
        envelope: Some(envelope),
        ..backend.clone()
    };
    let actual = enveloped
        .reduce_at_epsilon(family, &requested, &epsilon, &context)
        .unwrap();
    let stages = stages.lock().unwrap().clone();
    assert!(!stages.iter().any(|s| s.contains("declined")), "{stages:?}");
    for target in targets {
        let direct = actual.expand(target).unwrap();
        let mut composed = std::collections::BTreeMap::<Integral, Atom>::new();
        for (leaf, coefficient) in closure.expand(target).unwrap() {
            for (master, c) in actual.expand(&leaf).unwrap() {
                let term = &coefficient * c;
                let slot = composed.entry(master).or_insert_with(Atom::new);
                *slot = (&*slot + term).together().cancel();
            }
        }
        composed.retain(|_, c| !c.is_zero());
        assert_eq!(
            direct.keys().collect::<Vec<_>>(),
            composed.keys().collect::<Vec<_>>(),
            "{target:?}: {stages:?}"
        );
        for (master, coefficient) in &direct {
            assert!(
                (coefficient - &composed[master]).together().cancel().is_zero(),
                "{target:?} -> {master:?}"
            );
        }
    }
    stages
}

/// The seeds, seeded sectors and routed sectors of the last box a run's
/// stages report (`envelope dots ...: T targets, S seeds over M sectors`).
fn box_counts(stages: &[String]) -> (usize, usize, Option<usize>) {
    let line = stages.iter().rfind(|s| s.starts_with("envelope dots")).expect("a box");
    let number_before = |word: &str| -> usize {
        let at = line.find(word).unwrap_or_else(|| panic!("{word} in {line}"));
        line[..at].trim_end().rsplit(' ').next().unwrap().replace(',', "").parse().unwrap()
    };
    let seeds = number_before(" seeds over");
    let routed = line.contains("symmetry-routed").then(|| number_before(" routed, "));
    let sectors = if routed.is_some() { number_before(" of ") } else { number_before(" sectors,") };
    (seeds, sectors, routed)
}

/// Symmetry-routed `per_sector` boxes reduce exactly as the closure and as
/// the global envelope, on symmetric two-, three- and five-loop families and
/// with bubble permutations, while seeding far fewer sectors: routed
/// sectors seed no rows, their integrals are routed to their census
/// representatives by verified descending identities.
#[test]
fn symmetry_routed_boxes_reduce_like_the_closure_and_seed_only_representatives() {
    let _kept = shared();
    let mut banana_raised = vec![1i16; 6];
    banana_raised.extend([0; 9]);
    banana_raised[0] = 2;
    banana_raised[1] = 2;
    let mut banana_numerator = vec![1i16; 6];
    banana_numerator.extend([0; 9]);
    banana_numerator[6] = -1;
    let cases: Vec<(&str, IntegralFamily, Vec<Integral>, bool, EnvelopeOptions)> = vec![
        (
            "equal-mass sunrise",
            equal_sunrise(1),
            vec![
                Integral(vec![2, 2, 1, 0, 0]),
                Integral(vec![1, 2, 2, -1, 0]),
                Integral(vec![0, 2, 1, 0, 0]),
                Integral(vec![1, 0, 2, 0, -1]),
            ],
            false,
            EnvelopeOptions { dots: 0, rank: 0, widenings: 2, ..Default::default() },
        ),
        (
            "tetrahedron",
            tetrahedron(1),
            vec![
                Integral(vec![2, 1, 1, 1, 1, 1]),
                Integral(vec![1, 1, 1, 1, 1, 0]),
                Integral(vec![1, 1, 0, 2, 1, 1]),
            ],
            false,
            EnvelopeOptions::default(),
        ),
        (
            "five-loop banana",
            banana(),
            vec![Integral(banana_raised.clone()), Integral(banana_numerator.clone())],
            false,
            EnvelopeOptions::default(),
        ),
        (
            "equal-mass sunrise with bubble_subloops",
            equal_sunrise(2),
            vec![
                Integral(vec![2, 2, 1, 0, 0]),
                Integral(vec![1, 2, 2, -1, 0]),
                Integral(vec![0, 2, 1, 0, 0]),
            ],
            true,
            EnvelopeOptions { dots: 0, rank: 0, widenings: 2, ..Default::default() },
        ),
        (
            "five-loop banana with bubble_subloops",
            banana(),
            vec![Integral(banana_raised.clone()), Integral(banana_numerator.clone())],
            true,
            EnvelopeOptions::default(),
        ),
        (
            "bubble family with bubble_subloops",
            bubble_family_with(7),
            review_w_bubble_targets(),
            true,
            EnvelopeOptions::default(),
        ),
    ];
    for (name, family, targets, bubble, envelope) in cases {
        let backend = RustRedBackend {
            symmetry_rules: true,
            bubble_subloops: bubble,
            ..Default::default()
        };
        let routed = assert_like_the_closure(
            &family,
            &targets,
            &backend,
            EnvelopeOptions { per_sector: true, ..envelope.clone() },
        );
        let (routed_seeds, routed_sectors, routed_count) = box_counts(&routed);
        assert!(routed.iter().any(|s| s.starts_with("envelope: symmetry routing")), "{name}: {routed:?}");
        let global = assert_like_the_closure(&family, &targets, &backend, envelope.clone());
        assert!(!global.iter().any(|s| s.contains("symmetry")), "{name}: {global:?}");
        // The same box unrouted: per_sector without symmetry rules.
        let plain = assert_like_the_closure(
            &family,
            &targets,
            &RustRedBackend { symmetry_rules: false, ..backend.clone() },
            EnvelopeOptions { per_sector: true, ..envelope },
        );
        let (plain_seeds, plain_sectors, _) = box_counts(&plain);
        eprintln!(
            "B6 {name}: routed {routed_seeds} seeds over {routed_sectors} sectors ({routed_count:?} routed); unrouted {plain_seeds} seeds over {plain_sectors} sectors"
        );
        if name != "bubble family with bubble_subloops" {
            assert!(routed_count.unwrap() > 0, "{name}: {routed:?}");
            assert!(routed_seeds < plain_seeds, "{name}: {routed:?} / {plain:?}");
        }
    }
}

/// Boxes kept by symmetry-routed calls and by unrouted calls of one family
/// never meet: a call with symmetry rules never extends a box of a call
/// without them, nor the reverse; a routed call extends a routed box.
#[test]
fn routed_and_unrouted_kept_boxes_never_meet() {
    let _kept = exclusive();
    let options = EnvelopeOptions { rank: 1, per_sector: true, ..Default::default() };
    let first = [Integral(vec![1, 1, 1, 0, 0]), Integral(vec![2, 1, 1, 0, 0])];
    let second = [Integral(vec![3, 1, 1, 0, 0]), Integral(vec![2, 2, 1, -1, 0])];
    let extended = |stages: &[String]| stages.iter().any(|s| s.starts_with("envelope: extending a box kept"));
    let with = |symmetry_rules: bool| RustRedBackend { symmetry_rules, ..Default::default() };
    for (mass, order) in [(3, [true, false]), (5, [false, true])] {
        let family = equal_sunrise(mass);
        let one = assert_like_the_closure(&family, &first, &with(order[0]), options.clone());
        assert!(!extended(&one), "{one:?}");
        let two = assert_like_the_closure(&family, &second, &with(order[1]), options.clone());
        assert!(!extended(&two), "symmetry {:?}: {two:?}", order);
        // The same setting again extends its own kind's box.
        let three = assert_like_the_closure(&family, &second, &with(order[0]), options.clone());
        assert!(extended(&three), "{three:?}");
    }
}

// ---------------------------------------------------------------------------
// Review Z: the leaf-bounded per_sector `masters` check across kept boxes.

/// The masters (union of expansion keys) of `targets` under `backend` with
/// `envelope`, and the run's envelope stages.
fn review_z_masters(
    family: &IntegralFamily,
    targets: &[Integral],
    backend: &RustRedBackend,
    envelope: EnvelopeOptions,
) -> (std::collections::BTreeSet<Integral>, Vec<String>) {
    let (context, stages) = staged();
    let actual = RustRedBackend { envelope: Some(envelope), ..backend.clone() }
        .reduce_at_epsilon(family, targets, &Rational::from((1, 10)), &context)
        .unwrap();
    let masters = targets.iter().flat_map(|t| actual.expand(t).unwrap().into_keys()).collect();
    (masters, stages.lock().unwrap().clone())
}

/// Review Z: per_sector + `masters` (leaf-bounded check), routed and
/// unrouted. A first call keeps a box whose state holds the check's seeds
/// beyond the bounds it records; a derivative round (every target one dot
/// higher) extends it, and the first round again starts afresh. Every call
/// reduces exactly as the closure does, and the masters of the extended
/// derivative round equal those of the same round on a fresh twin family.
#[test]
fn review_z_leaf_bounded_masters_check_across_kept_boxes() {
    let _kept = exclusive();
    let options = EnvelopeOptions {
        dots: 0,
        rank: 1,
        widenings: 2,
        masters: true,
        per_sector: true,
        ..Default::default()
    };
    let first = [
        Integral(vec![1, 1, 1, 0, 0]),
        Integral(vec![2, 1, 1, -1, 0]),
        Integral(vec![0, 2, 1, 0, 0]),
    ];
    let derivative: Vec<Integral> = first
        .iter()
        .flat_map(|t| {
            (0..3).filter(|&a| t.0[a] > 0).map(move |a| {
                let mut p = t.0.clone();
                p[a] += 1;
                Integral(p)
            })
        })
        .collect();
    let extended = |stages: &[String]| stages.iter().any(|s| s.starts_with("envelope: extending a box kept"));
    let checking = |stages: &[String]| stages.iter().any(|s| s.starts_with("envelope: checking its"));
    for symmetry_rules in [true, false] {
        for (mass, twin) in [(19, 23), (29, 31)] {
            let backend = RustRedBackend { symmetry_rules, ..Default::default() };
            let one = assert_like_the_closure(&equal_sunrise(mass), &first, &backend, options.clone());
            eprintln!("REVIEWZ sym={symmetry_rules} call 1: {one:?}");
            let two = assert_like_the_closure(&equal_sunrise(mass), &derivative, &backend, options.clone());
            eprintln!("REVIEWZ sym={symmetry_rules} call 2: {two:?}");
            assert!(extended(&two), "{two:?}");
            let three = assert_like_the_closure(&equal_sunrise(mass), &first, &backend, options.clone());
            eprintln!("REVIEWZ sym={symmetry_rules} call 3: {three:?}");
            eprintln!(
                "REVIEWZ sym={symmetry_rules}: checks {} {} {}",
                checking(&one),
                checking(&two),
                checking(&three)
            );
            // The derivative round's masters, extended vs on a fresh twin
            // (a family no earlier call kept a box of).
            let (kept, kept_stages) = review_z_masters(&equal_sunrise(mass), &derivative, &backend, options.clone());
            let (fresh, fresh_stages) = review_z_masters(&equal_sunrise(twin), &derivative, &backend, options.clone());
            eprintln!("REVIEWZ sym={symmetry_rules}: kept-box masters {kept:?} / fresh masters {fresh:?}");
            assert!(!kept_stages.iter().any(|s| s.contains("declined")), "{kept_stages:?}");
            assert!(!fresh_stages.iter().any(|s| s.contains("declined")), "{fresh_stages:?}");
            assert_eq!(kept.len(), fresh.len(), "{kept:?} / {fresh:?}");
        }
    }
}

// ---------------------------------------------------------------------------
// D5b: the `per_sector` `masters` check's rank-1 seeds never leave its call.

/// [`banana`] with the mass term `mass` on its six lines: another family,
/// whose kept boxes are its own.
fn banana_with(mass: i64) -> IntegralFamily {
    let mut family = banana();
    for (index, propagator) in family.propagators.iter_mut().take(6).enumerate() {
        let loops = if index < 5 {
            let mut loops = [0i64; 5];
            loops[index] = 1;
            loops
        } else {
            [1; 5]
        };
        *propagator = Propagator::quadratic(&loops, &[], Atom::num(mass), &[]).unwrap();
    }
    family.name = format!("native_envelope_banana_{}", -mass);
    family
}

fn banana_integral(powers: &[i16]) -> Integral {
    let mut powers = powers.to_vec();
    powers.resize(15, 0);
    Integral(powers)
}

/// The pure-scalar five-loop banana through `per_sector` `masters` rounds as
/// a fit runs them (`dots: 0`, `widenings: 2`). The first round's rank-1
/// check (D4b) eliminates in the rank-first order (E1): its rank-1 rows
/// reduce `[2, 2, 1, 1, 1, 1]` onto no scalar integral (the solvers' order
/// would trade it for the unreduced rank-1 integral
/// `[1, 1, 1, 1, 1, 1, -1, ...]`, D5b), so the round keeps scalar masters;
/// the derivative round (those masters one dot up, requested alone) extends
/// the box it kept without widening it in rank and reduces onto scalar
/// masters only. Each round reduces exactly: the first as the closure, the
/// second as a fresh global box over its targets and masters.
#[test]
fn a_rank1_masters_check_leaks_no_rank_into_later_rounds() {
    let _kept = exclusive();
    let family = banana_with(-7);
    let options = EnvelopeOptions {
        dots: 0,
        rank: 0,
        widenings: 2,
        max_equations: 3_000_000,
        masters: true,
        per_sector: true,
        ..Default::default()
    };
    let scalar_box = |stages: &[String]| {
        stages
            .iter()
            .filter(|s| s.starts_with("envelope dots"))
            .all(|s| s.contains(", rank <= 0 "))
            && !stages.iter().any(|s| s.contains("rank <= 1"))
    };
    let scalar = |integral: &Integral| integral.0.iter().all(|&n| n >= 0);
    let first = [banana_integral(&[2, 2, 1, 1, 1, 1]), banana_integral(&[2, 2, 1, 1, 1, 0])];
    let (stages, _) = reduce_both(&family, &first, options.clone());
    assert!(
        stages
            .iter()
            .any(|s| s.contains("rank-1 check: ") && s.contains("; rank-first: ") && s.contains("), taken")),
        "{stages:?}"
    );
    assert!(scalar_box(&stages), "{stages:?}");
    let (masters, stages) = reductions(&family, &first, options.clone());
    assert!(scalar_box(&stages), "{stages:?}");
    assert!(masters[0].contains_key(&first[0]), "{masters:?}");
    assert!(masters.iter().flat_map(|m| m.keys()).all(scalar), "{masters:?}");
    let second: Vec<Integral> = masters
        .iter()
        .flat_map(|m| m.keys())
        .map(|master| {
            let mut next = master.clone();
            let line = next.0.iter().position(|&n| n > 0).unwrap();
            next.0[line] += 1;
            next
        })
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    let (later, stages) = reductions(&family, &second, options);
    assert!(
        stages.iter().any(|s| s.starts_with("envelope: extending a box kept")),
        "{stages:?}"
    );
    assert!(scalar_box(&stages), "a later round widened the rank: {stages:?}");
    assert!(later.iter().flat_map(|m| m.keys()).all(scalar), "{later:?}");
    let mut requested = second.clone();
    for master in later.iter().flat_map(|m| m.keys()) {
        if !requested.contains(master) {
            requested.push(master.clone());
        }
    }
    let fresh_box = EnvelopeOptions {
        dots: 1,
        rank: 0,
        widenings: 0,
        max_equations: 3_000_000,
        masters: false,
        per_sector: false,
        ..Default::default()
    };
    let (fresh, _) = reductions(&family, &requested, fresh_box);
    for (index, target) in second.iter().enumerate() {
        let mut composed = std::collections::BTreeMap::<Integral, Atom>::new();
        for (master, coefficient) in &later[index] {
            let at = requested.iter().position(|r| r == master).unwrap();
            for (leaf, c) in &fresh[at] {
                let slot = composed.entry(leaf.clone()).or_insert_with(Atom::new);
                *slot = (&*slot + coefficient * c).together().cancel();
            }
        }
        composed.retain(|_, c| !c.is_zero());
        assert_eq!(
            fresh[index].keys().collect::<Vec<_>>(),
            composed.keys().collect::<Vec<_>>(),
            "{target:?}"
        );
        for (leaf, coefficient) in &fresh[index] {
            assert!(
                (coefficient - &composed[leaf]).together().cancel().is_zero(),
                "{target:?} -> {leaf:?}"
            );
        }
    }
}

/// The equations a widening stage reports for the next box
/// (`... the next box has E equations`).
fn next_box(stage: &str) -> u128 {
    let at = stage.find("the next box has ").expect("a next box") + "the next box has ".len();
    stage[at..].split(' ').next().unwrap().parse().unwrap()
}

/// E2a: a widening is counted as it will be eliminated, with its symmetry
/// routes. A widened box exactly at `max_equations` is taken and eliminated
/// without the envelope being declined (`D0434::part0` counted 2,574,125
/// equations unrouted, took the box, and declined the whole envelope when it
/// came to 3,568,250 routed); one equation lower, it is not taken, the box
/// before it stands and the run reduces like the closure. The count is the
/// widened box's seed rows exactly (its seeds times the source rows, as
/// eliminated); its route rows come on top (`max_equations`), so the box at
/// the bound eliminates route rows and still is not declined (Review E2a
/// L5).
#[test]
fn a_routed_widening_is_counted_with_its_routes_and_never_declines() {
    let _kept = shared();
    // The equal-mass sunrise's dotted top-sector masters lie on the face of
    // these targets' box (`a_leaf_on_the_box_boundary_widens_the_envelope_once`).
    let targets = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -1, 0])];
    let backend = RustRedBackend { symmetry_rules: true, ..Default::default() };
    let options = |max_equations: usize| EnvelopeOptions {
        dots: 0,
        rank: 0,
        widenings: 1,
        per_sector: true,
        max_equations,
        ..Default::default()
    };
    // Each run on its own family, so that none extends another's kept box.
    let generous = assert_like_the_closure(&equal_sunrise(37), &targets, &backend, options(3_000_000));
    assert!(generous.iter().any(|s| s.starts_with("envelope: symmetry routing")), "{generous:?}");
    let widened = generous
        .iter()
        .find(|s| s.starts_with("envelope widened"))
        .unwrap_or_else(|| panic!("no widening: {generous:?}"));
    let equations = next_box(widened);
    let exact = assert_like_the_closure(&equal_sunrise(41), &targets, &backend, options(equations as usize));
    assert!(exact.iter().any(|s| s.starts_with("envelope widened")), "{exact:?}");
    assert_eq!(box_counts(&exact), box_counts(&generous), "{exact:?}");
    let below = assert_like_the_closure(&equal_sunrise(43), &targets, &backend, options(equations as usize - 1));
    let refused = below
        .iter()
        .find(|s| s.starts_with("envelope not widened"))
        .unwrap_or_else(|| panic!("widened: {below:?}"));
    assert_eq!(next_box(refused), equations, "{below:?}");
    assert!(box_counts(&below).0 < box_counts(&generous).0, "{below:?}");
    let number_before = |stages: &[String], word: &str| -> u128 {
        let line = stages.iter().rfind(|s| s.starts_with("envelope dots")).expect("a box");
        let at = line.find(word).unwrap_or_else(|| panic!("{word} in {line}"));
        line[..at].trim_end().rsplit(' ').next().unwrap().replace(',', "").parse().unwrap()
    };
    for stages in [&generous, &exact, &below] {
        assert!(!stages.iter().any(|s| s.starts_with("envelope declined")), "{stages:?}");
    }
    // The widened box at the bound: its seed rows are the count, and its
    // route rows come on top of `max_equations` without declining it.
    let seeds = box_counts(&exact).0 as u128;
    let per_seed = equations / seeds;
    assert!(per_seed > 0 && per_seed * seeds == equations, "{equations} equations over {seeds} seeds: {exact:?}");
    assert_eq!(next_box(widened) % (box_counts(&generous).0 as u128), 0, "{generous:?}");
    assert!(number_before(&exact, " route rows") > 0, "{exact:?}");
    assert!(number_before(&exact, " equations (") >= equations, "{exact:?}");
}

// ---------------------------------------------------------------------------
// Target rules by F_p reconstruction (E2b).

const RECONSTRUCT: &str = "RUSTFLOW_ENVELOPE_RECONSTRUCT";

/// E2b: `RUSTFLOW_ENVELOPE_RECONSTRUCT` reaches the envelope: `force`
/// reconstructs the target rules in one parameter (the sunrise in ε) and in
/// two (the paper family in ε and η, with its symmetry routes), `off` never
/// does, and both reduce like the closure; any other value is an
/// invalid-input error. Each value runs in a child process of this test
/// binary, so the variable never reaches the other tests.
#[test]
fn the_reconstruction_switch_is_read_from_the_environment() {
    let _kept = shared();
    for value in ["force", "off", "bogus"] {
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "reconstruction_switch_child", "--ignored", "--test-threads=1", "--nocapture"])
            .env(RECONSTRUCT, value)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{RECONSTRUCT}={value}: {}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
    }
}

#[test]
#[ignore = "run by the_reconstruction_switch_is_read_from_the_environment"]
fn reconstruction_switch_child() {
    let _kept = shared();
    let value = std::env::var(RECONSTRUCT).unwrap();
    let options = EnvelopeOptions {
        dots: 0,
        rank: 0,
        widenings: 2,
        masters: true,
        per_sector: true,
        ..Default::default()
    };
    let cases = [
        (
            sunrise(),
            vec![Integral(vec![3, 2, 1, 0, 0]), Integral(vec![2, 1, 1, -2, 0])],
            "in 1 parameters",
        ),
        (
            paper_bubble_family(45, symbol!("native_envelope::e2b_eta")),
            vec![Integral(vec![0, 0, 2, 1, 1, 1, 1, 0, 0]), Integral(vec![0, 0, 1, 1, 1, 1, 1, -1, 0])],
            "in 2 parameters",
        ),
    ];
    for (family, targets, parameters) in cases {
        let (context, stages) = staged();
        let enveloped = RustRedBackend {
            envelope: Some(options.clone()),
            ..Default::default()
        };
        if value == "bogus" {
            let error = enveloped.reduce(&family, &targets, &context).unwrap_err();
            assert!(matches!(&error, Error::InvalidInput(m) if m.contains(RECONSTRUCT)), "{error}");
            // Also when no box reaches the replay (Review E2b L4).
            let tiny = RustRedBackend {
                envelope: Some(EnvelopeOptions {
                    max_equations: 1,
                    ..options.clone()
                }),
                ..Default::default()
            };
            let error = tiny.reduce(&family, &targets, &RunContext::default()).unwrap_err();
            assert!(matches!(&error, Error::InvalidInput(m) if m.contains(RECONSTRUCT)), "{error}");
            continue;
        }
        // The closure in symbolic ε, and its leaves through the envelope.
        let closure = RustRedBackend::default().reduce(&family, &targets, &RunContext::default()).unwrap();
        let mut requested = targets.clone();
        for target in &targets {
            for leaf in closure.expand(target).unwrap().into_keys() {
                if !requested.contains(&leaf) {
                    requested.push(leaf);
                }
            }
        }
        let actual = enveloped.reduce(&family, &requested, &context).unwrap();
        let stages = stages.lock().unwrap().clone();
        let reconstructed = stages.iter().any(|s| s.contains("by F_p reconstruction in"));
        assert_eq!(reconstructed, value == "force", "{stages:?}");
        if value == "force" {
            assert!(stages.iter().any(|s| s.contains(parameters)), "{stages:?}");
            assert!(!stages.iter().any(|s| s.contains("reconstruction declined")), "{stages:?}");
        }
        for target in &targets {
            let direct = actual.expand(target).unwrap();
            let mut composed = std::collections::BTreeMap::<Integral, Atom>::new();
            for (leaf, coefficient) in closure.expand(target).unwrap() {
                for (master, c) in actual.expand(&leaf).unwrap() {
                    let slot = composed.entry(master).or_insert_with(Atom::new);
                    *slot = (&*slot + &coefficient * c).together().cancel();
                }
            }
            composed.retain(|_, c| !c.is_zero());
            assert_eq!(direct.keys().collect::<Vec<_>>(), composed.keys().collect::<Vec<_>>(), "{target:?}");
            for (master, coefficient) in &direct {
                assert!((coefficient - &composed[master]).together().cancel().is_zero(), "{target:?} -> {master:?}");
            }
        }
    }
}

/// E7.4: a rank outlier is reduced over an extension of its box by its
/// rectangle, exactly as the closure reduces it, and the extension is undone
/// before the box is kept: a second call that extends the kept box extends
/// it by the outlier's rectangle again, by as many seeds, so the kept box
/// holds none of the extension's rows (which would let every later call's
/// box reduce onto the outlier's rank). A family of its own keeps other
/// tests' boxes out.
#[test]
fn a_rank_outlier_is_reduced_over_an_extension_the_kept_box_never_holds() {
    let _kept = exclusive();
    let gram = vec![vec![Atom::num(7)]];
    let mut family = sunrise();
    family.name = "native_envelope_outlier_sunrise".into();
    family.propagators[2] = Propagator::quadratic(&[1, 1], &[-1], Atom::num(31), &gram).unwrap();
    let targets = [
        Integral(vec![2, 2, 1, 0, 0]),
        Integral(vec![2, 1, 1, -1, 0]),
        Integral(vec![1, 1, 1, -1, 0]),
        Integral(vec![1, 1, 1, -2, -1]),
    ];
    let options = EnvelopeOptions {
        dots: 0,
        rank: 0,
        per_sector: true,
        outlier_targets: 8,
        outlier_equations: 0,
        ..Default::default()
    };
    let seeds_of = |stages: &[String]| -> usize {
        let prefix = "envelope: 1 of 1 outliers reduced over an extension of the box by their rectangles (";
        let line = stages.iter().find(|s| s.starts_with(prefix)).unwrap_or_else(|| panic!("{stages:?}"));
        line[prefix.len()..].split(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap()
    };
    let (first, _) = reduce_both(&family, &targets, options.clone());
    let (second, _) = reduce_both(&family, &targets, options);
    assert!(
        second.iter().any(|s| s.starts_with("envelope: extending a box kept from an earlier call (")),
        "{second:?}"
    );
    let seeds = seeds_of(&first);
    assert!(seeds > 0, "{first:?}");
    assert_eq!(seeds_of(&second), seeds, "{second:?}");
}
