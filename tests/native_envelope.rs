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
