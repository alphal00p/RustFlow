use std::sync::atomic::{AtomicUsize, Ordering};
use symbolica::prelude::*;
use symbolica_amflow::reduction::Reduction;
use symbolica_amflow::*;

struct CountBackend(AtomicUsize);
impl ReductionBackend for CountBackend {
    fn identity(&self) -> String {
        "cache-test-v1".into()
    }
    fn reduce(
        &self,
        _: &IntegralFamily,
        targets: &[Integral],
        _: &RunContext,
    ) -> Result<Reduction> {
        self.0.fetch_add(1, Ordering::Relaxed);
        Ok(Reduction {
            residuals: targets.to_vec(),
            nonzero_conditions: vec![parse!("m2")],
            ..Default::default()
        })
    }
}

#[test]
fn backward_strategy_changes_complete_cache_identity_but_reuses_native_work() {
    let directory =
        std::env::temp_dir().join(format!("amflow-backward-strategy-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    let native_directory = directory.join("native");
    let complete_directory = directory.join("complete");
    let family = IntegralFamily {
        name: "backward_strategy_tadpole".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator::quadratic(&[1], &[], Atom::num(1), &[]).unwrap()],
        physical_propagators: 1,
        epsilon: symbol!("backward_strategy_eps"),
        dimension: 4,
    };
    let targets = [Integral(vec![2])];
    let searches = std::sync::Arc::new(AtomicUsize::new(0));
    let observed = searches.clone();
    let context = RunContext {
        progress: Some(std::sync::Arc::new(move |event| {
            if let Progress::SectorReduction { integrals, .. } = event {
                observed.fetch_add(integrals, Ordering::Relaxed);
            }
        })),
        ..Default::default()
    };
    let mut backend = cache::CachedBackend {
        backend: RustRedBackend {
            checkpoints: Some(native_directory.clone()),
            ..Default::default()
        },
        directory: complete_directory.clone(),
    };
    assert_eq!(backend.backend.max_backward_frontier, 128);
    let default_identity = backend.identity();
    assert!(!default_identity.contains("backward-frontier"));
    let original = backend.reduce(&family, &targets, &context).unwrap();
    let completed_searches = searches.load(Ordering::Relaxed);
    assert!(completed_searches > 0);
    let native_files = || {
        std::fs::read_dir(&native_directory)
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .filter(|name| {
                !name
                    .to_string_lossy()
                    .starts_with("native-stage-family-v1-")
            })
            .collect::<std::collections::BTreeSet<_>>()
    };
    let original_files = native_files();
    assert_eq!(original_files.len(), 1);
    for (ordinal, maximum) in [0, 129].into_iter().enumerate() {
        backend.backend.max_backward_frontier = maximum;
        assert_eq!(
            backend.identity(),
            format!("{default_identity}:backward-frontier-v1={maximum}")
        );
        let resumed = backend.reduce(&family, &targets, &context).unwrap();
        assert_eq!(
            resumed.expand(&targets[0]).unwrap(),
            original.expand(&targets[0]).unwrap()
        );
        assert_eq!(searches.load(Ordering::Relaxed), completed_searches);
        assert_eq!(native_files(), original_files);
        assert_eq!(
            std::fs::read_dir(&complete_directory).unwrap().count(),
            ordinal + 2
        );
    }
    backend.backend.max_backward_frontier = 128;
    assert_eq!(backend.identity(), default_identity);
    std::fs::remove_dir_all(directory).unwrap();
}

/// Display of an expression has colours in a terminal. The child processes
/// switch them off and on; the keys must not notice.
#[test]
fn keys_do_not_depend_on_the_terminal() {
    const CHILD: &str = "RUSTFLOW_KEY_TEXT_DIRECTORY";
    if let Some(directory) = std::env::var_os(CHILD) {
        let directory = std::path::PathBuf::from(directory);
        let constant = parse!("-m2^2-s*eps");
        let family = IntegralFamily {
            name: "key_text_tadpole".into(),
            loops: vec!["l".into()],
            external: vec![],
            external_gram: vec![],
            propagators: vec![Propagator {
                constant: constant.clone(),
                scalar_products: vec![Atom::num(1)],
            }],
            physical_propagators: 1,
            epsilon: symbol!("eps"),
            dimension: 4,
        };
        let target = Integral(vec![1]);
        cache::CachedBackend {
            backend: CountBackend(AtomicUsize::new(0)),
            directory: directory.join("reductions"),
        }
        .reduce(
            &family,
            std::slice::from_ref(&target),
            &RunContext::default(),
        )
        .unwrap();
        std::fs::write(
            directory.join("integral-key"),
            family.integral_key(&target).unwrap(),
        )
        .unwrap();
        std::fs::write(directory.join("display"), constant.to_string()).unwrap();
        return;
    }
    let directory = std::env::temp_dir().join(format!("rustflow-key-text-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    let [plain, coloured] = ["0", "1"].map(|colour| {
        let directory = directory.join(colour);
        std::fs::create_dir_all(&directory).unwrap();
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "keys_do_not_depend_on_the_terminal",
                "--nocapture",
            ])
            .env(CHILD, &directory)
            .env("SYMBOLICA_COLOR", colour)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let entries = std::fs::read_dir(directory.join("reductions"))
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .collect::<Vec<_>>();
        assert_eq!(entries.len(), 1);
        let text = |name| std::fs::read_to_string(directory.join(name)).unwrap();
        (entries, text("integral-key"), text("display"))
    });
    std::fs::remove_dir_all(&directory).unwrap();
    assert_ne!(plain.2, coloured.2, "the colours are not switched on");
    assert_eq!(plain.0, coloured.0, "file name of the stored reduction");
    assert_eq!(plain.1, coloured.1, "integral key");
}

#[test]
fn restart_invalidation_and_corruption() {
    let directory = std::env::temp_dir().join(format!(
        "symbolica-amflow-cache-test-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&directory);
    let backend = cache::CachedBackend {
        backend: CountBackend(AtomicUsize::new(0)),
        directory: directory.clone(),
    };
    let mut family = IntegralFamily {
        name: "tadpole".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator {
            constant: parse!("-m2"),
            scalar_products: vec![Atom::num(1)],
        }],
        physical_propagators: 1,
        epsilon: symbol!("eps"),
        dimension: 4,
    };
    let target = [Integral(vec![1])];
    let context = RunContext::default();
    backend.reduce(&family, &target, &context).unwrap();
    let restored = backend.reduce(&family, &target, &context).unwrap();
    assert_eq!(restored.nonzero_conditions, vec![parse!("m2")]);
    assert_eq!(backend.backend.0.load(Ordering::Relaxed), 1);
    family.dimension = 6;
    backend.reduce(&family, &target, &context).unwrap();
    assert_eq!(backend.backend.0.load(Ordering::Relaxed), 2);
    for file in std::fs::read_dir(&directory).unwrap() {
        std::fs::write(file.unwrap().path(), b"broken").unwrap();
    }
    assert!(matches!(
        backend.reduce(&family, &target, &context),
        Err(Error::Cache(_))
    ));
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn published_input_is_authenticated_and_preserves_targets() {
    let (family, targets) = benchmarks::paper_two_loop().unwrap();
    family.validate().unwrap();
    assert_eq!(targets.len(), 4);
    assert_eq!(targets[0].0, vec![1, 1, 1, 1, 1, 1, 1, -3, 0]);
    assert_eq!(targets[3].0, vec![1, 1, 1, 1, 1, 1, 1, 0, -3]);
    for target in &targets {
        family.validate_integral(target).unwrap();
    }
}

#[test]
fn prepared_system_restarts_without_calling_reducer() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    struct Counting {
        calls: AtomicUsize,
    }
    impl ReductionBackend for Counting {
        fn identity(&self) -> String {
            "prepared-cache-counting-v1".into()
        }
        fn reduce(
            &self,
            family: &IntegralFamily,
            targets: &[Integral],
            context: &RunContext,
        ) -> Result<reduction::Reduction> {
            self.calls.fetch_add(1, Ordering::Relaxed);
            RustRedBackend::default().reduce(family, targets, context)
        }
    }
    let directory = std::env::temp_dir().join(format!(
        "symbolica-amflow-system-cache-{}",
        std::process::id()
    ));
    let options = FlowOptions {
        cache_directory: Some(directory.clone()),
        ..Default::default()
    };
    let family = IntegralFamily {
        name: "restart_tadpole".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator {
            constant: Atom::num(-1),
            scalar_products: vec![Atom::num(1)],
        }],
        physical_propagators: 1,
        epsilon: symbol!("cache_eps"),
        dimension: 4,
    };
    let backend = Counting {
        calls: AtomicUsize::new(0),
    };
    let context = RunContext::default();
    let targets = [Integral(vec![1])];
    let first = PreparedFlow::new(
        &family,
        &targets,
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
    )
    .unwrap();
    let calls = backend.calls.load(Ordering::Relaxed);
    let second = PreparedFlow::new(
        &family,
        &targets,
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
    )
    .unwrap();
    assert_eq!(backend.calls.load(Ordering::Relaxed), calls);
    assert_eq!(first.reduced.basis, second.reduced.basis);
    assert_eq!(first.reduced.matrix, second.reduced.matrix);
    assert_eq!(first.reduced.targets, second.reduced.targets);
    let changed = FlowOptions {
        skip_reduction: true,
        ..options
    };
    PreparedFlow::new(
        &family,
        &targets,
        &KinematicPoint::default(),
        &backend,
        &changed,
        &context,
    )
    .unwrap();
    assert!(backend.calls.load(Ordering::Relaxed) > calls);
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn automatic_mass_placement_uses_intrinsic_mass() {
    let (family, _) = benchmarks::paper_two_loop().unwrap();
    for i in 0..7 {
        assert_eq!(
            family.mass_squared(i).unwrap(),
            Atom::num(i64::from(i == 4))
        );
    }
    let (_, mask) = family
        .deform(symbol!("placement_eta"), &MassMode::Auto)
        .unwrap();
    assert_eq!(
        mask,
        vec![false, false, false, false, true, false, false, false, false]
    );
}

#[test]
fn sampled_subloop_reduction_specializes_kinematics_consistently() {
    let eps = symbol!("bubble_sample_eps");
    let gram = vec![vec![Atom::num(-1) + Atom::var(eps)]];
    let family = IntegralFamily {
        name: "sampled_bubble".into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        propagators: vec![
            Propagator::quadratic(&[1], &[0], Atom::new(), &gram).unwrap(),
            Propagator::quadratic(&[1], &[1], Atom::new(), &gram).unwrap(),
        ],
        external_gram: gram,
        physical_propagators: 2,
        epsilon: eps,
        dimension: 4,
    };
    let target = Integral(vec![2, 1]);
    let result = RustRedBackend::default()
        .reduce_at_epsilon(
            &family,
            std::slice::from_ref(&target),
            &Rational::from((1, 100)),
            &RunContext::default(),
        )
        .unwrap();
    let terms = result.expand(&target).unwrap();
    assert_eq!(terms[&Integral(vec![1, 1])], Atom::num((98, 99)));
}

#[test]
fn native_reduction_restarts_after_increasing_the_target_budget() {
    let directory = std::env::temp_dir().join(format!(
        "symbolica-amflow-native-stage-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&directory);
    let family = IntegralFamily {
        name: "checkpoint_tadpole".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator::quadratic(&[1], &[], parse!("stage_m2"), &[]).unwrap()],
        physical_propagators: 1,
        epsilon: symbol!("stage_eps"),
        dimension: 4,
    };
    let backend = RustRedBackend {
        factorized: true,
        bubble_subloops: false,
        max_targets: 1,
        checkpoints: Some(directory.clone()),
        ..Default::default()
    };
    let target = [Integral(vec![2])];
    assert!(matches!(
        backend.reduce(&family, &target, &RunContext::default()),
        Err(Error::Limit(_))
    ));
    let calls = std::sync::Arc::new(AtomicUsize::new(0));
    let counter = calls.clone();
    let context = RunContext {
        progress: Some(std::sync::Arc::new(move |event| {
            if matches!(event, Progress::SectorReduction { .. }) {
                counter.fetch_add(1, Ordering::Relaxed);
            }
        })),
        ..Default::default()
    };
    let resumed = RustRedBackend {
        max_targets: 16,
        bubble_subloops: true,
        ..backend
    }
    .reduce(&family, &target, &context)
    .unwrap();
    assert_eq!(calls.load(Ordering::Relaxed), 1);
    let terms = resumed.expand(&target[0]).unwrap();
    assert!(
        (&terms[&Integral(vec![1])] - parse!("(1-stage_eps)/stage_m2"))
            .together()
            .cancel()
            .is_zero()
    );
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn interrupted_native_batches_preserve_work_without_accepting_unsearched_targets() {
    use std::sync::Arc;
    let family = IntegralFamily {
        name: "interrupted_batch".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator::quadratic(&[1], &[], Atom::num(1), &[]).unwrap()],
        physical_propagators: 1,
        epsilon: symbol!("interrupted_eps"),
        dimension: 4,
    };
    let targets = [Integral(vec![2]), Integral(vec![3]), Integral(vec![4])];
    let expected = RustRedBackend::default()
        .reduce(&family, &targets, &RunContext::default())
        .unwrap();
    for interval in [0, 600] {
        let directory = std::env::temp_dir().join(format!(
            "amflow-interrupted-{}-{interval}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&directory);
        let backend = RustRedBackend {
            max_sector_batch: 1,
            checkpoints: Some(directory.clone()),
            checkpoint_interval: std::time::Duration::from_secs(interval),
            ..Default::default()
        };
        let token = CancellationToken::default();
        let cancel = token.clone();
        let calls = Arc::new(AtomicUsize::new(0));
        let counter = calls.clone();
        let context = RunContext {
            cancellation: token,
            progress: Some(Arc::new(move |event| {
                if matches!(event, Progress::SectorReduction { .. })
                    && counter.fetch_add(1, Ordering::Relaxed) == 1
                {
                    cancel.cancel();
                }
            })),
        };
        assert!(matches!(
            backend.reduce(&family, &targets, &context),
            Err(Error::Cancelled)
        ));
        let resumed_calls = Arc::new(AtomicUsize::new(0));
        let counter = resumed_calls.clone();
        let resumed_context = RunContext {
            progress: Some(Arc::new(move |event| {
                if matches!(event, Progress::SectorReduction { .. }) {
                    counter.fetch_add(1, Ordering::Relaxed);
                }
            })),
            ..Default::default()
        };
        let resumed = backend.reduce(&family, &targets, &resumed_context).unwrap();
        // I(2) completed before cancellation; I(1), I(3), I(4) still need
        // searches. Marking all originally selected cases visited would skip
        // I(3)/I(4) and silently mistake them for candidate masters.
        assert_eq!(resumed_calls.load(Ordering::Relaxed), 3);
        for target in &targets {
            assert_eq!(
                resumed.expand(target).unwrap(),
                expected.expand(target).unwrap()
            );
        }
        std::fs::remove_dir_all(directory).unwrap();
    }
}

#[test]
fn deeper_native_restart_reuses_identities_but_researches_residuals() {
    use std::sync::Arc;
    let directory = std::env::temp_dir().join(format!("amflow-deeper-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    let family = IntegralFamily {
        name: "deeper_tadpole".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator::quadratic(&[1], &[], Atom::num(1), &[]).unwrap()],
        physical_propagators: 1,
        epsilon: symbol!("deeper_eps"),
        dimension: 4,
    };
    let targets = [Integral(vec![2])];
    let mut backend = RustRedBackend {
        max_depth: 1,
        checkpoints: Some(directory.clone()),
        ..Default::default()
    };
    let original = backend
        .reduce(&family, &targets, &RunContext::default())
        .unwrap();
    backend.max_depth = 2;
    let searches = Arc::new(AtomicUsize::new(0));
    let counter = searches.clone();
    let context = RunContext {
        progress: Some(Arc::new(move |event| {
            if let Progress::SectorReduction { integrals, .. } = event {
                counter.fetch_add(integrals, Ordering::Relaxed);
            }
        })),
        ..Default::default()
    };
    let deeper = backend.reduce(&family, &targets, &context).unwrap();
    // I(2)'s exact rule survives; I(1) must be searched again at depth two.
    assert_eq!(searches.load(Ordering::Relaxed), 1);
    assert_eq!(
        deeper.expand(&targets[0]).unwrap(),
        original.expand(&targets[0]).unwrap()
    );
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn parallel_native_batches_match_serial_and_resume_after_cancellation() {
    use std::sync::Arc;
    let directory = std::env::temp_dir().join(format!("amflow-parallel-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    let family = IntegralFamily {
        name: "parallel_tadpole_product".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(1), &[]).unwrap(),
            Propagator::quadratic(&[0, 1], &[], Atom::num(2), &[]).unwrap(),
            Propagator::quadratic(&[1, 1], &[], Atom::new(), &[]).unwrap(),
        ],
        physical_propagators: 2,
        epsilon: symbol!("parallel_eps"),
        dimension: 4,
    };
    let targets = (1..=3)
        .flat_map(|a| (1..=3).map(move |b| Integral(vec![a, b, 0])))
        .collect::<Vec<_>>();
    let serial = RustRedBackend {
        max_sector_batch: 1,
        ..Default::default()
    };
    let expected = serial
        .reduce(&family, &targets, &RunContext::default())
        .unwrap();
    let parallel = RustRedBackend {
        native_workers: 4,
        checkpoints: Some(directory.clone()),
        checkpoint_interval: std::time::Duration::from_secs(600),
        ..serial
    };
    let token = CancellationToken::default();
    let cancel = token.clone();
    let completed = Arc::new(AtomicUsize::new(0));
    let context = RunContext {
        cancellation: token,
        progress: Some(Arc::new(move |event| {
            if matches!(event, Progress::SectorReduced { .. })
                && completed.fetch_add(1, Ordering::Relaxed) == 1
            {
                cancel.cancel();
            }
        })),
    };
    assert!(matches!(
        parallel.reduce(&family, &targets, &context),
        Err(Error::Cancelled)
    ));
    let resumed = parallel
        .reduce(&family, &targets, &RunContext::default())
        .unwrap();
    for target in &targets {
        let mut difference = resumed.expand(target).unwrap();
        for (i, c) in expected.expand(target).unwrap() {
            let old = difference.remove(&i).unwrap_or_default();
            difference.insert(i, (old - c).together().cancel());
        }
        assert!(difference.values().all(|c| c.is_zero()));
    }
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn mass_placement_modes_follow_intrinsic_masses_and_loop_topology() {
    let (mut family, _) = benchmarks::paper_two_loop().unwrap();
    let selected = |family: &IntegralFamily, mode| {
        family
            .deform(symbol!("placement_eta"), &mode)
            .unwrap()
            .1
            .into_iter()
            .enumerate()
            .filter_map(|(i, shifted)| shifted.then_some(i))
            .collect::<Vec<_>>()
    };
    assert_eq!(selected(&family, MassMode::Mass), vec![4]);
    assert_eq!(selected(&family, MassMode::Propagator), vec![0]);
    assert_eq!(selected(&family, MassMode::Branch), vec![6]);
    assert_eq!(selected(&family, MassMode::Loop), vec![0, 1, 2, 6]);
    family.propagators[0].constant -= Atom::num(1);
    assert_eq!(selected(&family, MassMode::Mass), vec![0, 4]);
    family.propagators[1].constant -= Atom::num(2);
    assert_eq!(selected(&family, MassMode::Mass), vec![1]);
    family.propagators[0].constant += Atom::num(1);
    family.propagators[1].constant += Atom::num(2);
    family.propagators[4].constant += Atom::num(1);
    assert!(matches!(
        family.deform(symbol!("placement_eta"), &MassMode::Mass),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn explicit_mass_selection_roundtrips_and_ordinary_deformation_keeps_native_slots() {
    let (family, _) = benchmarks::paper_two_loop().unwrap();
    let selected = MassMode::from_selection(None, Some(vec![1])).unwrap();
    assert_eq!(selected.name(), "explicit");
    assert_eq!(selected.deformed_propagator_slots(), Some([1].as_slice()));
    let roundtrip = MassMode::from_selection(
        Some(selected.name()),
        selected.deformed_propagator_slots().map(<[usize]>::to_vec),
    )
    .unwrap();
    assert_eq!(selected, roundtrip);
    let (_, mask) = family
        .deform(symbol!("explicit_slot_eta"), &roundtrip)
        .unwrap();
    assert_eq!(
        mask,
        vec![false, true, false, false, false, false, false, false, false]
    );
    assert!(
        family
            .deform(
                symbol!("explicit_slot_eta"),
                &MassMode::from_selection(None, Some(vec![7])).unwrap()
            )
            .is_err()
    );
    for name in ["automatic", "all", "mass", "propagator", "branch", "loop"] {
        let mode = MassMode::from_selection(Some(name), None).unwrap();
        assert_eq!(mode.name(), name);
        assert!(mode.deformed_propagator_slots().is_none());
        assert!(MassMode::from_selection(Some(name), Some(vec![1])).is_err());
    }
    assert!(MassMode::from_selection(None, Some(vec![])).is_err());
    assert!(MassMode::from_selection(Some("explicit"), None).is_err());
}
