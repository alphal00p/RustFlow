//! Per-level release of sector solvers and parametric banks: outputs are
//! identical to retaining every level, including when a later round
//! re-enters a released level and across cancellation and resume.
use super::level_hooks::{Observed, Round, with};
use super::*;
use crate::reduction::{ReductionBackend, ReductionSession};
use crate::{CancellationToken, FlowOptions, KinematicPoint, PreparedFlow, Propagator};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

/// A two-loop sunrise with three masses and two irreducible numerators:
/// sectors on three, two and one lines.
fn sunrise() -> IntegralFamily {
    let gram = vec![vec![Atom::num(7)]];
    let line = |loops: &[i64], external: &[i64], mass: i64| {
        Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
    };
    IntegralFamily {
        name: "level_tests_sunrise".into(),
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
        epsilon: symbol!("level_tests::eps"),
        dimension: 4,
    }
}

fn targets() -> Vec<Integral> {
    [
        [1, 1, 1, 0, 0],
        [2, 1, 1, 0, 0],
        [1, 1, 2, 0, 0],
        [1, 1, 1, -1, 0],
        [2, 1, 0, 0, 0],
        [1, 2, 0, 0, 0],
    ]
    .map(|powers| Integral(powers.to_vec()))
    .to_vec()
}

fn worker_counts() -> &'static [usize] {
    if cfg!(feature = "native") {
        &[1, 3]
    } else {
        &[1]
    }
}

fn backend(workers: usize) -> RustRedBackend {
    RustRedBackend {
        native_workers: workers,
        max_sector_batch: 2,
        symmetry_rules: true,
        parametric_rules: true,
        ..Default::default()
    }
}

fn assert_same(actual: &Reduction, expected: &Reduction) {
    assert_eq!(actual.rules, expected.rules);
    assert_eq!(actual.residuals, expected.residuals);
    assert_eq!(actual.nonzero_conditions, expected.nonzero_conditions);
}

fn reduce(
    backend: &RustRedBackend,
    targets: &[Integral],
    epsilon: Option<&Rational>,
    context: &RunContext,
) -> Result<Reduction> {
    match epsilon {
        Some(epsilon) => backend.reduce_at_epsilon(&sunrise(), targets, epsilon, context),
        None => backend.reduce(&sunrise(), targets, context),
    }
}

/// Every round retains only its own and lower levels.
fn assert_descending_release(trace: &[Round]) {
    assert!(!trace.is_empty());
    for round in trace {
        assert!(
            round
                .solvers
                .iter()
                .chain(&round.banks)
                .all(|&lines| lines <= round.active_lines),
            "{round:?}"
        );
    }
}

#[test]
fn completed_levels_release_solvers_and_banks_with_identical_rules() {
    let epsilon = Rational::from((1, 10));
    for &workers in worker_counts() {
        let backend = backend(workers);
        for epsilon in [None, Some(&epsilon)] {
            let run = |retain| {
                with(retain, None, || {
                    reduce(&backend, &targets(), epsilon, &RunContext::default()).unwrap()
                })
            };
            let (
                kept,
                Observed {
                    rounds: kept_trace, ..
                },
            ) = run(true);
            let (released, Observed { rounds: trace, .. }) = run(false);
            assert_same(&released, &kept);
            assert_eq!(
                trace.iter().map(|r| r.active_lines).collect::<Vec<_>>(),
                kept_trace
                    .iter()
                    .map(|r| r.active_lines)
                    .collect::<Vec<_>>()
            );
            assert_descending_release(&trace);
            // The search descends through all three levels, and the
            // reference retains every level to the end.
            // (One-line sectors are scaleless.)
            assert_eq!(trace.first().unwrap().active_lines, 3);
            assert_eq!(trace.last().unwrap().active_lines, 2);
            let (last, kept_last) = (trace.last().unwrap(), kept_trace.last().unwrap());
            assert!(kept_last.solvers.contains(&3));
            assert!(kept_last.banks.contains(&3));
            assert!(
                last.solvers.len() < kept_last.solvers.len(),
                "{last:?} {kept_last:?}"
            );
            assert!(
                last.banks.len() < kept_last.banks.len(),
                "{last:?} {kept_last:?}"
            );
            let peak =
                |trace: &[Round]| trace.iter().map(|r| r.solvers.len() + r.banks.len()).max();
            assert!(peak(&trace) < peak(&kept_trace));
        }
    }
}

#[test]
fn reentering_a_released_level_rebuilds_identical_solvers_and_banks() {
    let epsilon = Rational::from((1, 10));
    // Once the search has descended below the top level, search a top-level
    // target again: its sector's solver and bank were released by then.
    let top = vec![2, 1, 1, 0, 0];
    for &workers in worker_counts() {
        let backend = backend(workers);
        for epsilon in [None, Some(&epsilon)] {
            let run = |retain, revisit: Option<Vec<i16>>| {
                with(retain, revisit, || {
                    reduce(&backend, &targets(), epsilon, &RunContext::default()).unwrap()
                })
            };
            let (kept, kept_observed) = run(true, Some(top.clone()));
            let (released, observed) = run(false, Some(top.clone()));
            assert_eq!((observed.reentered, kept_observed.reentered), (1, 1));
            assert_same(&released, &kept);
            let trace = &observed.rounds;
            assert_descending_release(trace);
            // The level went down, after a round below it came back up...
            let levels = trace.iter().map(|r| r.active_lines).collect::<Vec<_>>();
            let back = levels.windows(2).position(|w| w[1] > w[0]).unwrap() + 1;
            assert_eq!((levels[back - 1], levels[back]), (2, 3), "{levels:?}");
            assert!(trace[back - 1].solvers.iter().all(|&lines| lines < 3));
            assert!(trace[back - 1].banks.iter().all(|&lines| lines < 3));
            // ...and the released top-level solver and bank were rebuilt,
            // while the reference reused the retained ones.
            let top_level = |built: &[usize]| built.iter().filter(|&&lines| lines == 3).count();
            assert_eq!(
                top_level(&observed.solvers_built),
                top_level(&kept_observed.solvers_built) + 1,
                "{observed:?}"
            );
            assert_eq!(
                top_level(&observed.banks_built),
                top_level(&kept_observed.banks_built) + 1,
                "{observed:?}"
            );
            // Searching again reproduces the same rule: the reduction equals
            // the one without a revisit.
            let (plain, _) = run(true, None);
            assert_same(&released, &plain);
        }
    }
}

#[test]
fn prepared_flows_are_identical_after_releasing_levels() {
    let family = sunrise();
    let targets = [
        Integral(vec![2, 1, 1, 0, 0]),
        Integral(vec![1, 1, 1, -1, 0]),
    ];
    let epsilon = Rational::from((1, 10));
    let options = FlowOptions::default();
    for &workers in worker_counts() {
        let backend = backend(workers);
        for sampled in [false, true] {
            let prepare = |retain| {
                with(retain, None, || {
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
            let (kept, _) = prepare(true);
            let (released, Observed { rounds: trace, .. }) = prepare(false);
            assert_descending_release(&trace);
            assert!(trace.iter().any(|r| r.active_lines < 3));
            // Basis, guards, candidates, A and T are identical.
            assert_eq!(released.reduced.basis, kept.reduced.basis);
            assert_eq!(released.reduced.matrix, kept.reduced.matrix);
            assert_eq!(released.reduced.targets, kept.reduced.targets);
            assert_eq!(
                released.reduced.nonzero_conditions,
                kept.reduced.nonzero_conditions
            );
            assert_eq!(released.reduced.candidates, kept.reduced.candidates);
            assert_eq!(released.system.matrix, kept.system.matrix);
        }
    }
}

#[test]
fn cancelled_and_resumed_reductions_match_after_releasing_levels() {
    let epsilon = Rational::from((1, 10));
    let all = targets();
    let root = std::env::temp_dir().join(format!(
        "rustflow-level-checkpoints-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let stages = |directory: &std::path::Path| {
        let mut files = BTreeMap::new();
        for entry in std::fs::read_dir(directory).into_iter().flatten() {
            let path = entry.unwrap().path();
            files.insert(
                path.file_name().unwrap().to_owned(),
                std::fs::read(&path).unwrap(),
            );
        }
        files
    };
    for &workers in worker_counts() {
        // Cancel after the k-th completed batch, then resume from the saved
        // stage in a new session. Releasing levels or retaining them must
        // give identical stage files and identical outcomes at every k.
        let mut cancelled_after_release = 0;
        for k in 0.. {
            let mut outcomes = Vec::new();
            let mut finished = true;
            for retain in [true, false] {
                let directory = root.join(format!("w{workers}-{k}-{retain}"));
                let checkpointed = RustRedBackend {
                    checkpoints: Some(directory.clone()),
                    checkpoint_interval: std::time::Duration::ZERO,
                    ..backend(workers)
                };
                let token = CancellationToken::default();
                let cancel = token.clone();
                let completed = Arc::new(AtomicUsize::new(0));
                let count = Arc::clone(&completed);
                let context = RunContext {
                    cancellation: token,
                    progress: Some(Arc::new(move |event| {
                        if let Progress::SectorReduced { .. } = event
                            && count.fetch_add(1, Ordering::Relaxed) == k
                        {
                            cancel.cancel();
                        }
                    })),
                };
                let session = ReductionSession::new(&checkpointed);
                let (first, Observed { rounds: trace, .. }) = with(retain, None, || {
                    session.reduce_at_epsilon(&sunrise(), &all, &epsilon, &context)
                });
                if first.is_err() {
                    finished = false;
                    assert!(matches!(first, Err(Error::Cancelled)), "{first:?}");
                    if !retain && trace.iter().any(|r| r.active_lines < 3) {
                        cancelled_after_release += 1;
                    }
                }
                let saved = stages(&directory);
                let resumed = with(retain, None, || {
                    reduce(&checkpointed, &all, Some(&epsilon), &RunContext::default())
                })
                .0
                .map(|r| (r.rules, r.residuals, r.nonzero_conditions))
                .map_err(|e| format!("{e:?}"));
                outcomes.push((
                    first.map(|_| ()).map_err(|e| format!("{e:?}")),
                    saved,
                    resumed,
                ));
            }
            assert_eq!(outcomes[0], outcomes[1], "workers {workers}, k = {k}");
            if finished {
                break;
            }
        }
        assert!(cancelled_after_release > 0);
    }
    std::fs::remove_dir_all(root).unwrap();
}

/// A generic search started ahead and cut short by a cancellation while its
/// level waits for it in [`AheadGenerics::take`] is not searched again:
/// neither by the level's map (two sectors) nor by the sector's own
/// preparation after a level of one sector, which reports the cancellation
/// instead. The searches started ahead wait for the cancellation and return
/// nothing; any search the level ran itself would complete (a search does
/// not look at the cancellation) and be installed in its bank.
#[test]
fn a_cancelled_wait_for_a_search_started_ahead_searches_nothing_again() {
    let (family, _) = crate::benchmarks::paper_two_loop().unwrap();
    let (family, _) = family
        .deform(
            symbol!("level_tests::eta"),
            &crate::MassMode::Propagators(vec![4]),
        )
        .unwrap();
    let family = family
        .convert_at_epsilon(Some(&Rational::from((1, 2700))))
        .unwrap()
        .family;
    let sources = SourceSystem::<9>::from_family_with_lorentz(&family, false).unwrap();
    let four = [
        [true, true, false, false, true, false, true, false, false],
        [false, true, true, false, true, false, true, false, false],
    ];
    let depth = 3;
    for count in [1, 2] {
        let sectors = &four[..count];
        let solvers = sectors
            .iter()
            .map(|&sector| {
                let solver = SectorSolver::new(&sources, sector, SectorConfig::default());
                (sector, solver.unwrap())
            })
            .collect::<BTreeMap<_, _>>();
        let mut banks = sectors
            .iter()
            .map(|sector| (*sector, parametric::Bank::new(&sources, &solvers[sector], None)))
            .collect::<BTreeMap<_, _>>();
        let remaining = sectors
            .iter()
            .map(|&sector| {
                let target = std::array::from_fn(|i| Some(i16::from(sector[i])));
                (sector, vec![CoordinateCase::new(target).unwrap()])
            })
            .collect::<Vec<_>>();
        let board = Arc::new(parallel::Board::default());
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(1)
                .build()
                .unwrap(),
        );
        board.attach_pool(&pool);
        let shared = parallel::Workers::new(Some(&board), 1);
        let context = RunContext::default();
        let started = Arc::new(AtomicUsize::new(0));
        let job: Arc<AheadJob<9>> = {
            let (started, cancellation) = (started.clone(), context.cancellation.clone());
            Arc::new(move |_: &AheadItem<9>| {
                started.fetch_add(1, Ordering::SeqCst);
                while !cancellation.is_cancelled() {
                    std::thread::sleep(std::time::Duration::from_millis(1));
                }
                None
            })
        };
        let mut ahead = AheadGenerics {
            job,
            untaken_panic: Arc::new(|_: &AheadItem<9>, message: &str| panic!("{message}")),
            batches: Vec::new(),
            started: BTreeMap::new(),
        };
        let items = sectors
            .iter()
            .map(|&sector| (sector, SectorConfig::default()))
            .collect();
        assert_eq!(ahead.start(&shared, items), count);
        // The level's owner waits for a search a helper runs (or runs one
        // itself) when the cancellation arrives.
        let canceller = {
            let (started, cancellation) = (started.clone(), context.cancellation.clone());
            std::thread::spawn(move || {
                while started.load(Ordering::SeqCst) == 0 {
                    std::thread::sleep(std::time::Duration::from_millis(1));
                }
                std::thread::sleep(std::time::Duration::from_millis(100));
                cancellation.cancel();
            })
        };
        let prepared = prepare_level(
            &remaining,
            &solvers,
            &BTreeMap::new(),
            &mut banks,
            &sources,
            None,
            &shared,
            [0; 32],
            &|| None,
            Some(&ahead),
            depth,
            &context,
        );
        canceller.join().unwrap();
        assert!(
            matches!(prepared, Err(Error::Cancelled)),
            "{count} sectors: {prepared:?}"
        );
        for sector in sectors {
            let bank = banks.get_mut(sector).unwrap();
            assert!(
                bank.wants_generic(&sources, &solvers[sector], depth),
                "{count} sectors: {sector:?} was searched again"
            );
        }
        assert!(started.load(Ordering::SeqCst) >= 1);
        drop(ahead);
    }
}

/// Lazy rays (opt-in, `RUSTFLOW_LAZY_RAYS=1`): the rays of singleton corner
/// targets wait for demand and those targets are searched numerically, and
/// every target reduces onto the same masters with the same coefficients as
/// with eager rays.
#[test]
fn lazy_rays_defer_singleton_corner_rays_and_reduce_to_the_same_masters() {
    let backend = backend(1);
    // A ray is the values of a sector's inactive slots: each corner is alone
    // on its ray (the numerator target of the top sector has another one),
    // so the corners' rays are deferred.
    let wanted = [
        [1, 1, 1, 0, 0],
        [1, 1, 1, -1, 0],
        [1, 1, 0, 0, 0],
        [1, 0, 1, 0, 0],
        [0, 1, 1, 0, 0],
    ]
    .map(|powers| Integral(powers.to_vec()))
    .to_vec();
    let epsilon = Rational::from((1, 10));
    let run = |lazy: bool| {
        let deferred = Arc::new(AtomicUsize::new(0));
        let seen = deferred.clone();
        let progress: Arc<dyn Fn(Progress) + Send + Sync> = Arc::new(move |event| {
            if let Progress::Stage { name } = event
                && let Some(phases) = name.strip_prefix("native search phases: ")
                && let Some(count) = phases
                    .split_whitespace()
                    .find_map(|pair| pair.strip_prefix("deferred_rays="))
            {
                seen.fetch_add(count.parse::<usize>().unwrap(), Ordering::Relaxed);
            }
        });
        let context = RunContext {
            progress: Some(progress),
            ..RunContext::default()
        };
        super::parametric::LAZY_RAYS.set(Some(lazy));
        let reduction = reduce(&backend, &wanted, Some(&epsilon), &context);
        super::parametric::LAZY_RAYS.set(None);
        (reduction.unwrap(), deferred.load(Ordering::Relaxed))
    };
    let (eager, none) = run(false);
    let (lazy, deferred) = run(true);
    assert_eq!(none, 0);
    assert!(deferred > 0, "no ray was deferred");
    for target in &wanted {
        let (a, b) = (lazy.expand(target).unwrap(), eager.expand(target).unwrap());
        for key in a.keys().chain(b.keys()).collect::<BTreeSet<_>>() {
            let zero = Atom::new();
            let (x, y) = (a.get(key).unwrap_or(&zero), b.get(key).unwrap_or(&zero));
            assert!((x - y).together().cancel().is_zero(), "{target:?} {key:?}: {x} != {y}");
        }
    }
}

/// Review D5a M2: a level of one sector takes the generic search started
/// ahead for it even when the sector has no bank yet, building the bank the
/// per-sector pass would build; the search is run once and installed, not
/// searched again. A sector with no search started ahead gets no bank here.
#[test]
fn a_level_of_one_sector_takes_its_search_started_ahead_without_a_bank() {
    let (family, _) = crate::benchmarks::paper_two_loop().unwrap();
    let (deformed, _) = family
        .deform(
            symbol!("level_tests::eta"),
            &crate::MassMode::Propagators(vec![4]),
        )
        .unwrap();
    let epsilon = Rational::from((1, 2700));
    let family = deformed.convert_at_epsilon(Some(&epsilon)).unwrap().family;
    let sources = SourceSystem::<9>::from_family_with_lorentz(&family, false).unwrap();
    let sector = [true, true, false, false, true, false, true, false, false];
    let depth = 3;
    let solvers = BTreeMap::from([(
        sector,
        SectorSolver::new(&sources, sector, SectorConfig::default()).unwrap(),
    )]);
    let remaining = vec![(
        sector,
        vec![CoordinateCase::new(std::array::from_fn(|i| Some(i16::from(sector[i])))).unwrap()],
    )];
    let board = Arc::new(parallel::Board::default());
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap());
    board.attach_pool(&pool);
    let shared = parallel::Workers::new(Some(&board), 1);
    let context = RunContext::default();
    for started_ahead in [true, false] {
        let searches = Arc::new(AtomicUsize::new(0));
        let job: Arc<AheadJob<9>> = {
            let (searches, deformed, epsilon) = (searches.clone(), deformed.clone(), epsilon.clone());
            Arc::new(move |(sector, config): &AheadItem<9>| {
                searches.fetch_add(1, Ordering::SeqCst);
                let family = deformed.convert_at_epsilon(Some(&epsilon)).ok()?.family;
                let sources = SourceSystem::<9>::from_family_with_lorentz(&family, false).ok()?;
                let solver = SectorSolver::new(&sources, *sector, config.clone()).ok()?;
                Some(parametric::Bank::search_generic(&solver, depth))
            })
        };
        let mut ahead = AheadGenerics {
            job,
            untaken_panic: Arc::new(|_: &AheadItem<9>, message: &str| panic!("{message}")),
            batches: Vec::new(),
            started: BTreeMap::new(),
        };
        if started_ahead {
            assert_eq!(ahead.start(&shared, vec![(sector, SectorConfig::default())]), 1);
        }
        let mut banks = BTreeMap::new();
        let (prepared, observed) = with(false, None, || {
            prepare_level(
                &remaining,
                &solvers,
                &BTreeMap::new(),
                &mut banks,
                &sources,
                None,
                &shared,
                [0; 32],
                &|| None,
                Some(&ahead),
                depth,
                &context,
            )
        });
        assert_eq!(prepared.unwrap(), 0);
        if started_ahead {
            assert_eq!(observed.banks_built, vec![4]);
            let bank = banks.get_mut(&sector).expect("the level builds the sector's bank");
            assert!(
                !bank.wants_generic(&sources, &solvers[&sector], depth),
                "the search started ahead was not installed"
            );
            assert_eq!(searches.load(Ordering::SeqCst), 1);
            // Taken once: nothing is left for a later level.
            assert!(ahead.take(&sector, &context.cancellation).is_none());
        } else {
            assert!(observed.banks_built.is_empty() && banks.is_empty());
            assert_eq!(searches.load(Ordering::SeqCst), 0);
        }
        drop(ahead);
    }
}

/// D5a: [`parametric_skips`] skips nothing unless enabled (no bounded
/// envelope ran: four-loop `D186`/`D187`), even where every batch crosses
/// into the parallel sector search; enabled, it skips exactly the sectors
/// with a crossing batch of at most `batch_size` cases cut from the cases in
/// their job order, and never screens a sector without cases.
#[test]
fn parametric_skips_screen_job_ordered_batches_only_when_enabled() {
    let case = |first: i16, second: i16| {
        CoordinateCase::<3>::new([Some(first), Some(second), Some(0)]).unwrap()
    };
    let a = [true, false, false];
    let b = [false, true, false];
    let c = [true, true, false];
    let d = [false, false, true];
    let e = [true, false, true];
    let remaining = vec![
        // Small and crossing: skipped.
        (a, vec![case(5, 1)]),
        // Small and not crossing: searched by the bank.
        (b, vec![case(1, 1), case(1, 2)]),
        // A batch crosses once its first powers sum to 5 or more: here only
        // the batch [4, 3] of the cases sorted (descending by the first
        // power) in batches of two; the unsorted batches [3, 1], [1, 1],
        // [4] do not cross.
        (c, vec![case(3, 1), case(1, 1), case(1, 2), case(1, 3), case(4, 1)]),
        // No cases: never screened.
        (d, Vec::new()),
        // Large but no batch crosses.
        (e, vec![case(3, 1), case(1, 1), case(1, 2), case(1, 3)]),
    ];
    let screened = std::cell::RefCell::new(Vec::new());
    let sorted = std::cell::RefCell::new(Vec::new());
    let sort = |sector: &[bool; 3], cases: &mut Vec<CoordinateCase<3>>| -> Result<()> {
        sorted.borrow_mut().push(*sector);
        cases.sort_by_key(|case| std::cmp::Reverse(case.integral().powers()[0].value()));
        Ok(())
    };
    let crosses = |sector: &[bool; 3], cases: &[CoordinateCase<3>]| {
        screened.borrow_mut().push((*sector, cases.len()));
        cases.iter().map(|case| case.integral().powers()[0].value()).sum::<i16>() >= 5
    };
    // Disabled: nothing is sorted, screened or skipped.
    let skipped = parametric_skips(false, 2, &remaining, |_| false, sort, crosses).unwrap();
    assert!(skipped.is_empty());
    assert!(screened.borrow().is_empty() && sorted.borrow().is_empty());
    // Enabled.
    let skipped = parametric_skips(true, 2, &remaining, |_| false, sort, crosses).unwrap();
    assert_eq!(skipped, BTreeSet::from([a, c]));
    assert_eq!(*sorted.borrow(), vec![c, e]);
    assert!(screened.borrow().iter().all(|(sector, len)| *sector != d && *len <= 2));
    // Unsorted, the large sector `c` would not cross.
    let unsorted = parametric_skips(true, 2, &remaining, |_| false, |_, _| Ok(()), crosses).unwrap();
    assert_eq!(unsorted, BTreeSet::from([a]));
    // A batch size of zero is one case per batch, as no batch is empty.
    let single = parametric_skips(true, 0, &remaining, |_| false, sort, crosses).unwrap();
    assert_eq!(single, BTreeSet::from([a]));
    // A failing job order is reported.
    let failing = parametric_skips(
        true,
        2,
        &remaining,
        |_| false,
        |_, _| Err(Error::Reduction("order".into())),
        crosses,
    );
    assert!(matches!(failing, Err(Error::Reduction(_))));
    // Review E2a M3: a sector holding a rank outlier the envelope left
    // (here `c`'s [4, 1]) keeps its parametric search, unscreened.
    screened.borrow_mut().clear();
    let outlier = case(4, 1);
    let kept = parametric_skips(true, 2, &remaining, |case| *case == outlier, sort, crosses).unwrap();
    assert_eq!(kept, BTreeSet::from([a]));
    assert!(screened.borrow().iter().all(|(sector, _)| *sector != c));
}

/// Review D5 L-4: the job loop and `parametric_skips` sort a sector's cases
/// with one helper, `sort_job_cases`: easiest first in the sector's job
/// order (here RustRed's order of sector `[1, 1, 0]`, bubble permutation
/// none), so the screen cuts exactly the job loop's batches.
#[test]
fn the_screen_and_the_job_loop_cut_the_same_batches() {
    let case = |powers: [i16; 3]| CoordinateCase::<3>::new(powers.map(Some)).unwrap();
    let sector = [true, true, false];
    let order = rustred::solver::IntegralOrder::new(sector, [false; 3]);
    let cases = vec![
        case([1, 1, 0]),
        case([2, 1, 0]),
        case([1, 1, -1]),
        case([1, 2, 0]),
        case([3, 1, 0]),
        case([2, 2, 0]),
        case([1, 1, -2]),
    ];
    let mut sorted = cases.clone();
    sort_job_cases(&order, &mut sorted);
    // Easiest first: no case is harder than the next one (`Less` is harder).
    for pair in sorted.windows(2) {
        assert_ne!(
            order.compare(&pair[0].integral(), &pair[1].integral()),
            std::cmp::Ordering::Less,
            "{sorted:?}"
        );
    }
    assert_eq!(sorted[0], case([1, 1, 0]));
    assert_eq!(sorted[sorted.len() - 1], case([1, 1, -2]));
    // The screen sees the job loop's batches, in its order.
    let jobs: Vec<Vec<CoordinateCase<3>>> = sorted.chunks(3).map(<[_]>::to_vec).collect();
    let screened = std::cell::RefCell::new(Vec::new());
    parametric_skips(
        true,
        3,
        &[(sector, cases)],
        |_| false,
        |_, cases| {
            sort_job_cases(&order, cases);
            Ok(())
        },
        |_, batch| {
            screened.borrow_mut().push(batch.to_vec());
            false
        },
    )
    .unwrap();
    assert_eq!(screened.into_inner(), jobs);
}
