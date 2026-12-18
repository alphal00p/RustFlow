use super::*;
use crate::CancellationToken;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

fn token() -> CancellationToken {
    crate::RunContext::default().cancellation
}

/// [`Governor::admits_now`] asked on a thread that holds no admission.
fn elsewhere(governor: &Governor, bytes: usize) -> bool {
    std::thread::scope(|scope| scope.spawn(|| governor.admits_now(bytes)).join().unwrap())
}

fn until(mut done: impl FnMut() -> bool) {
    let deadline = Instant::now() + Duration::from_secs(30);
    while !done() {
        assert!(Instant::now() < deadline, "timed out");
        std::thread::sleep(Duration::from_millis(2));
    }
}

#[test]
fn budgets_parse_from_text() {
    assert_eq!(parse_budget("off"), Some(0));
    assert_eq!(parse_budget("0"), Some(0));
    assert_eq!(parse_budget("1234"), Some(1234));
    assert_eq!(parse_budget("384M"), Some(384 << 20));
    assert_eq!(parse_budget(" 2g "), Some(2 << 30));
    assert_eq!(parse_budget("64k"), Some(64 << 10));
    assert_eq!(parse_budget("-1"), None);
    assert_eq!(parse_budget("lots"), None);
    assert_eq!(parse_budget(""), None);
    assert_eq!(parse_budget("99999999999999999999G"), None);
    // The unit may be spelled out; it stays binary.
    assert_eq!(parse_budget("2GB"), Some(2 << 30));
    assert_eq!(parse_budget("512MiB"), Some(512 << 20));
    assert_eq!(parse_budget("64 kb"), Some(64 << 10));
    assert_eq!(parse_budget("4096B"), Some(4096));
    assert_eq!(parse_budget("OFF"), Some(0));
    assert_eq!(parse_budget("1.5G"), None);
    assert_eq!(parse_budget("unlimited"), None);
    assert_eq!(parse_budget("G"), None);
    assert_eq!(parse_budget("2T"), None);
}

/// An unset or empty variable sets no budget; a value that is set but is
/// not a size is an error that names it, not the default.
#[test]
fn a_set_but_invalid_budget_is_an_error() {
    use std::ffi::OsStr;
    assert_eq!(budget_from(None).unwrap(), None);
    assert_eq!(budget_from(Some(OsStr::new(""))).unwrap(), None);
    assert_eq!(budget_from(Some(OsStr::new("  "))).unwrap(), None);
    assert_eq!(budget_from(Some(OsStr::new("off"))).unwrap(), Some(0));
    assert_eq!(budget_from(Some(OsStr::new("2GB"))).unwrap(), Some(2 << 30));
    for invalid in ["1.5G", "unlimited", "none", "-1"] {
        match budget_from(Some(OsStr::new(invalid))) {
            Err(Error::InvalidInput(message)) => {
                assert!(message.contains(BUDGET_VARIABLE) && message.contains(invalid), "{message}")
            }
            other => panic!("{invalid}: {other:?}"),
        }
    }
}

/// A request's budget wins over the variable's, which wins over the
/// default; the record names which one a fit used.
#[test]
fn a_requested_budget_wins_over_the_variable() {
    use crate::{MemoryBudget, MemoryBudgetSource as Source};
    let budget = |bytes, source| MemoryBudget { bytes, source };
    let unread = || -> usize { panic!("the default is read only when nothing sets a budget") };
    assert_eq!(choose_budget(Some(0), Some(2 << 30), unread), budget(0, Source::Request));
    assert_eq!(choose_budget(Some(1 << 30), None, unread), budget(1 << 30, Source::Request));
    assert_eq!(choose_budget(None, Some(0), unread), budget(0, Source::Environment));
    assert_eq!(choose_budget(None, None, || DEFAULT_BUDGET), budget(DEFAULT_BUDGET, Source::Default));
    // A default sized from the memory ceiling is still the default.
    assert_eq!(choose_budget(None, None, || 12 << 30), budget(12 << 30, Source::Default));
    let dags = crate::reduction::SymbolicDags::for_workers(4, budget(3 << 20, Source::Request));
    assert_eq!(dags.governor().memory_budget(), budget(3 << 20, Source::Request));
    assert_eq!(dags.governor().budget(), 3 << 20);
}

/// The default is half the memory ceiling, between 2 GiB and 20 GiB; 2 GiB
/// when the ceiling is unknown.
#[test]
fn the_default_budget_is_half_the_memory_ceiling() {
    const GIB: u64 = 1 << 30;
    assert_eq!(default_budget(None), DEFAULT_BUDGET);
    assert_eq!(default_budget(Some(0)), DEFAULT_BUDGET);
    assert_eq!(default_budget(Some(3 * GIB)), DEFAULT_BUDGET);
    assert_eq!(default_budget(Some(4 * GIB)), 2 << 30);
    assert_eq!(default_budget(Some(20_000_000_000)), 10_000_000_000);
    assert_eq!(default_budget(Some(24 * GIB)), 12 << 30);
    assert_eq!(default_budget(Some(28 * GIB)), 14 << 30);
    assert_eq!(default_budget(Some(40 * GIB)), MAX_DEFAULT_BUDGET);
    assert_eq!(default_budget(Some(512 * GIB)), MAX_DEFAULT_BUDGET);
    assert_eq!(default_budget(Some(u64::MAX)), MAX_DEFAULT_BUDGET);
}

/// The ceiling is the least of `MemTotal` and the limits of the process's
/// cgroup and its ancestors; `max` and unreadable files set none.
#[test]
fn the_memory_ceiling_is_the_tightest_cgroup_limit() {
    use std::collections::HashMap;
    const GIB: u64 = 1 << 30;
    let meminfo = format!("MemTotal:       {} kB\nMemFree:         1024 kB\n", 64 * GIB / 1024);
    let files = |entries: &[(&str, String)]| -> HashMap<String, String> {
        entries.iter().map(|(path, text)| ((*path).to_owned(), text.clone())).collect()
    };
    let ceiling = |cgroup: &str, meminfo: Option<&str>, files: &HashMap<String, String>| {
        ceiling_from(Some(cgroup), meminfo, &|path: &str| files.get(path).cloned())
    };
    let none = HashMap::new();
    // No cgroup limit: the machine's memory.
    assert_eq!(ceiling("0::/user.slice/run.scope\n", Some(&meminfo), &none), Some(64 * GIB));
    // The scope's own limit, below an unlimited parent and the machine.
    let scope = files(&[
        ("/sys/fs/cgroup/user.slice/run.scope/memory.max", format!("{}\n", 20 * GIB)),
        ("/sys/fs/cgroup/user.slice/memory.max", "max\n".to_owned()),
    ]);
    assert_eq!(ceiling("0::/user.slice/run.scope\n", Some(&meminfo), &scope), Some(20 * GIB));
    // An ancestor's tighter limit wins over the scope's.
    let ancestor = files(&[
        ("/sys/fs/cgroup/user.slice/run.scope/memory.max", format!("{}\n", 20 * GIB)),
        ("/sys/fs/cgroup/user.slice/memory.max", format!("{}\n", 8 * GIB)),
    ]);
    assert_eq!(ceiling("0::/user.slice/run.scope/\n", Some(&meminfo), &ancestor), Some(8 * GIB));
    // A limit above the machine's memory leaves the machine's.
    let loose = files(&[("/sys/fs/cgroup/a/memory.max", format!("{}", 128 * GIB))]);
    assert_eq!(ceiling("0::/a\n", Some(&meminfo), &loose), Some(64 * GIB));
    // Without `/proc/meminfo` the cgroup limit alone.
    assert_eq!(ceiling("0::/user.slice/run.scope\n", None, &scope), Some(20 * GIB));
    // cgroup v1: the memory controller's limit; its "unlimited" is a huge
    // number that the machine's memory bounds.
    let v1 = files(&[
        ("/sys/fs/cgroup/memory/job/memory.limit_in_bytes", format!("{}\n", 6 * GIB)),
        ("/sys/fs/cgroup/memory/free/memory.limit_in_bytes", "9223372036854771712\n".to_owned()),
    ]);
    let cgroup_v1 = "12:cpu,cpuacct:/job\n4:memory:/job\n1:name=systemd:/job\n";
    assert_eq!(ceiling(cgroup_v1, Some(&meminfo), &v1), Some(6 * GIB));
    assert_eq!(ceiling("4:memory:/free\n", Some(&meminfo), &v1), Some(64 * GIB));
    // cgroup v1 ancestors (Review E5 M2): a limit set on a parent of the
    // process's memory cgroup, and a container's own limit, which it sees
    // at the root of the hierarchy while `/proc/self/cgroup` names the
    // host's path, which does not exist inside it.
    let v1_parent = files(&[
        (
            "/sys/fs/cgroup/memory/slurm/uid_1/job_7/memory.limit_in_bytes",
            "9223372036854771712\n".to_owned(),
        ),
        ("/sys/fs/cgroup/memory/slurm/uid_1/memory.limit_in_bytes", format!("{}\n", 12 * GIB)),
        ("/sys/fs/cgroup/memory/slurm/memory.limit_in_bytes", format!("{}\n", 40 * GIB)),
    ]);
    assert_eq!(
        ceiling("4:memory:/slurm/uid_1/job_7/step_0\n", Some(&meminfo), &v1_parent),
        Some(12 * GIB)
    );
    let container = files(&[(
        "/sys/fs/cgroup/memory/memory.limit_in_bytes",
        format!("{}\n", 28 * GIB),
    )]);
    let docker = "11:memory:/docker/0123abcd\n10:cpu,cpuacct:/docker/0123abcd\n";
    assert_eq!(ceiling(docker, Some(&meminfo), &container), Some(28 * GIB));
    assert_eq!(ceiling(docker, None, &container), Some(28 * GIB));
    // Nothing readable: unknown.
    assert_eq!(ceiling("", None, &none), None);
    assert_eq!(ceiling_from(None, Some("MemTotal: lots kB\n"), &|_: &str| None), None);
}

#[test]
fn reservations_return_their_bytes_on_every_path() {
    let governor = Arc::new(Governor::new(100, None));
    let held = governor.admit(Phase::Replay, || 60, &token()).unwrap();
    assert_eq!(governor.reserved(), 60);
    assert!(elsewhere(&governor, 10));
    drop(held);
    assert_eq!(governor.reserved(), 0);
    // A panic while holding returns the bytes too.
    let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _held = governor.admit(Phase::Compile, || 70, &token()).unwrap();
        panic!("inside an admitted phase");
    }));
    assert!(unwound.is_err());
    assert_eq!(governor.reserved(), 0);
    assert_eq!(HELD.with(Cell::get), 0);
    // Resizing moves the accounting, never below zero.
    let mut held = governor.admit(Phase::Transport, || 10, &token()).unwrap();
    assert_eq!((held.phase(), held.bytes()), (Phase::Transport, 10));
    held.resize(40);
    assert_eq!(governor.reserved(), 40);
    held.resize(5);
    assert_eq!(governor.reserved(), 5);
    drop(held);
    assert_eq!(governor.reserved(), 0);
    let stats = governor.stats();
    assert_eq!(stats.admissions[Phase::Replay.index()], 1);
    assert_eq!(stats.peak_reserved, 70);
    assert_eq!(stats.waits, [0; PHASES]);
}

#[test]
fn admission_waits_until_the_estimate_fits() {
    let governor = Arc::new(Governor::new(100, None));
    let first = governor.admit(Phase::Replay, || 80, &token()).unwrap();
    assert!(elsewhere(&governor, 20));
    assert!(!elsewhere(&governor, 21));
    let admitted = AtomicBool::new(false);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let _second = governor.admit(Phase::FrobeniusStream, || 30, &token()).unwrap();
            admitted.store(true, Ordering::SeqCst);
        });
        std::thread::sleep(Duration::from_millis(100));
        assert!(!admitted.load(Ordering::SeqCst), "admitted past the budget");
        drop(first);
        until(|| admitted.load(Ordering::SeqCst));
    });
    let stats = governor.stats();
    assert_eq!(stats.waits[Phase::FrobeniusStream.index()], 1);
    assert_eq!(stats.overdrafts, 0);
    assert_eq!(governor.reserved(), 0);
}

#[test]
fn a_request_larger_than_the_budget_runs_alone() {
    let governor = Arc::new(Governor::new(100, None));
    // Alone, it starts at once.
    let huge = governor.admit(Phase::Build, || 1000, &token()).unwrap();
    assert_eq!(governor.reserved(), 1000);
    assert!(!elsewhere(&governor, 1));
    drop(huge);
    // Behind a running admission it waits for it, and then runs.
    let small = governor.admit(Phase::Replay, || 10, &token()).unwrap();
    let admitted = AtomicBool::new(false);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let _huge = governor.admit(Phase::Build, || 1000, &token()).unwrap();
            admitted.store(true, Ordering::SeqCst);
        });
        std::thread::sleep(Duration::from_millis(50));
        assert!(!admitted.load(Ordering::SeqCst));
        drop(small);
        until(|| admitted.load(Ordering::SeqCst));
    });
    assert!(governor.stats().overdrafts >= 2);
}

#[test]
fn waiters_are_admitted_in_arrival_order() {
    let governor = Arc::new(Governor::new(100, None));
    let first = governor.admit(Phase::Replay, || 100, &token()).unwrap();
    let order = Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for k in 0..6 {
            // Each waiter enters the queue after the previous one; each
            // needs the whole budget, so they run one after another.
            until(|| governor.lock().queue.len() == k);
            let (governor, order) = (&governor, &order);
            scope.spawn(move || {
                let held = governor.admit(Phase::Replay, || 100, &token()).unwrap();
                order.lock().unwrap().push(k);
                std::thread::sleep(Duration::from_millis(2));
                drop(held);
            });
        }
        until(|| governor.lock().queue.len() == 6);
        drop(first);
    });
    assert_eq!(*order.lock().unwrap(), vec![0, 1, 2, 3, 4, 5]);
}

/// Work under way goes first: waiters whose threads hold a charge are
/// admitted before earlier waiters that hold none, each kind in arrival
/// order (D0471's endpoint flows, which waited for their refined bases with
/// their streamed digests charged while new streams took the budget).
#[test]
fn work_under_way_is_admitted_before_new_work() {
    let governor = Arc::new(Governor::new(100, None));
    let first = governor.admit(Phase::Replay, || 100, &token()).unwrap();
    let order = Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for (k, under_way) in [(0, false), (1, false), (2, true), (3, true)] {
            until(|| governor.lock().queue.len() == k);
            let (governor, order) = (&governor, &order);
            scope.spawn(move || {
                let kept = under_way.then(|| governor.charge(Phase::FrobeniusStream, 1));
                assert_eq!(finishing(), under_way);
                let held = governor.admit(Phase::Replay, || 90, &token()).unwrap();
                order.lock().unwrap().push(k);
                std::thread::sleep(Duration::from_millis(2));
                drop(held);
                drop(kept);
                assert!(!finishing());
            });
        }
        until(|| governor.lock().queue.len() == 4);
        assert_eq!(
            governor.lock().queue.iter().map(|&(_, ahead)| ahead).collect::<Vec<_>>(),
            [true, true, false, false]
        );
        drop(first);
    });
    assert_eq!(*order.lock().unwrap(), vec![2, 3, 0, 1]);
    assert_eq!(governor.stats().ahead, 2);
    assert_eq!(governor.reserved(), 0);
    // A kept admission is work under way too, until it is returned.
    let kept = governor.admit(Phase::FrobeniusStream, || 10, &token()).unwrap();
    assert!(!finishing());
    let kept = kept.into_charge();
    assert!(finishing());
    drop(kept);
    assert!(!finishing());
}

/// A small request that would fit, above the tiny admissions' share of the
/// budget ([`TINY_SHARE`]; here 1 byte), does not pass a larger one waiting
/// ahead of it, which would otherwise starve.
#[test]
fn a_small_request_never_passes_an_older_waiter() {
    let governor = Arc::new(Governor::new(100, None));
    let first = governor.admit(Phase::Replay, || 50, &token()).unwrap();
    let (large, small) = (AtomicBool::new(false), AtomicBool::new(false));
    std::thread::scope(|scope| {
        let (governor, large, small) = (&governor, &large, &small);
        scope.spawn(move || {
            let _held = governor.admit(Phase::Replay, || 60, &token()).unwrap();
            large.store(true, Ordering::SeqCst);
            until(|| small.load(Ordering::SeqCst));
        });
        until(|| governor.lock().queue.len() == 1);
        scope.spawn(move || {
            let _held = governor.admit(Phase::Compile, || 10, &token()).unwrap();
            small.store(true, Ordering::SeqCst);
        });
        until(|| governor.lock().queue.len() == 2);
        std::thread::sleep(Duration::from_millis(100));
        assert!(!small.load(Ordering::SeqCst), "the small request passed");
        assert!(!large.load(Ordering::SeqCst));
        drop(first);
        until(|| large.load(Ordering::SeqCst) && small.load(Ordering::SeqCst));
    });
    assert_eq!(governor.reserved(), 0);
}

/// A tiny request ([`TINY_ADMISSION`]) that fits passes a waiter that does
/// not (D0471's 151 kB compiles behind 1.2 GB endpoint streams), while the
/// tiny admissions that passed hold at most a [`TINY_SHARE`]th of the
/// budget; a request above [`TINY_ADMISSION`] keeps its turn. Tiny
/// admissions do not run: once the admission that came through the queue
/// ends, the first waiter starts although it does not fit next to the tiny
/// ones still held, and the tiny request queued behind it then waits its
/// turn. No waiter starves.
#[test]
fn a_tiny_request_passes_waiters_without_starving_them() {
    const MIB: usize = 1 << 20;
    // A 16 MiB share for the tiny admissions.
    let governor = Arc::new(Governor::new(1024 * MIB, None));
    let first = governor.admit(Phase::FrobeniusStream, || 900 * MIB, &token()).unwrap();
    let (streamed, release) = (AtomicBool::new(false), AtomicBool::new(false));
    // Reads of each admission's estimate, one per admission check: a request
    // is queued before its first check, so the test goes on only once that
    // check is made (on a loaded host a thread may make it late).
    let reads: [AtomicUsize; 5] = Default::default();
    std::thread::scope(|scope| {
        let (governor, streamed, release, reads) = (&governor, &streamed, &release, &reads);
        // An admission of `bytes` on a thread of its own, its estimate's
        // reads counted at `k`, held until released; it sends whether it
        // waited.
        let admit = move |phase: Phase, bytes: usize, k: usize| {
            let (sender, receiver) = std::sync::mpsc::channel();
            scope.spawn(move || {
                let estimate = || {
                    reads[k].fetch_add(1, Ordering::SeqCst);
                    bytes
                };
                let held = governor.admit(phase, estimate, &token()).unwrap();
                sender.send(held.waited()).unwrap();
                until(|| release.load(Ordering::SeqCst));
                drop(held);
            });
            receiver
        };
        let checked = |k: usize| until(|| reads[k].load(Ordering::SeqCst) > 0);
        // A stream that fits neither next to the first one nor, later, next
        // to the tiny admissions.
        scope.spawn(move || {
            let estimate = || {
                reads[0].fetch_add(1, Ordering::SeqCst);
                1020 * MIB
            };
            let held = governor.admit(Phase::FrobeniusStream, estimate, &token()).unwrap();
            assert!(held.waited());
            streamed.store(true, Ordering::SeqCst);
            until(|| release.load(Ordering::SeqCst));
        });
        checked(0);
        assert_eq!(governor.waiting(), 1);
        assert!(elsewhere(governor, TINY_ADMISSION) && !elsewhere(governor, TINY_ADMISSION + 1));
        // Two tiny compiles pass the stream at once and fill the share.
        assert!(!admit(Phase::Compile, TINY_ADMISSION, 1).recv().unwrap());
        assert!(!admit(Phase::Compile, TINY_ADMISSION, 2).recv().unwrap());
        assert_eq!(governor.lock().tiny, 16 * MIB as u128);
        assert!(!elsewhere(governor, 1));
        // The share is full: a third tiny request waits its turn, as does a
        // request above the tiny size that would fit.
        let third = admit(Phase::Compile, MIB, 3);
        checked(3);
        let small = admit(Phase::Replay, TINY_ADMISSION + 1, 4);
        checked(4);
        assert_eq!(governor.waiting(), 3);
        std::thread::sleep(Duration::from_millis(50));
        assert!(third.try_recv().is_err() && small.try_recv().is_err());
        assert!(!streamed.load(Ordering::SeqCst));
        let stats = governor.stats();
        assert_eq!((stats.passed, stats.peak_running), (2, 1));
        // Once the first admission ends no admission runs: the stream starts
        // next to the tiny ones still held, past the budget.
        drop(first);
        until(|| streamed.load(Ordering::SeqCst));
        assert_eq!(governor.reserved(), 1036 * MIB);
        assert_eq!(governor.waiting(), 2);
        assert!(third.try_recv().is_err());
        release.store(true, Ordering::SeqCst);
        assert!(third.recv().unwrap());
        assert!(small.recv().unwrap());
    });
    let state = governor.lock();
    assert_eq!((state.reserved, state.running, state.tiny, state.queue.len()), (0, 0, 0, 0));
    assert_eq!(state.stats.overdrafts, 1);
}

/// Review E7 L1: a tiny admission that passed the waiters stays within the
/// tiny share. It does not make its thread's later admissions immediate: a
/// large one queues and waits for room as any other. Once it grows past
/// [`TINY_ADMISSION`], or past the tiny share, it counts as running (an
/// overdraft if it takes the reserved bytes past the budget), and its
/// thread's admissions are immediate again; every byte is returned.
#[test]
fn a_tiny_admission_neither_opens_a_large_one_nor_grows_past_its_share() {
    const MIB: usize = 1 << 20;
    // A 4 MiB share for the tiny admissions.
    let governor = Arc::new(Governor::new(256 * MIB, None));
    let (release, later) = (AtomicBool::new(false), AtomicBool::new(false));
    std::thread::scope(|scope| {
        let (governor, release, later) = (&governor, &release, &later);
        let (sender, admitted) = std::sync::mpsc::channel();
        scope.spawn(move || {
            let held = governor.admit(Phase::FrobeniusStream, || 250 * MIB, &token()).unwrap();
            sender.send(()).unwrap();
            until(|| release.load(Ordering::SeqCst));
            drop(held);
        });
        admitted.recv().unwrap();
        let mut tiny = governor.admit(Phase::Compile, || MIB, &token()).unwrap();
        assert!(tiny.tiny && !tiny.running);
        {
            let state = governor.lock();
            assert_eq!((state.running, state.tiny), (1, MIB as u128));
        }
        // Not immediate on its thread: 100 MiB does not fit next to the
        // first admission, so it waits until that one ends.
        assert!(!governor.admits_now(100 * MIB));
        scope.spawn(move || {
            until(|| governor.waiting() == 1);
            release.store(true, Ordering::SeqCst);
        });
        let large = governor.admit(Phase::Replay, || 100 * MIB, &token()).unwrap();
        assert!(large.waited());
        drop(large);
        // Two more tiny admissions fill the share; one of them grows past it.
        let other = governor.admit(Phase::Compile, || 2 * MIB, &token()).unwrap();
        let mut grown = governor.admit(Phase::Compile, || MIB, &token()).unwrap();
        assert!(other.tiny && grown.tiny);
        assert_eq!(governor.lock().tiny, 4 * MIB as u128);
        grown.resize(MIB / 2);
        assert!(grown.tiny);
        assert_eq!(governor.lock().tiny, 7 * MIB as u128 / 2);
        grown.resize(2 * MIB);
        assert!(!grown.tiny && grown.running);
        {
            let state = governor.lock();
            assert_eq!((state.tiny, state.running), (3 * MIB as u128, 1));
        }
        drop(grown);
        drop(other);
        // Past the tiny size and the budget: it runs, an overdraft.
        let overdrafts = governor.stats().overdrafts;
        let (sender, admitted) = std::sync::mpsc::channel();
        scope.spawn(move || {
            let held = governor.admit(Phase::FrobeniusStream, || 250 * MIB, &token()).unwrap();
            sender.send(()).unwrap();
            until(|| later.load(Ordering::SeqCst));
            drop(held);
        });
        admitted.recv().unwrap();
        assert!(!governor.admits_now(usize::MAX));
        tiny.resize(TINY_ADMISSION + 1);
        assert!(!tiny.tiny && tiny.running);
        {
            let state = governor.lock();
            assert_eq!((state.tiny, state.running), (0, 2));
            assert_eq!(state.stats.overdrafts, overdrafts + 1);
        }
        // Running now: its thread's admissions are immediate again.
        assert!(governor.admits_now(usize::MAX));
        tiny.resize(MIB);
        assert!(!tiny.tiny && tiny.running);
        later.store(true, Ordering::SeqCst);
        drop(tiny);
    });
    let state = governor.lock();
    assert_eq!((state.reserved, state.running, state.tiny, state.queue.len()), (0, 0, 0, 0));
    assert_eq!((HELD.with(Cell::get), TINY.with(Cell::get)), (0, 0));
}

#[test]
fn admissions_inside_admissions_never_wait() {
    let governor = Arc::new(Governor::new(100, None));
    let outer = governor.admit(Phase::FrobeniusStream, || 100, &token()).unwrap();
    // The budget is full, yet a nested admission on the same thread is
    // granted at once (it is still counted).
    let inner = governor.admit(Phase::Replay, || 50, &token()).unwrap();
    assert_eq!(governor.reserved(), 150);
    drop(inner);
    drop(outer);
    let stats = governor.stats();
    assert_eq!(stats.nested, 1);
    assert_eq!(stats.waits, [0; PHASES]);
    assert_eq!(HELD.with(Cell::get), 0);
}

/// Two holders that each want more cannot deadlock: nested requests are
/// granted, and a waiter holds nothing.
#[test]
fn holders_that_want_more_do_not_deadlock() {
    let governor = Arc::new(Governor::new(100, None));
    let done = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..8 {
            scope.spawn(|| {
                for _ in 0..50 {
                    let outer = governor.admit(Phase::Compile, || 60, &token()).unwrap();
                    let inner = governor.admit(Phase::Transport, || 60, &token()).unwrap();
                    drop(inner);
                    drop(outer);
                }
                done.fetch_add(1, Ordering::SeqCst);
            });
        }
    });
    assert_eq!(done.load(Ordering::SeqCst), 8);
    assert_eq!(governor.reserved(), 0);
    // Never more than one 60-byte admission ran at once outside nesting.
    assert_eq!(governor.stats().peak_running, 1);
}

/// Charges count, but cannot stall the queue: once no admitted phase
/// runs, the oldest waiter is admitted whatever is charged. A charge
/// holder may itself wait.
#[test]
fn charges_never_stall_the_queue() {
    let governor = Arc::new(Governor::new(100, None));
    let charged = governor.charge(Phase::FrobeniusBasis, 500);
    assert_eq!(HELD.with(Cell::get), 0);
    // No admitted phase runs: admitted at once, though over budget.
    let first = governor.admit(Phase::Replay, || 10, &token()).unwrap();
    assert!(!elsewhere(&governor, 10));
    let admitted = AtomicBool::new(false);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let _second = governor.admit(Phase::Replay, || 10, &token()).unwrap();
            admitted.store(true, Ordering::SeqCst);
        });
        std::thread::sleep(Duration::from_millis(50));
        assert!(!admitted.load(Ordering::SeqCst));
        drop(first);
        until(|| admitted.load(Ordering::SeqCst));
    });
    drop(charged);
    assert_eq!(governor.reserved(), 0);
    assert_eq!(governor.stats().charges, 1);
}

#[test]
fn a_cancelled_waiter_leaves_the_queue() {
    let governor = Arc::new(Governor::new(100, None));
    let first = governor.admit(Phase::Replay, || 100, &token()).unwrap();
    let context = crate::RunContext::default();
    let cancelled = AtomicBool::new(false);
    std::thread::scope(|scope| {
        let (governor, context, cancelled) = (&governor, &context, &cancelled);
        scope.spawn(move || {
            let result = governor.admit(Phase::Replay, || 50, &context.cancellation);
            assert!(matches!(result, Err(Error::Cancelled)), "{:?}", result.err());
            cancelled.store(true, Ordering::SeqCst);
        });
        until(|| governor.lock().queue.len() == 1);
        // A later waiter queues behind it.
        let later = scope.spawn(move || {
            governor
                .admit(Phase::Replay, || 50, &token())
                .map(|held| held.bytes())
        });
        until(|| governor.lock().queue.len() == 2);
        context.cancellation.cancel();
        until(|| cancelled.load(Ordering::SeqCst));
        // The cancelled ticket is gone: the later waiter is the head and is
        // admitted when the first holder leaves.
        until(|| governor.lock().queue.len() == 1);
        drop(first);
        assert_eq!(later.join().unwrap().unwrap(), 50);
    });
    assert_eq!(governor.reserved(), 0);
    assert!(governor.lock().queue.is_empty());
}

#[test]
fn a_waiter_that_unwinds_leaves_the_queue() {
    let governor = Arc::new(Governor::new(100, None));
    let first = governor.admit(Phase::Replay, || 100, &token()).unwrap();
    std::thread::scope(|scope| {
        let governor = &governor;
        let panicking = scope.spawn(move || {
            let calls = AtomicUsize::new(0);
            let _ = governor.admit(
                Phase::Replay,
                || {
                    // The estimate panics on its second reading, while waiting.
                    if calls.fetch_add(1, Ordering::SeqCst) > 0 {
                        panic!("estimate failed");
                    }
                    50
                },
                &token(),
            );
        });
        assert!(panicking.join().is_err());
    });
    assert!(governor.lock().queue.is_empty());
    drop(first);
    // The governor still admits after the poisoned lock.
    let again = governor.admit(Phase::Replay, || 100, &token()).unwrap();
    assert_eq!(governor.reserved(), 100);
    drop(again);
}

#[test]
fn an_estimate_is_reread_while_waiting() {
    let governor = Arc::new(Governor::new(100, None));
    let first = governor.admit(Phase::Replay, || 90, &token()).unwrap();
    let estimate = AtomicUsize::new(50);
    let admitted = AtomicBool::new(false);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let held = governor
                .admit(Phase::Replay, || estimate.load(Ordering::SeqCst), &token())
                .unwrap();
            assert_eq!(held.bytes(), 10);
            admitted.store(true, Ordering::SeqCst);
        });
        std::thread::sleep(Duration::from_millis(50));
        assert!(!admitted.load(Ordering::SeqCst));
        // The waiter's working set shrinks (its replay will be skipped):
        // it now fits next to the first.
        estimate.store(10, Ordering::SeqCst);
        governor.released.notify_all();
        until(|| admitted.load(Ordering::SeqCst));
    });
    drop(first);
}

#[test]
fn a_disabled_governor_admits_everything_at_once() {
    let governor = Arc::new(Governor::new(0, None));
    let a = governor.admit(Phase::Replay, || 1 << 40, &token()).unwrap();
    let b = std::thread::scope(|scope| {
        scope
            .spawn(|| {
                governor
                    .admit(Phase::Replay, || 1 << 40, &token())
                    .map(|held| held.bytes())
            })
            .join()
            .unwrap()
    })
    .unwrap();
    assert_eq!(b, 1 << 40);
    assert!(governor.admits_now(usize::MAX));
    drop(a);
    let stats = governor.stats();
    assert_eq!((stats.overdrafts, stats.nested), (0, 0));
}

/// Waiters help with offered work, and offered work that asks for an
/// admission while the budget is exhausted is granted at once: the owner
/// that offered it can finish.
#[test]
fn waiters_help_and_offered_work_is_never_stalled() {
    use crate::native::parallel::{Board, Workers};
    let board = Arc::new(Board::default());
    let governor = Arc::new(Governor::new(100, Some(board.clone())));
    let owner = governor.admit(Phase::Replay, || 100, &token()).unwrap();
    let helped = AtomicUsize::new(0);
    let waiter_done = AtomicBool::new(false);
    std::thread::scope(|scope| {
        let (governor, helped, waiter_done) = (&governor, &helped, &waiter_done);
        scope.spawn(move || {
            let _held = governor.admit(Phase::Compile, || 50, &token()).unwrap();
            waiter_done.store(true, Ordering::SeqCst);
        });
        until(|| governor.lock().queue.len() == 1);
        // The owner offers items; each asks for an admission of its own.
        // It offers them again until the waiter has taken one: on a loaded
        // host the waiter may not be scheduled within one list.
        let workers = Workers::new(Some(&board), 1);
        let items = (0..128).collect::<Vec<_>>();
        let deadline = Instant::now() + Duration::from_secs(30);
        while helped.load(Ordering::SeqCst) == 0 {
            assert!(Instant::now() < deadline, "the waiter never helped");
            let out = workers.map(&items, |k| {
                let held = governor.admit(Phase::Replay, || 30, &token()).unwrap();
                if !std::thread::current().name().is_some_and(|n| n.contains("waiters_help")) {
                    helped.fetch_add(1, Ordering::SeqCst);
                }
                std::thread::sleep(Duration::from_millis(1));
                drop(held);
                k * 2
            });
            assert_eq!(out, items.iter().map(|k| k * 2).collect::<Vec<_>>());
        }
        drop(owner);
        until(|| waiter_done.load(Ordering::SeqCst));
    });
    assert_eq!(governor.reserved(), 0);
    assert!(helped.load(Ordering::SeqCst) > 0, "the waiter never helped");
}

/// A fit computes the same values with admission control off and with a
/// budget of one byte, under which every admitted phase waits until none
/// other runs; every reservation is returned when the fit ends.
#[test]
fn fits_do_not_depend_on_the_budget() {
    use crate::{FlowOptions, Integral, IntegralFamily, KinematicPoint, Propagator, RunContext};
    use symbolica::prelude::*;
    let family = IntegralFamily {
        name: "governed_tadpole".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator {
            constant: Atom::num(-1),
            scalar_products: vec![Atom::num(1)],
        }],
        physical_propagators: 1,
        epsilon: symbol!("eps"),
        dimension: 4,
    };
    let options = FlowOptions {
        workers: 3,
        ..Default::default()
    };
    let backend = crate::reduction::RustRedBackend::default();
    let run = |budget: usize| {
        TEST_BUDGET.with(|b| b.set(Some(budget)));
        CREATED.with(|c| c.borrow_mut().clear());
        let combination = std::collections::BTreeMap::from([
            (Integral(vec![1]), Atom::num(1)),
            (Integral(vec![2]), Atom::num(3)),
        ]);
        let result = crate::solve_integral_combinations(
            &[(family.clone(), combination)],
            &KinematicPoint::default(),
            0,
            &options,
            &backend,
            &RunContext::default(),
        )
        .unwrap();
        TEST_BUDGET.with(|b| b.set(None));
        let mut result = result;
        if let Some(record) = result.epsilon_fit.as_mut() {
            assert_eq!(record.memory_budget.map(|m| m.bytes), Some(budget));
            record.memory_budget = None;
        }
        (format!("{result:?}"), CREATED.with(|c| c.take()))
    };
    let (free, governors) = run(0);
    assert_eq!(governors.len(), 1);
    assert_eq!(governors[0].stats().waits, [0; PHASES]);
    let (tight, governors) = run(1);
    assert_eq!(free, tight);
    assert_eq!(governors.len(), 1);
    let stats = governors[0].stats();
    // Bases, compiles and transports of every sample were admitted, at
    // most one at a time outside nesting, and all returned their bytes.
    for phase in [Phase::FrobeniusBasis, Phase::Compile, Phase::Transport] {
        assert!(stats.admissions[phase.index()] > 0, "{phase:?}: {stats:?}");
    }
    assert_eq!(stats.peak_running, 1, "{stats:?}");
    assert_eq!(governors[0].reserved(), 0);
}

/// The same on a two-loop sampled fit with three workers, whose samples
/// share one reduction graph and whose flows also stream bases and keep
/// what they retain of them charged.
#[test]
fn sampled_two_loop_fits_do_not_depend_on_the_budget() {
    use crate::{FlowOptions, Integral, IntegralFamily, KinematicPoint, Propagator, RunContext};
    use symbolica::prelude::*;
    let family = IntegralFamily {
        name: "governed_sunset".into(),
        loops: vec!["k".into(), "l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(3), &[]).unwrap(),
            Propagator::quadratic(&[0, 1], &[], Atom::num(2), &[]).unwrap(),
            Propagator::quadratic(&[1, 1], &[], Atom::one(), &[]).unwrap(),
        ],
        physical_propagators: 3,
        epsilon: symbol!("governed_sunset::eps"),
        dimension: 4,
    };
    let options = FlowOptions {
        workers: 3,
        sampled_reduction: true,
        ..Default::default()
    };
    let backend = crate::reduction::RustRedBackend::default();
    let run = |budget: usize| {
        TEST_BUDGET.with(|b| b.set(Some(budget)));
        CREATED.with(|c| c.borrow_mut().clear());
        let combination = std::collections::BTreeMap::from([
            (Integral(vec![1, 1, 1]), Atom::num(1)),
            (Integral(vec![2, 1, 1]), Atom::num(3)),
        ]);
        let result = crate::solve_integral_combinations(
            &[(family.clone(), combination)],
            &KinematicPoint::default(),
            0,
            &options,
            &backend,
            &RunContext::default(),
        );
        TEST_BUDGET.with(|b| b.set(None));
        // The fit records the budget it shared; the rest is the values.
        let mut fit = result.unwrap();
        let record = fit.epsilon_fit.as_mut().unwrap();
        assert_eq!(record.memory_budget.map(|m| m.bytes), Some(budget));
        record.memory_budget = None;
        (format!("{fit:?}"), CREATED.with(|c| c.take()))
    };
    let (free, governors) = run(0);
    assert_eq!(governors.len(), 1);
    assert_eq!(governors[0].stats().waits, [0; PHASES]);
    let (tight, governors) = run(1);
    assert_eq!(free, tight);
    assert_eq!(governors.len(), 1);
    let stats = governors[0].stats();
    for phase in [Phase::FrobeniusStream, Phase::FrobeniusBasis, Phase::Compile, Phase::Transport] {
        assert!(stats.admissions[phase.index()] > 0, "{phase:?}: {stats:?}");
    }
    assert!(stats.charges > 0, "{stats:?}");
    assert_eq!(stats.peak_running, 1, "{stats:?}");
    assert_eq!(governors[0].reserved(), 0);
}

/// An admission kept as a charge still counts its bytes, but no longer
/// runs: a waiter is admitted once no admitted phase runs, and the charge
/// returns its bytes when dropped.
#[test]
fn an_admission_kept_as_a_charge_counts_but_does_not_run() {
    let governor = Arc::new(Governor::new(100, None));
    let admitted = governor.admit(Phase::FrobeniusStream, || 90, &token()).unwrap();
    assert_eq!(HELD.with(Cell::get), 1);
    let charged = admitted.into_charge();
    assert_eq!(HELD.with(Cell::get), 0);
    assert_eq!(governor.reserved(), 90);
    assert_eq!((charged.phase(), charged.bytes()), (Phase::FrobeniusStream, 90));
    // Nothing runs: a request that does not fit next to the charge starts.
    assert!(elsewhere(&governor, 50));
    let next = std::thread::scope(|scope| {
        scope
            .spawn(|| governor.admit(Phase::Compile, || 50, &token()).map(|r| r.waited()))
            .join()
            .unwrap()
    });
    assert_eq!(next.unwrap(), false);
    drop(charged);
    assert_eq!(governor.reserved(), 0);
    let stats = governor.stats();
    assert_eq!((stats.charges, stats.overdrafts), (1, 1));
}

/// The report's accounting of charges: the most bytes charged at once
/// (charges taken directly, admissions kept as charges and their resizes),
/// returned on drop, and the largest estimate of each phase.
#[test]
fn charges_and_largest_estimates_are_accounted() {
    let governor = Arc::new(Governor::new(1000, None));
    let mut kept = governor
        .admit(Phase::FrobeniusStream, || 300, &token())
        .unwrap()
        .into_charge();
    let direct = governor.charge(Phase::Build, 200);
    assert_eq!(governor.lock().charged, 500);
    // A retained stream resized to what it keeps.
    kept.resize(120);
    assert_eq!(governor.lock().charged, 320);
    let running = governor.admit(Phase::Transport, || 400, &token()).unwrap();
    assert_eq!(governor.lock().charged, 320);
    assert_eq!(governor.reserved(), 720);
    drop(running);
    drop(direct);
    assert_eq!(governor.lock().charged, 120);
    drop(kept);
    assert_eq!((governor.reserved(), governor.lock().charged), (0, 0));
    let stats = governor.stats();
    assert_eq!(stats.peak_charged, 500);
    assert_eq!(stats.peak_reserved, 720);
    assert_eq!(stats.largest[Phase::FrobeniusStream.index()], 300);
    assert_eq!(stats.largest[Phase::Transport.index()], 400);
    assert_eq!(stats.largest[Phase::Build.index()], 200);
    assert_eq!(stats.largest[Phase::Replay.index()], 0);
}

/// Optional work takes a charge only while the budget has room and no
/// admission waits; the charge moves between threads, follows resizes and
/// returns every byte wherever it is dropped.
#[test]
fn optional_work_is_charged_only_while_the_budget_has_room() {
    let governor = Arc::new(Governor::new(1000, None));
    let running = governor.admit(Phase::FrobeniusStream, || 600, &token()).unwrap();
    let mut charge = governor
        .try_charge(Phase::FrobeniusStream, 300)
        .expect("300 fit next to 600");
    assert!(governor.try_charge(Phase::FrobeniusStream, 101).is_none());
    assert_eq!((governor.reserved(), governor.lock().charged), (900, 300));
    // Growing past the budget never waits.
    charge.resize(500);
    assert_eq!((governor.reserved(), governor.lock().charged), (1100, 500));
    assert!(governor.try_charge(Phase::FrobeniusStream, 1).is_none());
    charge.resize(100);
    let elsewhere = governor.clone();
    let (charge, second) = std::thread::scope(|scope| {
        scope
            .spawn(move || {
                let second = elsewhere.try_charge(Phase::FrobeniusStream, 300);
                (charge, second)
            })
            .join()
            .unwrap()
    });
    assert!(second.is_some());
    assert_eq!(governor.reserved(), 1000);
    // A waiting admission comes first.
    drop(second);
    let waiter_admitted = AtomicBool::new(false);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let _waiter = governor.admit(Phase::Transport, || 500, &token()).unwrap();
            waiter_admitted.store(true, Ordering::SeqCst);
        });
        until(|| governor.waiting() == 1);
        assert!(governor.try_charge(Phase::FrobeniusStream, 10).is_none());
        drop(running);
        until(|| waiter_admitted.load(Ordering::SeqCst));
    });
    std::thread::scope(|scope| scope.spawn(move || drop(charge)).join().unwrap());
    assert_eq!((governor.reserved(), governor.lock().charged), (0, 0));
    let stats = governor.stats();
    assert_eq!(stats.charges, 2);
    assert_eq!(stats.largest[Phase::FrobeniusStream.index()], 600);
    // Without a budget every charge is taken.
    let unlimited = Arc::new(Governor::new(0, None));
    assert!(unlimited.try_charge(Phase::FrobeniusStream, usize::MAX / 2).is_some());
    assert_eq!(unlimited.reserved(), 0);
}

/// The Frobenius estimates against the working sets measured on the
/// five-loop endpoint bases (the most bytes allocated, glibc's `mallinfo2`,
/// in `frobenius::stream::tests::endpoint_profile_on_a_cached_system`):
/// streams at 884 bits and order 81, refined bases at 1326 bits and order 9
/// (on the fixed-width and the MPFR sums, and at 777 bits on the latter),
/// each within a fifth; the streams with their digests covered, within a
/// half ([`estimate::digest_stream`]).
#[cfg(feature = "native")]
#[test]
fn frobenius_estimates_cover_the_measured_five_loop_endpoints() {
    let (streamed, refined) = (crate::Precision { bits: 884 }, crate::Precision { bits: 1326 });
    // Masters, widest eigenspace, stream MB, refined values, refine MB.
    let measured = [(148, 15, 749.0, 690_864u128, 841.0), (142, 17, 880.0, 859_526, 1203.0)];
    for (n, widest, stream, values, refine) in measured {
        let estimated = estimate::stream(0, n, 82, widest, streamed) as f64 / 1e6;
        assert!(
            (0.8..1.2).contains(&(estimated / stream)),
            "{n} masters: stream estimated at {estimated:.0} MB, measured {stream} MB"
        );
        let estimated = estimate::evaluated_basis(values, n, refined) as f64 / 1e6;
        assert!(
            (0.8..1.2).contains(&(estimated / refine)),
            "{n} masters: refine estimated at {estimated:.0} MB, measured {refine} MB"
        );
        // What the basis estimate counted before: a third to a half.
        let counted = estimate::basis(n, n, 10, refined) as f64 / 1e6;
        assert!(counted < refine / 2.0, "{n} masters: {counted:.0} MB");
    }
    // Review E9 M-1: the refined bases on the MPFR sums they take
    // (`evaluate_refined`), at the first refinements of 884 and 518 bits
    // (masters, bits, values, MB allocated at most).
    let mpfr = [
        (148, 1326, 690_864u128, 840.0),
        (142, 1326, 859_526, 1203.0),
        (148, 777, 696_044, 769.0),
        (142, 777, 867_052, 905.0),
    ];
    for (n, bits, values, refine) in mpfr {
        let estimated = estimate::evaluated_basis(values, n, crate::Precision { bits }) as f64 / 1e6;
        assert!(
            (0.9..1.2).contains(&(estimated / refine)),
            "{n} masters at {bits} bits: refine estimated at {estimated:.0} MB, measured {refine} MB on the MPFR sums"
        );
    }
    // The same endpoint streams with their digests (values, MB allocated at
    // most): the larger of the digest and the transient storage whole and
    // half the smaller covers the peak, within half of it again, where the
    // sum counted 1.6 and 1.7 times it; without a digest, a stream.
    for (n, widest, digest, measured) in [(148, 15, 1_954_192u128, 847.0), (142, 17, 2_279_668, 951.0)] {
        let estimated = estimate::digest_stream(digest, n, 82, widest, streamed) as f64 / 1e6;
        let summed = estimate::stream(digest, n, 82, widest, streamed) as f64 / 1e6;
        assert!(
            (1.0..1.5).contains(&(estimated / measured)) && estimated < 0.85 * summed,
            "{n} masters: {estimated:.0} MB with the digest, measured {measured} MB, summed {summed:.0} MB"
        );
        assert_eq!(
            estimate::digest_stream(0, n, 82, widest, streamed),
            estimate::stream(0, n, 82, widest, streamed)
        );
    }
    // D0471's endpoint streams: admitted at 1.20 GB, now 1.01 GB.
    let (summed, estimated) = (
        estimate::stream(1_051_084, 142, 82, 17, streamed),
        estimate::digest_stream(1_051_084, 142, 82, 17, streamed),
    );
    assert_eq!(summed, 1_197_670_600);
    assert!((1_000_000_000..1_050_000_000).contains(&estimated), "{estimated}");
}

/// A waiter that helps with offered work looks at its admission again
/// between two items when the governor's state has changed: once the budget
/// is returned, the oldest waiter and the request behind it start while
/// items of the share remain, not when the share is drained. (Only the
/// queue's front may start, so a front that helped to the end held back
/// every waiter behind it for as long as work was offered.)
#[test]
fn the_head_waiter_takes_a_free_budget_between_helped_items() {
    use crate::native::parallel::{Board, Workers};
    const ITEMS: usize = 600;
    let board = Arc::new(Board::default());
    let governor = Arc::new(Governor::new(100, Some(board.clone())));
    let first = governor.admit(Phase::Replay, || 100, &token()).unwrap();
    let started = AtomicUsize::new(0);
    let helped = AtomicUsize::new(0);
    // Items started when the head and the request behind it were admitted.
    let (head_at, small_at) = (AtomicUsize::new(usize::MAX), AtomicUsize::new(usize::MAX));
    std::thread::scope(|scope| {
        let (governor, started, helped, head_at, small_at, board) =
            (&governor, &started, &helped, &head_at, &small_at, &board);
        scope.spawn(move || {
            let held = governor.admit(Phase::Replay, || 60, &token()).unwrap();
            head_at.store(started.load(Ordering::SeqCst), Ordering::SeqCst);
            until(|| small_at.load(Ordering::SeqCst) != usize::MAX);
            drop(held);
        });
        until(|| governor.lock().queue.len() == 1);
        scope.spawn(move || {
            let _held = governor.admit(Phase::Compile, || 10, &token()).unwrap();
            small_at.store(started.load(Ordering::SeqCst), Ordering::SeqCst);
        });
        until(|| governor.lock().queue.len() == 2);
        // Another worker (a graph build, say) offers a long list of leaf items.
        scope.spawn(move || {
            let owner = std::thread::current().id();
            let workers = Workers::new(Some(board), 2);
            let items = (0..ITEMS).collect::<Vec<_>>();
            workers.map(&items, |_| {
                started.fetch_add(1, Ordering::SeqCst);
                if std::thread::current().id() != owner {
                    helped.fetch_add(1, Ordering::SeqCst);
                }
                std::thread::sleep(Duration::from_millis(5));
            });
        });
        // Both waiters help; then the whole budget is returned.
        until(|| helped.load(Ordering::SeqCst) >= 2);
        let at_release = started.load(Ordering::SeqCst);
        drop(first);
        until(|| {
            head_at.load(Ordering::SeqCst) != usize::MAX && small_at.load(Ordering::SeqCst) != usize::MAX
        });
        let (head, small) = (head_at.load(Ordering::SeqCst), small_at.load(Ordering::SeqCst));
        assert!(
            head < ITEMS && small < ITEMS,
            "the budget was free from item {at_release}, but the head started at item {head} and the request behind it at item {small} of {ITEMS}: only when no offered work was left"
        );
    });
    assert_eq!(governor.reserved(), 0);
}

/// Accounting under concurrency: many threads admit, nest, resize, keep
/// charges, are cancelled while waiting and unwind while admitted; every
/// byte is returned, the queue empties, and nothing hangs.
#[test]
fn concurrent_admissions_charges_cancellations_and_panics_return_every_byte() {
    use crate::native::parallel::Board;
    for board in [None, Some(Arc::new(Board::default()))] {
        let governor = Arc::new(Governor::new(1000, board));
        let done = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            for t in 0..24usize {
                let (governor, done) = (&governor, &done);
                scope.spawn(move || {
                    let mut seed = 0x9e3779b97f4a7c15u64.wrapping_mul(t as u64 + 1);
                    let mut next = || {
                        seed ^= seed << 13;
                        seed ^= seed >> 7;
                        seed ^= seed << 17;
                        seed
                    };
                    let mut kept: Vec<Reservation> = Vec::new();
                    for round in 0..200 {
                        let size = (next() % 1500) as usize;
                        let context = crate::RunContext::default();
                        if next() % 7 == 0 {
                            context.cancellation.cancel();
                        }
                        let phase = Phase::ALL[round % Phase::ALL.len()];
                        match governor.admit(phase, || size, &context.cancellation) {
                            Err(Error::Cancelled) => continue,
                            Err(other) => panic!("{other}"),
                            Ok(mut held) => {
                                match next() % 6 {
                                    0 => {
                                        // Immediate inside an admission that runs; inside a
                                        // tiny one it queues as any other (Review E7 L1).
                                        let inner = governor.admit(Phase::Transport, || 900, &token()).unwrap();
                                        assert!(held.tiny || !inner.waited());
                                        drop(inner);
                                    }
                                    1 => held.resize((next() % 2000) as usize),
                                    2 => {
                                        kept.push(held.into_charge());
                                        if kept.len() > 3 {
                                            kept.remove(0);
                                        }
                                        continue;
                                    }
                                    3 => {
                                        let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                            let _held = held;
                                            std::panic::resume_unwind(Box::new("unwinding an admitted phase"));
                                        }));
                                        assert!(unwound.is_err());
                                        continue;
                                    }
                                    _ => std::thread::yield_now(),
                                }
                                drop(held);
                            }
                        }
                    }
                    drop(kept);
                    assert_eq!(HELD.with(Cell::get), 0);
                    done.fetch_add(1, Ordering::SeqCst);
                });
            }
        });
        assert_eq!(done.load(Ordering::SeqCst), 24);
        let state = governor.lock();
        assert_eq!((state.reserved, state.running, state.tiny, state.queue.len()), (0, 0, 0, 0));
    }
}

/// A fit context whose table governs `budget` bytes (set by the request).
fn build_context(budget: usize) -> (Arc<crate::reduction::SymbolicDags>, crate::RunContext) {
    let dags = crate::reduction::SymbolicDags::for_workers(
        4,
        crate::MemoryBudget {
            bytes: budget,
            source: crate::MemoryBudgetSource::Request,
        },
    );
    let context = crate::RunContext::default().with_symbolic_dags(&dags);
    (dags, context)
}

/// Builds below [`LARGE_BUILD`] run at once without a reservation, even when
/// the budget is taken; larger ones wait for it like any heavy phase, and
/// outside a fit nothing is governed.
#[test]
fn only_large_builds_take_reservations() {
    assert!(admit_build(&crate::RunContext::default(), || 4 * LARGE_BUILD).unwrap().is_none());
    let budget = 2 * LARGE_BUILD;
    let (dags, context) = build_context(budget);
    let governor = dags.governor().clone();
    let replay = governor.admit(Phase::Replay, || budget, &token()).unwrap();
    let small = std::thread::scope(|scope| {
        scope
            .spawn(|| admit_build(&context, || LARGE_BUILD - 1).unwrap().is_none())
            .join()
            .unwrap()
    });
    assert!(small);
    let admitted = AtomicBool::new(false);
    // The estimate's reads: `admit_build`'s own, then one per admission
    // check. The build is queued before its first check, so the replay is
    // returned only once that check has refused it (were it returned
    // between the two, the build would start at its first check without
    // waiting, as it did now and then on a loaded host).
    let reads = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let estimate = || {
                reads.fetch_add(1, Ordering::SeqCst);
                LARGE_BUILD
            };
            let held = admit_build(&context, estimate).unwrap().expect("governed");
            assert_eq!(held.phase(), Phase::Build);
            admitted.store(true, Ordering::SeqCst);
        });
        until(|| reads.load(Ordering::SeqCst) >= 2);
        assert_eq!(governor.waiting(), 1);
        assert!(!admitted.load(Ordering::SeqCst));
        drop(replay);
        until(|| admitted.load(Ordering::SeqCst));
    });
    assert_eq!(governor.reserved(), 0);
    let stats = governor.stats();
    assert_eq!(stats.admissions[Phase::Build.index()], 1);
    assert_eq!(stats.waits[Phase::Build.index()], 1);
}

/// Deadlock freedom of governed build waves: a builder holding its wave's
/// reservation offers the wave and waits for its helpers; other builders
/// waiting for the budget help with that wave instead of blocking it, and
/// every wave finishes. Items never take reservations of their own (the
/// rule `admit_build` states), and the peak never exceeds the budget.
#[test]
fn governed_build_waves_finish_and_stay_within_the_budget() {
    use crate::native::parallel::Workers;
    let budget = 4 * LARGE_BUILD;
    let (dags, context) = build_context(budget);
    let governor = dags.governor().clone();
    let board = dags.board().clone();
    let finished = AtomicUsize::new(0);
    let items_run = AtomicUsize::new(0);
    let builders = 6;
    std::thread::scope(|scope| {
        for builder in 0..builders {
            let (context, board, finished, items_run) = (&context, &board, &finished, &items_run);
            scope.spawn(move || {
                for wave in 0..3 {
                    // Waves of 1.5 or 2.5 budget quarters: at most two fit.
                    let estimate = LARGE_BUILD * (3 + 2 * ((builder + wave) % 2)) / 2;
                    let held = admit_build(context, || estimate).unwrap().expect("large");
                    let workers = Workers::new(Some(board), 3);
                    let items = (0..32).collect::<Vec<_>>();
                    let out = workers.map(&items, |k| {
                        items_run.fetch_add(1, Ordering::SeqCst);
                        std::thread::sleep(Duration::from_micros(200));
                        k + 1
                    });
                    assert_eq!(out, items.iter().map(|k| k + 1).collect::<Vec<_>>());
                    drop(held);
                }
                finished.fetch_add(1, Ordering::SeqCst);
            });
        }
        until(|| finished.load(Ordering::SeqCst) == builders);
    });
    assert_eq!(items_run.load(Ordering::SeqCst), builders * 3 * 32);
    assert_eq!(governor.reserved(), 0);
    let stats = governor.stats();
    assert_eq!(stats.admissions[Phase::Build.index()], builders * 3);
    assert!(stats.peak_reserved <= budget, "{} > {budget}", stats.peak_reserved);
    assert!(stats.peak_running <= 2, "{}", stats.peak_running);
    assert_eq!(stats.overdrafts, 0);
}

/// A builder that already holds a reservation (a nested admission, e.g. a
/// build started while a replay of the same thread is admitted) is admitted
/// at once, and a wave larger than the whole budget runs alone.
#[test]
fn nested_and_oversized_builds_never_deadlock() {
    let budget = 2 * LARGE_BUILD;
    let (dags, context) = build_context(budget);
    let governor = dags.governor().clone();
    let outer = governor.admit(Phase::Replay, || budget, &token()).unwrap();
    let inner = admit_build(&context, || 8 * LARGE_BUILD).unwrap().expect("governed");
    drop(inner);
    drop(outer);
    let other = governor.admit(Phase::Replay, || LARGE_BUILD, &token()).unwrap();
    let done = AtomicBool::new(false);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let _alone = admit_build(&context, || 8 * LARGE_BUILD).unwrap().expect("governed");
            done.store(true, Ordering::SeqCst);
        });
        until(|| governor.waiting() == 1);
        drop(other);
        until(|| done.load(Ordering::SeqCst));
    });
    assert_eq!(governor.reserved(), 0);
}
