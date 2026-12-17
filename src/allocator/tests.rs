use super::*;

const GLIBC: bool = cfg!(all(target_os = "linux", target_env = "gnu"));

/// The resident set is read on every Linux target, glibc or not (review E6
/// L4), and is unknown elsewhere.
#[test]
fn the_resident_set_is_read_on_every_linux_target() {
    if cfg!(target_os = "linux") {
        assert!(resident_bytes().is_some_and(|b| b > 0));
    } else {
        assert!(resident_bytes().is_none());
    }
}

#[test]
fn trimmer_trims_on_growth_and_stops_when_dropped() {
    if !GLIBC {
        assert!(Trimmer::start().is_none());
        return;
    }
    assert!(resident_bytes().is_some_and(|b| b > 0));
    let trimmer = Trimmer::with(Duration::from_millis(5), 1 << 20, Duration::from_secs(3600))
        .expect("a trimmer");
    // Grow the resident set by 16 MiB: the trimmer sees the growth and
    // trims. Only this trimmer's own trims count.
    let grown = std::hint::black_box(vec![1u8; 16 << 20]);
    let deadline = std::time::Instant::now() + Duration::from_secs(30);
    while trimmer.trims() == 0 && std::time::Instant::now() < deadline {
        std::thread::sleep(Duration::from_millis(5));
    }
    assert!(grown.iter().all(|b| *b == 1));
    assert!(trimmer.trims() >= 1);
    // Dropping stops and joins the thread.
    let running = Arc::downgrade(&trimmer.0);
    drop(trimmer);
    assert!(running.upgrade().is_none());
}

#[test]
fn trimmer_trims_while_the_resident_set_holds() {
    if !GLIBC {
        return;
    }
    // Growth never triggers here: only the idle interval does.
    let trimmer = Trimmer::with(
        Duration::from_millis(5),
        usize::MAX,
        Duration::from_millis(20),
    )
    .expect("a trimmer");
    let deadline = std::time::Instant::now() + Duration::from_secs(30);
    while trimmer.trims() < 2 && std::time::Instant::now() < deadline {
        std::thread::sleep(Duration::from_millis(5));
    }
    assert!(trimmer.trims() >= 2, "{}", trimmer.trims());
}

/// Trims elsewhere in the process are not the trimmer's: a trimmer that
/// never triggers counts none of them.
#[test]
fn a_trimmer_counts_only_its_own_trims() {
    if !GLIBC {
        return;
    }
    let trimmer = Trimmer::with(
        Duration::from_millis(5),
        usize::MAX,
        Duration::from_secs(3600),
    )
    .expect("a trimmer");
    assert!(trim());
    assert!(trim());
    std::thread::sleep(Duration::from_millis(100));
    assert_eq!(trimmer.trims(), 0);
}

/// Every fit's handle shares the one process-wide trimmer thread, which
/// lives while any handle does.
#[test]
fn fits_share_one_process_trimmer() {
    if !GLIBC {
        assert!(Trimmer::start().is_none());
        return;
    }
    let first = Trimmer::start().expect("a trimmer");
    let second = Trimmer::start().expect("a trimmer");
    assert!(Arc::ptr_eq(&first.0, &second.0));
    drop(first);
    let thread = second.0.thread.as_ref().expect("a running thread");
    assert!(!thread.is_finished());
    let third = Trimmer::start().expect("a trimmer");
    assert!(Arc::ptr_eq(&second.0, &third.0));
}

/// A ledger counts the trims made while it is open, wherever they come
/// from, and its longest trim is one of them.
#[test]
fn ledgers_count_the_trims_made_while_open() {
    let first = TrimLedger::open();
    assert_eq!(trim(), GLIBC);
    let second = TrimLedger::open();
    assert_eq!(trim(), GLIBC);
    let (a, b) = (first.stats(), second.stats());
    if !GLIBC {
        assert_eq!((a, b), (TrimStats::default(), TrimStats::default()));
        return;
    }
    // Other tests may trim concurrently: the first ledger saw every trim
    // the second did, and the one before it opened.
    assert!(b.trims >= 1 && a.trims > b.trims, "{a:?} {b:?}");
    for s in [a, b] {
        assert!(s.max_seconds <= s.seconds && s.seconds >= 0.0, "{s:?}");
    }
    let held = Arc::as_ptr(&second.0);
    drop(second);
    assert!(ledgers().iter().all(|l| !std::ptr::eq(l.as_ptr(), held)));
    let after = first.stats();
    assert!(after.trims >= a.trims);
}

#[test]
fn trim_keeps_live_allocations() {
    let live = (0..1024).map(|k| vec![k as u8; 3000]).collect::<Vec<_>>();
    let freed = (0..1024).map(|k| vec![k as u8; 3000]).collect::<Vec<_>>();
    drop(freed);
    trim();
    assert!(
        live.iter()
            .enumerate()
            .all(|(k, v)| v.iter().all(|b| *b == k as u8))
    );
}

// The threshold and the release of memory are process-wide states that
// concurrent tests disturb, so they are observed in a fresh process: the
// test binary runs one child test alone, selected by an environment
// variable (the child tests pass trivially in the ordinary run).

const CHILD: &str = "RUSTFLOW_ALLOCATOR_CHILD";

/// Run the child test `name` alone in a fresh process with `env`.
fn child(name: &str, env: &[(&str, &str)]) {
    let exe = std::env::current_exe().expect("the test binary");
    let output = std::process::Command::new(exe)
        .args([
            "--exact",
            &format!("allocator::tests::{name}"),
            "--test-threads=1",
            "--nocapture",
        ])
        .env(CHILD, name)
        .env_remove("MALLOC_MMAP_THRESHOLD_")
        .env_remove("GLIBC_TUNABLES")
        .envs(env.iter().copied())
        .output()
        .expect("the child test runs");
    let text = format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.status.success(), "{name}: {text}");
    assert!(text.contains("1 passed"), "{name} did not run: {text}");
}

fn is_child(name: &str) -> bool {
    std::env::var(CHILD).is_ok_and(|v| v == name)
}

#[cfg(all(target_os = "linux", target_env = "gnu"))]
mod glibc {
    #[repr(C)]
    #[derive(Clone, Copy, Debug, Default)]
    pub(super) struct Mallinfo2 {
        pub(super) arena: usize,
        pub(super) ordblks: usize,
        pub(super) smblks: usize,
        pub(super) hblks: usize,
        pub(super) hblkhd: usize,
        pub(super) usmblks: usize,
        pub(super) fsmblks: usize,
        pub(super) uordblks: usize,
        pub(super) fordblks: usize,
        pub(super) keepcost: usize,
    }
    unsafe extern "C" {
        fn mallinfo2() -> Mallinfo2;
    }
    /// Blocks glibc holds in mappings of their own.
    pub(super) fn mapped() -> usize {
        // SAFETY: mallinfo2 only reads allocator statistics.
        unsafe { mallinfo2() }.hblks
    }
}

#[test]
fn the_fixed_threshold_maps_large_blocks_and_stays_fixed() {
    if GLIBC && std::env::var_os(CHILD).is_none() {
        child("child_fixed_threshold", &[]);
    }
}

#[test]
fn a_threshold_set_by_the_environment_is_left_alone() {
    if GLIBC && std::env::var_os(CHILD).is_none() {
        child(
            "child_environment_threshold",
            &[("MALLOC_MMAP_THRESHOLD_", "131072")],
        );
        child(
            "child_environment_threshold",
            &[("GLIBC_TUNABLES", "glibc.malloc.mmap_threshold=131072")],
        );
    }
}

#[test]
fn a_trim_returns_freed_pages_to_the_system() {
    if GLIBC && std::env::var_os(CHILD).is_none() {
        child("child_trim_releases", &[]);
    }
}

#[test]
fn child_fixed_threshold() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    if is_child("child_fixed_threshold") {
        use glibc::mapped;
        assert!(map_large_allocations());
        // Later calls return the first answer.
        assert!(map_large_allocations());
        let before = mapped();
        // A block of the threshold that no free chunk holds is mapped, and
        // unmapped when freed.
        let a = std::hint::black_box(vec![1u8; MAP_THRESHOLD]);
        assert_eq!(mapped(), before + 1);
        drop(a);
        assert_eq!(mapped(), before);
        // Freeing a mapped 8 MiB block does not raise the threshold: a
        // later 4 MiB block is mapped too (glibc alone would carve it).
        let b = std::hint::black_box(vec![1u8; 8 << 20]);
        assert_eq!(mapped(), before + 1);
        drop(b);
        let c = std::hint::black_box(vec![1u8; 4 << 20]);
        assert_eq!(mapped(), before + 1, "the threshold rose");
        drop(c);
        // A free arena chunk still serves a request above the threshold:
        // 64 blocks of 200 KiB come from the arena, a guard keeps them from
        // its top, and freed they are one 12.8 MB free chunk.
        let blocks = (0..64)
            .map(|_| std::hint::black_box(vec![1u8; 200 << 10]))
            .collect::<Vec<_>>();
        let guard = std::hint::black_box(vec![1u8; 100 << 10]);
        assert_eq!(mapped(), before, "200 KiB blocks are not mapped");
        drop(blocks);
        let d = std::hint::black_box(vec![1u8; 1 << 20]);
        assert_eq!(mapped(), before, "a free chunk held the 1 MiB block");
        assert!(d.iter().all(|x| *x == 1) && guard.iter().all(|x| *x == 1));
    }
}

#[test]
fn child_environment_threshold() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    if is_child("child_environment_threshold") {
        use glibc::mapped;
        assert!(threshold_set_by_environment());
        // The environment's threshold is kept: not fixed here.
        assert!(!map_large_allocations());
        assert!(Trimmer::start().is_some());
        // 200 KiB is above the environment's 128 KiB threshold and below
        // the fixed one: mapped, so the environment's threshold holds.
        let before = mapped();
        let block = std::hint::black_box(vec![1u8; 200 << 10]);
        assert_eq!(mapped(), before + 1);
        drop(block);
    }
}

#[test]
fn child_trim_releases() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    if is_child("child_trim_releases") {
        assert!(map_large_allocations());
        // 64 MB of small blocks. Every 16th stays live, so the freed ones
        // are 60 kB free chunks between live blocks, away from the arena's
        // top, which free() does not return.
        let mut blocks = (0..16_000)
            .map(|k| std::hint::black_box(vec![k as u8; 4000]))
            .collect::<Vec<_>>();
        let mut k = 0;
        blocks.retain(|_| {
            k += 1;
            k % 16 == 0
        });
        let held = resident_bytes().expect("a resident set");
        let ledger = TrimLedger::open();
        assert!(trim());
        let after = resident_bytes().expect("a resident set");
        assert_eq!(ledger.stats().trims, 1);
        assert!(
            after + (32 << 20) <= held,
            "a trim released only {} of 60 MB freed",
            held.saturating_sub(after)
        );
        assert!(
            blocks
                .iter()
                .enumerate()
                .all(|(k, v)| v.iter().all(|b| *b == (16 * k + 15) as u8))
        );
    }
}
