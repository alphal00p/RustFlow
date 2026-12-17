//! Returning freed memory to the operating system while a fit runs.
//!
//! glibc keeps what a thread frees in that thread's arena. A fit's sample
//! workers free large replays, graph builds and Frobenius bases in bursts,
//! while other workers grow their own arenas, so without help the process
//! holds the sum of every arena's high-water mark instead of what is live:
//! on D186 and D187 at 16 workers, 2.4 GB of resident memory held 0.5-0.6 GB
//! of live allocations.
//!
//! One [`Trimmer`] serves the whole process while any multi-worker fit runs:
//! every fit holds a handle, the first handle starts its thread and the last
//! one stops it. Every [`PERIOD`] it reads the resident set, and when that
//! has grown by [`GROWTH`] since the last trim it calls `malloc_trim`, which
//! hands every free page of every arena back: growth is the only moment a
//! trim can lower the peak. What a burst frees when it ends does not move the
//! resident set, so the trimmer also trims once [`IDLE`] has passed since its
//! last trim. A trim walks every arena under its lock, which bounds how often
//! it runs. Values never depend on it: a trim only returns pages no
//! allocation uses.
//!
//! The first trimmer also fixes glibc's mmap threshold at [`MAP_THRESHOLD`]
//! ([`map_large_allocations`]). glibc serves a request of at least the
//! threshold with a mapping of its own, which `free` unmaps at once, unless
//! a free chunk of the requesting thread's arena (or the arena's top) can
//! hold it; then the request is carved from that chunk as before. glibc
//! starts out at 128 KiB, but raises the threshold to the size of every
//! mapped block freed, up to 32 MiB, after which the large buffers of
//! replays and bases are carved from the arenas: freed, their pages stay
//! resident until the next trim, and those that small long-lived blocks are
//! later placed on stay resident for good. A fixed threshold stops glibc
//! from raising it.
//!
//! The threshold is process-wide and stays set for the rest of the process:
//! a host that loads the library (a Python interpreter, for example) keeps
//! it after its first multi-worker fit. A threshold the environment sets
//! (`MALLOC_MMAP_THRESHOLD_`, or `glibc.malloc.mmap_threshold` in
//! `GLIBC_TUNABLES`) is left alone. With Symbolica's `faster_alloc` feature
//! (mimalloc as Rust's global allocator) Rust allocations bypass glibc, and
//! the trimmer and the threshold act only on allocations made through
//! glibc's `malloc`, such as those of C libraries.
//!
//! Elsewhere than on Linux with glibc the trimmer, [`trim`] and
//! [`map_large_allocations`] do nothing.
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex, Weak};
use std::time::Duration;

/// How often the trimmer reads the resident set.
const PERIOD: Duration = Duration::from_millis(50);
/// Resident growth since the last trim that triggers the next one.
const GROWTH: usize = 32 << 20;
/// The longest the trimmer waits between trims.
const IDLE: Duration = Duration::from_secs(1);

/// The mmap threshold fixed by [`map_large_allocations`].
const MAP_THRESHOLD: usize = 256 << 10;

/// Trims made while a [`TrimLedger`] was open, and the seconds they took:
/// the total and the longest single trim.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct TrimStats {
    pub(crate) trims: u64,
    pub(crate) seconds: f64,
    pub(crate) max_seconds: f64,
}

#[derive(Default)]
struct Ledger {
    trims: AtomicU64,
    nanos: AtomicU64,
    max_nanos: AtomicU64,
}

/// The open ledgers. A trim returns the free pages of the whole process, so
/// every fit running while it happens is credited with it.
static LEDGERS: Mutex<Vec<Weak<Ledger>>> = Mutex::new(Vec::new());

fn ledgers() -> std::sync::MutexGuard<'static, Vec<Weak<Ledger>>> {
    LEDGERS.lock().unwrap_or_else(|p| p.into_inner())
}

/// The trims made while it is open, by any trimmer or explicit [`trim`].
pub(crate) struct TrimLedger(Arc<Ledger>);

impl TrimLedger {
    pub(crate) fn open() -> Self {
        let ledger = Arc::new(Ledger::default());
        ledgers().push(Arc::downgrade(&ledger));
        Self(ledger)
    }

    pub(crate) fn stats(&self) -> TrimStats {
        TrimStats {
            trims: self.0.trims.load(Ordering::Relaxed),
            seconds: self.0.nanos.load(Ordering::Relaxed) as f64 * 1e-9,
            max_seconds: self.0.max_nanos.load(Ordering::Relaxed) as f64 * 1e-9,
        }
    }
}

impl Drop for TrimLedger {
    fn drop(&mut self) {
        ledgers().retain(|l| l.strong_count() > 0 && !std::ptr::eq(l.as_ptr(), &*self.0));
    }
}

/// Return every free page of every allocator arena to the operating system
/// (glibc only; elsewhere nothing happens). Returns whether a trim ran.
pub(crate) fn trim() -> bool {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        unsafe extern "C" {
            fn malloc_trim(pad: usize) -> std::ffi::c_int;
        }
        let started = std::time::Instant::now();
        // SAFETY: glibc's malloc_trim only releases free memory.
        unsafe {
            malloc_trim(0);
        }
        let nanos = u64::try_from(started.elapsed().as_nanos()).unwrap_or(u64::MAX);
        for ledger in ledgers().iter().filter_map(Weak::upgrade) {
            ledger.trims.fetch_add(1, Ordering::Relaxed);
            ledger.nanos.fetch_add(nanos, Ordering::Relaxed);
            ledger.max_nanos.fetch_max(nanos, Ordering::Relaxed);
        }
        true
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        false
    }
}

/// Whether the environment sets glibc's mmap threshold itself.
fn threshold_set_by_environment() -> bool {
    std::env::var_os("MALLOC_MMAP_THRESHOLD_").is_some()
        || std::env::var_os("GLIBC_TUNABLES").is_some_and(|tunables| {
            tunables
                .to_string_lossy()
                .split(':')
                .any(|tunable| tunable.trim().starts_with("glibc.malloc.mmap_threshold="))
        })
}

/// Fix glibc's mmap threshold at [`MAP_THRESHOLD`] for the rest of the
/// process, which keeps glibc from raising it (see the module notes), unless
/// the environment sets the threshold. Returns whether this process runs
/// with the fixed threshold: glibc only, and the first call decides.
pub(crate) fn map_large_allocations() -> bool {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        static SET: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *SET.get_or_init(|| {
            if threshold_set_by_environment() {
                return false;
            }
            unsafe extern "C" {
                fn mallopt(param: std::ffi::c_int, value: std::ffi::c_int) -> std::ffi::c_int;
            }
            const M_MMAP_THRESHOLD: std::ffi::c_int = -3;
            let Ok(threshold) = std::ffi::c_int::try_from(MAP_THRESHOLD) else {
                return false;
            };
            // SAFETY: glibc documents mallopt as MT-Unsafe: it updates the
            // threshold under the main arena's lock, while allocations on
            // other threads read it without that lock. An allocation racing
            // with this call may be placed by the old threshold (in an arena
            // instead of a mapping of its own, or the reverse). That changes
            // where memory lives and when it returns to the system, never
            // the contents of any allocation.
            // A `free` of a mapped block on another thread can race it too:
            // it checks that the threshold is still dynamic and then stores
            // the block's size as the threshold, without a lock, so a free
            // that made its check before this call can overwrite the value
            // set here, which then stays (at most 32 MiB). The second call
            // sets it again: only a free that spans both calls can still
            // undo it. This too changes placement only.
            unsafe {
                mallopt(M_MMAP_THRESHOLD, threshold) == 1 && mallopt(M_MMAP_THRESHOLD, threshold) == 1
            }
        })
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        false
    }
}

/// The resident set in bytes, if the platform reports it: on every Linux
/// target (glibc or not), from `/proc/self/statm`. Elsewhere `None`, which
/// its callers read as unknown (the F_p reconstruction's room check,
/// `native::envelope::reconstruct`, then counts no resident memory; review
/// E6 L4).
pub(crate) fn resident_bytes() -> Option<usize> {
    #[cfg(target_os = "linux")]
    {
        unsafe extern "C" {
            fn sysconf(name: std::ffi::c_int) -> std::ffi::c_long;
        }
        const SC_PAGESIZE: std::ffi::c_int = 30;
        // SAFETY: sysconf only reads a configuration value.
        let page = usize::try_from(unsafe { sysconf(SC_PAGESIZE) }).ok()?;
        let statm = std::fs::read_to_string("/proc/self/statm").ok()?;
        let pages = statm.split_whitespace().nth(1)?.parse::<usize>().ok()?;
        pages.checked_mul(page)
    }
    #[cfg(not(target_os = "linux"))]
    {
        None
    }
}

/// The trimmer's stop flag.
type Stop = Arc<(Mutex<bool>, Condvar)>;

/// A running trimmer thread; it stops when dropped.
struct Running {
    stop: Stop,
    thread: Option<std::thread::JoinHandle<()>>,
    /// Trims made by this thread (read by tests).
    #[cfg_attr(not(test), allow(dead_code))]
    trims: Arc<AtomicU64>,
}

impl Running {
    fn spawn(period: Duration, growth: usize, idle: Duration) -> Option<Self> {
        if !cfg!(all(target_os = "linux", target_env = "gnu")) {
            return None;
        }
        let mut floor = resident_bytes()?;
        let stop: Stop = Arc::new((Mutex::new(false), Condvar::new()));
        let trims = Arc::new(AtomicU64::new(0));
        let (shared, made) = (stop.clone(), trims.clone());
        let thread = std::thread::Builder::new()
            .name("rustflow-trim".into())
            .stack_size(256 << 10)
            .spawn(move || {
                let (flag, wake) = &*shared;
                let mut last = std::time::Instant::now();
                let mut stopped = flag.lock().unwrap_or_else(|p| p.into_inner());
                loop {
                    if *stopped {
                        return;
                    }
                    stopped = wake
                        .wait_timeout(stopped, period)
                        .unwrap_or_else(|p| p.into_inner())
                        .0;
                    if *stopped {
                        return;
                    }
                    let Some(now) = resident_bytes() else {
                        return;
                    };
                    if now >= floor.saturating_add(growth) || last.elapsed() >= idle {
                        drop(stopped);
                        if trim() {
                            made.fetch_add(1, Ordering::Relaxed);
                        }
                        last = std::time::Instant::now();
                        floor = resident_bytes().unwrap_or(now);
                        stopped = flag.lock().unwrap_or_else(|p| p.into_inner());
                    } else {
                        // Whatever the resident set gave back by itself
                        // lowers the next trigger.
                        floor = floor.min(now);
                    }
                }
            })
            .ok()?;
        Some(Self {
            stop,
            thread: Some(thread),
            trims,
        })
    }
}

impl Drop for Running {
    fn drop(&mut self) {
        let (flag, wake) = &*self.stop;
        *flag.lock().unwrap_or_else(|p| p.into_inner()) = true;
        wake.notify_all();
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

/// The process's trimmer, while any handle to it lives.
static PROCESS: Mutex<Weak<Running>> = Mutex::new(Weak::new());

/// A handle to the trimmer thread, which trims the allocator whenever the
/// resident set has grown by [`GROWTH`] since the last trim, and at least
/// every [`IDLE`]. Every handle from [`Trimmer::start`] shares the one
/// process-wide thread, which stops when the last handle is dropped.
pub(crate) struct Trimmer(
    // Held for its count: the thread stops when the last handle drops.
    #[cfg_attr(not(test), allow(dead_code))] Arc<Running>,
);

impl Trimmer {
    /// A handle to the process's trimmer, started if none runs, or `None`
    /// where trimming does nothing or no thread can be started (the fit
    /// then runs without one). The first start fixes the mmap threshold
    /// ([`map_large_allocations`]).
    pub(crate) fn start() -> Option<Self> {
        if cfg!(all(target_os = "linux", target_env = "gnu")) {
            map_large_allocations();
        }
        let mut process = PROCESS.lock().unwrap_or_else(|p| p.into_inner());
        if let Some(running) = process.upgrade() {
            return Some(Self(running));
        }
        let running = Arc::new(Running::spawn(PERIOD, GROWTH, IDLE)?);
        *process = Arc::downgrade(&running);
        Some(Self(running))
    }

    /// A trimmer of its own with the given cadence, shared with no one.
    #[cfg(test)]
    fn with(period: Duration, growth: usize, idle: Duration) -> Option<Self> {
        Running::spawn(period, growth, idle).map(|running| Self(Arc::new(running)))
    }

    /// Trims made by this handle's thread.
    #[cfg(test)]
    fn trims(&self) -> u64 {
        self.0.trims.load(Ordering::Relaxed)
    }
}

#[cfg(test)]
mod tests;
