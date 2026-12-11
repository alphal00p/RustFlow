//! Returning freed memory to the operating system while a fit runs.
//!
//! glibc keeps what a thread frees in that thread's arena. A fit's sample
//! workers free large replays, graph builds and Frobenius bases in bursts,
//! while other workers grow their own arenas, so without help the process
//! holds the sum of every arena's high-water mark instead of what is live:
//! on D186 and D187 at 16 workers, 2.4 GB of resident memory held 0.5-0.6 GB
//! of live allocations.
//!
//! A [`Trimmer`] runs beside every multi-worker fit. Every [`PERIOD`] it
//! reads the resident set, and when that has grown by [`GROWTH`] since the
//! last trim it calls `malloc_trim`, which hands every free page of every
//! arena back: growth is the only moment a trim can lower the peak. What a
//! burst frees when it ends does not move the resident set, so the trimmer
//! also trims once [`IDLE`] has passed since its last trim. A trim walks every
//! arena under its lock, which bounds how often it runs. Values never depend
//! on it: a trim only returns pages no allocation uses.
//!
//! The first trimmer also gives every allocation of at least
//! [`MAP_THRESHOLD`] bytes its own mapping, which `free` unmaps at once
//! ([`map_large_allocations`]). glibc starts out so at 128 KiB, but raises the
//! threshold to the size of every mapped block freed, up to 32 MiB, after
//! which the large buffers of replays and bases are carved from the arenas.
//! Freed, their pages stay resident until the next trim, and those that small
//! long-lived blocks are later placed on stay resident for good. The fixed
//! threshold holds for the rest of the process.
//!
//! Elsewhere than on Linux with glibc the trimmer, [`trim`] and
//! [`map_large_allocations`] do nothing.
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Duration;

/// How often the trimmer reads the resident set.
const PERIOD: Duration = Duration::from_millis(50);
/// Resident growth since the last trim that triggers the next one.
const GROWTH: usize = 32 << 20;
/// The longest the trimmer waits between trims.
const IDLE: Duration = Duration::from_secs(1);

/// Allocations of at least this many bytes get their own mapping.
const MAP_THRESHOLD: usize = 256 << 10;

static TRIMS: AtomicU64 = AtomicU64::new(0);
static TRIM_NANOS: AtomicU64 = AtomicU64::new(0);
static MAX_TRIM_NANOS: AtomicU64 = AtomicU64::new(0);

/// Trims since the process started and the seconds they took: the total and
/// the longest single trim.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct TrimStats {
    pub(crate) trims: u64,
    pub(crate) seconds: f64,
    pub(crate) max_seconds: f64,
}

impl std::ops::Sub for TrimStats {
    type Output = Self;
    fn sub(self, earlier: Self) -> Self {
        Self {
            trims: self.trims - earlier.trims,
            seconds: self.seconds - earlier.seconds,
            max_seconds: self.max_seconds,
        }
    }
}

pub(crate) fn stats() -> TrimStats {
    TrimStats {
        trims: TRIMS.load(Ordering::Relaxed),
        seconds: TRIM_NANOS.load(Ordering::Relaxed) as f64 * 1e-9,
        max_seconds: MAX_TRIM_NANOS.load(Ordering::Relaxed) as f64 * 1e-9,
    }
}

/// Return every free page of every allocator arena to the operating system
/// (glibc only; elsewhere nothing happens).
pub(crate) fn trim() {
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
        TRIMS.fetch_add(1, Ordering::Relaxed);
        TRIM_NANOS.fetch_add(nanos, Ordering::Relaxed);
        MAX_TRIM_NANOS.fetch_max(nanos, Ordering::Relaxed);
    }
}

/// Give every later allocation of at least [`MAP_THRESHOLD`] bytes its own
/// mapping, for the rest of the process, and keep glibc from raising that
/// threshold: whether the allocator accepted it (glibc only; the first call
/// sets it, later ones return its answer).
pub(crate) fn map_large_allocations() -> bool {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        static SET: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *SET.get_or_init(|| {
            unsafe extern "C" {
                fn mallopt(param: std::ffi::c_int, value: std::ffi::c_int) -> std::ffi::c_int;
            }
            const M_MMAP_THRESHOLD: std::ffi::c_int = -3;
            let Ok(threshold) = std::ffi::c_int::try_from(MAP_THRESHOLD) else {
                return false;
            };
            // SAFETY: mallopt only changes how later allocations are placed.
            unsafe { mallopt(M_MMAP_THRESHOLD, threshold) == 1 }
        })
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        false
    }
}

/// The resident set in bytes, if the platform reports it.
pub(crate) fn resident_bytes() -> Option<usize> {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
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
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        None
    }
}

/// The trimmer's stop flag.
type Stop = Arc<(Mutex<bool>, Condvar)>;

/// A background thread that trims the allocator whenever the resident set
/// has grown by [`GROWTH`] since the last trim, and at least every [`IDLE`];
/// it stops when dropped.
pub(crate) struct Trimmer {
    stop: Stop,
    thread: Option<std::thread::JoinHandle<()>>,
}

impl Trimmer {
    /// Start a trimmer, or `None` where trimming does nothing or no thread
    /// can be started (the fit then runs without one). Large allocations
    /// are mapped on their own from the first start on.
    pub(crate) fn start() -> Option<Self> {
        if cfg!(all(target_os = "linux", target_env = "gnu")) {
            map_large_allocations();
        }
        Self::with(PERIOD, GROWTH, IDLE)
    }

    fn with(period: Duration, growth: usize, idle: Duration) -> Option<Self> {
        if !cfg!(all(target_os = "linux", target_env = "gnu")) {
            return None;
        }
        let mut floor = resident_bytes()?;
        let stop: Stop = Arc::new((Mutex::new(false), Condvar::new()));
        let shared = stop.clone();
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
                        trim();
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
        })
    }
}

impl Drop for Trimmer {
    fn drop(&mut self) {
        let (flag, wake) = &*self.stop;
        *flag.lock().unwrap_or_else(|p| p.into_inner()) = true;
        wake.notify_all();
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trimmer_trims_on_growth_and_stops_when_dropped() {
        if !cfg!(all(target_os = "linux", target_env = "gnu")) {
            assert!(Trimmer::start().is_none());
            assert!(resident_bytes().is_none());
            return;
        }
        assert!(resident_bytes().is_some_and(|b| b > 0));
        let before = stats();
        let trimmer = Trimmer::with(Duration::from_millis(5), 1 << 20, Duration::from_secs(3600))
            .expect("a trimmer");
        // Free many blocks on another thread, whose arena keeps them, then
        // grow the resident set here: the trimmer sees the growth and trims.
        std::thread::spawn(|| drop((0..4096).map(|_| vec![1u8; 4000]).collect::<Vec<_>>()))
            .join()
            .unwrap();
        let grown = vec![1u8; 16 << 20];
        let deadline = std::time::Instant::now() + Duration::from_secs(30);
        while stats().trims == before.trims && std::time::Instant::now() < deadline {
            std::thread::sleep(Duration::from_millis(5));
        }
        assert!(grown.iter().all(|b| *b == 1));
        // Dropping stops and joins the thread.
        drop(trimmer);
        let after = stats() - before;
        assert!(after.trims >= 1, "{after:?}");
        assert!(after.seconds >= 0.0 && after.max_seconds >= 0.0);
    }

    #[test]
    fn trimmer_trims_while_the_resident_set_holds() {
        if !cfg!(all(target_os = "linux", target_env = "gnu")) {
            return;
        }
        let before = stats();
        // Growth never triggers here: only the idle interval does.
        let trimmer = Trimmer::with(
            Duration::from_millis(5),
            usize::MAX,
            Duration::from_millis(20),
        )
        .expect("a trimmer");
        let deadline = std::time::Instant::now() + Duration::from_secs(30);
        while (stats() - before).trims < 2 && std::time::Instant::now() < deadline {
            std::thread::sleep(Duration::from_millis(5));
        }
        drop(trimmer);
        assert!((stats() - before).trims >= 2, "{:?}", stats() - before);
    }

    #[test]
    fn large_allocations_are_mapped_on_their_own() {
        let accepted = map_large_allocations();
        assert_eq!(accepted, cfg!(all(target_os = "linux", target_env = "gnu")));
        // Later calls return the first answer.
        assert_eq!(map_large_allocations(), accepted);
        // Allocations on either side of the threshold keep their contents.
        let small = vec![3u8; MAP_THRESHOLD - 1];
        let large = vec![5u8; MAP_THRESHOLD];
        assert!(small.iter().all(|b| *b == 3) && large.iter().all(|b| *b == 5));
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
}
