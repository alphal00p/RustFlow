//! One memory budget for the heavy phases of a fit ("the governor").
//!
//! The samples of a fit's grid batch run their pipelines concurrently, up
//! to one per sample worker: a batch has 16 samples at four loops and 20 at
//! five for the default design at 20 digits (`crate::first_fit_batch`). The
//! peak is therefore an overlap: replays of one sample next to Frobenius bases and
//! equation compiles of others. Separate per-phase budgets do not bound the
//! sum, so every heavy phase draws on one fit-wide budget instead
//! ([`Governor`], held by the fit's [`crate::reduction::SymbolicDags`]).
//!
//! A phase [`admits`](Governor::admit) its estimated working set before it
//! allocates and returns it when its [`Reservation`] is dropped. When the
//! budget is exhausted the worker waits its turn (see the rules below),
//! helping meanwhile with work offered on the fit's board (leaf searches of
//! graph builds, parallel parts of replays), and is admitted once its
//! estimate fits next to those admitted. A helping waiter looks at its
//! admission again between two offered items whenever the governor's state
//! has changed, so a freed budget is taken at most one item later, not when
//! the offered work ends.
//! Admission only decides when a phase runs, never what
//! it computes: every phase that takes a reservation computes the same
//! values whenever it runs.
//!
//! Rules, which make waiting deadlock free:
//! - An admitted phase is a local computation: while it holds its
//!   reservation it never waits for a lock, a graph build or a result that a
//!   waiting worker might hold or produce. It may offer work and wait for
//!   the helpers that took it; a helper never waits for the governor (next
//!   rule), so every admitted phase finishes.
//! - A thread that holds an admission (other than a tiny one that passed
//!   the waiters, below), or helps with offered work while it waits for
//!   one, is admitted at once (its estimate is still counted). Admissions
//!   that count as running therefore never wait inside one another, and
//!   offered work never waits for a reservation of the thread that runs
//!   it.
//! - Waiters are admitted in order: those whose threads hold a charge
//!   (work under way, whose kept memory is returned only once it goes on)
//!   before the others, each in arrival order. The first waiter is
//!   admitted once its estimate fits, or once no admitted phase runs,
//!   whatever the budget holds otherwise. A request larger than the budget
//!   thus runs alone, and memory that is [charged](Governor::charge) (held
//!   across work that may wait, and never waiting itself) cannot stall the
//!   queue; nor can new work fill the budget while work under way waits
//!   with what it keeps.
//! - A tiny request (at most [`TINY_ADMISSION`]) that fits next to what is
//!   reserved is admitted at once, past the waiters, while the tiny
//!   admissions that passed hold at most a [`TINY_SHARE`]th of the budget.
//!   It does not count as running, so the first waiter is still admitted
//!   once no admission that came through the queue runs, whatever the tiny
//!   ones hold: it waits for none of them, and no waiter starves. (D0471's
//!   151 kB equation compiles waited up to 171 s behind endpoint streams of
//!   1.2 GB that did not fit.) Neither does it make its thread's later
//!   admissions immediate: those queue as any other (and may wait while it
//!   is held, which stalls nothing, since it does not run), so a tiny
//!   admission never opens a large one past the waiters. One that
//!   [grows](Reservation::resize) past [`TINY_ADMISSION`] or the tiny share
//!   counts as running from then on, as if admitted through the queue, so
//!   the tiny admissions never hold more than their share (Review E7 L1).
//! - A waiter that is cancelled, or unwinds, leaves the queue; the next one
//!   is woken. A reservation returns its bytes when dropped, on every path
//!   and on the thread that took it.
//!
//! Interface for other phases (the graph builds, for example): call
//! [`Governor::admit`] at the start of a phase that only computes, on the
//! thread that runs it, with an estimate that may be re-read while it
//! waits; keep the [`Reservation`] for as long as the working set is held,
//! and [`Reservation::resize`] it when its measured size is known. Memory
//! held across waits for other work (a retained memo, a graph) is charged
//! with [`Governor::charge`] instead, which never waits. Neither may be
//! taken by code that runs inside offered work and waits for the offering
//! thread's reservation to be released.
use crate::{Error, Result};
use std::cell::Cell;
use std::collections::VecDeque;
use std::marker::PhantomData;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard};
use std::time::{Duration, Instant};

/// The smallest default budget: that of a fit whose request and environment
/// set none and whose memory ceiling is unknown or below 4 GiB
/// ([`default_budget`]). At 16 workers a five-loop fit holds more than
/// 512 MiB in governed phases: on
/// D1725 the finished infinity streams alone are charged 610 to 777 MiB, so
/// under 512 MiB every phase ran alone (1,176 of 4,528 admissions waited,
/// 1,183 s against 350 s at 4 GiB); at 2 GiB none waits (at most 1,805 MiB
/// reserved, 363 s). The four-loop D186 and D187 never reserve 512 MiB (at
/// most 430 and 171 MiB; 11 and 1 admissions waited under 512 MiB), so their
/// peaks (614 to 636 MB and 324 to 330 MB) and values are the same under
/// 512 MiB, 2 GiB and 4 GiB. It still
/// bounds how many heavy working sets overlap. A default budget does not size
/// the graph table or the kept envelope boxes (see
/// `symbolic_dag::table_limits`). See [`budget_for`].
pub(crate) const DEFAULT_BUDGET: usize = 2 << 30;

/// The largest request that may pass the waiters ([`Governor::admit`]):
/// the working set of an equation compile or a small replay. D0471's
/// 151 kB compiles waited up to 171 s at 11.8 GB of a 12 GB budget reserved
/// with 9 to 13 phases running, behind 1.2 GB endpoint streams that did not
/// fit (E7b's trace: 23 compile waits, 751 s in all).
pub(crate) const TINY_ADMISSION: usize = 8 << 20;

/// The tiny admissions that passed the waiters hold at most one part in
/// this many of the budget at once (192 MiB of 12 GiB): what the first
/// waiter, admitted once no other admission runs, may take the reserved
/// bytes past the budget by.
pub(crate) const TINY_SHARE: usize = 64;

/// The largest budget a fit takes by default, whatever its memory ceiling
/// ([`default_budget`]).
pub(crate) const MAX_DEFAULT_BUDGET: usize = 20 << 30;

/// The budget of a fit whose request and environment set none, in a process
/// whose memory ceiling is `ceiling` bytes ([`memory_ceiling`]): half the
/// ceiling, at least [`DEFAULT_BUDGET`] and at most [`MAX_DEFAULT_BUDGET`];
/// [`DEFAULT_BUDGET`] when the ceiling is unknown. The other half is left to
/// what no phase reserves: the retained graphs and envelope boxes, the
/// exact preparations, the allocator's slack.
///
/// A fixed 2 GiB serialised the large Frobenius bases of a fit with room
/// for them: D0247's 148-master evaluations reserve about 0.5 GiB each, so
/// at most three ran at once and from 1,250 s to 2,400 s of its 16-worker
/// fit only 1 to 2.5 threads were busy in a 22.4 GiB cgroup (`MemoryMax`
/// of 24 * 10^9 bytes). Half the ceiling is 10 GiB in a 20 GiB cgroup,
/// 11.2 GiB in 22.4 GiB, 14 GiB in 28 GiB and 20 GiB from 40 GiB on. Below
/// a 4 GiB ceiling the budget stays 2 GiB, as before.
pub(crate) fn default_budget(ceiling: Option<u64>) -> usize {
    match ceiling.and_then(|bytes| usize::try_from(bytes / 2).ok()) {
        Some(half) => half.clamp(DEFAULT_BUDGET, MAX_DEFAULT_BUDGET),
        None => DEFAULT_BUDGET,
    }
}

/// The memory this process may use: the least of the `memory.max` of its
/// cgroup v2 and of every ancestor cgroup (or the cgroup v1 memory
/// controller's `memory.limit_in_bytes` of its cgroup and every ancestor)
/// and the machine's `MemTotal`; `None` where none of these can be read.
/// Read once per process; the one reader of the ceiling for every caller
/// in the crate.
pub(crate) fn memory_ceiling() -> Option<u64> {
    static CEILING: std::sync::OnceLock<Option<u64>> = std::sync::OnceLock::new();
    *CEILING.get_or_init(|| {
        let read = |path: &str| std::fs::read_to_string(path).ok();
        ceiling_from(
            read("/proc/self/cgroup").as_deref(),
            read("/proc/meminfo").as_deref(),
            &read,
        )
    })
}

/// [`memory_ceiling`] from the text of `/proc/self/cgroup` and
/// `/proc/meminfo`, reading the cgroup files through `read`.
fn ceiling_from(
    cgroup: Option<&str>,
    meminfo: Option<&str>,
    read: &dyn Fn(&str) -> Option<String>,
) -> Option<u64> {
    let total = meminfo.and_then(|text| {
        text.lines().find_map(|line| {
            let kib = line.strip_prefix("MemTotal:")?.trim().strip_suffix("kB")?;
            kib.trim().parse::<u64>().ok()?.checked_mul(1024)
        })
    });
    // `max` (v2) is no limit; v1 writes a huge number instead, which
    // `MemTotal` bounds.
    let limit = |text: Option<String>| text.and_then(|t| t.trim().parse::<u64>().ok());
    let mut ceiling = total;
    let mut take = |file: &str| {
        if let Some(value) = limit(read(file)) {
            ceiling = Some(ceiling.map_or(value, |c| c.min(value)));
        }
    };
    for line in cgroup.unwrap_or_default().lines() {
        let mut fields = line.splitn(3, ':');
        let (Some(_), Some(controllers), Some(path)) =
            (fields.next(), fields.next(), fields.next())
        else {
            continue;
        };
        if controllers.is_empty() {
            // cgroup v2: the process's cgroup and every ancestor up to the
            // root of the mount (a container's own limit sits there).
            ancestors(path, "/sys/fs/cgroup", "memory.max", &mut take);
        } else if controllers.split(',').any(|c| c == "memory") {
            // cgroup v1: likewise the memory controller's cgroup and every
            // ancestor up to the root of its hierarchy. A container sees its
            // own cgroup, and its limit, at that root rather than at the
            // path named here.
            ancestors(path, "/sys/fs/cgroup/memory", "memory.limit_in_bytes", &mut take);
        }
    }
    ceiling
}

/// Hand `take` the file `file` of the cgroup `path` under the mount `root`
/// and of every ancestor of it, up to `root` itself.
fn ancestors(path: &str, root: &str, file: &str, take: &mut dyn FnMut(&str)) {
    let mut directory = path.trim_end_matches('/').to_owned();
    loop {
        take(&format!("{root}{directory}/{file}"));
        match directory.rfind('/') {
            Some(parent) => directory.truncate(parent),
            None => break,
        }
    }
}

/// The environment variable that sets the budget of a request without
/// [`crate::FlowOptions::memory_budget`]: bytes, or a number with a `K`, `M`
/// or `G` suffix (binary units, also written `KB` or `KiB`); `0` or `off`
/// disables admission control. A value that is neither is an error when a
/// fit starts, also when the request sets a budget.
pub(crate) const BUDGET_VARIABLE: &str = "RUSTFLOW_MEMORY_BUDGET";

/// The heavy phases that take reservations.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum Phase {
    /// An exact or modular replay of a shared reduction graph.
    Replay,
    /// A streamed Frobenius basis (prefix, digest, retained columns).
    FrobeniusStream,
    /// A complete Frobenius basis held in memory.
    FrobeniusBasis,
    /// The compiled auxiliary-mass equation.
    Compile,
    /// Taylor transport.
    Transport,
    /// A graph build (for the build side).
    Build,
}

impl Phase {
    pub(crate) const ALL: [Phase; 6] = [
        Phase::Replay,
        Phase::FrobeniusStream,
        Phase::FrobeniusBasis,
        Phase::Compile,
        Phase::Transport,
        Phase::Build,
    ];

    fn index(self) -> usize {
        self as usize
    }

    pub(crate) fn name(self) -> &'static str {
        match self {
            Phase::Replay => "replay",
            Phase::FrobeniusStream => "frobenius-stream",
            Phase::FrobeniusBasis => "frobenius-basis",
            Phase::Compile => "compile",
            Phase::Transport => "transport",
            Phase::Build => "build",
        }
    }
}

const PHASES: usize = Phase::ALL.len();

#[cfg(test)]
thread_local! {
    /// The budget of the fits started on this test thread, in place of the
    /// environment's.
    pub(crate) static TEST_BUDGET: Cell<Option<usize>> = const { Cell::new(None) };
    /// The governors of the fits started on this test thread.
    pub(crate) static CREATED: std::cell::RefCell<Vec<Arc<Governor>>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

thread_local! {
    /// Admissions this thread holds.
    static HELD: Cell<usize> = const { Cell::new(0) };
    /// The tiny admissions among them that passed the waiters: they do not
    /// make this thread's admissions immediate ([`nested`]).
    static TINY: Cell<usize> = const { Cell::new(0) };
    /// The bytes of the [`Phase::Transport`] admissions among them
    /// ([`admitted_transport_bytes`]).
    static TRANSPORT: Cell<usize> = const { Cell::new(0) };
    /// Whether this thread is helping with offered work while it waits.
    static HELPING: Cell<usize> = const { Cell::new(0) };
    /// Charges this thread holds ([`Reservation::into_charge`],
    /// [`Governor::charge`]): memory its unfinished work keeps.
    static CHARGED: Cell<usize> = const { Cell::new(0) };
}

/// Whether an admission on this thread is granted at once: it holds one
/// that is not a tiny admission that passed the waiters, or helps while it
/// waits for one.
fn nested() -> bool {
    HELD.with(Cell::get) > TINY.with(Cell::get) || HELPING.with(Cell::get) > 0
}

/// Count a held tiny admission this thread takes (`true`) or no longer
/// holds as one.
fn track_tiny(taken: bool) {
    TINY.with(|count| count.set(if taken { count.get() + 1 } else { count.get() - 1 }));
}

/// Whether this thread holds a charge: work under way whose memory is
/// returned only once it goes on (see [`Governor::admit`]).
fn finishing() -> bool {
    CHARGED.with(Cell::get) > 0
}

/// Count a charge this thread takes (`true`) or returns.
fn track_charge(taken: bool) {
    CHARGED.with(|count| count.set(if taken { count.get() + 1 } else { count.get() - 1 }));
}

/// Whether this thread holds an admission, or helps with offered work
/// while it waits for one: its admissions are then immediate (but for a
/// tiny one's, [`nested`]), so it must not run work whose phases take
/// ordinary admissions (another worker's sibling families,
/// `reduction::sibling_help`). A tiny admission counts here as any other.
/// Charges do not count.
pub(crate) fn holds_admission() -> bool {
    HELD.with(Cell::get) > 0 || HELPING.with(Cell::get) > 0
}

/// The bytes of the [`Phase::Transport`] admissions this thread holds: the
/// working set its transports were admitted with, their recurrence
/// certificates' storage included (`CompiledSystem::transport_workspace_bytes`).
/// A certificate is built above the ungoverned size only within it
/// (`ode::recurrence::storage_limits::cap`), so a transport that no
/// admission covers (outside a fit, or a caller that admits none) keeps the
/// ungoverned limit. Zero without a governor.
pub(crate) fn admitted_transport_bytes() -> usize {
    TRANSPORT.with(Cell::get)
}

/// Count `bytes` of a held admission of `phase` on this thread in or out of
/// [`admitted_transport_bytes`].
fn track_transport(phase: Phase, bytes: usize, held: bool) {
    if phase == Phase::Transport {
        TRANSPORT.with(|total| {
            total.set(if held {
                total.get().saturating_add(bytes)
            } else {
                total.get().saturating_sub(bytes)
            })
        });
    }
}

/// Counts of a governor's decisions, for reports and tests.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct GovernorStats {
    /// Admissions by phase.
    pub(crate) admissions: [usize; PHASES],
    /// Admissions that waited, by phase.
    pub(crate) waits: [usize; PHASES],
    /// Seconds waited, by phase.
    pub(crate) wait_seconds: [f64; PHASES],
    /// Admissions granted at once inside another or while helping.
    pub(crate) nested: usize,
    /// Charges taken.
    pub(crate) charges: usize,
    /// Admissions queued ahead of earlier waiters, by threads that hold a
    /// charge ([`Governor::admit`]).
    pub(crate) ahead: usize,
    /// Tiny admissions that passed earlier waiters ([`TINY_ADMISSION`]).
    pub(crate) passed: usize,
    /// Charges for spare workers' work refused ([`Governor::try_charge`]):
    /// the work was left to the thread that needs it.
    pub(crate) refused: usize,
    /// Admissions that pushed the reserved bytes past the budget: alone,
    /// nested, or next to charges.
    pub(crate) overdrafts: usize,
    /// The most bytes reserved at once, and the most admitted phases
    /// running at once.
    pub(crate) peak_reserved: usize,
    pub(crate) peak_running: usize,
    /// The most bytes held as charges at once (part of `peak_reserved`
    /// when both peaks coincide).
    pub(crate) peak_charged: usize,
    /// The largest single estimate (or resize) by phase.
    pub(crate) largest: [usize; PHASES],
}

#[derive(Default)]
struct State {
    /// Bytes of every live reservation, charges included (wide enough that
    /// no sum of estimates saturates, so every release returns exactly what
    /// its reservation took).
    reserved: u128,
    /// The part of `reserved` held as charges.
    charged: u128,
    /// Admissions that waited or could have (not nested), running now; the
    /// tiny admissions that passed the queue do not count.
    running: usize,
    /// The part of `reserved` held by tiny admissions that passed the queue
    /// ([`TINY_ADMISSION`]), at most a [`TINY_SHARE`]th of the budget when
    /// admitted.
    tiny: u128,
    /// Tickets of the waiting admissions in the order they are admitted,
    /// each with whether its thread holds a charge: those first, then the
    /// others, each oldest first.
    queue: VecDeque<(u64, bool)>,
    next: u64,
    stats: GovernorStats,
}

impl State {
    fn take(&mut self, phase: Phase, bytes: usize, budget: usize, running: bool) {
        self.reserved += bytes as u128;
        self.running += usize::from(running);
        if budget != 0 && self.reserved > budget as u128 {
            self.stats.overdrafts += 1;
        }
        self.note_largest(phase, bytes);
        self.note_peak();
        self.stats.peak_running = self.stats.peak_running.max(self.running);
    }

    fn note_largest(&mut self, phase: Phase, bytes: usize) {
        let largest = &mut self.stats.largest[phase.index()];
        *largest = (*largest).max(bytes);
    }

    fn note_peak(&mut self) {
        let reserved = usize::try_from(self.reserved).unwrap_or(usize::MAX);
        self.stats.peak_reserved = self.stats.peak_reserved.max(reserved);
        let charged = usize::try_from(self.charged).unwrap_or(usize::MAX);
        self.stats.peak_charged = self.stats.peak_charged.max(charged);
    }

    /// Whether `bytes` (at least one, at most the whole budget) fit next to
    /// what is reserved.
    fn fits(&self, bytes: usize, budget: usize) -> bool {
        self.reserved + bytes.clamp(1, budget) as u128 <= budget as u128
    }

    /// Whether a request of `bytes` may pass the waiters: it is tiny, fits
    /// next to what is reserved, and the tiny admissions that passed stay
    /// within their share of the budget.
    fn passes(&self, bytes: usize, budget: usize) -> bool {
        bytes <= TINY_ADMISSION
            && self.tiny + bytes as u128 <= (budget / TINY_SHARE) as u128
            && self.fits(bytes, budget)
    }
}

/// A fit's memory budget for its heavy phases.
pub(crate) struct Governor {
    budget: usize,
    source: crate::MemoryBudgetSource,
    state: Mutex<State>,
    released: Condvar,
    /// Counts the changes of `state` that may admit a waiter (see
    /// [`Self::wake`]).
    changes: AtomicU64,
    /// Where waiters help with offered work.
    board: Option<Arc<crate::native::parallel::Board>>,
}

impl Governor {
    /// A governor of `budget` bytes; `0` admits every phase at once (no
    /// control). Waiters help with the work offered on `board`.
    pub(crate) fn new(budget: usize, board: Option<Arc<crate::native::parallel::Board>>) -> Self {
        Self {
            budget,
            source: crate::MemoryBudgetSource::Default,
            state: Mutex::default(),
            released: Condvar::new(),
            changes: AtomicU64::new(0),
            board,
        }
    }

    pub(crate) fn budget(&self) -> usize {
        self.budget
    }

    /// The governor of `budget`, which records where the budget came from.
    pub(crate) fn of(
        budget: crate::MemoryBudget,
        board: Option<Arc<crate::native::parallel::Board>>,
    ) -> Self {
        Self {
            source: budget.source,
            ..Self::new(budget.bytes, board)
        }
    }

    /// Its budget and where it came from.
    pub(crate) fn memory_budget(&self) -> crate::MemoryBudget {
        crate::MemoryBudget {
            bytes: self.budget,
            source: self.source,
        }
    }

    /// Its statistics now, with the peaks restarted from what is reserved
    /// and running now: the peaks of the next [`GovernorStats::since`] are
    /// those after this call.
    fn restart_peaks(&self) -> GovernorStats {
        let mut state = self.lock();
        state.stats.peak_reserved = usize::try_from(state.reserved).unwrap_or(usize::MAX);
        state.stats.peak_running = state.running;
        state.stats.peak_charged = usize::try_from(state.charged).unwrap_or(usize::MAX);
        state.stats.largest = [0; PHASES];
        state.stats.clone()
    }

    fn lock(&self) -> MutexGuard<'_, State> {
        self.state.lock().unwrap_or_else(|p| p.into_inner())
    }

    /// Tell the waiters that `state` changed in a way that may admit one:
    /// bytes were returned, an admission stopped running, or the queue's
    /// front moved. Called after the change. Waiters asleep are woken;
    /// waiters helping with offered work see the count move and look again
    /// after their current item.
    fn wake(&self) {
        self.changes.fetch_add(1, Ordering::Release);
        self.released.notify_all();
    }

    pub(crate) fn stats(&self) -> GovernorStats {
        self.lock().stats.clone()
    }

    /// Bytes reserved now.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn reserved(&self) -> usize {
        usize::try_from(self.lock().reserved).unwrap_or(usize::MAX)
    }

    /// Admissions waiting now, for tests that must not go on before a
    /// waiter has arrived.
    #[cfg(test)]
    pub(crate) fn waiting(&self) -> usize {
        self.lock().queue.len()
    }

    /// Whether `ticket`'s admission of `bytes` may start now.
    fn ready(&self, state: &State, ticket: u64, bytes: usize) -> bool {
        state.queue.front().map(|&(front, _)| front) == Some(ticket)
            && (state.running == 0 || state.fits(bytes, self.budget))
    }

    /// Whether [`Self::admit`] of `bytes` would start without waiting,
    /// were it asked now.
    pub(crate) fn admits_now(&self, bytes: usize) -> bool {
        if self.budget == 0 || nested() {
            return true;
        }
        let finishing = finishing();
        let state = self.lock();
        let bytes = bytes.max(1);
        state.passes(bytes, self.budget)
            || (state.queue.iter().all(|&(_, ahead)| finishing && !ahead)
                && (state.running == 0 || state.fits(bytes, self.budget)))
    }

    /// Admit `phase` with the working set `bytes` estimates (re-read under
    /// the governor's lock whenever admission is checked, so it may follow
    /// what changes while it waits). See the module notes for when it
    /// waits. A cancelled waiter returns [`Error::Cancelled`].
    ///
    /// A thread that holds a charge is queued ahead of the waiters that
    /// hold none (after those that hold one): its work is under way, and
    /// what it keeps is returned only once that work goes on. Admitted in
    /// arrival order, D0471's sixteen 142-master flows each took their
    /// endpoint stream and then waited, keeping their streamed prefix and
    /// digest charged, for the refined basis the stream's projection
    /// asked for: fifteen such charges left room for one phase at a time,
    /// and the last refinements had not started when the fit's 1,800 s
    /// ended. Work under way first, a flow that has its stream refines and
    /// ends before another stream starts.
    ///
    /// A tiny request ([`TINY_ADMISSION`]) that fits next to what is
    /// reserved, while the tiny admissions that passed hold at most a
    /// [`TINY_SHARE`]th of the budget, starts at once wherever it is queued.
    /// It does not count as running, so it never delays the first waiter.
    pub(crate) fn admit(
        self: &Arc<Self>,
        phase: Phase,
        bytes: impl Fn() -> usize,
        cancellation: &crate::CancellationToken,
    ) -> Result<Reservation> {
        if self.budget == 0 || nested() {
            let bytes = bytes().max(1);
            let mut state = self.lock();
            state.take(phase, bytes, self.budget, false);
            state.stats.admissions[phase.index()] += 1;
            state.stats.nested += usize::from(self.budget != 0);
            drop(state);
            return Ok(Reservation::new(self.clone(), phase, bytes, false, false, true));
        }
        let finishing = finishing();
        let mut state = self.lock();
        let ticket = state.next;
        state.next += 1;
        if finishing {
            let place = state
                .queue
                .iter()
                .position(|&(_, ahead)| !ahead)
                .unwrap_or(state.queue.len());
            if place < state.queue.len() {
                state.stats.ahead += 1;
            }
            state.queue.insert(place, (ticket, true));
        } else {
            state.queue.push_back((ticket, false));
        }
        drop(state);
        // Leaves the queue if the waiter is cancelled or unwinds.
        struct Ticket<'a>(&'a Governor, Option<u64>);
        impl Drop for Ticket<'_> {
            fn drop(&mut self) {
                if let Some(ticket) = self.1 {
                    self.0.lock().queue.retain(|&(t, _)| t != ticket);
                    self.0.wake();
                }
            }
        }
        let mut waiting = Ticket(self, Some(ticket));
        let cost = Cell::new(0);
        let checks = Cell::new(0usize);
        let passing = Cell::new(false);
        let ready = |state: &State| {
            checks.set(checks.get() + 1);
            cost.set(bytes().max(1));
            passing.set(state.passes(cost.get(), self.budget));
            passing.get() || self.ready(state, ticket, cost.get())
        };
        let started = Instant::now();
        let mut state = {
            let state = self.lock();
            if ready(&state) {
                state
            } else {
                drop(state);
                self.wait(&ready, cancellation)?
            }
        };
        waiting.1 = None;
        let passed = passing.get();
        if passed {
            let place = state
                .queue
                .iter()
                .position(|&(t, _)| t == ticket)
                .expect("a waiting admission is queued");
            state.queue.remove(place);
            state.tiny += cost.get() as u128;
            state.stats.passed += usize::from(place > 0);
        } else {
            state.queue.pop_front();
        }
        state.take(phase, cost.get(), self.budget, !passed);
        let stats = &mut state.stats;
        stats.admissions[phase.index()] += 1;
        let waited = checks.get() > 1;
        if waited {
            stats.waits[phase.index()] += 1;
            stats.wait_seconds[phase.index()] += started.elapsed().as_secs_f64();
        }
        // What the admission found (the opt-in transport trace only).
        let found = waited.then(|| (state.reserved, state.charged, state.running, state.queue.len()));
        drop(state);
        // The next waiter may fit too.
        self.wake();
        if let Some((reserved, charged, running, queued)) = found {
            crate::ode::transport_trace::record("governor_wait", || {
                serde_json::json!({
                    "phase": phase.name(),
                    "bytes": cost.get(),
                    "seconds": started.elapsed().as_secs_f64(),
                    "finishing": finishing,
                    "reserved": reserved.to_string(),
                    "charged": charged.to_string(),
                    "running": running,
                    "queued": queued,
                })
            });
        }
        let mut reservation = Reservation::new(self.clone(), phase, cost.get(), !passed, waited, true);
        if passed {
            reservation.tiny = true;
            track_tiny(true);
        }
        Ok(reservation)
    }

    /// Wait until `ready` holds, helping with offered work in between.
    fn wait(
        &self,
        ready: &dyn Fn(&State) -> bool,
        cancellation: &crate::CancellationToken,
    ) -> Result<MutexGuard<'_, State>> {
        let _helping = Helping::enter();
        if let Some(board) = &self.board {
            // The changes counted when `ready` was last asked. It is asked
            // under the governor's lock and every change is counted after
            // it is made, so a change `ready` did not see moves the count.
            let seen = Cell::new(self.changes.load(Ordering::Acquire));
            return board.wait_helping(
                &self.state,
                &self.released,
                |s| {
                    seen.set(self.changes.load(Ordering::Acquire));
                    ready(s)
                },
                &|| self.changes.load(Ordering::Acquire) != seen.get(),
                cancellation,
            );
        }
        let mut state = self.lock();
        loop {
            if ready(&state) {
                return Ok(state);
            }
            cancellation.check()?;
            state = self
                .released
                .wait_timeout(state, Duration::from_millis(20))
                .map_err(|_| Error::Numerical("the memory governor's lock is poisoned".into()))?
                .0;
        }
    }

    /// Charge `bytes` held across work that may wait (never waits itself).
    /// Part of the interface for the graph builds (see the module notes).
    /// Charges count toward the budget that admissions wait for, but a
    /// waiter is admitted once no admitted phase runs, whatever is charged.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn charge(self: &Arc<Self>, phase: Phase, bytes: usize) -> Reservation {
        let mut state = self.lock();
        state.charged += bytes as u128;
        state.take(phase, bytes, self.budget, false);
        state.stats.charges += 1;
        drop(state);
        // A charge does not make this thread's later admissions immediate.
        let mut charge = Reservation::new(self.clone(), phase, bytes, false, false, false);
        charge.charged = true;
        track_charge(true);
        charge
    }

    /// Charge `bytes` for work a spare worker may take on for another
    /// thread, if an admission of them would start now without waiting
    /// next to what is reserved (decided under the same lock as the charge):
    /// `None` leaves the work to the thread that needs it. Never waits. The
    /// charge may move to another thread with the work's result.
    pub(crate) fn try_charge(self: &Arc<Self>, phase: Phase, bytes: usize) -> Option<Charge> {
        let mut state = self.lock();
        if self.budget != 0 && !(state.queue.is_empty() && state.fits(bytes, self.budget)) {
            state.stats.refused += 1;
            return None;
        }
        state.charged += bytes as u128;
        state.take(phase, bytes, self.budget, false);
        state.stats.charges += 1;
        drop(state);
        Some(Charge {
            governor: self.clone(),
            phase,
            bytes,
        })
    }

    fn release(&self, bytes: usize, running: bool, charged: bool, tiny: bool) {
        let mut state = self.lock();
        debug_assert!(state.reserved >= bytes as u128 && state.running >= usize::from(running));
        state.reserved -= bytes as u128;
        if charged {
            debug_assert!(state.charged >= bytes as u128);
            state.charged -= bytes as u128;
        }
        if tiny {
            debug_assert!(state.tiny >= bytes as u128);
            state.tiny -= bytes as u128;
        }
        state.running -= usize::from(running);
        drop(state);
        self.wake();
    }
}

/// Marks this thread as helping while it waits for an admission.
struct Helping;

impl Helping {
    fn enter() -> Self {
        HELPING.with(|h| h.set(h.get() + 1));
        Self
    }
}

impl Drop for Helping {
    fn drop(&mut self) {
        HELPING.with(|h| h.set(h.get() - 1));
    }
}

/// A phase's share of the budget, returned when dropped. It stays on the
/// thread that took it.
pub(crate) struct Reservation {
    governor: Arc<Governor>,
    phase: Phase,
    bytes: usize,
    /// Whether it counts as running (it was admitted through the queue).
    running: bool,
    /// Whether its admission had to wait.
    waited: bool,
    /// Whether it makes this thread's admissions immediate.
    held: bool,
    /// Whether it is held as a charge.
    charged: bool,
    /// Whether it is a tiny admission that passed the queue
    /// ([`TINY_ADMISSION`]).
    tiny: bool,
    _thread: PhantomData<*const ()>,
}

impl Reservation {
    fn new(
        governor: Arc<Governor>,
        phase: Phase,
        bytes: usize,
        running: bool,
        waited: bool,
        held: bool,
    ) -> Self {
        if held {
            HELD.with(|count| count.set(count.get() + 1));
            track_transport(phase, bytes, true);
        }
        Self {
            governor,
            phase,
            bytes,
            running,
            waited,
            held,
            charged: false,
            tiny: false,
            _thread: PhantomData,
        }
    }

    /// Whether its admission waited for the budget.
    pub(crate) fn waited(&self) -> bool {
        self.waited
    }

    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn phase(&self) -> Phase {
        self.phase
    }

    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn bytes(&self) -> usize {
        self.bytes
    }

    /// Keep the bytes as a [charge](Governor::charge): for a working set
    /// whose result outlives the phase and may be held across work that
    /// waits. It no longer counts as running, nor makes this thread's
    /// admissions immediate.
    pub(crate) fn into_charge(mut self) -> Reservation {
        {
            let mut state = self.governor.lock();
            state.running -= usize::from(self.running);
            if !self.charged {
                state.charged += self.bytes as u128;
                state.note_peak();
            }
            if self.tiny {
                state.tiny -= self.bytes as u128;
            }
            state.stats.charges += 1;
        }
        if self.tiny && self.held {
            track_tiny(false);
        }
        self.tiny = false;
        if !self.charged {
            track_charge(true);
        }
        self.charged = true;
        if self.held {
            HELD.with(|held| held.set(held.get() - 1));
            track_transport(self.phase, self.bytes, false);
        }
        self.running = false;
        self.held = false;
        self.governor.wake();
        self
    }

    /// Replace the estimate with `bytes` (a measured size, or what is still
    /// held); never waits. Part of the interface for the graph builds. A
    /// tiny admission that passed the waiters and grows past
    /// [`TINY_ADMISSION`], or past the tiny admissions' share of the budget
    /// ([`TINY_SHARE`]), counts as running from then on, as if it had been
    /// admitted through the queue (and as an overdraft if it takes the
    /// reserved bytes past the budget): the tiny admissions never hold more
    /// than their share (Review E7 L1).
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn resize(&mut self, bytes: usize) {
        let mut state = self.governor.lock();
        let budget = self.governor.budget;
        state.reserved = state.reserved - self.bytes as u128 + bytes as u128;
        if self.charged {
            state.charged = state.charged - self.bytes as u128 + bytes as u128;
        }
        let mut ran = false;
        if self.tiny {
            let tiny = state.tiny - self.bytes as u128;
            if bytes > TINY_ADMISSION || tiny + bytes as u128 > (budget / TINY_SHARE) as u128 {
                state.tiny = tiny;
                state.running += 1;
                state.stats.peak_running = state.stats.peak_running.max(state.running);
                if budget != 0 && state.reserved > budget as u128 {
                    state.stats.overdrafts += 1;
                }
                self.tiny = false;
                self.running = true;
                ran = true;
            } else {
                state.tiny = tiny + bytes as u128;
            }
        }
        state.note_largest(self.phase, bytes);
        state.note_peak();
        drop(state);
        if ran && self.held {
            track_tiny(false);
        }
        if self.held {
            track_transport(self.phase, self.bytes, false);
            track_transport(self.phase, bytes, true);
        }
        let shrunk = bytes < self.bytes;
        self.bytes = bytes;
        if shrunk {
            self.governor.wake();
        }
    }
}

impl Drop for Reservation {
    fn drop(&mut self) {
        if self.held {
            HELD.with(|held| held.set(held.get() - 1));
            track_transport(self.phase, self.bytes, false);
            if self.tiny {
                track_tiny(false);
            }
        }
        if self.charged {
            track_charge(false);
        }
        self.governor.release(self.bytes, self.running, self.charged, self.tiny);
    }
}

/// Bytes charged for work a spare worker took on for another thread
/// ([`Governor::try_charge`]), returned when dropped. Unlike a
/// [`Reservation`] it touches no thread's admissions, so it may move
/// between threads with what it covers.
pub(crate) struct Charge {
    governor: Arc<Governor>,
    phase: Phase,
    bytes: usize,
}

impl Charge {
    pub(crate) fn bytes(&self) -> usize {
        self.bytes
    }

    /// Replace the charged bytes with `bytes` (what is held now); never
    /// waits.
    pub(crate) fn resize(&mut self, bytes: usize) {
        let mut state = self.governor.lock();
        state.reserved = state.reserved - self.bytes as u128 + bytes as u128;
        state.charged = state.charged - self.bytes as u128 + bytes as u128;
        state.note_largest(self.phase, bytes);
        state.note_peak();
        drop(state);
        let shrunk = bytes < self.bytes;
        self.bytes = bytes;
        if shrunk {
            self.governor.wake();
        }
    }
}

impl Drop for Charge {
    fn drop(&mut self) {
        self.governor.release(self.bytes, false, true, false);
    }
}

/// Working-set estimates of the governed phases of a flow, in bytes. They
/// decide only when a phase runs. `complex_bytes` is the solver's size of
/// one complex value at a precision ([`crate::series_limits::complex_bytes`]).
pub(crate) mod estimate {
    use crate::Precision;

    fn complex(p: Precision) -> u128 {
        crate::series_limits::complex_bytes(p)
    }

    fn bytes(value: u128) -> usize {
        usize::try_from(value).unwrap_or(usize::MAX)
    }

    /// The eliminations of the resonant systems a numerical Frobenius
    /// evaluation of `components` components keeps for its further columns
    /// (`frobenius::resonant::ResonantFactors`), at most
    /// [`crate::frobenius::resonant_cache_bytes`]: part of the working set
    /// of every evaluation, held until it ends.
    fn resonant_cache(components: usize, p: Precision) -> u128 {
        #[cfg(feature = "native")]
        return crate::frobenius::resonant_cache_bytes(components, p);
        #[cfg(not(feature = "native"))]
        {
            let _ = (components, p);
            0
        }
    }

    /// A Frobenius basis held whole: `columns` columns of `components`
    /// components over `orders` orders (one log power each), and the
    /// resonant eliminations its evaluation keeps.
    pub(crate) fn basis(columns: usize, components: usize, orders: usize, p: Precision) -> usize {
        bytes(
            (columns as u128)
                .saturating_mul(components as u128)
                .saturating_mul(orders as u128)
                .saturating_mul(complex(p))
                .saturating_add(resonant_cache(components, p)),
        )
    }

    /// The transient storage of a numerical Frobenius recurrence of
    /// `components` components through an eigenspace of `columns` leading
    /// vectors, in `n^2` values per vector: what the resonant solves of its
    /// columns (each with up to about as many logarithm powers as the
    /// eigenspace has vectors) allocate beside the eliminations the
    /// evaluation keeps. Measured on the five-loop endpoint streams at 884
    /// bits and order 81 (allocated at most): 749 MB for 148 masters whose
    /// widest eigenspace has 15 vectors (D0247), and 880 MB for 142 masters
    /// with 17 (D0471), of which the eliminations may keep 245 and 226 MB:
    /// 4.4 and 5.4 `n^2` values per vector beside them, and the estimates
    /// 824 and 830 MB.
    pub(crate) const STREAM_WORK_PER_VECTOR: u128 = 5;

    /// The bytes of [`STREAM_WORK_PER_VECTOR`] for an eigenspace of
    /// `columns` leading vectors.
    pub(crate) fn stream_work(components: usize, columns: usize, p: Precision) -> usize {
        let n = components as u128;
        bytes(
            n.saturating_mul(n)
                .saturating_mul(columns.max(1) as u128)
                .saturating_mul(STREAM_WORK_PER_VECTOR)
                .saturating_mul(complex(p)),
        )
    }

    /// A streamed basis that retains `values` coefficient values, and keeps
    /// one running column of `components` components over `orders` orders,
    /// the resonant eliminations of its evaluation, and the transient
    /// storage of its widest eigenspace, of `widest` leading vectors
    /// ([`stream_work`]).
    pub(crate) fn stream(values: u128, components: usize, orders: usize, widest: usize, p: Precision) -> usize {
        bytes(
            values
                .saturating_add((components as u128).saturating_mul(orders as u128))
                .saturating_mul(complex(p))
                .saturating_add(resonant_cache(components, p))
                .saturating_add(stream_work(components, widest, p) as u128),
        )
    }

    /// A streamed basis whose digest keeps `digest` coefficient values
    /// beside its running column of `components` components over `orders`
    /// orders, the resonant eliminations of its evaluation and the transient
    /// storage of its widest eigenspace, of `widest` leading vectors
    /// ([`stream_work`]). The digest is filled over the stream's orders
    /// while the transient storage is taken by the resonant solves, so the
    /// two peaks do not coincide: the larger is counted whole and half the
    /// smaller ([`stream`] counts both whole). Measured on the five-loop
    /// endpoint streams at 884 bits and order 81 (allocated at most): with
    /// digests of 1,954,192 and 2,279,668 values (684 and 798 MB at 350 B a
    /// value; their words, of fixed width in the top orders, allocate 429
    /// and 511 MB), 847 MB for 148 masters and 951 MB for 142, 98 and 71 MB
    /// above the same streams without a digest (749 and 880 MB). The sum
    /// estimates 1,508 and 1,628 MB; this 1,221 and 1,328 MB. D0471's
    /// endpoint streams, of 142 masters with digests of about 1.05 M values,
    /// were admitted at 1.20 GB (E7b's trace) and are 1.01 GB here.
    pub(crate) fn digest_stream(digest: u128, components: usize, orders: usize, widest: usize, p: Precision) -> usize {
        let held = digest.saturating_mul(complex(p));
        let work = stream_work(components, widest, p) as u128;
        bytes(
            (components as u128)
                .saturating_mul(orders as u128)
                .saturating_mul(complex(p))
                .saturating_add(resonant_cache(components, p))
                .saturating_add(held.max(work))
                .saturating_add(held.min(work) / 2),
        )
    }

    /// A Frobenius basis held whole that holds `values` coefficient values
    /// (every order and logarithm power of its columns, which
    /// [`basis`] counts one each), and its evaluation of `components`
    /// components: the resonant eliminations it keeps, and transient storage
    /// of about one and a quarter times the basis. Measured on the refined
    /// endpoint bases of 148 and 142 masters at 1326 bits and order 9
    /// (690,864 and 859,526 values): 841 and 1203 MB allocated at most,
    /// 1.8 and 2.4 times the basis beside the eliminations, on the
    /// fixed-width sums. Measured again on the MPFR sums the refined bases
    /// take (Review E9 M-1, `evaluate_refined`): the same 840 and 1203 MB at
    /// 1326 bits, and 769 and 905 MB at 777 bits (696,044 and 867,052
    /// values), 2.4 and 2.5 times the basis beside the eliminations. The
    /// estimate is within 0.93 to 1.17 of all four; a factor of 5/2, which
    /// covers the 777-bit peaks, would price the 148-master basis at 1326
    /// bits 26% above its peak.
    pub(crate) fn evaluated_basis(values: u128, components: usize, p: Precision) -> usize {
        bytes(
            values
                .saturating_mul(9)
                .div_ceil(4)
                .saturating_mul(complex(p))
                .saturating_add(resonant_cache(components, p)),
        )
    }

    /// What a streamed basis still holds once its stream has finished:
    /// `values` coefficient values (its kept values and, when it is
    /// matched, its digest), without the running column.
    pub(crate) fn retained(values: u128, p: Precision) -> usize {
        bytes(values.saturating_mul(complex(p)))
    }

    /// Compiling `matrix`: its exact polynomial rows (about four times the
    /// expressions' storage while they are put over common denominators)
    /// and their values at `p`, a few per entry.
    pub(crate) fn compile(matrix: &[Vec<symbolica::atom::Atom>], p: Precision) -> usize {
        let storage = matrix
            .iter()
            .flatten()
            .map(|entry| entry.as_view().get_byte_size() as u128)
            .sum::<u128>();
        let entries = matrix.iter().map(|row| row.len() as u128).sum::<u128>();
        bytes(
            storage
                .saturating_mul(4)
                .saturating_add(entries.saturating_mul(4).saturating_mul(complex(p))),
        )
    }
}

impl GovernorStats {
    /// The decisions made since `earlier` (a snapshot of the same governor);
    /// the peaks are those since the snapshot (see [`Ledger`]).
    fn since(&self, earlier: &Self) -> Self {
        let mut out = self.clone();
        for k in 0..PHASES {
            out.admissions[k] -= earlier.admissions[k];
            out.waits[k] -= earlier.waits[k];
            out.wait_seconds[k] -= earlier.wait_seconds[k];
        }
        out.nested -= earlier.nested;
        out.charges -= earlier.charges;
        out.ahead -= earlier.ahead;
        out.passed -= earlier.passed;
        out.refused -= earlier.refused;
        out.overdrafts -= earlier.overdrafts;
        out
    }
}

/// A fit's account of its governor: the decisions made while it runs.
/// Fits that share a governor run one after another, so the peaks are the
/// fit's own.
pub(crate) struct Ledger {
    governor: Arc<Governor>,
    start: GovernorStats,
}

impl Ledger {
    /// Open the account of the fit `context` belongs to; `None` outside a
    /// fit with a governor.
    pub(crate) fn open(context: &crate::RunContext) -> Option<Self> {
        let governor = context.symbolic_dags()?.governor().clone();
        let start = governor.restart_peaks();
        Some(Self { governor, start })
    }

    /// The budget the fit's heavy phases share.
    pub(crate) fn budget(&self) -> crate::MemoryBudget {
        self.governor.memory_budget()
    }

    /// One line for the fit's progress log, if any phase was admitted.
    pub(crate) fn report(&self) -> Option<String> {
        let stats = self.governor.stats().since(&self.start);
        let admissions = stats.admissions.iter().sum::<usize>();
        if admissions == 0 {
            return None;
        }
        let waited = Phase::ALL
            .iter()
            .filter(|phase| stats.waits[phase.index()] > 0)
            .map(|phase| {
                format!(
                    "{} {} in {:.1} s",
                    phase.name(),
                    stats.waits[phase.index()],
                    stats.wait_seconds[phase.index()]
                )
            })
            .collect::<Vec<_>>();
        let mib = |bytes: usize| bytes as f64 / f64::from(1u32 << 20);
        let largest = Phase::ALL
            .iter()
            .filter(|phase| stats.largest[phase.index()] > 0)
            .map(|phase| format!("{} {:.1}", phase.name(), mib(stats.largest[phase.index()])))
            .collect::<Vec<_>>();
        Some(format!(
            "memory governor (budget {:.0} MiB): {admissions} admissions, {} waited{}{}{}{}; at most {:.0} MiB reserved ({:.0} MiB charged) and {} phases admitted at once; {} admissions over the budget; largest estimates (MiB): {}",
            mib(self.governor.budget()),
            stats.waits.iter().sum::<usize>(),
            if waited.is_empty() {
                String::new()
            } else {
                format!(" ({})", waited.join(", "))
            },
            if stats.ahead == 0 {
                String::new()
            } else {
                format!(", {} queued ahead to finish work under way", stats.ahead)
            },
            if stats.passed == 0 {
                String::new()
            } else {
                format!(", {} tiny admissions passed waiters", stats.passed)
            },
            if stats.refused == 0 {
                String::new()
            } else {
                format!(", {} spare-worker charges refused", stats.refused)
            },
            mib(stats.peak_reserved),
            mib(stats.peak_charged),
            stats.peak_running,
            stats.overdrafts,
            largest.join(", "),
        ))
    }
}

/// Graph-build working sets estimated below this run without a reservation:
/// most sector searches, ray searches and small envelope boxes hold a few
/// megabytes, and governing them would only add waits.
pub(crate) const LARGE_BUILD: usize = 64 << 20;

/// Estimated bytes per elimination row of a native sector search (RustRed
/// GPLU): G6's largest search held 30.1 M U entries over 97,000 rows, about
/// 310 stored entries of 16 bytes per row.
pub(crate) const BUILD_BYTES_PER_ROW: usize = 5 << 10;

/// Admit a heavy graph-build phase (a wave of sector searches, an envelope
/// box, an exact trace) with the working set `bytes` estimates, in the fit
/// `context` belongs to. `None` outside a fit with a governor, and for an
/// estimate below [`LARGE_BUILD`], which runs at once without a reservation.
///
/// The caller must keep the governor's rules (module notes): call it on the
/// thread that offers the phase's work, before the work starts and never
/// from inside offered work; while the reservation is held, wait only for
/// the helpers that took that work, never for a lock, another build or a
/// result a waiting worker produces. Re-estimate with
/// [`Reservation::resize`] once the size is measured. A builder that holds
/// its family's build lock may wait here: no admitted phase waits for a
/// graph build, and the waiter helps with offered work meanwhile.
pub(crate) fn admit_build(
    context: &crate::RunContext,
    bytes: impl Fn() -> usize,
) -> Result<Option<Reservation>> {
    if bytes() < LARGE_BUILD {
        return Ok(None);
    }
    admit_in(context, Phase::Build, bytes)
}

/// Admit `phase` with the estimate `bytes` (see [`Governor::admit`]) in
/// the fit `context` belongs to; `None` outside a fit with a governor.
pub(crate) fn admit_in(
    context: &crate::RunContext,
    phase: Phase,
    bytes: impl Fn() -> usize,
) -> Result<Option<Reservation>> {
    match context.symbolic_dags() {
        Some(dags) => dags
            .governor()
            .admit(phase, bytes, &context.cancellation)
            .map(Some),
        None => Ok(None),
    }
}

/// The budget a fit of `options` uses: [`crate::FlowOptions::memory_budget`]
/// if the request sets it, otherwise [`BUDGET_VARIABLE`] if that is set,
/// otherwise [`default_budget`] of the process's [`memory_ceiling`]. It is
/// read when the fit starts. The variable is checked even when the request
/// sets the budget, so a malformed value never goes unnoticed. The budget
/// decides only when a heavy phase runs, so it is left out of the options'
/// debug form, which identifies archived samples.
pub(crate) fn budget_for(options: &crate::FlowOptions) -> Result<crate::MemoryBudget> {
    #[cfg(test)]
    if let Some(budget) = TEST_BUDGET.with(Cell::get) {
        return Ok(crate::MemoryBudget {
            bytes: budget,
            source: crate::MemoryBudgetSource::Environment,
        });
    }
    let environment = budget_from(std::env::var_os(BUDGET_VARIABLE).as_deref())?;
    Ok(choose_budget(options.memory_budget, environment, || {
        default_budget(memory_ceiling())
    }))
}

/// The request's budget wins over the environment's, which wins over
/// `default` (see [`budget_for`]). A default budget keeps
/// [`crate::MemoryBudgetSource::Default`] whatever its size, so it never
/// sizes the graph table or the kept envelope boxes.
fn choose_budget(
    requested: Option<usize>,
    environment: Option<usize>,
    default: impl FnOnce() -> usize,
) -> crate::MemoryBudget {
    use crate::MemoryBudgetSource as Source;
    let (bytes, source) = match (requested, environment) {
        (Some(bytes), _) => (bytes, Source::Request),
        (None, Some(bytes)) => (bytes, Source::Environment),
        (None, None) => (default(), Source::Default),
    };
    crate::MemoryBudget { bytes, source }
}

/// The budget the variable's value sets: none if it is unset or empty. A
/// value that is set but is not a size is an error rather than the default:
/// a fit meant to run without a budget, or with a larger one, would
/// otherwise wait for the default unnoticed.
fn budget_from(value: Option<&std::ffi::OsStr>) -> Result<Option<usize>> {
    let Some(value) = value else {
        return Ok(None);
    };
    let text = value.to_string_lossy();
    if text.trim().is_empty() {
        return Ok(None);
    }
    parse_budget(&text).map(Some).ok_or_else(|| {
        Error::InvalidInput(format!(
            "{BUDGET_VARIABLE}={text:?} is not a memory size: give bytes, or a whole number with a K, M or G suffix (binary units), or `off`"
        ))
    })
}

pub(crate) use crate::options::parse_memory_budget as parse_budget;

#[cfg(test)]
mod tests;
