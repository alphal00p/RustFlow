//! Shared raw symbolic-regulator reduction graphs.
//!
//! Sampled reduction used to run one complete native IBP search per regulator
//! coordinate. Here one raw search per family keeps the regulator symbolic and
//! is never flattened in it. Its rules form a directed acyclic graph that every
//! coordinate replays on its own exact rational fiber: each distinct stored
//! coefficient is specialized exactly to the remaining variables before any
//! arithmetic, so no substitution involves the regulator.
//!
//! The graph is stored compactly (`RawGraph`: interned integrals, flat rule
//! rows, deduplicated coefficients). A replay of at least
//! `MODULAR_MIN_NODES` retained nodes over at most one remaining variable is
//! certified multi-prime modular arithmetic (`native::modular_replay`):
//! rational reconstruction in the variable, CRT lifting with rational
//! reconstruction stable for one more prime, and independent verification
//! primes. Anything it declines replays exactly over Q(variable).
//!
//! Soundness on a fiber:
//! * every stored guard is specialized first; a guard or coefficient
//!   denominator vanishing identically on the fiber makes the coordinate fall
//!   back to a fresh sampled search;
//! * a leaf surviving with a nonzero coefficient must be a searched integral.
//!   Exact frontier pruning during the raw search ran on the searching
//!   coordinate's fiber only, so an unsearched leaf (an accidental
//!   cancellation there) extends the graph by another raw search instead of
//!   ever being returned as a master.
//!
//! A table is scoped to one fit and shared by every coordinate, refinement
//! attempt, recovery provider and recursive child. Each family is searched by
//! one thread at a time (single flight); other coordinates needing the same
//! family wait for it instead of repeating the search. A build is a leaf
//! operation: it never touches another family's entry or the sample workers'
//! pool, so waiting cannot deadlock.
//!
//! Master bases (Review E3 M4): every coordinate of a fit replays the one
//! graph of a family, and an extension starts from that graph's rules and
//! only adds rules for integrals it had not searched; so the coordinates
//! reduce onto one set of masters, whatever the envelope's kept boxes (which
//! only the build sees) held. Three paths give one coordinate a search of
//! its own: a degenerate fiber or more than `MAX_EXTENSIONS` extensions
//! redo its whole preparation with a fresh sampled search ("falling back to
//! a fresh sampled reduction"), a search that observed the probe-point
//! override is used once and never published, and a graph the table evicted
//! is built again ("... (rebuilt: the table evicted the family's earlier
//! graph ...)"). Such a search may keep other boxes, and so other masters.
//! That is sound: a flow's differential system comes from one reduction
//! (the last closure round's, `build_differential_system`), and the fit
//! combines its coordinates only through the targets' values
//! (`fit_epsilon`), each coordinate evaluated on its own. Between runs the
//! graphs themselves can differ, with the kept boxes a process left.
use super::*;
use crate::native::{
    EpsilonFiber, ExactSubstitution, FamilyCost, PreparedReplay, RawGraph, RawReplay, RawRestart,
    RawSearch, ReplayBudget, ReplayCost, ReplayMode, ReplayReport,
};
use std::cell::Cell;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, TryLockError};

#[cfg(test)]
mod bench;
mod dump;
#[cfg(test)]
mod tests;

/// The native search policy of a backend that supports shared raw graphs.
#[doc(hidden)]
#[derive(Clone, Copy)]
pub struct NativeDagProfile<'a> {
    pub(crate) backend: &'a RustRedBackend,
    pub(crate) substitution: ExactSubstitution,
}

thread_local! {
    /// Whether a search of this thread that would wait for another thread's
    /// build of the same family returns [`BUSY_SHARED_GRAPH`] instead.
    static DEFER_BUSY: Cell<bool> = const { Cell::new(false) };
}

/// Prefix of the error returned instead of waiting for another thread's
/// build of the same family, when deferral is enabled on this thread.
pub(crate) const BUSY_SHARED_GRAPH: &str = "shared symbolic reduction graph is being built";

pub(crate) fn is_busy_shared_graph(error: &Error) -> bool {
    matches!(error, Error::Reduction(message) if message.starts_with(BUSY_SHARED_GRAPH))
}

/// Run `f` with deferral of busy shared graphs enabled or disabled on this
/// thread, restoring the previous setting afterwards (also when unwinding).
/// A caller with independent work enables it while it only prepares a flow,
/// and disables it before work that must not be abandoned.
pub(crate) fn with_busy_deferral<R>(enabled: bool, f: impl FnOnce() -> R) -> R {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            DEFER_BUSY.with(|flag| flag.set(self.0));
        }
    }
    let _restore = Restore(DEFER_BUSY.with(|flag| flag.replace(enabled)));
    f()
}

/// Replays that expose unsearched leaves extend the graph at most this many
/// times per call before the coordinate falls back to a fresh sampled search.
const MAX_EXTENSIONS: usize = 4;
/// Trim the allocator after a build adding at least this many rules.
const TRIM_RULES: usize = 10_000;
/// ... or after a build one of whose numeric sector searches eliminated at
/// least this many rows (about 100 MB at `BUILD_BYTES_PER_ROW`).
const TRIM_ROWS: usize = 20_000;
/// Replays of fewer retained nodes run at once: their working sets are a
/// few megabytes. Larger ones are admitted by the fit's memory governor
/// ([`crate::governor`]) with their estimated working sets
/// ([`crate::native::PreparedReplay::working_set`]).
const LARGE_REPLAY: usize = 4_096;
/// After a replay of at least this many retained nodes, the last large
/// replay to finish returns freed pages to the operating system.
const TRIM_REPLAY: usize = 32_768;

/// A raw symbolic graph: unflattened rules with symbolic regulator, all guards
/// of every search, and every searched integral, in compact form.
pub(crate) struct RawDag {
    pub(crate) graph: RawGraph,
    // The graph's coefficients parsed for replay, filled by the first
    // replays that need them and shared by every fiber's replay of this
    // snapshot (no fiber-dependent data), and the layouts its running
    // replays share.
    replay: crate::native::ReplayCache,
    // Digests of the request sets already searched together. A searched leaf
    // without a rule is not final: like a sampled session, which searches
    // requested residuals again, a new request containing it searches it
    // again together with its other targets, where it may reduce.
    requests: BTreeSet<[u8; 32]>,
    bytes: usize,
}

fn request_key(targets: &[Integral]) -> [u8; 32] {
    let sorted = targets.iter().collect::<BTreeSet<_>>();
    *blake3::hash(format!("{sorted:?}").as_bytes()).as_bytes()
}

impl RawDag {
    fn new(graph: RawGraph, requests: BTreeSet<[u8; 32]>) -> Self {
        // A request digest is held in an ordered set node.
        let bytes = graph.footprint() + 64 * requests.len();
        Self {
            graph,
            replay: Default::default(),
            requests,
            bytes,
        }
    }
    /// Every target has a rule, or this exact request was searched.
    fn covers(&self, targets: &[Integral]) -> bool {
        targets.iter().all(|t| self.graph.contains_rule(t))
            || self.requests.contains(&request_key(targets))
    }
}

/// Per-family state: the current immutable snapshot and a single-flight lock.
#[derive(Default)]
struct DagEntry {
    snapshot: Mutex<Option<Arc<RawDag>>>,
    build: Mutex<()>,
    last_use: AtomicU64,
    // The family name and a short digest of its typed key, for reports.
    label: String,
    // Measured replay costs by target set ([`request_key`]) and what the
    // family's sets learned together, which choose between modular and
    // exact replay on later fibers.
    costs: Mutex<Costs>,
    // The target set requested next after each target set on earlier
    // fibers, replayed jointly with it on later ones.
    follow: Mutex<Follow>,
    // Exact native search outcomes (fixed rays, generic numerator domains,
    // batches) shared by every raw search of this family, whichever sample
    // worker runs it: an extension re-solves the family's sectors and would
    // otherwise repeat the searches of earlier rounds. Charged to the
    // table's budget and released with the family's graph, or earlier when
    // idle families' memos exceed the table's memo budget or the table
    // exceeds its budget (idle memos go before any graph).
    memo: Mutex<Option<Arc<crate::native::RayMemo>>>,
    // Table tick of the last raw search that took the memo.
    memo_use: AtomicU64,
    // Whether a memo of this family was dropped: a raw search that then
    // starts with a new one repeats searches the dropped one had kept.
    memo_dropped: AtomicBool,
    // The family's front-end state (sources, zero census, symmetry bank and
    // census shards) and an opaque slot for an incremental envelope, reused
    // by every raw search of this family and attached to each new search
    // memo. Cleared with the family's graph when that is evicted, and when
    // the table releases its idle search memos.
    family: Arc<crate::native::FamilyCache>,
    // A fresh search of this family whose RHS closure outgrew `max_targets`.
    closure_limit: Mutex<Option<ClosureLimit>>,
    // Whether the table evicted a graph of this family: the next build is a
    // rebuild, whose masters coordinates that replayed the earlier graph may
    // not share (see the module documentation).
    evicted: AtomicBool,
}

/// The targets and error of a fresh raw search that outgrew `max_targets`.
/// Every request of a family in one table belongs to the same evaluation,
/// which that error fails; a later fresh search of the same or more targets
/// on another fiber returns the error at once instead of searching again.
/// (At five loops D1992's sample workers repeated the failing search one
/// after another: 208.8 s to the error under the fit lock, 80.0 s with one
/// search and 15 repeats answered from it.)
struct ClosureLimit {
    targets: BTreeSet<Vec<i16>>,
    epsilon: Rational,
    message: String,
}

/// Replay costs of one family's target sets.
#[derive(Default)]
struct Costs {
    sets: ahash::HashMap<[u8; 32], ReplayCost>,
    family: FamilyCost,
}

impl Costs {
    /// The costs of `key`, making room for a new set first.
    fn set(&mut self, key: [u8; 32]) -> (&mut ReplayCost, &mut FamilyCost) {
        if self.sets.len() >= MAX_COSTS && !self.sets.contains_key(&key) {
            // The family's claim and what it learned stay.
            self.sets.clear();
        }
        (self.sets.entry(key).or_default(), &mut self.family)
    }
}

/// Predicted next requests of one family and the bytes they hold, charged
/// to the table's budget with the family's graph.
#[derive(Default)]
struct Follow {
    next: ahash::HashMap<[u8; 32], Arc<Vec<Integral>>>,
    bytes: usize,
}

/// Target sets whose replay costs one entry remembers.
const MAX_COSTS: usize = 4096;
/// Target sets whose next request one entry remembers. A D186 or D187
/// family sees two to five distinct request sets.
const MAX_FOLLOW: usize = 256;
/// Bytes of predicted reductions one backend (one fiber) keeps waiting for
/// their request; a larger joint replay is not kept.
const MAX_PREFETCH_BYTES: usize = 32 << 20;
/// Bytes of predicted reductions all backends of one table (one fit, every
/// sample worker) hold at once. A worker preparing a flow holds them beside
/// other workers' transports and endpoint bases; past this a prediction is
/// not kept and its request replays alone.
const MAX_TABLE_PREFETCH_BYTES: usize = 64 << 20;
/// Charged bytes the search memos of families not being searched may keep
/// together, least recently searched dropped first. Without a bound,
/// D187's 177 families kept 0.9 GB charged and its first grid peaked 0.4 GB
/// higher; a family searched again after its memo was dropped only repeats
/// its searches. Since banks and memos keep their rules packed, a charge is
/// close to the memo's real bytes and the former bound of two session
/// budgets (512 MiB) no longer bound: about 110 MB of idle memos stayed
/// live to the end of D186's fit. At 32 MiB they hold about 40 MB on D186
/// and D187, the build side's peak (allocation-tagged 16-worker fits)
/// was 233 MB on D186 and 226 MB on D187 (306 and 206 MB with the former
/// bound, peaks set by the searches in flight), and the fits used no more
/// CPU (1594 and 1558 CPU seconds, against 1633 and 1568).
const MAX_IDLE_MEMO_BYTES: usize = 32 << 20;

/// Approximate heap and inline bytes of a predicted request.
fn targets_bytes(targets: &[Integral]) -> usize {
    // The key, the map slot, the `Arc` and the vector.
    let fixed = 32 + 64 + std::mem::size_of::<Vec<Integral>>();
    fixed
        + targets
            .iter()
            .map(|t| std::mem::size_of::<Integral>() + t.0.len() * std::mem::size_of::<i16>())
            .sum::<usize>()
}

/// Approximate heap and inline bytes of a reduction (64 bytes per ordered
/// map entry).
fn reduction_bytes(reduction: &Reduction) -> usize {
    let integral =
        |i: &Integral| std::mem::size_of::<Integral>() + i.0.len() * std::mem::size_of::<i16>();
    let atom = |a: &Atom| std::mem::size_of::<Atom>() + a.as_view().get_data().len();
    reduction
        .rules
        .iter()
        .map(|(target, terms)| {
            64 + integral(target)
                + terms
                    .iter()
                    .map(|(i, c)| 64 + integral(i) + atom(c))
                    .sum::<usize>()
        })
        .sum::<usize>()
        + reduction.residuals.iter().map(integral).sum::<usize>()
        + reduction.nonzero_conditions.iter().map(atom).sum::<usize>()
}

impl DagEntry {
    fn current(&self) -> Result<Option<Arc<RawDag>>> {
        Ok(self.snapshot.lock().map_err(poisoned)?.clone())
    }

    /// The remembered closure-limit error if a fresh search of a subset of
    /// `targets` already outgrew `max_targets`.
    fn closure_limited(&self, targets: &[Vec<i16>]) -> Result<Option<Error>> {
        let limit = self.closure_limit.lock().map_err(poisoned)?;
        Ok(limit
            .as_ref()
            .filter(|limit| {
                let targets = targets.iter().collect::<BTreeSet<_>>();
                limit.targets.iter().all(|t| targets.contains(t))
            })
            .map(|limit| {
                Error::Limit(format!(
                    "{} (this family's search at epsilon={} hit the limit; not searched again)",
                    limit.message, limit.epsilon
                ))
            }))
    }

    /// The costs of `key` and its family's.
    fn cost(&self, key: &[u8; 32]) -> Result<(ReplayCost, FamilyCost)> {
        let costs = self.costs.lock().map_err(poisoned)?;
        Ok((
            costs.sets.get(key).copied().unwrap_or_default(),
            costs.family,
        ))
    }

    /// The budget a replay of `key` would be given now
    /// ([`ReplayCost::peek`]), for its admission estimate.
    fn peek_budget(
        &self,
        key: &[u8; 32],
        eligible: impl FnOnce(ReplayBudget) -> bool,
    ) -> ReplayBudget {
        self.cost(key).map_or_else(
            |_| ReplayBudget::default(),
            |(cost, family)| cost.peek(family, eligible),
        )
    }

    /// The budget of a replay of `key` about to start, claiming the
    /// family's single unmeasured modular attempt if it would make it
    /// ([`ReplayCost::claim`]), and why that budget skips the modular replay
    /// if it does; a claim is released by [`Self::release_probe`].
    fn claim_budget(
        &self,
        key: [u8; 32],
        eligible: impl FnOnce(ReplayBudget) -> bool,
    ) -> Result<(ReplayBudget, crate::native::Probe, crate::native::Skipped)> {
        let mut costs = self.costs.lock().map_err(poisoned)?;
        let (cost, family) = costs.set(key);
        let skipped = cost.skipped_in(*family);
        let (budget, probe) = cost.claim(family, eligible);
        let skipped = match probe {
            crate::native::Probe::Deferred => crate::native::Skipped::Deferred,
            _ => skipped,
        };
        Ok((budget, probe, skipped))
    }

    fn release_probe(&self) {
        if let Ok(mut costs) = self.costs.lock() {
            costs.family.probing = false;
        }
    }

    fn record_cost(&self, key: [u8; 32], report: &crate::native::ReplayReport) -> Result<()> {
        let mut costs = self.costs.lock().map_err(poisoned)?;
        let (cost, family) = costs.set(key);
        cost.record_in(family, report);
        Ok(())
    }

    fn next_request(&self, key: &[u8; 32]) -> Result<Option<Arc<Vec<Integral>>>> {
        Ok(self.follow.lock().map_err(poisoned)?.next.get(key).cloned())
    }

    /// Remember `targets` as the request after `previous`; whether the
    /// held bytes grew.
    fn record_next_request(&self, previous: [u8; 32], targets: &[Integral]) -> Result<bool> {
        let mut follow = self.follow.lock().map_err(poisoned)?;
        if follow.next.get(&previous).is_some_and(|t| **t == targets) {
            return Ok(false);
        }
        if follow.next.len() >= MAX_FOLLOW && !follow.next.contains_key(&previous) {
            *follow = Follow::default();
        }
        let added = targets_bytes(targets);
        if let Some(replaced) = follow.next.insert(previous, Arc::new(targets.to_vec())) {
            follow.bytes -= targets_bytes(&replaced);
        }
        follow.bytes += added;
        Ok(true)
    }

    /// Bytes of the remembered next requests.
    fn predictor_bytes(&self) -> Result<usize> {
        Ok(self.follow.lock().map_err(poisoned)?.bytes)
    }

    /// Forget the next requests, with the family's evicted graph.
    fn forget_predictions(&self) -> Result<()> {
        *self.follow.lock().map_err(poisoned)? = Follow::default();
        Ok(())
    }

    /// The search memo of this family's raw searches, and whether it is a
    /// new one in place of one that was dropped (the search then repeats
    /// what the dropped memo had kept).
    fn search_memo(&self) -> Result<(Arc<crate::native::RayMemo>, bool)> {
        let mut memo = self.memo.lock().map_err(poisoned)?;
        let again = memo.is_none() && self.memo_dropped.load(Ordering::Relaxed);
        Ok((
            memo.get_or_insert_with(|| {
                Arc::new(crate::native::RayMemo::with_family(self.family.clone()))
            })
            .clone(),
            again,
        ))
    }

    /// Bytes charged to the family's search memo.
    fn memo_bytes(&self) -> Result<usize> {
        Ok(self
            .memo
            .lock()
            .map_err(poisoned)?
            .as_ref()
            .map_or(0, |memo| memo.charged()))
    }

    /// Release the search memo, with the family's evicted graph.
    fn forget_memo(&self) -> Result<()> {
        if self.memo.lock().map_err(poisoned)?.take().is_some() {
            self.memo_dropped.store(true, Ordering::Relaxed);
        }
        Ok(())
    }
}

/// The replay of a predicted next request, made jointly with the previous
/// one on the same graph snapshot.
struct Prefetched {
    entry: Arc<DagEntry>,
    key: [u8; 32],
    snapshot: std::sync::Weak<RawDag>,
    reduction: Reduction,
    report: ReplayReport,
    /// [`reduction_bytes`] of `reduction`.
    bytes: usize,
    /// Its share of the table's prefetch budget, once kept.
    charge: Option<PrefetchCharge>,
}

/// Bytes a kept prediction holds of its table's prefetch budget, returned
/// when the prediction is taken or dropped.
struct PrefetchCharge {
    held: Arc<AtomicUsize>,
    bytes: usize,
}

impl Drop for PrefetchCharge {
    fn drop(&mut self) {
        self.held.fetch_sub(self.bytes, Ordering::AcqRel);
    }
}

/// Per backend (one fiber): the last request of each family, and joint
/// replays awaiting their request.
#[derive(Default)]
struct Requests {
    last: Vec<(Arc<DagEntry>, [u8; 32])>,
    prefetched: Vec<Prefetched>,
}

fn poisoned<T>(_: std::sync::PoisonError<T>) -> Error {
    Error::Reduction("symbolic reduction graph table poisoned".into())
}

/// Counters of one table, for tests and progress reports.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct DagStats {
    pub(crate) builds: usize,
    pub(crate) extensions: usize,
    /// Builds and extensions that started with a new search memo after the
    /// family's memo was dropped: they repeat searches it had kept. The
    /// cost of [`MAX_IDLE_MEMO_BYTES`] shows here.
    pub(crate) memo_restarts: usize,
    pub(crate) replays: usize,
    pub(crate) modular_replays: usize,
    pub(crate) modular_declines: usize,
    /// Replays that skipped modular replay, measured costlier.
    pub(crate) modular_skips: usize,
    /// Replays of a predicted next request made jointly with the previous
    /// request, and requests served by them.
    pub(crate) joint_replays: usize,
    pub(crate) joint_hits: usize,
    /// Joint replays whose predicted reduction exceeded the per-backend or
    /// the table's prefetch budget and was not kept.
    pub(crate) joint_oversized: usize,
    /// The most bytes of predicted reductions held at once by all backends.
    pub(crate) peak_prefetched: usize,
    pub(crate) fallbacks: usize,
    /// Replays charged to the large-replay budget, those that waited for
    /// it, and the most that ran at once.
    pub(crate) large_replays: usize,
    pub(crate) replay_waits: usize,
    pub(crate) peak_large_replays: usize,
    pub(crate) evictions: usize,
    pub(crate) bytes: usize,
    pub(crate) peak_bytes: usize,
    /// Fresh raw searches that outgrew `max_targets`, and later requests
    /// answered with that remembered error instead of a new search.
    pub(crate) closure_limits: usize,
    pub(crate) closure_limit_repeats: usize,
}

#[cfg(test)]
thread_local! {
    /// The replay mode of tables created on this test thread.
    pub(crate) static TEST_REPLAY: std::cell::Cell<Option<ReplayMode>> =
        const { std::cell::Cell::new(None) };
}

fn test_replay() -> Option<ReplayMode> {
    #[cfg(test)]
    {
        TEST_REPLAY.get()
    }
    #[cfg(not(test))]
    {
        None
    }
}

type Bucket = Vec<(IntegralFamily, String, Arc<DagEntry>)>;

/// The large replays running at once (their bytes are reserved with the
/// governor).
struct ReplayGate {
    active: usize,
    /// Whether a replay that finished since the last trim was large enough
    /// to trim after.
    trim: bool,
}

/// A fit-scoped table of shared raw symbolic reduction graphs.
pub struct SymbolicDags {
    entries: Mutex<BTreeMap<String, Bucket>>,
    permits: Mutex<usize>,
    released: Condvar,
    budget: usize,
    // The large replays running at once.
    replays: Mutex<ReplayGate>,
    // The fit's memory budget for its heavy phases, replays included.
    governor: Arc<crate::governor::Governor>,
    replay: ReplayMode,
    // Bytes of predicted reductions held by every backend of the table.
    prefetched: Arc<AtomicUsize>,
    prefetch_budget: usize,
    // Bytes the search memos of families not being searched may keep.
    memo_budget: usize,
    tick: AtomicU64,
    stats: Mutex<DagStats>,
    // Leaf searches offered to blocked and idle sample workers.
    board: Arc<crate::native::parallel::Board>,
    helpers: usize,
    // Sibling boundary families offered to finished sample workers.
    siblings: super::SiblingBoard,
}

impl SymbolicDags {
    /// `builds` bounds concurrent raw searches, the dominant transient memory;
    /// `budget` bounds the retained graphs, least recently used first.
    #[cfg(test)]
    pub(crate) fn new(builds: usize, budget: usize) -> Self {
        Self::with_helpers(builds, budget, 0)
    }

    /// As [`Self::new`], letting each native search share its independent
    /// leaf searches with up to `helpers` other fit workers.
    pub(crate) fn with_helpers(builds: usize, budget: usize, helpers: usize) -> Self {
        let board = Arc::<crate::native::parallel::Board>::default();
        Self {
            entries: Default::default(),
            permits: Mutex::new(builds.max(1)),
            released: Condvar::new(),
            budget,
            replays: Mutex::new(ReplayGate {
                active: 0,
                trim: false,
            }),
            governor: Arc::new(crate::governor::Governor::new(
                crate::governor::DEFAULT_BUDGET,
                Some(board.clone()),
            )),
            replay: test_replay().unwrap_or_default(),
            prefetched: Default::default(),
            prefetch_budget: MAX_TABLE_PREFETCH_BYTES,
            memo_budget: MAX_IDLE_MEMO_BYTES,
            tick: AtomicU64::new(0),
            stats: Default::default(),
            board,
            helpers,
            siblings: Default::default(),
        }
    }

    /// A table for a fit with `workers` sample workers: at most four
    /// concurrent raw searches and 4 GiB of retained graphs. A raw search's
    /// transient sector solvers dominate the peak memory; only a few heavy
    /// families exist per fit, so more concurrent searches gain no time.
    ///
    /// Each search may share its leaf searches with the other `workers - 1`
    /// sample workers while they are blocked on a search or idle. The heavy
    /// phases of the fit share the memory budget `memory` (see
    /// [`crate::governor::budget_for`]; `0` bytes admit them at once).
    pub(crate) fn for_workers(workers: usize, memory: crate::MemoryBudget) -> Arc<Self> {
        let (builds, table) = table_limits(workers, memory);
        let mut dags = Self::with_helpers(builds, table, workers.saturating_sub(1));
        dags.governor = Arc::new(crate::governor::Governor::of(memory, Some(dags.board.clone())));
        #[cfg(test)]
        crate::governor::CREATED.with(|created| created.borrow_mut().push(dags.governor.clone()));
        Arc::new(dags)
    }

    /// The fit's memory governor (see [`crate::governor`]).
    pub(crate) fn governor(&self) -> &Arc<crate::governor::Governor> {
        &self.governor
    }

    /// Where native searches of this fit offer their leaf work.
    pub(crate) fn board(&self) -> &Arc<crate::native::parallel::Board> {
        &self.board
    }

    /// Where recursive boundaries of this fit offer their sibling families
    /// to finished sample workers.
    pub(crate) fn siblings(&self) -> &super::SiblingBoard {
        &self.siblings
    }

    /// Other threads a native search of this fit may share leaf work with.
    pub(crate) fn helpers(&self) -> usize {
        self.helpers
    }

    /// Let idle workers of the fit's sample pool help native searches.
    pub(crate) fn attach_pool(&self, pool: &Arc<rayon::ThreadPool>) {
        self.board.attach_pool(pool);
    }

    #[cfg(test)]
    pub(crate) fn stats(&self) -> DagStats {
        *self.stats.lock().unwrap()
    }

    fn record(&self, update: impl FnOnce(&mut DagStats)) {
        if let Ok(mut stats) = self.stats.lock() {
            update(&mut stats);
        }
    }

    fn entry(&self, family: &IntegralFamily, identity: &str) -> Result<Arc<DagEntry>> {
        let key = family.convert()?.family.fingerprint().to_owned();
        let mut entries = self.entries.lock().map_err(poisoned)?;
        let bucket = entries.entry(key.clone()).or_default();
        let entry = if let Some((_, _, entry)) = bucket
            .iter()
            .find(|(f, i, _)| i == identity && same_family(f, family))
        {
            entry.clone()
        } else {
            let digest = blake3::hash(format!("{key}:{}", bucket.len()).as_bytes()).to_hex();
            let entry = Arc::new(DagEntry {
                label: format!("{}#{}", family.name, &digest.as_str()[..12]),
                ..Default::default()
            });
            bucket.push((family.clone(), identity.to_owned(), entry.clone()));
            entry
        };
        entry
            .last_use
            .store(self.tick.fetch_add(1, Ordering::Relaxed), Ordering::Relaxed);
        Ok(entry)
    }

    fn acquire(&self, context: &RunContext) -> Result<Permit<'_>> {
        // Waiters help running searches instead of sleeping, and stop when
        // their run is cancelled.
        let mut free = self.board.wait_helping(
            &self.permits,
            &self.released,
            |free| *free > 0,
            &|| false,
            &context.cancellation,
        )?;
        *free -= 1;
        Ok(Permit(self))
    }

    /// Whether [`Self::admit_replay`] would admit a replay of `retained`
    /// nodes estimated at `bytes` without waiting, were it asked now.
    pub(crate) fn admits_replay_now(&self, retained: usize, bytes: usize) -> bool {
        retained < LARGE_REPLAY || self.governor.admits_now(bytes)
    }

    /// Admit a replay of `retained` nodes whose working set `bytes`
    /// estimates (called under the governor's lock whenever it is checked).
    /// A small replay runs at once. A larger one is admitted by the fit's
    /// [`crate::governor::Governor`]: in arrival order, once its estimate,
    /// at most the whole budget, fits next to the running heavy phases,
    /// helping with offered work and holding no other lock meanwhile; a
    /// replay larger than the budget thus runs alone. A cancelled waiter
    /// returns [`Error::Cancelled`]. The permit returns its bytes when
    /// dropped, also on an error or panic.
    pub(crate) fn admit_replay(
        &self,
        retained: usize,
        bytes: impl Fn() -> usize,
        context: &RunContext,
    ) -> Result<ReplayPermit<'_>> {
        if retained < LARGE_REPLAY {
            return Ok(ReplayPermit {
                dags: self,
                reservation: None,
                retained,
            });
        }
        let reservation =
            self.governor
                .admit(crate::governor::Phase::Replay, bytes, &context.cancellation)?;
        let waited = reservation.waited();
        let active = {
            let mut gate = self.replays.lock().unwrap_or_else(|p| p.into_inner());
            gate.active += 1;
            gate.active
        };
        self.record(|stats| {
            stats.large_replays += 1;
            stats.replay_waits += usize::from(waited);
            stats.peak_large_replays = stats.peak_large_replays.max(active);
        });
        Ok(ReplayPermit {
            dags: self,
            reservation: Some(reservation),
            retained,
        })
    }

    #[cfg(test)]
    pub(crate) fn with_prefetch_budget(mut self, bytes: usize) -> Self {
        self.prefetch_budget = bytes;
        self
    }

    /// Bytes of predicted reductions the table's backends hold now.
    #[cfg(test)]
    pub(crate) fn prefetched_bytes(&self) -> usize {
        self.prefetched.load(Ordering::Acquire)
    }

    /// Charge `bytes` of a kept prediction to the table's prefetch budget,
    /// unless they do not fit beside those already held.
    fn charge_prefetch(&self, bytes: usize) -> Option<PrefetchCharge> {
        let mut held = self.prefetched.load(Ordering::Acquire);
        loop {
            let total = held.checked_add(bytes)?;
            if total > self.prefetch_budget {
                return None;
            }
            match self.prefetched.compare_exchange_weak(
                held,
                total,
                Ordering::AcqRel,
                Ordering::Acquire,
            ) {
                Ok(_) => {
                    self.record(|stats| stats.peak_prefetched = stats.peak_prefetched.max(total));
                    return Some(PrefetchCharge {
                        held: self.prefetched.clone(),
                        bytes,
                    });
                }
                Err(current) => held = current,
            }
        }
    }

    #[cfg(test)]
    pub(crate) fn with_replay_budget(mut self, bytes: usize) -> Self {
        self.governor = Arc::new(crate::governor::Governor::new(bytes, Some(self.board.clone())));
        self
    }

    /// The large replays running now.
    #[cfg(test)]
    pub(crate) fn active_replays(&self) -> usize {
        self.replays.lock().unwrap().active
    }

    /// Release the search memos of all families not being searched, keeping
    /// their graphs. A fit calls this when a later grid starts: the first
    /// grid's builds cover the requests of later ones (D186 and D187 search
    /// nothing after it), whose replays then run without the memos' bytes.
    pub(crate) fn release_search_memos(&self) -> Result<()> {
        let entries = self.entries.lock().map_err(poisoned)?;
        for (_, _, entry) in entries.values().flatten() {
            if let Ok(_building) = entry.build.try_lock() {
                entry.forget_memo()?;
                entry.family.clear();
            }
        }
        Ok(())
    }

    /// Shed the search memos of families not being searched, least recently
    /// searched first, while they exceed the memo budget or everything held
    /// exceeds the budget; then drop least recently used graphs, with their
    /// families' predicted next requests and memos, above the budget. A
    /// dropped memo only repeats searches, a dropped graph a whole build, so
    /// idle memos go first. Entries being built are skipped.
    fn evict(&self, keep: &Arc<DagEntry>) -> Result<(usize, usize)> {
        let entries = self.entries.lock().map_err(poisoned)?;
        let held_bytes = |entry: &Arc<DagEntry>| -> Result<(bool, usize)> {
            let dag = entry.current()?;
            Ok((
                dag.is_some(),
                dag.as_ref().map_or(0, |dag| dag.bytes)
                    + entry.predictor_bytes()?
                    + entry.memo_bytes()?
                    + entry.family.bytes(),
            ))
        };
        let mut total = 0usize;
        for (_, _, entry) in entries.values().flatten() {
            total += held_bytes(entry)?.1;
        }
        // The memos of families being searched, including `keep`'s next
        // extension, are not idle.
        let mut memos = Vec::new();
        let mut memo_total = 0usize;
        for (_, _, entry) in entries.values().flatten() {
            if Arc::ptr_eq(entry, keep) || entry.build.try_lock().is_err() {
                continue;
            }
            // The family's front-end cache is attached to its memo and goes
            // with it.
            let bytes = entry.memo_bytes()? + entry.family.bytes();
            if bytes > 0 {
                memo_total += bytes;
                memos.push((entry.memo_use.load(Ordering::Relaxed), entry.clone(), bytes));
            }
        }
        memos.sort_by_key(|(tick, _, _)| *tick);
        let mut shed = false;
        for (_, entry, bytes) in memos {
            if memo_total <= self.memo_budget && total <= self.budget {
                break;
            }
            if let Ok(_building) = entry.build.try_lock() {
                entry.forget_memo()?;
                entry.family.clear();
                memo_total = memo_total.saturating_sub(bytes);
                total = total.saturating_sub(bytes);
                shed = true;
            }
        }
        let mut held = Vec::new();
        let mut graphs = 0usize;
        for (_, _, entry) in entries.values().flatten() {
            let (has_graph, bytes) = held_bytes(entry)?;
            graphs += usize::from(has_graph);
            if bytes > 0 {
                held.push((entry.last_use.load(Ordering::Relaxed), entry.clone(), bytes));
            }
        }
        held.sort_by_key(|(tick, _, _)| *tick);
        let mut evicted = 0;
        for (_, entry, bytes) in held {
            if total <= self.budget {
                break;
            }
            if Arc::ptr_eq(&entry, keep) {
                continue;
            }
            if let Ok(_building) = entry.build.try_lock() {
                let had = entry.snapshot.lock().map_err(poisoned)?.take().is_some();
                if had {
                    entry.evicted.store(true, Ordering::Relaxed);
                }
                entry.forget_predictions()?;
                entry.forget_memo()?;
                entry.family.clear();
                total = total.saturating_sub(bytes);
                evicted += usize::from(had);
                shed = true;
            }
        }
        drop(entries);
        // The envelope boxes kept between calls are process-wide and only
        // save eliminations: they go whenever the table has to shed memory.
        if shed {
            crate::native::shed_kept_envelopes();
        }
        self.record(|stats| {
            stats.bytes = total;
            stats.peak_bytes = stats.peak_bytes.max(total);
            stats.evictions += evicted;
        });
        Ok((graphs - evicted, total))
    }
}

/// A replay's share of the large-replay budget.
pub(crate) struct ReplayPermit<'a> {
    dags: &'a SymbolicDags,
    /// The governor's reservation of a large replay.
    reservation: Option<crate::governor::Reservation>,
    retained: usize,
}

impl Drop for ReplayPermit<'_> {
    fn drop(&mut self) {
        let Some(reservation) = self.reservation.take() else {
            return;
        };
        let trim = {
            let mut gate = match self.dags.replays.lock() {
                Ok(gate) => gate,
                Err(poisoned) => poisoned.into_inner(),
            };
            gate.active -= 1;
            gate.trim |= self.retained >= TRIM_REPLAY;
            gate.active == 0 && std::mem::take(&mut gate.trim)
        };
        // Returns the bytes and wakes the governor's waiters.
        drop(reservation);
        if trim {
            // The replays' coefficients and rows are freed; return their
            // pages before the flows that use the rows grow again.
            trim_allocator();
        }
    }
}

struct Permit<'a>(&'a SymbolicDags);
impl Drop for Permit<'_> {
    fn drop(&mut self) {
        if let Ok(mut free) = self.0.permits.lock() {
            *free += 1;
        }
        self.0.released.notify_one();
    }
}

/// The concurrent raw searches and the retained-graph budget of a fit with
/// `workers` sample workers and the heavy-phase budget `memory`.
///
/// By default (and with admission control off) a fit allows four searches
/// and 4 GiB of retained graphs, as measured on D186 and D187. A budget the
/// request or the environment sets below 4 GiB scales both: the graphs may
/// hold at most the budget (but at least 256 MiB, so that a fit's own graph
/// is not evicted between its extensions), and one search is allowed per
/// 512 MiB of it (at least one): a raw search's transient sector solvers are
/// the dominant memory outside the governed phases. Only scheduling and
/// eviction change; every graph computes the same values.
pub(crate) fn table_limits(workers: usize, memory: crate::MemoryBudget) -> (usize, usize) {
    const TABLE: usize = 4 << 30;
    const MIN_TABLE: usize = 256 << 20;
    const PER_SEARCH: usize = 512 << 20;
    let builds = workers.clamp(1, 4);
    if memory.source == crate::MemoryBudgetSource::Default || memory.bytes == 0 || memory.bytes >= TABLE {
        return (builds, TABLE);
    }
    (
        builds.min((memory.bytes / PER_SEARCH).max(1)),
        memory.bytes.clamp(MIN_TABLE, TABLE),
    )
}

/// Run a raw search off the sample workers' pool. A Rayon worker blocked in a
/// nested pool can execute unrelated queued samples, which could then wait for
/// the lock this search holds. A scoped OS thread joined by a plain blocking
/// wait cannot. The thread runs under the caller's cooperative Symbolica
/// budgets, which are thread-local and would otherwise be dropped.
fn detached<T: Send>(work: impl FnOnce() -> Result<T> + Send) -> Result<T> {
    if rayon::current_thread_index().is_none() {
        return work();
    }
    let budget = symbolica::utils::resources::ResourceBudget::capture_current();
    std::thread::scope(|scope| {
        let handle = std::thread::Builder::new()
            .name("rustflow-symbolic-reduction".into())
            .stack_size(64 << 20)
            .spawn_scoped(scope, move || budget.run_captured(work))
            .map_err(|e| Error::Reduction(format!("symbolic reduction thread: {e}")))?;
        match handle.join() {
            Ok(result) => result,
            Err(panic) => std::panic::resume_unwind(panic),
        }
    })
}

/// Return freed pages to the operating system (glibc only). Used after a large
/// search, whose transient sector solvers and parametric banks are freed while
/// the retained graphs are compact, and between fit grids, when every sample
/// worker is idle.
pub(crate) fn trim_allocator() {
    let _ = crate::allocator::trim();
}

/// Sampled reduction through a shared raw symbolic graph, replayed exactly on
/// one regulator fiber. Behaves like [`SampledBackend`] for every result.
pub(crate) struct DagBackend<'a> {
    inner: &'a dyn ReductionBackend,
    profile: NativeDagProfile<'a>,
    epsilon: Rational,
    dags: Arc<SymbolicDags>,
    identity: String,
    degenerate: AtomicBool,
    requests: Mutex<Requests>,
    /// [`MAX_PREFETCH_BYTES`], lowered by tests.
    prefetch_budget: usize,
}

impl<'a> DagBackend<'a> {
    pub(crate) fn new(
        inner: &'a dyn ReductionBackend,
        profile: NativeDagProfile<'a>,
        epsilon: Rational,
        dags: Arc<SymbolicDags>,
    ) -> Self {
        Self {
            identity: inner.identity(),
            inner,
            profile,
            epsilon,
            dags,
            degenerate: AtomicBool::new(false),
            requests: Default::default(),
            prefetch_budget: MAX_PREFETCH_BYTES,
        }
    }

    /// Note `targets` as the family's latest request on this fiber, and as
    /// the next request after the previous one.
    fn note_request(
        &self,
        entry: &Arc<DagEntry>,
        key: [u8; 32],
        targets: &[Integral],
    ) -> Result<()> {
        let mut requests = self.requests.lock().map_err(poisoned)?;
        match requests
            .last
            .iter_mut()
            .find(|(e, _)| Arc::ptr_eq(e, entry))
        {
            Some((_, last)) => {
                let grew = entry.record_next_request(*last, targets)?;
                *last = key;
                drop(requests);
                if grew {
                    // Predictions are charged to the table's budget.
                    self.dags.evict(entry)?;
                }
            }
            None => requests.last.push((entry.clone(), key)),
        }
        Ok(())
    }

    /// The joint replay of exactly this request, if made on the family's
    /// current graph snapshot: the replay this request would make now.
    fn take_prefetched(
        &self,
        entry: &Arc<DagEntry>,
        key: &[u8; 32],
    ) -> Result<Option<(Reduction, ReplayReport)>> {
        let mut requests = self.requests.lock().map_err(poisoned)?;
        let Some(index) = requests
            .prefetched
            .iter()
            .position(|p| Arc::ptr_eq(&p.entry, entry) && p.key == *key)
        else {
            return Ok(None);
        };
        let prefetched = requests.prefetched.swap_remove(index);
        let current = entry.current()?;
        let same = prefetched
            .snapshot
            .upgrade()
            .zip(current)
            .is_some_and(|(a, b)| Arc::ptr_eq(&a, &b));
        Ok(same.then_some((prefetched.reduction, prefetched.report)))
    }

    /// Keep a predicted reduction for its request, within this backend's
    /// prefetch budget and the table's: the family's earlier prediction and
    /// predictions on evicted graphs are dropped, then this backend's oldest
    /// until it fits both. One larger than either whole budget, or for
    /// which other backends leave no room, is not kept. Whether it was kept.
    fn store_prefetched(&self, mut prefetched: Prefetched) -> Result<bool> {
        let mut requests = self.requests.lock().map_err(poisoned)?;
        requests
            .prefetched
            .retain(|p| !Arc::ptr_eq(&p.entry, &prefetched.entry) && p.snapshot.strong_count() > 0);
        if prefetched.bytes > self.prefetch_budget || prefetched.bytes > self.dags.prefetch_budget {
            return Ok(false);
        }
        let mut held = requests.prefetched.iter().map(|p| p.bytes).sum::<usize>();
        while held + prefetched.bytes > self.prefetch_budget {
            held -= requests.prefetched.remove(0).bytes;
        }
        loop {
            if let Some(charge) = self.dags.charge_prefetch(prefetched.bytes) {
                prefetched.charge = Some(charge);
                break;
            }
            if requests.prefetched.is_empty() {
                return Ok(false);
            }
            requests.prefetched.remove(0);
        }
        requests.prefetched.push(prefetched);
        Ok(true)
    }

    /// Whether a guard or denominator vanished on this fiber, so the caller
    /// must redo the whole preparation with a fresh sampled search.
    pub(crate) fn degenerate(&self) -> bool {
        self.degenerate.load(Ordering::Relaxed)
    }

    pub(crate) fn record_fallback(&self) {
        self.dags.record(|stats| stats.fallbacks += 1);
    }

    fn fail(&self, error: Error) -> Error {
        if crate::native::is_degenerate_fiber(&error) {
            self.degenerate.store(true, Ordering::Relaxed);
        }
        error
    }

    /// Extend the family's graph until it has searched every target. Only
    /// one thread searches a family at a time.
    fn covering(
        &self,
        entry: &Arc<DagEntry>,
        family: &IntegralFamily,
        targets: &[Integral],
        fiber: &EpsilonFiber,
        context: &RunContext,
    ) -> Result<Arc<RawDag>> {
        if let Some(dag) = entry.current()?
            && dag.covers(targets)
        {
            return Ok(dag);
        }
        // A worker waiting for this family's search helps running searches,
        // unless it has independent work to do first.
        let building = if DEFER_BUSY.with(Cell::get) {
            match entry.build.try_lock() {
                Ok(building) => building,
                Err(TryLockError::WouldBlock) => {
                    return Err(Error::Reduction(format!(
                        "{BUSY_SHARED_GRAPH}: {}",
                        entry.label
                    )));
                }
                Err(TryLockError::Poisoned(error)) => return Err(poisoned(error)),
            }
        } else {
            self.dags
                .board
                .lock_helping(&entry.build, &context.cancellation)?
        };
        let previous = entry.current()?;
        if let Some(dag) = &previous
            && dag.covers(targets)
        {
            return Ok(dag.clone());
        }
        // Search every requested integral without a rule: new targets and
        // earlier leaves together, as one sampled request would.
        let missing = targets
            .iter()
            .filter(|t| {
                previous
                    .as_ref()
                    .is_none_or(|dag| !dag.graph.contains_rule(t))
            })
            .map(|t| t.0.clone())
            .collect::<Vec<_>>();
        if previous.is_none()
            && let Some(error) = entry.closure_limited(&missing)?
        {
            self.dags.record(|stats| stats.closure_limit_repeats += 1);
            return Err(error);
        }
        let key = request_key(targets);
        let permit = self.dags.acquire(context)?;
        context.cancellation.check()?;
        // Take the snapshot out and index its rules for the search, without
        // expanding them to ordered maps; an unshared compact graph is
        // released before the search runs.
        let mut requests = BTreeSet::new();
        drop(previous);
        let restart = entry.snapshot.lock().map_err(poisoned)?.take().map(|dag| {
            requests = dag.requests.clone();
            RawRestart::new(&dag.graph, &missing)
        });
        requests.insert(key);
        let before = restart.as_ref().map_or(0, RawRestart::rules);
        let extending = restart.is_some();
        let started = std::time::Instant::now();
        let backend = self.profile.backend;
        let substitution = self.profile.substitution;
        let overrides_before = crate::native::probe_override_events();
        // Every raw search of the family shares one memo, not the requesting
        // sample's session memo.
        let (memo, memo_again) = entry.search_memo()?;
        entry
            .memo_use
            .store(self.dags.tick.fetch_add(1, Ordering::Relaxed), Ordering::Relaxed);
        let search_context = context.with_native_ray_memo(&memo);
        let searched = detached(|| {
            let mut raw = RawSearch {
                frontier: fiber.clone(),
                restart,
            };
            backend.search_raw(family, &missing, &search_context, substitution, &mut raw)
        });
        drop(permit);
        let graph = match searched {
            Ok(graph) => graph,
            Err(error) => {
                // An extension also searched the earlier graph's closure; only
                // a fresh search's failure says what these targets need.
                if !extending && crate::native::is_closure_limit(&error) {
                    let Error::Limit(message) = &error else {
                        unreachable!("a closure limit is a resource limit")
                    };
                    *entry.closure_limit.lock().map_err(poisoned)? = Some(ClosureLimit {
                        targets: missing.iter().cloned().collect(),
                        epsilon: self.epsilon.clone(),
                        message: message.clone(),
                    });
                    self.dags.record(|stats| stats.closure_limits += 1);
                }
                return Err(self.fail(error));
            }
        };
        let added = graph.rules().saturating_sub(before);
        let searched_seconds = started.elapsed().as_secs_f64();
        let dag = Arc::new(RawDag::new(graph, requests));
        // A search that observed the probe-point override is used once and
        // never published; the next lookup searches again.
        let unshared = crate::native::probe_override_active()
            || crate::native::probe_override_events() != overrides_before;
        if !unshared {
            *entry.snapshot.lock().map_err(poisoned)? = Some(dag.clone());
        }
        drop(building);
        if unshared {
            return Ok(dag);
        }
        self.dags.record(|stats| {
            if extending {
                stats.extensions += 1;
            } else {
                stats.builds += 1;
            }
            stats.memo_restarts += usize::from(memo_again);
        });
        let times = entry.family.take_times();
        let phases = times.map_or_else(|| "unrecorded".to_owned(), |times| times.summary());
        let rebuilt = !extending && entry.evicted.swap(false, Ordering::Relaxed);
        let (graphs, total) = self.dags.evict(entry)?;
        // Also after a build whose sector searches held a large elimination,
        // even when it kept few rules: those pages are free now.
        if added >= TRIM_RULES || times.is_some_and(|times| times.max_rows >= TRIM_ROWS) {
            trim_allocator();
        }
        context.emit(Progress::Stage {
            name: format!(
                "{} the shared symbolic reduction graph {} at epsilon={}{}: {} targets, {} rules (+{added}), {} terms, {} guards, {} searched, {:.1} MB, {searched_seconds:.3} s; table {graphs} graphs, {:.1} MB; {} distinct coefficients; search memo {}{}; phases {}",
                if extending { "extended" } else { "built" },
                entry.label,
                fiber.value,
                if rebuilt {
                    " (rebuilt: the table evicted the family's earlier graph, whose replays may hold other masters)"
                } else {
                    ""
                },
                missing.len(),
                dag.graph.rules(),
                dag.graph.terms(),
                dag.graph.guards().len(),
                dag.graph.searched(),
                dag.bytes as f64 / 1e6,
                total as f64 / 1e6,
                dag.graph.distinct_coefficients(),
                memo.report(),
                if memo_again {
                    " (a new memo: the family's earlier one was dropped, its searches are repeated)"
                } else {
                    ""
                },
                phases,
            ),
        })?;
        Ok(dag)
    }

    /// Replay `targets` together with the predicted next request `next`,
    /// which `dag` covers, keeping the latter's replay for its request. Any
    /// failure of the joint replay but cancellation falls back to replaying
    /// `targets` alone, as without a prediction.
    fn replay_jointly(
        &self,
        entry: &Arc<DagEntry>,
        dag: &Arc<RawDag>,
        targets: &[Integral],
        next: &[Integral],
        fiber: &EpsilonFiber,
        context: &RunContext,
    ) -> Result<Option<(RawReplay, ReplayReport)>> {
        let union = targets.iter().chain(next).cloned().collect::<Vec<_>>();
        let key = request_key(&union);
        let replayed = crate::native::prepare_cached_replay(
            &dag.graph,
            Some(&dag.replay),
            &[targets, next],
            context,
        )
        .and_then(|prepared| self.replay_admitted(entry, prepared, key, fiber, context));
        let (mut replays, report) = match replayed {
            Ok(replayed) => replayed,
            Err(error) => {
                context.cancellation.check()?;
                context.emit(Progress::Stage {
                    name: format!(
                        "joint replay of the shared symbolic reduction graph {} failed at epsilon={} ({error}); replaying the request alone",
                        entry.label, self.epsilon
                    ),
                })?;
                return Ok(None);
            }
        };
        let (Some(later), Some(first)) = (replays.pop(), replays.pop()) else {
            unreachable!("two groups");
        };
        if matches!(first, RawReplay::Reduced(_))
            && let RawReplay::Reduced(later) = later
        {
            let kept = self.store_prefetched(Prefetched {
                entry: entry.clone(),
                key: request_key(next),
                snapshot: Arc::downgrade(dag),
                bytes: reduction_bytes(&later),
                reduction: later,
                report: report.clone(),
                charge: None,
            })?;
            self.dags.record(|stats| {
                stats.joint_replays += 1;
                stats.joint_oversized += usize::from(!kept);
            });
        }
        Ok(Some((first, report)))
    }

    /// Replay `prepared` once the table admits its working set, with the
    /// budget its target set's measured costs give at that moment: replays
    /// admitted after others of the same set finished use their costs. The
    /// cost of a complete replay is recorded before its permit returns.
    fn replay_admitted(
        &self,
        entry: &DagEntry,
        mut prepared: PreparedReplay<'_>,
        key: [u8; 32],
        fiber: &EpsilonFiber,
        context: &RunContext,
    ) -> Result<(Vec<RawReplay>, ReplayReport)> {
        let mode = self.dags.replay;
        // A small replay is admitted without checking its estimate. The
        // estimate is of the replay the budget would choose now; a replay
        // that would be deferred to its family's attempt in progress is
        // estimated as the exact replay it makes.
        let budget = Cell::new(entry.peek_budget(&key, |b| prepared.attempts_modular(mode, b)));
        // A replay that waits for its turn holds no layout meanwhile.
        if !self.dags.admits_replay_now(
            prepared.retained(),
            prepared.working_set(mode, budget.get()),
        ) {
            prepared.park();
        }
        let permit = self.dags.admit_replay(
            prepared.retained(),
            || {
                budget.set(entry.peek_budget(&key, |b| prepared.attempts_modular(mode, b)));
                prepared.working_set(mode, budget.get())
            },
            context,
        )?;
        // The budget at the start, with the set's single unmeasured modular
        // attempt claimed or deferred to the replay that claimed it. A
        // replay admitted for the working set of an exact replay replays
        // exactly, whatever the budget became meanwhile: like every budget,
        // this chooses the path only.
        use crate::native::{Probe, Skipped};
        let (budget, probe, skipped) = if prepared.attempts_modular(mode, budget.get()) {
            entry.claim_budget(key, |budget| prepared.attempts_modular(mode, budget))?
        } else {
            let (cost, family) = entry.cost(&key)?;
            let budget = cost.budget_in(family);
            if !prepared.attempts_modular(mode, budget) {
                (budget, Probe::None, cost.skipped_in(family))
            } else if family.probing && !cost.measured_modular() {
                (ReplayBudget::Skip, Probe::Deferred, Skipped::Deferred)
            } else {
                (ReplayBudget::Skip, Probe::None, Skipped::Admitted)
            }
        };
        struct Claim<'a>(&'a DagEntry, bool);
        impl Drop for Claim<'_> {
            fn drop(&mut self) {
                if self.1 {
                    self.0.release_probe();
                }
            }
        }
        let claim = Claim(entry, probe == crate::native::Probe::Claimed);
        let (replays, mut report) =
            prepared.replay(fiber, self.profile.substitution, context, mode, budget)?;
        report.skip = report.skipped.then_some(skipped);
        if replays.iter().all(|r| matches!(r, RawReplay::Reduced(_))) {
            entry.record_cost(key, &report)?;
        }
        drop(claim);
        drop(permit);
        Ok((replays, report))
    }

    fn reduce_shared(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        context.cancellation.check()?;
        // Under RustRed's diagnostic probe-point override (or on Windows) a
        // shared graph is neither read nor published, as for the session's
        // flattened rules: the search runs unshared on this fiber.
        if cfg!(windows) || crate::native::probe_override_active() {
            return self
                .inner
                .reduce_at_epsilon(family, targets, &self.epsilon, context);
        }
        for target in targets {
            family.validate_integral(target)?;
        }
        let overrides = crate::native::probe_override_events();
        context.emit(Progress::Reduction {
            integrals: targets.len(),
        })?;
        // A synchronous progress callback may have set the override after
        // the check above: check again before any prefetched or shared graph
        // is read.
        if crate::native::probe_override_active()
            || crate::native::probe_override_events() != overrides
        {
            return self
                .inner
                .reduce_at_epsilon(family, targets, &self.epsilon, context);
        }
        let entry = self.dags.entry(family, &self.identity)?;
        dump::record(&entry.label, family, &self.profile, &self.epsilon, targets);
        let fiber = EpsilonFiber {
            symbol: family.epsilon,
            value: self.epsilon.clone(),
        };
        let key = request_key(targets);
        if let Some((reduction, report)) = self.take_prefetched(&entry, &key)? {
            self.note_request(&entry, key, targets)?;
            self.dags.record(|stats| {
                stats.replays += 1;
                stats.joint_hits += 1;
                // Classified like the joint replay that served it.
                stats.modular_replays += usize::from(report.modular);
                stats.modular_skips += usize::from(report.skipped);
            });
            context.emit(Progress::Stage {
                name: format!(
                    "replayed the shared symbolic reduction graph {} at epsilon={}: {} targets, {} leaves, jointly with the previous request",
                    entry.label,
                    self.epsilon,
                    targets.len(),
                    reduction.residuals.len(),
                ),
            })?;
            return Ok(reduction);
        }
        self.note_request(&entry, key, targets)?;
        let next = entry.next_request(&key)?;
        let mut requested = targets.to_vec();
        for _ in 0..=MAX_EXTENSIONS {
            let dag = self.covering(&entry, family, &requested, &fiber, context)?;
            let started = std::time::Instant::now();
            let joint = match next.as_deref() {
                Some(next) if !next.is_empty() && dag.covers(next) => {
                    self.replay_jointly(&entry, &dag, targets, next, &fiber, context)?
                }
                _ => None,
            };
            let (replayed, report) = match joint {
                Some(joint) => joint,
                None => {
                    let mut replays = crate::native::prepare_cached_replay(
                        &dag.graph,
                        Some(&dag.replay),
                        &[targets],
                        context,
                    )
                    .and_then(|prepared| {
                        self.replay_admitted(&entry, prepared, key, &fiber, context)
                    })
                    .map_err(|e| self.fail(e))?;
                    (replays.0.pop().expect("one group"), replays.1)
                }
            };
            drop(dag);
            match replayed {
                RawReplay::Reduced(reduction) => {
                    self.dags.record(|stats| {
                        stats.replays += 1;
                        stats.modular_replays += usize::from(report.modular);
                        stats.modular_declines += usize::from(report.declined.is_some());
                        stats.modular_skips += usize::from(report.skipped);
                    });
                    context.emit(Progress::Stage {
                        name: format!(
                            "replayed the shared symbolic reduction graph {} at epsilon={}: {} targets, {} leaves, {:.3} s; {report}",
                            entry.label,
                            self.epsilon,
                            targets.len(),
                            reduction.residuals.len(),
                            started.elapsed().as_secs_f64(),
                        ),
                    })?;
                    return Ok(reduction);
                }
                RawReplay::Uncovered(leaves) => {
                    context.emit(Progress::Stage {
                        name: format!(
                            "{} unsearched leaves survive at epsilon={}; extending the shared symbolic reduction graph {}",
                            leaves.len(),
                            self.epsilon,
                            entry.label
                        ),
                    })?;
                    requested.extend(leaves);
                }
            }
        }
        self.degenerate.store(true, Ordering::Relaxed);
        Err(Error::Reduction(format!(
            "{}: the shared symbolic reduction graph did not close at epsilon={} after {MAX_EXTENSIONS} extensions",
            crate::native::DEGENERATE_FIBER,
            self.epsilon
        )))
    }
}

impl ReductionBackend for DagBackend<'_> {
    fn identity(&self) -> String {
        format!("{}:epsilon={}:symbolic-dag-v1", self.identity, self.epsilon)
    }
    fn reduce_cut(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.inner
            .reduce_cut_at_epsilon(family, targets, &self.epsilon, context)
    }
    fn reduce(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.reduce_shared(family, targets, context)
    }
}
