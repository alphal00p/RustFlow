//! Shared raw symbolic-regulator reduction graphs.
//!
//! Sampled reduction used to run one complete native IBP search per regulator
//! coordinate. Here one raw search per family keeps the regulator symbolic and
//! is never flattened in it. Its rules form a directed acyclic graph that every
//! coordinate replays on its own exact rational fiber: each distinct stored
//! coefficient is converted once per replay and specialized exactly to the
//! remaining variables before any arithmetic, so no substitution involves the
//! regulator.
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
use super::*;
use crate::native::{EpsilonFiber, ExactSubstitution, RawReplay, RawSearch};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex};

#[cfg(test)]
mod tests;

/// The native search policy of a backend that supports shared raw graphs.
#[doc(hidden)]
#[derive(Clone, Copy)]
pub struct NativeDagProfile<'a> {
    pub(crate) backend: &'a RustRedBackend,
    pub(crate) substitution: ExactSubstitution,
}

/// Replays that expose unsearched leaves extend the graph at most this many
/// times per call before the coordinate falls back to a fresh sampled search.
const MAX_EXTENSIONS: usize = 4;
/// Trim the allocator after a build adding at least this many rules.
const TRIM_RULES: usize = 20_000;

/// A raw symbolic graph: unflattened rules with symbolic regulator, all guards
/// of every search, and every searched integral.
pub(crate) struct RawDag {
    pub(crate) reduction: Reduction,
    pub(crate) visited: BTreeSet<Integral>,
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
    fn new(
        reduction: Reduction,
        visited: BTreeSet<Integral>,
        requests: BTreeSet<[u8; 32]>,
    ) -> Self {
        let bytes = footprint(&reduction, &visited) + 64 * requests.len();
        Self {
            reduction,
            visited,
            requests,
            bytes,
        }
    }
    /// Every target has a rule, or this exact request was searched.
    fn covers(&self, targets: &[Integral]) -> bool {
        targets.iter().all(|t| self.reduction.rules.contains_key(t))
            || self.requests.contains(&request_key(targets))
    }
}

/// A conservative estimate of the bytes held by a raw graph, including the
/// ordered-map containers, not only the coefficient payload.
fn footprint(reduction: &Reduction, visited: &BTreeSet<Integral>) -> usize {
    const NODE: usize = 64;
    let integral = |i: &Integral| NODE + 2 * i.0.len();
    reduction
        .rules
        .iter()
        .map(|(lhs, terms)| {
            integral(lhs)
                + NODE
                + terms
                    .iter()
                    .map(|(rhs, c)| integral(rhs) + NODE + c.as_view().get_data().len())
                    .sum::<usize>()
        })
        .sum::<usize>()
        + reduction
            .nonzero_conditions
            .iter()
            .map(|g| NODE + g.as_view().get_data().len())
            .sum::<usize>()
        + visited.iter().map(integral).sum::<usize>()
}

/// Per-family state: the current immutable snapshot and a single-flight lock.
#[derive(Default)]
struct DagEntry {
    snapshot: Mutex<Option<Arc<RawDag>>>,
    build: Mutex<()>,
    last_use: AtomicU64,
    // The family name and a short digest of its typed key, for reports.
    label: String,
}

impl DagEntry {
    fn current(&self) -> Result<Option<Arc<RawDag>>> {
        Ok(self.snapshot.lock().map_err(poisoned)?.clone())
    }
}

fn poisoned<T>(_: std::sync::PoisonError<T>) -> Error {
    Error::Reduction("symbolic reduction graph table poisoned".into())
}

/// Counters of one table, for tests and progress reports.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct DagStats {
    pub(crate) builds: usize,
    pub(crate) extensions: usize,
    pub(crate) replays: usize,
    pub(crate) fallbacks: usize,
    pub(crate) evictions: usize,
    pub(crate) bytes: usize,
    pub(crate) peak_bytes: usize,
}

type Bucket = Vec<(IntegralFamily, String, Arc<DagEntry>)>;

/// A fit-scoped table of shared raw symbolic reduction graphs.
pub struct SymbolicDags {
    entries: Mutex<BTreeMap<String, Bucket>>,
    permits: Mutex<usize>,
    released: Condvar,
    budget: usize,
    tick: AtomicU64,
    stats: Mutex<DagStats>,
}

impl SymbolicDags {
    /// `builds` bounds concurrent raw searches, the dominant transient memory;
    /// `budget` bounds the retained graphs, least recently used first.
    pub(crate) fn new(builds: usize, budget: usize) -> Self {
        Self {
            entries: Default::default(),
            permits: Mutex::new(builds.max(1)),
            released: Condvar::new(),
            budget,
            tick: AtomicU64::new(0),
            stats: Default::default(),
        }
    }

    /// A table for a fit with `workers` sample workers: at most eight
    /// concurrent raw searches and 4 GiB of retained graphs.
    pub(crate) fn for_workers(workers: usize) -> Arc<Self> {
        Arc::new(Self::new(workers.clamp(1, 8), 4 << 30))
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

    fn acquire(&self) -> Result<Permit<'_>> {
        let mut free = self.permits.lock().map_err(poisoned)?;
        while *free == 0 {
            free = self.released.wait(free).map_err(poisoned)?;
        }
        *free -= 1;
        Ok(Permit(self))
    }

    /// Drop least recently used graphs above the budget. Entries being built
    /// are skipped; dropping a snapshot only forces a later search again.
    fn evict(&self, keep: &Arc<DagEntry>) -> Result<(usize, usize)> {
        let entries = self.entries.lock().map_err(poisoned)?;
        let mut held = Vec::new();
        let mut graphs = 0usize;
        let mut total = 0usize;
        for (_, _, entry) in entries.values().flatten() {
            if let Some(dag) = entry.current()? {
                total += dag.bytes;
                graphs += 1;
                held.push((
                    entry.last_use.load(Ordering::Relaxed),
                    entry.clone(),
                    dag.bytes,
                ));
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
                *entry.snapshot.lock().map_err(poisoned)? = None;
                total -= bytes;
                evicted += 1;
            }
        }
        drop(entries);
        self.record(|stats| {
            stats.bytes = total;
            stats.peak_bytes = stats.peak_bytes.max(total);
            stats.evictions += evicted;
        });
        Ok((graphs - evicted, total))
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

/// Run a raw search off the sample workers' pool. A Rayon worker blocked in a
/// nested pool can execute unrelated queued samples, which could then wait for
/// the lock this search holds. A scoped OS thread joined by a plain blocking
/// wait cannot.
fn detached<T: Send>(work: impl FnOnce() -> Result<T> + Send) -> Result<T> {
    if rayon::current_thread_index().is_none() {
        return work();
    }
    std::thread::scope(|scope| {
        let handle = std::thread::Builder::new()
            .name("rustflow-symbolic-reduction".into())
            .stack_size(64 << 20)
            .spawn_scoped(scope, work)
            .map_err(|e| Error::Reduction(format!("symbolic reduction thread: {e}")))?;
        match handle.join() {
            Ok(result) => result,
            Err(panic) => std::panic::resume_unwind(panic),
        }
    })
}

/// Return freed pages after a large search. Retained graphs are compact; the
/// search's transient sector solvers and parametric banks are not.
fn trim_allocator() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        unsafe extern "C" {
            fn malloc_trim(pad: usize) -> std::ffi::c_int;
        }
        // SAFETY: glibc's malloc_trim only releases free memory.
        unsafe {
            malloc_trim(0);
        }
    }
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
        }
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
        let building = entry.build.lock().map_err(poisoned)?;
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
                    .is_none_or(|dag| !dag.reduction.rules.contains_key(*t))
            })
            .map(|t| t.0.clone())
            .collect::<Vec<_>>();
        let key = request_key(targets);
        let permit = self.dags.acquire()?;
        context.cancellation.check()?;
        // Take the snapshot out so an unshared graph is extended in place.
        let mut requests = BTreeSet::new();
        let restart = entry.snapshot.lock().map_err(poisoned)?.take().map(|dag| {
            let dag = Arc::try_unwrap(dag).unwrap_or_else(|shared| RawDag {
                reduction: shared.reduction.clone(),
                visited: shared.visited.clone(),
                requests: shared.requests.clone(),
                bytes: shared.bytes,
            });
            requests = dag.requests;
            let mut visited = dag.visited;
            for target in &missing {
                visited.remove(&Integral(target.clone()));
            }
            (dag.reduction, visited)
        });
        requests.insert(key);
        let before = restart.as_ref().map_or(0, |(r, _)| r.rules.len());
        let extending = restart.is_some();
        let started = std::time::Instant::now();
        let backend = self.profile.backend;
        let substitution = self.profile.substitution;
        let searched = detached(|| {
            let mut raw = RawSearch {
                frontier: fiber.clone(),
                restart,
                visited: BTreeSet::new(),
            };
            let reduction =
                backend.search_raw(family, &missing, context, substitution, &mut raw)?;
            Ok((reduction, raw.visited))
        });
        drop(permit);
        let (reduction, visited) = searched.map_err(|e| self.fail(e))?;
        let added = reduction.rules.len().saturating_sub(before);
        let searched_seconds = started.elapsed().as_secs_f64();
        let dag = Arc::new(RawDag::new(reduction, visited, requests));
        *entry.snapshot.lock().map_err(poisoned)? = Some(dag.clone());
        drop(building);
        self.dags.record(|stats| {
            if extending {
                stats.extensions += 1;
            } else {
                stats.builds += 1;
            }
        });
        let (graphs, total) = self.dags.evict(entry)?;
        if added >= TRIM_RULES {
            trim_allocator();
        }
        context.emit(Progress::Stage {
            name: format!(
                "{} the shared symbolic reduction graph {} at epsilon={}: {} targets, {} rules (+{added}), {} terms, {} guards, {} searched, {:.1} MB, {searched_seconds:.3} s; table {graphs} graphs, {:.1} MB",
                if extending { "extended" } else { "built" },
                entry.label,
                fiber.value,
                missing.len(),
                dag.reduction.rules.len(),
                dag.reduction.rules.values().map(BTreeMap::len).sum::<usize>(),
                dag.reduction.nonzero_conditions.len(),
                dag.visited.len(),
                dag.bytes as f64 / 1e6,
                total as f64 / 1e6,
            ),
        })?;
        Ok(dag)
    }

    fn reduce_shared(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        context.cancellation.check()?;
        for target in targets {
            family.validate_integral(target)?;
        }
        context.emit(Progress::Reduction {
            integrals: targets.len(),
        })?;
        let entry = self.dags.entry(family, &self.identity)?;
        let fiber = EpsilonFiber {
            symbol: family.epsilon,
            value: self.epsilon.clone(),
        };
        let mut requested = targets.to_vec();
        for _ in 0..=MAX_EXTENSIONS {
            let dag = self.covering(&entry, family, &requested, &fiber, context)?;
            let started = std::time::Instant::now();
            let replayed = crate::native::replay_raw(
                &dag.reduction,
                &dag.visited,
                targets,
                &fiber,
                self.profile.substitution,
                context,
            )
            .map_err(|e| self.fail(e))?;
            drop(dag);
            match replayed {
                RawReplay::Reduced(reduction) => {
                    self.dags.record(|stats| stats.replays += 1);
                    context.emit(Progress::Stage {
                        name: format!(
                            "replayed the shared symbolic reduction graph {} at epsilon={}: {} targets, {} leaves, {:.3} s",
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
