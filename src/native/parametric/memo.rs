//! Exact native search outcomes shared by the solves of one reduction session.
//!
//! One bound native source (family fingerprint, epsilon sample, regenerated
//! source rows, zero census and search depth) owns three tables:
//!
//! * successful fixed-ray rule vectors (`find` / `admit`);
//! * four-line generic numerator domains (`find_generic` / `admit_generic`);
//! * `solve_numeric_cases` outcomes (`batch_lookup` / `batch_admit`): the
//!   identical batch replays its stored RustRed-coordinate result, and a
//!   subset of a batch whose complete search admitted no rule is again
//!   rule-free (see `docs/native-reduction-graphs.md`). A hit is the stored
//!   outcome: a fresh parallel sector search that left tail pivots to the
//!   level loop's rules (`has_rule`) returns fewer rules and is never
//!   stored; both outcomes are exact.
//!
//! Everything is stored in RustRed coordinates. Callers convert with their own
//! typed `ConvertedFamily::reverse` map on every hit, so two families whose
//! external parameters differ only by their printed names never share a
//! converted coefficient or guard.
//!
//! All tables, their containers and the bound source are charged to one
//! per-session byte budget. Only rays are evictable; any admission may evict
//! strictly lower-ranked unpinned rays, and only a complete plan is
//! committed. Every bind, lookup and admission rechecks that no cooperative
//! resource limit and no diagnostic RustRed probe-point override is active,
//! and every admission requires a `ProbePermit` minted only by the closed
//! RustRed solver wrappers in this module.

use super::packed::RuleSet;
use rustred::algebra::{Coefficient, CoefficientPolynomial};
use rustred::solver::{
    Case, CoordinateCase, IntegralOrder, NumericResult, SearchOptions, SectorDomainSolution,
    SectorRule, SectorSolveError, SectorSolveOptions, SectorSolver, SolverError, SourceSystem,
};
use std::any::Any;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Duration;
use symbolica::poly::PolyVariable;
use symbolica::prelude::{Integer, Rational};

/// Everything one reduction session retains in its native tables, including
/// the bound source, container capacities and per-entry metadata. Sixteen
/// simultaneous preparations can therefore retain at most 16 times this.
/// Rule sets are kept packed and charged their packed size, which is close
/// to their real bytes: a memo at this cap holds about this much. (Sets that
/// stay plain are still charged conservatively, every polynomial paying for
/// its own copy of the variable context its artifact's polynomials share.
/// When all sets were plain the tables held about half of the charge: D186,
/// 268 MB charged, 126 MB released when the session dropped.) D186's largest
/// family charges 64 MB packed, far below the cap.
pub(crate) const MAX_SESSION_BYTES: usize = 256 * 1024 * 1024;
/// Largest single retained artifact: one ray vector, one generic domain or
/// one rule-bearing batch. Larger results stay local to their solve.
const MAX_ENTRY_BYTES: usize = 8 * 1024 * 1024;
const MAX_SOURCE_BYTES: usize = 1024 * 1024;
/// Bounds the linear ray scans. Ray slots are allocated lazily.
const MAX_ENTRIES: usize = 16_384;
/// Conservative allowance for one heap allocation's header and slack.
const ALLOCATION_BYTES: usize = 64;
/// RustRed's diagnostic replacement of the seeded modular probe point.
const PROBE_OVERRIDE: &str = "RUSTRED_PROBE_POINT";

const SOURCE: usize = 0;
const RAYS: usize = 1;
const GENERIC: usize = 2;
const BATCHES: usize = 3;

// The session may meet different families, epsilon samples, or target-dependent
// zero censuses. Only its first admitted native source owns the shared tables.
// Solve-local banks remain available to every other source.
pub(crate) struct Memo {
    cache: OnceLock<Box<dyn Any + Send + Sync>>,
    /// Serializes first-time publication only; bound lookups never take it.
    init: Mutex<()>,
    budget: Budget,
    /// The front-end state of the family this memo's searches belong to
    /// (sources, zero census, symmetry bank; see
    /// [`crate::native::FamilyCache`]). A shared graph's entry attaches its
    /// own, which outlives the memo; otherwise one is made on first use.
    family: OnceLock<Arc<crate::native::FamilyCache>>,
    /// Test-only hook run after the source is charged, before publication.
    #[cfg(test)]
    before_publish: Mutex<Option<Box<dyn Fn() + Send + Sync>>>,
}

impl Default for Memo {
    fn default() -> Self {
        Self {
            cache: OnceLock::new(),
            init: Mutex::new(()),
            budget: Budget::new(MAX_SESSION_BYTES),
            family: OnceLock::new(),
            #[cfg(test)]
            before_publish: Mutex::new(None),
        }
    }
}

// The identity is installed atomically, and all mutable table access checks
// for mutex poisoning. Preserve the cancellation token's unwind-safety traits.
impl std::panic::RefUnwindSafe for Memo {}

#[derive(Default)]
struct Kind {
    current: AtomicUsize,
    peak: AtomicUsize,
    hits: AtomicUsize,
    admitted: AtomicUsize,
    refused: AtomicUsize,
    /// Refusals of entries over `MAX_ENTRY_BYTES` or holding an affine chart,
    /// which cannot be measured (also counted as refused).
    oversized: AtomicUsize,
    evicted: AtomicUsize,
}

struct Budget {
    limit: AtomicUsize,
    charged: AtomicUsize,
    peak: AtomicUsize,
    subset_hits: AtomicUsize,
    rule_hits: AtomicUsize,
    #[cfg(test)]
    batch_key_boxes: AtomicUsize,
    #[cfg(test)]
    batch_payload_arcs: AtomicUsize,
    kinds: [Kind; 4],
}

/// Counters of one session's native tables (tests and diagnostics).
#[cfg(test)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct KindTelemetry {
    pub current: usize,
    pub peak: usize,
    pub hits: usize,
    pub admitted: usize,
    pub refused: usize,
    pub evicted: usize,
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Telemetry {
    pub limit: usize,
    pub charged: usize,
    pub peak: usize,
    pub source: KindTelemetry,
    pub rays: KindTelemetry,
    pub generic: KindTelemetry,
    pub batches: KindTelemetry,
    /// Batch hits answered by a strict superset certificate.
    pub subset_hits: usize,
    /// Batch hits replaying a stored rule-bearing outcome.
    pub rule_hits: usize,
}

impl Budget {
    fn new(limit: usize) -> Self {
        Self {
            limit: AtomicUsize::new(limit),
            charged: AtomicUsize::new(0),
            peak: AtomicUsize::new(0),
            subset_hits: AtomicUsize::new(0),
            rule_hits: AtomicUsize::new(0),
            #[cfg(test)]
            batch_key_boxes: AtomicUsize::new(0),
            #[cfg(test)]
            batch_payload_arcs: AtomicUsize::new(0),
            kinds: Default::default(),
        }
    }

    fn count(&self, kind: usize, field: impl Fn(&Kind) -> &AtomicUsize) {
        field(&self.kinds[kind]).fetch_add(1, Ordering::Relaxed);
    }

    fn adjust(&self, kind: usize, add: usize, sub: usize) {
        let kind = &self.kinds[kind];
        if add >= sub {
            let now = kind.current.fetch_add(add - sub, Ordering::Relaxed) + (add - sub);
            kind.peak.fetch_max(now, Ordering::Relaxed);
        } else {
            kind.current.fetch_sub(sub - add, Ordering::Relaxed);
        }
    }

    /// Atomically release `freed_rays` evicted ray bytes and `credit` bytes of
    /// `kind`, and charge `bytes` to `kind`, if the total stays within the
    /// limit and still equals `expected` (None: any current value).
    fn exchange(
        &self,
        expected: Option<usize>,
        kind: usize,
        bytes: usize,
        credit: usize,
        freed_rays: usize,
    ) -> bool {
        let limit = self.limit.load(Ordering::Relaxed);
        let mut current = expected.unwrap_or_else(|| self.charged.load(Ordering::Acquire));
        loop {
            let Some(next) = current
                .checked_sub(freed_rays)
                .and_then(|c| c.checked_sub(credit))
                .and_then(|c| c.checked_add(bytes))
                .filter(|&next| next <= limit || bytes <= credit.saturating_add(freed_rays))
            else {
                return false;
            };
            match self.charged.compare_exchange_weak(
                current,
                next,
                Ordering::AcqRel,
                Ordering::Acquire,
            ) {
                Ok(_) => {
                    self.peak.fetch_max(next, Ordering::Relaxed);
                    self.adjust(RAYS, 0, freed_rays);
                    self.adjust(kind, bytes, credit);
                    return true;
                }
                Err(actual) if expected.is_none() => current = actual,
                Err(_) => return false,
            }
        }
    }

    fn release(&self, kind: usize, bytes: usize) {
        if bytes > 0 {
            self.charged.fetch_sub(bytes, Ordering::AcqRel);
            self.adjust(kind, 0, bytes);
        }
    }

    #[cfg(test)]
    fn telemetry(&self) -> Telemetry {
        let kind = |k: usize| {
            let k = &self.kinds[k];
            KindTelemetry {
                current: k.current.load(Ordering::Relaxed),
                peak: k.peak.load(Ordering::Relaxed),
                hits: k.hits.load(Ordering::Relaxed),
                admitted: k.admitted.load(Ordering::Relaxed),
                refused: k.refused.load(Ordering::Relaxed),
                evicted: k.evicted.load(Ordering::Relaxed),
            }
        };
        Telemetry {
            limit: self.limit.load(Ordering::Relaxed),
            charged: self.charged.load(Ordering::Relaxed),
            peak: self.peak.load(Ordering::Relaxed),
            source: kind(SOURCE),
            rays: kind(RAYS),
            generic: kind(GENERIC),
            batches: kind(BATCHES),
            subset_hits: self.subset_hits.load(Ordering::Relaxed),
            rule_hits: self.rule_hits.load(Ordering::Relaxed),
        }
    }
}

#[derive(Clone, Copy)]
pub(in crate::native) struct BoundSource<'a, const N: usize> {
    cache: &'a SourceCache<N>,
    budget: &'a Budget,
    sources: &'a SourceSystem<N>,
}

struct SourceCache<const N: usize> {
    family: String,
    epsilon: Option<Rational>,
    sources: Arc<SourceSystem<N>>,
    zero: Arc<[[bool; N]]>,
    depth: u32,
    entries: Mutex<Entries<N>>,
    generic: Mutex<Vec<GenericEntry<N>>>,
    batches: Mutex<Vec<SectorBatches<N>>>,
    /// The first target seen on each fixed ray, and whether another one
    /// was seen since (the lazy-ray rule, `Bank::plan`). Small, uncharged.
    demand: Mutex<std::collections::BTreeMap<[Option<i16>; N], ([i16; N], bool)>>,
}

#[derive(Default)]
struct Entries<const N: usize> {
    items: Vec<Entry<N>>,
}

struct Entry<const N: usize> {
    order: IntegralOrder<N>,
    ray: [Option<i16>; N],
    bytes: usize,
    effort_per_kib: u128,
    rules: Arc<RuleSet<N>>,
    borrowed: bool,
}

struct GenericEntry<const N: usize> {
    order: IntegralOrder<N>,
    rules: Arc<RuleSet<N>>,
}

/// Outcomes of `SectorSolver::solve_numeric_cases` for one sector order. The
/// binding fixes the family, epsilon, rows, zero census and depth; RustFlow's
/// single uncut batch constructor fixes the rest of the solver and options.
struct SectorBatches<const N: usize> {
    order: IntegralOrder<N>,
    /// Sorted, deduplicated case sets whose complete search admitted no rule,
    /// with their charged key bytes. No key is contained in another.
    zero: Vec<(Box<[[i16; N]]>, usize)>,
    /// Sorted, deduplicated case sets with their rule-bearing result.
    exact: Vec<(Box<[[i16; N]]>, Arc<RawBatch<N>>)>,
}

/// One concrete native rule in RustRed coordinates.
pub(in crate::native) struct RawRule<const N: usize> {
    pub target: [i16; N],
    pub rhs: Vec<([i16; N], Coefficient)>,
}

/// A complete `solve_numeric_cases` outcome in RustRed coordinates: rules in
/// RustRed's order, residuals in RustRed's (descending) order.
pub(in crate::native) struct RawBatch<const N: usize> {
    pub rules: Vec<RawRule<N>>,
    pub residuals: Vec<[i16; N]>,
}

pub(in crate::native) enum BatchHit<const N: usize> {
    /// The identical batch: replay its stored result.
    Exact(Arc<RawBatch<N>>),
    /// The identical set, or a subset, of a batch whose complete search
    /// admitted no rule: again no rule, and every case is a residual.
    NoRule,
}

pub(super) enum Rules<const N: usize> {
    Local(RuleSet<N>),
    Shared(Arc<RuleSet<N>>),
}

impl<const N: usize> Rules<N> {
    pub(super) fn set(&self) -> &RuleSet<N> {
        match self {
            Self::Local(rules) => rules,
            Self::Shared(rules) => rules,
        }
    }
}

/// The pinned Symbolica exposes capture and enforcement but no public query
/// for an empty capture. Recognize only its explicit empty representation.
/// An unknown representation keeps the ordinary budget-checked RustRed search.
fn no_cooperative_limits() -> bool {
    let current = symbolica::utils::resources::ResourceBudget::capture_current();
    format!("{current:?}") == "CapturedResourceBudgets([])"
}

/// Process-global count of observations where `RUSTRED_PROBE_POINT` was set.
/// Because the environment variable is process-wide, tracking observations
/// globally lets enclosing sessions (including nested `ReductionSession`s)
/// observe any override seen during an inner search or progress callback.
static PROBE_OVERRIDE_EVENTS: AtomicU64 = AtomicU64::new(0);

/// Whether RustRed's diagnostic probe-point override is set. Session tables
/// (including the flattened rules of `ReductionSession::reduce`) are neither
/// read nor written while it is, and any positive observation increments the
/// process-global counter checked before flattened publication.
pub(crate) fn probe_override_active() -> bool {
    let active = std::env::var_os(PROBE_OVERRIDE).is_some();
    if active {
        PROBE_OVERRIDE_EVENTS.fetch_add(1, Ordering::Relaxed);
    }
    active
}

/// Monotonic count of positive `RUSTRED_PROBE_POINT` observations in this
/// process.
pub(crate) fn probe_override_events() -> u64 {
    PROBE_OVERRIDE_EVENTS.load(Ordering::Relaxed)
}

/// Session replay assumes RustRed's seeded modular probe point and
/// unrestricted cooperative resources. RustRed 7142e80 reads
/// `RUSTRED_PROBE_POINT` via `std::env::var` inside `Probe::new` without
/// returning probe provenance. Endpoint checks around closed callback-free
/// solver calls cover sequential and callback-driven transitions (and assume
/// no concurrent external mutation of `RUSTRED_PROBE_POINT` during a search).
/// On Windows, Rust's environment safety contract explicitly permits
/// multi-threaded environment mutation, so both cross-call native replay and
/// flattened session caching stay disabled on `cfg!(windows)` until upstream
/// RustRed exposes explicit probe provenance.
fn replay_permitted() -> bool {
    if probe_override_active() || cfg!(windows) {
        return false;
    }
    no_cooperative_limits()
}

/// Provenance of one search result: a closed, callback-free RustRed solver
/// call ran with no probe override and no cooperative limit observed
/// immediately before and immediately after it. Only the solver-specific
/// wrappers in this module mint it, and every admission takes one by value,
/// so no unchecked search result can enter a session table.
pub(in crate::native) struct ProbePermit(());

fn run_solver_checked<T>(search: impl FnOnce() -> T) -> (T, Option<ProbePermit>) {
    let before = replay_permitted();
    let value = search();
    let after = replay_permitted();
    let permit = (before && after).then_some(ProbePermit(()));
    (value, permit)
}

/// Run `SectorSolver::solve_numeric_cases` directly (no user callbacks)
/// between clean probe checks.
pub(in crate::native) fn solve_numeric_cases_checked<const N: usize>(
    solver: &SectorSolver<'_, N>,
    cases: Vec<CoordinateCase<N>>,
    options: SearchOptions,
) -> (Result<NumericResult<N>, SolverError>, Option<ProbePermit>) {
    run_solver_checked(|| solver.solve_numeric_cases(cases, options))
}

/// Run four-line generic domain discovery directly (only RustFlow's private
/// collecting observer, no user callbacks) between clean probe checks.
pub(super) fn solve_generic_checked<const N: usize>(
    solver: &SectorSolver<'_, N>,
    depth: u32,
    max_symbolic_cases: usize,
) -> ((Vec<SectorRule<N>>, bool), Option<ProbePermit>) {
    run_solver_checked(|| super::generic_rules(solver, depth, max_symbolic_cases))
}

/// Run `SectorSolver::solve_domains` directly (no user callbacks) between
/// clean probe checks.
pub(super) fn solve_domains_checked<const N: usize>(
    solver: &SectorSolver<'_, N>,
    cases: Vec<Case<N>>,
    options: SectorSolveOptions,
) -> (
    Result<SectorDomainSolution<N>, SectorSolveError<N>>,
    Option<ProbePermit>,
) {
    run_solver_checked(|| solver.solve_domains(cases, options))
}

#[cfg(test)]
pub(super) fn test_permit() -> Option<ProbePermit> {
    replay_permitted().then_some(ProbePermit(()))
}

#[inline]
fn box_batch_key<const N: usize>(budget: &Budget, key: Vec<[i16; N]>) -> Box<[[i16; N]]> {
    #[cfg(test)]
    budget.batch_key_boxes.fetch_add(1, Ordering::Relaxed);
    #[cfg(not(test))]
    let _ = budget;
    key.into_boxed_slice()
}

#[inline]
fn arc_batch_payload<const N: usize>(budget: &Budget, raw: RawBatch<N>) -> Arc<RawBatch<N>> {
    #[cfg(test)]
    budget.batch_payload_arcs.fetch_add(1, Ordering::Relaxed);
    #[cfg(not(test))]
    let _ = budget;
    Arc::new(raw)
}

#[cfg(test)]
thread_local! {
    /// Test-only switch comparing every output with the session tables off.
    pub(crate) static DISABLED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

impl Memo {
    /// A memo whose searches use the front-end cache `family`.
    pub(crate) fn with_family(family: Arc<crate::native::FamilyCache>) -> Self {
        let memo = Self::default();
        let _ = memo.family.set(family);
        memo
    }

    /// The front-end cache of this memo's family.
    pub(crate) fn family_cache(&self) -> Arc<crate::native::FamilyCache> {
        self.family.get_or_init(Default::default).clone()
    }

    /// Bytes currently charged to the tables, including the bound source.
    pub(crate) fn charged(&self) -> usize {
        self.budget.charged.load(Ordering::Relaxed)
    }

    /// Charged bytes and the hits, admissions and refusals of each table,
    /// for progress reports.
    pub(crate) fn report(&self) -> String {
        let kind = |index: usize| {
            let kind = &self.budget.kinds[index];
            format!(
                "{}/{}/{}/{}",
                kind.hits.load(Ordering::Relaxed),
                kind.admitted.load(Ordering::Relaxed),
                kind.refused.load(Ordering::Relaxed),
                kind.oversized.load(Ordering::Relaxed)
            )
        };
        format!(
            "{:.1} MB charged; hits/admitted/refused/oversized: rays {}, generic {}, batches {}",
            self.charged() as f64 / 1e6,
            kind(RAYS),
            kind(GENERIC),
            kind(BATCHES)
        )
    }

    #[cfg(test)]
    pub(crate) fn telemetry(&self) -> Telemetry {
        self.budget.telemetry()
    }

    #[cfg(test)]
    pub(crate) fn batch_key_boxes(&self) -> usize {
        self.budget.batch_key_boxes.load(Ordering::Relaxed)
    }

    #[cfg(test)]
    pub(crate) fn batch_payload_arcs(&self) -> usize {
        self.budget.batch_payload_arcs.load(Ordering::Relaxed)
    }

    pub(in crate::native) fn bind<'a, const N: usize>(
        &'a self,
        family: &str,
        epsilon: Option<&Rational>,
        sources: &'a Arc<SourceSystem<N>>,
        zero: &Arc<[[bool; N]]>,
        depth: u32,
    ) -> Option<BoundSource<'a, N>> {
        #[cfg(test)]
        if DISABLED.get() {
            return None;
        }
        if !replay_permitted() {
            return None;
        }
        if self.cache.get().is_none() {
            // Exactly one winning source is charged before it becomes visible.
            // A refused charge publishes nothing, so a later bind may succeed.
            let Ok(_init) = self.init.lock() else {
                return None;
            };
            if self.cache.get().is_none() {
                if family.len() > MAX_SOURCE_BYTES {
                    return None;
                }
                let epsilon = epsilon.cloned();
                let bytes = source_bytes(family, epsilon.as_ref(), sources, zero);
                if bytes > MAX_SOURCE_BYTES {
                    return None;
                }
                if !self.budget.exchange(None, SOURCE, bytes, 0, 0) {
                    self.budget.count(SOURCE, |k| &k.refused);
                    return None;
                }
                #[cfg(test)]
                if let Some(hook) = self.before_publish.lock().unwrap().as_ref() {
                    hook();
                }
                let cache = SourceCache {
                    family: family.to_owned(),
                    epsilon,
                    sources: Arc::clone(sources),
                    zero: Arc::clone(zero),
                    depth,
                    entries: Default::default(),
                    generic: Default::default(),
                    batches: Default::default(),
                    demand: Default::default(),
                };
                // Publication happens only under the init lock, so it cannot
                // fail; release the charge defensively if it ever does.
                if self.cache.set(Box::new(cache)).is_err() {
                    self.budget.release(SOURCE, bytes);
                }
            }
        }
        let cache = self.cache.get()?.downcast_ref::<SourceCache<N>>()?;
        if cache.family != family
            || cache.epsilon.as_ref() != epsilon
            || &*cache.zero != &**zero
            || cache.depth != depth
            || !same_sources(&cache.sources, sources)
        {
            return None;
        }
        Some(BoundSource {
            cache,
            budget: &self.budget,
            sources,
        })
    }
}

fn same_sources<const N: usize>(a: &SourceSystem<N>, b: &SourceSystem<N>) -> bool {
    a.active_arity() == b.active_arity()
        && a.fixed() == b.fixed()
        && a.two_sided_axes() == b.two_sided_axes()
        && a.index_variables() == b.index_variables()
        && a.coefficient_variables() == b.coefficient_variables()
        && a.conditions() == b.conditions()
        && a.rows() == b.rows()
}

fn is_subset<T: Ord>(small: &[T], big: &[T]) -> bool {
    let mut big = big.iter();
    small
        .iter()
        .all(|x| big.by_ref().find(|y| *y >= x) == Some(x))
}

/// The capacity `values` needs to hold `len` elements (at most `cap`), and the
/// bytes to charge for it: the capacity delta, so the cumulative charge of a
/// container equals its current capacity. No growth is charged while `len`
/// fits the current capacity.
fn growth<T>(values: &Vec<T>, len: usize, cap: usize) -> Option<(usize, usize)> {
    if len <= values.capacity() {
        return Some((values.capacity(), 0));
    }
    if len > cap {
        return None;
    }
    let capacity = values.capacity().saturating_mul(2).max(len).clamp(4, cap);
    let bytes = (capacity - values.capacity()).saturating_mul(size_of::<T>());
    Some((capacity, bytes))
}

fn reserve_to<T>(values: &mut Vec<T>, capacity: usize) {
    if values.capacity() < capacity {
        values.reserve_exact(capacity - values.len());
    }
}

fn effort_per_kib(elapsed: Duration, bytes: usize) -> u128 {
    elapsed.as_nanos().saturating_mul(1024) / bytes.max(1) as u128
}

impl<const N: usize> BoundSource<'_, N> {
    /// Record `target` on the fixed `ray` for this family; whether a
    /// different target was recorded on it before (see `Bank::plan`).
    pub(in crate::native) fn note_ray_demand(&self, ray: [Option<i16>; N], target: [i16; N]) -> bool {
        match self.cache.demand.lock() {
            Ok(mut demand) => super::note_demand_in(&mut demand, ray, target),
            // A poisoned table searches as before.
            Err(_) => true,
        }
    }

    pub(in crate::native) fn accepts(
        &self,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) -> bool {
        // Bind the tables to the source borrowed for this solve. Across solves,
        // bind() verifies the typed family fingerprint and the algebraic rows.
        std::ptr::eq(self.sources, sources)
            && self.cache.depth == depth
            && solver.source_visit_order().is_none()
            && solver.ordering().program().is_none()
            && replay_permitted()
    }

    /// Charge `bytes` to `kind` while releasing `credit` bytes of it, evicting
    /// strictly lower-ranked unpinned rays when needed, and at least
    /// `min_victims` of them (slot pressure). Only a complete eviction plan is
    /// committed.
    fn charge_evicting(
        &self,
        entries: &mut Entries<N>,
        kind: usize,
        bytes: usize,
        credit: usize,
        effort_per_kib: u128,
        min_victims: usize,
    ) -> bool {
        if min_victims == 0 && self.budget.exchange(None, kind, bytes, credit, 0) {
            return true;
        }
        // A borrow keeps the payload charged until its last external Arc
        // is released. The generating bank would already own its payload.
        let mut victims: Vec<_> = entries
            .items
            .iter()
            .enumerate()
            .filter(|(_, entry)| {
                entry.effort_per_kib < effort_per_kib
                    && (!entry.borrowed || Arc::strong_count(&entry.rules) == 1)
            })
            .map(|(index, entry)| (entry.effort_per_kib, index))
            .collect();
        victims.sort_unstable();
        let limit = self.budget.limit.load(Ordering::Relaxed);
        // Bounded retries: another table may change the total concurrently.
        for _ in 0..64 {
            let charged = self.budget.charged.load(Ordering::Acquire);
            let mut freed = 0usize;
            let Some(last) = victims.iter().enumerate().position(|(count, &(_, index))| {
                freed = freed.saturating_add(entries.items[index].bytes);
                count + 1 >= min_victims
                    && charged
                        .saturating_sub(freed)
                        .saturating_sub(credit)
                        .saturating_add(bytes)
                        <= limit
            }) else {
                return false;
            };
            if !self
                .budget
                .exchange(Some(charged), kind, bytes, credit, freed)
            {
                continue;
            }
            // Descending indices keep every pending victim's index valid
            // across swap_remove.
            let selected = &mut victims[..=last];
            selected.sort_unstable_by_key(|&(_, index)| std::cmp::Reverse(index));
            for &mut (_, index) in selected {
                entries.items.swap_remove(index);
                self.budget.count(RAYS, |k| &k.evicted);
            }
            return true;
        }
        false
    }

    pub(in crate::native) fn find(
        &self,
        order: &IntegralOrder<N>,
        ray: &[Option<i16>; N],
    ) -> Option<Arc<RuleSet<N>>> {
        if !replay_permitted() {
            return None;
        }
        let mut entries = self.cache.entries.lock().ok()?;
        let entry = entries
            .items
            .iter_mut()
            .find(|entry| &entry.ray == ray && &entry.order == order)?;
        entry.borrowed = true;
        self.budget.count(RAYS, |k| &k.hits);
        Some(Arc::clone(&entry.rules))
    }

    pub(super) fn admit(
        &self,
        order: &IntegralOrder<N>,
        ray: [Option<i16>; N],
        rules: RuleSet<N>,
        elapsed: Duration,
        _permit: ProbePermit,
    ) -> Rules<N> {
        if rules.is_empty() || !replay_permitted() {
            return Rules::Local(rules);
        }
        let bytes = set_bytes(&rules, MAX_ENTRY_BYTES);
        if bytes > MAX_ENTRY_BYTES {
            self.budget.count(RAYS, |k| &k.refused);
            self.budget.count(RAYS, |k| &k.oversized);
            return Rules::Local(rules);
        }
        let effort_per_kib = effort_per_kib(elapsed, bytes);
        let Ok(mut entries) = self.cache.entries.lock() else {
            return Rules::Local(rules);
        };
        if entries
            .items
            .iter()
            .any(|entry| entry.ray == ray && &entry.order == order)
        {
            return Rules::Local(rules);
        }
        let (capacity, slots, evict) = match growth(
            &entries.items,
            entries.items.len().saturating_add(1),
            MAX_ENTRIES,
        ) {
            Some((capacity, slots)) => (capacity, slots, 0),
            // A full table frees one slot by evicting a strictly cheaper,
            // unborrowed ray, or stays unchanged.
            None => (entries.items.capacity(), 0, 1),
        };
        if bytes.saturating_add(slots) > MAX_ENTRY_BYTES
            || !self.charge_evicting(
                &mut entries,
                RAYS,
                bytes.saturating_add(slots),
                0,
                effort_per_kib,
                evict,
            )
        {
            self.budget.count(RAYS, |k| &k.refused);
            return Rules::Local(rules);
        }
        // Slot capacity is never returned; only the payload is evictable.
        reserve_to(&mut entries.items, capacity);
        let rules = Arc::new(rules);
        entries.items.push(Entry {
            order: order.clone(),
            ray,
            bytes,
            effort_per_kib,
            rules: Arc::clone(&rules),
            borrowed: false,
        });
        self.budget.count(RAYS, |k| &k.admitted);
        Rules::Shared(rules)
    }

    pub(in crate::native) fn find_generic(
        &self,
        order: &IntegralOrder<N>,
    ) -> Option<Arc<RuleSet<N>>> {
        if !replay_permitted() {
            return None;
        }
        let generic = self.cache.generic.lock().ok()?;
        let rules = generic
            .iter()
            .find(|entry| &entry.order == order)
            .map(|entry| Arc::clone(&entry.rules))?;
        self.budget.count(GENERIC, |k| &k.hits);
        Some(rules)
    }

    /// Retain a deterministic generic-domain outcome: a complete search or
    /// the rules emitted before RustRed's deterministic case budget.
    pub(super) fn admit_generic(
        &self,
        order: &IntegralOrder<N>,
        rules: RuleSet<N>,
        elapsed: Duration,
        _permit: ProbePermit,
    ) -> Rules<N> {
        if !replay_permitted() {
            return Rules::Local(rules);
        }
        let bytes = set_bytes(&rules, MAX_ENTRY_BYTES);
        if bytes > MAX_ENTRY_BYTES {
            self.budget.count(GENERIC, |k| &k.refused);
            self.budget.count(GENERIC, |k| &k.oversized);
            return Rules::Local(rules);
        }
        let Ok(mut generic) = self.cache.generic.lock() else {
            return Rules::Local(rules);
        };
        if generic.iter().any(|entry| &entry.order == order) {
            return Rules::Local(rules);
        }
        let Some((capacity, slots)) = growth(&generic, generic.len().saturating_add(1), usize::MAX)
        else {
            return Rules::Local(rules);
        };
        let charged = bytes.saturating_add(slots) <= MAX_ENTRY_BYTES
            && self.cache.entries.lock().is_ok_and(|mut entries| {
                self.charge_evicting(
                    &mut entries,
                    GENERIC,
                    bytes.saturating_add(slots),
                    0,
                    effort_per_kib(elapsed, bytes),
                    0,
                )
            });
        if !charged {
            self.budget.count(GENERIC, |k| &k.refused);
            return Rules::Local(rules);
        }
        reserve_to(&mut generic, capacity);
        let rules = Arc::new(rules);
        generic.push(GenericEntry {
            order: order.clone(),
            rules: Arc::clone(&rules),
        });
        self.budget.count(GENERIC, |k| &k.admitted);
        Rules::Shared(rules)
    }

    /// A previous complete search of the same sector order answers the
    /// sorted, deduplicated `key` exactly: either the identical batch, or a
    /// subset of a batch whose search admitted no rule. With no case solved,
    /// every seed shell is exhausted, so a subset visits a subset of the same
    /// accepted rows and can neither hit a case directly nor expose one as a
    /// modular pivot.
    pub(in crate::native) fn batch_lookup(
        &self,
        order: &IntegralOrder<N>,
        key: &[[i16; N]],
    ) -> Option<BatchHit<N>> {
        if key.is_empty() || !replay_permitted() {
            return None;
        }
        let batches = self.cache.batches.lock().ok()?;
        let sector = batches.iter().find(|sector| &sector.order == order)?;
        if let Some((_, raw)) = sector.exact.iter().find(|(stored, _)| **stored == *key) {
            self.budget.count(BATCHES, |k| &k.hits);
            self.budget.rule_hits.fetch_add(1, Ordering::Relaxed);
            return Some(BatchHit::Exact(Arc::clone(raw)));
        }
        let mut subset = false;
        for (stored, _) in &sector.zero {
            if **stored == *key {
                self.budget.count(BATCHES, |k| &k.hits);
                return Some(BatchHit::NoRule);
            }
            subset |= is_subset(key, stored);
        }
        if !subset {
            return None;
        }
        self.budget.count(BATCHES, |k| &k.hits);
        self.budget.subset_hits.fetch_add(1, Ordering::Relaxed);
        Some(BatchHit::NoRule)
    }

    /// Record one complete, successful batch search of the sorted,
    /// deduplicated `key`. Failed, cancelled or budget-limited searches are
    /// never offered here. The whole new entry (payload, key and required
    /// container growth) must fit `MAX_ENTRY_BYTES` before any ray is evicted
    /// or anything is reserved or allocated.
    pub(in crate::native) fn batch_admit(
        &self,
        order: &IntegralOrder<N>,
        key: Vec<[i16; N]>,
        raw: RawBatch<N>,
        elapsed: Duration,
        _permit: ProbePermit,
    ) {
        if key.is_empty() || !replay_permitted() {
            return;
        }
        let rule_free = raw.rules.is_empty();
        // A rule-free search returns every case, in RustRed's descending order.
        if rule_free && !raw.residuals.iter().rev().eq(key.iter()) {
            return;
        }
        // Per-entry limit on key and payload before acquiring any lock or
        // boxing anything.
        let key_bytes =
            ALLOCATION_BYTES.saturating_add(key.len().saturating_mul(size_of::<[i16; N]>()));
        let payload = if rule_free {
            0
        } else {
            raw_batch_bytes(&raw, MAX_ENTRY_BYTES.saturating_sub(key_bytes))
        };
        let bytes = key_bytes.saturating_add(payload);
        if bytes > MAX_ENTRY_BYTES {
            self.budget.count(BATCHES, |k| &k.refused);
            self.budget.count(BATCHES, |k| &k.oversized);
            return;
        }
        let effort = effort_per_kib(elapsed, bytes);
        let Ok(mut batches) = self.cache.batches.lock() else {
            return;
        };
        let index = batches.iter().position(|sector| &sector.order == order);
        let mut credit = 0usize;
        let (entry, sector_capacity, entry_capacity) = match index {
            Some(index) => {
                let sector = &batches[index];
                let growth = if rule_free {
                    if sector
                        .zero
                        .iter()
                        .any(|(stored, _)| is_subset(&key, stored))
                    {
                        return;
                    }
                    // A new superset certificate replaces every contained one;
                    // size the vector for its final occupancy.
                    let mut pruned = 0usize;
                    for (stored, stored_bytes) in &sector.zero {
                        if is_subset(stored, &key) {
                            pruned += 1;
                            credit = credit.saturating_add(*stored_bytes);
                        }
                    }
                    growth(&sector.zero, sector.zero.len() - pruned + 1, usize::MAX)
                } else {
                    if sector.exact.iter().any(|(stored, _)| **stored == *key) {
                        return;
                    }
                    growth(&sector.exact, sector.exact.len() + 1, usize::MAX)
                };
                let Some((capacity, slots)) = growth else {
                    return;
                };
                (bytes.saturating_add(slots), None, capacity)
            }
            None => {
                let Some((capacity, slots)) = growth(&batches, batches.len() + 1, usize::MAX)
                else {
                    return;
                };
                // A new bucket and its first four entry slots.
                let entries = 4usize.saturating_mul(if rule_free {
                    size_of::<(Box<[[i16; N]]>, usize)>()
                } else {
                    size_of::<(Box<[[i16; N]]>, Arc<RawBatch<N>>)>()
                });
                (
                    bytes.saturating_add(slots).saturating_add(entries),
                    Some(capacity),
                    4,
                )
            }
        };
        // The full new entry cost meets the per-entry limit; pruning credit
        // only reduces the session total. Keep `key` and `raw` in their
        // original forms until reservation succeeds so refused admissions
        // never box keys or wrap `Arc` payloads.
        let charged = entry <= MAX_ENTRY_BYTES
            && self.cache.entries.lock().is_ok_and(|mut entries| {
                self.charge_evicting(&mut entries, BATCHES, entry, credit, effort, 0)
            });
        if !charged {
            // Refused before any allocation: no empty bucket, box or Arc.
            self.budget.count(BATCHES, |k| &k.refused);
            return;
        }
        let key = box_batch_key(self.budget, key);
        let index = match (index, sector_capacity) {
            (Some(index), _) => index,
            (None, capacity) => {
                reserve_to(&mut batches, capacity.unwrap_or(0));
                batches.push(SectorBatches {
                    order: order.clone(),
                    zero: Vec::new(),
                    exact: Vec::new(),
                });
                batches.len() - 1
            }
        };
        let sector = &mut batches[index];
        if rule_free {
            sector.zero.retain(|(stored, _)| !is_subset(stored, &key));
            reserve_to(&mut sector.zero, entry_capacity);
            sector.zero.push((key, key_bytes));
        } else {
            reserve_to(&mut sector.exact, entry_capacity);
            sector
                .exact
                .push((key, arc_batch_payload(self.budget, raw)));
        }
        self.budget.count(BATCHES, |k| &k.admitted);
    }
}

fn vec_bytes<T>(values: &Vec<T>) -> usize {
    32usize.saturating_add(values.capacity().saturating_mul(size_of::<T>()))
}

fn integer_bytes(value: &Integer) -> usize {
    match value {
        // Read GMP's allocated limb count directly: rug's `capacity()` panics
        // when the bit count overflows `usize` (512 MiB of limbs on 32-bit).
        // Limbs are charged as 8 bytes, which never undercounts.
        #[cfg(feature = "native")]
        Integer::Large(value) => {
            // SAFETY: `as_raw` points at the live `mpz_t` owned by `value`;
            // only its allocation count is read.
            let limbs = unsafe { (*value.as_raw().as_raw()).alloc };
            usize::try_from(limbs)
                .ok()
                .and_then(|limbs| limbs.checked_mul(8))
                .map_or(usize::MAX, |bytes| bytes.saturating_add(32))
        }
        // The portable backend does not expose spare limb capacity.
        #[cfg(not(feature = "native"))]
        Integer::Large(_) => usize::MAX,
        _ => 0,
    }
}

fn polynomial_bytes(poly: &CoefficientPolynomial) -> usize {
    let variables = poly.variables();
    if variables
        .iter()
        .any(|v| !matches!(v, PolyVariable::Symbol(_) | PolyVariable::Temporary(_)))
    {
        return usize::MAX;
    }
    // Charge both buffers and the nested integer allocations. Charge a full
    // polynomial context and variable array per polynomial even when shared.
    poly.coefficients.iter().fold(
        256usize
            .saturating_add(vec_bytes(variables))
            .saturating_add(vec_bytes(&poly.coefficients))
            .saturating_add(vec_bytes(&poly.exponents)),
        |bytes, integer| bytes.saturating_add(integer_bytes(integer)),
    )
}

fn source_bytes<const N: usize>(
    family: &str,
    epsilon: Option<&Rational>,
    sources: &SourceSystem<N>,
    zero: &[[bool; N]],
) -> usize {
    let mut bytes = size_of::<SourceCache<N>>()
        .saturating_add(size_of::<SourceSystem<N>>())
        .saturating_add(512)
        .saturating_add(family.len())
        .saturating_add(size_of_val(zero))
        .saturating_add(
            sources
                .coefficient_variables()
                .len()
                .saturating_mul(size_of::<usize>()),
        )
        .saturating_add(size_of_val(sources.rows()));
    if let Some(epsilon) = epsilon {
        bytes = bytes
            .saturating_add(integer_bytes(epsilon.numerator_ref()))
            .saturating_add(integer_bytes(epsilon.denominator_ref()));
    }
    for row in sources.rows() {
        bytes = bytes.saturating_add(vec_bytes(row));
        for term in row {
            bytes = bytes.saturating_add(polynomial_bytes(&term.coefficient));
        }
    }
    // SourceSystem fills this Vec by pushing conditions. Charge growth slack
    // as well as every polynomial's separately allocated buffers.
    bytes = bytes.saturating_add(size_of_val(sources.conditions()).saturating_mul(2));
    for condition in sources.conditions() {
        bytes = bytes.saturating_add(polynomial_bytes(condition));
    }
    bytes
}

/// The retained bytes of a rule vector, traversing every allocation, or
/// `usize::MAX` once the charge exceeds `limit` (the caller refuses it).
/// An affine case's private allocations (its equations, canonical matrices
/// and chart) are charged by RustRed's census of them,
/// `AffineCase::native_payload_bytes`; a census that overflows refuses.
fn rule_bytes<const N: usize>(rules: &Vec<SectorRule<N>>, limit: usize) -> usize {
    let mut bytes = 64usize.saturating_add(vec_bytes(rules));
    for rule in rules {
        let candidate = &rule.candidate;
        if let Some(affine) = candidate.case.affine() {
            let Some(chart) = affine.native_payload_bytes() else {
                return usize::MAX;
            };
            bytes = bytes.saturating_add(chart);
        }
        bytes = bytes
            .saturating_add(vec_bytes(&candidate.sources))
            .saturating_add(vec_bytes(&candidate.rhs))
            .saturating_add(vec_bytes(&rule.exceptions.branches));
        for term in &candidate.rhs {
            bytes = bytes
                .saturating_add(polynomial_bytes(&term.coefficient.numerator))
                .saturating_add(polynomial_bytes(&term.coefficient.denominator));
        }
        for branch in &rule.exceptions.branches {
            bytes = bytes.saturating_add(vec_bytes(branch));
            for equation in branch {
                bytes = bytes.saturating_add(polynomial_bytes(equation));
            }
        }
        if bytes > limit {
            return usize::MAX;
        }
    }
    if bytes > limit { usize::MAX } else { bytes }
}

/// The retained bytes of a rule set: [`rule_bytes`] of unpacked rules, or a
/// packed set's buffers, template polynomial and affine charts (its `Arc`
/// included), or `usize::MAX` once the charge exceeds `limit`.
fn set_bytes<const N: usize>(rules: &RuleSet<N>, limit: usize) -> usize {
    if let Some(plain) = rules.plain() {
        return rule_bytes(plain, limit);
    }
    let bytes = rules
        .packed_bytes(
            ALLOCATION_BYTES,
            polynomial_bytes,
            integer_bytes,
            |affine| affine.native_payload_bytes(),
        )
        .map_or(usize::MAX, |bytes| bytes.saturating_add(ALLOCATION_BYTES));
    if bytes > limit { usize::MAX } else { bytes }
}

/// The retained bytes of a rule-bearing batch (its `Arc` included), or
/// `usize::MAX` once the charge exceeds `limit`.
fn raw_batch_bytes<const N: usize>(raw: &RawBatch<N>, limit: usize) -> usize {
    let mut bytes = ALLOCATION_BYTES
        .saturating_add(size_of::<RawBatch<N>>())
        .saturating_add(vec_bytes(&raw.rules))
        .saturating_add(vec_bytes(&raw.residuals));
    for rule in &raw.rules {
        bytes = bytes.saturating_add(vec_bytes(&rule.rhs));
        for (_, coefficient) in &rule.rhs {
            bytes = bytes
                .saturating_add(polynomial_bytes(&coefficient.numerator))
                .saturating_add(polynomial_bytes(&coefficient.denominator));
        }
        if bytes > limit {
            return usize::MAX;
        }
    }
    if bytes > limit { usize::MAX } else { bytes }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::native::parametric::tests::{rule, sector, setup};

    fn permit() -> ProbePermit {
        test_permit().expect("tests run without a probe override")
    }

    /// Pre-charge 64 ray slots and leave exactly `payload` bytes of room.
    fn make_room<const N: usize>(bound: &BoundSource<'_, N>, payload: usize) {
        let mut entries = bound.cache.entries.lock().unwrap();
        let slots = 64usize.saturating_sub(entries.items.capacity()) * size_of::<Entry<N>>();
        assert!(bound.budget.exchange(None, RAYS, slots, 0, 0));
        reserve_to(&mut entries.items, 64);
        drop(entries);
        let charged = bound.budget.charged.load(Ordering::Acquire);
        bound
            .budget
            .limit
            .store(charged + payload, Ordering::Relaxed);
    }

    fn ray_bytes<const N: usize>(bound: &BoundSource<'_, N>) -> usize {
        let entries = bound.cache.entries.lock().unwrap();
        entries.items.iter().map(|entry| entry.bytes).sum()
    }

    fn consistent(telemetry: &Telemetry) {
        assert_eq!(
            telemetry.charged,
            telemetry.source.current
                + telemetry.rays.current
                + telemetry.generic.current
                + telemetry.batches.current,
            "{telemetry:?}"
        );
    }

    fn case(a: i16) -> [i16; 9] {
        let mut case = [0; 9];
        (case[1], case[4], case[6]) = (a, 1, 1);
        case
    }

    fn key(cases: &[[i16; 9]]) -> Vec<[i16; 9]> {
        let mut key = cases.to_vec();
        key.sort_unstable();
        key.dedup();
        key
    }

    fn rule_free(key: &[[i16; 9]]) -> RawBatch<9> {
        RawBatch {
            rules: vec![],
            residuals: key.iter().rev().copied().collect(),
        }
    }

    fn ruled(sources: &SourceSystem<9>, target: [i16; 9], rhs: [i16; 9]) -> RawBatch<9> {
        RawBatch {
            rules: vec![RawRule {
                target,
                rhs: vec![(rhs, rule(sources, -1).candidate.rhs[0].coefficient.clone())],
            }],
            residuals: vec![rhs],
        }
    }

    const MS: Duration = Duration::from_millis(1);

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn eviction_respects_live_owners_and_charges_nested_polynomial_capacity() {
        let small_effort = Duration::from_millis(1);
        let big_effort = Duration::from_millis(10);
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let mut oversized = rule(&sources, -1);
        oversized.candidate.rhs[0]
            .coefficient
            .numerator
            .exponents
            .reserve(MAX_ENTRY_BYTES);
        let first_ray = *oversized.candidate.case.fixed();
        assert!(matches!(
            bound.admit(
                &order,
                first_ray,
                vec![oversized].into(),
                small_effort,
                permit()
            ),
            Rules::Local(_)
        ));
        assert!(matches!(
            bound.admit(&order, first_ray, vec![].into(), small_effort, permit()),
            Rules::Local(_)
        ));
        assert!(bound.find(&order, &first_ray).is_none());
        assert_eq!(ray_bytes(&bound), 0);

        let ordering_more = || vec![rule(&sources, -1), rule(&sources, -2)];
        let limit = rule_bytes(&ordering_more(), usize::MAX);
        make_room(&bound, limit);
        let first = bound.admit(
            &order,
            first_ray,
            vec![rule(&sources, -1)].into(),
            small_effort,
            permit(),
        );
        let Rules::Shared(first) = first else {
            panic!("a small successful ray must fit");
        };
        let hit = bound.find(&order, &first_ray).unwrap();
        let concurrent_hit = bound.find(&order, &first_ray).unwrap();
        assert!(Arc::ptr_eq(&first, &hit));
        assert!(Arc::ptr_eq(&hit, &concurrent_hit));
        let mut second_ray = first_ray;
        second_ray[0] = Some(-1);
        assert!(matches!(
            bound.admit(
                &order,
                second_ray,
                ordering_more().into(),
                big_effort,
                permit()
            ),
            Rules::Local(_)
        ));
        drop(first);
        drop(hit);
        assert!(matches!(
            bound.admit(
                &order,
                second_ray,
                ordering_more().into(),
                big_effort,
                permit()
            ),
            Rules::Local(_)
        ));
        drop(concurrent_hit);
        assert!(matches!(
            bound.admit(
                &order,
                second_ray,
                ordering_more().into(),
                big_effort,
                permit()
            ),
            Rules::Shared(_)
        ));
        assert!(bound.find(&order, &first_ray).is_none());
        assert!(bound.find(&order, &second_ray).is_some());
        assert_eq!(ray_bytes(&bound), limit);
        let telemetry = memo.telemetry();
        assert_eq!(telemetry.charged, telemetry.limit);
        assert_eq!(telemetry.rays.evicted, 1);
        consistent(&telemetry);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn failed_admission_preserves_lower_ranked_entries() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let ray = |a| {
            let mut ray = *rule(&sources, -1).candidate.case.fixed();
            ray[0] = Some(a);
            ray
        };
        let single = || vec![rule(&sources, -1)];
        let limit = 2 * rule_bytes(&single(), usize::MAX);
        make_room(&bound, limit);
        for (axis, cost) in [(0, 1), (-1, 100)] {
            assert!(matches!(
                bound.admit(
                    &order,
                    ray(axis),
                    single().into(),
                    Duration::from_millis(cost),
                    permit()
                ),
                Rules::Shared(_)
            ));
        }
        // The lower-ranked bundle is evictable, but removing it would not
        // make enough room, and the other bundle outranks the new candidate.
        let larger = vec![rule(&sources, -1), rule(&sources, -2)];
        let larger_bytes = rule_bytes(&larger, usize::MAX);
        assert!(larger_bytes > limit / 2 && larger_bytes <= limit);
        assert!(matches!(
            bound.admit(
                &order,
                ray(-2),
                larger.into(),
                Duration::from_millis(10),
                permit()
            ),
            Rules::Local(_)
        ));
        assert!(bound.find(&order, &ray(0)).is_some());
        assert!(bound.find(&order, &ray(-1)).is_some());
        assert!(bound.find(&order, &ray(-2)).is_none());
        assert_eq!(ray_bytes(&bound), limit);
        consistent(&memo.telemetry());
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn originating_banks_can_keep_evicted_rules_while_many_rays_are_admitted() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let rules = |count| (0..count).map(|_| rule(&sources, -1)).collect();
        let limit = rule_bytes(&rules(4), usize::MAX);
        make_room(&bound, limit);
        let mut origin = Vec::new();
        for rank in 1..=32 {
            let mut ray = *rule(&sources, -1).candidate.case.fixed();
            ray[0] = Some(-rank);
            let (count, millis) = if rank > 16 { (4, 20) } else { (1, 1) };
            origin.push(bound.admit(
                &order,
                ray,
                rules(count).into(),
                Duration::from_millis(millis),
                permit(),
            ));
            assert!(ray_bytes(&bound) <= limit);
            let telemetry = memo.telemetry();
            assert!(telemetry.charged <= telemetry.limit);
        }
        let mut first = *rule(&sources, -1).candidate.case.fixed();
        first[0] = Some(-1);
        assert!(bound.find(&order, &first).is_none());
        assert_eq!(origin[0].set().len(), 1);
        let entries = bound.cache.entries.lock().unwrap();
        assert_eq!(entries.items.len(), 1);
        assert_eq!(entries.items[0].rules.len(), 4);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn batch_certificates_answer_identical_sets_and_proper_subsets_only() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let permuted = order
            .clone()
            .with_permutation([8, 7, 6, 5, 4, 3, 2, 1, 0])
            .unwrap();
        let [a, b, c, d, e, f, g, h] = std::array::from_fn(|i| case(i as i16 + 1));
        let abc = key(&[c, a, b, a]);
        bound.batch_admit(&order, abc.clone(), rule_free(&abc), MS, permit());
        let no_rule = |cases: &[[i16; 9]]| {
            matches!(
                bound.batch_lookup(&order, &key(cases)),
                Some(BatchHit::NoRule)
            )
        };
        assert!(no_rule(&[a, b, c]));
        assert!(no_rule(&[a, c]));
        assert!(no_rule(&[b]));
        assert!(!no_rule(&[a, d]));
        assert!(bound.batch_lookup(&permuted, &key(&[a])).is_none());
        let de = key(&[d, e]);
        bound.batch_admit(&order, de.clone(), rule_free(&de), MS, permit());
        // Union-only: {a, d} lies in abc ∪ de but in neither certificate.
        assert!(bound.batch_lookup(&order, &key(&[a, d])).is_none());
        assert!(no_rule(&[e]));
        // A rule-free outcome must list every case in RustRed's order.
        bound.batch_admit(
            &order,
            vec![f],
            RawBatch {
                rules: vec![],
                residuals: vec![],
            },
            MS,
            permit(),
        );
        assert!(bound.batch_lookup(&order, &[f]).is_none());
        let fg = key(&[f, g]);
        let mut ascending = rule_free(&fg);
        ascending.residuals.reverse();
        bound.batch_admit(&order, fg.clone(), ascending, MS, permit());
        assert!(bound.batch_lookup(&order, &fg).is_none());
        assert!(bound.batch_lookup(&order, &[]).is_none());

        // Exact rule-bearing replay; it certifies nothing about subsets.
        let gh = key(&[g, h]);
        bound.batch_admit(&order, gh.clone(), ruled(&sources, h, g), MS, permit());
        match bound.batch_lookup(&order, &gh) {
            Some(BatchHit::Exact(raw)) => {
                assert_eq!(raw.rules.len(), 1);
                assert_eq!(raw.rules[0].target, h);
                assert_eq!(raw.residuals, vec![g]);
            }
            _ => panic!("the identical rule-bearing batch must replay"),
        }
        assert!(bound.batch_lookup(&order, &[g]).is_none());
        assert!(bound.batch_lookup(&permuted, &gh).is_none());
        // Repeated admissions are not charged twice.
        let before = memo.telemetry();
        bound.batch_admit(&order, gh.clone(), ruled(&sources, h, g), MS, permit());
        bound.batch_admit(&order, abc.clone(), rule_free(&abc), MS, permit());
        assert_eq!(memo.telemetry().charged, before.charged);
        let telemetry = memo.telemetry();
        assert_eq!(telemetry.batches.admitted, 3);
        assert_eq!(telemetry.subset_hits, 3);
        assert_eq!(telemetry.rule_hits, 1);
        assert_eq!(telemetry.batches.hits, 5);
        consistent(&telemetry);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn superset_certificates_replace_and_credit_contained_keys() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let [a, b, c] = std::array::from_fn(|i| case(i as i16 + 1));
        let key_bytes = |n: usize| ALLOCATION_BYTES + n * size_of::<[i16; 9]>();
        let zero_keys = || bound.cache.batches.lock().unwrap()[0].zero.len();
        for cases in [vec![a], vec![b], vec![c]] {
            bound.batch_admit(&order, cases.clone(), rule_free(&cases), MS, permit());
        }
        assert_eq!(zero_keys(), 3);
        // {a, c} replaces {a} and {c}; their bytes are credited.
        let before = memo.telemetry();
        let ac = key(&[a, c]);
        bound.batch_admit(&order, ac.clone(), rule_free(&ac), MS, permit());
        assert_eq!(zero_keys(), 2);
        let middle = memo.telemetry();
        assert_eq!(
            middle.batches.current + 2 * key_bytes(1),
            before.batches.current + key_bytes(2)
        );
        bound.batch_admit(&order, vec![a], rule_free(&[a]), MS, permit());
        assert_eq!(memo.telemetry(), middle);
        let before = middle;
        let abc = key(&[a, b, c]);
        bound.batch_admit(&order, abc.clone(), rule_free(&abc), MS, permit());
        let after = memo.telemetry();
        {
            let batches = bound.cache.batches.lock().unwrap();
            assert_eq!(batches.len(), 1);
            assert_eq!(batches[0].zero.len(), 1);
            assert_eq!(&*batches[0].zero[0].0, &abc[..]);
        }
        assert_eq!(
            after.batches.current + key_bytes(1) + key_bytes(2),
            before.batches.current + key_bytes(3)
        );
        assert_eq!(
            after.charged + key_bytes(1) + key_bytes(2),
            before.charged + key_bytes(3)
        );
        // Covered certificates are neither stored nor charged.
        let bc = key(&[b, c]);
        bound.batch_admit(&order, bc.clone(), rule_free(&bc), MS, permit());
        assert_eq!(memo.telemetry(), after);
        consistent(&after);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn a_full_budget_refuses_before_allocating_and_evicts_only_cheaper_rays() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        make_room(&bound, 0);
        let a = vec![case(1)];
        bound.batch_admit(
            &order,
            a.clone(),
            rule_free(&a),
            Duration::from_secs(1),
            permit(),
        );
        assert!(bound.cache.batches.lock().unwrap().is_empty());
        assert!(matches!(
            bound.admit_generic(&order, vec![rule(&sources, -1)].into(), MS, permit()),
            Rules::Local(_)
        ));
        assert!(bound.cache.generic.lock().unwrap().is_empty());
        let ray = *rule(&sources, -1).candidate.case.fixed();
        assert!(matches!(
            bound.admit(&order, ray, vec![rule(&sources, -1)].into(), MS, permit()),
            Rules::Local(_)
        ));
        let telemetry = memo.telemetry();
        assert_eq!(
            (
                telemetry.batches.refused,
                telemetry.generic.refused,
                telemetry.rays.refused
            ),
            (1, 1, 1)
        );
        assert_eq!(telemetry.batches.current + telemetry.generic.current, 0);

        // Room for exactly one ray, admitted cheaply.
        let payload = rule_bytes(&vec![rule(&sources, -1)], usize::MAX);
        make_room(&bound, payload);
        assert!(matches!(
            bound.admit(
                &order,
                ray,
                vec![rule(&sources, -1)].into(),
                Duration::from_nanos(1),
                permit()
            ),
            Rules::Shared(_)
        ));
        // A cheaper certificate cannot displace it; nothing is allocated.
        bound.batch_admit(&order, a.clone(), rule_free(&a), Duration::ZERO, permit());
        assert!(bound.cache.batches.lock().unwrap().is_empty());
        assert!(bound.find(&order, &ray).is_some());
        // An expensive certificate evicts the unborrowed... but this ray was
        // just borrowed and its hit is still alive: refuse.
        let borrowed = bound.find(&order, &ray).unwrap();
        bound.batch_admit(
            &order,
            a.clone(),
            rule_free(&a),
            Duration::from_secs(1),
            permit(),
        );
        assert!(bound.cache.batches.lock().unwrap().is_empty());
        drop(borrowed);
        // With every external Arc released it is evicted for the certificate.
        bound.batch_admit(
            &order,
            a.clone(),
            rule_free(&a),
            Duration::from_secs(1),
            permit(),
        );
        assert!(matches!(
            bound.batch_lookup(&order, &a),
            Some(BatchHit::NoRule)
        ));
        assert!(bound.find(&order, &ray).is_none());
        let telemetry = memo.telemetry();
        assert_eq!(telemetry.rays.evicted, 1);
        assert!(telemetry.charged <= telemetry.limit);
        consistent(&telemetry);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn limit_aware_rule_bytes_refuse_oversized_tails_and_charge_affine_charts() {
        let sources = Arc::new(setup());
        let mib = 1024 * 1024;
        let big = |bytes: usize| {
            let mut rule = rule(&sources, -1);
            let exponents = &mut rule.candidate.rhs[0].coefficient.numerator.exponents;
            exponents.reserve(bytes / size_of_val(&exponents[0]));
            rule
        };
        let index = |axis: usize| {
            let mut p = sources.rows()[0][0].coefficient.zero();
            let mut exponents = vec![0; p.nvars()];
            exponents[sources.index_variables()[axis]] = 1;
            p.append_monomial(Integer::from(1), &exponents);
            p
        };
        let affine_rule = || {
            let mut affine = rule(&sources, -1);
            affine.candidate.case = affine
                .candidate
                .case
                .intersect(&[index(1) - index(4)], sources.index_variables(), &sector())
                .unwrap()
                .unwrap();
            affine.candidate.target = affine.candidate.case.integral();
            affine
        };
        let affine = affine_rule();
        // Prefixes past the old 4 MiB early exit, then an oversized tail.
        let tail = vec![big(5 * mib), rule(&sources, -2), big(5 * mib)];
        let full = rule_bytes(&tail, usize::MAX);
        assert!(full >= 10 * mib && full < usize::MAX);
        assert_eq!(rule_bytes(&tail, MAX_ENTRY_BYTES), usize::MAX);
        // An affine case is charged its census on top of the rule's own
        // allocations, and still counts toward the limit.
        let chart = affine
            .candidate
            .case
            .affine()
            .unwrap()
            .native_payload_bytes()
            .unwrap();
        assert!(chart > 0);
        let plain = rule_bytes(&vec![rule(&sources, -1)], usize::MAX);
        let charted_one = rule_bytes(&vec![affine_rule()], usize::MAX);
        assert!(charted_one >= plain + chart);
        // A packed set is charged its buffers, template polynomial and
        // affine charts, far below the conservative charge of its rules
        // unpacked, and still counts toward the limit.
        let many = || (0..64).map(|_| rule(&sources, -1)).collect::<Vec<_>>();
        let unpacked = set_bytes(&many().into(), usize::MAX);
        assert_eq!(unpacked, rule_bytes(&many(), usize::MAX));
        let packed = RuleSet::pack(many());
        assert!(packed.is_packed());
        let packed_bytes = set_bytes(&packed, usize::MAX);
        assert!(packed_bytes < unpacked / 4, "{packed_bytes} {unpacked}");
        assert!(packed_bytes > 64 * size_of::<rustred::solver::Integral<9>>());
        assert_eq!(set_bytes(&packed, packed_bytes - 1), usize::MAX);
        let packed_affine = RuleSet::pack(vec![affine_rule()]);
        assert!(packed_affine.is_packed());
        assert!(
            set_bytes(&packed_affine, usize::MAX)
                >= set_bytes(&RuleSet::pack(vec![rule(&sources, -1)]), usize::MAX) + chart
        );
        let charted = vec![big(5 * mib), rule(&sources, -2), affine];
        let charted_bytes = rule_bytes(&charted, usize::MAX);
        assert!(charted_bytes > 5 * mib && charted_bytes < usize::MAX);
        assert_eq!(rule_bytes(&charted, 5 * mib), usize::MAX);
        let fits = vec![big(3 * mib), big(3 * mib)];
        let fits_bytes = rule_bytes(&fits, MAX_ENTRY_BYTES);
        assert!(fits_bytes > 6 * mib && fits_bytes <= MAX_ENTRY_BYTES);

        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let generic = IntegralOrder::new(
            [true, true, false, false, true, false, true, false, false],
            [false; 9],
        );
        assert!(matches!(
            bound.admit_generic(&order, tail.into(), MS, permit()),
            Rules::Local(_)
        ));
        // A generic domain with an affine case is retained and found again.
        assert!(matches!(
            bound.admit_generic(&order, charted.into(), MS, permit()),
            Rules::Shared(_)
        ));
        let ray = *rule(&sources, -1).candidate.case.fixed();
        assert!(matches!(
            bound.admit(
                &order,
                ray,
                vec![big(5 * mib), big(5 * mib)].into(),
                MS,
                permit()
            ),
            Rules::Local(_)
        ));
        assert!(matches!(
            bound.admit_generic(&generic, fits.into(), MS, permit()),
            Rules::Shared(_)
        ));
        let telemetry = memo.telemetry();
        assert_eq!((telemetry.generic.refused, telemetry.rays.refused), (1, 1));
        assert!(telemetry.generic.current >= fits_bytes + charted_bytes);
        assert_eq!(bound.find_generic(&generic).unwrap().len(), 2);
        let found = bound.find_generic(&order).unwrap();
        assert_eq!(found.len(), 3);
        assert!(found.plain().unwrap()[2].candidate.case.affine().is_some());

        // An oversized rule-bearing batch is refused before any table lock.
        let mut raw = ruled(&sources, case(2), case(1));
        raw.rules[0].rhs[0]
            .1
            .numerator
            .exponents
            .reserve(MAX_ENTRY_BYTES);
        bound.batch_admit(&order, key(&[case(2)]), raw, MS, permit());
        assert!(bound.cache.batches.lock().unwrap().is_empty());
        consistent(&memo.telemetry());

        // Portable large integers are unmeasurable and therefore refused.
        let large = Integer::from(i64::MAX).pow(4);
        assert!(matches!(large, Integer::Large(_)));
        #[cfg(feature = "native")]
        assert!(integer_bytes(&large) < usize::MAX);
        #[cfg(not(feature = "native"))]
        assert_eq!(integer_bytes(&large), usize::MAX);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn cooperative_limits_disable_binding_lookup_and_admission() {
        use symbolica::utils::resources::{ResourceBudget, ResourceLimits};
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let ray = *rule(&sources, -1).candidate.case.fixed();
        let a = vec![case(1)];
        bound.batch_admit(&order, a.clone(), rule_free(&a), MS, permit());
        assert!(matches!(
            bound.admit(&order, ray, vec![rule(&sources, -1)].into(), MS, permit()),
            Rules::Shared(_)
        ));
        assert!(matches!(
            bound.admit_generic(&order, vec![rule(&sources, -1)].into(), MS, permit()),
            Rules::Shared(_)
        ));
        let before = memo.telemetry();
        let budget = ResourceBudget::new(ResourceLimits {
            max_elapsed: Some(Duration::from_secs(3600)),
            ..Default::default()
        });
        // Permits minted outside the scope: admission still rechecks inside.
        let (batch_permit, ray_permit) = (permit(), permit());
        budget.run(|| {
            assert!(test_permit().is_none());
            assert!(memo.bind("fixture", None, &sources, &zero, 3).is_none());
            assert!(bound.batch_lookup(&order, &a).is_none());
            assert!(bound.find(&order, &ray).is_none());
            assert!(bound.find_generic(&order).is_none());
            let b = vec![case(2)];
            bound.batch_admit(&order, b.clone(), rule_free(&b), MS, batch_permit);
            let mut other = ray;
            other[0] = Some(-1);
            assert!(matches!(
                bound.admit(
                    &order,
                    other,
                    vec![rule(&sources, -1)].into(),
                    MS,
                    ray_permit
                ),
                Rules::Local(_)
            ));
        });
        assert_eq!(memo.telemetry(), before);
        assert!(bound.batch_lookup(&order, &a).is_some());
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn concurrent_binds_share_one_budget_and_poisoned_tables_miss() {
        let memo = Memo::default();
        let zero: Arc<[[bool; 9]]> = Arc::from([]);
        let order = IntegralOrder::new(sector(), [false; 9]);
        std::thread::scope(|scope| {
            for thread in 0..8i16 {
                let (memo, zero, order) = (&memo, &zero, &order);
                scope.spawn(move || {
                    // Every thread regenerates its own source.
                    let sources = Arc::new(setup());
                    let bound = memo.bind("fixture", None, &sources, zero, 3).unwrap();
                    for i in 0..16 {
                        let rank = thread * 16 + i + 1;
                        let k = vec![case(rank)];
                        bound.batch_admit(order, k.clone(), rule_free(&k), MS, permit());
                        let mut ray = *rule(&sources, -1).candidate.case.fixed();
                        ray[0] = Some(-rank);
                        bound.admit(order, ray, vec![rule(&sources, -1)].into(), MS, permit());
                    }
                });
            }
        });
        let sources = Arc::new(setup());
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        for rank in 1..=128 {
            assert!(bound.batch_lookup(&order, &[case(rank)]).is_some());
            let mut ray = *rule(&sources, -1).candidate.case.fixed();
            ray[0] = Some(-rank);
            assert!(bound.find(&order, &ray).is_some());
        }
        let telemetry = memo.telemetry();
        assert_eq!(
            (telemetry.batches.admitted, telemetry.rays.admitted),
            (128, 128)
        );
        assert!(telemetry.charged <= telemetry.limit);
        consistent(&telemetry);

        // A panic while holding a table abandons it: lookups miss, and
        // admissions stay local without charging.
        let cache = bound.cache;
        let poison = |lock: &dyn Fn()| {
            let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(lock));
        };
        poison(&|| {
            let _held = cache.batches.lock().unwrap();
            panic!("poison the batch table");
        });
        let before = memo.telemetry();
        assert!(bound.batch_lookup(&order, &[case(1)]).is_none());
        let fresh = vec![case(200)];
        bound.batch_admit(&order, fresh.clone(), rule_free(&fresh), MS, permit());
        assert_eq!(memo.telemetry().charged, before.charged);
        poison(&|| {
            let _held = cache.generic.lock().unwrap();
            panic!("poison the generic table");
        });
        assert!(matches!(
            bound.admit_generic(&order, vec![rule(&sources, -1)].into(), MS, permit()),
            Rules::Local(_)
        ));
        assert!(bound.find_generic(&order).is_none());
        poison(&|| {
            let _held = cache.entries.lock().unwrap();
            panic!("poison the ray table");
        });
        let ray = *rule(&sources, -1).candidate.case.fixed();
        assert!(bound.find(&order, &ray).is_none());
        assert!(matches!(
            bound.admit(&order, ray, vec![rule(&sources, -1)].into(), MS, permit()),
            Rules::Local(_)
        ));
        assert_eq!(memo.telemetry().charged, before.charged);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn sources_are_charged_before_publication_and_failed_binds_publish_nothing() {
        let sources = Arc::new(setup());
        let zero: Arc<[[bool; 9]]> = Arc::from([]);
        let bytes = source_bytes("fixture", None, &sources, &zero);
        let order = IntegralOrder::new(sector(), [false; 9]);
        // A refused source charge publishes nothing and the memo stays eligible.
        let memo = Memo::default();
        memo.budget.limit.store(bytes - 1, Ordering::Relaxed);
        assert!(memo.bind("fixture", None, &sources, &zero, 3).is_none());
        assert!(memo.cache.get().is_none());
        let telemetry = memo.telemetry();
        assert_eq!((telemetry.charged, telemetry.source.refused), (0, 1));
        // Room for the source and one byte. The winner pauses after charging
        // and before publishing while a second binder races it.
        memo.budget.limit.store(bytes + 1, Ordering::Relaxed);
        let (charged, charged_rx) = std::sync::mpsc::channel();
        let (go, go_rx) = std::sync::mpsc::channel::<()>();
        let go_rx = Mutex::new(go_rx);
        *memo.before_publish.lock().unwrap() = Some(Box::new(move || {
            charged.send(()).unwrap();
            go_rx.lock().unwrap().recv().unwrap();
        }));
        std::thread::scope(|scope| {
            let (memo, zero, order) = (&memo, &zero, &order);
            let first = scope.spawn(move || {
                let sources = Arc::new(setup());
                memo.bind("fixture", None, &sources, zero, 3).is_some()
            });
            charged_rx.recv().unwrap();
            assert_eq!(memo.telemetry().source.current, bytes);
            assert!(memo.cache.get().is_none());
            let second = scope.spawn(move || {
                let sources = Arc::new(setup());
                let bound = memo.bind("fixture", None, &sources, zero, 3).unwrap();
                // Any visible handle already sees the charged source.
                assert_eq!(memo.telemetry().source.current, bytes);
                let a = vec![case(1)];
                bound.batch_admit(order, a.clone(), rule_free(&a), MS, permit());
                bound.batch_lookup(order, &a).is_some()
            });
            std::thread::sleep(Duration::from_millis(50));
            go.send(()).unwrap();
            assert!(first.join().unwrap());
            // One byte of room: the racing admission is refused.
            assert!(!second.join().unwrap());
        });
        let telemetry = memo.telemetry();
        assert_eq!(telemetry.source.current, bytes);
        assert_eq!(telemetry.batches.current, 0);
        assert!(telemetry.peak <= telemetry.limit);
        consistent(&telemetry);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn the_per_entry_limit_covers_payload_key_and_container_growth() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let key_bytes = |n: usize| ALLOCATION_BYTES + n * size_of::<[i16; 9]>();
        // A rule-bearing payload of exactly `target` bytes.
        let sized = |target: usize| {
            let mut raw = ruled(&sources, case(2), case(1));
            let base = raw_batch_bytes(&raw, usize::MAX);
            let exponents = &mut raw.rules[0].rhs[0].1.numerator.exponents;
            let step = size_of_val(&exponents[0]);
            assert_eq!((target - base) % step, 0);
            let additional = exponents.capacity() - exponents.len() + (target - base) / step;
            exponents.reserve_exact(additional);
            assert_eq!(raw_batch_bytes(&raw, usize::MAX), target);
            raw
        };
        let no_bucket = || bound.cache.batches.lock().unwrap().is_empty();
        // (a) A payload of exactly the limit plus its key is refused before
        // boxing the key or wrapping the payload in an Arc.
        bound.batch_admit(&order, vec![case(2)], sized(MAX_ENTRY_BYTES), MS, permit());
        assert!(no_bucket());
        assert_eq!((memo.batch_key_boxes(), memo.batch_payload_arcs()), (0, 0));
        // (b) A rule-free certificate whose key alone exceeds the limit.
        let count = MAX_ENTRY_BYTES / size_of::<[i16; 9]>() + 1;
        let large = key(&(0..count)
            .map(|i| {
                let mut c = case(1);
                c[0] = -((i % 64) as i16);
                c[2] = -((i / 64 % 64) as i16);
                c[3] = -((i / 4096 % 64) as i16);
                c[5] = -((i / 262_144) as i16);
                c
            })
            .collect::<Vec<_>>());
        assert_eq!(large.len(), count);
        assert!(key_bytes(count) > MAX_ENTRY_BYTES);
        let large_raw = rule_free(&large);
        bound.batch_admit(&order, large.clone(), large_raw, MS, permit());
        assert!(no_bucket());
        assert_eq!((memo.batch_key_boxes(), memo.batch_payload_arcs()), (0, 0));
        // (c) Rule-free key fits the per-entry limit alone, but new-bucket slot
        // growth pushes the full charge over 8 MiB. Move the original vector
        // with reserved spare capacity directly (no clone) so boxing before
        // the full check would shrink it and increment `batch_key_boxes`.
        let zero_slots =
            4 * size_of::<SectorBatches<9>>() + 4 * size_of::<(Box<[[i16; 9]]>, usize)>();
        let near_count = (MAX_ENTRY_BYTES - ALLOCATION_BYTES) / size_of::<[i16; 9]>();
        let mut near = large[..near_count].to_vec();
        near.reserve_exact(1);
        assert_eq!(near.len(), near_count);
        assert!(near.capacity() > near.len());
        assert!(key_bytes(near.len()) <= MAX_ENTRY_BYTES);
        assert!(key_bytes(near.len()) + zero_slots > MAX_ENTRY_BYTES);
        let near_raw = rule_free(&near);
        bound.batch_admit(&order, near, near_raw, MS, permit());
        assert!(no_bucket());
        assert_eq!((memo.batch_key_boxes(), memo.batch_payload_arcs()), (0, 0));
        // (d) Ruled payload and key fit; only the new bucket's slots exceed it.
        // Refused before boxing the key or wrapping the payload in an Arc.
        let slots = 4 * size_of::<SectorBatches<9>>()
            + 4 * size_of::<(Box<[[i16; 9]]>, Arc<RawBatch<9>>)>();
        let payload = MAX_ENTRY_BYTES - key_bytes(1) - slots / 2;
        assert!(key_bytes(1) + payload <= MAX_ENTRY_BYTES);
        assert!(key_bytes(1) + payload + slots > MAX_ENTRY_BYTES);
        bound.batch_admit(&order, vec![case(2)], sized(payload), MS, permit());
        assert!(no_bucket());
        assert_eq!((memo.batch_key_boxes(), memo.batch_payload_arcs()), (0, 0));
        let telemetry = memo.telemetry();
        assert_eq!(
            (telemetry.batches.refused, telemetry.batches.current),
            (4, 0)
        );
        // With a bucket whose slots already exist, the same ruled entry fits.
        bound.batch_admit(
            &order,
            vec![case(3)],
            ruled(&sources, case(3), case(1)),
            MS,
            permit(),
        );
        assert_eq!((memo.batch_key_boxes(), memo.batch_payload_arcs()), (1, 1));
        bound.batch_admit(&order, vec![case(2)], sized(payload), MS, permit());
        assert_eq!((memo.batch_key_boxes(), memo.batch_payload_arcs()), (2, 2));
        // And a small rule-free entry boxes its key without creating an Arc.
        let small = vec![case(4)];
        let small_raw = rule_free(&small);
        bound.batch_admit(&order, small, small_raw, MS, permit());
        assert_eq!((memo.batch_key_boxes(), memo.batch_payload_arcs()), (3, 2));
        assert!(matches!(
            bound.batch_lookup(&order, &[case(2)]),
            Some(BatchHit::Exact(_))
        ));
        consistent(&memo.telemetry());
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn a_full_ray_table_evicts_one_cheaper_slot_or_stays_unchanged() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let ray = |i: usize| {
            let mut ray = *rule(&sources, -1).candidate.case.fixed();
            ray[0] = Some(-((i % 128) as i16));
            ray[2] = Some(-((i / 128) as i16));
            ray
        };
        let offer = |i: usize, effort: Duration| {
            bound.admit(
                &order,
                ray(i),
                vec![rule(&sources, -1)].into(),
                effort,
                permit(),
            )
        };
        // Fill every slot with cheap rays and drop their originating handles.
        for i in 0..MAX_ENTRIES {
            assert!(matches!(
                offer(i, Duration::from_nanos(1)),
                Rules::Shared(_)
            ));
        }
        let occupied = || bound.cache.entries.lock().unwrap().items.len();
        assert_eq!(occupied(), MAX_ENTRIES);
        let before = memo.telemetry();
        assert!(before.charged < before.limit / 2);
        // No strictly cheaper victim: the full table is unchanged.
        assert!(matches!(
            offer(MAX_ENTRIES, Duration::ZERO),
            Rules::Local(_)
        ));
        // Every cheaper ray borrowed and still held: unchanged as well.
        let held = (0..MAX_ENTRIES)
            .map(|i| bound.find(&order, &ray(i)).unwrap())
            .collect::<Vec<_>>();
        assert!(matches!(
            offer(MAX_ENTRIES, Duration::from_secs(10)),
            Rules::Local(_)
        ));
        assert_eq!(occupied(), MAX_ENTRIES);
        assert_eq!(memo.telemetry().rays.evicted, 0);
        drop(held);
        // Slot pressure evicts one strictly cheaper, released ray.
        assert!(matches!(
            offer(MAX_ENTRIES, Duration::from_secs(10)),
            Rules::Shared(_)
        ));
        assert_eq!(occupied(), MAX_ENTRIES);
        assert!(bound.find(&order, &ray(MAX_ENTRIES)).is_some());
        let telemetry = memo.telemetry();
        assert_eq!(telemetry.rays.evicted, 1);
        assert_eq!(telemetry.charged, before.charged);
        consistent(&telemetry);
    }

    #[test]
    #[cfg_attr(windows, ignore = "native session replay is disabled on Windows")]
    fn replacing_contained_certificates_needs_no_growth_when_the_result_fits() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let [a, b, c, d] = std::array::from_fn(|i| case(i as i16 + 1));
        for single in [a, b, c, d] {
            bound.batch_admit(&order, vec![single], rule_free(&[single]), MS, permit());
        }
        {
            let batches = bound.cache.batches.lock().unwrap();
            assert_eq!((batches[0].zero.len(), batches[0].zero.capacity()), (4, 4));
        }
        // A full budget: the union of two singletons replaces both and fits
        // the existing four slots.
        let before = memo.telemetry();
        memo.budget.limit.store(before.charged, Ordering::Relaxed);
        let ab = key(&[a, b]);
        bound.batch_admit(&order, ab.clone(), rule_free(&ab), MS, permit());
        assert_eq!(bound.cache.batches.lock().unwrap()[0].zero.len(), 3);
        assert!(matches!(
            bound.batch_lookup(&order, &ab),
            Some(BatchHit::NoRule)
        ));
        let key_bytes = |n: usize| ALLOCATION_BYTES + n * size_of::<[i16; 9]>();
        let after = memo.telemetry();
        assert_eq!(
            after.charged + 2 * key_bytes(1),
            before.charged + key_bytes(2)
        );
        consistent(&after);
    }

    #[test]
    fn cloned_context_keeps_cancellation_but_cannot_extend_native_memo_lifetime() {
        fn unwind_safe<T: std::panic::UnwindSafe + std::panic::RefUnwindSafe>() {}
        unwind_safe::<crate::CancellationToken>();
        fn ref_unwind_safe<T: std::panic::RefUnwindSafe>() {}
        ref_unwind_safe::<Memo>();
        let memo = Arc::new(Memo::default());
        let original = crate::RunContext::default();
        let attached = original.with_native_ray_memo(&memo).clone();
        assert!(original.native_ray_memo().is_none());
        assert!(Arc::ptr_eq(&attached.native_ray_memo().unwrap(), &memo));
        original.cancellation.cancel();
        assert!(attached.cancellation.is_cancelled());
        drop(memo);
        assert!(attached.native_ray_memo().is_none());
    }

    #[cfg(windows)]
    #[test]
    fn windows_disables_native_memo_binding_and_permits() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        assert!(memo.bind("fixture", None, &sources, &zero, 3).is_none());
        assert!(test_permit().is_none());
    }
}
