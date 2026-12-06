//! Exact native search outcomes shared by the solves of one reduction session.
//!
//! One bound native source (family fingerprint, epsilon sample, regenerated
//! source rows, zero census and search depth) owns two tables:
//!
//! * successful fixed-ray rule vectors (`find` / `admit`);
//! * four-line generic numerator domains (`find_generic` / `admit_generic`);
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
//! and every admission requires a `ProbePermit` minted only by closed solver wrappers.

use rustred::algebra::CoefficientPolynomial;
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
pub(crate) const MAX_SESSION_BYTES: usize = 256 * 1024 * 1024;
/// Largest single retained artifact: one ray vector, one generic domain as well as
/// container slots for it. Larger results stay local to their solve.
const MAX_ENTRY_BYTES: usize = 8 * 1024 * 1024;
const MAX_SOURCE_BYTES: usize = 1024 * 1024;
/// Bounds the linear ray scans. Ray slots are allocated lazily.
const MAX_ENTRIES: usize = 16_384;
/// RustRed's diagnostic replacement of the seeded modular probe point.
const PROBE_OVERRIDE: &str = "RUSTRED_PROBE_POINT";

const SOURCE: usize = 0;
const RAYS: usize = 1;
const GENERIC: usize = 2;

// The session may meet different families, epsilon samples, or target-dependent
// zero censuses. Only its first admitted native source owns the shared tables.
// Solve-local banks remain available to every other source.
pub(crate) struct Memo {
    cache: OnceLock<Box<dyn Any + Send + Sync>>,
    /// Serializes first-time publication only; bound lookups never take it.
    init: Mutex<()>,
    budget: Budget,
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
    evicted: AtomicUsize,
}

struct Budget {
    limit: AtomicUsize,
    charged: AtomicUsize,
    peak: AtomicUsize,
    kinds: [Kind; 3],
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
}

impl Budget {
    fn new(limit: usize) -> Self {
        Self {
            limit: AtomicUsize::new(limit),
            charged: AtomicUsize::new(0),
            peak: AtomicUsize::new(0),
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
    rules: Arc<Vec<SectorRule<N>>>,
    borrowed: bool,
}

struct GenericEntry<const N: usize> {
    order: IntegralOrder<N>,
    rules: Arc<Vec<SectorRule<N>>>,
}

pub(super) enum Rules<const N: usize> {
    Local(Vec<SectorRule<N>>),
    Shared(Arc<Vec<SectorRule<N>>>),
}

impl<const N: usize> Rules<N> {
    pub(super) fn as_slice(&self) -> &[SectorRule<N>] {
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

#[cfg(test)]
thread_local! {
    /// Test-only switch comparing every output with the session tables off.
    pub(crate) static DISABLED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

impl Memo {
    #[cfg(test)]
    pub(crate) fn telemetry(&self) -> Telemetry {
        self.budget.telemetry()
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
    ) -> Option<Arc<Vec<SectorRule<N>>>> {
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
        rules: Vec<SectorRule<N>>,
        elapsed: Duration,
        _permit: ProbePermit,
    ) -> Rules<N> {
        if rules.is_empty() || !replay_permitted() {
            return Rules::Local(rules);
        }
        let bytes = rule_bytes(&rules, MAX_ENTRY_BYTES);
        if bytes > MAX_ENTRY_BYTES {
            self.budget.count(RAYS, |k| &k.refused);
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
    ) -> Option<Arc<Vec<SectorRule<N>>>> {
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
        rules: Vec<SectorRule<N>>,
        elapsed: Duration,
        _permit: ProbePermit,
    ) -> Rules<N> {
        if !replay_permitted() {
            return Rules::Local(rules);
        }
        let bytes = rule_bytes(&rules, MAX_ENTRY_BYTES);
        if bytes > MAX_ENTRY_BYTES {
            self.budget.count(GENERIC, |k| &k.refused);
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
/// Affine charts own private allocations that cannot be measured here, so
/// a vector containing one is never retained.
fn rule_bytes<const N: usize>(rules: &Vec<SectorRule<N>>, limit: usize) -> usize {
    let mut bytes = 64usize.saturating_add(vec_bytes(rules));
    for rule in rules {
        let candidate = &rule.candidate;
        if candidate.case.affine().is_some() {
            return usize::MAX;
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
            telemetry.source.current + telemetry.rays.current + telemetry.generic.current,
            "{telemetry:?}"
        );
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
            bound.admit(&order, first_ray, vec![oversized], small_effort, permit()),
            Rules::Local(_)
        ));
        assert!(matches!(
            bound.admit(&order, first_ray, vec![], small_effort, permit()),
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
            vec![rule(&sources, -1)],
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
            bound.admit(&order, second_ray, ordering_more(), big_effort, permit()),
            Rules::Local(_)
        ));
        drop(first);
        drop(hit);
        assert!(matches!(
            bound.admit(&order, second_ray, ordering_more(), big_effort, permit()),
            Rules::Local(_)
        ));
        drop(concurrent_hit);
        assert!(matches!(
            bound.admit(&order, second_ray, ordering_more(), big_effort, permit()),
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
                    single(),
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
            bound.admit(&order, ray(-2), larger, Duration::from_millis(10), permit()),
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
                rules(count),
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
        assert_eq!(origin[0].as_slice().len(), 1);
        let entries = bound.cache.entries.lock().unwrap();
        assert_eq!(entries.items.len(), 1);
        assert_eq!(entries.items[0].rules.len(), 4);
    }

    #[test]
    fn limit_aware_rule_bytes_refuse_oversized_tails_and_affine_charts() {
        let sources = Arc::new(setup());
        let mib = 1024 * 1024;
        let big = |bytes: usize| {
            let mut rule = rule(&sources, -1);
            let exponents = &mut rule.candidate.rhs[0].coefficient.numerator.exponents;
            exponents.reserve(bytes / size_of_val(&exponents[0]));
            rule
        };
        let mut affine = rule(&sources, -1);
        let index = |axis: usize| {
            let mut p = sources.rows()[0][0].coefficient.zero();
            let mut exponents = vec![0; p.nvars()];
            exponents[sources.index_variables()[axis]] = 1;
            p.append_monomial(Integer::from(1), &exponents);
            p
        };
        affine.candidate.case = affine
            .candidate
            .case
            .intersect(&[index(1) - index(4)], sources.index_variables(), &sector())
            .unwrap()
            .unwrap();
        affine.candidate.target = affine.candidate.case.integral();
        // Prefixes past the old 4 MiB early exit, then an oversized tail.
        let tail = vec![big(5 * mib), rule(&sources, -2), big(5 * mib)];
        let full = rule_bytes(&tail, usize::MAX);
        assert!(full >= 10 * mib && full < usize::MAX);
        assert_eq!(rule_bytes(&tail, MAX_ENTRY_BYTES), usize::MAX);
        // ... or a private affine chart after a measured prefix.
        let charted = vec![big(5 * mib), rule(&sources, -2), affine];
        assert_eq!(rule_bytes(&charted, usize::MAX), usize::MAX);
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
            bound.admit_generic(&order, tail, MS, permit()),
            Rules::Local(_)
        ));
        assert!(matches!(
            bound.admit_generic(&order, charted, MS, permit()),
            Rules::Local(_)
        ));
        let ray = *rule(&sources, -1).candidate.case.fixed();
        assert!(matches!(
            bound.admit(&order, ray, vec![big(5 * mib), big(5 * mib)], MS, permit()),
            Rules::Local(_)
        ));
        assert!(matches!(
            bound.admit_generic(&generic, fits, MS, permit()),
            Rules::Shared(_)
        ));
        let telemetry = memo.telemetry();
        assert_eq!((telemetry.generic.refused, telemetry.rays.refused), (2, 1));
        assert!(telemetry.generic.current >= fits_bytes);
        assert_eq!(bound.find_generic(&generic).unwrap().len(), 2);
        assert!(bound.find_generic(&order).is_none());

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
        assert!(matches!(
            bound.admit(&order, ray, vec![rule(&sources, -1)], MS, permit()),
            Rules::Shared(_)
        ));
        assert!(matches!(
            bound.admit_generic(&order, vec![rule(&sources, -1)], MS, permit()),
            Rules::Shared(_)
        ));
        let before = memo.telemetry();
        let budget = ResourceBudget::new(ResourceLimits {
            max_elapsed: Some(Duration::from_secs(3600)),
            ..Default::default()
        });
        // Permits minted outside the scope: admission still rechecks inside.
        let ray_permit = permit();
        budget.run(|| {
            assert!(test_permit().is_none());
            assert!(memo.bind("fixture", None, &sources, &zero, 3).is_none());
            assert!(bound.find(&order, &ray).is_none());
            assert!(bound.find_generic(&order).is_none());
            let mut other = ray;
            other[0] = Some(-1);
            assert!(matches!(
                bound.admit(&order, other, vec![rule(&sources, -1)], MS, ray_permit),
                Rules::Local(_)
            ));
        });
        assert_eq!(memo.telemetry(), before);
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
                        let mut ray = *rule(&sources, -1).candidate.case.fixed();
                        ray[0] = Some(-rank);
                        bound.admit(order, ray, vec![rule(&sources, -1)], MS, permit());
                    }
                });
            }
        });
        let sources = Arc::new(setup());
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        for rank in 1..=128 {
            let mut ray = *rule(&sources, -1).candidate.case.fixed();
            ray[0] = Some(-rank);
            assert!(bound.find(&order, &ray).is_some());
        }
        let telemetry = memo.telemetry();
        assert!(telemetry.charged <= telemetry.limit);
        consistent(&telemetry);

        // A panic while holding a table abandons it: lookups miss, and
        // admissions stay local without charging.
        let cache = bound.cache;
        let before = memo.telemetry();
        let poison = |lock: &dyn Fn()| {
            let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(lock));
        };
        poison(&|| {
            let _held = cache.generic.lock().unwrap();
            panic!("poison the generic table");
        });
        assert!(matches!(
            bound.admit_generic(&order, vec![rule(&sources, -1)], MS, permit()),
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
            bound.admit(&order, ray, vec![rule(&sources, -1)], MS, permit()),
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
                matches!(
                    bound.admit_generic(order, vec![rule(&sources, -1)], MS, permit()),
                    Rules::Shared(_)
                )
            });
            std::thread::sleep(Duration::from_millis(50));
            go.send(()).unwrap();
            assert!(first.join().unwrap());
            // One byte of room: the racing admission is refused.
            assert!(!second.join().unwrap());
        });
        let telemetry = memo.telemetry();
        assert_eq!(telemetry.source.current, bytes);
        assert_eq!(telemetry.generic.current, 0);
        assert!(telemetry.peak <= telemetry.limit);
        consistent(&telemetry);
    }

    #[test]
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
            bound.admit(&order, ray(i), vec![rule(&sources, -1)], effort, permit())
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
