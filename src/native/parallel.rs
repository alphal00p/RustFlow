//! Work sharing for native searches on threads that would otherwise idle.
//!
//! A native search keeps its sector solvers and banks on its own stack, and
//! only its independent leaf searches (denominator rays, sector batches) are
//! shared. A [`Board`] is scoped to one fit. Leaf work is offered to:
//! - sample workers blocked on a shared graph search or its build permit,
//!   which help instead of sleeping ([`Board::lock_helping`]); and
//! - idle workers of the fit's sample pool, through at most one queued helper
//!   job per pool thread.
//!
//! No thread waits for a helper that has not started: the searching thread
//! claims items itself until none remain, then closes the share and waits only
//! for helpers already running an item. A helper waits only for work that is
//! already running on another thread: the share's own claim lock, the
//! running helpers of a share its item offers (below), or a search started
//! ahead ([`Ahead::take`]) that another thread is running. So a busy or
//! blocked worker cannot stall a search, and a worker holding a search lock
//! never runs an unrelated sample (unlike a Rayon join inside the sample
//! pool, which may steal one). Every such wait also ends on cancellation.
//!
//! Leaf work must not itself use Rayon or take locks a sample may hold. Each
//! item runs under the searching thread's captured cooperative budgets, and
//! results are returned in item order, so the merge is deterministic.
//!
//! A helper may decline an item it claimed ([`Workers::map_declining`]):
//! the item goes back to the share unclaimed, for a later helper or the
//! owner, and the helper stops draining that share. The share then offers
//! no work to helpers for [`DECLINE_PAUSE`], so that helpers that would
//! decline for the same reason (the fit's governor has no room now) neither
//! sweep its items one after another nor spin on it; its owner still claims
//! every item it reaches, and runs the declined items no thread claimed
//! again before it closed the share.
//!
//! An item may offer independent parts of its own work to the same board:
//! every item runs with RustRed's [`rustred::solver::InnerMap`] installed,
//! through which an exact lift reduces its block's rows ahead (lanes that
//! wait only for each other's decisions) and finishes its targets. Such a
//! nested share follows the same rules: its owner claims its parts until
//! none remain and waits only for helpers already running one, and parts run
//! with no map installed, so they offer nothing further.
//!
//! Every clone and drop of a Symbolica polynomial writes the reference count
//! of its shared context, so helpers searching with the owner's solver move
//! one cache line between all of their cores. A helper therefore searches
//! with its own copy of the read-only inputs ([`Workers::with_copy`]): a slot
//! of copies is held by one thread at a time and kept for the fit, so a copy
//! is built once per slot and family, not once per search.
use std::any::Any;
use std::collections::VecDeque;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, TryLockError, Weak};
use std::time::{Duration, Instant};
use symbolica::utils::resources::ResourceBudget;

/// How long a blocked worker sleeps between looking for shared work and
/// retrying its lock when no work is offered.
const IDLE_POLL: Duration = Duration::from_millis(20);

/// How long a share offers no work to helpers after one of them declined an
/// item ([`Workers::map_declining`]): a helper declines when a resource the
/// item needs has no room now, which is as likely for the next helper.
const DECLINE_PAUSE: Duration = IDLE_POLL;

/// Nanoseconds since this process first asked, never zero.
fn clock() -> u64 {
    static EPOCH: std::sync::OnceLock<Instant> = std::sync::OnceLock::new();
    u64::try_from(EPOCH.get_or_init(Instant::now).elapsed().as_nanos())
        .unwrap_or(u64::MAX)
        .max(1)
}

fn poisoned() -> crate::Error {
    crate::Error::Reduction("a lock shared with helping workers was poisoned".into())
}

/// Copies a slot keeps, most recently used first.
const SLOT_COPIES: usize = 8;

/// Helper-held copies, by key, most recently used first.
type CopySlot = VecDeque<([u8; 32], Arc<dyn Any + Send + Sync>)>;

/// Runs item `index`; `false` if a helper declined it (it then neither ran
/// nor holds a result, see [`Share::drain`]).
type Job<'a> = dyn Fn(usize) -> bool + Sync + 'a;

/// The per-item closure of a share that owns its inputs ([`Ahead`]).
type OwnedJob = dyn Fn(usize) -> bool + Send + Sync;

#[derive(Default)]
struct State {
    closed: bool,
    active: usize,
}

/// One parallel map, owned by the searching thread.
struct Share {
    /// The searching thread's per-item closure with its lifetime erased.
    ///
    /// SAFETY: only dereferenced by a thread registered in `state.active`
    /// while `state.closed` was false. The owner closes the share and waits
    /// until `active` is zero before the closure's borrows end, on every path
    /// including unwinding ([`Close`]). An owned job ([`Ahead`]) borrows
    /// nothing and lives in `owned` as long as the share.
    job: *const Job<'static>,
    owned: Option<Arc<OwnedJob>>,
    len: usize,
    next: AtomicUsize,
    /// Items started by some thread. Helpers claim in item order; the owner
    /// of an [`Ahead`] may claim a later item first.
    claimed: Box<[std::sync::atomic::AtomicBool]>,
    /// Work wanted later ([`Ahead`]): helpers take it only when no share
    /// with an owner waiting on it has work.
    background: bool,
    /// A withdrawn background share starts no further item.
    withdrawn: std::sync::atomic::AtomicBool,
    /// Until when ([`clock`]) helpers take no item, after one declined an
    /// item; zero if none did.
    paused_until: AtomicU64,
    /// Threads other than the owner allowed to run items concurrently.
    helpers: usize,
    state: Mutex<State>,
    idle: Condvar,
    budget: ResourceBudget,
}

// SAFETY: `job` is `Sync` and is only shared under the protocol above.
unsafe impl Send for Share {}
unsafe impl Sync for Share {}

impl Share {
    /// Whether it has items no thread claimed that a helper may take now
    /// (none while paused after a decline).
    fn has_work(&self) -> bool {
        self.next.load(Ordering::Relaxed) < self.len && !self.paused()
    }

    fn paused(&self) -> bool {
        let until = self.paused_until.load(Ordering::Relaxed);
        until != 0 && clock() < until
    }

    /// Claim items until none remain, until `stop` holds between two items
    /// (a cancelled helper finishes its current item, then leaves; the
    /// owner claims what it leaves), or until a helper declines one. A
    /// declined item is left unclaimed, the claims are rewound to it (a
    /// later helper or the owner claims it, and skips the items claimed
    /// since), the share is paused for helpers ([`DECLINE_PAUSE`]) and this
    /// thread stops draining it: Review E7 M1, where every lane helper the
    /// fit's governor refused swept every remaining eigenspace back to the
    /// evaluating thread in microseconds. Returns whether an item ran.
    fn drain(&self, job: &Job<'_>, stop: &dyn Fn() -> bool) -> bool {
        let mut ran = false;
        loop {
            if stop() {
                return ran;
            }
            let index = self.next.fetch_add(1, Ordering::Relaxed);
            if index >= self.len {
                return ran;
            }
            if self.claimed[index].swap(true, Ordering::AcqRel) {
                continue;
            }
            if !job(index) {
                self.claimed[index].store(false, Ordering::Release);
                self.next.fetch_min(index, Ordering::AcqRel);
                self.paused_until.store(
                    clock().saturating_add(u64::try_from(DECLINE_PAUSE.as_nanos()).unwrap_or(u64::MAX)),
                    Ordering::Relaxed,
                );
                #[cfg(test)]
                tests::DECLINED.with(|declined| declined.set(declined.get() + 1));
                return ran;
            }
            ran = true;
        }
    }

    /// Run items as a helper if the share is still open and admits one more,
    /// until `stop` holds between two items or this thread declines one.
    /// `None` if it did not join; otherwise whether an item ran.
    fn help(&self, stop: &dyn Fn() -> bool) -> Option<bool> {
        {
            let Ok(mut state) = self.state.lock() else {
                return None;
            };
            if state.closed || state.active >= self.helpers || !self.has_work() {
                return None;
            }
            state.active += 1;
        }
        struct Leave<'a>(&'a Share);
        impl Drop for Leave<'_> {
            fn drop(&mut self) {
                let mut state = match self.0.state.lock() {
                    Ok(state) => state,
                    Err(poisoned) => poisoned.into_inner(),
                };
                state.active -= 1;
                if state.active == 0 {
                    self.0.idle.notify_all();
                }
            }
        }
        let _leave = Leave(self);
        #[cfg(test)]
        tests::HELPED.with(|helped| helped.set(helped.get() + 1));
        // SAFETY: registered as active while open; see `Share::job`.
        let job = unsafe { &*self.job };
        let stop = || stop() || self.withdrawn.load(Ordering::Relaxed);
        Some(self.budget.run_captured(|| self.drain(job, &stop)))
    }
}

/// Closes a share and waits for its running helpers, also when unwinding.
struct Close<'a> {
    share: &'a Arc<Share>,
    board: &'a Board,
}

impl Drop for Close<'_> {
    fn drop(&mut self) {
        let mut state = match self.share.state.lock() {
            Ok(state) => state,
            Err(poisoned) => poisoned.into_inner(),
        };
        state.closed = true;
        while state.active > 0 {
            state = match self.share.idle.wait(state) {
                Ok(state) => state,
                Err(poisoned) => poisoned.into_inner(),
            };
        }
        drop(state);
        self.board.withdraw(self.share);
    }
}

/// Fit-scoped offers of native leaf work.
#[derive(Default)]
pub(crate) struct Board {
    open: Mutex<Vec<Arc<Share>>>,
    posted: Condvar,
    pool: Mutex<Option<Weak<rayon::ThreadPool>>>,
    /// Helper jobs queued on the pool that have not started yet.
    queued: Arc<AtomicUsize>,
    /// Slots of helper-held copies not held by any thread.
    copies: Mutex<Vec<CopySlot>>,
    /// Shares joined by helpers, for tests.
    #[cfg(test)]
    pub(crate) helped: AtomicUsize,
    /// Helper-held copies built, for tests.
    #[cfg(test)]
    pub(crate) copies_built: AtomicUsize,
}

impl Board {
    /// Let idle workers of `pool` help. The board holds no strong reference.
    pub(crate) fn attach_pool(&self, pool: &Arc<rayon::ThreadPool>) {
        if let Ok(mut slot) = self.pool.lock() {
            *slot = Some(Arc::downgrade(pool));
        }
    }

    fn withdraw(&self, share: &Arc<Share>) {
        if let Ok(mut open) = self.open.lock() {
            open.retain(|s| !Arc::ptr_eq(s, share));
        }
    }

    /// Run items of any open share until `stop` holds between two items.
    /// Returns whether any item ran.
    fn help_any(&self, stop: &dyn Fn() -> bool) -> bool {
        let mut ran = false;
        loop {
            if stop() {
                return ran;
            }
            // Work an owner is waiting on comes before work wanted later.
            let share = match self.open.lock() {
                Ok(open) => open
                    .iter()
                    .filter(|s| s.has_work())
                    .min_by_key(|s| s.background)
                    .cloned(),
                Err(_) => None,
            };
            match share.map(|share| share.help(stop)) {
                Some(Some(true)) => {
                    #[cfg(test)]
                    self.helped.fetch_add(1, Ordering::Relaxed);
                    ran = true;
                }
                // Declined before any item ran (the share is paused now),
                // or its items were claimed meanwhile: look again.
                Some(Some(false)) => {}
                _ => return ran,
            }
        }
    }

    /// Run offered leaf work on an idle sample worker that holds no lock or
    /// state of its own. Returns whether any item ran.
    pub(crate) fn help_idle(&self) -> bool {
        self.help_any(&|| false)
    }

    /// Help with offered work, or sleep briefly if none is offered. A
    /// cancelled waiter stops helping after its current item.
    fn help_or_wait(&self, cancellation: &crate::CancellationToken) {
        if self.help_any(&|| cancellation.is_cancelled()) {
            return;
        }
        if let Ok(open) = self.open.lock()
            && !open.iter().any(|s| s.has_work())
        {
            let _ = self.posted.wait_timeout(open, IDLE_POLL);
        }
    }

    /// Acquire `mutex`, helping with offered work while it is held elsewhere.
    /// A cancelled waiter returns [`crate::Error::Cancelled`] instead of
    /// waiting for a holder that may never release.
    pub(crate) fn lock_helping<'a, T>(
        &self,
        mutex: &'a Mutex<T>,
        cancellation: &crate::CancellationToken,
    ) -> crate::Result<MutexGuard<'a, T>> {
        loop {
            cancellation.check()?;
            match mutex.try_lock() {
                Ok(guard) => return Ok(guard),
                Err(TryLockError::Poisoned(_)) => return Err(poisoned()),
                Err(TryLockError::WouldBlock) => self.help_or_wait(cancellation),
            }
        }
    }

    /// Lock `mutex` once `ready` holds, waiting on `condvar` and helping
    /// with offered work, never while holding the lock, in between. A
    /// helper leaves offered work between two items once `changed` holds
    /// (what `ready` reads may have changed since it was last asked) and
    /// asks `ready` again, so a wait ends at most one item after its
    /// condition holds rather than when no offered work is left. A
    /// cancelled waiter returns [`crate::Error::Cancelled`].
    pub(crate) fn wait_helping<'a, T>(
        &self,
        mutex: &'a Mutex<T>,
        condvar: &Condvar,
        ready: impl Fn(&T) -> bool,
        changed: &dyn Fn() -> bool,
        cancellation: &crate::CancellationToken,
    ) -> crate::Result<MutexGuard<'a, T>> {
        loop {
            let guard = mutex.lock().map_err(|_| poisoned())?;
            if ready(&guard) {
                return Ok(guard);
            }
            cancellation.check()?;
            let guard = if self.has_offers() {
                guard
            } else {
                condvar
                    .wait_timeout(guard, IDLE_POLL)
                    .map_err(|_| poisoned())?
                    .0
            };
            if ready(&guard) {
                return Ok(guard);
            }
            drop(guard);
            cancellation.check()?;
            self.help_any(&|| cancellation.is_cancelled() || changed());
        }
    }

    /// Run `f` with this thread's exclusive copy keyed by `key`, built by
    /// `make` when the slot it holds has none. No other thread uses the copy
    /// while `f` runs. `f` gets `None` if `make` fails.
    pub(crate) fn with_copy<T: Any + Send + Sync, R>(
        &self,
        key: [u8; 32],
        make: impl FnOnce() -> Option<T>,
        f: impl FnOnce(Option<&T>) -> R,
    ) -> R {
        /// Returns the slot to the board, also when unwinding.
        struct Held<'a> {
            board: &'a Board,
            slot: CopySlot,
        }
        impl Drop for Held<'_> {
            fn drop(&mut self) {
                if let Ok(mut copies) = self.board.copies.lock() {
                    copies.push(std::mem::take(&mut self.slot));
                }
            }
        }
        let slot = self
            .copies
            .lock()
            .ok()
            .and_then(|mut copies| copies.pop())
            .unwrap_or_default();
        let mut held = Held { board: self, slot };
        let found = held.slot.iter().position(|(k, _)| *k == key);
        let copy = match found {
            Some(position) => {
                let entry = held.slot.remove(position).expect("found copy");
                held.slot.push_front(entry);
                held.slot.front().map(|(_, copy)| copy.clone())
            }
            None => make().map(|copy| {
                #[cfg(test)]
                self.copies_built.fetch_add(1, Ordering::Relaxed);
                let copy: Arc<dyn Any + Send + Sync> = Arc::new(copy);
                held.slot.truncate(SLOT_COPIES - 1);
                held.slot.push_front((key, copy.clone()));
                copy
            }),
        };
        f(copy.as_deref().and_then(|copy| copy.downcast_ref::<T>()))
    }

    pub(crate) fn has_offers(&self) -> bool {
        self.open
            .lock()
            .is_ok_and(|open| open.iter().any(|s| s.has_work()))
    }

    fn offer(self: &Arc<Self>, share: &Arc<Share>) {
        if let Ok(mut open) = self.open.lock() {
            open.push(share.clone());
        }
        self.posted.notify_all();
        let pool = self
            .pool
            .lock()
            .ok()
            .and_then(|pool| pool.as_ref().and_then(Weak::upgrade));
        let Some(pool) = pool else {
            return;
        };
        // At most one queued helper per pool thread across all shares; a
        // helper serves every open share and returns when none has work.
        let wanted = share.helpers.min(pool.current_num_threads());
        while self.queued.load(Ordering::Relaxed) < wanted {
            self.queued.fetch_add(1, Ordering::Relaxed);
            let board = Arc::downgrade(self);
            let queued = self.queued.clone();
            pool.spawn(move || {
                queued.fetch_sub(1, Ordering::Relaxed);
                if let Some(board) = board.upgrade() {
                    board.help_any(&|| false);
                }
            });
        }
    }
}

/// Where a native search may share its leaf work.
#[derive(Clone, Copy, Default)]
pub(crate) struct Workers<'a> {
    board: Option<&'a Arc<Board>>,
    helpers: usize,
}

impl<'a> Workers<'a> {
    /// Share through `board` with at most `helpers` other threads at a time.
    pub(crate) fn new(board: Option<&'a Arc<Board>>, helpers: usize) -> Self {
        Self { board, helpers }
    }

    pub(crate) fn parallel(&self) -> bool {
        self.board.is_some() && self.helpers > 0
    }

    /// `f` over `items`, results in item order. Items may run on other
    /// threads; a panic in any item resumes on this thread after all running
    /// items have finished.
    pub(crate) fn map<T: Sync, R: Send>(&self, items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
        self.map_on(items, |item, _| f(item))
    }

    /// [`Self::map`], telling `f` whether it runs on a helper rather than on
    /// this thread.
    pub(crate) fn map_on<T: Sync, R: Send>(
        &self,
        items: &[T],
        f: impl Fn(&T, bool) -> R + Sync,
    ) -> Vec<R> {
        self.map_declining(items, |item, helper| Some(f(item, helper)))
    }

    /// [`Self::map_on`], where `f` on a helper may decline an item, `None`:
    /// the item is left unclaimed for a later helper or this thread, and
    /// that helper stops draining this map ([`Share::drain`]). On this
    /// thread `f` must return a value.
    pub(crate) fn map_declining<T: Sync, R: Send>(
        &self,
        items: &[T],
        f: impl Fn(&T, bool) -> Option<R> + Sync,
    ) -> Vec<R> {
        let here = |item: &T| f(item, false).expect("an item is declined only on a helper");
        let Some(board) = self.board.filter(|_| self.helpers > 0 && items.len() > 1) else {
            return items
                .iter()
                .map(|item| self.with_inner(|| here(item)))
                .collect();
        };
        type Slot<R> = Mutex<Option<Result<R, Box<dyn Any + Send>>>>;
        let slots: Vec<Slot<R>> = items.iter().map(|_| Mutex::new(None)).collect();
        let owner = std::thread::current().id();
        let run = |index: usize| -> bool {
            let helper = std::thread::current().id() != owner;
            let outcome = catch_unwind(AssertUnwindSafe(|| {
                self.with_inner(|| {
                    if helper {
                        f(&items[index], true)
                    } else {
                        Some(here(&items[index]))
                    }
                })
            }));
            let outcome = match outcome {
                Ok(Some(value)) => Ok(value),
                Ok(None) => return false,
                Err(panic) => Err(panic),
            };
            if let Ok(mut slot) = slots[index].lock() {
                *slot = Some(outcome);
            }
            true
        };
        let job: *const Job<'_> = &run;
        // SAFETY: see `Share::job`; `_close` below ends every use before
        // `run` and its borrows go out of scope.
        let job = unsafe { std::mem::transmute::<*const Job<'_>, *const Job<'static>>(job) };
        let share = Arc::new(Share {
            job,
            owned: None,
            len: items.len(),
            next: AtomicUsize::new(0),
            claimed: items.iter().map(|_| Default::default()).collect(),
            background: false,
            withdrawn: Default::default(),
            paused_until: AtomicU64::new(0),
            helpers: self.helpers.min(items.len() - 1),
            state: Mutex::new(State::default()),
            idle: Condvar::new(),
            budget: ResourceBudget::capture_current(),
        });
        {
            let _close = Close {
                share: &share,
                board,
            };
            board.offer(&share);
            // The owner claims every item a helper left.
            share.drain(&run, &|| false);
        }
        // The items a helper declined after this thread's last claim; no
        // helper runs any more.
        for (index, claimed) in share.claimed.iter().enumerate() {
            if !claimed.swap(true, Ordering::AcqRel) {
                run(index);
            }
        }
        slots
            .into_iter()
            .map(|slot| {
                match slot
                    .into_inner()
                    .unwrap_or_else(|poisoned| poisoned.into_inner())
                {
                    Some(Ok(value)) => value,
                    Some(Err(panic)) => resume_unwind(panic),
                    None => unreachable!("every claimed item finished before the share closed"),
                }
            })
            .collect()
    }
}

/// Runs the independent parts of an exact lift as the items of a share.
struct Inner<'a>(Workers<'a>);

impl rustred::solver::InnerMap for Inner<'_> {
    fn run(&self, len: usize, job: &(dyn Fn(usize) + Sync)) {
        let parts = (0..len).collect::<Vec<_>>();
        self.0.map(&parts, |&part| job(part));
    }
}

impl Workers<'_> {
    /// Run `f` with RustRed's inner map installed when this search shares
    /// work, so that an exact lift in `f` offers its parts here too.
    fn with_inner<R>(&self, f: impl FnOnce() -> R) -> R {
        if self.parallel() {
            rustred::solver::with_inner_map(&Inner(*self), f)
        } else {
            f()
        }
    }

    /// The fit's board, if this search shares work.
    pub(crate) fn board(&self) -> Option<&Arc<Board>> {
        self.board.filter(|_| self.helpers > 0)
    }

    /// Offer `f` over owned `items` ahead of need: blocked and idle workers
    /// run them in the background, after any share whose owner is waiting
    /// on it, while this thread continues. [`Ahead::take`] returns an item's
    /// outcome. `None` without helpers.
    ///
    /// An item that panicked and was never taken (its owner no longer
    /// needed it) is reported to `untaken_panic` with the panic message once
    /// its outcome is dropped, possibly on a helper after the [`Ahead`] was
    /// dropped. A taken panic resumes in [`Ahead::take`] instead.
    pub(crate) fn ahead<T, R>(
        &self,
        items: Vec<T>,
        f: impl Fn(&T) -> R + Send + Sync + 'static,
        untaken_panic: impl Fn(&T, &str) + Send + Sync + 'static,
    ) -> Option<Ahead<T, R>>
    where
        T: Send + Sync + 'static,
        R: Send + 'static,
    {
        let board = self.board().filter(|_| !items.is_empty())?;
        let state = Arc::new(AheadState {
            outcomes: Mutex::new(items.iter().map(|_| Outcome::Pending).collect()),
            finished: Condvar::new(),
            items,
            untaken_panic: Box::new(untaken_panic),
        });
        let run = state.clone();
        let owned: Arc<OwnedJob> = Arc::new(move |index: usize| {
            let outcome = catch_unwind(AssertUnwindSafe(|| f(&run.items[index])));
            lock_ignoring_poison(&run.outcomes)[index] = Outcome::Done(outcome);
            run.finished.notify_all();
            true
        });
        let job: *const OwnedJob = Arc::as_ptr(&owned);
        let job = job as *const Job<'static>;
        let len = state.items.len();
        let share = Arc::new(Share {
            job,
            owned: Some(owned),
            len,
            next: AtomicUsize::new(0),
            claimed: (0..len).map(|_| Default::default()).collect(),
            background: true,
            withdrawn: Default::default(),
            paused_until: AtomicU64::new(0),
            helpers: self.helpers,
            state: Mutex::new(State::default()),
            idle: Condvar::new(),
            budget: ResourceBudget::capture_current(),
        });
        board.offer(&share);
        Some(Ahead {
            board: board.clone(),
            share,
            state,
        })
    }

    /// [`Self::map`] with per-thread state: items on this thread use `owner`,
    /// and each helper uses a state built by `init` that it keeps for its
    /// later items of this map. No state is used by two items at once.
    pub(crate) fn map_with<S: Send, T: Sync, R: Send>(
        &self,
        items: &[T],
        owner: &mut S,
        init: impl Fn() -> S + Sync,
        f: impl Fn(&mut S, &T) -> R + Sync,
    ) -> Vec<R> {
        if !self.parallel() || items.len() < 2 {
            return items.iter().map(|item| f(owner, item)).collect();
        }
        fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
            mutex
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner())
        }
        let owner = Mutex::new(owner);
        // At most `helpers` helpers run items of one share at once.
        let states = (0..self.helpers)
            .map(|_| Mutex::new(None))
            .collect::<Vec<Mutex<Option<S>>>>();
        let free = Mutex::new((0..self.helpers).rev().collect::<Vec<_>>());
        self.map_on(items, |item, helper| {
            if !helper {
                return f(&mut lock(&owner), item);
            }
            let Some(slot) = lock(&free).pop() else {
                return f(&mut init(), item);
            };
            let result = f(lock(&states[slot]).get_or_insert_with(&init), item);
            // A panicking item does not return its slot.
            lock(&free).push(slot);
            result
        })
    }

    /// Run `f` with a copy keyed by `key` held by this thread alone, built by
    /// `make` once per slot of the board; see the module docs. Without a
    /// board, or if `make` fails, `f` gets `None`.
    pub(crate) fn with_copy<T: Any + Send + Sync, R>(
        &self,
        key: [u8; 32],
        make: impl FnOnce() -> Option<T>,
        f: impl FnOnce(Option<&T>) -> R,
    ) -> R {
        match self.board {
            Some(board) => board.with_copy(key, make, f),
            None => f(None),
        }
    }
}

fn lock_ignoring_poison<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

enum Outcome<R> {
    Pending,
    Done(std::thread::Result<R>),
    Taken,
}

struct AheadState<T, R> {
    items: Vec<T>,
    outcomes: Mutex<Vec<Outcome<R>>>,
    finished: Condvar,
    untaken_panic: Box<dyn Fn(&T, &str) + Send + Sync>,
}

impl<T, R> Drop for AheadState<T, R> {
    /// The last holder (the [`Ahead`] or the job of its last running item)
    /// reports every panic no thread took.
    fn drop(&mut self) {
        let outcomes = std::mem::take(
            self.outcomes
                .get_mut()
                .unwrap_or_else(|poisoned| poisoned.into_inner()),
        );
        for (item, outcome) in self.items.iter().zip(outcomes) {
            if let Outcome::Done(Err(panic)) = outcome {
                let message = panic
                    .downcast_ref::<&str>()
                    .map(|message| message.to_string())
                    .or_else(|| panic.downcast_ref::<String>().cloned())
                    .unwrap_or_else(|| "a panic without a message".to_owned());
                (self.untaken_panic)(item, &message);
            }
        }
    }
}

/// Owned items offered ahead of need ([`Workers::ahead`]). Dropping it
/// withdraws the items no thread has started; started ones finish on their
/// helpers (a helper does not stop an item it started), and their outcomes
/// are dropped, a panic reported as untaken.
pub(crate) struct Ahead<T, R> {
    board: Arc<Board>,
    share: Arc<Share>,
    state: Arc<AheadState<T, R>>,
}

impl<T, R> Ahead<T, R> {
    #[cfg(test)]
    pub(crate) fn items(&self) -> &[T] {
        &self.state.items
    }

    /// The outcome of item `index`: run on this thread if no thread has
    /// started it, else waited for. `None` once taken, or if `cancellation`
    /// fires while another thread runs it (the caller's own search then
    /// reports the cancellation). A panic in the item resumes here.
    pub(crate) fn take(&self, index: usize, cancellation: &crate::CancellationToken) -> Option<R> {
        if !self.share.claimed[index].swap(true, Ordering::AcqRel) {
            let job = self.share.owned.as_ref().expect("an ahead share owns its job");
            let ran = (**job)(index);
            debug_assert!(ran, "an item offered ahead is never declined");
        }
        let mut outcomes = lock_ignoring_poison(&self.state.outcomes);
        loop {
            match std::mem::replace(&mut outcomes[index], Outcome::Taken) {
                Outcome::Done(Ok(value)) => return Some(value),
                Outcome::Done(Err(panic)) => {
                    drop(outcomes);
                    resume_unwind(panic)
                }
                Outcome::Taken => return None,
                Outcome::Pending => {
                    outcomes[index] = Outcome::Pending;
                    if cancellation.is_cancelled() {
                        return None;
                    }
                    outcomes = self
                        .state
                        .finished
                        .wait_timeout(outcomes, IDLE_POLL)
                        .unwrap_or_else(|poisoned| poisoned.into_inner())
                        .0;
                }
            }
        }
    }
}

impl<T, R> Drop for Ahead<T, R> {
    fn drop(&mut self) {
        self.share.withdrawn.store(true, Ordering::Relaxed);
        lock_ignoring_poison(&self.share.state).closed = true;
        self.board.withdraw(&self.share);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;
    use std::collections::HashSet;
    use std::thread::ThreadId;

    type Flag = (Mutex<bool>, Condvar);

    fn set(flag: &Flag) {
        *flag.0.lock().unwrap() = true;
        flag.1.notify_all();
    }

    /// Wait until `flag` is set, failing after 20 s.
    fn wait(flag: &Flag) {
        let guard = flag.0.lock().unwrap();
        let (guard, _) = flag
            .1
            .wait_timeout_while(guard, Duration::from_secs(20), |set| !*set)
            .unwrap();
        assert!(*guard, "timed out");
    }

    thread_local! {
        /// Shares this thread joined as a helper.
        pub(super) static HELPED: Cell<usize> = const { Cell::new(0) };
        /// Items this thread declined as a helper.
        pub(super) static DECLINED: Cell<usize> = const { Cell::new(0) };
    }

    fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap(),
        )
    }

    fn slow(value: &u64) -> (u64, ThreadId) {
        std::thread::sleep(Duration::from_millis(2));
        (value * value, std::thread::current().id())
    }

    #[test]
    fn idle_pool_workers_share_items_and_results_keep_item_order() {
        let board = Arc::new(Board::default());
        let pool = pool(4);
        board.attach_pool(&pool);
        let items = (0..64).collect::<Vec<u64>>();
        let out = Workers::new(Some(&board), 3).map(&items, slow);
        assert_eq!(
            out.iter().map(|(v, _)| *v).collect::<Vec<_>>(),
            items.iter().map(|v| v * v).collect::<Vec<_>>()
        );
        let threads = out.iter().map(|(_, t)| *t).collect::<HashSet<_>>();
        assert!(threads.len() > 1, "{threads:?}");
        // Only the caller and the attached pool ran items: no new pool.
        let members = pool.broadcast(|_| std::thread::current().id());
        let me = std::thread::current().id();
        assert!(threads.iter().all(|t| *t == me || members.contains(t)));
        assert!(board.open.lock().unwrap().is_empty());
    }

    /// A single shared item (here a lift) offers its own parts to the
    /// board through RustRed's inner map: idle workers run some of them,
    /// the parts come back in part order, and nothing nests further.
    #[test]
    fn an_items_lift_offers_its_parts_to_idle_workers_in_part_order() {
        let board = Arc::new(Board::default());
        let pool = pool(4);
        board.attach_pool(&pool);
        let workers = Workers::new(Some(&board), 3);
        let parts = workers.map(&[64u64], |&count| {
            rustred::solver::map_inner(count as usize, |part| {
                let (square, thread) = slow(&(part as u64));
                let nested = rustred::solver::map_inner(2, |inner| {
                    (inner, std::thread::current().id())
                });
                assert!(nested.iter().all(|(_, t)| *t == thread), "parts do not nest");
                (square, thread)
            })
        });
        let parts = parts.into_iter().next().unwrap();
        assert_eq!(
            parts.iter().map(|(v, _)| *v).collect::<Vec<_>>(),
            (0..64u64).map(|v| v * v).collect::<Vec<_>>()
        );
        let threads = parts.iter().map(|(_, t)| *t).collect::<HashSet<_>>();
        assert!(threads.len() > 1, "{threads:?}");
        assert!(board.open.lock().unwrap().is_empty());
        // Without helpers, an item's parts run in order on its own thread.
        let alone = Workers::new(Some(&board), 0).map(&[8u64], |&count| {
            rustred::solver::map_inner(count as usize, |_| std::thread::current().id())
        });
        let me = std::thread::current().id();
        assert!(alone[0].iter().all(|t| *t == me));
    }

    #[test]
    fn helpers_run_with_their_own_copies_built_once_per_slot() {
        let board = Arc::new(Board::default());
        let pool = pool(4);
        board.attach_pool(&pool);
        let workers = Workers::new(Some(&board), 3);
        let built = AtomicUsize::new(0);
        let items = (0..64).collect::<Vec<u64>>();
        let me = std::thread::current().id();
        // Each item records the copy it ran with and whether that copy was
        // in use by another item at the same time.
        let out = workers.map_on(&items, |value, helper| {
            assert_eq!(helper, std::thread::current().id() != me);
            workers.with_copy(
                [1; 32],
                || {
                    built.fetch_add(1, Ordering::Relaxed);
                    Some(AtomicUsize::new(0))
                },
                |copy| {
                    let copy = copy.unwrap();
                    assert_eq!(copy.fetch_add(1, Ordering::SeqCst), 0, "copy shared");
                    let (square, _) = slow(value);
                    copy.fetch_sub(1, Ordering::SeqCst);
                    (square, std::ptr::from_ref(copy) as usize)
                },
            )
        });
        assert_eq!(
            out.iter().map(|(v, _)| *v).collect::<Vec<_>>(),
            items.iter().map(|v| v * v).collect::<Vec<_>>()
        );
        // At most one copy per concurrently running thread, kept for reuse.
        let copies = out.iter().map(|(_, c)| *c).collect::<HashSet<_>>();
        assert!(copies.len() > 1 && copies.len() <= 4, "{copies:?}");
        assert_eq!(built.load(Ordering::Relaxed), copies.len());
        workers.with_copy(
            [1; 32],
            || -> Option<AtomicUsize> { panic!("rebuilt") },
            |c| assert!(c.is_some()),
        );
        // Another key gets its own copy; a failed build gets none.
        workers.with_copy([2; 32], || Some(7u8), |c| assert_eq!(c, Some(&7)));
        workers.with_copy([3; 32], || None::<u8>, |c| assert!(c.is_none()));
        // Without a board there is no copy.
        Workers::new(None, 3).with_copy([1; 32], || Some(0u8), |c| assert!(c.is_none()));
    }

    #[test]
    fn helpers_keep_their_own_state_and_the_owner_uses_its_own() {
        let board = Arc::new(Board::default());
        let pool = pool(4);
        board.attach_pool(&pool);
        let workers = Workers::new(Some(&board), 3);
        let items = (0..64).collect::<Vec<u64>>();
        let me = std::thread::current().id();
        // A state counts its items and records the threads that used it.
        let mut owner = (0usize, HashSet::new());
        let built = AtomicUsize::new(0);
        let out = workers.map_with(
            &items,
            &mut owner,
            || {
                built.fetch_add(1, Ordering::Relaxed);
                (0usize, HashSet::new())
            },
            |state, value| {
                state.0 += 1;
                state.1.insert(std::thread::current().id());
                slow(value).0
            },
        );
        assert_eq!(out, items.iter().map(|v| v * v).collect::<Vec<_>>());
        assert_eq!(owner.1, HashSet::from([me]));
        assert!(owner.0 < 64, "no helper ran an item");
        let built = built.load(Ordering::Relaxed);
        assert!((1..=3).contains(&built), "{built} helper states");
        // Without helpers every item uses the owner's state.
        let mut alone = 0;
        Workers::new(None, 3).map_with(&items, &mut alone, || 0, |n, _| *n += 1);
        assert_eq!(alone, 64);
    }

    #[test]
    fn without_helpers_the_owner_runs_every_item() {
        let board = Arc::new(Board::default());
        let items = (0..16).collect::<Vec<u64>>();
        let me = std::thread::current().id();
        // No pool and nobody blocked: no helper exists, and the owner never
        // waits for one.
        for workers in [Workers::new(Some(&board), 8), Workers::new(None, 8)] {
            let out = workers.map(&items, slow);
            assert!(out.iter().all(|(_, t)| *t == me));
        }
    }

    #[test]
    fn a_worker_blocked_on_a_lock_helps_and_then_acquires_it() {
        let board = Arc::new(Board::default());
        let lock = Mutex::new(0usize);
        let items = (0..48).collect::<Vec<u64>>();
        let started = std::sync::Barrier::new(2);
        std::thread::scope(|scope| {
            let waiter = scope.spawn(|| {
                started.wait();
                let guard = board
                    .lock_helping(&lock, &crate::CancellationToken::default())
                    .unwrap();
                (*guard, HELPED.with(Cell::get))
            });
            let guard = lock.lock().unwrap();
            started.wait();
            // Give the waiter time to block on the lock first.
            std::thread::sleep(Duration::from_millis(50));
            let out = Workers::new(Some(&board), 1).map(&items, slow);
            let mut guard = guard;
            *guard = out.len();
            drop(guard);
            let (seen, helped) = waiter.join().unwrap();
            assert_eq!(seen, 48);
            assert!(helped > 0);
            let me = std::thread::current().id();
            assert!(out.iter().any(|(_, t)| *t != me));
        });
    }

    #[test]
    fn a_permit_waiter_helps_until_its_condition_holds() {
        let board = Arc::new(Board::default());
        let free = Mutex::new(0usize);
        let released = Condvar::new();
        let items = (0..48).collect::<Vec<u64>>();
        std::thread::scope(|scope| {
            let waiter = scope.spawn(|| {
                let guard = board
                    .wait_helping(
                        &free,
                        &released,
                        |free| *free > 0,
                        &|| false,
                        &crate::CancellationToken::default(),
                    )
                    .unwrap();
                (*guard, HELPED.with(Cell::get))
            });
            std::thread::sleep(Duration::from_millis(50));
            Workers::new(Some(&board), 1).map(&items, slow);
            *free.lock().unwrap() = 1;
            released.notify_all();
            let (seen, helped) = waiter.join().unwrap();
            assert_eq!(seen, 1);
            assert!(helped > 0);
        });
    }

    #[test]
    fn a_cancelled_waiter_stops_waiting_for_a_held_lock_or_permit() {
        let board = Arc::new(Board::default());
        let lock = Mutex::new(0usize);
        let free = Mutex::new(0usize);
        let released = Condvar::new();
        let token = crate::CancellationToken::default();
        // The lock stays held and no permit is ever released; only the
        // cancellation can end both waits.
        let _held = lock.lock().unwrap();
        std::thread::scope(|scope| {
            let locker = scope.spawn(|| board.lock_helping(&lock, &token).map(|_| ()));
            let waiter = scope.spawn(|| {
                board
                    .wait_helping(&free, &released, |free| *free > 0, &|| false, &token)
                    .map(|_| ())
            });
            std::thread::sleep(Duration::from_millis(50));
            assert!(!locker.is_finished() && !waiter.is_finished());
            token.cancel();
            assert!(matches!(
                locker.join().unwrap(),
                Err(crate::Error::Cancelled)
            ));
            assert!(matches!(
                waiter.join().unwrap(),
                Err(crate::Error::Cancelled)
            ));
        });
    }

    /// A cancelled waiter helping a share finishes the item it is running,
    /// then leaves the rest to the owner and returns `Cancelled`.
    #[test]
    fn a_cancelled_helping_waiter_leaves_after_its_current_item() {
        let board = Arc::new(Board::default());
        let lock = Mutex::new(());
        let token = crate::CancellationToken::default();
        let held = lock.lock().unwrap();
        let items = (0..40).collect::<Vec<u64>>();
        let helper = std::sync::OnceLock::new();
        let helped = AtomicUsize::new(0);
        let owner_waited = std::sync::atomic::AtomicBool::new(false);
        let started = std::sync::Barrier::new(2);
        std::thread::scope(|scope| {
            let waiter = scope.spawn(|| {
                let _ = helper.set(std::thread::current().id());
                board.lock_helping(&lock, &token).map(|_| ())
            });
            let out = Workers::new(Some(&board), 1).map(&items, |value| {
                if Some(&std::thread::current().id()) == helper.get() {
                    if helped.fetch_add(1, Ordering::SeqCst) == 0 {
                        // Cancel while the waiter runs its first item.
                        started.wait();
                        token.cancel();
                    }
                } else if !owner_waited.swap(true, Ordering::SeqCst) {
                    // The owner's first item waits until the waiter helps.
                    started.wait();
                }
                std::thread::sleep(Duration::from_millis(5));
                *value
            });
            assert_eq!(out, items);
            assert!(matches!(
                waiter.join().unwrap(),
                Err(crate::Error::Cancelled)
            ));
        });
        drop(held);
        // The waiter ran its one item and claimed no other.
        assert_eq!(helped.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn a_panicking_item_resumes_on_the_owner_after_helpers_finish() {
        let board = Arc::new(Board::default());
        let pool = pool(3);
        board.attach_pool(&pool);
        let items = (0..32).collect::<Vec<u64>>();
        let finished = AtomicUsize::new(0);
        let outcome = catch_unwind(AssertUnwindSafe(|| {
            Workers::new(Some(&board), 2).map(&items, |&value| {
                std::thread::sleep(Duration::from_millis(1));
                assert_ne!(value, 7, "item seven");
                finished.fetch_add(1, Ordering::Relaxed);
            })
        }));
        let panic = outcome.unwrap_err();
        assert!(format!("{:?}", panic.downcast_ref::<String>()).contains("item seven"));
        // Every other item ran to completion before the owner resumed.
        assert_eq!(finished.load(Ordering::Relaxed), 31);
        assert!(board.open.lock().unwrap().is_empty());
    }

    #[test]
    fn helpers_run_items_under_the_owners_cooperative_budgets() {
        use symbolica::utils::resources::ResourceLimits;
        let board = Arc::new(Board::default());
        let pool = pool(3);
        board.attach_pool(&pool);
        let items = (0..32).collect::<Vec<u64>>();
        let budget = ResourceBudget::new(ResourceLimits {
            max_elapsed: Some(Duration::from_secs(3600)),
            ..Default::default()
        });
        let out = budget.run(|| {
            Workers::new(Some(&board), 2).map(&items, |value| {
                let (_, thread) = slow(value);
                let captured = format!("{:?}", ResourceBudget::capture_current());
                (captured != "CapturedResourceBudgets([])", thread)
            })
        });
        assert!(out.iter().all(|(limited, _)| *limited));
        let me = std::thread::current().id();
        assert!(out.iter().any(|(_, t)| *t != me));
    }

    #[test]
    fn ahead_items_run_on_idle_workers_and_their_owner_takes_each_outcome_once() {
        let board = Arc::new(Board::default());
        let pool = pool(4);
        board.attach_pool(&pool);
        let workers = Workers::new(Some(&board), 3);
        let me = std::thread::current().id();
        let ahead = workers
            .ahead((0..32).collect::<Vec<u64>>(), slow, |_, _| unreachable!())
            .unwrap();
        let live = crate::CancellationToken::default();
        assert_eq!(ahead.items().len(), 32);
        // The owner takes the last item first: it runs it unless a helper
        // already has, and waits for any item a helper is running.
        let mut threads = HashSet::new();
        for index in (0..32).rev() {
            let (square, thread) = ahead.take(index, &live).unwrap();
            assert_eq!(square, (index * index) as u64);
            threads.insert(thread);
            assert!(ahead.take(index, &live).is_none());
        }
        assert!(threads.iter().any(|t| *t != me), "no helper ran an item");
        drop(ahead);
        assert!(board.open.lock().unwrap().is_empty());
    }

    #[test]
    fn ahead_items_wait_for_their_owner_without_helpers_and_drop_cleanly() {
        let board = Arc::new(Board::default());
        let me = std::thread::current().id();
        // No pool and nobody blocked: the owner runs what it takes.
        let ahead = Workers::new(Some(&board), 3)
            .ahead(vec![3u64, 4], slow, |_, _| unreachable!())
            .unwrap();
        let live = crate::CancellationToken::default();
        assert_eq!(ahead.take(1, &live), Some((16, me)));
        assert_eq!(board.open.lock().unwrap().len(), 1);
        // Dropping withdraws the item nobody started.
        drop(ahead);
        assert!(board.open.lock().unwrap().is_empty());
        // Without helpers nothing is offered.
        let never = |_: &u64, _: &str| unreachable!();
        assert!(
            Workers::new(None, 3)
                .ahead(vec![1u64], slow, never)
                .is_none()
        );
        assert!(
            Workers::new(Some(&board), 0)
                .ahead(vec![1u64], slow, never)
                .is_none()
        );
    }

    #[test]
    fn waiting_owners_come_before_work_wanted_later() {
        let board = Arc::new(Board::default());
        let ran = Arc::new(Mutex::new(Vec::new()));
        let later = {
            let ran = ran.clone();
            Workers::new(Some(&board), 1)
                .ahead(
                    vec![0u8; 4],
                    move |_| ran.lock().unwrap().push("later"),
                    |_, _| unreachable!(),
                )
                .unwrap()
        };
        // A helper joining while a foreground share is open takes its items
        // first, then the background ones.
        let items = (0..8).collect::<Vec<u64>>();
        let started = std::sync::Barrier::new(2);
        std::thread::scope(|scope| {
            let helper = scope.spawn(|| {
                started.wait();
                std::thread::sleep(Duration::from_millis(20));
                board.help_idle()
            });
            let out = Workers::new(Some(&board), 1).map(&items, |value| {
                if *value == 0 {
                    started.wait();
                    std::thread::sleep(Duration::from_millis(100));
                }
                ran.lock().unwrap().push("now");
                *value
            });
            assert_eq!(out, items);
            assert!(helper.join().unwrap());
        });
        let ran = ran.lock().unwrap().clone();
        let first_later = ran.iter().position(|r| *r == "later").unwrap();
        assert!(ran[..first_later].iter().all(|r| *r == "now"), "{ran:?}");
        assert_eq!(ran.iter().filter(|r| **r == "now").count(), 8);
        drop(later);
    }
    #[test]
    fn a_cancelled_owner_stops_waiting_for_an_item_a_helper_runs() {
        let board = Arc::new(Board::default());
        let release = Arc::new((Mutex::new(false), Condvar::new()));
        let ahead = {
            let release = release.clone();
            Workers::new(Some(&board), 1)
                .ahead(
                    vec![7u64],
                    move |value| {
                        let mut open = release.0.lock().unwrap();
                        while !*open {
                            open = release.1.wait(open).unwrap();
                        }
                        *value
                    },
                    |_, _| unreachable!(),
                )
                .unwrap()
        };
        std::thread::scope(|scope| {
            let helper = scope.spawn(|| board.help_idle());
            // Wait until the helper has claimed the item.
            while !ahead.share.claimed[0].load(Ordering::Acquire) {
                std::thread::sleep(Duration::from_millis(1));
            }
            let cancelled = crate::CancellationToken::default();
            cancelled.cancel();
            let started = std::time::Instant::now();
            assert_eq!(ahead.take(0, &cancelled), None);
            assert!(started.elapsed() < Duration::from_secs(5));
            *release.0.lock().unwrap() = true;
            release.1.notify_all();
            assert!(helper.join().unwrap());
        });
        // The outcome is still there for a later, live take.
        let live = crate::CancellationToken::default();
        assert_eq!(ahead.take(0, &live), Some(7));
    }

    /// Review E7 M1: a helper that declines an item leaves it unclaimed and
    /// stops draining the share: it runs no further item of it (it would
    /// otherwise have swept every remaining item), the share offers helpers
    /// nothing for [`DECLINE_PAUSE`], and a later helper then claims the
    /// declined item and the rest. Results keep item order.
    #[test]
    fn a_declining_helper_stops_draining_and_leaves_its_item_to_a_later_helper() {
        let board = Arc::new(Board::default());
        let workers = Workers::new(Some(&board), 2);
        let items = (0..6).collect::<Vec<u64>>();
        let (owner_started, first_declined, late_ran): (Flag, Flag, Flag) = Default::default();
        let first = Mutex::new(None::<ThreadId>);
        let ran = Mutex::new(Vec::<(u64, ThreadId)>::new());
        let declined = Mutex::new(Vec::<u64>::new());
        std::thread::scope(|scope| {
            // The first helper joins once the owner runs its first item.
            let early = scope.spawn(|| {
                wait(&owner_started);
                let ran = board.help_idle();
                let count = DECLINED.with(Cell::get);
                set(&first_declined);
                (ran, count)
            });
            // A later helper, after the pause.
            let late = scope.spawn(|| {
                wait(&first_declined);
                std::thread::sleep(DECLINE_PAUSE + Duration::from_millis(10));
                let deadline = Instant::now() + Duration::from_secs(20);
                while !board.help_idle() {
                    assert!(Instant::now() < deadline, "the later helper found no item");
                    std::thread::sleep(Duration::from_millis(1));
                }
                std::thread::current().id()
            });
            let out = workers.map_declining(&items, |&item, helper| {
                let me = std::thread::current().id();
                if helper {
                    let mut first = first.lock().unwrap();
                    if first.is_none() {
                        *first = Some(me);
                        declined.lock().unwrap().push(item);
                        return None;
                    }
                } else if item == 0 {
                    // The owner holds its first item until a later helper ran one.
                    set(&owner_started);
                    wait(&late_ran);
                }
                ran.lock().unwrap().push((item, me));
                if helper {
                    set(&late_ran);
                }
                Some(item * 10)
            });
            assert_eq!(out, items.iter().map(|v| v * 10).collect::<Vec<_>>());
            let (early_ran, early_declined) = early.join().unwrap();
            let late = late.join().unwrap();
            let early_id = first.lock().unwrap().expect("a helper declined");
            assert!(!early_ran, "the declining helper ran no item");
            assert_eq!(early_declined, 1);
            assert_eq!(*declined.lock().unwrap(), vec![1]);
            let ran = ran.lock().unwrap();
            assert!(ran.iter().all(|(_, t)| *t != early_id), "{ran:?}");
            // Every item ran exactly once; the declined one on the later helper.
            let mut each = ran.iter().map(|(item, _)| *item).collect::<Vec<_>>();
            each.sort_unstable();
            assert_eq!(each, items);
            assert!(ran.iter().any(|&(item, t)| item == 1 && t == late), "{ran:?}");
        });
        assert!(board.open.lock().unwrap().is_empty());
    }

    /// An item a helper declines after the owner's last claim runs on the
    /// owner once its share is closed.
    #[test]
    fn an_item_declined_after_the_owners_last_claim_runs_on_the_owner() {
        let board = Arc::new(Board::default());
        let workers = Workers::new(Some(&board), 1);
        let (owner_started, owner_done): (Flag, Flag) = Default::default();
        let owner = std::thread::current().id();
        let ran = Mutex::new(Vec::<(u64, ThreadId)>::new());
        std::thread::scope(|scope| {
            let helper = scope.spawn(|| {
                wait(&owner_started);
                let ran = board.help_idle();
                (ran, DECLINED.with(Cell::get))
            });
            let out = workers.map_declining(&[0u64, 1], |&item, on_helper| {
                if on_helper {
                    // Past the owner's last claim: it waits in its close.
                    wait(&owner_done);
                    std::thread::sleep(Duration::from_millis(50));
                    return None;
                }
                if item == 0 {
                    set(&owner_started);
                    let deadline = Instant::now() + Duration::from_secs(20);
                    while !board.open.lock().unwrap().iter().any(|s| s.state.lock().unwrap().active > 0) {
                        assert!(Instant::now() < deadline, "no helper joined");
                        std::thread::sleep(Duration::from_millis(1));
                    }
                }
                ran.lock().unwrap().push((item, std::thread::current().id()));
                if item == 0 {
                    set(&owner_done);
                }
                Some(item + 7)
            });
            assert_eq!(out, vec![7, 8]);
            assert_eq!(helper.join().unwrap(), (false, 1));
        });
        assert_eq!(*ran.lock().unwrap(), vec![(0, owner), (1, owner)]);
    }

    #[test]
    fn a_panic_no_owner_took_is_reported_once_with_its_item() {
        let board = Arc::new(Board::default());
        let reports = Arc::new(Mutex::new(Vec::new()));
        let ahead = {
            let reports = reports.clone();
            Workers::new(Some(&board), 1)
                .ahead(
                    vec![1u64, 2, 3],
                    |value| {
                        if *value == 2 {
                            panic!("item {value} failed");
                        }
                        *value
                    },
                    move |item, message| reports.lock().unwrap().push((*item, message.to_owned())),
                )
                .unwrap()
        };
        // A helper runs every item; the owner takes only the first.
        assert!(board.help_idle());
        let live = crate::CancellationToken::default();
        assert_eq!(ahead.take(0, &live), Some(1));
        assert!(reports.lock().unwrap().is_empty());
        drop(ahead);
        assert_eq!(
            reports.lock().unwrap().as_slice(),
            &[(2, "item 2 failed".to_owned())]
        );
    }
}
