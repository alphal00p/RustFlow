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
//! for helpers already running an item. A helper never waits on anything but
//! the share's own claim lock, so a busy or blocked worker cannot stall a
//! search, and a worker holding a search lock never runs an unrelated sample
//! (unlike a Rayon join inside the sample pool, which may steal one).
//!
//! Leaf work must not itself use Rayon or take locks a sample may hold. Each
//! item runs under the searching thread's captured cooperative budgets, and
//! results are returned in item order, so the merge is deterministic.
use std::any::Any;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, TryLockError, Weak};
use std::time::Duration;
use symbolica::utils::resources::ResourceBudget;

/// How long a blocked worker sleeps between looking for shared work and
/// retrying its lock when no work is offered.
const IDLE_POLL: Duration = Duration::from_millis(20);

type Job<'a> = dyn Fn(usize) + Sync + 'a;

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
    /// including unwinding ([`Close`]).
    job: *const Job<'static>,
    len: usize,
    next: AtomicUsize,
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
    fn has_work(&self) -> bool {
        self.next.load(Ordering::Relaxed) < self.len
    }

    /// Claim items until none remain.
    fn drain(&self, job: &Job<'_>) {
        loop {
            let index = self.next.fetch_add(1, Ordering::Relaxed);
            if index >= self.len {
                return;
            }
            job(index);
        }
    }

    /// Run items as a helper if the share is still open and admits one more.
    fn help(&self) -> bool {
        {
            let Ok(mut state) = self.state.lock() else {
                return false;
            };
            if state.closed || state.active >= self.helpers || !self.has_work() {
                return false;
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
        self.budget.run_captured(|| self.drain(job));
        true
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
    /// Shares joined by helpers, for tests.
    #[cfg(test)]
    pub(crate) helped: AtomicUsize,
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

    /// Run items of any open share. Returns whether any item ran.
    fn help_any(&self) -> bool {
        let mut ran = false;
        loop {
            let share = match self.open.lock() {
                Ok(open) => open.iter().find(|s| s.has_work()).cloned(),
                Err(_) => None,
            };
            match share {
                Some(share) if share.help() => {
                    #[cfg(test)]
                    self.helped.fetch_add(1, Ordering::Relaxed);
                    ran = true;
                }
                _ => return ran,
            }
        }
    }

    /// Help with offered work, or sleep briefly if none is offered.
    fn help_or_wait(&self) {
        if self.help_any() {
            return;
        }
        if let Ok(open) = self.open.lock()
            && !open.iter().any(|s| s.has_work())
        {
            let _ = self.posted.wait_timeout(open, IDLE_POLL);
        }
    }

    /// Acquire `mutex`, helping with offered work while it is held elsewhere.
    pub(crate) fn lock_helping<'a, T>(
        &self,
        mutex: &'a Mutex<T>,
    ) -> std::sync::LockResult<MutexGuard<'a, T>> {
        loop {
            match mutex.try_lock() {
                Ok(guard) => return Ok(guard),
                Err(TryLockError::Poisoned(poisoned)) => return Err(poisoned),
                Err(TryLockError::WouldBlock) => self.help_or_wait(),
            }
        }
    }

    /// Lock `mutex` once `ready` holds, waiting on `condvar` and helping
    /// with offered work, never while holding the lock, in between.
    pub(crate) fn wait_helping<'a, T>(
        &self,
        mutex: &'a Mutex<T>,
        condvar: &Condvar,
        ready: impl Fn(&T) -> bool,
    ) -> std::sync::LockResult<MutexGuard<'a, T>> {
        loop {
            let guard = mutex.lock()?;
            if ready(&guard) {
                return Ok(guard);
            }
            let guard = if self.has_offers() {
                guard
            } else {
                match condvar.wait_timeout(guard, IDLE_POLL) {
                    Ok((guard, _)) => guard,
                    Err(poisoned) => {
                        return Err(std::sync::PoisonError::new(poisoned.into_inner().0));
                    }
                }
            };
            if ready(&guard) {
                return Ok(guard);
            }
            drop(guard);
            self.help_any();
        }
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
                    board.help_any();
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
        let Some(board) = self.board.filter(|_| self.helpers > 0 && items.len() > 1) else {
            return items.iter().map(f).collect();
        };
        type Slot<R> = Mutex<Option<Result<R, Box<dyn Any + Send>>>>;
        let slots: Vec<Slot<R>> = items.iter().map(|_| Mutex::new(None)).collect();
        let run = |index: usize| {
            let outcome = catch_unwind(AssertUnwindSafe(|| f(&items[index])));
            if let Ok(mut slot) = slots[index].lock() {
                *slot = Some(outcome);
            }
        };
        let job: *const Job<'_> = &run;
        // SAFETY: see `Share::job`; `_close` below ends every use before
        // `run` and its borrows go out of scope.
        let job = unsafe { std::mem::transmute::<*const Job<'_>, *const Job<'static>>(job) };
        let share = Arc::new(Share {
            job,
            len: items.len(),
            next: AtomicUsize::new(0),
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
            share.drain(&run);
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;
    use std::collections::HashSet;
    use std::thread::ThreadId;

    thread_local! {
        /// Shares this thread joined as a helper.
        pub(super) static HELPED: Cell<usize> = const { Cell::new(0) };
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
                let guard = board.lock_helping(&lock).unwrap();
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
                    .wait_helping(&free, &released, |free| *free > 0)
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
}
