//! Finished sample workers evaluate a straggling coordinate's sibling families.
//!
//! A recursive boundary evaluates the sibling boundary families of a family
//! independently and stores their values by key, so any thread may evaluate
//! any sibling. Near the end of a fit grid most sample workers have finished
//! their own coordinate while a few still walk long sibling lists. A
//! [`SiblingBoard`] is scoped to one fit and lets the finished workers of the
//! running grid ([`Grid`]) evaluate those remaining siblings.
//!
//! Deadlock freedom:
//! - Only a sample worker whose own coordinate has returned helps, and only
//!   once every coordinate of the grid has started. It holds no lock, build
//!   permit or flow, and no queued coordinate depends on it.
//! - A sibling running on a helper never offers its own siblings; it walks
//!   them itself. An owner therefore waits only for helpers, and a helper
//!   never waits for anything on this board.
//! - The owner claims items itself until none remain, then closes the share
//!   and waits only for helpers already running one of its items, never for
//!   a helper that has not started.
//!
//! Memory: a helper runs one sibling at a time on a thread that holds no
//! working set of its own, so at most one evaluation per sample worker runs.
//!
//! Determinism: results are kept per item and returned in item order; a
//! sibling's values do not depend on the thread that evaluates it.
use std::cell::Cell;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard};
use std::time::Duration;
use symbolica::utils::resources::ResourceBudget;

/// How long an idle helper sleeps between looks for offered work, as a
/// backstop for notifications it may have missed.
const IDLE_POLL: Duration = Duration::from_millis(20);

thread_local! {
    /// Whether this thread is running an item of another thread's share.
    static HELPING: Cell<bool> = const { Cell::new(false) };
    /// Coordinates started on this thread that have not returned yet.
    static STARTED_HERE: Cell<usize> = const { Cell::new(0) };
}

type Job<'a> = dyn Fn(usize) + Sync + 'a;

#[derive(Default)]
struct State {
    closed: bool,
    active: usize,
}

/// One sibling list, owned by the thread walking it.
struct Share {
    /// The owner's per-item closure with its lifetime erased.
    ///
    /// SAFETY: only dereferenced by a thread registered in `state.active`
    /// while `state.closed` was false. The owner closes the share and waits
    /// until `active` is zero before the closure's borrows end, on every path
    /// including unwinding ([`Close`]).
    job: *const Job<'static>,
    len: usize,
    next: AtomicUsize,
    state: Mutex<State>,
    idle: Condvar,
    budget: ResourceBudget,
}

// SAFETY: `job` is `Sync` and is only shared under the protocol above.
unsafe impl Send for Share {}
unsafe impl Sync for Share {}

fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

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

    /// Run items as a helper if the share is still open.
    fn help(&self) -> bool {
        {
            let mut state = lock(&self.state);
            if state.closed || !self.has_work() {
                return false;
            }
            state.active += 1;
        }
        struct Leave<'a>(&'a Share);
        impl Drop for Leave<'_> {
            fn drop(&mut self) {
                HELPING.set(false);
                let mut state = lock(&self.0.state);
                state.active -= 1;
                if state.active == 0 {
                    self.0.idle.notify_all();
                }
            }
        }
        HELPING.set(true);
        let _leave = Leave(self);
        // SAFETY: registered as active while open; see `Share::job`.
        let job = unsafe { &*self.job };
        self.budget.run_captured(|| self.drain(job));
        true
    }
}

/// Closes a share and waits for its running helpers, also when unwinding.
struct Close<'a> {
    share: &'a Arc<Share>,
    board: &'a SiblingBoard,
}

impl Drop for Close<'_> {
    fn drop(&mut self) {
        let mut state = lock(&self.share.state);
        state.closed = true;
        while state.active > 0 {
            state = self
                .share
                .idle
                .wait(state)
                .unwrap_or_else(|poisoned| poisoned.into_inner());
        }
        drop(state);
        lock(&self.board.open).retain(|s| !Arc::ptr_eq(s, self.share));
    }
}

/// Fit-scoped offers of sibling families to finished sample workers.
#[derive(Default)]
pub(crate) struct SiblingBoard {
    open: Mutex<Vec<Arc<Share>>>,
    changed: Condvar,
    /// Items run by helpers, for tests.
    #[cfg(test)]
    pub(crate) helped: AtomicUsize,
}

/// `f` over `items` in item order, stopping at the first failure as a
/// sequential walk would: an item after the earliest failure seen so far
/// returns `None`, every item before it runs. With `board`, finished sample
/// workers may run items concurrently; a later item may fail first, but an
/// earlier item it overtook still runs, so the earliest failure in item
/// order, and every result before it, never depend on scheduling.
pub(crate) fn map_until_failure<T: Sync, R: Send>(
    board: Option<&SiblingBoard>,
    items: &[T],
    f: impl Fn(&T) -> R + Sync,
    fails: impl Fn(&R) -> bool + Sync,
) -> Vec<Option<R>> {
    let earliest = AtomicUsize::new(usize::MAX);
    let indices = (0..items.len()).collect::<Vec<_>>();
    let pass = |&index: &usize| {
        if index > earliest.load(Ordering::Acquire) {
            return None;
        }
        let outcome = f(&items[index]);
        if fails(&outcome) {
            earliest.fetch_min(index, Ordering::AcqRel);
        }
        Some(outcome)
    };
    match board {
        Some(board) => board.map(&indices, pass),
        None => indices.iter().map(pass).collect(),
    }
}

impl SiblingBoard {
    /// `f` over `items`, results in item order. Finished sample workers may
    /// run items concurrently; a panic in any item resumes on this thread
    /// after every running item has finished. A thread that is itself
    /// helping runs every item in order.
    pub(crate) fn map<T: Sync, R: Send>(&self, items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
        if items.len() < 2 || HELPING.get() {
            return items.iter().map(f).collect();
        }
        type Slot<R> = Mutex<Option<std::thread::Result<R>>>;
        let slots: Vec<Slot<R>> = items.iter().map(|_| Mutex::new(None)).collect();
        let owner = std::thread::current().id();
        let run = |index: usize| {
            #[cfg(test)]
            if std::thread::current().id() != owner {
                self.helped.fetch_add(1, Ordering::Relaxed);
            }
            #[cfg(not(test))]
            let _ = owner;
            let outcome = catch_unwind(AssertUnwindSafe(|| f(&items[index])));
            *lock(&slots[index]) = Some(outcome);
        };
        let job: *const Job<'_> = &run;
        // SAFETY: see `Share::job`; `_close` below ends every use before
        // `run` and its borrows go out of scope.
        let job = unsafe { std::mem::transmute::<*const Job<'_>, *const Job<'static>>(job) };
        let share = Arc::new(Share {
            job,
            len: items.len(),
            next: AtomicUsize::new(0),
            state: Mutex::new(State::default()),
            idle: Condvar::new(),
            budget: ResourceBudget::capture_current(),
        });
        {
            let _close = Close {
                share: &share,
                board: self,
            };
            lock(&self.open).push(share.clone());
            self.changed.notify_all();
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

    /// Run items of any open share. Returns whether any item ran.
    fn help_any(&self) -> bool {
        let mut ran = false;
        loop {
            let share = lock(&self.open).iter().find(|s| s.has_work()).cloned();
            match share {
                Some(share) if share.help() => ran = true,
                _ => return ran,
            }
        }
    }

    /// Track the coordinates of one grid of `samples` coordinates.
    pub(crate) fn grid(&self, samples: usize) -> Grid<'_> {
        Grid {
            board: self,
            unstarted: AtomicUsize::new(samples),
            running: AtomicUsize::new(0),
        }
    }

    fn notify(&self) {
        let _open = lock(&self.open);
        self.changed.notify_all();
    }
}

/// The coordinates of one grid evaluated by a fit's sample workers.
pub(crate) struct Grid<'a> {
    board: &'a SiblingBoard,
    unstarted: AtomicUsize,
    running: AtomicUsize,
}

/// A started coordinate; it counts as running until dropped, on the thread
/// that started it.
pub(crate) struct Running<'a, 'b>(&'b Grid<'a>, std::marker::PhantomData<*const ()>);

impl Drop for Running<'_, '_> {
    fn drop(&mut self) {
        STARTED_HERE.set(STARTED_HERE.get() - 1);
        self.0.running.fetch_sub(1, Ordering::AcqRel);
        self.0.board.notify();
    }
}

impl<'a> Grid<'a> {
    /// Mark one coordinate as started.
    pub(crate) fn start(&self) -> Running<'a, '_> {
        self.running.fetch_add(1, Ordering::AcqRel);
        self.unstarted.fetch_sub(1, Ordering::AcqRel);
        STARTED_HERE.set(STARTED_HERE.get() + 1);
        Running(self, std::marker::PhantomData)
    }

    /// Called by a worker whose own coordinate has returned: while other
    /// coordinates of this grid run, evaluate their offered siblings, and
    /// otherwise the leaf work offered by `other` (which returns whether it
    /// ran any). Returns at once while coordinates remain to be started, so
    /// a queued coordinate never waits for a helping worker, and on a thread
    /// that is still inside another coordinate (one it was running when a
    /// nested wait let it take this one), which only this thread can finish.
    pub(crate) fn help_remaining(&self, other: impl Fn() -> bool) {
        if HELPING.get() || STARTED_HERE.get() > 0 || self.unstarted.load(Ordering::Acquire) > 0 {
            return;
        }
        let board = self.board;
        let done = || self.running.load(Ordering::Acquire) == 0;
        loop {
            if done() {
                return;
            }
            if board.help_any() || other() {
                continue;
            }
            let open = lock(&board.open);
            if done() || open.iter().any(|s| s.has_work()) {
                continue;
            }
            drop(
                board
                    .changed
                    .wait_timeout(open, IDLE_POLL)
                    .unwrap_or_else(|poisoned| poisoned.into_inner()),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    use std::sync::atomic::AtomicBool;
    use std::thread::ThreadId;

    fn pool(threads: usize) -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
    }

    fn slow(value: &u64) -> (u64, ThreadId) {
        std::thread::sleep(Duration::from_millis(3));
        (value * value, std::thread::current().id())
    }

    /// One slow coordinate walks `items`; the others finish at once and help.
    fn straggler<R: Send>(
        board: &SiblingBoard,
        workers: usize,
        items: &[u64],
        f: impl Fn(&u64) -> R + Sync,
    ) -> Vec<R> {
        use rayon::prelude::*;
        let grid = board.grid(workers);
        let out = Mutex::new(None);
        pool(workers).install(|| {
            (0..workers).into_par_iter().for_each(|index| {
                let running = grid.start();
                if index == 0 {
                    // Let the other coordinates finish and start helping.
                    std::thread::sleep(Duration::from_millis(20));
                    *out.lock().unwrap() = Some(board.map(items, &f));
                }
                drop(running);
                grid.help_remaining(|| false);
            })
        });
        out.into_inner().unwrap().unwrap()
    }

    #[test]
    fn finished_workers_help_a_straggler_and_results_keep_item_order() {
        let board = SiblingBoard::default();
        let items = (0..64).collect::<Vec<u64>>();
        let out = straggler(&board, 4, &items, slow);
        assert_eq!(
            out.iter().map(|(v, _)| *v).collect::<Vec<_>>(),
            items.iter().map(|v| v * v).collect::<Vec<_>>()
        );
        let threads = out.iter().map(|(_, t)| *t).collect::<HashSet<_>>();
        assert!(threads.len() > 1, "{threads:?}");
        assert!(board.helped.load(Ordering::Relaxed) > 0);
        assert!(board.open.lock().unwrap().is_empty());
    }

    #[test]
    fn a_later_sibling_failing_first_never_hides_an_earlier_failure() {
        // Item 9 fails slowly, item 10 at once. A helper running item 10
        // finishes first, yet the walk reports item 9, and every item before
        // it ran, as a sequential walk would.
        for _ in 0..8 {
            let board = SiblingBoard::default();
            let items = (0..24).collect::<Vec<u64>>();
            let out = straggler(&board, 6, &[0], |_| {
                map_until_failure(
                    Some(&board),
                    &items,
                    |&v| match v {
                        9 => {
                            std::thread::sleep(Duration::from_millis(60));
                            Err(9)
                        }
                        10 => Err(10),
                        v => {
                            std::thread::sleep(Duration::from_millis(2));
                            Ok(v)
                        }
                    },
                    Result::is_err,
                )
            })
            .pop()
            .unwrap();
            for (index, outcome) in out.iter().enumerate().take(9) {
                assert_eq!(outcome, &Some(Ok(index as u64)));
            }
            assert_eq!(out[9], Some(Err(9)));
            let first = out.iter().flatten().find(|o| o.is_err()).cloned();
            assert_eq!(first, Some(Err(9)));
            // Without a board the walk stops right after the failure.
            let alone = map_until_failure(
                None,
                &items,
                |&v| if v == 9 { Err(9) } else { Ok(v) },
                Result::is_err,
            );
            assert!(alone[10..].iter().all(Option::is_none));
            assert_eq!(alone[9], Some(Err(9)));
        }
    }

    #[test]
    fn without_helpers_the_owner_runs_every_item_in_order() {
        let board = SiblingBoard::default();
        let order = Mutex::new(Vec::new());
        let out = board.map(&[3_u64, 1, 2], |v| {
            order.lock().unwrap().push(*v);
            v * 10
        });
        assert_eq!(out, vec![30, 10, 20]);
        assert_eq!(*order.lock().unwrap(), vec![3, 1, 2]);
        assert_eq!(board.helped.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn a_worker_does_not_help_while_coordinates_remain_unstarted() {
        let board = SiblingBoard::default();
        let grid = board.grid(2);
        let running = grid.start();
        // One coordinate is still queued: return at once, even though the
        // started coordinate is running.
        grid.help_remaining(|| panic!("must not look for work"));
        drop(running);
    }

    #[test]
    fn a_worker_inside_another_coordinate_does_not_help() {
        let board = SiblingBoard::default();
        let grid = board.grid(2);
        // A nested wait inside the outer coordinate let this thread take the
        // last queued one. Only this thread can finish the outer one, so
        // waiting for it would never return.
        let outer = grid.start();
        let inner = grid.start();
        drop(inner);
        grid.help_remaining(|| panic!("must not look for work"));
        drop(outer);
        // With no coordinate left on this thread or running, it returns.
        grid.help_remaining(|| false);
    }

    #[test]
    fn helpers_walk_nested_siblings_themselves() {
        // A sibling run by a helper offers nothing: its nested list runs in
        // order on that helper, so no helper ever waits for another.
        let board = SiblingBoard::default();
        let items = (0..16).collect::<Vec<u64>>();
        let out = straggler(&board, 4, &items, |v| {
            let helper = HELPING.get();
            let inner = board.map(&[*v, v + 1, v + 2], |w| {
                std::thread::sleep(Duration::from_millis(1));
                (w * 2, std::thread::current().id())
            });
            let me = std::thread::current().id();
            assert!(!helper || inner.iter().all(|(_, t)| *t == me));
            inner.iter().map(|(w, _)| *w).sum::<u64>()
        });
        assert_eq!(
            out,
            items.iter().map(|v| 2 * (3 * v + 3)).collect::<Vec<_>>()
        );
    }

    #[test]
    fn errors_return_per_item_and_a_failure_stops_later_claims() {
        let board = SiblingBoard::default();
        let items = (0..48).collect::<Vec<u64>>();
        let failed = AtomicBool::new(false);
        let out = straggler(&board, 4, &items, |v| {
            if failed.load(Ordering::Acquire) {
                return None;
            }
            std::thread::sleep(Duration::from_millis(2));
            if *v == 9 {
                failed.store(true, Ordering::Release);
                return Some(Err(format!("item {v}")));
            }
            Some(Ok(*v))
        });
        // Every item before the failure ran; the first error is item 9.
        let first = out.iter().position(|r| matches!(r, Some(Err(_)))).unwrap();
        assert_eq!(first, 9);
        assert!(out[..9].iter().all(|r| matches!(r, Some(Ok(_)))));
        assert!(out.iter().any(Option::is_none));
    }

    #[test]
    fn a_panicking_item_resumes_on_the_owner_after_helpers_finish() {
        let board = SiblingBoard::default();
        let items = (0..32).collect::<Vec<u64>>();
        let finished = AtomicUsize::new(0);
        let result = catch_unwind(AssertUnwindSafe(|| {
            straggler(&board, 4, &items, |v| {
                std::thread::sleep(Duration::from_millis(2));
                assert!(*v != 5, "item five");
                finished.fetch_add(1, Ordering::Relaxed);
            })
        }));
        assert!(result.is_err());
        assert_eq!(finished.load(Ordering::Relaxed), items.len() - 1);
        assert!(board.open.lock().unwrap().is_empty());
    }
}
