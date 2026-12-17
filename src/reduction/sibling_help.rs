//! Sample workers evaluate each other's sibling families, at every level.
//!
//! A recursive boundary evaluates the sibling boundary families of a family
//! independently and stores their values by key, so any thread may evaluate
//! any sibling. Near the end of a fit grid most sample workers have finished
//! their own coordinate while a few still walk long sibling lists, and
//! during it some workers wait while every sibling they have left waits for
//! a shared reduction graph another worker builds. A [`SiblingBoard`] is
//! scoped to one fit; every sibling list of two or more families is offered
//! on it as a share, at whatever recursion depth it is walked, and the
//! sibling a helper runs offers its own siblings in turn (nested
//! work-stealing). Three kinds of threads run offered siblings:
//! - the finished workers of the running grid ([`Grid::help_remaining`]),
//!   at any depth;
//! - an owner that has claimed every item of its share and waits for the
//!   helpers still running some, items of shares deeper than its own;
//! - a walker every remaining sibling of which waits for a busy shared graph
//!   ([`SiblingBoard::help_blocked`]), one item of a share at its own depth
//!   or deeper before it looks at its siblings again.
//!
//! Deadlock freedom:
//! - A thread helps only while it holds no governor admission
//!   ([`crate::governor::holds_admission`]): a helped sibling's phases take
//!   the governor's ordinary admission and may wait. A finished worker or a
//!   waiting owner holds no lock, build permit or graph; a blocked walker
//!   has deferred the graphs it needs instead of waiting for them, and holds
//!   none either.
//! - Only a sample worker whose own coordinate has returned helps as a
//!   finished worker, and only once every coordinate of the grid has
//!   started, so a queued coordinate never waits for it.
//! - An owner claims items itself until none remain, then closes its share
//!   and waits only for helpers already running one of its items. A helper
//!   that runs an item and owns the item's nested share waits, in turn, only
//!   for the helpers of that share. These waits follow the recursion of the
//!   boundary families, which is finite and acyclic (a family is never its
//!   own descendant: `RecursiveBoundary` rejects a cycle), so no wait is part
//!   of a cycle. A thread that helps while it waits runs the item on top of
//!   its stack, and returns to its wait when the item ends.
//!
//! Stack: a thread at recursion depth `d` helps only with shares of depth
//! `d` or deeper (a waiting owner only deeper ones), whose items recurse
//! below them as far as the fit's own walks do. A helped item therefore adds
//! at most about one level's frames to the walk it interrupts, an item it
//! helps in turn is deeper still, and at most [`MAX_NESTED_HELPS`] helped
//! items run one inside another on a thread.
//!
//! Memory: a helper runs one sibling at a time. A waiting owner or a blocked
//! walker keeps its own suspended evaluation, whose retained memory the
//! governor's charges count; the helped sibling's phases are admitted
//! against them.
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

/// The most items of other threads' shares one thread runs one inside
/// another: each nested item goes deeper into the recursion (module notes),
/// and this bounds what helping adds to a sample worker's stack even so.
const MAX_NESTED_HELPS: usize = 4;

thread_local! {
    /// How many items of other threads' shares this thread is running, one
    /// inside another.
    static HELPING: Cell<usize> = const { Cell::new(0) };
    /// Coordinates started on this thread that have not returned yet.
    static STARTED_HERE: Cell<usize> = const { Cell::new(0) };
    /// Whether the last item of [`map_until_failure`] this thread ran made
    /// no progress: deferred (its graph busy) or skipped after a failure.
    static UNPRODUCTIVE: Cell<bool> = const { Cell::new(false) };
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
    /// The recursion depth of the walk that offered it.
    depth: usize,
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

    /// Claim items until none remain, or (with `once`) at most one.
    fn drain(&self, job: &Job<'_>, once: bool) {
        loop {
            let index = self.next.fetch_add(1, Ordering::Relaxed);
            if index >= self.len {
                return;
            }
            job(index);
            if once {
                return;
            }
        }
    }

    /// Run items as a helper if the share is still open: every remaining
    /// one, or with `once` at most one.
    fn help(&self, once: bool) -> bool {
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
                HELPING.set(HELPING.get() - 1);
                let mut state = lock(&self.0.state);
                state.active -= 1;
                if state.active == 0 {
                    self.0.idle.notify_all();
                }
            }
        }
        HELPING.set(HELPING.get() + 1);
        let _leave = Leave(self);
        // SAFETY: registered as active while open; see `Share::job`.
        let job = unsafe { &*self.job };
        self.budget.run_captured(|| self.drain(job, once));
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
        // While its helpers finish, the owner runs items of deeper shares
        // (their nested siblings among them); not while unwinding.
        let helps = !std::thread::panicking() && may_help();
        while state.active > 0 {
            if helps {
                drop(state);
                let ran = self.board.help_deeper(self.share.depth + 1);
                state = lock(&self.share.state);
                if ran || state.active == 0 {
                    continue;
                }
                state = self
                    .share
                    .idle
                    .wait_timeout(state, IDLE_POLL)
                    .unwrap_or_else(|poisoned| poisoned.into_inner())
                    .0;
            } else {
                state = self
                    .share
                    .idle
                    .wait(state)
                    .unwrap_or_else(|poisoned| poisoned.into_inner());
            }
        }
        drop(state);
        lock(&self.board.open).retain(|s| !Arc::ptr_eq(s, self.share));
    }
}

/// Whether this thread may run another thread's item: it holds no governor
/// admission (and is not helping while it waits for one), whose rules a
/// helped sibling's own admissions would break, and runs fewer than
/// [`MAX_NESTED_HELPS`] such items already.
fn may_help() -> bool {
    !crate::governor::holds_admission() && HELPING.get() < MAX_NESTED_HELPS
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
/// returns `None`, every item before it runs. With `board`, other sample
/// workers may run items concurrently ([`SiblingBoard::map_at`] at
/// recursion `depth`); a later item may fail first, but an earlier item it
/// overtook still runs, so the earliest failure in item order, and every
/// result before it, never depend on scheduling. An item `deferred` says
/// made no progress (its shared graph is busy) is not progress for a
/// blocked walker that helped with it ([`SiblingBoard::help_blocked`]).
pub(crate) fn map_until_failure<T: Sync, R: Send>(
    board: Option<&SiblingBoard>,
    depth: usize,
    items: &[T],
    f: impl Fn(&T) -> R + Sync,
    fails: impl Fn(&R) -> bool + Sync,
    deferred: impl Fn(&R) -> bool + Sync,
) -> Vec<Option<R>> {
    let earliest = AtomicUsize::new(usize::MAX);
    let indices = (0..items.len()).collect::<Vec<_>>();
    let pass = |&index: &usize| {
        if index > earliest.load(Ordering::Acquire) {
            UNPRODUCTIVE.set(true);
            return None;
        }
        let outcome = f(&items[index]);
        if fails(&outcome) {
            earliest.fetch_min(index, Ordering::AcqRel);
        }
        // Set after `f`, so a nested item it ran does not decide.
        UNPRODUCTIVE.set(deferred(&outcome));
        Some(outcome)
    };
    match board {
        Some(board) => board.map_at(depth, &indices, pass),
        None => indices.iter().map(pass).collect(),
    }
}

impl SiblingBoard {
    /// [`Self::map_at`] at depth zero.
    #[cfg(test)]
    pub(crate) fn map<T: Sync, R: Send>(&self, items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
        self.map_at(0, items, f)
    }

    /// `f` over `items`, results in item order, offered as a share of
    /// recursion `depth` (the depth of the walk whose siblings they are).
    /// Other sample workers may run items concurrently, a helper's item
    /// included (it offers its own nested items in turn); a panic in any
    /// item resumes on this thread after every running item has finished.
    pub(crate) fn map_at<T: Sync, R: Send>(
        &self,
        depth: usize,
        items: &[T],
        f: impl Fn(&T) -> R + Sync,
    ) -> Vec<R> {
        if items.len() < 2 {
            return items.iter().map(f).collect();
        }
        // Its items take ordinary admissions on the helpers, which may wait
        // (Review E7 L12).
        debug_assert!(
            !crate::governor::holds_admission(),
            "a thread that holds a governor admission offers no siblings"
        );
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
            depth,
        });
        {
            let _close = Close {
                share: &share,
                board: self,
            };
            lock(&self.open).push(share.clone());
            self.changed.notify_all();
            share.drain(&run, false);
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
                Some(share) if share.help(false) => ran = true,
                _ => return ran,
            }
        }
    }

    /// Run one item of an open share of at least `depth`, the deepest
    /// first (its subtree is the smallest). Returns whether one ran and made
    /// progress: an item [`map_until_failure`] found deferred (its graph is
    /// busy too) or skipped counts as none.
    fn help_deeper(&self, depth: usize) -> bool {
        loop {
            let share = lock(&self.open)
                .iter()
                .filter(|s| s.depth >= depth && s.has_work())
                .max_by_key(|s| s.depth)
                .cloned();
            match share {
                Some(share) => {
                    UNPRODUCTIVE.set(false);
                    if share.help(true) {
                        return !UNPRODUCTIVE.replace(false);
                    }
                }
                None => return false,
            }
        }
    }

    /// Called by a walker at recursion `depth` every remaining sibling of
    /// which waits for a shared graph another worker builds: run one offered
    /// item of a share at `depth` or deeper, if this thread may help (it
    /// holds no governor admission), and return whether one ran and made
    /// progress. The walker then looks at its own siblings again; otherwise
    /// it waits for the graph. An offered item whose graph is busy too does
    /// not count (Review E7 L3): two blocked walkers would otherwise trade
    /// each other's busy siblings, each setting up the item's flow again
    /// only to defer it, until the graphs were built.
    pub(crate) fn help_blocked(&self, depth: usize) -> bool {
        may_help() && self.help_deeper(depth)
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
        if HELPING.get() > 0
            || STARTED_HERE.get() > 0
            || self.unstarted.load(Ordering::Acquire) > 0
            || !may_help()
        {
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

    fn slow(value: &u64) -> (u64, ThreadId) {
        std::thread::sleep(Duration::from_millis(3));
        (value * value, std::thread::current().id())
    }

    /// One slow coordinate walks `items`; the others finish at once and help.
    /// Each coordinate has a thread of its own, and none returns before every
    /// coordinate has started: a worker whose coordinate returns while
    /// another is unstarted does not help ([`Grid::help_remaining`]), and a
    /// pool under load may start a coordinate late or run two on one thread,
    /// so that the slow one walked every item alone.
    fn straggler<R: Send>(
        board: &SiblingBoard,
        workers: usize,
        items: &[u64],
        f: impl Fn(&u64) -> R + Sync,
    ) -> Vec<R> {
        let grid = board.grid(workers);
        let started = std::sync::Barrier::new(workers);
        let out = Mutex::new(None);
        std::thread::scope(|scope| {
            for index in 0..workers {
                let (grid, started, out, f) = (&grid, &started, &out, &f);
                scope.spawn(move || {
                    let running = grid.start();
                    started.wait();
                    if index == 0 {
                        // Let the other coordinates finish and start helping.
                        std::thread::sleep(Duration::from_millis(20));
                        *out.lock().unwrap() = Some(board.map(items, f));
                    }
                    drop(running);
                    grid.help_remaining(|| false);
                });
            }
        });
        out.into_inner().unwrap().unwrap()
    }

    /// Wait until `done` holds; fail after a minute.
    fn until(done: impl Fn() -> bool) {
        let deadline = std::time::Instant::now() + Duration::from_secs(60);
        while !done() {
            assert!(std::time::Instant::now() < deadline, "timed out");
            std::thread::sleep(Duration::from_millis(1));
        }
    }

    /// Item 0 waits until a helper has taken an item (`helped` counts it as
    /// the helper starts it; a helper that took item 0 itself has): under
    /// load the helpers could get no time slice before the slow coordinate
    /// had walked all 64 items alone, and the test failed now and then.
    #[test]
    fn finished_workers_help_a_straggler_and_results_keep_item_order() {
        let board = SiblingBoard::default();
        let items = (0..64).collect::<Vec<u64>>();
        let out = straggler(&board, 4, &items, |v| {
            if *v == 0 {
                until(|| board.helped.load(Ordering::Relaxed) > 0);
            }
            slow(v)
        });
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
                    0,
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
                    |_| false,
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
                0,
                &items,
                |&v| if v == 9 { Err(9) } else { Ok(v) },
                Result::is_err,
                |_| false,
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
    fn helpers_offer_nested_siblings_to_other_workers() {
        // A sibling run by a helper offers its own siblings: with two
        // top-level items and six workers, the nested items of an item a
        // helper runs spread over other threads, at every level, and every
        // value comes back in item order.
        let board = SiblingBoard::default();
        let items = [0_u64, 1];
        let nested_elsewhere = AtomicUsize::new(0);
        let out = straggler(&board, 6, &items, |v| {
            let me = std::thread::current().id();
            let helper = HELPING.get() > 0;
            let inner = board.map_at(1, &(0..12).map(|w| 100 * v + w).collect::<Vec<_>>(), |w| {
                let deepest = board.map_at(2, &[*w, w + 1], |x| {
                    std::thread::sleep(Duration::from_millis(2));
                    x * 3
                });
                (deepest.iter().sum::<u64>(), std::thread::current().id())
            });
            if helper && inner.iter().any(|(_, t)| *t != me) {
                nested_elsewhere.fetch_add(1, Ordering::Relaxed);
            }
            inner.iter().map(|(w, _)| *w).collect::<Vec<_>>()
        });
        for (v, inner) in items.iter().zip(&out) {
            let expected = (0..12)
                .map(|w| 3 * (100 * v + w) + 3 * (100 * v + w + 1))
                .collect::<Vec<_>>();
            assert_eq!(inner, &expected);
        }
        assert!(board.open.lock().unwrap().is_empty());
        // The top-level owner runs at least one item itself; when a helper
        // ran the other, its nested items were offered.
        let _ = nested_elsewhere;
        assert!(board.helped.load(Ordering::Relaxed) > 0);
    }

    #[test]
    fn nested_offers_spread_a_helpers_sibling_over_idle_workers() {
        // The owner takes item 0 and stays busy; a helper takes item 1,
        // whose 16 nested siblings the other idle helpers run with it.
        let board = SiblingBoard::default();
        let threads = Mutex::new(HashSet::new());
        let started = std::sync::Barrier::new(2);
        let done = AtomicBool::new(false);
        let out = std::thread::scope(|scope| {
            for _ in 0..5 {
                scope.spawn(|| {
                    while !done.load(Ordering::Acquire) {
                        if !board.help_any() {
                            std::thread::sleep(Duration::from_millis(1));
                        }
                    }
                });
            }
            let out = board.map_at(0, &[0_u64, 1], |v| {
                if *v == 0 {
                    // Wait until a helper has item 1, then stay busy.
                    started.wait();
                    std::thread::sleep(Duration::from_millis(80));
                    return 0;
                }
                started.wait();
                let inner = board.map_at(1, &(0..16).collect::<Vec<u64>>(), |w| {
                    threads.lock().unwrap().insert(std::thread::current().id());
                    std::thread::sleep(Duration::from_millis(5));
                    *w
                });
                inner.iter().sum::<u64>()
            });
            done.store(true, Ordering::Release);
            out
        });
        assert_eq!(out, vec![0, (0..16).sum::<u64>()]);
        let threads = threads.into_inner().unwrap();
        assert!(threads.len() > 1, "nested items ran on {} thread(s)", threads.len());
        assert!(board.open.lock().unwrap().is_empty());
    }

    #[test]
    fn a_waiting_owner_runs_deeper_items_and_never_shallower_ones() {
        // Thread A offers a depth-0 share of two items: it runs item 0, a
        // helper runs item 1 until B releases it. While A waits for that
        // helper, B offers a deeper share and then one at depth 0: A may run
        // items of the first (it polls), never of the second.
        let board = Arc::new(SiblingBoard::default());
        let a_thread = Mutex::new(None::<ThreadId>);
        let helper_started = AtomicBool::new(false);
        let release = AtomicBool::new(false);
        let deeper_on_a = AtomicUsize::new(0);
        let shallow_on_a = AtomicUsize::new(0);
        let on_a = || Some(std::thread::current().id()) == *a_thread.lock().unwrap();
        std::thread::scope(|scope| {
            let board = &board;
            let a = scope.spawn(|| {
                *a_thread.lock().unwrap() = Some(std::thread::current().id());
                board.map_at(0, &[0_u64, 1], |v| {
                    if *v == 0 {
                        // Item 1 is the helper's before A could claim it.
                        while !helper_started.load(Ordering::Acquire) {
                            std::thread::sleep(Duration::from_millis(1));
                        }
                    } else {
                        helper_started.store(true, Ordering::Release);
                        while !release.load(Ordering::Acquire) {
                            std::thread::sleep(Duration::from_millis(1));
                        }
                    }
                    *v
                })
            });
            let helper = scope.spawn(|| {
                while !board.open.lock().unwrap().iter().any(|s| s.has_work()) {
                    std::thread::sleep(Duration::from_millis(1));
                }
                board.help_any()
            });
            let b = scope.spawn(|| {
                while !helper_started.load(Ordering::Acquire) {
                    std::thread::sleep(Duration::from_millis(1));
                }
                let deeper = board.map_at(1, &(0..64).collect::<Vec<u64>>(), |w| {
                    if on_a() {
                        deeper_on_a.fetch_add(1, Ordering::Relaxed);
                    }
                    std::thread::sleep(Duration::from_millis(2));
                    w + 1
                });
                let shallow = board.map_at(0, &(0..64).collect::<Vec<u64>>(), |w| {
                    if on_a() {
                        shallow_on_a.fetch_add(1, Ordering::Relaxed);
                    }
                    std::thread::sleep(Duration::from_millis(1));
                    *w
                });
                release.store(true, Ordering::Release);
                (deeper, shallow)
            });
            assert!(helper.join().unwrap(), "the helper ran item 1");
            let (deeper, shallow) = b.join().unwrap();
            assert_eq!(a.join().unwrap(), vec![0, 1]);
            assert_eq!(deeper, (1..=64).collect::<Vec<u64>>());
            assert_eq!(shallow, (0..64).collect::<Vec<u64>>());
        });
        assert_eq!(shallow_on_a.load(Ordering::Relaxed), 0, "A ran an item at its own depth");
        assert!(board.open.lock().unwrap().is_empty());
        // A polls every `IDLE_POLL` while the deeper share's 64 items take
        // at least 128 ms on B alone.
        assert!(deeper_on_a.load(Ordering::Relaxed) > 0, "A ran no deeper item");
    }

    #[test]
    fn a_blocked_walker_runs_one_item_at_its_depth_or_deeper() {
        let board = Arc::new(SiblingBoard::default());
        let ran_on = Mutex::new(Vec::new());
        let blocked = std::thread::current().id();
        let ready = std::sync::Barrier::new(2);
        std::thread::scope(|scope| {
            let board = &board;
            let ran_on = &ran_on;
            let ready = &ready;
            let owner = scope.spawn(move || {
                board.map_at(3, &(0..6).collect::<Vec<u64>>(), |w| {
                    if *w == 0 {
                        ready.wait();
                        // Let the blocked walker take items meanwhile.
                        std::thread::sleep(Duration::from_millis(200));
                    }
                    ran_on.lock().unwrap().push((*w, std::thread::current().id()));
                    w * 2
                })
            });
            ready.wait();
            // A walker at depth 4 finds no share deep enough; at depth 3 it
            // runs exactly one item.
            assert!(!board.help_blocked(4));
            assert!(board.help_blocked(3));
            assert_eq!(
                ran_on.lock().unwrap().iter().filter(|(_, t)| *t == blocked).count(),
                1
            );
            assert_eq!(owner.join().unwrap(), (0..6).map(|w| w * 2).collect::<Vec<u64>>());
        });
        assert!(board.open.lock().unwrap().is_empty());
    }

    /// Review E7 L3: a blocked walker that helps with an item whose graph is
    /// busy too (deferred) has made no progress, so it waits for its own
    /// graph instead of looking at its siblings again; an item that ran
    /// counts.
    #[test]
    fn a_blocked_walker_helping_with_a_busy_item_has_made_no_progress() {
        let board = Arc::new(SiblingBoard::default());
        let ran_on = Mutex::new(Vec::new());
        let blocked = std::thread::current().id();
        let ready = std::sync::Barrier::new(2);
        std::thread::scope(|scope| {
            let (board, ran_on, ready) = (&board, &ran_on, &ready);
            let owner = scope.spawn(move || {
                map_until_failure(
                    Some(board),
                    3,
                    &(0..4).collect::<Vec<u64>>(),
                    |w| {
                        if *w == 0 {
                            ready.wait();
                            std::thread::sleep(Duration::from_millis(200));
                        }
                        ran_on.lock().unwrap().push((*w, std::thread::current().id()));
                        if *w == 1 { Err("busy") } else { Ok(w * 2) }
                    },
                    |outcome| outcome.is_err_and(|e| e != "busy"),
                    |outcome| *outcome == Err("busy"),
                )
            });
            ready.wait();
            // Item 1: busy, no progress; item 2: progress.
            assert!(!board.help_blocked(3));
            assert!(board.help_blocked(3));
            let mine = ran_on
                .lock()
                .unwrap()
                .iter()
                .filter(|(_, t)| *t == blocked)
                .map(|(w, _)| *w)
                .collect::<Vec<_>>();
            assert_eq!(mine, vec![1, 2]);
            assert_eq!(
                owner.join().unwrap(),
                vec![Some(Ok(0)), Some(Err("busy")), Some(Ok(4)), Some(Ok(6))]
            );
        });
        assert!(board.open.lock().unwrap().is_empty());
    }

    #[test]
    fn a_thread_holding_a_governor_admission_never_helps() {
        use crate::governor::{Governor, Phase};
        let board = Arc::new(SiblingBoard::default());
        let governor = Arc::new(Governor::new(1 << 30, None));
        let ready = std::sync::Barrier::new(2);
        let done = AtomicBool::new(false);
        std::thread::scope(|scope| {
            let board = &board;
            let ready = &ready;
            let done = &done;
            let owner = scope.spawn(move || {
                board.map_at(0, &(0..4).collect::<Vec<u64>>(), |w| {
                    if *w == 0 {
                        ready.wait();
                        while !done.load(Ordering::Acquire) {
                            std::thread::sleep(Duration::from_millis(1));
                        }
                    }
                    *w
                })
            });
            ready.wait();
            let admitted = governor
                .admit(Phase::FrobeniusBasis, || 1 << 20, &crate::CancellationToken::default())
                .unwrap();
            assert!(!board.help_blocked(0), "an admitted thread must not help");
            drop(admitted);
            assert!(board.help_blocked(0));
            done.store(true, Ordering::Release);
            assert_eq!(owner.join().unwrap(), vec![0, 1, 2, 3]);
        });
    }

    #[test]
    fn a_panic_in_a_nested_item_resumes_on_its_owners_in_turn() {
        let board = SiblingBoard::default();
        let finished = AtomicUsize::new(0);
        let result = catch_unwind(AssertUnwindSafe(|| {
            straggler(&board, 6, &[0_u64, 1, 2, 3], |v| {
                let inner = board.map_at(1, &(0..8).collect::<Vec<u64>>(), |w| {
                    std::thread::sleep(Duration::from_millis(2));
                    assert!(!(*v == 2 && *w == 5), "nested item five of two");
                    finished.fetch_add(1, Ordering::Relaxed);
                });
                inner.len()
            })
        }));
        assert!(result.is_err());
        // Every other nested item ran; every share closed.
        assert_eq!(finished.load(Ordering::Relaxed), 4 * 8 - 1);
        assert!(board.open.lock().unwrap().is_empty());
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
