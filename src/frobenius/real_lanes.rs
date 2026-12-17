//! Spare sample workers evaluate eigenspaces of the fixed-width recurrence
//! ahead of the thread that hands them to the sink (E7.1, lane parallelism).
//!
//! The eigenspaces of a basis are independent recurrences over the same
//! read-only setup: each reads the rows, the prepared exponents and its own
//! leading vectors, and writes only its own columns. What they share with
//! the evaluation is
//! - the resonant eliminations it keeps
//!   ([`crate::frobenius::resonant::ResonantFactors`]): a helper's eigenspace
//!   keeps its own, which give the same bits as the evaluation's but for
//!   the sign of a zero part ([`crate::frobenius::resonant::Elimination`]),
//!   which the fixed-width values do not keep ([`Real::from_mpfr`]);
//! - the exact resonant structures of the preparation, exact whichever
//!   thread builds them, behind their own lock;
//! - the evaluation's admission, whose checks depend on the checks made
//!   before them; and the sink, which takes every order in the serial
//!   sequence.
//!
//! So a helper evaluates an eigenspace into a recording: the fixed-width
//! orders and finished columns it hands on, and the admission checks it
//! makes, recorded (each passes for now). This thread hands the
//! eigenspaces on in order: its own straight into the sink, and a helper's
//! by first making the recorded checks on the evaluation's admission, in
//! their order. Up to the first check that fails, a recording is the
//! serial evaluation of its eigenspace, so if every check passes the
//! serial evaluation made the same checks with the same outcome and the
//! same calls: they go to the sink. If one fails, this thread evaluates the
//! eigenspace itself, as the serial recurrence does, from an admission in
//! the state the serial checks leave it (an admission keeps the widest
//! column seen, or the last one, which the eigenspace's own first check
//! sets). The sink therefore receives exactly the serial calls, bit for
//! bit, and the evaluation returns the serial error. (A sink that fails
//! while a recording is handed on ends the evaluation with its error; the
//! sinks of the recurrence take every well-formed sequence.)
//!
//! Helpers are the fit's idle and blocked sample workers
//! ([`crate::native::parallel::Board`]); without any, this thread evaluates
//! every eigenspace itself, as before. A helper takes an eigenspace only
//! if the fit's governor has room now for its resonant eliminations, the
//! transient storage of its resonant solves
//! ([`crate::governor::estimate::stream_work`]) and its recording
//! ([`crate::governor::Governor::try_charge`]); the recording's charge
//! follows it until it is handed on. Without room it declines the
//! eigenspace, which stays open for a later helper or this thread, and
//! stops taking eigenspaces of this evaluation
//! ([`crate::native::parallel::Workers::map_declining`]). (Review E7 M1:
//! a refused helper used to leave its eigenspace to this thread and claim
//! the next, so one refusal, which comes whenever any admission waits in
//! the governor, swept every remaining eigenspace to this thread in
//! microseconds.) This thread evaluates every open eigenspace it reaches
//! itself. Helpers never wait for this thread, and this thread waits only for
//! the eigenspaces helpers have started. A panic in a helper's eigenspace
//! resumes on this thread when it reaches that eigenspace; after a failure,
//! a panic or a cancellation no further eigenspace is handed on or started.
use super::*;
use crate::governor::{Charge, Governor, Phase};
use std::any::Any;
use std::sync::{Arc, Condvar, Mutex, MutexGuard};

/// The least number of components for which eigenspaces are offered: the
/// recurrences of smaller systems take less than the offer costs.
pub(super) const MIN_COMPONENTS: usize = 24;

/// The most helpers that evaluate eigenspaces of one evaluation at once.
const HELPERS: usize = 15;

/// The share of an evaluation's cache of resonant eliminations
/// ([`crate::frobenius::resonant::factor_cache_limit`]) a helper's eigenspace
/// keeps: a quarter, four eliminations of the full system, enough for the
/// columns of an eigenspace at an order to share theirs.
const HELPER_CACHE_SHARE: u128 = 4;

/// Evaluate one eigenspace into a sink, on a domain.
pub(super) type Eigenspace<'e> = dyn Fn(usize, &NumericalDomain<'_>, &mut Vec<u64>, &mut dyn BasisSink) -> std::result::Result<(), Stop>
    + Sync
    + 'e;

/// A call an eigenspace evaluated ahead made, in order.
enum Event {
    /// `NumericalAdmission::column`, not yet made.
    Column {
        dimension: usize,
        order: usize,
        logs: usize,
    },
    /// `NumericalAdmission::matrix`, not yet made.
    Matrix { dimension: usize },
    /// [`BasisSink::real_order`], its rows' words.
    Order {
        column: usize,
        k: usize,
        logs: usize,
        words: Vec<u64>,
    },
    /// [`BasisSink::column`].
    Finished { column: usize },
}

/// An eigenspace evaluated ahead: its calls, how it ended, and the charge
/// of what it holds.
struct Recording {
    events: Vec<Event>,
    end: std::result::Result<(), Stop>,
    _charge: Option<Charge>,
}

enum Slot {
    /// Not taken by any thread: a helper may take it until this thread
    /// reaches it and evaluates it itself.
    Open,
    /// Taken by a helper, which evaluates it (or declines it, opening it
    /// again).
    Running,
    Recorded(Recording),
    Panicked(Box<dyn Any + Send>),
    /// Handed to the sink.
    Handed,
}

struct State {
    slots: Vec<Slot>,
    /// No further eigenspace is started (a failure, a panic).
    stopped: bool,
}

/// What helpers and this thread share.
struct Shared {
    state: Mutex<State>,
    changed: Condvar,
}

impl Shared {
    fn lock(&self) -> MutexGuard<'_, State> {
        self.state.lock().unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    fn set(&self, index: usize, slot: Slot) {
        self.lock().slots[index] = slot;
        self.changed.notify_all();
    }

    fn stop(&self) {
        self.lock().stopped = true;
        self.changed.notify_all();
    }

    /// Wait until a helper takes eigenspace `index` (its slot is no longer
    /// open), the share stops, or `limit` passes.
    #[cfg(test)]
    fn await_taken(&self, index: usize, limit: std::time::Duration) {
        let deadline = std::time::Instant::now() + limit;
        let mut state = self.lock();
        while matches!(state.slots[index], Slot::Open) && !state.stopped && std::time::Instant::now() < deadline {
            state = self
                .changed
                .wait_timeout(state, std::time::Duration::from_millis(5))
                .unwrap_or_else(|poisoned| poisoned.into_inner())
                .0;
        }
    }
}

/// Stops the share when this thread unwinds out of an eigenspace.
struct StopOnUnwind<'s>(&'s Shared);

impl Drop for StopOnUnwind<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.stop();
        }
    }
}

/// The calls of a helper's eigenspace, recorded: its sink and its
/// admission's checks, in one sequence, and the charge of their bytes.
struct Recorder {
    events: std::cell::RefCell<Vec<Event>>,
    /// Bytes of the recorded orders.
    bytes: std::cell::Cell<usize>,
    /// Bytes charged besides them while it evaluates (its eliminations and
    /// resonant solves).
    cache: usize,
    charge: std::cell::RefCell<Option<Charge>>,
}

impl Recorder {
    /// Count `bytes` more recorded, charging past what is charged.
    fn grow(&self, bytes: usize) {
        let recorded = self.bytes.get() + bytes;
        self.bytes.set(recorded);
        if let Some(charge) = self.charge.borrow_mut().as_mut() {
            let needed = self.cache + recorded;
            if needed > charge.bytes() {
                // Grow by half again, not order by order.
                charge.resize(needed + recorded / 2);
            }
        }
    }
}

impl DeferredChecks for Recorder {
    fn column(&self, dimension: usize, order: usize, logs: usize) {
        self.events.borrow_mut().push(Event::Column {
            dimension,
            order,
            logs,
        });
    }

    fn matrix(&self, dimension: usize) {
        self.events.borrow_mut().push(Event::Matrix { dimension });
    }
}

struct RecordingSink<'r>(&'r Recorder);

impl BasisSink for RecordingSink<'_> {
    fn order(&mut self, _: usize, _: usize, _: &[Vec<C>]) -> Result<()> {
        unreachable!("the fixed-width recurrence hands on fixed-width orders")
    }

    fn column(&mut self, column: usize) -> Result<()> {
        self.0.events.borrow_mut().push(Event::Finished { column });
        Ok(())
    }

    fn real_order(&mut self, column: usize, k: usize, rows: &RealRows<'_>) -> Result<()> {
        let words = rows.words().to_vec();
        self.0.grow(words.len() * std::mem::size_of::<u64>() + std::mem::size_of::<Event>());
        self.0.events.borrow_mut().push(Event::Order {
            column,
            k,
            logs: rows.logs(),
            words,
        });
        Ok(())
    }
}

/// A value only the thread that made it reads, shared with helpers that
/// never do (this thread's domain and sink inside the share's closure).
struct OwnerOnly<T> {
    value: T,
    thread: std::thread::ThreadId,
}

// SAFETY: `get` checks that only the thread that made the value reads it,
// so no two threads ever access it; helpers only hold the reference.
unsafe impl<T> Sync for OwnerOnly<T> {}

impl<T> OwnerOnly<T> {
    fn new(value: T) -> Self {
        Self {
            value,
            thread: std::thread::current().id(),
        }
    }

    fn get(&self) -> &T {
        assert_eq!(
            std::thread::current().id(),
            self.thread,
            "an owner-only value read on a helper"
        );
        &self.value
    }
}

/// This thread's part: its domain, sink and buffer, the first eigenspace
/// not yet handed on, and the first failure.
struct Owner<'d, 's, 'a> {
    domain: &'d NumericalDomain<'a>,
    sink: &'s mut dyn BasisSink,
    words: Vec<u64>,
    handed: usize,
    failure: Option<Stop>,
}

/// What evaluating eigenspaces ahead needs of the evaluation.
pub(super) struct Lanes<'e> {
    pub(super) prepared: &'e PreparedFrobenius,
    pub(super) setup_n: usize,
    pub(super) limbs: usize,
    pub(super) bits: u32,
    pub(super) order: usize,
    pub(super) span: usize,
    pub(super) context: &'e RunContext,
}

/// Hand every eigenspace to `sink` in order, as [`super::recurrence`]
/// evaluates them one after another; spare workers of the fit evaluate
/// eigenspaces ahead when the system is large enough.
pub(super) fn eigenspaces(
    lanes: &Lanes<'_>,
    domain: &NumericalDomain<'_>,
    eigenspace: &Eigenspace<'_>,
    sink: &mut dyn BasisSink,
) -> std::result::Result<(), Stop> {
    let count = lanes.prepared.eigenspaces.len();
    let board = board(lanes.context).filter(|_| lanes.setup_n >= min_components() && count >= 2);
    let Some(board) = board else {
        let mut words = Vec::new();
        for index in 0..count {
            eigenspace(index, domain, &mut words, sink)?;
        }
        return Ok(());
    };
    let shared = Shared {
        state: Mutex::new(State {
            slots: (0..count).map(|_| Slot::Open).collect(),
            stopped: false,
        }),
        changed: Condvar::new(),
    };
    let governor = lanes
        .context
        .symbolic_dags()
        .map(|dags| dags.governor().clone());
    let owner = OwnerOnly::new(std::cell::RefCell::new(Owner {
        domain,
        sink,
        words: Vec::new(),
        handed: 0,
        failure: None,
    }));
    let helper = HelperDomain::of(domain, lanes.setup_n);
    #[cfg(test)]
    let hooks = TestHooks::here();
    let items = (0..count).collect::<Vec<_>>();
    let workers = crate::native::parallel::Workers::new(Some(&board), HELPERS);
    workers.map_declining(&items, |&index, on_helper| {
        if on_helper {
            #[cfg(test)]
            let _hooks = hooks.install();
            ahead(&shared, &helper, lanes, index, governor.as_ref(), eigenspace)
        } else {
            #[cfg(test)]
            if let Some(awaited) = hooks::LANE_OWNER_AWAITS.with(std::cell::Cell::get)
                && index < awaited
                && owner.get().borrow().handed == 0
            {
                shared.await_taken(awaited, std::time::Duration::from_secs(60));
            }
            let _stop = StopOnUnwind(&shared);
            hand_on(&shared, &mut *owner.get().borrow_mut(), index + 1, lanes, eigenspace);
            Some(())
        }
    });
    let mut owner = owner.value.into_inner();
    {
        let _stop = StopOnUnwind(&shared);
        hand_on(&shared, &mut owner, count, lanes, eigenspace);
    }
    match owner.failure {
        Some(stop) => Err(stop),
        None => Ok(()),
    }
}

/// [`MIN_COMPONENTS`], or the tests' own.
fn min_components() -> usize {
    #[cfg(test)]
    if let Some(min) = hooks::LANE_MIN_COMPONENTS.with(std::cell::Cell::get) {
        return min;
    }
    MIN_COMPONENTS
}

/// The fit's board, where helpers are offered work; tests install one.
fn board(context: &RunContext) -> Option<Arc<crate::native::parallel::Board>> {
    #[cfg(test)]
    if let Some(board) = hooks::LANE_BOARD.with(|board| board.borrow().clone()) {
        return Some(board);
    }
    context.symbolic_dags().map(|dags| dags.board().clone())
}

/// The bytes a helper's recording of eigenspace `index` takes at least:
/// every order of its columns with one log power. A recording that grows
/// past it charges more as it grows ([`Recorder::grow`]).
fn least_recording(lanes: &Lanes<'_>, index: usize) -> usize {
    let columns = lanes.prepared.eigenspaces[index].leading.len();
    let orders = lanes.order + lanes.span + 1;
    columns
        .saturating_mul(orders)
        .saturating_mul(
            lanes.setup_n * (lanes.limbs + 2) * std::mem::size_of::<u64>()
                + std::mem::size_of::<Event>(),
        )
}

/// On a helper: evaluate eigenspace `index` into a recording, if it is
/// still open, nothing has stopped and the governor has room for it now.
/// `None` declines it: there is no room now, and it stays open for a later
/// helper or this thread (Review E7 M1).
fn ahead(
    shared: &Shared,
    helper: &HelperDomain<'_>,
    lanes: &Lanes<'_>,
    index: usize,
    governor: Option<&Arc<Governor>>,
    eigenspace: &Eigenspace<'_>,
) -> Option<()> {
    {
        let mut state = shared.lock();
        // This thread evaluates it (or no further eigenspace is handed on).
        if state.stopped || lanes.context.cancellation.is_cancelled() || !matches!(state.slots[index], Slot::Open) {
            return Some(());
        }
        state.slots[index] = Slot::Running;
    }
    // Its eliminations and resonant solves, held while it evaluates. The
    // slot is running from here on: a panic while pricing or charging it
    // marks it panicked, so the evaluating thread resumes the panic when it
    // reaches the eigenspace instead of waiting for a slot that never
    // finishes (Review E8 Low 9).
    let charged = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        #[cfg(test)]
        if hooks::CHARGE_PANIC_AT.with(std::cell::Cell::get) == Some(index) {
            panic!("charge {index} panicked");
        }
        let columns = lanes.prepared.eigenspaces[index].leading.len();
        let cache = usize::try_from(helper.cache)
            .unwrap_or(usize::MAX)
            .saturating_add(crate::governor::estimate::stream_work(lanes.setup_n, columns, helper.p));
        match governor {
            Some(governor) => {
                let bytes = cache.saturating_add(least_recording(lanes, index));
                governor
                    .try_charge(Phase::FrobeniusStream, bytes)
                    .map(|charge| (cache, Some(charge)))
            }
            None => Some((cache, None)),
        }
    }));
    let (cache, charge) = match charged {
        Ok(Some(charged)) => charged,
        Ok(None) => {
            shared.set(index, Slot::Open);
            return None;
        }
        Err(panic) => {
            shared.set(index, Slot::Panicked(panic));
            return Some(());
        }
    };
    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let recorder = Recorder {
            events: Default::default(),
            bytes: Default::default(),
            cache,
            charge: std::cell::RefCell::new(charge),
        };
        let end = {
            let domain = helper.domain(&recorder);
            let mut words = Vec::new();
            eigenspace(index, &domain, &mut words, &mut RecordingSink(&recorder))
        };
        // The cache went with the domain: keep the recording's bytes.
        let mut charge = recorder.charge.into_inner();
        if let Some(charge) = &mut charge {
            charge.resize(recorder.bytes.get());
        }
        Recording {
            events: recorder.events.into_inner(),
            end,
            _charge: charge,
        }
    }));
    shared.set(
        index,
        match outcome {
            Ok(recording) => Slot::Recorded(recording),
            Err(panic) => Slot::Panicked(panic),
        },
    );
    Some(())
}

/// On this thread: hand on every eigenspace before `until`, in order,
/// evaluating each open one itself and waiting for those helpers still
/// evaluate. Stops at the first failure.
fn hand_on(
    shared: &Shared,
    owner: &mut Owner<'_, '_, '_>,
    until: usize,
    lanes: &Lanes<'_>,
    eigenspace: &Eigenspace<'_>,
) {
    while owner.handed < until {
        if owner.failure.is_some() || shared.lock().stopped {
            return;
        }
        let index = owner.handed;
        // As the serial recurrence checks before each eigenspace.
        if let Err(error) = lanes.context.cancellation.check() {
            owner.failure = Some(Stop::Failed(error));
            shared.stop();
            return;
        }
        let slot = {
            let mut state = shared.lock();
            loop {
                match std::mem::replace(&mut state.slots[index], Slot::Handed) {
                    Slot::Running => {
                        state.slots[index] = Slot::Running;
                        state = shared
                            .changed
                            .wait_timeout(state, std::time::Duration::from_millis(20))
                            .unwrap_or_else(|poisoned| poisoned.into_inner())
                            .0;
                    }
                    slot => break slot,
                }
            }
        };
        let handed = match slot {
            Slot::Running | Slot::Handed => unreachable!("an eigenspace handed on twice"),
            Slot::Open => {
                #[cfg(test)]
                if let Some(pause) = hooks::LANE_OWNER_PAUSE.with(std::cell::Cell::get) {
                    std::thread::sleep(pause);
                }
                eigenspace(index, owner.domain, &mut owner.words, owner.sink)
            }
            Slot::Recorded(recording) => replay(recording, owner, lanes, index, eigenspace),
            Slot::Panicked(panic) => std::panic::resume_unwind(panic),
        };
        owner.handed = index + 1;
        if let Err(stop) = handed {
            owner.failure = Some(stop);
            shared.stop();
        }
    }
}

/// Hand a helper's recording of eigenspace `index` on: make its checks on
/// this thread's admission in order and, if all pass, its calls on the
/// sink; if one fails, evaluate the eigenspace here instead (module notes).
fn replay(
    recording: Recording,
    owner: &mut Owner<'_, '_, '_>,
    lanes: &Lanes<'_>,
    index: usize,
    eigenspace: &Eigenspace<'_>,
) -> std::result::Result<(), Stop> {
    let checked = recording.events.iter().try_for_each(|event| match *event {
        Event::Column {
            dimension,
            order,
            logs,
        } => owner.domain.preflight_column(dimension, order, logs),
        Event::Matrix { dimension } => owner.domain.preflight_matrix(dimension),
        Event::Order { .. } | Event::Finished { .. } => Ok(()),
    });
    if checked.is_err() {
        drop(recording);
        return eigenspace(index, owner.domain, &mut owner.words, owner.sink);
    }
    #[cfg(test)]
    hooks::LANES_REPLAYED.with(|count| count.set(count.get() + 1));
    for event in recording.events {
        // As the serial recurrence checks at every order.
        lanes.context.cancellation.check()?;
        match event {
            Event::Order {
                column,
                k,
                logs,
                words,
            } => owner.sink.real_order(
                column,
                k,
                &RealRows::new(lanes.limbs, lanes.bits, lanes.setup_n, logs, &words),
            )?,
            Event::Finished { column } => owner.sink.column(column)?,
            Event::Column { .. } | Event::Matrix { .. } => {}
        }
    }
    recording.end
}

/// The parts of this thread's domain a helper's domain reads.
struct HelperDomain<'a> {
    p: Precision,
    values: &'a ahash::HashMap<Atom, C>,
    strict: bool,
    prepared_rows: &'a crate::ode::prepared::PreparedRows,
    tolerance: Float,
    fixed_sums: bool,
    /// The byte limit of a helper's resonant eliminations.
    cache: u128,
}

impl<'a> HelperDomain<'a> {
    fn of(domain: &NumericalDomain<'a>, n: usize) -> Self {
        Self {
            p: domain.p,
            values: domain.values,
            strict: domain.strict,
            prepared_rows: domain.prepared_rows,
            tolerance: domain.tolerance.clone(),
            fixed_sums: domain.fixed_sums,
            cache: crate::frobenius::resonant::factor_cache_limit(n, domain.p) / HELPER_CACHE_SHARE,
        }
    }

    /// A domain whose admission checks `recorder` records, with resonant
    /// eliminations of its own.
    fn domain<'r>(&'r self, recorder: &'r Recorder) -> NumericalDomain<'r> {
        NumericalDomain {
            p: self.p,
            values: self.values,
            strict: self.strict,
            prepared_rows: self.prepared_rows,
            admission: NumericalAdmission::Deferred(recorder),
            tolerance: self.tolerance.clone(),
            sparse: Default::default(),
            fixed_sums: self.fixed_sums,
            fixed: Default::default(),
            transform_groups: Default::default(),
            resonant: crate::frobenius::resonant::ResonantFactors::new(self.cache),
        }
    }
}

/// The test switches of this thread that an eigenspace reads, for its
/// helpers to evaluate under the same ones.
#[cfg(test)]
#[derive(Clone, Copy)]
struct TestHooks {
    mpfr_resonance: bool,
    range_at: Option<usize>,
    panic_at: Option<usize>,
    charge_panic_at: Option<usize>,
    exact_resonances: bool,
    factored_resonances: bool,
}

#[cfg(test)]
impl TestHooks {
    fn here() -> Self {
        Self {
            mpfr_resonance: hooks::MPFR_RESONANCE.with(std::cell::Cell::get),
            range_at: hooks::RANGE_AT.with(std::cell::Cell::get),
            panic_at: hooks::PANIC_AT.with(std::cell::Cell::get),
            charge_panic_at: hooks::CHARGE_PANIC_AT.with(std::cell::Cell::get),
            exact_resonances: crate::frobenius::resonant::EXACT_RESONANCES.with(std::cell::Cell::get),
            factored_resonances: crate::frobenius::resonant::FACTORED_RESONANCES
                .with(std::cell::Cell::get),
        }
    }

    fn set(self) {
        hooks::MPFR_RESONANCE.with(|cell| cell.set(self.mpfr_resonance));
        hooks::RANGE_AT.with(|cell| cell.set(self.range_at));
        hooks::PANIC_AT.with(|cell| cell.set(self.panic_at));
        hooks::CHARGE_PANIC_AT.with(|cell| cell.set(self.charge_panic_at));
        crate::frobenius::resonant::EXACT_RESONANCES.with(|cell| cell.set(self.exact_resonances));
        crate::frobenius::resonant::FACTORED_RESONANCES.with(|cell| cell.set(self.factored_resonances));
    }

    /// Set these on this thread until the guard drops.
    fn install(self) -> impl Drop {
        struct Restore(TestHooks);
        impl Drop for Restore {
            fn drop(&mut self) {
                self.0.set();
            }
        }
        let previous = Self::here();
        self.set();
        Restore(previous)
    }
}
