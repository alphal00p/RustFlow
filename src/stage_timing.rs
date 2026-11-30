//! Opt-in wall-clock accounting of transport stages on the calling thread.
//!
//! Nothing is measured unless [`collect`] is active on the current thread: a
//! stage entered outside a collection reads one thread-local flag and returns
//! without reading the clock. While collection is active the library records
//! *exclusive* times: entering a nested stage pauses its parent, so the stage
//! totals are additive and never count an interval twice. Time spent inside
//! [`collect`] but outside every stage is reported by
//! [`StageTimes::unattributed_seconds`].
//!
//! Stages are entered at leaf operations only, so a stage's call count is the
//! number of times that operation ran.
//!
//! These are wall-clock timers of one thread. They describe where a call spent
//! its time; they are not a benchmark harness and make no statistical claim.
use std::cell::{Cell, RefCell};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

/// A coarse stage of physical transport. The list may grow; a new variant must
/// be added to [`Stage::ALL`], [`Stage::name`] and `Stage::index` (a compile
/// time assertion checks that `ALL` and `index` agree).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Stage {
    /// Scan of the boundary bank: compatibility filters, cost bounds and the
    /// exact domain admission of each priced candidate path.
    SourceSelection,
    /// Exact domain admission of the straight path from the selected source.
    PathAdmission,
    /// Exact restriction of the connection to one path.
    Pullback,
    /// Exact root normalization, denominator clearing and factorization of a
    /// restricted system, shared by all precision profiles of that path.
    ExactPreparation,
    /// Numerical specialization at one working precision, including poles.
    Compilation,
    /// Series of registered roots and connection coefficients at one chart
    /// center, or their numerical equivalents in the canonical kernel.
    KernelSeries,
    /// Taylor recurrence of the solution in one chart.
    Recurrence,
    /// Construction of the whole-segment differential-defect chart.
    ResidualChart,
    /// Evaluation of trial steps: truncation, differential defect, whole
    /// segment bound, conditioning and branch admission.
    AcceptanceChecks,
    /// Comparison of independent precision/order profiles and checkpoints.
    ProfileComparison,
    /// Propagation and admission of the inherited boundary uncertainty,
    /// including the fundamental-matrix recurrences it needs.
    UncertaintyAdmission,
    /// Validation and insertion of new boundaries into the bank.
    CacheAdmission,
}

/// Number of stages; the length of [`Stage::ALL`].
const STAGES: usize = 12;

impl Stage {
    /// Every stage, in reporting order. A slice, so that adding a stage does
    /// not change the type of this constant.
    pub const ALL: &'static [Self] = &[
        Self::SourceSelection,
        Self::PathAdmission,
        Self::Pullback,
        Self::ExactPreparation,
        Self::Compilation,
        Self::KernelSeries,
        Self::Recurrence,
        Self::ResidualChart,
        Self::AcceptanceChecks,
        Self::ProfileComparison,
        Self::UncertaintyAdmission,
        Self::CacheAdmission,
    ];

    /// Stable snake-case name used in reports.
    pub const fn name(self) -> &'static str {
        match self {
            Self::SourceSelection => "source_selection",
            Self::PathAdmission => "path_admission",
            Self::Pullback => "pullback",
            Self::ExactPreparation => "exact_preparation",
            Self::Compilation => "compilation",
            Self::KernelSeries => "kernel_series",
            Self::Recurrence => "recurrence",
            Self::ResidualChart => "residual_chart",
            Self::AcceptanceChecks => "acceptance_checks",
            Self::ProfileComparison => "profile_comparison",
            Self::UncertaintyAdmission => "uncertainty_admission",
            Self::CacheAdmission => "cache_admission",
        }
    }

    /// Position in [`Stage::ALL`]. Exhaustive, so a new variant cannot be
    /// forgotten here; the assertion below checks it against `ALL`.
    const fn index(self) -> usize {
        match self {
            Self::SourceSelection => 0,
            Self::PathAdmission => 1,
            Self::Pullback => 2,
            Self::ExactPreparation => 3,
            Self::Compilation => 4,
            Self::KernelSeries => 5,
            Self::Recurrence => 6,
            Self::ResidualChart => 7,
            Self::AcceptanceChecks => 8,
            Self::ProfileComparison => 9,
            Self::UncertaintyAdmission => 10,
            Self::CacheAdmission => 11,
        }
    }
}

// `ALL` lists every index exactly once, in order.
const _: () = {
    assert!(Stage::ALL.len() == STAGES);
    let mut position = 0;
    while position < STAGES {
        assert!(Stage::ALL[position].index() == position);
        position += 1;
    }
};

/// One attempt of the precision/order refinement loop: a numerical profile at
/// one working precision and Taylor order. Attempts that end in an error, for
/// example a request for more working precision, are recorded as well, with
/// `completed == false`.
#[derive(Clone, Debug)]
pub struct RefinementPass {
    /// Working precision of this profile in bits.
    pub working_bits: u32,
    /// Taylor order of this profile.
    pub series_order: usize,
    /// Inclusive wall time of the profile, in seconds.
    pub seconds: f64,
    /// Whether the profile produced a solution.
    pub completed: bool,
}

/// Stage totals recorded by one [`collect`] call.
#[derive(Clone, Debug, Default)]
pub struct StageTimes {
    exclusive: [Duration; STAGES],
    calls: [u64; STAGES],
    total: Duration,
    passes: Vec<RefinementPass>,
}

impl StageTimes {
    /// Exclusive wall time of one stage, in seconds.
    pub fn seconds(&self, stage: Stage) -> f64 {
        self.exclusive[stage.index()].as_secs_f64()
    }

    /// Number of times the stage was entered.
    pub fn calls(&self, stage: Stage) -> u64 {
        self.calls[stage.index()]
    }

    /// Wall time of the whole collected call, in seconds.
    pub fn total_seconds(&self) -> f64 {
        self.total.as_secs_f64()
    }

    /// Collected time that no stage claimed, in seconds.
    pub fn unattributed_seconds(&self) -> f64 {
        self.unattributed().as_secs_f64()
    }

    /// Refinement profiles in execution order. Empty for calls that do not use
    /// the precision/order refinement loop.
    pub fn passes(&self) -> &[RefinementPass] {
        &self.passes
    }

    /// Stages with their exclusive seconds and entry counts, in reporting order.
    pub fn stages(&self) -> impl Iterator<Item = (Stage, f64, u64)> + '_ {
        Stage::ALL
            .iter()
            .map(|&stage| (stage, self.seconds(stage), self.calls(stage)))
    }

    fn unattributed(&self) -> Duration {
        self.total.saturating_sub(self.exclusive.iter().sum())
    }

    fn merge(&mut self, other: &Self) {
        for (total, value) in self.exclusive.iter_mut().zip(&other.exclusive) {
            *total += *value;
        }
        for (total, value) in self.calls.iter_mut().zip(&other.calls) {
            *total += *value;
        }
        self.passes.extend(other.passes.iter().cloned());
    }
}

/// One entered stage of a collection.
struct Entry {
    stage: Stage,
    serial: u64,
}

struct Collector {
    id: u64,
    started: Instant,
    stack: Vec<Entry>,
    next_serial: u64,
    mark: Instant,
    times: StageTimes,
}

impl Collector {
    /// Credit the interval since the last mark to the innermost open stage.
    fn flush(&mut self, now: Instant) {
        if let Some(top) = self.stack.last() {
            self.times.exclusive[top.stage.index()] += now.saturating_duration_since(self.mark);
        }
        self.mark = now;
    }

    /// Fold a finished inner collection into this one at `now`: its times
    /// count here too, and its unattributed time was spent inside this
    /// collection's open stage, which was flushed when the inner one started.
    fn fold_child(&mut self, child: &StageTimes, now: Instant) {
        self.times.merge(child);
        if let Some(top) = self.stack.last() {
            self.times.exclusive[top.stage.index()] += child.unattributed();
        }
        self.mark = now;
    }
}

/// Process-wide, so that a guard can never match a collection of another
/// thread or a later collection of its own thread.
static NEXT_COLLECTION: AtomicU64 = AtomicU64::new(1);

thread_local! {
    /// Whether `COLLECTORS` is non-empty; the only state a disabled stage reads.
    static ACTIVE: Cell<bool> = const { Cell::new(false) };
    /// Active collections, innermost last.
    static COLLECTORS: RefCell<Vec<Collector>> = const { RefCell::new(Vec::new()) };
}

fn active() -> bool {
    ACTIVE.try_with(Cell::get).unwrap_or(false)
}

/// Run `f` on this thread's active collections. Does nothing when there is
/// none, while the thread-local state is being destroyed, or when it is
/// already borrowed, so that timing can never panic, also during unwinding.
fn with_collectors<R>(f: impl FnOnce(&mut Vec<Collector>) -> R) -> Option<R> {
    COLLECTORS
        .try_with(|slot| {
            let mut collectors = slot.try_borrow_mut().ok()?;
            let result = f(&mut collectors);
            let _ = ACTIVE.try_with(|flag| flag.set(!collectors.is_empty()));
            Some(result)
        })
        .ok()
        .flatten()
}

/// Run `work` and return its value with the stage times it spent on this
/// thread. Work that `work` hands to other threads is not included. Nested
/// calls are allowed: an inner call reports its own times, which also count
/// toward the enclosing collection, and inner time outside every inner stage
/// counts toward the enclosing collection's open stage. When `work` unwinds,
/// the enclosing collection is restored and keeps the time spent so far.
pub fn collect<T>(work: impl FnOnce() -> T) -> (T, StageTimes) {
    struct Restore {
        id: Option<u64>,
    }
    impl Restore {
        fn finish(&mut self) -> StageTimes {
            let Some(id) = self.id.take() else {
                return StageTimes::default();
            };
            let now = Instant::now();
            with_collectors(|collectors| {
                let position = collectors.iter().rposition(|c| c.id == id)?;
                // Collections are strictly nested, so this is the innermost
                // one; anything above it was left open and is folded in too.
                let mut finished = StageTimes::default();
                while collectors.len() > position {
                    let mut collector = collectors.pop()?;
                    collector.flush(now);
                    collector.times.total = now.saturating_duration_since(collector.started);
                    if collectors.len() > position {
                        collectors.last_mut()?.fold_child(&collector.times, now);
                    } else {
                        finished = collector.times;
                    }
                }
                if let Some(outer) = collectors.last_mut() {
                    outer.fold_child(&finished, now);
                }
                Some(finished)
            })
            .flatten()
            .unwrap_or_default()
        }
    }
    impl Drop for Restore {
        fn drop(&mut self) {
            self.finish();
        }
    }
    let started = Instant::now();
    let id = NEXT_COLLECTION.fetch_add(1, Ordering::Relaxed);
    let id = with_collectors(|collectors| {
        if let Some(outer) = collectors.last_mut() {
            outer.flush(started);
        }
        collectors.push(Collector {
            id,
            started,
            stack: Vec::new(),
            next_serial: 0,
            mark: started,
            times: StageTimes::default(),
        });
        id
    });
    let mut restore = Restore { id };
    let value = work();
    let times = restore.finish();
    (value, times)
}

/// Guard of one entered stage. Dropping it resumes the enclosing stage of the
/// collection that was innermost when the stage was entered; a guard dropped
/// after that collection has finished is ignored.
#[must_use = "the stage ends when the guard is dropped"]
pub(crate) struct StageGuard {
    token: Option<(u64, u64)>,
}

/// Enter `stage` until the returned guard is dropped.
pub(crate) fn stage(stage: Stage) -> StageGuard {
    if !active() {
        return StageGuard { token: None };
    }
    let token = with_collectors(|collectors| {
        let collector = collectors.last_mut()?;
        collector.flush(Instant::now());
        let serial = collector.next_serial;
        collector.next_serial += 1;
        collector.stack.push(Entry { stage, serial });
        collector.times.calls[stage.index()] += 1;
        Some((collector.id, serial))
    })
    .flatten();
    StageGuard { token }
}

impl Drop for StageGuard {
    fn drop(&mut self) {
        let Some((id, serial)) = self.token.take() else {
            return;
        };
        with_collectors(|collectors| {
            let innermost = collectors.len().checked_sub(1)?;
            let index = collectors.iter().rposition(|c| c.id == id)?;
            let collector = &mut collectors[index];
            let position = collector.stack.iter().rposition(|e| e.serial == serial)?;
            // Only the innermost collection's open stage is running. An
            // enclosing collection was flushed when the inner one started and
            // is credited and marked again when that one finishes.
            if index == innermost && collector.stack.len() == position + 1 {
                collector.flush(Instant::now());
            }
            collector.stack.remove(position);
            Some(())
        });
    }
}

/// Start time of one refinement profile, `None` unless collecting.
pub(crate) fn pass_start() -> Option<Instant> {
    active().then(Instant::now)
}

/// Record one profile of the refinement loop that started at `started` (from
/// [`pass_start`]). A no-op unless collecting.
pub(crate) fn record_pass(
    working_bits: u32,
    series_order: usize,
    started: Option<Instant>,
    completed: bool,
) {
    let Some(started) = started else {
        return;
    };
    if !active() {
        return;
    }
    let seconds = started.elapsed().as_secs_f64();
    with_collectors(|collectors| {
        if let Some(collector) = collectors.last_mut() {
            collector.times.passes.push(RefinementPass {
                working_bits,
                series_order,
                seconds,
                completed,
            });
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;
    use std::panic::{AssertUnwindSafe, catch_unwind};

    const SLACK: f64 = 1e-9;

    fn spin(duration: Duration) {
        let started = Instant::now();
        while started.elapsed() < duration {
            std::hint::spin_loop();
        }
    }

    fn stage_sum(times: &StageTimes) -> f64 {
        times.stages().map(|(_, seconds, _)| seconds).sum()
    }

    /// Stage totals and the unattributed remainder partition the total.
    fn assert_partition(times: &StageTimes) {
        let sum = stage_sum(times);
        assert!(sum <= times.total_seconds() + SLACK, "{times:?}");
        assert!(
            (sum + times.unattributed_seconds() - times.total_seconds()).abs() < 1e-6,
            "{times:?}"
        );
    }

    #[test]
    fn disabled_stages_record_nothing_and_collection_is_exclusive() {
        // Outside a collection a stage is inert and reads no clock.
        assert!(!active());
        let guard = stage(Stage::Recurrence);
        assert!(guard.token.is_none());
        drop(guard);
        assert!(pass_start().is_none());
        let ((), times) = collect(|| {
            assert!(active());
            let _outer = stage(Stage::Compilation);
            spin(Duration::from_millis(20));
            {
                let _inner = stage(Stage::Recurrence);
                spin(Duration::from_millis(30));
            }
            spin(Duration::from_millis(10));
        });
        assert!(!active());
        assert_eq!(times.calls(Stage::Compilation), 1);
        assert_eq!(times.calls(Stage::Recurrence), 1);
        assert_eq!(times.calls(Stage::Pullback), 0);
        // Lower bounds only: a loaded host can only make intervals longer.
        assert!(times.seconds(Stage::Compilation) >= 0.03 - SLACK);
        assert!(times.seconds(Stage::Recurrence) >= 0.03 - SLACK);
        assert!(times.total_seconds() >= 0.06 - SLACK);
        assert_partition(&times);
    }

    #[test]
    fn nested_collections_report_inner_and_outer_totals_once() {
        let (inner, outer) = collect(|| {
            let _outer = stage(Stage::AcceptanceChecks);
            spin(Duration::from_millis(10));
            let ((), inner) = collect(|| {
                {
                    let _stage = stage(Stage::Recurrence);
                    spin(Duration::from_millis(20));
                }
                // Inside the inner collection but outside its stages.
                spin(Duration::from_millis(15));
            });
            spin(Duration::from_millis(10));
            inner
        });
        assert_eq!(inner.calls(Stage::Recurrence), 1);
        assert_eq!(outer.calls(Stage::Recurrence), 1);
        assert_eq!(outer.calls(Stage::AcceptanceChecks), 1);
        assert!(
            (outer.seconds(Stage::Recurrence) - inner.seconds(Stage::Recurrence)).abs() < SLACK
        );
        assert!(inner.unattributed_seconds() >= 0.015 - SLACK);
        // The outer stage keeps its own 20 ms and the inner unattributed
        // 15 ms, which was spent while it was open.
        let checks = outer.seconds(Stage::AcceptanceChecks);
        assert!(
            checks >= 0.035 - SLACK && checks + SLACK >= 0.02 + inner.unattributed_seconds(),
            "{checks} {inner:?}"
        );
        assert_partition(&inner);
        assert_partition(&outer);
    }

    #[test]
    fn nested_collection_outside_any_stage_leaves_its_remainder_unattributed() {
        let (inner, outer) = collect(|| {
            let ((), inner) = collect(|| spin(Duration::from_millis(10)));
            inner
        });
        assert!(inner.unattributed_seconds() >= 0.01 - SLACK);
        assert!(stage_sum(&outer) < SLACK);
        assert!(outer.unattributed_seconds() >= inner.total_seconds() - SLACK);
    }

    #[test]
    fn refinement_passes_are_recorded_only_while_collecting() {
        record_pass(100, 8, Some(Instant::now()), true);
        let ((), times) = collect(|| {
            record_pass(216, 48, pass_start(), true);
            record_pass(282, 80, pass_start(), false);
            // A pass that started before collection began is not recorded.
            record_pass(300, 90, None, true);
        });
        assert_eq!(times.passes().len(), 2);
        assert_eq!(times.passes()[0].working_bits, 216);
        assert_eq!(times.passes()[1].series_order, 80);
        assert!(!times.passes()[1].completed);
    }

    #[test]
    fn nested_refinement_passes_count_toward_both_collections() {
        let (inner, outer) = collect(|| {
            record_pass(100, 10, pass_start(), true);
            let ((), inner) = collect(|| record_pass(200, 20, pass_start(), false));
            record_pass(300, 30, pass_start(), true);
            inner
        });
        let bits = |times: &StageTimes| {
            times
                .passes()
                .iter()
                .map(|pass| pass.working_bits)
                .collect::<Vec<_>>()
        };
        assert_eq!(bits(&inner), [200]);
        assert_eq!(bits(&outer), [100, 200, 300]);
    }

    #[test]
    fn a_panic_with_open_stages_leaves_no_collection_behind() {
        let result = catch_unwind(AssertUnwindSafe(|| {
            collect(|| {
                let _outer = stage(Stage::Compilation);
                let _inner = stage(Stage::Recurrence);
                panic!("work failed");
            })
        }));
        assert!(result.is_err());
        assert!(!active());
        // Stages and later collections are unaffected.
        drop(stage(Stage::Pullback));
        let ((), times) = collect(|| drop(stage(Stage::Pullback)));
        assert_eq!(times.calls(Stage::Pullback), 1);
        assert_eq!(times.calls(Stage::Compilation), 0);
        assert!(times.passes().is_empty());
    }

    #[test]
    fn a_nested_panic_restores_the_enclosing_collection() {
        let ((), outer) = collect(|| {
            let _outer = stage(Stage::AcceptanceChecks);
            spin(Duration::from_millis(5));
            let result = catch_unwind(AssertUnwindSafe(|| {
                collect(|| {
                    let _inner = stage(Stage::Recurrence);
                    record_pass(64, 8, pass_start(), false);
                    spin(Duration::from_millis(5));
                    panic!("inner work failed");
                })
            }));
            assert!(result.is_err());
            assert!(active());
            let _after = stage(Stage::Compilation);
            spin(Duration::from_millis(5));
        });
        assert_eq!(outer.calls(Stage::AcceptanceChecks), 1);
        assert_eq!(outer.calls(Stage::Recurrence), 1);
        assert_eq!(outer.calls(Stage::Compilation), 1);
        assert_eq!(outer.passes().len(), 1);
        assert!(outer.seconds(Stage::Recurrence) >= 0.005 - SLACK);
        assert!(outer.seconds(Stage::Compilation) >= 0.005 - SLACK);
        assert_partition(&outer);
        assert!(!active());
    }

    #[test]
    fn guards_outliving_their_collection_are_ignored() {
        // A guard leaked out of its collection is dropped later, inside a new
        // collection: it must not pop that collection's stage.
        let (leaked, first) = collect(|| stage(Stage::Compilation));
        assert_eq!(first.calls(Stage::Compilation), 1);
        let ((), second) = collect(|| {
            let _open = stage(Stage::Recurrence);
            drop(leaked);
            spin(Duration::from_millis(5));
        });
        assert_eq!(second.calls(Stage::Compilation), 0);
        assert!(second.seconds(Stage::Recurrence) >= 0.005 - SLACK);
        assert!(second.seconds(Stage::Compilation) < SLACK);
        assert_partition(&second);
    }

    #[test]
    fn a_stage_left_open_at_the_end_of_a_collection_is_flushed() {
        let ((), times) = collect(|| {
            std::mem::forget(stage(Stage::Compilation));
            spin(Duration::from_millis(5));
        });
        assert!(times.seconds(Stage::Compilation) >= 0.005 - SLACK);
        assert_partition(&times);
        assert!(!active());
    }

    /// Open a collection as `collect` does, without the scope that closes it,
    /// as if an inner collection had been left open.
    fn open_collection() {
        let started = Instant::now();
        let id = NEXT_COLLECTION.fetch_add(1, Ordering::Relaxed);
        with_collectors(|collectors| {
            if let Some(outer) = collectors.last_mut() {
                outer.flush(started);
            }
            collectors.push(Collector {
                id,
                started,
                stack: Vec::new(),
                next_serial: 0,
                mark: started,
                times: StageTimes::default(),
            });
        });
    }

    #[test]
    fn an_inner_collection_left_open_is_folded_into_its_parent_once() {
        // `collect` always closes its own collection, so this state is built
        // by hand: the outer collection finishes while an inner one is still
        // open above it and folds it in.
        let ((), outer) = collect(|| {
            std::mem::forget(stage(Stage::AcceptanceChecks));
            spin(Duration::from_millis(5));
            open_collection();
            {
                let _inner = stage(Stage::Recurrence);
                spin(Duration::from_millis(10));
            }
            // Inside the open inner collection but outside its stages.
            spin(Duration::from_millis(10));
        });
        assert!(!active());
        assert_eq!(outer.calls(Stage::Recurrence), 1);
        assert!(outer.seconds(Stage::Recurrence) >= 0.01 - SLACK);
        // The open outer stage keeps its own 5 ms and the inner unattributed
        // 10 ms, but not the inner recurrence a second time.
        assert!(outer.seconds(Stage::AcceptanceChecks) >= 0.015 - SLACK);
        assert_partition(&outer);
    }

    #[test]
    fn stage_list_names_and_indices_are_consistent() {
        assert_eq!(Stage::ALL.len(), STAGES);
        let mut names = BTreeSet::new();
        for (position, &stage) in Stage::ALL.iter().enumerate() {
            assert_eq!(stage.index(), position);
            assert_eq!(Stage::ALL[stage.index()], stage);
            assert!(
                names.insert(stage.name()),
                "duplicate name {}",
                stage.name()
            );
            assert!(
                stage
                    .name()
                    .bytes()
                    .all(|b| b.is_ascii_lowercase() || b == b'_')
            );
        }
        let distinct: BTreeSet<_> = Stage::ALL.iter().collect();
        assert_eq!(distinct.len(), STAGES);
    }
}
