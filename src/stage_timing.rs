//! Opt-in wall-clock accounting of transport stages on the calling thread.
//!
//! Nothing is measured unless [`collect`] is active on the current thread. A
//! disabled stage costs one thread-local read. While collection is active the
//! library records *exclusive* times: entering a nested stage pauses its
//! parent, so the stage totals are additive and never count an interval twice.
//! Time spent inside [`collect`] but outside every stage is reported by
//! [`StageTimes::unattributed_seconds`].
//!
//! These are wall-clock timers of one thread. They describe where a call spent
//! its time; they are not a benchmark harness and make no statistical claim.
use std::cell::RefCell;
use std::time::{Duration, Instant};

/// A coarse stage of physical transport. The list may grow.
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
    /// Propagation and admission of the inherited boundary uncertainty.
    UncertaintyAdmission,
    /// Validation and insertion of new boundaries into the bank.
    CacheAdmission,
}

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
    pub fn name(self) -> &'static str {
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

    fn index(self) -> usize {
        Self::ALL
            .iter()
            .position(|stage| *stage == self)
            .expect("every stage is listed in Stage::ALL")
    }
}

/// One complete numerical profile of the precision/order refinement loop.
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
    exclusive: [Duration; Stage::ALL.len()],
    calls: [u64; Stage::ALL.len()],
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
        self.total
            .saturating_sub(self.exclusive.iter().sum())
            .as_secs_f64()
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

struct Collector {
    stack: Vec<Stage>,
    mark: Instant,
    times: StageTimes,
}

thread_local! {
    static COLLECTOR: RefCell<Option<Collector>> = const { RefCell::new(None) };
}

/// Run `work` and return its value with the stage times it spent on this
/// thread. Work that `work` hands to other threads is not included. Nested
/// calls are allowed: an inner call reports its own times, which also count
/// toward the enclosing collection.
pub fn collect<T>(work: impl FnOnce() -> T) -> (T, StageTimes) {
    // Restores the enclosing collection, also when `work` unwinds.
    struct Restore {
        outer: Option<Collector>,
        started: Instant,
        finished: Option<StageTimes>,
    }
    impl Restore {
        fn finish(&mut self) {
            if self.finished.is_some() {
                return;
            }
            let now = Instant::now();
            COLLECTOR.with(|slot| {
                let mut slot = slot.borrow_mut();
                let mut inner = slot.take().map(|c| c.times).unwrap_or_default();
                inner.total = now.duration_since(self.started);
                if let Some(mut outer) = self.outer.take() {
                    outer.times.merge(&inner);
                    // The enclosing stage already accounted for the interval
                    // up to the inner start; restart it here so that inner
                    // stage time is not counted a second time.
                    outer.mark = now;
                    *slot = Some(outer);
                }
                self.finished = Some(inner);
            });
        }
    }
    impl Drop for Restore {
        fn drop(&mut self) {
            self.finish();
        }
    }
    let started = Instant::now();
    let outer = COLLECTOR.with(|slot| {
        let mut slot = slot.borrow_mut();
        let mut outer = slot.take();
        if let Some(outer) = outer.as_mut()
            && let Some(&top) = outer.stack.last()
        {
            outer.times.exclusive[top.index()] += started.duration_since(outer.mark);
        }
        *slot = Some(Collector {
            stack: Vec::new(),
            mark: started,
            times: StageTimes::default(),
        });
        outer
    });
    let mut restore = Restore {
        outer,
        started,
        finished: None,
    };
    let value = work();
    restore.finish();
    let times = restore.finished.clone().unwrap_or_default();
    (value, times)
}

/// Guard of one entered stage. Dropping it resumes the enclosing stage.
pub(crate) struct StageGuard {
    active: bool,
}

/// Enter `stage` until the returned guard is dropped.
pub(crate) fn stage(stage: Stage) -> StageGuard {
    let active = COLLECTOR.with(|slot| {
        let mut slot = slot.borrow_mut();
        let Some(collector) = slot.as_mut() else {
            return false;
        };
        let now = Instant::now();
        if let Some(&top) = collector.stack.last() {
            collector.times.exclusive[top.index()] += now.duration_since(collector.mark);
        }
        collector.stack.push(stage);
        collector.times.calls[stage.index()] += 1;
        collector.mark = now;
        true
    });
    StageGuard { active }
}

impl Drop for StageGuard {
    fn drop(&mut self) {
        if !self.active {
            return;
        }
        COLLECTOR.with(|slot| {
            if let Some(collector) = slot.borrow_mut().as_mut() {
                let now = Instant::now();
                if let Some(top) = collector.stack.pop() {
                    collector.times.exclusive[top.index()] += now.duration_since(collector.mark);
                }
                collector.mark = now;
            }
        });
    }
}

/// Record one profile of the refinement loop. A no-op unless collecting.
pub(crate) fn record_pass(
    working_bits: u32,
    series_order: usize,
    started: Instant,
    completed: bool,
) {
    COLLECTOR.with(|slot| {
        if let Some(collector) = slot.borrow_mut().as_mut() {
            collector.times.passes.push(RefinementPass {
                working_bits,
                series_order,
                seconds: started.elapsed().as_secs_f64(),
                completed,
            });
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spin(duration: Duration) {
        let started = Instant::now();
        while started.elapsed() < duration {
            std::hint::spin_loop();
        }
    }

    #[test]
    fn disabled_stages_record_nothing_and_collection_is_exclusive() {
        // Outside a collection a stage is inert.
        drop(stage(Stage::Recurrence));
        let ((), times) = collect(|| {
            let _outer = stage(Stage::Compilation);
            spin(Duration::from_millis(20));
            {
                let _inner = stage(Stage::Recurrence);
                spin(Duration::from_millis(30));
            }
            spin(Duration::from_millis(10));
        });
        assert_eq!(times.calls(Stage::Compilation), 1);
        assert_eq!(times.calls(Stage::Recurrence), 1);
        assert_eq!(times.calls(Stage::Pullback), 0);
        let compilation = times.seconds(Stage::Compilation);
        let recurrence = times.seconds(Stage::Recurrence);
        assert!((0.029..0.2).contains(&compilation), "{compilation}");
        assert!((0.029..0.2).contains(&recurrence), "{recurrence}");
        // Exclusive totals never exceed the collected wall time.
        assert!(compilation + recurrence <= times.total_seconds() + 1e-9);
        assert!(times.unattributed_seconds() < 0.05);
    }

    #[test]
    fn nested_collections_report_inner_and_outer_totals_once() {
        let ((inner_recurrence, inner_calls), outer) = collect(|| {
            let _outer = stage(Stage::AcceptanceChecks);
            spin(Duration::from_millis(10));
            let ((), inner) = collect(|| {
                let _stage = stage(Stage::Recurrence);
                spin(Duration::from_millis(20));
            });
            spin(Duration::from_millis(10));
            (
                inner.seconds(Stage::Recurrence),
                inner.calls(Stage::Recurrence),
            )
        });
        assert_eq!(inner_calls, 1);
        assert_eq!(outer.calls(Stage::Recurrence), 1);
        assert!((outer.seconds(Stage::Recurrence) - inner_recurrence).abs() < 1e-9);
        let checks = outer.seconds(Stage::AcceptanceChecks);
        assert!((0.019..0.2).contains(&checks), "{checks}");
        let sum: f64 = outer.stages().map(|(_, seconds, _)| seconds).sum();
        assert!(sum <= outer.total_seconds() + 1e-9);
    }

    #[test]
    fn refinement_passes_are_recorded_only_while_collecting() {
        record_pass(100, 8, Instant::now(), true);
        let ((), times) = collect(|| {
            record_pass(216, 48, Instant::now(), true);
            record_pass(282, 80, Instant::now(), false);
        });
        assert_eq!(times.passes().len(), 2);
        assert_eq!(times.passes()[0].working_bits, 216);
        assert_eq!(times.passes()[1].series_order, 80);
        assert!(!times.passes()[1].completed);
    }
}
