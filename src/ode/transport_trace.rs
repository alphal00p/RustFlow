//! Opt-in per-chart trace of certified Taylor transport.
//!
//! Set `RUSTFLOW_TRANSPORT_TRACE` to a directory to record, for every Taylor
//! chart of an ordinary transport, what limited its first step proposal,
//! every trial and why it was rejected, the accepted step, the chart order
//! and precision, and the time spent generating coefficients, building the
//! certificate and the conditioning chart, and checking trials. Each thread
//! appends JSON lines to its own file `transport-<pid>-<n>.jsonl`. Engine
//! flows add a tag (family, masters, sample) and a set-up record with the
//! singular points, guard roots and the planned path.
//!
//! The trace only observes: no value, branch or ordering of the solver
//! depends on it, and without the variable every hook is a cached branch.
use std::cell::RefCell;
use std::io::Write;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

static DIRECTORY: OnceLock<Option<std::path::PathBuf>> = OnceLock::new();
static THREADS: AtomicU64 = AtomicU64::new(0);
static FLOWS: AtomicU64 = AtomicU64::new(0);

/// Whether transport tracing is enabled for this process.
pub(crate) fn enabled() -> bool {
    DIRECTORY
        .get_or_init(|| std::env::var_os("RUSTFLOW_TRANSPORT_TRACE").map(Into::into))
        .is_some()
}

/// Timed parts of one chart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Slot {
    /// Taylor coefficient generation (the recurrence).
    Generation,
    /// The recurrence certificate (exact-source residual proof data).
    Certificate,
    /// A fallback rational residual chart.
    ResidualChart,
    /// The conditioning chart.
    ConditioningChart,
    /// Trial evaluation of the polynomial and its retained tail.
    Tail,
    /// Endpoint and midpoint point defects.
    PointDefects,
    /// The whole-segment defect enclosure.
    WholeSegment,
    /// The conditioning check of a trial.
    Conditioning,
    /// Interval recertification at more bits.
    Recertify,
    /// The certificate's first-proposal prediction.
    Prediction,
}

const SLOTS: usize = 10;

impl Slot {
    fn index(self) -> usize {
        self as usize
    }
    fn name(index: usize) -> &'static str {
        [
            "generation",
            "certificate",
            "residual_chart",
            "conditioning_chart",
            "tail",
            "point_defects",
            "whole_segment",
            "conditioning",
            "recertify",
            "prediction",
        ][index]
    }
}

#[derive(Default)]
struct ThreadState {
    writer: Option<std::io::BufWriter<std::fs::File>>,
    failed: bool,
    tags: Vec<String>,
    clock: [Duration; SLOTS],
    notes: Vec<(&'static str, f64)>,
    flow: Option<u64>,
}

thread_local! {
    static STATE: RefCell<ThreadState> = RefCell::new(ThreadState::default());
}

fn write_line(state: &mut ThreadState, line: &str) {
    if state.failed {
        return;
    }
    if state.writer.is_none() {
        let Some(Some(directory)) = DIRECTORY.get() else {
            return;
        };
        let name = format!(
            "transport-{}-{}.jsonl",
            std::process::id(),
            THREADS.fetch_add(1, Ordering::Relaxed)
        );
        match std::fs::create_dir_all(directory)
            .and_then(|()| std::fs::File::create(directory.join(name)))
        {
            Ok(file) => state.writer = Some(std::io::BufWriter::new(file)),
            Err(_) => {
                state.failed = true;
                return;
            }
        }
    }
    if let Some(writer) = &mut state.writer
        && writeln!(writer, "{line}").is_err()
    {
        state.failed = true;
    }
}

/// Restores the previous flow tag when dropped.
pub(crate) struct TagGuard(bool);

impl Drop for TagGuard {
    fn drop(&mut self) {
        if self.0 {
            STATE.with(|state| {
                state.borrow_mut().tags.pop();
            });
        }
    }
}

/// Tag the transports of the current thread with a JSON object until the
/// guard drops. Tags nest; the innermost one is recorded.
pub(crate) fn tag(object: impl FnOnce() -> serde_json::Value) -> TagGuard {
    if !enabled() {
        return TagGuard(false);
    }
    let value = object().to_string();
    STATE.with(|state| state.borrow_mut().tags.push(value));
    TagGuard(true)
}

/// Write one record of kind `kind` with the current tag.
pub(crate) fn record(kind: &str, object: impl FnOnce() -> serde_json::Value) {
    if !enabled() {
        return;
    }
    let mut value = object();
    STATE.with(|state| {
        let mut state = state.borrow_mut();
        if let serde_json::Value::Object(map) = &mut value {
            map.insert("k".into(), kind.into());
            if let Some(tag) = state.tags.last() {
                map.insert(
                    "tag".into(),
                    serde_json::from_str(tag).unwrap_or(serde_json::Value::Null),
                );
            }
            if let Some(flow) = state.flow {
                map.entry("flow").or_insert(flow.into());
            }
        }
        write_line(&mut state, &value.to_string());
    });
}

/// Start a traced transport: the following charts belong to it.
pub(crate) fn begin_transport() -> Option<u64> {
    if !enabled() {
        return None;
    }
    let id = FLOWS.fetch_add(1, Ordering::Relaxed);
    STATE.with(|state| {
        let mut state = state.borrow_mut();
        if let Some(open) = state.flow {
            // The previous transport returned an error before finishing.
            write_line(
                &mut state,
                &serde_json::json!({"k": "abandoned", "flow": open}).to_string(),
            );
        }
        state.flow = Some(id);
        state.clock = Default::default();
    });
    Some(id)
}

/// Finish a traced transport and flush this thread's records.
pub(crate) fn end_transport(object: impl FnOnce() -> serde_json::Value) {
    if !enabled() {
        return;
    }
    record("transport", object);
    STATE.with(|state| {
        let mut state = state.borrow_mut();
        state.flow = None;
        if let Some(writer) = &mut state.writer {
            let _ = writer.flush();
        }
    });
}

/// Run `f`, adding its duration to `slot` of the current chart.
pub(crate) fn time<T>(slot: Slot, f: impl FnOnce() -> T) -> T {
    if !enabled() {
        return f();
    }
    let start = Instant::now();
    let result = f();
    let elapsed = start.elapsed();
    STATE.with(|state| state.borrow_mut().clock[slot.index()] += elapsed);
    result
}

/// Record `value` under `key` for the current chart; a later note with
/// the same key replaces it (the accepted trial is evaluated last).
pub(crate) fn note(key: &'static str, value: impl FnOnce() -> f64) {
    if !enabled() {
        return;
    }
    let value = value();
    STATE.with(|state| {
        let notes = &mut state.borrow_mut().notes;
        match notes.iter_mut().find(|(k, _)| *k == key) {
            Some(slot) => slot.1 = value,
            None => notes.push((key, value)),
        }
    });
}

/// The chart clocks in seconds, keyed by slot, and the chart notes, then
/// reset both.
pub(crate) fn take_clock() -> serde_json::Map<String, serde_json::Value> {
    let (clock, notes) = STATE.with(|state| {
        let mut state = state.borrow_mut();
        (
            std::mem::take(&mut state.clock),
            std::mem::take(&mut state.notes),
        )
    });
    clock
        .iter()
        .enumerate()
        .filter(|(_, d)| !d.is_zero())
        .map(|(i, d)| (Slot::name(i).to_string(), d.as_secs_f64().into()))
        .chain(
            notes
                .into_iter()
                .filter(|(_, v)| v.is_finite())
                .map(|(k, v)| (k.to_string(), v.into())),
        )
        .collect()
}

/// log2 of a modulus, or `None` for zero and non-finite values.
pub(crate) fn log2(value: &symbolica::domains::float::Float) -> Option<f64> {
    let raw = value.as_raw();
    if raw.is_zero() || !raw.is_finite() {
        return None;
    }
    let (mantissa, exponent) = raw.to_f64_exp();
    Some(mantissa.abs().log2() + f64::from(exponent))
}

/// A modulus as `f64`, saturating instead of overflowing.
pub(crate) fn magnitude(value: &symbolica::domains::float::Float) -> f64 {
    log2(value).map_or(0.0, f64::exp2)
}

/// A complex point as `[re, im]` in `f64`.
pub(crate) fn point(value: &crate::ComplexFloat) -> serde_json::Value {
    let part = |x: &symbolica::domains::float::Float| {
        let m = magnitude(x);
        if x.as_raw().is_sign_negative() { -m } else { m }
    };
    serde_json::json!([part(&value.re), part(&value.im)])
}

/// `text` with every decimal fraction cut to four digits, keeping exponents,
/// so that a rejection message with full-precision floats fits a record.
pub(crate) fn compact(text: &str) -> String {
    let mut out = String::with_capacity(text.len().min(256));
    let mut fraction = None;
    let mut previous = ' ';
    for c in text.chars() {
        match fraction {
            Some(kept) if c.is_ascii_digit() => {
                if kept < 4 {
                    out.push(c);
                }
                fraction = Some(kept + 1);
            }
            _ => {
                fraction = (c == '.' && previous.is_ascii_digit()).then_some(0);
                out.push(c);
            }
        }
        previous = c;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compact_keeps_exponents_and_short_fractions() {
        assert_eq!(
            compact("endpoint defect: error=1.9175100024990667e-85, budget=1.0000000000000002e-82."),
            "endpoint defect: error=1.9175e-85, budget=1.0000e-82."
        );
        assert_eq!(compact("component 17: bound=2.5"), "component 17: bound=2.5");
    }

    #[test]
    fn disabled_hooks_only_run_the_timed_work() {
        // The variable is not set in tests: hooks must be transparent.
        if enabled() {
            return;
        }
        assert_eq!(time(Slot::Generation, || 7), 7);
        assert!(begin_transport().is_none());
        let _guard = tag(|| unreachable!("tags are not built when disabled"));
        record("chart", || unreachable!("records are not built when disabled"));
        assert!(take_clock().is_empty());
    }

    #[test]
    fn logarithms_survive_extreme_exponents() -> crate::Result<()> {
        let p = crate::Precision::decimal(40)?;
        let huge = p.powi(&p.i(10), 500).re;
        assert!((log2(&huge).unwrap() - 500.0 * std::f64::consts::LOG2_10).abs() < 1e-9);
        assert!(log2(&p.real(0)).is_none());
        assert_eq!(magnitude(&p.real(0)), 0.0);
        Ok(())
    }
}
