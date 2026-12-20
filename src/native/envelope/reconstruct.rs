//! Direct `target -> leaf` rules of an envelope by functional reconstruction
//! over prime fields (A1-FR), instead of the exact replay of its formation
//! ([`exact_pivots`]) where that is cheaper or does not fit in memory.
//!
//! The exact replay forms every structural pivot over rational functions of
//! the parameters (on five-loop boxes 10^5 rules of 10^6..10^8 terms, ε
//! degrees near 100) although the targets reduce onto a few dozen leaves with
//! low-degree coefficients. Here the formation that the modular elimination
//! recorded is compiled once ([`Program`]: the pivots' columns, their uses
//! and their source rows) and replayed at many parameter points modulo
//! 62-bit primes, eight points per pass in Montgomery arithmetic
//! ([`Sampler`]: one pass runs the formation level by level on the caller's
//! thread and helpers of the fit's shared bound, then expands every target
//! onto its leaves, as the steps of one gang of threads started once per
//! pass, [`Steps`] on [`on_gang`]). The [`Support`] is
//! the leaves each target reaches with a nonzero value at eight random points
//! (a discovery pass); a target reaching another leaf with a nonzero value at
//! any later point, the verification's included, declines. Each
//! `(target, leaf)` coefficient (a slot of the support) is then rebuilt from
//! its values:
//!
//! * per prime ([`reconstruct_slot`]): Thiele interpolation in the inner
//!   parameter at each value of the outer one, the denominator made monic;
//!   Thiele in the outer parameter for every coefficient of those numerators
//!   and denominators; one common denominator; the content removed; the
//!   leading denominator term made one. One parameter: Thiele in it alone.
//! * across primes ([`Lift`]): the images combined by the Chinese remainder
//!   theorem and lifted to rationals by Wang's rational reconstruction; a
//!   slot is accepted when the next prime's image agrees with the lift. A
//!   prime whose image has another shape is unlucky for that slot. Later
//!   primes sample only the targets of slots still open, on the grid those
//!   need, and form only the pivots their expansions need
//!   ([`Program::needed`]).
//!
//! Every slot is then checked at eight fresh points modulo two fresh primes
//! below 2^61 against the compiled replay: no denominator may vanish there
//! and every value must agree (a disagreement among lifts the verification
//! alone was to confirm reopens them for another prime). The lifts are then
//! checked against the modular elimination itself ([`check_modular`]: its
//! expansion of each target at the box's modular point, modulo [`P`]). The
//! rules are only the targets' (`target = sum c_l leaf_l`), canonical over
//! `Z[params]`; each strictly descends in the solvers' order (checked), and
//! each nonconstant denominator's irreducible factors are its guards, a
//! subset of the exact replay's.
//!
//! When it runs ([`exact_or_reconstructed`], `RUSTFLOW_ENVELOPE_RECONSTRUCT`
//! = `auto`, the default): on a box whose exact replay is expensive (at least
//! [`MIN_STRUCTURAL`] structural pivots or [`MIN_WORK`] formation work, the
//! work weighed by its formation depth, [`exact_depth_factor`]) with one or
//! two parameters. A probe samples one line in each parameter
//! (points that become the first prime's grid), which gives the Thiele
//! lengths; the reconstruction is taken when its estimate is within its
//! limit ([`Cost`]): the exact replay's estimate (formation work and the
//! insertion of its rules), plus the symbolic graph's replays of those rules
//! that it saves up to a cap, or a larger cap when the exact replay's
//! estimated memory exceeds what the process may hold. Every estimate is
//! structural except the price of a pass, which is the probe's measured
//! rate once it has timed passes long enough to measure
//! ([`PassPrice::measured`]); the runtime safety nets (the wall-clock budget
//! of a taken reconstruction and the admission of its workers and samples by
//! the process's resident memory) are not structural either, and they fall
//! back to the exact replay. `force` takes it on every box, `off`
//! never. Any failure (degrees beyond the caps, a failed lift, verification
//! or check, the memory bound, the time budget, a modular structure that is
//! not generic) declines it with a stage line, and the exact replay runs as
//! before; when that would not fit, the box declines instead.
//!
//! The exact replay of a priced box (not a small one) runs within a runtime
//! budget ([`Watch`], E8a): about three times its estimated seconds, twice
//! its estimated bytes of exact values (counted as the replay forms, drops
//! and keeps its rows), and the projections of both from its progress. The
//! structural price cannot see the sizes of the exact rational functions:
//! D0434's boundary child of 37 depths and 5.98 M structural terms, priced
//! at 255 s and 5.2 GB, ran past 580 s while the process grew by 12 GB. A
//! replay over its budget stops; the reconstruction is then tried again up
//! to [`FORCED_SECS`] where its estimate declined it and fits there, and
//! otherwise the box declines.

use super::*;
use std::ops::Range;
use rug::ops::RemRounding;
use std::sync::atomic::AtomicBool;

/// Points per pass.
const LANES: usize = 8;
type Lane = [u64; LANES];

/// Extra points every Thiele fraction must reproduce.
const CHECK: usize = 2;

/// Boxes below both bounds go to the exact replay without a probe (`auto`):
/// it forms them in well under a second. The work is weighed by the
/// formation's depth ([`exact_depth_factor`]): a deep box of little work is
/// no small box.
pub(super) const MIN_STRUCTURAL: usize = 5_000;
pub(super) const MIN_WORK: u64 = 5_000_000;

/// The longest Thiele fraction in either parameter.
const MAX_THIELE: usize = 160;
/// The most grid points of one prime.
const MAX_GRID: usize = 40_000;
/// The most sampling primes.
const MAX_PRIMES: usize = 8;
/// Slots whose lines the probe follows at most (spread evenly).
const PROBE_SLOTS: usize = 16_384;
/// The most targets a probe pass expands.
const PROBE_TARGETS: usize = 256;
/// The tail of open functions, at most this share of them, that the
/// fresh-prime verification confirms instead of another sampling prime, if
/// each lift has at least `TAIL_MARGIN` bits to spare.
const TAIL_SHARE: f64 = 0.05;
const TAIL_MARGIN: u32 = 24;
/// The bits a lifted denominator must have to spare for the later primes to
/// fit the numerator alone ([`Lift::known`]).
const KNOWN_MARGIN: u32 = 20;

// The cost model of `auto` ([`Cost`]), in wall seconds on the fit's workers,
// calibrated on 16 workers (D0247, D2603 and D0434 part0, D0247's and
// D0471's costliest boundary children).

/// The share of the fit's workers either path keeps busy.
const EFFICIENCY: f64 = 0.7;
/// The exact replay: CPU seconds per unit of formation work, and wall
/// seconds per structural term of the insertion that follows it (D0247
/// part0: 16 s for 6.62 M terms).
const EXACT_CPU_PER_WORK: f64 = 16e-6;
const INSERT_PER_TERM: f64 = 2.5e-6;
/// The exact replay's formation work costs more the deeper its formation:
/// each depth composes exact rational functions of the depths below it, so
/// their degrees grow with the depth, and with them the arithmetic of a row
/// ([`exact_depth_factor`]). Up to [`EXACT_FLAT_DEPTHS`] depths the linear
/// price holds (E7a: envelope boxes of up to 45 depths replayed in 5 to 12 s
/// as priced, D2603's 73-target child of 25 depths in 0.7 times its price).
/// Beyond it the work is weighed by `(depths / 45) ^` [`EXACT_DEPTH_POWER`],
/// up to [`EXACT_DEPTH_CAP`] depths. Calibrated on D2603's 297-target child
/// box (E7a): 102 depths, priced 24 s and replayed in 1,265.5 s on 15
/// helpers, 53 times its price, where the power gives 52.9. The level loop's
/// exact rows of D0434 and D2603 (E7a) grow alike a row: 0.3 to 0.6 s a
/// thousand rows at 40 to 55 depths, 0.7 to 1.9 s at 60 to 65 (about four
/// times; the power gives 6.0 at 65), about 6 s at 70 to 95, and 7 to 29 s at
/// 120 to 125.
const EXACT_FLAT_DEPTHS: usize = 45;
const EXACT_DEPTH_POWER: f64 = 4.85;
const EXACT_DEPTH_CAP: usize = 105;
/// The exact replay's peak bytes per structural term, and the share of the
/// memory ceiling beyond which it is taken not to fit.
const EXACT_BYTES_PER_TERM: f64 = 800.0;
const EXACT_MEMORY_SHARE: f64 = 0.85;
/// The exact rules' downstream cost: the symbolic graph replays every
/// structural rule onto the box's leaves once per ε sample (16 in the five-
/// loop fits), at this many seconds per structural term and leaf. Measured
/// on 16 workers it ranges from 4e-8 (D0247 part0, η degrees <= 2) through
/// 2.6e-7 (D0471's `f92f844431bd`) and 1.6e-6 (D0247's `f85c23c6b166`) to
/// 3e-6..1.5e-5 (D0247's `efdc98c98956`, 52 to 645 s a replay): the cost
/// follows the rules' η degrees, which only the exact replay knows. The
/// value counts the savings on rules of the latter kind; the cap on them
/// ([`SPECULATIVE_SECS`]) bounds what a box with cheap replays can lose. The
/// reconstructed rules are only the targets', a term per target and leaf.
const REPLAYS: f64 = 16.0;
const REPLAY_PER_TERM_LEAF: f64 = 1e-6;
/// A reconstruction pass of eight points: CPU seconds per pivot entry of its
/// formation and of its targets' expansion, and wall seconds per formation
/// depth (its heaviest rows and its imbalance). Fitted to the probe passes
/// of D0247 part0 (0.82 s a pass), D0471's three `f92f844431bd` boxes (0.28
/// to 0.56 s, 26 to 30 depths) and D2603 part0 (4.2 s, priced 5.4 s) on 16
/// workers, when each heavy depth started threads of its own. The pass's
/// gang ([`Steps`]) left those boxes' passes where they were (E6.2: priced
/// 0.31, 0.48 and 0.68 s, measured 0.27, 0.29 and 0.49 s), so the depth's
/// term was not thread start-up and stays.
const FORM_CPU_PER_ENTRY: f64 = 4.4e-8;
const EXPAND_CPU_PER_ENTRY: f64 = 1.2e-7;
const PASS_PER_DEPTH: f64 = 9.5e-3;
/// Once the probe has timed this many passes, they average at least
/// [`MEASURED_PASS_FLOOR`] seconds a full pass (their formation, and their
/// expansion scaled from the probe's targets to all) and take at least
/// [`MEASURED_PROBE_FLOOR`] seconds together, its estimate prices the passes
/// at that measured rate instead of the model's ([`PassPrice::measured`]).
/// The model's price is off by a factor of two either way on production
/// boxes (E6b: D2603 part0 priced 12.66 s against 2.68 s of formation and
/// 1.09 s of expansion over 256 of 1,135 targets measured, 7.5 s for every
/// target; D0434's rank outlier priced 25.9 s against 50.2 s measured), and
/// by three to six on child boxes of many depths and few targets (int6:
/// D2603's 2-, 1- and 34-target children priced 0.24 to 0.31 s against 0.04
/// to 0.09 s measured, so three of them were declined that fit their limits;
/// E7.3 lowered the floors from 0.5 s a pass for them). The tests' clock
/// never prices a pass ([`clock_prices`]): only timings they inject do, so
/// that their estimates stay deterministic however slow the build or host.
const MEASURED_PASSES: usize = 2;
const MEASURED_PASS_FLOOR: f64 = 0.02;
const MEASURED_PROBE_FLOOR: f64 = 0.05;
/// The primes a reconstruction is priced at (E7.3, [`primes_estimate`]):
/// two, and one more for every [`DEGREES_PER_PRIME`] degrees of its probed
/// functions (the Thiele lengths less their nodes' and checks' three, summed
/// over the parameters). The integer coefficients grow about one bit per
/// degree (int6: 11 to 94 bits at 10 to 97 degrees, 0.8 to 1.3 bits a
/// degree), and a lift takes about twice their bits, the rational
/// coefficients of the monic images having numerators and denominators of
/// about their size; a 62-bit prime lifts about 45 degrees. Measured on the
/// 16 production boxes of int6: two primes up to 45 degrees (11 boxes, 4 of
/// them with a few functions taking a cheap third), three at 47 to 85 (and
/// at 49 to 63 a third for a share of 1 to 6% of the functions), four at
/// 103 (D2603's 297-target child, 94-bit coefficients). The two-prime model
/// had priced that child at 3,085 points against the 7,045 it took, and
/// D0247's `efdc98c98956` at 2,640 against 4,463.
const MIN_PRIMES: usize = 2;
const DEGREES_PER_PRIME: usize = 45;
/// Up to this many probed degrees the second prime fits every numerator to a
/// denominator the first lifted ([`Plan::Known`], the numerators' corner); a
/// larger function's denominator lifts only with the last prime, so each
/// prime before it samples the first's grid again (int6: second primes of
/// 48 to 252 points at 11 to 32 degrees, all corners; at 46 to 103 degrees
/// 0.89 to 1.0 times the first prime's points in 10 of 11 boxes).
const KNOWN_DEGREES: usize = 40;
/// The primes after which a function's denominator that its own lift does
/// not give yet ([`Lift::known`]) is lifted factor by factor from the
/// prime's image alone ([`factor_lift`], E9a, Fix C): its factors' small
/// coefficients lift from one prime where the expanded denominator's take
/// every prime of the lift. Above [`KNOWN_DEGREES`] each prime before the
/// last sampled the first prime's whole grid again (D0434's 105-master box:
/// three full grids of 2,877 points and a corner of 546 at 101 degrees);
/// with its denominator lifted after the first, every later prime samples
/// the corner alone. A later prime tries again with the factors whose
/// coefficients the earlier primes did not lift together with their
/// residues there, or where an earlier prime split a factor that is
/// irreducible over the rationals.
const FACTOR_PRIMES: usize = 3;
/// The reconstruction is taken when its estimate is at most the exact
/// replay's; up to this many seconds when the downstream replays it saves
/// make up the difference; and up to [`FORCED_SECS`] when the exact replay
/// would not fit (beyond it the box declines, Review E2b H2). When the
/// fit's helper threads are mostly taken ([`Cost::saturated`]) the limit is
/// the latency of a sample waiting on the box instead (E7.3): the exact
/// replay on the threads free and one sample's share of the downstream
/// replays.
const SPECULATIVE_SECS: f64 = 600.0;
const FORCED_SECS: f64 = 1_800.0;
/// The sanity bound on every limit (E9a, Fix J). The downstream replays
/// count in full, not only up to [`SPECULATIVE_SECS`], up to this many
/// seconds of limit: D0434's 105-master boundary child (E8a) had an exact
/// replay of 436 s and 13,053 s of downstream replays (7.77 M structural
/// terms onto 105 leaves at 16 ε samples), 13,489 s its own model gave the
/// exact route, against an F_p estimate of 3,906 s; the cap left a limit of
/// 1,036 s, so the solver took the route it priced three and a half times
/// higher, the exact replay ran over its budget and the family fell to a
/// closure of hours. Where the exact replay would not fit or ran over its
/// budget the limit is the exact route's modelled total, at least
/// [`FORCED_SECS`], up to this bound; beyond it a box declines whatever the
/// exact route would cost.
const ABSURD_SECS: f64 = 7_200.0;
/// The most passes a reconstruction runs at once ([`pass_width`]), and the
/// share of the memory left beside its base and samples their spare
/// buffers may take ([`Held::spares`]). A probe batch starts at one pass
/// and doubles up to [`PROBE_WIDTH`], so that its lines overshoot their
/// convergence by at most about the passes they took (E7.6).
const MAX_WIDTH: usize = 16;
const SPARE_SHARE: f64 = 0.25;
const PROBE_WIDTH: usize = 8;
/// A taken reconstruction declines once it has run this many times its
/// estimate and this many seconds longer (`auto`).
const BUDGET_FACTOR: f64 = 3.0;
const BUDGET_SLACK_SECS: f64 = 60.0;
/// The exact replay's runtime budget ([`Watch`], E8a), once the box was
/// priced (not a small box): it runs for at most [`BUDGET_FACTOR`] times its
/// estimate on the threads free when it was priced and [`BUDGET_SLACK_SECS`]
/// longer; its exact values hold at most [`EXACT_GROWTH_FACTOR`] times its
/// priced bytes and [`EXACT_GROWTH_SLACK`] more (at least its priced bytes,
/// at most what [`EXACT_MEMORY_SHARE`] of the memory ceiling leaves beside
/// the process); and from [`PROJECT_AFTER_SECS`] on, the share of its
/// formation work done may not project its time beyond that budget, nor the
/// share of its structural terms kept its bytes (from
/// [`PROJECT_MIN_SHARE`] of them). The structural price misses the sizes of
/// the exact rational functions, which only the replay meets: D0434's
/// boundary child (E7) of 1 target onto 105 leaves, 37 depths and 5.98 M
/// structural terms was priced at 255 s and 5.2 GB, and its replay still ran
/// after 580 s on about 7.5 threads while the process grew from 8.3 to
/// 20.3 GB, to the end of the fit; D2603's 2-target children of 25 depths
/// and like Thiele lengths replayed in a third of their price. The watch
/// samples the process's resident set and its progress every
/// [`WATCH_TICK_MILLIS`], and reports every [`WATCH_REPORT_MILLIS`].
const EXACT_GROWTH_FACTOR: f64 = 2.0;
const EXACT_GROWTH_SLACK: f64 = 1024.0 * 1024.0 * 1024.0;
const PROJECT_AFTER_SECS: f64 = BUDGET_SLACK_SECS;
const PROJECT_MIN_SHARE: f64 = 0.02;
const WATCH_TICK_MILLIS: u64 = 1_000;
const WATCH_REPORT_MILLIS: u64 = 60_000;

// ---------------------------------------------------------------------------
// The switch.

/// `RUSTFLOW_ENVELOPE_RECONSTRUCT`: `auto` (default), `force` or `off`.
pub(super) const MODE_VARIABLE: &str = "RUSTFLOW_ENVELOPE_RECONSTRUCT";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Mode {
    Auto,
    Force,
    Off,
}

#[cfg(test)]
thread_local! {
    pub(super) static TEST_MODE: std::cell::Cell<Option<Mode>> = const { std::cell::Cell::new(None) };
    pub(super) static TEST_FAULT: std::cell::Cell<Option<Fault>> = const { std::cell::Cell::new(None) };
    /// The probe's target limit (`PROBE_TARGETS`) on this thread.
    pub(super) static TEST_PROBE_TARGETS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
    /// The tail share (`TAIL_SHARE`) on this thread.
    pub(super) static TEST_TAIL_SHARE: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
    /// The exact replay counts as not fitting in memory on this thread.
    pub(super) static TEST_MEMORY_FORCED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// The exact replay's budget ([`ExactBudget`]: seconds, bytes) on this
    /// thread.
    pub(super) static TEST_EXACT_BUDGET: std::cell::Cell<Option<(f64, f64)>> = const { std::cell::Cell::new(None) };
    /// No box is small ([`small_box`]) on this thread.
    pub(super) static TEST_NOT_SMALL: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// The fewest pivots of a kept box the reconstruction may pass over
    /// ([`kept_box_pivots`]) on this thread.
    pub(super) static TEST_KEPT_BOX_PIVOTS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
    /// Exact replays (`exact_pivots`) this thread's envelopes ran.
    pub(super) static EXACT_REPLAYS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// The formation's inline bound ([`INLINE_WORK`]) on this thread.
    pub(super) static TEST_INLINE_WORK: std::cell::Cell<Option<u64>> = const { std::cell::Cell::new(None) };
    /// A digest of every pass's lanes on this thread (the passes' leader).
    pub(super) static PASS_DIGEST: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    /// The fit's workers a reconstruction on this thread takes.
    pub(super) static TEST_WORKERS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
    /// The numerator fits off on this thread: every slot by Thiele.
    pub(super) static TEST_THIELE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Every pass's measured formation and expansion seconds on this thread,
    /// in place of the clock's.
    pub(super) static TEST_PASS_SECS: std::cell::Cell<Option<(f64, f64)>> = const { std::cell::Cell::new(None) };
    /// The helper threads free for a reconstruction on this thread
    /// ([`available_threads`]), in place of the shared count's.
    pub(super) static TEST_FREE_HELPERS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
    /// The passes a reconstruction on this thread may run at once
    /// ([`pass_width`]); one unless set.
    pub(super) static TEST_WIDTH: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
    /// The most passes one batch of this thread's reconstructions ran at
    /// once.
    pub(super) static WIDEST: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// The cores a pass alone keeps busy ([`Timing::measured_cores`]) on
    /// this thread, in place of the measured ones.
    pub(super) static TEST_PASS_CORES: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
    /// The downstream replays' seconds ([`Cost::downstream`]) of every box
    /// on this thread, in place of the model's.
    pub(super) static TEST_DOWNSTREAM: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
    /// The share of denominators lifted factor by factor that prices a
    /// reconstruction's points ([`factored_share`]) on this thread.
    pub(super) static TEST_FACTORED_SHARE: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
    /// The bits a lift's own denominator must spare before a later prime
    /// knows it ([`Lift::known`], [`KNOWN_MARGIN`]) on this thread: more
    /// than any prime spares holds every function's own lift back, as
    /// above [`KNOWN_DEGREES`], so that only the lifts factor by factor
    /// give the denominators.
    pub(super) static TEST_KNOWN_MARGIN: std::cell::Cell<Option<u32>> = const { std::cell::Cell::new(None) };
    /// Every point this thread's reconstructions sampled ([`sample`]), by
    /// prime and point: its values, or none where it failed.
    pub(super) static SAMPLED: std::cell::RefCell<BTreeMap<(u64, [u64; 2]), Option<Vec<u64>>>> =
        const { std::cell::RefCell::new(BTreeMap::new()) };
}

/// Whether the clock's pass timings price a reconstruction
/// ([`PassPrice::measured`]): always, but in the tests only the timings
/// they inject ([`TEST_PASS_SECS`]), so that their estimates are the
/// model's however slow the build or the host.
fn clock_prices() -> bool {
    #[cfg(test)]
    return TEST_PASS_SECS.with(std::cell::Cell::get).is_some();
    #[cfg(not(test))]
    true
}

/// Folds a pass's lanes into [`PASS_DIGEST`], on the passes' leader in
/// their order.
#[cfg(test)]
fn digest(lanes: &[Option<Vec<u64>>]) {
    PASS_DIGEST.with(|d| {
        let mut digest = d.get();
        for lane in lanes {
            for &v in lane.iter().flatten() {
                digest = (digest ^ v).wrapping_mul(0x0100_0000_01b3);
            }
            digest = digest.rotate_left(7) ^ u64::from(lane.is_none());
        }
        d.set(digest);
    });
}

/// The calling thread's CPU time in nanoseconds (E9a, Fix B), 0 where the
/// platform does not report it.
fn thread_cpu_ns() -> u64 {
    #[cfg(unix)]
    {
        let mut t = libc::timespec { tv_sec: 0, tv_nsec: 0 };
        // SAFETY: clock_gettime only writes the timespec it is given.
        if unsafe { libc::clock_gettime(libc::CLOCK_THREAD_CPUTIME_ID, &mut t) } == 0 {
            return (t.tv_sec.max(0) as u64).saturating_mul(1_000_000_000).saturating_add(t.tv_nsec.max(0) as u64);
        }
    }
    0
}

/// The threads one pass keeps busy (E9a, Fix B): the structural bound
/// ([`Sampler::parallelism`], its formation's work over its span), or the
/// cores the passes measured alone used when that is less
/// ([`Timing::measured_cores`]). D0434's passes (E8a) were priced to fill
/// the 16 workers, so they ran one at a time, while one used about 6 to 7.5
/// cores at the top level and about 3 beside the fit's busy samples.
fn pass_parallelism(structural: f64, measured: Option<f64>) -> f64 {
    match measured {
        Some(cores) if cores.is_finite() && cores > 0.0 => structural.min(cores.max(1.0)),
        _ => structural,
    }
}

/// The passes a reconstruction with `workers` admitted workers runs at once
/// for `batches` batches of points (E7.6, [`Sampler::passes`]): the workers
/// over the threads one pass keeps busy (`parallelism`,
/// [`Sampler::parallelism`]), at most [`MAX_WIDTH`]; their spare buffers may
/// take fewer ([`Held::spares`]). A pass of many light depths keeps about
/// one thread busy and runs beside as many others as there are workers; a
/// pass whose depths take every worker runs alone. One in the tests unless
/// [`TEST_WIDTH`] says otherwise.
fn pass_width(workers: usize, batches: usize, parallelism: f64) -> usize {
    #[cfg(test)]
    let (workers, parallelism) =
        (TEST_WIDTH.with(std::cell::Cell::get).unwrap_or(1).min(workers.max(MAX_WIDTH)), parallelism.min(1.0));
    width_of(workers, batches, parallelism)
}

/// [`pass_width`] by its parts: `workers` over `parallelism`, at least one,
/// at most [`MAX_WIDTH`] and `batches`. The passes run at once share the
/// workers ([`Sampler::passes`]: each on `workers / width` threads), so
/// they never take more threads than the workers, nor more memory than
/// their spare buffers ([`Held::spares`]).
fn width_of(workers: usize, batches: usize, parallelism: f64) -> usize {
    let width = (workers as f64 / parallelism.max(1.0)).round() as usize;
    width.min(MAX_WIDTH).clamp(1, batches.max(1))
}

/// The threads the fit's other work leaves free by the CPU it uses
/// ([`super::cpu_free_threads`], E9a, Fix A), at most `workers`; `None`
/// where they cannot be measured.
fn cpu_free_threads(workers: usize) -> Option<usize> {
    super::cpu_free_threads(workers.max(1))
}

/// The threads a reconstruction of a fit with `workers` workers could take
/// now (E7.3): its caller's and the helpers free in the envelopes' shared
/// count ([`super::free_helpers`], a hint), at most `workers`. In the
/// tests, `workers` unless [`TEST_FREE_HELPERS`] says otherwise.
fn available_threads(workers: usize) -> usize {
    let workers = workers.max(1);
    #[cfg(test)]
    return TEST_FREE_HELPERS.with(std::cell::Cell::get).map_or(workers, |free| (1 + free).min(workers));
    #[cfg(not(test))]
    (1 + super::free_helpers(workers)).min(workers)
}

/// The numerator fits off (tests): every slot by Thiele, as before E6.2.
fn thiele_only() -> bool {
    #[cfg(test)]
    if TEST_THIELE.with(std::cell::Cell::get) {
        return true;
    }
    false
}

/// The fit's workers of `cx`, or the tests' count on this thread.
fn fit_workers<const N: usize>(cx: &Context<'_, N>) -> usize {
    #[cfg(test)]
    if let Some(workers) = TEST_WORKERS.with(|c| c.get()) {
        return workers;
    }
    cx.workers
}

/// The most targets a probe pass expands.
fn probe_target_limit() -> usize {
    #[cfg(test)]
    if let Some(n) = TEST_PROBE_TARGETS.with(|c| c.get()) {
        return n;
    }
    PROBE_TARGETS
}

/// The share of functions the verification may confirm alone.
fn tail_share() -> f64 {
    #[cfg(test)]
    if let Some(share) = TEST_TAIL_SHARE.with(|c| c.get()) {
        return share;
    }
    TAIL_SHARE
}

/// Faults the tests inject on the calling thread.
#[cfg_attr(not(test), allow(dead_code))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Fault {
    /// One lifted coefficient confirmed by a prime is off by one before the
    /// first verification.
    Verify,
    /// One lifted coefficient confirmed by the verification alone (the
    /// tail) is off by one before the first verification.
    VerifyTail,
    /// The probe's Thiele lengths exceed the cap.
    Degree,
    /// The discovery misses one leaf of a target.
    Support,
    /// As `Support`, but only the verification's passes flag the target
    /// reaching it.
    SupportLate,
    /// The second sampling prime divides a route row's denominator.
    RoutePrime,
    /// Every point of the second sampling prime fails.
    Unlucky,
    /// The samples never fit in memory.
    Held,
    /// The modular elimination's values of the first target are off by one.
    Modular,
    /// The discovery finds every target zero at its points.
    Zero,
    /// No denominator is known to a later prime ([`Lift::known`]).
    Known,
    /// Every lifted denominator is wrong (and taken).
    KnownWrong,
    /// No denominator is the product of its parts in one parameter alone
    /// ([`Plan::Separated`]).
    Mixed,
}

#[cfg(test)]
fn fault(f: Fault) -> bool {
    TEST_FAULT.with(|c| c.get()) == Some(f)
}

#[cfg(not(test))]
fn fault(_: Fault) -> bool {
    false
}

fn parse_mode(value: Option<&str>) -> Result<Mode> {
    match value.map(str::trim) {
        None | Some("") | Some("auto") => Ok(Mode::Auto),
        Some("force") => Ok(Mode::Force),
        Some("off") => Ok(Mode::Off),
        Some(other) => Err(crate::Error::InvalidInput(format!(
            "{MODE_VARIABLE}={other:?} is not one of auto, force or off"
        ))),
    }
}

fn mode() -> Result<Mode> {
    #[cfg(test)]
    if let Some(mode) = TEST_MODE.with(|c| c.get()) {
        return Ok(mode);
    }
    parse_mode(std::env::var(MODE_VARIABLE).ok().as_deref())
}

/// The fewest pivots of a box whose targets the F_p reconstruction may take
/// rather than the exact replay ([`MIN_STRUCTURAL`]: a box below it and
/// [`MIN_WORK`] goes to the exact replay unpriced, [`small_box`]), and none
/// (`usize::MAX`) with the reconstruction `off` or its switch invalid. A
/// call declines a kept box of at least this many pivots that is much larger
/// than its own box (E10, D0434; `envelope::kept::oversized`): a
/// reconstruction passes over the whole formation of the box it gets, which a
/// larger box's rows lengthen, to save only a smaller box's elimination.
pub(super) fn kept_box_pivots() -> usize {
    #[cfg(test)]
    if let Some(pivots) = TEST_KEPT_BOX_PIVOTS.with(std::cell::Cell::get) {
        return pivots;
    }
    match mode() {
        Ok(Mode::Auto | Mode::Force) => MIN_STRUCTURAL,
        Ok(Mode::Off) | Err(_) => usize::MAX,
    }
}

// ---------------------------------------------------------------------------
// Arithmetic modulo one prime.

/// Arithmetic modulo an odd prime `q < 2^62` in canonical form.
#[derive(Clone, Copy, Debug)]
struct Zp {
    q: u64,
}

impl Zp {
    #[inline]
    fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.q as u128) as u64
    }
    #[inline]
    fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.q { s - self.q } else { s }
    }
    #[inline]
    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.q - b }
    }
    #[inline]
    fn neg(self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.q - a }
    }
    fn pow(self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1 % self.q;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    /// `1 / a` for `a != 0` (extended Euclid).
    fn inv(self, a: u64) -> u64 {
        debug_assert!(a != 0 && a < self.q);
        let (mut r0, mut r1) = (self.q as i128, a as i128);
        let (mut t0, mut t1) = (0i128, 1i128);
        while r1 != 0 {
            let k = r0 / r1;
            (r0, r1) = (r1, r0 - k * r1);
            (t0, t1) = (t1, t0 - k * t1);
        }
        debug_assert_eq!(r0, 1);
        t0.rem_euclid(self.q as i128) as u64
    }
    fn signed(self, v: i64) -> u64 {
        (v as i128).rem_euclid(self.q as i128) as u64
    }
    fn integer(self, value: &Integer) -> u64 {
        match value {
            Integer::Single(n) => self.signed(*n),
            Integer::Double(n) => n.get().rem_euclid(self.q as i128) as u64,
            Integer::Large(r) => r.mod_u64(self.q),
        }
    }
    fn big(self, value: &rug::Integer) -> u64 {
        let q = rug::Integer::from(self.q);
        value.clone().rem_euc(&q).to_u64().expect("a residue below q")
    }
}

/// Montgomery arithmetic modulo an odd prime `q < 2^62` (the lanes): values
/// are `a 2^64 mod q`.
#[derive(Clone, Copy, Debug)]
struct Mont {
    q: u64,
    ninv: u64,
    r2: u64,
    one: u64,
}

impl Mont {
    fn new(q: u64) -> Self {
        assert!(q % 2 == 1 && q < 1 << 62, "a Montgomery prime is odd and below 2^62");
        // q q = 1 mod 8; each Newton step doubles the correct low bits.
        let mut x: u64 = q;
        for _ in 0..6 {
            x = x.wrapping_mul(2u64.wrapping_sub(q.wrapping_mul(x)));
        }
        let r = ((1u128 << 64) % q as u128) as u64;
        let r2 = ((r as u128 * r as u128) % q as u128) as u64;
        Mont {
            q,
            ninv: x.wrapping_neg(),
            r2,
            one: r,
        }
    }
    #[inline(always)]
    fn redc(self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.ninv);
        let u = ((t + m as u128 * self.q as u128) >> 64) as u64;
        if u >= self.q { u - self.q } else { u }
    }
    #[inline(always)]
    fn mul(self, a: u64, b: u64) -> u64 {
        self.redc(a as u128 * b as u128)
    }
    #[inline(always)]
    fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.q { s - self.q } else { s }
    }
    #[inline(always)]
    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.q - b }
    }
    fn to(self, a: u64) -> u64 {
        self.mul(a % self.q, self.r2)
    }
    fn from(self, a: u64) -> u64 {
        self.redc(a as u128)
    }
    fn pow(self, mut a: u64, mut e: u64) -> u64 {
        let mut r = self.one;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    fn inv(self, a: u64) -> u64 {
        self.pow(a, self.q - 2)
    }
}

/// Deterministic Miller-Rabin for 64-bit integers.
fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n.is_multiple_of(p) {
            return n == p;
        }
    }
    let z = Zp { q: n };
    let (mut d, mut s) = (n - 1, 0);
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'bases: for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = z.pow(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = z.mul(x, x);
            if x == n - 1 {
                continue 'bases;
            }
        }
        return false;
    }
    true
}

/// The primes below `top`, largest first.
struct Primes {
    next: u64,
}

impl Primes {
    fn below(top: u64) -> Self {
        Primes { next: top - 1 }
    }
}

impl Iterator for Primes {
    type Item = u64;
    fn next(&mut self) -> Option<u64> {
        while self.next > 3 {
            let n = self.next;
            self.next -= 1;
            if is_prime(n) {
                return Some(n);
            }
        }
        None
    }
}

/// The sampling primes (just below 2^62) and the verification primes (just
/// below the envelope's own prime 2^61 - 1): disjoint, all fresh.
fn sampling_primes() -> Primes {
    Primes::below(1 << 62)
}
fn verification_primes() -> Primes {
    Primes::below(P)
}

/// xorshift64*: the points.
struct Draw(u64);

impl Draw {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    /// A value in `[1, q)` not in `taken`.
    fn fresh(&mut self, q: u64, taken: &[u64]) -> u64 {
        loop {
            let v = self.next() % q;
            if v != 0 && !taken.contains(&v) {
                return v;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Dense univariate polynomials modulo a prime (lowest degree first, trimmed).

fn trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn padd(z: Zp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    trim((0..n).map(|i| z.add(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0))).collect())
}

fn pmul(z: Zp, a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = z.add(out[i + j], z.mul(x, y));
        }
    }
    trim(out)
}

fn pscale(z: Zp, a: &[u64], c: u64) -> Vec<u64> {
    trim(a.iter().map(|&x| z.mul(x, c)).collect())
}

/// `(quotient, remainder)` of `a / b`, `b` nonzero.
fn pdivmod(z: Zp, a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let mut r = a.to_vec();
    let lead = z.inv(*b.last().expect("a nonzero divisor"));
    let mut quotient = vec![0u64; (a.len() + 1).saturating_sub(b.len())];
    while r.len() >= b.len() && !r.is_empty() {
        let c = z.mul(*r.last().expect("nonempty"), lead);
        let k = r.len() - b.len();
        quotient[k] = c;
        for (i, &y) in b.iter().enumerate() {
            r[k + i] = z.sub(r[k + i], z.mul(c, y));
        }
        r = trim(r);
    }
    (trim(quotient), r)
}

fn pmonic(z: Zp, a: &[u64]) -> Vec<u64> {
    match a.last() {
        Some(&lead) => pscale(z, a, z.inv(lead)),
        None => Vec::new(),
    }
}

/// The monic gcd (`[]` if both are zero).
fn pgcd(z: Zp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let (mut a, mut b) = (a.to_vec(), b.to_vec());
    while !b.is_empty() {
        let (_, r) = pdivmod(z, &a, &b);
        a = b;
        b = r;
    }
    pmonic(z, &a)
}

fn pexact(z: Zp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let (q, r) = pdivmod(z, a, b);
    debug_assert!(r.is_empty(), "an exact division");
    q
}

// ---------------------------------------------------------------------------
// Thiele interpolation.

/// A Thiele continued fraction `a_0 + (x - x_0) / (a_1 + (x - x_1) / ...)`
/// grown point by point: a point it already reproduces counts towards
/// [`CHECK`]; another adds a coefficient (a point where that would divide by
/// zero, which random points meet with probability ~1/q, is skipped).
#[derive(Clone, Debug, Default)]
struct Thiele {
    nodes: Vec<u64>,
    a: Vec<u64>,
    agreed: usize,
    skipped: usize,
}

impl Thiele {
    fn eval(&self, z: Zp, x: u64) -> Option<u64> {
        let mut v = *self.a.last()?;
        for j in (0..self.a.len() - 1).rev() {
            if v == 0 {
                return None;
            }
            v = z.add(self.a[j], z.mul(z.sub(x, self.nodes[j]), z.inv(v)));
        }
        Some(v)
    }

    fn push(&mut self, z: Zp, x: u64, y: u64) {
        if !self.a.is_empty() && self.eval(z, x) == Some(y) {
            self.agreed += 1;
            return;
        }
        let mut r = y;
        for j in 0..self.a.len() {
            let d = z.sub(r, self.a[j]);
            if d == 0 {
                self.skipped += 1;
                return;
            }
            r = z.mul(z.sub(x, self.nodes[j]), z.inv(d));
        }
        if !self.a.is_empty() && r == 0 {
            self.skipped += 1;
            return;
        }
        self.agreed = 0;
        self.nodes.push(x);
        self.a.push(r);
    }

    fn converged(&self) -> bool {
        self.agreed >= CHECK
    }

    /// Points it needs: its nodes and the checks.
    fn points(&self) -> usize {
        self.nodes.len() + CHECK
    }

    /// The fraction as `(numerator, denominator)` in lowest terms, the
    /// denominator monic; zero is `([], [1])`.
    fn rational(&self, z: Zp) -> (Vec<u64>, Vec<u64>) {
        let Some(&last) = self.a.last() else { return (Vec::new(), vec![1]) };
        let (mut p, mut d) = (trim(vec![last]), vec![1u64]);
        for j in (0..self.a.len() - 1).rev() {
            // a_j + (x - x_j) / (p / d) = (a_j p + (x - x_j) d) / p
            let next = padd(z, &pscale(z, &p, self.a[j]), &pmul(z, &[z.neg(self.nodes[j]), 1], &d));
            d = p;
            p = next;
        }
        if p.is_empty() {
            return (Vec::new(), vec![1]);
        }
        let g = pgcd(z, &p, &d);
        if g.len() > 1 {
            p = pexact(z, &p, &g);
            d = pexact(z, &d, &g);
        }
        let lead = z.inv(*d.last().expect("a nonzero denominator"));
        (pscale(z, &p, lead), pscale(z, &d, lead))
    }
}

/// Push `points` (abscissa and the values by slot), in order, onto every
/// unconverged line of `lines`, line `i` taking slot `probe[i]`, the lines
/// in chunks on up to `workers` threads ([`par_map`]): a push costs
/// O(length) modular inversions, and a probe follows up to [`PROBE_SLOTS`]
/// lines (E4: on one thread its passes took 4 to 7 s on D2603's formations
/// of about 9,000 rows, most of it here). Each line sees the pushes a
/// sequential loop gives it.
fn push_lines(
    lines: &mut [Thiele],
    probe: &[usize],
    points: &[(u64, &[u64])],
    z: Zp,
    workers: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
) -> Result<()> {
    push_lines_observed(lines, probe, points, z, workers, check, &|_| {})
}

/// The lines [`push_lines`] pushes in one chunk.
const PUSH_CHUNK: usize = 128;

/// [`push_lines`], calling `taken(c)` on the thread that takes chunk `c`
/// before it pushes that chunk's lines (the test of the threads observes
/// it).
fn push_lines_observed(
    lines: &mut [Thiele],
    probe: &[usize],
    points: &[(u64, &[u64])],
    z: Zp,
    workers: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
    taken: &(dyn Fn(usize) + Sync),
) -> Result<()> {
    const CHUNK: usize = PUSH_CHUNK;
    let n = lines.len().min(probe.len());
    if n == 0 || points.is_empty() {
        return Ok(());
    }
    let shared = Shared::new(&mut lines[..n]);
    par_map(workers, n.div_ceil(CHUNK), check, &|c| {
        taken(c);
        let range = c * CHUNK..((c + 1) * CHUNK).min(n);
        // SAFETY: each chunk of lines is pushed by the one thread that
        // took its index.
        let chunk = unsafe { shared.range_mut(range.clone()) };
        for (line, &s) in chunk.iter_mut().zip(&probe[range]) {
            for &(x, values) in points {
                if !line.converged() {
                    line.push(z, x, values[s]);
                }
            }
        }
    })?;
    Ok(())
}

/// Thiele through `points` in order: the fraction, if it converged.
fn thiele(z: Zp, points: impl IntoIterator<Item = (u64, u64)>) -> Option<Thiele> {
    let mut t = Thiele::default();
    for (x, y) in points {
        t.push(z, x, y);
        if t.converged() {
            return Some(t);
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Numerator fits (E6.2): a function times a known denominator is a
// polynomial, which Newton interpolation fits from its degree plus one
// points (Thiele takes about twice as many for a polynomial, and the
// denominator's degree more for a fraction).

/// `p` at `x`.
fn peval(z: Zp, p: &[u64], x: u64) -> u64 {
    p.iter().rev().fold(0, |acc, &c| z.add(z.mul(acc, x), c))
}

/// Newton interpolation at fixed nodes, the inverses of their differences
/// computed once: the rows of a grid share their nodes.
struct Nodes {
    xs: Vec<u64>,
    /// `inv[i][j - 1] = 1 / (x_i - x_{i - j})` for `1 <= j <= i`.
    inv: Vec<Vec<u64>>,
}

impl Nodes {
    /// Distinct `xs`.
    fn new(z: Zp, xs: Vec<u64>) -> Self {
        let inv = (0..xs.len()).map(|i| (1..=i).map(|j| z.inv(z.sub(xs[i], xs[i - j]))).collect()).collect();
        Nodes { xs, inv }
    }

    /// The divided differences of `ys` (a value per node): the Newton form.
    fn differences(&self, z: Zp, ys: &[u64]) -> Vec<u64> {
        let n = self.xs.len();
        let mut c = ys.to_vec();
        for j in 1..n {
            for i in (j..n).rev() {
                c[i] = z.mul(z.sub(c[i], c[i - 1]), self.inv[i][j - 1]);
            }
        }
        c
    }

    /// The Newton form `c` at `x`.
    fn eval(&self, z: Zp, c: &[u64], x: u64) -> u64 {
        (0..c.len()).rev().fold(0, |v, i| z.add(z.mul(v, z.sub(x, self.xs[i])), c[i]))
    }

    /// The Newton form `c` as coefficients, `degree + 1` of them.
    fn monomials(&self, z: Zp, c: &[u64], degree: usize) -> Vec<u64> {
        let mut p: Vec<u64> = Vec::with_capacity(c.len() + 1);
        for i in (0..c.len()).rev() {
            // p = p (x - x_i) + c_i
            p.insert(0, 0);
            for k in 0..p.len() - 1 {
                p[k] = z.sub(p[k], z.mul(self.xs[i], p[k + 1]));
            }
            p[0] = z.add(p[0], c[i]);
        }
        p.resize(degree + 1, 0);
        p
    }
}

/// A polynomial of two variables modulo a prime, by exponents: `p[i][j]`
/// is the coefficient of `x0^i x1^j`.
type Dense2 = Vec<Vec<u64>>;

/// What a numerator fit gave ([`fit_polynomial`]).
#[derive(Debug, PartialEq, Eq)]
enum Fit {
    /// The polynomial.
    Poly(Dense2),
    /// Too few points: the corner of the grid it needs.
    Short([usize; 2]),
    /// A check failed: not a polynomial of those degrees.
    Wrong,
}

/// The polynomial of degrees at most `degrees` (by parameter) through
/// `value(i, j)` (none where the replay failed) on the grid's corner of
/// `corner` values by parameter: every row (a first-parameter value) by
/// Newton in the second parameter, then each of its coefficients by Newton
/// in the first, each row and coefficient checked at every point of the
/// corner beyond its nodes (at least one). One parameter: the rows are its
/// values.
fn fit_polynomial(
    z: Zp,
    values: &[Vec<u64>; 2],
    corner: [usize; 2],
    degrees: [usize; 2],
    univariate: bool,
    value: &dyn Fn(usize, usize) -> Option<u64>,
) -> Fit {
    let [dx, dy] = degrees;
    let width = if univariate { 1 } else { corner[1].min(values[1].len()) };
    let wanted = if univariate { 1 } else { dy + 2 };
    let shared = (!univariate && width > dy).then(|| Nodes::new(z, values[1][..=dy].to_vec()));
    let mut rows: Vec<(u64, Vec<u64>)> = Vec::new();
    let mut short = 0usize;
    for i in 0..corner[0].min(values[0].len()) {
        let points: Vec<(usize, u64)> = (0..width).filter_map(|j| Some((j, value(i, j)?))).collect();
        if points.len() < wanted {
            short += 1;
            continue;
        }
        if univariate {
            rows.push((values[0][i], vec![points[0].1]));
            continue;
        }
        let complete = points[..=dy].iter().enumerate().all(|(k, p)| p.0 == k);
        let own;
        let nodes = match &shared {
            Some(nodes) if complete => nodes,
            _ => {
                own = Nodes::new(z, points[..=dy].iter().map(|p| values[1][p.0]).collect());
                &own
            }
        };
        let ys: Vec<u64> = points[..=dy].iter().map(|p| p.1).collect();
        let c = nodes.differences(z, &ys);
        if points[dy + 1..].iter().any(|&(j, v)| nodes.eval(z, &c, values[1][j]) != v) {
            return Fit::Wrong;
        }
        rows.push((values[0][i], nodes.monomials(z, &c, dy)));
    }
    if rows.len() < dx + 2 {
        let mut need = corner;
        if !univariate && width < dy + 2 {
            // Too narrow for a row.
            need = [corner[0].max(dx + 2), dy + 2];
        } else if !univariate && short * 2 > corner[0] {
            // Most rows short: a failed column.
            need[1] = corner[1] + 1;
        } else {
            need[0] = corner[0] + (dx + 2 - rows.len());
        }
        return Fit::Short(need);
    }
    let nodes = Nodes::new(z, rows[..=dx].iter().map(|r| r.0).collect());
    let mut out = vec![vec![0u64; dy + 1]; dx + 1];
    for k in 0..=dy {
        let ys: Vec<u64> = rows[..=dx].iter().map(|r| r.1[k]).collect();
        let c = nodes.differences(z, &ys);
        if rows[dx + 1..].iter().any(|r| nodes.eval(z, &c, r.0) != r.1[k]) {
            return Fit::Wrong;
        }
        for (i, v) in nodes.monomials(z, &c, dx).into_iter().enumerate() {
            out[i][k] = v;
        }
    }
    Fit::Poly(out)
}

/// What the first two lines of a grid in each parameter (at the other's
/// first two values) tell of a function of two parameters
/// ([`Plan::Separated`]): the parts of its denominator in one parameter
/// alone (`contents[p]`, monic in parameter `p`: the gcd of the two lines'
/// denominators, from which a factor in both parameters drops out, as it
/// takes other values on the two lines), whether the denominator is their
/// product (each line's denominator its parameter's part), and the degrees
/// of the numerator by parameter (the larger of its two lines').
struct Slices {
    contents: [Vec<u64>; 2],
    separable: bool,
    degrees: [usize; 2],
}

impl Slices {
    /// From the lines' fractions `(numerator, monic denominator)` by
    /// parameter and line.
    fn new(z: Zp, fractions: &[[(Vec<u64>, Vec<u64>); 2]; 2]) -> Self {
        let contents = [0, 1].map(|p| pgcd(z, &fractions[p][0].1, &fractions[p][1].1));
        let separable = (0..2).all(|p| fractions[p].iter().all(|(_, d)| *d == contents[p]));
        let degrees = [0, 1].map(|p| fractions[p].iter().map(|(n, _)| n.len().saturating_sub(1)).max().unwrap_or(0));
        Slices {
            contents,
            separable,
            degrees,
        }
    }
}

/// The image of `numerator / denominator` (dense, by parameter; coprime) in
/// normal form: the denominator's leading term (highest inner degree, then
/// outer) one; zero when the numerator is. `points`: the Thiele lengths a
/// later prime takes for it, `(outer, inner)`.
fn image_of_fraction(z: Zp, numerator: &Dense2, denominator: &Dense2, outer: usize, points: (usize, usize)) -> Image {
    let inner = 1 - outer;
    let nonzero = |p: &Dense2| -> Vec<([u16; 2], u64)> {
        let mut out = Vec::new();
        for (i, row) in p.iter().enumerate() {
            for (j, &c) in row.iter().enumerate() {
                if c != 0 {
                    out.push(([i as u16, j as u16], c));
                }
            }
        }
        out
    };
    let (n, d) = (nonzero(numerator), nonzero(denominator));
    if n.is_empty() {
        return Image {
            outer_points: points.0,
            inner_points: points.1,
            ..Image::zero()
        };
    }
    let lead = d.iter().max_by_key(|(e, _)| (e[inner], e[outer])).expect("a nonzero denominator").1;
    let scale = z.inv(lead);
    let mut terms: Vec<(u8, [u16; 2], u64)> = n
        .iter()
        .map(|&(e, c)| (0u8, e, z.mul(c, scale)))
        .chain(d.iter().map(|&(e, c)| (1u8, e, z.mul(c, scale))))
        .collect();
    terms.sort_unstable();
    Image {
        terms,
        outer_points: points.0,
        inner_points: points.1,
    }
}

/// The Thiele lengths `(outer, inner)` of a function of numerator and
/// denominator degrees `numerator` and `denominator` (by parameter): a
/// fraction of degrees `(n, m)` takes `max(2n, 2m + 1)` nodes and the
/// checks, and its coefficients in the outer parameter have at most the
/// denominator's outer degree below and the larger of the two above (the
/// grid of a later prime that reconstructs it by Thiele).
fn thiele_points(numerator: [usize; 2], denominator: [usize; 2], outer: usize, univariate: bool) -> (usize, usize) {
    let inner = 1 - outer;
    let length = |n: usize, m: usize| (2 * n).max(2 * m + 1) + CHECK;
    let o = length(numerator[outer].max(denominator[outer]), denominator[outer]);
    let i = if univariate { 1 } else { length(numerator[inner], denominator[inner]) };
    (o, i)
}

/// The highest exponent by parameter of the terms on `side`.
fn side_degrees(terms: impl Iterator<Item = (u8, [u16; 2])>, side: u8) -> [usize; 2] {
    terms
        .filter(|t| t.0 == side)
        .fold([0, 0], |acc, (_, e)| [acc[0].max(usize::from(e[0])), acc[1].max(usize::from(e[1]))])
}

/// The polynomial `a(x0) b(x1)`.
fn outer_product(z: Zp, a: &[u64], b: &[u64]) -> Dense2 {
    a.iter().map(|&x| b.iter().map(|&y| z.mul(x, y)).collect()).collect()
}

/// The coefficient polynomials of `p` in parameter `axis` (by the other
/// parameter's exponent), trimmed.
fn lines_along(p: &Dense2, axis: usize) -> Vec<Vec<u64>> {
    let (rows, cols) = (p.len(), p.first().map_or(0, Vec::len));
    if axis == 0 {
        (0..cols).map(|j| trim((0..rows).map(|i| p[i][j]).collect())).collect()
    } else {
        p.iter().map(|row| trim(row.clone())).collect()
    }
}

/// The content of `p` in parameter `axis`: the monic gcd of its coefficient
/// polynomials in that parameter (`[]` when `p` is zero).
fn content_along(z: Zp, p: &Dense2, axis: usize) -> Vec<u64> {
    let mut g: Vec<u64> = Vec::new();
    for line in lines_along(p, axis) {
        if !line.is_empty() {
            g = if g.is_empty() { pmonic(z, &line) } else { pgcd(z, &g, &line) };
            if g.len() == 1 {
                break;
            }
        }
    }
    g
}

/// `p` with every coefficient polynomial in parameter `axis` divided by `g`
/// (exactly).
fn divide_along(z: Zp, p: &Dense2, g: &[u64], axis: usize) -> Dense2 {
    let (rows, cols) = (p.len(), p.first().map_or(0, Vec::len));
    let mut out = vec![vec![0u64; cols]; rows];
    for (k, line) in lines_along(p, axis).into_iter().enumerate() {
        for (e, c) in pexact(z, &line, g).into_iter().enumerate() {
            if axis == 0 {
                out[e][k] = c;
            } else {
                out[k][e] = c;
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// One slot's image modulo one prime.

/// A coefficient's image modulo one prime in normal form: its numerator and
/// denominator terms `(side, exponents by parameter, value)` (side 0 the
/// numerator), sorted, the denominator's leading term (highest inner degree,
/// then highest outer degree) one; and the grid it needed, in outer and
/// inner points.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Image {
    terms: Vec<(u8, [u16; 2], u64)>,
    outer_points: usize,
    inner_points: usize,
}

impl Image {
    fn zero() -> Self {
        Image {
            terms: vec![(1, [0, 0], 1)],
            outer_points: CHECK + 1,
            inner_points: CHECK + 1,
        }
    }
    fn shape(&self) -> impl Iterator<Item = (u8, [u16; 2])> + '_ {
        self.terms.iter().map(|(s, e, _)| (*s, *e))
    }
}

/// Why a slot has no image modulo a prime yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Need {
    /// More values of the outer parameter.
    Outer,
    /// More values of the inner parameter.
    Inner,
    /// Longer lines: the first two lines in each parameter of at least this
    /// many values ([`Plan::Separated`]).
    Lines([usize; 2]),
    /// A larger corner: at least this many values by parameter
    /// ([`Plan::Known`], [`Plan::Separated`]).
    Corner([usize; 2]),
    /// The plan does not apply to it (a denominator in both parameters, or a
    /// check failed): Thiele on every point of the grid.
    Thiele,
}

/// How a slot is reconstructed modulo one prime (E6.2).
#[derive(Clone, Debug, PartialEq, Eq)]
enum Plan {
    /// Thiele of Thiele on every point of the grid ([`reconstruct_slot`]).
    Thiele,
    /// Two parameters, no denominator known: the parts of its denominator
    /// in one parameter alone from the grid's first two lines in each
    /// parameter ([`Slices`]); when the denominator is their product, the
    /// values times it are its numerator, a polynomial fitted on the grid's
    /// corner ([`reconstruct_separated`]).
    Separated,
    /// Its denominator lifted from the earlier primes (its terms modulo this
    /// prime): the values times it are its numerator, of at most `degrees`
    /// by parameter, fitted on the grid's corner ([`reconstruct_known`]).
    Known {
        denominator: Vec<([u16; 2], u64)>,
        degrees: [usize; 2],
    },
}

/// A prime's grid: the values of each parameter (one value, unused, for the
/// second of a single parameter), and the slot values at the grid points
/// sampled so far, keyed by their value indices. The points it samples:
/// every point of its values (`full`, Thiele), or the first two lines in
/// each parameter (`lines[p]` values of parameter `p` at the other's first
/// two) and the corner (`corner[p]` values by parameter) that the numerator
/// fits take.
struct Grid {
    z: Zp,
    values: [Vec<u64>; 2],
    samples: HashMap<[u16; 2], Vec<u64>>,
    /// Points whose replay failed (a lead vanished there).
    failed: HashSet<[u16; 2]>,
    full: bool,
    lines: [usize; 2],
    corner: [usize; 2],
}

impl Grid {
    fn new(q: u64, univariate: bool) -> Self {
        Grid {
            z: Zp { q },
            values: [Vec::new(), if univariate { vec![0] } else { Vec::new() }],
            samples: HashMap::new(),
            failed: HashSet::new(),
            full: true,
            lines: [0, 0],
            corner: [0, 0],
        }
    }

    /// The value of `slot` at outer index `i` and inner index `j`.
    fn value(&self, outer: usize, i: usize, j: usize, slot: usize) -> Option<u64> {
        let mut key = [0u16; 2];
        key[outer] = i as u16;
        key[1 - outer] = j as u16;
        self.samples.get(&key).map(|v| v[slot])
    }

    /// The value of `slot` at the value indices `key` by parameter.
    fn at(&self, key: [usize; 2], slot: usize) -> Option<u64> {
        self.samples.get(&[key[0] as u16, key[1] as u16]).map(|v| v[slot])
    }

    /// Whether the grid samples the point of indices `i`, `j`.
    fn covers(&self, i: usize, j: usize) -> bool {
        self.full || (j < 2 && i < self.lines[0]) || (i < 2 && j < self.lines[1]) || (i < self.corner[0] && j < self.corner[1])
    }

    /// The points the grid samples.
    fn size(&self) -> usize {
        let mut n = 0;
        for i in 0..self.values[0].len() {
            n += (0..self.values[1].len()).filter(|&j| self.covers(i, j)).count();
        }
        n
    }

    /// Grid keys it samples, not sampled nor failed.
    fn missing(&self) -> Vec<[u16; 2]> {
        let mut out = Vec::new();
        for i in 0..self.values[0].len() {
            for j in 0..self.values[1].len() {
                let key = [i as u16, j as u16];
                if self.covers(i, j) && !self.samples.contains_key(&key) && !self.failed.contains(&key) {
                    out.push(key);
                }
            }
        }
        out
    }

    /// The point of `key`.
    fn point(&self, key: [u16; 2]) -> [u64; 2] {
        [self.values[0][usize::from(key[0])], self.values[1][usize::from(key[1])]]
    }

    /// Grow parameter `p` to `count` distinct values.
    fn grow(&mut self, p: usize, count: usize, draw: &mut Draw) {
        while self.values[p].len() < count {
            let v = draw.fresh(self.z.q, &self.values[p]);
            self.values[p].push(v);
        }
    }

    /// Bytes one point's samples hold.
    fn point_bytes(slots: usize) -> usize {
        slots * 8 + 64
    }
}

/// The points of the first two lines in each parameter of `lines` values
/// and of the corner of `corner` values by parameter.
fn region_points(lines: [usize; 2], corner: [usize; 2]) -> usize {
    let (n0, n1) = (lines[0].max(corner[0]).max(2), lines[1].max(corner[1]).max(2));
    let mut n = 0;
    for i in 0..n0 {
        n += (0..n1)
            .filter(|&j| (j < 2 && i < lines[0]) || (i < 2 && j < lines[1]) || (i < corner[0] && j < corner[1]))
            .count();
    }
    n
}

/// The image of `slot` from `grid` by `plan` (one parameter when
/// `univariate`; `outer` the outer parameter's index), or what it lacks.
/// `mixed` (a test fault): no denominator is separable.
fn reconstruct_planned(
    grid: &Grid,
    slot: usize,
    univariate: bool,
    outer: usize,
    plan: &Plan,
    mixed: bool,
) -> std::result::Result<Image, Need> {
    match plan {
        Plan::Thiele => reconstruct_slot(grid, slot, univariate, outer),
        Plan::Separated => reconstruct_separated(grid, slot, outer, mixed),
        Plan::Known { denominator, degrees } => reconstruct_known(grid, slot, univariate, outer, denominator, *degrees),
    }
}

/// [`Plan::Known`]: the values of `slot` times `denominator` (its terms
/// modulo the grid's prime, the leading one one) fitted on the grid's
/// corner by a polynomial of at most `degrees`; the function's image is
/// that numerator over the denominator. A failed check (the lifted
/// denominator wrong, or the numerator of higher degree) leaves the slot to
/// Thiele.
fn reconstruct_known(
    grid: &Grid,
    slot: usize,
    univariate: bool,
    outer: usize,
    denominator: &[([u16; 2], u64)],
    degrees: [usize; 2],
) -> std::result::Result<Image, Need> {
    let z = grid.z;
    let wanted = [degrees[0] + 2, if univariate { 1 } else { degrees[1] + 2 }];
    if grid.corner[0] < wanted[0] || grid.corner[1] < wanted[1] {
        return Err(Need::Corner([grid.corner[0].max(wanted[0]), grid.corner[1].max(wanted[1])]));
    }
    let den = side_degrees(denominator.iter().map(|(e, _)| (1u8, *e)), 1);
    let mut dense: Dense2 = vec![vec![0u64; den[1] + 1]; den[0] + 1];
    for &(e, c) in denominator {
        dense[usize::from(e[0])][usize::from(e[1])] = c;
    }
    // The denominator on each row: a polynomial in the second parameter.
    let rows: Vec<Vec<u64>> = (0..grid.corner[0].min(grid.values[0].len()))
        .map(|i| {
            let x = grid.values[0][i];
            (0..=den[1]).map(|j| peval(z, &(0..=den[0]).map(|k| dense[k][j]).collect::<Vec<_>>(), x)).collect()
        })
        .collect();
    let value = |i: usize, j: usize| Some(z.mul(grid.at([i, j], slot)?, peval(z, &rows[i], grid.values[1][j])));
    match fit_polynomial(z, &grid.values, grid.corner, degrees, univariate, &value) {
        Fit::Poly(numerator) => {
            let points = thiele_points(degrees, den, outer, univariate);
            Ok(image_of_fraction(z, &numerator, &dense, outer, points))
        }
        Fit::Short(corner) => Err(Need::Corner(corner)),
        Fit::Wrong => Err(Need::Thiele),
    }
}

/// [`Plan::Separated`]: Thiele on the grid's first two lines in each
/// parameter gives the parts of the denominator of `slot` in one parameter
/// alone ([`Slices`]); when the denominator is their product, the values
/// times it are fitted on the grid's corner by a polynomial of the lines'
/// degrees, and the function's image is that numerator over the product
/// (less any factor of the lines' gcd the numerator shares: an accident of
/// the lines). Otherwise, or when a check fails, the slot is left to
/// Thiele.
fn reconstruct_separated(grid: &Grid, slot: usize, outer: usize, mixed: bool) -> std::result::Result<Image, Need> {
    let z = grid.z;
    let mut fractions: [[(Vec<u64>, Vec<u64>); 2]; 2] = Default::default();
    let mut lines = grid.lines;
    let mut short = false;
    for p in 0..2 {
        let n = grid.lines[p].min(grid.values[p].len());
        for l in 0..2 {
            let points: Vec<(u64, u64)> = (0..n)
                .filter_map(|k| {
                    let mut key = [0usize; 2];
                    key[p] = k;
                    key[1 - p] = l;
                    Some((grid.values[p][k], grid.at(key, slot)?))
                })
                .collect();
            // Most of a line failed: a pole of the denominator along it.
            if 2 * points.len() < n {
                return Err(Need::Thiele);
            }
            match thiele(z, points) {
                Some(t) => fractions[p][l] = t.rational(z),
                None => {
                    lines[p] = lines[p].max(n + (n / 8).max(2));
                    short = true;
                }
            }
        }
    }
    if short {
        return Err(Need::Lines(lines));
    }
    let slices = Slices::new(z, &fractions);
    if !slices.separable || mixed {
        return Err(Need::Thiele);
    }
    let wanted = [slices.degrees[0] + 2, slices.degrees[1] + 2];
    if grid.corner[0] < wanted[0] || grid.corner[1] < wanted[1] {
        return Err(Need::Corner([grid.corner[0].max(wanted[0]), grid.corner[1].max(wanted[1])]));
    }
    let [mut d0, mut d1] = slices.contents;
    let at: [Vec<u64>; 2] = [(0usize, &d0), (1, &d1)]
        .map(|(p, d)| (0..grid.corner[p].min(grid.values[p].len())).map(|k| peval(z, d, grid.values[p][k])).collect());
    let value = |i: usize, j: usize| Some(z.mul(grid.at([i, j], slot)?, z.mul(at[0][i], at[1][j])));
    match fit_polynomial(z, &grid.values, grid.corner, slices.degrees, false, &value) {
        Fit::Poly(mut numerator) => {
            for (axis, d) in [(0usize, &mut d0), (1, &mut d1)] {
                let content = content_along(z, &numerator, axis);
                if content.is_empty() {
                    break;
                }
                let g = pgcd(z, &content, d);
                if g.len() > 1 {
                    numerator = divide_along(z, &numerator, &g, axis);
                    *d = pexact(z, d, &g);
                }
            }
            let num = side_degrees(
                numerator.iter().enumerate().flat_map(|(i, row)| {
                    row.iter().enumerate().filter(|(_, c)| **c != 0).map(move |(j, _)| (0u8, [i as u16, j as u16]))
                }),
                0,
            );
            let points = thiele_points(num, [d0.len() - 1, d1.len() - 1], outer, false);
            Ok(image_of_fraction(z, &numerator, &outer_product(z, &d0, &d1), outer, points))
        }
        Fit::Short(corner) => Err(Need::Corner(corner)),
        Fit::Wrong => Err(Need::Thiele),
    }
}

/// The image of `slot` from `grid` (one parameter when `univariate`), or
/// what it lacks; `outer` is the outer parameter's index.
fn reconstruct_slot(grid: &Grid, slot: usize, univariate: bool, outer: usize) -> std::result::Result<Image, Need> {
    let z = grid.z;
    let inner = 1 - outer;
    let (xs, ys) = (&grid.values[outer], &grid.values[inner]);
    let at = |e_outer: usize, e_inner: usize| -> [u16; 2] {
        let mut e = [0u16; 2];
        e[outer] = e_outer as u16;
        if !univariate {
            e[inner] = e_inner as u16;
        }
        e
    };
    if univariate {
        let t = thiele(z, (0..xs.len()).filter_map(|i| Some((xs[i], grid.value(outer, i, 0, slot)?))))
            .ok_or(Need::Outer)?;
        let (n, d) = t.rational(z);
        let mut terms: Vec<(u8, [u16; 2], u64)> = Vec::new();
        for (k, &c) in n.iter().enumerate() {
            if c != 0 {
                terms.push((0, at(k, 0), c));
            }
        }
        for (k, &c) in d.iter().enumerate() {
            if c != 0 {
                terms.push((1, at(k, 0), c));
            }
        }
        terms.sort_unstable();
        return Ok(Image {
            terms,
            outer_points: t.points(),
            inner_points: 1,
        });
    }
    // Inner fractions at every outer value.
    let mut rows: Vec<Option<(Vec<u64>, Vec<u64>)>> = Vec::with_capacity(xs.len());
    let mut inner_points = 0usize;
    let mut inner_short = false;
    for i in 0..xs.len() {
        let t = thiele(z, (0..ys.len()).filter_map(|j| Some((ys[j], grid.value(outer, i, j, slot)?))));
        match t {
            Some(t) => {
                inner_points = inner_points.max(t.points());
                rows.push(Some(t.rational(z)));
            }
            None => {
                // Every inner value present yet no convergence: too few.
                if (0..ys.len()).all(|j| grid.value(outer, i, j, slot).is_some()) {
                    inner_short = true;
                }
                rows.push(None);
            }
        }
    }
    if inner_short {
        return Err(Need::Inner);
    }
    // The generic shape: the most terms in each (special outer values only
    // lose degree or cancel).
    let shape = rows
        .iter()
        .flatten()
        .fold((0usize, 0usize), |(n, d), (rn, rd)| (n.max(rn.len()), d.max(rd.len())));
    if shape.1 == 0 {
        return Err(Need::Outer);
    }
    let used: Vec<usize> = (0..rows.len())
        .filter(|&i| rows[i].as_ref().is_some_and(|(n, d)| n.len() == shape.0 && d.len() == shape.1))
        .collect();
    if shape.0 == 0 {
        // Zero at every outer value with a fraction.
        return if used.len() > CHECK { Ok(Image::zero()) } else { Err(Need::Outer) };
    }
    // Every coefficient but the denominator's (monic) leading one, as a
    // fraction in the outer parameter.
    let mut fractions: Vec<(Vec<u64>, Vec<u64>)> = Vec::with_capacity(shape.0 + shape.1 - 1);
    let mut outer_points = 0usize;
    for k in 0..shape.0 + shape.1 - 1 {
        let column = |i: usize| -> u64 {
            let (n, d) = rows[i].as_ref().expect("a used row");
            if k < shape.0 { n[k] } else { d[k - shape.0] }
        };
        let t = thiele(z, used.iter().map(|&i| (xs[i], column(i)))).ok_or(Need::Outer)?;
        outer_points = outer_points.max(t.points());
        fractions.push(t.rational(z));
    }
    // One denominator in the outer parameter.
    let mut lcm = vec![1u64];
    for (_, d) in &fractions {
        let g = pgcd(z, &lcm, d);
        lcm = pmonic(z, &pmul(z, &lcm, &pexact(z, d, &g)));
    }
    let mut polys: Vec<Vec<u64>> = fractions.iter().map(|(n, d)| pmul(z, n, &pexact(z, &lcm, d))).collect();
    polys.push(lcm);
    // The content in the outer parameter.
    let mut content: Vec<u64> = Vec::new();
    for p in &polys {
        if !p.is_empty() {
            content = if content.is_empty() { pmonic(z, p) } else { pgcd(z, &content, p) };
        }
    }
    if content.len() > 1 {
        for p in &mut polys {
            if !p.is_empty() {
                *p = pexact(z, p, &content);
            }
        }
    }
    let top = polys.last().expect("the leading denominator coefficient");
    let scale = z.inv(*top.last().expect("a nonzero leading coefficient"));
    let mut terms = Vec::new();
    for (k, p) in polys.iter().enumerate() {
        let (side, e_inner) = if k < shape.0 { (0u8, k) } else { (1u8, k - shape.0) };
        for (e_outer, &c) in p.iter().enumerate() {
            if c != 0 {
                terms.push((side, at(e_outer, e_inner), z.mul(c, scale)));
            }
        }
    }
    terms.sort_unstable();
    Ok(Image {
        terms,
        outer_points: outer_points + (xs.len() - used.len()),
        inner_points,
    })
}

// ---------------------------------------------------------------------------
// Across primes.

/// `r / s` with `r = a s mod m`, `|r|, s <= sqrt(m / 2)`, `gcd(r, s) = 1`
/// (Wang), if there is one.
fn wang(a: &rug::Integer, m: &rug::Integer) -> Option<rug::Rational> {
    let bound = rug::Integer::from(m >> 1u32).sqrt();
    let (mut r0, mut r1) = (m.clone(), a.clone().rem_euc(m));
    let (mut s0, mut s1) = (rug::Integer::new(), rug::Integer::from(1));
    while r1 > bound {
        let (k, r): (rug::Integer, rug::Integer) = r0.div_rem_floor_ref(&r1).into();
        r0 = std::mem::replace(&mut r1, r);
        let s = rug::Integer::from(&s0 - &k * &s1);
        s0 = std::mem::replace(&mut s1, s);
    }
    if s1 == 0 || s1.clone().abs() > bound || rug::Integer::from(r1.gcd_ref(&s1)) != 1 {
        return None;
    }
    if s1 < 0 {
        r1 = -r1;
        s1 = -s1;
    }
    Some(rug::Rational::from((r1, s1)))
}

/// `x = a mod m`, `x = b mod q` in `[0, m q)`.
fn crt(a: &rug::Integer, m: &rug::Integer, b: u64, q: u64) -> rug::Integer {
    let z = Zp { q };
    let t = z.mul(z.sub(b, z.big(a)), z.inv(z.big(m)));
    a + rug::Integer::from(m * t)
}

/// The bits a lift's own denominator spares before a later prime knows it
/// ([`KNOWN_MARGIN`]; in the tests, [`TEST_KNOWN_MARGIN`] if set).
fn own_margin() -> u32 {
    #[cfg(test)]
    if let Some(margin) = TEST_KNOWN_MARGIN.with(std::cell::Cell::get) {
        return margin;
    }
    KNOWN_MARGIN
}

/// `r mod q`, if its denominator is not divisible by `q`.
fn rational_mod(z: Zp, r: &rug::Rational) -> Option<u64> {
    let d = z.big(r.denom());
    (d != 0).then(|| z.mul(z.big(r.numer()), z.inv(d)))
}

/// A denominator's factors whose coefficients did not lift yet (E9a, Fix
/// C, [`factor_lift`]): each factor's terms' exponents, its power, and its
/// coefficients' residues modulo the primes it was seen at (normalized as
/// the images are), with their product.
#[derive(Clone, Debug, Default, PartialEq)]
struct FactorResidues {
    factors: Vec<(Vec<[u16; 2]>, usize, Vec<rug::Integer>, rug::Integer)>,
}

/// What [`factor_lift`] made of a denominator.
#[derive(Clone, Debug, PartialEq)]
enum FactorLift {
    /// Every factor lifted: their product over the rationals.
    Lifted(Vec<([u16; 2], rug::Rational)>),
    /// Some factors' coefficients need more primes: their residues so far.
    Pending(FactorResidues),
    /// No factorization, or a product that is not the denominator.
    Failed,
}

/// A denominator modulo `q` (`terms` by exponents, normalized as
/// [`image_of_fraction`] normalizes it: its leading term by the inner
/// parameter's degree, then the outer one's, one) lifted over the rationals
/// factor by factor (E9a, Fix C): its factorization modulo `q`, each factor
/// normalized alike and its coefficients lifted by Wang's reconstruction
/// with [`KNOWN_MARGIN`] bits to spare, and their product. A denominator of
/// a reduction's coefficient is a product of a few factors of small
/// coefficients raised to powers, whose expansion has coefficients of about
/// a bit a degree (D0434's 105-master box: 101 degrees, beyond one prime's
/// lift); its factors lift from one prime. A factor irreducible over the
/// rationals that splits modulo `q` gives factors of its power whose
/// coefficients look random; the product of those that make it up lifts
/// (products of two to all of at most eight factors of one power that do
/// not lift alone, fewest first). A factor whose coefficients one prime
/// does not lift is combined with the factor of the same terms and power
/// that did not lift at the earlier primes (`earlier`, one alone; their
/// residues by the Chinese remainder theorem), and lifted modulo their
/// product; one still short is [`FactorLift::Pending`], for the next prime.
/// The product is the denominator modulo `q`
/// again, so a wrong lift only costs a later prime its fit
/// ([`Plan::Known`]: its checks fail and Thiele takes the function).
fn factor_lift(q: u64, terms: &[([u16; 2], u64)], outer: usize, earlier: Option<&FactorResidues>) -> FactorLift {
    use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
    use symbolica::poly::factor::Factorize;
    use symbolica::poly::polynomial::MultivariatePolynomial;
    static VARIABLES: std::sync::OnceLock<Arc<Vec<symbolica::poly::PolyVariable>>> = std::sync::OnceLock::new();
    let variables = VARIABLES.get_or_init(|| {
        Arc::new(vec![
            symbolica::poly::PolyVariable::Symbol(symbolica::symbol!("rustflow_reconstruct::x0")),
            symbolica::poly::PolyVariable::Symbol(symbolica::symbol!("rustflow_reconstruct::x1")),
        ])
    });
    if terms.is_empty() || terms.iter().any(|&(_, c)| c == 0 || c >= q) {
        return FactorLift::Failed;
    }
    let field = Zp64::new(q);
    let mut polynomial = MultivariatePolynomial::<Zp64, u16>::new(&field, Some(terms.len()), variables.clone());
    for &(e, c) in terms {
        polynomial.append_monomial(field.to_element(c), &e);
    }
    let Ok(factors) = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| polynomial.factor())) else {
        return FactorLift::Failed;
    };
    let z = Zp { q };
    let inner = 1 - outer;
    let lead = |e: &[u16; 2]| (e[inner], e[outer]);
    // Coefficients lifted modulo `modulus` with the margin to spare.
    let lift_all = |residues: &[rug::Integer], modulus: &rug::Integer| -> Option<Vec<rug::Rational>> {
        let mut need = 0u32;
        let mut out = Vec::with_capacity(residues.len());
        for r in residues {
            let lifted = wang(r, modulus)?;
            need = need.max(lifted.numer().significant_bits() + lifted.denom().significant_bits());
            out.push(lifted);
        }
        (modulus.significant_bits().checked_sub(1 + need)? >= KNOWN_MARGIN).then_some(out)
    };
    let modulus = rug::Integer::from(q);
    let residues_of = |terms: &[([u16; 2], u64)]| -> Vec<rug::Integer> { terms.iter().map(|&(_, c)| rug::Integer::from(c)).collect() };
    let mut lifted: Vec<(Vec<[u16; 2]>, Vec<rug::Rational>, usize)> = Vec::new();
    // The factors whose coefficients do not lift from this prime alone.
    let mut short: Vec<(Vec<([u16; 2], u64)>, usize)> = Vec::new();
    for (factor, power) in &factors {
        if factor.is_constant() {
            continue;
        }
        let mut monomials: Vec<([u16; 2], u64)> =
            factor.into_iter().map(|m| ([m.exponents[0], m.exponents[1]], field.from_element(m.coefficient))).collect();
        monomials.sort_unstable();
        let Some(&(_, top)) = monomials.iter().max_by_key(|(e, _)| lead(e)) else {
            return FactorLift::Failed;
        };
        let scale = z.inv(top);
        for term in &mut monomials {
            term.1 = z.mul(term.1, scale);
        }
        match lift_all(&residues_of(&monomials), &modulus) {
            Some(coefficients) => lifted.push((monomials.iter().map(|(e, _)| *e).collect(), coefficients, *power)),
            None => short.push((monomials, *power)),
        }
    }
    // A factor irreducible over the rationals that splits modulo `q` gives
    // factors of its power whose coefficients look random; the product of
    // the few that make it up lifts. Products of two to all of at most
    // `RECOMBINED` factors of one power that do not lift alone, fewest
    // first (the leading terms of normalized factors multiply to the
    // product's, one).
    const RECOMBINED: usize = 8;
    let product_of = |members: &[&[([u16; 2], u64)]]| -> Option<Vec<([u16; 2], u64)>> {
        let mut product: BTreeMap<[u16; 2], u64> = BTreeMap::from([([0, 0], 1)]);
        for member in members {
            let mut next: BTreeMap<[u16; 2], u64> = BTreeMap::new();
            for (a, x) in &product {
                for &(b, y) in *member {
                    let e = [a[0].checked_add(b[0])?, a[1].checked_add(b[1])?];
                    let entry = next.entry(e).or_insert(0);
                    *entry = z.add(*entry, z.mul(*x, y));
                }
            }
            next.retain(|_, c| *c != 0);
            product = next;
        }
        Some(product.into_iter().collect())
    };
    let mut recombined = vec![false; short.len()];
    let powers: BTreeSet<usize> = short.iter().map(|(_, power)| *power).collect();
    for power in powers {
        let group: Vec<usize> = (0..short.len()).filter(|&i| short[i].1 == power).collect();
        if !(2..=RECOMBINED).contains(&group.len()) {
            continue;
        }
        let mut taken = 0u32;
        for size in 2..=group.len() as u32 {
            for mask in 1u32..(1 << group.len()) {
                if mask.count_ones() != size || mask & taken != 0 {
                    continue;
                }
                let members: Vec<&[([u16; 2], u64)]> =
                    (0..group.len()).filter(|k| mask >> k & 1 == 1).map(|k| short[group[k]].0.as_slice()).collect();
                let Some(product) = product_of(&members) else {
                    return FactorLift::Failed;
                };
                if let Some(coefficients) = lift_all(&residues_of(&product), &modulus) {
                    lifted.push((product.iter().map(|(e, _)| *e).collect(), coefficients, power));
                    taken |= mask;
                }
            }
        }
        for k in 0..group.len() {
            recombined[group[k]] = taken >> k & 1 == 1;
        }
    }
    let mut used = vec![false; earlier.map_or(0, |e| e.factors.len())];
    let mut pending = FactorResidues::default();
    for ((monomials, power), _) in short.iter().zip(&recombined).filter(|(_, r)| !**r) {
        let support: Vec<[u16; 2]> = monomials.iter().map(|(e, _)| *e).collect();
        let residues = residues_of(monomials);
        // The same factor at the earlier primes: one of its terms and power.
        let matches: Vec<usize> = earlier.map_or(Vec::new(), |e| {
            (0..e.factors.len()).filter(|&i| !used[i] && e.factors[i].0 == support && e.factors[i].1 == *power).collect()
        });
        if let ([i], Some(earlier)) = (matches.as_slice(), earlier) {
            let i = *i;
            used[i] = true;
            let (_, _, before, m) = &earlier.factors[i];
            let combined: Vec<rug::Integer> =
                before.iter().zip(&residues).map(|(r, t)| crt(r, m, z.big(t), q)).collect();
            let modulus = rug::Integer::from(m * q);
            if let Some(coefficients) = lift_all(&combined, &modulus) {
                lifted.push((support, coefficients, *power));
            } else {
                pending.factors.push((support, *power, combined, modulus));
            }
            continue;
        }
        pending.factors.push((support, *power, residues, modulus.clone()));
    }
    if !pending.factors.is_empty() {
        return FactorLift::Pending(pending);
    }
    let mut product: BTreeMap<[u16; 2], rug::Rational> = BTreeMap::from([([0, 0], rug::Rational::from(1))]);
    for (support, coefficients, power) in &lifted {
        for _ in 0..*power {
            let mut next: BTreeMap<[u16; 2], rug::Rational> = BTreeMap::new();
            for (a, x) in &product {
                for (b, y) in support.iter().zip(coefficients) {
                    let (Some(e0), Some(e1)) = (a[0].checked_add(b[0]), a[1].checked_add(b[1])) else {
                        return FactorLift::Failed;
                    };
                    *next.entry([e0, e1]).or_default() += rug::Rational::from(x * y);
                }
            }
            next.retain(|_, r| *r != 0);
            product = next;
        }
    }
    // The product is the denominator modulo `q` (a factorization's
    // constant aside, which the normalization fixes).
    let back: Option<Vec<([u16; 2], u64)>> =
        product.iter().map(|(e, r)| Some((*e, rational_mod(z, r)?))).filter(|t| t.is_none_or(|(_, c)| c != 0)).collect();
    let mut expected = terms.to_vec();
    expected.sort_unstable();
    if back.as_ref() == Some(&expected) { FactorLift::Lifted(product.into_iter().collect()) } else { FactorLift::Failed }
}

/// One slot lifted over the primes so far.
#[derive(Default)]
struct Lift {
    shape: Vec<(u8, [u16; 2])>,
    residues: Vec<rug::Integer>,
    modulus: rug::Integer,
    candidate: Option<Vec<rug::Rational>>,
    done: bool,
    primes: usize,
    /// The grid its last image needed.
    outer_points: usize,
    inner_points: usize,
    /// Its denominator lifted factor by factor from one prime's image
    /// ([`factor_lift`], E9a, Fix C), its terms over the rationals.
    factored: Option<Vec<([u16; 2], rug::Rational)>>,
    /// The primes its denominator was lifted factor by factor at.
    factor_tries: usize,
    /// Its denominator's factors whose coefficients did not lift yet.
    factor_pending: Option<FactorResidues>,
}

impl Lift {
    fn restart(&mut self, image: &Image, q: u64) {
        self.shape = image.shape().collect();
        self.residues = image.terms.iter().map(|t| rug::Integer::from(t.2)).collect();
        self.modulus = rug::Integer::from(q);
        self.primes = 1;
        self.factored = None;
        self.factor_tries = 0;
        self.factor_pending = None;
        self.lift();
    }

    fn lift(&mut self) {
        self.candidate = self.residues.iter().map(|r| wang(r, &self.modulus)).collect();
    }

    /// The bits the modulus has to spare over the candidate: its size less
    /// one and the largest numerator and denominator sizes together. Wang's
    /// bound leaves residues that look random a margin near zero.
    fn margin(&self) -> Option<u32> {
        let need = self
            .candidate
            .as_ref()?
            .iter()
            .map(|r| r.numer().significant_bits() + r.denom().significant_bits())
            .max()
            .unwrap_or(0);
        self.modulus.significant_bits().checked_sub(1 + need)
    }

    /// Its denominator's terms modulo `q` and its numerator's degrees by
    /// parameter ([`Plan::Known`]): when the denominator lifts with
    /// [`KNOWN_MARGIN`] bits to spare (Wang's bound leaves the lift of a
    /// residue that looks random a margin near zero) and `q` divides none of
    /// its denominators. A wrong lift only costs its fit: the fit's checks
    /// fail and Thiele takes the function. `wrong` (a test fault): every
    /// lifted denominator gets a term one degree above its others in the
    /// first parameter, which no function's denominator has, and is taken.
    fn known(&self, q: u64, wrong: bool) -> Option<(Vec<([u16; 2], u64)>, [usize; 2])> {
        if self.shape.is_empty() {
            return None;
        }
        let z = Zp { q };
        let degrees = side_degrees(self.shape.iter().copied(), 0);
        let lifted = || -> Option<(Vec<([u16; 2], u64)>, u32)> {
            let mut need = 0u32;
            let mut denominator = Vec::new();
            for (&(side, e), r) in self.shape.iter().zip(&self.residues) {
                if side == 1 {
                    let lifted = wang(r, &self.modulus)?;
                    need = need.max(lifted.numer().significant_bits() + lifted.denom().significant_bits());
                    denominator.push((e, rational_mod(z, &lifted)?));
                }
            }
            Some((denominator, need))
        };
        // The test fault: a term the denominator does not have.
        let spoiled = |mut denominator: Vec<([u16; 2], u64)>| {
            if wrong {
                let top = denominator.iter().map(|(e, _)| e[0]).max().unwrap_or(0);
                denominator.push(([top + 1, 0], 1));
            }
            Some((denominator, degrees))
        };
        if let Some((denominator, need)) = lifted() {
            if wrong || self.modulus.significant_bits().checked_sub(1 + need).is_some_and(|m| m >= own_margin()) {
                return spoiled(denominator);
            }
        }
        // Lifted factor by factor (E9a, Fix C).
        let factored = self.factored.as_ref()?;
        spoiled(factored.iter().map(|(e, r)| Some((*e, rational_mod(z, r)?))).collect::<Option<Vec<_>>>()?)
    }

    /// Whether its denominator is to be lifted factor by factor after a
    /// prime ([`factor_lift`]): open, its own lift too short for its
    /// denominator ([`Lift::known`]), not lifted so yet and tried at fewer
    /// than [`FACTOR_PRIMES`] primes.
    fn wants_factors(&self) -> bool {
        if self.done || self.factored.is_some() || self.factor_tries >= FACTOR_PRIMES || self.shape.is_empty() {
            return false;
        }
        self.own_short()
    }

    /// Whether its own lift is too short for its denominator: some
    /// denominator residue does not lift, or the lift spares fewer than
    /// [`own_margin`] bits ([`Lift::known`] then takes `factored`).
    fn own_short(&self) -> bool {
        let mut need = 0u32;
        for (&(side, _), r) in self.shape.iter().zip(&self.residues) {
            if side == 1 {
                let Some(lifted) = wang(r, &self.modulus) else { return true };
                need = need.max(lifted.numer().significant_bits() + lifted.denom().significant_bits());
            }
        }
        self.modulus.significant_bits().checked_sub(1 + need).is_none_or(|m| m < own_margin())
    }

    /// Whether a denominator lifted factor by factor (`factored`, terms over
    /// the rationals) agrees with this lift's own denominator residues
    /// modulo its modulus, every prime of the lift so far: each of its terms
    /// congruent to the lift's residue of the same exponents, and a term of
    /// either that the other lacks zero modulo it (Review E9 L4). The
    /// product of the factors is the denominator modulo the prime they were
    /// lifted at by construction ([`factor_lift`]); the lift's earlier
    /// primes check it as well.
    fn agrees(&self, factored: &[([u16; 2], rug::Rational)]) -> bool {
        let modulus = &self.modulus;
        if *modulus <= 1 {
            return false;
        }
        let own: BTreeMap<[u16; 2], &rug::Integer> =
            self.shape.iter().zip(&self.residues).filter(|((side, _), _)| *side == 1).map(|((_, e), r)| (*e, r)).collect();
        let reduced = |r: &rug::Rational| -> Option<rug::Integer> {
            let inverse = r.denom().clone().invert(modulus).ok()?;
            Some((r.numer().clone() * inverse).rem_euc(modulus))
        };
        let residue = |r: &rug::Integer| r.clone().rem_euc(modulus);
        for (e, value) in factored {
            let Some(value) = reduced(value) else { return false };
            let expected = own.get(e).map_or_else(rug::Integer::new, |r| residue(r));
            if value != expected {
                return false;
            }
        }
        own.iter().all(|(e, r)| factored.iter().any(|(f, _)| f == e) || residue(r) == 0)
    }

    /// Its numerator fit to a known denominator failed at a prime, and
    /// Thiele took the function. If that denominator was the one lifted
    /// factor by factor (its own lift too short, [`Lift::known`]), forget
    /// it: a wrong product would cost every later prime a fit and a Thiele
    /// grid again (Review E9 L5). It may be lifted factor by factor again,
    /// within [`FACTOR_PRIMES`] tries. Returns whether it was forgotten.
    fn known_fit_failed(&mut self) -> bool {
        if self.factored.is_some() && self.own_short() {
            self.factored = None;
            return true;
        }
        false
    }

    /// Take `image` modulo `q`: accept the lift if it agrees, else combine.
    fn feed(&mut self, image: &Image, q: u64) {
        self.outer_points = image.outer_points;
        self.inner_points = image.inner_points;
        if self.shape.is_empty() {
            self.restart(image, q);
            return;
        }
        if !image.shape().eq(self.shape.iter().copied()) {
            // An unlucky prime has a smaller image: fewer terms, or the same
            // number of lower degree (a vanishing leading coefficient).
            let new_terms = image.terms.len();
            let bigger = new_terms > self.shape.len()
                || (new_terms == self.shape.len() && image.shape().gt(self.shape.iter().copied()));
            if bigger {
                self.restart(image, q);
            }
            return;
        }
        let z = Zp { q };
        if let Some(candidate) = &self.candidate
            && candidate
                .iter()
                .zip(&image.terms)
                .all(|(r, t)| rational_mod(z, r) == Some(t.2))
        {
            self.done = true;
            self.primes += 1;
            return;
        }
        for (r, t) in self.residues.iter_mut().zip(&image.terms) {
            *r = crt(r, &self.modulus, t.2, q);
        }
        self.modulus *= q;
        self.primes += 1;
        self.lift();
    }
}

/// A reconstructed slot over `Z`: numerator and denominator terms by
/// exponents, integer coefficients without a common factor.
#[derive(Clone, Debug)]
struct Lifted {
    numerator: Vec<([u16; 2], rug::Integer)>,
    denominator: Vec<([u16; 2], rug::Integer)>,
}

impl Lifted {
    fn new(shape: &[(u8, [u16; 2])], values: &[rug::Rational]) -> Self {
        let mut lcm = rug::Integer::from(1);
        for v in values {
            lcm.lcm_mut(v.denom());
        }
        let mut gcd = rug::Integer::new();
        let ints: Vec<rug::Integer> = values
            .iter()
            .map(|v| {
                let i: rug::Integer = v.numer() * rug::Integer::from(&lcm / v.denom());
                gcd.gcd_mut(&i);
                i
            })
            .collect();
        let mut out = Lifted {
            numerator: Vec::new(),
            denominator: Vec::new(),
        };
        for ((side, e), i) in shape.iter().zip(ints) {
            let i = if gcd > 1 { i / &gcd } else { i };
            if *side == 0 {
                out.numerator.push((*e, i));
            } else {
                out.denominator.push((*e, i));
            }
        }
        out
    }

    fn is_zero(&self) -> bool {
        self.numerator.is_empty()
    }

    /// Its value at `point` modulo `z.q`, if the denominator does not vanish.
    fn eval(&self, z: Zp, point: &[u64; 2]) -> Option<u64> {
        let side = |terms: &[([u16; 2], rug::Integer)]| {
            terms.iter().fold(0u64, |acc, (e, c)| {
                let mut v = z.big(c);
                for p in 0..2 {
                    if e[p] > 0 {
                        v = z.mul(v, z.pow(point[p], u64::from(e[p])));
                    }
                }
                z.add(acc, v)
            })
        };
        let d = side(&self.denominator);
        (d != 0).then(|| z.mul(side(&self.numerator), z.inv(d)))
    }

    fn bits(&self) -> u64 {
        self.numerator
            .iter()
            .chain(&self.denominator)
            .map(|(_, c)| u64::from(c.significant_bits()))
            .max()
            .unwrap_or(0)
    }
}

// ---------------------------------------------------------------------------
// Scoped workers.

/// A lifted integer as a coefficient of the exact polynomials.
fn symbolica_integer(value: &rug::Integer) -> Integer {
    value.to_i64().map_or_else(|| value.to_string().parse().expect("a decimal integer"), Integer::from)
}

/// No helpers to start: a call on its caller's thread alone.
struct Alone;

impl TopUp for Alone {
    fn top_up(&self) -> usize {
        0
    }
    fn started(&self) -> usize {
        0
    }
}

/// `body` on the calling thread and on up to `threads - 1` helper threads of
/// the process-wide envelope bound ([`with_helpers`]: the threads every
/// envelope replay and insertion of the fit share, so that concurrent calls
/// do not oversubscribe the fit's workers), returning once every one has:
/// the only place this module starts threads (Review E2b M2, L6). `workers`
/// is the call's admitted worker count, which caps `threads` and the call's
/// share of the bound at `workers - 1` helpers: every thread holds at most
/// one lane accumulator ([`Sampler::take`]), and only `workers` of them are
/// admitted. As many helpers as are free start at once, more as threads come
/// free (`body` calls [`TopUp::top_up`] while work remains), and each body
/// returns as soon as its queue is empty, so a helper never parks. A
/// helper's panic is resumed here. Returns the helpers started.
fn on_threads(threads: usize, workers: usize, body: &(dyn Fn(&dyn TopUp) + Sync)) -> usize {
    let ((), started) = on_gang(threads, workers, body, |top| body(top));
    started
}

/// [`on_threads`] with the calling thread's own body: `main` on the calling
/// thread, `helper` on each helper; `main`'s result and the helpers started.
/// The helpers must end once `main` has returned or unwound
/// ([`with_helpers`]).
fn on_gang<R>(
    threads: usize,
    workers: usize,
    helper: &(dyn Fn(&dyn TopUp) + Sync),
    main: impl FnOnce(&dyn TopUp) -> R,
) -> (R, usize) {
    let threads = threads.min(workers.max(1));
    if threads <= 1 {
        return (main(&Alone), 0);
    }
    with_helpers(threads - 1, workers, "envelope-fp", &|_, top| helper(top), main)
}

/// How long a thread waiting in [`Steps`] spins before it sleeps on a
/// condition variable: a step's wake-up then costs a futex call.
const SPIN: Duration = Duration::from_micros(50);

/// The steps of one pass on one gang of threads (E6.2): its formation
/// depths and its targets' expansion, in order, on the calling thread (the
/// leader) and on helpers of the shared bound started once for the whole
/// pass ([`on_gang`]), instead of a `std::thread::scope` per depth (Diag E6
/// put the 9.5 ms a depth of [`PASS_PER_DEPTH`] on those; D0471's
/// `f92f844431bd` passes took as long on the gang, so the depths' own rows
/// bound them). Step `s` has `items[s]`
/// items and takes at most `threads[s]` threads (`threads[s] - 1` helper
/// seats); the leader opens a step once every item of the one before is
/// done, so a step reads what the steps before it wrote. Helpers wait
/// between steps (spinning for [`SPIN`], then asleep) and end with the
/// pass: they are never parked across anything but the pass's own steps.
/// Cancellation or an error (`Flags::stop`) and a helper's panic stop the
/// steps; the leader ends them as it returns or unwinds.
struct Steps<'s> {
    items: &'s [usize],
    threads: &'s [usize],
    chunks: Vec<usize>,
    next: Vec<AtomicUsize>,
    done: Vec<AtomicUsize>,
    seats: Vec<AtomicUsize>,
    /// Steps opened so far.
    opened: AtomicUsize,
    /// No step opens any more.
    ended: AtomicBool,
    /// A helper panicked.
    poisoned: AtomicBool,
    lock: Mutex<()>,
    /// Helpers sleep here until a step with seats opens or the steps end.
    wake: std::sync::Condvar,
    /// The leader sleeps here until a step's last item is done.
    finished: std::sync::Condvar,
}

impl<'s> Steps<'s> {
    fn new(items: &'s [usize], threads: &'s [usize]) -> Self {
        let n = items.len();
        Steps {
            items,
            threads,
            chunks: items
                .iter()
                .zip(threads)
                .map(|(&n, &t)| if t <= 1 { 256 } else { (n / (t * 16)).max(1) })
                .collect(),
            next: (0..n).map(|_| AtomicUsize::new(0)).collect(),
            done: (0..n).map(|_| AtomicUsize::new(0)).collect(),
            seats: threads.iter().map(|&t| AtomicUsize::new(t.saturating_sub(1))).collect(),
            opened: AtomicUsize::new(0),
            ended: AtomicBool::new(false),
            poisoned: AtomicBool::new(false),
            lock: Mutex::new(()),
            wake: std::sync::Condvar::new(),
            finished: std::sync::Condvar::new(),
        }
    }

    /// Wait until `ready`: spin for [`SPIN`], then sleep on `cv` (`ready`
    /// is checked under the lock its notifiers take, so no wake-up is lost).
    fn wait(&self, ready: &dyn Fn() -> bool, cv: &std::sync::Condvar) {
        let started = Instant::now();
        let mut spins = 0u32;
        while !ready() {
            spins = spins.wrapping_add(1);
            if spins % 64 != 0 || started.elapsed() < SPIN {
                std::hint::spin_loop();
                continue;
            }
            let mut guard = self.lock.lock().unwrap_or_else(|p| p.into_inner());
            while !ready() {
                guard = cv.wait(guard).unwrap_or_else(|p| p.into_inner());
            }
            return;
        }
    }

    fn notify(&self, cv: &std::sync::Condvar) {
        let _guard = self.lock.lock().unwrap_or_else(|p| p.into_inner());
        cv.notify_all();
    }

    fn stopped(&self, flags: &Flags) -> bool {
        flags.stop.load(Atomic::Acquire) || self.poisoned.load(Atomic::Acquire) || self.ended.load(Atomic::Acquire)
    }

    /// Take one of step `s`'s helper seats.
    fn seat(&self, s: usize) -> bool {
        self.seats[s].fetch_update(Atomic::AcqRel, Atomic::Acquire, |left| left.checked_sub(1)).is_ok()
    }

    /// Items of step `s` until none is left or the steps stop, a chunk at a
    /// time, checking for cancellation before each (`acc` taken from the
    /// sampler at the first chunk).
    fn work<const N: usize>(
        &self,
        s: usize,
        acc: &mut Option<LaneAcc>,
        top: &dyn TopUp,
        flags: &Flags,
        sampler: &Sampler<'_, N>,
        f: &(dyn Fn(&mut LaneAcc, usize, usize) + Sync),
    ) {
        let (n, chunk) = (self.items[s], self.chunks[s]);
        while !self.stopped(flags) {
            let start = self.next[s].fetch_add(chunk, Atomic::Relaxed);
            if start >= n {
                break;
            }
            // A seat left to fill (Review E6 L1): a helper that ended in
            // this step's last seats is not replaced by one that finds none.
            if start + chunk < n && self.threads[s] > 1 && self.seats[s].load(Atomic::Acquire) > 0 {
                top.top_up();
            }
            if let Err(error) = (sampler.check)() {
                flags.fail(error);
                self.notify(&self.finished);
                break;
            }
            let end = (start + chunk).min(n);
            let acc = acc.get_or_insert_with(|| sampler.take());
            for i in start..end {
                f(acc, s, i);
            }
            if self.done[s].fetch_add(end - start, Atomic::AcqRel) + (end - start) == n {
                self.notify(&self.finished);
            }
        }
        // Stopped by whatever set the flag: the leader stops waiting for the
        // step's items left undone.
        if flags.stop.load(Atomic::Acquire) {
            self.notify(&self.finished);
        }
    }
}

/// Ends a [`Steps`] when its leader returns or unwinds.
struct EndSteps<'a, 's>(&'a Steps<'s>);

impl Drop for EndSteps<'_, '_> {
    fn drop(&mut self) {
        self.0.ended.store(true, Atomic::Release);
        self.0.notify(&self.0.wake);
        self.0.notify(&self.0.finished);
    }
}

/// Stops a [`Steps`] when a helper unwinds, so that its leader stops
/// waiting for the helper's items (the panic then resumes in the leader's
/// [`with_helpers`]).
struct PoisonSteps<'a, 's>(&'a Steps<'s>);

impl Drop for PoisonSteps<'_, '_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.poisoned.store(true, Atomic::Release);
            self.0.notify(&self.0.finished);
        }
    }
}

/// `f(i)` for `i in 0..n` on up to `workers` threads ([`on_threads`]),
/// checking `check` (cancellation) before every chunk; the results in order.
fn par_map<T: Send>(
    workers: usize,
    n: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
    f: &(dyn Fn(usize) -> T + Sync),
) -> Result<Vec<T>> {
    let threads = workers.clamp(1, n.max(1));
    let chunk = if threads == 1 { 64 } else { (n / (threads * 8)).clamp(1, 1024) };
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    let failed: Mutex<Option<crate::Error>> = Mutex::new(None);
    let parts: Mutex<Vec<Vec<(usize, T)>>> = Mutex::new(Vec::new());
    on_threads(threads, workers, &|top| {
        let mut out = Vec::new();
        while !stop.load(Atomic::Acquire) {
            let start = next.fetch_add(chunk, Atomic::Relaxed);
            if start >= n {
                break;
            }
            if start + chunk < n {
                top.top_up();
            }
            if let Err(error) = check() {
                stop.store(true, Atomic::Release);
                failed.lock().unwrap_or_else(|p| p.into_inner()).get_or_insert(error);
                break;
            }
            for i in start..(start + chunk).min(n) {
                out.push((i, f(i)));
            }
        }
        parts.lock().unwrap_or_else(|p| p.into_inner()).push(out);
    });
    if let Some(error) = failed.into_inner().unwrap_or_else(|p| p.into_inner()) {
        return Err(error);
    }
    let mut slots: Vec<Option<T>> = (0..n).map(|_| None).collect();
    for (i, t) in parts.into_inner().unwrap_or_else(|p| p.into_inner()).into_iter().flatten() {
        slots[i] = Some(t);
    }
    Ok(slots.into_iter().map(|s| s.expect("every item ran")).collect())
}

/// A buffer whose disjoint ranges several threads write (see the SAFETY
/// notes where it is used).
struct Shared<T> {
    ptr: *mut T,
    len: usize,
}

// SAFETY: a `Shared` only hands out ranges of a buffer that outlives it; its
// users never let two threads touch one range unless both only read.
unsafe impl<T: Send> Send for Shared<T> {}
unsafe impl<T: Send + Sync> Sync for Shared<T> {}

impl<T> Shared<T> {
    fn new(buffer: &mut [T]) -> Self {
        Shared {
            ptr: buffer.as_mut_ptr(),
            len: buffer.len(),
        }
    }
    /// SAFETY: no other thread reads or writes `range` while this lives.
    #[allow(clippy::mut_from_ref)]
    unsafe fn range_mut(&self, range: Range<usize>) -> &mut [T] {
        assert!(range.start <= range.end && range.end <= self.len);
        unsafe { std::slice::from_raw_parts_mut(self.ptr.add(range.start), range.len()) }
    }
    /// SAFETY: no thread writes `range` while this lives.
    unsafe fn range(&self, range: Range<usize>) -> &[T] {
        assert!(range.start <= range.end && range.end <= self.len);
        unsafe { std::slice::from_raw_parts(self.ptr.add(range.start), range.len()) }
    }
}

// ---------------------------------------------------------------------------
// The compiled formation.

/// The source of a formed pivot's row.
#[derive(Clone, Copy)]
enum Source {
    Seed { seed: u32, template: u16 },
    /// A symmetry route row, by index into [`Program::route_rows`].
    Route(u32),
}

/// The formation of a final box, compiled once: by position (modular row
/// order) each pivot's lead, the positions its formation subtracts (in that
/// order), its modular columns (lead first), its source row with the column
/// of every term, and the positions by formation depth.
struct Program {
    leads: Vec<u32>,
    uses_start: Vec<usize>,
    uses: Vec<u32>,
    starts: Vec<usize>,
    cols: Vec<u32>,
    /// Positions by depth (heaviest first) and each depth's work.
    levels: Vec<Vec<u32>>,
    level_work: Vec<u64>,
    /// By column: its position, or `u32::MAX`.
    position: Vec<u32>,
    /// By column: whether expansions descend through this pivot (true for
    /// structural pivots; false for formation-only pivots, subsector pivots,
    /// and already-ruled level-loop pivots).
    structural: Vec<bool>,
    sources: Vec<Source>,
    /// By position (seed rows): the row's terms as (term of the template,
    /// column), `u32::MAX` for a term without a modular column.
    terms_start: Vec<usize>,
    terms: Vec<(u32, u32)>,
    /// The leads of the route rows, and the rows once [`Program::routes`]
    /// built them.
    route_leads: Vec<u32>,
    route_rows: Vec<Vec<(u32, Exact)>>,
    /// Pivot entries a replay meets (the formations and their own).
    work: u64,
}

impl Program {
    /// The formation's structure, without its exact route rows: cheap next
    /// to them ([`Program::routes`]), so the cheap declines come first
    /// (Review E2b M3).
    fn new<const N: usize>(
        cx: &Context<'_, N>,
        state: &IncrementalEnvelope<N>,
        formation: &BTreeMap<u32, Vec<u32>>,
        structural: &[bool],
    ) -> std::result::Result<Self, String> {
        let mut leads: Vec<u32> = formation.keys().copied().collect();
        leads.sort_unstable_by_key(|&lead| state.row_of_pivot[lead as usize]);
        let mut position = vec![u32::MAX; state.unknowns()];
        for (k, &lead) in leads.iter().enumerate() {
            position[lead as usize] = k as u32;
        }
        let length = |lead: u32| state.table.get(lead).map_or(0, |(c, _)| c.len());
        let (mut uses_start, mut uses) = (Vec::with_capacity(leads.len() + 1), Vec::new());
        let (mut starts, mut cols) = (Vec::with_capacity(leads.len() + 1), Vec::new());
        let (mut terms_start, mut terms) = (Vec::with_capacity(leads.len() + 1), Vec::new());
        let mut depth = vec![0u32; leads.len()];
        let mut row_work = vec![0u64; leads.len()];
        let mut sources = Vec::with_capacity(leads.len());
        let mut route_leads = Vec::new();
        let mut work = 0u64;
        for (k, &lead) in leads.iter().enumerate() {
            uses_start.push(uses.len());
            let mut d = 0u32;
            let mut w = length(lead) as u64;
            for used in &formation[&lead] {
                let u = position[*used as usize];
                if u == u32::MAX || u as usize >= k {
                    return Err("a formation uses a pivot formed after it".into());
                }
                d = d.max(depth[u as usize] + 1);
                w += length(*used) as u64;
                uses.push(u);
            }
            depth[k] = d;
            row_work[k] = w;
            work += w;
            starts.push(cols.len());
            let (columns, _) = state.table.get(lead).expect("every formed lead has a pivot");
            cols.extend_from_slice(columns);
            terms_start.push(terms.len());
            let (seed, template) = state.origin[lead as usize];
            if template == ROUTE {
                sources.push(Source::Route(route_leads.len() as u32));
                route_leads.push(lead);
            } else {
                sources.push(Source::Seed { seed, template });
                let at = &state.seeds[seed as usize];
                for (ti, term) in cx.rows.templates[usize::from(template)].iter().enumerate() {
                    let mut powers = [0i16; N];
                    for axis in 0..N {
                        powers[axis] = term.fixed[axis].unwrap_or(at[axis] + term.offsets[axis]);
                    }
                    if cx.rows.zero.contains(&powers.map(|n| n > 0)) {
                        continue;
                    }
                    terms.push((ti as u32, state.ids.get(&powers).copied().unwrap_or(u32::MAX)));
                }
            }
        }
        uses_start.push(uses.len());
        starts.push(cols.len());
        terms_start.push(terms.len());
        let mut levels: Vec<Vec<u32>> = vec![Vec::new(); depth.iter().max().map_or(0, |d| *d as usize + 1)];
        for (k, &d) in depth.iter().enumerate() {
            levels[d as usize].push(k as u32);
        }
        let mut level_work = Vec::with_capacity(levels.len());
        for level in &mut levels {
            level.sort_unstable_by_key(|&k| std::cmp::Reverse(row_work[k as usize]));
            level_work.push(level.iter().map(|&k| row_work[k as usize]).sum());
        }
        Ok(Program {
            leads,
            uses_start,
            uses,
            starts,
            cols,
            levels,
            level_work,
            position,
            structural: structural.to_vec(),
            sources,
            terms_start,
            terms,
            route_leads,
            route_rows: Vec::new(),
            work,
        })
    }

    /// Build the exact route rows (the symmetry transports again) on
    /// `workers` threads, checking for cancellation; `Err` when one has a
    /// parameter-dependent denominator or does not transport.
    fn routes<const N: usize>(
        &mut self,
        cx: &Context<'_, N>,
        state: &IncrementalEnvelope<N>,
        exact: &ExactRows<'_, N>,
        workers: usize,
    ) -> Result<std::result::Result<(), String>> {
        (cx.check)()?;
        // Only these parts of the context are shared with the workers.
        let (routes, zero, leads) = (cx.routes, &cx.rows.zero, &self.route_leads);
        let rows = par_map(workers, leads.len(), cx.check, &|i| {
            let (seed, _) = state.origin[leads[i] as usize];
            let routes = routes.expect("route rows come from routes");
            exact.route_row(&state.ids, zero, routes, &state.orders, &state.routes[seed as usize].key())
        })?;
        let mut route_rows = Vec::with_capacity(rows.len());
        for row in rows {
            match row {
                Ok(row) => {
                    // The lanes evaluate route coefficients as polynomials
                    // over a constant denominator.
                    if row.iter().any(|(_, c)| c.as_rational().denominators.iter().any(|(b, _)| !b.is_constant())) {
                        return Ok(Err("a route row has a parameter-dependent denominator".into()));
                    }
                    route_rows.push(row);
                }
                Err(reason) => return Ok(Err(reason)),
            }
        }
        self.route_rows = route_rows;
        Ok(Ok(()))
    }
}

impl Program {
    /// The positions the expansions of the targets at `columns` need: their
    /// pivots, the pivots their tails reach and, recursively, every pivot
    /// those pivots' formations use.
    fn needed(&self, columns: impl IntoIterator<Item = u32>) -> Vec<bool> {
        let mut need = vec![false; self.leads.len()];
        let mut stack: Vec<u32> = columns
            .into_iter()
            .filter(|&c| self.structural.get(c as usize).copied().unwrap_or(false))
            .map(|c| self.position[c as usize])
            .filter(|&k| k != u32::MAX)
            .collect();
        while let Some(k) = stack.pop() {
            let k = k as usize;
            if std::mem::replace(&mut need[k], true) {
                continue;
            }
            stack.extend(self.uses[self.uses_start[k]..self.uses_start[k + 1]].iter().filter(|&&u| !need[u as usize]));
            if self.structural.get(self.leads[k] as usize).copied().unwrap_or(false) {
                for &c in &self.cols[self.starts[k] + 1..self.starts[k + 1]] {
                    if !self.structural.get(c as usize).copied().unwrap_or(false) {
                        continue;
                    }
                    let u = self.position[c as usize];
                    if u != u32::MAX && !need[u as usize] {
                        stack.push(u);
                    }
                }
            }
        }
        need
    }
}

/// The `(target, leaf)` coefficients a reconstruction rebuilds: by target
/// (with a pivot), the leaves its expansion reached with a nonzero value at
/// the discovery points, in column order. A target that reaches another leaf
/// with a nonzero value at a later point (verification included) declines
/// the reconstruction.
struct Support {
    targets: Vec<u32>,
    start: Vec<usize>,
    leaves: Vec<u32>,
    /// Distinct leaves.
    distinct: usize,
}

impl Support {
    /// The targets with a formed pivot (by column, once each), without
    /// leaves yet: known before the program is built (Review E2b M3).
    fn targets_of<const N: usize>(
        state: &IncrementalEnvelope<N>,
        formation: &BTreeMap<u32, Vec<u32>>,
        targets: &[[i16; N]],
    ) -> Self {
        let mut seen = HashSet::new();
        let mut out = Support {
            targets: Vec::new(),
            start: vec![0],
            leaves: Vec::new(),
            distinct: 0,
        };
        for target in targets {
            let Some(&c) = state.ids.get(target) else { continue };
            if !formation.contains_key(&c) || !seen.insert(c) {
                continue;
            }
            out.targets.push(c);
            out.start.push(0);
        }
        out
    }

    /// The targets `picks` (indices into these targets), without leaves.
    fn subset(&self, picks: &[usize]) -> Self {
        Support {
            targets: picks.iter().map(|&t| self.targets[t]).collect(),
            start: vec![0; picks.len() + 1],
            leaves: Vec::new(),
            distinct: 0,
        }
    }

    /// The leaves of target `t`.
    fn leaves_of(&self, t: usize) -> &[u32] {
        &self.leaves[self.start[t]..self.start[t + 1]]
    }

    /// These targets with `leaves[t]` (in column order) each.
    fn with_leaves(targets: Vec<u32>, leaves: Vec<Vec<u32>>) -> Self {
        let mut out = Support {
            targets,
            start: vec![0],
            leaves: Vec::new(),
            distinct: 0,
        };
        let mut distinct = HashSet::new();
        for list in leaves {
            distinct.extend(list.iter().copied());
            out.leaves.extend(list);
            out.start.push(out.leaves.len());
        }
        out.distinct = distinct.len();
        out
    }

    fn slots(&self) -> usize {
        self.leaves.len()
    }

    /// The target index of every slot.
    fn owners(&self) -> Vec<u32> {
        let mut out = Vec::with_capacity(self.slots());
        for t in 0..self.targets.len() {
            out.extend(std::iter::repeat_n(t as u32, self.start[t + 1] - self.start[t]));
        }
        out
    }
}

/// A monomial of a source term or route coefficient modulo one prime: its
/// coefficient (Montgomery form) and exponents of the seed's indices (by
/// axis) and of the parameters.
struct MonoQ {
    coefficient: u64,
    index: Vec<(u8, u16)>,
    params: Vec<(u8, u16)>,
}

/// The source rows and route rows of a program modulo one prime.
struct PrimeData {
    m: Mont,
    z: Zp,
    /// By template and term: its monomials.
    templates: Vec<Vec<Vec<MonoQ>>>,
    /// By route row: (column, monomials).
    routes: Vec<Vec<(u32, Vec<MonoQ>)>>,
    max_index: u16,
    max_param: Vec<u16>,
}

impl PrimeData {
    /// None when `q` is unlucky: it divides a route coefficient's
    /// denominator.
    fn new<const N: usize>(
        sources: &SourceSystem<N>,
        indices: &[usize; N],
        positions: &[usize],
        program: &Program,
        q: u64,
    ) -> Option<Self> {
        let (m, z) = (Mont::new(q), Zp { q });
        let mut max_index = 0u16;
        let mut max_param = vec![0u16; positions.len()];
        let templates = sources
            .rows()
            .iter()
            .map(|row| {
                row.iter()
                    .map(|term| {
                        (&term.coefficient)
                            .into_iter()
                            .map(|mono| {
                                let (mut index, mut params) = (Vec::new(), Vec::new());
                                for (v, &e) in mono.exponents.iter().enumerate() {
                                    if e == 0 {
                                        continue;
                                    }
                                    if let Some(axis) = indices.iter().position(|&i| i == v) {
                                        max_index = max_index.max(e);
                                        index.push((axis as u8, e));
                                    } else {
                                        let p = positions.iter().position(|&x| x == v).expect("a parameter");
                                        max_param[p] = max_param[p].max(e);
                                        params.push((p as u8, e));
                                    }
                                }
                                MonoQ {
                                    coefficient: m.to(z.integer(mono.coefficient)),
                                    index,
                                    params,
                                }
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect();
        let mut routes = Vec::with_capacity(program.route_rows.len());
        for row in &program.route_rows {
            let mut entries = Vec::with_capacity(row.len());
            for (column, c) in row {
                let r = c.as_rational();
                let mut den = z.integer(&r.denom_coeff);
                for (base, power) in &r.denominators {
                    if !base.is_constant() {
                        return None;
                    }
                    den = z.mul(den, z.pow(z.integer(&base.get_constant()), *power as u64));
                }
                if den == 0 {
                    return None;
                }
                let scale = z.mul(z.integer(&r.numer_coeff), z.inv(den));
                let monomials = (&r.numerator)
                    .into_iter()
                    .map(|mono| {
                        let params: Vec<(u8, u16)> = mono
                            .exponents
                            .iter()
                            .enumerate()
                            .filter(|(_, e)| **e > 0)
                            .map(|(p, e)| (p as u8, *e))
                            .collect();
                        for &(p, e) in &params {
                            max_param[p as usize] = max_param[p as usize].max(e);
                        }
                        MonoQ {
                            coefficient: m.to(z.mul(z.integer(mono.coefficient), scale)),
                            index: Vec::new(),
                            params,
                        }
                    })
                    .collect();
                entries.push((*column, monomials));
            }
            routes.push(entries);
        }
        Some(PrimeData {
            m,
            z,
            templates,
            routes,
            max_index,
            max_param,
        })
    }
}

// ---------------------------------------------------------------------------
// The replay at eight points per pass.

/// A lane accumulator: values by column and the marks of the touched ones;
/// and the seed's index powers of the row it forms.
struct LaneAcc {
    vals: Vec<Lane>,
    marks: Accumulator,
    index: Vec<u64>,
}

impl LaneAcc {
    fn new(unknowns: usize) -> Self {
        LaneAcc {
            vals: vec![[0; LANES]; unknowns],
            marks: Accumulator::new(unknowns),
            index: Vec::new(),
        }
    }
    fn bytes(unknowns: usize) -> usize {
        unknowns * (std::mem::size_of::<Lane>() + 9)
    }
}

/// What a pass saw besides its values.
#[derive(Default)]
struct Flags {
    /// Lanes whose replay failed (a lead vanished).
    bad: std::sync::atomic::AtomicU8,
    /// Lanes where a row kept a column outside its modular pivot.
    violation: std::sync::atomic::AtomicU8,
    /// Lanes where a source term without a modular column was nonzero.
    ghost: std::sync::atomic::AtomicU8,
    /// A target reached a leaf outside its support.
    off_support: AtomicBool,
    stop: AtomicBool,
    error: Mutex<Option<crate::Error>>,
}

impl Flags {
    fn fail(&self, error: crate::Error) {
        self.stop.store(true, Atomic::Release);
        let mut slot = self.error.lock().unwrap_or_else(|p| p.into_inner());
        slot.get_or_insert(error);
    }
}

/// One pass: the slot values of each point (none where its replay failed),
/// and why the modular structure is not generic, if it is not.
struct Pass {
    lanes: Vec<Option<Vec<u64>>>,
    nongeneric: Option<&'static str>,
    /// Its formation and its expansion.
    form_secs: f64,
    expand_secs: f64,
    /// The CPU seconds its threads took ([`thread_cpu_ns`], E9a, Fix B).
    cpu_secs: f64,
}

/// What a discovery pass found: by target, the leaves it reaches with a
/// nonzero value and the pivot entries its expansion met.
struct Discovered {
    leaves: Vec<Vec<u32>>,
    work: Vec<u64>,
}

/// The pivots' values of the current pass (by entry of the program) and
/// its slot values; and the spare buffers of the passes [`sample`] runs at
/// once beside it (E7.6, admitted by [`Held::spares`]).
struct Buffers {
    values: Vec<Lane>,
    out: Vec<Lane>,
    spares: Vec<(Vec<Lane>, Vec<Lane>)>,
}

impl Buffers {
    fn new(values: Vec<Lane>, slots: usize) -> Self {
        Buffers {
            values,
            out: vec![[0; LANES]; slots],
            spares: Vec::new(),
        }
    }
}

/// Replays a program at eight points per pass on one gang of scoped worker
/// threads ([`Steps`]): the formation depth by depth (the rows of one depth
/// in parallel), then the targets' expansions in parallel.
struct Sampler<'a, const N: usize> {
    program: &'a Program,
    support: &'a Support,
    seeds: &'a [[i16; N]],
    unknowns: usize,
    workers: usize,
    n_params: usize,
    check: &'a (dyn Fn() -> Result<()> + Sync),
    accs: Mutex<Vec<LaneAcc>>,
    /// The most helpers one parallel step of its passes started.
    helpers: &'a AtomicUsize,
}

/// A depth with less work than this is formed on the calling thread; a
/// heavier one takes a thread per half of it, up to the admitted workers.
/// It was 200,000 while every parallel depth started threads of its own; on
/// the gang ([`Steps`]) a step costs a wake-up instead. D0471's three
/// `f92f844431bd` boxes (5.7 M to 19 M work over 27 to 32 depths) formed in
/// 0.26, 0.22 and 0.31 s a pass on 16 workers with this bound and in 0.27,
/// 0.27 and 0.20 s with the old one on the gang, against 0.25 to 0.26, 0.22
/// to 0.33 and 0.21 to 0.39 s before the gang, beside the fit's other
/// reconstructions: their depths' heaviest rows, not thread start-up,
/// bound those passes ([`PASS_PER_DEPTH`]).
const INLINE_WORK: u64 = 20_000;

/// [`INLINE_WORK`], or the tests' bound on this thread.
fn inline_work() -> u64 {
    #[cfg(test)]
    if let Some(work) = TEST_INLINE_WORK.with(|c| c.get()) {
        return work;
    }
    INLINE_WORK
}

impl<'a, const N: usize> Sampler<'a, N> {
    fn take(&self) -> LaneAcc {
        self.accs
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .pop()
            .unwrap_or_else(|| LaneAcc::new(self.unknowns))
    }
    fn put(&self, acc: LaneAcc) {
        self.accs.lock().unwrap_or_else(|p| p.into_inner()).push(acc);
    }

    /// `f(acc, i)` for `i in 0..n` on up to `threads` threads: one step
    /// ([`Sampler::steps`]).
    #[cfg(test)]
    fn run(&self, n: usize, threads: usize, flags: &Flags, f: &(dyn Fn(&mut LaneAcc, usize) + Sync)) {
        self.steps(&[n], &[threads], flags, &|acc, _, i| f(acc, i));
    }

    /// `f(acc, s, i)` for every item `i < items[s]` of every step `s`, in
    /// order, step `s` on at most `threads[s]` threads (within the admitted
    /// workers), every item of a step done before the next step starts
    /// ([`Steps`]: one gang of threads for all of them), checking for
    /// cancellation before every chunk, until `flags` stop. Each thread holds
    /// at most one lane accumulator. Returns when each step that opened did,
    /// and the CPU nanoseconds its threads took.
    fn steps(
        &self,
        items: &[usize],
        threads: &[usize],
        flags: &Flags,
        f: &(dyn Fn(&mut LaneAcc, usize, usize) + Sync),
    ) -> (Vec<Instant>, u64) {
        let workers = self.workers.max(1);
        let threads: Vec<usize> = threads.iter().zip(items).map(|(&t, &n)| t.clamp(1, n.max(1)).min(workers)).collect();
        let steps = Steps::new(items, &threads);
        let most = threads.iter().copied().max().unwrap_or(1);
        // The CPU nanoseconds the gang's threads took (E9a, Fix B).
        let cpu = std::sync::atomic::AtomicU64::new(0);
        let helper = |top: &dyn TopUp| {
            let cpu_started = thread_cpu_ns();
            let _poison = PoisonSteps(&steps);
            let mut acc = None;
            let mut from = steps.opened.load(Atomic::Acquire).saturating_sub(1);
            // The last step this helper found no seat in, if it worked none
            // after it.
            let mut seatless = None;
            while let Some(next) = (from..items.len()).find(|&s| threads[s] > 1) {
                steps.wait(
                    &|| steps.opened.load(Atomic::Acquire) > next || steps.ended.load(Atomic::Acquire),
                    &steps.wake,
                );
                let opened = steps.opened.load(Atomic::Acquire);
                if opened <= next {
                    seatless = None;
                    break;
                }
                // The steps before the current one are done.
                let s = opened - 1;
                if threads[s] > 1 && steps.seat(s) {
                    steps.work(s, &mut acc, top, flags, self, f);
                    seatless = None;
                } else {
                    seatless = Some(s);
                }
                from = s + 1;
            }
            // No seat in the last step with seats: stay until it is done, so
            // that a top-up while it runs finds this helper alive rather than
            // replacing it with one that finds no seat either.
            if let Some(s) = seatless {
                steps.wait(&|| steps.done[s].load(Atomic::Acquire) >= items[s] || steps.stopped(flags), &steps.finished);
            }
            if let Some(acc) = acc {
                self.put(acc);
            }
            cpu.fetch_add(thread_cpu_ns().saturating_sub(cpu_started), Atomic::Relaxed);
        };
        let leader_started = thread_cpu_ns();
        let (opened_at, started) = on_gang(most, workers, &helper, |top| {
            let end = EndSteps(&steps);
            let mut opened_at = Vec::with_capacity(items.len());
            let mut acc = None;
            for s in 0..items.len() {
                if flags.stop.load(Atomic::Acquire) || steps.poisoned.load(Atomic::Acquire) {
                    break;
                }
                steps.opened.store(s + 1, Atomic::Release);
                opened_at.push(Instant::now());
                if threads[s] > 1 {
                    steps.notify(&steps.wake);
                    top.top_up();
                }
                steps.work(s, &mut acc, top, flags, self, f);
                steps.wait(
                    &|| {
                        steps.done[s].load(Atomic::Acquire) >= items[s]
                            || flags.stop.load(Atomic::Acquire)
                            || steps.poisoned.load(Atomic::Acquire)
                    },
                    &steps.finished,
                );
            }
            drop(end);
            if let Some(acc) = acc {
                self.put(acc);
            }
            opened_at
        });
        cpu.fetch_add(thread_cpu_ns().saturating_sub(leader_started), Atomic::Relaxed);
        self.helpers.fetch_max(started, Atomic::AcqRel);
        (opened_at, cpu.into_inner())
    }

    /// The formation's steps: by depth, its rows and the threads it takes,
    /// at most `cap` (the calling thread alone below [`INLINE_WORK`]).
    fn formation_steps(&self, cap: usize) -> (Vec<usize>, Vec<usize>) {
        let program = self.program;
        let items = program.levels.iter().map(Vec::len).collect();
        let threads = program
            .level_work
            .iter()
            .map(|&work| {
                if work < inline_work() {
                    1
                } else {
                    cap.max(1).min(work.div_ceil((inline_work() / 2).max(1)) as usize)
                }
            })
            .collect();
        (items, threads)
    }

    /// The threads one pass keeps busy on average (E7.6): the formation's
    /// work over its depths' work per thread ([`Sampler::formation_steps`]
    /// on every admitted worker), at least one.
    fn parallelism(&self) -> f64 {
        let (_, threads) = self.formation_steps(self.workers);
        let (work, span) = self
            .program
            .level_work
            .iter()
            .zip(&threads)
            .fold((0.0, 0.0), |(w, t), (&work, &threads)| (w + work as f64, t + work as f64 / threads.max(1) as f64));
        if span > 0.0 { (work / span).max(1.0) } else { 1.0 }
    }

    /// The parameter powers by lane at `points` (at most [`LANES`],
    /// parameters by index, canonical modulo the prime), Montgomery form.
    fn powers(&self, pd: &PrimeData, points: &[[u64; 2]]) -> Vec<Vec<Lane>> {
        assert!(!points.is_empty() && points.len() <= LANES);
        let m = pd.m;
        (0..self.n_params)
            .map(|p| {
                let base: Lane = std::array::from_fn(|lane| m.to(points[lane.min(points.len() - 1)][p]));
                let mut table = vec![[m.one; LANES]];
                for e in 1..=usize::from(pd.max_param[p]) {
                    let previous = table[e - 1];
                    table.push(std::array::from_fn(|lane| m.mul(previous[lane], base[lane])));
                }
                table
            })
            .collect()
    }

    /// The lanes of `points` whose formation did not fail.
    fn good(flags: &Flags, points: usize) -> u8 {
        !flags.bad.load(Atomic::Acquire) & (((1u16 << points) - 1) as u8)
    }

    /// Why the formation at the `good` lanes is not the generic one.
    fn nongeneric(flags: &Flags, good: u8) -> Option<&'static str> {
        if flags.violation.load(Atomic::Acquire) & good != 0 {
            Some("a pivot row keeps a column outside its modular pivot at a sampled point")
        } else if flags.ghost.load(Atomic::Acquire) & good != 0 {
            Some("a source term without a modular column is nonzero at a sampled point")
        } else if flags.off_support.load(Atomic::Acquire) {
            Some("a target reaches a leaf outside its support")
        } else {
            None
        }
    }

    /// Replay at `points`, forming the positions `needed` (all if none) and
    /// expanding the targets of `expand` (all if none): the formation's
    /// depths, then the expansion, as the steps of one gang
    /// ([`Sampler::steps`]). A target reaching a leaf outside its support
    /// makes the pass not generic unless `lenient` (a test fault, so that
    /// only the verification catches it).
    #[allow(clippy::too_many_arguments)]
    fn pass(
        &self,
        pd: &PrimeData,
        buffers: &mut Buffers,
        points: &[[u64; 2]],
        expand: Option<&[bool]>,
        needed: Option<&[bool]>,
        lenient: bool,
    ) -> Result<Pass> {
        let pass = self.pass_on(self.workers, pd, &mut buffers.values, &mut buffers.out, points, expand, needed, lenient)?;
        #[cfg(test)]
        digest(&pass.lanes);
        Ok(pass)
    }

    /// [`Sampler::pass`] at each of `points`' batches at once (E7.6): the
    /// first on `buffers`' own, the others on its spares (at least one fewer
    /// than the batches), each pass on at most `workers / batches` threads
    /// so that they stay within the admitted workers together. A pass whose
    /// rows sit on many light depths keeps one or two threads busy, so the
    /// batches fill the others (int6: D2603's children of 0.05 to 0.09 s a
    /// pass, and its 297-target child's 1.04 s on about one thread). Each
    /// pass computes exactly its points' values, so the passes in a batch
    /// give bit for bit the values serial passes give. The passes' results
    /// in order; the first error, in order, if any failed.
    #[allow(clippy::too_many_arguments)]
    fn passes(
        &self,
        pd: &PrimeData,
        buffers: &mut Buffers,
        points: &[Vec<[u64; 2]>],
        expand: Option<&[bool]>,
        needed: Option<&[bool]>,
        lenient: bool,
    ) -> Result<Vec<Pass>> {
        let n = points.len();
        assert!(n >= 1 && buffers.spares.len() + 1 >= n, "a spare buffer for every pass but the first");
        #[cfg(test)]
        WIDEST.with(|w| w.set(w.get().max(n)));
        let Buffers { values, out, spares } = buffers;
        if n == 1 {
            return Ok(vec![self.pass_on(self.workers, pd, values, out, &points[0], expand, needed, lenient)?]);
        }
        let cap = (self.workers / n).max(1);
        let seats: Vec<Mutex<Option<(&mut [Lane], &mut [Lane])>>> = std::iter::once((values.as_mut_slice(), out.as_mut_slice()))
            .chain(spares.iter_mut().map(|(v, o)| (v.as_mut_slice(), o.as_mut_slice())))
            .take(n)
            .map(|seat| Mutex::new(Some(seat)))
            .collect();
        let results: Vec<Mutex<Option<Result<Pass>>>> = (0..n).map(|_| Mutex::new(None)).collect();
        let next = AtomicUsize::new(0);
        on_threads(n, self.workers, &|top| {
            loop {
                let i = next.fetch_add(1, Atomic::Relaxed);
                if i >= n {
                    break;
                }
                if i + 1 < n {
                    top.top_up();
                }
                let (values, out) = seats[i].lock().unwrap_or_else(|p| p.into_inner()).take().expect("each pass once");
                let pass = self.pass_on(cap, pd, values, out, &points[i], expand, needed, lenient);
                *results[i].lock().unwrap_or_else(|p| p.into_inner()) = Some(pass);
            }
        });
        results
            .into_iter()
            .map(|r| r.into_inner().unwrap_or_else(|p| p.into_inner()).expect("every pass ran"))
            .collect()
    }

    /// [`Sampler::pass`] on `values` and `out`, each step on at most `cap`
    /// threads.
    #[allow(clippy::too_many_arguments)]
    fn pass_on(
        &self,
        cap: usize,
        pd: &PrimeData,
        values: &mut [Lane],
        out: &mut [Lane],
        points: &[[u64; 2]],
        expand: Option<&[bool]>,
        needed: Option<&[bool]>,
        lenient: bool,
    ) -> Result<Pass> {
        let started = Instant::now();
        let flags = Flags::default();
        let pw = self.powers(pd, points);
        let (mut items, mut threads) = self.formation_steps(cap);
        let depths = items.len();
        let support = self.support;
        items.push(support.targets.len());
        threads.push(cap.clamp(1, self.workers.max(1)));
        out.fill([0; LANES]);
        let (opened, cpu_ns) = {
            let values = Shared::new(values);
            let out_shared = Shared::new(out);
            let program = self.program;
            self.steps(&items, &threads, &flags, &|acc, s, i| {
                if s < depths {
                    let k = program.levels[s][i] as usize;
                    if needed.is_none_or(|n| n[k]) {
                        self.form(pd, &pw, k, acc, &values, &flags);
                    }
                    return;
                }
                let t = i;
                if expand.is_some_and(|e| !e[t]) {
                    return;
                }
                // Every depth is done: the failed lanes are final.
                let good = Self::good(&flags, points.len());
                let range = support.start[t]..support.start[t + 1];
                let leaves = &support.leaves[range.clone()];
                // SAFETY: only target `t` writes its slots.
                let slots = unsafe { out_shared.range_mut(range) };
                let mut cursor = 0usize;
                self.walk(pd, t, acc, &values, &mut |c, value| {
                    while cursor < leaves.len() && (leaves[cursor] as usize) < c {
                        cursor += 1;
                    }
                    if cursor < leaves.len() && leaves[cursor] as usize == c {
                        slots[cursor] = value.map(|v| pd.m.from(v));
                    } else if !lenient && (0..LANES).any(|lane| good & (1 << lane) != 0 && value[lane] != 0) {
                        flags.off_support.store(true, Atomic::Release);
                    }
                });
            })
        };
        if let Some(error) = flags.error.lock().unwrap_or_else(|p| p.into_inner()).take() {
            return Err(error);
        }
        let form_secs = opened.get(depths).map_or_else(|| started.elapsed(), |at| at.duration_since(started)).as_secs_f64();
        let good = Self::good(&flags, points.len());
        let nongeneric = Self::nongeneric(&flags, good);
        let lanes = (0..points.len())
            .map(|lane| (good & (1 << lane) != 0).then(|| out.iter().map(|v| v[lane]).collect()))
            .collect();
        Ok(Pass {
            lanes,
            nongeneric,
            form_secs,
            expand_secs: started.elapsed().as_secs_f64() - form_secs,
            cpu_secs: cpu_ns as f64 / 1e9,
        })
    }

    /// The leaves each target reaches with a nonzero value at a good lane of
    /// `points` (by column), and the pivot entries its expansion met, or why
    /// the formation is not generic there; forming the positions `needed`
    /// (all if none). One gang, as [`Sampler::pass`].
    fn discover(
        &self,
        pd: &PrimeData,
        values: &mut [Lane],
        points: &[[u64; 2]],
        needed: Option<&[bool]>,
    ) -> Result<std::result::Result<Discovered, &'static str>> {
        let flags = Flags::default();
        let pw = self.powers(pd, points);
        let (mut items, mut threads) = self.formation_steps(self.workers);
        let depths = items.len();
        let n = self.support.targets.len();
        items.push(n);
        threads.push(self.workers);
        let mut found: Vec<Vec<u32>> = vec![Vec::new(); n];
        let mut work = vec![0u64; n];
        {
            let values = Shared::new(values);
            let out = Shared::new(&mut found);
            let met = Shared::new(&mut work);
            let program = self.program;
            self.steps(&items, &threads, &flags, &|acc, s, i| {
                if s < depths {
                    let k = program.levels[s][i] as usize;
                    if needed.is_none_or(|n| n[k]) {
                        self.form(pd, &pw, k, acc, &values, &flags);
                    }
                    return;
                }
                let t = i;
                let good = Self::good(&flags, points.len());
                if good == 0 {
                    return;
                }
                // SAFETY: only target `t` writes its list and its work.
                let leaves = unsafe { &mut out.range_mut(t..t + 1)[0] };
                let entries = self.walk(pd, t, acc, &values, &mut |c, value| {
                    if (0..LANES).any(|lane| good & (1 << lane) != 0 && value[lane] != 0) {
                        leaves.push(c as u32);
                    }
                });
                unsafe { met.range_mut(t..t + 1)[0] = entries };
            });
        }
        if let Some(error) = flags.error.lock().unwrap_or_else(|p| p.into_inner()).take() {
            return Err(error);
        }
        let good = Self::good(&flags, points.len());
        if good == 0 {
            return Ok(Err("the discovery pass failed at every point"));
        }
        Ok(match Self::nongeneric(&flags, good) {
            Some(reason) => Err(reason),
            None => Ok(Discovered { leaves: found, work }),
        })
    }

    /// Form the pivot of position `k` at the lanes' points.
    #[allow(clippy::too_many_arguments)]
    fn form(&self, pd: &PrimeData, pw: &[Vec<Lane>], k: usize, acc: &mut LaneAcc, values: &Shared<Lane>, flags: &Flags) {
        let program = self.program;
        let m = pd.m;
        let zero = [0u64; LANES];
        match program.sources[k] {
            Source::Seed { seed, template } => {
                let seed = &self.seeds[seed as usize];
                let width = usize::from(pd.max_index) + 1;
                acc.index.clear();
                for &n in seed {
                    let v = m.to(pd.z.signed(i64::from(n)));
                    let mut power = m.one;
                    acc.index.push(power);
                    for _ in 1..width {
                        power = m.mul(power, v);
                        acc.index.push(power);
                    }
                }
                let mut ghost = 0u8;
                for &(ti, column) in &program.terms[program.terms_start[k]..program.terms_start[k + 1]] {
                    let mut sum = zero;
                    for mono in &pd.templates[usize::from(template)][ti as usize] {
                        let mut fixed = mono.coefficient;
                        for &(axis, e) in &mono.index {
                            fixed = m.mul(fixed, acc.index[usize::from(axis) * width + usize::from(e)]);
                        }
                        add_monomial(m, &mut sum, fixed, &mono.params, pw);
                    }
                    if sum == zero {
                        continue;
                    }
                    if column == u32::MAX {
                        for (lane, v) in sum.iter().enumerate() {
                            if *v != 0 {
                                ghost |= 1 << lane;
                            }
                        }
                        continue;
                    }
                    let slot = &mut acc.vals[column as usize];
                    for lane in 0..LANES {
                        slot[lane] = m.add(slot[lane], sum[lane]);
                    }
                    acc.marks.mark(column as usize);
                }
                if ghost != 0 {
                    flags.ghost.fetch_or(ghost, Atomic::AcqRel);
                }
            }
            Source::Route(r) => {
                for (column, monomials) in &pd.routes[r as usize] {
                    let mut sum = zero;
                    for mono in monomials {
                        add_monomial(m, &mut sum, mono.coefficient, &mono.params, pw);
                    }
                    if sum == zero {
                        continue;
                    }
                    let slot = &mut acc.vals[*column as usize];
                    for lane in 0..LANES {
                        slot[lane] = m.add(slot[lane], sum[lane]);
                    }
                    acc.marks.mark(*column as usize);
                }
            }
        }
        for &u in &program.uses[program.uses_start[k]..program.uses_start[k + 1]] {
            let (s, e) = (program.starts[u as usize], program.starts[u as usize + 1]);
            let head = program.cols[s] as usize;
            let factor = std::mem::replace(&mut acc.vals[head], zero);
            if factor == zero {
                continue;
            }
            // SAFETY: position `u` is of a smaller depth: formed (written) by
            // an earlier step, every item of which was done before this one
            // opened ([`Steps`]), and nothing writes it at this depth.
            let pivot = unsafe { values.range(s + 1..e) };
            for (&c, p) in program.cols[s + 1..e].iter().zip(pivot) {
                let slot = &mut acc.vals[c as usize];
                for lane in 0..LANES {
                    slot[lane] = m.sub(slot[lane], m.mul(factor[lane], p[lane]));
                }
                acc.marks.mark(c as usize);
            }
        }
        let (s, e) = (program.starts[k], program.starts[k + 1]);
        // SAFETY: only position `k` writes its own entries; other rows of
        // this depth never use it (a use is always of a smaller depth).
        let own = unsafe { values.range_mut(s..e) };
        for (&c, v) in program.cols[s..e].iter().zip(own.iter_mut()) {
            *v = std::mem::replace(&mut acc.vals[c as usize], zero);
        }
        let mut violation = 0u8;
        let mut column = acc.marks.next(0);
        while let Some(c) = column {
            let v = std::mem::replace(&mut acc.vals[c], zero);
            for (lane, x) in v.iter().enumerate() {
                if *x != 0 {
                    violation |= 1 << lane;
                }
            }
            acc.marks.unmark(c);
            column = acc.marks.next(c + 1);
        }
        if violation != 0 {
            flags.violation.fetch_or(violation, Atomic::AcqRel);
        }
        // Monic: one inversion for all lanes; a lane whose lead vanishes
        // fails (its pivot becomes zero).
        let lead = own[0];
        let (mut prefix, mut running, mut bad) = ([m.one; LANES], m.one, 0u8);
        for lane in 0..LANES {
            if lead[lane] == 0 {
                bad |= 1 << lane;
                continue;
            }
            prefix[lane] = running;
            running = m.mul(running, lead[lane]);
        }
        let mut inverse = m.inv(running);
        let mut inverses = zero;
        for lane in (0..LANES).rev() {
            if lead[lane] == 0 {
                continue;
            }
            inverses[lane] = m.mul(inverse, prefix[lane]);
            inverse = m.mul(inverse, lead[lane]);
        }
        for v in own.iter_mut() {
            for lane in 0..LANES {
                v[lane] = m.mul(v[lane], inverses[lane]);
            }
        }
        if bad != 0 {
            flags.bad.fetch_or(bad, Atomic::AcqRel);
        }
    }

    /// Target `t` expanded through the pivots' tails: `leaf(column, values)`
    /// (Montgomery form) for every leaf it reaches with a nonzero value at
    /// some lane, in column order. Returns the pivot entries it met (its
    /// work, structural at generic points).
    fn walk(
        &self,
        pd: &PrimeData,
        t: usize,
        acc: &mut LaneAcc,
        values: &Shared<Lane>,
        leaf: &mut dyn FnMut(usize, Lane),
    ) -> u64 {
        let (program, m) = (self.program, pd.m);
        let zero = [0u64; LANES];
        let first = self.support.targets[t] as usize;
        acc.vals[first] = [m.one; LANES];
        acc.marks.mark(first);
        let mut column = Some(first);
        let mut met = 0u64;
        while let Some(c) = column {
            let value = std::mem::replace(&mut acc.vals[c], zero);
            acc.marks.unmark(c);
            if value != zero {
                let k = if program.structural.get(c).copied().unwrap_or(false) {
                    program.position[c]
                } else {
                    u32::MAX
                };
                if k == u32::MAX {
                    leaf(c, value);
                } else {
                    let (s, e) = (program.starts[k as usize], program.starts[k as usize + 1]);
                    met += (e - s - 1) as u64;
                    // SAFETY: every depth's step is done before the targets'
                    // step opens ([`Steps`]); no thread writes the pivots'
                    // values while targets expand.
                    let pivot = unsafe { values.range(s + 1..e) };
                    for (&child, p) in program.cols[s + 1..e].iter().zip(pivot) {
                        let slot = &mut acc.vals[child as usize];
                        for lane in 0..LANES {
                            slot[lane] = m.sub(slot[lane], m.mul(value[lane], p[lane]));
                        }
                        acc.marks.mark(child as usize);
                    }
                }
            }
            column = acc.marks.next(c + 1);
        }
        met
    }
}

/// `sum += fixed * prod_p pw[p][e]` by lane.
#[inline]
fn add_monomial(m: Mont, sum: &mut Lane, fixed: u64, params: &[(u8, u16)], pw: &[Vec<Lane>]) {
    match params {
        [] => {
            for v in sum.iter_mut() {
                *v = m.add(*v, fixed);
            }
        }
        [(p, e), rest @ ..] => {
            let mut lane_part = pw[usize::from(*p)][usize::from(*e)];
            for &(p, e) in rest {
                let factor = &pw[usize::from(p)][usize::from(e)];
                for lane in 0..LANES {
                    lane_part[lane] = m.mul(lane_part[lane], factor[lane]);
                }
            }
            for lane in 0..LANES {
                sum[lane] = m.add(sum[lane], m.mul(fixed, lane_part[lane]));
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Memory.

/// The process's resident set ([`crate::allocator::resident_bytes`]), 0
/// where the platform does not report it.
fn rss_bytes() -> usize {
    crate::allocator::resident_bytes().unwrap_or(0)
}

/// What this process may hold: the fit's explicit memory budget (0: none)
/// and the memory the process may use ([`crate::governor::memory_ceiling`]:
/// the cgroup limits, v2 or v1, of its cgroup and every ancestor, and the
/// machine's memory), whichever is least. Review E5 L5: this module read
/// the cgroup v2 limits and `MemTotal` itself before, without the v1
/// controller.
fn memory_ceiling(budget: usize) -> usize {
    ceiling_within(budget, crate::governor::memory_ceiling())
}

/// [`memory_ceiling`] for the process ceiling `process` (`None`: none can
/// be read).
fn ceiling_within(budget: usize, process: Option<u64>) -> usize {
    let budget = if budget > 0 { budget } else { usize::MAX };
    process.map_or(budget, |bytes| budget.min(usize::try_from(bytes).unwrap_or(usize::MAX)))
}

fn gb(bytes: f64) -> f64 {
    bytes / 1e9
}

// ---------------------------------------------------------------------------
// The cost model (`auto`).

/// The estimates `auto` decides by, in wall seconds on the fit's workers.
/// Every input is structural (the formation work, the structural pivots,
/// terms and state bytes by length, the targets' expansion work at the
/// discovery points, the support, the probed Thiele lengths, the fit's
/// workers and the memory ceiling it is configured with) and never the
/// process's current memory, so that repeated runs keep the same guards
/// (Review E2b M1). Two runtime readings enter: once the probe has measured
/// [`MEASURED_PASSES`] passes long enough ([`MEASURED_PASS_FLOOR`],
/// [`MEASURED_PROBE_FLOOR`]), the reconstruction's passes are priced at
/// their measured rate ([`PassPrice::measured`]) instead of
/// [`Cost::pass_price`]; and when the fit's other work holds most of the
/// envelopes' helper threads ([`available_threads`]) and keeps most of its
/// cores busy ([`cpu_free_threads`], E11) ([`Cost::saturated`]), the passes
/// are priced on the threads free and the limit is a waiting sample's
/// latency (E7.3). So a box near
/// its limit may decide differently from run to run. The runtime safety
/// nets are not deterministic either:
/// the wall-clock budget of a taken reconstruction (`3F + 60 s`, [`Budget`])
/// and the admission of its workers and samples by the process's resident
/// memory ([`Held`]) can decline a reconstruction the estimates took, and
/// the exact replay then runs (Review E2b-r2 L2).
#[derive(Clone, Copy, Debug)]
struct Cost {
    /// [`EFFICIENCY`] of the workers a reconstruction may admit by its
    /// structural memory ([`structural_workers`]), which price its passes
    /// (Review E2b-r2 L3), or of the threads free when the fit's helpers are
    /// saturated. The workers it admits by the process's resident memory,
    /// and the helpers free in the fit's shared bound ([`on_threads`]), may
    /// be fewer: its passes then run longer than priced, by at most this many
    /// workers over those, and the wall-clock budget bounds the overrun.
    pass_cores: f64,
    /// Those structural workers, at most the fit's: [`Cost::contended`]
    /// prices the passes again once the CPU reading says whether the fit is
    /// saturated.
    pass_workers: usize,
    /// The exact replay of the structural pivots (on [`EFFICIENCY`] of the
    /// fit's workers, its work weighed by [`Cost::depth_factor`]) and the
    /// insertion of their rules.
    exact_build: f64,
    /// The same on the threads free now ([`available_threads`]): what a
    /// sample waiting on the box would wait for, the downstream replays
    /// aside.
    exact_latency: f64,
    structural_terms: f64,
    /// The exact replay's estimated peak (the modular state and the
    /// structural terms), and whether it exceeds [`EXACT_MEMORY_SHARE`] of
    /// the memory ceiling.
    exact_bytes: f64,
    memory_forced: bool,
    /// The exact replay ran over its budget ([`Watch`]): the reconstruction
    /// is tried again within [`Cost::forced_limit`], the exact replay's
    /// seconds at least these (its budget, or its projection when that is
    /// larger).
    over: Option<f64>,
    /// The threads free now and the fit's workers.
    available: usize,
    workers: usize,
    /// The threads the fit's other work leaves free by the CPU it uses
    /// ([`cpu_free_threads`], E9a, Fix A), when measured: the exact replay's
    /// latency is priced on at most these ([`Cost::contended`]), and the fit
    /// is saturated only if these are fewer than half its workers too (E11,
    /// [`Cost::saturated`]).
    cpu_free: Option<usize>,
    /// The exact replay's CPU seconds (its work weighed by its depths) and
    /// its insertion's wall seconds.
    exact_cpu: f64,
    insert: f64,
    /// The formation's depths and the weight they give its work in the
    /// exact replay ([`exact_depth_factor`]).
    depths: usize,
    depth_factor: f64,
}

/// The weight of a formation's work in the exact replay's price for its
/// `depths` ([`EXACT_DEPTH_POWER`]): one up to [`EXACT_FLAT_DEPTHS`], then
/// `(depths / 45) ^ 4.85` up to [`EXACT_DEPTH_CAP`] depths (6.0 at 65,
/// 52.9 at 102, 60.9 at the cap).
/// The exact route's modelled total where its replay would not fit or ran
/// over its budget (E9a, Fix J): its replay's priced seconds, at least the
/// `seen` ones it showed before its watch stopped it, and its `downstream`
/// replays; at least [`FORCED_SECS`] and at most [`ABSURD_SECS`]. Limits a
/// forced reconstruction ([`Cost::forced_limit`]) and the retry after a
/// stopped exact replay ([`exact_or_reconstructed_typed`]) alike.
fn forced_total(exact_build: f64, seen: Option<f64>, downstream: f64) -> f64 {
    (exact_build.max(seen.unwrap_or(0.0)) + downstream.max(0.0)).clamp(FORCED_SECS, ABSURD_SECS)
}

fn exact_depth_factor(depths: usize) -> f64 {
    if depths <= EXACT_FLAT_DEPTHS {
        return 1.0;
    }
    (depths.min(EXACT_DEPTH_CAP) as f64 / EXACT_FLAT_DEPTHS as f64).powf(EXACT_DEPTH_POWER)
}

/// A box the exact replay forms without a probe (`auto`): fewer than
/// [`MIN_STRUCTURAL`] structural pivots and less than [`MIN_WORK`]
/// formation work weighed by its `depths` ([`exact_depth_factor`]).
fn small_box(structural_pivots: usize, work: u64, depths: usize) -> bool {
    #[cfg(test)]
    if TEST_NOT_SMALL.with(std::cell::Cell::get) {
        return false;
    }
    structural_pivots < MIN_STRUCTURAL && (work as f64 * exact_depth_factor(depths)) < MIN_WORK as f64
}

/// The depths of `formation`, as [`Program::new`] levels it: a pivot formed
/// from no other at depth zero, every other one above the deepest it uses;
/// cheap, before the program is built.
fn formation_depths<const N: usize>(state: &IncrementalEnvelope<N>, formation: &BTreeMap<u32, Vec<u32>>) -> usize {
    let mut leads: Vec<u32> = formation.keys().copied().collect();
    leads.sort_unstable_by_key(|&lead| state.row_of_pivot[lead as usize]);
    let mut depth: HashMap<u32, u32> = HashMap::with_capacity(leads.len());
    let mut deepest: Option<u32> = None;
    for lead in leads {
        let d = formation[&lead].iter().filter_map(|u| depth.get(u)).map(|d| d + 1).max().unwrap_or(0);
        depth.insert(lead, d);
        deepest = deepest.max(Some(d));
    }
    deepest.map_or(0, |d| d as usize + 1)
}

impl Cost {
    /// The exact replay runs on `workers` (the fit's), the passes on
    /// `pass_workers` ([`structural_workers`]); `available` threads are free
    /// now ([`available_threads`]). The formation's `work` over `depths`
    /// depths is weighed by [`exact_depth_factor`].
    #[allow(clippy::too_many_arguments)]
    fn new(
        workers: usize,
        pass_workers: usize,
        available: usize,
        work: u64,
        depths: usize,
        structural_terms: usize,
        state_bytes: usize,
        ceiling: usize,
    ) -> Self {
        let workers = workers.max(1);
        let available = available.clamp(1, workers);
        let cores = |workers: usize| (workers.max(1) as f64 * EFFICIENCY).max(1.0);
        let insert = structural_terms as f64 * INSERT_PER_TERM;
        let depth_factor = exact_depth_factor(depths);
        let weighed = work as f64 * EXACT_CPU_PER_WORK * depth_factor;
        let exact_build = weighed / cores(workers) + insert;
        let exact_latency = weighed / cores(available) + insert;
        let exact_bytes = state_bytes as f64 + structural_terms as f64 * EXACT_BYTES_PER_TERM;
        let mut cost = Cost {
            pass_cores: 1.0,
            pass_workers: pass_workers.min(workers),
            exact_build,
            exact_latency,
            structural_terms: structural_terms as f64,
            exact_bytes,
            memory_forced: exact_bytes > EXACT_MEMORY_SHARE * ceiling as f64 || test_memory_forced(),
            over: None,
            available,
            workers,
            cpu_free: None,
            exact_cpu: weighed,
            insert,
            depths,
            depth_factor,
        };
        cost.pass_cores = cost.priced_pass_cores();
        cost
    }

    /// [`EFFICIENCY`] of the threads the passes are priced on: the
    /// structural workers, at most the threads free when the fit is
    /// saturated ([`Cost::saturated`]).
    fn priced_pass_cores(&self) -> f64 {
        let threads = if self.saturated() { self.pass_workers.min(self.available) } else { self.pass_workers };
        (threads.max(1) as f64 * EFFICIENCY).max(1.0)
    }

    /// The fit's other work leaves `cpu_free` threads free by the CPU it
    /// uses (E9a, Fix A): the exact replay a waiting sample would wait for
    /// runs on at most these ([`Cost::exact_latency`], its watch's budget
    /// and a saturated fit's limit). The fit is saturated only if the CPU
    /// leaves fewer than half its workers free as well as the helper count
    /// (E11, [`Cost::saturated`]), and its passes are priced again
    /// accordingly. A fit whose samples are busy with their own flows while
    /// the helper count has threads free stays unsaturated: its samples will
    /// wait on a shared box as soon as they reach it, and the reconstruction
    /// then gets their threads (D0434's 105-master box, E8a: its passes ran
    /// on about 2.9 cores while the samples had work, and the samples all
    /// parked behind the box within minutes).
    fn contended(&mut self, cpu_free: Option<usize>) {
        let Some(free) = cpu_free else { return };
        let free = free.clamp(1, self.workers);
        self.cpu_free = Some(free);
        let threads = self.available.min(free);
        self.exact_latency = self.exact_cpu / (threads as f64 * EFFICIENCY).max(1.0) + self.insert;
        self.pass_cores = self.priced_pass_cores();
    }

    /// The threads free, for the stage lines.
    fn threads_note(&self) -> String {
        match self.cpu_free {
            Some(free) if free < self.available => {
                format!("{} threads free ({free} by the CPU the fit's other work leaves)", self.available)
            }
            Some(free) if Self::saturates(self.available, self.workers) && !self.saturated() => format!(
                "{} threads free ({free} by the CPU the fit's other work leaves: the helpers held are mostly idle, so not saturated)",
                self.available
            ),
            _ => format!("{} threads free", self.available),
        }
    }

    /// What the depths add to the exact replay's estimate, for the stage
    /// lines: nothing up to [`EXACT_FLAT_DEPTHS`].
    fn depth_note(&self) -> String {
        if self.depth_factor > 1.0 {
            format!(" ({:.1} times its work's price for its {} formation depths)", self.depth_factor, self.depths)
        } else {
            String::new()
        }
    }

    /// Fewer than half of a fit's `workers` free: its other samples hold the
    /// envelopes' helper threads (E7.3: D2603's 297-target child box ran its
    /// F_p passes on about one thread, `envelope-fp` 0.19 cores, while the
    /// other samples' flows kept the rest busy).
    fn saturates(available: usize, workers: usize) -> bool {
        2 * available < workers
    }

    /// Whether the fit's helper threads are mostly taken ([`Cost::saturates`])
    /// and, where the CPU was measured ([`Cost::contended`]), its cores are
    /// mostly busy too (E11). A helper slot is held for as long as the call
    /// that took it runs, also while its thread waits: D0434's 1,163-target
    /// boundary call (E10, `a4c5ad3f85da`) saw "1 of 16 threads free" while
    /// the process ran on 4 to 12 cores, behind samples parked on shared
    /// boxes; its saturated limit of 104 s declined a 208 s F_p, and the
    /// exact rules' first sample replay then took 1,197 s (e9-merged, with
    /// 16 threads free, took the F_p in 214 s). Unmeasured, the helper count
    /// alone decides, as before.
    fn saturated(&self) -> bool {
        Self::saturates(self.available, self.workers)
            && self.cpu_free.is_none_or(|free| Self::saturates(free, self.workers))
    }

    /// The downstream replays the reconstruction saves: the symbolic graph
    /// replays the exact rules (`structural_terms`, onto at most `leaves`
    /// leaves each) at every ε sample, the reconstructed ones (`slots`
    /// terms) instead.
    fn downstream(&self, leaves: usize, slots: f64) -> f64 {
        #[cfg(test)]
        if let Some(secs) = TEST_DOWNSTREAM.with(std::cell::Cell::get) {
            return secs;
        }
        REPLAYS * REPLAY_PER_TERM_LEAF * (self.structural_terms * leaves as f64 - slots).max(0.0)
    }

    /// What one sample waiting on the box waits for with the exact replay
    /// (E7.3): the replay on the threads free now and its own replay of the
    /// exact rules (one of [`REPLAYS`] of the downstream replays; the
    /// samples replay in parallel, each on its own worker). E9a (Fix J):
    /// the sample's share counts in full, not only a share of
    /// [`SPECULATIVE_SECS`] (D2603's 297-target child, 576 s of downstream
    /// replays, keeps its limit).
    fn latency(&self, leaves: usize, slots: f64) -> f64 {
        self.exact_latency + self.downstream(leaves, slots) / REPLAYS
    }

    /// The exact route's own modelled total (E9a, Fix J): the exact replay
    /// and every downstream replay of its rules, uncapped.
    fn exact_total(&self, leaves: usize, slots: f64) -> f64 {
        self.exact_build + self.downstream(leaves, slots)
    }

    /// The limit where the exact replay would not fit (Review E2b H2) or ran
    /// over its budget ([`Cost::over`]): the exact route's modelled total,
    /// its replay's seconds at least those it showed before it was stopped,
    /// at least [`FORCED_SECS`] and at most [`ABSURD_SECS`] (E9a, Fix J:
    /// before, [`FORCED_SECS`] alone, which declined D0434's 105-master box
    /// estimated at 3,906 s against an exact route of 13,489 s and more).
    fn forced_limit(&self, leaves: usize, slots: f64) -> f64 {
        forced_total(self.exact_build, self.over, self.downstream(leaves, slots))
    }

    /// The most the reconstruction may be estimated to take: the exact
    /// route's modelled total ([`Cost::exact_total`]: the exact replay's
    /// estimate and every downstream replay it saves), the downstream
    /// replays counted up to [`ABSURD_SECS`] of limit and at least up to
    /// [`SPECULATIVE_SECS`] (E9a, Fix J: before, only up to that cap, Review
    /// E2b-r2 M1, so a box whose exact route its own model priced at
    /// 13,489 s had a limit of 1,036 s); [`Cost::forced_limit`] when the
    /// exact replay would not fit or ran over its budget. When the fit's
    /// helpers are saturated ([`Cost::saturated`]), the latency of a sample
    /// waiting on the box instead ([`Cost::latency`], E7.3; at most
    /// [`ABSURD_SECS`] as well, Review E9 L6): the fit's other
    /// samples then hold its threads, the exact replay and the
    /// reconstruction (priced on the threads free, [`Cost::new`]) both sit
    /// on the waiting sample's path, and the downstream replays run in
    /// parallel on the samples' own workers (D2603's 297-target child: an
    /// exact replay of 24 s on the fit's workers and 573 s of downstream
    /// replays, a limit of 597 s, against 768 s of F_p on about one thread;
    /// its latency on one thread is about 280 s, so a fast shallow exact
    /// replay still beats a slow reconstruction there). Unsaturated (every
    /// sample waiting on the box, or the box alone in the fit) the limit
    /// stays the total one: then the reconstruction has the fit's threads,
    /// and the exact rules' per-sample replays, which only the exact replay
    /// knows the cost of (4e-8 to 1.5e-5 s a term and leaf,
    /// [`REPLAY_PER_TERM_LEAF`]), would sit on every sample's path (D0247's
    /// `efdc98c98956`: 52 to 645 s a replay of its exact rules, against
    /// 378 s of F_p).
    fn limit(&self, leaves: usize, slots: f64) -> f64 {
        if self.memory_forced || self.over.is_some() {
            self.forced_limit(leaves, slots)
        } else if self.saturated() {
            self.latency(leaves, slots).min(ABSURD_SECS)
        } else {
            let room = (ABSURD_SECS - self.exact_build).max(SPECULATIVE_SECS);
            self.exact_build + self.downstream(leaves, slots).min(room)
        }
    }

    /// What [`Cost::limit`] is, for the stage lines.
    fn limit_reason(&self, leaves: usize, slots: f64) -> String {
        let limit = self.limit(leaves, slots);
        let downstream = self.downstream(leaves, slots);
        let total = self.exact_total(leaves, slots);
        let forced = |what: String| {
            let modelled = self.exact_build.max(self.over.unwrap_or(0.0)) + downstream;
            if modelled <= FORCED_SECS {
                format!("{limit:.0} s, the cap {what}")
            } else if modelled > ABSURD_SECS {
                format!("{limit:.0} s, the sanity bound {what} (the exact route modelled at {modelled:.0} s)")
            } else {
                format!("{limit:.0} s, the exact route's modelled total {what}")
            }
        };
        if self.memory_forced {
            forced("when the exact replay would not fit".to_string())
        } else if let Some(secs) = self.over {
            forced(format!("once the exact replay ran over its budget ({secs:.0} s or more)"))
        } else if self.saturated() {
            let latency = self.latency(leaves, slots);
            format!(
                "{limit:.0} s, a waiting sample's latency on {} of {} threads free (the exact replay's {:.0} s and its share of the downstream replays{})",
                self.available,
                self.workers,
                self.exact_latency,
                if latency > limit + 1e-6 { format!(", up to the sanity bound: {latency:.0} s modelled") } else { String::new() }
            )
        } else if downstream <= 0.0 {
            format!("{limit:.0} s, the exact replay's")
        } else if total > limit + 1e-6 {
            format!(
                "{limit:.0} s, the exact replay's and its downstream replays' up to the sanity bound (the exact route modelled at {total:.0} s)"
            )
        } else {
            format!("{limit:.0} s, the exact replay's and its downstream replays'")
        }
    }

    /// A pass meeting `form` pivot entries in its formation and `expand` in
    /// its targets' expansion (eight points) over `depths` formation depths,
    /// by its parts: the formation and the expansion of every target.
    fn pass_price(&self, form: f64, expand: f64, depths: usize) -> PassPrice {
        PassPrice {
            form: form * FORM_CPU_PER_ENTRY / self.pass_cores + depths as f64 * PASS_PER_DEPTH,
            expand: expand * EXPAND_CPU_PER_ENTRY / self.pass_cores,
            measured: false,
        }
    }
}

/// The wall seconds of one pass of eight points, by its parts: the
/// formation of every pivot, and the expansion of every target (a pass
/// expanding a share of the targets, [`PassPrice::of`], is priced at that
/// share of it).
#[derive(Clone, Copy, Debug, PartialEq)]
struct PassPrice {
    form: f64,
    expand: f64,
    /// From the probe's measured passes ([`PassPrice::measured`]), not the
    /// model's ([`Cost::pass_price`]).
    measured: bool,
}

impl PassPrice {
    /// A pass expanding `share` of the targets.
    fn of(&self, share: f64) -> f64 {
        self.form + self.expand * share
    }

    /// The probe's passes as `timing` measured them (each forms every pivot
    /// and expands only the probe's targets), their expansion scaled by
    /// `expand_scale`, every target over the probe's: a full pass is the
    /// measured formation and `expand_scale` times the measured expansion.
    /// Taken once at least [`MEASURED_PASSES`] passes are timed, a full
    /// pass averages at least [`MEASURED_PASS_FLOOR`] seconds and the timed
    /// passes take at least [`MEASURED_PROBE_FLOOR`] seconds together;
    /// otherwise (fewer passes, tiny, zero or non-finite timings) `model`.
    fn measured(model: PassPrice, timing: &Timing, expand_scale: f64) -> PassPrice {
        if timing.passes < MEASURED_PASSES {
            return model;
        }
        let passes = timing.passes as f64;
        let form = timing.form_secs / passes;
        let expand = timing.expand_secs / passes * expand_scale.max(1.0);
        let full = form + expand;
        let total = timing.form_secs + timing.expand_secs;
        if !full.is_finite() || form < 0.0 || expand < 0.0 || full < MEASURED_PASS_FLOOR || total < MEASURED_PROBE_FLOOR {
            return model;
        }
        PassPrice {
            form,
            expand,
            measured: true,
        }
    }

    /// The seconds of a reconstruction sampling `points` ([`points_for`]:
    /// points at which every target expands, points at which only a share
    /// of them expands, and that share), eight a pass.
    fn reconstruction(&self, (all, thiele, share): (usize, usize, f64)) -> f64 {
        all.div_ceil(LANES) as f64 * self.of(1.0) + thiele.div_ceil(LANES) as f64 * self.of(share)
    }

    /// What the stage line says of the price, with `n_targets` every target.
    fn describe(&self, partial: bool, n_targets: usize) -> String {
        match (self.measured, partial) {
            (true, true) => format!(
                "priced at {:.2} s a full pass from the measured passes, the expansion scaled to all {n_targets} targets",
                self.of(1.0)
            ),
            (true, false) => format!("priced at {:.2} s a full pass from the measured passes", self.of(1.0)),
            (false, _) => format!("priced at {:.2} s a full pass by the model", self.of(1.0)),
        }
    }
}

/// The most workers, at most `workers`, whose lane accumulators
/// (`per_worker` bytes each) fit beside the reconstruction's `fixed` bytes
/// within `room`: a structural bound (the process's resident memory lowers
/// the workers it admits further, [`reconstruct`]), at least one.
fn structural_workers(workers: usize, fixed: usize, per_worker: usize, room: usize) -> usize {
    let free = room.saturating_sub(fixed);
    workers.min(free / per_worker.max(1)).max(1)
}

/// What the probe found of the functions it followed (E6.2).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Probed {
    /// Thiele lengths by parameter (nodes and checks).
    lengths: [usize; 2],
    /// The numerators' degrees by parameter, the largest on the lines.
    numerator: [usize; 2],
    /// Two parameters, the numerator fits on: the degrees of the separable
    /// functions' numerators ([`Plan::Separated`]), and the share of the
    /// probe's targets with a function whose denominator is not separable
    /// (left to Thiele). None when no function is separable.
    separated: Option<([usize; 2], f64)>,
    /// The numerator fits are off (tests): every prime by Thiele.
    thiele_only: bool,
}

/// The total degree the probe's lines show: each line's length less the
/// interpolation's one and its [`CHECK`] confirmations, summed over the
/// parameters.
fn probed_degrees(lengths: [usize; 2], univariate: bool) -> usize {
    let degrees = |length: usize| length.saturating_sub(1 + CHECK);
    degrees(lengths[0]) + if univariate { 0 } else { degrees(lengths[1]) }
}

/// The primes a reconstruction of functions of total degree `degrees` needs
/// before its coefficients lift: [`MIN_PRIMES`] and one more for every
/// [`DEGREES_PER_PRIME`] degrees (the coefficients' bits grow with the
/// degree), at most [`MAX_PRIMES`].
fn primes_estimate(degrees: usize) -> usize {
    (MIN_PRIMES + degrees.saturating_sub(1) / DEGREES_PER_PRIME).min(MAX_PRIMES)
}

/// The points a reconstruction of the probed functions samples (the
/// [`primes_estimate`] for the probed degrees and the verification's), as
/// `(points at which every target expands, points at which only the targets
/// of the functions left to Thiele expand, the share of those targets)`. The
/// first prime: Thiele on its grid ([`grid_size`]); or, for two parameters,
/// the two lines in each parameter the probe followed and the separable
/// numerators' corner (their degrees and two), and the Thiele grid for the
/// share of targets with a function not separable. A later prime fits the
/// numerators to the lifted denominators on a corner of the numerators'
/// degrees and two ([`Plan::Known`]) once the denominators lift with
/// [`KNOWN_MARGIN`] bits to spare; above [`KNOWN_DEGREES`] that takes every
/// prime but the last, each sampling the first's points (lines and the
/// Thiele share) again, but for the share of denominators lifted factor by
/// factor after the first prime ([`factored_grids`], E9a, Fix C). With the
/// fits off, every prime's grid is the first's Thiele grid.
fn points_for(probed: &Probed, univariate: bool) -> (usize, usize, f64) {
    let lengths = probed.lengths;
    let degrees = probed_degrees(lengths, univariate);
    let primes = primes_estimate(degrees);
    let outer = usize::from(!univariate && lengths[1] > lengths[0]);
    let (no, ni) = grid_size(lengths[outer], lengths[1 - outer], univariate);
    if probed.thiele_only {
        return (primes * no * ni + 2 * LANES, 0, 0.0);
    }
    let (first, thiele, share) = match (univariate, probed.separated) {
        (false, Some((degrees, share))) => {
            let region = region_points(lengths, [degrees[0] + 2, degrees[1] + 2]);
            (region, if share > 0.0 { no * ni } else { 0 }, share)
        }
        _ => (no * ni, 0, 0.0),
    };
    let corner = (probed.numerator[0] + 2) * if univariate { 1 } else { probed.numerator[1] + 2 };
    let grids = if degrees > KNOWN_DEGREES { factored_grids(primes, factored_share()) } else { 1 };
    (grids * first + (primes - grids) * corner + 2 * LANES, grids * thiele, share)
}

/// The grids of the first prime's points a reconstruction of `primes`
/// primes above [`KNOWN_DEGREES`] samples (E9a, Fix C): the first prime's
/// and, for the share of functions whose denominators do not lift factor
/// by factor after it (`1 - factored`, [`factored_share`]), every later
/// prime's but the last.
fn factored_grids(primes: usize, factored: f64) -> usize {
    let later = primes.saturating_sub(2) as f64 * (1.0 - factored.clamp(0.0, 1.0));
    (1 + later.round() as usize).min(primes.max(1))
}

/// The denominators this process lifted factor by factor after their first
/// prime ([`factor_lift`]), and those it tried (E9a, Fix C).
static FACTORED: [AtomicUsize; 2] = [AtomicUsize::new(0), AtomicUsize::new(0)];
/// The denominators tried before their share prices the points
/// ([`factored_share`]).
const FACTORED_MIN_TRIED: usize = 64;

/// The share of denominators this process lifted factor by factor after
/// their first prime, once it tried [`FACTORED_MIN_TRIED`] ([`FACTORED`]);
/// none before (the points priced as without the factor lifts), and in the
/// tests none unless [`TEST_FACTORED_SHARE`] says otherwise. The run's
/// families share their denominators' factors (a five-loop diagram's
/// boundary families are its subtopologies'), and the reconstruction's time
/// budget (three times its estimate) bounds a share that does not carry
/// over: with none lifted, a box takes about twice the points priced.
fn factored_share() -> f64 {
    #[cfg(test)]
    return TEST_FACTORED_SHARE.with(std::cell::Cell::get).unwrap_or(0.0);
    #[cfg(not(test))]
    share_of(FACTORED[0].load(Atomic::Relaxed), FACTORED[1].load(Atomic::Relaxed))
}

/// The share of `tried` denominators `lifted` factor by factor, once there
/// are [`FACTORED_MIN_TRIED`]; none before ([`factored_share`]).
fn share_of(lifted: usize, tried: usize) -> f64 {
    if tried < FACTORED_MIN_TRIED { 0.0 } else { lifted.min(tried) as f64 / tried as f64 }
}

#[cfg(test)]
fn test_memory_forced() -> bool {
    TEST_MEMORY_FORCED.with(|c| c.get())
}

#[cfg(not(test))]
fn test_memory_forced() -> bool {
    false
}

// ---------------------------------------------------------------------------
// The exact replay's watch (E8a).

/// What [`reconstruct`] priced of a box's exact replay, for its [`Watch`],
/// and (`auto`) the reconstruction's estimate, or the probe's lower bound on
/// it, where that declined the reconstruction.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Priced {
    /// The replay on the threads free when it was priced
    /// ([`Cost::exact_latency`]).
    exact_secs: f64,
    /// The bytes its structural terms add ([`EXACT_BYTES_PER_TERM`]).
    exact_bytes: f64,
    /// What [`EXACT_MEMORY_SHARE`] of the memory ceiling left beside the
    /// process then.
    room: f64,
    work: u64,
    terms: usize,
    rows: usize,
    estimate: Option<f64>,
    /// The exact replay on the fit's workers ([`Cost::exact_build`]) and the
    /// downstream replays of its rules onto the probe's leaves, once the
    /// probe knows them ([`Cost::downstream`]): the exact route's modelled
    /// total that a reconstruction tried again after the watch stopped the
    /// replay is limited by (E9a, Fix J).
    exact_build: f64,
    downstream: Option<f64>,
    /// The formation's work weighed by its depths ([`exact_depth_factor`]):
    /// what a box with more of it and more leaves exceeds (E9a, Fix F).
    weighed_work: f64,
}

/// The exact replay's budget: wall seconds and bytes of exact values.
#[derive(Clone, Copy, Debug, PartialEq)]
struct ExactBudget {
    secs: f64,
    bytes: f64,
}

impl ExactBudget {
    /// [`BUDGET_FACTOR`] times the priced seconds and [`BUDGET_SLACK_SECS`];
    /// [`EXACT_GROWTH_FACTOR`] times the priced bytes and
    /// [`EXACT_GROWTH_SLACK`], at most the room, at least the priced bytes.
    fn of(priced: &Priced) -> Self {
        #[cfg(test)]
        if let Some((secs, bytes)) = TEST_EXACT_BUDGET.with(std::cell::Cell::get) {
            return ExactBudget { secs, bytes };
        }
        ExactBudget {
            secs: BUDGET_FACTOR * priced.exact_secs + BUDGET_SLACK_SECS,
            bytes: (EXACT_GROWTH_FACTOR * priced.exact_bytes + EXACT_GROWTH_SLACK)
                .min(priced.room)
                .max(priced.exact_bytes),
        }
    }
}

/// Where a watched replay stands: its wall seconds, the share of its
/// formation work done, the bytes of exact values it holds and of those
/// it keeps (its structural pivots' canonical rows), and the share of its
/// structural terms kept; `projected` when the projections are checked.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Standing {
    elapsed: f64,
    done: f64,
    live: f64,
    kept: f64,
    kept_share: f64,
    projected: bool,
}

/// Why a replay standing at `at` is over `budget`, if it is: its seconds or
/// bytes beyond the budget; or, from [`PROJECT_AFTER_SECS`] on and when
/// projected, its seconds over the share of its work done, or the bytes it
/// holds besides those it keeps and those over the share of its structural
/// terms kept (from [`PROJECT_MIN_SHARE`] of them), beyond the budget. The
/// shallow formations come first and are the lightest, so a projection
/// errs low.
fn over_budget(budget: &ExactBudget, at: &Standing) -> Option<String> {
    if at.elapsed > budget.secs {
        return Some(format!("it ran {:.0} s, beyond its budget of {:.0} s", at.elapsed, budget.secs));
    }
    if at.live > budget.bytes {
        return Some(format!(
            "its exact values held {:.2} GB, beyond its budget of {:.2} GB",
            gb(at.live),
            gb(budget.bytes)
        ));
    }
    if !at.projected || at.elapsed < PROJECT_AFTER_SECS {
        return None;
    }
    if at.done > 0.0 && at.elapsed / at.done > budget.secs {
        return Some(format!(
            "after {:.0} s it had done {:.1}% of its formation work, a projected {:.0} s beyond its budget of {:.0} s",
            at.elapsed,
            100.0 * at.done,
            at.elapsed / at.done,
            budget.secs
        ));
    }
    if at.kept_share >= PROJECT_MIN_SHARE {
        let projected = (at.live - at.kept).max(0.0) + at.kept / at.kept_share;
        if projected > budget.bytes {
            return Some(format!(
                "after {:.0} s it kept {:.2} GB for {:.1}% of its structural terms, a projected {:.2} GB beyond its budget of {:.2} GB",
                at.elapsed,
                gb(at.kept),
                100.0 * at.kept_share,
                gb(projected),
                gb(budget.bytes)
            ));
        }
    }
    None
}

/// [`Watch::seen_secs`] of a replay standing at `at`.
fn seen_secs(at: &Standing) -> f64 {
    let projected = if at.elapsed >= PROJECT_AFTER_SECS && at.done > 0.0 { at.elapsed / at.done } else { 0.0 };
    at.elapsed.max(projected)
}

/// The runtime budget of a priced exact replay ([`exact_pivots`]): told of
/// every formation's work and of the bytes of exact values the replay
/// holds, and checked wherever it checks for cancellation. Once over its
/// budget ([`over_budget`]) every check fails, so that the replay stops at
/// its workers' next checks and frees its values; [`Watch::tripped`] says
/// why. Every [`WATCH_REPORT_MILLIS`] it reports its progress.
pub(super) struct Watch {
    started: Instant,
    budget: ExactBudget,
    priced: Priced,
    done: std::sync::atomic::AtomicU64,
    formed: AtomicUsize,
    live: AtomicUsize,
    peak: AtomicUsize,
    kept: AtomicUsize,
    kept_terms: AtomicUsize,
    /// Milliseconds after `started` of the next projection check and of
    /// the next progress line.
    tick: std::sync::atomic::AtomicU64,
    report: std::sync::atomic::AtomicU64,
    tripped: std::sync::OnceLock<String>,
}

impl Watch {
    pub(super) fn new(priced: &Priced) -> Self {
        Watch {
            started: Instant::now(),
            budget: ExactBudget::of(priced),
            priced: *priced,
            done: Default::default(),
            formed: AtomicUsize::new(0),
            live: AtomicUsize::new(0),
            peak: AtomicUsize::new(0),
            kept: AtomicUsize::new(0),
            kept_terms: AtomicUsize::new(0),
            tick: Default::default(),
            report: std::sync::atomic::AtomicU64::new(WATCH_REPORT_MILLIS),
            tripped: std::sync::OnceLock::new(),
        }
    }

    fn hold(&self, bytes: usize) {
        let live = self.live.fetch_add(bytes, Atomic::Relaxed) + bytes;
        self.peak.fetch_max(live, Atomic::Relaxed);
    }

    /// A formation of `work` gave a row whose values hold `bytes`.
    pub(super) fn formed(&self, work: u64, bytes: usize) {
        self.done.fetch_add(work, Atomic::Relaxed);
        self.formed.fetch_add(1, Atomic::Relaxed);
        self.hold(bytes);
    }

    /// A formed row of `bytes` was dropped.
    pub(super) fn release(&self, bytes: usize) {
        self.live.fetch_sub(bytes, Atomic::Relaxed);
    }

    /// A structural pivot's canonical row of `terms` terms past its lead,
    /// holding `bytes`, is kept.
    pub(super) fn kept(&self, bytes: usize, terms: usize) {
        self.kept.fetch_add(bytes, Atomic::Relaxed);
        self.kept_terms.fetch_add(terms, Atomic::Relaxed);
        self.hold(bytes);
    }

    fn standing(&self, elapsed: f64, projected: bool) -> Standing {
        let share = |part: f64, whole: f64| if whole > 0.0 { (part / whole).min(1.0) } else { 0.0 };
        Standing {
            elapsed,
            done: share(self.done.load(Atomic::Relaxed) as f64, self.priced.work as f64),
            live: self.live.load(Atomic::Relaxed) as f64,
            kept: self.kept.load(Atomic::Relaxed) as f64,
            kept_share: share(self.kept_terms.load(Atomic::Relaxed) as f64, self.priced.terms as f64),
            projected,
        }
    }

    /// Fails once the replay is over its budget; reports its progress
    /// through `stage` every [`WATCH_REPORT_MILLIS`].
    pub(super) fn check(&self, stage: &(dyn Fn(String) -> Result<()> + Sync)) -> Result<()> {
        if self.tripped.get().is_none() {
            let elapsed = self.started.elapsed();
            let millis = elapsed.as_millis() as u64;
            let claim = |next: &std::sync::atomic::AtomicU64, period: u64| {
                let at = next.load(Atomic::Relaxed);
                millis >= at && next.compare_exchange(at, millis + period, Atomic::Relaxed, Atomic::Relaxed).is_ok()
            };
            let tick = claim(&self.tick, WATCH_TICK_MILLIS);
            let at = self.standing(elapsed.as_secs_f64(), tick);
            if let Some(why) = over_budget(&self.budget, &at) {
                let _ = self.tripped.set(why);
            } else if tick && claim(&self.report, WATCH_REPORT_MILLIS) {
                stage(format!(
                    "envelope: the exact replay after {:.0} s: {}, resident {:.1} GB; its budget {:.0} s and {:.2} GB of exact values",
                    at.elapsed,
                    self.progress(),
                    gb(rss_bytes() as f64),
                    self.budget.secs,
                    gb(self.budget.bytes)
                ))?;
            }
        }
        match self.tripped.get() {
            Some(why) => Err(crate::Error::Limit(format!("the exact replay ran over its budget: {why}"))),
            None => Ok(()),
        }
    }

    /// Why the replay was stopped, if it was.
    pub(super) fn tripped(&self) -> Option<&str> {
        self.tripped.get().map(String::as_str)
    }

    /// The seconds the replay takes at least, as far as the watch saw (E9a,
    /// Fix J): those it ran and, from [`PROJECT_AFTER_SECS`] on as the
    /// watch projects them ([`over_budget`]), its seconds over the share of
    /// its formation work done (which errs low: the shallow formations come
    /// first and are the lightest). A replay stopped by its bytes earlier
    /// says nothing more of its seconds.
    fn seen_secs(&self) -> f64 {
        seen_secs(&self.standing(self.started.elapsed().as_secs_f64(), false))
    }

    /// Its rows formed, work done and exact values held, for the stage
    /// lines.
    fn progress(&self) -> String {
        let at = self.standing(self.started.elapsed().as_secs_f64(), false);
        format!(
            "{} of {} rows formed ({:.1}% of its formation work, {:.1}% of its structural terms kept), {:.2} GB of exact values held ({:.2} GB at most)",
            self.formed.load(Atomic::Relaxed),
            self.priced.rows,
            100.0 * at.done,
            100.0 * at.kept_share,
            gb(at.live),
            gb(self.peak.load(Atomic::Relaxed) as f64)
        )
    }

    /// The finished replay against its price, for the stage line.
    fn finished(&self) -> String {
        format!(
            "{:.1} s against its estimate of {:.0} s, its exact values {:.2} GB at most against {:.2} GB priced, {:.2} GB kept",
            self.started.elapsed().as_secs_f64(),
            self.priced.exact_secs,
            gb(self.peak.load(Atomic::Relaxed) as f64),
            gb(self.priced.exact_bytes),
            gb(self.kept.load(Atomic::Relaxed) as f64)
        )
    }
}

// ---------------------------------------------------------------------------
// The reconstruction of one box.

/// What [`reconstruct`] did.
enum Attempt {
    /// The targets' rules (as `exact_pivots` gives its pivots).
    Rules(Replayed),
    /// Not tried: a small box (`auto`).
    Skipped,
    Declined(String),
    /// Declined on its price (E9a, Fix F): its estimate, or the probe's
    /// bound on it, over its limit, its degrees beyond the caps, or its
    /// memory beyond the ceiling; not on a coincidence at the modular point.
    OverPrice(String),
}

/// Why [`exact_or_reconstructed_typed`] declined a box (E9a, Fix F).
pub(super) struct Declined {
    pub(super) reason: String,
    /// On the box's price: the reconstruction declined on its own
    /// ([`Attempt::OverPrice`]) and the exact replay would not fit or ran
    /// over its budget. A box with at least its weighed work and leaves
    /// would decline alike; a decline at a coincidence of the modular point
    /// (a formation that is not generic there) says nothing of another box.
    pub(super) priced: bool,
    /// The declined box's formation work weighed by its depths
    /// ([`exact_depth_factor`]), when it was priced.
    pub(super) weighed_work: Option<f64>,
}

/// The formation work of `formation` weighed by its depths
/// ([`exact_depth_factor`]), as [`reconstruct`] prices it (E9a, Fix F).
pub(super) fn weighed_work<const N: usize>(state: &IncrementalEnvelope<N>, formation: &BTreeMap<u32, Vec<u32>>) -> f64 {
    let length = |lead: u32| state.table.get(lead).map_or(0, |(c, _)| c.len());
    let work: u64 = formation
        .iter()
        .map(|(lead, used)| used.iter().map(|&u| length(u) as u64).sum::<u64>() + length(*lead) as u64)
        .sum();
    work as f64 * exact_depth_factor(formation_depths(state, formation))
}

/// Fails on an invalid `RUSTFLOW_ENVELOPE_RECONSTRUCT`: every envelope call
/// checks it as it starts, whether or not a box reaches the replay (Review
/// E2b L4).
pub(super) fn check_switch() -> Result<()> {
    mode().map(|_| ())
}

/// The targets' rules by reconstruction ([`reconstruct`]) where it is taken,
/// otherwise the exact replay of the structural pivots ([`exact_pivots`]);
/// a declined reconstruction says why in a stage line. When the exact
/// replay would not fit in memory, a declined reconstruction declines the
/// box instead (Review E2b H2): the envelope then declines, or its dot
/// check stands. [`exact_or_reconstructed_typed`] with only the reason.
pub(super) fn exact_or_reconstructed<const N: usize>(
    cx: &Context<'_, N>,
    state: &IncrementalEnvelope<N>,
    formation: &BTreeMap<u32, Vec<u32>>,
    structural: &[bool],
    targets: &[[i16; N]],
    memory_budget: usize,
) -> Result<std::result::Result<Replayed, String>> {
    exact_or_reconstructed_with_guards(cx, state, formation, structural, targets, memory_budget, true)
}

/// As [`exact_or_reconstructed`], controlling whether an exact fallback
/// factors guard denominators (`false` for [`reduce_sector`], whose caller
/// reads denominators directly from each rule coefficient).
pub(super) fn exact_or_reconstructed_with_guards<const N: usize>(
    cx: &Context<'_, N>,
    state: &IncrementalEnvelope<N>,
    formation: &BTreeMap<u32, Vec<u32>>,
    structural: &[bool],
    targets: &[[i16; N]],
    memory_budget: usize,
    collect_guards: bool,
) -> Result<std::result::Result<Replayed, String>> {
    Ok(
        exact_or_reconstructed_typed_with_guards(
            cx,
            state,
            formation,
            structural,
            targets,
            memory_budget,
            collect_guards,
        )?
        .map_err(|d| d.reason),
    )
}

/// [`exact_or_reconstructed`], saying whether a decline was on the box's
/// price ([`Declined`], E9a, Fix F).
///
/// The exact replay of a box the reconstruction priced (not a small one)
/// runs within its budget ([`Watch`], E8a), admitted by the governor for
/// its priced bytes. Stopped over it, the reconstruction is tried again
/// where its estimate (`auto`) declined it and is at most the exact route's
/// modelled total with the replay's seconds at least those the watch saw
/// ([`Cost::forced_limit`]: at least [`FORCED_SECS`], at most
/// [`ABSURD_SECS`]; E9a, Fix J: before, only up to [`FORCED_SECS`], which
/// sent D0434's 105-master family, estimated at 3,906 s, to a closure of
/// hours); otherwise, or when that declines too, the box declines.
pub(super) fn exact_or_reconstructed_typed<const N: usize>(
    cx: &Context<'_, N>,
    state: &IncrementalEnvelope<N>,
    formation: &BTreeMap<u32, Vec<u32>>,
    structural: &[bool],
    targets: &[[i16; N]],
    memory_budget: usize,
) -> Result<std::result::Result<Replayed, Declined>> {
    exact_or_reconstructed_typed_with_guards(cx, state, formation, structural, targets, memory_budget, true)
}

fn exact_or_reconstructed_typed_with_guards<const N: usize>(
    cx: &Context<'_, N>,
    state: &IncrementalEnvelope<N>,
    formation: &BTreeMap<u32, Vec<u32>>,
    structural: &[bool],
    targets: &[[i16; N]],
    memory_budget: usize,
    collect_guards: bool,
) -> Result<std::result::Result<Replayed, Declined>> {
    let mode = mode()?;
    let mut priced = None;
    let mut declined = None;
    let mut over_price = false;
    let weighed = |priced: &Option<Priced>| priced.as_ref().map(|p| p.weighed_work);
    if mode != Mode::Off {
        let mut too_large = None;
        let attempt = reconstruct(
            cx,
            state,
            formation,
            structural,
            targets,
            memory_budget,
            collect_guards,
            mode,
            None,
            &mut too_large,
            &mut priced,
        )?;
        let (reason, on_price) = match attempt {
            Attempt::Rules(replayed) => return Ok(Ok(replayed)),
            Attempt::Declined(reason) => (Some(reason), false),
            Attempt::OverPrice(reason) => (Some(reason), true),
            Attempt::Skipped => (None, false),
        };
        if let Some(reason) = reason {
            if let Some(size) = too_large {
                (cx.stage)(format!(
                    "envelope: target rules by F_p reconstruction declined: {reason}; the exact replay would not fit ({size}), so the box declines"
                ))?;
                return Ok(Err(Declined {
                    reason: format!("the F_p reconstruction declined ({reason}) and the exact replay would not fit ({size})"),
                    priced: on_price,
                    weighed_work: weighed(&priced),
                }));
            }
            (cx.stage)(format!(
                "envelope: target rules by F_p reconstruction declined: {reason}; the exact replay forms the structural pivots"
            ))?;
            declined = Some(reason);
            over_price = on_price;
        }
    }
    #[cfg(test)]
    EXACT_REPLAYS.with(|c| c.set(c.get() + 1));
    let Some(priced) = priced else {
        return Ok(exact_pivots(cx, state, formation, structural, collect_guards, None)?.map_err(|reason| Declined {
            reason,
            priced: false,
            weighed_work: None,
        }));
    };
    // The watch starts once the governor admitted the replay (Review E8
    // M1): a wait for the admission is no time of the replay's, and under a
    // loaded fit it tripped the watch at its first check.
    let (watch, replayed) = {
        let _admitted = (cx.govern)(priced.exact_bytes as usize)?;
        let watch = Watch::new(&priced);
        let replayed = exact_pivots(cx, state, formation, structural, collect_guards, Some(&watch));
        (watch, replayed)
    };
    if matches!(replayed, Ok(Ok(_))) {
        (cx.stage)(format!("envelope: the exact replay formed {} rows in {}", priced.rows, watch.finished()))?;
    }
    // A cancellation stands, whether or not the watch tripped too (Review
    // E8 L1): it never falls through to a reconstruction.
    if matches!(replayed, Err(crate::Error::Cancelled)) {
        return Err(crate::Error::Cancelled);
    }
    (cx.check)()?;
    let tripped = if replayed.is_err() { watch.tripped().map(str::to_string) } else { None };
    let Some(why) = tripped else {
        return Ok(replayed?.map_err(|reason| Declined {
            reason,
            priced: false,
            weighed_work: None,
        }));
    };
    drop(replayed);
    let _ = crate::allocator::trim();
    let stopped = format!("the exact replay stopped after {}: {why}", watch.progress());
    // The exact replay takes at least what the watch saw (E9a, Fix J): the
    // route's modelled total with those seconds limits the retry.
    let seen = watch.seen_secs();
    let retry_limit = forced_total(priced.exact_build, Some(seen), priced.downstream.unwrap_or(0.0));
    let again = priced.estimate.filter(|&estimate| mode == Mode::Auto && estimate <= retry_limit);
    (cx.stage)(format!(
        "envelope: {stopped}; {}",
        match again {
            Some(estimate) => format!(
                "the F_p reconstruction (estimated at {estimate:.0} s or more) is tried again, up to {retry_limit:.0} s (the exact route at {seen:.0} s of replay or more and its downstream replays)"
            ),
            None => match priced.estimate {
                Some(estimate) if mode == Mode::Auto => format!(
                    "the F_p reconstruction's estimate of {estimate:.0} s or more exceeds {retry_limit:.0} s (the exact route at {seen:.0} s of replay or more and its downstream replays, at most {ABSURD_SECS:.0} s), so the box declines"
                ),
                _ => "the box declines".to_string(),
            },
        }
    ))?;
    if again.is_some() {
        let (mut too_large, mut priced_again) = (None, None);
        let reason = match reconstruct(
            cx,
            state,
            formation,
            structural,
            targets,
            memory_budget,
            collect_guards,
            mode,
            Some(seen),
            &mut too_large,
            &mut priced_again,
        )? {
            Attempt::Rules(replayed) => return Ok(Ok(replayed)),
            Attempt::Declined(reason) => {
                over_price = false;
                reason
            }
            Attempt::OverPrice(reason) => {
                over_price = true;
                reason
            }
            Attempt::Skipped => "a small box".to_string(),
        };
        (cx.stage)(format!("envelope: target rules by F_p reconstruction declined again: {reason}; the box declines"))?;
        declined = Some(reason);
    }
    // Stopped by its watch: on its price where the reconstruction declined
    // on its own price too (tried again or not); a reconstruction declined
    // at a coincidence of the modular point says nothing of another box.
    let priced_decline = over_price;
    Ok(Err(Declined {
        reason: match declined {
            Some(reason) => format!("{stopped}, and the F_p reconstruction declined ({reason})"),
            None => stopped,
        },
        priced: priced_decline,
        weighed_work: Some(priced.weighed_work),
    }))
}

/// Where the time went, for the stage line.
#[derive(Default)]
struct Timing {
    passes: usize,
    points: usize,
    pass_secs: f64,
    form_secs: f64,
    expand_secs: f64,
    reconstruct_secs: f64,
    /// The CPU and wall seconds of the passes that ran alone (E9a, Fix B):
    /// the cores one pass keeps busy ([`Timing::measured_cores`]).
    solo_cpu: f64,
    solo_wall: f64,
}

impl Timing {
    fn add(&mut self, pass: &Pass) {
        self.passes += 1;
        self.pass_secs += pass.form_secs + pass.expand_secs;
        self.form_secs += pass.form_secs;
        self.expand_secs += pass.expand_secs;
    }

    /// The cores the passes that ran alone kept busy (E9a, Fix B): their
    /// threads' CPU seconds over their wall seconds, once those reach
    /// [`MEASURED_PROBE_FLOOR`]; in the tests only cores they inject
    /// ([`TEST_PASS_CORES`]).
    fn measured_cores(&self) -> Option<f64> {
        #[cfg(test)]
        return TEST_PASS_CORES.with(std::cell::Cell::get);
        #[cfg(not(test))]
        solo_cores(self.solo_cpu, self.solo_wall)
    }
}

/// The cores of passes that ran alone for `cpu` CPU seconds over `wall`
/// wall seconds ([`Timing::measured_cores`]), once `wall` reaches
/// [`MEASURED_PROBE_FLOOR`].
fn solo_cores(cpu: f64, wall: f64) -> Option<f64> {
    (wall >= MEASURED_PROBE_FLOOR && cpu > 0.0 && cpu.is_finite()).then(|| cpu / wall)
}

/// The memory of a reconstruction: `base` (the process at its start, the
/// buffers and the workers' accumulators) and the current grid's samples,
/// admitted through the governor as the grid grows, within `room`.
struct Held<'a> {
    govern: Govern<'a>,
    base: usize,
    room: usize,
    grid: usize,
    reservations: Vec<Option<crate::governor::Reservation>>,
    /// The spare pass buffers (E7.6, [`Held::spares`]): kept across primes.
    spare: usize,
    spare_reservations: Vec<Option<crate::governor::Reservation>>,
}

impl<'a> Held<'a> {
    fn new(govern: Govern<'a>, base: usize, room: usize) -> Self {
        Held {
            govern,
            base,
            room,
            grid: 0,
            reservations: Vec::new(),
            spare: 0,
            spare_reservations: Vec::new(),
        }
    }

    /// Up to `wanted - 1` spare buffers in `buffers`, shaped as its own (E7.6:
    /// [`Sampler::passes`]), as many as [`SPARE_SHARE`] of the memory left
    /// beside the base and the samples holds, admitted through the governor
    /// and kept to the reconstruction's end; returns the passes `buffers`
    /// takes at once (one more than the spares).
    fn spares(&mut self, buffers: &mut Buffers, wanted: usize) -> Result<usize> {
        let each = (buffers.values.len() + buffers.out.len()) * std::mem::size_of::<Lane>();
        let left = self.room.saturating_sub(self.base + self.grid) as f64 * SPARE_SHARE;
        let spares = wanted.saturating_sub(1).min((left / each.max(1) as f64) as usize);
        if spares == 0 {
            return Ok(1);
        }
        let bytes = spares * each;
        if bytes > self.spare {
            self.spare_reservations.push((self.govern)(bytes - self.spare)?);
            self.spare = bytes;
        }
        buffers.spares.resize_with(spares, Default::default);
        for (values, out) in &mut buffers.spares {
            values.resize(buffers.values.len(), [0; LANES]);
            out.resize(buffers.out.len(), [0; LANES]);
        }
        Ok(spares + 1)
    }

    fn admit(&mut self, bytes: usize) -> Result<std::result::Result<(), String>> {
        if self.base + self.spare + self.grid + bytes > self.room || fault(Fault::Held) {
            return Ok(Err(format!(
                "its samples would take {:.1} GB, beyond the memory ceiling",
                gb((self.grid + bytes) as f64)
            )));
        }
        self.reservations.push((self.govern)(bytes)?);
        self.grid += bytes;
        Ok(Ok(()))
    }

    /// The grid went.
    fn release(&mut self) {
        self.reservations.clear();
        self.grid = 0;
    }
}

/// The wall-clock bound of a taken reconstruction (`auto`): a safety net
/// for an estimate the probe got badly wrong, checked before every pass
/// (Review E2b L2). None without a bound (`force`).
struct Budget {
    started: Instant,
    secs: Option<f64>,
}

impl Budget {
    fn over(&self) -> Option<String> {
        let secs = self.secs?;
        let elapsed = self.started.elapsed().as_secs_f64();
        (elapsed > secs).then(|| format!("over its time budget of {secs:.0} s after {elapsed:.0} s"))
    }
}

/// Sample `keys` of `grid` modulo `pd`, eight points per pass and up to
/// [`pass_width`] passes at once (E7.6, [`Sampler::passes`]; the batch's
/// wall time is split over its passes in proportion to their own, so that
/// `timing` holds the wall time the passes took), expanding `expand`
/// (`lenient`: see [`Sampler::pass`]); `Err` when the modular structure is
/// not generic, the samples would not fit, or the time budget is spent.
#[allow(clippy::too_many_arguments)]
fn sample<const N: usize>(
    sampler: &Sampler<'_, N>,
    pd: &PrimeData,
    buffers: &mut Buffers,
    grid: &mut Grid,
    keys: &[[u16; 2]],
    expand: Option<&[bool]>,
    needed: Option<&[bool]>,
    lenient: bool,
    held: &mut Held<'_>,
    timing: &mut Timing,
    budget: &Budget,
) -> Result<std::result::Result<(), String>> {
    let chunks: Vec<&[[u16; 2]]> = keys.chunks(LANES).collect();
    let parallelism = pass_parallelism(sampler.parallelism(), timing.measured_cores());
    let width = held.spares(buffers, pass_width(sampler.workers, chunks.len(), parallelism))?;
    for batch in chunks.chunks(width) {
        if let Some(reason) = budget.over() {
            return Ok(Err(reason));
        }
        let points: usize = batch.iter().map(|chunk| chunk.len()).sum();
        if let Err(reason) = held.admit(points * Grid::point_bytes(sampler.support.slots()))? {
            return Ok(Err(reason));
        }
        let points: Vec<Vec<[u64; 2]>> = batch.iter().map(|chunk| chunk.iter().map(|&k| grid.point(k)).collect()).collect();
        let started = Instant::now();
        let passes = sampler.passes(pd, buffers, &points, expand, needed, lenient)?;
        let wall = started.elapsed().as_secs_f64();
        if let [pass] = passes.as_slice() {
            timing.solo_cpu += pass.cpu_secs;
            timing.solo_wall += wall;
        }
        let summed: f64 = passes.iter().map(|pass| pass.form_secs + pass.expand_secs).sum();
        let scale = if passes.len() > 1 && summed > 0.0 { wall / summed } else { 1.0 };
        for (chunk, mut pass) in batch.iter().zip(passes) {
            (pass.form_secs, pass.expand_secs) = (pass.form_secs * scale, pass.expand_secs * scale);
            #[cfg(test)]
            {
                if let Some((form, expand)) = TEST_PASS_SECS.with(std::cell::Cell::get) {
                    (pass.form_secs, pass.expand_secs) = (form, expand);
                }
                digest(&pass.lanes);
            }
            timing.points += chunk.len();
            timing.add(&pass);
            if let Some(reason) = pass.nongeneric {
                return Ok(Err(reason.into()));
            }
            for (&key, lane) in chunk.iter().zip(pass.lanes) {
                #[cfg(test)]
                SAMPLED.with(|s| s.borrow_mut().insert((pd.z.q, grid.point(key)), lane.clone()));
                match lane {
                    Some(values) => {
                        grid.samples.insert(key, values);
                    }
                    None => {
                        grid.failed.insert(key);
                    }
                }
            }
        }
    }
    Ok(Ok(()))
}

/// Points of the outer and inner parameter a prime's grid gets for Thiele
/// lengths (points) `outer` and `inner`: a margin for special values.
fn grid_size(outer: usize, inner: usize, univariate: bool) -> (usize, usize) {
    (outer + 2, if univariate { 1 } else { inner + 1 })
}

/// What one prime's grid gave ([`fill`]).
enum Filled {
    /// The image of every open slot, in their order.
    Images(Vec<Image>),
    /// More of its points failed than were sampled: an unlucky prime.
    Unlucky,
}

/// The images of one prime by how they were reconstructed ([`fill`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Planned {
    /// Numerators fitted to a lifted denominator ([`Plan::Known`]).
    known: usize,
    /// Numerators fitted to the product of the denominator's parts in one
    /// parameter alone ([`Plan::Separated`]).
    separated: usize,
    /// By Thiele: planned so, or after a fit did not apply.
    thiele: usize,
    fallback: usize,
}

/// Samples the given keys of a grid ([`fill`]), expanding the targets of the
/// slots `only` (every open slot's when none).
type SampleKeys<'a> = dyn FnMut(&mut Grid, &[[u16; 2]], Option<&[usize]>) -> Result<std::result::Result<(), String>> + 'a;

/// Fill one prime's grid until every `open` slot has an image by its plan
/// (`plans`, by position in `open`; a fit that does not apply becomes
/// Thiele there). First the numerator fits ([`Plan::Known`],
/// [`Plan::Separated`]): sample the points of the grid's lines and corner
/// they take, every open slot's target expanded; reconstruct; lengthen the
/// lines or widen the corner on a need. Then Thiele for the others
/// ([`reconstruct_slot`]) on every point of the grid, of at least the
/// largest of their Thiele lengths `thiele` ([`grid_size`]), the points the
/// fits did not take expanding only their targets: grow the inner parameter
/// by two values or the outer one by an eighth (at least two) on a need. Up
/// to [`MAX_GRID`] points and [`MAX_THIELE`] + 8 values in either parameter.
#[allow(clippy::too_many_arguments)]
fn fill(
    grid: &mut Grid,
    open: &[usize],
    plans: &mut [Plan],
    thiele: &[(usize, usize)],
    univariate: bool,
    outer: usize,
    draw: &mut Draw,
    workers: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
    reconstruct_secs: &mut f64,
    planned: &mut Planned,
    sample: &mut SampleKeys<'_>,
) -> Result<std::result::Result<Filled, String>> {
    // One parameter is the outer one: the grid's second holds one unused
    // value.
    debug_assert!(!univariate || outer == 0, "a single parameter is the outer one");
    let too_large = |grid: &Grid| {
        (grid.size() > MAX_GRID || grid.values.iter().any(|v| v.len() > MAX_THIELE + 8)).then(|| {
            format!(
                "a grid of {} x {} points modulo {} does not reconstruct every function",
                grid.values[0].len(),
                grid.values[1].len(),
                grid.z.q
            )
        })
    };
    let mut images: Vec<Option<Image>> = vec![None; open.len()];
    // ---- The numerator fits.
    let mut pending: Vec<usize> = (0..open.len()).filter(|&k| plans[k] != Plan::Thiele).collect();
    let mixed = fault(Fault::Mixed);
    if !pending.is_empty() {
        grid.full = false;
        loop {
            check()?;
            let corner = grid.corner;
            grid.grow(0, corner[0], draw);
            if !univariate {
                let lines = grid.lines;
                grid.grow(1, corner[1], draw);
                for p in 0..2 {
                    if lines[p] > 0 {
                        grid.grow(p, lines[p], draw);
                        grid.grow(1 - p, 2, draw);
                    }
                }
            }
            if let Some(reason) = too_large(grid) {
                return Ok(Err(reason));
            }
            let keys = grid.missing();
            if let Err(reason) = sample(grid, &keys, None)? {
                return Ok(Err(reason));
            }
            if grid.failed.len() > grid.samples.len() {
                return Ok(Ok(Filled::Unlucky));
            }
            let t = Instant::now();
            let filled: &Grid = grid;
            let plans_now: &[Plan] = plans;
            let results = par_map(workers, pending.len(), check, &|k| {
                let k = pending[k];
                reconstruct_planned(filled, open[k], univariate, outer, &plans_now[k], mixed)
            })?;
            *reconstruct_secs += t.elapsed().as_secs_f64();
            let mut next = Vec::new();
            for (&k, result) in pending.iter().zip(results) {
                match result {
                    Ok(image) => {
                        match plans[k] {
                            Plan::Known { .. } => planned.known += 1,
                            _ => planned.separated += 1,
                        }
                        images[k] = Some(image);
                    }
                    Err(Need::Lines(lines)) => {
                        grid.lines = [grid.lines[0].max(lines[0]), grid.lines[1].max(lines[1])];
                        next.push(k);
                    }
                    Err(Need::Corner(corner)) => {
                        grid.corner = [grid.corner[0].max(corner[0]), grid.corner[1].max(corner[1])];
                        next.push(k);
                    }
                    Err(Need::Thiele | Need::Outer | Need::Inner) => {
                        plans[k] = Plan::Thiele;
                        planned.fallback += 1;
                    }
                }
            }
            if next.is_empty() {
                break;
            }
            pending = next;
        }
    }
    // ---- Thiele for the others.
    let thieles: Vec<usize> = (0..open.len()).filter(|&k| images[k].is_none()).collect();
    if !thieles.is_empty() {
        grid.full = true;
        let (o, i) = thieles.iter().fold((0, 0), |(o, i), &k| (o.max(thiele[k].0), i.max(thiele[k].1)));
        let (o, i) = grid_size(o, i, univariate);
        grid.grow(outer, o, draw);
        if !univariate {
            grid.grow(1 - outer, i, draw);
        }
        let slots: Vec<usize> = thieles.iter().map(|&k| open[k]).collect();
        let only = (thieles.len() < open.len()).then_some(slots.as_slice());
        loop {
            check()?;
            if let Some(reason) = too_large(grid) {
                return Ok(Err(reason));
            }
            let keys = grid.missing();
            if let Err(reason) = sample(grid, &keys, only)? {
                return Ok(Err(reason));
            }
            if grid.failed.len() > grid.samples.len() {
                return Ok(Ok(Filled::Unlucky));
            }
            let t = Instant::now();
            let filled: &Grid = grid;
            let results = par_map(workers, slots.len(), check, &|k| reconstruct_slot(filled, slots[k], univariate, outer))?;
            *reconstruct_secs += t.elapsed().as_secs_f64();
            let need_outer = results.contains(&Err(Need::Outer));
            let need_inner = results.contains(&Err(Need::Inner));
            if !need_outer && !need_inner {
                for (&k, image) in thieles.iter().zip(results) {
                    images[k] = Some(image.expect("no slot needs more points"));
                }
                planned.thiele += thieles.len();
                break;
            }
            if need_inner {
                let n = grid.values[1 - outer].len();
                grid.grow(1 - outer, n + 2, draw);
            }
            if need_outer {
                let n = grid.values[outer].len();
                grid.grow(outer, n + (n / 8).max(2), draw);
            }
        }
    }
    Ok(Ok(Filled::Images(images.into_iter().map(|image| image.expect("every slot has an image")).collect())))
}

/// A program's data modulo `q`, or none when `q` divides a route row's
/// denominator (or, a test fault, `q` is the second sampling prime).
fn prime_data<const N: usize>(
    sources: &SourceSystem<N>,
    indices: &[usize; N],
    positions: &[usize],
    program: &Program,
    q: u64,
) -> Option<PrimeData> {
    if fault(Fault::RoutePrime) && sampling_primes().nth(1) == Some(q) {
        return None;
    }
    PrimeData::new(sources, indices, positions, program, q)
}

/// Every lifted coefficient at the box's modular point (modulo [`P`])
/// against the modular elimination's own expansion of its target
/// (`IncrementalEnvelope::expand`, the leaves of the envelope), bit for bit:
/// a check independent of the compiled replay the lifts were sampled from
/// and verified against (Review E2b H1). A nonzero lift must be onto a leaf
/// that expansion reaches, and the expansion may reach no leaf outside the
/// support. Returns the values compared; `perturb` (a test fault) changes
/// one modular value. `expand` is the modular expansion of a target column
/// onto its leaves (an `IncrementalEnvelope`'s, over `unknowns` columns) and
/// `name` a column's integral, for the reasons. Each thread reuses one
/// accumulator (Review E2b-r2 L5).
#[allow(clippy::too_many_arguments)]
fn check_modular(
    unknowns: usize,
    expand: &(dyn Fn(&mut Accumulator, u32) -> Vec<(u32, u64)> + Sync),
    name: &(dyn Fn(u32) -> String + Sync),
    support: &Support,
    lifted: &[Lifted],
    point: [u64; 2],
    workers: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
    perturb: bool,
) -> Result<std::result::Result<usize, String>> {
    let z = Zp { q: P };
    let n = support.targets.len();
    let per = n.div_ceil(workers.max(1) * 4).max(1);
    let accumulators = Accumulators::new(unknowns);
    let compare = |acc: &mut Accumulator, chunk: usize| -> std::result::Result<usize, String> {
        let mut compared = 0usize;
        for t in chunk * per..((chunk + 1) * per).min(n) {
            let target = support.targets[t];
            let mut modular: HashMap<u32, u64> = expand(acc, target).into_iter().collect();
            if perturb && t == 0 {
                for v in modular.values_mut() {
                    *v = z.add(*v, 1);
                }
            }
            let key = name(target);
            let range = support.start[t]..support.start[t + 1];
            for ((s, &leaf), l) in range.clone().zip(&support.leaves[range.clone()]).zip(&lifted[range]) {
                let want = modular.remove(&leaf);
                let Some(got) = l.eval(z, &point) else {
                    return Err(format!(
                        "the denominator of function {s} (target {key}, leaf {}) vanishes at the modular point",
                        name(leaf)
                    ));
                };
                if got != want.unwrap_or(0) {
                    return Err(format!(
                        "function {s} (target {key}, leaf {}) differs from the modular elimination at its point",
                        name(leaf)
                    ));
                }
                if want.is_none() && !l.is_zero() {
                    return Err(format!(
                        "function {s} is a nonzero term of {key} onto {}, which the modular elimination does not reach",
                        name(leaf)
                    ));
                }
                compared += 1;
            }
            if let Some((&leaf, _)) = modular.iter().find(|(_, v)| **v != 0) {
                return Err(format!("{key} reaches {} at the modular point, outside its support", name(leaf)));
            }
        }
        Ok(compared)
    };
    let results = par_map(workers, n.div_ceil(per), check, &|chunk| {
        // Every expansion runs to its end before any comparison, which
        // leaves the accumulator clean for the next chunk.
        let mut acc = accumulators.take();
        let result = compare(&mut acc, chunk);
        accumulators.put(acc);
        result
    })?;
    let mut total = 0;
    for result in results {
        match result {
            Ok(compared) => total += compared,
            Err(reason) => return Ok(Err(reason)),
        }
    }
    Ok(Ok(total))
}

/// Rules by target column: the row (its lead first) and its guards.
type Pivots = BTreeMap<u32, (Vec<(u32, Coefficient)>, Vec<u32>)>;

/// The pivots, rule terms and zero coefficients of `support`'s targets
/// from their `coefficients` (by slot, none where zero): each target's row
/// `target - sum c leaf`, its lead first (a target without a nonzero
/// coefficient is `target = 0`), with the guards of its coefficients'
/// denominators. `Err` names the first term that does not descend
/// (`descends(target, leaf)`).
fn rules_of(
    support: &Support,
    coefficients: &[Option<Coefficient>],
    one: &Coefficient,
    guards_of: &HashMap<&CoefficientPolynomial, Vec<u32>>,
    descends: &dyn Fn(u32, u32) -> std::result::Result<(), String>,
) -> std::result::Result<(Pivots, usize, usize), String> {
    let mut pivots = BTreeMap::new();
    let (mut terms, mut zero) = (0usize, 0usize);
    for (t, &target) in support.targets.iter().enumerate() {
        let mut row = vec![(target, one.clone())];
        let mut ids = Vec::new();
        let range = support.start[t]..support.start[t + 1];
        for (c, &leaf) in coefficients[range.clone()].iter().zip(&support.leaves[range]) {
            let Some(c) = c else {
                zero += 1;
                continue;
            };
            descends(target, leaf)?;
            if let Some(g) = guards_of.get(&c.denominator) {
                ids.extend_from_slice(g);
            }
            row.push((leaf, -c.clone()));
        }
        ids.sort_unstable();
        ids.dedup();
        terms += row.len() - 1;
        pivots.insert(target, (row, ids));
    }
    Ok((pivots, terms, zero))
}

/// Reconstruct the targets' rules of a final box (module notes), or say why
/// not; `too_large` says how large the exact replay would be when it would
/// not fit in memory, and `priced` what the exact replay was priced at, once
/// it is ([`Priced`], with the estimate where that declined). `over` says
/// why the exact replay was stopped, when it was: the limit is then
/// [`FORCED_SECS`] ([`Cost::over`]).
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn reconstruct<const N: usize>(
    cx: &Context<'_, N>,
    state: &IncrementalEnvelope<N>,
    formation: &BTreeMap<u32, Vec<u32>>,
    structural: &[bool],
    targets: &[[i16; N]],
    memory_budget: usize,
    collect_guards: bool,
    mode: Mode,
    over: Option<f64>,
    too_large: &mut Option<String>,
    priced: &mut Option<Priced>,
) -> Result<Attempt> {
    let started = Instant::now();
    let length = |lead: u32| state.table.get(lead).map_or(0, |(c, _)| c.len());
    let mut structural_pivots = 0usize;
    let mut structural_terms = 0usize;
    for (c, &s) in structural.iter().enumerate() {
        if s && state.table.has(c as u32) {
            structural_pivots += 1;
            structural_terms += length(c as u32).saturating_sub(1);
        }
    }
    let work: u64 = formation
        .iter()
        .map(|(lead, used)| used.iter().map(|&u| length(u) as u64).sum::<u64>() + length(*lead) as u64)
        .sum();
    let depths = formation_depths(state, formation);
    if mode == Mode::Auto && small_box(structural_pivots, work, depths) {
        return Ok(Attempt::Skipped);
    }
    // ---- The cheap declines, before anything is built (Review E2b M3).
    // Memory: the pivots' values and the program's maps, one accumulator
    // per worker; the slots' buffers once the support is known.
    let ceiling = memory_ceiling(memory_budget);
    let unknowns = state.unknowns();
    let cols: usize = formation.keys().map(|&lead| length(lead)).sum();
    let source_terms: usize = formation
        .keys()
        .map(|&lead| match state.origin[lead as usize] {
            (_, ROUTE) => 0,
            (_, template) => cx.rows.templates[usize::from(template)].len(),
        })
        .sum();
    let fixed = cols * (std::mem::size_of::<Lane>() + 4) + source_terms * 8;
    let per_worker = LaneAcc::bytes(unknowns);
    let room = (0.9 * ceiling as f64) as usize;
    let fit = fit_workers(cx);
    let available = available_threads(fit);
    let mut cost = Cost::new(
        fit,
        structural_workers(fit, fixed, per_worker, room),
        available,
        work,
        depths,
        structural_terms,
        state.structural_bytes(),
        ceiling,
    );
    cost.over = over;
    cost.contended(cpu_free_threads(fit));
    *priced = Some(Priced {
        exact_secs: cost.exact_latency,
        exact_bytes: structural_terms as f64 * EXACT_BYTES_PER_TERM,
        room: (EXACT_MEMORY_SHARE * ceiling as f64 - rss_bytes() as f64).max(0.0),
        work,
        terms: structural_terms,
        rows: formation.len(),
        estimate: None,
        exact_build: cost.exact_build,
        downstream: None,
        weighed_work: work as f64 * cost.depth_factor,
    });
    let declined_at = |priced: &mut Option<Priced>, estimate: f64| {
        if let Some(priced) = priced {
            priced.estimate = Some(estimate);
        }
    };
    if cost.memory_forced {
        *too_large = Some(format!(
            "an estimated {:.1} GB against a {:.1} GB ceiling",
            gb(cost.exact_bytes),
            gb(ceiling as f64)
        ));
    }
    let exact = ExactRows::new(cx.sources, &state.parameters);
    let n_params = exact.positions.len();
    if n_params == 0 || n_params > 2 {
        return Ok(Attempt::Declined(format!("{n_params} parameters (one or two are reconstructed)")));
    }
    let univariate = n_params == 1;
    let pre = Support::targets_of(state, formation, targets);
    if pre.targets.is_empty() {
        return Ok(Attempt::Declined("no target has a pivot".into()));
    }
    let names: Vec<String> = exact
        .positions
        .iter()
        .map(|&v| format!("{}", cx.sources.coefficient_variables()[v]))
        .collect();
    // The workers admitted beside the process's resident memory: a runtime
    // safety net, at most the structural workers the passes are priced at.
    let rss = rss_bytes();
    let mut workers = fit.max(1);
    while workers > 1 && rss + fixed + workers * per_worker > room {
        workers -= 1;
    }
    if rss + fixed + workers * per_worker > room {
        return Ok(Attempt::OverPrice(format!(
            "its {:.1} GB would exceed the memory ceiling of {:.1} GB",
            gb((fixed + per_worker) as f64),
            gb(ceiling as f64)
        )));
    }
    // ---- The compiled formation and its exact route rows.
    (cx.check)()?;
    let mut program = match Program::new(cx, state, formation, structural) {
        Ok(program) => program,
        Err(reason) => return Ok(Attempt::Declined(reason)),
    };
    if let Err(reason) = program.routes(cx, state, &exact, workers)? {
        return Ok(Attempt::Declined(reason));
    }
    let program = program;
    debug_assert_eq!(depths, program.levels.len(), "the priced depths are the program's");
    let _admitted = (cx.govern)(fixed + workers * per_worker)?;
    let helpers = AtomicUsize::new(0);
    let mut timing = Timing::default();
    let indices = cx.rows.indices;
    let mut primes = sampling_primes();
    let mut draw = Draw(0x5eed_a1f2_9b3c_4d5e);
    let mut skipped_primes = 0usize;
    // The first prime: lucky for its routes.
    let mut first = None;
    for _ in 0..MAX_PRIMES {
        let q = primes.next().expect("primes below 2^62");
        if let Some(pd) = prime_data(cx.sources, &indices, &exact.positions, &program, q) {
            first = Some((q, pd));
            break;
        }
        skipped_primes += 1;
    }
    let Some((q1, pd1)) = first else {
        return Ok(Attempt::Declined("every sampling prime divides a route denominator".into()));
    };
    // ---- The probe's targets: at most PROBE_TARGETS, evenly spread. A
    // pass's expansion grows with the targets (1,135 of them on D2603), so the
    // probe discovers and expands only these. Its passes still form every
    // pivot: a depth's wall time follows its heaviest rows, which the probe's
    // targets need as well (forming only their pivots on D2603 saved nothing),
    // and a full pass is priced from them.
    let n_targets = pre.targets.len();
    let limit = probe_target_limit().max(1);
    let probe_targets: Vec<usize> = if n_targets <= limit {
        (0..n_targets).collect()
    } else {
        (0..limit).map(|i| i * n_targets / limit).collect()
    };
    let partial = probe_targets.len() < n_targets;
    let probe_pre = pre.subset(&probe_targets);
    let probe_needed = partial.then(|| program.needed(probe_pre.targets.iter().copied()));
    // ---- The support: the leaves each target reaches with a nonzero value
    // at eight random points, the probe's targets first (the others once the
    // probe takes the reconstruction).
    (cx.check)()?;
    let discovery_started = Instant::now();
    let mut values = vec![[0; LANES]; program.cols.len()];
    let points: Vec<[u64; 2]> = (0..LANES)
        .map(|_| {
            let mut point = [0u64; 2];
            for x in point.iter_mut().take(n_params) {
                *x = draw.fresh(q1, &[]);
            }
            point
        })
        .collect();
    let discovering = Sampler {
        program: &program,
        support: &probe_pre,
        seeds: &state.seeds,
        unknowns,
        workers,
        n_params,
        check: cx.check,
        accs: Mutex::new(Vec::new()),
        helpers: &helpers,
    };
    let found = match discovering.discover(&pd1, &mut values, &points, probe_needed.as_deref())? {
        Ok(found) => found,
        Err(reason) => return Ok(Attempt::Declined(format!("discovery: {reason}"))),
    };
    let accs = discovering.accs.into_inner().unwrap_or_else(|p| p.into_inner());
    // A missed leaf (tests): from the support the primes sample; with
    // `SupportLate` only the verification flags the target that reaches it.
    let lenient = fault(Fault::SupportLate);
    let miss_leaf = fault(Fault::Support) || lenient;
    let miss = |found: &mut Vec<Vec<u32>>| {
        if miss_leaf && let Some(leaves) = found.iter_mut().find(|l| !l.is_empty()) {
            leaves.remove(0);
        }
    };
    let Discovered {
        leaves: mut found,
        work: probe_work,
    } = found;
    if !partial {
        miss(&mut found);
    }
    if fault(Fault::Zero) {
        found.iter_mut().for_each(Vec::clear);
    }
    let probe_support = Support::with_leaves(probe_pre.targets, found);
    let probe_slots = probe_support.slots();
    if probe_slots == 0 {
        return Ok(Attempt::Declined(format!(
            "every {}target is zero at the discovery points",
            if partial { "probed " } else { "" }
        )));
    }
    let discovery_secs = discovery_started.elapsed().as_secs_f64();
    // ---- The structural estimates (Review E2b M1): a full pass forms
    // every pivot and expands every target (the probe's targets' expansion
    // work scaled to all); the exact replay's limit counts its downstream
    // replays onto the probe's leaves. The probe's measured passes price
    // the reconstruction's once there are enough of them ([`PassPrice`]).
    let expand_scale = n_targets as f64 / probe_targets.len().max(1) as f64;
    let expand_entries = probe_work.iter().sum::<u64>() as f64 * expand_scale;
    let model_price = cost.pass_price(program.work as f64, expand_entries, program.levels.len());
    let pass_secs = model_price.of(1.0);
    let slots_estimate = probe_slots as f64 * expand_scale;
    let leaves = probe_support.distinct;
    let downstream = cost.downstream(leaves, slots_estimate);
    let limit_secs = cost.limit(leaves, slots_estimate);
    if let Some(priced) = priced.as_mut() {
        priced.downstream = Some(downstream);
    }
    // The slots' pass buffer and the probe's fractions.
    let extra = probe_slots * std::mem::size_of::<Lane>() + probe_slots.min(PROBE_SLOTS) * 2 * 64 * 16;
    if rss + fixed + workers * per_worker + extra > room {
        return Ok(Attempt::OverPrice(format!(
            "its {probe_slots} functions would exceed the memory ceiling of {:.1} GB",
            gb(ceiling as f64)
        )));
    }
    let _admitted_slots = (cx.govern)(extra)?;
    let mut held = Held::new(cx.govern, rss + fixed + workers * per_worker + extra, room);
    (cx.stage)(format!(
        "envelope: reconstructing target rules over F_p: {n_targets} targets{} onto {leaves} leaves ({probe_slots} target-leaf functions nonzero at 8 points, {discovery_secs:.1} s) in {n_params} parameters ({}); formation {} rows over {} depths, {} work, a pass {expand_entries:.0} expansion entries besides, estimated {pass_secs:.2} s; the exact replay would form {structural_pivots} structural pivots ({structural_terms} terms), estimated {:.0} s{} and {downstream:.0} s of downstream replays, {:.1} GB of a {:.1} GB ceiling{}; {workers} workers, {}",
        if partial { format!(", the probe's {} of them", probe_targets.len()) } else { String::new() },
        names.join(", "),
        program.leads.len(),
        program.levels.len(),
        program.work,
        cost.exact_build,
        cost.depth_note(),
        gb(cost.exact_bytes),
        gb(ceiling as f64),
        if cost.memory_forced { " (it would not fit)" } else { "" },
        cost.threads_note(),
    ))?;
    let prober = Sampler {
        program: &program,
        support: &probe_support,
        seeds: &state.seeds,
        unknowns,
        workers,
        n_params,
        check: cx.check,
        accs: Mutex::new(accs),
        helpers: &helpers,
    };
    let mut buffers = Buffers::new(values, probe_slots);
    // ---- The probe, over the probe's targets: in each parameter the lines
    // through the grid's first two values of the other (one line for a
    // single parameter, or with the numerator fits off). Their Thiele
    // lengths, the numerators' degrees on them, and for two parameters the
    // parts of each function's denominator in one parameter alone
    // ([`Slices`]); the lines become the first prime's ([`Plan::Separated`]).
    let probe: Vec<usize> = if probe_slots <= PROBE_SLOTS {
        (0..probe_slots).collect()
    } else {
        (0..PROBE_SLOTS).map(|i| i * probe_slots / PROBE_SLOTS).collect()
    };
    let fits = !thiele_only();
    let per = if univariate || !fits { 1 } else { 2 };
    let mut grid = Grid::new(q1, univariate);
    let mut lines: Vec<Vec<Vec<Thiele>>> =
        (0..n_params).map(|_| (0..per).map(|_| vec![Thiele::default(); probe.len()]).collect()).collect();
    let mut converged = vec![vec![false; per]; n_params];
    let mut lengths = [0usize, if univariate { 1 } else { 0 }];
    // By line: the next index it asks for, and the points it has taken.
    let mut asked = [[0usize; 2]; 2];
    let mut pushed = [[0usize; 2]; 2];
    let key_of = |p: usize, l: usize, k: usize| {
        let mut key = [0u16; 2];
        key[p] = k as u16;
        key[1 - p] = l as u16;
        key
    };
    // The points and seconds of a reconstruction, its passes at `price`
    // (those expanding only the targets with a function left to Thiele at
    // that share of the expansion).
    let estimate = |probed: &Probed, price: &PassPrice| -> (usize, f64) {
        let points = points_for(probed, univariate);
        (points.0 + points.1, price.reconstruction(points))
    };
    let unbounded = Budget {
        started,
        secs: None,
    };
    let mut probe_passes = 0usize;
    // The probe's batches (E7.6): one pass, then twice as many each time up
    // to its width ([`PROBE_WIDTH`]), at once ([`sample`]).
    // E9a (Fix B): the width from the cores its passes alone measured
    // ([`pass_parallelism`]) once the first batch has run.
    let mut probe_batches = 0usize;
    let probe_started = Instant::now();
    while !converged.iter().flatten().all(|&c| c) {
        (cx.check)()?;
        let probe_width = pass_width(workers, PROBE_WIDTH, pass_parallelism(prober.parallelism(), timing.measured_cores()));
        let wide = LANES * probe_width.min(1 << probe_batches.min(usize::BITS as usize - 1));
        let mut keys: Vec<[u16; 2]> = Vec::new();
        loop {
            let before = keys.len();
            for p in 0..n_params {
                for l in 0..per {
                    if converged[p][l] || keys.len() >= wide {
                        continue;
                    }
                    // The line's next point not sampled yet (its first two
                    // are another line's).
                    let mut k = asked[p][l];
                    loop {
                        let key = key_of(p, l, k);
                        if !(grid.samples.contains_key(&key) || grid.failed.contains(&key) || keys.contains(&key)) {
                            break;
                        }
                        k += 1;
                    }
                    grid.grow(p, k + 1, &mut draw);
                    if !univariate {
                        grid.grow(1 - p, l + 1, &mut draw);
                    }
                    keys.push(key_of(p, l, k));
                    asked[p][l] = k + 1;
                }
            }
            if keys.len() == before || keys.len() >= wide {
                break;
            }
        }
        if let Err(reason) = sample(
            &prober, &pd1, &mut buffers, &mut grid, &keys, None, None, lenient, &mut held, &mut timing, &unbounded,
        )? {
            return Ok(Attempt::Declined(reason));
        }
        probe_passes += keys.len().div_ceil(LANES);
        probe_batches += 1;
        if probe_batches == 1 && grid.samples.is_empty() {
            return Ok(Attempt::Declined("the first probe pass failed at every point".into()));
        }
        // Each line takes its points in order as far as they are sampled,
        // the lines on the workers ([`push_lines`]).
        for p in 0..n_params {
            for l in 0..per {
                let mut on_line: Vec<(u64, &[u64])> = Vec::new();
                while pushed[p][l] < asked[p][l] {
                    let key = key_of(p, l, pushed[p][l]);
                    if let Some(values) = grid.samples.get(&key) {
                        on_line.push((grid.values[p][pushed[p][l]], values.as_slice()));
                    } else if !grid.failed.contains(&key) {
                        break;
                    }
                    pushed[p][l] += 1;
                }
                push_lines(&mut lines[p][l], &probe, &on_line, grid.z, workers, cx.check)?;
            }
        }
        for p in 0..n_params {
            for l in 0..per {
                converged[p][l] = lines[p][l].iter().all(Thiele::converged);
            }
            lengths[p] = lines[p].iter().flatten().map(Thiele::points).max().unwrap_or(0);
        }
        if fault(Fault::Degree) || lengths.iter().any(|&l| l > MAX_THIELE) {
            return Ok(Attempt::OverPrice(format!(
                "Thiele lengths {lengths:?} beyond {MAX_THIELE} in {}",
                names.join(", ")
            )));
        }
        // At least: the lines so far, numerators of degree zero, the passes
        // at their measured rate once there are enough of them.
        let (_, bound) = estimate(
            &Probed {
                lengths,
                numerator: [0, 0],
                separated: (!univariate && fits).then_some(([0, 0], 0.0)),
                thiele_only: !fits,
            },
            &if clock_prices() { PassPrice::measured(model_price, &timing, expand_scale) } else { model_price },
        );
        if mode != Mode::Force && bound > limit_secs {
            declined_at(priced, bound);
            return Ok(Attempt::OverPrice(format!(
                "after {probe_passes} probe passes ({:.1} s) its Thiele lengths are at least {lengths:?} in {}, an estimated reconstruction of at least {bound:.0} s beyond its limit of {}",
                probe_started.elapsed().as_secs_f64(),
                names.join(", "),
                cost.limit_reason(leaves, slots_estimate)
            )));
        }
    }
    // The probed functions: their numerators' degrees, and which
    // denominators are the product of their parts in one parameter alone.
    let z1 = grid.z;
    let probe_owners = probe_support.owners();
    let probed = if per == 1 {
        let numerator = par_map(workers, probe.len(), cx.check, &|s| {
            let n = lines[0][0][s].rational(z1).0.len().saturating_sub(1);
            let m = if univariate { 0 } else { lines[1][0][s].rational(z1).0.len().saturating_sub(1) };
            [n, m]
        })?
        .into_iter()
        .fold([0, 0], |a, d| [a[0].max(d[0]), a[1].max(d[1])]);
        Probed {
            lengths,
            numerator,
            separated: None,
            thiele_only: !fits,
        }
    } else {
        let mixed = fault(Fault::Mixed);
        let slices = par_map(workers, probe.len(), cx.check, &|s| {
            let fractions = [0, 1].map(|p| [0, 1].map(|l| lines[p][l][s].rational(z1)));
            let slices = Slices::new(z1, &fractions);
            (slices.separable && !mixed, slices.degrees)
        })?;
        let numerator = slices.iter().fold([0, 0], |a, (_, d)| [a[0].max(d[0]), a[1].max(d[1])]);
        let corner = slices.iter().filter(|s| s.0).fold(None, |a: Option<[usize; 2]>, (_, d)| {
            Some(a.map_or(*d, |a| [a[0].max(d[0]), a[1].max(d[1])]))
        });
        let mut mixed = HashSet::new();
        for (k, (separable, _)) in slices.iter().enumerate() {
            if !separable {
                mixed.insert(probe_owners[probe[k]]);
            }
        }
        Probed {
            lengths,
            numerator,
            separated: corner.map(|c| (c, mixed.len() as f64 / probe_targets.len().max(1) as f64)),
            thiele_only: false,
        }
    };
    let probe_lines = [asked[0][0].max(asked[0][1]), asked[1][0].max(asked[1][1])];
    let price = if clock_prices() { PassPrice::measured(model_price, &timing, expand_scale) } else { model_price };
    let (fr_points, fr_secs) = estimate(&probed, &price);
    let outer = usize::from(!univariate && lengths[1] > lengths[0]);
    let probe_secs = probe_started.elapsed().as_secs_f64();
    let taken = mode == Mode::Force || fr_secs <= limit_secs;
    (cx.stage)(format!(
        "envelope: F_p reconstruction probe: Thiele lengths {} in {} after {probe_passes} passes over {} of {n_targets} targets ({probe_secs:.1} s; measured formation {:.2} s and expansion {:.2} s a pass{}, {}); numerators of degrees {}{}; about {fr_points} points over {} primes, estimated {fr_secs:.0} s against a limit of {}: {}",
        if univariate { format!("{}", lengths[0]) } else { format!("{}/{}", lengths[0], lengths[1]) },
        names.join("/"),
        probe_targets.len(),
        timing.form_secs / probe_passes.max(1) as f64,
        timing.expand_secs / probe_passes.max(1) as f64,
        match timing.measured_cores() {
            Some(cores) => format!(
                ", {cores:.1} cores a pass alone, {} passes at once of {workers} workers",
                pass_width(workers, usize::MAX, pass_parallelism(prober.parallelism(), Some(cores)))
            ),
            None => String::new(),
        },
        price.describe(partial, n_targets),
        if univariate { format!("{}", probed.numerator[0]) } else { format!("{}/{}", probed.numerator[0], probed.numerator[1]) },
        match (fits, probed.separated) {
            (false, _) => ", the numerator fits off".to_string(),
            (true, _) if univariate => String::new(),
            (true, None) => ", no denominator separable".to_string(),
            (true, Some((degrees, share))) => format!(
                ", separable denominators with numerators of degrees {}/{} ({:.0}% of the probed targets with one not separable)",
                degrees[0],
                degrees[1],
                100.0 * share
            ),
        },
        primes_estimate(probed_degrees(lengths, univariate)),
        cost.limit_reason(leaves, slots_estimate),
        match (mode, taken) {
            (Mode::Force, _) => "forced",
            (_, true) => "taken",
            (_, false) => "declined",
        },
    ))?;
    if !taken {
        declined_at(priced, fr_secs);
        return Ok(Attempt::OverPrice(format!(
            "its estimate of {fr_secs:.0} s exceeds its limit of {}",
            cost.limit_reason(leaves, slots_estimate)
        )));
    }
    // A safety net for an estimate the probe got badly wrong.
    let budget = Budget {
        started,
        secs: (mode != Mode::Force).then_some(BUDGET_FACTOR * fr_secs + BUDGET_SLACK_SECS),
    };
    let accs = prober.accs.into_inner().unwrap_or_else(|p| p.into_inner());
    // ---- The other targets' support.
    let (support, _admitted_rest, accs) = if partial {
        // Only the probe's targets were sampled at its points: the others
        // are sampled there once their support is known (below).
        (cx.check)()?;
        let rest_started = Instant::now();
        let mut probed = vec![false; n_targets];
        for &t in &probe_targets {
            probed[t] = true;
        }
        let rest: Vec<usize> = (0..n_targets).filter(|&t| !probed[t]).collect();
        let rest_pre = pre.subset(&rest);
        let rest_needed = program.needed(rest_pre.targets.iter().copied());
        let discovering = Sampler {
            program: &program,
            support: &rest_pre,
            seeds: &state.seeds,
            unknowns,
            workers,
            n_params,
            check: cx.check,
            accs: Mutex::new(accs),
            helpers: &helpers,
        };
        let found_rest = match discovering.discover(&pd1, &mut buffers.values, &points, Some(&rest_needed))? {
            Ok(found) => found.leaves,
            Err(reason) => return Ok(Attempt::Declined(format!("discovery: {reason}"))),
        };
        let mut accs = discovering.accs.into_inner().unwrap_or_else(|p| p.into_inner());
        let (mut from_probe, mut from_rest) = (0..probe_targets.len(), found_rest.into_iter());
        let mut found: Vec<Vec<u32>> = (0..n_targets)
            .map(|t| {
                if probed[t] {
                    probe_support.leaves_of(from_probe.next().expect("a probed target")).to_vec()
                } else {
                    from_rest.next().expect("another target")
                }
            })
            .collect();
        miss(&mut found);
        let support = Support::with_leaves(pre.targets, found);
        let more = support.slots().saturating_sub(probe_slots) * std::mem::size_of::<Lane>();
        if held.base + held.spare + more > room {
            return Ok(Attempt::OverPrice(format!(
                "its {} functions would exceed the memory ceiling of {:.1} GB",
                support.slots(),
                gb(ceiling as f64)
            )));
        }
        let admitted = (cx.govern)(more)?;
        held.base += more;
        buffers.out = vec![[0; LANES]; support.slots()];
        let discovered_secs = rest_started.elapsed().as_secs_f64();
        // The probe's points (E6.2): the probe's targets keep their values
        // there and the others are sampled at them, so that the first prime
        // starts from the probe's lines instead of sampling them again.
        let reuse_started = Instant::now();
        let mut keys: Vec<[u16; 2]> = grid.samples.keys().copied().collect();
        keys.sort_unstable();
        let rest_support = Support::with_leaves(
            rest_pre.targets.clone(),
            rest.iter().map(|&t| support.leaves_of(t).to_vec()).collect(),
        );
        let mut rest_grid = Grid::new(q1, univariate);
        rest_grid.values = grid.values.clone();
        {
            let resampler = Sampler {
                program: &program,
                support: &rest_support,
                seeds: &state.seeds,
                unknowns,
                workers,
                n_params,
                check: cx.check,
                accs: Mutex::new(accs),
                helpers: &helpers,
            };
            let mut rest_buffers = Buffers::new(std::mem::take(&mut buffers.values), rest_support.slots());
            rest_buffers.spares = std::mem::take(&mut buffers.spares);
            let sampled = sample(
                &resampler,
                &pd1,
                &mut rest_buffers,
                &mut rest_grid,
                &keys,
                None,
                Some(&rest_needed),
                lenient,
                &mut held,
                &mut timing,
                &budget,
            )?;
            buffers.values = rest_buffers.values;
            buffers.spares = rest_buffers.spares;
            accs = resampler.accs.into_inner().unwrap_or_else(|p| p.into_inner());
            if let Err(reason) = sampled {
                return Ok(Attempt::Declined(reason));
            }
        }
        // The probe's and the others' values by the support's slots.
        let mut from_probe: Vec<Option<usize>> = vec![None; probe_slots];
        for (pt, &t) in probe_targets.iter().enumerate() {
            let full = support.leaves_of(t);
            for (k, leaf) in probe_support.leaves_of(pt).iter().enumerate() {
                if let Ok(i) = full.binary_search(leaf) {
                    from_probe[probe_support.start[pt] + k] = Some(support.start[t] + i);
                }
            }
        }
        let from_rest: Vec<usize> = rest.iter().flat_map(|&t| support.start[t]..support.start[t + 1]).collect();
        for &key in &keys {
            let probed_values = grid.samples.remove(&key).expect("a probed point");
            match rest_grid.samples.remove(&key) {
                Some(rest_values) => {
                    let mut values = vec![0u64; support.slots()];
                    for (k, v) in probed_values.into_iter().enumerate() {
                        if let Some(s) = from_probe[k] {
                            values[s] = v;
                        }
                    }
                    for (k, v) in rest_values.into_iter().enumerate() {
                        values[from_rest[k]] = v;
                    }
                    grid.samples.insert(key, values);
                }
                None => {
                    grid.failed.insert(key);
                }
            }
        }
        (cx.stage)(format!(
            "envelope: F_p reconstruction support: {n_targets} targets onto {} leaves, {} target-leaf functions nonzero at 8 points ({discovered_secs:.1} s for the other {} targets; sampled at the probe's {} points in {:.1} s)",
            support.distinct,
            support.slots(),
            rest.len(),
            keys.len(),
            reuse_started.elapsed().as_secs_f64(),
        ))?;
        (support, Some(admitted), accs)
    } else {
        (probe_support, None, accs)
    };
    let slots = support.slots();
    let sampler = Sampler {
        program: &program,
        support: &support,
        seeds: &state.seeds,
        unknowns,
        workers,
        n_params,
        check: cx.check,
        accs: Mutex::new(accs),
        helpers: &helpers,
    };
    // ---- The primes, and the verification of their lifts at fresh points
    // modulo fresh primes. A wrong lift that the verification alone was to
    // confirm (the tail) gets another prime (Review E2b L6); any other
    // failure declines.
    let owners = support.owners();
    let mut lifts: Vec<Lift> = (0..slots).map(|_| Lift::default()).collect();
    let mut open: Vec<usize> = (0..slots).collect();
    // Slots confirmed by the verification alone, and slots it reopened
    // (confirmed by a prime from then on).
    let mut tail = vec![false; slots];
    let mut reopened_slot = vec![false; slots];
    // The slots whose separated fit fell back to Thiele at a prime (Review
    // E6 M1): a later prime takes them by Thiele (or by a known
    // denominator) rather than sampling their lines again first.
    let mut not_separated = vec![false; slots];
    let mut used_primes = Vec::new();
    let mut prime_grids = Vec::new();
    let mut plan_totals = Planned::default();
    let mut first = Some((pd1, grid));
    let mut tries = 0usize;
    let mut by_verification = 0usize;
    let mut reopened = 0usize;
    let mut verification = verification_primes();
    let mut verify_secs = 0.0f64;
    let mut round = 0usize;
    let (lifted, checked) = loop {
        while !open.is_empty() {
            tries += 1;
            if tries > MAX_PRIMES {
                return Ok(Attempt::Declined(format!(
                    "{} functions still open after {MAX_PRIMES} primes",
                    open.len()
                )));
            }
            // The plans (E6.2): the first prime's from the probe; a later
            // prime fits the numerator to the lifted denominator where it is
            // known ([`Lift::known`]), else as the first prime does. The
            // grid's lines and corner start from the plans' degrees, its
            // Thiele grid from the slots' Thiele lengths.
            let (pd, mut grid, mut plans, thiele) = match first.take() {
                Some((pd, mut grid)) => {
                    let plan = match probed.separated {
                        Some((degrees, _)) => {
                            grid.lines = probe_lines;
                            grid.corner = [degrees[0] + 2, degrees[1] + 2];
                            Plan::Separated
                        }
                        None => Plan::Thiele,
                    };
                    (pd, grid, vec![plan; open.len()], vec![(lengths[outer], lengths[1 - outer]); open.len()])
                }
                None => {
                    let q = primes.next().expect("primes below 2^62");
                    let Some(pd) = prime_data(cx.sources, &indices, &exact.positions, &program, q) else {
                        skipped_primes += 1;
                        continue;
                    };
                    held.release();
                    let (known, wrong) = (fits && !fault(Fault::Known), fault(Fault::KnownWrong));
                    let plans = par_map(workers, open.len(), cx.check, &|k| {
                        let lift = &lifts[open[k]];
                        match known.then(|| lift.known(q, wrong)).flatten() {
                            Some((denominator, degrees)) => Plan::Known { denominator, degrees },
                            None if fits && !univariate && !not_separated[open[k]] => Plan::Separated,
                            None => Plan::Thiele,
                        }
                    })?;
                    let mut grid = Grid::new(q, univariate);
                    for (k, plan) in plans.iter().enumerate() {
                        let shape = &lifts[open[k]].shape;
                        let numerator = side_degrees(shape.iter().copied(), 0);
                        let corner = match plan {
                            Plan::Known { degrees, .. } => [degrees[0] + 2, if univariate { 1 } else { degrees[1] + 2 }],
                            Plan::Separated => {
                                // Its lines: the Thiele lengths of its
                                // fractions in each parameter.
                                let denominator = side_degrees(shape.iter().copied(), 1);
                                for p in 0..2 {
                                    let length = (2 * numerator[p]).max(2 * denominator[p] + 1) + CHECK;
                                    grid.lines[p] = grid.lines[p].max(length);
                                }
                                [numerator[0] + 2, numerator[1] + 2]
                            }
                            Plan::Thiele => [0, 0],
                        };
                        grid.corner = [grid.corner[0].max(corner[0]), grid.corner[1].max(corner[1])];
                    }
                    let thiele = open.iter().map(|&s| (lifts[s].outer_points, lifts[s].inner_points)).collect();
                    (pd, grid, plans, thiele)
                }
            };
            let q = pd.z.q;
            let mut expand = vec![false; support.targets.len()];
            for &s in &open {
                expand[owners[s] as usize] = true;
            }
            let expand = (open.len() < slots).then_some(expand);
            // The formation the open targets need (all of it for every target).
            let needed = expand.as_ref().map(|e| {
                program.needed(e.iter().zip(&support.targets).filter(|(open, _)| **open).map(|(_, &c)| c))
            });
            let share = needed.as_ref().map_or(1.0, |n| n.iter().filter(|x| **x).count() as f64 / n.len().max(1) as f64);
            // An unlucky prime (a test fault): every point of the second
            // sampling prime fails.
            let unlucky = fault(Fault::Unlucky) && sampling_primes().nth(1) == Some(q);
            let mut reconstruct_secs = 0.0;
            let mut planned = Planned::default();
            // The targets (and their formation) of the slots Thiele takes
            // after the fits, by those slots.
            let mut only_targets: Option<(Vec<usize>, Vec<bool>, Vec<bool>)> = None;
            let separated: Vec<bool> = plans.iter().map(|plan| *plan == Plan::Separated).collect();
            let known: Vec<bool> = plans.iter().map(|plan| matches!(plan, Plan::Known { .. })).collect();
            let filled = fill(
                &mut grid,
                &open,
                &mut plans,
                &thiele,
                univariate,
                outer,
                &mut draw,
                workers,
                cx.check,
                &mut reconstruct_secs,
                &mut planned,
                &mut |grid, keys, only| {
                    let (expand, needed) = match only {
                        None => (expand.as_deref(), needed.as_deref()),
                        Some(slots) => {
                            if only_targets.as_ref().is_none_or(|(s, _, _)| s.as_slice() != slots) {
                                let mut expand = vec![false; support.targets.len()];
                                for &s in slots {
                                    expand[owners[s] as usize] = true;
                                }
                                let needed = program.needed(
                                    expand.iter().zip(&support.targets).filter(|(open, _)| **open).map(|(_, &c)| c),
                                );
                                only_targets = Some((slots.to_vec(), expand, needed));
                            }
                            let (_, expand, needed) = only_targets.as_ref().expect("the targets of these slots");
                            (Some(expand.as_slice()), Some(needed.as_slice()))
                        }
                    };
                    let sampled = sample(
                        &sampler,
                        &pd,
                        &mut buffers,
                        grid,
                        keys,
                        expand,
                        needed,
                        lenient,
                        &mut held,
                        &mut timing,
                        &budget,
                    )?;
                    if unlucky {
                        let keys: Vec<[u16; 2]> = grid.samples.keys().copied().collect();
                        for key in keys {
                            grid.samples.remove(&key);
                            grid.failed.insert(key);
                        }
                    }
                    Ok(sampled)
                },
            )?;
            timing.reconstruct_secs += reconstruct_secs;
            let images = match filled {
                Err(reason) => return Ok(Attempt::Declined(reason)),
                Ok(Filled::Unlucky) => {
                    // Most of its points failed.
                    skipped_primes += 1;
                    continue;
                }
                Ok(Filled::Images(images)) => images,
            };
            let mut forgotten = 0usize;
            for (k, (&s, image)) in open.iter().zip(&images).enumerate() {
                lifts[s].feed(image, q);
                not_separated[s] |= separated[k] && plans[k] == Plan::Thiele;
                // A fit to a denominator lifted factor by factor that
                // failed: forget the denominator (Review E9 L5).
                if known[k] && plans[k] == Plan::Thiele {
                    forgotten += usize::from(lifts[s].known_fit_failed());
                }
            }
            // Denominators the lifts do not give yet, lifted factor by
            // factor from this prime's images (E9a, Fix C): once for each
            // distinct denominator.
            let factored_note = if fits && !fault(Fault::Known) {
                let factor_started = Instant::now();
                let wanted: Vec<(usize, Vec<([u16; 2], u64)>)> = open
                    .iter()
                    .zip(&images)
                    .filter(|&(&s, image)| lifts[s].wants_factors() && image.shape().eq(lifts[s].shape.iter().copied()))
                    .map(|(&s, image)| (s, image.terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2)).collect()))
                    .collect();
                let mut distinct: HashMap<&[([u16; 2], u64)], usize> = HashMap::new();
                let mut unique: Vec<(&[([u16; 2], u64)], Option<FactorResidues>)> = Vec::new();
                for (s, denominator) in &wanted {
                    distinct.entry(denominator.as_slice()).or_insert_with(|| {
                        unique.push((denominator.as_slice(), lifts[*s].factor_pending.clone()));
                        unique.len() - 1
                    });
                }
                let lifted_factors =
                    par_map(workers, unique.len(), cx.check, &|u| factor_lift(q, unique[u].0, outer, unique[u].1.as_ref()))?;
                let distinct_count = unique.len();
                drop(unique);
                let (mut lifted_now, mut disagreed) = (0usize, 0usize);
                for (s, denominator) in &wanted {
                    let first_try = lifts[*s].factor_tries == 0;
                    lifts[*s].factor_tries += 1;
                    let outcome = &lifted_factors[distinct[denominator.as_slice()]];
                    lifts[*s].factor_pending = None;
                    let mut taken = false;
                    match outcome {
                        FactorLift::Lifted(factored) if lifts[*s].agrees(factored) => {
                            lifts[*s].factored = Some(factored.clone());
                            lifted_now += 1;
                            taken = true;
                        }
                        // Its product is not the lift's denominator modulo
                        // the earlier primes (Review E9 L4): not taken.
                        FactorLift::Lifted(_) => disagreed += 1,
                        FactorLift::Pending(pending) => lifts[*s].factor_pending = Some(pending.clone()),
                        FactorLift::Failed => {}
                    }
                    if first_try {
                        FACTORED[0].fetch_add(usize::from(taken), Atomic::Relaxed);
                        FACTORED[1].fetch_add(1, Atomic::Relaxed);
                    }
                }
                (!wanted.is_empty()).then(|| {
                    format!(
                        ", {lifted_now} of {} denominators lifted factor by factor ({} distinct, {:.1} s{})",
                        wanted.len(),
                        distinct_count,
                        factor_started.elapsed().as_secs_f64(),
                        if disagreed > 0 {
                            format!("; {disagreed} not the denominator modulo the earlier primes")
                        } else {
                            String::new()
                        }
                    )
                })
            } else {
                None
            };
            used_primes.push(q);
            plan_totals.known += planned.known;
            plan_totals.separated += planned.separated;
            plan_totals.thiele += planned.thiele;
            plan_totals.fallback += planned.fallback;
            let mut text = format!(
                "{}x{} ({} points",
                grid.values[0].len(),
                grid.values[1].len(),
                grid.samples.len() + grid.failed.len()
            );
            if planned.known + planned.separated + planned.fallback > 0 {
                text.push_str(&format!(
                    ": {} known, {} separated, {} by Thiele of which {} after a fit",
                    planned.known, planned.separated, planned.thiele, planned.fallback
                ));
            }
            if share < 1.0 {
                text.push_str(&format!(", forming {:.0}% of the rows", 100.0 * share));
            }
            if forgotten > 0 {
                text.push_str(&format!(", {forgotten} denominators lifted factor by factor forgotten after their fits failed"));
            }
            if let Some(note) = factored_note {
                text.push_str(&note);
            }
            text.push(')');
            prime_grids.push(text);
            open.retain(|&s| !lifts[s].done);
            // A small tail of lifts with bits to spare: the verification at
            // fresh points modulo fresh primes confirms them rather than a
            // whole prime (not a lift it reopened).
            if !open.is_empty() && open.len() as f64 <= tail_share() * slots as f64 {
                let before = open.len();
                open.retain(|&s| {
                    let confirmed = !reopened_slot[s] && lifts[s].margin().is_some_and(|m| m >= TAIL_MARGIN);
                    tail[s] |= confirmed;
                    !confirmed
                });
                by_verification += before - open.len();
            }
        }
        let mut lifted: Vec<Lifted> = lifts
            .iter()
            .map(|l| Lifted::new(&l.shape, l.candidate.as_ref().expect("an accepted lift has a candidate")))
            .collect();
        // A wrong lift (tests), in the first round only: one confirmed by a
        // prime (`Verify`) or by the verification alone (`VerifyTail`).
        if round == 0 {
            for (wrong, in_tail) in [(fault(Fault::Verify), false), (fault(Fault::VerifyTail), true)] {
                if wrong
                    && let Some(s) = (0..slots).find(|&s| !lifted[s].is_zero() && tail[s] == in_tail)
                {
                    lifted[s].numerator[0].1 += 1;
                }
            }
        }
        let verify_started = Instant::now();
        let mut failed = vec![false; slots];
        let mut failures = Vec::new();
        let mut first_failure = None;
        let mut checked = 0usize;
        let mut verified_primes = 0usize;
        while verified_primes < 2 {
            let q = verification.next().expect("primes below 2^61");
            let Some(pd) = prime_data(cx.sources, &indices, &exact.positions, &program, q) else { continue };
            let z = Zp { q };
            let mut taken = [Vec::new(), Vec::new()];
            let points: Vec<[u64; 2]> = (0..LANES)
                .map(|_| {
                    let mut point = [0u64; 2];
                    for p in 0..n_params {
                        point[p] = draw.fresh(q, &taken[p]);
                        taken[p].push(point[p]);
                    }
                    point
                })
                .collect();
            let pass = sampler.pass(&pd, &mut buffers, &points, None, None, false)?;
            timing.points += LANES;
            timing.add(&pass);
            if let Some(reason) = pass.nongeneric {
                return Ok(Attempt::Declined(format!("verification: {reason}")));
            }
            let mut good = 0usize;
            for (point, lane) in points.iter().zip(&pass.lanes) {
                let Some(values) = lane else { continue };
                good += 1;
                for (s, l) in lifted.iter().enumerate() {
                    let reason = match l.eval(z, point) {
                        Some(v) if v == values[s] => {
                            checked += 1;
                            continue;
                        }
                        None => format!("the denominator of function {s} vanishes at a fresh point modulo {q}"),
                        Some(_) => format!(
                            "function {s} (target {:?}, leaf {:?}) differs from the replay at a fresh point modulo {q}",
                            state.keys[support.targets[owners[s] as usize] as usize],
                            state.keys[support.leaves[s] as usize]
                        ),
                    };
                    if !std::mem::replace(&mut failed[s], true) {
                        failures.push(s);
                    }
                    first_failure.get_or_insert(reason);
                }
            }
            if good < LANES - 2 {
                return Ok(Attempt::Declined(format!("verification: {} of {LANES} fresh points failed", LANES - good)));
            }
            verified_primes += 1;
        }
        verify_secs += verify_started.elapsed().as_secs_f64();
        let Some(reason) = first_failure else { break (lifted, checked) };
        if failures.iter().all(|&s| tail[s]) && tries < MAX_PRIMES {
            for &s in &failures {
                tail[s] = false;
                reopened_slot[s] = true;
            }
            by_verification -= failures.len();
            reopened += failures.len();
            open = failures;
            round += 1;
            continue;
        }
        return Ok(Attempt::Declined(format!("verification: {reason}")));
    };
    // ---- The independent check against the modular elimination (H1).
    // The passes are over: their lane accumulators (`unknowns` x 73 bytes
    // each, one per admitted worker) and buffers go before the check takes
    // its own accumulators (`unknowns` x 9 bytes each, at most one per
    // worker), so the check stays within the bytes admitted for the passes
    // (Review E4 L3).
    drop(sampler);
    drop(buffers);
    let modular_started = Instant::now();
    let point = [exact.point[0], exact.point.get(1).copied().unwrap_or(0)];
    let modular = match check_modular(
        unknowns,
        &|acc, target| state.expand_structural(acc, target, structural),
        &|column| format!("{:?}", state.keys[column as usize]),
        &support,
        &lifted,
        point,
        workers,
        cx.check,
        fault(Fault::Modular),
    )? {
        Ok(compared) => compared,
        Err(reason) => return Ok(Attempt::Declined(format!("the modular elimination: {reason}"))),
    };
    let modular_secs = modular_started.elapsed().as_secs_f64();
    // ---- The rules: canonical coefficients, guards, strict descent.
    let assemble_started = Instant::now();
    let one = <Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
        exact.one.clone(),
        exact.one.clone(),
        &Z,
        false,
    );
    let coefficients: Vec<Option<Coefficient>> = par_map(workers, slots, cx.check, &|s| {
        let l = &lifted[s];
        if l.is_zero() {
            return None;
        }
        let poly = |terms: &[([u16; 2], rug::Integer)]| {
            let mut out = exact.zero_poly.clone();
            for (e, c) in terms {
                out.append_monomial(symbolica_integer(c), &e[..n_params]);
            }
            out
        };
        Some(<Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
            poly(&l.numerator),
            poly(&l.denominator),
            &Z,
            true,
        ))
    })?;
    // Guards: the irreducible factors of every nonconstant denominator, when
    // requested (`collect_guards`; skipped by `reduce_sector`).
    let mut guard_table = GuardTable::default();
    let mut guards_of: HashMap<&CoefficientPolynomial, Vec<u32>> = HashMap::new();
    if collect_guards {
        let mut seen: HashSet<&CoefficientPolynomial> = HashSet::new();
        let denominators: Vec<&CoefficientPolynomial> = coefficients
            .iter()
            .flatten()
            .map(|c| &c.denominator)
            .filter(|d| !d.is_constant() && seen.insert(d))
            .collect();
        let factored = par_map(workers, denominators.len(), cx.check, &|i| denominators[i].factor())?;
        for (den, factors) in denominators.iter().zip(factored) {
            let ids: Vec<u32> = factors
                .into_iter()
                .filter(|(f, _)| !f.is_constant())
                .map(|(f, _)| guard_table.intern(f))
                .collect();
            guards_of.insert(*den, ids);
        }
    }
    let descends = |target: u32, leaf: u32| -> std::result::Result<(), String> {
        let (key, leaf_key) = (state.keys[target as usize], state.keys[leaf as usize]);
        let lhs = NativeIntegral::numeric(key).map_err(|_| format!("target {key:?} is not a concrete integral"))?;
        let rhs = NativeIntegral::numeric(leaf_key).map_err(|_| format!("leaf {leaf_key:?} is not a concrete integral"))?;
        if leaf <= target || compare(&state.orders, false, &(key, lhs), &(leaf_key, rhs)) != Ordering::Less {
            return Err(format!("the rule of {key:?} does not descend to {leaf_key:?}"));
        }
        Ok(())
    };
    let (pivots, terms, zero_slots) = match rules_of(&support, &coefficients, &one, &guards_of, &descends) {
        Ok(rules) => rules,
        Err(reason) => return Ok(Attempt::Declined(reason)),
    };
    let assemble_secs = assemble_started.elapsed().as_secs_f64();
    let max_bits = lifted.iter().map(Lifted::bits).max().unwrap_or(0);
    let (max_num, max_den) = lifted.iter().fold(([0u16; 2], [0u16; 2]), |(n, d), l| {
        let fold = |acc: [u16; 2], terms: &[([u16; 2], rug::Integer)]| {
            terms.iter().fold(acc, |a, (e, _)| [a[0].max(e[0]), a[1].max(e[1])])
        };
        (fold(n, &l.numerator), fold(d, &l.denominator))
    });
    let mut by_primes: BTreeMap<usize, usize> = BTreeMap::new();
    for l in &lifts {
        *by_primes.entry(l.primes).or_default() += 1;
    }
    (cx.stage)(format!(
        "envelope: {} target rules ({terms} terms; {zero_slots} of {slots} functions zero) by F_p reconstruction in {:.1} s: degrees in {} numerator <= {:?}, denominator <= {:?}, coefficients <= {max_bits} bits; {} primes ({}; functions by primes {:?}, {by_verification} confirmed by the verification alone, {reopened} reopened by it; {skipped_primes} primes skipped; images: {} numerators fitted to a lifted denominator, {} to separable ones, {} by Thiele, {} of them after a fit), {} points in {} passes ({:.1} s of passes, probe {probe_secs:.1} s), reconstruction {:.1} s; {checked} values verified at 2 x {LANES} fresh points modulo fresh primes ({verify_secs:.1} s); {modular} values equal to the modular elimination's ({modular_secs:.1} s); {} guard factors; assembly {assemble_secs:.1} s",
        pivots.len(),
        started.elapsed().as_secs_f64(),
        names.join("/"),
        &max_num[..n_params],
        &max_den[..n_params],
        used_primes.len(),
        prime_grids.join(", "),
        by_primes,
        plan_totals.known,
        plan_totals.separated,
        plan_totals.thiele,
        plan_totals.fallback,
        timing.points,
        timing.passes,
        timing.pass_secs,
        timing.reconstruct_secs,
        guard_table.bases.len(),
    ))?;
    Ok(Attempt::Rules(Replayed {
        pivots,
        guard_bases: guard_table.bases,
        rows: program.leads.len(),
        depths: program.levels.len(),
        helpers: helpers.load(Atomic::Acquire),
        reconstructed: Some(format!("{} primes, {} points", used_primes.len(), timing.points)),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reduction::ReductionBackend as _;

    fn q1() -> u64 {
        sampling_primes().next().unwrap()
    }

    // ---- Arithmetic and primes.

    #[test]
    fn montgomery_lanes_match_plain_arithmetic() {
        for q in sampling_primes().take(3).chain([1_000_000_007, 3]) {
            let (m, z) = (Mont::new(q), Zp { q });
            let mut draw = Draw(7);
            for _ in 0..2000 {
                let (a, b) = (draw.fresh(q, &[]), draw.fresh(q, &[]));
                let (ma, mb) = (m.to(a), m.to(b));
                assert_eq!(m.from(ma), a);
                assert_eq!(m.from(m.mul(ma, mb)), z.mul(a, b));
                assert_eq!(m.from(m.add(ma, mb)), z.add(a, b));
                assert_eq!(m.from(m.sub(ma, mb)), z.sub(a, b));
                assert_eq!(m.from(m.pow(ma, 13)), z.pow(a, 13));
                if a != 0 {
                    assert_eq!(m.from(m.mul(m.inv(ma), ma)), 1);
                    assert_eq!(z.mul(z.inv(a), a), 1);
                }
            }
        }
    }

    #[test]
    fn sampling_and_verification_primes_are_distinct_large_primes() {
        let sampling: Vec<u64> = sampling_primes().take(12).collect();
        let verification: Vec<u64> = verification_primes().take(12).collect();
        for w in sampling.windows(2).chain(verification.windows(2)) {
            assert!(w[0] > w[1]);
        }
        for &q in &sampling {
            assert!(is_prime(q) && q < 1 << 62 && q > 1 << 61, "{q}");
        }
        for &q in &verification {
            assert!(is_prime(q) && q < (1 << 61) - 1 && q > 1 << 60, "{q}");
            assert!(!sampling.contains(&q));
        }
        assert!(!is_prime((1 << 61) + 1) && is_prime((1 << 61) - 1));
    }

    #[test]
    fn the_switch_takes_auto_force_or_off_and_rejects_anything_else() {
        assert_eq!(parse_mode(None).unwrap(), Mode::Auto);
        assert_eq!(parse_mode(Some("")).unwrap(), Mode::Auto);
        assert_eq!(parse_mode(Some(" auto ")).unwrap(), Mode::Auto);
        assert_eq!(parse_mode(Some("force")).unwrap(), Mode::Force);
        assert_eq!(parse_mode(Some("off")).unwrap(), Mode::Off);
        for bad in ["on", "1", "Force", "exact"] {
            let error = parse_mode(Some(bad)).unwrap_err().to_string();
            assert!(error.contains(MODE_VARIABLE), "{error}");
        }
    }

    // ---- Thiele.

    /// `n(x) / d(x)` modulo `q`, `None` at a pole.
    fn ratio(z: Zp, n: &[u64], d: &[u64], x: u64) -> Option<u64> {
        let eval = |p: &[u64]| p.iter().rev().fold(0, |acc, &c| z.add(z.mul(acc, x), c));
        let den = eval(d);
        (den != 0).then(|| z.mul(eval(n), z.inv(den)))
    }

    fn univariate(z: Zp, n: &[u64], d: &[u64], xs: impl IntoIterator<Item = u64>) -> Thiele {
        thiele(z, xs.into_iter().filter_map(|x| Some((x, ratio(z, n, d, x)?)))).expect("converges")
    }

    #[test]
    fn thiele_reconstructs_zero_constants_and_polynomials() {
        let z = Zp { q: q1() };
        assert_eq!(univariate(z, &[], &[1], 1..).rational(z), (vec![], vec![1]));
        assert_eq!(univariate(z, &[42], &[1], 1..).rational(z), (vec![42], vec![1]));
        // A polynomial of degree d takes 2d nodes.
        let t = univariate(z, &[1, 0, 0, 5], &[1], 1..);
        assert_eq!(t.rational(z), (vec![1, 0, 0, 5], vec![1]));
        assert_eq!(t.points(), 6 + CHECK);
    }

    #[test]
    fn thiele_handles_a_vanishing_constant_term_and_a_non_monic_denominator() {
        let z = Zp { q: q1() };
        // 3x / (5x^2 + 7): monic denominator x^2 + 7/5.
        let (n, d) = univariate(z, &[0, 3], &[7, 0, 5], 1..).rational(z);
        let fifth = z.inv(5);
        assert_eq!(n, vec![0, z.mul(3, fifth)]);
        assert_eq!(d, vec![z.mul(7, fifth), 0, 1]);
        // x^2 / (x^2 + x): the common factor x goes.
        let (n, d) = univariate(z, &[0, 0, 1], &[0, 1, 1], 1..).rational(z);
        assert_eq!((n, d), (vec![0, 1], vec![1, 1]));
    }

    /// The probe's lines pushed on four threads take exactly the pushes of
    /// the sequential loop, and more than one thread pushed them (Review E4
    /// L7: on a private helper count, `HELPER_POOL`, so that no other test
    /// holds its helpers; the first chunk's thread waits, at most a minute,
    /// until another thread takes a chunk, so the check does not depend on
    /// the host's load).
    #[test]
    fn the_probes_lines_on_several_threads_take_the_sequential_pushes() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 8)));
        let z = Zp { q: q1() };
        let mut draw = Draw(11);
        // Rational functions of degrees 0 to 5 over 3 to 4, by slot: 6
        // chunks of probed lines.
        let slots = 12 * PUSH_CHUNK;
        let coefficients: Vec<(Vec<u64>, Vec<u64>)> = (0..slots)
            .map(|s| {
                let num = (0..=s % 6).map(|_| draw.fresh(z.q, &[])).collect();
                let den = (0..=3 + s % 2).map(|_| draw.fresh(z.q, &[])).collect();
                (num, den)
            })
            .collect();
        let eval = |c: &[u64], x: u64| c.iter().rev().fold(0, |acc, &a| z.add(z.mul(acc, x), a));
        let probe: Vec<usize> = (0..slots).step_by(2).collect();
        let mut sequential = vec![Thiele::default(); probe.len()];
        let mut parallel = vec![Thiele::default(); probe.len()];
        for _pass in 0..3 {
            let xs: Vec<u64> = (0..LANES).map(|_| draw.fresh(z.q, &[])).collect();
            let values: Vec<Vec<u64>> = xs
                .iter()
                .map(|&x| {
                    coefficients
                        .iter()
                        .map(|(n, d)| z.mul(eval(n, x), z.inv(eval(d, x))))
                        .collect()
                })
                .collect();
            let points: Vec<(u64, &[u64])> = xs.iter().zip(&values).map(|(&x, v)| (x, v.as_slice())).collect();
            for &(x, values) in &points {
                for (line, &s) in sequential.iter_mut().zip(&probe) {
                    if !line.converged() {
                        line.push(z, x, values[s]);
                    }
                }
            }
            let threads: Mutex<HashSet<std::thread::ThreadId>> = Mutex::new(HashSet::new());
            let taken = |_: usize| {
                let me = std::thread::current().id();
                let first = {
                    let mut seen = threads.lock().unwrap();
                    seen.insert(me);
                    seen.len() == 1
                };
                if first {
                    let deadline = Instant::now() + Duration::from_secs(60);
                    while threads.lock().unwrap().len() < 2 && Instant::now() < deadline {
                        std::thread::sleep(Duration::from_millis(1));
                    }
                }
            };
            push_lines_observed(&mut parallel, &probe, &points, z, 4, &|| Ok(()), &taken).unwrap();
            let threads = threads.into_inner().unwrap().len();
            assert!(threads > 1, "the lines were pushed on {threads} thread");
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        }
        for (a, b) in sequential.iter().zip(&parallel) {
            assert_eq!((&a.nodes, &a.a, a.agreed, a.skipped), (&b.nodes, &b.a, b.agreed, b.skipped));
        }
        assert!(sequential.iter().all(Thiele::converged));
        assert!(sequential.iter().any(|t| t.points() > 8));
        super::super::HELPER_POOL.set(None);
    }

    #[test]
    fn thiele_skips_poles_and_degenerate_points() {
        let z = Zp { q: q1() };
        // 1 / (x - 2) (x - 3), sampled through its poles: they are left out.
        let d = pmul(z, &[z.neg(2), 1], &[z.neg(3), 1]);
        let (n, dd) = univariate(z, &[1], &d, 1..).rational(z);
        assert_eq!((n, dd), (vec![1], d));
        // x^2 at 1, 2, then -1: its value equals the first node's, a zero
        // difference.
        let xs = [1, 2, z.neg(1), 3, 4, 5, 6, 7, 8, 9, 10];
        let t = univariate(z, &[0, 0, 1], &[1], xs);
        assert!(t.skipped > 0);
        assert_eq!(t.rational(z), (vec![0, 0, 1], vec![1]));
        // A fraction too short for its points never converges.
        let f = |x: u64| ratio(z, &[1, 2, 3, 4, 5, 6, 7], &[1, 0, 1], x).unwrap();
        assert!(thiele(z, (10..16).map(|x| (x, f(x)))).is_none());
    }

    // ---- One slot's image.

    /// A bivariate polynomial: `(exponents by parameter, coefficient)`.
    type Poly2 = Vec<([u16; 2], u64)>;

    fn eval2(z: Zp, p: &Poly2, point: [u64; 2]) -> u64 {
        p.iter().fold(0, |acc, (e, c)| {
            z.add(acc, z.mul(*c, z.mul(z.pow(point[0], u64::from(e[0])), z.pow(point[1], u64::from(e[1])))))
        })
    }

    fn random2(draw: &mut Draw, q: u64, degrees: [u16; 2], density: u64) -> Poly2 {
        let mut out = Vec::new();
        for a in 0..=degrees[0] {
            for b in 0..=degrees[1] {
                let lead = a == degrees[0] && b == degrees[1];
                if lead || draw.fresh(q, &[]) % 100 < density {
                    out.push(([a, b], draw.fresh(q, &[0])));
                }
            }
        }
        out
    }

    /// The image `reconstruct_slot` must give for `n / d` (coprime), whose
    /// denominator's leading term (highest inner degree, then outer) is one.
    fn expected(z: Zp, n: &Poly2, d: &Poly2, outer: usize) -> Vec<(u8, [u16; 2], u64)> {
        let inner = 1 - outer;
        let lead = d.iter().max_by_key(|(e, _)| (e[inner], e[outer])).unwrap().1;
        let scale = z.inv(lead);
        let mut terms: Vec<(u8, [u16; 2], u64)> = n
            .iter()
            .filter(|(_, c)| *c != 0)
            .map(|(e, c)| (0u8, *e, z.mul(*c, scale)))
            .chain(d.iter().filter(|(_, c)| *c != 0).map(|(e, c)| (1u8, *e, z.mul(*c, scale))))
            .collect();
        terms.sort_unstable();
        terms
    }

    fn no_check() -> Result<()> {
        Ok(())
    }

    /// Samples of `functions` at `keys` of `grid`: a point fails where a
    /// denominator vanishes, at a key of `poles`, or everywhere when
    /// `unlucky`.
    fn sample_functions(
        grid: &mut Grid,
        keys: &[[u16; 2]],
        functions: &[(Poly2, Poly2)],
        poles: &[[u16; 2]],
        unlucky: bool,
    ) {
        let z = grid.z;
        for &key in keys {
            let point = grid.point(key);
            let values: Option<Vec<u64>> = functions
                .iter()
                .map(|(n, d)| {
                    let den = eval2(z, d, point);
                    (den != 0 && !poles.contains(&key) && !unlucky).then(|| z.mul(eval2(z, n, point), z.inv(den)))
                })
                .collect();
            match values {
                Some(values) => {
                    grid.samples.insert(key, values);
                }
                None => {
                    grid.failed.insert(key);
                }
            }
        }
    }

    /// A grid of 3 x 3 points (3 for one parameter), as [`fill_functions`]
    /// starts from.
    fn start_grid(q: u64, univariate: bool, draw: &mut Draw) -> Grid {
        let mut grid = Grid::new(q, univariate);
        grid.grow(0, 3, draw);
        if !univariate {
            grid.grow(1, 3, draw);
        }
        grid
    }

    /// The production loop of one prime ([`fill`], on two threads) over
    /// `functions`, from [`start_grid`], by Thiele.
    fn fill_functions(
        q: u64,
        functions: &[(Poly2, Poly2)],
        univariate: bool,
        outer: usize,
        poles: &[[u16; 2]],
        unlucky: bool,
    ) -> std::result::Result<Filled, String> {
        let mut plans = vec![Plan::Thiele; functions.len()];
        fill_planned(q, functions, univariate, outer, poles, unlucky, &mut plans, [0, 0], [0, 0]).0
    }

    /// [`fill_functions`] by `plans`, the grid's lines and corner starting
    /// at `lines` and `corner`: what it gave, by plan, and the points it
    /// sampled (with the slots each sample expanded, all when none).
    #[allow(clippy::too_many_arguments)]
    fn fill_planned(
        q: u64,
        functions: &[(Poly2, Poly2)],
        univariate: bool,
        outer: usize,
        poles: &[[u16; 2]],
        unlucky: bool,
        plans: &mut [Plan],
        lines: [usize; 2],
        corner: [usize; 2],
    ) -> (std::result::Result<Filled, String>, Planned, usize, Vec<Option<Vec<usize>>>) {
        let mut draw = Draw(99);
        let mut grid = start_grid(q, univariate, &mut draw);
        grid.lines = lines;
        grid.corner = corner;
        let open: Vec<usize> = (0..functions.len()).collect();
        let thiele = vec![(0, 0); functions.len()];
        let mut secs = 0.0;
        let mut planned = Planned::default();
        let mut expanded = Vec::new();
        let filled = fill(
            &mut grid,
            &open,
            plans,
            &thiele,
            univariate,
            outer,
            &mut draw,
            2,
            &no_check,
            &mut secs,
            &mut planned,
            &mut |grid, keys, only| {
                if !keys.is_empty() {
                    expanded.push(only.map(<[usize]>::to_vec));
                }
                sample_functions(grid, keys, functions, poles, unlucky);
                Ok(Ok(()))
            },
        )
        .unwrap();
        (filled, planned, grid.samples.len() + grid.failed.len(), expanded)
    }

    /// The images [`fill`] gives for `functions`.
    fn drive(q: u64, functions: &[(Poly2, Poly2)], univariate: bool, outer: usize, poles: &[[u16; 2]]) -> Vec<Image> {
        match fill_functions(q, functions, univariate, outer, poles, false) {
            Ok(Filled::Images(images)) => images,
            Ok(Filled::Unlucky) => panic!("an unlucky prime"),
            Err(reason) => panic!("{reason}"),
        }
    }

    #[test]
    fn bivariate_images_are_the_normalized_functions_in_either_orientation() {
        let q = q1();
        let z = Zp { q };
        let mut draw = Draw(3);
        let x0 = |p: &[([u16; 2], u64)]| p.to_vec();
        let functions: Vec<(Poly2, Poly2)> = vec![
            // Generic, denser in the first parameter.
            (random2(&mut draw, q, [4, 2], 60), random2(&mut draw, q, [3, 2], 60)),
            // A vanishing constant term above and below.
            (x0(&[([1, 1], 1)]), x0(&[([1, 0], 1), ([0, 1], 1), ([1, 1], 3)])),
            // A non-monic denominator without a constant in the outer one.
            (x0(&[([0, 0], 7)]), x0(&[([2, 2], 5), ([0, 0], 3)])),
            // A polynomial, and zero.
            (random2(&mut draw, q, [2, 3], 50), x0(&[([0, 0], 1)])),
            (Vec::new(), x0(&[([0, 0], 1)])),
            // Replays failing at two grid points (a vanishing lead).
            (x0(&[([0, 1], 2)]), x0(&[([1, 0], 1), ([0, 0], 1)])),
        ];
        for outer in [0, 1] {
            let images = drive(q, &functions, false, outer, &[[0, 1], [2, 0]]);
            for ((n, d), image) in functions.iter().zip(&images) {
                if n.is_empty() {
                    assert_eq!(image.terms, Image::zero().terms);
                } else {
                    assert_eq!(image.terms, expected(z, n, d, outer), "{n:?} / {d:?}, outer {outer}");
                }
            }
        }
    }

    /// One parameter is always the outer one (index 0): the driver takes
    /// `outer = 0` whenever it is univariate, and the grid's second
    /// parameter holds one unused value.
    #[test]
    fn univariate_images_are_monic_in_their_parameter() {
        let q = q1();
        let z = Zp { q };
        let functions: Vec<(Poly2, Poly2)> = vec![
            (vec![([1, 0], 3)], vec![([0, 0], 7), ([2, 0], 5)]),
            (vec![([0, 0], 1), ([3, 0], 4)], vec![([0, 0], 1)]),
            (Vec::new(), vec![([0, 0], 1)]),
        ];
        let images = drive(q, &functions, true, 0, &[[1, 0]]);
        assert_eq!(images[0].terms, expected(z, &functions[0].0, &functions[0].1, 1));
        assert_eq!(images[1].terms, expected(z, &functions[1].0, &functions[1].1, 1));
        assert_eq!(images[2].terms, Image::zero().terms);
        assert_eq!(images[0].inner_points, 1);
        assert_eq!(grid_size(9, 5, true), (11, 1));
    }

    /// `x y + 1` over `(x - a) y^2 + y + 1` with `a` the second outer value
    /// of the grid (in either orientation): at `x = a` the inner fraction
    /// loses its leading denominator term, so that outer value is left out
    /// (the `used` rows) and the image is still the function's.
    #[test]
    fn a_vanishing_inner_leading_coefficient_leaves_out_that_outer_value() {
        let q = q1();
        let z = Zp { q };
        let mut draw = Draw(99);
        let grid = start_grid(q, false, &mut draw);
        for outer in [0usize, 1] {
            let inner = 1 - outer;
            let a = grid.values[outer][1];
            let e = |o: u16, i: u16| {
                let mut e = [0u16; 2];
                e[outer] = o;
                e[inner] = i;
                e
            };
            let n: Poly2 = vec![(e(1, 1), 1), (e(0, 0), 1)];
            let d: Poly2 = vec![(e(1, 2), 1), (e(0, 2), z.neg(a)), (e(0, 1), 1), (e(0, 0), 1)];
            // The special outer value is on the grid: the inner fraction there
            // has a shorter denominator.
            let x = grid.values[outer][1];
            let at = |y: u64| {
                let mut point = [0u64; 2];
                point[outer] = x;
                point[inner] = y;
                z.mul(eval2(z, &n, point), z.inv(eval2(z, &d, point)))
            };
            let special = thiele(z, (1..20).map(|y| (y, at(y)))).unwrap().rational(z);
            assert_eq!(special.1.len(), 2, "{special:?}");
            let images = drive(q, &[(n.clone(), d.clone())], false, outer, &[]);
            assert_eq!(images[0].terms, expected(z, &n, &d, outer), "outer {outer}");
        }
    }

    #[test]
    fn a_grid_beyond_its_caps_declines_and_a_prime_whose_points_fail_is_unlucky() {
        let q = q1();
        // Degree 200 in one parameter: Thiele needs more than MAX_THIELE + 8
        // values.
        let steep: Vec<(Poly2, Poly2)> = vec![(vec![([200, 0], 1), ([0, 0], 3)], vec![([0, 0], 1)])];
        for (univariate, outer) in [(true, 0), (false, 0)] {
            match fill_functions(q, &steep, univariate, outer, &[], false) {
                Err(reason) => assert!(reason.contains("does not reconstruct every function"), "{reason}"),
                Ok(_) => panic!("a grid beyond the caps reconstructed"),
            }
        }
        // Every point fails: the prime is unlucky and the driver moves on.
        let tame: Vec<(Poly2, Poly2)> = vec![(vec![([1, 1], 2)], vec![([0, 0], 1), ([1, 0], 1)])];
        assert!(matches!(fill_functions(q, &tame, false, 1, &[], true), Ok(Filled::Unlucky)));
        // The sizes stay within the caps.
        const { assert!((MAX_THIELE + 8) * (MAX_THIELE + 8) <= MAX_GRID) };
    }

    // ---- Numerator fits (E6.2).

    /// Newton at shared nodes reproduces a polynomial and its coefficients;
    /// the fit of two parameters returns a polynomial of its degrees, refuses
    /// a fraction (a check fails) or one of higher degree, and asks for a
    /// larger corner when rows are short.
    #[test]
    fn numerator_fits_take_polynomials_and_refuse_fractions_and_higher_degrees() {
        let q = q1();
        let z = Zp { q };
        let mut draw = Draw(5);
        let p: Vec<u64> = (0..6).map(|_| draw.fresh(q, &[])).collect();
        let xs: Vec<u64> = (0..6).map(|_| draw.fresh(q, &[])).collect();
        let nodes = Nodes::new(z, xs.clone());
        let c = nodes.differences(z, &xs.iter().map(|&x| peval(z, &p, x)).collect::<Vec<_>>());
        assert_eq!(nodes.monomials(z, &c, 5), p);
        let x = draw.fresh(q, &[]);
        assert_eq!(nodes.eval(z, &c, x), peval(z, &p, x));
        let grid = start_grid(q, false, &mut draw);
        let mut values = grid.values.clone();
        for v in values.iter_mut() {
            while v.len() < 8 {
                let next = draw.fresh(q, v);
                v.push(next);
            }
        }
        let n = random2(&mut draw, q, [4, 3], 70);
        let f = |i: usize, j: usize| Some(eval2(z, &n, [values[0][i], values[1][j]]));
        let dense = |p: &Poly2, d: [usize; 2]| {
            let mut out = vec![vec![0u64; d[1] + 1]; d[0] + 1];
            for (e, c) in p {
                out[usize::from(e[0])][usize::from(e[1])] = *c;
            }
            out
        };
        assert_eq!(fit_polynomial(z, &values, [6, 5], [4, 3], false, &f), Fit::Poly(dense(&n, [4, 3])));
        // More checks than one in each direction take the same polynomial.
        assert_eq!(fit_polynomial(z, &values, [8, 8], [4, 3], false, &f), Fit::Poly(dense(&n, [4, 3])));
        // A degree too low in either parameter fails a check.
        assert_eq!(fit_polynomial(z, &values, [8, 8], [3, 3], false, &f), Fit::Wrong);
        assert_eq!(fit_polynomial(z, &values, [8, 8], [4, 2], false, &f), Fit::Wrong);
        // A fraction is no polynomial.
        let d = random2(&mut draw, q, [1, 1], 100);
        let g = |i: usize, j: usize| {
            let point = [values[0][i], values[1][j]];
            Some(z.mul(eval2(z, &n, point), z.inv(eval2(z, &d, point))))
        };
        assert_eq!(fit_polynomial(z, &values, [8, 8], [5, 4], false, &g), Fit::Wrong);
        // Too few rows, or rows short of a failed column: a larger corner.
        assert_eq!(fit_polynomial(z, &values, [5, 5], [4, 3], false, &f), Fit::Short([6, 5]));
        let holed = |i: usize, j: usize| if j == 1 { None } else { f(i, j) };
        assert_eq!(fit_polynomial(z, &values, [6, 5], [4, 3], false, &holed), Fit::Short([6, 6]));
        assert_eq!(fit_polynomial(z, &values, [6, 6], [4, 3], false, &holed), Fit::Poly(dense(&n, [4, 3])));
        // One parameter: its values are the rows.
        let one = vec![([0u16, 0u16], 3u64), ([3, 0], 5)];
        let h = |i: usize, _: usize| Some(eval2(z, &one, [values[0][i], 0]));
        assert_eq!(fit_polynomial(z, &values, [5, 1], [3, 0], true, &h), Fit::Poly(vec![vec![3], vec![0], vec![0], vec![5]]));
    }

    /// The lines' gcds are the denominator's parts in one parameter alone:
    /// separable for `d0(x) d1(y)`, not for a factor in both parameters.
    #[test]
    fn two_lines_in_each_parameter_give_the_denominators_parts_in_one_parameter() {
        let q = q1();
        let z = Zp { q };
        let mut draw = Draw(17);
        let line = |n: &Poly2, d: &Poly2, p: usize, at: u64| -> (Vec<u64>, Vec<u64>) {
            let t = thiele(
                z,
                (1..60u64).filter_map(|x| {
                    let mut point = [0u64; 2];
                    point[p] = x;
                    point[1 - p] = at;
                    let den = eval2(z, d, point);
                    (den != 0).then(|| (x, z.mul(eval2(z, n, point), z.inv(den))))
                }),
            )
            .unwrap();
            t.rational(z)
        };
        let mut fractions = |n: &Poly2, d: &Poly2| {
            let at = [draw.fresh(q, &[]), draw.fresh(q, &[])];
            [0, 1].map(|p| [0, 1].map(|l| line(n, d, p, at[l])))
        };
        // n / ((x^2 + 3)(y - 2)) with n of degrees 3 / 2.
        let n = random2(&mut Draw(3), q, [3, 2], 80);
        let d: Poly2 = vec![([2, 1], 1), ([2, 0], z.neg(2)), ([0, 1], 3), ([0, 0], z.neg(6))];
        let slices = Slices::new(z, &fractions(&n, &d));
        assert!(slices.separable);
        assert_eq!(slices.contents, [vec![3, 0, 1], vec![z.neg(2), 1]]);
        assert_eq!(slices.degrees, [3, 2]);
        // Times (x y + 1): not separable, the same parts.
        let mixed: Poly2 = {
            let mut out: HashMap<[u16; 2], u64> = HashMap::new();
            for (e, c) in &d {
                for (f, g) in [([1u16, 1u16], 1u64), ([0, 0], 1)] {
                    let k = [e[0] + f[0], e[1] + f[1]];
                    let v = out.entry(k).or_default();
                    *v = z.add(*v, z.mul(*c, g));
                }
            }
            out.into_iter().collect()
        };
        let slices = Slices::new(z, &fractions(&n, &mixed));
        assert!(!slices.separable);
        assert_eq!(slices.contents, [vec![3, 0, 1], vec![z.neg(2), 1]]);
    }

    /// A function's normal-form denominator (its image's side-1 terms) and
    /// numerator degrees, as a later prime knows them ([`Plan::Known`]).
    fn known_of(z: Zp, n: &Poly2, d: &Poly2, outer: usize) -> Plan {
        let terms = expected(z, n, d, outer);
        Plan::Known {
            denominator: terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2)).collect(),
            degrees: side_degrees(terms.iter().map(|t| (t.0, t.1)), 0),
        }
    }

    /// Functions whose denominators are separable, a polynomial and zero:
    /// [`Plan::Separated`] gives exactly the images Thiele gives, on fewer
    /// points, every target expanded at every point; a known denominator
    /// on fewer still; and each in either orientation.
    #[test]
    fn separable_denominators_fit_the_numerators_on_fewer_points_than_thiele() {
        let q = q1();
        let z = Zp { q };
        let mut draw = Draw(23);
        let times = |a: &Poly2, b: &Poly2| -> Poly2 {
            let mut out: HashMap<[u16; 2], u64> = HashMap::new();
            for (e, c) in a {
                for (f, g) in b {
                    let v = out.entry([e[0] + f[0], e[1] + f[1]]).or_default();
                    *v = z.add(*v, z.mul(*c, *g));
                }
            }
            let mut out: Poly2 = out.into_iter().filter(|(_, c)| *c != 0).collect();
            out.sort_unstable();
            out
        };
        let x_only = |draw: &mut Draw, d: u16| random2(draw, q, [d, 0], 100);
        let y_only = |draw: &mut Draw, d: u16| random2(draw, q, [0, d], 100);
        let one: Poly2 = vec![([0, 0], 1)];
        let functions: Vec<(Poly2, Poly2)> = vec![
            (random2(&mut draw, q, [6, 3], 70), times(&x_only(&mut draw, 5), &y_only(&mut draw, 2))),
            (random2(&mut draw, q, [4, 4], 70), x_only(&mut draw, 3)),
            (random2(&mut draw, q, [2, 5], 70), y_only(&mut draw, 4)),
            (random2(&mut draw, q, [3, 2], 70), one.clone()),
            (Vec::new(), one.clone()),
        ];
        for outer in [0, 1] {
            let mut thiele = vec![Plan::Thiele; functions.len()];
            let (by_thiele, _, thiele_points, _) = fill_planned(q, &functions, false, outer, &[], false, &mut thiele, [0, 0], [0, 0]);
            let mut separated = vec![Plan::Separated; functions.len()];
            let (by_fits, planned, fit_points, expanded) =
                fill_planned(q, &functions, false, outer, &[], false, &mut separated, [3, 3], [2, 2]);
            let mut known: Vec<Plan> = functions.iter().map(|(n, d)| known_of(z, n, d, outer)).collect();
            let (by_known, known_planned, known_points, _) =
                fill_planned(q, &functions, false, outer, &[], false, &mut known, [0, 0], [0, 0]);
            let (Ok(Filled::Images(a)), Ok(Filled::Images(b)), Ok(Filled::Images(c))) = (by_thiele, by_fits, by_known) else {
                panic!("no images");
            };
            for (k, (n, d)) in functions.iter().enumerate() {
                let want = if n.is_empty() { Image::zero().terms } else { expected(z, n, d, outer) };
                assert_eq!((&a[k].terms, &b[k].terms, &c[k].terms), (&want, &want, &want), "function {k}, outer {outer}");
            }
            assert_eq!(planned, Planned { separated: functions.len(), ..Planned::default() });
            assert_eq!(known_planned, Planned { known: functions.len(), ..Planned::default() });
            assert!(expanded.iter().all(Option::is_none), "{expanded:?}");
            assert!(fit_points < thiele_points, "{fit_points} points against Thiele's {thiele_points}, outer {outer}");
            assert!(known_points < fit_points, "{known_points} points against {fit_points}, outer {outer}");
        }
    }

    /// A denominator with a factor in both parameters and a factor the
    /// numerator cancels on one line (so the lines' denominators differ):
    /// the fit leaves each to Thiele, which takes the points the fits did not
    /// sample for those functions' targets alone, and the images are exact.
    /// A line most of whose points fail (a lead vanishing there, which fails
    /// the point for every function) leaves every function to Thiele, as do
    /// a wrong known denominator and a numerator of higher degree.
    #[test]
    fn a_mixed_or_unlucky_denominator_or_a_wrong_known_one_falls_back_to_thiele() {
        let q = q1();
        let z = Zp { q };
        let mut draw = Draw(31);
        let separable = (random2(&mut draw, q, [3, 2], 70), vec![([1u16, 0u16], 1u64), ([0, 0], 5)]);
        let functions: Vec<(Poly2, Poly2)> = vec![
            separable.clone(),
            // (x y + 2)(x + 1)
            (random2(&mut draw, q, [2, 2], 70), vec![([2, 1], 1), ([1, 1], 1), ([1, 0], 2), ([0, 0], 2)]),
        ];
        let images_of = |filled: std::result::Result<Filled, String>| match filled {
            Ok(Filled::Images(images)) => images,
            Ok(Filled::Unlucky) => panic!("an unlucky prime"),
            Err(reason) => panic!("no images: {reason}"),
        };
        for outer in [0, 1] {
            let mut plans = vec![Plan::Separated; functions.len()];
            let (filled, planned, _, expanded) = fill_planned(q, &functions, false, outer, &[], false, &mut plans, [3, 3], [2, 2]);
            let images = images_of(filled);
            for (k, (n, d)) in functions.iter().enumerate() {
                assert_eq!(images[k].terms, expected(z, n, d, outer), "function {k}, outer {outer}");
            }
            assert_eq!(planned, Planned { separated: 1, thiele: 1, fallback: 1, known: 0 });
            assert_eq!(plans, vec![Plan::Separated, Plan::Thiele]);
            // The points only Thiele takes expand its function's target.
            assert!(expanded.contains(&Some(vec![1])), "{expanded:?}");
            // Most of the line at the second value of y failing (beside the
            // other parameter's lines): Thiele for both, exactly.
            let poles: Vec<[u16; 2]> = (2..64).map(|i| [i, 1]).collect();
            let mut plans = vec![Plan::Separated; functions.len()];
            let (filled, planned, _, _) = fill_planned(q, &functions, false, outer, &poles, false, &mut plans, [3, 3], [2, 2]);
            let images = images_of(filled);
            for (k, (n, d)) in functions.iter().enumerate() {
                assert_eq!(images[k].terms, expected(z, n, d, outer), "function {k}, outer {outer}, a pole along a line");
            }
            assert_eq!(planned, Planned { thiele: 2, fallback: 2, ..Planned::default() });
        }
        // (x - 3) + 5 (y - y0) over (x - 3)(y - 1): on the line at y0 the
        // numerator cancels x - 3, so the lines' denominators in x differ.
        let mut draw = Draw(99);
        let grid = start_grid(q, false, &mut draw);
        let y0 = grid.values[1][0];
        let n: Poly2 = vec![([1, 0], 1), ([0, 0], z.sub(z.neg(3), z.mul(5, y0))), ([0, 1], 5)];
        let d: Poly2 = vec![([1, 1], 1), ([1, 0], z.neg(1)), ([0, 1], z.neg(3)), ([0, 0], 3)];
        let mut plans = vec![Plan::Separated];
        let (filled, planned, _, _) = fill_planned(q, &[(n.clone(), d.clone())], false, 0, &[], false, &mut plans, [3, 3], [2, 2]);
        let images = images_of(filled);
        assert_eq!(images[0].terms, expected(z, &n, &d, 0));
        assert_eq!(planned.fallback, 1);
        // A wrong known denominator, or a numerator of higher degree than
        // known: Thiele, exactly.
        for outer in [0, 1] {
            let Plan::Known { mut denominator, degrees } = known_of(z, &separable.0, &separable.1, outer) else { unreachable!() };
            for wrong in [0, 1] {
                let plan = if wrong == 0 {
                    let mut denominator = denominator.clone();
                    denominator[0].1 = z.add(denominator[0].1, 1);
                    Plan::Known { denominator, degrees }
                } else {
                    Plan::Known {
                        denominator: std::mem::take(&mut denominator),
                        degrees: [degrees[0] - 1, degrees[1]],
                    }
                };
                let mut plans = vec![plan];
                let (filled, planned, _, _) =
                    fill_planned(q, std::slice::from_ref(&separable), false, outer, &[], false, &mut plans, [0, 0], [0, 0]);
                let images = images_of(filled);
                assert_eq!(images[0].terms, expected(z, &separable.0, &separable.1, outer), "wrong {wrong}, outer {outer}");
                assert_eq!(planned, Planned { thiele: 1, fallback: 1, ..Planned::default() });
            }
        }
        // One parameter: a known denominator fits the numerator alone.
        let univariate: Vec<(Poly2, Poly2)> = vec![(vec![([1, 0], 3), ([4, 0], 2)], vec![([0, 0], 7), ([2, 0], 5)])];
        let mut plans = vec![known_of(z, &univariate[0].0, &univariate[0].1, 1)];
        let (filled, planned, points, _) = fill_planned(q, &univariate, true, 0, &[[2, 0]], false, &mut plans, [0, 0], [0, 0]);
        let images = images_of(filled);
        assert_eq!(images[0].terms, expected(z, &univariate[0].0, &univariate[0].1, 1));
        assert_eq!(planned.known, 1);
        // Degree 4 and two: the corner of 6 values and the failed point.
        assert_eq!(points, 7);
    }

    // ---- Across primes.

    /// The image of `terms` (exact rationals) modulo `q`.
    fn image_of(terms: &[(u8, [u16; 2], rug::Rational)], q: u64) -> Image {
        let z = Zp { q };
        let mut out: Vec<_> = terms.iter().map(|(s, e, r)| (*s, *e, rational_mod(z, r).unwrap())).collect();
        out.sort_unstable();
        Image {
            terms: out,
            outer_points: 5,
            inner_points: 4,
        }
    }

    /// Feeds sampling primes until the lift is done: the primes it took.
    fn lift_all(lift: &mut Lift, terms: &[(u8, [u16; 2], rug::Rational)]) -> usize {
        for (k, q) in sampling_primes().take(MAX_PRIMES * 2).enumerate() {
            lift.feed(&image_of(terms, q), q);
            if lift.done {
                return k + 1;
            }
        }
        panic!("the lift never finished");
    }

    fn big(text: &str) -> rug::Integer {
        text.parse().unwrap()
    }

    /// A product of factors over the rationals by exponents.
    fn expand_factors(factors: &[(Vec<([u16; 2], i64)>, usize)]) -> BTreeMap<[u16; 2], rug::Rational> {
        let mut product: BTreeMap<[u16; 2], rug::Rational> = BTreeMap::from([([0, 0], rug::Rational::from(1))]);
        for (factor, power) in factors {
            for _ in 0..*power {
                let mut next: BTreeMap<[u16; 2], rug::Rational> = BTreeMap::new();
                for (a, x) in &product {
                    for (b, y) in factor {
                        *next.entry([a[0] + b[0], a[1] + b[1]]).or_default() += rug::Rational::from(x * *y);
                    }
                }
                next.retain(|_, r| *r != 0);
                product = next;
            }
        }
        product
    }

    /// `numerator / denominator` normalized as an image's (the
    /// denominator's leading term by the inner parameter, then the outer
    /// one, one), as exact terms.
    fn normalized(
        numerator: &BTreeMap<[u16; 2], rug::Rational>,
        denominator: &BTreeMap<[u16; 2], rug::Rational>,
        outer: usize,
    ) -> Vec<(u8, [u16; 2], rug::Rational)> {
        let inner = 1 - outer;
        let lead = denominator.iter().max_by_key(|(e, _)| (e[inner], e[outer])).unwrap().1.clone();
        numerator
            .iter()
            .map(|(e, r)| (0u8, *e, rug::Rational::from(r / &lead)))
            .chain(denominator.iter().map(|(e, r)| (1u8, *e, rug::Rational::from(r / &lead))))
            .collect()
    }

    /// E9a (Fix C): above 40 degrees the points priced sample the first
    /// prime's points again on the later primes but the last only for the
    /// share of denominators that do not lift factor by factor; none lifted
    /// (or none tried yet) prices as before. D0434's rank-first box (Thiele
    /// lengths 76/31, numerators 37/12, every denominator mixed, 101
    /// degrees, four primes): three grids of the first prime's points before,
    /// one with every denominator lifted.
    #[test]
    fn the_points_priced_above_40_degrees_follow_the_denominators_lifted_factor_by_factor() {
        for (primes, factored, grids) in
            [(4, 0.0, 3), (4, 1.0, 1), (4, 0.5, 2), (2, 0.0, 1), (3, 0.9, 1), (3, 0.4, 2), (5, -1.0, 4), (5, 2.0, 1), (0, 0.0, 1)]
        {
            assert_eq!(factored_grids(primes, factored), grids, "{primes} primes, {factored}");
        }
        assert_eq!(share_of(63, 63), 0.0);
        assert_eq!(share_of(48, 64), 0.75);
        assert_eq!(share_of(0, 1_000), 0.0);
        assert_eq!(share_of(2_000, 1_000), 1.0);
        let d0434 = Probed {
            lengths: [76, 31],
            numerator: [37, 12],
            separated: Some(([19, 9], 1.0)),
            thiele_only: false,
        };
        assert_eq!(primes_estimate(probed_degrees(d0434.lengths, false)), 4);
        let before = points_for(&d0434, false);
        TEST_FACTORED_SHARE.set(Some(1.0));
        let lifted = points_for(&d0434, false);
        TEST_FACTORED_SHARE.set(Some(0.0));
        assert_eq!(points_for(&d0434, false), before);
        TEST_FACTORED_SHARE.set(None);
        assert_eq!(points_for(&d0434, false), before);
        let corner = (37 + 2) * (12 + 2);
        let first = (before.0 - corner - 2 * LANES) / 3;
        assert_eq!(before.0, 3 * first + corner + 2 * LANES);
        assert_eq!(lifted.0, first + 3 * corner + 2 * LANES);
        assert_eq!(3 * lifted.1, before.1);
        // At 40 degrees or fewer the second prime knows the denominators.
        let low = Probed {
            lengths: [30, 10],
            numerator: [10, 3],
            separated: Some(([5, 2], 1.0)),
            thiele_only: false,
        };
        TEST_FACTORED_SHARE.set(Some(1.0));
        let low_lifted = points_for(&low, false);
        TEST_FACTORED_SHARE.set(None);
        assert_eq!(points_for(&low, false), low_lifted);
    }

    /// E9a (Fix C): a denominator whose expansion's coefficients one prime
    /// cannot lift (101 bits and more) lifts factor by factor from that
    /// prime, and the next prime knows it ([`Plan::Known`]); the lift's
    /// own candidate does not. A factor of large coefficients, or one that
    /// splits modulo the prime, does not lift.
    #[test]
    fn a_denominator_lifts_factor_by_factor_from_one_prime() {
        let primes: Vec<u64> = sampling_primes().take(3).collect();
        for outer in [0usize, 1] {
            let denominator = expand_factors(&[
                (vec![([0, 0], 1), ([1, 0], 2)], 20),
                (vec![([0, 0], 3), ([0, 1], 1)], 12),
                (vec![([0, 0], 7), ([1, 0], 1), ([0, 1], -2)], 8),
                (vec![([1, 1], 3), ([0, 0], -5), ([2, 0], 1)], 3),
            ]);
            let numerator = expand_factors(&[(vec![([0, 0], 11), ([2, 1], -4), ([1, 3], 9)], 2)]);
            let bits = denominator.values().map(|r| r.numer().significant_bits() + r.denom().significant_bits()).max().unwrap();
            assert!(bits > 62, "{bits}");
            let terms = normalized(&numerator, &denominator, outer);
            let mut lift = Lift::default();
            lift.feed(&image_of(&terms, primes[0]), primes[0]);
            assert!(lift.wants_factors());
            let z = Zp { q: primes[1] };
            assert!(lift.known(primes[1], false).is_none());
            let image = image_of(&terms, primes[0]);
            let den: Vec<([u16; 2], u64)> = image.terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2)).collect();
            let FactorLift::Lifted(factored) = factor_lift(primes[0], &den, outer, None) else {
                panic!("the factors lift, outer {outer}");
            };
            let exact: Vec<([u16; 2], rug::Rational)> = terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2.clone())).collect();
            assert_eq!(factored, exact, "outer {outer}");
            lift.factored = Some(factored);
            lift.factor_tries = 1;
            assert!(!lift.wants_factors());
            let (known, degrees) = lift.known(primes[1], false).expect("known from the factors");
            let expected: Vec<([u16; 2], u64)> = exact.iter().map(|(e, r)| (*e, rational_mod(z, r).unwrap())).collect();
            assert_eq!(known, expected);
            assert_eq!(degrees, side_degrees(terms.iter().map(|t| (t.0, t.1)), 0));
            // A restarted lift forgets them.
            let bigger: Vec<_> = terms.iter().cloned().chain([(0u8, [9, 9], rug::Rational::from(1))]).collect();
            lift.factor_pending = Some(FactorResidues::default());
            lift.feed(&image_of(&bigger, primes[2]), primes[2]);
            assert!(lift.factored.is_none() && lift.factor_tries == 0 && lift.factor_pending.is_none());
        }
        // A factor of coefficients too large for one prime with 20 bits to
        // spare stays pending, and lifts with the next prime's residues;
        // x^4 + 1 of its power, split modulo every prime, recombines beside
        // it.
        let large = expand_factors(&[
            (vec![([0, 0], 1), ([1, 0], 2)], 3),
            (vec![([1, 1], 1), ([1, 0], 205_891_132_094_649), ([0, 0], 95_367_431_640_625)], 1),
            (vec![([4, 0], 1), ([0, 0], 1)], 1),
        ]);
        let one = BTreeMap::from([([0, 0], rug::Rational::from(1))]);
        let terms = normalized(&one, &large, 0);
        let image = image_of(&terms, primes[0]);
        let den: Vec<([u16; 2], u64)> = image.terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2)).collect();
        let FactorLift::Pending(pending) = factor_lift(primes[0], &den, 0, None) else {
            panic!("the large factor is pending");
        };
        // Only the large factor waits; x + 1/2 lifted.
        assert_eq!(pending.factors.len(), 1);
        assert_eq!(pending.factors[0].0, vec![[0, 0], [1, 0], [1, 1]]);
        assert_eq!(pending.factors[0].3, rug::Integer::from(primes[0]));
        let exact: Vec<([u16; 2], rug::Rational)> = terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2.clone())).collect();
        let next = image_of(&terms, primes[1]);
        let den1: Vec<([u16; 2], u64)> = next.terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2)).collect();
        assert!(matches!(factor_lift(primes[1], &den1, 0, None), FactorLift::Pending(_)));
        assert_eq!(factor_lift(primes[1], &den1, 0, Some(&pending)), FactorLift::Lifted(exact.clone()));
        // Residues of another factor (other terms or power) do not combine.
        let other = FactorResidues {
            factors: vec![(vec![[0, 0], [1, 0], [1, 1]], 2, pending.factors[0].2.clone(), pending.factors[0].3.clone())],
        };
        assert!(matches!(factor_lift(primes[1], &den1, 0, Some(&other)), FactorLift::Pending(_)));
        // Nor do two candidates for one factor.
        let twice = FactorResidues { factors: vec![pending.factors[0].clone(), pending.factors[0].clone()] };
        assert!(matches!(factor_lift(primes[1], &den1, 0, Some(&twice)), FactorLift::Pending(_)));
        // Factors irreducible over the rationals split modulo some primes
        // into factors that do not lift alone: x^2 - 2 where 2 is a square
        // (p = 1 or 7 modulo 8), x^4 + 1 modulo every prime (into two
        // quadratics, or four linear factors where p = 1 modulo 8). The
        // products of the factors of one power that make them up lift, at
        // every prime.
        let split = expand_factors(&[
            (vec![([4, 0], 1), ([0, 0], 1)], 2),
            (vec![([2, 0], 1), ([0, 0], -2)], 1),
            (vec![([1, 0], 1), ([0, 0], 3)], 1),
        ]);
        let terms = normalized(&one, &split, 0);
        let exact: Vec<([u16; 2], rug::Rational)> = terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2.clone())).collect();
        let mut seen = [false; 3];
        for q in sampling_primes().take(40) {
            let image = image_of(&terms, q);
            let den: Vec<([u16; 2], u64)> = image.terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2)).collect();
            assert_eq!(factor_lift(q, &den, 0, None), FactorLift::Lifted(exact.clone()), "{q}");
            seen[match q % 8 {
                1 => 0,
                7 => 1,
                _ => 2,
            }] = true;
        }
        assert_eq!(seen, [true; 3]);
        // A constant or a single term: itself.
        assert_eq!(factor_lift(primes[0], &[([0, 0], 1)], 0, None), FactorLift::Lifted(vec![([0, 0], rug::Rational::from(1))]));
        assert_eq!(factor_lift(primes[0], &[([2, 1], 1)], 0, None), FactorLift::Lifted(vec![([2, 1], rug::Rational::from(1))]));
        assert_eq!(factor_lift(primes[0], &[], 0, None), FactorLift::Failed);
        assert_eq!(factor_lift(primes[0], &[([0, 0], 0)], 0, None), FactorLift::Failed);
        assert_eq!(factor_lift(primes[0], &[([0, 0], primes[0])], 0, None), FactorLift::Failed);
    }

    /// Review E9 L4: a denominator lifted factor by factor from the current
    /// prime is taken only if it is the lift's denominator modulo every
    /// prime so far. A product the current prime cannot tell from the
    /// denominator (a coefficient off by that prime) but an earlier prime
    /// can, a term missing, or a term not invertible modulo the primes, is
    /// not taken.
    #[test]
    fn a_denominator_lifted_factor_by_factor_must_agree_with_the_earlier_primes() {
        let primes: Vec<u64> = sampling_primes().take(2).collect();
        let denominator = expand_factors(&[
            (vec![([0, 0], 1), ([1, 0], 2)], 20),
            (vec![([0, 0], 3), ([0, 1], 1)], 12),
            (vec![([0, 0], 7), ([1, 0], 1), ([0, 1], -2)], 8),
        ]);
        let numerator = expand_factors(&[(vec![([0, 0], 11), ([2, 1], -4)], 1)]);
        let terms = normalized(&numerator, &denominator, 0);
        let exact: Vec<([u16; 2], rug::Rational)> = terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2.clone())).collect();
        assert!(!Lift::default().agrees(&exact), "no prime yet");
        let mut lift = Lift::default();
        lift.feed(&image_of(&terms, primes[0]), primes[0]);
        lift.feed(&image_of(&terms, primes[1]), primes[1]);
        assert!(!lift.done && lift.primes == 2, "the denominator needs more than two primes");
        assert_eq!(lift.modulus, rug::Integer::from(primes[0]) * primes[1]);
        assert!(lift.agrees(&exact));
        // The current prime cannot tell it; the first can.
        let mut shifted = exact.clone();
        shifted[3].1 += rug::Integer::from(primes[1]);
        let z = Zp { q: primes[1] };
        assert_eq!(rational_mod(z, &shifted[3].1), rational_mod(z, &exact[3].1));
        assert!(!lift.agrees(&shifted));
        // A term missing, or one more of a value not zero modulo the primes.
        assert!(!lift.agrees(&exact[1..]));
        let mut more = exact.clone();
        more.push(([40, 40], rug::Rational::from(1)));
        assert!(!lift.agrees(&more));
        // Zero modulo the primes, a term more agrees.
        more.last_mut().unwrap().1 = rug::Rational::from(lift.modulus.clone());
        assert!(lift.agrees(&more));
        // A coefficient whose denominator a prime divides.
        let mut singular = exact.clone();
        singular[0].1 = rug::Rational::from((1, primes[0]));
        assert!(!lift.agrees(&singular));
    }

    /// Review E9 L5: after its fit to a denominator lifted factor by factor
    /// fails, the lift forgets that denominator (and may lift it factor by
    /// factor again, within [`FACTOR_PRIMES`] tries), so the next prime does
    /// not plan a [`Plan::Known`] fit to it again. A denominator its own lift
    /// gives keeps nothing to forget.
    #[test]
    fn a_failed_fit_forgets_the_denominator_lifted_factor_by_factor() {
        let primes: Vec<u64> = sampling_primes().take(2).collect();
        let denominator = expand_factors(&[
            (vec![([0, 0], 1), ([1, 0], 2)], 20),
            (vec![([0, 0], 3), ([0, 1], 1)], 12),
            (vec![([0, 0], 7), ([1, 0], 1), ([0, 1], -2)], 8),
            (vec![([1, 1], 3), ([0, 0], -5), ([2, 0], 1)], 3),
        ]);
        let numerator = expand_factors(&[(vec![([0, 0], 11), ([2, 1], -4)], 1)]);
        let terms = normalized(&numerator, &denominator, 0);
        let exact: Vec<([u16; 2], rug::Rational)> = terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2.clone())).collect();
        let mut lift = Lift::default();
        lift.feed(&image_of(&terms, primes[0]), primes[0]);
        assert!(lift.wants_factors());
        // A wrong product (the fault Known plans make): its fit fails.
        let mut wrong = exact.clone();
        wrong[0].1 += 1;
        lift.factored = Some(wrong);
        lift.factor_tries = 1;
        assert!(lift.known(primes[1], false).is_some());
        assert!(lift.known_fit_failed());
        assert!(lift.factored.is_none());
        assert!(lift.known(primes[1], false).is_none(), "no Known plan from the forgotten product");
        assert!(lift.wants_factors(), "lifted factor by factor again at the next prime");
        assert!(!lift.known_fit_failed(), "nothing more to forget");
        lift.factor_tries = FACTOR_PRIMES;
        assert!(!lift.wants_factors());
        // A denominator its own lift gives: a failed fit keeps the lift.
        let small = expand_factors(&[(vec![([0, 0], 1), ([1, 0], 2)], 2)]);
        let terms = normalized(&numerator, &small, 0);
        let mut own = Lift::default();
        own.feed(&image_of(&terms, primes[0]), primes[0]);
        assert!(!own.own_short() && !own.wants_factors());
        own.factored = Some(terms.iter().filter(|t| t.0 == 1).map(|t| (t.1, t.2.clone())).collect());
        assert!(!own.known_fit_failed());
        assert!(own.factored.is_some());
    }

    #[test]
    fn wang_recovers_small_rationals_and_refuses_large_ones() {
        let q: Vec<u64> = sampling_primes().take(2).collect();
        let m = rug::Integer::from(q[0]) * q[1];
        let r = rug::Rational::from((big("-123456789123"), big("987654323")));
        let a = (r.numer() * rug::Integer::from(r.denom().invert_ref(&m).unwrap())) % &m;
        assert_eq!(wang(&a, &m), Some(r));
        // A numerator beyond sqrt(m / 2).
        let r = rug::Rational::from((rug::Integer::from(1) << 70u32, rug::Integer::from(3)));
        let a = (r.numer() * rug::Integer::from(r.denom().invert_ref(&m).unwrap())) % &m;
        assert_ne!(wang(&a, &m), Some(r));
    }

    #[test]
    fn a_lift_is_taken_only_once_another_prime_confirms_it() {
        let terms = vec![
            (0u8, [0u16, 0u16], rug::Rational::from((3, 7))),
            (1, [1, 0], rug::Rational::from((-5, 11))),
            (1, [2, 0], rug::Rational::from(1)),
        ];
        let mut lift = Lift::default();
        assert_eq!(lift_all(&mut lift, &terms), 2);
        assert_eq!(lift.primes, 2);
        let candidate = lift.candidate.unwrap();
        assert_eq!(candidate, terms.iter().map(|t| t.2.clone()).collect::<Vec<_>>());
    }

    #[test]
    fn large_coefficients_lift_over_several_primes() {
        let huge = rug::Rational::from((big("-170141183460469231731687303715884105727123456789"), big("1180591620717411303424")));
        let terms = vec![
            (0u8, [1u16, 2u16], huge.clone()),
            (0, [0, 0], rug::Rational::from((1, 2))),
            (1, [0, 1], rug::Rational::from(1)),
        ];
        let mut lift = Lift::default();
        let primes = lift_all(&mut lift, &terms);
        assert!(primes >= 4, "{primes}");
        let at = lift.shape.iter().position(|t| *t == (0, [1, 2])).unwrap();
        assert_eq!(lift.candidate.as_ref().unwrap()[at], huge);
        let lifted = Lifted::new(&lift.shape, lift.candidate.as_ref().unwrap());
        // Over Z without a common factor.
        let z = Zp { q: verification_primes().next().unwrap() };
        let point = [12345, 678];
        let value = |r: &rug::Rational| rational_mod(z, r).unwrap();
        let want = z.mul(
            z.add(z.mul(value(&huge), z.mul(point[0], z.mul(point[1], point[1]))), value(&terms[1].2)),
            z.inv(point[1]),
        );
        assert_eq!(lifted.eval(z, &point), Some(want));
        let mut g = rug::Integer::new();
        for (_, c) in lifted.numerator.iter().chain(&lifted.denominator) {
            g.gcd_mut(c);
        }
        assert_eq!(g, 1);
    }

    #[test]
    fn a_premature_lift_is_rejected_by_the_confirming_prime() {
        // v = 1/2 + q1: modulo q1 it is 1/2, which the first lift takes.
        let q = q1();
        let v = rug::Rational::from((rug::Integer::from(1) + rug::Integer::from(q) * 2u32, rug::Integer::from(2)));
        let terms = vec![(0u8, [0u16, 0u16], v.clone()), (1, [0, 0], rug::Rational::from(1))];
        let mut lift = Lift::default();
        lift.feed(&image_of(&terms, q), q);
        assert_eq!(lift.candidate.as_ref().unwrap()[0], rug::Rational::from((1, 2)));
        for q in sampling_primes().skip(1).take(MAX_PRIMES) {
            lift.feed(&image_of(&terms, q), q);
            if lift.done {
                break;
            }
        }
        assert!(lift.done && lift.primes >= 3, "{}", lift.primes);
        assert_eq!(lift.candidate.unwrap()[0], v);
    }

    #[test]
    fn an_unlucky_prime_with_a_smaller_image_is_skipped_and_a_larger_one_restarts() {
        let full = vec![
            (0u8, [1u16, 0u16], rug::Rational::from((2, 3))),
            (0, [0, 0], rug::Rational::from(5)),
            (1, [0, 0], rug::Rational::from(1)),
        ];
        // Modulo the first prime the x term vanished.
        let small = vec![full[1].clone(), full[2].clone()];
        let primes: Vec<u64> = sampling_primes().take(4).collect();
        let mut lift = Lift::default();
        lift.feed(&image_of(&small, primes[0]), primes[0]);
        lift.feed(&image_of(&full, primes[1]), primes[1]);
        assert!(!lift.done);
        assert_eq!(lift.shape.len(), 3);
        // Smaller again: skipped, neither confirming nor combining.
        lift.feed(&image_of(&small, primes[2]), primes[2]);
        assert!(!lift.done);
        assert_eq!(lift.primes, 1);
        lift.feed(&image_of(&full, primes[3]), primes[3]);
        assert!(lift.done);
        // By term order: the constant, then the x term, then the denominator.
        let want = [rug::Rational::from(5), rug::Rational::from((2, 3)), rug::Rational::from(1)];
        assert_eq!(lift.candidate.unwrap(), want);
    }

    #[test]
    fn a_lift_has_a_margin_only_with_bits_to_spare() {
        let q = q1();
        let mut lift = Lift::default();
        assert_eq!(lift.margin(), None);
        let small = vec![
            (0u8, [0u16, 0u16], rug::Rational::from((3, 7))),
            (1, [1, 0], rug::Rational::from((-5, 11))),
            (1, [2, 0], rug::Rational::from(1)),
        ];
        lift.feed(&image_of(&small, q), q);
        // 62 bits less one, less 3 + 4 for -5/11.
        assert_eq!(lift.margin(), Some(54));
        // Thirty bits over thirty bits: the residue of a rational near
        // Wang's bound, as random residues are.
        let wide = vec![
            (0u8, [0u16, 0u16], rug::Rational::from((1_000_000_007, 999_999_937))),
            (1, [0, 0], rug::Rational::from(1)),
        ];
        let mut lift = Lift::default();
        lift.feed(&image_of(&wide, q), q);
        assert!(lift.margin().is_some_and(|m| m < TAIL_MARGIN), "{:?}", lift.margin());
    }

    // ---- End to end: the envelope's rules by reconstruction.

    /// A two-loop sunrise (masses 5, 11, 13; another family than the other
    /// tests' for the kept boxes), with an auxiliary mass when `eta`.
    fn sunrise(eta: Option<Symbol>) -> crate::IntegralFamily {
        let gram = vec![vec![Atom::num(17)]];
        let line = |loops: &[i64], external: &[i64], mass: i64| {
            crate::Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
        };
        let family = crate::IntegralFamily {
            name: "reconstruct_sunrise".into(),
            loops: vec!["k1".into(), "k2".into()],
            external: vec!["p".into()],
            external_gram: gram.clone(),
            propagators: vec![
                line(&[1, 0], &[0], 5),
                line(&[0, 1], &[0], 11),
                line(&[1, 1], &[-1], 13),
                line(&[1, 0], &[1], 0),
                line(&[0, 1], &[1], 0),
            ],
            physical_propagators: 3,
            epsilon: symbol!("reconstruct::eps"),
            dimension: 4,
        };
        match eta {
            Some(eta) => family.deform(eta, &crate::MassMode::Auto).unwrap().0,
            None => family,
        }
    }

    fn targets() -> Vec<crate::Integral> {
        [[3, 2, 1, 0, 0], [2, 2, 2, 0, 0], [2, 1, 1, -2, 0], [1, 2, 2, -1, -1]]
            .iter()
            .map(|p| crate::Integral(p.to_vec()))
            .collect()
    }

    struct Run {
        reduction: crate::Result<crate::reduction::Reduction>,
        stages: Vec<String>,
        descend: bool,
    }

    /// A symbolic-epsilon `per_sector` `masters` envelope call in `mode`
    /// (with `fault`); `cancel_at` cancels when a stage starts with it.
    fn run(family: &crate::IntegralFamily, mode: Mode, fault: Option<Fault>, cancel_at: Option<&'static str>) -> Run {
        let stages = Arc::new(Mutex::new(Vec::new()));
        let record = Arc::clone(&stages);
        let cancellation = crate::CancellationToken::default();
        let token = cancellation.clone();
        let context = crate::RunContext {
            progress: Some(Arc::new(move |event| {
                if let crate::Progress::Stage { name } = event
                    && name.starts_with("envelope")
                {
                    if cancel_at.is_some_and(|c| name.starts_with(c)) {
                        token.cancel();
                    }
                    record.lock().unwrap().push(name);
                }
            })),
            cancellation,
        };
        let backend = crate::RustRedBackend {
            envelope: Some(EnvelopeOptions {
                dots: 0,
                rank: 0,
                widenings: 2,
                max_equations: 3_000_000,
                masters: true,
                per_sector: true,
                ..Default::default()
            }),
            ..Default::default()
        };
        TEST_MODE.set(Some(mode));
        TEST_FAULT.set(fault);
        super::super::RULES.with_borrow_mut(Vec::clear);
        let reduction = backend.reduce(family, &targets(), &context);
        TEST_MODE.set(None);
        TEST_FAULT.set(None);
        let descend = super::super::RULES.with_borrow(|rules| rules.iter().all(|r| r.2));
        let stages = stages.lock().unwrap().clone();
        Run {
            reduction,
            stages,
            descend,
        }
    }

    fn reconstructed(stages: &[String]) -> bool {
        stages.iter().any(|s| s.contains("by F_p reconstruction in"))
    }

    fn declined(stages: &[String]) -> Option<&String> {
        stages.iter().find(|s| s.contains("by F_p reconstruction declined"))
    }

    /// Both reductions reduce every target onto the same masters with equal
    /// coefficients.
    fn assert_equal_values(exact: &crate::reduction::Reduction, other: &crate::reduction::Reduction) {
        for target in targets() {
            let a = exact.expand(&target).unwrap();
            let b = other.expand(&target).unwrap();
            assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{target:?}");
            for (leaf, c) in &a {
                assert!((c - &b[leaf]).together().cancel().is_zero(), "{target:?} -> {leaf:?}");
            }
        }
    }

    /// [`assert_equal_values`], and the reconstruction's conditions are among
    /// the exact replay's.
    fn assert_alike(exact: &crate::reduction::Reduction, other: &crate::reduction::Reduction) {
        assert_equal_values(exact, other);
        for condition in &other.nonzero_conditions {
            assert!(exact.nonzero_conditions.contains(condition), "{condition} not among {:?}", exact.nonzero_conditions);
        }
    }

    #[test]
    fn forced_reconstruction_reduces_like_the_exact_replay_in_one_and_two_parameters() {
        for eta in [None, Some(symbol!("reconstruct::eta"))] {
            let family = sunrise(eta);
            let exact = run(&family, Mode::Off, None, None);
            let forced = run(&family, Mode::Force, None, None);
            eprintln!("{:#?}", forced.stages);
            // A probe over one target: the first prime samples again.
            TEST_PROBE_TARGETS.set(Some(1));
            let partial = run(&family, Mode::Force, None, None);
            TEST_PROBE_TARGETS.set(None);
            // The probe discovers and forms for its own target; the others'
            // support follows once it is taken.
            assert!(partial.stages.iter().any(|s| s.contains("4 targets, the probe's 1 of them onto")), "{:?}", partial.stages);
            assert!(partial.stages.iter().any(|s| s.contains("over 1 of 4 targets (")), "{:?}", partial.stages);
            assert!(
                partial.stages.iter().any(|s| s.contains("F_p reconstruction support: 4 targets onto") && s.contains("for the other 3 targets")),
                "{:?}",
                partial.stages
            );
            assert!(reconstructed(&partial.stages) && partial.descend, "{:?}", partial.stages);
            assert_alike(exact.reduction.as_ref().unwrap(), partial.reduction.as_ref().unwrap());
            assert!(!reconstructed(&exact.stages) && declined(&exact.stages).is_none(), "{:?}", exact.stages);
            assert!(reconstructed(&forced.stages), "{:?}", forced.stages);
            let parameters = if eta.is_some() { "in 2 parameters" } else { "in 1 parameters" };
            assert!(forced.stages.iter().any(|s| s.contains(parameters)), "{:?}", forced.stages);
            assert!(exact.descend && forced.descend);
            assert_alike(&exact.reduction.unwrap(), &forced.reduction.unwrap());
        }
    }

    /// The number before `text` in `line`.
    fn number_before(line: &str, text: &str) -> usize {
        let head = &line[..line.find(text).unwrap_or_else(|| panic!("{text:?} not in {line}"))];
        head.rsplit([' ', '(']).find(|w| !w.is_empty()).unwrap().parse().unwrap_or_else(|_| panic!("{line}"))
    }

    /// E9a (Fix C) end to end, in one and two parameters: with every lift's
    /// own denominator held back (as above 40 degrees), the later primes
    /// fit the numerators to the denominators lifted factor by factor after
    /// the first, and the forced reconstruction reduces like the exact
    /// replay; a denominator with a factor of large coefficients does not
    /// lift and takes Thiele or a separable fit again; held back without the
    /// lifts (`Fault::Known`), no numerator is fitted to a lifted
    /// denominator.
    #[test]
    fn later_primes_fit_the_numerators_to_denominators_lifted_factor_by_factor() {
        let lines = |run: &Run| -> Vec<String> {
            let lines: Vec<String> = run.stages.iter().filter(|s| s.contains("by F_p reconstruction in")).cloned().collect();
            assert!(!lines.is_empty(), "{:?}", run.stages);
            lines
        };
        let total = |run: &Run, text: &str| lines(run).iter().map(|l| number_before(l, text)).sum::<usize>();
        for eta in [None, Some(symbol!("reconstruct::eta"))] {
            let family = sunrise(eta);
            let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
            TEST_KNOWN_MARGIN.set(Some(u32::MAX));
            let factored = run(&family, Mode::Force, None, None);
            let without = run(&family, Mode::Force, Some(Fault::Known), None);
            TEST_KNOWN_MARGIN.set(None);
            for r in [&factored, &without] {
                assert!(reconstructed(&r.stages) && r.descend, "{:?}", r.stages);
                assert_alike(&exact, r.reduction.as_ref().unwrap());
            }
            assert!(total(&factored, " numerators fitted to a lifted denominator") > 0, "{:?}", lines(&factored));
            assert!(lines(&factored).iter().any(|l| l.contains(" denominators lifted factor by factor (")), "{:?}", lines(&factored));
            // Every denominator lifts after the first prime: in one
            // parameter products of linear factors (and one); in two also a
            // quartic in the first parameter, irreducible over the
            // rationals, that splits modulo the primes into two quadratics
            // of coefficients that do not lift alone but recombine. The
            // later primes then sample the corner, fewer points than
            // without the lifts in two parameters.
            let counts: Vec<(usize, usize)> = lines(&factored)
                .iter()
                .flat_map(|l| {
                    l.match_indices(" denominators lifted factor by factor").map(move |(i, _)| {
                        let head = &l[..i];
                        let k = head.rfind(" of ").unwrap();
                        let word = |h: &str| h.rsplit([' ', '(']).next().unwrap().parse::<usize>().unwrap();
                        (word(&head[..k]), word(head))
                    })
                })
                .collect();
            assert!(!counts.is_empty() && counts.iter().all(|(_, wanted)| *wanted > 0), "{counts:?}: {:?}", lines(&factored));
            assert!(counts.iter().all(|(lifted, wanted)| lifted == wanted), "{counts:?}: {:?}", lines(&factored));
            let points = |run: &Run| total(run, " points in ");
            if eta.is_some() {
                assert!(points(&factored) < points(&without), "{:?} against {:?}", lines(&factored), lines(&without));
            }
            assert_eq!(total(&without, " numerators fitted to a lifted denominator"), 0);
            assert!(!lines(&without).iter().any(|l| l.contains("lifted factor by factor")));
        }
    }

    /// E6.2 end to end, in one and two parameters: with the numerator fits
    /// (a later prime fits each numerator to its lifted denominator, and in
    /// two parameters the first prime to the product of the denominator's
    /// parts in one parameter alone) the forced reconstruction reduces like
    /// the exact replay, on fewer points than Thiele alone; and alike when
    /// every lifted denominator is wrong (its fit fails, Thiele takes it),
    /// when none is known, or when none is separable.
    #[test]
    fn numerator_fits_reduce_like_the_exact_replay_on_fewer_points_and_fall_back_alike() {
        let lines = |run: &Run| -> Vec<String> {
            let lines: Vec<String> = run.stages.iter().filter(|s| s.contains("by F_p reconstruction in")).cloned().collect();
            assert!(!lines.is_empty(), "{:?}", run.stages);
            lines
        };
        let total = |run: &Run, text: &str| lines(run).iter().map(|l| number_before(l, text)).sum::<usize>();
        for eta in [None, Some(symbol!("reconstruct::eta"))] {
            let family = sunrise(eta);
            let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
            TEST_THIELE.set(true);
            let thiele = run(&family, Mode::Force, None, None);
            TEST_THIELE.set(false);
            let fits = run(&family, Mode::Force, None, None);
            for r in [&thiele, &fits] {
                assert!(reconstructed(&r.stages) && r.descend, "{:?}", r.stages);
                assert_alike(&exact, r.reduction.as_ref().unwrap());
            }
            let (a, b) = (total(&thiele, " points in "), total(&fits, " points in "));
            assert!(b < a, "{b} points with the fits against {a} by Thiele: {:?}", lines(&fits));
            assert_eq!(total(&thiele, " numerators fitted to a lifted denominator"), 0);
            assert!(total(&fits, " numerators fitted to a lifted denominator") > 0, "{:?}", lines(&fits));
            if eta.is_some() {
                assert!(total(&fits, " to separable ones") > 0, "{:?}", lines(&fits));
                assert!(fits.stages.iter().any(|s| s.contains("separable denominators with numerators of degrees")), "{:?}", fits.stages);
            }
            for fault in [Fault::KnownWrong, Fault::Known, Fault::Mixed] {
                let faulty = run(&family, Mode::Force, Some(fault), None);
                assert!(reconstructed(&faulty.stages) && faulty.descend, "{fault:?}: {:?}", faulty.stages);
                assert_alike(&exact, faulty.reduction.as_ref().unwrap());
                match fault {
                    Fault::KnownWrong => {
                        assert_eq!(total(&faulty, " numerators fitted to a lifted denominator"), 0);
                        assert!(total(&faulty, " of them after a fit") > 0, "{:?}", lines(&faulty));
                    }
                    Fault::Known => assert_eq!(total(&faulty, " numerators fitted to a lifted denominator"), 0),
                    _ => {
                        assert_eq!(total(&faulty, " to separable ones"), 0);
                        assert!(total(&faulty, " numerators fitted to a lifted denominator") > 0);
                    }
                }
            }
        }
    }

    #[test]
    fn the_verification_alone_confirms_a_tail_of_lifts_with_bits_to_spare() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        // Every function is the tail: the verification confirms each lift
        // with bits to spare, the small ones after a single prime.
        TEST_TAIL_SHARE.set(Some(1.0));
        let tail = run(&family, Mode::Force, None, None);
        let wrong = run(&family, Mode::Force, Some(Fault::VerifyTail), None);
        TEST_TAIL_SHARE.set(None);
        let line = tail.stages.iter().find(|s| s.contains("by F_p reconstruction in")).unwrap_or_else(|| panic!("{:?}", tail.stages));
        let number_before = |text: &str| -> usize {
            let head = &line[..line.find(text).unwrap_or_else(|| panic!("{line}"))];
            head.rsplit(' ').find(|w| !w.is_empty()).unwrap().parse().unwrap()
        };
        let functions = number_before(" functions zero)");
        assert!(functions > 0 && number_before(" confirmed by the verification alone") == functions, "{line}");
        assert!(line.contains("functions by primes {1: "), "{line}");
        assert!(tail.descend);
        assert_alike(&exact, &tail.reduction.unwrap());
        assert!(line.contains(", 0 reopened by it;"), "{line}");
        // A wrong lift among them fails the verification, which reopens it:
        // another prime confirms the right one (Review E2b L6).
        assert!(declined(&wrong.stages).is_none(), "{:?}", wrong.stages);
        let lines: Vec<&String> = wrong.stages.iter().filter(|s| s.contains("by F_p reconstruction in")).collect();
        assert!(!lines.is_empty(), "{:?}", wrong.stages);
        for line in lines {
            assert!(line.contains(", 1 reopened by it;"), "{line}");
        }
        assert!(wrong.descend);
        assert_alike(&exact, &wrong.reduction.unwrap());
    }

    #[test]
    fn auto_leaves_a_small_box_to_the_exact_replay_silently() {
        let family = sunrise(None);
        let auto = run(&family, Mode::Auto, None, None);
        assert!(!reconstructed(&auto.stages) && declined(&auto.stages).is_none(), "{:?}", auto.stages);
        assert!(auto.reduction.is_ok());
    }

    #[test]
    fn a_failed_verification_degree_cap_or_missed_leaf_falls_back_to_the_exact_replay() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        for (fault, reason) in [
            (Fault::Verify, "verification: function"),
            (Fault::Degree, "Thiele lengths"),
            (Fault::Support, "a target reaches a leaf outside its support"),
            // Missed by the discovery and the primes (lenient): the
            // verification's replay reaches the leaf.
            (Fault::SupportLate, "verification: a target reaches a leaf outside its support"),
            // The independent check against the modular elimination (H1).
            (Fault::Modular, "the modular elimination: function"),
            // Nothing to reconstruct (Review E2b-r2 L4).
            (Fault::Zero, "every target is zero at the discovery points"),
        ] {
            EXACT_REPLAYS.set(0);
            let faulty = run(&family, Mode::Force, Some(fault), None);
            let line = declined(&faulty.stages).unwrap_or_else(|| panic!("{fault:?}: {:?}", faulty.stages));
            assert!(line.contains(reason) && line.contains("the exact replay forms"), "{line}");
            assert!(EXACT_REPLAYS.get() > 0);
            assert!(!reconstructed(&faulty.stages));
            assert!(faulty.descend);
            assert_alike(&exact, &faulty.reduction.unwrap());
        }
        // A leaf missed while the probe covers one target of four.
        TEST_PROBE_TARGETS.set(Some(1));
        let faulty = run(&family, Mode::Force, Some(Fault::Support), None);
        TEST_PROBE_TARGETS.set(None);
        let line = declined(&faulty.stages).unwrap_or_else(|| panic!("{:?}", faulty.stages));
        assert!(line.contains("a target reaches a leaf outside its support"), "{line}");
        assert_alike(&exact, &faulty.reduction.unwrap());
        // Every probed target zero declines before the others' discovery.
        TEST_PROBE_TARGETS.set(Some(1));
        let zero = run(&family, Mode::Force, Some(Fault::Zero), None);
        TEST_PROBE_TARGETS.set(None);
        let line = declined(&zero.stages).unwrap_or_else(|| panic!("{:?}", zero.stages));
        assert!(line.contains("every probed target is zero at the discovery points"), "{line}");
        assert!(!zero.stages.iter().any(|s| s.contains("F_p reconstruction support:")), "{:?}", zero.stages);
        assert_alike(&exact, &zero.reduction.unwrap());
    }

    /// Review E2b-r2 L4: the check against the modular elimination refuses
    /// a lift that differs at its point, one whose denominator vanishes
    /// there, a nonzero lift onto a leaf the expansion does not reach (zero
    /// at the point, so only that branch catches it) and an expansion
    /// reaching a leaf outside the support; it takes zero lifts onto leaves
    /// the expansion does not reach.
    #[test]
    fn the_modular_check_refuses_differing_vanishing_unreached_and_extra_leaves() {
        let point = [7u64, 0];
        // Terms of one parameter `x`: (exponent, coefficient).
        let lift = |numerator: &[(u16, i64)], denominator: &[(u16, i64)]| {
            let side = |terms: &[(u16, i64)]| terms.iter().map(|&(e, c)| ([e, 0], rug::Integer::from(c))).collect();
            Lifted {
                numerator: side(numerator),
                denominator: side(denominator),
            }
        };
        let constant = |c: i64| lift(&[(0, c)], &[(0, 1)]);
        // Target 0 reaches leaf 2 with 3 and leaf 3 with 5; with `extra`
        // also leaf 4.
        let check = |leaves: Vec<u32>, lifted: &[Lifted], extra: bool, perturb: bool| {
            let support = Support::with_leaves(vec![0], vec![leaves]);
            let expand = |_: &mut Accumulator, target: u32| {
                assert_eq!(target, 0);
                let mut out = vec![(2, 3), (3, 5)];
                if extra {
                    out.push((4, 1));
                }
                out
            };
            check_modular(8, &expand, &|c| format!("#{c}"), &support, lifted, point, 2, &|| Ok(()), perturb).unwrap()
        };
        assert_eq!(check(vec![2, 3], &[constant(3), constant(5)], false, false), Ok(2));
        // A zero lift onto a leaf the expansion does not reach is compared.
        let zero = lift(&[], &[(0, 1)]);
        assert_eq!(check(vec![2, 3, 4], &[constant(3), constant(5), zero], false, false), Ok(3));
        let refused = |result: std::result::Result<usize, String>, reason: &str| {
            let error = result.expect_err(reason);
            assert!(error.contains(reason), "{error}");
        };
        refused(check(vec![2, 3], &[constant(4), constant(5)], false, false), "function 0 (target #0, leaf #2) differs");
        refused(check(vec![2, 3], &[constant(3), constant(5)], false, true), "differs from the modular elimination");
        // 5/(x - 7) at x = 7.
        let pole = lift(&[(0, 5)], &[(1, 1), (0, -7)]);
        refused(check(vec![2, 3], &[constant(3), pole], false, false), "denominator of function 1 (target #0, leaf #3) vanishes");
        // x - 7 is zero at x = 7, but not zero.
        let vanishing = lift(&[(1, 1), (0, -7)], &[(0, 1)]);
        refused(
            check(vec![2, 3, 4], &[constant(3), constant(5), vanishing], false, false),
            "function 2 is a nonzero term of #0 onto #4, which the modular elimination does not reach",
        );
        refused(check(vec![2, 3], &[constant(3), constant(5)], true, false), "#0 reaches #4 at the modular point, outside its support");
    }

    /// An empty program: [`Sampler::run`] needs none.
    fn no_program() -> Program {
        Program {
            leads: Vec::new(),
            uses_start: vec![0],
            uses: Vec::new(),
            starts: vec![0],
            cols: Vec::new(),
            levels: Vec::new(),
            level_work: Vec::new(),
            position: Vec::new(),
            sources: Vec::new(),
            terms_start: vec![0],
            terms: Vec::new(),
            route_leads: Vec::new(),
            route_rows: Vec::new(),
            structural: Vec::new(),
            work: 0,
        }
    }

    /// Review E2b-r2 L6: the reconstruction's threads are helpers of the
    /// fit's shared bound (`with_helpers`): a call runs on at most its
    /// admitted workers, so that a sampler holds at most that many lane
    /// accumulators, returns every helper's thread, and runs on its
    /// caller's thread alone while other calls hold every thread of the
    /// bound; every item runs once either way.
    #[test]
    fn passes_run_on_the_admitted_workers_within_the_shared_helper_bound() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        const CAP: usize = 64;
        super::super::HELPER_POOL.set(Some((&COUNT, CAP)));
        let active = AtomicUsize::new(0);
        let peak = AtomicUsize::new(0);
        let busy = || {
            let now = active.fetch_add(1, Atomic::AcqRel) + 1;
            peak.fetch_max(now, Atomic::AcqRel);
            let until = Instant::now() + Duration::from_micros(20);
            while Instant::now() < until {
                std::hint::spin_loop();
            }
            active.fetch_sub(1, Atomic::AcqRel);
        };
        for (held, admitted) in [(0, 3), (CAP, 3), (0, 1)] {
            COUNT.store(held, Atomic::Release);
            peak.store(0, Atomic::Release);
            let out = par_map(admitted, 3_000, &|| Ok(()), &|i| {
                busy();
                i
            })
            .unwrap();
            assert_eq!(out, (0..3_000).collect::<Vec<_>>());
            let alone = held == CAP || admitted == 1;
            let most = if alone { 1 } else { admitted };
            assert!((1..=most).contains(&peak.load(Atomic::Acquire)), "{held} held, {admitted} admitted");
            assert_eq!(COUNT.load(Atomic::Acquire), held, "every helper returns its thread");
            // A sampler asked for 16 threads on `admitted` workers.
            let (program, support) = (no_program(), Support::with_leaves(Vec::new(), Vec::new()));
            let helpers = AtomicUsize::new(0);
            let sampler = Sampler::<1> {
                program: &program,
                support: &support,
                seeds: &[],
                unknowns: 4,
                workers: admitted,
                n_params: 1,
                check: &|| Ok(()),
                accs: Mutex::new(Vec::new()),
                helpers: &helpers,
            };
            let ran = AtomicUsize::new(0);
            sampler.run(3_000, 16, &Flags::default(), &|_, _| {
                busy();
                ran.fetch_add(1, Atomic::Relaxed);
            });
            assert_eq!(ran.load(Atomic::Acquire), 3_000);
            let accs = sampler.accs.lock().unwrap().len();
            assert!((1..=most).contains(&accs), "{accs} accumulators on {admitted} admitted workers, {held} held");
            // As many helpers as are free start at once; one more may start
            // where a helper ends while work remains.
            let started = helpers.load(Atomic::Acquire);
            assert!(if alone { started == 0 } else { started >= admitted - 1 }, "{started} started, {held} held, {admitted} admitted");
            assert_eq!(COUNT.load(Atomic::Acquire), held);
        }
        COUNT.store(0, Atomic::Release);
        super::super::HELPER_POOL.set(None);
    }

    /// A sampler over no program on `admitted` workers checking `check`.
    fn bare_sampler<'a>(
        program: &'a Program,
        support: &'a Support,
        admitted: usize,
        check: &'a (dyn Fn() -> Result<()> + Sync),
        helpers: &'a AtomicUsize,
    ) -> Sampler<'a, 1> {
        Sampler::<1> {
            program,
            support,
            seeds: &[],
            unknowns: 4,
            workers: admitted,
            n_params: 1,
            check,
            accs: Mutex::new(Vec::new()),
            helpers,
        }
    }

    /// E6.2: a pass's steps run on one gang of threads. Every item of a step
    /// is done before any item of the next starts, a one-thread step runs on
    /// the leader alone, the helpers (of a private count) start once for all
    /// the steps, within the admitted workers, each holding at most one lane
    /// accumulator, and every helper returns its thread.
    #[test]
    fn a_passes_steps_run_in_order_on_one_gang_within_the_admitted_workers() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 64)));
        let items = [700usize, 3, 1_500, 1, 40, 2_000, 0, 900];
        let threads = [4usize, 1, 16, 1, 16, 16, 16, 3];
        let leader = std::thread::current().id();
        for admitted in [1usize, 2, 5] {
            let (program, support) = (no_program(), Support::with_leaves(Vec::new(), Vec::new()));
            let helpers = AtomicUsize::new(0);
            let sampler = bare_sampler(&program, &support, admitted, &|| Ok(()), &helpers);
            let done: Vec<AtomicUsize> = items.iter().map(|_| AtomicUsize::new(0)).collect();
            let early = AtomicUsize::new(0);
            let off_leader = AtomicUsize::new(0);
            let sum = AtomicUsize::new(0);
            let flags = Flags::default();
            let (opened, _) = sampler.steps(&items, &threads, &flags, &|_, s, i| {
                if s > 0 && done[s - 1].load(Atomic::Acquire) != items[s - 1] {
                    early.fetch_add(1, Atomic::Relaxed);
                }
                if threads[s] == 1 && std::thread::current().id() != leader {
                    off_leader.fetch_add(1, Atomic::Relaxed);
                }
                let until = Instant::now() + Duration::from_micros(5);
                while Instant::now() < until {
                    std::hint::spin_loop();
                }
                sum.fetch_add(s * 10_000 + i, Atomic::Relaxed);
                done[s].fetch_add(1, Atomic::AcqRel);
            });
            assert_eq!(opened.len(), items.len());
            let want: usize = items.iter().enumerate().map(|(s, &n)| (0..n).map(|i| s * 10_000 + i).sum::<usize>()).sum();
            assert_eq!(sum.load(Atomic::Acquire), want, "{admitted} admitted");
            for (s, d) in done.iter().enumerate() {
                assert_eq!(d.load(Atomic::Acquire), items[s], "step {s}, {admitted} admitted");
            }
            assert_eq!(early.load(Atomic::Acquire), 0, "an item started before the step before it was done");
            assert_eq!(off_leader.load(Atomic::Acquire), 0, "a one-thread step ran off the leader");
            // One gang: helpers started once for every step, within the
            // admitted workers (a scope per depth would start them per step).
            let started = helpers.load(Atomic::Acquire);
            assert!(started < admitted, "{started} helpers started on {admitted} admitted workers");
            let accs = sampler.accs.lock().unwrap().len();
            assert!((1..=admitted).contains(&accs), "{accs} accumulators on {admitted} admitted workers");
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        }
        super::super::HELPER_POOL.set(None);
    }

    /// E6.2: a cancellation between the gang's steps stops them: no later
    /// step runs, the error is the cancellation, and every helper returns.
    #[test]
    fn a_cancelled_gang_stops_its_steps_and_returns_its_helpers() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 64)));
        let items = [400usize, 400, 400, 400];
        let threads = [4usize, 4, 1, 4];
        let (program, support) = (no_program(), Support::with_leaves(Vec::new(), Vec::new()));
        let helpers = AtomicUsize::new(0);
        let checks = AtomicUsize::new(0);
        let check = || {
            // Cancelled from the second step's chunks on.
            if checks.fetch_add(1, Atomic::AcqRel) >= 70 { Err(crate::Error::Cancelled) } else { Ok(()) }
        };
        let sampler = bare_sampler(&program, &support, 4, &check, &helpers);
        let ran: Vec<AtomicUsize> = items.iter().map(|_| AtomicUsize::new(0)).collect();
        let flags = Flags::default();
        let (opened, _) = sampler.steps(&items, &threads, &flags, &|_, s, _| {
            ran[s].fetch_add(1, Atomic::Relaxed);
        });
        assert!(flags.stop.load(Atomic::Acquire));
        assert!(matches!(flags.error.lock().unwrap().take(), Some(crate::Error::Cancelled)));
        assert!(opened.len() < items.len(), "{} steps opened", opened.len());
        let last = opened.len() - 1;
        assert!(ran[last].load(Atomic::Acquire) < items[last]);
        for r in &ran[last + 1..] {
            assert_eq!(r.load(Atomic::Acquire), 0, "a step after the cancellation ran");
        }
        assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        super::super::HELPER_POOL.set(None);
    }

    /// E6.2: a panic in one of the gang's helpers, or in its leader, stops
    /// the steps and resumes in the caller with its payload, every helper
    /// returning its thread (nothing waits for the panicked thread's items).
    #[test]
    fn a_panic_in_the_gang_resumes_in_the_caller_with_every_helper_returned() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 64)));
        let items = [64usize, 5_000, 64];
        let threads = [4usize, 4, 4];
        for in_helper in [true, false] {
            let (program, support) = (no_program(), Support::with_leaves(Vec::new(), Vec::new()));
            let helpers = AtomicUsize::new(0);
            let sampler = bare_sampler(&program, &support, 4, &|| Ok(()), &helpers);
            let helper_took = AtomicBool::new(false);
            let leader_took = AtomicBool::new(false);
            let later = AtomicUsize::new(0);
            let flags = Flags::default();
            let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                sampler.steps(&items, &threads, &flags, &|_, s, i| {
                    let on_helper = std::thread::current().name().is_some_and(|n| n.starts_with("envelope-fp"));
                    if s == 2 {
                        later.fetch_add(1, Atomic::Relaxed);
                    }
                    if s != 1 {
                        return;
                    }
                    if on_helper {
                        helper_took.store(true, Atomic::Release);
                        if in_helper {
                            panic!("a helper's item {i} panics");
                        }
                    } else if !leader_took.swap(true, Atomic::AcqRel) {
                        // The leader's first item of this step (a helper may
                        // take item 0) waits, at most a minute, until a
                        // helper takes an item of this step.
                        let deadline = Instant::now() + Duration::from_secs(60);
                        while !helper_took.load(Atomic::Acquire) && Instant::now() < deadline {
                            std::thread::sleep(Duration::from_millis(1));
                        }
                        if !in_helper {
                            panic!("the leader's item panics");
                        }
                    }
                });
            }));
            assert!(helper_took.load(Atomic::Acquire), "no helper took an item");
            let payload = outcome.expect_err("the panic resumes in the caller");
            let message = payload
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| payload.downcast_ref::<&str>().map(|s| s.to_string()))
                .unwrap_or_default();
            let want = if in_helper { "a helper's item" } else { "the leader's item panics" };
            assert!(message.contains(want), "{message}");
            assert_eq!(later.load(Atomic::Acquire), 0, "a step after the panic ran");
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        }
        super::super::HELPER_POOL.set(None);
    }

    /// E6.2: the passes on a gang of four workers, every depth a parallel
    /// step, give bit for bit the values of the passes on the calling thread
    /// alone (a digest of every pass's lanes), and the same rules.
    #[test]
    fn passes_on_a_gang_of_workers_are_bit_identical_to_the_passes_on_one_thread() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        let mut digests = Vec::new();
        for (workers, inline) in [(1usize, None), (4, Some(0u64)), (4, None)] {
            super::super::HELPER_POOL.set(Some((&COUNT, 8)));
            TEST_WORKERS.set(Some(workers));
            TEST_INLINE_WORK.set(inline);
            PASS_DIGEST.set(0);
            let forced = run(&family, Mode::Force, None, None);
            digests.push(PASS_DIGEST.get());
            TEST_WORKERS.set(None);
            TEST_INLINE_WORK.set(None);
            super::super::HELPER_POOL.set(None);
            assert!(reconstructed(&forced.stages), "{workers} workers: {:?}", forced.stages);
            assert!(forced.stages.iter().any(|s| s.contains(&format!("; {workers} workers"))), "{:?}", forced.stages);
            assert_alike(&exact, &forced.reduction.unwrap());
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        }
        assert_ne!(digests[0], 0);
        assert!(digests.iter().all(|d| *d == digests[0]), "{digests:?}");
    }

    /// A prime dividing a route row's denominator (`RoutePrime`) and a
    /// prime whose points all fail (`Unlucky`), both the second sampling
    /// prime, are skipped for the next one (Review E2b L5).
    #[test]
    fn a_prime_dividing_a_route_denominator_or_unlucky_is_skipped() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        for fault in [Fault::RoutePrime, Fault::Unlucky] {
            let skipped = run(&family, Mode::Force, Some(fault), None);
            assert!(declined(&skipped.stages).is_none(), "{fault:?}: {:?}", skipped.stages);
            let lines: Vec<&String> = skipped.stages.iter().filter(|s| s.contains("by F_p reconstruction in")).collect();
            assert!(!lines.is_empty(), "{fault:?}: {:?}", skipped.stages);
            for line in lines {
                assert!(line.contains("; 1 primes skipped; images: "), "{fault:?}: {line}");
            }
            assert!(skipped.descend);
            assert_alike(&exact, &skipped.reduction.unwrap());
        }
    }

    /// When the exact replay would not fit, a declined reconstruction
    /// declines the box and never falls back to it (Review E2b H2): the
    /// closure then reduces the targets. A reconstruction that succeeds
    /// still gives the rules.
    #[test]
    fn a_reconstruction_declined_where_the_exact_replay_would_not_fit_declines_the_box() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        TEST_MEMORY_FORCED.set(true);
        for (fault, reason) in [(Fault::Degree, "Thiele lengths"), (Fault::Held, "beyond the memory ceiling")] {
            EXACT_REPLAYS.set(0);
            let forced = run(&family, Mode::Force, Some(fault), None);
            let line = declined(&forced.stages).unwrap_or_else(|| panic!("{fault:?}: {:?}", forced.stages));
            assert!(
                line.contains(reason) && line.contains("the exact replay would not fit") && line.contains("so the box declines"),
                "{line}"
            );
            assert_eq!(EXACT_REPLAYS.get(), 0, "{:?}", forced.stages);
            assert!(!reconstructed(&forced.stages));
            assert_equal_values(&exact, &forced.reduction.unwrap());
        }
        EXACT_REPLAYS.set(0);
        let taken = run(&family, Mode::Force, None, None);
        TEST_MEMORY_FORCED.set(false);
        assert!(reconstructed(&taken.stages), "{:?}", taken.stages);
        assert!(taken.stages.iter().any(|s| s.contains("(it would not fit)")), "{:?}", taken.stages);
        assert_eq!(EXACT_REPLAYS.get(), 0);
        assert_alike(&exact, &taken.reduction.unwrap());
    }

    /// The limits of `auto` (Review E2b M1): the exact replay's time and
    /// its downstream replays, up to the sanity bound (E9a, Fix J; before,
    /// up to the speculative cap, Review E2b-r2 M1) and at least up to the
    /// speculative cap beyond it, or the exact route's total within the
    /// forced cap and the sanity bound when the exact replay would not fit;
    /// passes priced at the structural workers (Review E2b-r2 L3).
    #[test]
    fn the_cost_model_limits_by_the_exact_replay_its_downstream_replays_and_memory() {
        let cores = 16.0 * EFFICIENCY;
        let small = Cost::new(16, 16, 16, 10_000_000, 30, 1_000_000, 1_000_000_000, 28_000_000_000);
        assert!((small.exact_build - (1e7 * EXACT_CPU_PER_WORK / cores + 1e6 * INSERT_PER_TERM)).abs() < 1e-9);
        assert!(!small.memory_forced);
        let saved = |leaves: f64| REPLAYS * REPLAY_PER_TERM_LEAF * (1e6 * leaves - 1e4);
        assert!((small.limit(1, 1e4) - (small.exact_build + saved(1.0))).abs() < 1e-9);
        assert!(small.exact_build + saved(10.0) < SPECULATIVE_SECS);
        assert!((small.limit(10, 1e4) - (small.exact_build + saved(10.0))).abs() < 1e-6);
        assert!(small.limit_reason(10, 1e4).contains("the exact replay's and its downstream replays'"));
        assert!((small.limit(100_000, 1e4) - ABSURD_SECS).abs() < 1e-9);
        let reason = small.limit_reason(100_000, 1e4);
        assert!(reason.contains("downstream replays' up to the sanity bound (the exact route modelled at 1600"), "{reason}");
        // More slots than structural terms onto the leaves save nothing.
        assert_eq!(small.limit(1, 1e9), small.exact_build);
        assert!(small.limit_reason(1, 1e9).ends_with("the exact replay's"));
        // An exact replay beyond the cap still has its downstream savings
        // counted (Review E2b-r2 M1), up to the sanity bound (E9a, Fix J).
        let large = Cost::new(16, 16, 16, 1_000_000_000, 30, 1_000_000, 1_000_000_000, 28_000_000_000);
        assert!(large.exact_build > SPECULATIVE_SECS);
        assert!((large.limit(100_000, 1e4) - ABSURD_SECS).abs() < 1e-9);
        assert!((large.limit(1, 1e4) - (large.exact_build + saved(1.0))).abs() < 1e-9);
        assert!(large.limit_reason(100_000, 1e4).contains("up to the sanity bound"));
        assert_eq!(large.limit(1, 1e9), large.exact_build);
        // An exact replay beyond the sanity bound keeps the speculative cap
        // of downstream savings on top of its own estimate.
        let huge = Cost::new(16, 16, 16, 10_000_000_000, 30, 1_000_000, 1_000_000_000, 28_000_000_000);
        assert!(huge.exact_build > ABSURD_SECS);
        assert!((huge.limit(100_000, 1e4) - (huge.exact_build + SPECULATIVE_SECS)).abs() < 1e-9);
        // Beyond 85% of the ceiling the exact replay would not fit.
        let forced = Cost::new(16, 16, 16, 10_000_000, 30, 40_000_000, 1_000_000_000, 28_000_000_000);
        assert!(forced.memory_forced);
        assert_eq!(forced.limit(1, 1.0), FORCED_SECS);
        assert!(forced.limit_reason(1, 1.0).contains("1800 s, the cap when the exact replay would not fit"));
        // ... up to the exact route's total within the sanity bound.
        assert!((forced.limit(4, 1.0) - (forced.exact_build + forced.downstream(4, 1.0))).abs() < 1e-9);
        assert!(forced.limit(4, 1.0) > FORCED_SECS);
        assert!(forced.limit_reason(4, 1.0).contains("the exact route's modelled total when the exact replay would not fit"));
        assert_eq!(forced.limit(100, 1.0), ABSURD_SECS);
        assert!(forced.limit_reason(100, 1.0).contains("7200 s, the sanity bound when the exact replay would not fit"));
        // A pass, and the points priced: two primes' grids and the
        // verification's.
        let pass = (1e9 * FORM_CPU_PER_ENTRY + 1e8 * EXPAND_CPU_PER_ENTRY) / cores + 100.0 * PASS_PER_DEPTH;
        assert!((small.pass_price(1e9, 1e8, 100).of(1.0) - pass).abs() < 1e-9);
        // Passes on fewer structural workers cost more; the exact replay
        // keeps the fit's.
        let narrow = Cost::new(16, 4, 16, 10_000_000, 30, 1_000_000, 1_000_000_000, 28_000_000_000);
        assert_eq!(narrow.exact_build, small.exact_build);
        let pass4 = (1e9 * FORM_CPU_PER_ENTRY + 1e8 * EXPAND_CPU_PER_ENTRY) / (4.0 * EFFICIENCY) + 100.0 * PASS_PER_DEPTH;
        assert!((narrow.pass_price(1e9, 1e8, 100).of(1.0) - pass4).abs() < 1e-9);
        // The structural workers: what fits beside the fixed bytes, at least
        // one, at most the fit's.
        assert_eq!(structural_workers(16, 100, 10, 1_000), 16);
        assert_eq!(structural_workers(16, 100, 100, 1_000), 9);
        assert_eq!(structural_workers(16, 2_000, 100, 1_000), 1);
        // With the numerator fits off, two Thiele grids.
        let off = |lengths: [usize; 2]| Probed {
            lengths,
            thiele_only: true,
            ..Probed::default()
        };
        assert_eq!(points_for(&off([10, 4]), false), (2 * 12 * 5 + 2 * LANES, 0, 0.0));
        assert_eq!(points_for(&off([4, 10]), false), (2 * 12 * 5 + 2 * LANES, 0, 0.0));
        assert_eq!(points_for(&off([10, 1]), true), (2 * 12 + 2 * LANES, 0, 0.0));
        // E6.2: the first prime samples the probe's lines (two of 10 and two
        // of 4 points, 24 in all) and the separable numerators' corner of 5 x
        // 3 (3 more), the second the numerators' corner of 5 x 3; a share of
        // targets with a function not separable takes the Thiele grid.
        assert_eq!(region_points([10, 4], [5, 3]), 27);
        let probed = Probed {
            lengths: [10, 4],
            numerator: [3, 1],
            separated: Some(([3, 1], 0.0)),
            thiele_only: false,
        };
        assert_eq!(points_for(&probed, false), (27 + 15 + 2 * LANES, 0, 0.0));
        let mixed = Probed {
            separated: Some(([3, 1], 0.25)),
            ..probed
        };
        assert_eq!(points_for(&mixed, false), (27 + 15 + 2 * LANES, 12 * 5, 0.25));
        // None separable: the Thiele grid, then the corner.
        let none = Probed { separated: None, ..probed };
        assert_eq!(points_for(&none, false), (12 * 5 + 15 + 2 * LANES, 0, 0.0));
        // One parameter: Thiele, then the numerator of degree 4.
        let one = Probed {
            lengths: [10, 1],
            numerator: [4, 0],
            separated: None,
            thiele_only: false,
        };
        assert_eq!(points_for(&one, true), (12 + 6 + 2 * LANES, 0, 0.0));
    }

    /// Measured-pass pricing (E6b): once two probe passes are timed at
    /// `MEASURED_PASS_FLOOR` or more a full pass and `MEASURED_PROBE_FLOOR`
    /// or more together (E7.3), the reconstruction's passes are priced at
    /// the measured formation and the measured expansion scaled from the
    /// probe's targets to all of them; fewer passes, or tiny, zero or
    /// non-finite timings, keep the model's price.
    #[test]
    fn measured_passes_price_the_reconstruction_with_the_expansion_scaled_to_every_target() {
        let timed = |passes: usize, form: f64, expand: f64| Timing {
            passes,
            form_secs: passes as f64 * form,
            expand_secs: passes as f64 * expand,
            ..Timing::default()
        };
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs().max(1.0);
        // D2603 part0 (E6b): the model priced a pass at 12.66 s; the probe
        // measured 2.68 s of formation and 1.09 s of expansion over 256 of
        // its 1,135 targets, 3.77 s, and a full pass forms the same pivots
        // and expands 1,135 / 256 times as many targets.
        let model = PassPrice {
            form: 10.0,
            expand: 2.66,
            measured: false,
        };
        let scale = 1135.0 / 256.0;
        let d2603 = PassPrice::measured(model, &timed(16, 2.68, 1.09), scale);
        assert!(d2603.measured, "{d2603:?}");
        assert!(close(d2603.form, 2.68) && close(d2603.expand, 1.09 * scale), "{d2603:?}");
        assert!(close(d2603.of(1.0), 2.68 + 1.09 * 1135.0 / 256.0), "{d2603:?}");
        // A pass expanding only the targets left to Thiele: their share of
        // the scaled expansion.
        assert!(close(d2603.of(0.25), 2.68 + 0.25 * 1.09 * scale));
        // Every target probed: the expansion as measured.
        assert!(close(PassPrice::measured(model, &timed(16, 2.68, 1.09), 1.0).of(1.0), 3.77));
        // The reconstruction: ceil(N / 8) full passes, ceil(N_T / 8) Thiele
        // passes; at the measured rate D2603's 294 points cost 37 passes of
        // 7.51 s instead of 12.66 s.
        let points = (294, 20, 0.25);
        assert!(close(d2603.reconstruction(points), 37.0 * d2603.of(1.0) + 3.0 * d2603.of(0.25)));
        assert!(close(model.reconstruction(points), 37.0 * 12.66 + 3.0 * (10.0 + 0.25 * 2.66)));
        assert!(d2603.reconstruction(points) < 0.6 * model.reconstruction(points));
        // D0434's rank outlier (E6b, Option B): one target, priced 25.89 s
        // a pass, measured 49.58 s of formation and 0.59 s of expansion. Its
        // 400 points fit the 1,800 s cap when priced, not when measured.
        let outlier_model = PassPrice {
            form: 25.0,
            expand: 0.89,
            measured: false,
        };
        let outlier = PassPrice::measured(outlier_model, &timed(16, 49.58, 0.59), 1.0);
        assert!(outlier.measured && close(outlier.of(1.0), 50.17), "{outlier:?}");
        assert!(outlier_model.reconstruction((400, 0, 0.0)) < FORCED_SECS);
        assert!(outlier.reconstruction((400, 0, 0.0)) > FORCED_SECS);
        // Fewer than two passes: the model's price.
        assert_eq!(PassPrice::measured(model, &timed(0, 0.0, 0.0), scale), model);
        assert_eq!(PassPrice::measured(model, &timed(1, 2.68, 1.09), scale), model);
        assert!(PassPrice::measured(model, &timed(MEASURED_PASSES, 2.68, 1.09), scale).measured);
        // Tiny and zero passes (the tests' micro-second passes) keep it, so
        // their estimates stay deterministic; the floor is on a full pass,
        // whose scaled expansion can cross it.
        assert_eq!(PassPrice::measured(model, &timed(16, 1e-4, 1e-5), scale), model);
        assert_eq!(PassPrice::measured(model, &timed(16, 0.0, 0.0), scale), model);
        assert_eq!(PassPrice::measured(model, &timed(4, 0.99 * MEASURED_PASS_FLOOR, 0.0), 1.0), model);
        assert!(PassPrice::measured(model, &timed(4, MEASURED_PASS_FLOOR, 0.0), 1.0).measured);
        assert_eq!(PassPrice::measured(model, &timed(4, 0.01, 0.005), 1.0), model);
        assert!(PassPrice::measured(model, &timed(4, 0.01, 0.005), 4.0).measured);
        // The probe's passes together: two of 0.02 s are not enough, three
        // are.
        assert_eq!(PassPrice::measured(model, &timed(2, MEASURED_PASS_FLOOR, 0.0), 1.0), model);
        assert!(PassPrice::measured(model, &timed(3, MEASURED_PASS_FLOOR, 0.0), 1.0).measured);
        // Non-finite or negative timings: the model's price.
        assert_eq!(PassPrice::measured(model, &timed(4, f64::NAN, 1.0), 1.0), model);
        assert_eq!(PassPrice::measured(model, &timed(4, f64::INFINITY, 1.0), 1.0), model);
        assert_eq!(PassPrice::measured(model, &timed(4, 2.0, -1.0), 1.0), model);
        // The model's price by its parts: a Thiele pass is the pass of its
        // share of the expansion entries.
        let cost = Cost::new(16, 16, 16, 10_000_000, 30, 1_000_000, 1_000_000_000, 28_000_000_000);
        let price = cost.pass_price(1e9, 1e8, 100);
        assert!(!price.measured);
        assert!(close(price.of(0.25), cost.pass_price(1e9, 0.25e8, 100).of(1.0)));
        assert!(close(price.of(0.0), cost.pass_price(1e9, 0.0, 100).of(1.0)));
        // What the probe's stage line says.
        assert_eq!(
            d2603.describe(true, 1135),
            format!(
                "priced at {:.2} s a full pass from the measured passes, the expansion scaled to all 1135 targets",
                d2603.of(1.0)
            )
        );
        assert_eq!(outlier.describe(false, 1), "priced at 50.17 s a full pass from the measured passes");
        assert_eq!(model.describe(true, 1135), "priced at 12.66 s a full pass by the model");
    }

    /// The probe's passes price a run's estimate: every pass measured at 2 s
    /// of formation and 1 s of expansion over the probe's one of four
    /// targets is a full pass of 2 + 4 x 1 s, and the estimate is the
    /// points' passes at that price; the clock's passes keep the model's
    /// price. The stage line names the governor's memory
    /// ceiling (Review E5 L5).
    #[test]
    fn a_probe_prices_the_reconstruction_from_its_measured_passes() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        let probe_line = |run: &Run| -> String {
            let line = run.stages.iter().find(|s| s.contains("F_p reconstruction probe:"));
            line.cloned().unwrap_or_else(|| panic!("{:?}", run.stages))
        };
        TEST_PROBE_TARGETS.set(Some(1));
        TEST_PASS_SECS.set(Some((2.0, 1.0)));
        let measured = run(&family, Mode::Force, None, None);
        TEST_PASS_SECS.set(None);
        let clock = run(&family, Mode::Force, None, None);
        TEST_PROBE_TARGETS.set(None);
        let ceiling = format!("of a {:.1} GB ceiling", gb(memory_ceiling(0) as f64));
        for r in [&measured, &clock] {
            assert!(reconstructed(&r.stages) && r.descend, "{:?}", r.stages);
            assert_alike(&exact, r.reduction.as_ref().unwrap());
            assert!(
                r.stages.iter().any(|s| s.contains("reconstructing target rules over F_p") && s.contains(&ceiling)),
                "{ceiling}: {:?}",
                r.stages
            );
        }
        let line = probe_line(&measured);
        assert!(
            line.contains("over 1 of 4 targets (")
                && line.contains("measured formation 2.00 s and expansion 1.00 s a pass, priced at 6.00 s a full pass from the measured passes, the expansion scaled to all 4 targets)"),
            "{line}"
        );
        let points = number_before(&line, " points over ");
        let secs = number_before(&line, " s against a limit");
        if line.contains("(0% of the probed targets with one not separable)") {
            assert_eq!(secs, points.div_ceil(LANES) * 6, "{line}");
        } else {
            assert!(secs >= points.div_ceil(LANES) * 2, "{line}");
        }
        // The clock's passes never price a test's run ([`clock_prices`]),
        // however slow the host: the model's price.
        let line = probe_line(&clock);
        assert!(line.contains("a full pass by the model)"), "{line}");
    }

    /// The exact replay is priced by its formation's depth (E7 merge): its
    /// work at the linear price up to 45 depths, then weighed by
    /// `(depths / 45) ^ 4.85` up to 105 depths. D2603's 297-target child
    /// box (E7a: 16,292,395 work over 102 depths, 331,797 structural terms,
    /// 108 leaves) was priced 24 s and replayed in 1,265.5 s; its F_p
    /// reconstruction, priced 774 s (768 s in int6), was declined against a
    /// limit of 597 s. Priced by its depths, its exact replay is about
    /// 1,230 s and the limit about 1,800 s, which takes the reconstruction;
    /// a box of the same work within 45 depths keeps its price and its
    /// decision. The work of a box skipped as small is weighed alike.
    #[test]
    fn the_exact_replay_is_priced_by_its_formation_depth() {
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs().max(1.0);
        for depths in [0, 1, 25, 41, EXACT_FLAT_DEPTHS] {
            assert_eq!(exact_depth_factor(depths), 1.0, "{depths}");
        }
        let at = exact_depth_factor;
        assert!(at(46) > 1.0 && at(46) < 1.15, "{}", at(46));
        assert!((5.5..6.5).contains(&at(65)), "{}", at(65));
        assert!((50.0..56.0).contains(&at(102)), "{}", at(102));
        assert!((1..=EXACT_DEPTH_CAP + 10).all(|d| at(d + 1) >= at(d)), "monotone");
        assert_eq!(at(EXACT_DEPTH_CAP), at(EXACT_DEPTH_CAP + 1));
        assert_eq!(at(EXACT_DEPTH_CAP), at(10_000));
        assert!(at(EXACT_DEPTH_CAP) < 65.0);
        // D2603's 297-target child, on a free fit of 16 workers.
        let (work, terms, state, ceiling) = (16_292_395u64, 331_797usize, 200_000_000usize, 28_000_000_000usize);
        let (leaves, slots) = (108usize, 13_858.0 * 297.0 / 256.0);
        let cost = |depths: usize, available: usize| Cost::new(16, 16, available, work, depths, terms, state, ceiling);
        let (shallow, deep) = (cost(45, 16), cost(102, 16));
        let insert = terms as f64 * INSERT_PER_TERM;
        let linear = work as f64 * EXACT_CPU_PER_WORK / (16.0 * EFFICIENCY);
        assert!(close(shallow.exact_build, linear + insert) && close(cost(25, 16).exact_build, shallow.exact_build));
        assert!((23.0..26.0).contains(&shallow.exact_build), "{}", shallow.exact_build);
        assert!(close(deep.exact_build, linear * at(102) + insert));
        assert!((1_150.0..1_350.0).contains(&deep.exact_build), "{}", deep.exact_build);
        let (low, high) = (shallow.limit(leaves, slots), deep.limit(leaves, slots));
        assert!((590.0..605.0).contains(&low), "{low}");
        assert!((1_700.0..1_950.0).contains(&high), "{high}");
        // Its F_p price: declined at the linear price, taken at the depths'.
        let fp = 774.0;
        assert!(fp > low && fp <= high, "{low} {fp} {high}");
        // Saturated (one thread free): the latency grows alike.
        let busy = cost(102, 1);
        assert!(busy.saturated());
        assert!(close(busy.exact_latency, linear * 16.0 * EFFICIENCY * at(102) + insert));
        assert!(busy.latency(leaves, slots) > cost(45, 1).latency(leaves, slots) * 40.0);
        // Its limit stops at the sanity bound (Review E9 L6).
        assert!(busy.latency(leaves, slots) > ABSURD_SECS);
        assert_eq!(busy.limit(leaves, slots), ABSURD_SECS);
        assert!(close(cost(45, 1).limit(leaves, slots), cost(45, 1).latency(leaves, slots)));
        // The stage line says why.
        assert!(deep.depth_note().contains("times its work's price for its 102 formation depths"), "{}", deep.depth_note());
        assert_eq!(shallow.depth_note(), "");
        // Small boxes: the skip weighs the work by its depths.
        assert!(small_box(4_999, 4_999_999, 45));
        assert!(!small_box(5_000, 1, 0));
        assert!(!small_box(10, 5_000_000, 0));
        assert!(small_box(1_000, 1_000_000, 50) && !small_box(1_000, 1_000_000, 80));
        assert!(!small_box(1_000, 4_000_000, 102));
    }

    /// E7.3: a fit whose other samples hold most of the envelopes' helper
    /// threads limits a reconstruction by the latency of a sample waiting
    /// on the box: the exact replay on the threads free and one sample's
    /// share of the downstream replays, the passes priced on those threads.
    /// D2603's 297-target child (int6): an exact replay of about 24 s on 16
    /// workers and 576 s of downstream replays, a limit of about 600 s that
    /// took an estimate of 324 s; on one thread free the limit is about
    /// 278 s. Half the workers free or more keeps the total limit.
    #[test]
    fn a_saturated_fit_limits_the_reconstruction_by_a_waiting_samples_latency() {
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs().max(1.0);
        let (work, terms, state) = (15_000_000u64, 1_000_000usize, 1_000_000_000usize);
        let cost = |available: usize| Cost::new(16, 16, available, work, 30, terms, state, 28_000_000_000);
        let (free, half, busy) = (cost(16), cost(8), cost(1));
        assert!(!free.saturated() && !half.saturated() && busy.saturated());
        assert!(cost(7).saturated());
        let (leaves, slots) = (36, 1e4);
        let insert = terms as f64 * INSERT_PER_TERM;
        let exact16 = work as f64 * EXACT_CPU_PER_WORK / (16.0 * EFFICIENCY) + insert;
        let exact1 = work as f64 * EXACT_CPU_PER_WORK + insert;
        let downstream = REPLAYS * REPLAY_PER_TERM_LEAF * (terms as f64 * leaves as f64 - slots);
        assert!(close(free.exact_build, exact16) && close(busy.exact_build, exact16));
        assert!(close(busy.exact_latency, exact1) && close(free.exact_latency, exact16));
        let total = exact16 + downstream.min(SPECULATIVE_SECS);
        assert!(close(free.limit(leaves, slots), total) && close(half.limit(leaves, slots), total));
        let latency = exact1 + downstream.min(SPECULATIVE_SECS) / REPLAYS;
        assert!(close(busy.limit(leaves, slots), latency), "{} {latency}", busy.limit(leaves, slots));
        assert!((570.0..600.0).contains(&total) && (270.0..290.0).contains(&latency), "{total} {latency}");
        // The int6 estimate of 324 s: taken on a free fit, declined on a
        // saturated one.
        assert!(324.0 <= free.limit(leaves, slots) && 324.0 > busy.limit(leaves, slots));
        let reason = busy.limit_reason(leaves, slots);
        assert!(reason.contains("a waiting sample's latency on 1 of 16 threads free"), "{reason}");
        assert!(!free.limit_reason(leaves, slots).contains("latency"));
        // The latency may exceed the total: a saturated exact replay on one
        // thread waits longer than the fit's whole replay.
        let (none, none_busy) = (free.limit(1, 1e9), busy.limit(1, 1e9));
        assert!(close(none, exact16) && close(none_busy, exact1) && none_busy > none);
        // Review E9 L6: the latency is capped at the sanity bound, as the
        // total is.
        let many = 100_000_000;
        assert!(busy.latency(many, 0.0) > 2.0 * ABSURD_SECS, "{}", busy.latency(many, 0.0));
        assert_eq!(busy.limit(many, 0.0), ABSURD_SECS);
        let capped = busy.limit_reason(many, 0.0);
        assert!(capped.contains("a waiting sample's latency") && capped.contains("up to the sanity bound"), "{capped}");
        assert!(!reason.contains("sanity bound"), "{reason}");
        // The passes are priced on the threads free, the structural workers
        // at most.
        let pass = |cost: &Cost| cost.pass_price(1e9, 1e8, 100).of(1.0);
        assert!(close(pass(&half), pass(&free)));
        let one = (1e9 * FORM_CPU_PER_ENTRY + 1e8 * EXPAND_CPU_PER_ENTRY) / 1.0 + 100.0 * PASS_PER_DEPTH;
        assert!(close(pass(&busy), one), "{} {one}", pass(&busy));
        // The memory-forced limit stands either way: here the exact route's
        // 23,040 s of downstream replays, within the sanity bound.
        let forced = Cost::new(16, 16, 1, work, 30, 40_000_000, state, 28_000_000_000);
        assert_eq!(forced.limit(leaves, slots), ABSURD_SECS);
        assert_eq!(forced.limit(1, 1e9), FORCED_SECS);
        // The threads free: the caller's and the free helpers, within the
        // fit's workers.
        TEST_FREE_HELPERS.set(Some(3));
        assert_eq!(available_threads(16), 4);
        assert_eq!(available_threads(2), 2);
        TEST_FREE_HELPERS.set(None);
        assert_eq!(available_threads(16), 16);
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 15)));
        COUNT.store(12, Atomic::Release);
        assert_eq!(super::super::free_helpers(16), 3);
        assert_eq!(super::super::free_helpers(8), 0);
        COUNT.store(0, Atomic::Release);
        assert_eq!(super::super::free_helpers(8), 7);
        super::super::HELPER_POOL.set(None);
    }

    /// The probe's stage lines name the threads free and the primes priced,
    /// and a saturated fit's limit (E7.3).
    #[test]
    fn a_probe_on_a_saturated_fit_names_the_threads_free_and_its_latency_limit() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        TEST_WORKERS.set(Some(8));
        TEST_FREE_HELPERS.set(Some(2));
        let busy = run(&family, Mode::Force, None, None);
        TEST_FREE_HELPERS.set(None);
        TEST_WORKERS.set(None);
        assert!(reconstructed(&busy.stages), "{:?}", busy.stages);
        assert_alike(&exact, &busy.reduction.unwrap());
        assert!(busy.stages.iter().any(|s| s.contains("; 8 workers, 3 threads free")), "{:?}", busy.stages);
        let probe = busy.stages.iter().find(|s| s.contains("F_p reconstruction probe:")).expect("a probe");
        assert!(probe.contains(" points over 2 primes, estimated "), "{probe}");
        assert!(probe.contains("a waiting sample's latency on 3 of 8 threads free"), "{probe}");
    }

    /// E7.3: the primes a reconstruction is priced at grow with the probed
    /// degrees, two up to 45 and one more for every 45 beyond; above 40
    /// degrees every prime but the last samples the first prime's points.
    /// Calibrated on int6's 16 production boxes: D2603's 297-target child
    /// (103 degrees, 4 primes, 7,045 points; priced at 3,085 by two primes)
    /// and D0247's `efdc98c98956` (85 degrees, 3 primes, 4,463 points;
    /// priced at 2,640). D2603's declined 2-target child (Thiele lengths
    /// 66/43) is priced at four primes.
    #[test]
    fn the_primes_and_points_priced_grow_with_the_probed_degrees() {
        assert_eq!(probed_degrees([10, 4], false), 8);
        assert_eq!(probed_degrees([10, 1], true), 7);
        assert_eq!(probed_degrees([66, 43], false), 103);
        assert_eq!(probed_degrees([2, 0], false), 0);
        for (degrees, primes) in
            [(0, 2), (11, 2), (32, 2), (45, 2), (46, 3), (57, 3), (85, 3), (90, 3), (91, 4), (103, 4), (135, 4), (136, 5)]
        {
            assert_eq!(primes_estimate(degrees), primes, "{degrees} degrees");
        }
        assert_eq!(primes_estimate(10_000), MAX_PRIMES);
        // Few degrees: the first prime's points and a corner.
        let low = Probed {
            lengths: [20, 15],
            numerator: [8, 6],
            separated: Some(([8, 6], 0.1)),
            thiele_only: false,
        };
        assert_eq!(probed_degrees(low.lengths, false), 29);
        let (first, corner) = (region_points([20, 15], [10, 8]), 10 * 8);
        assert_eq!(points_for(&low, false), (first + corner + 2 * LANES, 22 * 16, 0.1));
        // Many: every prime but the last samples the first's points, lines
        // and Thiele share alike.
        let high = Probed {
            lengths: [66, 43],
            numerator: [32, 19],
            separated: Some(([15, 7], 1.0)),
            thiele_only: false,
        };
        let (first, corner, thiele) = (region_points([66, 43], [17, 9]), 34 * 21, 68 * 44);
        assert_eq!(points_for(&high, false), (3 * first + corner + 2 * LANES, 3 * thiele, 1.0));
        let univariate = Probed {
            lengths: [60, 1],
            numerator: [30, 0],
            separated: None,
            thiele_only: false,
        };
        assert_eq!(points_for(&univariate, true), (2 * 62 + 32 + 2 * LANES, 0, 0.0));
        let off = Probed {
            lengths: [66, 43],
            thiele_only: true,
            ..Probed::default()
        };
        assert_eq!(points_for(&off, false), (4 * thiele + 2 * LANES, 0, 0.0));
    }

    /// E7.3: a child box of short passes is priced at its measured passes.
    /// D2603's 2-target child (int6, Thiele lengths 66/43): 27 probe passes
    /// of 0.05 s, priced at 0.31 s by the model under the old 0.5 s floor,
    /// an estimate of 158 s against a limit of 132 s, declined. Measured,
    /// even at the four primes its 103 degrees now price, it fits.
    #[test]
    fn short_measured_passes_price_a_child_box_without_a_false_decline() {
        let model = PassPrice {
            form: 0.30,
            expand: 0.01,
            measured: false,
        };
        let timing = Timing {
            passes: 27,
            form_secs: 27.0 * 0.05,
            expand_secs: 27.0 * 0.004,
            ..Timing::default()
        };
        let measured = PassPrice::measured(model, &timing, 1.0);
        assert!(measured.measured, "{measured:?}");
        let child = Probed {
            lengths: [66, 43],
            numerator: [32, 19],
            separated: Some(([15, 7], 1.0)),
            thiele_only: false,
        };
        let points = points_for(&child, false);
        let limit = 132.0;
        assert!(model.reconstruction(points) > limit, "{}", model.reconstruction(points));
        assert!(measured.reconstruction(points) < limit, "{}", measured.reconstruction(points));
        // In a run: short injected passes price the estimate, and auto takes
        // what fits.
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        TEST_PASS_SECS.set(Some((0.03, 0.005)));
        let short = run(&family, Mode::Force, None, None);
        TEST_PASS_SECS.set(None);
        let probe = short.stages.iter().find(|s| s.contains("F_p reconstruction probe:")).expect("a probe");
        assert!(probe.contains("from the measured passes"), "{probe}");
        assert_alike(&exact, &short.reduction.unwrap());
    }

    /// E7.6: a reconstruction running its passes four at a time (the
    /// probe's batches doubling up to four) samples, at every point both
    /// runs sampled, bit for bit the values of one pass at a time, and gives
    /// the same rules; every helper returns its thread.
    #[test]
    fn passes_run_at_once_are_bit_identical_to_passes_one_at_a_time() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        let mut sampled = Vec::new();
        for width in [1usize, 4] {
            super::super::HELPER_POOL.set(Some((&COUNT, 8)));
            TEST_WORKERS.set(Some(4));
            TEST_WIDTH.set(Some(width));
            WIDEST.set(0);
            SAMPLED.with(|s| s.borrow_mut().clear());
            let forced = run(&family, Mode::Force, None, None);
            let widest = WIDEST.get();
            TEST_WIDTH.set(None);
            TEST_WORKERS.set(None);
            super::super::HELPER_POOL.set(None);
            assert!(reconstructed(&forced.stages), "{width}: {:?}", forced.stages);
            assert_alike(&exact, &forced.reduction.unwrap());
            assert_eq!(widest, width, "the widest batch");
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
            sampled.push(SAMPLED.with(|s| std::mem::take(&mut *s.borrow_mut())));
        }
        let (one, four) = (&sampled[0], &sampled[1]);
        let common: Vec<_> = one.keys().filter(|k| four.contains_key(k)).collect();
        // The probe's first batch is the same pass in both; later points
        // follow the batches' draws.
        assert!(common.len() >= LANES, "{} of {}", common.len(), one.len());
        for key in common {
            assert_eq!(one[key], four[key], "{key:?}");
        }
    }

    /// Review E5 L5: the reconstruction's memory ceiling is the governor's
    /// (the cgroup limits, v2 or v1, of the process's cgroup and every
    /// ancestor, and the machine's memory) within the fit's budget.
    #[test]
    fn the_memory_ceiling_is_the_governors_within_the_fits_budget() {
        let gib = 1usize << 30;
        assert_eq!(ceiling_within(0, None), usize::MAX);
        assert_eq!(ceiling_within(0, Some(28_000_000_000)), 28_000_000_000);
        assert_eq!(ceiling_within(2 * gib, Some(28_000_000_000)), 2 * gib);
        assert_eq!(ceiling_within(64 * gib, Some(28_000_000_000)), 28_000_000_000);
        assert_eq!(ceiling_within(2 * gib, None), 2 * gib);
        assert_eq!(ceiling_within(0, Some(u64::MAX)), usize::try_from(u64::MAX).unwrap_or(usize::MAX));
        let process = crate::governor::memory_ceiling();
        let expected = process.map_or(usize::MAX, |bytes| usize::try_from(bytes).unwrap_or(usize::MAX));
        assert_eq!(memory_ceiling(0), expected);
        assert_eq!(memory_ceiling(1), 1);
        assert_eq!(memory_ceiling(usize::MAX), expected);
        // The resident set comes from the allocator's one reader.
        assert_eq!(rss_bytes() > 0, crate::allocator::resident_bytes().is_some_and(|bytes| bytes > 0));
    }

    /// A target without a nonzero coefficient is the rule `target = 0`; a
    /// term that does not descend declines the rules (Review E2b L5).
    #[test]
    fn rules_of_writes_a_zero_target_and_refuses_a_rule_that_does_not_descend() {
        let variables = Arc::new(vec![symbolica::poly::PolyVariable::Symbol(symbol!("reconstruct_rules_test::x"))]);
        let c = |text: &str| -> Coefficient {
            Atom::parse(text, "reconstruct_rules_test", Default::default())
                .unwrap()
                .try_to_rational_polynomial(&Q, &Z, Some(variables.clone()))
                .unwrap()
        };
        let one = c("1");
        let two = c("2/(x + 1)");
        // Target 3 onto leaves 5 and 7 (zero), target 4 onto leaf 6 (zero).
        let support = Support::with_leaves(vec![3, 4], vec![vec![5, 7], vec![6]]);
        let coefficients = vec![Some(two.clone()), None, None];
        let guards_of: HashMap<&CoefficientPolynomial, Vec<u32>> = [(&two.denominator, vec![9])].into_iter().collect();
        let (pivots, terms, zero) = rules_of(&support, &coefficients, &one, &guards_of, &|_, _| Ok(())).unwrap();
        assert_eq!((pivots.len(), terms, zero), (2, 1, 2));
        assert_eq!(pivots[&3].0, vec![(3, one.clone()), (5, -two.clone())]);
        assert_eq!(pivots[&3].1, vec![9]);
        assert_eq!(pivots[&4].0, vec![(4, one.clone())]);
        assert!(pivots[&4].1.is_empty());
        let descends = |target: u32, leaf: u32| {
            if leaf == 5 { Err(format!("the rule of {target} does not descend to {leaf}")) } else { Ok(()) }
        };
        let reason = rules_of(&support, &coefficients, &one, &guards_of, &descends).unwrap_err();
        assert_eq!(reason, "the rule of 3 does not descend to 5");
    }

    #[test]
    fn a_cancelled_reconstruction_stops_with_the_cancellation() {
        let family = sunrise(None);
        for at in ["envelope: reconstructing target rules", "envelope: F_p reconstruction probe"] {
            let cancelled = run(&family, Mode::Force, None, Some(at));
            assert!(matches!(cancelled.reduction, Err(crate::Error::Cancelled)), "{at}: {:?}", cancelled.stages);
            assert!(!reconstructed(&cancelled.stages));
        }
    }

    /// The exact replay's budget (E8a), on D0434's boundary child of E7:
    /// three times its 255 s estimate and 60 s, twice its 4.78 GB of
    /// structural terms and 1 GiB (at most the room beside the process, at
    /// least the priced bytes); over it by its seconds, its bytes, or (from
    /// 60 s on) the projections of either by the share of the work done or
    /// of the structural terms kept.
    #[test]
    fn an_exact_replay_is_over_its_budget_by_time_bytes_or_their_projections() {
        let priced = Priced {
            exact_secs: 255.0,
            exact_bytes: 5_979_302.0 * EXACT_BYTES_PER_TERM,
            room: 15.5e9,
            work: 168_016_755,
            terms: 5_979_302,
            rows: 358_217,
            estimate: Some(3_029.0),
            exact_build: 255.0,
            downstream: Some(10_045.0),
            weighed_work: 168_016_755.0,
        };
        let budget = ExactBudget::of(&priced);
        assert_eq!(budget.secs, 3.0 * 255.0 + 60.0);
        assert!((budget.bytes - (2.0 * 5_979_302.0 * 800.0 + 1024.0 * 1024.0 * 1024.0)).abs() < 1.0);
        assert_eq!(ExactBudget::of(&Priced { room: 1e9, ..priced }).bytes, priced.exact_bytes);
        assert_eq!(ExactBudget::of(&Priced { room: 6e9, ..priced }).bytes, 6e9);
        let at = |elapsed: f64, done: f64, live: f64, kept: f64, kept_share: f64| Standing {
            elapsed,
            done,
            live,
            kept,
            kept_share,
            projected: true,
        };
        assert_eq!(over_budget(&budget, &at(500.0, 0.7, 5e9, 4e9, 0.6)), None);
        let why = over_budget(&budget, &at(826.0, 0.99, 1e9, 1e9, 0.99)).unwrap();
        assert_eq!(why, "it ran 826 s, beyond its budget of 825 s");
        let why = over_budget(&budget, &at(10.0, 0.5, 11e9, 1e9, 0.5)).unwrap();
        assert_eq!(why, "its exact values held 11.00 GB, beyond its budget of 10.64 GB");
        // 5% of the work after 60 s projects 1,200 s; not before 60 s, nor
        // between the watch's ticks.
        let why = over_budget(&budget, &at(60.0, 0.05, 1e9, 0.5e9, 0.05)).unwrap();
        assert_eq!(
            why,
            "after 60 s it had done 5.0% of its formation work, a projected 1200 s beyond its budget of 825 s"
        );
        assert_eq!(over_budget(&budget, &at(59.0, 0.05, 1e9, 0.5e9, 0.05)), None);
        let unprojected = Standing {
            projected: false,
            ..at(60.0, 0.05, 1e9, 0.5e9, 0.05)
        };
        assert_eq!(over_budget(&budget, &unprojected), None);
        // 2 GB kept for 10% of the structural terms and 1 GB of helpers
        // project 21 GB; below 2% of the terms nothing is projected.
        let why = over_budget(&budget, &at(100.0, 0.5, 3e9, 2e9, 0.1)).unwrap();
        assert_eq!(
            why,
            "after 100 s it kept 2.00 GB for 10.0% of its structural terms, a projected 21.00 GB beyond its budget of 10.64 GB"
        );
        assert_eq!(over_budget(&budget, &at(100.0, 0.5, 3e9, 0.1e9, 0.01)), None);
        // The seconds a stopped replay takes at least (E9a, Fix J): those it
        // ran, and from 60 s on those its work done projects. D0434's
        // rank-first box (E8a): 4.3% after 60 s, 1,395 s.
        assert_eq!(seen_secs(&at(59.0, 0.05, 1e9, 0.5e9, 0.05)), 59.0);
        assert!((seen_secs(&at(60.0, 0.043, 1e9, 0.5e9, 0.05)) - 60.0 / 0.043).abs() < 1e-9);
        assert_eq!(seen_secs(&at(100.0, 0.0, 1e9, 0.5e9, 0.05)), 100.0);
        assert_eq!(seen_secs(&at(826.0, 0.99, 1e9, 1e9, 0.99)), 826.0 / 0.99);
    }

    /// The watch counts the bytes of the rows formed, dropped and kept, and
    /// once over its budget every check fails, whatever is dropped after.
    #[test]
    fn a_watch_counts_the_exact_values_and_stays_tripped() {
        let priced = Priced {
            exact_secs: 1.0,
            exact_bytes: 1_000.0,
            room: 1e12,
            work: 100,
            terms: 10,
            rows: 4,
            estimate: None,
            exact_build: 1.0,
            downstream: None,
            weighed_work: 100.0,
        };
        TEST_EXACT_BUDGET.set(Some((1e9, 1_000.0)));
        let watch = Watch::new(&priced);
        TEST_EXACT_BUDGET.set(None);
        let stage = |_: String| -> Result<()> { Ok(()) };
        watch.formed(40, 600);
        watch.kept(300, 5);
        watch.release(600);
        assert!(watch.check(&stage).is_ok());
        assert_eq!(watch.standing(1.0, false).live, 300.0);
        assert_eq!(watch.standing(1.0, false).kept_share, 0.5);
        assert!((watch.standing(1.0, false).done - 0.4).abs() < 1e-12);
        watch.formed(40, 800);
        let error = watch.check(&stage).unwrap_err();
        assert!(
            matches!(&error, crate::Error::Limit(why) if why.starts_with("the exact replay ran over its budget: its exact values held")),
            "{error:?}"
        );
        watch.release(800);
        assert!(watch.check(&stage).is_err());
        assert!(watch.tripped().unwrap().contains("beyond its budget of 0.00 GB"));
        assert!(watch.progress().starts_with("2 of 4 rows formed (80.0% of its formation work, 50.0% of its structural terms kept)"));
    }

    /// A priced box's exact replay runs within its budget (E8a). Within it,
    /// a stage line sets it against its price. Over it where the
    /// reconstruction failed (a forced run's degree fault), the replay stops
    /// and the box declines, by its seconds or its bytes: the closure then
    /// reduces the targets to the same values.
    #[test]
    fn an_exact_replay_over_its_budget_declines_the_box_where_the_reconstruction_failed() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        EXACT_REPLAYS.set(0);
        let within = run(&family, Mode::Force, Some(Fault::Degree), None);
        assert!(EXACT_REPLAYS.get() > 0);
        assert!(
            within.stages.iter().any(|s| s.starts_with("envelope: the exact replay formed") && s.contains("against its estimate of")),
            "{:?}",
            within.stages
        );
        assert!(!within.stages.iter().any(|s| s.contains("the exact replay stopped")));
        assert_alike(&exact, &within.reduction.unwrap());
        for (budget, reason) in [((0.0, 1e18), "beyond its budget of 0 s"), ((1e9, 0.0), "beyond its budget of 0.00 GB")] {
            TEST_EXACT_BUDGET.set(Some(budget));
            EXACT_REPLAYS.set(0);
            let over = run(&family, Mode::Force, Some(Fault::Degree), None);
            TEST_EXACT_BUDGET.set(None);
            assert!(EXACT_REPLAYS.get() > 0, "{:?}", over.stages);
            let line = over
                .stages
                .iter()
                .find(|s| s.starts_with("envelope: the exact replay stopped after"))
                .unwrap_or_else(|| panic!("{budget:?}: {:?}", over.stages));
            assert!(line.contains(reason) && line.ends_with("; the box declines"), "{line}");
            assert!(!reconstructed(&over.stages));
            assert!(!over.stages.iter().any(|s| s.starts_with("envelope: the exact replay formed")));
            assert_equal_values(&exact, &over.reduction.unwrap());
        }
    }

    /// An exact replay over its budget where the reconstruction's estimate
    /// (or the probe's bound on it) declined it (`auto`) tries the
    /// reconstruction again up to the forced cap: taken there when its
    /// estimate fits, the box declines when it does not.
    #[test]
    fn an_exact_replay_over_its_budget_tries_the_declined_reconstruction_again_up_to_the_forced_cap() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        TEST_NOT_SMALL.set(true);
        TEST_EXACT_BUDGET.set(Some((0.0, 1e18)));
        // A second a pass: an estimate of a few seconds to minutes, beyond
        // the tiny box's limit and within the cap.
        TEST_PASS_SECS.set(Some((1.0, 0.0)));
        let again = run(&family, Mode::Auto, None, None);
        // A thousand seconds a pass: beyond the cap once measured.
        TEST_PASS_SECS.set(Some((1_000.0, 0.0)));
        let declined_run = run(&family, Mode::Auto, None, None);
        TEST_PASS_SECS.set(None);
        TEST_EXACT_BUDGET.set(None);
        TEST_NOT_SMALL.set(false);
        let first = declined(&again.stages).unwrap_or_else(|| panic!("{:?}", again.stages));
        assert!(first.contains("the exact replay forms the structural pivots"), "{first}");
        let stopped = again
            .stages
            .iter()
            .find(|s| s.starts_with("envelope: the exact replay stopped after"))
            .unwrap_or_else(|| panic!("{:?}", again.stages));
        assert!(stopped.contains("is tried again, up to 1800 s"), "{stopped}");
        assert!(
            again.stages.iter().any(|s| s.contains("F_p reconstruction probe:")
                && s.contains("the cap once the exact replay ran over its budget")
                && s.ends_with(": taken")),
            "{:?}",
            again.stages
        );
        assert!(reconstructed(&again.stages) && again.descend, "{:?}", again.stages);
        assert_alike(&exact, &again.reduction.unwrap());
        // The probe declined the first attempt early, at a bound priced by
        // the model before its passes were measured, so the reconstruction
        // is tried again and declines at the cap.
        assert!(
            declined_run.stages.iter().any(|s| s.starts_with("envelope: the exact replay stopped after")),
            "{:?}",
            declined_run.stages
        );
        assert!(
            declined_run.stages.iter().any(|s| s.starts_with("envelope: target rules by F_p reconstruction declined again:")
                && s.contains("1800 s, the cap once the exact replay ran over its budget")
                && s.ends_with("; the box declines")),
            "{:?}",
            declined_run.stages
        );
        assert!(!reconstructed(&declined_run.stages));
        assert_equal_values(&exact, &declined_run.reduction.unwrap());
    }

    /// E9a (Fix J): the reconstruction is set against the exact route's
    /// uncapped modelled total, within the sanity bound. D0434's 105-master
    /// box (Diag E8b): 236 M of formation work over 47 depths, 7.77 M
    /// structural terms onto 105 leaves; an exact replay of about 436 s and
    /// 13,053 s of downstream replays, a limit of 1,036 s before (the
    /// estimate of 3,906 s declined, and again after its exact replay ran
    /// over its budget, 3,906 s beyond the forced cap of 1,800 s); now the
    /// sanity bound of 7,200 s, which takes it, first and after a stopped
    /// replay alike. D2603's saturated 297-target child keeps its latency
    /// limit (see the test above).
    #[test]
    fn the_reconstruction_is_set_against_the_exact_routes_uncapped_total() {
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-6 * b.abs().max(1.0);
        let (work, depths, terms, leaves, slots) = (236_000_000u64, 47, 7_770_000usize, 105, 1e4);
        let d0434 = Cost::new(16, 16, 16, work, depths, terms, 1_000_000_000, 28_000_000_000);
        assert!(!d0434.saturated() && !d0434.memory_forced);
        assert!((400.0..470.0).contains(&d0434.exact_build), "{}", d0434.exact_build);
        let downstream = d0434.downstream(leaves, slots);
        assert!((13_000.0..13_100.0).contains(&downstream), "{downstream}");
        assert!(close(d0434.exact_total(leaves, slots), d0434.exact_build + downstream));
        assert!(close(d0434.limit(leaves, slots), ABSURD_SECS));
        assert!(3_906.0 <= d0434.limit(leaves, slots));
        let reason = d0434.limit_reason(leaves, slots);
        assert!(reason.contains("7200 s, the exact replay's and its downstream replays' up to the sanity bound (the exact route modelled at 134"), "{reason}");
        // The retry after a stopped replay: the exact route's total with the
        // seconds the watch saw, within the forced cap and the sanity bound.
        assert_eq!(forced_total(d0434.exact_build, Some(60.0), downstream), ABSURD_SECS);
        assert!(close(forced_total(100.0, Some(300.0), 1_000.0), 1_800.0));
        assert!(close(forced_total(400.0, Some(1_368.0), 2_000.0), 3_368.0));
        assert!(close(forced_total(400.0, None, 2_000.0), 2_400.0));
        assert!(close(forced_total(400.0, Some(9_000.0), 0.0), ABSURD_SECS));
        assert!(close(forced_total(400.0, None, -5.0), 1_800.0));
        let mut over = d0434;
        over.over = Some(1_394.0);
        assert!(close(over.limit(leaves, slots), ABSURD_SECS));
        assert!(over.limit_reason(leaves, slots).contains("the sanity bound once the exact replay ran over its budget (1394 s or more) (the exact route modelled at 14"));
        // A small box keeps its total, its downstream replays uncapped.
        let small = Cost::new(16, 16, 16, 10_000_000, 30, 1_000_000, 1_000_000_000, 28_000_000_000);
        assert!(close(small.limit(300, slots), small.exact_total(300, slots)));
        assert!(small.limit(300, slots) > SPECULATIVE_SECS);
        assert!(small.limit_reason(300, slots).ends_with("the exact replay's and its downstream replays'"));
    }

    /// E9a (Fix J): an exact replay over its budget tries the declined
    /// reconstruction again up to the exact route's total with the replay's
    /// seconds the watch saw, beyond the forced cap: taken there when its
    /// estimate fits, declined at the sanity bound when it does not. A
    /// saturated fit (3 of 8 threads free) declines it first by a waiting
    /// sample's latency (D2603's limit, kept); 20,000 s of downstream
    /// replays make the exact route's total the sanity bound; none keep
    /// the forced cap.
    #[test]
    fn an_exact_replay_over_its_budget_tries_the_reconstruction_again_up_to_the_exact_routes_total() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        let estimate_in = |stages: &[String]| -> f64 {
            let line = stages
                .iter()
                .find(|s| s.contains("F_p reconstruction probe:") && s.contains(" primes, estimated "))
                .unwrap_or_else(|| panic!("{stages:?}"));
            let (_, tail) = line.split_once(" primes, estimated ").unwrap();
            tail.split_once(" s").unwrap().0.parse().unwrap()
        };
        let stopped_in = |stages: &[String]| -> String {
            stages
                .iter()
                .find(|s| s.starts_with("envelope: the exact replay stopped after"))
                .unwrap_or_else(|| panic!("{stages:?}"))
                .clone()
        };
        TEST_NOT_SMALL.set(true);
        TEST_WORKERS.set(Some(8));
        TEST_FREE_HELPERS.set(Some(2));
        TEST_DOWNSTREAM.set(Some(20_000.0));
        // A second a pass: the estimate a pass's second buys, taken within
        // the waiting sample's latency.
        TEST_PASS_SECS.set(Some((1.0, 0.0)));
        let unit = run(&family, Mode::Auto, None, None);
        assert!(reconstructed(&unit.stages), "{:?}", unit.stages);
        let unit = estimate_in(&unit.stages);
        TEST_EXACT_BUDGET.set(Some((0.0, 1e18)));
        // Passes priced at about 4,000 s in all: beyond the latency and the
        // forced cap, within the sanity bound.
        TEST_PASS_SECS.set(Some((4_000.0 / unit, 0.0)));
        let again = run(&family, Mode::Auto, None, None);
        // Without downstream replays the forced cap stands and declines it.
        TEST_DOWNSTREAM.set(Some(0.0));
        let capped = run(&family, Mode::Auto, None, None);
        // Beyond the sanity bound once measured.
        TEST_DOWNSTREAM.set(Some(20_000.0));
        TEST_PASS_SECS.set(Some((1e6 / unit, 0.0)));
        let declined_run = run(&family, Mode::Auto, None, None);
        TEST_PASS_SECS.set(None);
        TEST_DOWNSTREAM.set(None);
        TEST_EXACT_BUDGET.set(None);
        TEST_FREE_HELPERS.set(None);
        TEST_WORKERS.set(None);
        TEST_NOT_SMALL.set(false);
        let first = declined(&again.stages).unwrap_or_else(|| panic!("{:?}", again.stages));
        assert!(first.contains("a waiting sample's latency on 3 of 8 threads free"), "{first}");
        let stopped = stopped_in(&again.stages);
        let estimate = estimate_in(&again.stages);
        assert!((FORCED_SECS..ABSURD_SECS).contains(&estimate), "{estimate} {:?}", again.stages);
        assert!(stopped.contains("is tried again, up to 7200 s (the exact route at "), "{stopped}");
        assert!(
            again.stages.iter().any(|s| s.contains("F_p reconstruction probe:")
                && s.contains("7200 s, the sanity bound once the exact replay ran over its budget")
                && s.ends_with(": taken")),
            "{:?}",
            again.stages
        );
        assert!(reconstructed(&again.stages) && again.descend, "{:?}", again.stages);
        assert_alike(&exact, &again.reduction.unwrap());
        // Declined first at the probe's bound on the latency, tried again up
        // to the cap and declined there once measured, or not tried again.
        assert!(
            capped.stages.iter().any(|s| (s.starts_with("envelope: target rules by F_p reconstruction declined again:")
                && s.contains("1800 s, the cap once the exact replay ran over its budget")
                && s.ends_with("; the box declines"))
                || (s.starts_with("envelope: the exact replay stopped after")
                    && s.contains("exceeds 1800 s (the exact route at ")
                    && s.ends_with("so the box declines"))),
            "{:?}",
            capped.stages
        );
        assert!(!reconstructed(&capped.stages));
        assert_equal_values(&exact, &capped.reduction.unwrap());
        assert!(
            declined_run.stages.iter().any(|s| (s.starts_with("envelope: target rules by F_p reconstruction declined again:")
                && s.contains("7200 s, the sanity bound once the exact replay ran over its budget")
                && s.ends_with("; the box declines"))
                || (s.starts_with("envelope: the exact replay stopped after") && s.contains("exceeds 7200 s"))),
            "{:?}",
            declined_run.stages
        );
        assert!(!reconstructed(&declined_run.stages));
        assert_equal_values(&exact, &declined_run.reduction.unwrap());
    }

    /// E9a (Fix A): the threads the fit's other work leaves free by the CPU
    /// it uses price the exact replay a waiting sample waits for (its
    /// latency and its watch's budget); whether the fit is saturated, and so
    /// its limit's branch, stays the envelopes' helper count's. D0434's
    /// 105-master box (E8a): "16 threads free" by the helper count while
    /// the sample workers kept about 11.5 cores busy.
    #[test]
    fn the_cpu_the_fits_other_work_uses_prices_the_exact_replays_latency() {
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs().max(1.0);
        let (work, terms) = (15_000_000u64, 1_000_000usize);
        let insert = terms as f64 * INSERT_PER_TERM;
        let on = |threads: f64| work as f64 * EXACT_CPU_PER_WORK / (threads * EFFICIENCY).max(1.0) + insert;
        let free = Cost::new(16, 16, 16, work, 30, terms, 1_000_000_000, 28_000_000_000);
        let mut busy = free;
        busy.contended(Some(4));
        assert!(!busy.saturated());
        assert!(close(busy.exact_build, free.exact_build) && close(busy.exact_latency, on(4.0)));
        assert!(close(free.exact_latency, on(16.0)));
        assert!(close(busy.limit(36, 1e4), free.limit(36, 1e4)));
        assert_eq!(busy.threads_note(), "16 threads free (4 by the CPU the fit's other work leaves)");
        assert_eq!(free.threads_note(), "16 threads free");
        // The watch's budget grows with the latency.
        let priced = |cost: &Cost| Priced {
            exact_secs: cost.exact_latency,
            exact_bytes: 1e9,
            room: 1e12,
            work,
            terms,
            rows: 4,
            estimate: None,
            exact_build: cost.exact_build,
            downstream: None,
            weighed_work: work as f64,
        };
        assert!(ExactBudget::of(&priced(&busy)).secs > ExactBudget::of(&priced(&free)).secs);
        // Unmeasured, nothing changes; measured, at least one thread and at
        // most the fit's workers.
        let mut same = free;
        same.contended(None);
        assert!(close(same.exact_latency, free.exact_latency) && same.cpu_free.is_none());
        let mut none = free;
        none.contended(Some(0));
        assert!(close(none.exact_latency, on(1.0)) && none.cpu_free == Some(1));
        let mut more = free;
        more.contended(Some(64));
        assert!(close(more.exact_latency, on(16.0)) && more.threads_note() == "16 threads free");
        // A saturated fit's latency: the fewer of the helpers free and the
        // threads its CPU leaves.
        let mut saturated = Cost::new(16, 16, 4, work, 30, terms, 1_000_000_000, 28_000_000_000);
        assert!(saturated.saturated() && close(saturated.exact_latency, on(4.0)));
        saturated.contended(Some(2));
        assert!(saturated.saturated() && close(saturated.exact_latency, on(2.0)));
        assert!(close(saturated.limit(36, 1e4), on(2.0) + saturated.downstream(36, 1e4) / REPLAYS));
        saturated.contended(Some(8));
        assert!(close(saturated.exact_latency, on(4.0)));
        // The threads free by the CPU: the process's threads less the other
        // threads' cores, at least one, at most the fit's workers; none
        // unmeasured.
        let threads = super::super::helper_cap() + 1;
        super::super::TEST_CPU_BUSY.set(None);
        assert_eq!(cpu_free_threads(16), None);
        super::super::TEST_CPU_BUSY.set(Some(threads as f64 - 4.5));
        assert_eq!(cpu_free_threads(16), Some(4.min(threads)));
        assert_eq!(cpu_free_threads(2), Some(2.min(threads)));
        super::super::TEST_CPU_BUSY.set(Some(threads as f64 + 3.0));
        assert_eq!(cpu_free_threads(16), Some(1));
        super::super::TEST_CPU_BUSY.set(Some(0.0));
        assert_eq!(cpu_free_threads(threads + 8), Some(threads));
        assert_eq!(cpu_free_threads(0), Some(1));
        super::super::TEST_CPU_BUSY.set(None);
    }

    /// E9a (Fix A): a reconstruction beside busy other work names the
    /// threads its CPU leaves, and reconstructs the same rules.
    #[test]
    fn a_reconstruction_beside_busy_work_names_the_threads_its_cpu_leaves() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        let threads = super::super::helper_cap() + 1;
        if threads < 4 {
            return;
        }
        TEST_WORKERS.set(Some(8.min(threads)));
        super::super::TEST_CPU_BUSY.set(Some(threads as f64 - 2.0));
        let busy = run(&family, Mode::Force, None, None);
        super::super::TEST_CPU_BUSY.set(None);
        TEST_WORKERS.set(None);
        assert!(reconstructed(&busy.stages), "{:?}", busy.stages);
        assert_alike(&exact, &busy.reduction.unwrap());
        let workers = 8.min(threads);
        let note = format!("; {workers} workers, {workers} threads free (2 by the CPU the fit's other work leaves)");
        assert!(busy.stages.iter().any(|s| s.contains(&note)), "{note}: {:?}", busy.stages);
    }

    /// E11: helper slots held while the CPU is mostly idle (samples parked
    /// on shared boxes) do not saturate the fit; helper slots held and cores
    /// genuinely busy still do. D0434's 1,163-target boundary call (E10,
    /// `a4c5ad3f85da`): 988 targets of its box onto 221 leaves, a formation
    /// of 55,182 rows over 36 depths and 3,641,961 work, 206,635 structural
    /// terms and about 730 s of downstream replays; it saw 1 of 16 threads
    /// free by the helper count while the process ran on 4 to 12 cores, and
    /// its saturated limit of 104 s declined an F_p estimate of 208 s (the
    /// exact rules' first sample replay then took 1,197 s). Its total limit
    /// is about 736 s.
    #[test]
    fn parked_helper_slots_do_not_saturate_a_fit_whose_cores_are_idle() {
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs().max(1.0);
        let (work, depths, terms) = (3_641_961u64, 36usize, 206_635usize);
        let (leaves, slots) = (221usize, 12_502.0 * 988.0 / 256.0);
        let estimate = 208.0;
        let on_helpers = |available: usize, cpu_free: Option<usize>| {
            let mut cost = Cost::new(16, 16, available, work, depths, terms, 200_000_000, 28_000_000_000);
            cost.contended(cpu_free);
            cost
        };
        let free = on_helpers(16, None);
        let total = free.limit(leaves, slots);
        assert!((700.0..760.0).contains(&total), "{total}");
        assert!(close(total, free.exact_build + free.downstream(leaves, slots)));
        // Unmeasured, the helper count alone decides, as before: saturated,
        // a waiting sample's latency of about 104 s, the F_p declined.
        let unmeasured = on_helpers(1, None);
        assert!(unmeasured.saturated());
        let latency = unmeasured.limit(leaves, slots);
        assert!((95.0..115.0).contains(&latency) && estimate > latency, "{latency}");
        // Parked: one helper free, but half the workers or more free by the
        // CPU. Not saturated: the total limit, which takes the F_p.
        for idle in [8, 11, 12, 16] {
            let parked = on_helpers(1, Some(idle));
            assert!(!parked.saturated(), "{idle}");
            assert!(close(parked.limit(leaves, slots), total) && estimate <= parked.limit(leaves, slots), "{idle}");
            let reason = parked.limit_reason(leaves, slots);
            assert!(!reason.contains("latency"), "{reason}");
            assert_eq!(
                parked.threads_note(),
                format!(
                    "1 threads free ({idle} by the CPU the fit's other work leaves: the helpers held are mostly idle, so not saturated)"
                )
            );
            // The exact replay's own helpers still come from the held count:
            // its latency (the watch's budget) stays on the one thread free.
            assert!(close(parked.exact_latency, unmeasured.exact_latency), "{idle}");
            // Its passes are priced on the structural workers, as a free
            // fit's.
            let pass = |cost: &Cost| cost.pass_price(1e9, 1e8, 100).of(1.0);
            assert!(close(pass(&parked), pass(&free)) && pass(&unmeasured) > pass(&free), "{idle}");
        }
        // Genuinely busy: fewer than half the workers free by the CPU as
        // well. Saturated, the latency limit and its decline stand.
        for busy in [1, 4, 7] {
            let saturated = on_helpers(1, Some(busy));
            assert!(saturated.saturated(), "{busy}");
            assert!(close(saturated.limit(leaves, slots), latency) && estimate > saturated.limit(leaves, slots), "{busy}");
            let reason = saturated.limit_reason(leaves, slots);
            assert!(reason.contains("a waiting sample's latency on 1 of 16 threads free"), "{reason}");
            assert_eq!(saturated.threads_note(), "1 threads free");
            let pass = |cost: &Cost| cost.pass_price(1e9, 1e8, 100).of(1.0);
            assert!(close(pass(&saturated), pass(&unmeasured)), "{busy}");
        }
        // Half the helpers free or more is never saturated, however busy the
        // CPU (E9a: the samples park behind a shared box within minutes).
        let contended = on_helpers(8, Some(1));
        assert!(!contended.saturated() && close(contended.limit(leaves, slots), total));
        // From the CPU reading: 4.5 cores busy of 16 leaves 11 free (parked),
        // 12.5 cores busy leaves 3 (busy).
        let threads = super::super::helper_cap() + 1;
        if threads >= 16 {
            for (others, saturated) in [(threads as f64 - 11.5, false), (threads as f64 - 3.5, true)] {
                super::super::TEST_CPU_BUSY.set(Some(others));
                let cost = on_helpers(1, cpu_free_threads(16));
                super::super::TEST_CPU_BUSY.set(None);
                assert_eq!(cost.saturated(), saturated, "{others}");
            }
        }
    }

    /// E11, end to end: a probe whose fit holds most helper slots names the
    /// CPU it leaves, and is limited by a waiting sample's latency only when
    /// the CPU is mostly busy too; both reconstruct the same rules.
    #[test]
    fn a_probe_beside_parked_helpers_is_not_limited_by_a_waiting_samples_latency() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        let threads = super::super::helper_cap() + 1;
        if threads < 8 {
            return;
        }
        let probe_of = |others: f64| {
            TEST_WORKERS.set(Some(8));
            TEST_FREE_HELPERS.set(Some(2));
            super::super::TEST_CPU_BUSY.set(Some(threads as f64 - others));
            let outcome = run(&family, Mode::Force, None, None);
            super::super::TEST_CPU_BUSY.set(None);
            TEST_FREE_HELPERS.set(None);
            TEST_WORKERS.set(None);
            assert!(reconstructed(&outcome.stages), "{:?}", outcome.stages);
            assert_alike(&exact, outcome.reduction.as_ref().unwrap());
            let probe = outcome.stages.iter().find(|s| s.contains("F_p reconstruction probe:")).expect("a probe").clone();
            (outcome.stages, probe)
        };
        // 6 of 8 threads free by the CPU: the helpers held are idle.
        let (stages, probe) = probe_of(6.0);
        let note = "; 8 workers, 3 threads free (6 by the CPU the fit's other work leaves: the helpers held are mostly idle, so not saturated)";
        assert!(stages.iter().any(|s| s.contains(note)), "{stages:?}");
        assert!(!probe.contains("a waiting sample's latency"), "{probe}");
        // 2 of 8 free by the CPU: genuinely busy, saturated as before.
        let (stages, probe) = probe_of(2.0);
        assert!(stages.iter().any(|s| s.contains("; 8 workers, 3 threads free (2 by the CPU the fit's other work leaves)")), "{stages:?}");
        assert!(probe.contains("a waiting sample's latency on 3 of 8 threads free"), "{probe}");
    }

    /// E9a (Fix B): the passes run at once follow the cores a pass that ran
    /// alone kept busy, where those are fewer than its structural bound.
    /// D0434's rank-first box (E8a): priced to fill the 16 workers, so its
    /// passes ran one at a time, at about 2.9 cores beside the fit's busy
    /// samples (six at once now) and 6 to 7.5 at the top level (two).
    #[test]
    fn the_passes_run_at_once_follow_the_cores_a_pass_alone_measured() {
        assert_eq!(pass_parallelism(16.0, None), 16.0);
        assert_eq!(pass_parallelism(16.0, Some(2.9)), 2.9);
        assert_eq!(pass_parallelism(2.0, Some(6.7)), 2.0);
        assert_eq!(pass_parallelism(16.0, Some(0.3)), 1.0);
        assert_eq!(pass_parallelism(16.0, Some(f64::NAN)), 16.0);
        assert_eq!(pass_parallelism(16.0, Some(0.0)), 16.0);
        assert_eq!(width_of(16, usize::MAX, pass_parallelism(16.0, None)), 1);
        assert_eq!(width_of(16, usize::MAX, pass_parallelism(16.0, Some(2.9))), 6);
        assert_eq!(width_of(16, usize::MAX, pass_parallelism(16.0, Some(6.7))), 2);
        assert_eq!(width_of(16, 3, pass_parallelism(16.0, Some(1.0))), 3);
        assert_eq!(width_of(64, usize::MAX, 1.0), MAX_WIDTH);
        assert_eq!(width_of(1, usize::MAX, 0.5), 1);
        // Each of the passes at once takes its share of the workers: never
        // more threads than the workers.
        for workers in 1..=32 {
            for cores in [1.0, 1.5, 2.9, 6.7, 16.0] {
                let width = width_of(workers, usize::MAX, pass_parallelism(16.0, Some(cores)));
                assert!(width >= 1 && width <= workers.max(1) && width * (workers / width).max(1) <= workers.max(1));
            }
        }
        // The cores of solo passes: their CPU over their wall seconds, once
        // they ran long enough.
        assert!((solo_cores(0.29, 0.1).unwrap() - 2.9).abs() < 1e-12);
        assert_eq!(solo_cores(1.0, MEASURED_PROBE_FLOOR / 2.0), None);
        assert_eq!(solo_cores(0.0, 1.0), None);
        assert_eq!(solo_cores(f64::INFINITY, 1.0), None);
        // The thread's CPU clock advances with its work.
        #[cfg(unix)]
        {
            let before = thread_cpu_ns();
            let until = Instant::now() + Duration::from_millis(20);
            let mut x = 0u64;
            while Instant::now() < until {
                x = std::hint::black_box(x.wrapping_mul(6364136223846793005).wrapping_add(1));
            }
            assert!(thread_cpu_ns() > before);
        }
    }

    /// E9a (Fix B): measured cores of a pass alone show in the probe's stage
    /// line, and change none of the reconstructed rules.
    #[test]
    fn a_probe_names_the_cores_a_pass_alone_kept_busy() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        TEST_WORKERS.set(Some(8));
        TEST_PASS_CORES.set(Some(3.0));
        let measured = run(&family, Mode::Force, None, None);
        TEST_PASS_CORES.set(None);
        TEST_WORKERS.set(None);
        assert!(reconstructed(&measured.stages), "{:?}", measured.stages);
        assert_alike(&exact, &measured.reduction.unwrap());
        let probe = measured.stages.iter().find(|s| s.contains("F_p reconstruction probe:")).expect("a probe");
        assert!(probe.contains(", 3.0 cores a pass alone, 1 passes at once of 8 workers"), "{probe}");
    }
}
