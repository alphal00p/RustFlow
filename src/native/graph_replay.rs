//! Replay of a compact raw graph on one exact regulator fiber.
//!
//! Small reachable subgraphs, and fibers with more than one remaining
//! variable, are flattened exactly over the fiber's rational function field.
//! Larger univariate (or constant) subgraphs use the certified multi-prime
//! replay of [`super::modular_replay`], which returns the same canonical
//! coefficients; whenever it declines, the subgraph is replayed exactly.
//! Which path runs is a cost decision only ([`ReplayCost`]): an accepted
//! modular replay is proven equal to the exact one.
//!
//! Both paths run directly on the compact graph ([`compact`]): the retained
//! subgraph is laid out once over dense ranks, every distinct coefficient of
//! a retained edge is specialized exactly once (shared by a declined modular
//! attempt and the exact replay that follows it), and the exact replay adds
//! the same products in the same order as the expander on the copied rules,
//! so its rows are identical. Its direction is planned on the same ranks
//! ([`plan`]).
use super::coefficient::{Coefficient, CoefficientField};
use super::modular_replay::{self as modular, Fraction, NO_LEAF, Program};
use super::raw_graph::RawGraph;
use super::*;
use compact::{Polynomial, Shape};
use symbolica::domains::factorized_rational_polynomial::{
    FactorizedRationalPolynomial, FromNumeratorAndFactorizedDenominator,
};

#[cfg(test)]
mod bench;
#[cfg(feature = "native")]
mod cache;
mod compact;
mod plan;
#[cfg(test)]
mod tests;
#[cfg(feature = "native")]
mod univariate;

/// Coefficients of a snapshot parsed once for all its fibers.
#[cfg(feature = "native")]
pub(crate) use cache::ReplayCache;
/// Without the native arithmetic nothing is cached.
#[cfg(not(feature = "native"))]
#[derive(Default)]
pub(crate) struct ReplayCache;

#[cfg(test)]
thread_local! {
    /// Whether exact replays on this thread use the generic factorized
    /// arithmetic even in one variable: the reference of the tests and
    /// benchmarks that compare the two.
    pub(crate) static GENERIC_ROWS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether the exact rows may use the univariate arithmetic.
fn univariate_rows() -> bool {
    #[cfg(test)]
    if GENERIC_ROWS.with(|g| g.get()) {
        return false;
    }
    cfg!(feature = "native")
}

/// How to flatten a raw graph on a fiber.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ReplayMode {
    /// Exact rational-function arithmetic only: the reference that tests
    /// compare modular replays against.
    #[cfg_attr(not(test), allow(dead_code))]
    Exact,
    /// Certified modular replay for subgraphs with at least this many
    /// retained nodes, exact otherwise.
    Modular { minimum_nodes: usize },
}

/// Reachable subgraphs from this size on replay modularly by default.
pub(crate) const MODULAR_MIN_NODES: usize = 128;

impl Default for ReplayMode {
    fn default() -> Self {
        Self::Modular {
            minimum_nodes: MODULAR_MIN_NODES,
        }
    }
}

/// What a replay may spend on proving a modular replay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ReplayBudget {
    /// Replay exactly without bounding or reconstructing.
    Skip,
    /// Plan at most this many proof work units.
    Work(u128),
}

impl Default for ReplayBudget {
    fn default() -> Self {
        Self::Work(modular::proof::MAX_PROOF_WORK)
    }
}

/// Measured seconds per planned proof work unit, the reconstruction
/// included (10 to 13 ns on the dumped D186 and D187 graphs).
const SECONDS_PER_WORK: f64 = 12e-9;
/// Share of the measured exact replay a proof may be estimated to need.
const ADMIT_SHARE: f64 = 0.8;
/// Share of the measured exact replay a proof may plan once a modular
/// replay of the same target set was measured faster than the exact one.
const MEASURED_SHARE: f64 = 2.0;

/// The measured cost of replaying one target set of one graph, which
/// chooses how the next replay of the same set runs. Choosing never changes
/// the result: an accepted modular replay is proven equal to the exact one.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct ReplayCost {
    /// Seconds of the last exact expansion.
    pub(crate) exact: Option<f64>,
    /// Seconds of the last modular replay that passed admission, plus the
    /// exact expansion that followed if it declined after all.
    pub(crate) modular: Option<f64>,
    /// Seconds a modular attempt that admission declined spent bounding
    /// the rows, plus the seconds estimated for the proof it planned.
    pub(crate) estimate: Option<f64>,
}

/// What the replays of all target sets of one family learned together,
/// which chooses how a set without modular measurements of its own runs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct FamilyCost {
    /// Whether a replay of one of the family's sets is making an
    /// unmeasured modular attempt ([`ReplayCost::claim`]).
    pub(crate) probing: bool,
    /// Whether an unmeasured attempt of the family was declined at an
    /// estimate above [`ADMIT_SHARE`] of its set's exact replay, with no
    /// modular replay of the family measured since.
    pub(crate) declined: bool,
}

impl ReplayCost {
    /// Whether a modular replay of the set was measured or estimated.
    pub(crate) fn measured_modular(&self) -> bool {
        self.modular.is_some() || self.estimate.is_some()
    }

    /// The budget of the next replay: the fixed default until the exact
    /// replay has been timed; then a modular replay only if one was measured
    /// faster, or, before any was measured, if its proof is estimated well
    /// below the exact replay.
    pub(crate) fn budget(&self) -> ReplayBudget {
        let Some(exact) = self.exact else {
            return ReplayBudget::default();
        };
        let share = match self.modular {
            Some(modular) if modular < exact => MEASURED_SHARE,
            Some(_) => return ReplayBudget::Skip,
            None if self.estimate.is_some_and(|e| e > ADMIT_SHARE * exact) => {
                return ReplayBudget::Skip;
            }
            None => ADMIT_SHARE,
        };
        // The measured share is the whole budget: the fixed default
        // applies only while the exact cost is unknown, so a 10 ms exact
        // replay never admits a 50 ms proof.
        ReplayBudget::Work((share * exact / SECONDS_PER_WORK).min(u128::MAX as f64) as u128)
    }

    /// [`Self::budget`] in a family: a set without modular measurements of
    /// its own replays exactly once an unmeasured attempt of the family was
    /// declined as too dear ([`FamilyCost::declined`]); the bounds of an
    /// attempt alone can cost as much as the exact replay, before admission
    /// declines it.
    pub(crate) fn budget_in(&self, family: FamilyCost) -> ReplayBudget {
        if family.declined && !self.measured_modular() {
            ReplayBudget::Skip
        } else {
            self.budget()
        }
    }

    /// Why [`Self::budget_in`] skips the modular replay, when it does.
    pub(crate) fn skipped_in(&self, family: FamilyCost) -> Skipped {
        if family.declined && !self.measured_modular() {
            Skipped::Family
        } else {
            Skipped::Costlier
        }
    }

    /// The budget [`Self::claim`] would give a replay now, without claiming:
    /// a replay that would be deferred to its family's attempt in progress
    /// is estimated as the exact replay it then makes.
    pub(crate) fn peek(
        &self,
        family: FamilyCost,
        eligible: impl FnOnce(ReplayBudget) -> bool,
    ) -> ReplayBudget {
        let budget = self.budget_in(family);
        if family.probing && !self.measured_modular() && eligible(budget) {
            ReplayBudget::Skip
        } else {
            budget
        }
    }

    /// The budget of a replay about to start, of which `eligible` tells
    /// whether it would attempt a modular replay with that budget, and how
    /// it stands to its family's single unmeasured modular attempt. Until a
    /// modular replay of a set was measured or estimated, only one replay
    /// of the whole family at a time attempts one; the others replay
    /// exactly. Like every budget, this chooses the path only: an accepted
    /// modular replay is proven equal to the exact one.
    pub(crate) fn claim(
        &self,
        family: &mut FamilyCost,
        eligible: impl FnOnce(ReplayBudget) -> bool,
    ) -> (ReplayBudget, Probe) {
        let budget = self.budget_in(*family);
        if self.measured_modular() || !eligible(budget) {
            return (budget, Probe::None);
        }
        if family.probing {
            return (ReplayBudget::Skip, Probe::Deferred);
        }
        family.probing = true;
        (budget, Probe::Claimed)
    }

    /// [`Self::record`], and what the family learns from it.
    pub(crate) fn record_in(&mut self, family: &mut FamilyCost, report: &ReplayReport) {
        let measured = self.measured_modular();
        self.record(report);
        if report.modular {
            family.declined = false;
        } else if !measured && let (Some(estimate), Some(exact)) = (self.estimate, self.exact) {
            family.declined |= estimate > ADMIT_SHARE * exact;
        }
    }

    /// Record how a replay ran.
    pub(crate) fn record(&mut self, report: &ReplayReport) {
        if report.modular {
            self.modular = Some(report.modular_seconds);
            self.estimate = None;
            return;
        }
        self.exact = Some(report.exact_seconds);
        if report.admitted {
            self.modular = Some(report.modular_seconds + report.exact_seconds);
        } else if matches!(
            report.declined.as_deref(),
            Some("Proof" | "Overflow" | "ProofMemory")
        ) {
            // Every attempt bounds the rows before admission can decline,
            // so the bounds are part of what an attempt costs.
            self.estimate =
                Some(report.proof.bounds_seconds + report.proof.work as f64 * SECONDS_PER_WORK);
        }
    }
}

/// How a replay stands to its family's unmeasured modular attempt.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Probe {
    /// The set's costs are measured, or the replay would not attempt one.
    None,
    /// The replay makes the attempt; the claim must be released.
    Claimed,
    /// Another replay makes it; this one replays exactly.
    Deferred,
}

/// Why the cost policy of a family skipped a replay's modular attempt.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Skipped {
    /// A modular replay of the set, or the estimate of one, was costlier
    /// than its exact replay.
    Costlier,
    /// The set has no modular measurement and an unmeasured attempt of its
    /// family was declined as too dear ([`FamilyCost::declined`]).
    Family,
    /// Another replay of the family was making its unmeasured attempt.
    Deferred,
    /// The replay was admitted for the working set of an exact replay.
    Admitted,
}

/// How one replay ran, for progress reports.
#[derive(Clone, Debug, Default)]
pub(crate) struct ReplayReport {
    pub(crate) retained: usize,
    pub(crate) modular: bool,
    pub(crate) declined: Option<String>,
    /// Whether the budget skipped the modular replay.
    pub(crate) skipped: bool,
    /// Why it skipped it, when the family's cost policy chose the budget.
    pub(crate) skip: Option<Skipped>,
    /// Whether the proof's planned work was admitted.
    pub(crate) admitted: bool,
    /// Seconds of the modular attempt and of the exact expansion.
    pub(crate) modular_seconds: f64,
    pub(crate) exact_seconds: f64,
    pub(crate) points: usize,
    pub(crate) primes: usize,
    pub(crate) max_degree: usize,
    pub(crate) restrictions: usize,
    pub(crate) forward: bool,
    /// Whether the exact replay substituted forward.
    pub(crate) exact_forward: bool,
    pub(crate) seconds: [f64; 5],
    /// The acceptance proof: proven degree and height bounds, and the
    /// primes and points it checked.
    pub(crate) proof: ProofSummary,
}

/// What the acceptance proof of a modular replay needed.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct ProofSummary {
    pub(crate) degree: usize,
    pub(crate) bits: f64,
    pub(crate) primes: usize,
    pub(crate) points: usize,
    /// Planned work units of the admission or the proof.
    pub(crate) work: u128,
    /// Seconds spent bounding the rows, and checking them.
    pub(crate) bounds_seconds: f64,
    pub(crate) check_seconds: f64,
}

impl std::fmt::Display for ReplayReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.modular {
            write!(
                f,
                "modular: {} nodes, {} points, {} primes, degree {}, {} prunings{}; passes {:.3} s, interpolation {:.3} s, lifting {:.3} s, proof {:.3} s (bounds {:.3} s, checks {:.3} s; degree {}, {:.0} bits, {} primes, {} points), conversion {:.3} s",
                self.retained,
                self.points,
                self.primes,
                self.max_degree,
                self.restrictions,
                if self.forward { ", forward" } else { "" },
                self.seconds[0],
                self.seconds[1],
                self.seconds[2],
                self.seconds[3],
                self.proof.bounds_seconds,
                self.proof.check_seconds,
                self.proof.degree,
                self.proof.bits,
                self.proof.primes,
                self.proof.points,
                self.seconds[4],
            )
        } else if self.skipped {
            write!(
                f,
                "exact: {} nodes{}, modular skipped ({})",
                self.retained,
                if self.exact_forward { ", forward" } else { "" },
                match self.skip {
                    Some(Skipped::Deferred) => "another replay of the family is measuring it",
                    Some(Skipped::Family) => "an attempt of its family was declined",
                    Some(Skipped::Admitted) => "admitted as an exact replay",
                    Some(Skipped::Costlier) | None => "measured costlier",
                },
            )
        } else if let Some(reason) = &self.declined {
            write!(
                f,
                "exact: {} nodes{}, modular declined ({reason}; proof degree {}, {:.0} bits, ~{:.1e} work, bounds {:.3} s)",
                self.retained,
                if self.exact_forward { ", forward" } else { "" },
                self.proof.degree,
                self.proof.bits,
                self.proof.work as f64,
                self.proof.bounds_seconds
            )
        } else {
            write!(
                f,
                "exact: {} nodes{}",
                self.retained,
                if self.exact_forward { ", forward" } else { "" },
            )
        }
    }
}

/// The specialized guards of a raw graph on a fiber, as `replay_raw`.
fn fiber_guards(graph: &RawGraph, fiber: &EpsilonFiber, context: &RunContext) -> Result<Vec<Atom>> {
    let mut guards = BTreeSet::new();
    for guard in graph.guards() {
        context.cancellation.check()?;
        for factor in specialize_guard(guard, fiber)? {
            guards.insert(factor);
        }
    }
    Ok(guards.into_iter().collect())
}

/// Flatten `targets` through a compact raw graph on one exact regulator
/// fiber, like [`replay_raw`], spending at most `budget` on a modular proof.
#[cfg(test)]
pub(crate) fn replay_graph(
    graph: &RawGraph,
    targets: &[Integral],
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
    context: &RunContext,
    mode: ReplayMode,
    budget: ReplayBudget,
) -> Result<(RawReplay, ReplayReport)> {
    let (mut replays, report) = replay_graph_groups(
        graph,
        &[targets],
        fiber,
        substitution,
        context,
        mode,
        budget,
    )?;
    Ok((replays.pop().expect("one group"), report))
}

/// [`replay_graph`] of several target groups in one pass over the union of
/// their subgraphs. A target's row is its canonical flattening through the
/// graph, whichever other targets replay with it, so each group's replay
/// equals its own [`replay_graph`] replay; `budget` applies to the union.
/// [`prepare_replay`] lays the groups out first, before the budget is set.
#[cfg(test)]
pub(crate) fn replay_graph_groups(
    graph: &RawGraph,
    groups: &[&[Integral]],
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
    context: &RunContext,
    mode: ReplayMode,
    budget: ReplayBudget,
) -> Result<(Vec<RawReplay>, ReplayReport)> {
    prepare_replay(graph, groups, context)?.replay(fiber, substitution, context, mode, budget)
}

/// Target groups laid out on a graph for replay: the retained subgraph of
/// their union is known before any coefficient is specialized, so a caller
/// can bound concurrent large replays by it. A replay that has to wait for
/// its turn can [`park`](Self::park) its layout meanwhile.
pub(crate) struct PreparedReplay<'a> {
    graph: &'a RawGraph,
    /// The snapshot's parsed coefficients, if it keeps them.
    cache: Option<&'a ReplayCache>,
    groups: Vec<Vec<Integral>>,
    targets: Vec<Integral>,
    /// The layout, shared with concurrent replays of the same targets on
    /// the snapshot, or `None` while parked.
    shape: Option<Arc<Shape>>,
    /// Retained nodes, distinct retained coefficients, their atom byte size,
    /// and whether every target is interned: what the working set and modular
    /// eligibility are estimated from.
    retained: usize,
    used: usize,
    used_bytes: usize,
    rooted: bool,
}

/// Lay out the union of `groups` on `graph`, for itself alone.
#[cfg(test)]
pub(crate) fn prepare_replay<'a>(
    graph: &'a RawGraph,
    groups: &[&[Integral]],
    context: &RunContext,
) -> Result<PreparedReplay<'a>> {
    prepare_cached_replay(graph, None, groups, context)
}

/// Lay out the union of `groups` on `graph`, sharing the layout through
/// the snapshot's `cache` with the replays of the same targets that hold
/// it, and specializing with its parsed coefficients.
pub(crate) fn prepare_cached_replay<'a>(
    graph: &'a RawGraph,
    cache: Option<&'a ReplayCache>,
    groups: &[&[Integral]],
    context: &RunContext,
) -> Result<PreparedReplay<'a>> {
    let mut unique = BTreeSet::new();
    let targets = groups
        .iter()
        .flat_map(|g| g.iter())
        .filter(|t| unique.insert(*t))
        .cloned()
        .collect::<Vec<_>>();
    let shape = layout(graph, cache, &targets, context)?;
    Ok(PreparedReplay {
        graph,
        cache,
        groups: groups.iter().map(|g| g.to_vec()).collect(),
        targets,
        retained: shape.retained(),
        used: shape.used.len(),
        used_bytes: shape.used_bytes,
        rooted: shape.roots.iter().all(Option::is_some),
        shape: Some(shape),
    })
}

#[cfg(test)]
thread_local! {
    /// Layouts this thread parked, for tests of the replay gate.
    pub(crate) static PARKED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Peak bytes per retained node or distinct retained coefficient of a
/// replay, with a modular attempt (which plans its proof before it may
/// decline) and exactly. Measured alone with `bench_dumped_replays` (glibc
/// heap growth over the replay) on D186 `part0` (132,988 retained nodes,
/// about 125,000 coefficients): 95 to 96 MB, 371 bytes, with a modular
/// attempt, and 49 MB exactly, 191 bytes, or 61 MB, 240 bytes, for the
/// first replay of a snapshot, which parses the coefficients it keeps; and
/// on D187 `part0` (31,853 nodes, about 32,700 coefficients): 23 MB, 360
/// bytes, and 14 to 17 MB, 215 to 265 bytes. (The earlier 640 and 384
/// bytes were measured over concurrent replays, which count each other's
/// memory.)
const MODULAR_UNIT_BYTES: usize = 384;
const EXACT_UNIT_BYTES: usize = 224;
/// Subgraphs with more distinct retained coefficients or larger retained
/// coefficient atoms than these skip modular replay and take the univariate
/// exact path directly: `compact::specialize` and `proof::Atoms::new` would
/// allocate gigabytes and exceed `proof::MAX_PROOF_BYTES` (128 MiB) or spend
/// minutes factoring millions of polynomials only to decline.
pub(crate) const MODULAR_MAX_COEFFICIENTS: usize = 512_000;
pub(crate) const MODULAR_MAX_BYTES: usize = 256 << 20;

/// Whether a replay of `retained` nodes and `used` distinct retained
/// coefficients (`used_bytes` of atoms), whose targets are all interned
/// (`rooted`), attempts a modular replay in `mode` with `budget` before any
/// exact one.
fn attempts_modular(
    retained: usize,
    used: usize,
    used_bytes: usize,
    rooted: bool,
    mode: ReplayMode,
    budget: ReplayBudget,
) -> bool {
    let eligible = match mode {
        ReplayMode::Modular { minimum_nodes } => {
            retained >= minimum_nodes
                && rooted
                && used <= MODULAR_MAX_COEFFICIENTS
                && used_bytes <= MODULAR_MAX_BYTES
        }
        ReplayMode::Exact => false,
    };
    eligible && matches!(budget, ReplayBudget::Work(_))
}

/// The layout of `targets` on `graph`, shared through `cache`.
fn layout(
    graph: &RawGraph,
    cache: Option<&ReplayCache>,
    targets: &[Integral],
    context: &RunContext,
) -> Result<Arc<Shape>> {
    #[cfg(feature = "native")]
    if let Some(cache) = cache {
        return cache.shape(graph, targets, context);
    }
    let _ = cache;
    Ok(Arc::new(Shape::new(graph, targets, context)?))
}

/// Working-set byte estimate from retained node/coefficient counts and retained
/// atom bytes. Above `MODULAR_MAX_BYTES` (256 MiB), exact forward substitution
/// sits atop a multi-hundred-MB/multi-GB resident DAG and `ReplayCache` and
/// expands intermediate rational polynomials several-fold; charging `6x`
/// prevents admitting 2-3 concurrent multi-GB replays inside a tight cgroup.
fn replay_working_set_bytes(
    retained: usize,
    used: usize,
    used_bytes: usize,
    modular: bool,
) -> usize {
    let units = retained.saturating_add(used);
    let by_count = units.saturating_mul(if modular {
        MODULAR_UNIT_BYTES
    } else {
        EXACT_UNIT_BYTES
    });
    let by_bytes = used_bytes.saturating_mul(if modular {
        3
    } else if used_bytes > MODULAR_MAX_BYTES {
        6
    } else {
        2
    });
    by_count.max(by_bytes)
}

impl PreparedReplay<'_> {
    /// Whether [`Self::replay`] in `mode` with `budget` attempts a modular
    /// replay first.
    pub(crate) fn attempts_modular(&self, mode: ReplayMode, budget: ReplayBudget) -> bool {
        attempts_modular(
            self.retained,
            self.used,
            self.used_bytes,
            self.rooted,
            mode,
            budget,
        )
    }

    /// Retained nodes of the union: rules on a path to a leaf, and leaves.
    pub(crate) fn retained(&self) -> usize {
        self.retained
    }

    /// Estimated peak bytes of [`Self::replay`] in `mode` with `budget`.
    /// Scales with both retained node/coefficient count and the actual byte
    /// footprint of the retained coefficient atoms so graphs with large
    /// high-degree coefficients do not admit multiple multi-gigabyte replays
    /// at once.
    pub(crate) fn working_set(&self, mode: ReplayMode, budget: ReplayBudget) -> usize {
        let modular = attempts_modular(
            self.retained,
            self.used,
            self.used_bytes,
            self.rooted,
            mode,
            budget,
        );
        replay_working_set_bytes(self.retained, self.used, self.used_bytes, modular)
    }

    /// Release the layout until [`Self::replay`] lays it out again, the
    /// same way: for a replay that waits for its turn, during which the
    /// layout of a large subgraph (several megabytes, mostly a rank per
    /// graph node) would only be held.
    pub(crate) fn park(&mut self) {
        #[cfg(test)]
        PARKED.with(|parked| parked.set(parked.get() + 1));
        self.shape = None;
    }

    /// Replay every group on one fiber.
    pub(crate) fn replay(
        self,
        fiber: &EpsilonFiber,
        substitution: ExactSubstitution,
        context: &RunContext,
        mode: ReplayMode,
        budget: ReplayBudget,
    ) -> Result<(Vec<RawReplay>, ReplayReport)> {
        #[cfg(test)]
        bench::record(self.graph, self.retained, &self.groups, fiber, substitution);
        let Self {
            graph,
            cache,
            groups,
            targets,
            shape,
            ..
        } = self;
        let shape = match shape {
            Some(shape) => shape,
            None => layout(graph, cache, &targets, context)?,
        };
        let (rows, guards, report) = replay_rows(
            graph,
            cache,
            &targets,
            &shape,
            fiber,
            substitution,
            context,
            mode,
            budget,
        )?;
        drop(shape);
        let replays = groups
            .iter()
            .map(|group| {
                let rows = group
                    .iter()
                    .filter_map(|t| rows.get(t).map(|r| (t.clone(), r.clone())))
                    .collect();
                assemble(graph, group, rows, guards.clone())
            })
            .collect::<Result<Vec<_>>>()?;
        Ok((replays, report))
    }
}

/// The rows of `targets` and the graph's guards on the fiber.
#[allow(clippy::too_many_arguments)]
fn replay_rows(
    graph: &RawGraph,
    cache: Option<&ReplayCache>,
    targets: &[Integral],
    shape: &Shape,
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
    context: &RunContext,
    mode: ReplayMode,
    budget: ReplayBudget,
) -> Result<(ExactRows, Vec<Atom>, ReplayReport)> {
    context.cancellation.check()?;
    let guards = fiber_guards(graph, fiber, context)?;
    let mut report = ReplayReport {
        retained: shape.retained(),
        ..Default::default()
    };
    // Without a snapshot's cache, this replay parses for itself.
    let local = ReplayCache::default();
    let cache = cache.unwrap_or(&local);
    compact::with_workers(context, |workers| {
        let started = std::time::Instant::now();
        // Eligible for a modular attempt, whatever the budget.
        let modular = attempts_modular(
            shape.retained(),
            shape.used.len(),
            shape.used_bytes,
            shape.roots.iter().all(Option::is_some),
            mode,
            ReplayBudget::Work(0),
        );
        // The scan of every reachable coefficient, which also rejects a
        // non-scalar one on an edge that no row retains. Only a modular
        // attempt and the generic fallback make it. The direct exact rows
        // read the retained coefficients alone, so a graph with such a
        // coefficient would give rows on that path and this error on the
        // others; no graph of the reducer has one.
        let variables = || compact::Variables::new(graph, shape, fiber, context);
        let mut exact_started = None;
        let input = match budget {
            ReplayBudget::Work(max_work) if modular => {
                let variables = variables()?;
                // The modular attempt and, if it declines, the exact replay
                // use the same specialized coefficients.
                let specialized = compact::specialize(graph, shape, &variables, workers, context)?;
                let specialization = started.elapsed().as_secs_f64();
                let rows = modular_rows(
                    graph,
                    targets,
                    shape,
                    specialized,
                    &variables.variables,
                    context,
                    max_work,
                    &mut report,
                    workers,
                )?;
                report.modular_seconds = started.elapsed().as_secs_f64();
                let specialized = match rows {
                    Ok(rows) => {
                        report.modular = true;
                        return Ok((rows, guards, report));
                    }
                    Err((reason, specialized)) => {
                        report.declined = Some(reason);
                        specialized
                    }
                };
                // An exact replay alone specializes too.
                exact_started = Some((specialization, std::time::Instant::now()));
                declined_input(graph, shape, &variables, specialized, workers, context)?
            }
            _ => {
                report.skipped = modular && budget == ReplayBudget::Skip;
                direct_input(graph, cache, shape, fiber, workers, context)?.map_or_else(
                    || -> Result<ExactInput> {
                        let variables = variables()?;
                        let coefficients =
                            compact::coefficients(graph, shape, &variables, workers, context)?;
                        Ok(ExactInput::Generic(
                            coefficients,
                            variables.variables.clone(),
                        ))
                    },
                    Ok,
                )?
            }
        };
        let rows = exact_rows(
            graph,
            targets,
            shape,
            input,
            substitution,
            workers,
            context,
            &mut report,
        )?;
        report.exact_seconds = match exact_started {
            Some((specialization, converting)) => {
                specialization + converting.elapsed().as_secs_f64()
            }
            None => started.elapsed().as_secs_f64(),
        };
        Ok((rows, guards, report))
    })
}

/// The coefficients of an exact replay: canonical coefficients for the
/// generic arithmetic, or values in one variable for [`univariate`].
enum ExactInput<'a> {
    /// Canonical coefficients and their arithmetic variables.
    Generic(Vec<Coefficient>, Arc<Vec<PolyVariable>>),
    #[cfg(feature = "native")]
    Univariate {
        /// The one variable of the values, or none.
        variables: Vec<PolyVariable>,
        table: univariate::Table,
        coefficients: Values<'a>,
    },
    /// Holds the lifetime without the native arithmetic.
    #[cfg(not(feature = "native"))]
    #[allow(dead_code)]
    Never(std::marker::PhantomData<&'a ()>, std::convert::Infallible),
}

/// The values of the local coefficients in one variable.
#[cfg(feature = "native")]
enum Values<'a> {
    /// Every value, made.
    Made(Vec<univariate::Value>),
    /// Values made from the snapshot's parsed coefficients when the rows
    /// need them, from the factored primitive denominator `ids[c]` of each
    /// local coefficient `c` (graph coefficient `shape.used[c]`).
    Lazy {
        denominators: univariate::Denominators,
        ids: Vec<u32>,
        specializer: cache::Specializer<'a>,
    },
}

/// The local coefficients of `shape` evaluated directly on `fiber` in one
/// variable, if the univariate arithmetic applies; `None` if the generic
/// specialization must run. Only the denominators are specialized and
/// factored here; each value is made when the rows need it.
fn direct_input<'a>(
    graph: &'a RawGraph,
    cache: &'a ReplayCache,
    shape: &Shape,
    fiber: &EpsilonFiber,
    workers: parallel::Workers<'_>,
    context: &RunContext,
) -> Result<Option<ExactInput<'a>>> {
    #[cfg(feature = "native")]
    if univariate_rows() {
        let Some((symbol, denominators)) =
            cache::denominators(cache, graph, shape, fiber, workers, context)?
        else {
            return Ok(None);
        };
        let variables = symbol
            .map(PolyVariable::Symbol)
            .into_iter()
            .collect::<Vec<_>>();
        let arc = Arc::new(variables.clone());
        return Ok(
            univariate::factored(denominators, &arc, workers, context)?.map(
                |(table, denominators, ids)| ExactInput::Univariate {
                    variables,
                    table,
                    coefficients: Values::Lazy {
                        denominators,
                        ids,
                        specializer: cache::Specializer::new(cache, graph, fiber),
                    },
                },
            ),
        );
    }
    let _ = (graph, cache, shape, fiber, workers, context);
    Ok(None)
}

/// The coefficients for the exact replay after a declined modular attempt.
fn declined_input(
    graph: &RawGraph,
    shape: &Shape,
    variables: &compact::Variables,
    specialized: compact::Specialized,
    workers: parallel::Workers<'_>,
    context: &RunContext,
) -> Result<ExactInput<'static>> {
    #[cfg(feature = "native")]
    if univariate_rows()
        && let compact::Specialized::Dense {
            fractions,
            variables: dense_variables,
            variable,
        } = specialized
    {
        let one = variable
            .map(|v| dense_variables[v].clone())
            .into_iter()
            .collect::<Vec<_>>();
        let arc = Arc::new(one.clone());
        return match univariate::values_of(
            univariate::densified(fractions),
            &arc,
            workers,
            context,
        )? {
            Some((table, values)) => Ok(ExactInput::Univariate {
                variables: one,
                table,
                coefficients: Values::Made(values),
            }),
            // Specialize again for the generic arithmetic.
            None => Ok(ExactInput::Generic(
                compact::coefficients(graph, shape, variables, workers, context)?,
                variables.variables.clone(),
            )),
        };
    }
    let _ = (graph, shape);
    Ok(ExactInput::Generic(
        compact::convert(specialized, workers, context)?,
        variables.variables.clone(),
    ))
}

/// Exact rows keyed by target, nonzero entries only.
type ExactRows = BTreeMap<Integral, LinearCombination>;

/// The exact rows of `targets` from the converted local coefficients of
/// `shape`, in the direction the expander's `substitution` would choose.
#[allow(clippy::too_many_arguments)]
fn exact_rows(
    graph: &RawGraph,
    targets: &[Integral],
    shape: &Shape,
    input: ExactInput<'_>,
    substitution: ExactSubstitution,
    workers: parallel::Workers<'_>,
    context: &RunContext,
    report: &mut ReplayReport,
) -> Result<ExactRows> {
    // A requested integral that is not interned is its own leaf.
    let missing = shape.roots.iter().filter(|r| r.is_none()).count();
    let terminals = shape.terminals.len() + missing;
    let direction = compact::direction(
        graph,
        shape,
        substitution,
        targets.len(),
        terminals,
        context,
    )?;
    context.emit(Progress::SubstitutionPlan {
        roots: targets.len(),
        retained_nodes: shape.retained() + missing,
        terminals,
        minimum_lines: 0,
        backward: direction.is_backward(),
        weighted: false,
    })?;
    report.exact_forward = !direction.is_backward();
    let ranks = shape
        .roots
        .iter()
        .filter_map(|r| shape.root_rank(*r))
        .collect::<Vec<_>>();
    let leaf = |t: u32| graph.integral(shape.nodes[shape.terminals[t as usize] as usize]);
    let (coefficients, variables) = match input {
        ExactInput::Generic(coefficients, variables) => {
            // Canonical coefficients in one variable take the univariate
            // arithmetic too.
            #[cfg(feature = "native")]
            if univariate_rows()
                && let Ok(variable) = univariate::active_variable(&coefficients)
                && let Some((table, values)) = univariate::values(&coefficients, variable)
            {
                drop(coefficients);
                let one = variable
                    .map(|v| variables[v].clone())
                    .into_iter()
                    .collect::<Vec<_>>();
                let terms = univariate_terms(
                    shape,
                    direction,
                    &ranks,
                    &one,
                    &table,
                    Values::Made(values),
                    &leaf,
                    workers,
                    context,
                )?;
                return Ok(exact_rows_of(
                    targets,
                    shape,
                    &CoefficientField::new(variables),
                    terms,
                ));
            }
            (coefficients, variables)
        }
        #[cfg(feature = "native")]
        ExactInput::Univariate {
            variables,
            table,
            coefficients,
        } => {
            let terms = univariate_terms(
                shape,
                direction,
                &ranks,
                &variables,
                &table,
                coefficients,
                &leaf,
                workers,
                context,
            )?;
            let field = CoefficientField::new(Arc::new(variables));
            return Ok(exact_rows_of(targets, shape, &field, terms));
        }
        #[cfg(not(feature = "native"))]
        ExactInput::Never(_, never) => match never {},
    };
    let field = CoefficientField::new(variables.clone());
    let rows = if direction.is_backward() {
        compact::backward(shape, coefficients, &field, &ranks, context)?
    } else {
        let rows =
            compact::forward_rows(shape, &coefficients, &variables, &ranks, workers, context)?;
        drop(coefficients);
        rows
    };
    let terms = workers.map(&rows, |row| {
        row.iter()
            .map(|(t, c)| (leaf(*t), coefficient_atom(c)))
            .collect::<LinearCombination>()
    });
    drop(rows);
    Ok(exact_rows_of(targets, shape, &field, terms))
}

/// The rows of the retained `ranks` in the univariate arithmetic, as
/// combinations of leaves.
#[cfg(feature = "native")]
#[allow(clippy::too_many_arguments)]
fn univariate_terms(
    shape: &Shape,
    direction: substitution::Direction,
    ranks: &[u32],
    variables: &[PolyVariable],
    table: &univariate::Table,
    coefficients: Values<'_>,
    leaf: &(dyn Fn(u32) -> Integral + Sync),
    workers: parallel::Workers<'_>,
    context: &RunContext,
) -> Result<Vec<LinearCombination>> {
    let rows = match coefficients {
        Values::Made(values) if direction.is_backward() => {
            univariate::backward_values(shape, table, values, ranks, context)?
        }
        Values::Lazy {
            denominators,
            ids,
            mut specializer,
        } if direction.is_backward() => univariate::backward(
            shape,
            table,
            ids.len(),
            |ws, c| {
                let fraction = specializer.fraction(shape.used[c]);
                univariate::made(table, &denominators, ws, ids[c], fraction)
            },
            ranks,
            context,
        )?,
        Values::Made(values) => {
            univariate::forward_rows(shape, table, &values, ranks, workers, context)?
        }
        Values::Lazy {
            denominators,
            ids,
            specializer,
        } => {
            // Forward rows read every coefficient from every root at once.
            let values = made_values(
                shape,
                table,
                &denominators,
                &ids,
                specializer,
                workers,
                context,
            )?;
            univariate::forward_rows(shape, table, &values, ranks, workers, context)?
        }
    };
    let rows = univariate::atoms(rows, table, variables, workers, context)?;
    Ok(rows
        .into_iter()
        .map(|row| {
            row.into_iter()
                .map(|(t, a)| (leaf(t), a))
                .collect::<LinearCombination>()
        })
        .collect())
}

/// Every lazy value, shared with `workers` in chunks.
#[cfg(feature = "native")]
fn made_values(
    shape: &Shape,
    table: &univariate::Table,
    denominators: &univariate::Denominators,
    ids: &[u32],
    specializer: cache::Specializer<'_>,
    workers: parallel::Workers<'_>,
    context: &RunContext,
) -> Result<Vec<univariate::Value>> {
    const CHUNK: usize = 256;
    let ranges = (0..ids.len())
        .step_by(CHUNK)
        .map(|start| start..(start + CHUNK).min(ids.len()))
        .collect::<Vec<_>>();
    let template = specializer.another();
    let mut owner = (specializer, univariate::Workspace::default());
    let chunks = workers.map_with(
        &ranges,
        &mut owner,
        || (template.another(), univariate::Workspace::default()),
        |(specializer, ws), range| -> Result<Vec<univariate::Value>> {
            context.cancellation.check()?;
            Ok(range
                .clone()
                .map(|c| {
                    let fraction = specializer.fraction(shape.used[c]);
                    univariate::made(table, denominators, ws, ids[c], fraction)
                })
                .collect())
        },
    );
    let mut out = Vec::with_capacity(ids.len());
    for chunk in chunks {
        out.extend(chunk?);
    }
    Ok(out)
}

/// Rows keyed by target from the rows of the retained roots, in order.
fn exact_rows_of(
    targets: &[Integral],
    shape: &Shape,
    field: &CoefficientField,
    terms: Vec<LinearCombination>,
) -> ExactRows {
    let mut terms = terms.into_iter();
    let mut out = ExactRows::new();
    for (target, root) in targets.iter().zip(&shape.roots) {
        let row = match root {
            None => LinearCombination::from([(target.clone(), coefficient_atom(&field.one()))]),
            Some(_) if shape.root_rank(*root).is_some() => {
                terms.next().expect("one row per retained root")
            }
            Some(_) => LinearCombination::new(),
        };
        out.insert(target.clone(), row);
    }
    out
}

fn assemble(
    graph: &RawGraph,
    targets: &[Integral],
    rows: ExactRows,
    guards: Vec<Atom>,
) -> Result<RawReplay> {
    let mut leaves = BTreeSet::new();
    let mut uncovered = BTreeSet::new();
    let mut rules = BTreeMap::new();
    for (integral, terms) in rows {
        for leaf in terms.keys() {
            if !graph.id(leaf).is_some_and(|id| graph.visited(id)) {
                uncovered.insert(leaf.clone());
            }
            leaves.insert(leaf.clone());
        }
        if graph.contains_rule(&integral) {
            rules.insert(integral, terms);
        }
    }
    if !uncovered.is_empty() {
        return Ok(RawReplay::Uncovered(uncovered));
    }
    let out = Reduction {
        rules,
        residuals: leaves.into_iter().collect(),
        nonzero_conditions: guards,
    };
    for target in targets {
        out.expand(target)?;
    }
    Ok(RawReplay::Reduced(out))
}

/// The modular rows of `targets` from their specialized local
/// coefficients, or why the subgraph must replay exactly together with the
/// coefficients for it. The attempt holds one copy of the coefficients:
/// each specialized chunk is released once it is dense, and a decline
/// hands the dense fractions back.
#[allow(clippy::too_many_arguments)]
fn modular_rows(
    graph: &RawGraph,
    targets: &[Integral],
    shape: &Shape,
    specialized: Vec<Vec<(Polynomial, Polynomial)>>,
    variables: &Arc<Vec<PolyVariable>>,
    context: &RunContext,
    max_work: u128,
    report: &mut ReplayReport,
    workers: parallel::Workers<'_>,
) -> Result<std::result::Result<ExactRows, (String, compact::Specialized)>> {
    let mut active = BTreeSet::new();
    for (numerator, denominator) in specialized.iter().flatten() {
        for polynomial in [numerator, denominator]
            .into_iter()
            .filter(|p| p.nvars() > 0)
        {
            for exponents in polynomial.exponents_iter() {
                active.extend(
                    exponents
                        .iter()
                        .enumerate()
                        .filter(|(_, e)| **e != 0)
                        .map(|(i, _)| i),
                );
            }
        }
    }
    if active.len() > 1 {
        return Ok(Err((
            format!("{} variables", active.len()),
            compact::Specialized::Polynomials(specialized),
        )));
    }
    let variable = active.first().copied();
    let mut coefficients = Vec::with_capacity(specialized.iter().map(Vec::len).sum());
    for chunk in specialized {
        coefficients.extend(chunk.into_iter().map(|(n, d)| Fraction {
            numerator: modular::dense(&n, variable).expect("one active variable"),
            denominator: modular::dense(&d, variable).expect("one active variable"),
        }));
    }

    // The retained subgraph as a post-ordered program (first children
    // first); leaves in integral order.
    let ids = shape.roots.iter().flatten().copied().collect::<Vec<_>>();
    let order = compact::post_order(graph, &ids, false, context)?;
    let mut position = vec![compact::NONE; shape.retained()];
    let mut program = Program {
        offsets: vec![0],
        leaf: Vec::new(),
        children: Vec::new(),
        coefficient: Vec::new(),
        coefficients,
        roots: Vec::new(),
        leaves: shape.terminals.len(),
    };
    for &node in &order {
        let r = shape.rank[node as usize];
        if r == compact::NONE {
            continue;
        }
        position[r as usize] = program.leaf.len() as u32;
        let terminal = shape.terminal[r as usize];
        if terminal == compact::NONE {
            program.leaf.push(NO_LEAF);
            for e in shape.edges(r) {
                program.children.push(position[shape.children[e] as usize]);
                program.coefficient.push(shape.coefficient[e]);
            }
        } else {
            program.leaf.push(terminal);
        }
        program.offsets.push(program.children.len() as u32);
    }
    drop(order);
    let leaf_ids = shape
        .terminals
        .iter()
        .map(|r| shape.nodes[*r as usize])
        .collect::<Vec<_>>();
    let roots = targets
        .iter()
        .zip(&shape.roots)
        .map(|(target, root)| {
            let position = shape.root_rank(*root).map(|r| position[r as usize]);
            (target.clone(), position)
        })
        .collect::<Vec<_>>();
    drop(position);
    program.roots = roots.iter().filter_map(|(_, p)| *p).collect();
    let mut telemetry = modular::Telemetry::default();
    let check = || context.cancellation.check();
    let started = std::time::Instant::now();
    let helpers = modular::proof::ProofHelpers {
        workers,
        cancellation: &context.cancellation,
    };
    let replayed =
        modular::replay_with(&program, &mut telemetry, max_work, &check, Some(helpers))?;
    let total = started.elapsed().as_secs_f64();
    report.points = telemetry.points;
    report.primes = telemetry.primes;
    report.max_degree = telemetry.max_degree;
    report.restrictions = telemetry.restrictions;
    report.forward = telemetry.forward;
    report.admitted = telemetry.admitted;
    report.proof = ProofSummary {
        degree: telemetry.proof.max_degree,
        bits: telemetry.proof.max_bits,
        primes: telemetry.proof.primes,
        points: telemetry.proof.points,
        work: telemetry.proof.work,
        bounds_seconds: telemetry.proof.bounds_seconds,
        check_seconds: telemetry.proof.check_seconds,
    };
    report.seconds = [
        telemetry.evaluation,
        telemetry.interpolation,
        telemetry.lifting,
        total - telemetry.evaluation - telemetry.interpolation - telemetry.lifting,
        0.0,
    ];
    let started = std::time::Instant::now();
    let rows = match replayed {
        Ok(rows) => rows,
        Err(decline) => {
            return Ok(Err((
                format!("{decline:?}"),
                compact::Specialized::Dense {
                    fractions: std::mem::take(&mut program.coefficients),
                    variables: variables.clone(),
                    variable,
                },
            )));
        }
    };
    drop(program);

    // Canonical coefficients, sharing denominator factorizations.
    let mut converter = Converter {
        variables: match variable {
            Some(variable) => Arc::new(vec![variables[variable].clone()]),
            None => Arc::new(Vec::new()),
        },
        factors: Default::default(),
    };
    let mut out = ExactRows::new();
    let mut rows = rows.into_iter();
    for (target, position) in roots {
        context.cancellation.check()?;
        let row = if position.is_some() {
            rows.next().expect("one row per retained root")
        } else {
            Vec::new()
        };
        let terms = row
            .into_iter()
            .map(|(leaf, f)| (graph.integral(leaf_ids[leaf as usize]), converter.atom(&f)))
            .collect::<LinearCombination>();
        out.insert(target, terms);
    }
    report.seconds[4] = started.elapsed().as_secs_f64();
    Ok(Ok(out))
}

/// Converts reconstructed functions into the canonical factorized form of
/// exact replay, factoring each distinct denominator once.
struct Converter {
    variables: Arc<Vec<PolyVariable>>,
    factors: ahash::HashMap<Vec<Integer>, Vec<(Polynomial, usize)>>,
}

impl Converter {
    fn polynomial(&self, coefficients: &[Integer]) -> Polynomial {
        let mut p = Polynomial::new(&Z, Some(coefficients.len()), self.variables.clone());
        if self.variables.is_empty() {
            return match coefficients.first() {
                Some(c) => p.constant(c.clone()),
                None => p,
            };
        }
        for (k, c) in coefficients.iter().enumerate() {
            if !c.is_zero() {
                p.append_monomial(c.clone(), &[k as u16]);
            }
        }
        p
    }

    fn atom(&mut self, f: &modular::Function) -> Atom {
        let lcm = f
            .numerator
            .iter()
            .chain(&f.denominator)
            .fold(Integer::one(), |l, c| l.lcm(c.denominator_ref()));
        let scale = |c: &Rational| c.numerator_ref() * &(&lcm / c.denominator_ref());
        let numerator = f.numerator.iter().map(scale).collect::<Vec<_>>();
        let denominator = f.denominator.iter().map(scale).collect::<Vec<_>>();
        let n = self.polynomial(&numerator);
        let factors = match self.factors.get(&denominator) {
            Some(factors) => factors.clone(),
            // A constant denominator has no factors to share.
            None if self.variables.is_empty() => vec![(self.polynomial(&denominator), 1)],
            None => {
                let factors = self.polynomial(&denominator).factor();
                self.factors.insert(denominator.clone(), factors.clone());
                factors
            }
        };
        // Reconstructed fractions are reduced; keep the factorization only
        // if no factor divides the numerator, else let Symbolica cancel.
        let reduced = factors
            .iter()
            .all(|(base, _)| base.is_constant() || n.gcd(base).is_constant());
        let value = if reduced {
            FactorizedRationalPolynomial::from_num_den(n, factors, &Z, false)
        } else {
            FactorizedRationalPolynomial::from_num_den(
                n,
                vec![(self.polynomial(&denominator), 1)],
                &Z,
                true,
            )
        };
        rational_atom(&value)
    }
}
