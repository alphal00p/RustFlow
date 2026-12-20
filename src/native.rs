//! Runtime orchestration of RustRed's native exact sector solver with a
//! factorized coefficient field. Source derivation, zero certificates, seed
//! search and exact replay remain entirely in RustRed.
mod coefficient;
mod envelope;
mod family_cache;
mod graph_replay;
mod modular_replay;
pub(crate) mod parallel;
mod parametric;
mod raw_graph;
mod raw_support;
mod rule_index;
mod substitution;
mod support_probe;
mod symmetry;

/// Sector batches solved concurrently through shared fit workers. Each holds
/// a transient exact elimination; a small wave bounds their peak memory.
const SHARED_SECTOR_WAVE: usize = 8;

use crate::family::{ConvertedFamily, substitute};
use crate::reduction::{LinearCombination, Reduction, RustRedBackend};
use crate::{Error, Integral, IntegralFamily, Progress, Result, RunContext};
pub(crate) use graph_replay::{
    FamilyCost, PreparedReplay, Probe, ReplayBudget, ReplayCache, ReplayCost, ReplayMode,
    ReplayReport, Skipped, prepare_cached_replay,
};
#[cfg(test)]
pub(crate) use graph_replay::{PARKED, prepare_replay, replay_graph, replay_graph_groups};
pub(crate) use parametric::memo::Memo as RayMemo;
#[cfg(test)]
pub(crate) use parametric::memo::Telemetry;
pub(crate) use parametric::memo::{probe_override_active, probe_override_events};
pub(crate) use family_cache::{FamilyCache, PhaseTimes};
pub(crate) use raw_graph::RawGraph;
use rayon::prelude::*;
use rustred::sector::{
    Mask,
    zero::{Analyzer, Decision},
};
use rustred::solver::{
    CoordinateCase, NumericalExactBackend, SearchOptions, SectorConfig, SectorSolver, SourceSystem,
};
use std::collections::{BTreeMap, BTreeSet};
pub(crate) use substitution::ExactSubstitution;
use substitution::{AdaptivePlan, Direction, ForwardReason};
use support_probe::{ProbeBudget, ProofBudget, Witness};
use symbolica::prelude::*;

/// The capability error for a family with `slots` scalar products (lines and
/// irreducible numerators) that RustRed's arity registry was not compiled
/// for. A vacuum family of L loops has L(L+1)/2 slots: 15 at five loops, 21 at
/// six. The default registry is 1-16; the registry is chosen when RustRed is
/// built, not at run time (`docs/higher-loop-reduction.md`).
pub(crate) fn uncompiled_arity(slots: usize) -> Error {
    let compiled = rustred::compiled_runtime_arities();
    let wanted = compiled
        .iter()
        .copied()
        .chain([slots])
        .collect::<BTreeSet<_>>()
        .into_iter()
        .map(|n| n.to_string())
        .collect::<Vec<_>>()
        .join(",");
    Error::Unsupported(format!(
        "native runtime was compiled for {compiled:?} scalar-product slots; received {slots}. \
         Rebuild with the cargo feature runtime-arity-selection and \
         RUSTRED_RUNTIME_ARITIES={wanted} in the build environment \
         (see docs/higher-loop-reduction.md)"
    ))
}

pub(crate) fn reduce(
    family: &ConvertedFamily,
    original: &IntegralFamily,
    dimension: &Atom,
    targets: &[Vec<i16>],
    options: &RustRedBackend,
    context: &RunContext,
    cuts: Option<&crate::cuts::CutFamily>,
    seed: Option<&crate::reduction::ResolvedIdentityBank>,
    provider: Option<&dyn crate::reduction::NativeIdentityProvider>,
    substitution: ExactSubstitution,
    epsilon: Option<&Rational>,
) -> Result<Reduction> {
    let cut_options;
    let options = if cuts.is_some() {
        cut_options = RustRedBackend {
            bubble_subloops: false,
            parametric_rules: false,
            symmetry_rules: false,
            ..options.clone()
        };
        &cut_options
    } else {
        options
    };
    rustred::dispatch_arity!(
        family.family.denominator_count(),
        solve(family, original, dimension, targets, options, context, cuts, seed, provider, substitution, epsilon, None),
        n => Err(uncompiled_arity(n))
    )
}

/// A raw symbolic-regulator native search. Rules keep the regulator symbolic
/// and are never flattened. Exact frontier pruning between rounds runs on the
/// `frontier` fiber only, so a leaf whose coefficient cancels on that fiber
/// alone may stay unsearched; every replay on another fiber must therefore
/// check that its residual leaves were searched (the graph's visited flags).
///
/// A raw search holds its rules only in its [`rule_index::RuleIndex`]: each
/// distinct integral and coefficient once, each rule as a row of ids. It
/// starts an extension from the earlier graph's index and returns its graph
/// assembled from the index, so the rules are never held as ordered maps of
/// integrals and coefficient expressions (D186's `part0`: 191,000 rules with
/// 1,004,000 terms over 125,500 distinct coefficients).
pub(crate) struct RawSearch {
    pub(crate) frontier: EpsilonFiber,
    /// The rules and searched integrals of earlier searches of this family.
    pub(crate) restart: Option<RawRestart>,
}

/// The state an extension of a raw graph starts from: the graph's rules as
/// an index, its residuals and guards, and its searched integrals except the
/// requested ones, which are searched again.
pub(crate) struct RawRestart {
    index: rule_index::RuleIndex,
    residuals: Vec<Integral>,
    guards: Vec<Atom>,
    visited: BTreeSet<Integral>,
}

impl RawRestart {
    /// What [`RawGraph::to_parts`] gives a restart, without its ordered maps.
    pub(crate) fn new(graph: &RawGraph, requested: &[Vec<i16>]) -> Self {
        let ids = 0..graph.len() as u32;
        let mut visited = ids
            .clone()
            .filter(|&id| graph.visited(id))
            .map(|id| graph.integral(id))
            .collect::<BTreeSet<_>>();
        for target in requested {
            visited.remove(&Integral(target.clone()));
        }
        Self {
            index: rule_index::RuleIndex::from_graph(graph),
            residuals: ids
                .filter(|&id| graph.residual(id))
                .map(|id| graph.integral(id))
                .collect(),
            guards: graph.guards().to_vec(),
            visited,
        }
    }

    /// The number of rules the search starts from.
    pub(crate) fn rules(&self) -> usize {
        self.index.rule_count()
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn reduce_raw(
    family: &ConvertedFamily,
    original: &IntegralFamily,
    dimension: &Atom,
    targets: &[Vec<i16>],
    options: &RustRedBackend,
    context: &RunContext,
    substitution: ExactSubstitution,
    raw: &mut RawSearch,
) -> Result<RawGraph> {
    if options.checkpoints.is_some() {
        return Err(Error::Unsupported(
            "raw symbolic native searches do not use stage checkpoints".into(),
        ));
    }
    let mut graph = None;
    rustred::dispatch_arity!(
        family.family.denominator_count(),
        solve(family, original, dimension, targets, options, context, None, None, None, substitution, None, Some((&mut *raw, &mut graph))),
        n => Err(uncompiled_arity(n))
    )?;
    graph.ok_or_else(|| Error::Reduction("a raw search returns its graph".into()))
}
fn cut_stage_key(key: String, cuts: Option<&str>) -> String {
    cuts.map_or_else(
        || key.clone(),
        |cuts| {
            blake3::hash(format!("native-cut-v1:{cuts}:{key}").as_bytes())
                .to_hex()
                .to_string()
        },
    )
}
/// Build `sector`'s solver once, with the configuration a level search uses.
fn ensure_solver<'s, const N: usize>(
    solvers: &mut BTreeMap<[bool; N], SectorSolver<'s, N>>,
    configs: &mut BTreeMap<[bool; N], SectorConfig<N>>,
    sources: &'s SourceSystem<N>,
    sector: [bool; N],
    deltas: [bool; N],
    zero: &Arc<[[bool; N]]>,
    patterns: &BTreeMap<[bool; N], Option<crate::bubble::Bubble>>,
) -> Result<()> {
    if let std::collections::btree_map::Entry::Vacant(entry) = solvers.entry(sector) {
        #[cfg(test)]
        level_hooks::built(&level_hooks::SOLVERS, &sector);
        let config = SectorConfig {
            deltas,
            zero_sectors: zero.clone(),
            permutation: patterns.get(&sector).and_then(|p| p.as_ref()).map(|p| {
                p.permutation()
                    .try_into()
                    .expect("bubble permutation arity")
            }),
            // Ray lifts rebuild only their targets' rows from a block
            // elimination; each is the factorized lift's monic row.
            numerical_exact_backend: NumericalExactBackend::SparseTargetOnlyFactorized,
            symbolic_exact_backend: rustred::solver::SymbolicExactBackend::SparseFactorized,
            ..Default::default()
        };
        configs.insert(sector, config.clone());
        entry.insert(SectorSolver::new(sources, sector, config).map_err(native_error)?);
    }
    Ok(())
}

/// One generic numerator-domain search started ahead: a sector and the
/// configuration its level's solver has.
type AheadItem<const N: usize> = ([bool; N], SectorConfig<N>);
type AheadJob<const N: usize> =
    dyn Fn(&AheadItem<N>) -> Option<parametric::GenericSearch<N>> + Send + Sync;

/// Four-line generic numerator-domain searches started on blocked and idle
/// workers as soon as their sectors enter the structural frontier, levels
/// before the search reaches them. A generic search depends only on its
/// sector's solver, not on the targets, and can be the longest single search
/// of a build (D187's `06ce0523bd1f`: 24 s, after 30 s of five-line levels).
/// Its level takes the outcome, waiting for it if it still runs, and installs
/// it exactly as a search of its own.
struct AheadGenerics<const N: usize> {
    job: Arc<AheadJob<N>>,
    /// Reports a search that panicked and was never taken (its level no
    /// longer needed it, or the build ended first).
    untaken_panic: Arc<dyn Fn(&AheadItem<N>, &str) + Send + Sync>,
    batches: Vec<parallel::Ahead<AheadItem<N>, Option<parametric::GenericSearch<N>>>>,
    started: BTreeMap<[bool; N], (usize, usize)>,
}

impl<const N: usize> AheadGenerics<N> {
    fn started(&self, sector: &[bool; N]) -> bool {
        self.started.contains_key(sector)
    }

    /// Offer the searches of `items` to the shared workers.
    fn start(&mut self, shared: &parallel::Workers<'_>, items: Vec<AheadItem<N>>) -> usize {
        let sectors = items.iter().map(|(sector, _)| *sector).collect::<Vec<_>>();
        let job = self.job.clone();
        let report = self.untaken_panic.clone();
        let Some(batch) = shared.ahead(
            items,
            move |item| (*job)(item),
            move |item, message| (*report)(item, message),
        ) else {
            return 0;
        };
        for (item, sector) in sectors.iter().enumerate() {
            self.started.insert(*sector, (self.batches.len(), item));
        }
        self.batches.push(batch);
        sectors.len()
    }

    /// The outcome of `sector`'s search started ahead, run here if no
    /// worker has started it, else waited for until `cancellation`. `None`
    /// if none was started, it was skipped (cancellation, no source copy) or
    /// already taken.
    fn take(
        &self,
        sector: &[bool; N],
        cancellation: &crate::CancellationToken,
    ) -> Option<parametric::GenericSearch<N>> {
        let &(batch, item) = self.started.get(sector)?;
        self.batches[batch].take(item, cancellation).flatten()
    }
}

/// `search` on a helper thread with a solver equal to `solver`, built with
/// `config` over the helper's own copy of the sources ([`parallel::Workers::with_copy`]),
/// so that its polynomial clones touch no reference count the searching
/// thread or other helpers write. Falls back to `solver` if no copy or
/// configuration is available. Both solvers search identically.
fn search_with_own_solver<const N: usize, R>(
    shared: &parallel::Workers<'_>,
    key: [u8; 32],
    copy_sources: impl FnOnce() -> Option<SourceSystem<N>>,
    sector: [bool; N],
    config: Option<&SectorConfig<N>>,
    solver: &SectorSolver<'_, N>,
    search: impl FnOnce(&SectorSolver<'_, N>) -> R,
) -> R {
    shared.with_copy(key, copy_sources, |copy| {
        match copy
            .zip(config)
            .and_then(|(copy, config)| SectorSolver::new(copy, sector, config.clone()).ok())
        {
            Some(own) => search(&own),
            None => search(solver),
        }
    })
}

/// Prepare the parametric banks of one level's sectors at once, from the
/// cases symmetry left them (`remaining`, in sector order): first every
/// missing generic numerator domain, then every missing ray of every sector,
/// each set searched concurrently by the shared workers. Outcomes are
/// installed per sector in the order of its serial preparation, so the
/// per-sector pass that follows (whose own preparation then finds nothing
/// left to search) yields the rules, guards and counters of a serial pass. A
/// skipped (cancelled) search is left to that pass.
#[allow(clippy::too_many_arguments)]
fn prepare_level<'a, const N: usize, C>(
    remaining: &[([bool; N], Vec<CoordinateCase<N>>)],
    solvers: &BTreeMap<[bool; N], SectorSolver<'_, N>>,
    solver_configs: &BTreeMap<[bool; N], SectorConfig<N>>,
    banks: &mut BTreeMap<[bool; N], parametric::Bank<'a, N>>,
    sources: &'a SourceSystem<N>,
    memo: Option<parametric::memo::BoundSource<'a, N>>,
    shared: &parallel::Workers<'_>,
    copy_key: [u8; 32],
    copy_sources: &C,
    ahead: Option<&AheadGenerics<N>>,
    depth: u32,
    context: &RunContext,
) -> Result<usize>
where
    C: Fn() -> Option<SourceSystem<N>> + Sync,
{
    let sectors = remaining
        .iter()
        .filter(|(_, cases)| !cases.is_empty())
        .map(|(sector, _)| *sector)
        .collect::<Vec<_>>();
    // One sector's own preparation already searches its rays concurrently;
    // it only takes a generic search started ahead, building the sector's
    // bank if it has none yet (the per-sector pass would build the same
    // bank, and search the domains again instead of taking them).
    if sectors.len() < 2 {
        for sector in &sectors {
            let Some(ahead) = ahead.filter(|ahead| ahead.started(sector)) else {
                continue;
            };
            let solver = &solvers[sector];
            let bank = banks.entry(*sector).or_insert_with(|| {
                #[cfg(test)]
                level_hooks::built(&level_hooks::BANKS, sector);
                parametric::Bank::new(sources, solver, memo)
            });
            if bank.wants_generic(sources, solver, depth)
                && let Some(searched) = ahead.take(sector, &context.cancellation)
            {
                bank.install_generic(searched, sources, solver, depth);
            }
        }
        // A search started ahead and cut short by a cancellation is not
        // searched again by the sector's own preparation.
        context.cancellation.check()?;
        return Ok(0);
    }
    let started = std::time::Instant::now();
    for sector in &sectors {
        let solver = &solvers[sector];
        banks.entry(*sector).or_insert_with(|| {
            #[cfg(test)]
            level_hooks::built(&level_hooks::BANKS, sector);
            parametric::Bank::new(sources, solver, memo)
        });
    }
    let wanted = sectors
        .iter()
        .copied()
        .filter(|sector| {
            banks
                .get_mut(sector)
                .is_some_and(|bank| bank.wants_generic(sources, &solvers[sector], depth))
        })
        .collect::<Vec<_>>();
    // Fresh searches first: one started ahead has finished or is the longest
    // running. Outcomes are installed in sector order below.
    let started_ahead = |sector: &[bool; N]| ahead.is_some_and(|ahead| ahead.started(sector));
    let mut order = (0..wanted.len()).collect::<Vec<_>>();
    order.sort_by_key(|&index| started_ahead(&wanted[index]));
    let ordered = order.iter().map(|&index| wanted[index]).collect::<Vec<_>>();
    let taken_ahead = ordered.iter().filter(|sector| started_ahead(sector)).count();
    let generics = shared.map_on(&ordered, |sector, helper| {
        context.cancellation.check().ok()?;
        if let Some(searched) = ahead.and_then(|ahead| ahead.take(sector, &context.cancellation)) {
            return Some(searched);
        }
        // `take` gives up on a search started ahead when the run is
        // cancelled: that search is not run again here.
        context.cancellation.check().ok()?;
        let solver = &solvers[sector];
        let search = |solver: &SectorSolver<'_, N>| parametric::Bank::search_generic(solver, depth);
        Some(if helper {
            search_with_own_solver(
                shared,
                copy_key,
                copy_sources,
                *sector,
                solver_configs.get(sector),
                solver,
                search,
            )
        } else {
            search(solver)
        })
    });
    let mut generics = order.into_iter().zip(generics).collect::<Vec<_>>();
    generics.sort_by_key(|(index, _)| *index);
    for (sector, (_, searched)) in wanted.iter().zip(generics) {
        if let (Some(bank), Some(searched)) = (banks.get_mut(sector), searched) {
            bank.install_generic(searched, sources, &solvers[sector], depth);
        }
    }
    context.cancellation.check()?;
    let mut rays = Vec::new();
    let mut deferred = 0usize;
    for (sector, cases) in remaining {
        let Some(bank) = banks.get_mut(sector) else {
            continue;
        };
        // A sector still missing its domains prepares serially.
        if cases.is_empty() || bank.wants_generic(sources, &solvers[sector], depth) {
            continue;
        }
        let targets = cases
            .iter()
            .map(|case| std::array::from_fn(|i| case.integral().powers()[i].value()))
            .collect::<Vec<[i16; N]>>();
        let before = bank.deferred_rays;
        bank.plan(&targets, sources, &solvers[sector], depth);
        deferred += bank.deferred_rays - before;
        let missing = bank
            .missing_rays(&targets, sources, &solvers[sector], depth)
            .map_err(native_error)?;
        rays.extend(missing.into_iter().map(|ray| (*sector, ray)));
    }
    let outcomes = shared.map_on(&rays, |(sector, ray), helper| {
        context.cancellation.check().ok()?;
        let solver = &solvers[sector];
        if !helper {
            return parametric::Bank::search_missing_ray(solver, ray, depth);
        }
        search_with_own_solver(
            shared,
            copy_key,
            copy_sources,
            *sector,
            solver_configs.get(sector),
            solver,
            |own| parametric::Bank::search_missing_ray(own, ray, depth),
        )
    });
    let searched_rays = rays.len();
    for ((sector, ray), outcome) in rays.into_iter().zip(outcomes) {
        if let Some(bank) = banks.get_mut(&sector) {
            bank.install_rays([(ray, outcome)], sources, &solvers[&sector], depth);
        }
    }
    context.emit(Progress::Stage {
        name: format!(
            "level parametric preparation: {} sectors, {} generic domains, {searched_rays} rays ({deferred} deferred) in {} ms; {taken_ahead} domains started ahead",
            sectors.len(),
            wanted.len(),
            started.elapsed().as_millis()
        ),
    })?;
    Ok(deferred)
}

/// The sectors of one level whose RustRed parametric (ray and generic
/// numerator-domain) searches are skipped (D5a): those with a concrete batch
/// of at most `batch_size` cases, cut from the cases sorted by `sort` as the
/// job loop cuts them, that already `crosses` into the parallel sector
/// search. Nothing skips unless `enabled`: only a bounded envelope's
/// leftover leaves skip. Without an envelope the parametric bank is the
/// primary reducer of every level, and the job loop's screen sees only the
/// cases the bank left uncovered (four-loop `D186`: no parallel sector
/// search at all; screening its cases before the bank instead sent 93
/// batches of up to 108,624 rows to `reduce_sector`, 33+ minutes instead of
/// 50 s). A sector with a case that `keeps` (a target the envelope left
/// as a rank outlier, which no box reduced) is never skipped: its cases get
/// the parametric search they would get without an envelope (Review E2a
/// M3).
fn parametric_skips<const N: usize>(
    enabled: bool,
    batch_size: usize,
    remaining: &[([bool; N], Vec<CoordinateCase<N>>)],
    mut keeps: impl FnMut(&CoordinateCase<N>) -> bool,
    mut sort: impl FnMut(&[bool; N], &mut Vec<CoordinateCase<N>>) -> Result<()>,
    mut crosses: impl FnMut(&[bool; N], &[CoordinateCase<N>]) -> bool,
) -> Result<BTreeSet<[bool; N]>> {
    let mut skipped = BTreeSet::new();
    if !enabled {
        return Ok(skipped);
    }
    let batch_size = batch_size.max(1);
    for (sector, cases) in remaining {
        let crossed = if cases.is_empty() || cases.iter().any(&mut keeps) {
            false
        } else if cases.len() <= batch_size {
            crosses(sector, cases)
        } else {
            let mut sorted = cases.clone();
            sort(sector, &mut sorted)?;
            sorted.chunks(batch_size).any(|chunk| crosses(sector, chunk))
        };
        if crossed {
            skipped.insert(*sector);
        }
    }
    Ok(skipped)
}

/// Sort one sector's concrete cases as the job loop searches and batches
/// them: easiest first in the sector's job order, so that nearby
/// complexities share a batch. [`parametric_skips`] screens the batches cut
/// from this same order.
fn sort_job_cases<const N: usize>(order: &rustred::solver::IntegralOrder<N>, cases: &mut [CoordinateCase<N>]) {
    cases.sort_by(|a, b| order.compare(&a.integral(), &b.integral()).reverse());
}

/// A sector as a bit mask, slot 0 least significant.
fn sector_bits<const N: usize>(sector: &[bool; N]) -> u64 {
    sector
        .iter()
        .enumerate()
        .fold(0u64, |bits, (slot, &active)| bits | (u64::from(active) << slot))
}

fn native_error(error: impl std::fmt::Display) -> Error {
    Error::Reduction(error.to_string())
}
fn provider_key(
    key: String,
    provider: Option<&dyn crate::reduction::NativeIdentityProvider>,
) -> String {
    provider.map_or(key.clone(), |p| {
        format!(
            "provider-v1-{}",
            blake3::hash(format!("{}:{}:{key}", p.identity(), p.max_calls()).as_bytes()).to_hex()
        )
    })
}
fn identity_seed_key(key: String, seed: Option<&crate::reduction::ResolvedIdentityBank>) -> String {
    seed.map_or_else(
        || key.clone(),
        |seed| {
            format!(
                "identity-seed-v1-{}",
                blake3::hash(format!("{}:{key}", seed.identity).as_bytes()).to_hex()
            )
        },
    )
}

/// Reuse verified equations before counting solver searches. Supplied residuals
/// are only declarations for table admission; they never establish that a leaf
/// has been searched. The bank has its own independent, immutable budget.
fn validate_identity_order<const N: usize>(
    seed: &crate::reduction::ResolvedIdentityBank,
    original: &IntegralFamily,
    dimension: &Atom,
    options: &RustRedBackend,
    context: &RunContext,
) -> Result<BTreeSet<[i16; N]>> {
    let mut supplied = BTreeSet::new();
    let mut orders = BTreeMap::new();
    for (lhs, terms) in &seed.reduction.rules {
        context.cancellation.check()?;
        let powers: [i16; N] = lhs
            .0
            .as_slice()
            .try_into()
            .map_err(|_| Error::InvalidInput("supplied native identity arity".into()))?;
        let sector = powers.map(|p| p > 0);
        if let std::collections::btree_map::Entry::Vacant(entry) = orders.entry(sector) {
            let mut order = rustred::solver::IntegralOrder::new(sector, [false; N]);
            if options.bubble_subloops {
                if let Some(pattern) =
                    crate::bubble::Bubble::find(original, &sector, dimension.clone())?
                {
                    order = order
                        .with_permutation(pattern.permutation().try_into().map_err(|_| {
                            Error::InvalidInput("supplied identity bubble permutation arity".into())
                        })?)
                        .map_err(native_error)?;
                }
            }
            entry.insert(order);
        }
        let left = rustred::solver::Integral::numeric(powers).map_err(native_error)?;
        for rhs in terms.keys() {
            let right: [i16; N] = rhs
                .0
                .as_slice()
                .try_into()
                .map_err(|_| Error::InvalidInput("supplied identity RHS arity".into()))?;
            let right = rustred::solver::Integral::numeric(right).map_err(native_error)?;
            if orders[&sector].compare(&left, &right) != std::cmp::Ordering::Less {
                return Err(Error::InvalidInput(
                    "supplied native identity does not strictly descend the active native order"
                        .into(),
                ));
            }
        }
        supplied.insert(powers);
    }
    Ok(supplied)
}
fn admit_identity_seed<const N: usize>(
    seed: &crate::reduction::ResolvedIdentityBank,
    original: &IntegralFamily,
    dimension: &Atom,
    options: &RustRedBackend,
    context: &RunContext,
    result: &mut Reduction,
    cache: &mut FrontierCache,
    visited: &mut BTreeSet<[i16; N]>,
    pending: &mut BTreeSet<[i16; N]>,
    targets: &[Vec<i16>],
) -> Result<()> {
    let supplied = validate_identity_order::<N>(seed, original, dimension, options, context)?;
    result
        .nonzero_conditions
        .extend(seed.reduction.nonzero_conditions.iter().cloned());
    cache.insert_rules(result, seed.reduction.rules.clone());
    // A reusable family bank labels every stored LHS as done. Supplied LHSs
    // belong to the separately bounded equation bank, not the search budget.
    // No unrelated searched index is removed, and unknown leaves stay pending.
    visited.retain(|powers| !supplied.contains(powers));
    *pending = structural_frontier(result, targets, context)?
        .into_iter()
        .map(|i| {
            let powers: [i16; N] =
                i.0.as_slice()
                    .try_into()
                    .map_err(|_| Error::Reduction("seeded frontier arity".into()))?;
            Ok(powers)
        })
        .collect::<Result<BTreeSet<_>>>()?;
    pending.retain(|powers| !visited.contains(powers));
    Ok(())
}
/// An estimate of the bytes a family's source system holds: per term its
/// slot shifts and per monomial its coefficient and exponents.
fn source_bytes<const N: usize>(sources: &SourceSystem<N>) -> usize {
    sources
        .rows()
        .iter()
        .flatten()
        .map(|term| {
            64 + 4 * N
                + (&term.coefficient)
                    .into_iter()
                    .map(|monomial| 24 + 2 * monomial.exponents.len())
                    .sum::<usize>()
        })
        .sum()
}

/// Whether `per_sector` envelopes with symmetry rules route symmetric sectors
/// to their census representatives: on unless `RUSTFLOW_ENVELOPE_ROUTING` is
/// `off` (an ablation switch).
fn envelope_routing() -> bool {
    std::env::var("RUSTFLOW_ENVELOPE_ROUTING").map_or(true, |v| v.trim() != "off")
}
/// Drop the bounded envelope's boxes kept between calls: the fit's table of
/// symbolic graphs shed memory.
pub(crate) fn shed_kept_envelopes() {
    envelope::kept::shed();
}

/// The pool for large envelope eliminations within a fit: `helpers + 1`
/// threads, built once per process; `None` without helpers.
fn envelope_pool(helpers: usize) -> Option<&'static rayon::ThreadPool> {
    static POOL: std::sync::OnceLock<Option<rayon::ThreadPool>> = std::sync::OnceLock::new();
    if helpers == 0 {
        return None;
    }
    POOL.get_or_init(|| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(helpers + 1)
            .thread_name(|i| format!("envelope-{i}"))
            .stack_size(64 << 20)
            .build()
            .ok()
    })
    .as_ref()
}

/// Reduce the pending targets over one bounded seed envelope
/// ([RustRedBackend::envelope]). On success its exact rules enter the frontier
/// cache, their integrals count as searched, and the leaves with a nonzero
/// coefficient replace the targets as the level loop's first frontier. A
/// declined envelope changes nothing: the closure reduces the targets.
/// Returns the targets it left to the level loop as rank outliers if the
/// envelope reduced the targets (`None` when it declined), which decides
/// whether the level loop sees only its leftover leaves and which of its
/// sectors keep their parametric search ([`parametric_skips`]).
///
/// An extension of an earlier graph (a raw restart, e.g. the derivatives of
/// a graph's targets) keeps every rule and searched master it holds; the
/// envelope adds rules only for unvisited integrals without one. Both descend
/// in the sector solvers' order, so together they cannot form a cycle.
#[allow(clippy::too_many_arguments)]
fn bounded_closure<const N: usize>(
    envelope_options: &crate::reduction::EnvelopeOptions,
    sources: &SourceSystem<N>,
    original: &IntegralFamily,
    dimension: &Atom,
    options: &RustRedBackend,
    family: &ConvertedFamily,
    zero: &[[bool; N]],
    zero_set: &ahash::HashSet<[bool; N]>,
    patterns: &mut BTreeMap<[bool; N], Option<crate::bubble::Bubble>>,
    result: &mut Reduction,
    cache: &mut FrontierCache,
    visited: &mut BTreeSet<[i16; N]>,
    pending: &mut BTreeSet<[i16; N]>,
    presumed: &mut BTreeSet<[i16; N]>,
    parallel: envelope::Parallel<'_>,
    workers: usize,
    bank: Option<&symmetry::Bank>,
    context: &RunContext,
) -> Result<Option<BTreeSet<[i16; N]>>> {
    let started = std::time::Instant::now();
    let targets = pending
        .iter()
        .filter(|t| !zero_set.contains(&t.map(|n| n > 0)))
        .copied()
        .collect::<Vec<_>>();
    let base = envelope::sectors(&targets, zero);
    // The sector solvers' orders, bubble permutations included, so that the
    // envelope's rules descend in the order of every later search.
    let mut orders = std::collections::HashMap::new();
    let mut order_of = |sector: &[bool; N],
                        orders: &mut std::collections::HashMap<[bool; N], rustred::solver::IntegralOrder<N>>|
     -> Result<rustred::solver::IntegralOrder<N>> {
        if let Some(order) = orders.get(sector) {
            return Ok(order.clone());
        }
        let mut order = rustred::solver::IntegralOrder::new(*sector, [false; N]);
        if options.bubble_subloops {
            if let std::collections::btree_map::Entry::Vacant(entry) = patterns.entry(*sector) {
                entry.insert(crate::bubble::Bubble::find(
                    original,
                    sector,
                    dimension.clone(),
                )?);
            }
            if let Some(pattern) = &patterns[sector] {
                order = order
                    .with_permutation(
                        pattern
                            .permutation()
                            .try_into()
                            .expect("bubble permutation arity"),
                    )
                    .map_err(native_error)?;
            }
        }
        orders.insert(*sector, order.clone());
        Ok(order)
    };
    // Symmetry routing (`per_sector` with symmetry rules): a sector the
    // census maps onto another representative is routed when the transport
    // of its corner integral strictly descends in its own order; the box
    // then holds the representatives and their subsectors, and seeds no rows
    // in routed sectors (see `envelope::Routes`).
    let bank = bank.filter(|_| envelope_options.per_sector && options.symmetry_rules && envelope_routing());
    let mut representative = std::collections::HashMap::new();
    let mut sectors = base.clone();
    if let Some(bank) = bank {
        let mut probed = std::collections::HashSet::new();
        loop {
            let mut changed = false;
            for sector in &sectors {
                if !probed.insert(*sector) {
                    continue;
                }
                let Some(rep) = bank.representative(sector) else { continue };
                if rep == *sector || zero_set.contains(&rep) {
                    continue;
                }
                let order = order_of(sector, &mut orders)?;
                if bank.route(&family.family, sector.map(i16::from), &order).is_some() {
                    representative.insert(*sector, rep);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
            let next = envelope::routed_sectors(&base, zero, &representative);
            if next == sectors {
                break;
            }
            sectors = next;
        }
    }
    for sector in &sectors {
        order_of(sector, &mut orders)?;
    }
    let route = |key: &[i16; N], order: &rustred::solver::IntegralOrder<N>| {
        let terms = bank?.route(&family.family, *key, order)?;
        Some(
            terms
                .into_iter()
                .map(|term| (std::array::from_fn(|i| term.integral.powers()[i].value()), term.coefficient))
                .collect::<Vec<_>>(),
        )
    };
    let routes = bank.map(|bank| {
        let mut hasher = blake3::Hasher::new();
        hasher.update(&bank.identity());
        let mut routed: Vec<_> = representative.iter().collect();
        routed.sort_unstable();
        for (sector, rep) in routed {
            hasher.update(&sector.map(u8::from));
            hasher.update(&rep.map(u8::from));
        }
        envelope::Routes {
            representative: representative.clone(),
            route: &route,
            identity: *hasher.finalize().as_bytes(),
        }
    });
    if routes.is_some() {
        context.emit(Progress::Stage {
            name: format!(
                "envelope: symmetry routing: {} of {} sectors routed to their census representatives ({} sectors before routing)",
                representative.len(),
                sectors.len(),
                base.len()
            ),
        })?;
    }
    // Each elimination and formation pass is admitted by the fit's governor
    // on this thread, which offers the pass's work to `parallel`'s pool and
    // waits only for it; kept boxes are bounded by the fit's budget.
    let govern = |bytes: usize| crate::governor::admit_build(context, || bytes);
    let runtime = envelope::Runtime {
        check: &|| context.cancellation.check(),
        parallel,
        workers,
        govern: &govern,
        kept_bytes: envelope::kept::cap(context.symbolic_dags().map(|d| d.governor().memory_budget())),
        memory_budget: context
            .symbolic_dags()
            .map(|d| d.governor().memory_budget())
            .filter(|b| b.source != crate::MemoryBudgetSource::Default)
            .map_or(0, |b| b.bytes),
    };
    let outcome = envelope::reduce(
        sources,
        &targets,
        &sectors,
        &orders,
        zero,
        envelope_options,
        routes.as_ref(),
        &runtime,
        &|name| context.emit(Progress::Stage { name }),
    )?;
    let left = match outcome {
        envelope::Outcome::Reduced {
            batch,
            guard_bases,
            rule_guards,
            leaves,
            interior,
            left,
            summary,
        } => {
            let mut batch = batch;
            let ruled = |powers: &[i16; N]| {
                if visited.contains(powers) {
                    return true;
                }
                let integral = Integral(powers.to_vec());
                match &cache.index {
                    Some(index) => index.has_rule(&integral),
                    None => result.rules.contains_key(&integral),
                }
            };
            let before = batch.rules.len();
            let mut used_guards = vec![false; guard_bases.len()];
            let mut kept_rules = Vec::with_capacity(batch.rules.len());
            for (rule, gids) in batch.rules.into_iter().zip(rule_guards) {
                if !ruled(&rule.target) {
                    for id in gids {
                        used_guards[id as usize] = true;
                    }
                    kept_rules.push(rule);
                }
            }
            batch.rules = kept_rules;
            let kept = before - batch.rules.len();
            if kept > 0 {
                context.emit(Progress::Stage {
                    name: format!(
                        "envelope: {kept} of its pivots already have a rule or are visited, which is kept"
                    ),
                })?;
            }
            let guard_polys: Vec<_> = guard_bases
                .into_iter()
                .zip(used_guards)
                .filter_map(|(poly, used)| used.then_some(poly))
                .collect();
            let mut guards: Vec<Atom> = if workers > 1 && guard_polys.len() >= 16 {
                let slots: Vec<std::sync::Mutex<Option<Atom>>> =
                    (0..guard_polys.len()).map(|_| std::sync::Mutex::new(None)).collect();
                parallel(guard_polys.len(), &|i| {
                    let atom = substitute(&guard_polys[i].to_expression(), &family.reverse);
                    *slots[i]
                        .lock()
                        .unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(atom);
                });
                slots
                    .into_iter()
                    .map(|slot| {
                        slot.into_inner()
                            .unwrap_or_else(|poisoned| poisoned.into_inner())
                            .expect("every guard converted")
                    })
                    .collect()
            } else {
                guard_polys
                    .iter()
                    .map(|poly| substitute(&poly.to_expression(), &family.reverse))
                    .collect()
            };
            guards.sort_unstable();
            guards.dedup();
            insert_raw_batch(&mut batch, false, family, zero_set, result, cache, visited, workers, context)?;
            result.nonzero_conditions.extend(guards);
            pending.retain(|t| !visited.contains(t));
            pending.extend(leaves.into_iter().filter(|l| !visited.contains(l)));
            if envelope_options.masters {
                presumed.extend(interior.into_iter().filter(|l| pending.contains(l)));
            }
            if std::env::var_os("RUSTFLOW_ENVELOPE_TRACE").is_some() {
                let mut entering: Vec<String> = pending
                    .iter()
                    .map(|p| format!("{p:?}{}", if presumed.contains(p) { "*" } else { "" }))
                    .collect();
                entering.sort();
                context.emit(Progress::Stage {
                    name: format!(
                        "envelope trace {}: {} targets; level loop gets (* kept as master) {}",
                        original.name,
                        targets.len(),
                        entering.join(" ")
                    ),
                })?;
            }
            context.emit(Progress::Stage {
                name: format!(
                    "{summary}; {} integrals enter the level loop, {:.1} s in all",
                    pending.len(),
                    started.elapsed().as_secs_f64()
                ),
            })?;
            left
        }
        envelope::Outcome::Declined(reason) => {
            context.emit(Progress::Stage {
                name: format!(
                    "envelope declined, the closure reduces the targets: {reason} ({:.1} s)",
                    started.elapsed().as_secs_f64()
                ),
            })?;
            return Ok(None);
        }
    };
    Ok(Some(left.into_iter().collect()))
}
/// The rule set of `symmetry_rules` in stage keys; `false` keeps the keys of
/// runs without symmetry rules unchanged.
fn symmetry_identity(options: &RustRedBackend) -> &'static str {
    if options.symmetry_rules {
        symmetry::IDENTITY
    } else {
        "false"
    }
}

fn family_stage_key(
    family: &ConvertedFamily,
    physical_propagators: usize,
    options: &RustRedBackend,
) -> String {
    let digest = blake3::hash(
        format!(
            "native-family-v1/native-factorized-v5/bubble-subloops-v2/symmetry-v1:{}:{:?}:{}:{}:{}:{}:{}:{}:{}:{}",
            family.family.fingerprint(),
            family.reverse,
            physical_propagators,
            options.max_depth,
            options.include_lorentz,
            options.bubble_subloops,
            options.parametric_rules,
            symmetry_identity(options),
            env!("RUSTRED_SOURCE_DIGEST"),
            env!("DEPENDENCY_SOURCE_DIGEST"),
        )
        .as_bytes(),
    );
    // A recognizable key prefix distinguishes this reusable identity bank
    // from a target-specific search checkpoint, without changing the codec.
    let base = match parallel_sector_rows() {
        0 => format!("family-v1-{digest}"),
        rows => {
            let keyed =
                blake3::hash(format!("parallel-sectors-v1={rows}:family-v1-{digest}").as_bytes());
            format!("family-v1-{keyed}")
        }
    };
    match &options.envelope {
        Some(envelope) => {
            let mut tag = envelope.identity_tag();
            // A diagnostic rank-1 order other than the default reduces a
            // `per_sector` `masters` box differently (Review E1 L4).
            if envelope.per_sector
                && envelope.masters
                && let Some(order) = envelope::rank1_order_key()
            {
                tag.push(',');
                tag.push_str(&order);
            }
            let keyed = blake3::hash(format!("{tag}:{base}").as_bytes());
            format!("family-v1-{keyed}")
        }
        None => base,
    }
}

/// Reuse equations, never a previous call's declaration that a leaf was
/// searched. All reachable residual leaves must be searched in the new call.
fn restrict_family_stage(
    mut reduction: Reduction,
    targets: &[Vec<i16>],
    context: &RunContext,
) -> Result<(Reduction, Vec<Integral>, Vec<Integral>)> {
    let frontier = structural_frontier(&reduction, targets, context)?;
    let mut reachable = BTreeSet::new();
    let mut stack = targets.iter().cloned().map(Integral).collect::<Vec<_>>();
    while let Some(node) = stack.pop() {
        context.cancellation.check()?;
        if reachable.insert(node.clone())
            && let Some(terms) = reduction.rules.get(&node)
        {
            stack.extend(terms.keys().cloned());
        }
    }
    reduction.rules.retain(|lhs, _| reachable.contains(lhs));
    let done = reduction.rules.keys().cloned().collect();
    reduction.residuals = frontier.iter().cloned().collect();
    Ok((reduction, done, frontier.into_iter().collect()))
}
fn save_stage<const N: usize>(
    options: &RustRedBackend,
    key: &str,
    reduction: &mut Reduction,
    visited: &BTreeSet<[i16; N]>,
    pending: &BTreeSet<[i16; N]>,
) -> Result<()> {
    if let Some(directory) = &options.checkpoints {
        reduction.residuals.sort();
        reduction.residuals.dedup();
        reduction.nonzero_conditions.sort();
        reduction.nonzero_conditions.dedup();
        crate::cache::write_native_stage(
            directory,
            key,
            reduction,
            &visited
                .iter()
                .map(|i| Integral(i.to_vec()))
                .collect::<Vec<_>>(),
            &pending
                .iter()
                .map(|i| Integral(i.to_vec()))
                .collect::<Vec<_>>(),
        )?;
    }
    Ok(())
}
fn save_if_due<const N: usize>(
    options: &RustRedBackend,
    key: &str,
    reduction: &mut Reduction,
    visited: &BTreeSet<[i16; N]>,
    pending: &BTreeSet<[i16; N]>,
    last_saved: &mut std::time::Instant,
) -> Result<()> {
    if options.checkpoints.is_some() && last_saved.elapsed() >= options.checkpoint_interval {
        save_stage(options, key, reduction, visited, pending)?;
        *last_saved = std::time::Instant::now();
    }
    Ok(())
}
fn convert_batch<const N: usize>(
    solved: rustred::solver::NumericResult<N>,
    family: &ConvertedFamily,
    zero: &ahash::HashSet<[bool; N]>,
) -> Result<(Reduction, Progress)> {
    let (raw, completed) = raw_batch(solved)?;
    Ok((convert_raw(&raw, family, zero), completed))
}
/// Keep a concrete native outcome in RustRed coordinates. Session tables
/// store this form, so every hit is converted with the caller's own typed
/// reverse parameter map.
fn raw_batch<const N: usize>(
    solved: rustred::solver::NumericResult<N>,
) -> Result<(parametric::memo::RawBatch<N>, Progress)> {
    let completed = Progress::SectorReduced {
        integrals: solved.stats.cases,
        seeds: solved.stats.seeds,
        rows: solved.stats.rows,
        exact_trace_rows: solved.stats.exact_trace_rows,
        elapsed_ms: solved.stats.elapsed.as_millis(),
        exact_ms: solved.stats.exact_materialization.as_millis(),
    };
    let residuals = solved
        .residuals
        .iter()
        .map(|c| std::array::from_fn(|i| c.integral().powers()[i].value()))
        .collect();
    let mut rules = Vec::with_capacity(solved.rules.len());
    for rule in solved.rules {
        if rule
            .target
            .powers()
            .iter()
            .chain(rule.rhs.iter().flat_map(|t| t.integral.powers()))
            .any(|p| p.is_symbolic())
        {
            return Err(Error::Reduction(
                "concrete search returned symbolic indices".into(),
            ));
        }
        rules.push(parametric::memo::RawRule {
            target: std::array::from_fn(|i| rule.target.powers()[i].value()),
            rhs: rule
                .rhs
                .into_iter()
                .map(|term| {
                    (
                        std::array::from_fn(|i| term.integral.powers()[i].value()),
                        term.coefficient,
                    )
                })
                .collect(),
        });
    }
    Ok((parametric::memo::RawBatch { rules, residuals }, completed))
}
/// Convert a raw native batch to solver coordinates, omitting RHS terms whose
/// sectors are already certified zero in `zero`. Any nonconstant coefficient
/// denominator on an omitted term still enters `nonzero_conditions` so the
/// reduction's domain guards stay exact.
fn convert_raw<const N: usize>(
    raw: &parametric::memo::RawBatch<N>,
    family: &ConvertedFamily,
    zero: &ahash::HashSet<[bool; N]>,
) -> Reduction {
    let mut result = Reduction::default();
    result
        .residuals
        .extend(raw.residuals.iter().map(|powers| Integral(powers.to_vec())));
    for rule in &raw.rules {
        let target = Integral(rule.target.to_vec());
        let mut combination = LinearCombination::new();
        for (powers, coefficient) in &rule.rhs {
            if !coefficient.denominator.is_constant() {
                result.nonzero_conditions.push(substitute(
                    &coefficient.denominator.to_expression(),
                    &family.reverse,
                ));
            }
            if zero.contains(&powers.map(|n| n > 0)) {
                continue;
            }
            let integral = Integral(powers.to_vec());
            let converted = substitute(&coefficient.to_expression(), &family.reverse);
            // Native coefficients are already reduced rational
            // polynomials. Replacing their parameter names is
            // bijective and needs no second polynomial gcd.
            if let Some(previous) = combination.get_mut(&integral) {
                *previous = (&*previous + converted).together().cancel();
            } else {
                combination.insert(integral, converted);
            }
        }
        combination.retain(|_, c| !c.is_zero());
        result.rules.insert(target, combination);
    }
    result
}

/// A segment of one of [`insert_raw_batch`]'s rules: some of its terms, in
/// order; a long rule is split across pieces.
struct Segment<const N: usize> {
    /// The rule's place in ascending target order.
    rule: usize,
    begins: bool,
    ends: bool,
    terms: Vec<([i16; N], rustred::algebra::Coefficient)>,
}

/// A converted segment: a whole rule's terms in ascending integral order,
/// duplicates combined and zeros dropped, or a part's terms as they came.
enum Converted<const N: usize> {
    Whole(Vec<(Integral, Atom)>),
    Part(Vec<([i16; N], Atom)>),
}

/// A converted piece: its segments in order, with the guards they collected.
type ConvertedPiece<const N: usize> = (Vec<(usize, bool, Converted<N>)>, Vec<Atom>);

/// The work of one piece of [`insert_raw_batch`], in coefficient monomials:
/// about 20 ms of conversion on D0247.
const PIECE_WEIGHT: usize = 1 << 14;

#[cfg(test)]
thread_local! {
    /// Test switch: the piece weight of [`insert_raw_batch`] calls on this
    /// thread (small, to split rules across pieces).
    static PIECE: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

fn piece_weight() -> usize {
    #[cfg(test)]
    if let Some(weight) = PIECE.get() {
        return weight;
    }
    PIECE_WEIGHT
}

/// A term's share of a piece's work: its coefficient's monomials.
fn term_weight(coefficient: &rustred::algebra::Coefficient) -> usize {
    1 + coefficient.numerator.nterms() + coefficient.denominator.nterms()
}

/// Rules in ascending target order cut into pieces of about
/// [`piece_weight`] each: short rules share a piece, a long one spans
/// several.
fn cut_pieces<const N: usize>(
    rules: Vec<parametric::memo::RawRule<N>>,
) -> (Vec<[i16; N]>, Vec<Vec<Segment<N>>>) {
    let weight = piece_weight();
    let mut targets = Vec::with_capacity(rules.len());
    let mut pieces = Vec::new();
    let mut piece = Vec::new();
    let mut filled = 0usize;
    for (rule, raw) in rules.into_iter().enumerate() {
        targets.push(raw.target);
        let mut terms = raw.rhs.into_iter().peekable();
        let mut begins = true;
        loop {
            let mut segment = Vec::new();
            while filled < weight {
                let Some(term) = terms.next() else { break };
                filled += term_weight(&term.1);
                segment.push(term);
            }
            let ends = terms.peek().is_none();
            piece.push(Segment {
                rule,
                begins,
                ends,
                terms: segment,
            });
            begins = false;
            if filled >= weight {
                pieces.push(std::mem::take(&mut piece));
                filled = 0;
            }
            if ends {
                break;
            }
        }
    }
    if !piece.is_empty() {
        pieces.push(piece);
    }
    (targets, pieces)
}

/// A rule's converted terms in ascending integral order, duplicate powers
/// combined left to right and zeros dropped, as [`convert_raw`] has them.
fn ordered_terms<const N: usize>(mut entries: Vec<([i16; N], Atom)>) -> Vec<(Integral, Atom)> {
    // A stable sort keeps duplicates in their order, as `convert_raw`'s
    // `BTreeMap` combines them.
    entries.sort_by_key(|(powers, _)| *powers);
    let mut terms: Vec<(Integral, Atom)> = Vec::with_capacity(entries.len());
    for (powers, atom) in entries {
        if let Some((last, sum)) = terms.last_mut()
            && last.0.as_slice() == &powers[..]
        {
            *sum = (&*sum + atom).together().cancel();
        } else {
            terms.push((Integral(powers.to_vec()), atom));
        }
    }
    terms.retain(|(_, c)| !c.is_zero());
    terms
}

/// Convert a piece's segments to solver coordinates, omitting terms in
/// `zero` sectors (whose nonconstant denominators still guard when
/// `collect_guards`), repeated coefficients converted once. Returns `None`
/// if cancelled.
fn convert_piece<const N: usize>(
    piece: Vec<Segment<N>>,
    family: &ConvertedFamily,
    zero: &ahash::HashSet<[bool; N]>,
    collect_guards: bool,
    cancellation: &crate::CancellationToken,
) -> Option<ConvertedPiece<N>> {
    const CACHE_LIMIT: usize = 4096;
    let mut converted_cache = ahash::HashMap::<rustred::algebra::Coefficient, Atom>::default();
    let mut guard_cache = ahash::HashSet::<rustred::algebra::CoefficientPolynomial>::default();
    let mut guards = Vec::new();
    let mut out = Vec::with_capacity(piece.len());
    let mut done = 0usize;
    for segment in piece {
        let mut entries: Vec<([i16; N], Atom)> = Vec::with_capacity(segment.terms.len());
        for (powers, coefficient) in segment.terms {
            done += 1;
            if done & 255 == 0 && cancellation.is_cancelled() {
                return None;
            }
            if collect_guards
                && !coefficient.denominator.is_constant()
                && guard_cache.insert(coefficient.denominator.clone())
            {
                guards.push(substitute(&coefficient.denominator.to_expression(), &family.reverse));
            }
            if zero.contains(&powers.map(|n| n > 0)) {
                continue;
            }
            let atom = match converted_cache.get(&coefficient) {
                Some(atom) => atom.clone(),
                None => {
                    let atom = substitute(&coefficient.to_expression(), &family.reverse);
                    if converted_cache.len() < CACHE_LIMIT {
                        converted_cache.insert(coefficient, atom.clone());
                    }
                    atom
                }
            };
            entries.push((powers, atom));
        }
        let converted = if segment.begins && segment.ends {
            Converted::Whole(ordered_terms(entries))
        } else {
            Converted::Part(entries)
        };
        out.push((segment.rule, segment.ends, converted));
    }
    Some((out, guards))
}

/// The pieces of one [`insert_raw_batch`] call: taken by its converters
/// in order, converted at most a window ahead of their insertion.
struct Line<const N: usize> {
    next: usize,
    inserted: usize,
    ready: std::collections::BTreeMap<usize, ConvertedPiece<N>>,
    stop: bool,
}

/// Stream a raw native batch into `cache` (and `visited` / `result`):
/// the batch is cut into pieces of about equal work ([`cut_pieces`]: short
/// rules share a piece, a long one spans several), which up to `workers`
/// threads convert, each taking the next piece as it finishes its last,
/// while this thread inserts the converted pieces in order, converting
/// pieces itself while the next is not ready. At most a window of pieces is
/// converted ahead of the insertion, so converted rules never pile up.
///
/// Rules are inserted in ascending `target` order and each rule's children
/// in ascending integral order, numbering [`rule_index::RuleIndex`]
/// identically to `convert_raw` followed by `FrontierCache::insert_rules`.
///
/// E2a: the chunked conversion before it (2048 rules a chunk, 64-rule
/// subchunks, the chunk's insertion after all its subchunks) ran D0247's
/// 6.6 million terms at about 2.4 cores. Per-thread samples show seconds on
/// end with one thread converting and fifteen asleep, with no context
/// switches: one subchunk of long rules held each chunk, and the insertion
/// waited for the chunk.
#[allow(clippy::too_many_arguments)]
fn insert_raw_batch<const N: usize>(
    batch: &mut parametric::memo::RawBatch<N>,
    collect_guards: bool,
    family: &ConvertedFamily,
    zero: &ahash::HashSet<[bool; N]>,
    result: &mut Reduction,
    cache: &mut FrontierCache,
    visited: &mut BTreeSet<[i16; N]>,
    workers: usize,
    context: &RunContext,
) -> Result<()> {
    const TRIM_CONVERTED_RULES: usize = 20_000;
    /// Pieces converted ahead of the insertion, per thread.
    const AHEAD: usize = 4;
    /// Batches of at least this many rules report their insertion.
    const REPORTED_RULES: usize = 4096;

    // Envelope batches carry no residuals, but forwarding preserves `convert_raw`
    // semantics for any caller passing a general `RawBatch`.
    result
        .residuals
        .extend(batch.residuals.iter().map(|powers| Integral(powers.to_vec())));
    let mut rules = std::mem::take(&mut batch.rules);
    let total_rules = rules.len();
    if total_rules == 0 {
        return Ok(());
    }
    context.cancellation.check()?;
    // Keep only the last writer of a duplicate target (matching
    // `convert_raw`'s `BTreeMap` rules and `RuleIndex` numbering; when
    // `collect_guards` is true, guards from superseded duplicate rules are
    // not emitted, unlike `convert_raw`; envelope batches have unique pivot
    // leads and pass `collect_guards = false`), in ascending target order.
    rules.sort_by_key(|rule| rule.target);
    rules.reverse();
    rules.dedup_by_key(|rule| rule.target);
    rules.reverse();
    let started = std::time::Instant::now();
    let terms: usize = rules.iter().map(|rule| rule.rhs.len()).sum();
    let (targets, pieces) = cut_pieces(rules);
    let count = pieces.len();
    // Nanoseconds converting, and inserting, in all.
    let converting = std::sync::atomic::AtomicU64::new(0);
    let mut inserting = std::time::Duration::ZERO;
    let pieces: Vec<std::sync::Mutex<Option<Vec<Segment<N>>>>> = pieces.into_iter().map(|p| std::sync::Mutex::new(Some(p))).collect();
    let line = std::sync::Mutex::new(Line {
        next: 0,
        inserted: 0,
        ready: BTreeMap::new(),
        stop: false,
    });
    let moved = std::sync::Condvar::new();
    let lock = || line.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    let threads = workers.clamp(1, count);
    // Convert piece `k` and offer it; false if cancelled.
    let convert = |k: usize| -> bool {
        let piece = pieces[k]
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .take()
            .expect("each piece is taken once");
        let begun = std::time::Instant::now();
        let converted = convert_piece(piece, family, zero, collect_guards, &context.cancellation);
        converting.fetch_add(begun.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
        let mut l = lock();
        let offered = match converted {
            Some(converted) => {
                l.ready.insert(k, converted);
                true
            }
            None => {
                l.stop = true;
                false
            }
        };
        drop(l);
        moved.notify_all();
        offered
    };
    // The next piece to convert, if one is within the window of `AHEAD`
    // pieces per thread started (the inserting thread and the helpers it
    // has, Review E2a L6); `None` once every piece is taken or the call
    // stops.
    let claim = |l: &mut Line<N>, top: &dyn envelope::TopUp| -> Option<usize> {
        let window = AHEAD * (1 + top.started());
        (!l.stop && l.next < count && l.next < l.inserted + window).then(|| {
            l.next += 1;
            l.next - 1
        })
    };
    // Stops the call when the thread holding it leaves: the inserting thread
    // whenever it leaves (the converters must not convert on), a converter
    // only when it unwinds (the inserting thread must not wait for its
    // piece; converters leave normally once every piece is taken, while
    // others may still convert theirs).
    struct Stop<'a, const N: usize> {
        line: &'a std::sync::Mutex<Line<N>>,
        moved: &'a std::sync::Condvar,
        unwinding: bool,
    }
    impl<const N: usize> Drop for Stop<'_, N> {
        fn drop(&mut self) {
            if !self.unwinding || std::thread::panicking() {
                self.line.lock().unwrap_or_else(|poisoned| poisoned.into_inner()).stop = true;
                self.moved.notify_all();
            }
        }
    }
    // Helpers convert while pieces are left to convert, and start more as
    // threads come free (Review E2a M1).
    let converter = |_: usize, top: &dyn envelope::TopUp| {
        let _stop = Stop {
            line: &line,
            moved: &moved,
            unwinding: true,
        };
        loop {
            let mut l = lock();
            let k = loop {
                if l.stop || l.next >= count {
                    return;
                }
                if let Some(k) = claim(&mut l, top) {
                    break k;
                }
                l = moved.wait(l).unwrap_or_else(|poisoned| poisoned.into_inner());
            };
            let more = l.next < count;
            drop(l);
            if more {
                top.top_up();
            }
            if !convert(k) {
                return;
            }
        }
    };
    let mut rule_terms: Vec<([i16; N], Atom)> = Vec::new();
    let (inserted, helpers) = envelope::with_helpers(threads - 1, workers, "envelope-insert", &converter, |top| -> Result<()> {
        let _stop = Stop {
            line: &line,
            moved: &moved,
            unwinding: false,
        };
        for k in 0..count {
            if lock().next < count {
                top.top_up();
            }
            let (segments, guards) = loop {
                let mut l = lock();
                if let Some(piece) = l.ready.remove(&k) {
                    break piece;
                }
                if l.stop {
                    return Err(Error::Cancelled);
                }
                if let Some(j) = claim(&mut l, top) {
                    drop(l);
                    if !convert(j) {
                        return Err(Error::Cancelled);
                    }
                    continue;
                }
                drop(moved.wait(l).unwrap_or_else(|poisoned| poisoned.into_inner()));
            };
            let begun = std::time::Instant::now();
            let mut owned = Vec::new();
            for (rule, ends, converted) in segments {
                let terms = match converted {
                    Converted::Whole(terms) => terms,
                    Converted::Part(entries) => {
                        rule_terms.extend(entries);
                        if !ends {
                            continue;
                        }
                        ordered_terms(std::mem::take(&mut rule_terms))
                    }
                };
                let target = targets[rule];
                visited.insert(target);
                owned.push((Integral(target.to_vec()), terms));
            }
            cache.insert_owned_rules(result, owned);
            result.nonzero_conditions.extend(guards);
            inserting += begun.elapsed();
            lock().inserted = k + 1;
            moved.notify_all();
            context.cancellation.check()?;
        }
        Ok(())
    });
    inserted?;
    if total_rules >= TRIM_CONVERTED_RULES {
        let _ = crate::allocator::trim();
    }
    if total_rules >= REPORTED_RULES {
        let converting = std::time::Duration::from_nanos(converting.into_inner());
        context.emit(Progress::Stage {
            name: format!(
                "native insert: {total_rules} rules of {terms} terms in {count} pieces on its thread and {helpers} helpers \
                 (at most {} at once), {:.1} s ({:.1} s converting, summed over threads, {:.1} s inserting)",
                threads - 1,
                started.elapsed().as_secs_f64(),
                converting.as_secs_f64(),
                inserting.as_secs_f64(),
            ),
        })?;
    }
    Ok(())
}

/// A freshly searched batch offered to the session: key, outcome, search time
/// and the provenance of its modular probe.
type FreshBatch<const N: usize> = (
    Vec<[i16; N]>,
    parametric::memo::RawBatch<N>,
    std::time::Duration,
    parametric::memo::ProbePermit,
);
/// The concrete indices of a native batch's cases in the order RustRed's
/// shared search sorts them (decreasing fixed values), without repeats: the
/// order of its residuals.
fn rustred_cases<const N: usize>(cases: &[CoordinateCase<N>]) -> Vec<[i16; N]> {
    let mut powers = batch_key(cases);
    powers.reverse();
    powers
}
#[cfg(test)]
thread_local! {
    /// Test switch: the parallel sector search threshold of solves on this
    /// thread (`0`: never), instead of [`parallel_sector_rows`]'s.
    pub(crate) static SECTOR_ROWS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}
/// Rows (seeds times source rows) from which a single-sector search of the
/// level loop runs as [`envelope::reduce_sector`] rather than as RustRed's
/// sequential search: [`envelope::SECTOR_ROWS`], or
/// `RUSTFLOW_PARALLEL_SECTOR_ROWS` (`0`, `off`, or `false`, case-insensitive:
/// never).
pub(crate) fn parallel_sector_rows() -> usize {
    #[cfg(test)]
    if let Some(rows) = SECTOR_ROWS.with(std::cell::Cell::get) {
        return rows;
    }
    match std::env::var("RUSTFLOW_PARALLEL_SECTOR_ROWS") {
        Ok(value) => {
            let trimmed = value.trim();
            if trimmed.eq_ignore_ascii_case("off") || trimmed.eq_ignore_ascii_case("false") {
                0
            } else {
                trimmed.parse().unwrap_or(envelope::SECTOR_ROWS)
            }
        }
        Err(_) => envelope::SECTOR_ROWS,
    }
}
/// Sorted, deduplicated fixed indices of one native batch: the session key.
fn batch_key<const N: usize>(cases: &[CoordinateCase<N>]) -> Vec<[i16; N]> {
    let mut key = cases
        .iter()
        .map(|case| std::array::from_fn(|i| case.integral().powers()[i].value()))
        .collect::<Vec<[i16; N]>>();
    key.sort_unstable();
    key.dedup();
    key
}
const GUARD_BATCH: usize = 4096;

#[cfg(test)]
thread_local! {
    /// Test switch: solves on this thread compute their front end afresh.
    pub(crate) static NO_FRONT_CACHE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The zero-sector census of a family with symmetry rules and no cuts: the
/// sectors proved zero, and the nonempty physical subsectors the analyzer
/// left inconclusive (the sectors RustRed's sector census declares).
/// Cached per family ([`FamilyCache`]).
struct ZeroCensus<const N: usize> {
    zero: Arc<[[bool; N]]>,
    inconclusive: Arc<[[bool; N]]>,
}

fn compact_guards(guards: &mut Vec<Atom>, next_compaction: &mut usize) {
    if guards.len() >= *next_compaction {
        guards.sort_unstable();
        guards.dedup();
        // Allow a proportional batch when most guards are distinct so a large
        // admissible result does not repeatedly sort an ever-growing prefix.
        let unique = guards.len();
        *next_compaction = unique.saturating_add(unique.max(GUARD_BATCH));
    }
}

fn solve<const N: usize>(
    family: &ConvertedFamily,
    original: &IntegralFamily,
    dimension: &Atom,
    targets: &[Vec<i16>],
    options: &RustRedBackend,
    context: &RunContext,
    cuts: Option<&crate::cuts::CutFamily>,
    seed: Option<&crate::reduction::ResolvedIdentityBank>,
    provider: Option<&dyn crate::reduction::NativeIdentityProvider>,
    substitution: ExactSubstitution,
    epsilon: Option<&Rational>,
    mut raw: Option<(&mut RawSearch, &mut Option<RawGraph>)>,
) -> Result<Reduction> {
    let fiber = raw.as_ref().map(|(raw, _)| raw.frontier.clone());
    let mut pending = targets
        .iter()
        .map(|t| {
            t.as_slice()
                .try_into()
                .map_err(|_| Error::InvalidInput("native integral arity".into()))
        })
        .collect::<Result<BTreeSet<[i16; N]>>>()?;
    let initial = pending.iter().map(|p| p.map(|n| n > 0)).collect::<Vec<_>>();
    // Front-end state reused by every search of this family (A2): the
    // sources, the zero census and the symmetry bank are deterministic
    // functions of the family and of the inputs named in their keys.
    let family_cache = context.native_ray_memo().map(|memo| memo.family_cache());
    #[cfg(test)]
    let family_cache = family_cache.filter(|_| !NO_FRONT_CACHE.get());
    let front_key = |what: &str, extra: &str| {
        blake3::hash(
            format!(
                "native-front-v1\0{what}\0{N}\0{}\0{}\0{extra}",
                options.include_lorentz,
                family.family.fingerprint()
            )
            .as_bytes(),
        )
        .to_hex()
        .to_string()
    };
    let mut times = PhaseTimes::default();
    let phase = std::time::Instant::now();
    let build_sources = || -> Result<Option<(Arc<SourceSystem<N>>, usize)>> {
        let sources = SourceSystem::<N>::from_family_with_lorentz(&family.family, options.include_lorentz)
            .map_err(native_error)?;
        let bytes = source_bytes(&sources);
        Ok(Some((Arc::new(sources), bytes)))
    };
    let (sources, sources_cached) = match &family_cache {
        Some(cache) => cache.get_or_try(&front_key("sources", ""), build_sources)?,
        None => (build_sources()?.map(|(sources, _)| sources), false),
    };
    let sources = sources.expect("built sources");
    times.sources_ms = phase.elapsed().as_millis();
    let deltas: [bool; N] = std::array::from_fn(|slot| cuts.is_some_and(|c| c.cuts().is_cut(slot)));
    let cut_key = cuts.map(crate::cuts::CutFamily::fingerprint).transpose()?;
    let phase = std::time::Instant::now();
    let analyzer = if let Some(cuts) = cuts {
        Analyzer::try_new(&family.family, cuts.native_restrictions()?)
    } else {
        Analyzer::try_unrestricted(&family.family)
    }
    .map_err(native_error)?;
    // With symmetry rules and without cuts the zero census covers every
    // physical subsector, independently of the targets, and is cached.
    let census_inputs = options.symmetry_rules && cuts.is_none();
    let zero_key = census_inputs.then(|| {
        front_key(
            "zero",
            &format!("{}", original.physical_propagators),
        )
    });
    let cached_zero = zero_key
        .as_ref()
        .zip(family_cache.as_ref())
        .and_then(|(key, cache)| cache.get::<ZeroCensus<N>>(key));
    let (zero_census, zero_cached) = match cached_zero {
        Some(cached) => (cached, true),
        None => {
            let sector_count = u32::try_from(N)
                .ok()
                .and_then(|bits| 1usize.checked_shl(bits))
                .ok_or_else(|| {
                    Error::Limit(format!(
                        "native sector enumeration cannot represent {N} scalar-product slots on this host"
                    ))
                })?;
            let mut zero = Vec::new();
            let mut inconclusive = Vec::new();
            for bits in 0..sector_count {
                context.cancellation.check()?;
                let sector = std::array::from_fn(|i| bits & (1 << i) != 0);
                // A verified automorphism may route a target into another physical
                // sector, so that lane needs zero certificates outside the initial
                // top sectors too. Positive irreducible numerators remain excluded.
                let relevant = if options.symmetry_rules {
                    sector
                        .iter()
                        .enumerate()
                        .all(|(axis, &active)| !active || axis < original.physical_propagators)
                } else {
                    initial
                        .iter()
                        .any(|parent| sector.iter().zip(parent).all(|(a, b)| !a || *b))
                };
                if !relevant {
                    continue;
                }
                // A missing required cut vanishes by the authenticated distributional
                // definition, independently of the Analyzer's scaleless certificates.
                if deltas
                    .iter()
                    .zip(sector)
                    .any(|(&cut, active)| cut && !active)
                {
                    zero.push(sector);
                    continue;
                }
                let mask = Mask::try_new(sector).map_err(native_error)?;
                match analyzer.analyze(&mask).map_err(native_error)? {
                    Decision::ProvedZero(_) => zero.push(sector),
                    // The sectors RustRed's sector census declares: nonempty
                    // physical subsectors the analyzer leaves inconclusive.
                    Decision::Inconclusive(_) if census_inputs && bits != 0 => {
                        inconclusive.push(sector);
                    }
                    _ => {}
                }
            }
            let census = Arc::new(ZeroCensus {
                zero: zero.into(),
                inconclusive: inconclusive.into(),
            });
            if let (Some(key), Some(cache)) = (&zero_key, &family_cache) {
                let bytes = (census.zero.len() + census.inconclusive.len()) * N + 64;
                cache.insert(key.clone(), census.clone(), bytes);
            }
            (census, false)
        }
    };
    let zero: Arc<[[bool; N]]> = zero_census.zero.clone();
    times.zero_ms = phase.elapsed().as_millis();
    times.cached = sources_cached && zero_cached;
    context.emit(Progress::Stage {
        name: format!(
            "native front end: sources {} ms{}, zero-sector pass {} ms ({} zero sectors{})",
            times.sources_ms,
            if sources_cached { " (cached)" } else { "" },
            times.zero_ms,
            zero.len(),
            if zero_cached {
                ", cached"
            } else {
                ""
            }
        ),
    })?;
    let zero_set: ahash::HashSet<[bool; N]> = zero.iter().copied().collect();
    let mut result = Reduction::default();
    result.nonzero_conditions.extend(
        sources
            .conditions()
            .iter()
            .map(|c| substitute(&c.to_expression(), &family.reverse)),
    );
    result.nonzero_conditions.extend(
        analyzer
            .domain()
            .conditions()
            .iter()
            .map(|c| substitute(&c.polynomial().to_expression(), &family.reverse)),
    );
    let mut visited = BTreeSet::new();
    let legacy_key_for_depth = |depth| {
        let raw = blake3::hash(
            format!(
                "native-factorized-v5:{}:{:?}:{targets:?}:{}:{}:{}:{}:{}",
                family.family.fingerprint(),
                family.reverse,
                depth,
                options.include_lorentz,
                env!("RUSTRED_SOURCE_DIGEST"),
                env!("DEPENDENCY_SOURCE_DIGEST"),
                options.parametric_rules
            )
            .as_bytes(),
        )
        .to_hex()
        .to_string();
        let raw = match parallel_sector_rows() {
            0 => raw,
            rows => blake3::hash(format!("parallel-sectors-v1={rows}:{raw}").as_bytes())
                .to_hex()
                .to_string(),
        };
        provider_key(
            identity_seed_key(cut_stage_key(raw, cut_key.as_deref()), seed),
            provider,
        )
    };
    let stage_key_for_depth = |depth| {
        let legacy_key = legacy_key_for_depth(depth);
        let key = if options.bubble_subloops {
            blake3::hash(format!("bubble-subloops-v2:{legacy_key}").as_bytes())
                .to_hex()
                .to_string()
        } else {
            legacy_key
        };
        let key = if options.symmetry_rules {
            blake3::hash(format!("{}:{key}", symmetry::IDENTITY).as_bytes())
                .to_hex()
                .to_string()
        } else {
            key
        };
        if let Some(envelope) = &options.envelope {
            blake3::hash(format!("{}:{key}", envelope.identity_tag()).as_bytes())
                .to_hex()
                .to_string()
        } else {
            key
        }
    };
    let legacy_key = legacy_key_for_depth(options.max_depth);
    let stage_key = stage_key_for_depth(options.max_depth);
    let family_key = provider_key(
        identity_seed_key(
            cut_stage_key(
                family_stage_key(family, original.physical_propagators, options),
                cut_key.as_deref(),
            ),
            seed,
        ),
        provider,
    );
    let mut patterns = BTreeMap::<[bool; N], Option<crate::bubble::Bubble>>::new();
    let mut restart = if let Some(directory) = &options.checkpoints {
        crate::cache::read_native_stage(directory, &stage_key)?
    } else {
        None
    };
    // Exact identities survive a larger search radius, but a previous search
    // of a residual is not a search at the new depth. Reuse the raw DAG and
    // search all surviving leaves again, including formerly visited leaves.
    if restart.is_none()
        && let Some(depth) = options.max_depth.checked_sub(1)
        && let Some(directory) = &options.checkpoints
        && let Some((old, done, _)) =
            crate::cache::read_native_stage(directory, &stage_key_for_depth(depth))?
    {
        let frontier = structural_frontier(&old, targets, context)?;
        let done = done
            .into_iter()
            .filter(|i| old.rules.contains_key(i))
            .collect();
        restart = Some((old, done, frontier.into_iter().collect()));
    }
    // A legacy partial search can be reused only when none of its searched
    // sectors changes ordering under bubble elimination. In particular, the
    // expensive higher-sector searches need not be repeated on migration.
    if restart.is_none()
        && options.bubble_subloops
        && !options.symmetry_rules
        && options.envelope.is_none()
        && let Some(directory) = &options.checkpoints
        && let Some(old) = crate::cache::read_native_stage(directory, &legacy_key)?
    {
        let mut compatible = true;
        for integral in old.0.rules.keys().chain(&old.1) {
            let sector: [bool; N] = integral
                .0
                .iter()
                .map(|&n| n > 0)
                .collect::<Vec<_>>()
                .try_into()
                .map_err(|_| Error::Cache("checkpoint index arity".into()))?;
            if let std::collections::btree_map::Entry::Vacant(entry) = patterns.entry(sector) {
                entry.insert(crate::bubble::Bubble::find(
                    original,
                    &sector,
                    dimension.clone(),
                )?);
            }
            if patterns[&sector].is_some() {
                compatible = false;
                break;
            }
        }
        if compatible {
            restart = Some(old);
        }
    }
    if restart.is_none()
        && let Some(directory) = &options.checkpoints
        && let Some((bank, _, _)) = crate::cache::read_native_stage(directory, &family_key)?
    {
        let (bank, mut done, remaining) = restrict_family_stage(bank, targets, context)?;
        if provider.is_some() {
            // Family banks store reusable equations, not search history. In the
            // dynamic-provider lane their LHSs must not consume search budget.
            // Actual target checkpoints above retain their genuine visited set.
            done.clear();
        }
        restart = Some((bank, done, remaining));
    }
    let mut support_budget = (restart.is_none() && substitution == ExactSubstitution::Adaptive)
        .then(ProbeBudget::default);
    // An in-memory raw restart continues an exact symbolic graph. Its targets
    // are searched unless an earlier search already visited them. Its rules
    // stay in their index.
    let mut restart_index = None;
    if let Some(earlier) = raw.as_mut().and_then(|(raw, _)| raw.restart.take()) {
        let RawRestart {
            index,
            residuals,
            guards,
            visited: done,
        } = earlier;
        let remaining = targets
            .iter()
            .map(|t| Integral(t.clone()))
            .filter(|i| !done.contains(i))
            .collect::<Vec<_>>();
        restart_index = Some(index);
        let rules = Reduction {
            rules: BTreeMap::new(),
            residuals,
            nonzero_conditions: guards,
        };
        restart = Some((rules, done.into_iter().collect(), remaining));
    }
    if let Some((mut restored, done, remaining)) = restart {
        let array = |i: Integral| {
            i.0.as_slice()
                .try_into()
                .map_err(|_| Error::Cache("checkpoint index arity".into()))
        };
        visited = done
            .into_iter()
            .map(array)
            .collect::<Result<BTreeSet<[i16; N]>>>()?;
        pending = remaining
            .into_iter()
            .map(array)
            .collect::<Result<BTreeSet<[i16; N]>>>()?;
        restored
            .nonzero_conditions
            .append(&mut result.nonzero_conditions);
        result = restored;
    }
    // The ordinary constructor below fixes every sector search policy except
    // the integral order and the zero census authenticated here. Custom
    // identities and cut measures keep their independent search behavior.
    // The session tables hold RustRed-coordinate rays, generic domains and
    // numeric batch outcomes, so they are used with or without parametric
    // rules; ineligible calls never bind and do no extra work.
    let memo = if cuts.is_none() && seed.is_none() && provider.is_none() {
        context.native_ray_memo()
    } else {
        None
    };
    let memo = memo.as_ref().and_then(|memo| {
        memo.bind(
            family.family.fingerprint(),
            epsilon,
            &sources,
            &zero,
            options.max_depth,
        )
    });
    let mut solvers = BTreeMap::new();
    // The configuration each solver was built with, so that a helper can
    // build an identical solver over its own copy of the sources.
    let mut solver_configs = BTreeMap::new();
    let copy_key = *blake3::hash(
        format!(
            "native sources\0{N}\0{}\0{}",
            options.include_lorentz,
            family.family.fingerprint()
        )
        .as_bytes(),
    )
    .as_bytes();
    // A helper's own copy of the sources: its polynomials share no context,
    // and so no reference count, with this thread's.
    let copy_sources = || {
        SourceSystem::<N>::from_family_with_lorentz(&family.family, options.include_lorentz).ok()
    };
    let mut parametric_banks = BTreeMap::new();
    let pool = if options.native_workers > 1 {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(options.native_workers)
                .thread_name(|i| format!("rustflow-native-{i}"))
                .stack_size(64 << 20)
                .build()
                .map_err(|e| Error::Reduction(format!("native worker pool: {e}")))?,
        )
    } else {
        None
    };
    // Within a fit, independent leaf searches are shared with sample workers
    // that are blocked on a shared graph search or idle; no pool is created.
    let dags = if pool.is_none() {
        context.symbolic_dags()
    } else {
        None
    };
    // Independent pure jobs of this solve (census shards, envelope boxes):
    // the native pool where there is one. Within a fit the other samples
    // wait for this build without running offered work, so these get one
    // process-wide pool of the fit's size instead. Either way only as many
    // pool threads as the envelope's helper count has free work beside the
    // caller's (Review E2a M2: concurrent replays and insertions take their
    // helpers from the same count).
    let run_parallel = |n: usize, f: &(dyn Fn(usize) + Sync)| match (
        &pool,
        envelope_pool(dags.as_ref().map_or(0, |d| d.helpers())),
    ) {
        (Some(pool), _) | (None, Some(pool)) => envelope::install_bounded(pool, n, f),
        (None, None) => (0..n).for_each(f),
    };
    let phase = std::time::Instant::now();
    let mut symmetry_bank = if options.symmetry_rules {
        context.cancellation.check()?;
        let started = std::time::Instant::now();
        // The bank depends on the family, its physical lines, the zero census
        // (which sectors the census declares) and the rule set; cut families
        // are never cached.
        let bank_key = cuts.is_none().then(|| {
            let mut zero_bytes = Vec::with_capacity(zero.len() * N);
            for sector in zero.iter() {
                zero_bytes.extend(sector.iter().map(|&a| u8::from(a)));
            }
            front_key(
                "bank",
                &format!(
                    "{}\0{}\0{}\0limits-default-v1",
                    original.physical_propagators,
                    blake3::hash(&zero_bytes).to_hex(),
                    symmetry::IDENTITY
                ),
            )
        });
        let cached = bank_key
            .as_ref()
            .zip(family_cache.as_ref())
            .and_then(|(key, cache)| cache.get::<symmetry::Bank>(key));
        if let Some(cached) = cached {
            let bank = cached.fresh();
            context.emit(Progress::SymmetryReduction {
                candidates: bank.statistics.candidates,
                automorphisms: bank.statistics.automorphisms,
                applied: 0,
                uncovered: 0,
                transport_failures: 0,
                search_limited: bank.statistics.search_limited,
                elapsed_ms: 0,
            })?;
            context.emit(Progress::Stage {
                name: format!(
                    "sector census: {} nonzero sectors in {} classes, cached for the family",
                    bank.statistics.census_sectors, bank.statistics.census_classes,
                ),
            })?;
            Some(bank)
        } else {
            let mut bank = symmetry::Bank::discover(
                &family.family,
                original.physical_propagators,
                symmetry::Limits::default(),
            );
            context.emit(Progress::SymmetryReduction {
                candidates: bank.statistics.candidates,
                automorphisms: bank.statistics.automorphisms,
                applied: 0,
                uncovered: 0,
                transport_failures: 0,
                search_limited: bank.statistics.search_limited,
                elapsed_ms: started.elapsed().as_millis(),
            })?;
            // Cut families keep the automorphisms only: a route may not leave the
            // sectors that contain every cut line.
            if cuts.is_none() && !symmetry::census_can_route(original.physical_propagators, &zero) {
                context.emit(Progress::Stage {
                    name: "sector census skipped: no two nonzero sectors have the same number of lines"
                        .into(),
                })?;
            } else if cuts.is_none() {
                let started = std::time::Instant::now();
                // The analyzer decisions made above stand in for the census's
                // own 2^lines pass; the shards run concurrently (A1).
                let census = bank.route_sectors_sharded(
                    &family.family,
                    original.physical_propagators,
                    &zero_census.inconclusive,
                    &run_parallel,
                    &|| context.cancellation.is_cancelled(),
                );
                context.cancellation.check()?;
                context.emit(Progress::Stage {
                    name: match census {
                        Ok(shards) => format!(
                            "sector census: {} nonzero sectors in {} classes in {} ms ({shards} shards)",
                            bank.statistics.census_sectors,
                            bank.statistics.census_classes,
                            started.elapsed().as_millis()
                        ),
                        Err(reason) => format!("sector census unavailable: {reason}"),
                    },
                })?;
            }
            // A cancelled census returned above; any other outcome is a
            // deterministic function of the key.
            if let (Some(key), Some(cache)) = (bank_key, &family_cache) {
                let bytes = bank.estimated_bytes();
                cache.insert(key, Arc::new(bank.fresh()), bytes);
            }
            Some(bank)
        }
    } else {
        None
    };
    times.census_ms = phase.elapsed().as_millis();
    let shared = dags
        .as_ref()
        .map_or_else(parallel::Workers::default, |dags| {
            parallel::Workers::new(Some(dags.board()), dags.helpers())
        });
    // A generic search started ahead runs on a helper's own copy of the
    // sources, converted again from the family it was converted from here;
    // a family converting to a different fingerprint starts none.
    let mut ahead_generics = shared
        .board()
        .filter(|_| options.parametric_rules)
        .map(|board| {
            let board = board.clone();
            let original = original.clone();
            let epsilon = epsilon.cloned();
            let fingerprint = family.family.fingerprint().to_owned();
            let cancellation = context.cancellation.clone();
            let (lorentz, depth) = (options.include_lorentz, options.max_depth);
            let job: Arc<AheadJob<N>> = Arc::new(move |(sector, config): &AheadItem<N>| {
                if cancellation.is_cancelled() {
                    return None;
                }
                let copy = || {
                    let converted = original.convert_at_epsilon(epsilon.as_ref()).ok()?;
                    (converted.family.fingerprint() == fingerprint).then_some(())?;
                    SourceSystem::<N>::from_family_with_lorentz(&converted.family, lorentz).ok()
                };
                board.with_copy(copy_key, copy, |copy| {
                    let solver = SectorSolver::new(copy?, *sector, config.clone()).ok()?;
                    Some(parametric::Bank::search_generic(&solver, depth))
                })
            });
            let report = context.clone();
            let untaken_panic: Arc<dyn Fn(&AheadItem<N>, &str) + Send + Sync> =
                Arc::new(move |(sector, _): &AheadItem<N>, message: &str| {
                    let _ = report.emit(Progress::Stage {
                        name: format!(
                            "a generic domain search started ahead for sector {sector:?} panicked and was not used: {message}"
                        ),
                    });
                });
            AheadGenerics {
                job,
                untaken_panic,
                batches: Vec::new(),
                started: BTreeMap::new(),
            }
        });
    let mut last_saved = std::time::Instant::now();
    let mut completed_expansions = None;
    let mut frontier_cache = FrontierCache {
        // A raw build holds its rules only in this index (see `RawSearch`);
        // `result.rules` stays empty.
        index: fiber.is_some().then(|| {
            restart_index
                .take()
                .unwrap_or_else(|| rule_index::RuleIndex::new(&result.rules))
        }),
        ..Default::default()
    };
    let mut raw_images = raw_support::Images::default();
    if let Some(seed) = seed {
        admit_identity_seed::<N>(
            seed,
            original,
            dimension,
            options,
            context,
            &mut result,
            &mut frontier_cache,
            &mut visited,
            &mut pending,
            targets,
        )?;
    }
    // Leaves an envelope with `masters` keeps without a sector search.
    let mut presumed: BTreeSet<[i16; N]> = BTreeSet::new();
    let phase = std::time::Instant::now();
    // Whether a bounded envelope reduced the targets first: the level search
    // below then sees only its leftover leaves. A declined envelope leaves
    // the whole problem to the level loop, as without an envelope. The
    // targets it left as rank outliers keep their sectors' parametric search.
    let mut envelope_ran = false;
    let mut outliers: BTreeSet<[i16; N]> = BTreeSet::new();
    if let Some(envelope_options) = &options.envelope
        && cuts.is_none()
        && seed.is_none()
        && provider.is_none()
    {
        let ran = bounded_closure::<N>(
            envelope_options,
            &sources,
            original,
            dimension,
            options,
            family,
            &zero,
            &zero_set,
            &mut patterns,
            &mut result,
            &mut frontier_cache,
            &mut visited,
            &mut pending,
            &mut presumed,
            // The native pool where there is one. Within a fit the other
            // samples wait for this build without running offered work, so a
            // large box gets one process-wide pool of the fit's size instead.
            &run_parallel,
            match (&pool, dags.as_ref().map_or(0, |d| d.helpers())) {
                (Some(pool), _) => pool.current_num_threads(),
                (None, helpers) if envelope_pool(helpers).is_some() => helpers + 1,
                _ => 1,
            },
            symmetry_bank.as_ref(),
            context,
        )?;
        envelope_ran = ran.is_some();
        outliers = ran.unwrap_or_default();
    }
    times.envelope_ms = phase.elapsed().as_millis();
    let mut provider_calls = 0usize;
    let mut provider_checked = BTreeSet::new();
    let mut saved_before_exact = BTreeSet::new();
    let mut next_guard_compaction = result.nonzero_conditions.len().saturating_add(GUARD_BATCH);
    #[cfg(test)]
    let mut revisit = level_hooks::revisit::<N>();
    let search: Result<()> = (|| {
        while !pending.is_empty() {
            for target in pending.iter().copied().collect::<Vec<_>>() {
                context.cancellation.check()?;
                if zero_set.contains(&target.map(|n| n > 0)) {
                    continue;
                }
                // Existing proof providers may close newly discovered internal leaves.
                // Unsupported/budget-exhausted requests continue through ordinary reduction.
                if let Some(provider) = provider
                    && provider_checked.insert(target)
                    && provider_calls < provider.max_calls()
                {
                    provider_calls += 1;
                    if let Some(bank) =
                        provider.provide(original, &Integral(target.to_vec()), context)?
                    {
                        context.cancellation.check()?;
                        let supplied = bank.resolve(original, None, context)?;
                        if supplied.reduction.rules.len() != 1
                            || !supplied
                                .reduction
                                .rules
                                .contains_key(&Integral(target.to_vec()))
                        {
                            return Err(Error::InvalidInput(
                                "provider must return exactly the requested identity".into(),
                            ));
                        }
                        validate_identity_order::<N>(
                            &supplied, original, dimension, options, context,
                        )?;
                        for terms in supplied.reduction.rules.values() {
                            for rhs in terms.keys() {
                                let powers: [i16; N] =
                                    rhs.0.as_slice().try_into().map_err(|_| {
                                        Error::InvalidInput("provider RHS arity".into())
                                    })?;
                                if !visited.contains(&powers) {
                                    pending.insert(powers);
                                }
                            }
                        }
                        result
                            .nonzero_conditions
                            .extend(supplied.reduction.nonzero_conditions);
                        frontier_cache.insert_rules(&mut result, supplied.reduction.rules);
                        pending.remove(&target);
                        // Supplied identities are not expensive target searches.
                        // The equation itself survives restart in the native codec.
                        save_if_due(
                            options,
                            &stage_key,
                            &mut result,
                            &visited,
                            &pending,
                            &mut last_saved,
                        )?;
                        continue;
                    }
                }
            }
            if pending.is_empty() {
                break;
            }
            if visited.len() + pending.len() > options.max_targets {
                return Err(closure_limit(options.max_targets, visited.len(), &pending));
            }
            // Finish higher sectors before introducing their descendants into
            // lower-sector searches. Otherwise direct rules in a higher sector
            // can keep generating increasingly complicated lower-sector targets
            // after those lower sectors have already been expanded.
            let active_lines = pending
                .iter()
                .map(|i| i.iter().filter(|&&n| n > 0).count())
                .max()
                .unwrap();
            release_levels_above(&mut solvers, &mut parametric_banks, active_lines);
            frontier_cache.enter_sector(active_lines);
            let selected = pending
                .iter()
                .filter(|i| i.iter().filter(|&&n| n > 0).count() == active_lines)
                .copied()
                .collect::<Vec<_>>();
            let mut sectors = BTreeMap::<[bool; N], Vec<CoordinateCase<N>>>::new();
            for target in selected {
                context.cancellation.check()?;
                let sector = target.map(|n| n > 0);
                if zero_set.contains(&sector) {
                    frontier_cache
                        .insert_rules(&mut result, [(Integral(target.to_vec()), BTreeMap::new())]);
                    pending.remove(&target);
                    visited.insert(target);
                    save_if_due(
                        options,
                        &stage_key,
                        &mut result,
                        &visited,
                        &pending,
                        &mut last_saved,
                    )?;
                    continue;
                }
                if options.bubble_subloops {
                    if let std::collections::btree_map::Entry::Vacant(entry) =
                        patterns.entry(sector)
                    {
                        entry.insert(crate::bubble::Bubble::find(
                            original,
                            &sector,
                            dimension.clone(),
                        )?);
                    }
                    if let Some(pattern) = &patterns[&sector]
                        && let Some(terms) = pattern.reduce(&Integral(target.to_vec()))?
                    {
                        let order = rustred::solver::IntegralOrder::new(sector, [false; N])
                            .with_permutation(
                                pattern
                                    .permutation()
                                    .try_into()
                                    .expect("bubble permutation arity"),
                            )
                            .map_err(native_error)?;
                        let lhs =
                            rustred::solver::Integral::numeric(target).map_err(native_error)?;
                        let decreasing = terms.keys().all(|i| {
                            let Ok(powers) = <[i16; N]>::try_from(i.0.as_slice()) else {
                                return false;
                            };
                            let Ok(rhs) = rustred::solver::Integral::numeric(powers) else {
                                return false;
                            };
                            order.compare(&lhs, &rhs) == std::cmp::Ordering::Less
                        });
                        if decreasing {
                            let mut live_terms = LinearCombination::new();
                            for (i, c) in terms {
                                let powers: [i16; N] =
                                    i.0.as_slice().try_into().expect("bubble target arity");
                                let rational: RationalPolynomial<IntegerRing, u16> = c
                                    .try_to_rational_polynomial(&Q, &Z, None)
                                    .map_err(native_error)?;
                                if !rational.denominator.is_constant() {
                                    result
                                        .nonzero_conditions
                                        .push(rational.denominator.to_expression());
                                }
                                if zero_set.contains(&powers.map(|n| n > 0)) {
                                    continue;
                                }
                                if !visited.contains(&powers) {
                                    pending.insert(powers);
                                }
                                live_terms.insert(i, c);
                            }
                            frontier_cache
                                .insert_rules(&mut result, [(Integral(target.to_vec()), live_terms)]);
                            pending.remove(&target);
                            visited.insert(target);
                            save_if_due(
                                options,
                                &stage_key,
                                &mut result,
                                &visited,
                                &pending,
                                &mut last_saved,
                            )?;
                            continue;
                        }
                    }
                }
                sectors
                    .entry(sector)
                    .or_default()
                    .push(CoordinateCase::new(target.map(Some)).map_err(native_error)?);
            }
            let mut jobs = Vec::new();
            let mut kept_as_masters = 0usize;
            // Symmetry first, for every sector of the level, then the
            // parametric pass. The two never share a target or any state,
            // so the rules, guards and visited set equal a per-sector pass.
            let mut remaining = Vec::with_capacity(sectors.len());
            for (sector, mut cases) in sectors {
                ensure_solver(
                    &mut solvers,
                    &mut solver_configs,
                    &sources,
                    sector,
                    deltas,
                    &zero,
                    &patterns,
                )?;
                if let Some(bank) = &mut symmetry_bank {
                    let started = std::time::Instant::now();
                    let before = bank.statistics;
                    let solver = &solvers[&sector];
                    let mut uncovered = Vec::new();
                    for case in cases {
                        context.cancellation.check()?;
                        let target = std::array::from_fn(|i| case.integral().powers()[i].value());
                        let Some(terms) = bank.apply(&family.family, target, solver.ordering())
                        else {
                            uncovered.push(case);
                            continue;
                        };
                        let (batch, _) = convert_batch(
                            rustred::solver::NumericResult {
                                rules: vec![rustred::solver::RuleCandidate {
                                    case: case.into(),
                                    target: rustred::solver::Integral::numeric(target)
                                        .map_err(native_error)?,
                                    rhs: terms,
                                    sources: Vec::new(),
                                    stats: Default::default(),
                                }],
                                residuals: Vec::new(),
                                stats: Default::default(),
                            },
                            family,
                            &zero_set,
                        )?;
                        for terms in batch.rules.values() {
                            for integral in terms.keys() {
                                let powers: [i16; N] =
                                    integral.0.as_slice().try_into().map_err(|_| {
                                        Error::Reduction("symmetry RHS arity".into())
                                    })?;
                                if !visited.contains(&powers) {
                                    pending.insert(powers);
                                }
                            }
                        }
                        frontier_cache.insert_rules(&mut result, batch.rules);
                        result.nonzero_conditions.extend(batch.nonzero_conditions);
                        pending.remove(&target);
                        visited.insert(target);
                        save_if_due(
                            options,
                            &stage_key,
                            &mut result,
                            &visited,
                            &pending,
                            &mut last_saved,
                        )?;
                    }
                    context.emit(Progress::SymmetryReduction {
                        candidates: 0,
                        automorphisms: 0,
                        applied: bank.statistics.applied - before.applied,
                        uncovered: bank.statistics.missed - before.missed,
                        transport_failures: bank.statistics.transport_failures
                            - before.transport_failures,
                        search_limited: bank.statistics.search_limited,
                        elapsed_ms: started.elapsed().as_millis(),
                    })?;
                    times.symmetry_ms += started.elapsed().as_millis();
                    cases = uncovered;
                }
                // Leaves the envelope keeps as masters (`masters`): searched
                // integrals without a rule, once symmetry has not mapped them.
                if !presumed.is_empty() {
                    let before = cases.len();
                    cases.retain(|case| {
                        let powers: [i16; N] =
                            std::array::from_fn(|i| case.integral().powers()[i].value());
                        if presumed.remove(&powers) {
                            pending.remove(&powers);
                            visited.insert(powers);
                            false
                        } else {
                            true
                        }
                    });
                    kept_as_masters += before - cases.len();
                }
                remaining.push((sector, cases));
            }
            if kept_as_masters > 0 {
                context.emit(Progress::Stage {
                    name: format!(
                        "envelope: {kept_as_masters} leaves inside its box kept as masters without a sector search"
                    ),
                })?;
            }
            // Large single-sector searches go to the parallel sector search
            // (`envelope::reduce_sector`), one at a time on every worker,
            // after the wave's other searches. Cut families and two-sided
            // axes keep RustRed's search.
            let sector_rows = parallel_sector_rows();
            let screen_cases = |sector: &[bool; N], cases: &[CoordinateCase<N>]| -> Option<Vec<[i16; N]>> {
                let rows_per_seed = sources.rows().len();
                if sector_rows == 0
                    || rows_per_seed == 0
                    || cases.is_empty()
                    || deltas.iter().any(|&d| d)
                    || probe_override_active()
                {
                    return None;
                }
                let solver = solvers.get(sector)?;
                if solver.ordering().two_sided_axes().iter().any(|&a| a) {
                    return None;
                }
                let frozen: [bool; N] = std::array::from_fn(|axis| axis >= sources.active_arity());
                let seeds = envelope::sector_seeds(&rustred_cases(cases), options.max_depth, frozen);
                (seeds.len().saturating_mul(rows_per_seed) >= sector_rows).then_some(seeds)
            };
            // The order a sector's cases are searched and batched in: nearby
            // complexities are grouped so a very easy target does not
            // enlarge the exact elimination needed by every difficult target.
            let job_order = |sector: &[bool; N]| -> Result<rustred::solver::IntegralOrder<N>> {
                let order = rustred::solver::IntegralOrder::new(*sector, deltas);
                match patterns.get(sector).and_then(|p| p.as_ref()) {
                    Some(pattern) => order
                        .with_permutation(
                            pattern
                                .permutation()
                                .try_into()
                                .expect("bubble permutation arity"),
                        )
                        .map_err(native_error),
                    None => Ok(order),
                }
            };
            // Leftover leaves of a bounded envelope on sectors whose concrete
            // batches already cross `sector_rows` skip RustRed's sequential
            // symbolic ray and generic-domain searches (D5a): on five-loop
            // boundary sectors those single-threaded searches burn minutes
            // per call while `reduce_sector` solves the same batch across
            // all workers in seconds. Without an envelope, nothing skips.
            let skip_parametric = parametric_skips(
                envelope_ran && options.parametric_rules && sector_rows > 0,
                options.max_sector_batch,
                &remaining,
                |case| {
                    let powers: [i16; N] = std::array::from_fn(|i| case.integral().powers()[i].value());
                    outliers.contains(&powers)
                },
                |sector, cases| {
                    sort_job_cases(&job_order(sector)?, cases);
                    Ok(())
                },
                |sector, cases| {
                    let crossed = screen_cases(sector, cases).is_some();
                    #[cfg(test)]
                    level_hooks::batch(sector, cases, Some(crossed));
                    crossed
                },
            )?;
            if options.parametric_rules && shared.parallel() {
                let started = std::time::Instant::now();
                let filtered: Vec<_>;
                let slice: &[([bool; N], Vec<CoordinateCase<N>>)] = if skip_parametric.is_empty() {
                    &remaining
                } else {
                    filtered = remaining
                        .iter()
                        .filter(|(sector, _)| !skip_parametric.contains(sector))
                        .cloned()
                        .collect();
                    &filtered
                };
                times.deferred_rays += prepare_level(
                    slice,
                    &solvers,
                    &solver_configs,
                    &mut parametric_banks,
                    &sources,
                    memo,
                    &shared,
                    copy_key,
                    &copy_sources,
                    ahead_generics.as_ref(),
                    options.max_depth,
                    context,
                )?;
                times.rays_ms += started.elapsed().as_millis();
            }
            for (sector, mut cases) in remaining {
                if options.parametric_rules && !skip_parametric.contains(&sector) {
                    let started = std::time::Instant::now();
                    let solver = &solvers[&sector];
                    let bank = parametric_banks.entry(sector).or_insert_with(|| {
                        #[cfg(test)]
                        level_hooks::built(&level_hooks::BANKS, &sector);
                        parametric::Bank::new(&sources, solver, memo)
                    });
                    let before = (
                        bank.generated,
                        bank.hits,
                        bank.missed,
                        bank.domains,
                        bank.domain_hits,
                    );
                    // An applied rule converted to this family, with its guards.
                    let convert = |case: CoordinateCase<N>,
                                   target: [i16; N],
                                   applied: parametric::Applied<N>|
                     -> Result<(Reduction, Vec<Atom>)> {
                        let (batch, _) = convert_batch(
                            rustred::solver::NumericResult {
                                rules: vec![rustred::solver::RuleCandidate {
                                    case: case.into(),
                                    target: rustred::solver::Integral::numeric(target)
                                        .map_err(native_error)?,
                                    rhs: applied.terms,
                                    sources: Vec::new(),
                                    stats: Default::default(),
                                }],
                                residuals: Vec::new(),
                                stats: Default::default(),
                            },
                            family,
                            &zero_set,
                        )?;
                        let conditions = applied
                            .conditions
                            .iter()
                            .map(|p| substitute(&p.to_expression(), &family.reverse))
                            .collect();
                        Ok((batch, conditions))
                    };
                    let target_of = |case: &CoordinateCase<N>| -> [i16; N] {
                        std::array::from_fn(|i| case.integral().powers()[i].value())
                    };
                    // Lazy rays (A3, opt-in): a singleton corner target's ray
                    // waits for demand; the target goes to the numeric search.
                    let deferred_before = bank.deferred_rays;
                    let planned = cases.iter().map(target_of).collect::<Vec<_>>();
                    bank.plan(&planned, &sources, solver, options.max_depth);
                    times.deferred_rays += bank.deferred_rays - deferred_before;
                    // With shared workers, search the missing rays and then look
                    // up and convert every case concurrently. The pass below
                    // merges in case order exactly as the serial pass does; a
                    // case whose ray was not searched is reduced there.
                    let mut prepared = Vec::new();
                    if shared.parallel() {
                        let targets = cases.iter().map(target_of).collect::<Vec<_>>();
                        bank.prepare(
                            &targets,
                            &sources,
                            solver,
                            options.max_depth,
                            |rays, search| {
                                shared.map_on(rays, |ray, helper| {
                                    context.cancellation.check().ok()?;
                                    if !helper {
                                        return search(solver, ray);
                                    }
                                    search_with_own_solver(
                                        &shared,
                                        copy_key,
                                        copy_sources,
                                        sector,
                                        solver_configs.get(&sector),
                                        solver,
                                        |own| search(own, ray),
                                    )
                                })
                            },
                        )
                        .map_err(native_error)?;
                        let bank = &*bank;
                        prepared = shared.map(&cases, |case| {
                            context.cancellation.check().ok()?;
                            let target = target_of(case);
                            match bank.lookup(target, &sources, solver) {
                                Err(error) => Some(Err(native_error(error))),
                                Ok(parametric::Lookup::Unprepared) => None,
                                Ok(parametric::Lookup::Missed) => Some(Ok(None)),
                                Ok(parametric::Lookup::Applied(applied, domain)) => Some(
                                    convert(case.clone(), target, applied)
                                        .map(|converted| Some((converted, domain))),
                                ),
                            }
                        });
                    }
                    let mut prepared = prepared.into_iter();
                    let mut uncovered = Vec::new();
                    for case in cases {
                        context.cancellation.check()?;
                        let target = target_of(&case);
                        let (batch, conditions) = match prepared.next().flatten() {
                            Some(looked) => match looked? {
                                Some((converted, domain)) => {
                                    bank.record(Some(domain));
                                    converted
                                }
                                None => {
                                    bank.record(None);
                                    uncovered.push(case);
                                    continue;
                                }
                            },
                            None => {
                                let Some(applied) = bank
                                    .try_reduce(target, &sources, solver, options.max_depth)
                                    .map_err(native_error)?
                                else {
                                    uncovered.push(case);
                                    continue;
                                };
                                convert(case, target, applied)?
                            }
                        };
                        for terms in batch.rules.values() {
                            for integral in terms.keys() {
                                let powers: [i16; N] =
                                    integral.0.as_slice().try_into().map_err(|_| {
                                        Error::Reduction("parametric RHS arity".into())
                                    })?;
                                if !visited.contains(&powers) {
                                    pending.insert(powers);
                                }
                            }
                        }
                        frontier_cache.insert_rules(&mut result, batch.rules);
                        result.nonzero_conditions.extend(batch.nonzero_conditions);
                        result.nonzero_conditions.extend(conditions);
                        // Guards are conjunctive, and the checkpoint and
                        // published reduction already sort and deduplicate them.
                        compact_guards(&mut result.nonzero_conditions, &mut next_guard_compaction);
                        pending.remove(&target);
                        visited.insert(target);
                        save_if_due(
                            options,
                            &stage_key,
                            &mut result,
                            &visited,
                            &pending,
                            &mut last_saved,
                        )?;
                    }
                    context.emit(Progress::ParametricReduction {
                        rays: bank.generated - before.0,
                        applied: bank.hits - before.1,
                        uncovered: bank.missed - before.2,
                        domains: bank.domains - before.3,
                        domain_applied: bank.domain_hits - before.4,
                        elapsed_ms: started.elapsed().as_millis(),
                    })?;
                    times.rays_ms += started.elapsed().as_millis();
                    cases = uncovered;
                }
                sort_job_cases(&job_order(&sector)?, &mut cases);
                for cases in cases.chunks(options.max_sector_batch) {
                    #[cfg(test)]
                    level_hooks::batch(&sector, cases, None);
                    jobs.push((sector, cases.to_vec()));
                }
            }
            // Bounded waves retain at most native_workers completed batches.
            // Merge in stable order, preserving deterministic exact rules and
            // the same restart semantics as the sequential implementation.
            let wave_size = if pool.is_some() {
                options.native_workers
            } else if shared.parallel() {
                SHARED_SECTOR_WAVE
            } else {
                1
            };
            let waves_started = std::time::Instant::now();
            // The most rows one search of this level used so far: the estimate
            // of a sector this family has not searched before.
            let mut level_rows = 0usize;
            let threads = match (&pool, dags.as_ref().map_or(0, |d| d.helpers())) {
                (Some(pool), _) => pool.current_num_threads(),
                (None, helpers) if envelope_pool(helpers).is_some() => helpers + 1,
                _ => 1,
            };
            let screen = |(sector, cases): &([bool; N], Vec<CoordinateCase<N>>)| -> Option<Vec<[i16; N]>> {
                screen_cases(sector, cases)
            };
            for wave in jobs.chunks(wave_size) {
                // Deliver every start event, and observe any cancellation it
                // requests, before this wave searches: no progress callback
                // runs concurrently with a worker's RustRed search. With one
                // worker this is the previous start/search sequence.
                for (sector, cases) in wave {
                    context.emit(Progress::SectorReduction {
                        active_lines: sector.iter().filter(|&&v| v).count(),
                        integrals: cases.len(),
                        visited: visited.len(),
                    })?;
                    // A progress callback may request cancellation itself.
                    context.cancellation.check()?;
                }
                let solve =
                    |(sector, cases): &([bool; N], Vec<CoordinateCase<N>>),
                     helper: bool,
                     seeds: Option<Vec<[i16; N]>>|
                     -> Result<(Reduction, Progress, Option<FreshBatch<N>>, Option<String>, bool, bool)> {
                        context.cancellation.check()?;
                        let solver = &solvers[sector];
                        // Session replay is exact only for this constructor and
                        // these search options; eligibility is rechecked per job.
                        let session = memo
                            .as_ref()
                            .filter(|memo| memo.accepts(&sources, solver, options.max_depth));
                        let key = session.map(|_| batch_key(cases));
                        if let (Some(memo), Some(key)) = (session, &key)
                            && let Some(hit) = memo.batch_lookup(solver.ordering(), key)
                        {
                            let batch = match hit {
                                parametric::memo::BatchHit::Exact(raw) => {
                                    convert_raw(&raw, family, &zero_set)
                                }
                                // RustRed lists unsolved cases in descending order.
                                parametric::memo::BatchHit::NoRule => Reduction {
                                    residuals: key
                                        .iter()
                                        .rev()
                                        .map(|p| Integral(p.to_vec()))
                                        .collect(),
                                    ..Default::default()
                                },
                            };
                            context.cancellation.check()?;
                            // A replayed batch is reported like a completed search
                            // that did no work: a fresh search always has seeds > 0.
                            let completed = Progress::SectorReduced {
                                integrals: key.len(),
                                seeds: 0,
                                rows: 0,
                                exact_trace_rows: 0,
                                elapsed_ms: 0,
                                exact_ms: 0,
                            };
                            return Ok((batch, completed, None, None, false, false));
                        }
                        let mut declined = None;
                        let mut fallback_rows = 0usize;
                        if let Some(seeds) = seeds {
                            // A large search: the parallel sector search, run
                            // on this thread with every worker. Its outcome is
                            // admitted like RustRed's when no probe override or
                            // cooperative limit was seen around it.
                            let candidate_rows = seeds.len().saturating_mul(sources.rows().len());
                            let options_checked = SearchOptions {
                                max_depth: Some(options.max_depth),
                                ..Default::default()
                            };
                            let (_, before) =
                                parametric::memo::solve_numeric_cases_checked(solver, Vec::new(), options_checked);
                            let govern = |bytes: usize| crate::governor::admit_build(context, || bytes);
                            let runtime = envelope::Runtime {
                                check: &|| context.cancellation.check(),
                                parallel: &run_parallel,
                                workers: threads,
                                govern: &govern,
                                kept_bytes: 0,
                                memory_budget: context
                                    .symbolic_dags()
                                    .map(|d| d.governor().memory_budget())
                                    .filter(|b| b.source != crate::MemoryBudgetSource::Default)
                                    .map_or(0, |b| b.bytes),
                            };
                            let powers = rustred_cases(cases);
                            let frozen: [bool; N] = std::array::from_fn(|axis| axis >= sources.active_arity());
                            // The level loop's rules as of this wave (Review
                            // E3 M3): the search leaves their columns to them.
                            let has_rule = |powers: &[i16; N]| {
                                let integral = Integral(powers.to_vec());
                                match &frontier_cache.index {
                                    Some(index) => index.has_rule(&integral),
                                    None => result.rules.contains_key(&integral),
                                }
                            };
                            match envelope::reduce_sector(
                                &sources,
                                solver.ordering(),
                                &powers,
                                seeds,
                                options.max_depth,
                                frozen,
                                &zero,
                                &has_rule,
                                &runtime,
                                &|name| context.emit(Progress::Stage { name }),
                            )? {
                                Ok(found) => {
                                    let (_, after) = parametric::memo::solve_numeric_cases_checked(
                                        solver,
                                        Vec::new(),
                                        options_checked,
                                    );
                                    let completed = Progress::SectorReduced {
                                        integrals: powers.len(),
                                        seeds: found.seeds,
                                        rows: found.rows,
                                        exact_trace_rows: found.exact_trace_rows,
                                        elapsed_ms: found.elapsed.as_millis(),
                                        exact_ms: found.exact.as_millis(),
                                    };
                                    let batch = convert_raw(&found.batch, family, &zero_set);
                                    // A batch that left tail pivots to the
                                    // level loop's rules depends on them: it
                                    // is not offered to the memo, whose
                                    // replay may meet them unruled.
                                    let fresh = key
                                        .zip(before.and(after))
                                        .filter(|_| found.ruled == 0)
                                        .map(|(key, permit)| (key, found.batch, found.elapsed, permit));
                                    return Ok((batch, completed, fresh, Some(found.summary), true, false));
                                }
                                Err(reason) => {
                                    fallback_rows = candidate_rows;
                                    declined = Some(format!(
                                        "parallel sector search declined, RustRed searches the {} cases: {reason}",
                                        powers.len()
                                    ));
                                }
                            }
                        }
                        // A large search whose parallel elimination declined
                        // was excluded from the small wave's admission; admit
                        // its RustRed fallback on this offering thread before
                        // searching and drop the reservation before merging.
                        let fallback_reservation = if declined.is_some() {
                            let rows = family_cache
                                .as_ref()
                                .and_then(|cache| cache.rows_of(sector_bits(sector)))
                                .unwrap_or(level_rows)
                                .max(fallback_rows);
                            let estimate = rows.saturating_mul(crate::governor::BUILD_BYTES_PER_ROW);
                            crate::governor::admit_build(context, || estimate)?
                        } else {
                            None
                        };
                        let governed_fallback = fallback_reservation.is_some();
                        // Only a closed, callback-free RustRed search bracketed by
                        // clean probe checks may be admitted.
                        let search = |solver: &SectorSolver<'_, N>| {
                            parametric::memo::solve_numeric_cases_checked(
                                solver,
                                cases.to_vec(),
                                SearchOptions {
                                    max_depth: Some(options.max_depth),
                                    ..Default::default()
                                },
                            )
                        };
                        let (solved, permit) = if helper {
                            search_with_own_solver(
                                &shared,
                                copy_key,
                                copy_sources,
                                *sector,
                                solver_configs.get(sector),
                                solver,
                                search,
                            )
                        } else {
                            search(solver)
                        };
                        drop(fallback_reservation);
                        let solved = solved.map_err(native_error)?;
                        let elapsed = solved.stats.elapsed;
                        let (raw, completed) = raw_batch(solved)?;
                        let batch = convert_raw(&raw, family, &zero_set);
                        let fresh = key
                            .zip(permit)
                            .map(|(key, permit)| (key, raw, elapsed, permit));
                        Ok((batch, completed, fresh, declined, false, governed_fallback))
                    };
                let mut screened: Vec<Option<Vec<[i16; N]>>> = wave.iter().map(screen).collect();
                let small: Vec<([bool; N], Vec<CoordinateCase<N>>)> = wave
                    .iter()
                    .zip(&screened)
                    .filter(|(_, seeds)| seeds.is_none())
                    .map(|(job, _)| job.clone())
                    .collect();
                // A4: a wave whose searches are expected to hold a large
                // elimination is admitted by the fit's memory governor (this
                // thread offers the wave and waits only for its helpers).
                // The estimate is the rows earlier searches of each sector
                // (or of this level) needed; unknown sectors count nothing.
                // Large searches are admitted by their own eliminations.
                let estimate = small
                    .iter()
                    .map(|(sector, _)| {
                        family_cache
                            .as_ref()
                            .and_then(|cache| cache.rows_of(sector_bits(sector)))
                            .unwrap_or(level_rows)
                    })
                    .fold(0usize, usize::saturating_add)
                    .saturating_mul(crate::governor::BUILD_BYTES_PER_ROW);
                let reservation = crate::governor::admit_build(context, || estimate)?;
                times.governed_waves += usize::from(reservation.is_some());
                let small_solutions = if let Some(pool) = &pool {
                    pool.install(|| {
                        small
                            .par_iter()
                            .map(|job| solve(job, false, None))
                            .collect::<Vec<_>>()
                    })
                } else {
                    shared.map_on(&small, |job, helper| solve(job, helper, None))
                };
                drop(reservation);
                let mut small_solutions = small_solutions.into_iter();
                let mut solutions = Vec::with_capacity(wave.len());
                for (job, seeds) in wave.iter().zip(&mut screened) {
                    match seeds.take() {
                        None => solutions.push(small_solutions.next().expect("one solution per search")),
                        Some(seeds) => {
                            let solved = if pool.is_some() {
                                solve(job, false, Some(seeds))
                            } else {
                                let mut seeds = Some(seeds);
                                let seeds = std::sync::Mutex::new(&mut seeds);
                                shared
                                    .map_on(std::slice::from_ref(job), |job, helper| {
                                        let taken = seeds.lock().unwrap_or_else(|p| p.into_inner()).take();
                                        solve(job, helper, taken)
                                    })
                                    .pop()
                                    .expect("one search")
                            };
                            solutions.push(solved);
                        }
                    }
                }
                for ((sector, cases), solved) in wave.iter().zip(solutions) {
                    let (batch, completed, fresh, message, used_parallel, governed_fallback) =
                        solved?;
                    times.parallel_sectors += usize::from(used_parallel);
                    times.governed_waves += usize::from(governed_fallback);
                    if let Some(name) = message {
                        context.emit(Progress::Stage { name })?;
                    }
                    // Admit only complete fresh searches, in stable merge order.
                    if let (Some(memo), Some((key, raw, elapsed, permit))) = (&memo, fresh) {
                        memo.batch_admit(solvers[sector].ordering(), key, raw, elapsed, permit);
                    }
                    for terms in batch.rules.values() {
                        for integral in terms.keys() {
                            let powers: [i16; N] = integral
                                .0
                                .as_slice()
                                .try_into()
                                .map_err(|_| Error::Reduction("native batch arity".into()))?;
                            if !visited.contains(&powers) {
                                pending.insert(powers);
                            }
                        }
                    }
                    frontier_cache.insert_rules(&mut result, batch.rules);
                    result.residuals.extend(batch.residuals);
                    result.nonzero_conditions.extend(batch.nonzero_conditions);
                    // Only completed searches enter the visited set. A checkpoint
                    // taken mid-round must leave every other case pending.
                    for case in cases {
                        let powers = std::array::from_fn(|i| case.integral().powers()[i].value());
                        pending.remove(&powers);
                        visited.insert(powers);
                    }
                    if let Progress::SectorReduced { rows, .. } = &completed {
                        level_rows = level_rows.max(*rows);
                        times.max_rows = times.max_rows.max(*rows);
                        if let Some(cache) = &family_cache {
                            cache.record_rows(sector_bits(sector), *rows);
                        }
                    }
                    context.emit(completed)?;
                    save_if_due(
                        options,
                        &stage_key,
                        &mut result,
                        &visited,
                        &pending,
                        &mut last_saved,
                    )?;
                }
            }
            times.sectors_ms += waves_started.elapsed().as_millis();
            let frontier_started = std::time::Instant::now();
            // Back-substitute into the requested targets before searching the
            // next frontier. Exact cancellations can remove intermediate RHS
            // integrals; searching those cancelled terms is unnecessary.
            // Validate the full original graph before any zero pruning, so a
            // cancelled or scaleless branch cannot conceal a cycle.
            let mut structural = match frontier_cache.index.as_mut() {
                Some(index) => index.structural_frontier(targets, &context.cancellation)?,
                None => structural_frontier(&result, targets, context)?,
            };
            prune_zero_leaves(
                &mut result,
                &mut frontier_cache,
                &mut structural,
                &zero,
                &mut visited,
                &mut pending,
                context,
            )?;
            context.emit(Progress::Substitution {
                rules: frontier_cache
                    .index
                    .as_ref()
                    .map_or(result.rules.len(), rule_index::RuleIndex::rule_count),
            })?;
            times.frontier_ms += frontier_started.elapsed().as_millis();
            let unsearched = |i: &Integral| {
                <[i16; N]>::try_from(i.0.as_slice()).is_ok_and(|v| !visited.contains(&v))
            };
            let current_count = structural
                .iter()
                .filter(|i| line_count(i) == active_lines && unsearched(i))
                .count();
            let lower_count = structural
                .iter()
                .filter(|i| line_count(i) < active_lines && unsearched(i))
                .count();
            if let Some(ahead) = ahead_generics.as_mut()
                && active_lines > 4
            {
                let entering = structural
                    .iter()
                    .filter(|i| line_count(i) == 4 && unsearched(i))
                    .filter_map(|i| <[i16; N]>::try_from(i.0.as_slice()).ok())
                    .map(|powers| powers.map(|n| n > 0))
                    .filter(|sector| !zero.contains(sector) && !ahead.started(sector))
                    .collect::<BTreeSet<_>>();
                let mut items = Vec::new();
                for sector in entering {
                    if options.bubble_subloops {
                        if let std::collections::btree_map::Entry::Vacant(entry) =
                            patterns.entry(sector)
                        {
                            entry.insert(crate::bubble::Bubble::find(
                                original,
                                &sector,
                                dimension.clone(),
                            )?);
                        }
                        // Its targets may be reduced by the bubble instead.
                        if patterns[&sector].is_some() {
                            continue;
                        }
                    }
                    ensure_solver(
                        &mut solvers,
                        &mut solver_configs,
                        &sources,
                        sector,
                        deltas,
                        &zero,
                        &patterns,
                    )?;
                    let solver = &solvers[&sector];
                    let bank = parametric_banks.entry(sector).or_insert_with(|| {
                        #[cfg(test)]
                        level_hooks::built(&level_hooks::BANKS, &sector);
                        parametric::Bank::new(&sources, solver, memo)
                    });
                    if bank.wants_generic(&sources, solver, options.max_depth) {
                        items.push((sector, solver_configs[&sector].clone()));
                    }
                }
                if !items.is_empty() {
                    let count = ahead.start(&shared, items);
                    context.emit(Progress::Stage {
                        name: format!(
                            "started {count} generic domain searches ahead at {active_lines} lines"
                        ),
                    })?;
                }
            }
            let mut frontier;
            // `max_exact_frontier` bounds exact coefficient expansion. A raw
            // build decides its frontiers from finite-field images instead,
            // whose cost follows the rule graph rather than the frontier, so
            // it prunes every frontier by its support whenever the images
            // exist; zero still disables pruning. The structural frontier it
            // replaces grows with the number of subsectors: D2302's unpruned
            // five-loop frontiers of 1,700 to 30,000 integrals took its main
            // closure to 101,291 rules, against 83,632 when pruned.
            let exact_capped = current_count > options.max_exact_frontier
                || (current_count == 0 && lower_count > options.max_exact_frontier);
            let raw_support = match fiber.as_ref() {
                Some(fiber) if options.max_exact_frontier > 0 => raw_frontier_support(
                    frontier_cache.index.as_mut(),
                    targets,
                    active_lines,
                    fiber,
                    &mut raw_images,
                    context,
                )?,
                _ => None,
            };
            if raw_support.is_none() && current_count > options.max_exact_frontier {
                // Extra searches are safe; unsearched leaves are never returned as
                // masters. Avoid constructing thousands of coefficients of lower
                // integrals that will subsequently be eliminated anyway.
                frontier = structural
                    .into_iter()
                    .filter(|i| line_count(i) <= active_lines)
                    .collect::<BTreeSet<_>>();
            } else if raw_support.is_none() && exact_capped {
                frontier = structural
                    .into_iter()
                    .filter(|i| line_count(i) < active_lines)
                    .collect();
            } else if let Some(support) = raw_support {
                #[cfg(test)]
                if exact_capped {
                    PRUNED_ABOVE_BOUND.set(PRUNED_ABOVE_BOUND.get() + 1);
                }
                // A raw build keeps no coefficients; it needs only their
                // support on its fiber, which finite-field images decide
                // without exact arithmetic. Later exact levels restart from
                // the targets rather than from a cached weighted frontier.
                frontier_cache.targets = None;
                frontier_cache.continue_proof = false;
                frontier = support;
                let unfinished = frontier
                    .iter()
                    .any(|i| line_count(i) == active_lines && unsearched(i));
                let has_lower = structural.iter().any(|i| line_count(i) < active_lines);
                if !unfinished && has_lower {
                    let fiber = fiber.as_ref().expect("raw frontier fiber");
                    frontier = match raw_frontier_support(
                        frontier_cache.index.as_mut(),
                        targets,
                        0,
                        fiber,
                        &mut raw_images,
                        context,
                    )? {
                        Some(support) => {
                            #[cfg(test)]
                            if lower_count > options.max_exact_frontier {
                                PRUNED_ABOVE_BOUND.set(PRUNED_ABOVE_BOUND.get() + 1);
                            }
                            support
                        }
                        None if lower_count > options.max_exact_frontier => structural
                            .into_iter()
                            .filter(|i| line_count(i) < active_lines)
                            .collect(),
                        None => {
                            let roots = targets.iter().cloned().map(Integral).collect::<Vec<_>>();
                            let rules = frontier_cache.materialized(&result);
                            Expander::on_fiber(rules.as_ref().unwrap_or(&result), context, Some(fiber))?
                                .with_substitution(substitution)
                                .expand_frontier(&roots, 0, None, false, |_| false)?
                                .0
                        }
                    };
                }
            } else {
                // Fresh derivative searches can reach a long replay before the
                // periodic save interval. Preserve this exact raw graph once
                // per active level before starting coefficient arithmetic.
                if options.checkpoints.is_some() && saved_before_exact.insert(active_lines) {
                    save_stage(options, &stage_key, &mut result, &visited, &pending)?;
                    last_saved = std::time::Instant::now();
                }
                // A raw build expands exactly only where its finite-field
                // images are unavailable; it holds its rules as maps meanwhile.
                let rules = frontier_cache.materialized(&result);
                let mut expander =
                    Expander::on_fiber(rules.as_ref().unwrap_or(&result), context, fiber.as_ref())?
                        .with_substitution(substitution);
                let roots = targets.iter().cloned().map(Integral).collect::<Vec<_>>();
                let has_lower = structural.iter().any(|i| line_count(i) < active_lines);
                let continue_proof = std::mem::take(&mut frontier_cache.continue_proof);
                let (support, filtered) = if let Some(previous) = &frontier_cache.targets {
                    supported_rows(expander.expand_weighted(previous, active_lines)?)
                } else {
                    expander.expand_frontier(
                        &roots,
                        active_lines,
                        support_budget.as_mut(),
                        continue_proof,
                        |support| !has_lower && support.iter().all(|i| !unsearched(i)),
                    )?
                };
                frontier = support;
                let unfinished = frontier
                    .iter()
                    .any(|i| line_count(i) == active_lines && unsearched(i));
                if !unfinished {
                    // A filtered cache has discarded lower-sector coefficients.
                    // Recover those contributions from the original targets.
                    frontier_cache.targets = None;
                    if lower_count > options.max_exact_frontier {
                        frontier = structural
                            .into_iter()
                            .filter(|i| line_count(i) < active_lines)
                            .collect();
                    } else {
                        let (support, full) = if has_lower {
                            expander.expand_frontier(
                                &roots,
                                0,
                                support_budget.as_mut(),
                                false,
                                |support| support.iter().all(|i| !unsearched(i)),
                            )?
                        } else {
                            (frontier, filtered)
                        };
                        frontier = support;
                        if frontier.iter().all(|i| !unsearched(i)) {
                            completed_expansions = full;
                        }
                    }
                } else {
                    // Preserve searched residuals too: their coefficients are
                    // needed even though they do not drive another search.
                    frontier_cache.remember_frontier(filtered);
                }
            }
            pending = frontier
                .iter()
                .map(|i| {
                    i.0.as_slice()
                        .try_into()
                        .map_err(|_| Error::Reduction("native frontier arity".into()))
                })
                .collect::<Result<BTreeSet<[i16; N]>>>()?;
            pending.retain(|i| !visited.contains(i));
            #[cfg(test)]
            level_hooks::reenter(&mut revisit, active_lines, &mut pending, &mut visited);
            context.emit(Progress::ReductionFrontier {
                searched: visited.len(),
                remaining: pending.len(),
            })?;
            result.residuals = frontier.into_iter().collect();
            if pending.is_empty() {
                save_stage(options, &stage_key, &mut result, &visited, &pending)?;
                last_saved = std::time::Instant::now();
            } else {
                save_if_due(
                    options,
                    &stage_key,
                    &mut result,
                    &visited,
                    &pending,
                    &mut last_saved,
                )?;
            }
        }
        Ok(())
    })();
    if let Err(error) = search {
        if !matches!(&error, Error::Io(_) | Error::Cache(_)) {
            save_stage(options, &stage_key, &mut result, &visited, &pending)?;
        }
        return Err(error);
    }
    context.emit(Progress::Stage {
        name: format!("native search phases: {}", times.summary()),
    })?;
    if let Some(cache) = &family_cache {
        cache.record(times);
    }
    result.residuals.sort();
    result.residuals.dedup();
    match &frontier_cache.index {
        Some(index) => result.residuals.retain(|i| !index.has_rule(i)),
        None => result.residuals.retain(|i| !result.rules.contains_key(i)),
    }
    result.nonzero_conditions.sort();
    result.nonzero_conditions.dedup();
    if let Some((_, graph)) = raw {
        // The raw graph is returned unflattened, assembled from the index.
        // Replays on each fiber check that every surviving leaf is a
        // searched integral.
        drop(completed_expansions);
        let index = frontier_cache
            .index
            .take()
            .ok_or_else(|| Error::Reduction("a raw build indexes its rules".into()))?;
        *graph = Some(RawGraph::from_index(
            index,
            std::mem::take(&mut result.residuals),
            std::mem::take(&mut result.nonzero_conditions),
            visited.into_iter().map(|v| Integral(v.to_vec())).collect(),
        )?);
        return Ok(Reduction::default());
    }
    let mut flattened = BTreeMap::new();
    let mut residuals = BTreeSet::new();
    let roots = targets.iter().cloned().map(Integral).collect::<Vec<_>>();
    let expansions = if let Some(completed) = completed_expansions {
        completed
    } else {
        // A completed checkpoint can skip the search loop entirely. Apply the
        // same certificate-based pruning before its final fresh expansion.
        let mut structural = structural_frontier(&result, targets, context)?;
        prune_zero_leaves(
            &mut result,
            &mut frontier_cache,
            &mut structural,
            &zero,
            &mut visited,
            &mut pending,
            context,
        )?;
        Expander::new(&result, context)?
            .with_substitution(substitution)
            .expand_many(&roots, 0)?
    };
    for (integral, terms) in expansions {
        residuals.extend(terms.keys().cloned());
        if result.rules.contains_key(&integral) {
            flattened.insert(
                integral,
                terms
                    .iter()
                    .map(|(i, c)| (i.clone(), coefficient_atom(c)))
                    .collect(),
            );
        }
    }
    for i in &residuals {
        let powers: [i16; N] =
            i.0.as_slice()
                .try_into()
                .map_err(|_| Error::Reduction("native residual arity".into()))?;
        if !visited.contains(&powers) {
            return Err(Error::IncompleteReduction(
                "native reduction left an unsearched target contribution".into(),
            ));
        }
    }
    if let Some(directory) = &options.checkpoints {
        // The final exact check above authenticates this successful call. The
        // reusable bank stores raw equations; its leaf search history is not
        // reused. Atomic last-writer replacement by another valid subset is
        // safe, even when independent samples or requests share a directory.
        crate::cache::write_native_stage(
            directory,
            &family_key,
            &result,
            &result.rules.keys().cloned().collect::<Vec<_>>(),
            &[],
        )?;
    }
    result.rules = flattened;
    result.residuals = residuals.into_iter().collect();
    for target in targets {
        result.expand(&Integral(target.clone()))?;
    }
    Ok(result)
}
/// The outcome of replaying a raw symbolic graph on one regulator fiber.
pub(crate) enum RawReplay {
    /// Targets flattened onto searched leaves, with the specialized guards.
    Reduced(Reduction),
    /// Leaves reached with a nonzero coefficient on this fiber that no search
    /// has visited, e.g. after a cancellation on the search's own fiber.
    Uncovered(BTreeSet<Integral>),
}

/// The nonconstant numerator and denominator of a guard on a fiber. Both
/// must stay nonzero; a numerator vanishing identically is degenerate.
fn specialize_guard(guard: &Atom, fiber: &EpsilonFiber) -> Result<Vec<Atom>> {
    let mut symbols = BTreeSet::new();
    crate::family::scalar_symbols(guard.as_view(), &mut symbols)?;
    let regulator = Atom::var(fiber.symbol);
    if !symbols.contains(&regulator) {
        if guard.is_zero() {
            return Err(Error::Reduction(format!(
                "{DEGENERATE_FIBER}: a reduction guard is identically zero"
            )));
        }
        return Ok(vec![guard.clone()]);
    }
    let all = symbols
        .iter()
        .map(|a| match a.as_view() {
            AtomView::Var(v) => PolyVariable::Symbol(v.get_symbol()),
            _ => unreachable!(),
        })
        .collect::<Vec<_>>();
    let index = all
        .iter()
        .position(|v| *v == PolyVariable::Symbol(fiber.symbol))
        .expect("regulator symbol");
    let mut reduced = all.clone();
    reduced.remove(index);
    let reduced = Arc::new(reduced);
    let polynomial: RationalPolynomial<IntegerRing, u16> = guard
        .try_to_rational_polynomial(&Q, &Z, Some(Arc::new(all)))
        .map_err(|e| Error::Reduction(e.to_string()))?;
    // A denominator vanishing on the fiber is reported by the specialization.
    let (numerator, denominator) = specialize_fraction(
        &polynomial.numerator,
        &polynomial.denominator,
        index,
        &fiber.value,
        &reduced,
    )?;
    if numerator.is_zero() {
        return Err(Error::Reduction(format!(
            "{DEGENERATE_FIBER}: a reduction guard vanishes identically at {}",
            fiber.value
        )));
    }
    Ok([numerator, denominator]
        .into_iter()
        .filter(|p| !p.is_constant())
        .map(|p| p.to_expression())
        .collect())
}

/// Start of the error a search returns when the RHS closure of its targets
/// (searched and pending integrals) outgrows `max_targets`.
pub(crate) const CLOSURE_LIMIT: &str = "Laporta RHS closure exceeds max_targets";

pub(crate) fn is_closure_limit(error: &Error) -> bool {
    matches!(error, Error::Limit(message) if message.starts_with(CLOSURE_LIMIT))
}

/// The closure-limit error: the cap, how far the search got, where the
/// pending integrals sit (by line count, with their distinct sectors) and
/// the option that raises the cap.
fn closure_limit<const N: usize>(
    cap: usize,
    searched: usize,
    pending: &BTreeSet<[i16; N]>,
) -> Error {
    let mut by_lines = BTreeMap::<usize, (usize, BTreeSet<[bool; N]>)>::new();
    for powers in pending {
        let sector = powers.map(|n| n > 0);
        let lines = sector.iter().filter(|&&active| active).count();
        let (count, sectors) = by_lines.entry(lines).or_default();
        *count += 1;
        sectors.insert(sector);
    }
    let pending_by_lines = by_lines
        .iter()
        .rev()
        .map(|(lines, (count, sectors))| {
            format!("{count} at {lines} lines in {} sectors", sectors.len())
        })
        .collect::<Vec<_>>()
        .join(", ");
    Error::Limit(format!(
        "{CLOSURE_LIMIT}={cap}: {searched} integrals searched and {} pending ({pending_by_lines}); \
         raise max_targets (request option reduction_targets) to search a larger closure",
        pending.len()
    ))
}

fn line_count(integral: &Integral) -> usize {
    integral.0.iter().filter(|&&n| n > 0).count()
}

/// Release the sector solvers and parametric banks above `active_lines`.
///
/// Every round searches the highest pending level, and the rules it admits
/// reach only that level and lower ones: RustRed orders integrals by sector
/// first, symmetry maps preserve the line count, and bubble and provider
/// identities are checked to decrease. A level is therefore complete once the
/// search has descended below it, and its per-sector state is dead weight
/// (most of a large reduction's peak heap). Nothing else reads it: rays and
/// domains shared through the session memo survive, the checkpoint codec
/// stores only rules, visited and pending integrals, and the symmetry bank
/// and bubble patterns are kept. Should a later round re-enter a released
/// level (a restored or externally extended frontier), the entry APIs below
/// rebuild both from the same immutable sources, zero census and options;
/// both are deterministic, so the admitted rules are identical.
fn release_levels_above<const N: usize, S, B>(
    solvers: &mut BTreeMap<[bool; N], S>,
    banks: &mut BTreeMap<[bool; N], B>,
    active_lines: usize,
) {
    let above = |sector: &[bool; N]| sector.iter().filter(|&&v| v).count() > active_lines;
    #[cfg(test)]
    let retain = level_hooks::RETAIN.get();
    #[cfg(not(test))]
    let retain = false;
    if !retain {
        solvers.retain(|sector, _| !above(sector));
        banks.retain(|sector, _| !above(sector));
    }
    #[cfg(test)]
    level_hooks::record(active_lines, solvers.keys(), banks.keys());
}

/// Test controls for the per-level release: keep every level (the reference
/// behaviour), search one integral again once the search has descended below
/// its level (as a restored or externally extended frontier would), and
/// record the retained levels of every round.
#[cfg(test)]
pub(crate) mod level_hooks {
    use std::cell::{Cell, RefCell};
    use std::collections::BTreeSet;

    /// The retained solver and bank levels after one round's release.
    #[derive(Clone, Debug, Default, PartialEq, Eq)]
    pub(crate) struct Round {
        pub active_lines: usize,
        pub solvers: Vec<usize>,
        pub banks: Vec<usize>,
    }

    thread_local! {
        pub(crate) static RETAIN: Cell<bool> = const { Cell::new(false) };
        pub(crate) static REVISIT: RefCell<Option<Vec<i16>>> = const { RefCell::new(None) };
        pub(crate) static TRACE: RefCell<Vec<Round>> = const { RefCell::new(Vec::new()) };
        pub(crate) static REENTERED: Cell<usize> = const { Cell::new(0) };
        pub(crate) static SOLVERS: RefCell<Vec<usize>> = const { RefCell::new(Vec::new()) };
        pub(crate) static BANKS: RefCell<Vec<usize>> = const { RefCell::new(Vec::new()) };
        pub(crate) static BATCHES: RefCell<Vec<Batch>> = const { RefCell::new(Vec::new()) };
    }

    /// A batch of one sector's cases as a level cut it (Review E1 L3): one
    /// the parametric skip screened (`parametric_skips`, with whether it
    /// crosses into the parallel sector search) or one the job loop searches
    /// (`crossed: None`), recorded at their call sites in the level loop.
    #[derive(Clone, Debug, PartialEq, Eq)]
    pub(crate) struct Batch {
        pub sector: Vec<bool>,
        pub cases: Vec<Vec<i16>>,
        pub crossed: Option<bool>,
    }

    pub(super) fn batch<const N: usize>(
        sector: &[bool; N],
        cases: &[rustred::solver::CoordinateCase<N>],
        crossed: Option<bool>,
    ) {
        // In the order cut, not sorted as a batch key.
        let cases = cases
            .iter()
            .map(|case| (0..N).map(|i| case.integral().powers()[i].value()).collect())
            .collect();
        BATCHES.with_borrow_mut(|batches| {
            batches.push(Batch {
                sector: sector.to_vec(),
                cases,
                crossed,
            })
        });
    }

    /// Everything one call recorded.
    #[derive(Debug, Default)]
    pub(crate) struct Observed {
        pub rounds: Vec<Round>,
        pub reentered: usize,
        /// Line counts of the sectors whose solver or bank was constructed.
        pub solvers_built: Vec<usize>,
        pub banks_built: Vec<usize>,
        pub batches: Vec<Batch>,
    }

    pub(super) fn built<const N: usize>(
        table: &'static std::thread::LocalKey<RefCell<Vec<usize>>>,
        sector: &[bool; N],
    ) {
        let lines = sector.iter().filter(|&&v| v).count();
        table.with_borrow_mut(|built| built.push(lines));
    }

    pub(super) fn revisit<const N: usize>() -> Option<[i16; N]> {
        REVISIT.with_borrow(|t| t.as_ref()?.as_slice().try_into().ok())
    }

    /// After a round below the revisited integral's level, search it again.
    pub(super) fn reenter<const N: usize>(
        revisit: &mut Option<[i16; N]>,
        active_lines: usize,
        pending: &mut BTreeSet<[i16; N]>,
        visited: &mut BTreeSet<[i16; N]>,
    ) {
        let lines = |i: &[i16; N]| i.iter().filter(|&&n| n > 0).count();
        let Some(target) = *revisit else {
            return;
        };
        if visited.contains(&target) && active_lines < lines(&target) {
            *revisit = None;
            visited.remove(&target);
            pending.insert(target);
            REENTERED.set(REENTERED.get() + 1);
        }
    }

    pub(super) fn record<'a, const N: usize>(
        active_lines: usize,
        solvers: impl Iterator<Item = &'a [bool; N]>,
        banks: impl Iterator<Item = &'a [bool; N]>,
    ) {
        let levels = |sectors: &mut dyn Iterator<Item = &'a [bool; N]>| {
            sectors
                .map(|s| s.iter().filter(|&&v| v).count())
                .collect::<Vec<_>>()
        };
        let (mut solvers, mut banks) = (solvers, banks);
        let round = Round {
            active_lines,
            solvers: levels(&mut solvers),
            banks: levels(&mut banks),
        };
        TRACE.with_borrow_mut(|trace| trace.push(round));
    }

    /// Run `f` with the given controls on this thread, returning its value
    /// and what the reductions on this thread recorded.
    pub(crate) fn with<T>(
        retain: bool,
        revisit: Option<Vec<i16>>,
        f: impl FnOnce() -> T,
    ) -> (T, Observed) {
        RETAIN.set(retain);
        REVISIT.set(revisit);
        TRACE.with_borrow_mut(Vec::clear);
        SOLVERS.with_borrow_mut(Vec::clear);
        BANKS.with_borrow_mut(Vec::clear);
        BATCHES.with_borrow_mut(Vec::clear);
        REENTERED.set(0);
        let value = f();
        RETAIN.set(false);
        REVISIT.set(None);
        let observed = Observed {
            rounds: TRACE.take(),
            reentered: REENTERED.replace(0),
            solvers_built: SOLVERS.take(),
            banks_built: BANKS.take(),
            batches: BATCHES.take(),
        };
        (value, observed)
    }
}
fn structural_frontier(
    reduction: &Reduction,
    targets: &[Vec<i16>],
    context: &RunContext,
) -> Result<BTreeSet<Integral>> {
    let mut state = ahash::HashMap::default();
    let mut leaves = BTreeSet::new();
    let roots = targets.iter().cloned().map(Integral).collect::<Vec<_>>();
    let mut stack = roots.iter().map(|root| (root, false)).collect::<Vec<_>>();
    while let Some((node, finished)) = stack.pop() {
        context.cancellation.check()?;
        if finished {
            state.insert(node, 2);
            continue;
        }
        match state.get(node) {
            Some(2) => continue,
            Some(1) => {
                return Err(Error::IncompleteReduction("cyclic native reduction".into()));
            }
            _ => {}
        }
        // Validate the complete original DAG even when exact cancellation
        // removed a branch from a cached weighted frontier.
        state.insert(node, 1);
        stack.push((node, true));
        if let Some(terms) = reduction.rules.get(node) {
            let parent_lines = line_count(node);
            for child in terms.keys() {
                if line_count(child) > parent_lines {
                    return Err(Error::Reduction(
                        "native rewrite increases its sector; descending-sector search is invalid"
                            .into(),
                    ));
                }
                stack.push((child, false));
            }
        } else {
            leaves.insert(node.clone());
        }
    }
    Ok(leaves)
}

/// Remove structural leaves with an authenticated zero identity: an Analyzer
/// scaleless certificate or a nonpositive required cut. Family and certificate
/// domain conditions are already retained in the reduction.
/// Call only after validating the complete original dependency graph.
fn prune_zero_leaves<const N: usize>(
    reduction: &mut Reduction,
    cache: &mut FrontierCache,
    frontier: &mut BTreeSet<Integral>,
    zero: &[[bool; N]],
    visited: &mut BTreeSet<[i16; N]>,
    pending: &mut BTreeSet<[i16; N]>,
    context: &RunContext,
) -> Result<()> {
    let zero: ahash::HashSet<[bool; N]> = zero.iter().copied().collect();
    let mut certified = Vec::new();
    for integral in frontier.iter() {
        context.cancellation.check()?;
        let powers: [i16; N] = integral
            .0
            .as_slice()
            .try_into()
            .map_err(|_| Error::Reduction("native zero frontier arity".into()))?;
        if zero.contains(&powers.map(|n| n > 0)) {
            certified.push((integral.clone(), powers));
        }
    }
    for (integral, powers) in certified {
        cache.insert_rules(reduction, [(integral.clone(), BTreeMap::new())]);
        visited.insert(powers);
        pending.remove(&powers);
        frontier.remove(&integral);
    }
    Ok(())
}
use coefficient::{Coefficient, CoefficientField};
use std::sync::Arc;
use symbolica::domains::integer::Integer;
use symbolica::poly::PolyVariable;
use symbolica::poly::polynomial::MultivariatePolynomial;
type Terms = BTreeMap<Integral, Coefficient>;
type Expansions = BTreeMap<Integral, Terms>;
type FrontierExpansion = (BTreeSet<Integral>, Option<Expansions>);

fn supported_rows(rows: Expansions) -> FrontierExpansion {
    let support = rows
        .values()
        .flat_map(|terms| terms.keys())
        .cloned()
        .collect();
    (support, Some(rows))
}

struct ExactPlan {
    order: Vec<Integral>,
    retained: BTreeSet<Integral>,
    terminals: usize,
    direction: Direction,
}

enum ForwardError {
    Exact(Error),
    Budget,
}

impl ForwardError {
    fn budget(_reason: &'static str) -> Self {
        Self::Budget
    }
}

impl From<Error> for ForwardError {
    fn from(error: Error) -> Self {
        Self::Exact(error)
    }
}

/// Exact expansions at one fixed sector threshold. A skipped exact-expansion
/// round may append rules without invalidating these weighted seeds. Replacing
/// an already used identity, however, can change the unresolved leaf basis.
#[derive(Default)]
struct FrontierCache {
    minimum_lines: usize,
    // A support-only proof leaves no weighted rows for the next exact round.
    continue_proof: bool,
    targets: Option<BTreeMap<Integral, Terms>>,
    /// A raw build's rules by integer ids, the only place it holds them;
    /// updated with every rule inserted or replaced here.
    index: Option<rule_index::RuleIndex>,
}
impl FrontierCache {
    fn remember_frontier(&mut self, rows: Option<Expansions>) {
        self.continue_proof = rows.is_none();
        self.targets = rows;
    }

    fn enter_sector(&mut self, minimum_lines: usize) {
        if self.minimum_lines != minimum_lines {
            self.targets = None;
            self.continue_proof = false;
            self.minimum_lines = minimum_lines;
        }
    }
    /// A raw build's rules as ordered maps, with `result`'s residuals and
    /// guards; `None` for a build that holds its rules in `result`.
    fn materialized(&self, result: &Reduction) -> Option<Reduction> {
        let index = self.index.as_ref()?;
        Some(Reduction {
            rules: index.to_rules(),
            residuals: result.residuals.clone(),
            nonzero_conditions: result.nonzero_conditions.clone(),
        })
    }

    /// Add `rules`, replacing an earlier rule of the same integral only if it
    /// differs, which invalidates the cached weighted frontier. A raw build
    /// (with an index) keeps them in the index alone.
    fn insert_rules(
        &mut self,
        reduction: &mut Reduction,
        rules: impl IntoIterator<Item = (Integral, LinearCombination)>,
    ) {
        if let Some(index) = &mut self.index {
            let mut replaced = false;
            for (integral, terms) in rules {
                match index.rule_equals(&integral, &terms) {
                    Some(true) => {}
                    Some(false) => {
                        replaced = true;
                        index.insert(&integral, &terms);
                    }
                    None => index.insert(&integral, &terms),
                }
            }
            if replaced {
                self.targets = None;
            }
            return;
        }
        for (integral, terms) in rules {
            match reduction.rules.entry(integral) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(terms);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    if entry.get() != &terms {
                        self.targets = None;
                        entry.insert(terms);
                    }
                }
            }
        }
    }

    /// Like [`Self::insert_rules`], taking each rule's terms already sorted
    /// and deduplicated in ascending integral order so a raw build moves
    /// newly interned values straight into its index without allocating an
    /// intermediate ordered map.
    fn insert_owned_rules(
        &mut self,
        reduction: &mut Reduction,
        rules: Vec<(Integral, Vec<(Integral, Atom)>)>,
    ) {
        if let Some(index) = &mut self.index {
            let mut replaced = false;
            for (integral, terms) in rules {
                match index.rule_equals_slice(&integral, &terms) {
                    Some(true) => {}
                    Some(false) => {
                        replaced = true;
                        index.insert_owned(integral, terms);
                    }
                    None => index.insert_owned(integral, terms),
                }
            }
            if replaced {
                self.targets = None;
            }
            return;
        }
        for (integral, terms) in rules {
            let terms: LinearCombination = terms.into_iter().collect();
            match reduction.rules.entry(integral) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(terms);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    if entry.get() != &terms {
                        self.targets = None;
                        entry.insert(terms);
                    }
                }
            }
        }
    }
}

#[derive(Default)]
struct CoefficientSum {
    bins: Vec<Option<Coefficient>>,
}
impl CoefficientSum {
    fn push(&mut self, value: Coefficient, field: &CoefficientField) {
        self.push_checked(value, field, &mut None)
            .expect("unbounded sum");
    }
    fn push_checked(
        &mut self,
        mut value: Coefficient,
        field: &CoefficientField,
        proof: &mut Option<&mut ProofBudget>,
    ) -> std::result::Result<(), &'static str> {
        // A binary carry tree adds comparable numbers of contributions. This
        // avoids repeatedly expanding a large running denominator for each
        // small contribution, and keeps only logarithmically many partial sums.
        for bin in &mut self.bins {
            if value.is_zero() {
                return Ok(());
            }
            if let Some(previous) = bin.take() {
                value = add_checked(field, &previous, &value, proof)?;
            } else {
                *bin = Some(value);
                return Ok(());
            }
        }
        if !value.is_zero() {
            self.bins.push(Some(value));
        }
        Ok(())
    }
    fn finish(self, field: &CoefficientField) -> Coefficient {
        self.finish_checked(field, &mut None)
            .expect("unbounded sum")
    }
    fn finish_checked(
        self,
        field: &CoefficientField,
        proof: &mut Option<&mut ProofBudget>,
    ) -> std::result::Result<Coefficient, &'static str> {
        self.bins
            .into_iter()
            .flatten()
            .try_fold(field.zero(), |sum, term| {
                add_checked(field, &sum, &term, proof)
            })
    }
}

fn add_checked(
    field: &CoefficientField,
    a: &Coefficient,
    b: &Coefficient,
    proof: &mut Option<&mut ProofBudget>,
) -> std::result::Result<Coefficient, &'static str> {
    if let Some(proof) = proof
        && !a.is_zero()
        && !b.is_zero()
    {
        proof.check_operation(a.as_rational(), b.as_rational(), true)?;
    }
    Ok(field.add(a, b))
}
/// The same validated topology serves all output rows of a forward expansion.
struct ForwardPlan<'a> {
    order: Vec<(&'a Integral, Option<&'a LinearCombination>)>,
    ranks: ahash::HashMap<&'a Integral, usize>,
}

impl<'a> ForwardPlan<'a> {
    fn new(
        rules: &'a BTreeMap<Integral, LinearCombination>,
        order: &'a [Integral],
        retained: &BTreeSet<Integral>,
        context: &RunContext,
    ) -> Result<Self> {
        let mut plan = Self {
            order: Vec::with_capacity(retained.len()),
            ranks: ahash::HashMap::with_capacity_and_hasher(retained.len(), Default::default()),
        };
        for node in order {
            context.cancellation.check()?;
            if retained.contains(node) {
                plan.ranks.insert(node, plan.order.len());
                plan.order.push((node, rules.get(node)));
            }
        }
        Ok(plan)
    }
}

#[cfg(test)]
thread_local! {
    /// Test-only switch deciding every raw frontier by exact expansion.
    pub(crate) static EXACT_RAW_SUPPORT: std::cell::Cell<bool> =
        const { std::cell::Cell::new(false) };
    /// Test-only count of raw frontiers above `max_exact_frontier` that were
    /// pruned by their support.
    pub(crate) static PRUNED_ABOVE_BOUND: std::cell::Cell<usize> =
        const { std::cell::Cell::new(0) };
}

/// The frontier support of a raw build's `targets` over terminal integrals
/// with at least `minimum_lines` lines on its regulator fiber, decided by
/// finite-field images ([`raw_support`]) over the build's rule `index`, or
/// `None` where the images are unavailable and the exact expansion decides.
fn raw_frontier_support(
    index: Option<&mut rule_index::RuleIndex>,
    targets: &[Vec<i16>],
    minimum_lines: usize,
    fiber: &EpsilonFiber,
    images: &mut raw_support::Images,
    context: &RunContext,
) -> Result<Option<BTreeSet<Integral>>> {
    #[cfg(test)]
    if EXACT_RAW_SUPPORT.get() {
        return Ok(None);
    }
    let index = index.ok_or_else(|| Error::Reduction("a raw build indexes its rules".into()))?;
    let started = std::time::Instant::now();
    let roots = targets.iter().cloned().map(Integral).collect::<Vec<_>>();
    let (retained, support) = raw_support::frontier_support(
        index,
        &roots,
        minimum_lines,
        (fiber.symbol, &fiber.value),
        images,
        &context.cancellation,
    )?;
    context.emit(Progress::Stage {
        name: format!(
            "raw frontier support: minimum_lines {minimum_lines}, retained {retained}, {} in {} ms",
            match &support {
                Ok(support) => format!("support {}", support.len()),
                Err(skip) => format!("exact ({skip:?})"),
            },
            started.elapsed().as_millis()
        ),
    })?;
    Ok(support.ok())
}

/// The integrals reachable from `integrals` through `rules`, children before
/// parents, and those on a dependency path to a terminal integral with at
/// least `minimum_lines` lines.
fn dependency_plan(
    rules: &BTreeMap<Integral, LinearCombination>,
    integrals: &[Integral],
    minimum_lines: usize,
    context: &RunContext,
) -> Result<(Vec<Integral>, BTreeSet<Integral>)> {
    // Accumulate coefficients in dependency order. Expanding every child
    // into its own complete residual map stores a quadratic number of
    // large rational functions on realistic Laporta DAGs. Forward
    // substitution needs only one coefficient per live integral.
    let mut state = BTreeMap::<Integral, u8>::new();
    let mut stack = integrals
        .iter()
        .cloned()
        .map(|i| (i, false))
        .collect::<Vec<_>>();
    let mut order = Vec::new();
    while let Some((node, finish)) = stack.pop() {
        context.cancellation.check()?;
        if finish {
            state.insert(node.clone(), 2);
            order.push(node);
            continue;
        }
        match state.get(&node) {
            Some(2) => continue,
            Some(1) => {
                return Err(Error::IncompleteReduction("cyclic native reduction".into()));
            }
            _ => {}
        }
        state.insert(node.clone(), 1);
        stack.push((node.clone(), true));
        if let Some(terms) = rules.get(&node) {
            stack.extend(terms.keys().cloned().map(|child| (child, false)));
        }
    }
    // Retain exactly the dependency paths reaching requested terminal
    // sectors. This graph test is valid even for a caller's nontriangular
    // DAG; it does not assume that every rewrite lowers the sector.
    let mut retained = BTreeSet::new();
    for node in &order {
        let keep = if let Some(terms) = rules.get(node) {
            terms.keys().any(|child| retained.contains(child))
        } else {
            node.0.iter().filter(|&&n| n > 0).count() >= minimum_lines
        };
        if keep {
            retained.insert(node.clone());
        }
    }
    Ok((order, retained))
}

struct Expander<'a> {
    reduction: &'a Reduction,
    context: &'a RunContext,
    // Arithmetic variables. On a regulator fiber they exclude the regulator.
    variables: Arc<Vec<PolyVariable>>,
    // Variables of the stored coefficients, including a fiber's regulator.
    conversion: Arc<Vec<PolyVariable>>,
    // Position of the regulator in `conversion` and its exact fiber value.
    fiber: Option<(usize, Rational)>,
    field: CoefficientField,
    coefficients: ahash::HashMap<Atom, Arc<Coefficient>>,
    substitution: ExactSubstitution,
}
impl<'a> Expander<'a> {
    fn new(reduction: &'a Reduction, context: &'a RunContext) -> Result<Self> {
        Self::on_fiber(reduction, context, None)
    }

    /// Expand rules whose coefficients may depend on a symbolic regulator on
    /// one exact fiber of it. Every distinct stored coefficient is converted
    /// once, specialized exactly as a fraction of integer polynomials and
    /// only then combined, so no arithmetic involves the regulator. A
    /// denominator vanishing identically on the fiber is a degenerate-fiber
    /// error, never a division by zero.
    fn on_fiber(
        reduction: &'a Reduction,
        context: &'a RunContext,
        fiber: Option<&EpsilonFiber>,
    ) -> Result<Self> {
        let mut symbols = BTreeSet::new();
        for coefficient in reduction.rules.values().flat_map(|r| r.values()) {
            crate::family::scalar_symbols(coefficient.as_view(), &mut symbols)?;
        }
        let all = symbols
            .into_iter()
            .map(|a| match a.as_view() {
                AtomView::Var(v) => PolyVariable::Symbol(v.get_symbol()),
                _ => unreachable!(),
            })
            .collect::<Vec<_>>();
        let position = fiber.and_then(|fiber| {
            all.iter()
                .position(|v| *v == PolyVariable::Symbol(fiber.symbol))
                .map(|index| (index, fiber.value.clone()))
        });
        let conversion = Arc::new(all);
        let variables = if let Some((index, _)) = &position {
            let mut reduced = conversion.as_ref().clone();
            reduced.remove(*index);
            Arc::new(reduced)
        } else {
            conversion.clone()
        };
        Ok(Self {
            reduction,
            context,
            field: CoefficientField::new(variables.clone()),
            variables,
            conversion,
            fiber: position,
            coefficients: Default::default(),
            substitution: ExactSubstitution::TerminalLimit(
                crate::reduction::DEFAULT_BACKWARD_FRONTIER,
            ),
        })
    }
    fn with_substitution(mut self, substitution: ExactSubstitution) -> Self {
        self.substitution = substitution;
        self
    }
    /// An expander of the same rules and fiber for a helper thread, with its
    /// own conversion cache and variable maps: its coefficients and products
    /// share no polynomial context, and so no reference count, with this
    /// expander's. It computes the same coefficients.
    fn detached(&self) -> Self {
        let conversion = Arc::new(self.conversion.as_ref().clone());
        let variables = if self.fiber.is_some() {
            Arc::new(self.variables.as_ref().clone())
        } else {
            conversion.clone()
        };
        Self {
            reduction: self.reduction,
            context: self.context,
            field: CoefficientField::new(variables.clone()),
            variables,
            conversion,
            fiber: self.fiber.clone(),
            coefficients: Default::default(),
            substitution: self.substitution,
        }
    }
    #[cfg(test)]
    fn with_max_backward_frontier(self, maximum: usize) -> Self {
        self.with_substitution(ExactSubstitution::TerminalLimit(maximum))
    }
    fn substitution_direction(
        &self,
        roots: &[Integral],
        order: &[Integral],
        retained: &BTreeSet<Integral>,
        terminals: usize,
        weighted: Option<&BTreeMap<Integral, Terms>>,
    ) -> Result<Direction> {
        match self.substitution {
            ExactSubstitution::TerminalLimit(maximum) => Ok(if terminals <= maximum {
                Direction::Backward
            } else {
                Direction::Forward(ForwardReason::TerminalLimit)
            }),
            ExactSubstitution::Adaptive => AdaptivePlan {
                rules: &self.reduction.rules,
                roots,
                order,
                retained,
                terminals,
                weighted,
                cancellation: &self.context.cancellation,
            }
            .direction(),
        }
    }
    fn coefficient(&mut self, a: &Atom) -> Result<Arc<Coefficient>> {
        cached_coefficient(
            &mut self.coefficients,
            &self.conversion,
            &self.variables,
            self.fiber.as_ref(),
            a,
        )
    }
    #[cfg(test)]
    fn expand(&mut self, integral: &Integral) -> Result<Terms> {
        self.expand_filtered(integral, 0)
    }
    #[cfg(test)]
    fn expand_filtered(&mut self, integral: &Integral, minimum_lines: usize) -> Result<Terms> {
        Ok(self
            .expand_many(std::slice::from_ref(integral), minimum_lines)?
            .remove(integral)
            .unwrap_or_default())
    }
    fn expand_many(&mut self, integrals: &[Integral], minimum_lines: usize) -> Result<Expansions> {
        let plan = self.fresh_plan(integrals, minimum_lines)?;
        self.expand_plan(integrals, plan)
    }

    fn fresh_plan(&self, integrals: &[Integral], minimum_lines: usize) -> Result<ExactPlan> {
        let (order, retained) = self.plan(integrals, minimum_lines)?;
        let terminals = retained
            .iter()
            .filter(|node| !self.reduction.rules.contains_key(*node))
            .count();
        let direction =
            self.substitution_direction(integrals, &order, &retained, terminals, None)?;
        self.emit_plan(
            integrals,
            retained.len(),
            terminals,
            minimum_lines,
            direction,
        )?;
        Ok(ExactPlan {
            order,
            retained,
            terminals,
            direction,
        })
    }

    fn emit_plan(
        &self,
        integrals: &[Integral],
        retained_nodes: usize,
        terminals: usize,
        minimum_lines: usize,
        direction: Direction,
    ) -> Result<()> {
        self.context.emit(Progress::SubstitutionPlan {
            roots: integrals.len(),
            retained_nodes,
            terminals,
            minimum_lines,
            backward: direction.is_backward(),
            weighted: false,
        })
    }

    fn expand_plan(&mut self, integrals: &[Integral], plan: ExactPlan) -> Result<Expansions> {
        let ExactPlan {
            order,
            retained,
            direction,
            ..
        } = plan;
        self.expand_fresh_rows(integrals, &order, &retained, direction)
    }

    fn expand_fresh_rows(
        &mut self,
        integrals: &[Integral],
        order: &[Integral],
        retained: &BTreeSet<Integral>,
        direction: Direction,
    ) -> Result<Expansions> {
        if direction.is_backward() {
            return self.expand_backward(integrals, order, retained);
        }
        if integrals.len() < 2 {
            return integrals
                .iter()
                .map(|integral| {
                    let seed = BTreeMap::from([(integral.clone(), self.field.one())]);
                    Ok((
                        integral.clone(),
                        self.expand_forward(&seed, order, retained)?,
                    ))
                })
                .collect();
        }
        let plan = ForwardPlan::new(&self.reduction.rules, order, retained, self.context)?;
        let dags = self.context.symbolic_dags();
        let workers = dags
            .as_ref()
            .map_or_else(parallel::Workers::default, |dags| {
                parallel::Workers::new(Some(dags.board()), dags.helpers())
            });
        if !workers.parallel() {
            return integrals
                .iter()
                .map(|integral| {
                    let seed = BTreeMap::from([(integral.clone(), self.field.one())]);
                    Ok((integral.clone(), self.expand_forward_row(&seed, &plan)?))
                })
                .collect();
        }
        // The rows are independent, so they are shared with the fit's
        // otherwise idle threads like a build's leaf searches. First every
        // coefficient the rows can use is converted once, in chunks shared
        // the same way (a helper converts with its own detached expander).
        let mut seen = ahash::HashSet::default();
        let mut missing = Vec::new();
        for (_, terms) in &plan.order {
            for (child, coefficient) in terms.iter().flat_map(|terms| terms.iter()) {
                if plan.ranks.contains_key(child)
                    && !self.coefficients.contains_key(coefficient)
                    && seen.insert(coefficient)
                {
                    missing.push(coefficient);
                }
            }
        }
        drop(seen);
        let chunks = missing.chunks(256).collect::<Vec<_>>();
        let template = self.detached();
        let converted = workers.map_with(
            &chunks,
            self,
            || template.detached(),
            |expander, chunk| {
                chunk
                    .iter()
                    .map(|&a| Ok((a.clone(), expander.coefficient(a)?)))
                    .collect::<Result<Vec<_>>>()
            },
        );
        drop(template);
        for chunk in converted {
            for (a, c) in chunk? {
                self.coefficients.entry(a).or_insert(c);
            }
        }
        // Then the rows read the converted coefficients without cloning
        // them, each helper with its own field, so no reference count is
        // shared. The rows are identical to a serial expansion.
        let cache = &self.coefficients;
        let context = self.context;
        let variables = self.variables.clone();
        let mut field = CoefficientField::new(variables.clone());
        let rows = workers.map_with(
            integrals,
            &mut field,
            || CoefficientField::new(Arc::new(variables.as_ref().clone())),
            |field, integral| {
                let seed = BTreeMap::from([(integral.clone(), field.one())]);
                let row = forward_row(field, context, &seed, &plan, |a| {
                    cache.get(a).map(Arc::as_ref).ok_or_else(|| {
                        Error::Reduction("unconverted native forward coefficient".into())
                    })
                })?;
                Ok((integral.clone(), row))
            },
        );
        rows.into_iter().collect()
    }

    fn expand_frontier(
        &mut self,
        roots: &[Integral],
        minimum_lines: usize,
        budget: Option<&mut ProbeBudget>,
        continue_proof: bool,
        needs_rows: impl FnOnce(&BTreeSet<Integral>) -> bool,
    ) -> Result<FrontierExpansion> {
        let plan = self.fresh_plan(roots, minimum_lines)?;
        if let Some(budget) = budget
            && (continue_proof
                || matches!(
                    plan.direction,
                    Direction::Forward(ForwardReason::LiveEntries(_))
                ))
            && let Some(certified) =
                self.certify_frontier(roots, minimum_lines, &plan, budget, needs_rows)?
        {
            return Ok(certified);
        }
        self.expand_plan(roots, plan).map(supported_rows)
    }

    fn certify_frontier(
        &mut self,
        roots: &[Integral],
        minimum_lines: usize,
        plan: &ExactPlan,
        budget: &mut ProbeBudget,
        needs_rows: impl FnOnce(&BTreeSet<Integral>) -> bool,
    ) -> Result<Option<FrontierExpansion>> {
        let reduction = self.reduction;
        let cancellation = &self.context.cancellation;
        let pinned =
            self.fiber
                .as_ref()
                .and_then(|(index, value)| match &self.conversion[*index] {
                    PolyVariable::Symbol(symbol) => Some((*symbol, value)),
                    _ => None,
                });
        let Some(witness) = Witness::probe(
            &reduction.rules,
            &reduction.nonzero_conditions,
            roots,
            &plan.order,
            &plan.retained,
            pinned,
            budget,
            cancellation,
        )?
        else {
            return Ok(None);
        };
        let mut support = witness.support();
        let Some(proof) = witness.proof_cone(self.variables.len(), budget, cancellation)? else {
            return Ok(None);
        };
        // The optional proof owns its conversion cache. Declining it releases
        // the exact coefficients before the ordinary traversal starts.
        if !self.prove_frontier(roots, &proof, budget.proof(), &mut support)? {
            return Ok(None);
        }
        drop(proof);
        cancellation.check()?;
        if !needs_rows(&support) {
            return Ok(Some((support, None)));
        }

        let projected = if plan.terminals - support.len() >= plan.terminals.div_ceil(8) {
            witness.output_cone(&support, budget, cancellation)?
        } else {
            None
        };
        drop(witness);
        let rows = if let Some(cone) = projected {
            let direction = self.substitution_direction(
                roots,
                &cone.order,
                &cone.retained,
                support.len(),
                None,
            )?;
            self.emit_plan(
                roots,
                cone.retained.len(),
                support.len(),
                minimum_lines,
                direction,
            )?;
            self.expand_fresh_rows(roots, &cone.order, &cone.retained, direction)?
        } else {
            self.expand_fresh_rows(roots, &plan.order, &plan.retained, plan.direction)?
        };
        let (actual, rows) = supported_rows(rows);
        if actual != support {
            return Err(Error::IncompleteReduction(
                "certified native support differs from the exact rows".into(),
            ));
        }
        Ok(Some((support, rows)))
    }

    fn prove_frontier(
        &self,
        roots: &[Integral],
        cone: &support_probe::Projection,
        budget: &mut ProofBudget,
        support: &mut BTreeSet<Integral>,
    ) -> Result<bool> {
        if cone.order.is_empty() {
            return Ok(true);
        }
        let mut proof_expander = Self {
            reduction: self.reduction,
            context: self.context,
            variables: self.variables.clone(),
            conversion: self.conversion.clone(),
            fiber: self.fiber.clone(),
            field: CoefficientField::new(self.variables.clone()),
            coefficients: Default::default(),
            substitution: self.substitution,
        };
        for root in roots {
            self.context.cancellation.check()?;
            if cone.retained.contains(root) {
                let seed = BTreeMap::from([(root.clone(), self.field.one())]);
                match proof_expander.expand_forward_checked(
                    &seed,
                    &cone.order,
                    &cone.retained,
                    Some(&mut *budget),
                ) {
                    Ok(row) => support.extend(row.into_keys()),
                    Err(ForwardError::Exact(error)) => return Err(error),
                    Err(ForwardError::Budget) => return Ok(false),
                }
            }
        }
        Ok(true)
    }
    fn plan(
        &self,
        integrals: &[Integral],
        minimum_lines: usize,
    ) -> Result<(Vec<Integral>, BTreeSet<Integral>)> {
        dependency_plan(
            &self.reduction.rules,
            integrals,
            minimum_lines,
            self.context,
        )
    }

    /// Apply newly available identities to an exact weighted frontier. Native
    /// structural validation guarantees that a discarded lower sector cannot
    /// feed back into the selected sectors. Callers reset seeds when the sector
    /// threshold changes or an existing identity is replaced.
    fn expand_weighted(
        &mut self,
        inputs: &BTreeMap<Integral, Terms>,
        minimum_lines: usize,
    ) -> Result<BTreeMap<Integral, Terms>> {
        let roots = inputs
            .values()
            .flat_map(|terms| terms.keys().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let (order, retained) = self.plan(&roots, minimum_lines)?;
        let terminals = retained
            .iter()
            .filter(|node| !self.reduction.rules.contains_key(*node))
            .count();
        let backward = self
            .substitution_direction(&roots, &order, &retained, terminals, Some(inputs))?
            .is_backward();
        self.context.emit(Progress::SubstitutionPlan {
            roots: roots.len(),
            retained_nodes: retained.len(),
            terminals,
            minimum_lines,
            backward,
            weighted: true,
        })?;
        if !backward {
            let forward = (inputs.len() > 1)
                .then(|| ForwardPlan::new(&self.reduction.rules, &order, &retained, self.context))
                .transpose()?;
            return inputs
                .iter()
                .map(|(target, seeds)| {
                    let terms = match &forward {
                        Some(plan) => self.expand_forward_row(seeds, plan)?,
                        None => self.expand_forward(seeds, &order, &retained)?,
                    };
                    Ok((target.clone(), terms))
                })
                .collect();
        }
        let expanded = self.expand_backward(&roots, &order, &retained)?;
        inputs
            .iter()
            .map(|(target, seeds)| {
                let mut sums = BTreeMap::<Integral, CoefficientSum>::new();
                for (seed, coefficient) in seeds {
                    self.context.cancellation.check()?;
                    for (terminal, value) in &expanded[seed] {
                        // Public field arithmetic unifies variable maps if a
                        // later rule introduces a previously absent parameter.
                        let product = self.field.mul(coefficient, value);
                        if !product.is_zero() {
                            sums.entry(terminal.clone())
                                .or_default()
                                .push(product, &self.field);
                        }
                    }
                }
                Ok((
                    target.clone(),
                    sums.into_iter()
                        .filter_map(|(terminal, sum)| {
                            let value = sum.finish(&self.field);
                            (!value.is_zero()).then_some((terminal, value))
                        })
                        .collect(),
                ))
            })
            .collect()
    }
    fn expand_backward(
        &mut self,
        integrals: &[Integral],
        order: &[Integral],
        retained: &BTreeSet<Integral>,
    ) -> Result<BTreeMap<Integral, Terms>> {
        // With a small terminal basis, reducing each identity before using it
        // in its parents cancels apparent poles locally. Release a child's
        // expansion after its last parent, bounding the live dependency maps.
        let mut uses = ahash::HashMap::<&Integral, usize>::default();
        for integral in integrals {
            // A target can also be a dependency of another target. Preserve
            // its expansion until all requested outputs have been collected.
            *uses.entry(integral).or_default() += 1;
        }
        for node in order.iter().filter(|node| retained.contains(*node)) {
            if let Some(terms) = self.reduction.rules.get(node) {
                for child in terms.keys().filter(|child| retained.contains(*child)) {
                    *uses.entry(child).or_default() += 1;
                }
            }
        }
        let mut expanded = ahash::HashMap::<Integral, Terms>::default();
        for node in order.iter().filter(|node| retained.contains(*node)) {
            self.context.cancellation.check()?;
            let value = if let Some(terms) = self.reduction.rules.get(node) {
                let mut sums = BTreeMap::<Integral, CoefficientSum>::new();
                for (child, coefficient) in terms {
                    if !retained.contains(child) {
                        continue;
                    }
                    let coefficient = self.coefficient(coefficient)?;
                    for (terminal, value) in &expanded[child] {
                        let product = self.field.mul(coefficient.as_ref(), value);
                        if !product.is_zero() {
                            sums.entry(terminal.clone())
                                .or_default()
                                .push(product, &self.field);
                        }
                    }
                    let remaining = uses.get_mut(child).expect("retained dependency use");
                    *remaining -= 1;
                    if *remaining == 0 {
                        expanded.remove(child);
                    }
                }
                sums.into_iter()
                    .filter_map(|(terminal, sum)| {
                        let value = sum.finish(&self.field);
                        (!value.is_zero()).then_some((terminal, value))
                    })
                    .collect()
            } else {
                BTreeMap::from([(node.clone(), self.field.one())])
            };
            expanded.insert(node.clone(), value);
        }
        Ok(integrals
            .iter()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .map(|integral| {
                (
                    integral.clone(),
                    expanded.remove(integral).unwrap_or_default(),
                )
            })
            .collect())
    }
    fn expand_forward(
        &mut self,
        seeds: &Terms,
        order: &[Integral],
        retained: &BTreeSet<Integral>,
    ) -> Result<Terms> {
        match self.expand_forward_checked(seeds, order, retained, None) {
            Ok(terms) => Ok(terms),
            Err(ForwardError::Exact(error)) => Err(error),
            Err(ForwardError::Budget) => unreachable!("unbounded substitution"),
        }
    }

    fn expand_forward_row(&mut self, seeds: &Terms, plan: &ForwardPlan<'_>) -> Result<Terms> {
        let Self {
            field,
            context,
            coefficients,
            conversion,
            variables,
            fiber,
            ..
        } = self;
        forward_row(field, context, seeds, plan, |a| {
            cached_coefficient(coefficients, conversion, variables, fiber.as_ref(), a)
        })
    }

    fn expand_forward_checked(
        &mut self,
        seeds: &Terms,
        order: &[Integral],
        retained: &BTreeSet<Integral>,
        mut proof: Option<&mut ProofBudget>,
    ) -> std::result::Result<Terms, ForwardError> {
        let mut out = BTreeMap::<Integral, CoefficientSum>::new();
        for (integral, coefficient) in seeds {
            if retained.contains(integral) {
                out.entry(integral.clone())
                    .or_default()
                    .push_checked(coefficient.clone(), &self.field, &mut proof)
                    .map_err(ForwardError::budget)?;
            }
        }
        for node in order.iter().rev() {
            self.context.cancellation.check()?;
            let Some(terms) = self.reduction.rules.get(node) else {
                continue;
            };
            let Some(value) = out.remove(node) else {
                continue;
            };
            let value = value
                .finish_checked(&self.field, &mut proof)
                .map_err(ForwardError::budget)?;
            if value.is_zero() {
                continue;
            }
            for (index, (child, coefficient)) in terms.iter().enumerate() {
                if proof.is_some() && index & 255 == 255 {
                    self.context.cancellation.check()?;
                }
                if !retained.contains(child) {
                    continue;
                }
                let coefficient = self.coefficient(coefficient)?;
                if let Some(proof) = &mut proof {
                    proof
                        .check_operation(value.as_rational(), coefficient.as_rational(), false)
                        .map_err(ForwardError::budget)?;
                }
                let product = self.field.mul(&value, coefficient.as_ref());
                if !product.is_zero() {
                    out.entry(child.clone())
                        .or_default()
                        .push_checked(product, &self.field, &mut proof)
                        .map_err(ForwardError::budget)?;
                }
            }
        }
        let mut row = BTreeMap::new();
        for (integral, terms) in out {
            if proof.is_some() {
                self.context.cancellation.check()?;
            }
            let coefficient = terms
                .finish_checked(&self.field, &mut proof)
                .map_err(ForwardError::budget)?;
            if !coefficient.is_zero() {
                row.insert(integral, coefficient);
            }
        }
        Ok(row)
    }
}
/// Expand one weighted row through `plan`, visiting pending rows in reverse
/// topological order. `convert` gives a stored coefficient converted.
fn forward_row<C: std::ops::Deref<Target = Coefficient>>(
    field: &CoefficientField,
    context: &RunContext,
    seeds: &Terms,
    plan: &ForwardPlan<'_>,
    mut convert: impl FnMut(&Atom) -> Result<C>,
) -> Result<Terms> {
    context.cancellation.check()?;
    let mut pending = BTreeMap::<usize, CoefficientSum>::new();
    for (integral, coefficient) in seeds {
        if let Some(&rank) = plan.ranks.get(integral) {
            pending
                .entry(rank)
                .or_default()
                .push(coefficient.clone(), field);
        }
    }

    let mut terminals = BTreeMap::<&Integral, CoefficientSum>::new();
    // Visiting pending rows in reverse topological order preserves the
    // contribution order from the full scan. Every parent is processed
    // before its child, including when both are weighted seeds.
    while let Some((rank, sum)) = pending.pop_last() {
        context.cancellation.check()?;
        let (node, terms) = plan.order[rank];
        let Some(terms) = terms else {
            terminals.insert(node, sum);
            continue;
        };
        let value = sum.finish(field);
        if value.is_zero() {
            continue;
        }
        for (index, (child, coefficient)) in terms.iter().enumerate() {
            if index & 255 == 255 {
                context.cancellation.check()?;
            }
            let Some(&child_rank) = plan.ranks.get(child) else {
                continue;
            };
            let coefficient = convert(coefficient)?;
            let product = field.mul(&value, &coefficient);
            if !product.is_zero() {
                pending.entry(child_rank).or_default().push(product, field);
            }
        }
    }

    let mut row = BTreeMap::new();
    for (terminal, sum) in terminals {
        context.cancellation.check()?;
        let coefficient = sum.finish(field);
        if !coefficient.is_zero() {
            row.insert(terminal.clone(), coefficient);
        }
    }
    Ok(row)
}

/// The stored coefficient `a` converted, specialized on `fiber`, from or
/// into `cache`.
fn cached_coefficient(
    cache: &mut ahash::HashMap<Atom, Arc<Coefficient>>,
    conversion: &Arc<Vec<PolyVariable>>,
    variables: &Arc<Vec<PolyVariable>>,
    fiber: Option<&(usize, Rational)>,
    a: &Atom,
) -> Result<Arc<Coefficient>> {
    if let Some(c) = cache.get(a) {
        return Ok(c.clone());
    }
    let polynomial: RationalPolynomial<IntegerRing, u16> = a
        .try_to_rational_polynomial(&Q, &Z, Some(conversion.clone()))
        .map_err(|e| Error::Reduction(e.to_string()))?;
    let c = Arc::new(if let Some((index, value)) = fiber {
        let (numerator, denominator) = specialize_fraction(
            &polynomial.numerator,
            &polynomial.denominator,
            *index,
            value,
            variables,
        )?;
        Coefficient::from_num_den(numerator, denominator)
    } else {
        Coefficient::from_num_den(polynomial.numerator, polynomial.denominator)
    });
    cache.insert(a.clone(), c.clone());
    Ok(c)
}

/// An exact rational fiber of a symbolic regulator.
#[derive(Clone, Debug)]
pub(crate) struct EpsilonFiber {
    pub(crate) symbol: Symbol,
    pub(crate) value: Rational,
}

/// Prefix of the error raised when a stored denominator or guard vanishes
/// identically on a regulator fiber. Callers fall back to a fresh search.
pub(crate) const DEGENERATE_FIBER: &str = "degenerate regulator fiber";

pub(crate) fn is_degenerate_fiber(error: &Error) -> bool {
    matches!(error, Error::Reduction(message) if message.starts_with(DEGENERATE_FIBER))
}

/// `numerator / denominator` at `x_index = value`, as integer polynomials in
/// the remaining `variables`. Both are multiplied by the same power of the
/// value's denominator, so the quotient is exact. A denominator that vanishes
/// identically on the fiber is reported, never divided by.
pub(crate) fn specialize_fraction(
    numerator: &MultivariatePolynomial<IntegerRing, u16>,
    denominator: &MultivariatePolynomial<IntegerRing, u16>,
    index: usize,
    value: &Rational,
    variables: &Arc<Vec<PolyVariable>>,
) -> Result<(
    MultivariatePolynomial<IntegerRing, u16>,
    MultivariatePolynomial<IntegerRing, u16>,
)> {
    let degree = numerator.degree(index).max(denominator.degree(index)) as u64;
    let p = value.numerator();
    let q = value.denominator();
    let scales = (0..=degree)
        .map(|k| &Z.pow(&p, k) * &Z.pow(&q, degree - k))
        .collect::<Vec<Integer>>();
    let homogenize = |polynomial: &MultivariatePolynomial<IntegerRing, u16>| {
        let mut sum = polynomial.zero();
        for (part, power) in polynomial.to_univariate_polynomial_list(index) {
            sum = sum + part.mul_coeff(scales[power as usize].clone());
        }
        // The regulator column is now zero in every term, so dropping it
        // preserves the lexicographic order of the remaining exponents.
        let mut out = MultivariatePolynomial::new(&Z, Some(sum.nterms()), variables.clone());
        let mut exponents = Vec::with_capacity(variables.len());
        for (coefficient, term) in sum.coefficients.iter().zip(sum.exponents_iter()) {
            exponents.clear();
            exponents.extend(
                term.iter()
                    .enumerate()
                    .filter(|(i, _)| *i != index)
                    .map(|(_, e)| *e),
            );
            out.append_monomial(coefficient.clone(), &exponents);
        }
        out
    };
    let denominator = homogenize(denominator);
    if denominator.is_zero() {
        return Err(Error::Reduction(format!(
            "{DEGENERATE_FIBER}: a coefficient denominator vanishes identically at {value}"
        )));
    }
    Ok((homogenize(numerator), denominator))
}

fn coefficient_atom(c: &Coefficient) -> Atom {
    rational_atom(c.as_rational())
}

fn rational_atom(
    c: &symbolica::domains::factorized_rational_polynomial::FactorizedRationalPolynomial<
        IntegerRing,
        u16,
    >,
) -> Atom {
    let mut a = c.numerator.to_expression() * Atom::num(c.numer_coeff.clone())
        / Atom::num(c.denom_coeff.clone());
    for (denominator, power) in &c.denominators {
        a *= denominator.to_expression().pow(-(*power as i64));
    }
    a
}

#[cfg(test)]
mod level_tests;
#[cfg(test)]
mod session_tests;
#[cfg(test)]
mod tests {
    use super::*;

    /// A raw build's frontier cache keeps its rules in the index alone, and
    /// holds there what a cache without index holds in the rule map: the same
    /// rules after inserts, identical repeats and replacements, with the
    /// weighted frontier dropped exactly when a rule is replaced by a
    /// different one.
    #[test]
    fn an_indexed_cache_holds_the_rules_a_map_holds() {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move |bound: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % bound as u64) as usize
        };
        let pool = ["1", "-3", "native_cache_x", "1/(native_cache_x - 2)"]
            .map(|text| Atom::parse(text, "native_cache", Default::default()).unwrap());
        let nodes = (0..12)
            .map(|k| Integral(vec![k / 4, k % 4, 1]))
            .collect::<Vec<_>>();
        let (mut dropped, mut kept) = (0, 0);
        for _ in 0..100 {
            let mut maps = (FrontierCache::default(), Reduction::default());
            let mut indexed = (
                FrontierCache {
                    index: Some(rule_index::RuleIndex::new(&BTreeMap::new())),
                    ..Default::default()
                },
                Reduction::default(),
            );
            for _ in 0..20 {
                let batch = (0..1 + next(3))
                    .map(|_| {
                        let terms = (0..next(3))
                            .map(|_| (nodes[next(12)].clone(), pool[next(4)].clone()))
                            .collect::<LinearCombination>();
                        (nodes[next(6)].clone(), terms)
                    })
                    .collect::<Vec<_>>();
                for (cache, reduction) in [&mut maps, &mut indexed] {
                    cache.targets = Some(BTreeMap::new());
                    cache.insert_rules(reduction, batch.clone());
                }
                assert_eq!(maps.0.targets.is_some(), indexed.0.targets.is_some());
                if maps.0.targets.is_some() {
                    kept += 1;
                } else {
                    dropped += 1;
                }
                let index = indexed.0.index.as_ref().unwrap();
                assert!(indexed.1.rules.is_empty());
                assert_eq!(index.to_rules(), maps.1.rules);
                assert_eq!(index.rule_count(), maps.1.rules.len());
                for node in &nodes {
                    assert_eq!(index.has_rule(node), maps.1.rules.contains_key(node));
                }
                let materialized = indexed.0.materialized(&indexed.1).unwrap();
                assert_eq!(materialized.rules, maps.1.rules);
                assert!(maps.0.materialized(&maps.1).is_none());
            }
        }
        assert!(dropped > 100 && kept > 100, "{dropped} {kept}");
    }

    #[test]
    fn certified_frontier_recovers_unwitnessed_rows_and_lower_sectors() {
        let i = |n| Integral(vec![n, 1]);
        let [first, second, zero, identity, positive, negative] =
            [100, 101, 102, 103, 104, 105].map(i);
        let hidden = i(40);
        let mixed = i(41);
        let lower = Integral(vec![1, 0]);
        let vanished = Atom::num(
            Integer::from(2_147_483_647u64)
                * Integer::from(1_000_000_007u64)
                * Integer::from(1_000_000_009u64),
        );
        let a = (1..=24)
            .map(|n| (i(n), Atom::num(1)))
            .chain([
                (hidden.clone(), vanished),
                (mixed.clone(), Atom::num(-2)),
                (positive.clone(), Atom::num(1)),
                (negative.clone(), Atom::num(1)),
                (lower.clone(), Atom::num(7)),
            ])
            .collect();
        let b = (1..=24)
            .map(|n| (i(n), Atom::num(2)))
            .chain([(mixed.clone(), Atom::num(1))])
            .collect();
        let reduction = Reduction {
            rules: BTreeMap::from([
                (first.clone(), a),
                (second.clone(), b),
                (zero.clone(), BTreeMap::new()),
                (positive, (50..54).map(|n| (i(n), Atom::num(1))).collect()),
                (negative, (50..54).map(|n| (i(n), Atom::num(-1))).collect()),
            ]),
            ..Reduction::default()
        };
        let roots = [
            first.clone(),
            second.clone(),
            zero.clone(),
            identity.clone(),
        ];
        let context = RunContext::default();
        let mut budget = ProbeBudget::default();
        for limit in [0, usize::MAX] {
            let mut expander = Expander::new(&reduction, &context)
                .unwrap()
                .with_max_backward_frontier(limit);
            let filtered = expander.fresh_plan(&roots, 2).unwrap();
            let (frontier, rows) = expander
                .certify_frontier(&roots, 2, &filtered, &mut budget, |_| false)
                .unwrap()
                .unwrap();
            assert!(rows.is_none());
            assert!(frontier.contains(&hidden) && frontier.contains(&mixed));
            assert!(frontier.contains(&identity) && !frontier.contains(&lower));
            assert!((50..54).all(|n| !frontier.contains(&i(n))));
            let full = expander.fresh_plan(&roots, 0).unwrap();
            let (support, rows) = expander
                .certify_frontier(&roots, 0, &full, &mut budget, |_| true)
                .unwrap()
                .unwrap();
            assert_eq!(
                support,
                frontier
                    .into_iter()
                    .chain([lower.clone()])
                    .collect::<BTreeSet<_>>()
            );
            let rows = rows.unwrap();
            assert_eq!(rows, expander.expand_many(&roots, 0).unwrap());
            assert_eq!(coefficient_atom(&rows[&first][&mixed]), Atom::num(-2));
            assert_eq!(coefficient_atom(&rows[&second][&mixed]), Atom::num(1));
            assert!(rows[&zero].is_empty());
        }
    }

    #[test]
    fn a_partial_support_proof_falls_back_to_complete_exact_rows() {
        let i = |n| Integral(vec![n]);
        let roots = [i(1000), i(1001)];
        let hidden = i(700);
        let vanished = Atom::num(
            Integer::from(2_147_483_647u64)
                * Integer::from(1_000_000_007u64)
                * Integer::from(1_000_000_009u64),
        );
        let wide: LinearCombination = (1..=320).map(|n| (i(n), Atom::num(1))).collect();
        let mut reduction = Reduction::default();
        for n in 400..640 {
            reduction.rules.insert(i(n), wide.clone());
        }
        reduction.rules.insert(
            roots[0].clone(),
            (400..640)
                .map(|n| (i(n), Atom::num(1)))
                .chain([(hidden.clone(), vanished.clone())])
                .collect(),
        );
        reduction.rules.insert(
            roots[1].clone(),
            (701..749).map(|n| (i(n), vanished.clone())).collect(),
        );
        let context = RunContext::default();
        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let plan = expander.fresh_plan(&roots, 0).unwrap();
        assert!(matches!(
            plan.direction,
            Direction::Forward(ForwardReason::LiveEntries(_))
        ));

        let mut budget = ProbeBudget::default();
        let witness = Witness::probe(
            &reduction.rules,
            &[],
            &roots,
            &plan.order,
            &plan.retained,
            None,
            &mut budget,
            &context.cancellation,
        )
        .unwrap()
        .unwrap();
        let cone = witness
            .proof_cone(0, &mut budget, &context.cancellation)
            .unwrap()
            .unwrap();
        let mut partial = witness.support();
        assert!(!partial.contains(&hidden));
        assert!(
            expander
                .prove_frontier(&roots[..1], &cone, budget.proof(), &mut partial)
                .unwrap()
        );
        assert!(partial.contains(&hidden) && !partial.contains(&i(701)));
        let mut limited = ProbeBudget::default();
        limited.limit_proof_work(budget.usage().2);
        let actual = expander
            .expand_frontier(&roots, 0, Some(&mut limited), false, |_| {
                panic!("the incomplete certificate must decline");
            })
            .unwrap();
        let expected = supported_rows(expander.expand_many(&roots, 0).unwrap());
        assert!(actual.0.contains(&i(701)) && actual.0.contains(&hidden));
        assert_eq!(actual, expected);
    }

    #[test]
    fn continued_support_rechecks_current_rules_and_returns_to_weighted_rows() {
        let i = |n| Integral(vec![n]);
        let roots = [i(5)];
        let mut reduction = Reduction {
            rules: BTreeMap::from([(i(5), BTreeMap::from([(i(4), Atom::num(2))]))]),
            ..Reduction::default()
        };
        let context = RunContext::default();
        let mut budget = ProbeBudget::default();
        let mut cache = FrontierCache::default();
        cache.enter_sector(1);
        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let plan = expander.fresh_plan(&roots, 1).unwrap();
        let (support, rows) = expander
            .certify_frontier(&roots, 1, &plan, &mut budget, |_| false)
            .unwrap()
            .unwrap();
        assert_eq!(support, BTreeSet::from([i(4)]));
        cache.remember_frontier(rows);
        assert!(cache.continue_proof && cache.targets.is_none());
        cache.insert_rules(
            &mut reduction,
            [(i(4), BTreeMap::from([(i(3), Atom::num(-3))]))],
        );

        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        assert!(
            expander
                .fresh_plan(&roots, 1)
                .unwrap()
                .direction
                .is_backward()
        );
        let continued = std::mem::take(&mut cache.continue_proof);
        let (support, rows) = expander
            .expand_frontier(&roots, 1, Some(&mut budget), continued, |_| false)
            .unwrap();
        assert_eq!(support, BTreeSet::from([i(3)]));
        cache.remember_frontier(rows);
        assert!(cache.continue_proof && cache.targets.is_none());

        budget.limit_probe_work(0);
        let continued = std::mem::take(&mut cache.continue_proof);
        let (support, rows) = expander
            .expand_frontier(&roots, 1, Some(&mut budget), continued, |_| false)
            .unwrap();
        assert_eq!(support, BTreeSet::from([i(3)]));
        cache.remember_frontier(rows);
        assert!(!cache.continue_proof);
        let seeds = cache.targets.as_ref().unwrap();
        assert_eq!(coefficient_atom(&seeds[&i(5)][&i(3)]), Atom::num(-6));
        cache.insert_rules(
            &mut reduction,
            [(i(3), BTreeMap::from([(i(2), Atom::num(7))]))],
        );
        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let weighted = expander
            .expand_weighted(cache.targets.as_ref().unwrap(), 1)
            .unwrap();
        assert_eq!(weighted, expander.expand_many(&roots, 1).unwrap());
        assert_eq!(coefficient_atom(&weighted[&i(5)][&i(2)]), Atom::num(-42));
        cache.enter_sector(0);
        assert!(cache.targets.is_none() && !cache.continue_proof);
    }

    #[test]
    fn family_bank_prunes_unreachable_equations_preserves_guards_and_validates_the_dag() {
        let i = |n| Integral(vec![n, 0]);
        let condition = parse!("family_bank_guard::x");
        let reduction = Reduction {
            rules: BTreeMap::from([
                (i(5), BTreeMap::from([(i(4), condition.clone())])),
                (i(4), BTreeMap::from([(i(1), Atom::num(1))])),
                (i(6), BTreeMap::new()),
                (i(8), BTreeMap::from([(i(7), Atom::num(1))])),
            ]),
            residuals: vec![i(1), i(7)],
            nonzero_conditions: vec![condition.clone()],
        };
        let context = RunContext::default();
        let roots = [i(5).0, i(6).0];
        let (mut retained, done, pending) =
            restrict_family_stage(reduction, &roots, &context).unwrap();
        assert_eq!(
            retained.rules.keys().cloned().collect::<Vec<_>>(),
            vec![i(4), i(5), i(6)]
        );
        assert_eq!(done, vec![i(4), i(5), i(6)]);
        assert_eq!(pending, vec![i(1)]);
        assert_eq!(retained.residuals, pending);
        assert_eq!(retained.nonzero_conditions, vec![condition]);
        retained
            .rules
            .insert(i(1), BTreeMap::from([(i(5), Atom::num(1))]));
        assert!(matches!(
            restrict_family_stage(retained.clone(), &roots, &context),
            Err(Error::IncompleteReduction(_))
        ));
        retained
            .rules
            .insert(i(1), BTreeMap::from([(Integral(vec![1, 1]), Atom::num(1))]));
        assert!(matches!(
            restrict_family_stage(retained, &roots, &context),
            Err(Error::Reduction(_))
        ));
    }

    #[test]
    fn substitution_plans_report_actual_fresh_and_weighted_graphs() {
        let i = |n| Integral(vec![n]);
        let reduction = Reduction {
            rules: BTreeMap::from([(
                i(3),
                BTreeMap::from([(i(1), Atom::num(1)), (i(2), Atom::num(2))]),
            )]),
            ..Default::default()
        };
        let plans = Arc::new(std::sync::Mutex::new(Vec::new()));
        let observed = Arc::clone(&plans);
        let context = RunContext {
            progress: Some(Arc::new(move |event| {
                if let Progress::SubstitutionPlan {
                    roots,
                    retained_nodes,
                    terminals,
                    minimum_lines,
                    backward,
                    weighted,
                } = event
                {
                    observed.lock().unwrap().push((
                        roots,
                        retained_nodes,
                        terminals,
                        minimum_lines,
                        backward,
                        weighted,
                    ));
                }
            })),
            ..Default::default()
        };
        for maximum in [0, 2] {
            let mut expander = Expander::new(&reduction, &context)
                .unwrap()
                .with_max_backward_frontier(maximum);
            let fresh = expander.expand_many(&[i(3)], 1).unwrap();
            let weighted = expander.expand_weighted(&fresh, 1).unwrap();
            assert_expansions_equal(&fresh, &weighted);
        }
        assert_eq!(
            *plans.lock().unwrap(),
            vec![
                (1, 3, 2, 1, false, false),
                (2, 2, 2, 1, false, true),
                (1, 3, 2, 1, true, false),
                (2, 2, 2, 1, true, true),
            ]
        );
    }

    fn assert_expansions_equal(
        left: &BTreeMap<Integral, Terms>,
        right: &BTreeMap<Integral, Terms>,
    ) {
        assert_eq!(
            left.keys().collect::<Vec<_>>(),
            right.keys().collect::<Vec<_>>()
        );
        for (root, terms) in left {
            let other = &right[root];
            assert_eq!(
                terms.keys().collect::<Vec<_>>(),
                other.keys().collect::<Vec<_>>()
            );
            for (integral, coefficient) in terms {
                assert!(
                    (coefficient.as_rational() - other[integral].as_rational()).is_zero(),
                    "different expansion of {root:?} into {integral:?}"
                );
            }
        }
    }

    #[test]
    fn eager_zero_leaves_use_analyzer_certificates_and_preserve_live_coefficients() {
        let s = parse!("certified_zero::s");
        let gram = vec![vec![s.clone()]];
        let family = IntegralFamily {
            name: "certified_zero_bubble".into(),
            loops: vec!["l".into()],
            external: vec!["p".into()],
            external_gram: gram.clone(),
            propagators: vec![
                crate::Propagator::quadratic(&[1], &[0], Atom::new(), &gram).unwrap(),
                crate::Propagator::quadratic(&[1], &[1], Atom::new(), &gram).unwrap(),
            ],
            physical_propagators: 2,
            epsilon: symbol!("certified_zero::eps"),
            dimension: 4,
        };
        let converted = family.convert().unwrap();
        let analyzer = Analyzer::try_unrestricted(&converted.family).unwrap();
        let zero = (0..4)
            .filter_map(|bits| {
                let sector = std::array::from_fn::<_, 2, _>(|i| bits & (1 << i) != 0);
                matches!(
                    analyzer.analyze(&Mask::try_new(sector).unwrap()).unwrap(),
                    Decision::ProvedZero(_)
                )
                .then_some(sector)
            })
            .collect::<Vec<_>>();
        assert!(zero.contains(&[false, false]));
        assert!(zero.contains(&[true, false]));
        assert!(zero.contains(&[false, true]));
        assert!(!zero.contains(&[true, true]));

        let root = Integral(vec![2, 2]);
        let zero_root = Integral(vec![2, 1]);
        let master = Integral(vec![1, 1]);
        let zero_powers = [[2, 0], [1, -2], [0, 3], [0, 0]];
        let coefficient = Atom::num(1) / (&s + Atom::num(1));
        let conditions = analyzer
            .domain()
            .conditions()
            .iter()
            .map(|condition| {
                substitute(&condition.polynomial().to_expression(), &converted.reverse)
            })
            .chain([&s + Atom::num(1)])
            .collect::<Vec<_>>();
        let mut terms = BTreeMap::from([(master.clone(), coefficient.clone())]);
        for (n, powers) in zero_powers.iter().enumerate() {
            terms.insert(
                Integral(powers.to_vec()),
                (&s + Atom::num(n + 2)) / (&s + Atom::num(n + 3)),
            );
        }
        let mut reduction = Reduction {
            rules: BTreeMap::from([
                (root.clone(), terms),
                (
                    zero_root.clone(),
                    BTreeMap::from([(Integral(zero_powers[0].to_vec()), Atom::num(1))]),
                ),
            ]),
            nonzero_conditions: conditions.clone(),
            ..Default::default()
        };
        let roots = [root.clone(), zero_root.clone()];
        let powers = roots.iter().map(|i| i.0.clone()).collect::<Vec<_>>();
        let context = RunContext::default();
        let mut structural = structural_frontier(&reduction, &powers, &context).unwrap();
        let mut pending = structural
            .iter()
            .map(|i| <[i16; 2]>::try_from(i.0.as_slice()).unwrap())
            .collect();
        let mut visited = BTreeSet::from([zero_powers[0]]);
        let mut cache = FrontierCache {
            targets: Some(
                Expander::new(&reduction, &context)
                    .unwrap()
                    .expand_many(&roots, 0)
                    .unwrap(),
            ),
            ..Default::default()
        };
        assert_eq!(structural.len(), 5);
        prune_zero_leaves(
            &mut reduction,
            &mut cache,
            &mut structural,
            &zero,
            &mut visited,
            &mut pending,
            &context,
        )
        .unwrap();
        assert_eq!(structural, BTreeSet::from([master.clone()]));
        assert_eq!(pending, BTreeSet::from([[1, 1]]));
        assert_eq!(visited, BTreeSet::from(zero_powers));
        assert_eq!(reduction.nonzero_conditions, conditions);
        for powers in zero_powers {
            assert!(reduction.rules[&Integral(powers.to_vec())].is_empty());
        }
        assert!(cache.targets.is_some());
        let mut expander = Expander::new(&reduction, &context).unwrap();
        let updated = expander
            .expand_weighted(cache.targets.as_ref().unwrap(), 0)
            .unwrap();
        let fresh = expander.expand_many(&roots, 0).unwrap();
        assert_expansions_equal(&updated, &fresh);
        assert!(updated[&zero_root].is_empty());
        assert_eq!(updated[&root].len(), 1);
        assert!(
            (coefficient_atom(&updated[&root][&master]) - coefficient)
                .together()
                .cancel()
                .is_zero()
        );
        // A certified-zero sector must not hide a malformed cyclic DAG.
        let zero_integral = Integral(zero_powers[0].to_vec());
        reduction.rules.insert(
            zero_integral.clone(),
            BTreeMap::from([(zero_integral, Atom::num(1))]),
        );
        assert!(matches!(
            structural_frontier(&reduction, &powers, &context),
            Err(Error::IncompleteReduction(_))
        ));
    }

    #[test]
    fn convert_raw_omits_certified_zero_terms_and_keeps_their_guards() {
        let s = parse!("convert_raw_zero::s");
        let gram = vec![vec![s.clone()]];
        let family = IntegralFamily {
            name: "convert_raw_zero_bubble".into(),
            loops: vec!["l".into()],
            external: vec!["p".into()],
            external_gram: gram.clone(),
            propagators: vec![
                crate::Propagator::quadratic(&[1], &[0], Atom::new(), &gram).unwrap(),
                crate::Propagator::quadratic(&[1], &[1], Atom::new(), &gram).unwrap(),
            ],
            physical_propagators: 2,
            epsilon: symbol!("convert_raw_zero::eps"),
            dimension: 4,
        };
        let converted = family.convert().unwrap();
        let ctx = converted.family.coefficient_context();
        let s_coeff = converted.family.external_gram()[0][0].clone();
        let live_coeff = &ctx.one() / &(&s_coeff + &ctx.integer(1));
        let zero_coeff = &(&s_coeff + &ctx.integer(2)) / &(&s_coeff + &ctx.integer(3));
        let raw = parametric::memo::RawBatch {
            rules: vec![
                parametric::memo::RawRule {
                    target: [2, 1],
                    rhs: vec![([1, 1], live_coeff), ([2, 0], zero_coeff.clone())],
                },
                parametric::memo::RawRule {
                    target: [1, 2],
                    rhs: vec![([0, 2], zero_coeff)],
                },
            ],
            residuals: Vec::new(),
        };
        let zero = ahash::HashSet::from_iter([[true, false], [false, true]]);
        let converted_batch = convert_raw(&raw, &converted, &zero);
        assert_eq!(
            converted_batch.rules[&Integral(vec![2, 1])]
                .keys()
                .collect::<Vec<_>>(),
            vec![&Integral(vec![1, 1])]
        );
        assert!(converted_batch.rules[&Integral(vec![1, 2])].is_empty());
        let has_guard = |expected: Atom| {
            converted_batch
                .nonzero_conditions
                .iter()
                .any(|c| (c - &expected).together().cancel().is_zero())
        };
        assert!(has_guard(&s + Atom::num(1)), "missing live denominator guard");
        assert!(
            has_guard(&s + Atom::num(3)),
            "missing denominator guard from omitted zero-sector term"
        );
    }

    #[test]
    fn incremental_frontiers_match_fresh_expansion_across_partial_rounds() {
        let i = |n| Integral(vec![n, 1]);
        let low = Integral(vec![1, 0]);
        let context = RunContext::default();
        let roots = vec![i(9), i(8), i(7)];
        let mut reduction = Reduction {
            residuals: vec![low.clone()],
            ..Default::default()
        };
        let mut cache = FrontierCache::default();
        cache.enter_sector(2);
        cache.insert_rules(
            &mut reduction,
            [
                (
                    i(9),
                    BTreeMap::from([
                        (i(6), parse!("frontier::x")),
                        (i(5), Atom::num(1)),
                        (low.clone(), parse!("1/(frontier::x+1)")),
                    ]),
                ),
                (
                    i(8),
                    BTreeMap::from([(i(6), Atom::num(1)), (i(5), Atom::num(-1))]),
                ),
                (i(7), BTreeMap::new()),
            ],
        );
        cache.targets = Some(
            Expander::new(&reduction, &context)
                .unwrap()
                .expand_many(&roots, 2)
                .unwrap(),
        );
        // A structural-only round may skip exact expansion. Its earlier
        // frontier must remain valid when several later rules arrive at once.
        let skipped_round = cache.targets.clone().unwrap();
        for round in 1..=3 {
            let added = match round {
                1 => vec![
                    (
                        i(6),
                        BTreeMap::from([
                            (i(4), parse!("1/(frontier::x+1)")),
                            (low.clone(), Atom::num(3)),
                        ]),
                    ),
                    (
                        i(5),
                        BTreeMap::from([
                            (i(4), parse!("-frontier::x/(frontier::x+1)")),
                            (i(3), parse!("frontier::y")),
                        ]),
                    ),
                ],
                2 => vec![
                    (i(3), BTreeMap::new()),
                    (
                        i(4),
                        BTreeMap::from([
                            (i(2), parse!("frontier::z/(frontier::y+1)")),
                            (low.clone(), Atom::num(5)),
                        ]),
                    ),
                ],
                _ => vec![(i(2), BTreeMap::from([(low.clone(), Atom::num(7))]))],
            };
            cache.insert_rules(&mut reduction, added);
            let mut expander = Expander::new(&reduction, &context).unwrap();
            let fresh = expander.expand_many(&roots, 2).unwrap();
            let updated = expander
                .expand_weighted(cache.targets.as_ref().unwrap(), 2)
                .unwrap();
            assert_expansions_equal(&updated, &fresh);
            assert!(updated[&i(7)].is_empty());
            if round == 1 {
                // The x-dependent paths cancel, but a searched same-sector
                // residual still carries its coefficient into later rounds.
                assert!(!updated[&i(9)].contains_key(&i(4)));
                assert_eq!(
                    coefficient_atom(&updated[&i(9)][&i(3)]),
                    parse!("frontier::y")
                );
            }
            if round == 2 {
                assert!(updated[&i(9)].is_empty());
                let skipped = expander.expand_weighted(&skipped_round, 2).unwrap();
                assert_expansions_equal(&skipped, &fresh);
            }
            cache.targets = Some(updated);
        }
        assert!(
            cache
                .targets
                .as_ref()
                .unwrap()
                .values()
                .all(|r| r.is_empty())
        );
        cache.enter_sector(1);
        assert!(cache.targets.is_none());
        // The same original target has nonzero lower-sector coefficients;
        // entering that sector must recover them from the original roots.
        let full = Expander::new(&reduction, &context)
            .unwrap()
            .expand_many(&roots, 0)
            .unwrap();
        assert!(full[&i(9)].contains_key(&low));
        for root in roots {
            let independent = reduction.expand(&root).unwrap();
            assert_eq!(
                full[&root].keys().collect::<Vec<_>>(),
                independent.keys().collect::<Vec<_>>()
            );
            for (leaf, coefficient) in &full[&root] {
                assert!(
                    (coefficient_atom(coefficient) - &independent[leaf])
                        .together()
                        .cancel()
                        .is_zero()
                );
            }
        }
    }

    #[test]
    fn frontier_cache_invalidates_replaced_rules_and_sector_changes() {
        let root = Integral(vec![3, 1]);
        let leaf = Integral(vec![2, 1]);
        let context = RunContext::default();
        let mut reduction = Reduction::default();
        let mut cache = FrontierCache::default();
        cache.enter_sector(2);
        let rule = BTreeMap::from([(leaf.clone(), parse!("frontier_replace::x"))]);
        cache.insert_rules(&mut reduction, [(root.clone(), rule.clone())]);
        cache.targets = Some(
            Expander::new(&reduction, &context)
                .unwrap()
                .expand_many(std::slice::from_ref(&root), 2)
                .unwrap(),
        );
        cache.enter_sector(2);
        cache.insert_rules(&mut reduction, [(root.clone(), rule)]);
        assert!(cache.targets.is_some());
        cache.insert_rules(&mut reduction, [(Integral(vec![1, 0]), BTreeMap::new())]);
        assert!(cache.targets.is_some());
        cache.insert_rules(
            &mut reduction,
            [(
                root.clone(),
                BTreeMap::from([(leaf.clone(), parse!("2*frontier_replace::x"))]),
            )],
        );
        assert!(cache.targets.is_none());
        let fresh = Expander::new(&reduction, &context)
            .unwrap()
            .expand_many(std::slice::from_ref(&root), 2)
            .unwrap();
        assert_eq!(
            coefficient_atom(&fresh[&root][&leaf]),
            parse!("2*frontier_replace::x")
        );
        cache.targets = Some(fresh);
        cache.enter_sector(1);
        assert!(cache.targets.is_none());
    }

    #[test]
    fn structural_validation_rejects_cycles_in_previously_cancelled_branches() {
        let i = |n| Integral(vec![n, 1]);
        let roots = [i(6), i(5)];
        let context = RunContext::default();
        let mut reduction = Reduction {
            rules: BTreeMap::from([
                (i(6), BTreeMap::from([(i(1), Atom::num(1))])),
                (
                    i(5),
                    BTreeMap::from([(i(4), Atom::num(1)), (i(3), Atom::num(-1))]),
                ),
                (i(4), BTreeMap::from([(i(2), Atom::num(1))])),
                (i(3), BTreeMap::from([(i(2), Atom::num(1))])),
            ]),
            ..Default::default()
        };
        let powers = roots.iter().map(|i| i.0.clone()).collect::<Vec<_>>();
        assert_eq!(
            structural_frontier(&reduction, &powers, &context).unwrap(),
            BTreeSet::from([i(1), i(2)])
        );
        let cached = Expander::new(&reduction, &context)
            .unwrap()
            .expand_many(&roots, 2)
            .unwrap();
        assert!(cached[&i(5)].is_empty());
        assert!(cached[&i(6)].contains_key(&i(1)));
        // The surviving weighted seeds cannot see this new cycle. The full
        // structural validation performed before cache reuse must reject it.
        reduction
            .rules
            .insert(i(2), BTreeMap::from([(i(5), Atom::num(1))]));
        assert!(matches!(
            structural_frontier(&reduction, &powers, &context),
            Err(Error::IncompleteReduction(_))
        ));
        assert!(matches!(
            Expander::new(&reduction, &context)
                .unwrap()
                .expand_many(&roots, 2),
            Err(Error::IncompleteReduction(_))
        ));
    }

    #[test]
    fn weighted_wide_frontiers_cancel_exactly_and_keep_zero_targets() {
        let i = |n| Integral(vec![n, 1]);
        let x = parse!("weighted_wide::x");
        let context = RunContext::default();
        let mut reduction = Reduction::default();
        reduction.rules.insert(
            i(900),
            BTreeMap::from([(i(800), x.clone()), (i(700), Atom::num(-1))]),
        );
        reduction
            .rules
            .insert(i(901), BTreeMap::from([(i(800), Atom::num(1))]));
        reduction.rules.insert(i(902), BTreeMap::new());
        let roots = [i(900), i(901), i(902)];
        let seeds = Expander::new(&reduction, &context)
            .unwrap()
            .expand_many(&roots, 2)
            .unwrap();
        reduction.rules.insert(
            i(800),
            (1..=129)
                .map(|n| (i(n), Atom::num(n) / (&x + Atom::num(n))))
                .collect(),
        );
        reduction.rules.insert(
            i(700),
            (1..=129)
                .map(|n| {
                    (
                        i(n),
                        Atom::num(n) * &x / (&x + Atom::num(n)) - Atom::num(i64::from(n % 2 == 0)),
                    )
                })
                .collect(),
        );
        let mut reference = None;
        for maximum in [0, 128, 129] {
            // The same 129 leaves exercise forced forward, the unchanged
            // default, and backward substitution at the inclusive boundary.
            let mut expander = Expander::new(&reduction, &context)
                .unwrap()
                .with_max_backward_frontier(maximum);
            let weighted = expander.expand_weighted(&seeds, 2).unwrap();
            let fresh = expander.expand_many(&roots, 2).unwrap();
            assert_expansions_equal(&weighted, &fresh);
            if let Some(reference) = &reference {
                assert_expansions_equal(&weighted, reference);
            } else {
                reference = Some(weighted.clone());
            }
            assert_eq!(weighted[&i(900)].len(), 64);
            assert!(
                weighted[&i(900)]
                    .values()
                    .all(|v| coefficient_atom(v) == Atom::num(1))
            );
            assert_eq!(weighted[&i(901)].len(), 129);
            assert!(weighted[&i(902)].is_empty());
        }
        // Cached seeds use the same cycle-checked dependency planner as a
        // fresh expansion, including cycles introduced by subsequent rules.
        reduction
            .rules
            .insert(i(1), BTreeMap::from([(i(900), Atom::num(1))]));
        for maximum in [0, 129] {
            assert!(matches!(
                Expander::new(&reduction, &context)
                    .unwrap()
                    .with_max_backward_frontier(maximum)
                    .expand_weighted(&seeds, 2),
                Err(Error::IncompleteReduction(_))
            ));
        }
    }

    #[test]
    fn batched_substitution_retains_shared_targets_and_zero_rules() {
        let i = |n| Integral(vec![n]);
        let reduction = Reduction {
            rules: BTreeMap::from([
                (
                    i(1),
                    BTreeMap::from([(i(2), parse!("x")), (i(3), parse!("-x"))]),
                ),
                (
                    i(2),
                    BTreeMap::from([(i(3), Atom::num(1)), (i(4), parse!("1/(x+1)"))]),
                ),
                (i(3), BTreeMap::from([(i(5), parse!("x+1"))])),
                (i(4), BTreeMap::new()),
            ]),
            residuals: vec![i(5)],
            ..Default::default()
        };
        let context = RunContext::default();
        let targets = vec![i(1), i(2), i(3), i(4), i(5), i(2)];
        let actual = Expander::new(&reduction, &context)
            .unwrap()
            .expand_many(&targets, 0)
            .unwrap();
        assert_eq!(actual.len(), 5);
        for target in targets {
            let terms: BTreeMap<_, _> = actual[&target]
                .iter()
                .map(|(i, c)| (i.clone(), coefficient_atom(c)))
                .collect();
            assert_eq!(reduction.expand(&target).unwrap(), terms);
        }
        assert!(actual[&i(1)].is_empty());
    }

    #[test]
    fn substitution_directions_agree_across_a_wide_shared_frontier() {
        let root = Integral(vec![1]);
        let left = Integral(vec![2]);
        let right = Integral(vec![3]);
        let x = parse!("native_wide::x");
        let mut reduction = Reduction::default();
        let mut a = BTreeMap::new();
        let mut b = BTreeMap::new();
        let mut order = Vec::new();
        for k in 10..139 {
            let terminal = Integral(vec![k]);
            let denominator = &x + Atom::num(k);
            a.insert(terminal.clone(), Atom::num(1) / &denominator);
            b.insert(terminal.clone(), (Atom::num(k) - &x) / denominator);
            order.push(terminal);
        }
        reduction.rules.insert(left.clone(), a);
        reduction.rules.insert(right.clone(), b);
        reduction.rules.insert(
            root.clone(),
            BTreeMap::from([(left.clone(), x.clone()), (right.clone(), Atom::num(1))]),
        );
        order.extend([left, right, root.clone()]);
        let retained = order.iter().cloned().collect();
        let context = RunContext::default();
        let mut expander = Expander::new(&reduction, &context).unwrap();
        let forward = expander.expand(&root).unwrap();
        let adaptive = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        assert!(
            adaptive
                .substitution_direction(std::slice::from_ref(&root), &order, &retained, 129, None)
                .unwrap()
                .is_backward()
        );
        let backward = expander
            .expand_backward(std::slice::from_ref(&root), &order, &retained)
            .unwrap()
            .remove(&root)
            .unwrap();
        assert_eq!(forward.len(), 129);
        for (terminal, coefficient) in forward {
            assert_eq!(coefficient, backward[&terminal]);
            let k = terminal.0[0];
            assert!(
                (coefficient_atom(&coefficient) - Atom::num(k) / (&x + Atom::num(k)))
                    .together()
                    .cancel()
                    .is_zero()
            );
        }
    }

    #[test]
    fn adaptive_substitution_prices_unweighted_visits_below_variable_edges() {
        // Four branches of one root meet in a hub of 64 terminals. Unpriced,
        // backward substitution multiplies 8 times as many coefficients as
        // forward visits edges, so constant edges go forward. Below a
        // non-constant root edge every forward value carries its pole, and
        // the priced forward visits exceed half the backward products.
        let i = |n| Integral(vec![n]);
        let x = parse!("variable_edges::x");
        let root = i(1000);
        let hub = i(999);
        for variable in [false, true] {
            let mut reduction = Reduction::default();
            reduction.nonzero_conditions.push(x.clone());
            reduction.rules.insert(
                hub.clone(),
                (1..=64).map(|n| (i(n), Atom::num(1))).collect(),
            );
            reduction.rules.insert(
                root.clone(),
                (600..604)
                    .map(|n| {
                        let c = if variable {
                            (&x + Atom::num(n)) / (&x - Atom::num(n))
                        } else {
                            Atom::num(n)
                        };
                        (i(n), c)
                    })
                    .collect(),
            );
            for n in 600..604 {
                reduction
                    .rules
                    .insert(i(n), BTreeMap::from([(hub.clone(), Atom::num(1))]));
            }
            let context = RunContext::default();
            let mut adaptive = Expander::new(&reduction, &context)
                .unwrap()
                .with_substitution(ExactSubstitution::Adaptive);
            let roots = std::slice::from_ref(&root);
            let plan = adaptive.fresh_plan(roots, 0).unwrap();
            if variable {
                assert_eq!(plan.direction, Direction::Backward);
            } else {
                assert!(
                    matches!(
                        plan.direction,
                        Direction::Forward(ForwardReason::RelativeProducts(_))
                    ),
                    "{:?}",
                    plan.direction
                );
            }
            let rows = adaptive.expand_plan(roots, plan).unwrap();
            let mut forced = Expander::new(&reduction, &context)
                .unwrap()
                .with_max_backward_frontier(usize::MAX);
            assert_expansions_equal(&rows, &forced.expand_many(roots, 0).unwrap());
            assert_eq!(rows[&root].len(), 64);
        }
    }

    #[test]
    fn adaptive_substitution_limits_simultaneously_live_wide_rows() {
        let i = |n| Integral(vec![n]);
        let root = i(1000);
        let hub = i(999);
        let mut reduction = Reduction::default();
        reduction.rules.insert(
            hub.clone(),
            (1..=512).map(|n| (i(n), Atom::num(1))).collect(),
        );
        reduction.rules.insert(
            root.clone(),
            (600..740).map(|n| (i(n), Atom::num(1))).collect(),
        );
        for n in 600..740 {
            reduction
                .rules
                .insert(i(n), BTreeMap::from([(hub.clone(), Atom::num(1))]));
        }
        let cheaper_forward = i(1001);
        reduction.rules.insert(
            cheaper_forward.clone(),
            (600..616).map(|n| (i(n), Atom::num(1))).collect(),
        );
        let reported = Arc::new(std::sync::Mutex::new(Vec::new()));
        let observed = reported.clone();
        let context = RunContext {
            progress: Some(Arc::new(move |event| {
                if let Progress::SubstitutionPlan { backward, .. } = event {
                    observed.lock().unwrap().push(backward);
                }
            })),
            ..Default::default()
        };
        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let adaptive = expander.expand(&root).unwrap();
        // This smaller plan fits the live entry budget. Forward still avoids
        // expanding a broad intermediate row separately for each branch.
        let small_roots = std::slice::from_ref(&cheaper_forward);
        let (order, retained) = expander.plan(small_roots, 0).unwrap();
        assert!(matches!(
            expander
                .substitution_direction(small_roots, &order, &retained, 512, None)
                .unwrap(),
            Direction::Forward(ForwardReason::RelativeProducts(_))
        ));
        let smaller = expander.expand(&cheaper_forward).unwrap();
        let explicit = expander
            .with_max_backward_frontier(usize::MAX)
            .expand(&root)
            .unwrap();
        assert_eq!(*reported.lock().unwrap(), [false, false, true]);
        assert_eq!(adaptive, explicit);
        assert_eq!(adaptive.len(), 512);
        assert_eq!(smaller.len(), 512);
        assert!(
            smaller
                .values()
                .all(|c| coefficient_atom(c) == Atom::num(16))
        );
        assert!(
            adaptive
                .values()
                .all(|c| coefficient_atom(c) == Atom::num(140))
        );
    }

    #[test]
    fn adaptive_substitution_counts_reachable_outputs_and_weighted_starts() {
        let i = |n| Integral(vec![n]);
        let output = i(500);
        let hub = i(400);
        let x = parse!("reachable_outputs::x");
        let mut reduction = Reduction::default();
        reduction.nonzero_conditions.push(x.clone());
        reduction.rules.insert(
            hub.clone(),
            (1..=48)
                .map(|n| (i(n), (&x + Atom::num(n)) / (&x * &x + Atom::num(n))))
                .collect(),
        );
        reduction.rules.insert(
            output.clone(),
            (200..212).map(|n| (i(n), Atom::num(1))).collect(),
        );
        for n in 200..212 {
            reduction.rules.insert(
                i(n),
                BTreeMap::from([(hub.clone(), Atom::num(if n % 2 == 0 { 1 } else { -1 }))]),
            );
        }
        let mut targets = (600..670).map(i).collect::<Vec<_>>();
        targets.extend([output.clone(), output.clone()]);
        let context = RunContext::default();
        let mut adaptive = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let mut forced = Expander::new(&reduction, &context)
            .unwrap()
            .with_max_backward_frontier(usize::MAX);

        let plan = adaptive.fresh_plan(&targets, 1).unwrap();
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = plan.direction else {
            panic!("unexpected direction: {:?}", plan.direction);
        };
        // Both fresh copies reach 48 hub edges and 24 branch edges.
        assert_eq!(work.forward_products_bound, 2 * 72);
        let fresh = adaptive.expand_plan(&targets, plan).unwrap();
        assert_expansions_equal(&fresh, &forced.expand_many(&targets, 1).unwrap());
        assert!(fresh[&output].is_empty());

        let one = adaptive.field.one();
        let mut weighted: BTreeMap<_, _> = targets
            .iter()
            .map(|target| {
                (
                    target.clone(),
                    BTreeMap::from([(target.clone(), one.clone())]),
                )
            })
            .collect();
        // A start can also be a dependency of another start for the same
        // weighted output. Count its reachable edges only once.
        weighted.get_mut(&output).unwrap().insert(hub, one);
        let original = weighted.clone();
        let roots = weighted
            .values()
            .flat_map(Terms::keys)
            .cloned()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let (order, retained) = adaptive.plan(&roots, 1).unwrap();
        let direction = adaptive
            .substitution_direction(&roots, &order, &retained, 118, Some(&weighted))
            .unwrap();
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = direction else {
            panic!("unexpected direction: {direction:?}");
        };
        assert_eq!(work.forward_products_bound, 72);
        let rows = adaptive.expand_weighted(&weighted, 1).unwrap();
        assert_expansions_equal(&rows, &forced.expand_weighted(&weighted, 1).unwrap());
        assert_eq!(rows[&output].len(), 48);
        assert_eq!(weighted, original);
        assert_eq!(reduction.nonzero_conditions, [x]);

        let cancellation = context.cancellation.clone();
        let interrupted = RunContext {
            cancellation: cancellation.clone(),
            progress: Some(Arc::new(move |event| {
                if matches!(
                    event,
                    Progress::SubstitutionPlan {
                        backward: false,
                        weighted: true,
                        ..
                    }
                ) {
                    cancellation.cancel();
                }
            })),
        };
        let mut expander = Expander::new(&reduction, &interrupted)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        assert!(matches!(
            expander.expand_weighted(&weighted, 1),
            Err(Error::Cancelled)
        ));
        assert_eq!(weighted, original);
    }

    #[test]
    fn adaptive_weighted_substitution_counts_seed_and_final_output_lifetimes() {
        let i = |n| Integral(vec![n]);
        let shared = i(300);
        let dependent = i(301);
        let reduction = Reduction {
            rules: BTreeMap::from([
                (
                    shared.clone(),
                    (1..=257).map(|n| (i(n), Atom::num(1))).collect(),
                ),
                (
                    dependent.clone(),
                    BTreeMap::from([(shared.clone(), Atom::num(2))]),
                ),
            ]),
            ..Default::default()
        };
        let reported = Arc::new(std::sync::Mutex::new(Vec::new()));
        let observed = reported.clone();
        let context = RunContext {
            progress: Some(Arc::new(move |event| {
                if let Progress::SubstitutionPlan {
                    backward,
                    weighted: true,
                    ..
                } = event
                {
                    observed.lock().unwrap().push(backward);
                }
            })),
            ..Default::default()
        };
        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let roots = [shared, dependent];
        let make_input = |n: i16| {
            let root = roots[(n % 2) as usize].clone();
            (i(n), BTreeMap::from([(root, expander.field.one())]))
        };
        let few = (400..402).map(make_input).collect();
        let many = (400..656).map(make_input).collect();
        let few_result = expander.expand_weighted(&few, 1).unwrap();
        let many_result = expander.expand_weighted(&many, 1).unwrap();
        assert_eq!(*reported.lock().unwrap(), [true, false]);
        for n in 400..402 {
            assert_eq!(few_result[&i(n)].len(), 257);
            assert!(
                few_result[&i(n)]
                    .values()
                    .all(|c| coefficient_atom(c) == Atom::num(1 + n % 2))
            );
        }
        for n in 400..656 {
            assert_eq!(many_result[&i(n)], few_result[&i(400 + n % 2)]);
        }
        let (order, retained) = expander.plan(&roots, 1).unwrap();
        assert!(matches!(
            expander
                .substitution_direction(&roots, &order, &retained, 257, Some(&many))
                .unwrap(),
            Direction::Forward(ForwardReason::LiveEntries(_))
        ));
        context.cancellation.cancel();
        assert!(matches!(
            expander.substitution_direction(&roots, &order, &retained, 257, Some(&few)),
            Err(Error::Cancelled)
        ));
    }

    /// A hub with `terminals` rational edges, `branches` parents of the hub
    /// and one root above the branches. Forward substitution of one output
    /// visits `2 * branches + terminals` edges; backward substitution
    /// multiplies `terminals * (2 * branches + 1)` coefficients.
    fn fan_reduction(name: &str, branches: i16, terminals: i16) -> (Reduction, Atom) {
        let i = |n| Integral(vec![n]);
        let x = Atom::var(symbol!(name));
        let hub = i(1000);
        let mut reduction = Reduction::default();
        reduction.rules.insert(
            hub.clone(),
            (1..=terminals)
                .map(|n| (i(n), (&x + Atom::num(n)) / (&x * &x + Atom::num(n))))
                .collect(),
        );
        for b in 0..branches {
            reduction.rules.insert(
                i(1100 + b),
                BTreeMap::from([(hub.clone(), Atom::num(1) / (&x + Atom::num(b + 1)))]),
            );
        }
        reduction.rules.insert(
            i(2000),
            (0..branches)
                .map(|b| (i(1100 + b), Atom::num(b + 1)))
                .collect(),
        );
        (reduction, x)
    }

    fn weighted_direction(
        expander: &Expander<'_>,
        inputs: &BTreeMap<Integral, Terms>,
    ) -> Direction {
        let roots = inputs
            .values()
            .flat_map(Terms::keys)
            .cloned()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let (order, retained) = expander.plan(&roots, 1).unwrap();
        let terminals = retained
            .iter()
            .filter(|node| !expander.reduction.rules.contains_key(*node))
            .count();
        expander
            .substitution_direction(&roots, &order, &retained, terminals, Some(inputs))
            .unwrap()
    }

    /// Add unit-weight outputs of the hub terminals `1..=count`. They reach no
    /// edge and keep the coarse bound (retained edges times outputs) above
    /// half the backward work, so the reach refinement decides.
    fn with_trivial_outputs(
        mut inputs: BTreeMap<Integral, Terms>,
        one: &Coefficient,
        count: i16,
    ) -> BTreeMap<Integral, Terms> {
        for n in 1..=count {
            let terminal = Integral(vec![n]);
            inputs.insert(terminal.clone(), BTreeMap::from([(terminal, one.clone())]));
        }
        inputs
    }

    /// The adaptive rows equal both forced traversals exactly.
    fn assert_weighted_traversals_agree(
        reduction: &Reduction,
        inputs: &BTreeMap<Integral, Terms>,
    ) -> BTreeMap<Integral, Terms> {
        let context = RunContext::default();
        let mut adaptive = Expander::new(reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let rows = adaptive.expand_weighted(inputs, 1).unwrap();
        for limit in [0, usize::MAX] {
            let mut forced = Expander::new(reduction, &context)
                .unwrap()
                .with_max_backward_frontier(limit);
            assert_expansions_equal(&rows, &forced.expand_weighted(inputs, 1).unwrap());
        }
        rows
    }

    #[test]
    fn adaptive_weighted_substitution_prices_nonconstant_reach_per_edge() {
        use substitution::HEAVY_WEIGHT_PRODUCTS as HEAVY;
        let i = |n| Integral(vec![n]);
        let (reduction, x) = fan_reduction("heavy_reach::x", 4, 64);
        let root = i(2000);
        let context = RunContext::default();
        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let one = expander.field.one();
        let mut weight = |text: &str| {
            let atom = Atom::parse(text, "heavy_reach", Default::default()).unwrap();
            (*expander.coefficient(&atom).unwrap()).clone()
        };
        let rational = weight("x/(x+1)");
        let polynomial = weight("x");
        let huge_scalar = weight("2^300/3^200");
        let negative_scalar = weight("-7/5");
        assert!(huge_scalar.is_constant() && negative_scalar.is_constant());
        assert!(!rational.is_constant() && !polynomial.is_constant());
        // The rich output plus nine unit-weight terminal outputs.
        let single = |weight: &Coefficient| {
            with_trivial_outputs(
                BTreeMap::from([(
                    root.clone(),
                    BTreeMap::from([(root.clone(), weight.clone())]),
                )]),
                &one,
                9,
            )
        };

        // The rich output visits 4 + 4 + 64 = 72 retained edges forward.
        // Backward multiplies 64 + 4 * 64 + 4 * 64 DAG products plus 64 + 9
        // assembly products, so the forward bound wins unless heavy visits
        // cost at least 325 / 72 products each.
        assert!(72 * HEAVY >= 325 && 72 < 325);
        let mut roots = (1..=9).map(i).collect::<Vec<_>>();
        roots.push(root.clone());
        // Unweighted, the hub's values carry the branch edges' poles, so its
        // 64 edge visits are heavy: 8 + 64 * HEAVY priced products are more
        // than half of the 576 backward products.
        assert!(8 + 64 * HEAVY >= 288);
        let plan = expander.fresh_plan(&roots, 1).unwrap();
        assert_eq!(plan.direction, Direction::Backward);
        for light in [&one, &huge_scalar, &negative_scalar] {
            let inputs = single(light);
            let Direction::Forward(ForwardReason::RelativeProducts(work)) =
                weighted_direction(&expander, &inputs)
            else {
                panic!("constant weights keep the reach bound");
            };
            assert_eq!(work.forward_products_bound, 72);
            assert_weighted_traversals_agree(&reduction, &inputs);
        }
        for heavy in [&rational, &polynomial] {
            let inputs = single(heavy);
            assert!(weighted_direction(&expander, &inputs).is_backward());
            let rows = assert_weighted_traversals_agree(&reduction, &inputs);
            assert_eq!(rows[&root].len(), 64);
        }

        // A non-constant weight on a terminal start reaches no edge. The rich
        // output still carries a unit weight and keeps the forward choice.
        let terminal = i(1);
        let mut inputs = single(&one);
        inputs.insert(
            terminal.clone(),
            BTreeMap::from([(terminal.clone(), rational.clone())]),
        );
        let Direction::Forward(ForwardReason::RelativeProducts(work)) =
            weighted_direction(&expander, &inputs)
        else {
            panic!("a heavy terminal start must not change the rich cone");
        };
        assert_eq!(work.forward_products_bound, 72);
        let rows = assert_weighted_traversals_agree(&reduction, &inputs);
        assert_eq!(rows[&terminal].len(), 1);

        // Only the edges below a heavy start are priced as heavy: the branch
        // edge and the 64 hub edges, but not the root's four edges or the
        // other three branch edges. Backward adds 64 assembly products for
        // each of the two starts: (576 + 2 * 64 + 9) / 2 rounds up to 357.
        let branch = i(1100);
        let inputs = with_trivial_outputs(
            BTreeMap::from([(
                root.clone(),
                BTreeMap::from([(root.clone(), one.clone()), (branch, rational.clone())]),
            )]),
            &one,
            9,
        );
        let priced = 7 + 65 * HEAVY;
        let direction = weighted_direction(&expander, &inputs);
        assert_eq!(direction.is_backward(), priced >= 357, "{direction:?}");
        assert_weighted_traversals_agree(&reduction, &inputs);

        // Explicit numeric limits select their traversal regardless of weights.
        let inputs = single(&rational);
        let roots = roots.as_slice();
        let (order, retained) = expander.plan(roots, 1).unwrap();
        for (limit, backward) in [(0, false), (128, true), (usize::MAX, true)] {
            let limited = Expander::new(&reduction, &context)
                .unwrap()
                .with_max_backward_frontier(limit);
            let direction = limited
                .substitution_direction(roots, &order, &retained, 64, Some(&inputs))
                .unwrap();
            assert_eq!(direction.is_backward(), backward);
        }

        // Cancellation is still observed by a plan with heavy starts.
        let cancelled = RunContext::default();
        cancelled.cancellation.cancel();
        let interrupted = Expander::new(&reduction, &cancelled)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        assert!(matches!(
            interrupted.substitution_direction(roots, &order, &retained, 64, Some(&inputs)),
            Err(Error::Cancelled)
        ));
        drop(x);
    }

    #[test]
    fn adaptive_weighted_substitution_keeps_wide_heavy_reach_forward() {
        use substitution::HEAVY_WEIGHT_PRODUCTS as HEAVY;
        let i = |n| Integral(vec![n]);
        // The root visits 64 + 64 + 64 = 192 edges forward and each branch
        // start 65, while backward multiplies 64 + 2 * 64 * 64 DAG products.
        // Even with every rich start weighted by a rational function, forward
        // stays cheaper (the all-non-scalar analogue of the D187 20-root
        // witness). Thirty unit-weight terminal outputs pass the coarse bound.
        let (reduction, _) = fan_reduction("wide_heavy::x", 64, 64);
        let root = i(2000);
        let context = RunContext::default();
        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let mut inputs = BTreeMap::new();
        for (index, start) in [root.clone(), i(1100), i(1101)].into_iter().enumerate() {
            let text = format!("x/(x+{})", index + 1);
            let atom = Atom::parse(&text, "wide_heavy", Default::default()).unwrap();
            let weight = (*expander.coefficient(&atom).unwrap()).clone();
            inputs.insert(i(3000 + index as i16), BTreeMap::from([(start, weight)]));
        }
        let one = expander.field.one();
        let inputs = with_trivial_outputs(inputs, &one, 30);
        let forward = 192 + 65 + 65;
        assert!(forward * HEAVY < (64 + 2 * 64 * 64 + 3 * 64 + 30) / 2);
        let Direction::Forward(ForwardReason::RelativeProducts(work)) =
            weighted_direction(&expander, &inputs)
        else {
            panic!("wide heavy reach must stay forward");
        };
        assert_eq!(work.forward_products_bound, forward * HEAVY);
        assert_weighted_traversals_agree(&reduction, &inputs);

        // Early refusals precede the refinement: many heavy outputs of a wide
        // shared row exceed the live-entry limit before any reach is priced.
        let shared = i(300);
        let dependent = i(301);
        let reduction = Reduction {
            rules: BTreeMap::from([
                (
                    shared.clone(),
                    (1..=257).map(|n| (i(n), Atom::num(1))).collect(),
                ),
                (
                    dependent.clone(),
                    BTreeMap::from([(shared.clone(), Atom::num(2))]),
                ),
            ]),
            ..Default::default()
        };
        let mut expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let atom = Atom::parse("x/(x+1)", "wide_heavy", Default::default()).unwrap();
        let heavy = (*expander.coefficient(&atom).unwrap()).clone();
        let roots = [shared, dependent];
        let many = (400..656)
            .map(|n: i16| {
                let start = roots[(n % 2) as usize].clone();
                (i(n), BTreeMap::from([(start, heavy.clone())]))
            })
            .collect::<BTreeMap<_, _>>();
        assert!(matches!(
            weighted_direction(&expander, &many),
            Direction::Forward(ForwardReason::LiveEntries(_))
        ));
    }

    #[test]
    fn adaptive_weighted_cancellation_controls_keep_their_directions() {
        // The historical coefficient-swell controls, weighted. A shared row
        // of 48 wide polynomials is reached through 32 branches whose signs
        // cancel it exactly; the rich output keeps only the residual 3.
        let i = |n| Integral(vec![n]);
        let x = Atom::var(symbol!("weighted_controls::x"));
        let scale = Atom::num(Integer::from(2).pow(512));
        let numerator = (1..=60).fold(Atom::num(1), |sum, degree| {
            sum + (&scale + Atom::num(degree)) * x.pow(i64::from(degree))
        });
        let shared = i(500);
        let rich = i(600);
        let residual = i(299);
        let mut reduction = Reduction::default();
        reduction.rules.insert(
            shared.clone(),
            (1..=48).map(|n| (i(n), numerator.clone())).collect(),
        );
        let mut row = BTreeMap::from([(residual.clone(), Atom::num(3))]);
        for n in 300..332 {
            row.insert(i(n), Atom::num(1));
            reduction.rules.insert(
                i(n),
                BTreeMap::from([(shared.clone(), Atom::num(if n % 2 == 0 { 1 } else { -1 }))]),
            );
        }
        reduction.rules.insert(rich.clone(), row);
        let context = RunContext::default();
        let expander = Expander::new(&reduction, &context)
            .unwrap()
            .with_substitution(ExactSubstitution::Adaptive);
        let mut converter = Expander::new(&reduction, &context).unwrap();
        let mut weight = |k: usize| {
            let text = format!("x/(x+{k})");
            let atom = Atom::parse(&text, "weighted_controls", Default::default()).unwrap();
            (*converter.coefficient(&atom).unwrap()).clone()
        };

        // Sparse: one heavy rich output among 70 heavy trivial outputs. Only
        // the rich output reaches the 113 retained edges, so even priced as
        // heavy visits the forward bound stays below half the backward work.
        let mut sparse = (700..770)
            .map(|n| (i(n), BTreeMap::from([(i(n), weight(n as usize))])))
            .collect::<BTreeMap<_, _>>();
        sparse.insert(rich.clone(), BTreeMap::from([(rich.clone(), weight(1))]));
        let direction = weighted_direction(&expander, &sparse);
        assert!(
            matches!(
                direction,
                Direction::Forward(ForwardReason::RelativeProducts(_))
            ),
            "{direction:?}"
        );
        let rows = assert_weighted_traversals_agree(&reduction, &sparse);
        assert_eq!(rows[&rich].keys().collect::<Vec<_>>(), [&residual]);
        assert_eq!(
            coefficient_atom(&rows[&rich][&residual]),
            coefficient_atom(&expander.field.mul(&weight(1), &expander.field.one())) * Atom::num(3)
        );

        // Dense: 71 heavy outputs of the same rich start keep backward.
        let dense = (0..71)
            .map(|k| {
                (
                    i(800 + k),
                    BTreeMap::from([(rich.clone(), weight(k as usize + 1))]),
                )
            })
            .collect::<BTreeMap<_, _>>();
        assert!(weighted_direction(&expander, &dense).is_backward());
        let rows = assert_weighted_traversals_agree(&reduction, &dense);
        assert!(rows.values().all(|row| row.keys().eq([&residual])));
    }

    /// Run the adaptive planner on weighted inputs and return its direction
    /// with the test meter's reading, after checking the published limits:
    /// all word operations, the refinement within its allowance, and the
    /// simultaneously live bitset words.
    fn metered_direction(
        reduction: &Reduction,
        inputs: &BTreeMap<Integral, Terms>,
    ) -> (Direction, substitution::meter::Reading) {
        use substitution::{MAX_LIVE_WORDS, MAX_WORD_OPERATIONS, meter};
        let context = RunContext::default();
        let expander = Expander::new(reduction, &context).unwrap();
        let roots = inputs
            .values()
            .flat_map(Terms::keys)
            .cloned()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let (order, retained) = expander.plan(&roots, 1).unwrap();
        let terminals = retained
            .iter()
            .filter(|node| !reduction.rules.contains_key(*node))
            .count();
        let plan = AdaptivePlan {
            rules: &reduction.rules,
            roots: &roots,
            order: &order,
            retained: &retained,
            terminals,
            weighted: Some(inputs),
            cancellation: &context.cancellation,
        };
        meter::reset();
        let direction = plan.direction().unwrap();
        let reading = meter::read();
        assert!(reading.words <= MAX_WORD_OPERATIONS, "{reading:?}");
        assert!(reading.peak_live_words <= MAX_LIVE_WORDS, "{reading:?}");
        if let Some((before, allowance)) = reading.refinement {
            assert!(
                before.saturating_add(allowance) <= MAX_WORD_OPERATIONS,
                "{reading:?}"
            );
            assert!(reading.words - before <= allowance, "{reading:?}");
        }
        (direction, reading)
    }

    fn unit_and_x(reduction: &Reduction, name: &str) -> (Coefficient, Coefficient) {
        let context = RunContext::default();
        let mut expander = Expander::new(reduction, &context).unwrap();
        let x = Atom::parse(name, "planner_limits", Default::default()).unwrap();
        let heavy = (*expander.coefficient(&x).unwrap()).clone();
        assert!(!heavy.is_constant());
        (expander.field.one(), heavy)
    }

    /// `2 -> 1`, a discarded node `0 -> -1 .. -children`, and `outputs` rows:
    /// the first also starts at 0, the last starts at 2 with weight `x`, every
    /// other row starts at the terminal 1.
    fn discarded_order_case(children: i16, outputs: i16) -> (Reduction, BTreeMap<Integral, Terms>) {
        let i = |n| Integral(vec![n]);
        let x = Atom::var(symbol!("planner_limits::x"));
        let mut reduction = Reduction::default();
        reduction
            .rules
            .insert(i(2), BTreeMap::from([(i(1), x.clone())]));
        reduction.rules.insert(
            i(0),
            (1..=children).map(|n| (i(-n), Atom::num(1))).collect(),
        );
        let (one, heavy) = unit_and_x(&reduction, "planner_limits::x");
        let mut inputs = BTreeMap::new();
        for k in 0..outputs {
            let mut seeds = Terms::new();
            if k + 1 == outputs {
                seeds.insert(i(2), heavy.clone());
            } else {
                seeds.insert(i(1), one.clone());
            }
            if k == 0 {
                seeds.insert(i(0), one.clone());
            }
            inputs.insert(Integral(vec![1, k]), seeds);
        }
        (reduction, inputs)
    }

    #[test]
    fn weighted_refinement_stays_within_the_word_budget_over_discarded_nodes() {
        // Review finding 1: 32,003 ordered nodes, two retained, 16,384 outputs
        // in 256 batches. Masks cover only the retained nodes, and a heavy
        // mask is used only in the batch with the heavy start.
        let (reduction, inputs) = discarded_order_case(32_000, 16_384);
        let (direction, reading) = metered_direction(&reduction, &inputs);
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = direction else {
            panic!("unexpected direction: {direction:?}");
        };
        assert_eq!(work.backward_products, 16_385);
        assert_eq!(work.forward_products_bound, 6);
        let (before, _) = reading.refinement.expect("refinement ran");
        assert!(reading.words - before < 200_000, "{reading:?}");

        let (reduction, inputs) = discarded_order_case(30_000, 12_800);
        let (direction, reading) = metered_direction(&reduction, &inputs);
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = direction else {
            panic!("unexpected direction: {direction:?}");
        };
        assert_eq!(work.backward_products, 12_801);
        assert_eq!(work.forward_products_bound, 6);
        let (before, _) = reading.refinement.expect("refinement ran");
        assert!(reading.words - before < 200_000, "{reading:?}");
    }

    /// A chain `c_L -> ... -> c_1 -> t` of retained nodes. One light output
    /// starts at the top, the first output of every batch starts at `c_1`
    /// with weight `x`, and the others start at the terminal `t`.
    fn retained_chain_case(length: i16, outputs: i16) -> (Reduction, BTreeMap<Integral, Terms>) {
        let i = |n| Integral(vec![n]);
        let x = Atom::var(symbol!("planner_limits::y"));
        let mut reduction = Reduction::default();
        reduction.rules.insert(i(2), BTreeMap::from([(i(1), x)]));
        for k in 3..=length + 1 {
            reduction
                .rules
                .insert(i(k), BTreeMap::from([(i(k - 1), Atom::num(1))]));
        }
        let (one, heavy) = unit_and_x(&reduction, "planner_limits::y");
        let mut inputs = BTreeMap::new();
        for k in 0..outputs {
            let seeds = if k == 1 {
                BTreeMap::from([(i(length + 1), one.clone())])
            } else if k % 64 == 0 {
                BTreeMap::from([(i(2), heavy.clone())])
            } else {
                BTreeMap::from([(i(1), one.clone())])
            };
            inputs.insert(Integral(vec![1, k]), seeds);
        }
        (reduction, inputs)
    }

    #[test]
    fn weighted_pricing_yields_to_unpriced_reach_at_the_word_budget() {
        use substitution::HEAVY_WEIGHT_PRODUCTS as HEAVY;
        // Small chain: pricing fits. The top output visits 2,000 edges and
        // each of the 47 heavy outputs one edge.
        let (reduction, inputs) = retained_chain_case(2_000, 3_000);
        let (direction, _) = metered_direction(&reduction, &inputs);
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = direction else {
            panic!("unexpected direction: {direction:?}");
        };
        assert_eq!(work.forward_products_bound, 2_000 + 47 * HEAVY);

        // 12,001 retained nodes in 282 batches: unpriced reach is bounded by
        // about 10.2 million word operations and pricing by about as many
        // again, more than the allowance of 15.9 million, so the planner
        // keeps the unpriced decision and bound. Every batch still clears and
        // reads each retained mask.
        let (reduction, inputs) = retained_chain_case(12_000, 18_000);
        let (direction, reading) = metered_direction(&reduction, &inputs);
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = direction else {
            panic!("unexpected direction: {direction:?}");
        };
        assert_eq!(work.forward_products_bound, 12_000 + 282);
        let (before, allowance) = reading.refinement.expect("refinement ran");
        assert!(reading.words - before > 282 * 2 * 12_001, "{reading:?}");
        assert!(allowance < 2 * 10_000_000);

        // 20,001 retained nodes in 469 batches: even unpriced reach exceeds
        // the allowance, so the refinement declines and backward remains.
        let (reduction, inputs) = retained_chain_case(20_000, 30_000);
        let (direction, reading) = metered_direction(&reduction, &inputs);
        assert!(direction.is_backward(), "{direction:?}");
        let (before, _) = reading.refinement.expect("refinement considered");
        assert!(reading.words - before < 100, "{reading:?}");
    }

    #[test]
    fn classification_of_wide_single_term_weights_is_charged() {
        let i = |n| Integral(vec![n]);
        let x = Atom::var(symbol!("planner_limits::z"));
        let mut reduction = Reduction::default();
        reduction.rules.insert(i(2), BTreeMap::from([(i(1), x)]));
        let (one, rational) = unit_and_x(&reduction, "planner_limits::z/(planner_limits::z+1)");
        assert_eq!(rational.constant_check_work(), 1);
        // One numerator monomial in 4,096 variables: is_constant may scan
        // every exponent.
        let variables: Arc<Vec<PolyVariable>> = Arc::new(
            (0..4096)
                .map(|k| {
                    PolyVariable::Symbol(
                        Atom::parse(
                            &format!("planner_limits::w{k}"),
                            "planner_limits",
                            Default::default(),
                        )
                        .unwrap()
                        .get_symbol()
                        .unwrap(),
                    )
                })
                .collect(),
        );
        let mut numerator =
            symbolica::poly::polynomial::MultivariatePolynomial::<IntegerRing, u16>::new(
                &Z, None, variables,
            );
        let mut exponents = vec![0u16; 4096];
        exponents[4095] = 1;
        numerator.append_monomial(Integer::one(), &exponents);
        let wide = Coefficient::from_num_den(numerator.clone(), numerator.one());
        assert!(!wide.is_constant());
        assert_eq!(wide.constant_check_work(), 4096);
        // 4,000 wide weights on the terminal reach no edge; their
        // classification alone would exceed the word budget, so pricing is
        // skipped and the unpriced bound of the single light output remains.
        let mut inputs =
            BTreeMap::from([(Integral(vec![1, 0]), BTreeMap::from([(i(2), one.clone())]))]);
        for k in 1..=4_000 {
            inputs.insert(Integral(vec![1, k]), BTreeMap::from([(i(1), wide.clone())]));
        }
        let (direction, reading) = metered_direction(&reduction, &inputs);
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = direction else {
            panic!("unexpected direction: {direction:?}");
        };
        assert_eq!(work.forward_products_bound, 1);
        assert!(reading.words > 4_096, "{reading:?}");
    }

    #[test]
    fn terminal_bitsets_are_released_before_the_refinement_masks() {
        use substitution::MAX_LIVE_WORDS;
        // Review finding 2: 8,000 terminals (125 words per row), 8,001
        // distinct seed rows that stay live through weighted assembly, and a
        // discarded node with 23,998 children (32,000 ordered nodes).
        let i = |n| Integral(vec![n]);
        let x = Atom::var(symbol!("planner_limits::v"));
        let mut reduction = Reduction::default();
        reduction.rules.insert(i(8001), BTreeMap::from([(i(1), x)]));
        reduction
            .rules
            .insert(i(0), (1..=23_998).map(|n| (i(-n), Atom::num(1))).collect());
        let (one, heavy) = unit_and_x(&reduction, "planner_limits::v");
        let mut inputs = BTreeMap::new();
        for node in 1..=8001 {
            let weight = if node == 8001 { &heavy } else { &one };
            let mut seeds = BTreeMap::from([(i(node), weight.clone())]);
            if node == 1 {
                seeds.insert(i(0), one.clone());
            }
            inputs.insert(Integral(vec![1, node]), seeds);
        }
        let (direction, reading) = metered_direction(&reduction, &inputs);
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = direction else {
            panic!("unexpected direction: {direction:?}");
        };
        assert_eq!(work.backward_products, 8_002);
        assert_eq!(work.peak_live_entries, 16_003);
        assert_eq!(work.forward_products_bound, 6);
        // 8,001 rows of 125 words plus the assembly scratch row; the masks
        // (two words per retained node) are allocated only after release.
        assert_eq!(reading.peak_live_words, 8_001 * 125 + 125);
        assert!(reading.peak_live_words + 2 * 32_000 > MAX_LIVE_WORDS);

        // Row by row: 8,200 live terminal rows of 129 words exceed the limit
        // at row 8,129, which is refused before allocating it.
        let reduction = Reduction::default();
        let one = Expander::new(&reduction, &RunContext::default())
            .unwrap()
            .field
            .one();
        let inputs = (1..=8_200)
            .map(|n| (Integral(vec![1, n]), BTreeMap::from([(i(n), one.clone())])))
            .collect::<BTreeMap<_, _>>();
        let (direction, reading) = metered_direction(&reduction, &inputs);
        assert!(
            matches!(direction, Direction::Forward(ForwardReason::BitsetLimit)),
            "{direction:?}"
        );
        assert_eq!(reading.peak_live_words, (MAX_LIVE_WORDS / 129) * 129);
        assert!(reading.refinement.is_none());
    }

    /// The review's all-light boundary: `2 -> 1`, 4,018 outputs (every 64th
    /// starts at 2, the others at the terminal 1), and unit weights on a map of
    /// 3,977 variables, so each classification may scan 3,977 exponents.
    fn wide_unit_weight_case() -> (Reduction, BTreeMap<Integral, Terms>) {
        let i = |n| Integral(vec![n]);
        let sum = (0..3977)
            .map(|k| format!("planner_wide::s{k}"))
            .collect::<Vec<_>>()
            .join("+");
        let mut reduction = Reduction::default();
        reduction.rules.insert(
            i(2),
            BTreeMap::from([(
                i(1),
                Atom::parse(&sum, "planner_wide", Default::default()).unwrap(),
            )]),
        );
        let one = Expander::new(&reduction, &RunContext::default())
            .unwrap()
            .field
            .one();
        assert_eq!(one.constant_check_work(), 3977);
        let inputs = (0..4018)
            .map(|k: i16| {
                let start = if k % 64 == 0 { i(2) } else { i(1) };
                (Integral(vec![1, k]), BTreeMap::from([(start, one.clone())]))
            })
            .collect();
        (reduction, inputs)
    }

    #[test]
    fn pricing_table_work_is_charged_at_the_word_budget() {
        use substitution::MAX_WORD_OPERATIONS;
        let (reduction, inputs) = wide_unit_weight_case();
        let (direction, reading) = metered_direction(&reduction, &inputs);
        let Direction::Forward(ForwardReason::RelativeProducts(work)) = direction else {
            panic!("unexpected direction: {direction:?}");
        };
        assert_eq!(work.backward_products, 4_019);
        assert_eq!(work.forward_products_bound, 63);

        // Independent model. Order [1, 2], both retained; 4,018 starts in 63
        // batches; one raw edge; one terminal word.
        let (order, retained, starts, batches, raw_edges) = (2, 2, 4_018, 63, 1);
        let planning = (starts + raw_edges) + 2 * (retained + starts);
        let unpriced_bound = order + retained + batches * (2 * retained + raw_edges) + starts;
        // The pre-pass may use what is left after reserving one flag write
        // and one flag read per batch; each retained start costs one visit
        // and 3,977 exponents.
        let allowance = MAX_WORD_OPERATIONS - planning - unpriced_bound - 2 * batches;
        let classified = allowance / (1 + 3977);
        assert_eq!(classified, 4_017);
        assert_eq!(reading.classified, classified);
        // The next start's visit still fits, its classification does not.
        assert!(allowance % (1 + 3977) >= 1);
        let visits = classified + 1;
        // Unpriced reach as executed: index scan, mask creation, 62 clears
        // and 63 reads of both masks, one edge visit per batch, start writes.
        let unpriced =
            order + retained + (batches - 1) * retained + batches * retained + batches + starts;
        // One flag write per completed batch; pricing stays off, so no reads.
        let flags = classified / 64;
        let expected = planning + unpriced + visits + classified * 3977 + flags;
        assert_eq!(reading.refinement.map(|(before, _)| before), Some(planning));
        assert_eq!(reading.words, expected, "{reading:?}");
        assert!(expected <= MAX_WORD_OPERATIONS);
    }

    #[test]
    fn pricing_prepass_observes_cancellation_between_outputs() {
        use substitution::meter;
        let (reduction, inputs) = wide_unit_weight_case();
        let (_, reading) = metered_direction(&reduction, &inputs);
        let (before, _) = reading.refinement.expect("refinement ran");
        let context = RunContext::default();
        let expander = Expander::new(&reduction, &context).unwrap();
        let roots = inputs
            .values()
            .flat_map(Terms::keys)
            .cloned()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let (order, retained) = expander.plan(&roots, 1).unwrap();
        let plan = AdaptivePlan {
            rules: &reduction.rules,
            roots: &roots,
            order: &order,
            retained: &retained,
            terminals: 1,
            weighted: Some(&inputs),
            cancellation: &context.cancellation,
        };
        // Cancel during the first classification of the pricing pre-pass,
        // after the index scan and the first start visit.
        let start = before + order.len() + retained.len() + 1;
        meter::reset();
        meter::cancel_at(start + 1, context.cancellation.clone());
        assert!(matches!(plan.direction(), Err(Error::Cancelled)));
        let words = meter::read().words;
        assert!(words >= start, "{words}");
        // At most the classification under way completes, not 4,018 of them.
        assert!(words < start + 2 * 3978, "{words}");
    }

    #[test]
    fn ranked_forward_rows_match_the_full_scan_with_nested_weighted_seeds() {
        let i = |n| Integral(vec![n]);
        let x = Atom::var(symbol!("ranked_forward_rows::x"));
        let reduction = Reduction {
            rules: BTreeMap::from([
                (
                    i(20),
                    BTreeMap::from([(i(0), x.clone()), (i(1), x.clone())]),
                ),
                (i(21), BTreeMap::from([(i(1), Atom::num(2))])),
                (i(30), BTreeMap::from([(i(20), Atom::num(-1)), (i(21), x)])),
                (i(31), BTreeMap::from([(i(2), Atom::num(3))])),
            ]),
            ..Default::default()
        };
        let context = RunContext::default();
        let mut expander = Expander::new(&reduction, &context).unwrap();
        let (order, retained) = expander.plan(&[i(30), i(31)], 1).unwrap();
        let plan = ForwardPlan::new(&reduction.rules, &order, &retained, &context).unwrap();
        let one = expander.field.one();
        let rows = [
            BTreeMap::from([(i(20), one.clone()), (i(30), one.clone())]),
            BTreeMap::from([(i(0), one.clone()), (i(31), one)]),
        ];

        for seeds in &rows {
            let expected = expander.expand_forward(seeds, &order, &retained).unwrap();
            assert_eq!(expander.expand_forward_row(seeds, &plan).unwrap(), expected);
        }
        assert_eq!(
            expander
                .expand_forward_row(&rows[0], &plan)
                .unwrap()
                .keys()
                .cloned()
                .collect::<Vec<_>>(),
            [i(1)]
        );
        context.cancellation.cancel();
        assert!(matches!(
            expander.expand_forward_row(&Terms::new(), &plan),
            Err(Error::Cancelled)
        ));
    }

    #[test]
    fn guard_compaction_preserves_distinct_polynomials_across_batches() {
        let x = Atom::var(symbol!("guard_compaction::x"));
        let y = Atom::var(symbol!("guard_compaction::y"));
        let mut guards = vec![x.clone(), &x + &y, x.clone(), y.clone()];
        let mut expected = guards.clone();
        let mut next = guards.len();
        compact_guards(&mut guards, &mut next);
        assert_eq!(guards.len(), 3);
        assert_eq!(next, GUARD_BATCH + 3);

        let additional = [&x - &y, y, &x + 1];
        guards.extend(additional.iter().cloned().cycle().take(GUARD_BATCH));
        expected.extend(additional);
        compact_guards(&mut guards, &mut next);
        expected.sort();
        expected.dedup();
        assert_eq!(guards, expected);
        assert_eq!(next, GUARD_BATCH + expected.len());
    }

    #[test]
    fn many_rational_dependency_paths_cancel_exactly() {
        let root = Integral(vec![1]);
        let terminal = Integral(vec![1000]);
        let mut reduction = Reduction::default();
        let mut row = BTreeMap::from([(terminal.clone(), Atom::num((7, 3)))]);
        for k in 1..=32 {
            let denominator = parse!("native_sum::x") + Atom::num(k);
            for (offset, sign) in [(1, 1), (33, -1)] {
                let intermediate = Integral(vec![(offset + k) as i16]);
                row.insert(intermediate.clone(), Atom::num(sign) / &denominator);
                reduction.rules.insert(
                    intermediate,
                    BTreeMap::from([(terminal.clone(), Atom::num(1))]),
                );
            }
        }
        reduction.rules.insert(root.clone(), row);
        reduction.residuals.push(terminal.clone());
        let context = RunContext::default();
        let result = Expander::new(&reduction, &context)
            .unwrap()
            .expand(&root)
            .unwrap();
        assert_eq!(result.len(), 1);
        assert!(
            (coefficient_atom(&result[&terminal]) - Atom::num((7, 3)))
                .together()
                .cancel()
                .is_zero()
        );
    }

    #[test]
    fn forward_substitution_cancels_shared_dependencies_and_rejects_cycles() {
        let i = |n| Integral(vec![n]);
        let mut reduction = Reduction {
            rules: BTreeMap::from([
                (
                    i(1),
                    BTreeMap::from([(i(2), parse!("x")), (i(3), Atom::num(1))]),
                ),
                (i(2), BTreeMap::from([(i(4), parse!("x+1"))])),
                (
                    i(3),
                    BTreeMap::from([(i(4), parse!("-x*(x+1)")), (i(5), Atom::num(1))]),
                ),
                (i(4), BTreeMap::from([(i(6), parse!("1/(x+1)"))])),
            ]),
            residuals: vec![i(5), i(6)],
            ..Default::default()
        };
        let context = RunContext::default();
        let actual = Expander::new(&reduction, &context)
            .unwrap()
            .expand(&i(1))
            .unwrap();
        let actual: LinearCombination = actual
            .iter()
            .map(|(i, c)| (i.clone(), coefficient_atom(c)))
            .collect();
        assert_eq!(actual, BTreeMap::from([(i(5), Atom::num(1))]));
        assert_eq!(actual, reduction.expand(&i(1)).unwrap());
        reduction
            .rules
            .insert(i(5), BTreeMap::from([(i(1), Atom::num(1))]));
        assert!(matches!(
            Expander::new(&reduction, &context).unwrap().expand(&i(1)),
            Err(Error::IncompleteReduction(_))
        ));
    }
    #[test]
    fn forward_rows_shared_with_idle_workers_equal_the_serial_rows() {
        // A layered DAG whose 32 roots expand through shared dependencies to
        // 20 terminals, with coefficients in `x`.
        let i = |n: i16| Integral(vec![n]);
        let rules = (0..60)
            .map(|n| {
                let terms = BTreeMap::from([
                    (i(n + 1), parse!(format!("{}/{}", n + 1, n + 2))),
                    (
                        i((n + 7).min(60 + n % 20)),
                        parse!(format!("{}/{}", 2 * n + 1, n + 3)),
                    ),
                    (i(60 + n % 20), parse!(format!("x-{n}"))),
                ]);
                (i(n), terms)
            })
            .collect();
        let reduction = Reduction {
            rules,
            residuals: (60..80).map(i).collect(),
            ..Default::default()
        };
        let roots = (0..32).map(i).collect::<Vec<_>>();
        let rows = |context: &RunContext| {
            let mut expander = Expander::new(&reduction, context).unwrap();
            let (order, retained) = expander.plan(&roots, 0).unwrap();
            let rows = expander
                .expand_fresh_rows(
                    &roots,
                    &order,
                    &retained,
                    Direction::Forward(ForwardReason::TerminalLimit),
                )
                .unwrap();
            rows.into_iter()
                .map(|(root, terms)| {
                    let terms = terms
                        .iter()
                        .map(|(i, c)| (i.clone(), coefficient_atom(c)))
                        .collect::<LinearCombination>();
                    (root, terms)
                })
                .collect::<Vec<_>>()
        };
        let serial = rows(&RunContext::default());
        assert_eq!(serial.len(), 32);
        assert!(serial.iter().all(|(_, terms)| terms.len() == 20));
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(4)
                .build()
                .unwrap(),
        );
        let dags = Arc::new(crate::reduction::SymbolicDags::with_helpers(
            1,
            usize::MAX,
            3,
        ));
        dags.attach_pool(&pool);
        let shared = rows(&RunContext::default().with_symbolic_dags(&dags));
        assert!(
            dags.board()
                .helped
                .load(std::sync::atomic::Ordering::Relaxed)
                > 0
        );
        assert_eq!(shared, serial);
    }
    #[test]
    fn filtered_substitution_preserves_all_paths_to_selected_sectors() {
        let target = Integral(vec![1, 1]);
        let low = Integral(vec![1, 0]);
        let high = Integral(vec![2, 1]);
        let child = Integral(vec![1, 2]);
        let reduction = Reduction {
            rules: BTreeMap::from([
                (
                    target.clone(),
                    BTreeMap::from([
                        (child.clone(), parse!("x")),
                        (low.clone(), parse!("1/(1+x^2)")),
                    ]),
                ),
                (
                    child,
                    BTreeMap::from([(high.clone(), parse!("1/x")), (low.clone(), parse!("x"))]),
                ),
            ]),
            residuals: vec![low.clone(), high.clone()],
            ..Default::default()
        };
        let context = RunContext::default();
        let mut expander = Expander::new(&reduction, &context).unwrap();
        let full = expander.expand(&target).unwrap();
        let filtered = expander.expand_filtered(&target, 2).unwrap();
        assert_eq!(filtered.len(), 1);
        assert_eq!(coefficient_atom(&filtered[&high]), Atom::num(1));
        assert_eq!(
            coefficient_atom(&filtered[&high]),
            coefficient_atom(&full[&high])
        );
        assert!(
            (coefficient_atom(&full[&low]) - parse!("x^2+1/(1+x^2)"))
                .together()
                .cancel()
                .is_zero()
        );
    }

    #[test]
    fn factored_envelope_guards_match_expanded_denominator_degenerate_fibers() {
        let eps = symbol!("factored_guard_test::eps");
        let expanded = parse!("(2*factored_guard_test::eps - 1)^2 * (factored_guard_test::eps + factored_guard_test::x) * (3*factored_guard_test::eps + 2)");
        let factors = [
            parse!("2*factored_guard_test::eps - 1"),
            parse!("factored_guard_test::eps + factored_guard_test::x"),
            parse!("3*factored_guard_test::eps + 2"),
        ];
        // Degenerate fibers where any factor vanishes identically in x.
        for bad in [Rational::from((1, 2)), Rational::from((-2, 3))] {
            let fiber = EpsilonFiber {
                symbol: eps,
                value: bad,
            };
            let expanded_err = specialize_guard(&expanded, &fiber).unwrap_err();
            assert!(is_degenerate_fiber(&expanded_err));
            assert!(
                factors
                    .iter()
                    .any(|f| specialize_guard(f, &fiber).is_err_and(|e| is_degenerate_fiber(&e)))
            );
        }
        // Regular fiber: both succeed and emit nonconstant factors in x with
        // the exact same vanishing point x = -1/5.
        let fiber = EpsilonFiber {
            symbol: eps,
            value: Rational::from((1, 5)),
        };
        let expanded_ok = specialize_guard(&expanded, &fiber).unwrap();
        let factored_ok: Vec<Atom> = factors
            .iter()
            .flat_map(|f| specialize_guard(f, &fiber).unwrap())
            .collect();
        assert_eq!(expanded_ok.len(), 1);
        assert_eq!(factored_ok.len(), 1);
        let at_root = |a: &Atom| {
            substitute(
                a,
                &BTreeMap::from([(parse!("factored_guard_test::x"), parse!("-1/5"))]),
            )
            .is_zero()
        };
        assert!(at_root(&expanded_ok[0]));
        assert!(at_root(&factored_ok[0]));
        let at_other = |a: &Atom| {
            substitute(
                a,
                &BTreeMap::from([(parse!("factored_guard_test::x"), parse!("7"))]),
            )
            .is_zero()
        };
        assert!(!at_other(&expanded_ok[0]));
        assert!(!at_other(&factored_ok[0]));
    }

    #[test]
    fn streaming_insert_raw_batch_matches_convert_raw_bit_identically() {
        let family = IntegralFamily {
            name: "stream_convert_test".into(),
            loops: vec!["k1".into()],
            external: vec![],
            external_gram: vec![],
            propagators: vec![
                crate::Propagator::quadratic(&[1], &[], parse!("stream_convert_test::m"), &[])
                    .unwrap(),
            ],
            physical_propagators: 1,
            epsilon: symbol!("stream_convert_test::eps"),
            dimension: 4,
        };
        let converted = family.convert().unwrap();
        let vars: Vec<PolyVariable> = converted
            .reverse
            .keys()
            .map(|a| match a.as_view() {
                AtomView::Var(v) => PolyVariable::Symbol(v.get_symbol()),
                _ => unreachable!(),
            })
            .collect();
        let vars = Arc::new(vars);
        let coeff = |num: &str, den: &str| -> rustred::algebra::Coefficient {
            use symbolica::domains::rational_polynomial::FromNumeratorAndDenominator;
            let n = Atom::parse(num, "stream_convert_test", Default::default())
                .unwrap()
                .try_to_rational_polynomial(&Q, &Z, Some(vars.clone()))
                .unwrap()
                .numerator;
            let d = Atom::parse(den, "stream_convert_test", Default::default())
                .unwrap()
                .try_to_rational_polynomial(&Q, &Z, Some(vars.clone()))
                .unwrap()
                .numerator;
            rustred::algebra::Coefficient::from_num_den(n, d, &Z, true)
        };
        let d_var = converted.reverse.keys().next().unwrap().to_string();
        let m_var = converted.reverse.keys().nth(1).unwrap().to_string();
        let c1 = coeff(&format!("{d_var} + 1"), &format!("{d_var} - 2"));
        let c2 = coeff(&format!("-({d_var} + 1)"), &format!("{d_var} - 2"));
        let c3 = coeff(&format!("{m_var} + 3"), &format!("2*{m_var} + 1"));
        let c4 = coeff("5", "3");

        // Unsorted targets, duplicate targets (testing last-writer semantics and
        // identical `RuleIndex` numbering; earlier duplicates use constant `c4`
        // so `collect_guards = true` agrees with `convert_raw`), unsorted RHS,
        // duplicate RHS powers (some cancelling to zero, also across pieces),
        // zero-sector term whose denominator still guards, and long rules that
        // span pieces.
        let mut raw_rules = Vec::new();
        for k in (2i16..2102).rev() {
            if k % 300 == 7 {
                // A long rule: duplicate powers far apart, one pair cancelling.
                raw_rules.push(parametric::memo::RawRule {
                    target: [k],
                    rhs: (0..400i16)
                        .map(|i| match i % 4 {
                            0 => ([k - 1 - i % 50], c1.clone()),
                            1 => ([k - 1 - i % 70], c3.clone()),
                            2 => ([k - 1 - i % 50], c2.clone()),
                            _ => ([i % 3], c4.clone()),
                        })
                        .collect(),
                });
                continue;
            }
            if k % 250 == 0 {
                raw_rules.push(parametric::memo::RawRule {
                    target: [k],
                    rhs: vec![([k - 1], c4.clone())],
                });
            }
            raw_rules.push(parametric::memo::RawRule {
                target: [k],
                rhs: vec![
                    ([k - 1], c1.clone()),
                    ([1], c3.clone()),
                    ([k - 1], if k % 5 == 0 { c2.clone() } else { c4.clone() }),
                    ([0], c3.clone()),
                    ([2], c4.clone()),
                ],
            });
        }
        let batch = parametric::memo::RawBatch {
            rules: raw_rules,
            residuals: vec![[1]],
        };
        let zero_set: ahash::HashSet<[bool; 1]> = [[false]].into_iter().collect();

        // Reference: serial convert_raw + FrontierCache::insert_rules.
        let ref_converted = convert_raw(&batch, &converted, &zero_set);
        let mut ref_result = Reduction::default();
        ref_result.residuals.extend(ref_converted.residuals);
        let mut ref_cache = FrontierCache {
            index: Some(rule_index::RuleIndex::new(&BTreeMap::new())),
            ..Default::default()
        };
        let ref_visited: BTreeSet<[i16; 1]> = batch.rules.iter().map(|r| r.target).collect();
        ref_cache.insert_rules(&mut ref_result, ref_converted.rules);
        let mut ref_guards = ref_converted.nonzero_conditions;
        ref_guards.sort_unstable();
        ref_guards.dedup();

        // Streaming on 1 and 4 workers (helpers of a private count), the
        // rules in pieces of the production weight (many rules a piece) and
        // of small weights (a rule spanning pieces).
        let helpers: &'static std::sync::atomic::AtomicUsize =
            Box::leak(Box::new(std::sync::atomic::AtomicUsize::new(0)));
        envelope::HELPER_POOL.set(Some((helpers, 3)));
        for (workers, piece) in [(1usize, None), (4, None), (1, Some(8)), (4, Some(8)), (4, Some(64)), (4, Some(1000))] {
            PIECE.set(piece);
            let mut copy = parametric::memo::RawBatch {
                rules: batch
                    .rules
                    .iter()
                    .map(|r| parametric::memo::RawRule {
                        target: r.target,
                        rhs: r.rhs.clone(),
                    })
                    .collect(),
                residuals: batch.residuals.clone(),
            };
            let mut res = Reduction::default();
            let mut cache = FrontierCache {
                index: Some(rule_index::RuleIndex::new(&BTreeMap::new())),
                ..Default::default()
            };
            let mut visited = BTreeSet::new();
            insert_raw_batch(
                &mut copy,
                true,
                &converted,
                &zero_set,
                &mut res,
                &mut cache,
                &mut visited,
                workers,
                &RunContext::default(),
            )
            .unwrap();
            assert_eq!(helpers.load(std::sync::atomic::Ordering::SeqCst), 0);
            assert!(copy.rules.is_empty());
            assert_eq!(visited, ref_visited);
            assert_eq!(res.residuals, ref_result.residuals);
            res.nonzero_conditions.sort_unstable();
            res.nonzero_conditions.dedup();
            assert_eq!(res.nonzero_conditions, ref_guards);
            assert!(cache.index.as_ref().unwrap().same(ref_cache.index.as_ref().unwrap()));
        }

        PIECE.set(None);

        // A cancelled context stops the call and returns its helpers.
        let cancelled = RunContext::default();
        cancelled.cancellation.cancel();
        for (workers, take) in [(1usize, 32), (4, 32), (4, usize::MAX)] {
            PIECE.set(Some(8));
            let mut copy = parametric::memo::RawBatch {
                rules: batch
                    .rules
                    .iter()
                    .take(take)
                    .map(|r| parametric::memo::RawRule {
                        target: r.target,
                        rhs: r.rhs.clone(),
                    })
                    .collect(),
                residuals: Vec::new(),
            };
            let mut res = Reduction::default();
            let mut cache = FrontierCache {
                index: Some(rule_index::RuleIndex::new(&BTreeMap::new())),
                ..Default::default()
            };
            let mut visited = BTreeSet::new();
            let err = insert_raw_batch(
                &mut copy,
                true,
                &converted,
                &zero_set,
                &mut res,
                &mut cache,
                &mut visited,
                workers,
                &cancelled,
            )
            .unwrap_err();
            assert!(matches!(err, Error::Cancelled), "expected Cancelled, got {err:?}");
            assert_eq!(helpers.load(std::sync::atomic::Ordering::SeqCst), 0);
        }
        PIECE.set(None);

        // Also check non-indexed (`index: None`) mode produces identical BTreeMaps.
        let mut copy = parametric::memo::RawBatch {
            rules: batch
                .rules
                .iter()
                .map(|r| parametric::memo::RawRule {
                    target: r.target,
                    rhs: r.rhs.clone(),
                })
                .collect(),
            residuals: batch.residuals.clone(),
        };
        let mut res = Reduction::default();
        let mut cache = FrontierCache::default();
        let mut visited = BTreeSet::new();
        insert_raw_batch(
            &mut copy,
            true,
            &converted,
            &zero_set,
            &mut res,
            &mut cache,
            &mut visited,
            4,
            &RunContext::default(),
        )
        .unwrap();
        assert_eq!(visited, ref_visited);
        assert_eq!(res.rules, ref_cache.index.as_ref().unwrap().to_rules());
        let _ = ref_visited.len();
        envelope::HELPER_POOL.set(None);
    }
}
