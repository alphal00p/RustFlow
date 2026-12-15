mod fallback;
mod litered_backend;
pub use fallback::FallbackBackend;
pub use litered_backend::{LiteRedBackendOptions, LiteRedRustRedBackend};
mod native_provider;
mod native_seeds;
pub use native_provider::{NativeIdentityProvider, ProvidedRustRedBackend};
mod scoped_tables;
mod sibling_help;
pub(crate) use native_seeds::ResolvedIdentityBank;
pub use native_seeds::{NativeIdentityBank, NativeIdentityLimits, SeededRustRedBackend};
pub(crate) use sibling_help::{SiblingBoard, map_until_failure};
mod symbolic_dag;
mod table_graph;
pub use scoped_tables::ScopedTableBackend;
#[cfg(test)]
pub(crate) use symbolic_dag::BUSY_SHARED_GRAPH;
pub(crate) use symbolic_dag::{
    DagBackend, is_busy_shared_graph, trim_allocator, with_busy_deferral,
};
#[doc(hidden)]
pub use symbolic_dag::{NativeDagProfile, SymbolicDags};

use crate::family::{eta_derivative, substitute};
use crate::{Error, Integral, IntegralFamily, Progress, Result, RunContext};
use std::collections::{BTreeMap, BTreeSet};
use symbolica::prelude::*;

pub use crate::family::LinearCombination;

#[derive(Clone, Debug, Default)]
pub struct Reduction {
    pub rules: BTreeMap<Integral, LinearCombination>,
    pub residuals: Vec<Integral>,
    pub nonzero_conditions: Vec<Atom>,
}

pub trait ReductionBackend: Send + Sync {
    fn identity(&self) -> String;

    /// Cut support is explicit. An uncut backend must never silently discard
    /// the integration measure or claim missing-cut sectors as ordinary masters.
    fn reduce_cut(
        &self,
        _family: &crate::cuts::CutFamily,
        _targets: &[Integral],
        _context: &RunContext,
    ) -> Result<Reduction> {
        Err(Error::Unsupported(
            "this reduction backend does not support cut families".into(),
        ))
    }

    fn reduce_cut_at_epsilon(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        epsilon: &Rational,
        context: &RunContext,
    ) -> Result<Reduction> {
        let mut result = self.reduce_cut(family, targets, context)?;
        let rules = BTreeMap::from([(
            Atom::var(family.family().epsilon),
            Atom::num(epsilon.clone()),
        )]);
        for terms in result.rules.values_mut() {
            for coefficient in terms.values_mut() {
                *coefficient = substitute(coefficient, &rules).together().cancel();
            }
        }
        for condition in &mut result.nonzero_conditions {
            *condition = substitute(condition, &rules).together().cancel();
        }
        Ok(result)
    }
    fn reduce_at_epsilon(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: &Rational,
        context: &RunContext,
    ) -> Result<Reduction> {
        let mut result = self.reduce(family, targets, context)?;
        let rules = BTreeMap::from([(Atom::var(family.epsilon), Atom::num(epsilon.clone()))]);
        for terms in result.rules.values_mut() {
            for coefficient in terms.values_mut() {
                *coefficient = substitute(coefficient, &rules).together().cancel();
            }
        }
        for condition in &mut result.nonzero_conditions {
            *condition = substitute(condition, &rules).together().cancel();
        }
        Ok(result)
    }

    fn reduce(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction>;

    /// The native policy for one shared raw symbolic-regulator search per
    /// family, replayed exactly on every sampled regulator fiber. Backends
    /// without one reduce every sample independently.
    #[doc(hidden)]
    fn native_dag_profile(&self) -> Option<NativeDagProfile<'_>> {
        None
    }
}

pub(crate) const DEFAULT_BACKWARD_FRONTIER: usize = 128;

#[derive(Clone, Debug)]
pub struct RustRedBackend {
    pub max_depth: u32,
    pub max_targets: usize,
    pub include_lorentz: bool,
    /// Above this frontier size, search a conservative dependency superset
    /// instead of materializing large temporary coefficients. Zero disables
    /// intermediate coefficient pruning; final reductions are always exact.
    pub max_exact_frontier: usize,
    /// Use backward substitution when at most this many terminal integrals
    /// remain. Larger values can expose cancellations earlier but retain more
    /// intermediate coefficient maps. Zero selects forward substitution for
    /// every nonempty terminal set. The default is 128. Use
    /// [Self::with_adaptive_substitution] for the graph CLI policy.
    pub max_backward_frontier: usize,
    /// Maximum number of concrete targets sharing one native exact replay.
    /// Smaller batches trade shared searches for smaller elimination systems.
    pub max_sector_batch: usize,
    /// Independent native batches run concurrently within each reduction call.
    /// Total concurrency can reach this times FlowOptions::workers.
    pub native_workers: usize,
    /// Use RustRed's exact factorized rational-polynomial coefficient field.
    /// This does not enable its experimental reconstruction feature.
    pub factorized: bool,
    /// Eliminate eligible massless two-point subloops with exact tensor rules.
    /// Every rule must decrease the same order used by the native IBP solver.
    pub bubble_subloops: bool,
    /// Reuse bounded exact index formulas, with generic numerator domains for
    /// four-line sectors and fixed-numerator rays elsewhere. Every specialization
    /// checks guards and descent; missing formulas fall back to concrete search.
    /// A reduction session can share successful fixed rays across native solves
    /// with identical sources and search domains, subject to a memory budget.
    /// Opt-in while benchmarked.
    pub parametric_rules: bool,
    /// Discover bounded routing symmetries and verify their exact numerator
    /// transport with RustRed. Only strictly descending rules are applied.
    pub symmetry_rules: bool,
    /// Optional restart checkpoints for completed native search work.
    pub checkpoints: Option<std::path::PathBuf>,
    /// Save completed batches at this interval, and on cancellation or search
    /// completion. Zero saves after every analytic rule or native batch.
    pub checkpoint_interval: std::time::Duration,
    /// Reduce each uncut native call's targets first over one bounded seed
    /// envelope, solved modulo a prime and replayed exactly, and start the
    /// level loop from the leaves the targets reduce onto instead of from the
    /// targets. Off by default; see [EnvelopeOptions].
    pub envelope: Option<EnvelopeOptions>,
}

/// A bounded closure ([RustRedBackend::envelope]). The seeds are every
/// nonzero subsector of the targets' sectors, with up to `dots` more dots and
/// `rank` more numerator powers than the targets have. The rules are exact:
/// every pivot the targets reach is eliminated again over rational functions
/// of the parameters and must agree with the modular elimination, otherwise
/// the envelope is declined and the level loop reduces the targets as
/// without it. Its leaves are searched by the level loop like any other
/// integral, so a box that is too small costs time, never correctness;
/// with `masters`, leaves inside the box are kept as masters instead.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EnvelopeOptions {
    /// Seed dots above the targets' largest number of dots.
    pub dots: u8,
    /// Seed numerator rank above the targets' largest rank.
    pub rank: u8,
    /// How often the box may grow by one dot or one rank when a leaf lies
    /// outside it, or on a nonzero face of it in one of the targets' own
    /// sectors.
    pub widenings: u8,
    /// A box with more equations than this is declined (the closure runs).
    /// Equations are seed rows (seeds times source rows); with symmetry
    /// routes a box also holds one route row per routed integral it meets,
    /// at most `max_equations` more, which decline the box only past that
    /// (`per_sector`: a widening or check is then not taken). A widening or
    /// check whose seed rows exceed it is not taken; only the first box
    /// declines the envelope.
    pub max_equations: usize,
    /// Solve the final box once more with one more dot, and keep the leaves
    /// strictly inside it (on no nonzero face, in any sector) that were
    /// leaves of the smaller box too and that symmetry does not map as
    /// masters, without the level loop's sector search. A leaf that a larger
    /// search would reduce then stays in the basis: the reduction and the
    /// flow remain exact, the basis is larger than it need be. Off by
    /// default.
    pub masters: bool,
    /// Bounds on dots and rank per sector: a box is widened only in the
    /// sectors of the leaves outside it or on a nonzero face of it (in any
    /// sector), the `masters` check adds its dot only in the leaves' sectors
    /// and their subsectors, and each later box eliminates only its new
    /// seeds' rows on top of the box before. The leaves and the target
    /// reductions are those of one elimination of the final box; the rules
    /// (its intermediate pivots) may differ. Off by default; off, the
    /// identity is unchanged.
    pub per_sector: bool,
    /// Rank outliers (`per_sector`): a tier of targets of the top rank (at
    /// least 2) is left to the level loop, tier by tier, when the tiers
    /// left are at most `outlier_targets` targets, or `outlier_per_mille`
    /// per mille of the targets if that is more, some target remains, and
    /// the box without the tier either fits `max_equations` where the box
    /// with it does not, or has at most half the equations of a box of at
    /// least `outlier_equations`. A few targets of a rank above the others
    /// raise every sector below them to it (`D0434::part0`: 1 rank-4 target
    /// of 711 raises its box from 264,200 equations to 724,325). The
    /// defaults (8, 20 and 400,000) are E2a's; `outlier_targets` and
    /// `outlier_per_mille` both 0 leave no target. Other values enter the
    /// identity.
    pub outlier_targets: usize,
    /// See `outlier_targets`.
    pub outlier_per_mille: usize,
    /// See `outlier_targets`.
    pub outlier_equations: usize,
}
impl Default for EnvelopeOptions {
    fn default() -> Self {
        Self {
            dots: 1,
            rank: 0,
            widenings: 0,
            max_equations: 8_000_000,
            masters: false,
            per_sector: false,
            outlier_targets: 8,
            outlier_per_mille: 20,
            outlier_equations: 400_000,
        }
    }
}
impl EnvelopeOptions {
    /// Stable cache and checkpoint identity fragment for this envelope configuration.
    pub(crate) fn identity_tag(&self) -> String {
        let mut tag = format!(
            "envelope-v1={},{},{},{}",
            self.dots, self.rank, self.widenings, self.max_equations
        );
        if self.masters {
            tag.push_str(",masters");
        }
        if self.per_sector {
            tag.push_str(",per-sector");
        }
        let defaults = Self::default();
        let outliers = (self.outlier_targets, self.outlier_per_mille, self.outlier_equations);
        if outliers != (defaults.outlier_targets, defaults.outlier_per_mille, defaults.outlier_equations) {
            tag.push_str(&format!(",outliers={},{},{}", outliers.0, outliers.1, outliers.2));
        }
        tag
    }
}
impl Default for RustRedBackend {
    fn default() -> Self {
        Self {
            max_depth: 2,
            max_targets: 4096,
            include_lorentz: false,
            max_exact_frontier: 512,
            max_backward_frontier: DEFAULT_BACKWARD_FRONTIER,
            max_sector_batch: usize::MAX,
            native_workers: 1,
            factorized: true,
            bubble_subloops: true,
            parametric_rules: false,
            symmetry_rules: false,
            checkpoints: None,
            checkpoint_interval: std::time::Duration::from_secs(60),
            envelope: None,
        }
    }
}

impl ReductionBackend for RustRedBackend {
    fn reduce_cut(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.reduce_native_with_cuts(family.family(), targets, None, context, Some(family))
    }
    fn reduce_cut_at_epsilon(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        epsilon: &Rational,
        context: &RunContext,
    ) -> Result<Reduction> {
        self.reduce_native_with_cuts(
            family.family(),
            targets,
            Some(epsilon),
            context,
            Some(family),
        )
    }
    fn identity(&self) -> String {
        let mut identity = format!(
            "rustred-exact:{}:{}:{}:{}:{}:{}:{}:{}:{}:{}",
            env!("RUSTRED_SOURCE_DIGEST"),
            env!("DEPENDENCY_SOURCE_DIGEST"),
            self.max_depth,
            self.max_targets,
            self.include_lorentz,
            self.factorized,
            self.max_exact_frontier,
            self.bubble_subloops,
            self.max_sector_batch,
            self.parametric_rules
        );
        // Runtime bridge capabilities are generated at build time and can
        // change even when the dependency source tree does not.
        identity.push_str(&format!(
            ":bridge-arities={:?}",
            rustred::compiled_runtime_arities()
        ));
        // Raw builds prune every frontier by its finite-field support.
        if self.max_exact_frontier > 0 {
            identity.push_str(":raw-frontier-support-v1");
        }
        if self.symmetry_rules {
            // Automorphisms (v1) plus sector-census routes.
            identity.push_str(":symmetry-v1:sector-routes-v1");
        }
        let parallel_sector_rows = crate::native::parallel_sector_rows();
        if parallel_sector_rows > 0 {
            identity.push_str(&format!(":parallel-sectors-v1={parallel_sector_rows}"));
        }
        if self.max_backward_frontier != DEFAULT_BACKWARD_FRONTIER {
            identity.push_str(&format!(
                ":backward-frontier-v1={}",
                self.max_backward_frontier
            ));
        }
        if let Some(envelope) = &self.envelope {
            identity.push(':');
            identity.push_str(&envelope.identity_tag());
        }
        identity
    }
    fn reduce_at_epsilon(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: &Rational,
        context: &RunContext,
    ) -> Result<Reduction> {
        self.reduce_native(family, targets, Some(epsilon), context)
    }
    fn reduce(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.reduce_native(family, targets, None, context)
    }
    fn native_dag_profile(&self) -> Option<NativeDagProfile<'_>> {
        self.dag_profile(self.terminal_limit())
    }
}
#[derive(Clone, Debug)]
struct AdaptiveRustRedBackend(RustRedBackend);

impl AdaptiveRustRedBackend {
    fn policy(&self) -> crate::native::ExactSubstitution {
        use crate::native::ExactSubstitution;
        if self.0.max_backward_frontier == DEFAULT_BACKWARD_FRONTIER {
            ExactSubstitution::Adaptive
        } else {
            self.0.terminal_limit()
        }
    }
}

impl ReductionBackend for AdaptiveRustRedBackend {
    fn identity(&self) -> String {
        let mut identity = self.0.identity();
        if self.0.factorized && self.policy() == crate::native::ExactSubstitution::Adaptive {
            identity.push_str(":backward-live-v3:exact-support-v2");
        }
        identity
    }

    fn reduce(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.0
            .reduce_native_with_policy(family, targets, None, context, None, self.policy())
    }

    fn reduce_at_epsilon(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: &Rational,
        context: &RunContext,
    ) -> Result<Reduction> {
        self.0.reduce_native_with_policy(
            family,
            targets,
            Some(epsilon),
            context,
            None,
            self.policy(),
        )
    }

    fn reduce_cut(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.0.reduce_native_with_policy(
            family.family(),
            targets,
            None,
            context,
            Some(family),
            self.policy(),
        )
    }

    fn reduce_cut_at_epsilon(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        epsilon: &Rational,
        context: &RunContext,
    ) -> Result<Reduction> {
        self.0.reduce_native_with_policy(
            family.family(),
            targets,
            Some(epsilon),
            context,
            Some(family),
            self.policy(),
        )
    }

    fn native_dag_profile(&self) -> Option<NativeDagProfile<'_>> {
        self.0.dag_profile(self.policy())
    }
}

impl RustRedBackend {
    /// Select the graph CLI's bounded topology-based rule for exact substitution.
    /// A nondefault [Self::max_backward_frontier] continues to set the terminal
    /// limit explicitly. Use this backend directly for the inclusive 128 limit.
    pub fn with_adaptive_substitution(self) -> impl ReductionBackend + Clone + std::fmt::Debug {
        AdaptiveRustRedBackend(self)
    }

    fn terminal_limit(&self) -> crate::native::ExactSubstitution {
        crate::native::ExactSubstitution::TerminalLimit(self.max_backward_frontier)
    }

    /// Shared raw graphs need the factorized native field and in-memory
    /// search state; disk stage checkpoints keep per-sample searches.
    fn dag_profile(
        &self,
        substitution: crate::native::ExactSubstitution,
    ) -> Option<NativeDagProfile<'_>> {
        (self.factorized && self.checkpoints.is_none() && !cfg!(feature = "wasm")).then_some(
            NativeDagProfile {
                backend: self,
                substitution,
            },
        )
    }

    /// One raw native search with a symbolic regulator, continuing `raw`'s
    /// restart graph. Frontier pruning runs on `raw.frontier` only.
    pub(crate) fn search_raw(
        &self,
        family: &IntegralFamily,
        targets: &[Vec<i16>],
        context: &RunContext,
        substitution: crate::native::ExactSubstitution,
        raw: &mut crate::native::RawSearch,
    ) -> Result<crate::native::RawGraph> {
        if self.max_sector_batch == 0 {
            return Err(Error::InvalidInput(
                "max_sector_batch must be positive".into(),
            ));
        }
        if !(1..=64).contains(&self.native_workers) {
            return Err(Error::InvalidInput(
                "native_workers must be in 1..=64".into(),
            ));
        }
        context.emit(Progress::Reduction {
            integrals: targets.len(),
        })?;
        let converted = family.convert()?;
        let dimension = Atom::num(family.dimension) - Atom::num(2) * Atom::var(family.epsilon);
        crate::native::reduce_raw(
            &converted,
            family,
            &dimension,
            targets,
            self,
            context,
            substitution,
            raw,
        )
    }

    fn reduce_native(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: Option<&Rational>,
        context: &RunContext,
    ) -> Result<Reduction> {
        self.reduce_native_with_cuts(family, targets, epsilon, context, None)
    }
    fn reduce_native_with_cuts(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: Option<&Rational>,
        context: &RunContext,
        cuts: Option<&crate::cuts::CutFamily>,
    ) -> Result<Reduction> {
        self.reduce_native_with_policy(
            family,
            targets,
            epsilon,
            context,
            cuts,
            self.terminal_limit(),
        )
    }
    fn reduce_native_with_policy(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: Option<&Rational>,
        context: &RunContext,
        cuts: Option<&crate::cuts::CutFamily>,
        substitution: crate::native::ExactSubstitution,
    ) -> Result<Reduction> {
        self.reduce_native_with_seed(
            family,
            targets,
            epsilon,
            context,
            cuts,
            None,
            None,
            substitution,
        )
    }
    fn reduce_native_with_seed(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: Option<&Rational>,
        context: &RunContext,
        cuts: Option<&crate::cuts::CutFamily>,
        seed: Option<&NativeIdentityBank>,
        provider: Option<&dyn NativeIdentityProvider>,
        substitution: crate::native::ExactSubstitution,
    ) -> Result<Reduction> {
        if (seed.is_some() || provider.is_some()) && (cuts.is_some() || !self.factorized) {
            return Err(Error::Unsupported(
                "supplied native identities require the uncut factorized backend".into(),
            ));
        }
        if provider.is_some() && epsilon.is_some() {
            return Err(Error::Unsupported(
                "on-demand identities currently require symbolic epsilon".into(),
            ));
        }
        if let Some(cuts) = cuts {
            cuts.validate()?;
        }
        let resolved_seed = seed
            .map(|seed| seed.resolve(family, epsilon, context))
            .transpose()?;
        if self.max_sector_batch == 0 {
            return Err(Error::InvalidInput(
                "max_sector_batch must be positive".into(),
            ));
        }
        if !(1..=64).contains(&self.native_workers) {
            return Err(Error::InvalidInput(
                "native_workers must be in 1..=64".into(),
            ));
        }
        if cfg!(feature = "wasm") && self.native_workers != 1 {
            return Err(Error::Unsupported(
                "the browser reduction backend supports exactly one worker".into(),
            ));
        }
        context.emit(Progress::Reduction {
            integrals: targets.len(),
        })?;
        for i in targets {
            family.validate_integral(i)?;
        }
        let converted = family.convert_at_epsilon(epsilon)?;
        let targets = targets.iter().map(|i| i.0.clone()).collect::<Vec<_>>();
        if self.factorized {
            let dimension = Atom::num(family.dimension)
                - Atom::num(2)
                    * epsilon.map_or_else(|| Atom::var(family.epsilon), |e| Atom::num(e.clone()));
            let specialized;
            let original = if let Some(epsilon) = epsilon {
                specialized = family.at(&crate::KinematicPoint(BTreeMap::from([(
                    Atom::var(family.epsilon),
                    Atom::num(epsilon.clone()),
                )])));
                &specialized
            } else {
                family
            };
            return crate::native::reduce(
                &converted,
                original,
                &dimension,
                &targets,
                self,
                context,
                cuts,
                resolved_seed.as_ref(),
                provider,
                substitution,
                epsilon,
            );
        }
        let cut_constraint = if let Some(cuts) = cuts {
            cuts.native_restrictions()?.cuts().clone()
        } else {
            rustred::sector::CutConstraint::none(family.propagators.len())
                .map_err(|error| Error::InvalidInput(error.to_string()))?
        };
        let result = rustred::solver::bridge::solve_laporta(
            &converted.family,
            &cut_constraint,
            &targets,
            &[],
            rustred::solver::bridge::DynamicSolveOptions {
                max_depth: self.max_depth,
                max_targets: Some(self.max_targets),
                include_lorentz: self.include_lorentz,
                // Keep the bounded search contract. Stable residual sets are
                // not a certificate of independent master integrals.
                until_stable: false,
            },
        )
        .map_err(|e| match e {
            rustred::solver::SolverError::SearchExhausted { .. } => Error::Limit(e.to_string()),
            rustred::solver::SolverError::InvalidInput(ref message)
                if message.starts_with("Laporta RHS closure exceeds") =>
            {
                Error::Limit(e.to_string())
            }
            // Name the switches that lift the limit, as the native path does.
            rustred::solver::SolverError::InvalidInput(ref message)
                if message.starts_with("runtime bridge was compiled for arities") =>
            {
                crate::native::uncompiled_arity(converted.family.denominator_count())
            }
            rustred::solver::SolverError::InvalidInput(ref message)
                if message.starts_with("the runtime bridge supports") =>
            {
                Error::Unsupported(e.to_string())
            }
            _ => Error::Reduction(e.to_string()),
        })?;
        context.cancellation.check()?;
        let mut out = Reduction {
            residuals: result.residuals.into_iter().map(Integral).collect(),
            ..Default::default()
        };
        for rule in result.rules {
            if rule
                .target
                .iter()
                .chain(rule.rhs.iter().flat_map(|t| t.powers.iter()))
                .any(|p| p.symbolic)
            {
                return Err(Error::Reduction(
                    "concrete reduction returned symbolic indices".into(),
                ));
            }
            let target = Integral(rule.target.iter().map(|p| p.value).collect());
            let mut combination = LinearCombination::new();
            for term in rule.rhs {
                let coefficient = substitute(&term.coefficient.to_expression(), &converted.reverse);
                let key = Integral(term.powers.iter().map(|p| p.value).collect());
                let old = combination.remove(&key).unwrap_or_default();
                combination.insert(key, old + coefficient);
            }
            out.rules.insert(target, combination);
            for p in rule.nonzero_conditions {
                out.nonzero_conditions
                    .push(substitute(&p.to_expression(), &converted.reverse));
            }
        }
        for i in targets {
            let i = Integral(i);
            if !out.rules.contains_key(&i) && !out.residuals.contains(&i) {
                return Err(Error::Reduction("target omitted from reduction".into()));
            }
        }
        out.nonzero_conditions.sort();
        out.nonzero_conditions.dedup();
        Ok(out)
    }
}

/// Explicit reduction tables. Their algebraic validity is the caller's contract;
/// recursive substitutions and differential closure are checked by this crate.
/// This legacy adapter does not bind its table to a family. Prefer
/// [`ScopedTableBackend`] when a workflow may request deformed or recursive
/// families; otherwise the caller must enforce that dispatch itself.
#[derive(Clone, Debug)]
pub struct TableBackend {
    pub name: String,
    pub reduction: Reduction,
}
impl ReductionBackend for TableBackend {
    fn identity(&self) -> String {
        let content = format!("{:?}", self.reduction);
        format!(
            "table:{}:{}",
            self.name,
            blake3::hash(content.as_bytes()).to_hex()
        )
    }
    fn reduce(
        &self,
        _: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        context.cancellation.check()?;
        for t in targets {
            if !self.reduction.rules.contains_key(t) && !self.reduction.residuals.contains(t) {
                return Err(Error::IncompleteReduction(format!(
                    "no table rule for {:?}",
                    t.0
                )));
            }
        }
        Ok(self.reduction.clone())
    }
}

impl Reduction {
    /// Expand one target through the current exact table. Reachable cycles and
    /// undeclared leaves are rejected even when their coefficients later cancel.
    pub fn expand(&self, target: &Integral) -> Result<LinearCombination> {
        self.expand_many(std::slice::from_ref(target))?
            .remove(target)
            .ok_or_else(|| Error::IncompleteReduction("missing expanded target".into()))
    }

    /// Expand several targets with shared native graph planning and exact
    /// subexpressions. Duplicate targets share one output. The public mutable
    /// rule table is observed anew on every call; no stale plan is retained.
    pub fn expand_many(
        &self,
        targets: &[Integral],
    ) -> Result<BTreeMap<Integral, LinearCombination>> {
        table_graph::expand_many(self, targets)
    }
}

/// An exact basis change, with `previous_values = matrix * current_values`.
#[derive(Clone, Debug)]
pub struct BasisTransformation {
    pub previous: Vec<Integral>,
    pub current: Vec<Integral>,
    pub matrix: Vec<Vec<Atom>>,
}

#[derive(Clone, Debug)]
pub struct ReducedSystem {
    pub basis: Vec<Integral>,
    pub matrix: Vec<Vec<Atom>>,
    pub targets: Vec<LinearCombination>,
    pub nonzero_conditions: Vec<Atom>,
    pub candidates: BTreeMap<Integral, LinearCombination>,
    pub transformations: Vec<BasisTransformation>,
}

/// Build a derivative-closed spanning basis. This checks closure, not minimality.
pub fn differential_system(
    backend: &dyn ReductionBackend,
    family: &IntegralFamily,
    targets: &[Integral],
    shifted: &[bool],
    max_rounds: usize,
    context: &RunContext,
) -> Result<ReducedSystem> {
    build_differential_system(backend, family, targets, max_rounds, context, |i| {
        eta_derivative(i, shifted)
    })
}

pub fn parameter_derivative(
    family: &IntegralFamily,
    integral: &Integral,
    variable: Symbol,
) -> Result<Vec<(Integral, Atom)>> {
    family.validate_integral(integral)?;
    let inverse = crate::algebra::inverse(
        &family
            .propagators
            .iter()
            .map(|p| p.scalar_products.clone())
            .collect::<Vec<_>>(),
    )?;
    let mut terms = LinearCombination::new();
    for (i, (&power, propagator)) in integral.0.iter().zip(&family.propagators).enumerate() {
        if power == 0 {
            continue;
        }
        let coefficients = (0..family.propagators.len())
            .map(|k| {
                (0..inverse.len())
                    .fold(Atom::new(), |s, j| {
                        s + propagator.scalar_products[j].derivative(variable) * &inverse[j][k]
                    })
                    .together()
                    .cancel()
            })
            .collect::<Vec<_>>();
        let constant = (propagator.constant.derivative(variable)
            - coefficients
                .iter()
                .zip(&family.propagators)
                .fold(Atom::new(), |s, (a, d)| s + a * &d.constant))
        .together()
        .cancel();
        for (j, c) in coefficients.into_iter().map(Some).chain([None]).enumerate() {
            let coefficient = c.unwrap_or_else(|| constant.clone());
            if coefficient.is_zero() {
                continue;
            }
            let mut shifted = integral.clone();
            shifted.0[i] = shifted.0[i]
                .checked_add(1)
                .ok_or_else(|| Error::Limit("derivative index overflow".into()))?;
            if j < family.propagators.len() {
                shifted.0[j] = shifted.0[j]
                    .checked_sub(1)
                    .ok_or_else(|| Error::Limit("derivative index overflow".into()))?;
            }
            let old = terms.remove(&shifted).unwrap_or_default();
            terms.insert(
                shifted,
                (old - Atom::num(i64::from(power)) * coefficient)
                    .together()
                    .cancel(),
            );
        }
    }
    Ok(terms.into_iter().filter(|(_, c)| !c.is_zero()).collect())
}

pub fn parameter_differential_system(
    backend: &dyn ReductionBackend,
    family: &IntegralFamily,
    targets: &[Integral],
    variable: Symbol,
    max_rounds: usize,
    context: &RunContext,
) -> Result<ReducedSystem> {
    build_differential_system(backend, family, targets, max_rounds, context, |i| {
        parameter_derivative(family, i, variable)
    })
}

pub(crate) fn build_differential_system(
    backend: &dyn ReductionBackend,
    family: &IntegralFamily,
    targets: &[Integral],
    max_rounds: usize,
    context: &RunContext,
    derivative: impl Fn(&Integral) -> Result<Vec<(Integral, Atom)>>,
) -> Result<ReducedSystem> {
    let mut conditions = BTreeMap::new();
    let mut requested = targets.iter().cloned().collect::<BTreeSet<_>>();
    let mut previous = Vec::new();
    for round in 0..max_rounds {
        context.cancellation.check()?;
        let requested_targets = requested.iter().cloned().collect::<Vec<_>>();
        let reduction = backend.reduce(family, &requested_targets, context)?;
        conditions.extend(
            reduction
                .nonzero_conditions
                .iter()
                .map(|a| (a.to_canonical_string(), a.clone())),
        );
        let candidates = reduction.expand_many(&requested_targets)?;
        let basis = candidates
            .values()
            .flat_map(|terms| terms.keys().cloned())
            .collect::<BTreeSet<_>>();
        let basis = basis.into_iter().collect::<Vec<_>>();
        let mut derivatives = Vec::new();
        for i in &basis {
            derivatives.extend(derivative(i)?.into_iter().map(|(i, _)| i));
        }
        let derivatives_covered = derivatives.iter().all(|i| requested.contains(i));
        context.emit(crate::Progress::DifferentialClosure {
            round,
            requested: requested.len(),
            basis_size: basis.len(),
            new_derivatives: derivatives
                .iter()
                .filter(|i| !requested.contains(*i))
                .collect::<BTreeSet<_>>()
                .len(),
        })?;
        if derivatives_covered && basis == previous {
            let mut matrix = vec![vec![Atom::new(); basis.len()]; basis.len()];
            for (row, i) in basis.iter().enumerate() {
                for (j, c) in derivative(i)? {
                    let terms = candidates.get(&j).ok_or_else(|| {
                        Error::IncompleteReduction(
                            "derivative changed after differential closure planning".into(),
                        )
                    })?;
                    for (k, d) in terms {
                        let col = basis.binary_search(k).map_err(|_| {
                            Error::IncompleteReduction("derivative introduced new residual".into())
                        })?;
                        matrix[row][col] = (&matrix[row][col] + &c * d).together().cancel();
                    }
                }
            }
            return Ok(ReducedSystem {
                transformations: vec![],
                targets: targets.iter().map(|i| candidates[i].clone()).collect(),
                basis,
                matrix,
                nonzero_conditions: conditions.into_values().collect(),
                candidates,
            });
        }
        previous = basis;
        requested.extend(derivatives);
    }
    Err(Error::IncompleteReduction(format!(
        "no stable derivative-closed basis after {max_rounds} rounds"
    )))
}

/// Retain requested integrals as differential variables and reduce only their
/// derivatives. Redundant target directions are fixed by boundary matching.
pub fn differential_system_skip_initial(
    backend: &dyn ReductionBackend,
    family: &IntegralFamily,
    targets: &[Integral],
    shifted: &[bool],
    max_rounds: usize,
    context: &RunContext,
) -> Result<ReducedSystem> {
    build_retained_system(backend, family, targets, max_rounds, context, |i| {
        eta_derivative(i, shifted)
    })
}

pub fn parameter_differential_system_skip_initial(
    backend: &dyn ReductionBackend,
    family: &IntegralFamily,
    targets: &[Integral],
    variable: Symbol,
    max_rounds: usize,
    context: &RunContext,
) -> Result<ReducedSystem> {
    build_retained_system(backend, family, targets, max_rounds, context, |i| {
        parameter_derivative(family, i, variable)
    })
}

pub(crate) fn build_retained_system(
    backend: &dyn ReductionBackend,
    family: &IntegralFamily,
    targets: &[Integral],
    max_rounds: usize,
    context: &RunContext,
    derivative: impl Fn(&Integral) -> Result<Vec<(Integral, Atom)>>,
) -> Result<ReducedSystem> {
    let mut conditions = BTreeMap::new();
    let mut basis = targets.iter().cloned().collect::<BTreeSet<_>>();
    for _ in 0..max_rounds {
        context.cancellation.check()?;
        let derivatives = basis
            .iter()
            .map(&derivative)
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .flatten()
            .map(|(i, _)| i)
            .collect::<BTreeSet<_>>();
        let reduction = if derivatives.is_empty() {
            Reduction::default()
        } else {
            backend.reduce(
                family,
                &derivatives.iter().cloned().collect::<Vec<_>>(),
                context,
            )?
        };
        conditions.extend(
            reduction
                .nonzero_conditions
                .iter()
                .map(|a| (a.to_canonical_string(), a.clone())),
        );
        let expansions = reduction.expand_many(&derivatives.iter().cloned().collect::<Vec<_>>())?;
        let old = basis.len();
        for terms in expansions.values() {
            basis.extend(terms.keys().cloned());
        }
        if basis.len() != old {
            continue;
        }
        let basis = basis.into_iter().collect::<Vec<_>>();
        let mut matrix = vec![vec![Atom::new(); basis.len()]; basis.len()];
        for (i, integral) in basis.iter().enumerate() {
            for (derivative, c) in derivative(integral)? {
                for (j, a) in &expansions[&derivative] {
                    let col = basis
                        .binary_search(j)
                        .map_err(|_| Error::IncompleteReduction("unclosed derivative".into()))?;
                    matrix[i][col] = (&matrix[i][col] + &c * a).together().cancel();
                }
            }
        }
        return Ok(ReducedSystem {
            transformations: vec![],
            basis,
            matrix,
            targets: targets
                .iter()
                .map(|i| BTreeMap::from([(i.clone(), Atom::num(1))]))
                .collect(),
            nonzero_conditions: conditions.into_values().collect(),
            candidates: expansions,
        });
    }
    Err(Error::IncompleteReduction(
        "retained-target system failed to close".into(),
    ))
}

/// Exact rational epsilon specialization, before native IBP elimination.
pub struct SampledBackend<'a> {
    pub backend: &'a dyn ReductionBackend,
    pub epsilon: Rational,
}
impl ReductionBackend for SampledBackend<'_> {
    fn reduce_cut(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.backend
            .reduce_cut_at_epsilon(family, targets, &self.epsilon, context)
    }
    fn identity(&self) -> String {
        format!("{}:epsilon={}", self.backend.identity(), self.epsilon)
    }
    fn reduce(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.backend
            .reduce_at_epsilon(family, targets, &self.epsilon, context)
    }
}

/// Reuse exact rules between differential-closure rounds. Unsolved residuals are
/// deliberately searched again when requested; they are not cached as masters.
///
/// Native RustRed solves within one session also share exact search outcomes
/// in RustRed coordinates (successful fixed rays, four-line generic domains,
/// and numeric batch outcomes, including proved rule-free subsets) under one
/// per-session byte budget. Each caller converts them with its own family's
/// parameter map, and every hit returns an exact outcome: what the search
/// returned when its outcome was stored. A fresh parallel sector search
/// leaves the tail pivots the level loop already has rules for to those
/// rules (`has_rule`, Review E3 M3), so it can return fewer tail rules than
/// a stored outcome; such a batch is never stored, and either outcome is
/// exact (Review E4 L8). Flattened rules are keyed by the typed family, so
/// families whose symbols print identically never share converted rules.
pub struct ReductionSession<'a> {
    backend: &'a dyn ReductionBackend,
    families: std::sync::Mutex<BTreeMap<String, Vec<(IntegralFamily, Reduction)>>>,
    native_ray_memo: std::sync::Arc<crate::native::RayMemo>,
}
/// Typed family equality: Symbolica atoms and symbols compare by identity,
/// never through (possibly custom) printers.
fn same_family(a: &IntegralFamily, b: &IntegralFamily) -> bool {
    a.name == b.name
        && a.loops == b.loops
        && a.external == b.external
        && a.external_gram == b.external_gram
        && a.physical_propagators == b.physical_propagators
        && a.epsilon == b.epsilon
        && a.dimension == b.dimension
        && a.propagators.len() == b.propagators.len()
        && a.propagators
            .iter()
            .zip(&b.propagators)
            .all(|(a, b)| a.constant == b.constant && a.scalar_products == b.scalar_products)
}
impl<'a> ReductionSession<'a> {
    pub fn new(backend: &'a dyn ReductionBackend) -> Self {
        Self {
            backend,
            families: Default::default(),
            native_ray_memo: Default::default(),
        }
    }
    #[cfg(test)]
    pub(crate) fn native_telemetry(&self) -> crate::native::Telemetry {
        self.native_ray_memo.telemetry()
    }
}
impl ReductionBackend for ReductionSession<'_> {
    // Cut-aware native/checkpoint caches retain their own measure identity.
    // Do not mix these with this session's existing uncut family rule table.
    fn reduce_cut(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        self.backend.reduce_cut(family, targets, context)
    }
    fn reduce_cut_at_epsilon(
        &self,
        family: &crate::cuts::CutFamily,
        targets: &[Integral],
        epsilon: &Rational,
        context: &RunContext,
    ) -> Result<Reduction> {
        self.backend
            .reduce_cut_at_epsilon(family, targets, epsilon, context)
    }
    fn reduce_at_epsilon(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: &Rational,
        context: &RunContext,
    ) -> Result<Reduction> {
        let context = context.with_native_ray_memo(&self.native_ray_memo);
        self.backend
            .reduce_at_epsilon(family, targets, epsilon, &context)
    }
    fn identity(&self) -> String {
        self.backend.identity()
    }
    fn reduce(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Reduction> {
        context.cancellation.check()?;
        // The positional RustRed fingerprint selects a bucket without calling
        // any external printer; typed equality then selects the family.
        let key = family.convert()?.family.fingerprint().to_owned();
        // Under RustRed's diagnostic probe-point override (or on Windows, where
        // multi-threaded environment mutation cannot be ruled out while RustRed
        // reads `RUSTRED_PROBE_POINT` inside `Probe::new`), the session neither
        // reads nor writes flattened rules, matching its native tables.
        let overrides_before = crate::native::probe_override_events();
        let replay = !cfg!(windows) && !crate::native::probe_override_active();
        let mut cached = if replay {
            self.families
                .lock()
                .map_err(|_| Error::Reduction("reduction session poisoned".into()))?
                .get(&key)
                .and_then(|bucket| bucket.iter().find(|(f, _)| same_family(f, family)))
                .map(|(_, reduction)| reduction.clone())
                .unwrap_or_default()
        } else {
            Reduction::default()
        };
        let missing = targets
            .iter()
            .filter(|i| !cached.rules.contains_key(*i))
            .cloned()
            .collect::<Vec<_>>();
        if !missing.is_empty() {
            let context = context.with_native_ray_memo(&self.native_ray_memo);
            let new = self.backend.reduce(family, &missing, &context)?;
            cached.rules.extend(new.rules);
            cached.residuals.extend(new.residuals);
            cached.nonzero_conditions.extend(new.nonzero_conditions);
            cached.residuals.retain(|i| !cached.rules.contains_key(i));
            cached.residuals.sort();
            cached.residuals.dedup();
            cached.nonzero_conditions.sort();
            cached.nonzero_conditions.dedup();
            // Merged tables must remain acyclic and cover every requested RHS.
            cached.expand_many(targets)?;
            if !replay
                || crate::native::probe_override_active()
                || crate::native::probe_override_events() != overrides_before
            {
                return Ok(cached);
            }
            let mut families = self
                .families
                .lock()
                .map_err(|_| Error::Reduction("reduction session poisoned".into()))?;
            let bucket = families.entry(key).or_default();
            match bucket.iter_mut().find(|(f, _)| same_family(f, family)) {
                Some((_, stored)) => *stored = cached.clone(),
                None => bucket.push((family.clone(), cached.clone())),
            }
        }
        Ok(cached)
    }
}
