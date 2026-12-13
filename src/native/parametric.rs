//! Exact specialization of bounded index-domain and denominator-ray searches.
pub(super) mod memo;
mod packed;

pub(super) use packed::RuleSet;

use packed::RuleRef;
use rustred::algebra::CoefficientPolynomial;
use rustred::solver::{
    CoordinateCase, Integral, IntegralOrder, RuleCandidate, RuleDispatchPolicy, SearchOptions,
    SectorEvent, SectorRule, SectorSolveError, SectorSolveOptions, SectorSolver, SolverError,
    SourceSystem, SourceVisitOrder, Term,
};
use std::borrow::Cow;
use std::collections::BTreeMap;
use symbolica::domains::rational_polynomial::FromNumeratorAndDenominator;
use symbolica::prelude::*;

pub(super) struct Applied<const N: usize> {
    pub terms: Vec<Term<N, RationalPolynomial<IntegerRing, u16>>>,
    pub conditions: Vec<CoefficientPolynomial>,
}

pub(super) struct Bank<'a, const N: usize> {
    sources: &'a SourceSystem<N>,
    order: IntegralOrder<N>,
    visit_order: Option<SourceVisitOrder>,
    generic: Option<memo::Rules<N>>,
    rays: BTreeMap<[Option<i16>; N], memo::Rules<N>>,
    memo: Option<memo::BoundSource<'a, N>>,
    /// Rays the lazy-ray rule defers for the targets last planned
    /// ([`Self::plan`]): their targets go to the numeric sector search.
    deferred: std::collections::BTreeSet<[Option<i16>; N]>,
    /// Every ray this bank deferred, for the counter below.
    deferred_ever: std::collections::BTreeSet<[Option<i16>; N]>,
    /// Targets seen on each ray when no session memo is bound.
    demand: BTreeMap<[Option<i16>; N], ([i16; N], bool)>,
    pub domains: usize,
    pub domain_hits: usize,
    pub generated: usize,
    pub hits: usize,
    pub missed: usize,
    /// Fixed-ray searches deferred by the lazy-ray rule.
    pub deferred_rays: usize,
}

/// The admitted rules, and whether they are a deterministic function of the
/// solver and options (a complete search or RustRed's deterministic case
/// budget). Only deterministic outcomes may be shared within a session.
fn generic_rules<const N: usize>(
    solver: &SectorSolver<'_, N>,
    depth: u32,
    max_cases: usize,
) -> (Vec<SectorRule<N>>, bool) {
    let mut admitted = Vec::new();
    let result = solver.solve_domains_with_observer(
        vec![
            CoordinateCase::new([None; N])
                .expect("symbolic coordinates are valid")
                .into(),
        ],
        SectorSolveOptions {
            symbolic: SearchOptions {
                max_depth: Some(depth),
                ..Default::default()
            },
            numerical_depth: depth,
            max_symbolic_cases: Some(max_cases),
            ..Default::default()
        },
        |event| {
            if let SectorEvent::RuleFound { rule, .. } = event {
                // RustRed emits this only after exact guards and the complete
                // exceptional geometry have been admitted. A later budget
                // stop does not invalidate this equation on its guarded domain.
                admitted.push(SectorRule {
                    candidate: RuleCandidate {
                        case: rule.candidate.case.clone(),
                        target: rule.candidate.target,
                        rhs: rule.candidate.rhs.clone(),
                        sources: rule.candidate.sources.clone(),
                        stats: rule.candidate.stats,
                    },
                    exceptions: rule.exceptions.clone(),
                    dispatch_policy: rule.dispatch_policy,
                });
            }
        },
    );
    generic_outcome(result.map(|_| ()), admitted)
}

fn generic_outcome<const N: usize>(
    result: Result<(), SectorSolveError<N>>,
    admitted: Vec<SectorRule<N>>,
) -> (Vec<SectorRule<N>>, bool) {
    match result {
        Ok(()) | Err(SectorSolveError::CaseBudget { .. }) => (admitted, true),
        // Other failures do not install a partially searched domain. Neither
        // successful nor exhausted searches promote finite residuals to rules.
        Err(_) => (Vec::new(), false),
    }
}

fn specialize<const N: usize>(
    p: Cow<'_, CoefficientPolynomial>,
    indices: &[usize; N],
    values: &[i16; N],
) -> CoefficientPolynomial {
    let mut p = p.into_owned();
    // Last-variable evaluation is a cheaper polynomial path in Symbolica.
    let mut replacements = indices
        .iter()
        .copied()
        .zip(values.iter().copied())
        .collect::<Vec<_>>();
    replacements.sort_unstable_by_key(|v| std::cmp::Reverse(v.0));
    for (index, value) in replacements {
        if p.degree(index) != 0 {
            p = p.replace(index, &Integer::from(value));
        }
    }
    p
}

/// The specialization of `rule` (plain or packed) at `target`, or `None`
/// where it does not apply. A packed rule's polynomials are decoded where a
/// plain rule's are cloned, in the same order and with equal values.
fn apply<'a, const N: usize>(
    rule: impl Into<RuleRef<'a, N>>,
    target: [i16; N],
    sources: &SourceSystem<N>,
    solver: &SectorSolver<'_, N>,
) -> Result<Option<Applied<N>>, SolverError> {
    let rule = rule.into();
    let rule_target = rule.target();
    if rule.dispatch_policy() != RuleDispatchPolicy::Partition
        || rule_target != rule.case().integral()
        || !rule.case().is_in_sector(solver.ordering().sector())
    {
        return Err(SolverError::InvalidInput(
            "incompatible parametric rule".into(),
        ));
    }
    if target
        .iter()
        .zip(solver.ordering().sector())
        .any(|(&n, &active)| (n > 0) != active)
        || rule
            .case()
            .fixed()
            .iter()
            .zip(target)
            .any(|(fixed, n)| fixed.is_some_and(|v| v != n))
    {
        return Ok(None);
    }
    let indices = sources.index_variables();
    let variables = sources.coefficient_variables();
    let affine = rule.case().affine();
    if sources
        .conditions()
        .iter()
        .chain(affine.into_iter().flat_map(|affine| affine.equations()))
        .any(|p| p.variables().as_slice() != variables)
        || rule.mismatches(variables)
    {
        return Err(SolverError::InvalidInput(
            "parametric polynomial variable map mismatch".into(),
        ));
    }
    let at = |p: Cow<'_, CoefficientPolynomial>| specialize(p, indices, &target);
    if let Some(affine) = affine {
        if affine.index_variables() != indices {
            return Err(SolverError::InvalidInput(
                "parametric affine index map mismatch".into(),
            ));
        }
        if affine
            .equations()
            .iter()
            .any(|p| !at(Cow::Borrowed(p)).is_zero())
        {
            return Ok(None);
        }
    }
    let mut conditions = Vec::new();
    for p in sources.conditions() {
        let p = at(Cow::Borrowed(p));
        if p.is_zero() {
            return Ok(None);
        }
        if !p.is_constant() {
            conditions.push(p);
        }
    }
    // Each branch is an AND of zero equalities. Preserve a nonzero witness
    // for every excluded branch; splitting an AND into individual vetoes
    // would change the rule's domain.
    for b in 0..rule.branch_count() {
        let Some(witness) = rule.branch(b).map(at).find(|p| !p.is_zero()) else {
            return Ok(None);
        };
        if !witness.is_constant() {
            conditions.push(witness);
        }
    }
    // Check the original denominators before cancellation or zero terms.
    let mut denominators = Vec::new();
    for j in 0..rule.rhs_len() {
        if rule
            .rhs_integral(j)
            .powers()
            .iter()
            .zip(rule_target.powers())
            .any(|(a, b)| a.is_symbolic() != b.is_symbolic())
        {
            return Err(SolverError::InvalidInput(
                "parametric RHS coordinate layout mismatch".into(),
            ));
        }
        let denominator = at(rule.denominator(j));
        if denominator.is_zero() {
            return Ok(None);
        }
        if !denominator.is_constant() {
            conditions.push(denominator.clone());
        }
        denominators.push(denominator);
    }
    let lhs = Integral::numeric(target)?;
    let mut terms = Vec::new();
    for (j, denominator) in denominators.into_iter().enumerate() {
        let numerator = at(rule.numerator(j));
        if numerator.is_zero() {
            continue;
        }
        let integral = rule.rhs_integral(j);
        let mut child = [0; N];
        for axis in 0..N {
            let shift = integral[axis].value() - rule_target[axis].value();
            child[axis] = target[axis]
                .checked_add(shift)
                .ok_or_else(|| SolverError::InvalidInput("parametric index overflow".into()))?;
        }
        let integral = Integral::numeric(child)?;
        if solver.ordering().compare(&lhs, &integral) != std::cmp::Ordering::Less {
            return Err(SolverError::InvalidInput(
                "nondecreasing specialized parametric rule".into(),
            ));
        }
        let coefficient = RationalPolynomial::from_num_den(numerator, denominator, &Z, true);
        terms.push(Term {
            integral,
            coefficient,
        });
    }
    Ok(Some(Applied { terms, conditions }))
}

/// The first of `rules` that applies to `target`, as a serial scan with
/// [`apply`] finds it (an error at a rule before any applies is returned).
fn apply_first<const N: usize>(
    rules: &RuleSet<N>,
    target: [i16; N],
    sources: &SourceSystem<N>,
    solver: &SectorSolver<'_, N>,
) -> Result<Option<Applied<N>>, SolverError> {
    for rule in rules.iter() {
        if let Some(result) = apply(rule, target, sources, solver)? {
            return Ok(Some(result));
        }
    }
    Ok(None)
}

impl<'a, const N: usize> Bank<'a, N> {
    pub fn new(
        sources: &'a SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        memo: Option<memo::BoundSource<'a, N>>,
    ) -> Self {
        Self {
            sources,
            order: solver.ordering().clone(),
            visit_order: solver.source_visit_order().cloned(),
            generic: None,
            rays: BTreeMap::new(),
            memo,
            deferred: Default::default(),
            deferred_ever: Default::default(),
            demand: BTreeMap::new(),
            domains: 0,
            domain_hits: 0,
            generated: 0,
            hits: 0,
            missed: 0,
            deferred_rays: 0,
        }
    }
    fn check_binding(
        &self,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
    ) -> Result<(), SolverError> {
        if !std::ptr::eq(self.sources, sources)
            || &self.order != solver.ordering()
            || self.visit_order.as_ref() != solver.source_visit_order()
        {
            return Err(SolverError::InvalidInput(
                "parametric bank source/order mismatch".into(),
            ));
        }
        Ok(())
    }

    /// Discover the shared four-line numerator domains once per bank.
    fn ensure_generic(
        &mut self,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) {
        if self.wants_generic(sources, solver, depth) {
            let searched = Self::search_generic(solver, depth);
            self.install_generic(searched, sources, solver, depth);
        }
    }

    /// Whether this bank still needs a fresh search of its sector's generic
    /// numerator domains: a four-line sector whose domains are neither
    /// installed nor shared by the session. A shared outcome is installed.
    pub fn wants_generic(
        &mut self,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) -> bool {
        // Four-line paper sectors benefit from shared numerator domains as
        // well as shorter RHSs. Three-line measurements instead favored fixed
        // rays, so retain that strategy outside this measured tier.
        if self.generic.is_some() || solver.ordering().sector().iter().filter(|&&v| v).count() != 4
        {
            return false;
        }
        let shared = self
            .memo
            .as_ref()
            .filter(|memo| memo.accepts(sources, solver, depth));
        if let Some(rules) = shared.and_then(|memo| memo.find_generic(&self.order)) {
            self.generic = Some(memo::Rules::Shared(rules));
            return false;
        }
        true
    }

    /// One fresh, closed search of a sector's generic numerator domains.
    /// Independent of every bank, so the searches of distinct sectors may
    /// run concurrently, with solvers equal to the bank's.
    pub fn search_generic(solver: &SectorSolver<'_, N>, depth: u32) -> GenericSearch<N> {
        let started = std::time::Instant::now();
        let ((rules, deterministic), permit) = memo::solve_generic_checked(solver, depth, 32);
        let elapsed = started.elapsed();
        (((RuleSet::pack(rules), deterministic), permit), elapsed)
    }

    /// Install the outcome of a fresh generic search. The session shares
    /// only deterministic domain outcomes; `apply` re-checks every guard and
    /// descent for each target, as for rays.
    pub fn install_generic(
        &mut self,
        (((rules, deterministic), permit), elapsed): GenericSearch<N>,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) {
        let shared = self
            .memo
            .as_ref()
            .filter(|memo| memo.accepts(sources, solver, depth));
        self.domains += 1;
        self.generic = Some(match (shared, permit) {
            (Some(memo), Some(permit)) if deterministic => {
                memo.admit_generic(&self.order, rules, elapsed, permit)
            }
            _ => memo::Rules::Local(rules),
        });
    }

    fn ray_of(solver: &SectorSolver<'_, N>, target: [i16; N]) -> [Option<i16>; N] {
        std::array::from_fn(|i| (!solver.ordering().sector()[i]).then_some(target[i]))
    }

    /// Install a session ray for a missing `ray`, if the session has it.
    fn find_shared(
        &mut self,
        ray: [Option<i16>; N],
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) -> bool {
        let found = self
            .memo
            .as_ref()
            .filter(|memo| memo.accepts(sources, solver, depth))
            .and_then(|memo| memo.find(&self.order, &ray));
        if let Some(rules) = found {
            self.rays.insert(ray, memo::Rules::Shared(rules));
        }
        self.rays.contains_key(&ray)
    }

    /// Install the outcome of a fresh search of `ray`.
    fn install(
        &mut self,
        ray: [Option<i16>; N],
        (result, permit): RaySearch<N>,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) {
        let memo = self
            .memo
            .as_ref()
            .filter(|memo| memo.accepts(sources, solver, depth));
        self.generated += 1;
        // Failed and empty searches stay local to the original solve.
        // Finite search residuals never enter either rule table.
        let (rules, effort) = result;
        self.rays.insert(
            ray,
            match (memo, permit) {
                (Some(memo), Some(permit)) => memo.admit(&self.order, ray, rules, effort, permit),
                _ => memo::Rules::Local(rules),
            },
        );
    }

    /// Plan the fixed rays of `targets` (one sector's targets of one level)
    /// under the lazy-ray rule (A3): a ray is deferred, and its target left
    /// to the numeric sector search, when it would serve a single target
    /// that is the sector's corner integral (every line once, no numerator),
    /// it is neither installed nor shared by the session, and no other
    /// target on it was seen in this family before. A ray with two targets,
    /// a target with dots or numerators, or a ray a different target of the
    /// family already asked for is searched as before.
    ///
    /// Only which exact rules reduce a target changes: a deferred target is
    /// searched numerically like any target without a ray rule, every rule
    /// stays a verified descending identity, and the reduction of the
    /// requested targets onto the masters is unique. Calling it again with
    /// the same targets plans the same rays. The rule is off unless
    /// `RUSTFLOW_LAZY_RAYS=1` ([`lazy_rays`]): a target reduced by a numeric
    /// search instead of its ray gets an equivalent rule in another form,
    /// which moves the fitted coefficients in their last digits (D187: 82
    /// deferred rays, epsilon^-1 and epsilon^0 agreeing to 58 and 52 digits
    /// instead of bit for bit), while 120 s five-loop probes deferred only 21
    /// and 34 rays (D1725, D1898).
    pub fn plan(
        &mut self,
        targets: &[[i16; N]],
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) {
        self.deferred.clear();
        if !lazy_rays() {
            return;
        }
        let mut per_ray = BTreeMap::<[Option<i16>; N], usize>::new();
        for &target in targets {
            *per_ray.entry(Self::ray_of(solver, target)).or_default() += 1;
        }
        let sector = *solver.ordering().sector();
        for &target in targets {
            let ray = Self::ray_of(solver, target);
            let corner = target
                .iter()
                .zip(sector)
                .all(|(&n, active)| n == i16::from(active));
            let seen_other = self.note_demand(ray, target);
            if per_ray[&ray] >= 2
                || !corner
                || seen_other
                || self.rays.contains_key(&ray)
                || self.find_shared(ray, sources, solver, depth)
            {
                continue;
            }
            self.deferred.insert(ray);
            if self.deferred_ever.insert(ray) {
                self.deferred_rays += 1;
            }
        }
    }

    /// Record `target` on `ray` in the family's demand table (the session
    /// memo's, else this bank's); whether a different target was recorded on
    /// it before.
    fn note_demand(&mut self, ray: [Option<i16>; N], target: [i16; N]) -> bool {
        if let Some(memo) = &self.memo {
            return memo.note_ray_demand(ray, target);
        }
        note_demand_in(&mut self.demand, ray, target)
    }

    /// Search the rays `try_reduce` would search for `targets`, in that order,
    /// with `map` running the independent searches, possibly concurrently and
    /// with solvers equal to `solver` over equal copies of `sources`.
    /// The outcomes are installed in the serial order, so the rules, guards,
    /// visited set and counters of the subsequent `try_reduce` calls equal a
    /// serial pass. Session lookups run first; an admission can only change
    /// which equal deterministic outcome is shared, never a rule.
    pub fn prepare(
        &mut self,
        targets: &[[i16; N]],
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
        map: impl FnOnce(
            &[[Option<i16>; N]],
            &(dyn Fn(&SectorSolver<'_, N>, &[Option<i16>; N]) -> Option<RaySearch<N>> + Sync),
        ) -> Vec<Option<RaySearch<N>>>,
    ) -> Result<(), SolverError> {
        self.check_binding(sources, solver)?;
        if targets.is_empty() {
            return Ok(());
        }
        self.ensure_generic(sources, solver, depth);
        let missing = self.missing_rays(targets, sources, solver, depth)?;
        self.prepare_rays(missing, sources, solver, depth, map)
    }

    /// The rays `prepare` would search for `targets`, in its order, once the
    /// generic domains are prepared: those of targets no generic domain
    /// covers, neither installed nor shared by the session (shared ones are
    /// installed). At an invalid generic rule, the rays before that target:
    /// the serial pass reports the error there.
    pub fn missing_rays(
        &mut self,
        targets: &[[i16; N]],
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) -> Result<Vec<[Option<i16>; N]>, SolverError> {
        self.check_binding(sources, solver)?;
        let mut missing = Vec::new();
        let mut seen = std::collections::BTreeSet::new();
        for &target in targets {
            if let Some(rules) = &self.generic {
                match apply_first(rules.set(), target, sources, solver) {
                    Ok(Some(_)) => continue,
                    Ok(None) => {}
                    Err(_) => return Ok(missing),
                }
            }
            let ray = Self::ray_of(solver, target);
            if seen.insert(ray)
                && !self.deferred.contains(&ray)
                && !self.rays.contains_key(&ray)
                && !self.find_shared(ray, sources, solver, depth)
            {
                missing.push(ray);
            }
        }
        Ok(missing)
    }

    /// Install the outcomes of fresh searches of `rays` ([`Self::missing_rays`])
    /// in their order; a skipped search is left to the serial pass.
    pub fn install_rays(
        &mut self,
        rays: impl IntoIterator<Item = ([Option<i16>; N], Option<RaySearch<N>>)>,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) {
        for (ray, outcome) in rays {
            if let Some(outcome) = outcome {
                self.install(ray, outcome, sources, solver, depth);
            }
        }
    }

    fn prepare_rays(
        &mut self,
        missing: Vec<[Option<i16>; N]>,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
        map: impl FnOnce(
            &[[Option<i16>; N]],
            &(dyn Fn(&SectorSolver<'_, N>, &[Option<i16>; N]) -> Option<RaySearch<N>> + Sync),
        ) -> Vec<Option<RaySearch<N>>>,
    ) -> Result<(), SolverError> {
        if missing.is_empty() {
            return Ok(());
        }
        // `map` may search with another solver equal to `solver`.
        let search = |solver: &SectorSolver<'_, N>, ray: &[Option<i16>; N]| {
            Self::search_missing_ray(solver, ray, depth)
        };
        let searched = map(&missing, &search);
        // A skipped (invalid or cancelled) search is left to the serial pass.
        self.install_rays(missing.into_iter().zip(searched), sources, solver, depth);
        Ok(())
    }

    /// One fresh search of a missing ray, independent of every bank. An
    /// invalid ray is not searched: the serial pass reports it.
    pub fn search_missing_ray(
        solver: &SectorSolver<'_, N>,
        ray: &[Option<i16>; N],
        depth: u32,
    ) -> Option<RaySearch<N>> {
        let case = CoordinateCase::new(*ray).ok()?;
        Some(search_ray(solver, case.into(), depth))
    }

    /// The rule `try_reduce` would apply to `target`, without searching:
    /// `Unprepared` if its ray has not been searched yet. Pure, so the
    /// targets of one sector may be looked up concurrently.
    pub fn lookup(
        &self,
        target: [i16; N],
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
    ) -> Result<Lookup<N>, SolverError> {
        self.check_binding(sources, solver)?;
        let four_lines = solver.ordering().sector().iter().filter(|&&v| v).count() == 4;
        if self.generic.is_none() && four_lines {
            return Ok(Lookup::Unprepared);
        }
        if let Some(rules) = &self.generic {
            if let Some(result) = apply_first(rules.set(), target, sources, solver)? {
                return Ok(Lookup::Applied(result, true));
            }
        }
        if self.deferred.contains(&Self::ray_of(solver, target)) {
            return Ok(Lookup::Missed);
        }
        let Some(rules) = self.rays.get(&Self::ray_of(solver, target)) else {
            return Ok(Lookup::Unprepared);
        };
        if let Some(result) = apply_first(rules.set(), target, sources, solver)? {
            return Ok(Lookup::Applied(result, false));
        }
        Ok(Lookup::Missed)
    }

    /// Count a looked-up outcome as `try_reduce` counts it: `Some(domain)`
    /// for an applied rule, `None` for a miss.
    pub fn record(&mut self, applied: Option<bool>) {
        match applied {
            Some(domain) => {
                self.domain_hits += usize::from(domain);
                self.hits += 1;
            }
            None => self.missed += 1,
        }
    }

    pub fn try_reduce(
        &mut self,
        target: [i16; N],
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) -> Result<Option<Applied<N>>, SolverError> {
        self.check_binding(sources, solver)?;
        self.ensure_generic(sources, solver, depth);
        if let Some(rules) = &self.generic {
            if let Some(result) = apply_first(rules.set(), target, sources, solver)? {
                self.domain_hits += 1;
                self.hits += 1;
                return Ok(Some(result));
            }
        }
        let ray = Self::ray_of(solver, target);
        if self.deferred.contains(&ray) {
            self.missed += 1;
            return Ok(None);
        }
        if !self.rays.contains_key(&ray) && !self.find_shared(ray, sources, solver, depth) {
            let searched = search_ray(solver, CoordinateCase::new(ray)?.into(), depth);
            self.install(ray, searched, sources, solver, depth);
        }
        if let Some(result) = apply_first(self.rays[&ray].set(), target, sources, solver)? {
            self.hits += 1;
            return Ok(Some(result));
        }
        self.missed += 1;
        Ok(None)
    }
}

#[cfg(test)]
thread_local! {
    /// Test switch: the lazy-ray rule for solves on this thread, overriding
    /// the environment.
    pub(crate) static LAZY_RAYS: std::cell::Cell<Option<bool>> = const { std::cell::Cell::new(None) };
}

/// Whether the lazy-ray rule ([`Bank::plan`]) is on: only when
/// `RUSTFLOW_LAZY_RAYS` is `1`, `on` or `true` (off by default).
pub(super) fn lazy_rays() -> bool {
    #[cfg(test)]
    if let Some(on) = LAZY_RAYS.with(std::cell::Cell::get) {
        return on;
    }
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| {
        std::env::var("RUSTFLOW_LAZY_RAYS").is_ok_and(|v| matches!(v.trim(), "1" | "on" | "true"))
    })
}

/// Record `target` on `ray` in `demand`; whether a different target was
/// recorded on it before. At most `MAX_DEMAND_RAYS` rays are kept; a ray
/// beyond them counts as asked for by another target (searched as before).
pub(super) fn note_demand_in<const N: usize>(
    demand: &mut BTreeMap<[Option<i16>; N], ([i16; N], bool)>,
    ray: [Option<i16>; N],
    target: [i16; N],
) -> bool {
    const MAX_DEMAND_RAYS: usize = 1 << 16;
    if let Some((first, many)) = demand.get_mut(&ray) {
        if *first != target {
            *many = true;
        }
        return *many;
    }
    if demand.len() >= MAX_DEMAND_RAYS {
        return true;
    }
    demand.insert(ray, (target, false));
    false
}

/// A bank lookup without search.
pub(super) enum Lookup<const N: usize> {
    /// A rule applies; `true` for a shared numerator domain.
    Applied(Applied<N>, bool),
    /// Every prepared rule was checked and none applies.
    Missed,
    /// The target's ray (or the sector's domains) has not been searched.
    Unprepared,
}

/// The outcome of one fresh generic numerator-domain search (its packed
/// rules and whether they are deterministic), its probe provenance and its
/// duration.
pub(super) type GenericSearch<const N: usize> = (
    ((RuleSet<N>, bool), Option<memo::ProbePermit>),
    std::time::Duration,
);

/// The outcome of one fresh ray search (its packed rules and the search's
/// duration; none for a failed search) and its probe provenance.
pub(super) type RaySearch<const N: usize> =
    ((RuleSet<N>, std::time::Duration), Option<memo::ProbePermit>);

/// One fresh, closed RustRed search of a denominator ray, its rules packed
/// before it returns. Independent of every bank, so searches of distinct
/// rays may run concurrently.
fn search_ray<const N: usize>(
    solver: &SectorSolver<'_, N>,
    case: rustred::solver::Case<N>,
    depth: u32,
) -> RaySearch<N> {
    let (result, permit) = memo::solve_domains_checked(
        solver,
        vec![case],
        SectorSolveOptions {
            symbolic: SearchOptions {
                max_depth: Some(depth),
                ..Default::default()
            },
            numerical_depth: depth,
            max_symbolic_cases: Some(32),
            ..Default::default()
        },
    );
    let rules = result
        .map(|result| (RuleSet::pack(result.rules), result.stats.elapsed))
        .unwrap_or_default();
    (rules, permit)
}
#[cfg(test)]
#[path = "parametric_tests.rs"]
mod tests;
