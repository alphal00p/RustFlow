//! Recursive AMF boundary evaluation with exact region and tensor algebra.
use crate::boundary::{BoundaryProvider, LeadingBoundary, OneLoopBoundary, RegionBoundary};
use crate::frobenius::FrobeniusBasis;
use crate::frobenius::stream::{RetainedBasis, RetainedReads, Retention};
use crate::*;
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::{Arc, Mutex},
};
use symbolica::prelude::*;

mod region_cache;
use region_cache::RegionCache;
#[cfg(test)]
use region_cache::RegionCacheStats;

/// Optional user terminal integrals. Returning None delegates to the native
/// terminals and recursive AMF construction.
pub trait TerminalProvider: Send + Sync {
    fn evaluate(
        &self,
        family: &IntegralFamily,
        integral: &Integral,
        epsilon: &Rational,
        precision: Precision,
    ) -> Result<Option<ComplexFloat>>;
}

/// A coordinate's memo: its sampled flows while their values are computed,
/// and the values.
#[derive(Default)]
struct Memo {
    flows: BTreeMap<String, Arc<PreparedFlow>>,
    values: BTreeMap<String, ComplexFloat>,
    /// The sampled flows released once their values were stored, kept for
    /// tests to inspect.
    #[cfg(test)]
    released: Vec<Arc<PreparedFlow>>,
}

/// Automatic boundary provider. All recursive children share symbolic and
/// numerical memo tables; an active ancestry detects recursive cycles.
pub struct RecursiveBoundary<'a> {
    backend: &'a dyn ReductionBackend,
    options: &'a FlowOptions,
    context: &'a RunContext,
    memo: Arc<Mutex<Memo>>,
    unsampled_flows: Arc<Mutex<BTreeMap<String, Arc<PreparedFlow>>>>,
    /// Exact, epsilon- and precision-independent region algebra, shared by
    /// every coordinate, refinement attempt and recursive child.
    regions: Arc<RegionCache>,
    ancestry: Vec<BTreeSet<String>>,
    terminal: Option<&'a dyn TerminalProvider>,
    vacuum_ft: Arc<crate::ft::FtEvaluator<'a>>,
    /// This coordinate's index among a fit grid's concurrent coordinates.
    coordinate: Option<(usize, usize)>,
    /// The Frobenius order boundary plans start from, if not the full one.
    planning_order: Option<usize>,
    /// Whether a sampled flow leaves the memo once its values are stored:
    /// on a fit grid's coordinates, each of which holds a memo of its own
    /// while it runs. A standalone provider keeps its sampled flows for a
    /// refinement at another precision.
    releases_sampled_flows: bool,
    /// The series order `options` would have under the per-digit law alone
    /// ([`child_numerical_options`]): what this provider's Feynman-parameter
    /// evaluations take, while its child flows take the matched order of
    /// [`matched_child_options`].
    law_series_order: usize,
}
impl<'a> RecursiveBoundary<'a> {
    pub fn new(
        backend: &'a dyn ReductionBackend,
        options: &'a FlowOptions,
        context: &'a RunContext,
    ) -> Self {
        Self {
            backend,
            options,
            context,
            memo: Arc::default(),
            unsampled_flows: Arc::default(),
            regions: Arc::default(),
            ancestry: vec![],
            terminal: None,
            vacuum_ft: Arc::new(crate::ft::FtEvaluator::new(backend, context)),
            coordinate: None,
            planning_order: Some(PLANNING_ORDER),
            releases_sampled_flows: false,
            law_series_order: options.series_order,
        }
    }
    pub fn with_terminal(mut self, terminal: &'a dyn TerminalProvider) -> Self {
        // Values computed with a prior provider may satisfy the same family,
        // target and precision key while having a different boundary source.
        self.memo = Arc::default();
        self.unsampled_flows = Arc::default();
        self.terminal = Some(terminal);
        self
    }
    /// Share `other`'s exact region algebra. The region cache holds no
    /// option-, terminal-, epsilon- or precision-dependent data, so a provider
    /// with different numerical options (a recovery attempt) may share it.
    pub(crate) fn sharing_regions(mut self, other: &RecursiveBoundary<'_>) -> Self {
        self.regions = other.regions.clone();
        self
    }
    #[cfg(test)]
    fn with_region_cache(mut self, regions: Arc<RegionCache>) -> Self {
        self.regions = regions;
        self
    }
    /// Counters of the shared exact region cache.
    #[cfg(test)]
    fn region_cache_stats(&self) -> RegionCacheStats {
        self.regions.stats()
    }
    /// Start a coordinate with its own epsilon-specific AMF flows and values.
    /// The exact unsampled flows, region algebra and FT evaluator remain shared;
    /// a sampled flow leaves its memo once its values are stored.
    #[cfg(test)]
    pub(crate) fn sampled_coordinate(&self) -> Self {
        Self {
            coordinate: None,
            ..self.sampled_coordinate_at(0, 1)
        }
    }

    /// As [`Self::sampled_coordinate`], for coordinate `index` of `total`
    /// concurrently evaluated coordinates. Their recursive sibling walks start
    /// at evenly spread siblings.
    pub(crate) fn sampled_coordinate_at(&self, index: usize, total: usize) -> Self {
        Self {
            coordinate: Some((index, total.max(1))),
            releases_sampled_flows: true,
            backend: self.backend,
            options: self.options,
            context: self.context,
            memo: Arc::default(),
            unsampled_flows: self.unsampled_flows.clone(),
            regions: self.regions.clone(),
            ancestry: self.ancestry.clone(),
            terminal: self.terminal,
            vacuum_ft: self.vacuum_ft.clone(),
            planning_order: self.planning_order,
            law_series_order: self.law_series_order,
        }
    }

    /// Plan boundaries from the first `order` Frobenius orders, or from the
    /// full basis.
    #[cfg(test)]
    fn with_planning_order(mut self, order: Option<usize>) -> Self {
        self.planning_order = order;
        self
    }

    /// Options of this provider's Feynman-parameter evaluations: the
    /// per-digit law of [`child_numerical_options`] from
    /// [`Self::law_series_order`].
    fn numerical_options(&self, p: Precision) -> FlowOptions {
        child_numerical_options_from(self.options, self.law_series_order, p)
    }
    /// Options of this provider's child flows, which match their infinity
    /// boundary by complete regions ([`matched_child_options`]), and the
    /// series order the per-digit law gives them.
    fn matched_flow_options(&self, p: Precision) -> (FlowOptions, usize) {
        matched_child_options(self.options, self.law_series_order, p)
    }
    fn child(&self, keys: BTreeSet<String>) -> Self {
        let mut ancestry = self.ancestry.clone();
        ancestry.push(keys);
        Self {
            backend: self.backend,
            options: self.options,
            context: self.context,
            memo: self.memo.clone(),
            unsampled_flows: self.unsampled_flows.clone(),
            regions: self.regions.clone(),
            ancestry,
            terminal: self.terminal,
            vacuum_ft: self.vacuum_ft.clone(),
            coordinate: self.coordinate,
            planning_order: self.planning_order,
            releases_sampled_flows: self.releases_sampled_flows,
            law_series_order: self.law_series_order,
        }
    }
    pub fn evaluate(
        &self,
        family: &IntegralFamily,
        target: &Integral,
        epsilon: &Rational,
        p: Precision,
    ) -> Result<ComplexFloat> {
        Ok(self
            .evaluate_many(family, std::slice::from_ref(target), epsilon, p)?
            .remove(0))
    }

    /// Evaluate related boundary integrals with one flow per mass placement.
    /// Target reductions are projected into the endpoint series before its
    /// physical limit is selected, including poles in reduction coefficients.
    pub fn evaluate_many(
        &self,
        family: &IntegralFamily,
        targets: &[Integral],
        epsilon: &Rational,
        p: Precision,
    ) -> Result<Vec<ComplexFloat>> {
        self.context.cancellation.check()?;
        if targets.is_empty() {
            return Ok(vec![]);
        }
        let family_key = boundary_family_key(family)?;
        let mut requests = BTreeMap::new();
        let mut output_keys = Vec::with_capacity(targets.len());
        for target in targets {
            family.validate_integral(target)?;
            let problem = family.integral_key(target)?;
            let value_key = format!("{problem}:{epsilon}:{}", p.bits);
            output_keys.push(value_key.clone());
            requests.insert(target.clone(), (problem, value_key));
        }
        // None selects all lines in nonvacuum families. Vacuum targets retain
        // their individual massive-line choice, so different choices never
        // share an auxiliary deformation accidentally.
        let mut groups = BTreeMap::<Option<usize>, Vec<(Integral, String, String)>>::new();
        for (target, (problem, value_key)) in requests {
            self.context.cancellation.check()?;
            if self
                .memo
                .lock()
                .map_err(memo_error)?
                .values
                .contains_key(&value_key)
            {
                continue;
            }
            if self.ancestry.iter().any(|frame| frame.contains(&problem)) {
                return Err(Error::Limit("recursive boundary cycle detected".into()));
            }
            if self.ancestry.len() >= 32 {
                return Err(Error::Limit("boundary recursion exceeds 32 levels".into()));
            }
            let custom = if let Some(provider) = self.terminal {
                crate::reduction::with_busy_deferral(false, || {
                    provider.evaluate(family, &target, epsilon, p)
                })?
            } else {
                None
            };
            let value = if let Some(value) = custom {
                if !p.finite(&value) {
                    return Err(Error::Numerical(
                        "nonfinite terminal provider result".into(),
                    ));
                }
                Some(value)
            } else if self.regions.scaleless(family, &target)? {
                Some(p.zero())
            } else if let Some(value) =
                crate::massless_banana::evaluate(family, &target, epsilon, p)?
            {
                Some(value)
            } else if let Some(value) = vacuum_terminal(family, &target, epsilon, p)? {
                Some(value)
            } else if let Some(plan) = crate::vacuum_peel::SingleMassPlan::find(family, &target)? {
                // Homogeneity removes one massive radial integration. The child
                // has strictly fewer loops and uses this same boundary provider.
                let child = self.child(BTreeSet::from([problem.clone()]));
                let value = child.evaluate(&plan.child, &plan.target, epsilon, p)?;
                let value = p.mul(&plan.prefactor(epsilon, p)?, &value);
                if !p.finite(&value) {
                    return Err(Error::Numerical(
                        "nonfinite single-mass boundary value".into(),
                    ));
                }
                Some(value)
            } else if family.external.is_empty()
                && family
                    .propagators
                    .iter()
                    .zip(&target.0)
                    .filter(|(d, n)| **n > 0 && !d.constant.is_zero())
                    .count()
                    == 1
            {
                Some(crate::reduction::with_busy_deferral(false, || {
                    self.vacuum_ft
                        .evaluate(family, &target, epsilon, &self.numerical_options(p))
                })?)
            } else {
                None
            };
            if let Some(value) = value {
                self.memo
                    .lock()
                    .map_err(memo_error)?
                    .values
                    .insert(value_key, value);
                continue;
            }
            let placement = if family.external.is_empty() {
                Some(
                    family
                        .propagators
                        .iter()
                        .zip(&target.0)
                        .position(|(d, &n)| n > 0 && !d.constant.is_zero())
                        .or_else(|| target.0.iter().position(|&n| n > 0))
                        .ok_or_else(|| Error::InvalidInput("empty boundary sector".into()))?,
                )
            } else {
                None
            };
            groups
                .entry(placement)
                .or_default()
                .push((target, problem, value_key));
        }
        for (placement, requests) in groups {
            self.context.cancellation.check()?;
            let (mut options, law_series_order) = self.matched_flow_options(p);
            let sampled = options.sampled_reduction
                && !options.refine_basis
                && family.loops.len() > 1
                && !(1..=4 * family.loops.len()).any(|difference| {
                    (epsilon * &Rational::from(2 * difference as i64)).is_integer()
                });
            options.mass_mode = placement.map_or(MassMode::All, |i| MassMode::Propagators(vec![i]));
            let targets = requests
                .iter()
                .map(|(target, _, _)| target.clone())
                .collect::<Vec<_>>();
            // PreparedFlow stores a reduction for each target. A family-only
            // cache key would accidentally reuse another target's projection.
            let mut key = format!(
                "{family_key}:{placement:?}:{targets:?}:{}:{}",
                options.skip_reduction, options.refine_basis
            );
            if sampled {
                key.push_str(&format!(":epsilon={epsilon}"));
            }
            let compute = || {
                let cached = if sampled {
                    self.memo
                        .lock()
                        .map_err(memo_error)?
                        .flows
                        .get(&key)
                        .cloned()
                } else {
                    self.unsampled_flows
                        .lock()
                        .map_err(memo_error)?
                        .get(&key)
                        .cloned()
                };
                let prepared = if let Some(v) = cached {
                    v
                } else {
                    let v = Arc::new(if sampled {
                        PreparedFlow::new_at_epsilon(
                            family,
                            &targets,
                            &KinematicPoint::default(),
                            self.backend,
                            &options,
                            self.context,
                            epsilon,
                        )?
                    } else {
                        PreparedFlow::new(
                            family,
                            &targets,
                            &KinematicPoint::default(),
                            self.backend,
                            &options,
                            self.context,
                        )?
                    });
                    if sampled {
                        self.memo
                            .lock()
                            .map_err(memo_error)?
                            .flows
                            .insert(key.clone(), v.clone());
                    } else {
                        self.unsampled_flows
                            .lock()
                            .map_err(memo_error)?
                            .insert(key.clone(), v.clone());
                    }
                    v
                };
                // One ancestry frame per recursive solve, regardless of batch size.
                let child = self.child(
                    requests
                        .iter()
                        .map(|(_, problem, _)| problem.clone())
                        .collect(),
                );
                let provider = RecursiveBoundary {
                    options: &options,
                    law_series_order,
                    ..child
                };
                // Only the preparation above may be deferred for a busy
                // shared graph; the flow itself always completes.
                crate::reduction::with_busy_deferral(false, || {
                    prepared.evaluate(epsilon, &options, &provider, self.context)
                })
            };
            let values = if self.terminal.is_none() {
                crate::sample_checkpoint::evaluate_boundary(
                    family,
                    &targets,
                    epsilon,
                    &options,
                    self.backend,
                    p,
                    compute,
                )?
            } else {
                compute()?
            };
            if values.len() != requests.len() {
                return Err(Error::Numerical("boundary batch result dimension".into()));
            }
            let released = {
                let mut memo = self.memo.lock().map_err(memo_error)?;
                for ((_, _, key), value) in requests.into_iter().zip(values) {
                    memo.values.insert(key, value);
                }
                // A sampled flow is asked for again only while its values
                // are missing (another walk of this coordinate evaluates it,
                // or its evaluation failed), or at another precision. On a
                // fit's coordinate its values are stored now: release it,
                // rather than hold every flow of the coordinate until the
                // sample ends, while every other coordinate holds its own;
                // another precision prepares it again, exactly as it was.
                if sampled && self.releases_sampled_flows {
                    memo.flows.remove(&key)
                } else {
                    None
                }
            };
            #[cfg(test)]
            if let Some(flow) = released {
                self.memo.lock().map_err(memo_error)?.released.push(flow);
            }
            // Dropped outside the memo's lock.
            #[cfg(not(test))]
            drop(released);
        }
        let memo = self.memo.lock().map_err(memo_error)?;
        output_keys
            .iter()
            .map(|key| {
                memo.values
                    .get(key)
                    .cloned()
                    .ok_or_else(|| Error::Numerical("missing boundary batch result".into()))
            })
            .collect()
    }
}

fn memo_error<T>(_: std::sync::PoisonError<T>) -> Error {
    Error::Numerical("boundary memo poisoned".into())
}

fn boundary_family_key(family: &IntegralFamily) -> Result<String> {
    Ok(format!(
        "{}:{family:?}",
        family.convert()?.family.fingerprint()
    ))
}

struct BoundaryRequestFamily {
    family: Arc<IntegralFamily>,
    targets: BTreeMap<Integral, String>,
}

/// An exact coefficient times a product of boundary integrals, identified
/// by their canonical value keys.
pub(crate) struct BoundaryProduct {
    pub(crate) coefficient: Atom,
    pub(crate) factors: Vec<String>,
}

pub fn scaleless(family: &IntegralFamily, integral: &Integral) -> Result<bool> {
    use rustred::sector::{
        Mask,
        zero::{Analyzer, Decision},
    };
    let converted = family.convert()?;
    let analyzer = Analyzer::try_unrestricted(&converted.family)
        .map_err(|e| Error::Reduction(e.to_string()))?;
    let mask = Mask::try_new(integral.0.iter().map(|&n| n > 0))
        .map_err(|e| Error::InvalidInput(e.to_string()))?;
    Ok(matches!(
        analyzer
            .analyze(&mask)
            .map_err(|e| Error::Reduction(e.to_string()))?,
        Decision::ProvedZero(_)
    ))
}

fn vacuum_terminal(
    family: &IntegralFamily,
    target: &Integral,
    epsilon: &Rational,
    p: Precision,
) -> Result<Option<ComplexFloat>> {
    if !family.external.is_empty() {
        return Ok(None);
    }
    let dimension = Rational::from(family.dimension) - epsilon * &Rational::from(2);
    let params = ahash::HashMap::from_iter([(Atom::var(family.epsilon), p.rational(epsilon))]);
    if family.loops.len() == 1 && target.0.len() == 1 && target.0[0] > 0 {
        let d = &family.propagators[0];
        let scale = p.eval(&d.scalar_products[0], &params)?;
        let m = p.neg(&p.div(&p.eval(&d.constant, &params)?, &scale));
        return Ok(Some(p.mul(
            &p.powi(&scale, -i64::from(target.0[0])),
            &vacuum::tadpole(target.0[0] as u32, &m, &dimension, p)?,
        )));
    }
    if family.loops.len() != 2 || target.0.len() != 3 || target.0.iter().any(|&n| n <= 0) {
        return Ok(None);
    }
    let masses = family
        .propagators
        .iter()
        .enumerate()
        .filter_map(|(i, d)| (!d.constant.is_zero()).then_some(i))
        .collect::<Vec<_>>();
    if masses.len() != 1 {
        return Ok(None);
    }
    let a = masses[0];
    let b = (0..3).find(|&j| j != a).unwrap();
    let c = (0..3).find(|&j| j != a && j != b).unwrap();
    let branches = family
        .propagators
        .iter()
        .map(|d| crate::regions::branch(d, 2))
        .collect::<Result<Vec<_>>>()?;
    let mut routing = crate::algebra::inverse(&[branches[a].clone(), branches[b].clone()])?;
    let third = crate::algebra::matmul(&[branches[c].clone()], &routing);
    if third[0].iter().any(|v| v.is_zero()) {
        return Ok(None);
    }
    let ratio = (&third[0][0] / &third[0][1]).together().cancel();
    for row in &mut routing {
        row[1] = (&row[1] * &ratio).together().cancel();
    }
    let transformed = family.transform_loops(&routing)?;
    let scales = [
        transformed.propagators[a].scalar_products[0].clone(),
        transformed.propagators[b].scalar_products[2].clone(),
        transformed.propagators[c].scalar_products[0].clone(),
    ];
    let mass = (-&transformed.propagators[a].constant / &scales[0])
        .together()
        .cancel();
    let indices = [target.0[a] as u32, target.0[b] as u32, target.0[c] as u32];
    let mut value = vacuum::single_mass_sunset(indices, &p.eval(&mass, &params)?, &dimension, p)?;
    for (s, n) in scales.iter().zip(indices) {
        value = p.mul(&value, &p.powi(&p.eval(s, &params)?, -i64::from(n)));
    }
    let determinant = p.eval(&crate::algebra::determinant(routing), &params)?;
    let jacobian = ComplexFloat::new(p.norm(&determinant), p.real(0));
    Ok(Some(
        p.mul(&value, &p.pow(&jacobian, &p.rational(&dimension))),
    ))
}

impl BoundaryProvider for RecursiveBoundary<'_> {
    fn matches_complete_regions(&self) -> bool {
        true
    }

    fn leading(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        epsilon: &Rational,
        p: Precision,
    ) -> Result<Vec<LeadingBoundary>> {
        OneLoopBoundary.leading(family, basis, epsilon, p)
    }
    fn constants(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        epsilon: &Rational,
        p: Precision,
        solutions: &FrobeniusBasis,
    ) -> Result<Vec<ComplexFloat>> {
        let (_, shifted) =
            family.deform(symbol!("symbolica_amflow::eta"), &self.options.mass_mode)?;
        self.constants_with_deformation(family, basis, &shifted, epsilon, p, solutions)
    }

    fn constants_with_deformation(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &FrobeniusBasis,
    ) -> Result<Vec<ComplexFloat>> {
        let pending =
            match self.plan_boundary(family, basis, shifted, epsilon, p, solutions, false)? {
                BoundaryPlan::Leading(constants) => return Ok(constants),
                BoundaryPlan::Regions(pending) => pending,
                BoundaryPlan::Truncated(_) => return Err(complete_plan_truncated()),
            };
        let check_digits = pending.check_digits;
        let data = self.collect_regions(pending, epsilon, p)?;
        match_region_constants(solutions, &data, check_digits, None).map(|(constants, _)| constants)
    }

    fn constants_with_refinement(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut FrobeniusBasis,
        refine: &dyn Fn(Precision) -> Result<FrobeniusBasis>,
    ) -> Result<Vec<ComplexFloat>> {
        let pending =
            match self.plan_boundary(family, basis, shifted, epsilon, p, solutions, false)? {
                BoundaryPlan::Leading(constants) => return Ok(constants),
                BoundaryPlan::Regions(pending) => pending,
                BoundaryPlan::Truncated(_) => return Err(complete_plan_truncated()),
            };
        let check_digits = pending.check_digits;
        let data = if pending.requests.is_empty() {
            self.collect_regions(pending, epsilon, p)?
        } else {
            // Recursive children do not read this basis. Release it while
            // they run, so each worker's recursion holds at most the active
            // flow's basis instead of one full basis per ancestor, and
            // rebuild it (deterministically, at the same precision and
            // order) before matching.
            let precision = solutions.precision;
            *solutions = FrobeniusBasis {
                columns: Vec::new(),
                precision,
            };
            let data = self.collect_regions(pending, epsilon, p)?;
            *solutions = refine(precision)?;
            data
        };
        let (constants, refined) =
            match_region_constants(solutions, &data, check_digits, Some(refine))?;
        if let Some(refined) = refined {
            *solutions = refined;
        }
        Ok(constants)
    }

    fn planning_order(&self) -> Option<usize> {
        self.planning_order
    }

    fn constants_with_planning_prefix(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut FrobeniusBasis,
        refine: &dyn Fn(Precision) -> Result<FrobeniusBasis>,
    ) -> Result<Vec<ComplexFloat>> {
        // Only a boundary with recursive values releases the basis while
        // they are collected. Every other boundary, and a plan the prefix
        // cannot certify, uses the complete basis as before.
        let pending =
            match self.plan_boundary(family, basis, shifted, epsilon, p, solutions, true)? {
                BoundaryPlan::Regions(pending) if !pending.requests.is_empty() => pending,
                plan => {
                    #[cfg(test)]
                    planning_tests::record(if matches!(plan, BoundaryPlan::Truncated(_)) {
                        1
                    } else {
                        2
                    });
                    #[cfg(not(test))]
                    let _ = plan;
                    *solutions = refine(solutions.precision)?;
                    return self.constants_with_refinement(
                        family, basis, shifted, epsilon, p, solutions, refine,
                    );
                }
            };
        #[cfg(test)]
        planning_tests::record(0);
        let check_digits = pending.check_digits;
        let precision = solutions.precision;
        *solutions = FrobeniusBasis {
            columns: Vec::new(),
            precision,
        };
        let planned = (pending.powers.clone(), pending.orders.clone());
        let data = self.collect_regions(pending, epsilon, p)?;
        // The children ran without any basis; build the complete one once.
        *solutions = refine(precision)?;
        self.match_planned(
            family,
            basis,
            shifted,
            epsilon,
            p,
            solutions,
            refine,
            planned,
            data,
            check_digits,
        )
    }

    #[allow(clippy::too_many_arguments, private_interfaces)]
    fn constants_with_retained_basis(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut FrobeniusBasis,
        refine: &dyn Fn(Precision) -> Result<FrobeniusBasis>,
        retained: &dyn Fn(Precision, &Retention, RetainedReads) -> Result<Option<RetainedBasis>>,
    ) -> Result<(Vec<ComplexFloat>, Option<RetainedBasis>)> {
        // As the planning prefix, for any region plan the prefix certifies:
        // the complete basis streams once the children have run, keeping
        // what the plan and match read. A boundary without recursive values
        // checks the prefix plan against the complete basis exactly as the
        // complete basis would have planned. A region plan the prefix cannot
        // certify is planned from the complete basis streamed with the same
        // retention before the children run, as the complete basis plans it.
        // Any read the retention did not keep falls back to the complete
        // basis.
        let precision = solutions.precision;
        let exponents = solutions
            .columns
            .iter()
            .map(|column| column.exponent.clone())
            .collect::<Vec<_>>();
        let retention = |powers: &[Vec<Atom>]| {
            crate::boundary::region_retention(&exponents, powers, MAX_REGION_HALF_ORDER)
        };
        let (pending, retention) =
            match self.plan_boundary(family, basis, shifted, epsilon, p, solutions, true)? {
                BoundaryPlan::Regions(pending) => {
                    #[cfg(test)]
                    planning_tests::record(0);
                    let retention = retention(&pending.powers);
                    (pending, retention)
                }
                BoundaryPlan::Truncated(Some(powers)) => {
                    let retention = retention(&powers);
                    let planned = self.plan_retained(
                        family, basis, shifted, epsilon, p, solutions, &retention, retained,
                    )?;
                    let Some(pending) = planned else {
                        // As the planning prefix of a plan it cannot certify.
                        #[cfg(test)]
                        planning_tests::record(1);
                        *solutions = refine(precision)?;
                        return self
                            .constants_with_refinement(
                                family, basis, shifted, epsilon, p, solutions, refine,
                            )
                            .map(|constants| (constants, None));
                    };
                    (pending, retention)
                }
                _ => {
                    return self
                        .constants_with_planning_prefix(
                            family, basis, shifted, epsilon, p, solutions, refine,
                        )
                        .map(|constants| (constants, None));
                }
            };
        let check_digits = pending.check_digits;
        *solutions = FrobeniusBasis {
            columns: Vec::new(),
            precision,
        };
        let planned = (pending.powers.clone(), pending.orders.clone());
        let data = self.collect_regions(pending, epsilon, p)?;
        if let Some(kept) = retained(precision, &retention, RetainedReads::Match)? {
            let matched = self.match_retained(
                family,
                basis,
                shifted,
                epsilon,
                p,
                kept,
                retained,
                &retention,
                &planned,
                &data,
                check_digits,
            )?;
            if let Some((constants, kept)) = matched {
                return Ok((constants, Some(kept)));
            }
        }
        *solutions = refine(precision)?;
        self.match_planned(
            family,
            basis,
            shifted,
            epsilon,
            p,
            solutions,
            refine,
            planned,
            data,
            check_digits,
        )
        .map(|constants| (constants, None))
    }
}

impl RecursiveBoundary<'_> {
    /// The end of [`BoundaryProvider::constants_with_planning_prefix`] once
    /// the complete basis is built: check the plan, plan and collect again
    /// should it differ, and match.
    #[allow(clippy::too_many_arguments)]
    fn match_planned(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut FrobeniusBasis,
        refine: &dyn Fn(Precision) -> Result<FrobeniusBasis>,
        planned: (Vec<Vec<Atom>>, Vec<Vec<Option<usize>>>),
        mut data: Vec<Vec<RegionBoundary>>,
        check_digits: u32,
    ) -> Result<Vec<ComplexFloat>> {
        // The plan depends on the basis only through these orders, which
        // the prefix certified for a basis with the same lowest orders.
        // Should the complete basis plan others, plan and collect again:
        // the values already collected are memoized.
        let (powers, orders) = planned;
        if solutions.region_orders_at_digits(&powers, MAX_REGION_HALF_ORDER, check_digits)?
            != orders
        {
            #[cfg(test)]
            planning_tests::record(3);
            data = match self.plan_boundary(family, basis, shifted, epsilon, p, solutions, false)? {
                BoundaryPlan::Leading(constants) => return Ok(constants),
                BoundaryPlan::Regions(pending) => self.collect_regions(pending, epsilon, p)?,
                BoundaryPlan::Truncated(_) => return Err(complete_plan_truncated()),
            };
        }
        let (constants, refined) =
            match_region_constants(solutions, &data, check_digits, Some(refine))?;
        if let Some(refined) = refined {
            *solutions = refined;
        }
        Ok(constants)
    }

    /// The plan of the complete basis, read from it streamed at the precision
    /// of the prefix in `solutions` with `retention` (released first: the
    /// stream does not read it). `None` when the stream is declined, or the
    /// plan read a coefficient the retention did not keep: the complete
    /// basis must then plan. The retained basis is released before the
    /// children the plan requests run; the match streams it again.
    #[allow(clippy::too_many_arguments)]
    fn plan_retained(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut FrobeniusBasis,
        retention: &Retention,
        retained: &dyn Fn(Precision, &Retention, RetainedReads) -> Result<Option<RetainedBasis>>,
    ) -> Result<Option<PendingRegions>> {
        let precision = solutions.precision;
        *solutions = FrobeniusBasis {
            columns: Vec::new(),
            precision,
        };
        #[cfg(test)]
        let shrunk;
        #[cfg(test)]
        let retention = if planning_tests::SHRINK.with(std::cell::Cell::get) {
            let mut kept = retention.clone();
            kept.dense[1] = 0;
            kept.rows[1].clear();
            shrunk = kept;
            &shrunk
        } else {
            retention
        };
        let Some(kept) = retained(precision, retention, RetainedReads::Plan)? else {
            return Ok(None);
        };
        match self.plan_boundary_from(
            family,
            basis,
            shifted,
            epsilon,
            p,
            PlanBasis::Retained(&kept),
        ) {
            Ok(BoundaryPlan::Regions(pending)) => {
                #[cfg(test)]
                planning_tests::record(4);
                Ok(Some(pending))
            }
            // Only a leading match truncates the plan of a complete basis,
            // and it never streams.
            Ok(_) => Ok(None),
            Err(_) if kept.missed() => Ok(None),
            Err(error) => Err(error),
        }
    }

    /// [`Self::match_planned`] on a retained basis: the constants and the
    /// basis they were matched on (refined if the match was precision
    /// limited), or `None` if a read missed what the retention kept, or a
    /// retained refinement was declined, and the complete basis must match
    /// instead. Every other outcome is the complete basis's.
    #[allow(clippy::too_many_arguments)]
    fn match_retained(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        kept: RetainedBasis,
        retained: &dyn Fn(Precision, &Retention, RetainedReads) -> Result<Option<RetainedBasis>>,
        retention: &Retention,
        planned: &(Vec<Vec<Atom>>, Vec<Vec<Option<usize>>>),
        data: &[Vec<RegionBoundary>],
        check_digits: u32,
    ) -> Result<Option<(Vec<ComplexFloat>, RetainedBasis)>> {
        let (powers, orders) = planned;
        let replanned = match crate::boundary::region_orders_at_digits(
            &kept,
            powers,
            MAX_REGION_HALF_ORDER,
            check_digits,
        ) {
            Ok(complete) if &complete == orders => None,
            Ok(_) => {
                #[cfg(test)]
                planning_tests::record(3);
                match self.plan_boundary_from(
                    family,
                    basis,
                    shifted,
                    epsilon,
                    p,
                    PlanBasis::Retained(&kept),
                ) {
                    Ok(BoundaryPlan::Regions(pending)) => {
                        Some(self.collect_regions(pending, epsilon, p)?)
                    }
                    Ok(_) => return Ok(None),
                    Err(_) if kept.missed() => return Ok(None),
                    Err(error) => return Err(error),
                }
            }
            Err(_) if kept.missed() => return Ok(None),
            Err(error) => return Err(error),
        };
        let data = replanned.as_deref().unwrap_or(data);
        let rhs = kept.precision;
        let check_digits = match_digits(check_digits);
        match crate::boundary::match_regions_with_precision_hint(&kept, data, rhs, check_digits) {
            Ok(constants) => Ok(Some((constants, kept))),
            Err(_) if kept.missed() => Ok(None),
            Err(failure) => {
                let Some(precision) = failure.refined_precision else {
                    return Err(match_error(failure, check_digits));
                };
                // As `match_region_constants`: regenerate only the basis and
                // check the same region inventory at the original tolerance.
                crate::path_ledger::count(crate::path_ledger::Path::BoundaryRefinedMatch);
                let Some(refined) = retained(precision, retention, RetainedReads::Match)? else {
                    return Ok(None);
                };
                match crate::boundary::match_regions_with_precision_hint(
                    &refined,
                    data,
                    rhs,
                    check_digits,
                ) {
                    Ok(constants) => Ok(Some((constants, refined))),
                    Err(_) if refined.missed() => Ok(None),
                    Err(failure) => Err(match_error(failure, check_digits)),
                }
            }
        }
    }
}

fn complete_plan_truncated() -> Error {
    Error::Numerical("a complete Frobenius basis planned as a truncated prefix".into())
}

/// The Frobenius order a recursive boundary plans from. Region planning
/// usually reads only the basis' lowest few orders, and a recursive boundary
/// releases its basis while the children run, so the full-order basis is
/// built once, after they have finished. A plan the prefix cannot certify
/// uses the complete basis.
const PLANNING_ORDER: usize = 8;

/// The highest half-order of a region series a boundary plan may request.
const MAX_REGION_HALF_ORDER: usize = 32;

/// Region data still to be collected from recursive boundary values.
struct PendingRegions {
    check_digits: u32,
    /// Region powers and the region orders they need, as planned.
    powers: Vec<Vec<Atom>>,
    orders: Vec<Vec<Option<usize>>>,
    parameters: ahash::HashMap<Atom, ComplexFloat>,
    data: Vec<Vec<RegionBoundary>>,
    pending: Vec<(usize, usize, ComplexFloat, Arc<region_cache::RegionTerms>)>,
    requests: Vec<BoundaryRequestFamily>,
}

/// The basis a plan reads.
#[derive(Clone, Copy)]
enum PlanBasis<'a> {
    /// The lowest orders: a plan they cannot certify is truncated.
    Prefix(&'a FrobeniusBasis),
    Complete(&'a FrobeniusBasis),
    Retained(&'a RetainedBasis),
}

enum BoundaryPlan {
    Leading(Vec<ComplexFloat>),
    Regions(PendingRegions),
    /// A planning prefix cannot fix the plan of the complete basis. A
    /// region plan keeps its region powers; a leading match has none.
    Truncated(Option<Vec<Vec<Atom>>>),
}

impl RecursiveBoundary<'_> {
    /// Plan the region coefficients the basis needs. Only this step and the
    /// final match read the Frobenius basis. With `prefix`, `solutions`
    /// holds only the basis' lowest orders, and the plan is
    /// [`BoundaryPlan::Truncated`] unless it is that of the complete basis.
    #[allow(clippy::too_many_arguments)]
    fn plan_boundary(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &FrobeniusBasis,
        prefix: bool,
    ) -> Result<BoundaryPlan> {
        let solutions = if prefix {
            PlanBasis::Prefix(solutions)
        } else {
            PlanBasis::Complete(solutions)
        };
        self.plan_boundary_from(family, basis, shifted, epsilon, p, solutions)
    }

    /// [`Self::plan_boundary`] from a prefix, a complete or a retained
    /// basis. A retained basis plans as the complete one would, or fails
    /// with a read it did not keep.
    #[allow(clippy::too_many_arguments)]
    fn plan_boundary_from(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: PlanBasis<'_>,
    ) -> Result<BoundaryPlan> {
        crate::boundary::validate_deformation_mask(family, shifted)?;
        let check_digits = boundary_constraint_digits(self.options, p)?;
        if family.loops.len() == 1
            && crate::boundary::all_physical_lines_shifted(family, shifted)
            && family
                .propagators
                .iter()
                .all(|d| d.scalar_products.first() == Some(&Atom::num(1)))
        {
            // The leading match reads every order up to the largest leading
            // offset, which a planning prefix need not reach: match once,
            // on the complete basis. A retained basis never plans this
            // family: it is built after a region plan.
            let PlanBasis::Complete(solutions) = solutions else {
                return Ok(BoundaryPlan::Truncated(None));
            };
            return solutions
                .match_leading_at_digits(&self.leading(family, basis, epsilon, p)?, check_digits)
                .map(BoundaryPlan::Leading);
        }
        // Exact region algebra comes from the shared cache. Region orders,
        // numerical Jacobians, coefficients, recursive values and the match
        // itself depend on epsilon and precision and are recomputed here.
        let plan = self.regions.plan(family, shifted)?;
        let parameters =
            ahash::HashMap::from_iter([(Atom::var(family.epsilon), p.rational(epsilon))]);
        let region_powers = basis
            .iter()
            .map(|integral| self.regions.powers(&plan, family, integral, shifted))
            .collect::<Result<Vec<_>>>()?;
        let powers = region_powers
            .iter()
            .map(|powers| powers.powers.clone())
            .collect::<Vec<_>>();
        let orders = match solutions {
            PlanBasis::Prefix(solutions) => match solutions.prefix_region_orders_at_digits(
                &powers,
                MAX_REGION_HALF_ORDER,
                check_digits,
            )? {
                Some(orders) => orders,
                None => return Ok(BoundaryPlan::Truncated(Some(powers))),
            },
            PlanBasis::Complete(solutions) => {
                solutions.region_orders_at_digits(&powers, MAX_REGION_HALF_ORDER, check_digits)?
            }
            PlanBasis::Retained(kept) => crate::boundary::region_orders_at_digits(
                kept,
                &powers,
                MAX_REGION_HALF_ORDER,
                check_digits,
            )?,
        };
        crate::path_ledger::count(crate::path_ledger::Path::RegionPlan);
        self.context.emit(Progress::BoundaryPlan {
            basis_size: basis.len(),
            region_series: orders
                .iter()
                .flatten()
                .filter(|order| order.is_some())
                .count(),
            coefficients: orders
                .iter()
                .flatten()
                .flatten()
                .map(|order| order + 1)
                .sum(),
            max_half_order: orders
                .iter()
                .flatten()
                .flatten()
                .copied()
                .max()
                .unwrap_or(0),
        })?;
        let measure =
            p.rational(&(Rational::from(family.dimension) - epsilon * &Rational::from(2)));
        let mut jacobians = vec![None; plan.regions.len()];
        let mut data = vec![Vec::new(); basis.len()];
        let mut pending = Vec::new();
        let mut requests = BTreeMap::<String, BoundaryRequestFamily>::new();
        for (i, integral) in basis.iter().enumerate() {
            for r in 0..plan.regions.len() {
                self.context.cancellation.check()?;
                // Empty arrays retain unknown regions/parity classes. Computed
                // coefficients are filled only after their factor values exist.
                for (parity, exponent) in region_powers[i].exponents[r].iter().enumerate() {
                    let count = orders[i][r].map_or(0, |order| (order + 2 - parity) / 2);
                    data[i].push(RegionBoundary {
                        exponent: exponent.clone(),
                        coefficients: vec![p.zero(); count],
                    });
                }
                let Some(half_order) = orders[i][r] else {
                    continue;
                };
                let terms = self
                    .regions
                    .terms(&plan, family, integral, shifted, r, half_order)?;
                let jacobian = match &jacobians[r] {
                    Some(jacobian) => ComplexFloat::clone(jacobian),
                    None => {
                        let determinant = p.eval(&terms.jacobian_determinant, &parameters)?;
                        let jacobian = p.pow(
                            &ComplexFloat::new(p.norm(&determinant), p.real(0)),
                            &measure,
                        );
                        jacobians[r] = Some(jacobian.clone());
                        jacobian
                    }
                };
                for request in &terms.requests {
                    let entry = requests
                        .entry(request.family_key.clone())
                        .or_insert_with(|| BoundaryRequestFamily {
                            family: request.family.clone(),
                            targets: BTreeMap::new(),
                        });
                    for (target, key) in &request.targets {
                        entry
                            .targets
                            .entry(target.clone())
                            .or_insert_with(|| key.clone());
                    }
                }
                pending.push((i, r, jacobian, terms));
            }
        }
        Ok(BoundaryPlan::Regions(PendingRegions {
            check_digits,
            powers,
            orders,
            parameters,
            data,
            pending,
            requests: requests.into_values().collect(),
        }))
    }

    /// Evaluate the recursive boundary values and fill the region data.
    fn collect_regions(
        &self,
        planned: PendingRegions,
        epsilon: &Rational,
        p: Precision,
    ) -> Result<Vec<Vec<RegionBoundary>>> {
        let PendingRegions {
            parameters,
            mut data,
            pending,
            requests,
            ..
        } = planned;
        let mut values = BTreeMap::new();
        let evaluate = |request: &BoundaryRequestFamily, defer: bool| {
            self.context.cancellation.check()?;
            let (targets, keys): (Vec<_>, Vec<_>) = request
                .targets
                .iter()
                .map(|(target, key)| (target.clone(), key.clone()))
                .unzip();
            let evaluated = crate::reduction::with_busy_deferral(defer, || {
                self.evaluate_many(&request.family, &targets, epsilon, p)
            })?;
            Ok::<_, Error>(keys.into_iter().zip(evaluated).collect::<Vec<_>>())
        };
        // Sibling families are independent and their values are stored by
        // key, so their order does not change any value. Concurrent
        // coordinates start at evenly spread siblings, so cold shared
        // reduction graphs of different families build in parallel. A sibling
        // whose graph another worker is building is deferred while other
        // siblings remain; only then does this worker wait (and help). The
        // siblings are walked heaviest first ([`heaviest_first`], E10 lever
        // H): the first coordinate starts the family most likely to block
        // every coordinate at once, the others start spread over the rest.
        let mut requests = requests;
        heaviest_first(&mut requests);
        let start = match self.coordinate {
            Some((index, total)) => spread_sibling_offset(index, total, requests.len()),
            None => hashed_sibling_offset(epsilon, requests.len()),
        };
        let queue = requests[start..]
            .iter()
            .chain(&requests[..start])
            .collect::<Vec<_>>();
        let dags = self.context.symbolic_dags();
        // Other sample workers may evaluate siblings of each pass, at this
        // depth of the recursion as at every other. A failure stops the
        // pass from starting later siblings; siblings before it still run.
        let depth = self.ancestry.len();
        let walked = walk_siblings(
            queue,
            |queue| {
                crate::reduction::map_until_failure(
                    dags.as_deref().map(|dags| dags.siblings()),
                    depth,
                    queue,
                    |request| evaluate(request, true),
                    |outcome| {
                        outcome
                            .as_ref()
                            .is_err_and(|error| !crate::reduction::is_busy_shared_graph(error))
                    },
                    |outcome| {
                        outcome
                            .as_ref()
                            .is_err_and(crate::reduction::is_busy_shared_graph)
                    },
                )
            },
            |request| evaluate(request, false),
            // While every remaining sibling waits for another worker's
            // graph, run an offered sibling of this depth or deeper.
            || {
                dags.as_deref()
                    .is_some_and(|dags| dags.siblings().help_blocked(depth))
            },
        )?;
        for evaluated in walked {
            values.extend(evaluated);
        }
        for (component, region, jacobian, terms) in pending {
            for (k, products) in terms.coefficients.iter().enumerate() {
                self.context.cancellation.check()?;
                let mut value = p.zero();
                for product in products {
                    let mut term = p.eval(&product.coefficient, &parameters)?;
                    for key in &product.factors {
                        let factor = values.get(key).ok_or_else(|| {
                            Error::Numerical("missing collected boundary factor".into())
                        })?;
                        term = p.mul(&term, factor);
                    }
                    value = p.add(&value, &term);
                }
                data[component][2 * region + k % 2].coefficients[k / 2] = p.mul(&value, &jacobian);
            }
        }
        Ok(data)
    }
}

/// Evaluate sibling families in walk order, `pass` running a whole queue
/// (each sibling may be deferred because another worker builds its shared
/// graph) and `wait` one sibling, waiting for (and helping) such a build.
/// Deferred siblings run in later passes; when every remaining one is
/// deferred, `help` runs one sibling offered by another walk if it can
/// (returning whether it did) and the queue is looked at again, and only
/// otherwise the first is waited for. The first failure in walk order is
/// returned whichever siblings were busy: before a failure is returned,
/// every sibling deferred ahead of it is waited for, and its failure wins.
fn walk_siblings<'r, R, T>(
    mut queue: Vec<&'r R>,
    pass: impl Fn(&[&'r R]) -> Vec<Option<Result<T>>>,
    wait: impl Fn(&'r R) -> Result<T>,
    help: impl Fn() -> bool,
) -> Result<Vec<T>> {
    let mut out = Vec::new();
    while !queue.is_empty() {
        let outcomes = pass(&queue);
        let mut deferred = Vec::new();
        let mut progressed = false;
        let mut failure = None;
        for (request, outcome) in queue.into_iter().zip(outcomes) {
            match outcome {
                Some(Err(error)) if crate::reduction::is_busy_shared_graph(&error) => {
                    deferred.push(request);
                }
                Some(Ok(value)) => {
                    out.push(value);
                    progressed = true;
                }
                Some(Err(error)) => {
                    failure = Some(error);
                    break;
                }
                // Only siblings after a failure are skipped.
                None => deferred.push(request),
            }
        }
        if let Some(error) = failure {
            for request in deferred {
                out.push(wait(request)?);
            }
            return Err(error);
        }
        if !progressed && let Some(first) = deferred.first() {
            // Every remaining sibling waits for another worker's build:
            // help another walk meanwhile, or wait for the first.
            if !help() {
                out.push(wait(first)?);
                deferred.remove(0);
            }
        }
        queue = deferred;
    }
    Ok(out)
}

/// The structural weight a sibling boundary family is walked by
/// ([`heaviest_first`]): its loops, the most lines a target of it has
/// active (positive indices among the physical propagators), its
/// propagators, then its targets.
fn sibling_weight(request: &BoundaryRequestFamily) -> (usize, usize, usize, usize) {
    let family = &request.family;
    let lines = request
        .targets
        .keys()
        .map(|target| target.0.iter().take(family.physical_propagators).filter(|&&a| a > 0).count())
        .max()
        .unwrap_or(0);
    (family.loops.len(), lines, family.propagators.len(), request.targets.len())
}

/// Orders sibling boundary families heaviest first by [`sibling_weight`],
/// ties in their key order (E10, lever H): the coordinate that starts at
/// the first sibling starts the family most likely to block every
/// coordinate (D0434's 105-master boundary family beside 332 small ones)
/// at once. Pure scheduling: the values are stored by key.
fn heaviest_first(requests: &mut [BoundaryRequestFamily]) {
    requests.sort_by_cached_key(|request| std::cmp::Reverse(sibling_weight(request)));
}

/// A deterministic starting sibling for a coordinate without a grid index.
fn hashed_sibling_offset(epsilon: &Rational, siblings: usize) -> usize {
    if siblings < 2 {
        return 0;
    }
    let digest = blake3::hash(epsilon.to_string().as_bytes());
    let word = u64::from_le_bytes(digest.as_bytes()[..8].try_into().expect("eight bytes"));
    (word % siblings as u64) as usize
}

/// Coordinate `index` of `total` starts `index/total` of the way through
/// its siblings, so concurrent coordinates partition the sibling list evenly.
fn spread_sibling_offset(index: usize, total: usize, siblings: usize) -> usize {
    if siblings < 2 || total < 2 {
        return 0;
    }
    (index % total) * siblings / total
}

/// Decimal digits by which the largest relative residual of an inconsistent
/// boundary match must lie below the terms of its equation for the
/// inconsistency to be the precision's ([`match_error`]): the residual left
/// by data and a basis accurate only to the working digits. A genuine
/// inconsistency (a missing region, a wrong boundary value) leaves a
/// residual within a few digits of its terms.
const PRECISION_LIMITED_RESIDUAL_DIGITS: f64 = 20.0;

/// Prefix of the failure of a precision-limited boundary match
/// ([`match_error`]).
const PRECISION_LIMITED_MATCH: &str = "precision-limited boundary match";

/// A precision-limited boundary match ([`match_shortfall`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct MatchShortfall {
    /// The check digits the match was judged at.
    pub(crate) check_digits: u32,
    /// Decimal digits by which its largest relative residual exceeded
    /// their tolerance.
    pub(crate) excess_digits: f64,
}

/// The error of a boundary match judged at `check_digits` that failed with
/// `failure`. Inconsistent constraints whose largest relative residual lies
/// at least [`PRECISION_LIMITED_RESIDUAL_DIGITS`] below the terms of its
/// equation are marked as precision limited, with the check digits and the
/// residual's excess over their tolerance ([`match_shortfall`]), so that the
/// flow repeats its evaluation at more working digits and matches at the
/// same check digits (`engine::precision_retries`,
/// [`with_kept_match_digits`]); a flow that does not returns the
/// inconsistency unmarked ([`unmarked`]). D2603 (epsilon = 1/187500): 2 of
/// 2,419 equations violated, by a relative residual of 1.67e-68 against a
/// tolerance of 1e-71, and the whole sample was recomputed for 44 minutes.
/// Every other failure is returned as it is.
fn match_error(failure: crate::numeric::ConstraintFailure, check_digits: u32) -> Error {
    match (failure.error, failure.residual_digits) {
        (Error::Numerical(message), Some(below)) if below >= PRECISION_LIMITED_RESIDUAL_DIGITS => {
            let excess = (f64::from(check_digits) - below).max(0.0);
            Error::Numerical(format!(
                "{PRECISION_LIMITED_MATCH} [{check_digits} check digits, {excess:.2} digits over, {below:.1} digits below its terms]: {message}"
            ))
        }
        (error, _) => error,
    }
}

/// The precision-limited boundary match `error` reports ([`match_error`]),
/// if it is one.
pub(crate) fn match_shortfall(error: &Error) -> Option<MatchShortfall> {
    let Error::Numerical(message) = error else {
        return None;
    };
    let (digits, rest) = message
        .strip_prefix(PRECISION_LIMITED_MATCH)?
        .strip_prefix(" [")?
        .split_once(" check digits, ")?;
    let (excess, _) = rest.split_once(" digits over, ")?;
    Some(MatchShortfall {
        check_digits: digits.parse().ok()?,
        excess_digits: excess.parse().ok()?,
    })
}

/// `error` without the mark of a precision-limited boundary match
/// ([`match_error`]): the inconsistency a flow returns when it did not
/// repeat the match, so that no flow evaluating it takes it for its own.
pub(crate) fn unmarked(error: Error) -> Error {
    match error {
        Error::Numerical(message) if message.starts_with(PRECISION_LIMITED_MATCH) => {
            let plain = message.split_once("]: ").map(|(_, plain)| plain.to_string());
            Error::Numerical(plain.unwrap_or(message))
        }
        error => error,
    }
}

thread_local! {
    /// The check digits the boundary match of the flow whose constants this
    /// thread matches is judged at, if its evaluation keeps those of an
    /// earlier attempt ([`with_kept_match_digits`]).
    static KEPT_MATCH_DIGITS: std::cell::Cell<Option<u32>> = const { std::cell::Cell::new(None) };
}

/// Run `f`, the match of a flow's boundary constants, judging its boundary
/// match at `digits` ([`match_digits`]); `None` judges it at the digits it
/// plans. A flow's retry at more working digits for a precision-limited
/// match keeps those of the attempt before (`engine::precision_retries`).
/// Every flow evaluation sets its own (`engine::PreparedFlow::evaluate_once`),
/// so the recursive children it evaluates on this thread meanwhile match at
/// theirs; the previous value is restored afterwards, also when unwinding.
pub(crate) fn with_kept_match_digits<R>(digits: Option<u32>, f: impl FnOnce() -> R) -> R {
    struct Restore(Option<u32>);
    impl Drop for Restore {
        fn drop(&mut self) {
            KEPT_MATCH_DIGITS.with(|kept| kept.set(self.0));
        }
    }
    let _restore = Restore(KEPT_MATCH_DIGITS.with(|kept| kept.replace(digits)));
    f()
}

/// The check digits a boundary match planned at `planned` is judged at:
/// those an evaluation kept ([`with_kept_match_digits`]), or `planned`.
fn match_digits(planned: u32) -> u32 {
    KEPT_MATCH_DIGITS.with(std::cell::Cell::get).unwrap_or(planned)
}

pub(crate) fn match_region_constants(
    solutions: &FrobeniusBasis,
    data: &[Vec<RegionBoundary>],
    check_digits: u32,
    refine: Option<&dyn Fn(Precision) -> Result<FrobeniusBasis>>,
) -> Result<(Vec<ComplexFloat>, Option<FrobeniusBasis>)> {
    let check_digits = match_digits(check_digits);
    match solutions.match_regions_with_precision_hint(data, solutions.precision, check_digits) {
        Ok(constants) => Ok((constants, None)),
        Err(failure) => {
            let (Some(refine), Some(precision)) = (refine, failure.refined_precision) else {
                return Err(match_error(failure, check_digits));
            };
            // Region values have already been collected at the original
            // precision. Regenerate only the differential-equation basis and
            // check the same region inventory at the original tolerance.
            crate::path_ledger::count(crate::path_ledger::Path::BoundaryRefinedMatch);
            let refined = refine(precision)?;
            let constants = refined
                .match_regions_with_precision_hint(data, solutions.precision, check_digits)
                .map_err(|failure| match_error(failure, check_digits))?;
            Ok((constants, Some(refined)))
        }
    }
}

fn nominal_working_digits(parent: &FlowOptions, p: Precision) -> u32 {
    (((u64::from(p.bits.saturating_sub(16)) * 1000) / 3322) as u32)
        .saturating_sub(parent.arithmetic_guard_digits)
        .max(parent.digits + parent.guard_digits)
}

fn boundary_constraint_digits(parent: &FlowOptions, p: Precision) -> Result<u32> {
    if parent.arithmetic_guard_digits == 0 {
        return Ok(p.bits / 5);
    }
    // Keep the unguarded epsilon profile's check on every equation. Extra
    // arithmetic precision still applies to every pivot and every residual.
    Ok(Precision::decimal(nominal_working_digits(parent, p))?
        .bits
        .min(p.bits)
        / 5)
}

/// Options for boundary children that are evaluated in the parent's working precision.
fn child_numerical_options(parent: &FlowOptions, p: Precision) -> FlowOptions {
    child_numerical_options_from(parent, parent.series_order, p)
}

/// [`child_numerical_options`] with the per-digit law adding its orders to
/// `order` rather than to the parent's series order.
fn child_numerical_options_from(parent: &FlowOptions, order: usize, p: Precision) -> FlowOptions {
    let mut options = parent.clone();
    // Extra arithmetic digits are not an accuracy target: children keep
    // the parent's targets and receive the same extra digits themselves.
    let working_digits = nominal_working_digits(parent, p);
    let extra = working_digits.saturating_sub(options.digits + options.guard_digits);
    options.guard_digits = options
        .guard_digits
        .max(working_digits.saturating_sub(options.digits));
    options.series_order = order + law_orders(extra);
    options.refine_rational_order(law_rational_orders(extra));
    options
}

/// Series orders the per-digit law adds for `extra` working digits: 4/5 of
/// an order per digit, as if the series ran at a fixed matching ratio.
pub(crate) fn law_orders(extra: u32) -> usize {
    extra as usize * 4 / 5
}

/// Rational (Padé) orders the per-digit law adds for `extra` working
/// digits: one per twenty.
pub(crate) fn law_rational_orders(extra: u32) -> usize {
    extra.div_ceil(20) as usize
}

/// Options for a child flow whose infinity boundary is matched by complete
/// regions (every flow of a [`RecursiveBoundary`]), and the series order the
/// per-digit law of [`child_numerical_options`] gives it from `law_order`
/// (what the child's own Feynman-parameter evaluations then take).
///
/// The per-digit law adds 4/5 of an order per extra working digit, as if
/// the series ran at a fixed matching ratio. A matched flow instead sizes
/// its match from the order it runs at (`infinity_match::matching_ratio`):
/// at 91 check digits order 112 sits below the smallest ratio, 8, which
/// order 108 already reaches. The order buys only the matching radius
/// (about 1.5 transport charts from ratio 16 to 8), while the streams cost
/// linearly in it; the match's defect and nearer checks hold its accuracy
/// at any order. So the extra orders stop at
/// [`crate::engine::match_radius_order`] of the child's check digits (81 at
/// 91 digits, ratio 16): never above the law, never below the parent's own
/// order. Targets, guards, checks and tolerances are those of the law.
fn matched_child_options(
    parent: &FlowOptions,
    law_order: usize,
    p: Precision,
) -> (FlowOptions, usize) {
    let law = child_numerical_options_from(parent, law_order, p).series_order;
    let mut options = child_numerical_options(parent, p);
    let radius = crate::engine::match_radius_order(crate::ode::transport_check_digits(p, &options));
    options.series_order = options.series_order.min(radius).max(parent.series_order);
    (options, law)
}

#[cfg(all(test, feature = "automatic"))]
#[test]
fn retained_infinity_bases_give_the_full_basis_values() -> Result<()> {
    // Three distinct masses above threshold, so the flow takes the causal
    // complex contour: the boundary is matched by asymptotic regions and
    // recursive values.
    retained_sunset(30)
}

#[cfg(all(test, feature = "automatic"))]
#[test]
fn retained_infinity_bases_stream_on_the_real_axis() -> Result<()> {
    // A Euclidean momentum: the flow starts on the real axis, where the full
    // basis takes its real Horner form and the stream sums the power form.
    // The values agree to the rounding level, not bit for bit.
    retained_sunset(-30)
}

#[cfg(all(test, feature = "automatic"))]
fn retained_sunset(momentum: i64) -> Result<()> {
    use crate::frobenius::stream::retention_stats as stats;
    use std::sync::atomic::Ordering::SeqCst;
    let gram = vec![vec![Atom::num(momentum)]];
    let family = IntegralFamily {
        name: "retained_infinity_sunset".into(),
        loops: vec!["k".into(), "l".into()],
        external: vec!["p".into()],
        external_gram: gram.clone(),
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[0], Atom::num(3), &gram)?,
            Propagator::quadratic(&[0, 1], &[0], Atom::num(2), &gram)?,
            Propagator::quadratic(&[1, 1], &[-1], Atom::one(), &gram)?,
            Propagator::quadratic(&[1, 0], &[-1], Atom::new(), &gram)?,
            Propagator::quadratic(&[0, 1], &[-1], Atom::new(), &gram)?,
        ],
        physical_propagators: 3,
        epsilon: symbol!("retained_infinity_sunset::eps"),
        dimension: 4,
    };
    let targets = [Integral(vec![1, 1, 1, 0, 0]), Integral(vec![2, 1, 1, 0, 0])];
    let options = FlowOptions {
        sampled_reduction: true,
        ..Default::default()
    };
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let p = Precision::decimal(60)?;
    let epsilon = Rational::from((1, 100));
    let evaluate = || {
        RecursiveBoundary::new(&backend, &options, &context)
            .sampled_coordinate()
            .evaluate_many(&family, &targets, &epsilon, p)
    };
    let _serial = stats::LOCK.lock().unwrap_or_else(|e| e.into_inner());
    let (retained, missed) = (stats::RETAINED.load(SeqCst), stats::MISSED.load(SeqCst));
    let streamed = evaluate()?;
    assert!(stats::RETAINED.load(SeqCst) > retained);
    assert_eq!(stats::MISSED.load(SeqCst), missed);
    let switched = stats::SWITCHED.load(SeqCst);
    stats::set_full(Some(family.epsilon));
    let full = evaluate();
    stats::set_full(None);
    // The switch reached this family's flows, so `full` is the other path.
    assert!(stats::SWITCHED.load(SeqCst) > switched);
    let full = full?;
    if momentum > 0 {
        assert_eq!(format!("{streamed:?}"), format!("{full:?}"));
    } else {
        // Well past the requested digits.
        let tolerance = p.tolerance(options.digits + options.guard_digits / 2);
        for (s, f) in streamed.iter().zip(&full) {
            let norm = p.norm(f);
            let scale = if norm > p.real(1) { norm } else { p.real(1) };
            assert!(p.norm(&p.sub(s, f)) <= tolerance.clone() * scale, "{s:?} {f:?}");
        }
        assert_eq!(streamed.len(), full.len());
    }
    Ok(())
}

#[cfg(all(test, feature = "automatic"))]
#[test]
fn coordinates_share_exact_region_algebra_with_identical_values() -> Result<()> {
    // Three distinct masses: the boundary is matched by asymptotic regions.
    let family = IntegralFamily {
        name: "region_sharing_sunset".into(),
        loops: vec!["k".into(), "l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(3), &[])?,
            Propagator::quadratic(&[0, 1], &[], Atom::num(2), &[])?,
            Propagator::quadratic(&[1, 1], &[], Atom::one(), &[])?,
        ],
        physical_propagators: 3,
        epsilon: symbol!("region_sharing_sunset::eps"),
        dimension: 4,
    };
    let targets = [Integral(vec![1, 1, 1]), Integral(vec![2, 1, 1])];
    let options = FlowOptions {
        sampled_reduction: true,
        ..Default::default()
    };
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let p = Precision::decimal(60)?;
    let [first, second] = [Rational::from((1, 100)), Rational::from((-3, 1000))];

    let shared = RecursiveBoundary::new(&backend, &options, &context);
    let cold_first = shared
        .sampled_coordinate()
        .evaluate_many(&family, &targets, &first, p)?;
    let after_first = shared.region_cache_stats();
    assert!(
        after_first.misses > 0 && after_first.entries > 0,
        "{after_first:?}"
    );
    let warm_second = shared
        .sampled_coordinate()
        .evaluate_many(&family, &targets, &second, p)?;
    let after_second = shared.region_cache_stats();
    // The second coordinate reuses the exact region algebra of the first.
    assert!(after_second.hits > after_first.hits, "{after_second:?}");
    assert!(
        after_second.misses - after_first.misses < after_first.misses,
        "{after_first:?} {after_second:?}"
    );
    // Values at a higher precision (more half orders) share it too.
    let high = Precision::decimal(90)?;
    let warm_high = shared
        .sampled_coordinate()
        .evaluate_many(&family, &targets, &second, high)?;

    // Every value is bit-identical to a provider whose cache starts cold,
    // and to one that cannot retain anything.
    for budget in [region_cache::DEFAULT_REGION_CACHE_BYTES, 0] {
        let cold = || {
            RecursiveBoundary::new(&backend, &options, &context)
                .with_region_cache(Arc::new(RegionCache::with_budget(budget)))
        };
        assert_eq!(
            cold().evaluate_many(&family, &targets, &first, p)?,
            cold_first
        );
        assert_eq!(
            cold().evaluate_many(&family, &targets, &second, p)?,
            warm_second
        );
        assert_eq!(
            cold().evaluate_many(&family, &targets, &second, high)?,
            warm_high
        );
    }
    // A recovery provider with other options shares the same cache.
    let mut recovery_options = options.clone();
    recovery_options.guard_digits += 10;
    let recovery =
        RecursiveBoundary::new(&backend, &recovery_options, &context).sharing_regions(&shared);
    assert!(Arc::ptr_eq(&recovery.regions, &shared.regions));
    let warm_first = shared
        .sampled_coordinate()
        .evaluate_many(&family, &targets, &first, p)?;
    assert_eq!(warm_first, cold_first);
    Ok(())
}

#[cfg(all(test, feature = "automatic"))]
#[test]
fn sampled_coordinate_releases_its_memo_and_shares_exact_flows() -> Result<()> {
    let family = IntegralFamily {
        name: "coordinate_tadpole_product".into(),
        loops: vec!["k".into(), "l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(3), &[])?,
            Propagator::quadratic(&[0, 1], &[], Atom::num(2), &[])?,
            Propagator::quadratic(&[1, 1], &[], Atom::one(), &[])?,
        ],
        physical_propagators: 3,
        epsilon: symbol!("coordinate_tadpole_product::eps"),
        dimension: 4,
    };
    let target = Integral(vec![1, 1, 0]);
    let options = FlowOptions {
        sampled_reduction: true,
        ..Default::default()
    };
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let boundary = RecursiveBoundary::new(&backend, &options, &context);
    let p = Precision::decimal(60)?;
    let epsilon = Rational::from((1, 100));
    let resonant = Rational::from((3, 4));

    // A standalone provider keeps its sampled flow for a refinement at
    // another precision; a coordinate releases it.
    let standalone = boundary.evaluate(&family, &target, &epsilon, p)?;
    {
        let memo = boundary.memo.lock().unwrap();
        assert_eq!(memo.flows.len(), 1);
        assert!(memo.released.is_empty());
    }

    let first = boundary.sampled_coordinate();
    let value = first.evaluate(&family, &target, &epsilon, p)?;
    assert_eq!(value, standalone);
    let child = first.child(BTreeSet::new());
    assert_eq!(child.evaluate(&family, &target, &epsilon, p)?, value);
    let high = Precision::decimal(80)?;
    assert!(high.close(
        &value,
        &first.evaluate(&family, &target, &epsilon, high)?,
        20
    ));

    let memo = Arc::downgrade(&first.memo);
    let sampled_flow = {
        let memo = first.memo.lock().unwrap();
        // Released once its values were stored, and prepared again for
        // `high`.
        assert!(memo.flows.is_empty());
        assert_eq!(memo.released.len(), 2);
        Arc::downgrade(&memo.released[0])
    };
    let exact_value = first.evaluate(&family, &target, &resonant, p)?;
    let exact_flow = {
        let flows = first.unsampled_flows.lock().unwrap();
        assert_eq!(flows.len(), 1);
        Arc::downgrade(flows.values().next().unwrap())
    };
    drop(child);
    drop(first);
    assert!(memo.upgrade().is_none());
    assert!(sampled_flow.upgrade().is_none());

    let second = boundary.sampled_coordinate();
    assert!(second.memo.lock().unwrap().values.is_empty());
    assert_eq!(
        second.evaluate(&family, &target, &resonant, p)?,
        exact_value
    );
    let other_resonant = Rational::from((1, 4));
    assert_ne!(
        second.evaluate(&family, &target, &other_resonant, p)?,
        exact_value
    );
    let flows = second.unsampled_flows.lock().unwrap();
    assert_eq!(flows.len(), 1);
    assert!(Arc::ptr_eq(
        flows.values().next().unwrap(),
        &exact_flow.upgrade().unwrap()
    ));
    Ok(())
}

/// A sampled child flow returns the exact preparations of its bases once
/// evaluated, and the coordinate releases it once its values are stored; a
/// flow shared by several samples keeps them. Asked for at another
/// precision, the coordinate prepares the flow again; the released flow
/// evaluated again prepares its preparations again. Both give exactly the
/// values of a fresh flow.
#[cfg(all(test, feature = "automatic"))]
#[test]
fn sampled_flows_return_their_preparations_and_prepare_them_again_identically() -> Result<()> {
    let family = IntegralFamily {
        name: "returned_preparations".into(),
        loops: vec!["k".into(), "l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(3), &[])?,
            Propagator::quadratic(&[0, 1], &[], Atom::num(2), &[])?,
            Propagator::quadratic(&[1, 1], &[], Atom::one(), &[])?,
        ],
        physical_propagators: 3,
        epsilon: symbol!("returned_preparations::eps"),
        dimension: 4,
    };
    let target = Integral(vec![1, 1, 0]);
    let options = FlowOptions {
        sampled_reduction: true,
        ..Default::default()
    };
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let boundary = RecursiveBoundary::new(&backend, &options, &context);
    let (p, high) = (Precision::decimal(60)?, Precision::decimal(80)?);
    let epsilon = Rational::from((1, 100));

    let first = boundary.sampled_coordinate();
    first.evaluate(&family, &target, &epsilon, p)?;
    let sampled = {
        let memo = first.memo.lock().unwrap();
        assert!(memo.flows.is_empty());
        memo.released[0].clone()
    };
    assert_eq!(sampled.holds_preparations(), (false, false));
    // The exact flow of a resonant epsilon is shared: it keeps its endpoint
    // preparation (so the sampled flow had one to return).
    first.evaluate(&family, &target, &Rational::from((3, 4)), p)?;
    let exact = first.unsampled_flows.lock().unwrap().values().next().unwrap().clone();
    assert!(exact.holds_preparations().0);

    let again = first.evaluate(&family, &target, &epsilon, high)?;
    {
        let memo = first.memo.lock().unwrap();
        assert!(memo.flows.is_empty());
        assert_eq!(memo.released.len(), 2);
        assert!(!Arc::ptr_eq(&memo.released[0], &memo.released[1]));
    }
    // The options and provider the coordinate evaluates the flow with: its
    // one massive line is the first.
    let (mut options, law_series_order) = first.matched_flow_options(high);
    options.mass_mode = MassMode::Propagators(vec![0]);
    let provider = RecursiveBoundary {
        options: &options,
        law_series_order,
        ..first.child(BTreeSet::new())
    };
    let reused = sampled.evaluate(&epsilon, &options, &provider, &context)?;
    assert_eq!(sampled.holds_preparations(), (false, false));
    assert_eq!(reused, vec![again.clone()]);
    let fresh = boundary
        .sampled_coordinate()
        .evaluate(&family, &target, &epsilon, high)?;
    assert_eq!(again, fresh);
    Ok(())
}

#[cfg(test)]
mod boundary_refinement_tests {
    use super::*;
    use std::cell::Cell;

    fn fixture(p: Precision, has_spurious_coefficient: bool) -> FrobeniusBasis {
        FrobeniusBasis {
            precision: p,
            columns: vec![crate::frobenius::FrobeniusColumn {
                exponent: Atom::zero(),
                coefficients: vec![
                    vec![vec![p.i(if has_spurious_coefficient { 2 } else { 0 })]],
                    vec![vec![p.powi(&p.i(2), 130)]],
                ],
            }],
        }
    }

    #[test]
    fn regenerates_only_the_basis_and_keeps_the_boundary_rhs() -> Result<()> {
        let p = Precision::decimal(80)?;
        let data = vec![vec![
            RegionBoundary {
                exponent: Atom::num(1),
                coefficients: vec![p.i(7)],
            },
            RegionBoundary {
                exponent: Atom::num(1),
                coefficients: vec![p.powi(&p.i(2), -i64::from(p.bits))],
            },
        ]];
        let calls = Cell::new(0);
        let refine = |precision: Precision| {
            assert!(precision.bits > p.bits);
            calls.set(calls.get() + 1);
            Ok(fixture(precision, false))
        };
        let (improved, refined) =
            match_region_constants(&fixture(p, true), &data, 50, Some(&refine))?;
        let precision = refined.unwrap().precision;
        assert_eq!(calls.get(), 1);
        let (regular, refined) =
            match_region_constants(&fixture(p, false), &data, 50, Some(&refine))?;
        assert!(refined.is_none());
        assert_eq!(calls.get(), 1);
        assert!(p.close(&improved[0], &regular[0], 75));
        assert_eq!(
            precision.mul(&improved[0], &precision.powi(&precision.i(2), 130)),
            precision.i(7)
        );
        Ok(())
    }

    #[test]
    fn keeps_rejecting_inconsistent_homogeneous_equations() -> Result<()> {
        let p = Precision::decimal(80)?;
        let data = vec![vec![RegionBoundary {
            exponent: Atom::num(1),
            coefficients: vec![p.i(7)],
        }]];
        let calls = Cell::new(0);
        let refine = |precision: Precision| {
            calls.set(calls.get() + 1);
            Ok(fixture(precision, true))
        };
        assert!(matches!(
            match_region_constants(&fixture(p, true), &data, 50, Some(&refine)),
            Err(Error::Numerical(_))
        ));
        assert_eq!(calls.get(), 1);
        Ok(())
    }
}

#[cfg(test)]
mod arithmetic_guard_tests {
    use super::*;

    #[test]
    fn arithmetic_guard_preserves_region_checks_across_epsilon_grids() {
        use crate::frobenius::FrobeniusColumn;
        let plain = FlowOptions {
            digits: 20,
            ..Default::default()
        };
        let guarded = FlowOptions {
            arithmetic_guard_digits: 160,
            ..plain.clone()
        };
        for digits in [116, 156, 196, 236] {
            let nominal = Precision::decimal(digits).unwrap();
            let working = Precision::decimal(digits + 160).unwrap();
            assert_eq!(
                boundary_constraint_digits(&plain, nominal).unwrap(),
                boundary_constraint_digits(&guarded, working).unwrap()
            );
        }
        let p = Precision::decimal(396).unwrap();
        let digits = boundary_constraint_digits(&guarded, p).unwrap();
        assert_eq!((p.bits, digits), (1332, 160));
        // y(z) = c(1+z). Its two boundary coefficients independently fix c.
        let basis = FrobeniusBasis {
            precision: p,
            columns: vec![FrobeniusColumn {
                exponent: Atom::zero(),
                coefficients: vec![vec![vec![p.i(1)]]; 2],
            }],
        };
        let data = |size| {
            vec![vec![RegionBoundary {
                exponent: Atom::zero(),
                coefficients: vec![
                    p.i(1),
                    p.add(&p.i(1), &ComplexFloat::new(p.tolerance(size), p.real(0))),
                ],
            }]]
        };
        assert!(matches!(
            basis.match_regions(&data(194)),
            Err(Error::Numerical(_))
        ));
        let accepted = basis.match_regions_at_digits(&data(194), digits).unwrap();
        assert!(p.close(&accepted[0], &p.i(1), digits));
        assert!(matches!(
            basis.match_regions_at_digits(&data(150), digits),
            Err(Error::Numerical(_))
        ));
        // A tiny pivot alone cannot fix a constant at the nominal cutoff,
        // even when extra arithmetic digits can represent it.
        let weak = FrobeniusBasis {
            precision: p,
            columns: vec![FrobeniusColumn {
                exponent: Atom::zero(),
                coefficients: vec![vec![vec![ComplexFloat::new(p.tolerance(200), p.real(0))]]],
            }],
        };
        assert!(matches!(
            weak.region_orders_at_digits(&[vec![Atom::zero()]], 0, digits),
            Err(Error::IncompleteReduction(_))
        ));
        assert!(matches!(
            weak.match_regions_at_digits(
                &[vec![RegionBoundary {
                    exponent: Atom::zero(),
                    coefficients: vec![p.i(1)]
                }]],
                digits
            ),
            Err(Error::IncompleteReduction(_))
        ));
    }

    fn targets(options: &FlowOptions) -> String {
        let mut options = options.clone();
        options.arithmetic_guard_digits = 0;
        format!("{options:?}")
    }

    #[test]
    fn arithmetic_guard_digits_are_opt_in() {
        let options = FlowOptions::default();
        assert_eq!(options.arithmetic_guard_digits, 0);
        assert!(options.validate().is_ok());
        let overflow = FlowOptions {
            arithmetic_guard_digits: u32::MAX,
            ..FlowOptions::default()
        };
        assert!(overflow.validate().is_err());
    }

    /// An earlier sibling deferred on a busy graph is resolved before a
    /// later sibling's failure is returned: its own failure wins whether it
    /// was busy or not, so the first failure in walk order is returned
    /// whatever the timing.
    #[test]
    fn a_deferred_earlier_sibling_failure_wins_over_a_later_one() {
        let busy = || Error::Reduction(format!("{}: test", crate::reduction::BUSY_SHARED_GRAPH));
        let siblings = ["a", "b", "c"];
        let queue = siblings.iter().collect::<Vec<_>>();
        let wait = |name: &&str| -> Result<&'static str> {
            match *name {
                "a" => Err(Error::Accuracy("a failed".into())),
                _ => Ok("value"),
            }
        };
        let failure = |result: Result<Vec<&str>>| match result {
            Err(Error::Accuracy(message)) => message,
            other => panic!("{other:?}"),
        };
        // `a` was free and failed; `b` and `c` never started.
        let free = walk_siblings(
            queue.clone(),
            |queue| {
                assert_eq!(queue.len(), 3);
                vec![Some(Err(Error::Accuracy("a failed".into()))), None, None]
            },
            wait,
            || false,
        );
        assert_eq!(failure(free), "a failed");
        // `a` was busy and `b` failed first: `a` is waited for and wins.
        let deferred = walk_siblings(
            queue.clone(),
            |_| {
                vec![
                    Some(Err(busy())),
                    Some(Err(Error::Accuracy("b failed".into()))),
                    None,
                ]
            },
            wait,
            || false,
        );
        assert_eq!(failure(deferred), "a failed");
        // A deferred sibling that succeeds lets the later failure through.
        let passing = |name: &&'static str| -> Result<&'static str> { Ok(*name) };
        let later = walk_siblings(
            queue.clone(),
            |_| {
                vec![
                    Some(Err(busy())),
                    Some(Err(Error::Accuracy("b failed".into()))),
                    None,
                ]
            },
            passing,
            || false,
        );
        assert_eq!(failure(later), "b failed");
        // Without failures, deferred siblings run in later passes and the
        // first is waited for once every remaining one is busy.
        let passes = std::cell::Cell::new(0);
        let values = walk_siblings(
            queue,
            |queue| {
                passes.set(passes.get() + 1);
                queue
                    .iter()
                    .map(|name| match (passes.get(), **name) {
                        (1, "b") => Some(Ok("b")),
                        _ => Some(Err(busy())),
                    })
                    .collect()
            },
            passing,
            || false,
        )
        .unwrap();
        assert_eq!(values, ["b", "a", "c"]);
    }

    /// A walk whose remaining siblings all wait for busy graphs helps other
    /// walks first, looking at its own queue again after each helped
    /// sibling; it waits for its first sibling only once nothing is offered,
    /// and its values and failures are those of a walk without help.
    #[test]
    fn a_blocked_walk_helps_other_walks_before_it_waits() {
        let busy = || Error::Reduction(format!("{}: test", crate::reduction::BUSY_SHARED_GRAPH));
        let siblings = ["a", "b", "c"];
        let queue = siblings.iter().collect::<Vec<_>>();
        let passing = |name: &&'static str| -> Result<&'static str> { Ok(*name) };
        // Busy in the first three passes; two helped siblings come between.
        let passes = std::cell::Cell::new(0);
        let helped = std::cell::Cell::new(0);
        let waited = std::cell::Cell::new(0);
        let values = walk_siblings(
            queue.clone(),
            |queue| {
                passes.set(passes.get() + 1);
                queue
                    .iter()
                    .map(|name| match passes.get() {
                        1..=3 => Some(Err(busy())),
                        _ => Some(Ok(**name)),
                    })
                    .collect()
            },
            |name: &&'static str| {
                waited.set(waited.get() + 1);
                passing(name)
            },
            || {
                let more = helped.get() < 2;
                helped.set(helped.get() + usize::from(more));
                more
            },
        )
        .unwrap();
        assert_eq!(helped.get(), 2);
        // The third busy pass found nothing to help: `a` was waited for.
        assert_eq!(waited.get(), 1);
        assert_eq!(values, ["a", "b", "c"]);
        // A failure still wins over the helping.
        let failed = walk_siblings(
            queue,
            |_| vec![Some(Err(busy())), Some(Err(Error::Accuracy("b failed".into()))), None],
            passing,
            || panic!("a walk with a failure returns it without helping"),
        );
        assert!(matches!(failed, Err(Error::Accuracy(message)) if message == "b failed"));
    }

    #[test]
    fn concurrent_coordinates_start_at_evenly_spread_siblings() {
        // Sixteen coordinates over 52 siblings start 3 or 4 siblings apart.
        let starts = (0..16)
            .map(|index| spread_sibling_offset(index, 16, 52))
            .collect::<Vec<_>>();
        assert_eq!(starts[0], 0);
        assert!(starts.windows(2).all(|w| matches!(w[1] - w[0], 3 | 4)));
        assert!(starts.iter().all(|&start| start < 52));
        // With fewer siblings than coordinates every sibling is a start.
        let few = (0..16)
            .map(|index| spread_sibling_offset(index, 16, 5))
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(few.len(), 5);
        assert_eq!(spread_sibling_offset(3, 1, 52), 0);
        assert_eq!(spread_sibling_offset(3, 16, 1), 0);
    }

    /// E10 (lever H): sibling families are walked heaviest first by loops,
    /// then the most lines a target has active, then propagators, then
    /// targets; equal weights keep their key order.
    #[test]
    fn sibling_families_are_walked_heaviest_first() {
        let family = |name: &str, loops: usize, propagators: usize| {
            let unit = |j: usize| (0..loops).map(|l| i64::from(l == j % loops)).collect::<Vec<_>>();
            Arc::new(IntegralFamily {
                name: name.into(),
                loops: (0..loops).map(|l| format!("k{l}")).collect(),
                external: vec![],
                external_gram: vec![],
                propagators: (0..propagators)
                    .map(|j| Propagator::quadratic(&unit(j), &[], Atom::num(j as i64 + 1), &[]).unwrap())
                    .collect(),
                physical_propagators: propagators,
                epsilon: symbol!("sibling_order_tests::eps"),
                dimension: 4,
            })
        };
        let request = |name: &str, loops: usize, propagators: usize, targets: &[&[i16]]| BoundaryRequestFamily {
            family: family(name, loops, propagators),
            targets: targets.iter().enumerate().map(|(k, t)| (Integral(t.to_vec()), format!("{name}{k}"))).collect(),
        };
        let mut requests = vec![
            request("tadpole", 1, 1, &[&[1]]),
            request("sunrise", 2, 3, &[&[1, 1, 0], &[2, 0, 1]]),
            request("sunrise_full", 2, 3, &[&[1, 1, 1]]),
            request("sunrise_more", 2, 3, &[&[1, 0, 1], &[0, 1, 1], &[2, 1, 0]]),
            request("three_loop", 3, 4, &[&[1, 0, 0, 1]]),
            request("sunrise_tie", 2, 3, &[&[1, 1, 0], &[0, 2, 1]]),
        ];
        heaviest_first(&mut requests);
        let order: Vec<&str> = requests.iter().map(|r| r.family.name.as_str()).collect();
        assert_eq!(order, ["three_loop", "sunrise_full", "sunrise_more", "sunrise", "sunrise_tie", "tadpole"]);
    }

    #[test]
    fn children_keep_targets_and_extra_arithmetic_digits() {
        for (digits, guard, extra_precision) in [(20, 40, 0), (20, 116, 0), (20, 116, 37)] {
            let plain = FlowOptions {
                digits,
                guard_digits: guard,
                ..FlowOptions::default()
            };
            let p = Precision::decimal(digits + guard + extra_precision).unwrap();
            let reference = child_numerical_options(&plain, p);
            for arithmetic in [1, 16, 64] {
                let guarded = FlowOptions {
                    arithmetic_guard_digits: arithmetic,
                    ..plain.clone()
                };
                // The parent evaluates `arithmetic` digits above its targets.
                let q = Precision::decimal(digits + guard + extra_precision + arithmetic).unwrap();
                let child = child_numerical_options(&guarded, q);
                assert_eq!(child.arithmetic_guard_digits, arithmetic);
                assert_eq!(targets(&child), targets(&reference));
                // Recursing again neither inflates nor loses the targets.
                let grandchild_precision = Precision::decimal(
                    child.digits + child.guard_digits + child.arithmetic_guard_digits,
                )
                .unwrap();
                let grandchild = child_numerical_options(&child, grandchild_precision);
                assert_eq!(
                    grandchild.digits + grandchild.guard_digits,
                    child.digits + child.guard_digits
                );
                assert_eq!(grandchild.arithmetic_guard_digits, arithmetic);
            }
        }
    }

    #[test]
    fn matched_children_stop_the_per_digit_orders_at_the_match_radius() {
        // The production narrow grids: digits 20 and guard 40, evaluated at
        // 884 and 890 bits with 160 arithmetic guard digits, i.e. 41 and 43
        // extra working digits, 91 and 93 check digits.
        let parent = FlowOptions {
            digits: 20,
            guard_digits: 40,
            arithmetic_guard_digits: 160,
            ..FlowOptions::default()
        };
        for (bits, law, matched, check) in [(884, 112, 81, 91), (890, 114, 83, 93)] {
            let p = Precision { bits };
            let (child, law_order) = matched_child_options(&parent, parent.series_order, p);
            let reference = child_numerical_options(&parent, p);
            assert_eq!((reference.series_order, law_order), (law, law));
            assert_eq!(child.series_order, matched);
            assert_eq!(crate::ode::transport_check_digits(p, &child), check);
            // Only the order differs from the per-digit law's options.
            assert_eq!(
                format!("{:?}", FlowOptions { series_order: law, ..child.clone() }),
                format!("{reference:?}")
            );
            // Deeper children keep the matched order, and every provider's
            // Feynman-parameter evaluations keep the law's.
            let q = Precision::decimal(child.digits + child.guard_digits + child.arithmetic_guard_digits)
                .unwrap();
            let (grandchild, grandchild_law) = matched_child_options(&child, law_order, q);
            assert_eq!((grandchild.series_order, grandchild_law), (matched, law));
            assert_eq!(child_numerical_options_from(&child, law_order, q).series_order, law);
            assert_eq!(child_numerical_options_from(&parent, parent.series_order, p).series_order, law);
        }
        // Without extra digits the law adds nothing and nothing changes.
        let plain = FlowOptions {
            digits: 20,
            guard_digits: 40,
            ..FlowOptions::default()
        };
        let p = Precision::decimal(60).unwrap();
        let (child, law) = matched_child_options(&plain, plain.series_order, p);
        assert_eq!((child.series_order, law), (plain.series_order, plain.series_order));
        assert_eq!(format!("{child:?}"), format!("{:?}", child_numerical_options(&plain, p)));
        // A requested order above the match-radius order is never lowered.
        let high = FlowOptions {
            series_order: 120,
            ..parent.clone()
        };
        let (child, law) = matched_child_options(&high, high.series_order, Precision { bits: 884 });
        assert_eq!((child.series_order, law), (120, 152));
    }
}

#[cfg(test)]
mod planning_tests {
    use super::*;
    use std::cell::Cell;

    thread_local! {
        /// Boundaries planned from a prefix, planned again from the complete
        /// basis because the prefix could not certify the plan or it needs
        /// no recursive values, re-collected because the complete basis
        /// planned other orders, and planned from a retained stream of the
        /// complete basis because the prefix could not certify the plan.
        static OUTCOMES: [Cell<usize>; 5] = const { [const { Cell::new(0) }; 5] };
        /// Stream the complete basis a prefix could not plan with a
        /// retention that keeps no order of column 1, so that a plan which
        /// reads a column of its class misses a read.
        pub(super) static SHRINK: Cell<bool> = const { Cell::new(false) };
    }

    pub(super) fn record(outcome: usize) {
        OUTCOMES.with(|outcomes| outcomes[outcome].set(outcomes[outcome].get() + 1));
    }

    fn take() -> [usize; 5] {
        OUTCOMES.with(|outcomes| outcomes.each_ref().map(|outcome| outcome.replace(0)))
    }

    /// A one-loop leading match needs every order up to its largest
    /// leading offset: a required exponent ten orders above a column's
    /// lies beyond an order-8 prefix, so the prefix never plans it.
    #[cfg(feature = "automatic")]
    #[test]
    fn one_loop_leading_matches_defer_a_planning_prefix_to_the_complete_basis() -> Result<()> {
        let family = IntegralFamily {
            name: "planning_prefix_tadpole".into(),
            loops: vec!["k".into()],
            external: vec![],
            external_gram: vec![],
            propagators: vec![Propagator::quadratic(&[1], &[], Atom::num(3), &[])?],
            physical_propagators: 1,
            epsilon: symbol!("planning_prefix_tadpole::eps"),
            dimension: 4,
        };
        let options = FlowOptions::default();
        let backend = RustRedBackend::default();
        let context = RunContext::default();
        let p = Precision::decimal(60)?;
        let epsilon = Rational::from((1, 100));
        let (_, shifted) = family.deform(symbol!("symbolica_amflow::eta"), &options.mass_mode)?;
        let boundary = RecursiveBoundary::new(&backend, &options, &context);
        let column = |length: usize| crate::frobenius::FrobeniusColumn {
            exponent: Atom::num(0),
            // The solution starts ten orders above the column exponent.
            coefficients: (0..length)
                .map(|k| vec![vec![p.i(if k < 10 { 0 } else { k as i64 + 1 })]])
                .collect(),
        };
        let prefix = FrobeniusBasis {
            columns: vec![column(PLANNING_ORDER)],
            precision: p,
        };
        let complete = FrobeniusBasis {
            columns: vec![column(40)],
            precision: p,
        };
        let basis = [Integral(vec![1])];
        assert!(matches!(
            boundary.plan_boundary(&family, &basis, &shifted, &epsilon, p, &prefix, true)?,
            BoundaryPlan::Truncated(None)
        ));
        // The complete basis is matched directly (this synthetic column does
        // not carry the tadpole's own leading exponent, so it may not fit).
        assert!(!matches!(
            boundary.plan_boundary(&family, &basis, &shifted, &epsilon, p, &complete, false),
            Ok(BoundaryPlan::Truncated(_))
        ));
        // The required leading power 10 above the column: the prefix cannot
        // match it, the complete basis can.
        let leading = [LeadingBoundary {
            exponent: Atom::num(10),
            coefficient: p.i(11),
        }];
        assert!(matches!(
            prefix.match_leading_at_digits(&leading, 40),
            Err(Error::Accuracy(_))
        ));
        let constants = complete.match_leading_at_digits(&leading, 40)?;
        assert!(p.close(&constants[0], &p.i(1), 40));
        Ok(())
    }

    #[cfg(feature = "automatic")]
    #[test]
    fn planning_prefixes_build_the_full_basis_once_with_identical_values() -> Result<()> {
        let family = IntegralFamily {
            name: "planning_prefix_sunset".into(),
            loops: vec!["k".into(), "l".into()],
            external: vec![],
            external_gram: vec![],
            propagators: vec![
                Propagator::quadratic(&[1, 0], &[], Atom::num(3), &[])?,
                Propagator::quadratic(&[0, 1], &[], Atom::num(2), &[])?,
                Propagator::quadratic(&[1, 1], &[], Atom::one(), &[])?,
            ],
            physical_propagators: 3,
            epsilon: symbol!("planning_prefix_sunset::eps"),
            dimension: 4,
        };
        let targets = [Integral(vec![1, 1, 1]), Integral(vec![2, 1, 1])];
        let options = FlowOptions {
            sampled_reduction: true,
            ..Default::default()
        };
        let backend = RustRedBackend::default();
        let context = RunContext::default();
        let p = Precision::decimal(60)?;
        let epsilon = Rational::from((1, 100));
        let evaluate = |order: Option<usize>| {
            take();
            let values = RecursiveBoundary::new(&backend, &options, &context)
                .with_planning_order(order)
                .evaluate_many(&family, &targets, &epsilon, p);
            (values, take())
        };
        // Retained streams are on throughout (no other test switches them
        // off meanwhile), and the forced misses below count alone.
        use crate::frobenius::stream::retention_stats as stats;
        use std::sync::atomic::Ordering::SeqCst;
        let _serial = stats::LOCK.lock().unwrap_or_else(|e| e.into_inner());
        let (complete, outcomes) = evaluate(None);
        let complete = complete?;
        assert_eq!(outcomes, [0; 5]);
        let mut escalated = [0; 5];
        let missed = stats::MISSED.load(SeqCst);
        for order in [PLANNING_ORDER, 0, 1, 2] {
            let (values, outcomes) = evaluate(Some(order));
            assert_eq!(values?, complete, "planning order {order}");
            if order == PLANNING_ORDER {
                // A recursive boundary planned from the prefix.
                assert!(outcomes[0] > 0, "{outcomes:?}");
            }
            for (sum, count) in escalated.iter_mut().zip(outcomes) {
                *sum += count;
            }
        }
        // Some prefix too short to certify a region plan: it was planned
        // from a retained stream of the complete basis, which read nothing
        // the retention did not keep. Some boundary (a leaf, or a prefix
        // too short to certify its plan) planned again from the complete
        // basis or that stream, and no certified prefix plan differed from
        // the complete basis' plan.
        assert!(escalated[4] > 0, "{escalated:?}");
        assert_eq!(stats::MISSED.load(SeqCst), missed);
        assert!(escalated[1] + escalated[2] + escalated[4] > 0, "{escalated:?}");
        assert_eq!(escalated[3], 0, "{escalated:?}");
        // A retained stream that keeps too little misses a read of the
        // plan: the complete basis plans instead, with the same values.
        // (Columns 0 and 1 of the sunset share their exponent class, so a
        // candidate of column 0 reads column 1.)
        SHRINK.with(|shrink| shrink.set(true));
        let (values, outcomes) = evaluate(Some(0));
        SHRINK.with(|shrink| shrink.set(false));
        assert_eq!(values?, complete);
        assert!(stats::MISSED.load(SeqCst) > missed);
        assert!(outcomes[1] > 0 && outcomes[4] == 0, "{outcomes:?}");
        assert_eq!(outcomes[3], 0, "{outcomes:?}");
        Ok(())
    }
}
