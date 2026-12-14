//! Recursive AMF boundary evaluation with exact region and tensor algebra.
use crate::boundary::{BoundaryProvider, LeadingBoundary, OneLoopBoundary, RegionBoundary};
use crate::frobenius::FrobeniusBasis;
use crate::*;
use std::{
    cell::Cell,
    collections::{BTreeMap, BTreeSet},
    sync::{Arc, Condvar, Mutex},
};
use symbolica::prelude::*;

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

#[derive(Default)]
struct Memo {
    flows: BTreeMap<String, Arc<FlowSlot<PreparedFlow>>>,
    values: BTreeMap<String, ComplexFloat>,
    statistics: BoundaryFlowStatistics,
}

/// How often the recursive boundary prepared (reduced) an auxiliary-mass
/// flow and how often it reused one. Epsilon samples, refinements and
/// boundary children share prepared flows whose reduction does not depend on
/// the sample, so for `sampled_reduction = false` every boundary family is
/// reduced once per distinct key, also when samples run in parallel.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BoundaryFlowStatistics {
    /// Flows built and stored for later requests.
    pub prepared: usize,
    /// Requests served by a stored flow, including after waiting for it.
    pub reused: usize,
    /// Requests that waited for another thread to finish the same flow.
    pub waited: usize,
    /// Flows built again by a thread that was itself preparing a flow when
    /// it reached a key under construction (a work-stealing rayon join).
    /// Such a thread never waits, so preparations cannot wait on each other.
    pub duplicated: usize,
}

/// One value built at most once by the first thread that asks for it;
/// concurrent requests for the same key wait for that thread.
struct FlowSlot<T> {
    state: Mutex<SlotState<T>>,
    ready: Condvar,
}

enum SlotState<T> {
    Empty,
    Building,
    Ready(Arc<T>),
}

impl<T> Default for FlowSlot<T> {
    fn default() -> Self {
        Self {
            state: Mutex::new(SlotState::Empty),
            ready: Condvar::new(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SlotOutcome {
    Prepared,
    Reused { waited: bool },
    Duplicated,
}

thread_local! {
    /// Number of slot preparations running on this thread's stack.
    static PREPARING: Cell<usize> = const { Cell::new(0) };
}

/// Marks a preparation on this thread; resets an unfinished slot (error or
/// panic) to empty and wakes its waiters, one of which then builds it.
struct Preparation<'a, T> {
    slot: &'a FlowSlot<T>,
    finished: bool,
}

impl<'a, T> Preparation<'a, T> {
    fn start(slot: &'a FlowSlot<T>) -> Self {
        PREPARING.with(|n| n.set(n.get() + 1));
        Self {
            slot,
            finished: false,
        }
    }
}

impl<T> Drop for Preparation<'_, T> {
    fn drop(&mut self) {
        PREPARING.with(|n| n.set(n.get() - 1));
        if !self.finished {
            let mut state = self
                .slot
                .state
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            *state = SlotState::Empty;
            self.slot.ready.notify_all();
        }
    }
}

impl<T> FlowSlot<T> {
    /// The stored value, or the value built by `build`. Only a thread that
    /// is not itself inside a preparation waits for another thread's build,
    /// so no wait cycle can form (preparation never waits); a nested request
    /// builds its own copy instead. A failed build is not stored: the next
    /// request (or a waiter) builds again and reports its own error.
    fn get_or_prepare(&self, build: impl FnOnce() -> Result<T>) -> Result<(Arc<T>, SlotOutcome)> {
        let mut waited = false;
        let mut state = self.state.lock().map_err(memo_error)?;
        loop {
            match &*state {
                SlotState::Ready(value) => {
                    return Ok((value.clone(), SlotOutcome::Reused { waited }));
                }
                SlotState::Building if PREPARING.with(Cell::get) == 0 => {
                    waited = true;
                    state = self.ready.wait(state).map_err(memo_error)?;
                }
                SlotState::Building => {
                    drop(state);
                    // Not stored: the slot stays with its owner.
                    let mut preparing = Preparation::start(self);
                    preparing.finished = true;
                    return Ok((Arc::new(build()?), SlotOutcome::Duplicated));
                }
                SlotState::Empty => {
                    *state = SlotState::Building;
                    break;
                }
            }
        }
        drop(state);
        let mut preparation = Preparation::start(self);
        let value = Arc::new(build()?);
        let mut state = self.state.lock().map_err(memo_error)?;
        *state = SlotState::Ready(value.clone());
        preparation.finished = true;
        self.ready.notify_all();
        Ok((value, SlotOutcome::Prepared))
    }
}

/// Automatic boundary provider. All recursive children share symbolic and
/// numerical memo tables; an active ancestry detects recursive cycles.
pub struct RecursiveBoundary<'a> {
    backend: &'a dyn ReductionBackend,
    options: &'a FlowOptions,
    context: &'a RunContext,
    memo: Arc<Mutex<Memo>>,
    ancestry: Vec<BTreeSet<String>>,
    terminal: Option<&'a dyn TerminalProvider>,
    vacuum_ft: Arc<crate::ft::FtEvaluator<'a>>,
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
            ancestry: vec![],
            terminal: None,
            vacuum_ft: Arc::new(crate::ft::FtEvaluator::new(backend, context)),
        }
    }
    /// Prepared-flow counters of this provider and all its children.
    pub fn flow_statistics(&self) -> Result<BoundaryFlowStatistics> {
        Ok(self.memo.lock().map_err(memo_error)?.statistics)
    }
    pub fn with_terminal(mut self, terminal: &'a dyn TerminalProvider) -> Self {
        self.terminal = Some(terminal);
        self
    }
    fn numerical_options(&self, p: Precision) -> FlowOptions {
        child_numerical_options(self.options, p)
    }
    /// Accuracy of boundary values computed for a parent working at `p`.
    pub(crate) fn boundary_accuracy(&self, p: Precision) -> Precision {
        boundary_accuracy(self.options, p)
    }
    fn child(&self, keys: BTreeSet<String>) -> Self {
        let mut ancestry = self.ancestry.clone();
        ancestry.push(keys);
        Self {
            backend: self.backend,
            options: self.options,
            context: self.context,
            memo: self.memo.clone(),
            ancestry,
            terminal: self.terminal,
            vacuum_ft: self.vacuum_ft.clone(),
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
            let mut value_key = format!("{problem}:{epsilon}:{}", p.bits);
            if let Some(tag) = self.options.endpoint.cache_tag(self.options.digits) {
                value_key.push_str(&format!(":{tag}"));
            }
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
                provider.evaluate(family, &target, epsilon, p)?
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
            } else if scaleless(family, &target)? {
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
                Some(self.vacuum_ft.evaluate(
                    family,
                    &target,
                    epsilon,
                    &self.numerical_options(p),
                )?)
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
            let mut options = self.numerical_options(p);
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
            // The family key fixes the kinematics, masses and propagators;
            // the remaining fields are every option the preparation reads.
            // Without sampled reduction the flow keeps epsilon symbolic and is
            // shared by every sample, refinement and precision.
            let mut key = format!(
                "{family_key}:{placement:?}:{targets:?}:{}:{}:{}",
                options.skip_reduction, options.refine_basis, options.dimension
            );
            if sampled {
                key.push_str(&format!(":epsilon={epsilon}"));
            }
            let slot = self
                .memo
                .lock()
                .map_err(memo_error)?
                .flows
                .entry(key)
                .or_default()
                .clone();
            let (prepared, outcome) = slot.get_or_prepare(|| {
                if sampled {
                    PreparedFlow::new_at_epsilon(
                        family,
                        &targets,
                        &KinematicPoint::default(),
                        self.backend,
                        &options,
                        self.context,
                        epsilon,
                    )
                } else {
                    PreparedFlow::new(
                        family,
                        &targets,
                        &KinematicPoint::default(),
                        self.backend,
                        &options,
                        self.context,
                    )
                }
            })?;
            self.memo
                .lock()
                .map_err(memo_error)?
                .statistics
                .record(outcome);
            // One ancestry frame per recursive solve, regardless of batch size.
            let child = self.child(
                requests
                    .iter()
                    .map(|(_, problem, _)| problem.clone())
                    .collect(),
            );
            let provider = RecursiveBoundary {
                options: &options,
                ..child
            };
            let values = prepared.evaluate(epsilon, &options, &provider, self.context)?;
            if values.len() != requests.len() {
                return Err(Error::Numerical("boundary batch result dimension".into()));
            }
            let mut memo = self.memo.lock().map_err(memo_error)?;
            for ((_, _, key), value) in requests.into_iter().zip(values) {
                memo.values.insert(key, value);
            }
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

impl BoundaryFlowStatistics {
    fn record(&mut self, outcome: SlotOutcome) {
        match outcome {
            SlotOutcome::Prepared => self.prepared += 1,
            SlotOutcome::Reused { waited } => {
                self.reused += 1;
                self.waited += usize::from(waited);
            }
            SlotOutcome::Duplicated => self.duplicated += 1,
        }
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
    family: IntegralFamily,
    targets: BTreeSet<Integral>,
}

struct BoundaryProduct {
    coefficient: Atom,
    factors: Vec<String>,
}

struct PendingBoundaryCoefficient {
    component: usize,
    series: usize,
    order: usize,
    jacobian: ComplexFloat,
    products: Vec<BoundaryProduct>,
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
        crate::boundary::validate_deformation_mask(family, shifted)?;
        if family.loops.len() == 1
            && crate::boundary::all_physical_lines_shifted(family, shifted)
            && family
                .propagators
                .iter()
                .all(|d| d.scalar_products.first() == Some(&Atom::num(1)))
        {
            return solutions.match_leading_to(
                &self.leading(family, basis, epsilon, p)?,
                self.boundary_accuracy(p),
            );
        }
        let regions = crate::regions::enumerate_regions(family, 10000)?;
        let parameters =
            ahash::HashMap::from_iter([(Atom::var(family.epsilon), p.rational(epsilon))]);
        let powers = basis
            .iter()
            .map(|integral| {
                regions
                    .iter()
                    .map(|region| {
                        crate::regions::expand_region(family, integral, shifted, region, 0)
                            .map(|leading| -leading.eta_power)
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let orders = solutions.region_orders(&powers, 32)?;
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
        let mut data = vec![Vec::new(); basis.len()];
        let mut pending = Vec::new();
        let mut requests = BTreeMap::<String, BoundaryRequestFamily>::new();
        let mut zero = BTreeMap::new();
        for (i, integral) in basis.iter().enumerate() {
            for (r, region) in regions.iter().enumerate() {
                self.context.cancellation.check()?;
                // Empty arrays retain unknown regions/parity classes. Computed
                // coefficients are filled only after their factor values exist.
                for parity in 0..2 {
                    let count = orders[i][r].map_or(0, |order| (order + 2 - parity) / 2);
                    data[i].push(RegionBoundary {
                        exponent: (&powers[i][r] + Atom::num((parity as i64, 2)))
                            .together()
                            .cancel(),
                        coefficients: vec![p.zero(); count],
                    });
                }
                let Some(half_order) = orders[i][r] else {
                    continue;
                };
                let expansion =
                    crate::regions::expand_region(family, integral, shifted, region, half_order)?;
                let determinant = p.eval(&expansion.jacobian_determinant, &parameters)?;
                let jacobian = p.pow(
                    &ComplexFloat::new(p.norm(&determinant), p.real(0)),
                    &p.rational(&(Rational::from(family.dimension) - epsilon * &Rational::from(2))),
                );
                for (k, expression) in expansion.coefficients.iter().enumerate() {
                    let factors = crate::integrand::factor_region(
                        expression,
                        &expansion.coordinates,
                        family,
                        &region.hard,
                        10000,
                    )?;
                    let mut products = Vec::new();
                    for term in factors {
                        let mut keys = Vec::new();
                        let mut vanishes = false;
                        for factor in &term.factors {
                            let key = factor.family.integral_key(&factor.integral)?;
                            let is_zero = if let Some(value) = zero.get(&key) {
                                *value
                            } else {
                                let value = scaleless(&factor.family, &factor.integral)?;
                                zero.insert(key.clone(), value);
                                value
                            };
                            if is_zero {
                                vanishes = true;
                                break;
                            }
                            keys.push(key);
                        }
                        // Check every factor before requesting any recursive
                        // values: one scaleless factor annihilates the product.
                        if vanishes {
                            continue;
                        }
                        for factor in term.factors {
                            let key = boundary_family_key(&factor.family)?;
                            requests
                                .entry(key)
                                .or_insert_with(|| BoundaryRequestFamily {
                                    family: factor.family,
                                    targets: BTreeSet::new(),
                                })
                                .targets
                                .insert(factor.integral);
                        }
                        products.push(BoundaryProduct {
                            coefficient: term.coefficient,
                            factors: keys,
                        });
                    }
                    pending.push(PendingBoundaryCoefficient {
                        component: i,
                        series: 2 * r + k % 2,
                        order: k / 2,
                        jacobian: jacobian.clone(),
                        products,
                    });
                }
            }
        }
        let mut values = BTreeMap::new();
        for request in requests.into_values() {
            self.context.cancellation.check()?;
            let targets = request.targets.into_iter().collect::<Vec<_>>();
            let evaluated = self.evaluate_many(&request.family, &targets, epsilon, p)?;
            for (target, value) in targets.iter().zip(evaluated) {
                values.insert(request.family.integral_key(target)?, value);
            }
        }
        for coefficient in pending {
            self.context.cancellation.check()?;
            let mut value = p.zero();
            for product in coefficient.products {
                let mut term = p.eval(&product.coefficient, &parameters)?;
                for key in product.factors {
                    let factor = values.get(&key).ok_or_else(|| {
                        Error::Numerical("missing collected boundary factor".into())
                    })?;
                    term = p.mul(&term, factor);
                }
                value = p.add(&value, &term);
            }
            data[coefficient.component][coefficient.series].coefficients[coefficient.order] =
                p.mul(&value, &coefficient.jacobian);
        }
        solutions.match_regions_to(&data, self.boundary_accuracy(p))
    }
}

/// Options for boundary children that are evaluated in the parent's working
/// precision `p`.
fn child_numerical_options(parent: &FlowOptions, p: Precision) -> FlowOptions {
    let mut options = parent.clone();
    // Same policy and statistics; decisions are reported at the child's depth.
    options.endpoint = parent.endpoint.child();
    // Extra arithmetic digits are not an accuracy target: children keep
    // the parent's targets and receive the same extra digits themselves.
    let working_digits = target_digits(parent, p);
    let extra = working_digits.saturating_sub(options.digits + options.guard_digits);
    options.guard_digits = options
        .guard_digits
        .max(working_digits.saturating_sub(options.digits));
    options.series_order += extra as usize * 4 / 5;
    options.refine_rational_order(extra.div_ceil(20) as usize);
    options
}

/// Decimal digits of `p` that are an accuracy target: the working digits
/// without the extra arithmetic digits.
fn target_digits(options: &FlowOptions, p: Precision) -> u32 {
    (((u64::from(p.bits.saturating_sub(16)) * 1000) / 3322) as u32)
        .saturating_sub(options.arithmetic_guard_digits)
}

/// Accuracy of boundary values that children compute for a parent working at
/// `p`: children solve to `target_digits`, not to the arithmetic guard, so
/// constraint consistency is judged there. Without extra arithmetic digits
/// this is `p` itself.
fn boundary_accuracy(options: &FlowOptions, p: Precision) -> Precision {
    if options.arithmetic_guard_digits == 0 {
        return p;
    }
    match Precision::decimal(target_digits(options, p).max(1)) {
        Ok(accuracy) if accuracy.bits < p.bits => accuracy,
        _ => p,
    }
}

#[cfg(test)]
mod arithmetic_guard_tests {
    use super::*;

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
    fn boundary_accuracy_tracks_targets_not_arithmetic_digits() {
        // Without extra digits the accuracy is the working precision itself.
        let plain = FlowOptions::default();
        for digits in [20, 60, 416] {
            let p = Precision::decimal(digits).unwrap();
            assert_eq!(boundary_accuracy(&plain, p).bits, p.bits);
        }
        // With extra digits it is the precision of the children's targets,
        // independent of the extra digits, and never above `p`.
        for arithmetic in [1, 40, 80, 200, 400] {
            let guarded = FlowOptions {
                arithmetic_guard_digits: arithmetic,
                ..FlowOptions::default()
            };
            let p = Precision::decimal(60 + arithmetic).unwrap();
            let accuracy = boundary_accuracy(&guarded, p);
            assert!(accuracy.bits <= p.bits);
            let target = target_digits(&guarded, p);
            assert!(
                (59..=60).contains(&target),
                "arithmetic {arithmetic}: {target}"
            );
            assert_eq!(accuracy.bits, Precision::decimal(target).unwrap().bits);
            // Children are asked for at least this accuracy.
            let child = child_numerical_options(&guarded, p);
            assert!(child.digits + child.guard_digits >= target);
        }
        // A guard above the working digits keeps a positive accuracy.
        let huge = FlowOptions {
            arithmetic_guard_digits: 10_000,
            ..FlowOptions::default()
        };
        let p = Precision::decimal(60).unwrap();
        assert!(boundary_accuracy(&huge, p).bits >= Precision::decimal(1).unwrap().bits);
    }
}

#[cfg(test)]
mod flow_cache_tests {
    use super::*;
    use std::sync::{
        Barrier,
        atomic::{AtomicUsize, Ordering},
    };

    #[test]
    fn concurrent_requests_build_once_and_share_the_value() {
        let slot = FlowSlot::<usize>::default();
        let builds = AtomicUsize::new(0);
        let barrier = Barrier::new(8);
        let outcomes = std::thread::scope(|scope| {
            let handles = (0..8)
                .map(|_| {
                    scope.spawn(|| {
                        barrier.wait();
                        slot.get_or_prepare(|| {
                            builds.fetch_add(1, Ordering::SeqCst);
                            std::thread::sleep(std::time::Duration::from_millis(50));
                            Ok(42)
                        })
                        .unwrap()
                    })
                })
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .map(|h| h.join().unwrap())
                .collect::<Vec<_>>()
        });
        assert_eq!(builds.load(Ordering::SeqCst), 1);
        assert!(outcomes.iter().all(|(v, _)| **v == 42));
        let prepared = outcomes
            .iter()
            .filter(|(_, o)| *o == SlotOutcome::Prepared)
            .count();
        let reused = outcomes
            .iter()
            .filter(|(_, o)| matches!(o, SlotOutcome::Reused { .. }))
            .count();
        assert_eq!((prepared, reused), (1, 7));
    }

    #[test]
    fn a_request_inside_a_preparation_builds_instead_of_waiting() {
        // A work-stealing join can run a sample on the thread that prepares
        // the same flow. Waiting there would deadlock; it builds a copy.
        let slot = FlowSlot::<usize>::default();
        let (outer, outcome) = slot
            .get_or_prepare(|| {
                let (inner, outcome) = slot.get_or_prepare(|| Ok(7))?;
                assert_eq!((*inner, outcome), (7, SlotOutcome::Duplicated));
                Ok(1)
            })
            .unwrap();
        assert_eq!((*outer, outcome), (1, SlotOutcome::Prepared));
        // The owner's value is the stored one.
        let (again, outcome) = slot.get_or_prepare(|| Ok(99)).unwrap();
        assert_eq!(
            (*again, outcome),
            (1, SlotOutcome::Reused { waited: false })
        );
        assert_eq!(PREPARING.with(Cell::get), 0);
    }

    #[test]
    fn failed_or_panicking_builds_are_not_stored() {
        let slot = FlowSlot::<usize>::default();
        assert!(
            slot.get_or_prepare(|| Err(Error::Numerical("first".into())))
                .is_err()
        );
        let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            slot.get_or_prepare(|| -> Result<usize> { panic!("second") })
        }));
        assert!(panicked.is_err());
        assert_eq!(PREPARING.with(Cell::get), 0);
        let (value, outcome) = slot.get_or_prepare(|| Ok(3)).unwrap();
        assert_eq!((*value, outcome), (3, SlotOutcome::Prepared));
    }

    #[test]
    fn waiters_take_over_after_a_failed_build() {
        let slot = FlowSlot::<usize>::default();
        let builds = AtomicUsize::new(0);
        let barrier = Barrier::new(4);
        let results = std::thread::scope(|scope| {
            let handles = (0..4)
                .map(|_| {
                    scope.spawn(|| {
                        barrier.wait();
                        slot.get_or_prepare(|| {
                            std::thread::sleep(std::time::Duration::from_millis(20));
                            if builds.fetch_add(1, Ordering::SeqCst) == 0 {
                                Err(Error::Numerical("first build fails".into()))
                            } else {
                                Ok(5)
                            }
                        })
                        .map(|(v, _)| *v)
                    })
                })
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .map(|h| h.join().unwrap())
                .collect::<Vec<_>>()
        });
        // One failure reported; the others are served by one second build.
        assert_eq!(results.iter().filter(|r| r.is_err()).count(), 1);
        assert!(results.iter().flatten().all(|&v| v == 5));
        assert_eq!(builds.load(Ordering::SeqCst), 2);
    }

    #[cfg(feature = "automatic")]
    mod boundary {
        use super::*;

        /// One-loop bubble, p^2 = s, masses m1^2 and m2^2.
        fn bubble(s: (i64, i64), m1: i64, m2: i64) -> IntegralFamily {
            let gram = vec![vec![Atom::num(s)]];
            IntegralFamily {
                name: "cache_bubble".into(),
                loops: vec!["k".into()],
                external: vec!["p".into()],
                propagators: vec![
                    Propagator::quadratic(&[1], &[0], Atom::num(m1), &gram).unwrap(),
                    Propagator::quadratic(&[1], &[1], Atom::num(m2), &gram).unwrap(),
                ],
                external_gram: gram,
                physical_propagators: 2,
                epsilon: symbol!("cache_bubble_eps"),
                dimension: 4,
            }
        }

        fn text(v: &ComplexFloat) -> String {
            format!("{} {}", v.re, v.im)
        }

        #[test]
        fn parallel_samples_share_one_boundary_reduction_bit_exactly() {
            let backend = crate::RustRedBackend::default();
            let context = RunContext::default();
            let options = FlowOptions {
                sampled_reduction: false,
                ..FlowOptions::default()
            };
            let p = Precision::decimal(options.digits + options.guard_digits).unwrap();
            let family = bubble((1, 3), 1, 1);
            let target = Integral(vec![1, 1]);
            let samples = (0..8)
                .map(|k| Rational::from((1, 97 + 2 * k as i64)))
                .collect::<Vec<_>>();
            // Reference: an independent provider (and reduction) per sample.
            let reference = samples
                .iter()
                .map(|eps| {
                    RecursiveBoundary::new(&backend, &options, &context)
                        .evaluate(&family, &target, eps, p)
                        .map(|v| text(&v))
                })
                .collect::<Result<Vec<_>>>()
                .unwrap();
            let shared = RecursiveBoundary::new(&backend, &options, &context);
            let barrier = Barrier::new(samples.len());
            let values = std::thread::scope(|scope| {
                let handles = samples
                    .iter()
                    .map(|eps| {
                        let (shared, barrier, family, target) =
                            (&shared, &barrier, &family, &target);
                        scope.spawn(move || {
                            barrier.wait();
                            shared.evaluate(family, target, eps, p).map(|v| text(&v))
                        })
                    })
                    .collect::<Vec<_>>();
                handles
                    .into_iter()
                    .map(|h| h.join().unwrap())
                    .collect::<Result<Vec<_>>>()
            })
            .unwrap();
            assert_eq!(values, reference);
            let statistics = shared.flow_statistics().unwrap();
            assert_eq!(statistics.prepared, 1, "{statistics:?}");
            assert_eq!(statistics.reused, samples.len() - 1, "{statistics:?}");
            assert_eq!(statistics.duplicated, 0, "{statistics:?}");
        }

        #[test]
        fn changed_kinematics_powers_or_masses_prepare_new_flows() {
            let backend = crate::RustRedBackend::default();
            let context = RunContext::default();
            let options = FlowOptions {
                sampled_reduction: false,
                ..FlowOptions::default()
            };
            let p = Precision::decimal(options.digits + options.guard_digits).unwrap();
            let boundary = RecursiveBoundary::new(&backend, &options, &context);
            let eps = [Rational::from((1, 101)), Rational::from((1, 103))];
            let base = bubble((1, 3), 1, 1);
            let one = Integral(vec![1, 1]);
            let prepared = |b: &RecursiveBoundary| b.flow_statistics().unwrap().prepared;
            let first = boundary.evaluate(&base, &one, &eps[0], p).unwrap();
            assert_eq!(prepared(&boundary), 1);
            // Same family and target at another epsilon: shared.
            boundary.evaluate(&base, &one, &eps[1], p).unwrap();
            assert_eq!(prepared(&boundary), 1);
            // Negative controls: each change needs its own reduction.
            let s = boundary
                .evaluate(&bubble((1, 5), 1, 1), &one, &eps[0], p)
                .unwrap();
            assert_eq!(prepared(&boundary), 2, "changed kinematics");
            let power = boundary
                .evaluate(&base, &Integral(vec![2, 1]), &eps[0], p)
                .unwrap();
            assert_eq!(prepared(&boundary), 3, "changed powers");
            let mass = boundary
                .evaluate(&bubble((1, 3), 1, 2), &one, &eps[0], p)
                .unwrap();
            assert_eq!(prepared(&boundary), 4, "changed masses");
            for other in [&s, &power, &mass] {
                assert_ne!(text(other), text(&first));
            }
            // And the original key is still served without a reduction.
            let again = boundary.evaluate(&base, &one, &eps[1], p).unwrap();
            assert_eq!(prepared(&boundary), 4);
            let fresh = RecursiveBoundary::new(&backend, &options, &context)
                .evaluate(&base, &one, &eps[1], p)
                .unwrap();
            assert_eq!(text(&again), text(&fresh));
        }

        #[test]
        fn sampled_reduction_keys_flows_by_epsilon() {
            let backend = crate::RustRedBackend::default();
            let context = RunContext::default();
            let options = FlowOptions {
                sampled_reduction: true,
                ..FlowOptions::default()
            };
            let p = Precision::decimal(options.digits + options.guard_digits).unwrap();
            let boundary = RecursiveBoundary::new(&backend, &options, &context);
            // Two loops are needed for a sampled reduction: a sunrise with
            // one massive line keeps a nonvacuum boundary family.
            let gram = vec![vec![Atom::num((1, 2))]];
            let family = IntegralFamily {
                name: "cache_sunrise".into(),
                loops: vec!["l1".into(), "l2".into()],
                external: vec!["p".into()],
                propagators: [
                    ([1, 0], [0], 1),
                    ([0, 1], [0], 0),
                    ([1, 1], [1], 0),
                    ([1, 0], [-1], 0),
                    ([0, 1], [-1], 0),
                ]
                .iter()
                .map(|(l, e, m)| Propagator::quadratic(l, e, Atom::num(*m), &gram).unwrap())
                .collect(),
                external_gram: gram,
                physical_propagators: 3,
                epsilon: symbol!("cache_sunrise_eps"),
                dimension: 4,
            };
            let target = Integral(vec![1, 1, 1, 0, 0]);
            boundary
                .evaluate(&family, &target, &Rational::from((1, 101)), p)
                .unwrap();
            let after_one = prepared_count(&boundary);
            boundary
                .evaluate(&family, &target, &Rational::from((1, 103)), p)
                .unwrap();
            // The two-loop flow of the second sample is new (epsilon is in
            // its key); one-loop children keep symbolic epsilon and are shared.
            assert!(prepared_count(&boundary) > after_one);
        }

        fn prepared_count(b: &RecursiveBoundary) -> usize {
            b.flow_statistics().unwrap().prepared
        }
    }
}

/// Regression test for judging boundary-constraint consistency at the
/// children's accuracy (`arithmetic_guard_digits`). It uses only interfaces
/// that predate the fix, so it fails on the earlier code: there the check
/// used the working precision, which includes the extra arithmetic digits.
#[cfg(all(test, feature = "automatic"))]
mod guard_tolerance_regression {
    use super::*;

    /// Every boundary child is the exact recursive value times
    /// `1 + k 10^-digits`, with `k` in 1..=9 fixed by the child's key: data
    /// accurate to `digits` digits whose errors differ between children.
    struct Perturbed<'a> {
        exact: RecursiveBoundary<'a>,
        digits: u32,
    }
    impl TerminalProvider for Perturbed<'_> {
        fn evaluate(
            &self,
            family: &IntegralFamily,
            integral: &Integral,
            epsilon: &Rational,
            p: Precision,
        ) -> Result<Option<ComplexFloat>> {
            let exact = self.exact.evaluate(family, integral, epsilon, p)?;
            let key = family.integral_key(integral)?;
            let k = 1 + i64::from(blake3::hash(key.as_bytes()).as_bytes()[0] % 9);
            let error = ComplexFloat::new(p.tolerance(self.digits) * p.real(k), p.real(0));
            Ok(Some(p.mul(&exact, &p.add(&p.i(1), &error))))
        }
    }

    /// AMFlow 2.0 sunrise: s = 1/2, m^2 = 1 on one line, two numerators.
    /// Deforming only the massless line 1 gives an overdetermined boundary
    /// system (260 equations for 4 constants), so independent errors of the
    /// boundary children show up as constraint residuals of their size.
    fn sunrise() -> IntegralFamily {
        let gram = vec![vec![Atom::num((1, 2))]];
        IntegralFamily {
            name: "guard_regression_sunrise".into(),
            loops: vec!["l1".into(), "l2".into()],
            external: vec!["p".into()],
            propagators: [
                ([1, 0], [0], 1),
                ([0, 1], [0], 0),
                ([1, 1], [1], 0),
                ([1, 0], [-1], 0),
                ([0, 1], [-1], 0),
            ]
            .iter()
            .map(|(l, e, m)| Propagator::quadratic(l, e, Atom::num(*m), &gram).unwrap())
            .collect(),
            external_gram: gram,
            physical_propagators: 3,
            epsilon: symbol!("guard_regression_sunrise_eps"),
            dimension: 4,
        }
    }

    /// The sunrise at epsilon = 1/97 with boundary children accurate to
    /// `data_digits` (exact without), for 20 digits plus `guard_digits` and
    /// `arithmetic_guard_digits` extra digits.
    fn evaluate(
        data_digits: Option<u32>,
        guard_digits: u32,
        arithmetic_guard_digits: u32,
    ) -> Result<ComplexFloat> {
        let backend = crate::RustRedBackend::default();
        let context = RunContext::default();
        let options = FlowOptions {
            digits: 20,
            guard_digits,
            arithmetic_guard_digits,
            max_steps: 20_000,
            series_order: 80 + guard_digits as usize,
            sampled_reduction: false,
            mass_mode: MassMode::Propagators(vec![1]),
            ..FlowOptions::default()
        };
        let family = sunrise();
        let targets = [Integral(vec![1, 1, 1, 0, 0])];
        let flow = PreparedFlow::new(
            &family,
            &targets,
            &KinematicPoint::default(),
            &backend,
            &options,
            &context,
        )?;
        let eps = Rational::from((1, 97));
        let exact = RecursiveBoundary::new(&backend, &options, &context);
        let values = match data_digits {
            None => flow.evaluate(&eps, &options, &exact, &context)?,
            Some(digits) => {
                let perturbed = Perturbed { exact, digits };
                let provider =
                    RecursiveBoundary::new(&backend, &options, &context).with_terminal(&perturbed);
                flow.evaluate(&eps, &options, &provider, &context)?
            }
        };
        Ok(values[0].clone())
    }

    fn inconsistent(result: &Result<ComplexFloat>) -> bool {
        matches!(result, Err(Error::Numerical(m)) if m.contains("inconsistent asymptotic boundary constraints"))
    }

    #[test]
    fn boundary_data_accurate_beyond_the_targets_pass_with_a_200_digit_arithmetic_guard() {
        let p = Precision::decimal(60).unwrap();
        let reference = evaluate(None, 40, 0).unwrap();
        // Targets 20 + 40 digits, 200 extra arithmetic digits, children
        // accurate to 70 digits: consistent at the children's accuracy.
        // Before the fix the check used 10^-(bits/5) of the 260-digit working
        // precision (about 10^-176) and failed with "inconsistent asymptotic
        // boundary constraints".
        let guarded = evaluate(Some(70), 40, 200);
        assert!(!inconsistent(&guarded), "{guarded:?}");
        let guarded = guarded.unwrap();
        assert!(
            p.close(&guarded, &reference, 55),
            "{guarded} != {reference}"
        );
        // Without extra digits the same data pass, as before the fix.
        let plain = evaluate(Some(70), 40, 0).unwrap();
        assert!(p.close(&plain, &reference, 55), "{plain} != {reference}");
    }

    #[test]
    fn the_consistency_check_still_rejects_data_below_the_target_accuracy() {
        // Negative control: children wrong in the tenth digit are rejected
        // with and without extra arithmetic digits.
        for arithmetic in [0, 200] {
            let result = evaluate(Some(10), 40, arithmetic);
            assert!(inconsistent(&result), "arithmetic {arithmetic}: {result:?}");
        }
        // The constraint residuals follow the data accuracy: 50-digit data
        // pass at 60 target digits, also with 40 extra arithmetic digits,
        // but are rejected when 100 digits are the target. The earlier code
        // applied that 100-digit criterion to the 40-digit arithmetic guard.
        let p = Precision::decimal(60).unwrap();
        let reference = evaluate(None, 40, 0).unwrap();
        for arithmetic in [0, 40] {
            let value = evaluate(Some(50), 40, arithmetic).unwrap();
            assert!(
                p.close(&value, &reference, 45),
                "arithmetic {arithmetic}: {value}"
            );
        }
        let result = evaluate(Some(50), 80, 0);
        assert!(inconsistent(&result), "{result:?}");
    }
}
