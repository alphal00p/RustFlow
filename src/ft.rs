//! Feynman-parameter propagator combination and Euclidean series integration.
use crate::*;
use symbolica::prelude::*;

/// Where an endpoint's Frobenius series of `order` terms is matched to the
/// transported solution: at `eighth`, an eighth of its convergence radius
/// (at most 1/8), unless its omitted terms there, about `8^-order` of the
/// solution, would not reach the working precision of `digits` digits with
/// eight to spare. Then at the fraction `10^(-(digits + 8) / order)` of the
/// radius, clamped below at `1e-4` so an extreme precision-to-order ratio
/// never underflows to zero or amplifies subdominant endpoint exponents.
///
/// The matched constants are only as accurate as the omitted terms. Taken
/// at an eighth of the radius they limit the value to about `0.9 order`
/// digits whatever the precision, and a divergent endpoint bucket that is
/// analytically zero stays at that size, ever further above the constants'
/// own uncertainty as the precision rises (D2877 of L5_g8_lambda0: 1 to 35
/// digits above it from 101 to 231 working digits at orders 96 to 128, so
/// no precision could accept it). Matched nearer, it stays within two
/// digits of that uncertainty at every precision. The check is unchanged;
/// only the matching point moves, and only for an order too low for the
/// precision.
fn match_radius(eighth: Float, order: usize, digits: u32) -> Float {
    let fraction = 10_f64
        .powf(-(f64::from(digits) + 8.0) / order.max(1) as f64)
        .max(1e-4);
    if fraction >= 0.125 {
        eighth
    } else {
        let factor = Float::with_val(eighth.prec(), 8.0 * fraction);
        eighth * &factor
    }
}

/// x D_left + (1-x) D_right, kept exact including its quadratic form.
pub fn combine(left: &Propagator, right: &Propagator, x: Symbol) -> Result<Propagator> {
    if left.scalar_products.len() != right.scalar_products.len() {
        return Err(Error::InvalidInput("propagator dimensions differ".into()));
    }
    let x = Atom::var(x);
    let y = Atom::num(1) - &x;
    Ok(Propagator {
        constant: (&x * &left.constant + &y * &right.constant).expand(),
        scalar_products: left
            .scalar_products
            .iter()
            .zip(&right.scalar_products)
            .map(|(a, b)| (&x * a + &y * b).expand())
            .collect(),
    })
}

/// Exact FT terminal reduction for a one-loop two-denominator family. The
/// parameter integral is propagated and integrated as power/log series.
pub fn evaluate_bubble(
    family: &IntegralFamily,
    target: &Integral,
    epsilon: &Rational,
    options: &FlowOptions,
    context: &RunContext,
) -> Result<ComplexFloat> {
    options.validate()?;
    family.validate()?;
    family.validate_integral(target)?;
    if family.loops.len() != 1
        || family.external.len() != 1
        || family.propagators.len() != 2
        || target.0.iter().any(|&n| n <= 0)
    {
        return Err(Error::Unsupported(
            "automatic FT currently supports positive-power one-loop bubbles".into(),
        ));
    }
    if family
        .propagators
        .iter()
        .any(|d| d.scalar_products[0] != Atom::num(1))
    {
        return Err(Error::Unsupported(
            "FT bubble needs unit loop-square coefficients".into(),
        ));
    }
    let p = Precision::decimal(options.digits + options.guard_digits)?;
    let params = ahash::HashMap::from_iter([(Atom::var(family.epsilon), p.rational(epsilon))]);
    let s = &family.external_gram[0][0];
    let sn = p.eval(s, &params)?;
    if sn.im != p.real(0) || sn.re > p.real(0) {
        return Err(Error::Unsupported(
            "FT automatic evaluation requires Euclidean kinematics".into(),
        ));
    }
    for d in &family.propagators {
        let mass = (&d.scalar_products[1].clone().pow(2) * s / Atom::num(4) - &d.constant)
            .together()
            .cancel();
        let m = p.eval(&mass, &params)?;
        if m.im != p.real(0) || m.re < p.real(0) {
            return Err(Error::Unsupported(
                "FT needs nonnegative real squared masses".into(),
            ));
        }
    }
    let x = symbol!("symbolica_amflow::ft_x");
    let z = Atom::var(x);
    let combined = combine(&family.propagators[0], &family.propagators[1], x)?;
    let mass = (combined.scalar_products[1].clone().pow(2) * s / Atom::num(4) - combined.constant)
        .together()
        .cancel();
    if mass.is_zero() {
        return Ok(p.zero());
    }
    let a = i64::from(target.0[0]);
    let b = i64::from(target.0[1]);
    let exponent = Atom::num((family.dimension, 2)) - Atom::var(family.epsilon) - Atom::num(a + b);
    let g = (Atom::num(a - 1) / &z - Atom::num(b - 1) / (Atom::num(1) - &z)
        + &exponent * mass.derivative(x) / &mass)
        .together()
        .cancel();
    let system = DifferentialSystem {
        variable: x,
        matrix: vec![vec![g, Atom::new()], vec![Atom::num(1), Atom::new()]],
    };
    let half = p.scale(&p.i(1), 1, 2);
    let mut at_half = params.clone();
    at_half.insert(z.clone(), half.clone());
    let dhalf = Rational::from((family.dimension, 2)) - epsilon;
    let gamma = p.div(
        &p.gamma_real(&p.rational(&(Rational::from(a + b) - dhalf)).re)?,
        &p.mul(&p.gamma_real(&p.real(a))?, &p.gamma_real(&p.real(b))?),
    );
    let mut value = p.mul(
        &gamma,
        &p.mul(
            &p.powi(&half, a + b - 2),
            &p.pow(&p.eval(&mass, &at_half)?, &p.eval(&exponent, &params)?),
        ),
    );
    if (a + b) % 2 != 0 {
        value = p.neg(&value);
    }
    let initial = BoundaryData {
        point: half,
        values: vec![value, p.zero()],
    };
    let compiled = system.compile(p, &params)?;
    let mut endpoints = Vec::new();
    for right in [false, true] {
        let anchor = p.i(i64::from(right));
        let distance = ComplexFloat::new(
            match_radius(
                compiled.endpoint_radius(&anchor),
                options.series_order,
                options.digits + options.guard_digits,
            ),
            p.real(0),
        );
        let point = if right {
            p.sub(&anchor, &distance)
        } else {
            distance
        };
        let data = compiled.transport(&initial, std::slice::from_ref(&point), options, context)?;
        let endpoint = if right {
            let rules = std::collections::BTreeMap::from([(z.clone(), Atom::num(1) - &z)]);
            DifferentialSystem {
                variable: x,
                matrix: system
                    .matrix
                    .iter()
                    .map(|r| {
                        r.iter()
                            .map(|v| -crate::family::substitute(v, &rules))
                            .collect()
                    })
                    .collect(),
            }
        } else {
            system.clone()
        };
        let basis = endpoint.frobenius(p, &params, options.series_order)?;
        let distance = if right { p.sub(&p.i(1), &point) } else { point };
        let constants = basis.match_values(&distance, &data.values, &params)?;
        endpoints.push(crate::engine::project_limit(
            &basis,
            &constants,
            &[Atom::new(), Atom::num(1)],
            family.epsilon,
            x,
            &params,
        )?);
    }
    Ok(p.sub(&endpoints[1], &endpoints[0]))
}

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

struct FtSystem {
    child: IntegralFamily,
    reduced: crate::reduction::ReducedSystem,
    augmented: DifferentialSystem,
    powers: [i16; 2],
}
#[derive(Default)]
struct FtMemo {
    systems: BTreeMap<String, Arc<FtSystem>>,
    /// Non-cancellation errors from reducing a system, remembered so waiting
    /// requests fail immediately instead of repeating the same failing
    /// exact reduction one at a time.
    failed: BTreeMap<String, Error>,
    /// Systems one worker is reducing; a request for one of them waits on
    /// [`FtEvaluator::ready`] instead of reducing it again.
    building: std::collections::BTreeSet<String>,
    values: BTreeMap<String, ComplexFloat>,
}

fn clone_system_error(error: &Error) -> Option<Error> {
    Some(match error {
        Error::Cancelled => return None,
        Error::InvalidInput(s) => Error::InvalidInput(s.clone()),
        Error::Unsupported(s) => Error::Unsupported(s.clone()),
        Error::Reduction(s) => Error::Reduction(s.clone()),
        Error::IncompleteReduction(s) => Error::IncompleteReduction(s.clone()),
        Error::Numerical(s) => Error::Numerical(s.clone()),
        Error::Limit(s) => Error::Limit(s.clone()),
        Error::Accuracy(s) => Error::Accuracy(s.clone()),
        Error::InsufficientPrecision {
            minimum_bits,
            context,
        } => Error::InsufficientPrecision {
            minimum_bits: *minimum_bits,
            context: context.clone(),
        },
        Error::Cache(s) => Error::Cache(s.clone()),
        Error::Io(e) => Error::Io(std::io::Error::new(e.kind(), e.to_string())),
    })
}

thread_local! {
    /// Systems this thread is reducing under a claim.
    static CLAIMS_HELD: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// A worker's claim to reduce one system, or (`claimed` false) leave to
/// reduce it next to another worker's claim. Dropped without
/// [`SystemClaim::finish`] or [`SystemClaim::fail`] (cancellation or an
/// unwind), a claim is withdrawn and the waiters woken, one of which then
/// reduces the system itself.
struct SystemClaim<'e, 'a> {
    evaluator: &'e FtEvaluator<'a>,
    key: String,
    claimed: bool,
    finished: bool,
}
impl SystemClaim<'_, '_> {
    fn finish(mut self, system: Arc<FtSystem>) -> Result<()> {
        let mut memo = self
            .evaluator
            .memo
            .lock()
            .map_err(|_| Error::Numerical("FT memo poisoned".into()))?;
        memo.systems.entry(self.key.clone()).or_insert(system);
        memo.failed.remove(&self.key);
        self.finished = true;
        if self.claimed {
            memo.building.remove(&self.key);
            drop(memo);
            CLAIMS_HELD.set(CLAIMS_HELD.get() - 1);
            self.evaluator.ready.changed();
        }
        Ok(())
    }

    fn fail(mut self, error: &Error) {
        let Some(cached) = clone_system_error(error) else {
            return;
        };
        if let Ok(mut memo) = self.evaluator.memo.lock() {
            if !memo.systems.contains_key(&self.key) {
                memo.failed.entry(self.key.clone()).or_insert(cached);
            }
            self.finished = true;
            if self.claimed {
                memo.building.remove(&self.key);
                drop(memo);
                CLAIMS_HELD.set(CLAIMS_HELD.get() - 1);
                self.evaluator.ready.changed();
            }
        }
    }
}
impl Drop for SystemClaim<'_, '_> {
    fn drop(&mut self) {
        if self.finished || !self.claimed {
            return;
        }
        if let Ok(mut memo) = self.evaluator.memo.lock() {
            memo.building.remove(&self.key);
        }
        CLAIMS_HELD.set(CLAIMS_HELD.get() - 1);
        self.evaluator.ready.changed();
    }
}

/// Wakes the requests waiting for claimed systems.
#[derive(Default)]
struct SystemsReady {
    condvar: std::sync::Condvar,
    /// Claims finished or withdrawn, each counted after the memo changed.
    changes: std::sync::atomic::AtomicUsize,
}
impl SystemsReady {
    fn changed(&self) {
        self.changes
            .fetch_add(1, std::sync::atomic::Ordering::AcqRel);
        self.condvar.notify_all();
    }
}

/// Recursive FT evaluator. Each propagator combination reduces the number of
/// active denominators in its midpoint boundary problem. The final Gaussian
/// integral is analytic, including polynomial tensor numerators. Quadratic and
/// linear denominators may be mixed: the Euclidean Schwinger-polynomial check
/// applies to their full affine forms, and linear lines need not share an
/// external direction or admit a rank-one quadratic deformation.
pub struct FtEvaluator<'a> {
    backend: &'a dyn ReductionBackend,
    context: &'a RunContext,
    memo: Arc<Mutex<FtMemo>>,
    /// Signalled when a system claimed in [`FtMemo::building`] is stored or
    /// its claim withdrawn.
    ready: Arc<SystemsReady>,
    ancestry: Vec<String>,
}
impl<'a> FtEvaluator<'a> {
    pub fn new(backend: &'a dyn ReductionBackend, context: &'a RunContext) -> Self {
        Self {
            backend,
            context,
            memo: Arc::default(),
            ready: Arc::default(),
            ancestry: vec![],
        }
    }

    /// The stored system of `key`, or a claim to reduce it. The fit's
    /// concurrent samples share this evaluator and reach the same systems at
    /// about the same time: while one worker reduces a system, the others
    /// wait for it (checking for cancellation) rather than repeat the
    /// reduction next to it. In a fit a waiting request runs the leaf searches
    /// offered on the fit's board meanwhile, as a worker waiting for a shared
    /// graph search does; a reduction repeated next to the claimant would
    /// have helped the same way. A reduction evaluates no integral, but a Rayon
    /// worker blocked in a nested pool during one may run a queued sample on
    /// the same stack; such a request, on a thread already holding a claim,
    /// never waits (it could be waiting for its own claim) and reduces the
    /// system next to the claimant, as every request did before.
    fn claim_system(
        &self,
        key: &str,
    ) -> Result<std::result::Result<Arc<FtSystem>, SystemClaim<'_, 'a>>> {
        let poisoned = |_| Error::Numerical("FT memo poisoned".into());
        let mut memo = self.memo.lock().map_err(poisoned)?;
        let mut waited = false;
        loop {
            if let Some(system) = memo.systems.get(key) {
                return Ok(Ok(system.clone()));
            }
            if let Some(error) = memo.failed.get(key) {
                return Err(clone_system_error(error).expect("cached FT failure is cloneable"));
            }
            let claimed = memo.building.insert(key.to_owned());
            if claimed || CLAIMS_HELD.get() > 0 {
                crate::path_ledger::count(crate::path_ledger::Path::FeynmanParameterSystem);
                if claimed {
                    CLAIMS_HELD.set(CLAIMS_HELD.get() + 1);
                }
                return Ok(Err(SystemClaim {
                    evaluator: self,
                    key: key.to_owned(),
                    claimed,
                    finished: false,
                }));
            }
            if !waited {
                crate::path_ledger::count(crate::path_ledger::Path::FeynmanParameterSystemWait);
                waited = true;
            }
            let ready = |memo: &FtMemo| {
                memo.systems.contains_key(key)
                    || memo.failed.contains_key(key)
                    || !memo.building.contains(key)
            };
            if let Some(dags) = self.context.symbolic_dags() {
                drop(memo);
                // The changes counted when `ready` was last asked; it is asked
                // under the memo's lock and every change is counted after it
                // is made, so a change `ready` did not see moves the count.
                let changes = &self.ready.changes;
                let seen = std::cell::Cell::new(0);
                memo = dags.board().wait_helping(
                    &self.memo,
                    &self.ready.condvar,
                    |memo| {
                        seen.set(changes.load(std::sync::atomic::Ordering::Acquire));
                        ready(memo)
                    },
                    &|| changes.load(std::sync::atomic::Ordering::Acquire) != seen.get(),
                    &self.context.cancellation,
                )?;
                continue;
            }
            memo = self
                .ready
                .condvar
                .wait_timeout(memo, std::time::Duration::from_millis(100))
                .map_err(|_| Error::Numerical("FT memo poisoned".into()))?
                .0;
            if self.context.cancellation.is_cancelled() {
                drop(memo);
                self.context.cancellation.check()?;
                memo = self.memo.lock().map_err(poisoned)?;
            }
        }
    }
    /// The value of `integral` at the working precision of `options`.
    ///
    /// Its two endpoint limits are decided as an ordinary flow's
    /// (`engine::resolve_projected_limits`): a divergent bucket within its
    /// constants' own uncertainty or cancelled passes; one that is neither,
    /// yet within what imprecise constants could leave, is ambiguous. The
    /// evaluation is then repeated with more guard digits, at most
    /// `engine::LOCAL_PRECISION_RETRIES` times; the bucket is a numerical
    /// zero only if its norm fell by at least half the added digits, and is
    /// rejected if it stayed within a factor of ten. A genuine divergence
    /// with little cancellation is rejected at once, as before. An
    /// evaluation whose buckets all pass at the first attempt is unchanged.
    pub fn evaluate(
        &self,
        family: &IntegralFamily,
        integral: &Integral,
        epsilon: &Rational,
        options: &FlowOptions,
    ) -> Result<ComplexFloat> {
        let ambiguity = crate::engine::Ambiguity::default();
        let mut current = std::borrow::Cow::Borrowed(options);
        for retry in 0.. {
            ambiguity
                .retry
                .set(retry < crate::engine::LOCAL_PRECISION_RETRIES);
            match self.evaluate_at(family, integral, epsilon, &current, &ambiguity) {
                Err(Error::InsufficientPrecision {
                    minimum_bits,
                    context: reason,
                }) if retry < crate::engine::LOCAL_PRECISION_RETRIES => {
                    crate::path_ledger::count(crate::path_ledger::Path::FeynmanParameterRetry);
                    let working = current.digits + current.guard_digits;
                    let digits = Precision::refinement_digits(working, minimum_bits)?;
                    let extra = digits.saturating_sub(working);
                    let mut next = current.into_owned();
                    next.guard_digits = digits - next.digits;
                    next.series_order += extra as usize * 4 / 5;
                    next.refine_rational_order(extra.div_ceil(20) as usize);
                    self.context.emit(Progress::Stage {
                        name: format!(
                            "retrying the Feynman-parameter integral with {} guard digits and order {} ({reason})",
                            next.guard_digits, next.series_order
                        ),
                    })?;
                    current = std::borrow::Cow::Owned(next);
                }
                Ok(value) if retry > 0 => {
                    // The retry's value at the requested working precision,
                    // remembered for the requested options too.
                    let p = Precision::decimal(options.digits + options.guard_digits)?;
                    let value = p.round(&value);
                    let key = Self::value_key(family, integral, epsilon, options)?;
                    self.memo
                        .lock()
                        .map_err(|_| Error::Numerical("FT memo poisoned".into()))?
                        .values
                        .insert(key, value.clone());
                    return Ok(value);
                }
                result => return result,
            }
        }
        unreachable!("the retry loop returns")
    }

    /// The memo key of a value: the problem, epsilon, the working precision,
    /// series order and digits (which set the Taylor tolerance apart from
    /// the guard digits).
    fn value_key(
        family: &IntegralFamily,
        integral: &Integral,
        epsilon: &Rational,
        options: &FlowOptions,
    ) -> Result<String> {
        let p = Precision::decimal(options.digits + options.guard_digits)?;
        let problem = family.integral_key(integral)?;
        Ok(format!(
            "{problem}:{epsilon}:{}:{}:{}",
            p.bits, options.series_order, options.digits
        ))
    }

    /// One attempt of [`Self::evaluate`] at the precision of `options`.
    fn evaluate_at(
        &self,
        family: &IntegralFamily,
        integral: &Integral,
        epsilon: &Rational,
        options: &FlowOptions,
        ambiguity: &crate::engine::Ambiguity,
    ) -> Result<ComplexFloat> {
        options.validate()?;
        self.context.cancellation.check()?;
        family.validate_integral(integral)?;
        let p = Precision::decimal(options.digits + options.guard_digits)?;
        let key = format!(
            "{}:{family:?}:{:?}:{}:{}",
            family.convert()?.family.fingerprint(),
            integral.0,
            options.skip_reduction,
            options.refine_basis
        );
        let problem = family.integral_key(integral)?;
        // Equal working precision and series order can still request different
        // Taylor tolerances: digits contributes independently of guard_digits.
        let value_key = Self::value_key(family, integral, epsilon, options)?;
        if let Some(value) = self
            .memo
            .lock()
            .map_err(|_| Error::Numerical("FT memo poisoned".into()))?
            .values
            .get(&value_key)
        {
            return Ok(value.clone());
        }
        if self.ancestry.contains(&problem) {
            return Err(Error::Limit("FT recursion cycle".into()));
        }
        if self.ancestry.len() >= 32 {
            return Err(Error::Limit("FT recursion exceeds 32 levels".into()));
        }
        let parameters =
            ahash::HashMap::from_iter([(Atom::var(family.epsilon), p.rational(epsilon))]);
        check_euclidean(family, integral, p, &parameters)?;
        let active = integral
            .0
            .iter()
            .enumerate()
            .filter_map(|(i, &n)| (n > 0).then_some(i))
            .collect::<Vec<_>>();
        let value = if active.is_empty() || crate::recursive::scaleless(family, integral)? {
            p.zero()
        } else if active.len() == 1 {
            crate::gaussian::terminal(family, integral, epsilon, p)?
        } else {
            let system = match self.claim_system(&key)? {
                Ok(system) => system,
                Err(claim) => {
                    let built = (|| -> Result<Arc<FtSystem>> {
                        let x = symbol!("symbolica_amflow::ft_parameter");
                        // Prefer a pair with the same loop quadratic form.
                        let mut pair = [active[0], active[1]];
                        'pairs: for (position, &i) in active.iter().enumerate() {
                            for &j in &active[..position] {
                                let n = family.loops.len() * (family.loops.len() + 1) / 2;
                                if family.propagators[i].scalar_products[..n]
                                    == family.propagators[j].scalar_products[..n]
                                {
                                    pair = [j, i];
                                    break 'pairs;
                                }
                            }
                        }
                        let [left, right] = pair;
                        let mut combined = family.clone();
                        combined.propagators[left] =
                            combine(&family.propagators[left], &family.propagators[right], x)?;
                        let mut target = integral.clone();
                        target.0[left] = target.0[left]
                            .checked_add(target.0[right])
                            .ok_or_else(|| Error::Limit("combined FT power overflow".into()))?;
                        target.0[right] = 0;
                        let cache = options
                            .cache_directory
                            .as_ref()
                            .map(|directory| -> Result<_> {
                                Ok((
                                    directory,
                                    format!(
                                        "ft-{}",
                                        crate::cache::system_key(
                                            &combined,
                                            std::slice::from_ref(&target),
                                            self.backend,
                                            options
                                        )?
                                    ),
                                ))
                            })
                            .transpose()?;
                        let stored = if let Some((directory, key)) = &cache {
                            crate::cache::read_system(directory, key)?
                        } else {
                            None
                        };
                        let reduced = if let Some((reduced, _)) = stored {
                            reduced
                        } else {
                            let session = crate::reduction::ReductionSession::new(self.backend);
                            let build = if options.skip_reduction {
                                crate::reduction::parameter_differential_system_skip_initial
                            } else {
                                crate::reduction::parameter_differential_system
                            };
                            let mut reduced =
                                build(&session, &combined, &[target], x, 12, self.context)?;
                            let refinement = if options.refine_basis {
                                Some(crate::refine::refine_basis(
                                    &mut reduced,
                                    x,
                                    family.epsilon,
                                    32,
                                )?)
                            } else {
                                None
                            };
                            if let Some((directory, key)) = cache {
                                crate::cache::write_system(directory, &key, &reduced, &refinement)?;
                            }
                            reduced
                        };
                        let z = Atom::var(x);
                        let weight = z.clone().pow(i64::from(integral.0[left]) - 1)
                            * (Atom::num(1) - &z).pow(i64::from(integral.0[right]) - 1);
                        let mut matrix = reduced
                            .matrix
                            .iter()
                            .map(|r| r.iter().cloned().chain([Atom::new()]).collect::<Vec<_>>())
                            .collect::<Vec<_>>();
                        let last = reduced
                            .basis
                            .iter()
                            .map(|i| {
                                (&weight * reduced.targets[0].get(i).cloned().unwrap_or_default())
                                    .together()
                                    .cancel()
                            })
                            .chain([Atom::new()])
                            .collect();
                        matrix.push(last);
                        let child = combined;
                        Ok(Arc::new(FtSystem {
                            child,
                            reduced,
                            augmented: DifferentialSystem {
                                variable: x,
                                matrix,
                            },
                            powers: [integral.0[left], integral.0[right]],
                        }))
                    })();
                    match built {
                        Ok(system) => {
                            claim.finish(system.clone())?;
                            system
                        }
                        Err(error) => {
                            claim.fail(&error);
                            return Err(error);
                        }
                    }
                }
            };
            let mut ancestry = self.ancestry.clone();
            ancestry.push(problem);
            let child = Self {
                backend: self.backend,
                context: self.context,
                memo: self.memo.clone(),
                ready: self.ready.clone(),
                ancestry,
            };
            let x = system.augmented.variable;
            let z = Atom::var(x);
            let compiled = system.augmented.compile(p, &parameters)?;
            // Apparent singularities can lie at 1/2 even for a Euclidean
            // integral. Choose an exact interior boundary point satisfying
            // every inherited reduction condition before evaluating children.
            let mut reference = None;
            'denominators: for denominator in 2..=32i64 {
                'points: for numerator in 1..denominator {
                    let exact = Rational::from((numerator, denominator));
                    let value = p.rational(&exact);
                    let mut at_point = parameters.clone();
                    at_point.insert(z.clone(), value.clone());
                    for condition in &system.reduced.nonzero_conditions {
                        match p.eval(condition, &at_point) {
                            Ok(v) if p.finite(&v) && v != p.zero() => {}
                            _ => continue 'points,
                        }
                    }
                    if compiled
                        .poles
                        .iter()
                        .any(|pole| p.close(pole, &value, options.digits))
                    {
                        continue;
                    }
                    reference = Some((exact, value));
                    break 'denominators;
                }
            }
            let (exact_reference, reference) = reference.ok_or_else(|| {
                Error::Reduction("FT found no regular rational interior boundary point".into())
            })?;
            let boundary_family = system.child.at(&KinematicPoint(BTreeMap::from([(
                z.clone(),
                Atom::num(exact_reference),
            )])));
            let mut initial = system
                .reduced
                .basis
                .iter()
                .map(|i| child.evaluate(&boundary_family, i, epsilon, options))
                .collect::<Result<Vec<_>>>()?;
            initial.push(p.zero());
            let initial = BoundaryData {
                point: reference,
                values: initial,
            };
            let mut limits = Vec::new();
            for right in [false, true] {
                let anchor = p.i(i64::from(right));
                let distance = ComplexFloat::new(
                    match_radius(
                        compiled.endpoint_radius(&anchor),
                        options.series_order,
                        options.digits + options.guard_digits,
                    ),
                    p.real(0),
                );
                let point = if right {
                    p.sub(&anchor, &distance)
                } else {
                    distance
                };
                let path = compiled.plan_path(&initial.point, &point, 1)?;
                let values = compiled.transport(&initial, &path, options, self.context)?;
                let endpoint = if right {
                    let rules = BTreeMap::from([(z.clone(), Atom::num(1) - &z)]);
                    DifferentialSystem {
                        variable: x,
                        matrix: system
                            .augmented
                            .matrix
                            .iter()
                            .map(|r| {
                                r.iter()
                                    .map(|a| -crate::family::substitute(a, &rules))
                                    .collect()
                            })
                            .collect(),
                    }
                } else {
                    system.augmented.clone()
                };
                let basis = endpoint.frobenius(p, &parameters, options.series_order)?;
                let distance = if right { p.sub(&p.i(1), &point) } else { point };
                let constants = basis.match_values(&distance, &values.values, &parameters)?;
                let mut weights = vec![Atom::new(); initial.values.len()];
                *weights.last_mut().unwrap() = Atom::num(1);
                // `engine::project_limit`'s projection (constants exact at
                // `p`, checked to `p.bits / 5` digits); its divergent
                // buckets are decided below, both ends together.
                limits.push(crate::frobenius::project_limit_terms(
                    &basis,
                    &constants,
                    None,
                    &weights,
                    family.epsilon,
                    x,
                    &parameters,
                    p.bits / 5,
                    None,
                )?);
            }
            crate::path_ledger::count(crate::path_ledger::Path::FeynmanParameterIntegral);
            let ends =
                crate::engine::resolve_projected_limits(limits, p, p.bits, Some(ambiguity))?;
            let [a, b] = system.powers.map(i64::from);
            let prefactor = p.div(
                &p.gamma_real(&p.real(a + b))?,
                &p.mul(&p.gamma_real(&p.real(a))?, &p.gamma_real(&p.real(b))?),
            );
            p.mul(&prefactor, &p.sub(&ends[1], &ends[0]))
        };
        self.memo
            .lock()
            .map_err(|_| Error::Numerical("FT memo poisoned".into()))?
            .values
            .insert(value_key, value.clone());
        Ok(value)
    }
}

fn check_euclidean(
    family: &IntegralFamily,
    integral: &Integral,
    p: Precision,
    parameters: &ahash::HashMap<Atom, ComplexFloat>,
) -> Result<()> {
    let converted = family.convert()?;
    let symanzik = rustred::family::symanzik::SymanzikPolynomials::try_from_family_with_limits(
        &converted.family,
        Default::default(),
    )
    .map_err(|e| Error::InvalidInput(e.to_string()))?;
    for (polynomial, sign) in [(symanzik.u(), 1), (symanzik.f(), -1)] {
        for (coefficient, powers) in polynomial.terms() {
            if powers
                .iter()
                .zip(&integral.0)
                .any(|(&k, &n)| k > 0 && n <= 0)
            {
                continue;
            }
            let value = p.eval(
                &crate::family::substitute(&coefficient.to_expression(), &converted.reverse),
                parameters,
            )?;
            if value.im != p.real(0) || value.re * sign < p.real(0) {
                return Err(Error::Unsupported(
                    "FT requires nonnegative real U and Euclidean F coefficients in the active sector".into(),
                ));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A request for a system on a thread that is already reducing it under
    /// a claim (a queued sample run by a Rayon worker blocked inside that
    /// reduction) reduces it next to the claim instead of waiting for its own
    /// claim forever. A withdrawn claim can be taken again.
    #[test]
    fn a_thread_holding_a_claim_never_waits_for_a_system() {
        let (sender, receiver) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let backend = crate::RustRedBackend::default();
            let context = RunContext::default();
            let evaluator = FtEvaluator::new(&backend, &context);
            let outer = evaluator.claim_system("system").unwrap().err().unwrap();
            assert!(outer.claimed);
            let nested = evaluator.claim_system("system").unwrap().err().unwrap();
            assert!(!nested.claimed);
            drop(nested);
            let other = evaluator.claim_system("other").unwrap().err().unwrap();
            assert!(other.claimed);
            drop(other);
            drop(outer);
            assert_eq!(CLAIMS_HELD.get(), 0);
            let again = evaluator.claim_system("system").unwrap().err().unwrap();
            assert!(again.claimed);
            sender.send(()).unwrap();
        });
        receiver
            .recv_timeout(std::time::Duration::from_secs(60))
            .expect("a request on the claiming thread waited for its own claim");
    }

    /// In a fit, a request waiting for a system that another worker is
    /// reducing runs the leaf searches offered on the fit's board meanwhile,
    /// as a worker waiting for a shared graph search does, instead of
    /// sleeping until the system is stored.
    #[test]
    fn a_request_waiting_for_a_system_helps_with_offered_leaf_searches() {
        use std::time::Duration;
        let dags = Arc::new(crate::reduction::SymbolicDags::with_helpers(
            1,
            usize::MAX,
            4,
        ));
        let context = RunContext::default().with_symbolic_dags(&dags);
        let backend = crate::RustRedBackend::default();
        let evaluator = FtEvaluator::new(&backend, &context);
        let claim = evaluator.claim_system("system").unwrap().err().unwrap();
        let owner = std::thread::current().id();
        std::thread::scope(|scope| {
            let waiter = scope.spawn(|| {
                let next = evaluator.claim_system("system").unwrap().err().unwrap();
                assert!(next.claimed);
            });
            // Let the waiter start waiting, then offer leaf work while the
            // claim is held.
            std::thread::sleep(Duration::from_millis(200));
            let items = (0..40).collect::<Vec<usize>>();
            let elsewhere =
                crate::native::parallel::Workers::new(Some(dags.board()), 4).map(&items, |_| {
                    std::thread::sleep(Duration::from_millis(10));
                    std::thread::current().id() != owner
                });
            drop(claim);
            waiter.join().unwrap();
            assert!(
                elsewhere.iter().any(|&helped| helped),
                "the waiting request ran none of the offered leaf searches"
            );
        });
    }

    #[test]
    fn a_failed_system_reduction_is_remembered_for_waiting_requests() {
        use std::sync::Barrier;
        let backend = crate::RustRedBackend::default();
        let context = RunContext::default();
        let evaluator = FtEvaluator::new(&backend, &context);
        let claim = evaluator.claim_system("failing").unwrap().err().unwrap();
        let barrier = Barrier::new(5);
        std::thread::scope(|scope| {
            let handles = (0..4)
                .map(|_| {
                    scope.spawn(|| {
                        barrier.wait();
                        evaluator.claim_system("failing")
                    })
                })
                .collect::<Vec<_>>();
            barrier.wait();
            std::thread::sleep(std::time::Duration::from_millis(50));
            claim.fail(&Error::Limit("closure cap reached".into()));
            for handle in handles {
                match handle.join().unwrap() {
                    Err(Error::Limit(msg)) => assert!(msg.contains("closure cap reached"), "{msg}"),
                    Err(other) => panic!("expected cached Limit error, got {other:?}"),
                    Ok(_) => panic!("expected cached Limit error, got Ok"),
                }
            }
        });
        assert_eq!(CLAIMS_HELD.get(), 0);
        // Cancellation is NOT cached: a waiting request can reclaim the system.
        let claim = evaluator.claim_system("cancelled").unwrap().err().unwrap();
        claim.fail(&Error::Cancelled);
        assert_eq!(CLAIMS_HELD.get(), 0);
        let reclaimed = evaluator.claim_system("cancelled").unwrap().err().unwrap();
        assert!(reclaimed.claimed);
        drop(reclaimed);
        assert_eq!(CLAIMS_HELD.get(), 0);
    }

    #[test]
    fn match_radius_stays_above_its_floor_at_extreme_precision() {
        let p = Precision::decimal(60).unwrap();
        let eighth = p.scale(&p.i(1), 1, 8).re;
        let radius = match_radius(eighth.clone(), 8, 3000);
        assert!(radius > p.real(0), "match radius underflowed to zero");
        let expected = Float::with_val(eighth.prec(), 8.0 * 1e-4) * &eighth;
        assert_eq!(radius, expected);
    }
}
