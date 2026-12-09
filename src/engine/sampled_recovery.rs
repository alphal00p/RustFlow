//! A failed sampled AMF coordinate can use the next fit profile at the same epsilon.
use super::{Precision, Rational, SampleWorkers};
use crate::{ComplexFloat, Error, FlowOptions, Progress, Result, RunContext};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::sync::atomic::{AtomicBool, Ordering};

pub(crate) struct RecoveryGrid<'a> {
    base: &'a FlowOptions,
    leading: i32,
    last: i32,
    attempt: usize,
    failed: AtomicBool,
}

impl<'a> RecoveryGrid<'a> {
    pub(crate) fn new(base: &'a FlowOptions, leading: i32, last: i32, attempt: usize) -> Self {
        Self {
            base,
            leading,
            last,
            attempt,
            failed: AtomicBool::new(false),
        }
    }

    pub(crate) fn declaration(&self) -> (&FlowOptions, i32, i32, usize) {
        (self.base, self.leading, self.last, self.attempt)
    }

    pub(super) fn evaluate_samples(
        &self,
        samples: &[Rational],
        workers: &SampleWorkers,
        context: &RunContext,
        evaluate: impl Fn((usize, &Rational)) -> Result<Vec<ComplexFloat>> + Sync,
    ) -> Result<Vec<Vec<ComplexFloat>>> {
        // Workers that finish their own coordinate evaluate the sibling
        // families of coordinates still running, or their native leaf work.
        let dags = context.symbolic_dags();
        let grid = dags
            .as_ref()
            .map(|dags| dags.siblings().grid(samples.len()));
        let evaluate = |sample| {
            let running = grid.as_ref().map(|grid| grid.start());
            if self.failed.load(Ordering::Acquire) {
                return None;
            }
            let outcome = evaluate(sample);
            if outcome.is_err() {
                // Let in-flight work finish, but stop admitting nodes and local
                // retries once an actual coordinate has failed.
                self.failed.store(true, Ordering::Release);
            }
            drop(running);
            if let (Some(grid), Some(dags)) = (&grid, &dags)
                && !self.failed.load(Ordering::Acquire)
            {
                grid.help_remaining(|| dags.board().help_idle());
            }
            Some(outcome)
        };
        workers.share_with_native_searches(context);
        let outcomes: Vec<_> = match workers.pool() {
            None => samples.iter().enumerate().map(evaluate).collect(),
            Some(pool) => pool.install(|| {
                if self.attempt == 0 && samples.len() > pool.current_num_threads() {
                    // Feed the initial grid in canonical order as workers free up.
                    // Retain an indexed slot for each sample and its observed error.
                    let mut outcomes = Vec::new();
                    outcomes.resize_with(samples.len(), || None);
                    outcomes
                        .iter_mut()
                        .zip(samples)
                        .enumerate()
                        .par_bridge()
                        .for_each(|(index, (slot, sample))| {
                            *slot = evaluate((index, sample));
                        });
                    outcomes
                } else {
                    samples.par_iter().enumerate().map(evaluate).collect()
                }
            }),
        };
        context.cancellation.check()?;
        let mut values = Vec::with_capacity(samples.len());
        let mut error = None;
        for outcome in outcomes.into_iter().flatten() {
            match outcome {
                Ok(value) => values.push(value),
                Err(candidate) => {
                    // Indexed collection gives the earliest observed input
                    // coordinate precedence within each error category.
                    if error
                        .as_ref()
                        .is_none_or(|current| error_priority(&candidate) < error_priority(current))
                    {
                        error = Some(candidate);
                    }
                }
            }
        }
        error.map_or(Ok(values), Err)
    }

    fn next_profile(&self, nominal: &FlowOptions, reason: &Reason) -> Result<HigherProfile> {
        let next = self.attempt + 1;
        let base = self.base;
        if next > base.max_precision_attempts {
            return Err(Error::Limit(
                "sample recovery exceeds epsilon refinement budget".into(),
            ));
        }
        let profile = crate::epsilon::EpsilonFitProfile::with_interpolation_margin(
            base.digits,
            base.guard_digits,
            self.leading,
            self.last,
            next,
            base.interpolation_margin_digits,
        )?;
        let working_digits = profile
            .working_digits
            .max(reason.next_digits(nominal.digits + nominal.guard_digits)?);
        HigherProfile::new(nominal, working_digits - base.digits, base.guard_digits)
    }

    pub(super) fn sample(&self) -> SampleRetry<'_> {
        SampleRetry {
            grid: self,
            attempted: false,
        }
    }
}

pub(super) struct SampleRetry<'a> {
    grid: &'a RecoveryGrid<'a>,
    attempted: bool,
}

fn error_priority(error: &Error) -> u8 {
    match error {
        Error::Cancelled => 0,
        Error::Accuracy(_) | Error::Numerical(_) | Error::InsufficientPrecision { .. } => 2,
        _ => 1,
    }
}

#[derive(Debug, Serialize, Deserialize)]
pub(crate) enum Reason {
    Accuracy(String),
    Numerical(String),
    InsufficientPrecision { minimum_bits: u32, context: String },
}

impl Reason {
    fn from_error(error: &Error) -> Option<Self> {
        match error {
            Error::Accuracy(message) => Some(Self::Accuracy(message.clone())),
            Error::Numerical(message) => Some(Self::Numerical(message.clone())),
            Error::InsufficientPrecision {
                minimum_bits,
                context,
            } => Some(Self::InsufficientPrecision {
                minimum_bits: *minimum_bits,
                context: context.clone(),
            }),
            _ => None,
        }
    }

    fn next_digits(&self, current: u32) -> Result<u32> {
        match self {
            Self::InsufficientPrecision { minimum_bits, .. } => {
                Precision::refinement_digits(current, *minimum_bits)
            }
            _ => super::next_fit_digits(current),
        }
    }
}

/// Metadata for an atomically published v2 checkpoint. The source key identifies
/// both the working root options and the base options passed to recursion.
#[derive(Debug, Serialize, Deserialize)]
pub(crate) struct Receipt {
    pub(crate) epsilon: String,
    pub(crate) source_key: String,
    pub(crate) root_guard_digits: u32,
    pub(crate) boundary_guard_digits: u32,
    pub(crate) working_bits: u32,
    pub(crate) arithmetic_bits: u32,
    pub(crate) series_order: usize,
    pub(crate) reason: Reason,
}

pub(super) struct HigherProfile {
    pub(super) root: FlowOptions,
    pub(super) boundary: FlowOptions,
    pub(super) working: Precision,
    pub(super) arithmetic: Precision,
}

impl HigherProfile {
    pub(super) fn new(
        nominal: &FlowOptions,
        root_guard_digits: u32,
        boundary_guard_digits: u32,
    ) -> Result<Self> {
        let mut root = nominal.clone();
        root.series_order = root
            .series_order
            .checked_add(super::FIT_ORDER_INCREMENT)
            .ok_or_else(|| Error::Limit("epsilon fit order overflow".into()))?;
        root.refine_rational_order(1);
        root.guard_digits = root_guard_digits;
        // Fresh recursive numeric state, even if a prior attempt left values
        // at the same child family, epsilon and working precision.
        root.reuse_samples = false;
        root.validate()?;
        let working = Precision::decimal(root.digits + root.guard_digits)?;
        let arithmetic =
            Precision::decimal(root.digits + root.guard_digits + root.arithmetic_guard_digits)?;
        let mut boundary = root.clone();
        // The recursion law adds terms for the difference between the requested
        // child precision and these base settings. Using the root working guard
        // as the base guard would lose that order increase.
        boundary.guard_digits = boundary_guard_digits;
        boundary.validate()?;
        Ok(Self {
            root,
            boundary,
            working,
            arithmetic,
        })
    }
}

impl Receipt {
    pub(crate) fn validate(
        &self,
        grid: &RecoveryGrid<'_>,
        nominal: &FlowOptions,
        epsilon: &Rational,
        source_key: impl FnOnce(&FlowOptions, &FlowOptions, Precision) -> Result<String>,
    ) -> Result<()> {
        let mismatch =
            || Error::Cache("completed sample recovery profile or source mismatch".into());
        let higher = grid
            .next_profile(nominal, &self.reason)
            .map_err(|_| mismatch())?;
        if self.epsilon != epsilon.to_string()
            || self.root_guard_digits != higher.root.guard_digits
            || self.boundary_guard_digits != higher.boundary.guard_digits
            || self.working_bits != higher.working.bits
            || self.arithmetic_bits != higher.arithmetic.bits
            || self.series_order != higher.root.series_order
            || self.source_key != source_key(&higher.root, &higher.boundary, higher.working)?
        {
            return Err(mismatch());
        }
        Ok(())
    }

    pub(crate) fn report(&self, action: &str, context: &RunContext) -> Result<()> {
        context.emit(Progress::Stage {
            name: format!(
                "{action} sampled AMF coordinate epsilon={} with {} working bits, {} arithmetic bits, order {}, recursive base guard {}, source {} after {:?}",
                self.epsilon,
                self.working_bits,
                self.arithmetic_bits,
                self.series_order,
                self.boundary_guard_digits,
                self.source_key,
                self.reason,
            ),
        })
    }
}

impl SampleRetry<'_> {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn evaluate(
        &mut self,
        nominal: &FlowOptions,
        epsilon: &Rational,
        width: usize,
        context: &RunContext,
        source_key: impl FnOnce(
            &RecoveryGrid<'_>,
            &FlowOptions,
            &FlowOptions,
            Precision,
        ) -> Result<String>,
        compute: impl FnOnce(&HigherProfile) -> Result<Vec<ComplexFloat>>,
        error: Error,
    ) -> Result<(Vec<ComplexFloat>, Receipt)> {
        context.cancellation.check()?;
        let result = self.retry(nominal, epsilon, context, source_key, &error, |higher| {
            let values = compute(higher)?;
            context.cancellation.check()?;
            if values.len() != width {
                return Err(Error::InvalidInput(
                    "sample recovery returned inconsistent target dimensions".into(),
                ));
            }
            if values.iter().any(|v| {
                !higher.working.finite(v)
                    || v.re.prec() < higher.working.bits
                    || v.im.prec() < higher.working.bits
            }) {
                return Err(Error::Numerical(
                    "invalid higher-profile sample values".into(),
                ));
            }
            let p = Precision::decimal(nominal.digits + nominal.guard_digits)?;
            let values = values.iter().map(|v| p.round(v)).collect::<Vec<_>>();
            if values.iter().any(|v| !p.finite(v)) {
                return Err(Error::Numerical("nonfinite rounded recovery sample".into()));
            }
            Ok(values)
        });
        context.cancellation.check()?;
        match result {
            Some(Ok(recovered)) => Ok(recovered),
            failure => match failure {
                Some(Err(e)) if Reason::from_error(&e).is_none() => Err(e),
                _ => Err(error),
            },
        }
    }

    fn retry(
        &mut self,
        nominal: &FlowOptions,
        epsilon: &Rational,
        context: &RunContext,
        source_key: impl FnOnce(
            &RecoveryGrid<'_>,
            &FlowOptions,
            &FlowOptions,
            Precision,
        ) -> Result<String>,
        error: &Error,
        compute: impl FnOnce(&HigherProfile) -> Result<Vec<ComplexFloat>>,
    ) -> Option<Result<(Vec<ComplexFloat>, Receipt)>> {
        if self.attempted || self.grid.failed.load(Ordering::Acquire) {
            return None;
        }
        let reason = Reason::from_error(error)?;
        let higher = self.grid.next_profile(nominal, &reason).ok()?;
        if self.grid.failed.load(Ordering::Acquire) {
            return None;
        }
        self.attempted = true;
        Some((|| {
            let receipt = Receipt {
                epsilon: epsilon.to_string(),
                source_key: source_key(self.grid, &higher.root, &higher.boundary, higher.working)?,
                root_guard_digits: higher.root.guard_digits,
                boundary_guard_digits: higher.boundary.guard_digits,
                working_bits: higher.working.bits,
                arithmetic_bits: higher.arithmetic.bits,
                series_order: higher.root.series_order,
                reason,
            };
            receipt.report("Retrying", context)?;
            let values = compute(&higher)?;
            receipt.report("Recovered", context)?;
            Ok((values, receipt))
        })())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BoundaryData, DifferentialSystem};
    use std::sync::atomic::AtomicUsize;
    use symbolica::prelude::*;

    fn base() -> FlowOptions {
        FlowOptions {
            interpolation_margin_digits: 32,
            ..FlowOptions::default()
        }
    }

    fn nominal(base: &FlowOptions) -> FlowOptions {
        FlowOptions {
            guard_digits: 64,
            ..base.clone()
        }
    }

    // y0'=y1/x, y1'=0. The exact boundary is (1,0). Computing its
    // cancellation in nominal arithmetic creates a small log coefficient.
    // A genuine log adds one to y1; a genuine pole divides the target by x.
    fn logarithmic_flow(
        options: &FlowOptions,
        cancellation_amplitude: bool,
        genuine_log: bool,
        genuine_pole: bool,
        context: &RunContext,
    ) -> Result<Vec<ComplexFloat>> {
        let x = symbol!("sample_recovery_test::x");
        let system = DifferentialSystem {
            variable: x,
            matrix: vec![
                vec![Atom::zero(), Atom::one() / Atom::var(x)],
                vec![Atom::zero(), Atom::zero()],
            ],
        };
        let parameters = Default::default();
        let p = Precision::decimal(options.digits + options.guard_digits)?;
        let one = p.i(1);
        let mut log = p.i(i64::from(genuine_log));
        if cancellation_amplitude {
            // At one, this increment is lost at both nominal mantissa widths
            // (296 and 320 bits) and survives the 402-bit retry.
            let increment = p.powi(&p.i(2), -340);
            let roundoff = p.sub(&p.sub(&p.add(&one, &increment), &one), &increment);
            log = p.add(&log, &p.mul(&p.powi(&p.i(2), 160), &roundoff));
        }
        let boundary = BoundaryData {
            point: p.i(2),
            values: vec![one, log],
        };
        let end = p.scale(&p.i(1), 1, 8);
        let compiled = system.compile(p, &parameters)?;
        let path = compiled.plan_path(&boundary.point, &end, -1)?;
        let transported = compiled.transport(&boundary, &path, options, context)?;
        let endpoint = system.frobenius(p, &parameters, options.series_order)?;
        let constants = endpoint.match_values(&end, &transported.values, &parameters)?;
        let weight = if genuine_pole {
            Atom::one() / Atom::var(x)
        } else {
            Atom::one()
        };
        Ok(vec![crate::frobenius::project_limit_at_digits(
            &endpoint,
            &constants,
            &[weight, Atom::zero()],
            symbol!("sample_recovery_test::eps"),
            x,
            &parameters,
            p.bits / 5,
        )?])
    }

    #[test]
    fn recovers_only_numerically_induced_logarithmic_divergence() -> Result<()> {
        let base = base();
        let nominal = nominal(&base);
        let epsilon = Rational::from((1, 160000));
        let context = RunContext::default();
        let simulate = |options: &FlowOptions, genuine_log, genuine_pole| {
            logarithmic_flow(options, true, genuine_log, genuine_pole, &context)
        };
        for (genuine_log, genuine_pole) in [(false, false), (true, false), (false, true)] {
            // A sealed projection's divergence is an accuracy failure, which
            // recovery treats like any numerical one.
            let error = simulate(&nominal, genuine_log, genuine_pole).unwrap_err();
            assert!(matches!(error, Error::Accuracy(_)), "{error:?}");
            let grid = RecoveryGrid::new(&base, -8, 0, 0);
            let result = grid.sample().evaluate(
                &nominal,
                &epsilon,
                1,
                &context,
                |_, _, _, _| Ok("test-source".into()),
                |high| {
                    assert_eq!(high.root.series_order, 96);
                    assert_eq!(high.working.bits, 402);
                    assert_eq!(high.boundary.guard_digits, 40);
                    assert!(!high.boundary.reuse_samples);
                    simulate(&high.root, genuine_log, genuine_pole)
                },
                error,
            );
            if genuine_log || genuine_pole {
                assert!(matches!(result, Err(Error::Accuracy(_))));
            } else {
                let (values, receipt) = result?;
                let p = Precision::decimal(nominal.digits + nominal.guard_digits)?;
                assert_eq!(receipt.epsilon, epsilon.to_string());
                assert_eq!(values, vec![p.i(1)]);
                assert_eq!(values[0].re.prec(), 296);
                assert_eq!(values[0].im.prec(), 296);
            }
        }
        assert_eq!(
            logarithmic_flow(&nominal, false, false, false, &context)?,
            vec![Precision::decimal(84)?.i(1)],
        );
        Ok(())
    }

    #[test]
    fn retries_multiple_coordinates_and_requires_a_complete_independent_fit() -> Result<()> {
        let workers = SampleWorkers::new(2)?;
        let base = base();
        let nominal = nominal(&base);
        let p = Precision::decimal(92)?;
        let calls = AtomicUsize::new(0);
        let context = RunContext::default();
        let complete = super::super::fit_samples_with_attempt(
            1,
            -8,
            0,
            &base,
            |nodes, refined, attempt, _| {
                let recovery = RecoveryGrid::new(&base, -8, 0, attempt);
                recovery.evaluate_samples(nodes, &workers, &context, |(index, epsilon)| {
                    let working = Precision::decimal(refined.digits + refined.guard_digits)?;
                    let value = |p: Precision| {
                        // epsilon^-1 + 3, with known zero higher poles.
                        vec![p.add(&p.div(&p.i(1), &p.rational(epsilon)), &p.i(3))]
                    };
                    if index >= 6 || attempt != 0 {
                        return Ok(value(working));
                    }
                    assert_eq!(working.bits, p.bits);
                    assert_eq!(refined.series_order, nominal.series_order);
                    let (values, _) = recovery.sample().evaluate(
                        refined,
                        epsilon,
                        1,
                        &context,
                        |_, _, _, _| Ok("test-source".into()),
                        |high| {
                            calls.fetch_add(1, Ordering::Relaxed);
                            Ok(value(high.working))
                        },
                        Error::Accuracy("synthetic lower-profile failure".into()),
                    )?;
                    Ok(values)
                })
            },
        )?;
        assert_eq!(calls.load(Ordering::Relaxed), 6);
        assert_eq!(
            (complete[0].samples, complete[0].validation_samples),
            (16, 16)
        );
        assert_eq!(complete[0].verified_digits, Some(20));
        assert!(p.close(&complete[0].coefficients[&0], &p.i(3), 20));
        assert!(p.close(&complete[0].coefficients[&-1], &p.i(1), 20));
        Ok(())
    }

    #[test]
    fn rejects_branch_errors_and_honors_cancellation_and_retry_limits() -> Result<()> {
        let base = base();
        let nominal = nominal(&base);
        let context = RunContext::default();
        let epsilon = Rational::from((1, 160000));
        let grid = RecoveryGrid::new(&base, -8, 0, 0);
        let mut sample = grid.sample();
        let source = |_: &RecoveryGrid<'_>, _: &FlowOptions, _: &FlowOptions, _: Precision| {
            Ok("test-source".into())
        };
        let error = || Error::Numerical("nominal error".into());
        sample.evaluate(
            &nominal,
            &epsilon,
            1,
            &context,
            source,
            |high| Ok(vec![high.working.i(1)]),
            error(),
        )?;
        assert!(matches!(
            sample.evaluate(
                &nominal,
                &epsilon,
                1,
                &context,
                source,
                |_| unreachable!(),
                error()
            ),
            Err(Error::Numerical(_))
        ));
        let exhausted = RecoveryGrid::new(&base, -8, 0, base.max_precision_attempts);
        assert!(matches!(
            exhausted.sample().evaluate(
                &nominal,
                &epsilon,
                1,
                &context,
                source,
                |_| unreachable!(),
                error()
            ),
            Err(Error::Numerical(_))
        ));
        let branch = RecoveryGrid::new(&base, -8, 0, 0);
        assert!(matches!(
            branch.sample().evaluate(
                &nominal,
                &epsilon,
                1,
                &context,
                source,
                |_| unreachable!(),
                Error::Unsupported("ambiguous branch".into())
            ),
            Err(Error::Unsupported(_))
        ));
        let cancelled = RecoveryGrid::new(&base, -8, 0, 0);
        assert!(matches!(
            cancelled.sample().evaluate(
                &nominal,
                &epsilon,
                1,
                &context,
                source,
                |high| {
                    context.cancellation.cancel();
                    Ok(vec![high.working.i(1)])
                },
                error()
            ),
            Err(Error::Cancelled)
        ));
        assert!(matches!(
            cancelled.sample().evaluate(
                &nominal,
                &epsilon,
                1,
                &context,
                source,
                |_| unreachable!(),
                error()
            ),
            Err(Error::Cancelled)
        ));
        Ok(())
    }

    #[test]
    fn queued_initial_samples_keep_their_indices_without_waiting_for_a_wave() -> Result<()> {
        let workers = SampleWorkers::new(2)?;
        let base = base();
        let context = RunContext::default();
        let grid = RecoveryGrid::new(&base, -8, 0, 0);
        let nodes: Vec<_> = (1..=5).map(Rational::from).collect();
        let (later_done, release_first) = std::sync::mpsc::channel();
        let release_first = std::sync::Mutex::new(release_first);
        let next = AtomicUsize::new(1);
        let p = Precision::decimal(84)?;
        let values = grid.evaluate_samples(&nodes, &workers, &context, |(index, epsilon)| {
            assert_eq!(rayon::current_num_threads(), 2);
            if index == 0 {
                release_first
                    .lock()
                    .unwrap()
                    .recv_timeout(std::time::Duration::from_secs(5))
                    .expect("later samples must finish while the first is in flight");
            } else {
                assert_eq!(next.fetch_add(1, Ordering::Relaxed), index);
                if index == nodes.len() - 1 {
                    later_done.send(()).unwrap();
                }
            }
            Ok(vec![p.rational(epsilon)])
        })?;
        assert_eq!(
            values,
            nodes
                .iter()
                .map(|node| vec![p.rational(node)])
                .collect::<Vec<_>>()
        );
        Ok(())
    }

    #[test]
    fn queued_errors_keep_canonical_priority_and_stop_new_work() -> Result<()> {
        let workers = SampleWorkers::new(2)?;
        let base = base();
        let nominal = nominal(&base);
        let context = RunContext::default();
        let nodes: Vec<_> = (1..=4).map(Rational::from).collect();
        for (earlier, later, expected_index) in [
            (
                Error::InvalidInput("earlier".into()),
                Error::Cache("later".into()),
                0,
            ),
            (
                Error::Numerical("earlier".into()),
                Error::Cache("later".into()),
                1,
            ),
            (Error::Cache("earlier".into()), Error::Cancelled, 1),
        ] {
            let grid = RecoveryGrid::new(&base, -8, 0, 0);
            let errors = [earlier, later];
            let expected = errors[expected_index].to_string();
            let errors = errors.map(|error| std::sync::Mutex::new(Some(error)));
            let (earlier_admitted, wait_for_earlier) = std::sync::mpsc::channel();
            let wait_for_earlier = std::sync::Mutex::new(wait_for_earlier);
            let outcome = grid.evaluate_samples(&nodes, &workers, &context, |(index, epsilon)| {
                if index == 0 {
                    earlier_admitted.send(()).unwrap();
                    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(5);
                    while !grid.failed.load(Ordering::Acquire) {
                        assert!(
                            std::time::Instant::now() < deadline,
                            "later sample did not fail"
                        );
                        std::thread::yield_now();
                    }
                    assert!(matches!(
                        grid.sample().evaluate(
                            &nominal,
                            epsilon,
                            1,
                            &context,
                            |_, _, _, _| unreachable!("retry admitted after a sample failed"),
                            |_| unreachable!("retry started after a sample failed"),
                            Error::Numerical("retry trigger".into()),
                        ),
                        Err(Error::Numerical(_))
                    ));
                } else {
                    assert_eq!(index, 1, "queued sample admitted after a sample failed");
                    wait_for_earlier
                        .lock()
                        .unwrap()
                        .recv_timeout(std::time::Duration::from_secs(5))
                        .unwrap();
                }
                Err(errors[index].lock().unwrap().take().unwrap())
            });
            assert_eq!(outcome.unwrap_err().to_string(), expected);
        }
        Ok(())
    }

    #[test]
    fn observed_parallel_errors_end_admission_and_have_deterministic_precedence() -> Result<()> {
        let workers = SampleWorkers::new(2)?;
        let base = base();
        let nominal = nominal(&base);
        let nodes = [Rational::from((1, 160000)), Rational::from((-1, 160000))];
        let context = RunContext::default();
        for (first, second) in [
            (
                Error::Numerical("first".into()),
                Error::Cache("second".into()),
            ),
            (
                Error::InvalidInput("first".into()),
                Error::Cache("second".into()),
            ),
            (Error::Cache("first".into()), Error::Cancelled),
        ] {
            let grid = RecoveryGrid::new(&base, -8, 0, 0);
            let in_flight = std::sync::Barrier::new(2);
            let first_priority = error_priority(&first);
            let second_priority = error_priority(&second);
            let first = std::sync::Mutex::new(Some(first));
            let second = std::sync::Mutex::new(Some(second));
            let error = grid
                .evaluate_samples(&nodes, &workers, &context, |(index, epsilon)| {
                    in_flight.wait();
                    if index == 1 {
                        while !grid.failed.load(Ordering::Acquire) {
                            std::thread::yield_now();
                        }
                        assert!(matches!(
                            grid.sample().evaluate(
                                &nominal,
                                epsilon,
                                1,
                                &context,
                                |_, _, _, _| unreachable!("retry was admitted after another error"),
                                |_| unreachable!("retry was invoked after another error"),
                                Error::Numerical("retry trigger".into()),
                            ),
                            Err(Error::Numerical(_))
                        ));
                        return Err(second.lock().unwrap().take().unwrap());
                    }
                    Err(first.lock().unwrap().take().unwrap())
                })
                .unwrap_err();
            assert_eq!(error_priority(&error), first_priority.min(second_priority));
            if first_priority == second_priority {
                assert!(matches!(error, Error::InvalidInput(message) if message == "first"));
            }
        }

        let grid = RecoveryGrid::new(&base, -8, 0, 0);
        let count = AtomicUsize::new(0);
        let in_flight = std::sync::Barrier::new(2);
        let expanded = [
            nodes[0].clone(),
            nodes[1].clone(),
            Rational::from((1, 80000)),
            Rational::from((-1, 80000)),
        ];
        let out = grid.evaluate_samples(&expanded, &workers, &context, |_| {
            let admission = count.fetch_add(1, Ordering::Relaxed);
            in_flight.wait();
            if admission == 0 {
                return Err(Error::Cache("coordinate cache error".into()));
            }
            while !grid.failed.load(Ordering::Acquire) {
                std::thread::yield_now();
            }
            // This in-flight success must settle before the grid returns.
            Ok(vec![Precision::decimal(84)?.i(1)])
        });
        assert!(matches!(out, Err(Error::Cache(_))));
        assert_eq!(count.load(Ordering::Relaxed), 2);

        let cancelled = RunContext::default();
        let grid = RecoveryGrid::new(&base, -8, 0, 0);
        let in_flight = std::sync::Barrier::new(2);
        let out = grid.evaluate_samples(&nodes, &workers, &cancelled, |(index, _)| {
            in_flight.wait();
            if index == 0 {
                cancelled.cancellation.cancel();
            }
            Err(Error::Cache("observed alongside cancellation".into()))
        });
        assert!(matches!(out, Err(Error::Cancelled)));
        Ok(())
    }
}
