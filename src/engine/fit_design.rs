//! Laurent fits from batches of independent regulator grids.
//!
//! [`EpsilonFitDesign::Wide`] evaluates one grid per attempt (16 nodes at
//! four loops, 20 at five, more for deeper bounds; [`first_fit_batch`]) and
//! accepts two consecutive attempts that agree on every power from the
//! proven pole bound. [`EpsilonFitDesign::Narrow`] fits a window of powers
//! on two small grids evaluated in one batch, accepts only if
//!
//! 1. both grids agree on every window coefficient,
//! 2. a union fit of both grids over every power from the proven bound
//!    agrees with the second grid on the window, and
//! 3. every omitted power seen by the union fit is an absolute zero and too
//!    small to move any reported coefficient by a quarter of its tolerance
//!    on the second grid, and no single omitted power above the zero
//!    tolerance could pass the two-grid comparison unseen,
//!
//! and otherwise climbs a bounded ladder: one more pair, then the wide
//! design. Every comparison of either design runs at
//! [`ACCEPTANCE_GUARD_DIGITS`] beyond the requested digits, so that the
//! last requested digit itself is covered, not only bounded to one unit,
//! and a narrow pair is sized for the digits it is compared at. The pair is widened to the deepest omitted power the union fit
//! found relevant, or else drawn on a ten times smaller radius, with more
//! digits after a disagreement; it runs only while it costs at most
//! [`WIDE_SHARE`] of the wide design's first two attempts. A widened pair
//! that costs more gives way to a union retry, then to the smaller radius
//! with more digits. A union retry repeats the window on more nodes
//! ([`NarrowPair::union_retry`]) when the union fit flagged the proven bound
//! itself, both grids agreed and its truncation explains every omitted
//! power it estimated: from bound `-12` the union fit's truncation, leaked
//! into the window, rejects a first pair whose omitted powers vanish.
use super::{FIT_ORDER_INCREMENT, SampleWorkers, fit_attempt_digits, next_fit_digits};
use crate::epsilon::{
    self, EpsilonFitProfile, EpsilonFitRecord, FitAttempt, FitBatch, FitOutcome, FitStage,
    NarrowPair, NarrowSpec, fit_epsilon,
};
use crate::{
    ComplexFloat, EpsilonFitDesign, Error, FlowOptions, LaurentExpansion, Precision, Progress,
    Result, RunContext,
};
use std::collections::{BTreeMap, HashSet};
use symbolica::domains::float::Float;
use symbolica::prelude::*;

/// Narrow pairs tried before the wide design.
pub(crate) const NARROW_RUNGS: usize = 2;

/// Digits demanded of every acceptance comparison beyond the requested
/// ones. Agreement at exactly the requested digits bounds a reported
/// coefficient only to about one unit of its last requested digit (three
/// omitted poles each leaking 0.24 of the tolerance would pass with an
/// error of 0.72 units); two more digits keep that digit itself correct.
pub(crate) const ACCEPTANCE_GUARD_DIGITS: u32 = 2;

/// The largest modelled cost of a retried narrow pair, relative to the
/// first two attempts of the wide design that would replace it.
const WIDE_SHARE: f64 = 0.5;

/// The position of a grid in a fit, bound into its sample identity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum GridSlot {
    /// Attempt `n` of the wide design.
    Wide(usize),
    /// Grid `n % 2` of narrow pair `n / 2`.
    Narrow(usize),
}

impl GridSlot {
    /// Index used for order refinement and progress: grids that check
    /// earlier grids have larger indices.
    pub(crate) fn index(self) -> usize {
        match self {
            Self::Wide(attempt) => attempt,
            Self::Narrow(slot) => slot,
        }
    }

    pub(crate) fn declaration(self) -> serde_json::Value {
        match self {
            // The wide declaration keeps its historical bare attempt.
            Self::Wide(attempt) => serde_json::json!(attempt),
            Self::Narrow(slot) => serde_json::json!(["narrow", slot]),
        }
    }
}

/// One regulator grid of a fit with its refined options.
pub(crate) struct FitGrid {
    pub(crate) samples: Vec<Rational>,
    pub(crate) options: FlowOptions,
    pub(crate) slot: GridSlot,
}

impl FitGrid {
    fn new(
        samples: Vec<Rational>,
        options: &FlowOptions,
        working_digits: u32,
        slot: GridSlot,
    ) -> Result<Self> {
        let mut refined = options.clone();
        refined.guard_digits = working_digits
            .checked_sub(options.digits)
            .ok_or_else(|| Error::Limit("epsilon fit precision underflow".into()))?;
        refined.series_order = slot
            .index()
            .checked_mul(FIT_ORDER_INCREMENT)
            .and_then(|increment| refined.series_order.checked_add(increment))
            .ok_or_else(|| Error::Limit("epsilon fit order overflow".into()))?;
        refined.refine_rational_order(slot.index());
        refined.validate()?;
        Ok(Self {
            samples,
            options: refined,
            slot,
        })
    }

    pub(crate) fn precision(&self) -> Result<Precision> {
        Precision::decimal(self.options.digits + self.options.guard_digits)
    }
}

/// Values of each grid, each sample and each target.
pub(crate) type GridValues = Vec<Vec<Vec<ComplexFloat>>>;

/// Evaluate a batch of grids and validate its dimensions and finiteness.
fn evaluate_batch(
    targets: usize,
    grids: &[FitGrid],
    workers: &SampleWorkers,
    evaluate: &impl Fn(&[FitGrid], &SampleWorkers) -> Result<GridValues>,
) -> Result<GridValues> {
    let values = evaluate(grids, workers);
    // Every sample worker is idle between batches. Return the freed
    // allocator arenas before a higher-precision batch starts.
    crate::reduction::trim_allocator();
    let values = values?;
    if values.len() != grids.len()
        || values.iter().zip(grids).any(|(rows, grid)| {
            rows.len() != grid.samples.len() || rows.iter().any(|row| row.len() != targets)
        })
    {
        return Err(Error::InvalidInput(
            "epsilon evaluator returned inconsistent sample dimensions".into(),
        ));
    }
    for (rows, grid) in values.iter().zip(grids) {
        let p = grid.precision()?;
        if rows.iter().flatten().any(|value| !p.finite(value)) {
            return Err(Error::Numerical(
                "nonfinite automatic epsilon sample".into(),
            ));
        }
    }
    Ok(values)
}

/// The minimum working digits after a failed evaluation or fit at
/// `current` digits, for failures that more digits may cure.
fn retry_digits(error: &Error, current: u32) -> Option<Result<u32>> {
    match error {
        Error::InsufficientPrecision { minimum_bits, .. } => {
            Some(Precision::refinement_digits(current, *minimum_bits))
        }
        Error::Accuracy(_) | Error::Numerical(_) => Some(next_fit_digits(current)),
        _ => None,
    }
}

/// The digits at which fits are compared to deliver `digits`.
fn acceptance_digits(digits: u32) -> Result<u32> {
    digits
        .checked_add(ACCEPTANCE_GUARD_DIGITS)
        .ok_or_else(|| Error::Limit("epsilon fit acceptance digits overflow".into()))
}

fn column(rows: &[Vec<ComplexFloat>], target: usize) -> Vec<ComplexFloat> {
    rows.iter().map(|row| row[target].clone()).collect()
}

/// Fit `targets` Laurent expansions from powers `leading..=last`, where
/// `leading` is a proven pole bound, by the design in `options`. `loops`,
/// the most loops of the integrals fitted when known, sets the nearest
/// regulator singularity a union retry assumes
/// ([`epsilon::singularity_digits`]).
pub(crate) fn fit_sample_grids(
    targets: usize,
    leading: i32,
    last: i32,
    loops: Option<usize>,
    options: &FlowOptions,
    context: &RunContext,
    evaluate: impl Fn(&[FitGrid], &SampleWorkers) -> Result<GridValues>,
) -> Result<Vec<LaurentExpansion>> {
    options.validate()?;
    if last < leading {
        return Err(Error::InvalidInput(
            "last epsilon power precedes leading pole bound".into(),
        ));
    }
    // Refinement never changes the worker count, so all grids share one pool.
    let trims = crate::allocator::TrimLedger::open();
    let governed = crate::governor::Ledger::open(context);
    let paths = crate::path_ledger::PathLedger::open();
    let workers = SampleWorkers::new(options.workers)?;
    let mut log = Vec::new();
    let (fitted, requested_window) = match options.epsilon_fit {
        EpsilonFitDesign::Wide => (
            wide_fit(
                targets, leading, last, options, context, &evaluate, &workers, 0, &mut log,
            ),
            None,
        ),
        EpsilonFitDesign::Narrow { pole_depth } => (
            narrow_fit(
                targets,
                leading,
                last,
                options,
                pole_depth,
                epsilon::singularity_digits(loops, options.dimension),
                context,
                &evaluate,
                &workers,
                &mut log,
            ),
            Some((first_window_start(leading, last, pole_depth)?, last)),
        ),
    };
    drop(workers);
    let record = EpsilonFitRecord {
        requested: options.epsilon_fit,
        pole_bound: leading,
        requested_window,
        attempts: log,
        memory_budget: governed.as_ref().map(crate::governor::Ledger::budget),
    };
    let fitted = fitted.map(|mut fits| {
        for fit in &mut fits {
            fit.epsilon_fit = Some(record.clone());
        }
        fits
    });
    // The trims made while this fit ran; a trim serves every fit running
    // then. The line only informs: a cancellation it meets after the fit
    // has finished does not discard the fit.
    let trims = trims.stats();
    if fitted.is_ok() && trims.trims > 0 {
        let _ = context.emit(Progress::Stage {
            name: format!(
                "returned freed allocator pages {} times in {:.3} s (longest {:.3} s) while the fit ran",
                trims.trims, trims.seconds, trims.max_seconds
            ),
        });
    }
    if fitted.is_ok()
        && let Some(line) = governed.as_ref().and_then(crate::governor::Ledger::report)
    {
        let _ = context.emit(Progress::Stage { name: line });
    }
    // Which fast paths and checks the fit's samples took, also when it
    // failed: the line only informs.
    if let Some(line) = paths.report() {
        let _ = context.emit(Progress::Stage { name: line });
    }
    fitted
}

/// Sequential wide attempts: one grid each (16 nodes at four loops, 20 at
/// five) on shrinking radii, accepted when
/// two consecutive attempts agree on every power. `floor_digits` raises the
/// first attempt after a failed narrow pair.
#[allow(clippy::too_many_arguments)]
fn wide_fit(
    targets: usize,
    leading: i32,
    last: i32,
    options: &FlowOptions,
    context: &RunContext,
    evaluate: &impl Fn(&[FitGrid], &SampleWorkers) -> Result<GridValues>,
    workers: &SampleWorkers,
    floor_digits: u32,
    log: &mut Vec<FitAttempt>,
) -> Result<Vec<LaurentExpansion>> {
    let strict = acceptance_digits(options.digits)?;
    let mut previous: Option<Vec<LaurentExpansion>> = None;
    // Working digits of the previous attempt, and the minimum a failed
    // attempt demands of the next one.
    let mut previous_digits = None;
    let mut retry = floor_digits;
    for attempt in 0..=options.max_precision_attempts {
        let (grid, sized) = wide_grid(options, leading, last, attempt, previous_digits, retry)?;
        let current_digits = sized.2;
        let mut entry = FitAttempt {
            stage: FitStage::Wide { attempt },
            grids: vec![sized],
            outcome: FitOutcome::Unconfirmed,
        };
        let p = grid.precision()?;
        previous_digits = Some(current_digits);
        retry = 0;
        let fits = evaluate_batch(targets, std::slice::from_ref(&grid), workers, evaluate)
            .and_then(|mut values| {
                let values = values.pop().expect("one grid");
                (0..targets)
                    .map(|i| fit_epsilon(&grid.samples, &column(&values, i), leading, last, p))
                    .collect::<Result<Vec<_>>>()
            });
        let mut fits = match fits {
            Err(error) if attempt < options.max_precision_attempts => {
                match retry_digits(&error, current_digits) {
                    Some(digits) => {
                        retry = digits?;
                        previous = None;
                        entry.outcome = FitOutcome::Failed(error.to_string());
                        log.push(entry);
                        continue;
                    }
                    None => return Err(error),
                }
            }
            result => result?,
        };
        if let Some(old) = &previous
            && old.iter().zip(&fits).all(|(a, b)| {
                a.coefficients
                    .iter()
                    .all(|(k, v)| agreement(p, strict, v, &b.coefficients[k]).0)
            })
        {
            for (f, previous) in fits.iter_mut().zip(old) {
                f.verified_digits = Some(options.digits);
                f.validation_samples = previous.samples;
                f.refinements = attempt;
                f.comparison_errors = f
                    .coefficients
                    .iter()
                    .map(|(k, c)| (*k, p.norm(&p.sub(c, &previous.coefficients[k]))))
                    .collect();
            }
            if matches!(options.epsilon_fit, EpsilonFitDesign::Narrow { .. }) {
                context.emit(Progress::Stage {
                    name: format!(
                        "Epsilon fit accepted by the wide design at attempt {attempt} after the narrow pairs failed"
                    ),
                })?;
            }
            entry.outcome = FitOutcome::Accepted;
            log.push(entry);
            return Ok(fits);
        }
        log.push(entry);
        previous = Some(fits);
    }
    Err(Error::Accuracy(
        "epsilon coefficients did not stabilize under independent sample/precision refinement"
            .into(),
    ))
}

/// Whether `a` and `b` agree at `digits`, relative to the larger magnitude
/// or absolutely below `10^-digits`, and `log10` of the difference over the
/// tolerance.
fn agreement(p: Precision, digits: u32, a: &ComplexFloat, b: &ComplexFloat) -> (bool, f64) {
    if !p.finite(a) || !p.finite(b) {
        return (false, f64::INFINITY);
    }
    let tolerance = scaled_tolerance(p, digits, a, b);
    let difference = p.norm(&p.sub(a, b));
    let pass = difference <= tolerance;
    (
        pass,
        crate::frobenius::defect::log10_ratio(&difference, &tolerance),
    )
}

/// `10^-digits max(|a|, |b|)`, or `10^-digits` when both are at most that.
fn scaled_tolerance(p: Precision, digits: u32, a: &ComplexFloat, b: &ComplexFloat) -> Float {
    let tolerance = p.tolerance(digits);
    let a = p.norm(a);
    let b = p.norm(b);
    let magnitude = if a > b { a } else { b };
    if magnitude <= tolerance {
        tolerance
    } else {
        tolerance * magnitude
    }
}

/// `10^x` at precision `p`.
fn power_of_ten(p: Precision, x: f64) -> Float {
    let whole = x.floor();
    let fraction = Float::with_val(p.bits, 10f64.powf(x - whole));
    fraction * p.powi(&p.i(10), whole as i64).re
}

enum Assessment {
    Accepted(Vec<LaurentExpansion>),
    Rejected {
        /// The deepest omitted power the union fit found relevant.
        relevant: Option<i32>,
        /// The largest `log10` of a window difference over its tolerance.
        excess: Option<f64>,
        /// Whether the two grids agreed on every window coefficient.
        pair_agrees: bool,
        /// How far the union fit exceeded the acceptance's limits, measured
        /// as [`NarrowPair::union_excess`] models it; `None` when the union
        /// fit estimates an omitted power above the zero tolerance, which
        /// its truncation does not explain.
        union: Option<f64>,
    },
}

/// Judge a narrow pair by the three acceptance conditions of this module,
/// each at [`ACCEPTANCE_GUARD_DIGITS`] beyond the delivered `digits`.
fn assess(
    pair: &NarrowPair,
    grids: &[FitGrid; 2],
    values: &GridValues,
    leading: i32,
    digits: u32,
) -> Result<Assessment> {
    let (start, last) = pair.window;
    let strict = acceptance_digits(digits)?;
    let first = grids[0].precision()?;
    let p = grids[1].precision()?;
    let union_samples = grids
        .iter()
        .flat_map(|grid| grid.samples.iter().cloned())
        .collect::<Vec<_>>();
    // The union fit takes every power from the proven bound its nodes allow.
    let union_start = leading.max(last - union_samples.len() as i32 + 1);
    // A detected omitted power may move no reported coefficient by more
    // than a quarter of its tolerance.
    let quarter = 0.25f64.log10();
    let mut accepted = Vec::with_capacity(values[0].first().map_or(0, Vec::len));
    let mut shortfall = f64::NEG_INFINITY;
    let mut pair_agrees = true;
    let mut union_excess = f64::NEG_INFINITY;
    let mut union_explained = true;
    let mut relevant: Option<i32> = None;
    let targets = values[0].first().map_or(0, Vec::len);
    for target in 0..targets {
        let a = fit_epsilon(
            &grids[0].samples,
            &column(&values[0], target),
            start,
            last,
            first,
        )?;
        let b = fit_epsilon(
            &grids[1].samples,
            &column(&values[1], target),
            start,
            last,
            p,
        )?;
        let union_values = column(&values[0], target)
            .into_iter()
            .chain(column(&values[1], target))
            .collect::<Vec<_>>();
        let union = fit_epsilon(&union_samples, &union_values, union_start, last, p)?;
        let mut errors = BTreeMap::new();
        for k in start..=last {
            let (b_k, a_k, u_k) = (
                &b.coefficients[&k],
                &a.coefficients[&k],
                &union.coefficients[&k],
            );
            let between = agreement(p, strict, a_k, b_k);
            let joint = agreement(p, strict, u_k, b_k);
            pair_agrees &= between.0;
            union_excess = union_excess.max(joint.1);
            for (pass, excess) in [between, joint] {
                if !pass {
                    shortfall = shortfall.max(excess);
                }
            }
            let first_change = p.norm(&p.sub(a_k, b_k));
            let union_change = p.norm(&p.sub(u_k, b_k));
            errors.insert(
                k,
                if first_change > union_change {
                    first_change
                } else {
                    union_change
                },
            );
        }
        // Tolerance of each reported coefficient on the second grid.
        let tolerances = (start..=last)
            .map(|j| {
                let b_j = &b.coefficients[&j];
                (j, scaled_tolerance(p, strict, b_j, b_j))
            })
            .collect::<Vec<_>>();
        let zero_tolerance = p.tolerance(strict);
        for k in leading..start {
            // The smallest single coefficient c_k that the two-grid
            // comparison could miss.
            let missable = tolerances
                .iter()
                .filter_map(|(j, tolerance)| {
                    let seen = pair.leak_difference_digits(k, *j);
                    seen.is_finite()
                        .then(|| tolerance.clone() / power_of_ten(p, seen))
                })
                .reduce(|x, y| if x < y { x } else { y });
            let mut bound = missable.unwrap_or_else(|| zero_tolerance.clone());
            // A reported zero must be certified absolutely, as the wide
            // design certifies a vanishing power.
            let mut detected = bound > zero_tolerance;
            if k >= union_start {
                let estimate = p.norm(&union.coefficients[&k]);
                let leak = |(j, tolerance): &(i32, Float)| {
                    crate::frobenius::defect::log10_ratio(&estimate, tolerance)
                        + pair.leak_digits(1, k, *j)
                };
                let leaks = tolerances.iter().any(|entry| leak(entry) > quarter);
                for entry in &tolerances {
                    union_excess = union_excess.max(leak(entry) - quarter);
                }
                union_explained &= estimate <= zero_tolerance;
                detected |= leaks || estimate > zero_tolerance;
                if estimate > bound {
                    bound = estimate;
                }
            }
            if detected {
                relevant = Some(relevant.map_or(k, |deepest| deepest.min(k)));
            }
            errors.insert(k, bound);
        }
        let mut coefficients = (leading..start)
            .map(|k| (k, p.zero()))
            .collect::<BTreeMap<_, _>>();
        coefficients.extend(b.coefficients);
        accepted.push(LaurentExpansion {
            coefficients,
            verified_digits: Some(digits),
            working_bits: p.bits,
            // The second grid's fit is reported. The first grid determines
            // the window independently, and the union fit of both grids
            // tests every power from the bound, omitted ones included.
            samples: grids[0].samples.len() + grids[1].samples.len(),
            validation_samples: union_samples.len(),
            refinements: grids[1].slot.index(),
            comparison_errors: errors,
            fit_window: Some((start, last)),
            // Set once the fit is accepted.
            epsilon_fit: None,
        });
    }
    let excess = (shortfall > f64::NEG_INFINITY).then_some(shortfall);
    Ok(if relevant.is_none() && excess.is_none() {
        Assessment::Accepted(accepted)
    } else {
        Assessment::Rejected {
            relevant,
            excess,
            pair_agrees,
            union: union_explained.then_some(union_excess),
        }
    })
}

/// Modelled cost of evaluating `nodes` samples at `digits`: the nodes times
/// the digits squared (the measured four-loop cost grows like the digits to
/// the power 1.85).
fn grid_cost(nodes: usize, digits: u32) -> f64 {
    nodes as f64 * f64::from(digits).powi(2)
}

/// Modelled cost of the first two attempts of the wide design, the first
/// raised to `floor_digits` as [`wide_fit`] raises it.
fn wide_cost(leading: i32, last: i32, options: &FlowOptions, floor_digits: u32) -> Result<f64> {
    let mut cost = 0.0;
    let mut previous = None;
    for attempt in 0..2 {
        let profile = EpsilonFitProfile::with_interpolation_margin(
            options.digits,
            options.guard_digits,
            leading,
            last,
            attempt,
            options.interpolation_margin_digits,
        )?;
        let mut digits = fit_attempt_digits(profile.working_digits, previous)?;
        if attempt == 0 {
            digits = digits.max(floor_digits);
        }
        previous = Some(digits);
        cost += grid_cost(profile.samples.len(), digits);
    }
    Ok(cost)
}

/// The window, radius and digits of a narrow pair, relative to the first.
#[derive(Clone, Copy, Debug)]
struct Plan {
    start: i32,
    shrink_decades: u32,
    raise_digits: u32,
}

/// Digits added after a disagreement `excess` digits beyond the tolerance.
fn raise_after(excess: f64) -> u32 {
    // A disagreement far beyond the loss allowance is not noise that
    // digits cure; a wider window or smaller radius addresses it.
    let excess = if excess.is_finite() {
        excess.ceil().clamp(0.0, 32.0) as u32
    } else {
        32
    };
    (excess + epsilon::NARROW_NOISE_MARGIN).max(8)
}

/// Narrow pairs, then the wide design; see the module documentation.
/// `singularity_digits` is the nearest regulator singularity a union retry
/// assumes.
#[allow(clippy::too_many_arguments)]
fn narrow_fit(
    targets: usize,
    leading: i32,
    last: i32,
    options: &FlowOptions,
    pole_depth: u32,
    singularity_digits: f64,
    context: &RunContext,
    evaluate: &impl Fn(&[FitGrid], &SampleWorkers) -> Result<GridValues>,
    workers: &SampleWorkers,
    log: &mut Vec<FitAttempt>,
) -> Result<Vec<LaurentExpansion>> {
    let first = Plan {
        start: first_window_start(leading, last, pole_depth)?,
        shrink_decades: 0,
        raise_digits: 0,
    };
    // Each pair is sized for the digits its comparisons run at.
    let strict = acceptance_digits(options.digits)?;
    // Candidate plans of the next pair, in order of preference, with the
    // pair of a union retry, which is sized when its rejection is measured.
    let mut candidates: Vec<(Plan, Option<NarrowPair>)> = vec![(first, None)];
    let mut earlier = HashSet::new();
    let mut floor_digits = 0;
    for rung in 0..NARROW_RUNGS {
        let mut chosen = None;
        for (plan, retry) in &candidates {
            let pair = match retry {
                Some(pair) => Ok(pair.clone()),
                None => {
                    NarrowPair::new(&narrow_spec(options, strict, leading, last, plan), &earlier)
                }
            };
            // A pair that cannot be built leaves the fit to the wide design.
            let pair = match pair {
                Err(Error::Limit(_) | Error::Numerical(_)) => continue,
                pair => pair?,
            };
            let (first_digits, second_digits) = pair_digits(&pair, floor_digits)?;
            if rung > 0 {
                let budget = WIDE_SHARE * wide_cost(leading, last, options, floor_digits)?;
                let cost = grid_cost(pair.grids[0].samples.len(), first_digits)
                    + grid_cost(pair.grids[1].samples.len(), second_digits);
                if cost > budget {
                    continue;
                }
            }
            chosen = Some((*plan, pair, retry.is_some(), first_digits, second_digits));
            break;
        }
        let Some((plan, pair, union_retry, first_digits, second_digits)) = chosen else {
            let reason = if rung == 0 {
                "the first pair cannot be built".to_string()
            } else {
                format!("no retried pair costs at most {WIDE_SHARE} of the wide design")
            };
            context.emit(Progress::Stage {
                name: format!("Narrow epsilon fit {rung} skipped: {reason}"),
            })?;
            log.push(FitAttempt {
                stage: FitStage::Narrow {
                    rung,
                    window: (
                        candidates
                            .first()
                            .map_or(first.start, |(plan, _)| plan.start),
                        last,
                    ),
                    union_retry: false,
                },
                grids: Vec::new(),
                outcome: FitOutcome::Skipped(reason),
            });
            break;
        };
        let grids = pair_grids(&pair, options, first_digits, second_digits, rung)?;
        earlier.extend(grids.iter().flat_map(|grid| grid.samples.iter().cloned()));
        context.emit(Progress::Stage {
            name: format!(
                "Narrow epsilon fit {rung}{}: powers {}..{last} on {}+{} nodes, radii {} and {}, {} and {} digits",
                if union_retry { " (union retry)" } else { "" },
                plan.start,
                grids[0].samples.len(),
                grids[1].samples.len(),
                pair.grids[0].radius,
                pair.grids[1].radius,
                first_digits,
                second_digits,
            ),
        })?;
        let mut entry = FitAttempt {
            stage: FitStage::Narrow {
                rung,
                window: pair.window,
                union_retry,
            },
            grids: pair_record(&pair, &grids),
            outcome: FitOutcome::Unconfirmed,
        };
        let outcome = evaluate_batch(targets, &grids, workers, evaluate)
            .and_then(|values| assess(&pair, &grids, &values, leading, options.digits));
        let reason;
        (candidates, reason) = match outcome {
            Ok(Assessment::Accepted(fits)) => {
                context.emit(Progress::Stage {
                    name: format!("Narrow epsilon fit {rung} accepted"),
                })?;
                entry.outcome = FitOutcome::Accepted;
                log.push(entry);
                return Ok(fits);
            }
            // A relevant omitted power widens the window. The union fit
            // interpolates both grids, so it also explains noise in one
            // grid, or truncation, by omitted powers: a disagreement raises
            // the digits of the widened pair too, and when no widened pair
            // is affordable, the smaller radius with more digits follows.
            Ok(Assessment::Rejected {
                relevant,
                excess,
                pair_agrees,
                union,
            }) => {
                entry.outcome = FitOutcome::Rejected {
                    relevant,
                    excess_digits: excess,
                };
                let shrunk = excess.map(|excess| Plan {
                    shrink_decades: plan.shrink_decades + 1,
                    raise_digits: plan.raise_digits.saturating_add(raise_after(excess)),
                    ..plan
                });
                let mut next = Vec::with_capacity(4);
                if let Some(k) = relevant {
                    let widened = Plan { start: k, ..plan };
                    if let Some(excess) = excess {
                        next.push((
                            Plan {
                                raise_digits: plan.raise_digits.saturating_add(raise_after(excess)),
                                ..widened
                            },
                            None,
                        ));
                    }
                    next.push((widened, None));
                }
                // The union fit flagged the proven bound itself, the grids
                // agreed, and its truncation explains every omitted power it
                // estimated: the same window on more nodes, when a widened
                // pair is not affordable, before a smaller radius.
                if relevant == Some(leading)
                    && pair_agrees
                    && !union_retry
                    && let Some(observed) = union
                {
                    let spec = narrow_spec(options, strict, leading, last, &plan);
                    match NarrowPair::union_retry(
                        &spec,
                        &earlier,
                        &pair,
                        observed,
                        singularity_digits,
                    ) {
                        Ok(Some(retry)) => next.push((plan, Some(retry))),
                        Ok(None) | Err(Error::Limit(_) | Error::Numerical(_)) => {}
                        Err(error) => return Err(error),
                    }
                }
                next.extend(shrunk.map(|plan| (plan, None)));
                let reason = match (relevant, excess) {
                    (Some(k), Some(excess)) => format!(
                        "a relevant omitted power epsilon^{k} and a disagreement {:.1} digits beyond the tolerance",
                        excess.max(0.0)
                    ),
                    (Some(k), None) => format!("a relevant omitted power epsilon^{k}"),
                    (None, excess) => format!(
                        "a disagreement {:.1} digits beyond the tolerance",
                        excess.unwrap_or(0.0).max(0.0)
                    ),
                };
                (next, reason)
            }
            Err(error) => match retry_digits(&error, second_digits) {
                Some(digits) => {
                    floor_digits = digits?;
                    entry.outcome = FitOutcome::Failed(error.to_string());
                    (vec![(plan, None)], format!("{error}"))
                }
                None => return Err(error),
            },
        };
        log.push(entry);
        context.emit(Progress::Stage {
            name: format!("Narrow epsilon fit {rung} rejected after {reason}"),
        })?;
    }
    wide_fit(
        targets,
        leading,
        last,
        options,
        context,
        evaluate,
        workers,
        floor_digits,
        log,
    )
}

/// The grid of wide attempt `attempt` with its record entry (nodes, radius
/// and working digits): the digits of its profile, above `previous_digits`
/// and at least `retry`.
fn wide_grid(
    options: &FlowOptions,
    leading: i32,
    last: i32,
    attempt: usize,
    previous_digits: Option<u32>,
    retry: u32,
) -> Result<(FitGrid, (usize, Rational, u32))> {
    let profile = epsilon::EpsilonFitProfile::with_interpolation_margin(
        options.digits,
        options.guard_digits,
        leading,
        last,
        attempt,
        options.interpolation_margin_digits,
    )?;
    let digits = fit_attempt_digits(profile.working_digits, previous_digits)?.max(retry);
    let sized = (profile.samples.len(), profile.radius.clone(), digits);
    let grid = FitGrid::new(profile.samples, options, digits, GridSlot::Wide(attempt))?;
    Ok((grid, sized))
}

/// The pair `plan` asks for, sized for the `strict` digits it is compared at.
fn narrow_spec(options: &FlowOptions, strict: u32, leading: i32, last: i32, plan: &Plan) -> NarrowSpec {
    NarrowSpec {
        digits: strict,
        guard_digits: options.guard_digits,
        loss_digits: options.interpolation_margin_digits,
        bound: leading,
        window_start: plan.start,
        last,
        shrink_decades: plan.shrink_decades,
        raise_digits: plan.raise_digits,
    }
}

/// Working digits of the two grids of `pair`: never below `floor_digits`,
/// the second always above the first.
fn pair_digits(pair: &NarrowPair, floor_digits: u32) -> Result<(u32, u32)> {
    let first = pair.grids[0].working_digits.max(floor_digits);
    let second = pair.grids[1].working_digits.max(
        first
            .checked_add(1)
            .ok_or_else(|| Error::Limit("epsilon fit precision overflow".into()))?,
    );
    Ok((first, second))
}

/// The two grids of narrow pair `rung`.
fn pair_grids(
    pair: &NarrowPair,
    options: &FlowOptions,
    first_digits: u32,
    second_digits: u32,
    rung: usize,
) -> Result<[FitGrid; 2]> {
    Ok([
        FitGrid::new(
            pair.grids[0].samples.clone(),
            options,
            first_digits,
            GridSlot::Narrow(2 * rung),
        )?,
        FitGrid::new(
            pair.grids[1].samples.clone(),
            options,
            second_digits,
            GridSlot::Narrow(2 * rung + 1),
        )?,
    ])
}

/// Nodes, radius and working digits of each grid of a narrow pair.
fn pair_record(pair: &NarrowPair, grids: &[FitGrid; 2]) -> Vec<(usize, Rational, u32)> {
    grids
        .iter()
        .zip(&pair.grids)
        .map(|(grid, sized)| {
            let digits = grid.options.digits + grid.options.guard_digits;
            (grid.samples.len(), sized.radius.clone(), digits)
        })
        .collect()
}

/// The first batch of grids that an epsilon fit from the proven pole bound
/// `pole_bound` to `last` evaluates, by the design, digits and margins of
/// `options`: the first narrow pair, or the first wide grid when the design
/// is wide or no first pair can be built. The fit builds its first batch
/// with the same code, so this is what its record will list first.
///
/// The samples of a batch are evaluated at once, so
/// [`FitBatch::samples`] is the number of sample workers the fit can keep
/// busy: 16 for a four-loop `narrow:2` fit to `epsilon^0` at 20 digits, 20
/// at five loops. A fit whose first batch is refused evaluates later
/// batches, which can be larger. The bound of a graph is `-2` per loop,
/// deepened by epsilon poles of its projection weights.
pub fn first_fit_batch(pole_bound: i32, last: i32, options: &FlowOptions) -> Result<FitBatch> {
    options.validate()?;
    if last < pole_bound {
        return Err(Error::InvalidInput(
            "last epsilon power precedes leading pole bound".into(),
        ));
    }
    if let EpsilonFitDesign::Narrow { pole_depth } = options.epsilon_fit {
        let strict = acceptance_digits(options.digits)?;
        let plan = Plan {
            start: first_window_start(pole_bound, last, pole_depth)?,
            shrink_decades: 0,
            raise_digits: 0,
        };
        let spec = narrow_spec(options, strict, pole_bound, last, &plan);
        match NarrowPair::new(&spec, &HashSet::new()) {
            // The fit then skips to the wide design.
            Err(Error::Limit(_) | Error::Numerical(_)) => {}
            pair => {
                let pair = pair?;
                let (first_digits, second_digits) = pair_digits(&pair, 0)?;
                let grids = pair_grids(&pair, options, first_digits, second_digits, 0)?;
                return Ok(FitBatch {
                    stage: FitStage::Narrow {
                        rung: 0,
                        window: pair.window,
                        union_retry: false,
                    },
                    grids: pair_record(&pair, &grids),
                });
            }
        }
    }
    let (_, sized) = wide_grid(options, pole_bound, last, 0, None, 0)?;
    Ok(FitBatch {
        stage: FitStage::Wide { attempt: 0 },
        grids: vec![sized],
    })
}

/// The first window of `narrow:pole_depth`: `epsilon^-pole_depth..epsilon^last`,
/// never below the proven bound `leading`, and at least two powers, so
/// every omitted power leaks into a fitted one.
pub(crate) fn first_window_start(leading: i32, last: i32, pole_depth: u32) -> Result<i32> {
    let depth = -i32::try_from(pole_depth)
        .map_err(|_| Error::InvalidInput("narrow epsilon pole depth".into()))?;
    Ok(leading.max(depth.min(last - 1)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;

    fn options(digits: u32) -> FlowOptions {
        FlowOptions {
            digits,
            interpolation_margin_digits: 32,
            ..Default::default()
        }
    }

    /// A grid as the evaluator saw it: slot, node count, radius and digits.
    type Seen = (GridSlot, usize, Rational, u32);

    /// Fit `f(p, epsilon, slot)` from the pole bound `leading` to epsilon^0.
    fn fit(
        options: &FlowOptions,
        leading: i32,
        f: impl Fn(Precision, &ComplexFloat, GridSlot) -> Result<ComplexFloat>,
    ) -> (Result<Vec<LaurentExpansion>>, Vec<Seen>) {
        let seen = Mutex::new(Vec::new());
        let fits = fit_sample_grids(
            1,
            leading,
            0,
            // The tests' bounds are those of -leading/2 loops.
            Some(leading.unsigned_abs() as usize / 2),
            options,
            &RunContext::default(),
            |grids, _| {
                // The whole batch is submitted before any grid fails.
                for grid in grids {
                    let radius = grid.samples.iter().map(Rational::abs).max().unwrap();
                    seen.lock().unwrap().push((
                        grid.slot,
                        grid.samples.len(),
                        radius,
                        grid.options.digits + grid.options.guard_digits,
                    ));
                }
                grids
                    .iter()
                    .map(|grid| {
                        let p = grid.precision()?;
                        grid.samples
                            .iter()
                            .map(|sample| Ok(vec![f(p, &p.rational(sample), grid.slot)?]))
                            .collect()
                    })
                    .collect()
            },
        );
        (fits, seen.into_inner().unwrap())
    }

    fn slots(seen: &[Seen]) -> Vec<GridSlot> {
        seen.iter().map(|grid| grid.0).collect()
    }

    /// `a / epsilon + b / (1 - 6 epsilon)`: a simple pole and coefficients
    /// growing like the four-loop vacuum graphs' (`|c_k| ~ 6^k`).
    fn production_like(p: Precision, epsilon: &ComplexFloat) -> ComplexFloat {
        let regular = p.div(&p.complex(-2, 5), &p.sub(&p.i(1), &p.scale(epsilon, 6, 1)));
        p.add(&p.div(&p.complex(3, -1), epsilon), &regular)
    }

    fn exact_zero(value: &ComplexFloat) -> bool {
        value.re.is_zero() && value.im.is_zero()
    }

    /// `|actual - expected| <= 10^-digits max(|expected|, 1)`, the solver's
    /// relative or near-zero absolute convention.
    fn correct(p: Precision, actual: &ComplexFloat, expected: &ComplexFloat, digits: u32) -> bool {
        let scale = p.norm(expected);
        let scale = if scale < p.real(1) { p.real(1) } else { scale };
        p.norm(&p.sub(actual, expected)) <= p.tolerance(digits) * scale
    }

    #[test]
    fn narrow_pairs_deliver_the_requested_digits_for_several_requests() -> Result<()> {
        for digits in [10, 20, 30, 40] {
            let options = options(digits);
            let (fits, seen) = fit(&options, -8, |p, epsilon, _| {
                Ok(production_like(p, epsilon))
            });
            let fit = &fits?[0];
            // One batch of two 8-node grids, nothing else.
            assert_eq!(slots(&seen), [GridSlot::Narrow(0), GridSlot::Narrow(1)]);
            assert!(seen.iter().all(|grid| grid.1 == 8));
            assert!(seen[1].2 < seen[0].2 && seen[1].3 > seen[0].3);
            assert_eq!(fit.fit_window, Some((-2, 0)));
            assert_eq!(fit.verified_digits, Some(digits));
            assert_eq!(fit.refinements, 1);
            let p = Precision::decimal(2 * digits + 40)?;
            assert!(correct(
                p,
                &fit.coefficients[&-1],
                &p.complex(3, -1),
                digits
            ));
            assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), digits));
            assert!(correct(p, &fit.coefficients[&-2], &p.zero(), digits));
            for k in -8..=-3 {
                assert!(exact_zero(&fit.coefficients[&k]));
            }
            let tolerance = p.tolerance(digits);
            for (k, error) in &fit.comparison_errors {
                let scale = p.norm(&fit.coefficients[k]);
                let scale = if scale < p.real(1) { p.real(1) } else { scale };
                assert!(
                    *error <= tolerance.clone() * scale,
                    "{digits} digits, epsilon^{k}"
                );
            }
            // An omitted power records a bound, never zero.
            assert!(fit.comparison_errors[&-3] > p.real(0));
        }
        // The production designs, sized for 22 and 32 compared digits.
        let design = |digits| {
            let (_, seen) = fit(&options(digits), -8, |p, epsilon, _| {
                Ok(production_like(p, epsilon))
            });
            seen.iter()
                .map(|grid| (grid.2.clone(), grid.3))
                .collect::<Vec<_>>()
        };
        assert_eq!(
            design(20),
            [
                (Rational::from((1, 200000)), 71),
                (Rational::from((1, 1125000)), 73)
            ]
        );
        assert_eq!(
            design(30),
            [
                (Rational::from((1, 10000000)), 84),
                (Rational::from((1, 56250000)), 86)
            ]
        );
        Ok(())
    }

    #[test]
    fn the_record_names_the_request_and_every_batch() -> Result<()> {
        let (fits, _) = fit(&options(20), -8, |p, epsilon, _| {
            Ok(production_like(p, epsilon))
        });
        let record = fits?[0].epsilon_fit.clone().unwrap();
        assert_eq!(record.requested, EpsilonFitDesign::Narrow { pole_depth: 2 });
        assert_eq!(record.pole_bound, -8);
        assert_eq!(record.requested_window, Some((-2, 0)));
        assert_eq!(
            record.attempts,
            [FitAttempt {
                stage: FitStage::Narrow {
                    rung: 0,
                    window: (-2, 0),
                    union_retry: false,
                },
                grids: vec![
                    (8, Rational::from((1, 200000)), 71),
                    (8, Rational::from((1, 1125000)), 73)
                ],
                outcome: FitOutcome::Accepted,
            }]
        );
        assert_eq!(record.accepted_by(), Some("narrow"));
        // Two rejected pairs, then the wide design's two attempts.
        let narrow = (0..4).map(GridSlot::Narrow).collect::<Vec<_>>();
        let (fits, _) = fit(&options(20), -8, |p, epsilon, slot| {
            Ok(noisy(p, epsilon, slot, &narrow, 22))
        });
        let record = fits?[0].epsilon_fit.clone().unwrap();
        let outcomes = record
            .attempts
            .iter()
            .map(|attempt| (attempt.stage.clone(), attempt.outcome.clone()))
            .collect::<Vec<_>>();
        assert_eq!(outcomes.len(), 4, "{outcomes:?}");
        assert!(matches!(
            outcomes[0],
            (
                FitStage::Narrow { rung: 0, .. },
                FitOutcome::Rejected {
                    excess_digits: Some(_),
                    ..
                }
            )
        ));
        assert!(matches!(
            outcomes[1],
            (
                FitStage::Narrow { rung: 1, .. },
                FitOutcome::Rejected { .. }
            )
        ));
        assert_eq!(
            outcomes[2..],
            [
                (FitStage::Wide { attempt: 0 }, FitOutcome::Unconfirmed),
                (FitStage::Wide { attempt: 1 }, FitOutcome::Accepted)
            ]
        );
        assert_eq!(record.accepted_by(), Some("wide"));
        let json = record.to_json();
        assert_eq!(json["accepted_by"], "wide");
        assert_eq!(json["attempts"][0]["outcome"], "rejected");
        assert_eq!(json["attempts"][3]["design"], "wide");
        assert_eq!(json["attempts"][3]["nodes"], serde_json::json!([16]));
        // A batch that failed records its error; the next starts higher.
        let minimum = Precision::decimal(150)?.bits;
        let (fits, _) = fit(&options(20), -8, |p, epsilon, _| {
            if p.bits < minimum {
                return Err(Error::InsufficientPrecision {
                    minimum_bits: minimum,
                    context: "test boundary".into(),
                });
            }
            Ok(production_like(p, epsilon))
        });
        let record = fits?[0].epsilon_fit.clone().unwrap();
        assert!(matches!(record.attempts[0].outcome, FitOutcome::Failed(_)));
        assert_eq!(record.attempts[1].outcome, FitOutcome::Accepted);
        Ok(())
    }

    #[test]
    fn a_requested_depth_beyond_the_bound_fits_every_power() -> Result<()> {
        let options = FlowOptions {
            epsilon_fit: EpsilonFitDesign::Narrow { pole_depth: 64 },
            ..options(20)
        };
        let (fits, seen) = fit(&options, -8, |p, epsilon, _| {
            Ok(production_like(p, epsilon))
        });
        let fit = &fits?[0];
        assert_eq!(slots(&seen), [GridSlot::Narrow(0), GridSlot::Narrow(1)]);
        assert_eq!(fit.fit_window, Some((-8, 0)));
        let record = fit.epsilon_fit.as_ref().unwrap();
        assert_eq!(record.requested_window, Some((-8, 0)));
        let p = Precision::decimal(100)?;
        for k in -8..=0 {
            let expected = match k {
                -1 => p.complex(3, -1),
                0 => p.complex(-2, 5),
                _ => p.zero(),
            };
            assert!(correct(p, &fit.coefficients[&k], &expected, 20), "{k}");
        }
        Ok(())
    }

    #[test]
    fn a_deep_pole_bound_takes_the_nodes_its_union_fit_needs() -> Result<()> {
        // Thirteen powers from epsilon^-12 would leave a 16-node union fit
        // three spare nodes: its truncation alone would exceed the tolerance
        // and reject every first pair.
        let (fits, seen) = fit(&options(20), -12, |p, epsilon, _| {
            Ok(production_like(p, epsilon))
        });
        let fit = &fits?[0];
        assert_eq!(slots(&seen), [GridSlot::Narrow(0), GridSlot::Narrow(1)]);
        assert!(seen.iter().all(|grid| grid.1 == 10), "{seen:?}");
        assert_eq!(fit.fit_window, Some((-2, 0)));
        let p = Precision::decimal(100)?;
        assert!(correct(p, &fit.coefficients[&-1], &p.complex(3, -1), 20));
        assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), 20));
        assert!((-12..=-3).all(|k| exact_zero(&fit.coefficients[&k])));
        Ok(())
    }

    #[test]
    fn omitted_poles_within_one_unit_of_the_last_digit_are_not_accepted() -> Result<()> {
        let pair = NarrowPair::new(
            &NarrowSpec {
                digits: 20 + ACCEPTANCE_GUARD_DIGITS,
                guard_digits: 40,
                loss_digits: 32,
                bound: -8,
                window_start: -2,
                last: 0,
                shrink_decades: 0,
                raise_digits: 0,
            },
            &HashSet::new(),
        )?;
        // epsilon^-3, epsilon^-5 and epsilon^-7 each move the second grid's
        // epsilon^-1 by 0.24 of its 20-digit tolerance, all in the same
        // direction: 0.72 units of the last requested digit, which
        // agreement at exactly 20 digits would accept.
        let p0 = Precision::decimal(120)?;
        let share = p0.mul(
            &p0.rational(&Rational::from((24, 100))),
            &p0.powi(&p0.i(10), -20),
        );
        let moved = p0.mul(&share, &p0.complex(3, -1));
        let poles = [3, 5, 7].map(|depth: i32| {
            let gain = pair.leak_gain(1, -depth, -1);
            (depth, p0.div(&moved, &p0.rational(&gain)))
        });
        let (fits, seen) = fit(&options(20), -8, |p, epsilon, _| {
            let mut value = production_like(p, epsilon);
            for (depth, coefficient) in &poles {
                let pole = p.div(&p.round(coefficient), &p.powi(epsilon, i64::from(*depth)));
                value = p.add(&value, &pole);
            }
            Ok(value)
        });
        let fit = &fits?[0];
        // The first pair is rejected, and the result keeps the last
        // requested digit with a digit to spare.
        assert!(seen.len() > 2, "{seen:?}");
        let p = Precision::decimal(100)?;
        assert!(correct(p, &fit.coefficients[&-1], &p.complex(3, -1), 21));
        assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), 21));
        Ok(())
    }

    #[test]
    fn the_wide_design_stays_selectable() -> Result<()> {
        let options = FlowOptions {
            epsilon_fit: EpsilonFitDesign::Wide,
            ..options(20)
        };
        let (fits, seen) = fit(&options, -8, |p, epsilon, _| {
            Ok(production_like(p, epsilon))
        });
        let fit = &fits?[0];
        assert_eq!(slots(&seen), [GridSlot::Wide(0), GridSlot::Wide(1)]);
        assert_eq!(
            seen.iter().map(|grid| (grid.1, grid.3)).collect::<Vec<_>>(),
            [(16, 92), (16, 116)]
        );
        assert_eq!(fit.fit_window, None);
        let p = Precision::decimal(100)?;
        assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), 20));
        assert_eq!(fit.comparison_errors.len(), 9);
        Ok(())
    }

    #[test]
    fn a_genuinely_deep_pole_widens_the_window_to_it() -> Result<()> {
        let (fits, seen) = fit(&options(20), -8, |p, epsilon, _| {
            let deep = p.div(&p.complex(1, 1), &p.powi(epsilon, 4));
            Ok(p.add(&deep, &production_like(p, epsilon)))
        });
        let fit = &fits?[0];
        assert_eq!(
            slots(&seen),
            (0..4).map(GridSlot::Narrow).collect::<Vec<_>>()
        );
        // Five powers take twelve nodes, at the digits of their own sizing:
        // the pair raised by the disagreement would cost more than half the
        // wide design.
        assert_eq!(seen[2].1, 12);
        let unraised = NarrowPair::new(
            &NarrowSpec {
                digits: 20 + ACCEPTANCE_GUARD_DIGITS,
                guard_digits: options(20).guard_digits,
                loss_digits: 32,
                bound: -8,
                window_start: -4,
                last: 0,
                shrink_decades: 0,
                raise_digits: 0,
            },
            &HashSet::new(),
        )?;
        assert!(seen[2].3 < unraised.grids[0].working_digits + 8, "{seen:?}");
        assert_eq!(fit.fit_window, Some((-4, 0)));
        assert_eq!(fit.refinements, 3);
        let p = Precision::decimal(100)?;
        assert!(correct(p, &fit.coefficients[&-4], &p.complex(1, 1), 20));
        assert!(correct(p, &fit.coefficients[&-3], &p.zero(), 20));
        assert!(correct(p, &fit.coefficients[&-1], &p.complex(3, -1), 20));
        assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), 20));
        assert!((-8..=-5).all(|k| exact_zero(&fit.coefficients[&k])));
        Ok(())
    }

    #[test]
    fn tiny_omitted_poles_widen_when_relevant_and_are_bounded_when_harmless() -> Result<()> {
        // epsilon^-3 at 10^-30 of the simple pole moves epsilon^-1 by about
        // 10^-17 on the second grid: relevant. At 10^-40 it moves nothing
        // the requested digits can see.
        for (exponent, relevant) in [(30, true), (40, false)] {
            let p0 = Precision::decimal(120)?;
            let size = p0.powi(&p0.i(10), -exponent);
            let (fits, seen) = fit(&options(20), -8, |p, epsilon, _| {
                let tiny = p.div(&p.round(&size), &p.powi(epsilon, 3));
                Ok(p.add(&tiny, &production_like(p, epsilon)))
            });
            let fit = &fits?[0];
            let p = Precision::decimal(100)?;
            if relevant {
                assert_eq!(slots(&seen).len(), 4);
                assert_eq!(fit.fit_window, Some((-3, 0)));
                assert!(correct(p, &fit.coefficients[&-3], &size, 20));
            } else {
                assert_eq!(slots(&seen).len(), 2);
                assert_eq!(fit.fit_window, Some((-2, 0)));
                assert!(exact_zero(&fit.coefficients[&-3]));
                // The reported zero lies within its recorded bound.
                assert!(p.norm(&size) <= fit.comparison_errors[&-3]);
                assert!(fit.comparison_errors[&-3] <= p.tolerance(20));
            }
            assert!(correct(p, &fit.coefficients[&-1], &p.complex(3, -1), 20));
            assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), 20));
        }
        Ok(())
    }

    #[test]
    fn omitted_poles_that_cancel_between_the_grids_are_caught_by_the_union_fit() -> Result<()> {
        let pair = NarrowPair::new(
            &NarrowSpec {
                digits: 20 + ACCEPTANCE_GUARD_DIGITS,
                guard_digits: 40,
                loss_digits: 32,
                bound: -8,
                window_start: -2,
                last: 0,
                shrink_decades: 0,
                raise_digits: 0,
            },
            &HashSet::new(),
        )?;
        // Both poles leak only into epsilon^-1. With this ratio their
        // two-grid differences cancel exactly, while the second grid's
        // epsilon^-1 is off by about 10^-12.
        let difference = |k| pair.leak_gain(0, k, -1) - pair.leak_gain(1, k, -1);
        let ratio = -difference(-3) / difference(-5);
        let p0 = Precision::decimal(120)?;
        let third = p0.powi(&p0.i(10), -25);
        let fifth = p0.mul(&third, &p0.rational(&ratio));
        let (fits, seen) = fit(&options(20), -8, |p, epsilon, _| {
            let poles = p.add(
                &p.div(&p.round(&third), &p.powi(epsilon, 3)),
                &p.div(&p.round(&fifth), &p.powi(epsilon, 5)),
            );
            Ok(p.add(&poles, &production_like(p, epsilon)))
        });
        let fit = &fits?[0];
        // The first pair is rejected. Fourteen nodes per grid for the six
        // powers from epsilon^-5 cost more than half the wide design, and
        // the smaller radius on eight nodes sees the poles again.
        assert_eq!(
            slots(&seen),
            [
                GridSlot::Narrow(0),
                GridSlot::Narrow(1),
                GridSlot::Narrow(2),
                GridSlot::Narrow(3),
                GridSlot::Wide(0),
                GridSlot::Wide(1)
            ],
            "{seen:?}"
        );
        assert_eq!(seen[2].1, 8);
        assert_eq!(fit.fit_window, None);
        let p = Precision::decimal(100)?;
        assert!(correct(p, &fit.coefficients[&-5], &fifth, 20));
        assert!(correct(p, &fit.coefficients[&-3], &third, 20));
        assert!(correct(p, &fit.coefficients[&-1], &p.complex(3, -1), 20));
        assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), 20));
        Ok(())
    }

    /// `f` with a relative error `10^-exponent` of alternating sign on
    /// the grids of `noisy` slots.
    fn noisy(
        p: Precision,
        epsilon: &ComplexFloat,
        slot: GridSlot,
        noisy: &[GridSlot],
        exponent: i64,
    ) -> ComplexFloat {
        let value = production_like(p, epsilon);
        if !noisy.contains(&slot) {
            return value;
        }
        let sign = if epsilon.re.is_sign_negative() { -1 } else { 1 };
        let error = p.scale(&p.powi(&p.i(10), -exponent), sign, 1);
        p.mul(&value, &p.add(&p.i(1), &error))
    }

    /// `production_like` plus `1 / (1 - denominator epsilon)`: a regulator
    /// singularity at `1 / denominator`.
    fn near_singularity(p: Precision, epsilon: &ComplexFloat, denominator: i64) -> ComplexFloat {
        let near = p.div(&p.i(1), &p.sub(&p.i(1), &p.scale(epsilon, denominator, 1)));
        p.add(&near, &production_like(p, epsilon))
    }

    /// The second pair: a ten times smaller radius, at least eight more
    /// digits and the first window.
    fn assert_shrunk_and_raised(seen: &[Seen]) {
        assert_eq!(
            slots(seen),
            (0..4).map(GridSlot::Narrow).collect::<Vec<_>>(),
            "{seen:?}"
        );
        assert_eq!(seen[2].2, &seen[0].2 / &Rational::from(10), "{seen:?}");
        assert!(seen[2].3 >= seen[0].3 + 8 && seen[2].1 == 8, "{seen:?}");
    }

    #[test]
    fn truncation_shrinks_the_radius_and_raises_the_digits_once() -> Result<()> {
        // A singularity at 1/300, more than thirty times nearer than
        // assumed: the first pair's truncation exceeds the tolerance and
        // the second pair is ten times smaller.
        let (fits, seen) = fit(&options(20), -8, |p, epsilon, _| {
            Ok(near_singularity(p, epsilon, 300))
        });
        let fit = &fits?[0];
        assert_shrunk_and_raised(&seen);
        assert_eq!(fit.fit_window, Some((-2, 0)));
        let p = Precision::decimal(100)?;
        assert!(correct(p, &fit.coefficients[&-1], &p.complex(3, -1), 20));
        assert!(correct(p, &fit.coefficients[&0], &p.complex(-1, 5), 20));
        Ok(())
    }

    #[test]
    fn noise_in_one_grid_shrinks_the_radius_and_raises_the_digits_once() -> Result<()> {
        // The union fit explains the noisy grid by omitted powers down to
        // the bound. Such a widened pair costs more than half the wide
        // design, so the smaller radius with more digits follows.
        let (fits, seen) = fit(&options(20), -8, |p, epsilon, slot| {
            Ok(noisy(p, epsilon, slot, &[GridSlot::Narrow(0)], 22))
        });
        let fit = &fits?[0];
        assert_shrunk_and_raised(&seen);
        assert_eq!(fit.fit_window, Some((-2, 0)));
        let p = Precision::decimal(100)?;
        assert!(correct(p, &fit.coefficients[&-1], &p.complex(3, -1), 20));
        assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), 20));
        Ok(())
    }

    #[test]
    fn persistent_disagreement_falls_back_to_the_wide_design() -> Result<()> {
        let narrow = (0..4).map(GridSlot::Narrow).collect::<Vec<_>>();
        let (fits, seen) = fit(&options(20), -8, |p, epsilon, slot| {
            Ok(noisy(p, epsilon, slot, &narrow, 22))
        });
        let fit = &fits?[0];
        assert_eq!(
            slots(&seen),
            [narrow, vec![GridSlot::Wide(0), GridSlot::Wide(1)]].concat(),
            "{seen:?}"
        );
        assert_eq!(fit.fit_window, None);
        let p = Precision::decimal(100)?;
        assert!(correct(p, &fit.coefficients[&-1], &p.complex(3, -1), 20));
        assert!(correct(p, &fit.coefficients[&0], &p.complex(-2, 5), 20));
        assert!(correct(p, &fit.coefficients[&-8], &p.zero(), 20));
        Ok(())
    }

    #[test]
    fn evaluation_failures_raise_the_next_pair() -> Result<()> {
        let minimum = Precision::decimal(150)?.bits;
        let (fits, seen) = fit(&options(20), -8, |p, epsilon, _| {
            if p.bits < minimum {
                return Err(Error::InsufficientPrecision {
                    minimum_bits: minimum,
                    context: "test boundary".into(),
                });
            }
            Ok(production_like(p, epsilon))
        });
        assert_eq!(
            slots(&seen),
            (0..4).map(GridSlot::Narrow).collect::<Vec<_>>()
        );
        assert!(seen[2].3 >= 150 && seen[3].3 > seen[2].3);
        assert_eq!(fits?[0].refinements, 3);
        // Errors that more digits cannot cure end the fit.
        let (outcome, seen) = fit(&options(20), -8, |_, _, _| {
            Err(Error::Unsupported("branch".into()))
        });
        assert!(matches!(outcome, Err(Error::Unsupported(_))));
        assert_eq!(slots(&seen), [GridSlot::Narrow(0), GridSlot::Narrow(1)]);
        Ok(())
    }

    /// `a / epsilon^2 + b / (1 - R epsilon)^3`: a double pole and a triple
    /// regulator singularity at `1 / R`, coefficients `b R^k (k+1)(k+2)/2`.
    /// The nearest singularity of an `L`-loop vacuum graph in
    /// `d = 3 - 2 epsilon` is the Gamma pole `1 / (2 L')`, `L'` the largest
    /// odd loop count of a subgraph: 1/6 at four loops, 1/10 at five and six
    /// (five-loop D2947 measures 0.100 from its coefficients up to
    /// epsilon^6), 1/14 at seven and eight.
    fn triple_singularity(p: Precision, epsilon: &ComplexFloat, denominator: i64) -> ComplexFloat {
        let base = p.sub(&p.i(1), &p.scale(epsilon, denominator, 1));
        let regular = p.div(&p.complex(-2, 5), &p.mul(&base, &p.mul(&base, &base)));
        p.add(
            &p.div(&p.complex(3, -1), &p.mul(epsilon, epsilon)),
            &regular,
        )
    }

    /// The coefficient of `epsilon^k` of [`triple_singularity`].
    fn triple_coefficient(p: Precision, denominator: i64, k: i32) -> ComplexFloat {
        let mut expected = if k >= 0 {
            let growth = p.mul(&p.complex(-2, 5), &p.powi(&p.i(denominator), i64::from(k)));
            p.scale(&growth, i64::from((k + 1) * (k + 2)), 2)
        } else {
            p.zero()
        };
        if k == -2 {
            expected = p.add(&expected, &p.complex(3, -1));
        }
        expected
    }

    #[test]
    fn deeper_pole_bounds_keep_their_values_and_retry_the_union_from_six_loops() -> Result<()> {
        let p = Precision::decimal(100)?;
        // Loops, nearest singularity (that of d = 3 - 2 epsilon) and the nodes
        // per grid of the union retry at 20 digits.
        let cases = [
            (4, 6, None),
            (5, 10, None),
            (6, 10, Some(12)),
            (7, 14, Some(14)),
            (8, 14, Some(18)),
        ];
        for (loops, denominator, retry) in cases {
            let leading = -2 * loops;
            let options = FlowOptions {
                dimension: 3,
                ..options(20)
            };
            let (outcome, seen) = fit(&options, leading, |p, epsilon, _| {
                Ok(triple_singularity(p, epsilon, denominator))
            });
            let fit = &outcome?[0];
            for k in leading..=0 {
                assert!(
                    correct(
                        p,
                        &fit.coefficients[&k],
                        &triple_coefficient(p, denominator, k),
                        20
                    ),
                    "{loops} loops, epsilon^{k} after {:?}",
                    slots(&seen)
                );
            }
            let record = fit.epsilon_fit.as_ref().unwrap();
            assert_eq!(record.pole_bound, leading);
            assert_eq!(record.accepted_by(), Some("narrow"));
            let json = record.to_json();
            let Some(nodes) = retry else {
                // One pair, accepted at once: 8 nodes per grid at four
                // loops, 10 at five, whose singularity is the assumed 1/10.
                assert_eq!(slots(&seen), [GridSlot::Narrow(0), GridSlot::Narrow(1)]);
                assert_eq!(seen[0].1, if loops == 4 { 8 } else { 10 });
                assert!(json["attempts"][0].get("union_retry").is_none());
                continue;
            };
            // From bound -12 the union fit of the first pair cannot show its
            // deepest omitted powers harmless: its own truncation, times their
            // leak into the window on the second grid, exceeds a quarter
            // tolerance. The pair is rejected with the bound as its relevant
            // power, and the same window on more nodes, sized for the union
            // fit and the loop count's singularity, is accepted instead of
            // the wide design (docs/epsilon-reconstruction.md).
            assert_eq!(
                slots(&seen),
                (0..4).map(GridSlot::Narrow).collect::<Vec<_>>(),
                "{loops} loops"
            );
            assert_eq!(record.attempts.len(), 2);
            assert!(matches!(
                record.attempts[0].outcome,
                FitOutcome::Rejected { relevant: Some(k), .. } if k == leading
            ));
            assert_eq!(
                record.attempts[1].stage,
                FitStage::Narrow {
                    rung: 1,
                    window: (-2, 0),
                    union_retry: true
                }
            );
            assert_eq!(record.attempts[1].outcome, FitOutcome::Accepted);
            assert_eq!((seen[2].1, seen[3].1), (nodes, nodes), "{loops} loops");
            assert_eq!(fit.samples, 2 * nodes);
            assert_eq!(fit.fit_window, Some((-2, 0)));
            // Only the retry carries the key.
            assert!(json["attempts"][0].get("union_retry").is_none());
            assert_eq!(json["attempts"][1]["union_retry"], true);
            assert_eq!(
                json["attempts"][1]["nodes"],
                serde_json::json!([nodes, nodes])
            );
        }
        Ok(())
    }

    /// A genuine pole at the proven bound is not a union fit's truncation: a
    /// large one is never retried, a small one may be, and both are fitted
    /// by the wide design with every window coefficient correct.
    #[test]
    fn a_genuine_pole_at_the_bound_is_never_retried_away() -> Result<()> {
        let p = Precision::decimal(100)?;
        let options = FlowOptions {
            dimension: 3,
            ..options(20)
        };
        for exponent in [0, -30] {
            let pole = |p: Precision| p.mul(&p.complex(1, 2), &p.powi(&p.i(10), exponent));
            let (outcome, seen) = fit(&options, -12, |p, epsilon, _| {
                let deep = p.div(&pole(p), &p.powi(epsilon, 12));
                Ok(p.add(&triple_singularity(p, epsilon, 10), &deep))
            });
            let fit = &outcome?[0];
            for k in -12..=0 {
                let mut expected = triple_coefficient(p, 10, k);
                if k == -12 {
                    expected = p.add(&expected, &pole(p));
                }
                // Window coefficients relative, the bound absolutely below 1.
                assert!(
                    correct(p, &fit.coefficients[&k], &expected, 20),
                    "10^{exponent}: epsilon^{k} after {:?}",
                    slots(&seen)
                );
            }
            let record = fit.epsilon_fit.as_ref().unwrap();
            assert_eq!(record.accepted_by(), Some("wide"), "10^{exponent}");
            let retried = record.attempts.iter().any(|attempt| {
                matches!(
                    attempt.stage,
                    FitStage::Narrow {
                        union_retry: true,
                        ..
                    }
                )
            });
            // A pole above the zero tolerance is measured by the union fit
            // and never taken for its truncation.
            if exponent == 0 {
                assert!(!retried);
            }
        }
        Ok(())
    }

    /// The planned first batch is the batch every fit evaluates first and
    /// records first, for each design from four to eight loops; its sample
    /// count is what a driver gives the fit as sample workers. The union
    /// retry changes no first batch: those of three to eight loops at 20
    /// digits are pinned as they were before it.
    #[test]
    fn the_planned_first_batch_is_the_one_the_fit_evaluates() -> Result<()> {
        let designs = [
            EpsilonFitDesign::Narrow { pole_depth: 1 },
            EpsilonFitDesign::Narrow { pole_depth: 2 },
            EpsilonFitDesign::Narrow { pole_depth: 4 },
            EpsilonFitDesign::Wide,
        ];
        for loops in 4..=8 {
            for design in designs {
                let options = FlowOptions {
                    epsilon_fit: design,
                    dimension: 3,
                    ..options(20)
                };
                let leading = -2 * loops;
                let planned = first_fit_batch(leading, 0, &options)?;
                let (outcome, seen) = fit(&options, leading, |p, epsilon, _| {
                    Ok(production_like(p, epsilon))
                });
                let record = outcome?[0].epsilon_fit.clone().unwrap();
                let first = &record.attempts[0];
                assert_eq!(
                    (&first.stage, &first.grids),
                    (&planned.stage, &planned.grids),
                    "{loops} loops, {}",
                    design.as_str()
                );
                let evaluated = seen[..planned.grids.len()].iter().map(|grid| grid.1);
                assert_eq!(planned.samples(), evaluated.sum::<usize>());
                assert_eq!(
                    planned.to_json()["nodes"],
                    record.to_json()["attempts"][0]["nodes"]
                );
            }
        }
        // The first batches of three to eight loops at 20 digits and the
        // production margins, as d21dc39c planned them (nodes, radii, digits).
        let unchanged = [
            ("narrow:1", 3, [8, 8], ["1/10000", "1/56250"], [95, 97]),
            ("narrow:2", 3, [8, 8], ["1/200000", "1/1125000"], [103, 105]),
            ("narrow:4", 3, [12, 12], ["1/20000", "1/112500"], [111, 115]),
            ("narrow:1", 4, [8, 8], ["1/10000", "1/56250"], [95, 97]),
            ("narrow:2", 4, [8, 8], ["1/200000", "1/1125000"], [103, 105]),
            ("narrow:4", 4, [12, 12], ["1/20000", "1/112500"], [111, 115]),
            ("narrow:1", 5, [10, 10], ["1/5000", "1/28125"], [95, 97]),
            ("narrow:2", 5, [10, 10], ["1/20000", "1/112500"], [101, 103]),
            ("narrow:4", 5, [12, 12], ["1/20000", "1/112500"], [111, 115]),
            ("narrow:1", 6, [10, 10], ["1/5000", "1/28125"], [95, 97]),
            ("narrow:2", 6, [10, 10], ["1/20000", "1/112500"], [101, 103]),
            ("narrow:4", 6, [12, 12], ["1/20000", "1/112500"], [111, 115]),
            ("narrow:2", 7, [12, 12], ["1/5000", "1/28125"], [100, 102]),
            ("narrow:2", 8, [12, 12], ["1/5000", "1/28125"], [100, 102]),
        ];
        let wide = [
            (3, 16, "1/5000", 108),
            (4, 16, "1/20000", 124),
            (5, 20, "1/5000", 124),
            (6, 32, "1/100000", 144),
        ];
        let batch = |loops: i32, design: &str| -> Result<serde_json::Value> {
            let options = FlowOptions {
                epsilon_fit: design.parse()?,
                dimension: 3,
                ..FlowOptions::default()
            };
            Ok(first_fit_batch(-2 * loops, 0, &options)?.to_json())
        };
        for (design, loops, nodes, radii, digits) in unchanged {
            let planned = batch(loops, design)?;
            let expected = serde_json::json!({"nodes": nodes, "radii": radii, "digits": digits});
            for key in ["nodes", "radii", "digits"] {
                assert_eq!(
                    planned[key], expected[key],
                    "{loops} loops, {design}, {key}"
                );
            }
            assert!(planned.get("union_retry").is_none());
        }
        for (loops, nodes, radius, digits) in wide {
            let planned = batch(loops, "wide")?;
            let expected =
                serde_json::json!({"nodes": [nodes], "radii": [radius], "digits": [digits]});
            for key in ["nodes", "radii", "digits"] {
                assert_eq!(planned[key], expected[key], "{loops} loops, wide, {key}");
            }
        }
        // The batches a driver sizes its sample workers for at 20 digits:
        // 8+8 nodes at four loops, 10+10 at five and six, 12+12 for narrow:4
        // and at seven and eight loops.
        let at = |leading, design| {
            let options = FlowOptions {
                epsilon_fit: design,
                ..FlowOptions::default()
            };
            first_fit_batch(leading, 0, &options).map(|batch| batch.samples())
        };
        assert_eq!(at(-8, EpsilonFitDesign::default())?, 16);
        assert_eq!(at(-10, EpsilonFitDesign::default())?, 20);
        assert_eq!(at(-10, EpsilonFitDesign::Narrow { pole_depth: 4 })?, 24);
        assert_eq!(at(-10, EpsilonFitDesign::Wide)?, 20);
        assert_eq!(at(-12, EpsilonFitDesign::default())?, 20);
        assert_eq!(at(-14, EpsilonFitDesign::default())?, 24);
        assert_eq!(at(-16, EpsilonFitDesign::default())?, 24);
        assert!(first_fit_batch(0, -1, &options(20)).is_err());
        Ok(())
    }

    #[test]
    fn a_regulator_singularity_near_the_origin_is_never_accepted_wrongly() -> Result<()> {
        // Singularities at 1/2000 and 1/20000, far inside the assumed 1/10:
        // the narrow truncation estimate is wrong by orders of magnitude.
        for denominator in [2000, 20000] {
            let (outcome, seen) = fit(&options(20), -8, |p, epsilon, _| {
                let regular = p.div(&p.i(1), &p.sub(&p.i(1), &p.scale(epsilon, denominator, 1)));
                Ok(p.add(&p.div(&p.i(1), epsilon), &regular))
            });
            match outcome {
                Ok(fits) => {
                    let p = Precision::decimal(100)?;
                    for k in -8..=0 {
                        let expected = match k {
                            -1 => p.i(1),
                            0 => p.i(1),
                            _ => p.zero(),
                        };
                        assert!(
                            correct(p, &fits[0].coefficients[&k], &expected, 20),
                            "1/{denominator}: epsilon^{k} after {:?}",
                            slots(&seen)
                        );
                    }
                }
                Err(error) => assert!(matches!(error, Error::Accuracy(_)), "{error:?}"),
            }
            // No narrow pair accepted while its disk reached the singularity.
            assert!(seen.len() > 2, "1/{denominator}: {:?}", slots(&seen));
        }
        Ok(())
    }
}
