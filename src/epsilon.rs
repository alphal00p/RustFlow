//! Numerical Laurent reconstruction from exact, nonzero regulator samples.
use crate::{ComplexFloat as C, Error, Precision, Result};
use std::{collections::BTreeMap, sync::Arc};
use symbolica::domains::float::FloatField;
use symbolica::prelude::*;

mod narrow;
pub(crate) use narrow::NOISE_MARGIN as NARROW_NOISE_MARGIN;
pub use narrow::{NarrowGrid, NarrowPair, NarrowSpec, singularity_digits};

#[derive(Clone, Debug)]
pub struct LaurentExpansion {
    pub coefficients: BTreeMap<i32, C>,
    /// Set only after independent precision/sample refinement. Relative digits
    /// for resolved nonzero coefficients; absolute digits near numerical zero.
    pub verified_digits: Option<u32>,
    pub working_bits: u32,
    /// Nodes evaluated for the result: the accepted grid of the wide design,
    /// or both grids of a narrow pair, whose reported coefficients are the
    /// second grid's fit.
    pub samples: usize,
    /// Nodes of the checks: the previous wide attempt, or both grids of a
    /// narrow pair. There the first grid is the independent determination,
    /// and the union fit of both grids, which shares the second grid's
    /// nodes, tests every power from the proven bound.
    pub validation_samples: usize,
    pub refinements: usize,
    /// Absolute coefficient changes between the last independent fits.
    /// For a narrow fit (see [`Self::fit_window`]) a fitted power records the
    /// larger change against the first grid and against the union fit of both
    /// grids; an omitted power records the larger of its union estimate and
    /// the smallest single coefficient the two-grid comparison could miss.
    pub comparison_errors: BTreeMap<i32, Float>,
    /// Powers actually fitted by a narrow fit. Coefficients below the window
    /// are exact zeros bounded by their comparison errors. `None` when every
    /// power was fitted.
    pub fit_window: Option<(i32, i32)>,
    /// What the automatic fit was asked for and what it did; `None` for a
    /// plain [`fit_epsilon`].
    pub epsilon_fit: Option<EpsilonFitRecord>,
}

/// The receipt of an automatic Laurent fit: the requested grid design, the
/// proven pole bound, and every grid batch in order. It shows
/// whether the narrow window of the request was confirmed, widened to a
/// deeper pole, or replaced by the wide design. It changes no value.
#[derive(Clone, Debug, PartialEq)]
pub struct EpsilonFitRecord {
    /// The design requested in [`crate::FlowOptions::epsilon_fit`].
    pub requested: crate::EpsilonFitDesign,
    /// The proven lower bound of the Laurent series: `-2` per loop, deepened
    /// by the epsilon valuations of the projection weights. Every power from
    /// it to the last requested one is reported; none below it exists.
    pub pole_bound: i32,
    /// The window a narrow design fits first: `epsilon^-n..epsilon^last` for
    /// `narrow:n`, raised to the pole bound and to at least two powers.
    /// `None` for the wide design.
    pub requested_window: Option<(i32, i32)>,
    /// Every grid batch of the fit, in order.
    pub attempts: Vec<FitAttempt>,
    /// The memory budget its heavy phases shared and where it came from;
    /// `None` for a fit without sampled reduction, which has no governor.
    pub memory_budget: Option<crate::MemoryBudget>,
}

/// One grid batch of a fit.
#[derive(Clone, Debug, PartialEq)]
pub struct FitAttempt {
    pub stage: FitStage,
    /// Each grid fitted: node count, radius and working decimal digits.
    pub grids: Vec<(usize, Rational, u32)>,
    pub outcome: FitOutcome,
}

#[derive(Clone, Debug, PartialEq)]
pub enum FitStage {
    /// Pair `rung` of the narrow design fitting `window`. A wider window
    /// is always fitted on a fresh pair: refitting a pair's samples with
    /// more powers would need radii and digits it was not sized for
    /// (`docs/epsilon-reconstruction.md`). `union_retry` marks a pair that
    /// repeats the window of a pair whose union fit could not show the
    /// omitted powers harmless, with the nodes that union fit needs.
    Narrow {
        rung: usize,
        window: (i32, i32),
        union_retry: bool,
    },
    /// Attempt `attempt` of the wide design, fitting every power.
    Wide { attempt: usize },
}

/// The grids of one batch of an epsilon fit before it is evaluated: the
/// first batch is what `first_fit_batch` plans.
#[derive(Clone, Debug, PartialEq)]
pub struct FitBatch {
    pub stage: FitStage,
    /// Each grid: node count, radius and working decimal digits.
    pub grids: Vec<(usize, Rational, u32)>,
}

impl FitBatch {
    /// The samples the batch evaluates at once, and so the sample workers
    /// it can keep busy.
    pub fn samples(&self) -> usize {
        self.grids.iter().map(|grid| grid.0).sum()
    }

    /// The batch as an attempt of the record's JSON without its outcome.
    pub fn to_json(&self) -> serde_json::Value {
        batch_json(&self.stage, &self.grids)
    }
}

fn batch_json(stage: &FitStage, grids: &[(usize, Rational, u32)]) -> serde_json::Value {
    use serde_json::json;
    let mut entry = match *stage {
        FitStage::Narrow {
            rung,
            window,
            union_retry,
        } => {
            let mut entry = json!({
                "design": "narrow", "rung": rung, "window": [window.0, window.1],
            });
            // Only a retry carries the key, so other records keep their form.
            if union_retry {
                entry["union_retry"] = json!(true);
            }
            entry
        }
        FitStage::Wide { attempt } => json!({"design": "wide", "attempt": attempt}),
    };
    entry["nodes"] = json!(grids.iter().map(|g| g.0).collect::<Vec<_>>());
    entry["radii"] = json!(grids.iter().map(|g| g.1.to_string()).collect::<Vec<_>>());
    entry["digits"] = json!(grids.iter().map(|g| g.2).collect::<Vec<_>>());
    entry
}

#[derive(Clone, Debug, PartialEq)]
pub enum FitOutcome {
    /// The fit was accepted and is reported.
    Accepted,
    /// A narrow pair failed its checks: the deepest omitted power the union
    /// fit found relevant, and the largest `log10` of a window difference
    /// over its tolerance.
    Rejected {
        relevant: Option<i32>,
        excess_digits: Option<f64>,
    },
    /// A wide attempt that had no earlier attempt to agree with, or
    /// disagreed with it.
    Unconfirmed,
    /// The evaluation or fit failed with an error that more digits may cure;
    /// the next grid starts at the digits the error demands.
    Failed(String),
    /// A narrow pair that was not evaluated, and why.
    Skipped(String),
}

impl EpsilonFitRecord {
    /// Whether the narrow design or the wide design was accepted: the
    /// stage of the last accepted attempt.
    pub fn accepted_by(&self) -> Option<&'static str> {
        self.attempts
            .iter()
            .rev()
            .find(|attempt| attempt.outcome == FitOutcome::Accepted)
            .map(|attempt| match attempt.stage {
                FitStage::Narrow { .. } => "narrow",
                FitStage::Wide { .. } => "wide",
            })
    }

    /// The record as the `rustflow` CLI writes it under `epsilon_fit` and
    /// Python returns it from `LaurentExpansion.epsilon_fit`.
    pub fn to_json(&self) -> serde_json::Value {
        use serde_json::json;
        let attempts = self
            .attempts
            .iter()
            .map(|attempt| {
                let mut entry = batch_json(&attempt.stage, &attempt.grids);
                match &attempt.outcome {
                    FitOutcome::Accepted => entry["outcome"] = json!("accepted"),
                    FitOutcome::Rejected {
                        relevant,
                        excess_digits,
                    } => {
                        entry["outcome"] = json!("rejected");
                        entry["relevant_power"] = json!(relevant);
                        // Rounded up to a tenth: a receipt, not a value.
                        entry["excess_digits"] =
                            json!(excess_digits.map(|x| (x.max(0.0) * 10.0).ceil() / 10.0));
                    }
                    FitOutcome::Unconfirmed => entry["outcome"] = json!("unconfirmed"),
                    FitOutcome::Failed(error) => {
                        entry["outcome"] = json!("failed");
                        entry["error"] = json!(error);
                    }
                    FitOutcome::Skipped(reason) => {
                        entry["outcome"] = json!("skipped");
                        entry["reason"] = json!(reason);
                    }
                }
                entry
            })
            .collect::<Vec<_>>();
        json!({
            "requested": self.requested.as_str(),
            "pole_bound": self.pole_bound,
            "requested_window": self.requested_window.map(|(a, b)| [a, b]),
            "accepted_by": self.accepted_by(),
            "attempts": attempts,
            "memory_budget": self.memory_budget.map(|budget| json!({
                "bytes": budget.bytes, "source": budget.source.as_str(),
            })),
        })
    }
}

/// Fit using all samples, returning powers `leading..=last`.
/// This operation alone does not certify accuracy; use independent refinements.
pub fn fit_epsilon(
    samples: &[Rational],
    values: &[C],
    leading: i32,
    last: i32,
    p: Precision,
) -> Result<LaurentExpansion> {
    if last < leading
        || samples.len() != values.len()
        || samples.len() < (last as i64 - leading as i64 + 1) as usize
    {
        return Err(Error::InvalidInput(
            "epsilon fit dimensions or power range".into(),
        ));
    }
    if samples.iter().any(|v| v.is_zero()) {
        return Err(Error::InvalidInput(
            "epsilon samples must be nonzero".into(),
        ));
    }
    let mut sorted = samples.to_vec();
    sorted.sort();
    sorted.dedup();
    if sorted.len() != samples.len() {
        return Err(Error::InvalidInput(
            "epsilon samples must be distinct".into(),
        ));
    }
    if values.iter().any(|v| !p.finite(v)) {
        return Err(Error::InvalidInput("nonfinite epsilon sample".into()));
    }
    if samples.len() > 10000 {
        return Err(Error::Limit(
            "epsilon reconstruction exceeds 10000 samples".into(),
        ));
    }
    // Normalize exact coordinates before converting to the numerical field.
    // Small regulator radii must not create a badly scaled interpolation basis.
    let radius = samples
        .iter()
        .map(|r| {
            if *r < Rational::zero() {
                -r.clone()
            } else {
                r.clone()
            }
        })
        .max()
        .unwrap();
    let coordinates = samples
        .iter()
        .map(|r| p.rational(&(r / &radius)))
        .collect::<Vec<_>>();
    if coordinates.iter().any(|value| !p.finite(value)) {
        return Err(Error::Numerical(
            "nonfinite normalized epsilon interpolation coordinate".into(),
        ));
    }
    if coordinates
        .iter()
        .collect::<std::collections::HashSet<_>>()
        .len()
        != samples.len()
    {
        return Err(Error::InsufficientPrecision {
            minimum_bits: p.bits.saturating_add(32),
            context: "epsilon interpolation coordinates round to the same value".into(),
        });
    }
    let numeric_radius = p.rational(&radius);
    if !p.finite(&numeric_radius) || numeric_radius == p.zero() {
        return Err(Error::Numerical(
            "epsilon interpolation radius exceeds the numerical backend range".into(),
        ));
    }
    let n = samples.len();
    // Symbolica owns Newton interpolation, polynomial arithmetic and its
    // precision-tracking complex field. No dense Vandermonde matrix is built.
    let field = FloatField::from_rep(p.zero());
    let prototype = MultivariatePolynomial::<_, u16>::new(
        &field,
        None,
        Arc::new(vec![
            symbol!("symbolica_amflow::epsilon_interpolation_coordinate").into(),
        ]),
    );
    let regular_values = samples
        .iter()
        .zip(values)
        .map(|(eps, value)| {
            prototype.constant(p.mul(value, &p.powi(&p.rational(eps), -i64::from(leading))))
        })
        .collect::<Vec<_>>();
    if regular_values
        .iter()
        .flat_map(|polynomial| polynomial.coefficients.iter())
        .any(|value| !p.finite(value))
    {
        return Err(Error::Numerical(
            "nonfinite pole-subtracted epsilon sample".into(),
        ));
    }
    let fitted = MultivariatePolynomial::newton_interpolation(&coordinates, &regular_values, 0);
    let mut coefficients = (leading..=last)
        .map(|k| (k, p.zero()))
        .collect::<BTreeMap<_, _>>();
    for term in &fitted {
        let offset = i32::from(term.exponents[0]);
        if i64::from(offset) <= i64::from(last) - i64::from(leading) {
            let coefficient = p.div(
                term.coefficient,
                &p.powi(&numeric_radius, i64::from(offset)),
            );
            if !p.finite(&coefficient) {
                return Err(Error::Numerical(
                    "nonfinite epsilon interpolation coefficient".into(),
                ));
            }
            coefficients.insert(leading + offset, coefficient);
        }
    }
    Ok(LaurentExpansion {
        coefficients,
        verified_digits: None,
        working_bits: p.bits,
        samples: n,
        validation_samples: 0,
        refinements: 0,
        comparison_errors: BTreeMap::new(),
        fit_window: None,
        epsilon_fit: None,
    })
}

pub fn epsilon_samples(count: usize, denominator: i64) -> Result<Vec<Rational>> {
    if count == 0 || count > 10000 || denominator <= 0 {
        return Err(Error::InvalidInput("epsilon sampling parameters".into()));
    }
    let total = denominator
        .checked_mul(count as i64)
        .ok_or_else(|| Error::InvalidInput("epsilon denominator overflow".into()))?;
    Ok((1..=count)
        .map(|i| Rational::from((i as i64, total)))
        .collect())
}

/// Balanced real nodes within an arbitrary exact positive regulator radius.
/// Both signs are
/// analytic regulator samples, not different physical i0 prescriptions. Avoid
/// zero and retain exact rational coordinates for reduction and independent fits.
pub fn symmetric_epsilon_samples(count: usize, radius: &Rational) -> Result<Vec<Rational>> {
    if count == 0 || count > 10000 || *radius <= Rational::zero() {
        return Err(Error::InvalidInput("epsilon sampling parameters".into()));
    }
    let half = count.div_ceil(2) as i64;
    Ok((0..count)
        .map(|index| {
            let magnitude = (index / 2 + 1) as i64;
            radius
                * &Rational::from((
                    if index % 2 == 0 {
                        magnitude
                    } else {
                        -magnitude
                    },
                    half,
                ))
        })
        .collect())
}

pub(crate) const DEFAULT_INTERPOLATION_MARGIN_DIGITS: u32 = 64;

pub(crate) fn validate_interpolation_margin(digits: u32) -> Result<()> {
    if digits < 32 {
        return Err(Error::InvalidInput(
            "interpolation_margin_digits must be at least 32".into(),
        ));
    }
    Ok(())
}

/// Largest digit request and Laurent width served by compact grids.
const COMPACT_MAX_DIGITS: u32 = 40;
const COMPACT_MAX_WIDTH: u64 = 12;
/// Minimum node count of a compact grid; even, so nodes stay balanced.
const COMPACT_MIN_NODES: u64 = 16;
/// Assumed nearest regulator singularity when sizing a compact radius, as
/// log10(1/R). Measured four-loop systems have R between 0.13 and 0.17;
/// five-loop D2947 has 0.1003, closer than this estimate, but at 20 digits
/// the rounded radius is the same 1/5000 either way and its wide fits were
/// accepted at their second attempt. Six loops exceed
/// [`COMPACT_MAX_WIDTH`] and use the legacy grids. Independent refinement,
/// not this estimate, certifies a fit.
const COMPACT_SINGULARITY_DIGITS: f64 = 0.8;
/// Truncation digits demanded beyond the requested accuracy.
const COMPACT_TRUNCATION_MARGIN: f64 = 4.0;
/// Radius ratio of the first refinement: it keeps the node count, and its
/// nodes `r m / 45` never meet the `r m / 8` nodes of the first grid.
const COMPACT_FIRST_REFINEMENT: (i64, i64) = (8, 45);
/// Radius ratio between later refinements, which add four nodes each.
const COMPACT_LATER_REFINEMENT: i64 = 10;
/// Contraction applied while a candidate grid meets an earlier grid.
const COMPACT_SEPARATION: (i64, i64) = (96, 97);
const COMPACT_SEPARATION_TRIES: usize = 64;

/// The smallest `{1, 2, 5} * 10^k` at or above `value >= 1`.
fn nice_ceiling(value: f64) -> i64 {
    let mut decade = 1_i64;
    loop {
        for step in [1, 2, 5] {
            if (decade * step) as f64 >= value {
                return decade * step;
            }
        }
        decade *= 10;
    }
}

/// The smallest `d` with `10^d >= 1/radius`, for `0 < radius <= 1`.
fn radius_decades(radius: &Rational) -> u64 {
    let mut scaled = radius.clone();
    let mut decades = 0;
    while scaled < Rational::one() {
        scaled = &scaled * &Rational::from(10);
        decades += 1;
    }
    decades
}

/// Node counts and radii of compact attempts `0..=refinement` for a
/// low-precision fit of `width` powers. Each grid holds balanced nodes
/// `+-r m / (n/2)`; no node repeats a node of an earlier attempt, so every
/// refinement is independent of all samples before it.
fn compact_grids(digits: u32, width: u64, refinement: usize) -> Result<Vec<Vec<Rational>>> {
    let base = (2 * width).saturating_sub(2).max(COMPACT_MIN_NODES);
    let exponent = (f64::from(digits) + COMPACT_TRUNCATION_MARGIN) / (base - width) as f64
        + COMPACT_SINGULARITY_DIGITS;
    // At most 44/7 + 0.8 decades for the compact digit and width bounds.
    let mut radius = Rational::from((1, nice_ceiling(10f64.powf(exponent))));
    let mut grids: Vec<Vec<Rational>> = Vec::with_capacity(refinement + 1);
    for attempt in 0..=refinement {
        let count = base + 4 * attempt.saturating_sub(1) as u64;
        if count > 10000 {
            return Err(Error::Limit(
                "epsilon reconstruction exceeds 10000 samples".into(),
            ));
        }
        match attempt {
            0 => {}
            1 => radius = &radius * &Rational::from(COMPACT_FIRST_REFINEMENT),
            _ => radius = &radius / &Rational::from(COMPACT_LATER_REFINEMENT),
        }
        let earlier = grids
            .iter()
            .flatten()
            .collect::<std::collections::HashSet<_>>();
        let samples = separated(count, &mut radius, &earlier)?;
        grids.push(samples);
    }
    Ok(grids)
}

/// Balanced nodes `+-r m / (count/2)` sharing no node with `earlier`,
/// contracting `radius` slightly while they would.
fn separated(
    count: u64,
    radius: &mut Rational,
    earlier: &std::collections::HashSet<&Rational>,
) -> Result<Vec<Rational>> {
    let mut tries = 0;
    loop {
        let samples = symmetric_epsilon_samples(count as usize, radius)?;
        if samples.iter().all(|sample| !earlier.contains(sample)) {
            return Ok(samples);
        }
        tries += 1;
        if tries > COMPACT_SEPARATION_TRIES {
            return Err(Error::Numerical(
                "epsilon grids could not be separated".into(),
            ));
        }
        *radius = &*radius * &Rational::from(COMPACT_SEPARATION);
    }
}

/// Grids of attempts `0..=refinement` above the compact bounds: `count`
/// nodes growing by four within `10^-d` radii shrinking tenfold, contracted
/// while a grid would repeat a node of an earlier attempt. Returns the last
/// grid and its radius.
fn legacy_grid(
    initial_count: u64,
    radius_digits: u64,
    refinement: usize,
) -> Result<(Vec<Rational>, Rational)> {
    let mut earlier = Vec::<Rational>::new();
    for attempt in 0..=refinement {
        let count = initial_count + 4 * attempt as u64;
        let mut radius =
            Rational::one() / Rational::from(Integer::from(10).pow(radius_digits + attempt as u64));
        let samples = separated(count, &mut radius, &earlier.iter().collect())?;
        if attempt == refinement {
            return Ok((samples, radius));
        }
        earlier.extend(samples);
    }
    unreachable!("attempt grids include the requested attempt")
}

/// A bounded-size proposal for independently refined numerical Laurent fits.
/// The radius balances omitted-order suppression against the guard precision
/// needed to extract the requested coefficients. It is not an accuracy claim.
///
/// Requests of at most 40 digits and 12 powers use compact grids: the first
/// two attempts take `max(2w - 2, 16)` nodes on disjoint radii, later ones
/// add four nodes and shrink the radius tenfold. Larger requests keep
/// `max(2w, 32)` nodes growing by four, at radii of `10^-d`.
#[derive(Clone, Debug)]
pub struct EpsilonFitProfile {
    pub samples: Vec<Rational>,
    pub radius: Rational,
    pub working_digits: u32,
}

impl EpsilonFitProfile {
    pub fn new(
        digits: u32,
        guard_digits: u32,
        leading: i32,
        last: i32,
        refinement: usize,
    ) -> Result<Self> {
        Self::with_interpolation_margin(
            digits,
            guard_digits,
            leading,
            last,
            refinement,
            DEFAULT_INTERPOLATION_MARGIN_DIGITS,
        )
    }

    /// Choose the additional decimal precision margin for Laurent interpolation.
    /// The margin must be at least 32. The sample count and radii are unchanged.
    pub fn with_interpolation_margin(
        digits: u32,
        guard_digits: u32,
        leading: i32,
        last: i32,
        refinement: usize,
        interpolation_margin_digits: u32,
    ) -> Result<Self> {
        validate_interpolation_margin(interpolation_margin_digits)?;
        if digits == 0 || last < leading || refinement > 16 {
            return Err(Error::InvalidInput("epsilon fit profile parameters".into()));
        }
        let width = (i64::from(last) - i64::from(leading) + 1) as u64;
        let margin = u64::from(interpolation_margin_digits);
        if digits <= COMPACT_MAX_DIGITS && width <= COMPACT_MAX_WIDTH {
            let samples = compact_grids(digits, width, refinement)?
                .pop()
                .expect("attempt grids include the requested attempt");
            let radius = samples
                .iter()
                .max()
                .expect("compact grids are nonempty")
                .clone();
            // Extracting epsilon^(w-1) beside epsilon^0 at radius r loses
            // about (w-1) log10(1/r) digits.
            let fit_guard =
                (width - 1) * radius_decades(&radius) + margin + (margin / 2) * refinement as u64;
            let working_digits = u64::from(digits) + fit_guard.max(u64::from(guard_digits));
            let working_digits = u32::try_from(working_digits)
                .map_err(|_| Error::Limit("epsilon fit precision overflow".into()))?;
            Precision::decimal(working_digits)?;
            return Ok(Self {
                samples,
                radius,
                working_digits,
            });
        }
        let initial_count = (2 * width).max(32);
        let count = initial_count + 4 * refinement as u64;
        if count > 10000 {
            return Err(Error::Limit(
                "epsilon reconstruction exceeds 10000 samples".into(),
            ));
        }
        let first_digits = (u64::from(digits) + 64)
            .div_ceil(initial_count - width)
            .max(3);
        let working = |radius_digits: u64| {
            let fit_guard = (width - 1) * radius_digits + margin + (margin / 2) * refinement as u64;
            let working_digits = u64::from(digits) + fit_guard.max(u64::from(guard_digits));
            let working_digits = u32::try_from(working_digits)
                .map_err(|_| Error::Limit("epsilon fit precision overflow".into()))?;
            Precision::decimal(working_digits)?;
            Ok::<_, Error>(working_digits)
        };
        // Validate the backend's representable bit count, allowing for one
        // more decade of separation, before constructing a potentially large
        // exact denominator.
        working(first_digits + refinement as u64 + 1)?;
        let (samples, radius) = legacy_grid(initial_count, first_digits, refinement)?;
        Ok(Self {
            working_digits: working(radius_decades(&radius))?,
            samples,
            radius,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arbitrary_rational_sampling_preserves_tiny_distinct_balanced_nodes() {
        let radius = Rational::one() / Rational::from(Integer::from(10).pow(1000));
        let samples = symmetric_epsilon_samples(32, &radius).unwrap();
        assert_eq!(samples.len(), 32);
        for pair in samples.chunks_exact(2) {
            assert_eq!(pair[0], -pair[1].clone());
            assert!(pair[0] > Rational::zero() && pair[0] <= radius);
        }
        assert_eq!(samples[30], radius);
        assert!(symmetric_epsilon_samples(0, &radius).is_err());
        assert!(symmetric_epsilon_samples(32, &Rational::zero()).is_err());
    }

    #[test]
    fn twenty_thousand_digit_profiles_keep_sample_count_bounded_and_refine_independently() {
        let first = EpsilonFitProfile::new(20000, 40, -1, 4, 0).unwrap();
        let next = EpsilonFitProfile::new(20000, 40, -1, 4, 1).unwrap();
        assert_eq!(first.samples.len(), 32);
        assert_eq!(next.samples.len(), 36);
        assert!(first.working_digits >= 23800);
        assert!(next.working_digits > first.working_digits);
        assert_eq!(first.radius, &next.radius * &Rational::from(10));
        assert!(
            first
                .samples
                .iter()
                .all(|sample| !next.samples.contains(sample))
        );
        assert!(EpsilonFitProfile::new(0, 40, -1, 4, 0).is_err());
        assert!(EpsilonFitProfile::new(20, 40, 1, 0, 0).is_err());
        assert!(EpsilonFitProfile::new(u32::MAX, 40, -1, 4, 0).is_err());
    }

    #[test]
    fn wide_legacy_grids_never_repeat_a_node_of_an_earlier_attempt() {
        // Twenty powers exceed the compact width. A tenfold radius with 22
        // instead of 20 half-nodes would repeat r/20 and 2r/20 as
        // (r/10) 11/22 and (r/10) 22/22.
        let mut seen = std::collections::HashSet::new();
        let mut radii = Vec::new();
        for attempt in 0..=2 {
            let profile = EpsilonFitProfile::new(20, 40, -10, 9, attempt).unwrap();
            assert_eq!(profile.samples.len(), 40 + 4 * attempt);
            for sample in &profile.samples {
                assert!(*sample != Rational::zero());
                assert!(sample.abs() <= profile.radius);
                assert!(
                    seen.insert(sample.clone()),
                    "attempt {attempt} repeats {sample}"
                );
            }
            // Precision covers the separated radius.
            assert!(u64::from(profile.working_digits) >= 20 + 19 * radius_decades(&profile.radius));
            radii.push(profile.radius);
        }
        assert_eq!(radii[0], Rational::from((1, 100000)));
        assert!(radii[1] < Rational::from((1, 1000000)));
        assert!(radii[2] < radii[1]);
    }

    #[test]
    fn compact_grids_keep_sixteen_nodes_and_refine_on_disjoint_radii() {
        // The four-loop production request: 20 digits, epsilon^-8..epsilon^0.
        let profile = |attempt| {
            EpsilonFitProfile::with_interpolation_margin(20, 40, -8, 0, attempt, 32).unwrap()
        };
        let geometry = (0..=3)
            .map(|attempt| {
                let profile = profile(attempt);
                (
                    profile.samples.len(),
                    profile.radius,
                    profile.working_digits,
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(
            geometry,
            [
                (16, Rational::from((1, 20000)), 92),
                (16, Rational::from((1, 112500)), 116),
                (20, Rational::from((1, 1125000)), 140),
                // A tenfold contraction would repeat a node; it is separated.
                (24, Rational::from((2, 22734375)), 164),
            ]
        );
        // Precision follows the radius alone: the margin and guard floors
        // never move nodes.
        let wide = EpsilonFitProfile::with_interpolation_margin(20, 96, -8, 0, 1, 64).unwrap();
        assert_eq!(wide.samples, profile(1).samples);
        assert_eq!(wide.working_digits, 20 + 48 + 64 + 32);
        let guarded = EpsilonFitProfile::with_interpolation_margin(20, 150, -8, 0, 0, 32).unwrap();
        assert_eq!(guarded.working_digits, 170);
        // Small widths keep the minimum count; twelve powers take 22 nodes.
        assert_eq!(
            EpsilonFitProfile::new(20, 40, 0, 0, 0)
                .unwrap()
                .samples
                .len(),
            16
        );
        assert_eq!(
            EpsilonFitProfile::new(40, 40, -11, 0, 0)
                .unwrap()
                .samples
                .len(),
            22
        );
        // Above the compact bounds the bounded 32-node profile is unchanged.
        assert_eq!(
            EpsilonFitProfile::new(41, 40, -8, 0, 0)
                .unwrap()
                .samples
                .len(),
            32
        );
        assert_eq!(
            EpsilonFitProfile::new(20, 40, -12, 0, 0)
                .unwrap()
                .samples
                .len(),
            32
        );
    }

    #[test]
    fn compact_refinements_never_repeat_an_earlier_node() {
        for digits in [1, 8, 20, 33, 40] {
            for width in 1..=12 {
                let leading = 1 - width as i32;
                let grids = (0..=4)
                    .map(|attempt| {
                        let profile =
                            EpsilonFitProfile::new(digits, 40, leading, 0, attempt).unwrap();
                        assert_eq!(profile.samples.len() % 2, 0);
                        assert!(profile.samples.iter().all(|sample| !sample.is_zero()));
                        profile
                    })
                    .collect::<Vec<_>>();
                for (attempt, grid) in grids.iter().enumerate() {
                    let distinct = grid
                        .samples
                        .iter()
                        .collect::<std::collections::HashSet<_>>();
                    assert_eq!(distinct.len(), grid.samples.len());
                    for earlier in &grids[..attempt] {
                        assert!(
                            earlier
                                .samples
                                .iter()
                                .all(|sample| !distinct.contains(sample)),
                            "digits {digits}, width {width}, attempt {attempt}"
                        );
                    }
                    if attempt > 0 {
                        assert!(grid.working_digits > grids[attempt - 1].working_digits);
                    }
                }
            }
        }
        // A plain tenfold contraction would put the largest node of the
        // fourth grid on the smallest node of the third; it is separated.
        let third = EpsilonFitProfile::new(20, 40, -8, 0, 2).unwrap();
        let fourth = EpsilonFitProfile::new(20, 40, -8, 0, 3).unwrap();
        assert_eq!(
            &third.radius / &Rational::from(10),
            Rational::from((1, 11250000))
        );
        assert!(fourth.radius < &third.radius / &Rational::from(10));
        assert!(
            fourth
                .samples
                .iter()
                .all(|sample| !third.samples.contains(sample))
        );
    }

    #[test]
    fn narrower_interpolation_margin_changes_only_working_precision() {
        for (refinement, standard_digits, narrow_digits) in [(0, 124, 92), (1, 164, 116)] {
            let standard = EpsilonFitProfile::new(20, 40, -8, 0, refinement).unwrap();
            let narrow =
                EpsilonFitProfile::with_interpolation_margin(20, 40, -8, 0, refinement, 32)
                    .unwrap();
            assert_eq!(standard.radius, narrow.radius);
            assert_eq!(standard.samples, narrow.samples);
            assert_eq!(standard.working_digits, standard_digits);
            assert_eq!(narrow.working_digits, narrow_digits);
        }
        assert!(EpsilonFitProfile::with_interpolation_margin(20, 40, -8, 0, 0, 31).is_err());
        assert!(EpsilonFitProfile::with_interpolation_margin(20, 40, -8, 0, 0, u32::MAX).is_err());
        let guard_floor =
            EpsilonFitProfile::with_interpolation_margin(20, 96, -8, 0, 0, 32).unwrap();
        assert_eq!(guard_floor.working_digits, 116);
        // The high-digit profile follows the same margin rule.
        for (refinement, standard_digits, narrow_digits) in [(0, 172, 140), (1, 212, 164)] {
            let standard = EpsilonFitProfile::new(60, 40, -8, 0, refinement).unwrap();
            let narrow =
                EpsilonFitProfile::with_interpolation_margin(60, 40, -8, 0, refinement, 32)
                    .unwrap();
            assert_eq!(standard.samples, narrow.samples);
            assert_eq!(
                (standard.working_digits, narrow.working_digits),
                (standard_digits, narrow_digits)
            );
        }
    }

    #[test]
    fn native_newton_reconstructs_complex_laurent_coefficients_at_twenty_thousand_digits() {
        // A convergent nonpolynomial with known coefficients tests truncation,
        // cancellation, native interpolation and regulator rescaling together.
        // The 20,000-digit kernel test takes only a bounded 32/36 samples.
        for attempt in 0..=1 {
            let profile = EpsilonFitProfile::new(20000, 40, -1, 4, attempt).unwrap();
            let p = Precision::decimal(profile.working_digits).unwrap();
            let values = profile
                .samples
                .iter()
                .map(|eps| {
                    let e = p.rational(eps);
                    p.div(
                        &p.complex(3, 4),
                        &p.mul(&e, &p.sub(&p.i(1), &p.scale(&e, 2, 1))),
                    )
                })
                .collect::<Vec<_>>();
            let fitted = fit_epsilon(&profile.samples, &values, -1, 4, p).unwrap();
            assert_eq!(fitted.verified_digits, None);
            for power in -1..=4 {
                let expected = p.scale(&p.complex(3, 4), 1 << (power + 1), 1);
                assert!(
                    p.close(&fitted.coefficients[&power], &expected, 20000),
                    "epsilon^{power}, refinement {attempt}"
                );
            }
        }
    }

    #[test]
    fn native_newton_preserves_sparse_coefficients_and_validates_nodes() {
        let p = Precision::decimal(100).unwrap();
        let samples = symmetric_epsilon_samples(12, &Rational::from((1, 100))).unwrap();
        let values = samples
            .iter()
            .map(|eps| {
                let e = p.rational(eps);
                p.add(
                    &p.scale(&p.powi(&e, -2), 7, 3),
                    &p.scale(&p.powi(&e, 2), -5, 7),
                )
            })
            .collect::<Vec<_>>();
        let fitted = fit_epsilon(&samples, &values, -2, 2, p).unwrap();
        for power in -2..=2 {
            let expected = match power {
                -2 => p.scale(&p.i(1), 7, 3),
                2 => p.scale(&p.i(1), -5, 7),
                _ => p.zero(),
            };
            assert!(p.close(&fitted.coefficients[&power], &expected, 70));
        }
        assert!(fit_epsilon(&[Rational::zero()], &[p.i(1)], 0, 0, p).is_err());
        assert!(
            fit_epsilon(
                &[Rational::one(), Rational::one()],
                &[p.i(1), p.i(1)],
                0,
                0,
                p
            )
            .is_err()
        );
        let nearly_one =
            Rational::one() + Rational::one() / Rational::from(Integer::from(10).pow(1000));
        assert!(matches!(
            fit_epsilon(&[Rational::one(), nearly_one], &[p.i(1), p.i(1)], 0, 0, p),
            Err(Error::InsufficientPrecision { .. })
        ));
    }
}
