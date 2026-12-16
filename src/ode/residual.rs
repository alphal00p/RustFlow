//! Whole-disk differential-defect majorants for rational Taylor charts.
//!
//! All source polynomial degrees are retained: a high-degree sparse connection
//! must not disappear merely because the requested solution order is smaller.
//! Symbolica owns polynomial differentiation, shifting and multiplication.
//! Ordinary rational charts retain exact source coefficients and use native
//! directed ball arithmetic. Registered-root assembly currently retains its
//! separate MPFR estimate scope. Both bound local differential defects, not
//! accumulated global solution error.
use crate::fixed_series::FixedComplexRing;
use crate::ode::{NumericRational, PolynomialRow};
use crate::{ComplexFloat as C, Error, Precision, Result};
use std::sync::Arc;
use symbolica::poly::univariate::UnivariatePolynomial;
use symbolica::prelude::*;

pub(crate) enum OrdinaryResidualChart {
    Complete(RationalResidualChart),
    #[cfg(feature = "native")]
    Recurrence(Box<RecurrenceResidual>),
}

#[cfg(feature = "native")]
pub(crate) struct RecurrenceResidual {
    proof: std::cell::RefCell<Option<super::recurrence::Certificate>>,
    center: C,
    coefficients: Arc<Vec<Vec<C>>>,
    cancellation: crate::CancellationToken,
    guard_deferred: std::cell::Cell<bool>,
    /// Trials rejected by screening instead of the complete residual.
    screened: std::cell::Cell<usize>,
    complete: std::cell::OnceCell<super::integer_residual::AdaptiveResidual>,
}

/// Screened rejections per chart before an uncertified trial builds the
/// complete residual anyway.
#[cfg(feature = "native")]
pub(crate) const MAX_SCREENED_TRIALS: usize = 2;

#[cfg(feature = "native")]
fn mask_workspace_bytes(
    system: &super::CompiledSystem,
    chart: &RecurrenceResidual,
    wanted: &[usize],
) -> u128 {
    use super::recurrence::{MAX_BITS, MAX_CERTIFICATE_BYTES};
    let components = system.exact_source_rows.len() as u128;
    // The longest source polynomial of the system (at most the admitted
    // `MAX_SOURCE_LEN`, since the chart holds an admitted certificate).
    let source_len = system
        .exact_source_rows
        .iter()
        .flat_map(|row| {
            std::iter::once(row.denominator.len())
                .chain(row.entries.iter().map(|(_, a)| a.len()))
                .chain(row.denominator_factors.iter().map(|(a, _)| a.len()))
        })
        .max()
        .unwrap_or(1) as u128;
    let order = chart.coefficients.len() as u128;
    let widest = crate::series_limits::complex_bytes(Precision { bits: MAX_BITS });
    let working = crate::series_limits::complex_bytes(system.p);
    // The full coefficients are externally retained, and the dummy rows
    // still generate a derivative in every occupied column. Charge the full
    // coefficient scan and chart arrays along with row and factor copies.
    let coefficient_scan = order.saturating_mul(components).saturating_mul(widest);
    let chart_slots = (order + source_len + 2).saturating_mul(components);
    let chart_workspace = chart_slots.saturating_mul(12).saturating_mul(working);
    let placeholder_rows = components.saturating_mul(4).saturating_mul(widest);
    let copied_slots = wanted.iter().map(|&i| {
        let row = &system.exact_source_rows[i];
        row.denominator.len() as u128
            + row.entries.iter().map(|(_, a)| a.len() as u128 + 1).sum::<u128>()
            + row.denominator_factors.iter().map(|(a, _)| a.len() as u128 + 1).sum::<u128>()
    }).sum::<u128>();
    let copied_sources = copied_slots.saturating_mul(8).saturating_mul(widest);
    // The recurrence admission already prices the original proof, at most
    // `MAX_CERTIFICATE_BYTES`. Add the guard's retained lower-tail
    // coefficients and scalar metadata explicitly.
    let guard_values = components.saturating_mul(source_len + 4).saturating_mul(widest);
    (MAX_CERTIFICATE_BYTES as u128)
        .saturating_add(guard_values)
        .saturating_add(coefficient_scan)
        .saturating_add(chart_workspace)
        .saturating_add(placeholder_rows)
        .saturating_add(copied_sources)
}

#[cfg(feature = "native")]
fn certified_rejection(
    system: &super::CompiledSystem,
    chart: &RecurrenceResidual,
    step: &C,
    wanted: &[usize],
    bounds: &mut [Float],
    budgets: &[Float],
    witness: usize,
) -> Result<bool> {
    let n = system.exact_source_rows.len();
    let zero = system.p.real(0);
    if bounds.len() != n
        || budgets.len() != n
        || !matches!(wanted.len(), 1..=4)
        || wanted.iter().any(|&i| i >= n)
        || wanted.windows(2).any(|w| w[0] >= w[1])
        || wanted.last() != Some(&witness)
        || bounds.iter().any(|bound| !bound.is_finite() || *bound < zero)
        || budgets.iter().any(|budget| !budget.is_finite() || *budget <= zero)
        || mask_workspace_bytes(system, chart, wanted) > crate::series_limits::MAX_ESTIMATED_BYTES
    {
        return Ok(false);
    }
    let result = diagnostic_bounds(system, chart, step, wanted, bounds);
    chart.cancellation.check()?;
    if result.is_err() || bounds[witness] <= budgets[witness] {
        return Ok(false);
    }
    // Exact recomputation must identify the first genuine controller failure.
    // A conservative upper from an unrequested row cannot supply its message.
    Ok(bounds.iter().zip(budgets).position(|(a, budget)| a > budget)
        .is_some_and(|i| wanted.binary_search(&i).is_ok()))
}


#[cfg(feature = "native")]
fn diagnostic_bounds(
    system: &super::CompiledSystem,
    chart: &RecurrenceResidual,
    step: &C,
    wanted: &[usize],
    bounds: &mut [Float],
) -> Result<()> {
    use super::source::{ExactPolynomialRow, Gaussian};
    chart.cancellation.check()?;
    let placeholder = ExactPolynomialRow {
        denominator: vec![Gaussian::new(Rational::one(), Rational::zero())],
        denominator_factors: Vec::new(),
        entries: Vec::new(),
    };
    let mut rows = vec![placeholder; system.exact_source_rows.len()];
    let mut active = vec![false; rows.len()];
    for &i in wanted {
        rows[i] = system.exact_source_rows[i].clone();
        active[i] = true;
    }
    let (source, _) =
        placeholder_source(system.p, &rows, &active, &chart.center, &chart.coefficients, step)?;
    let recomputed = source.defect_bounds(system.p, step, None)?;
    chart.cancellation.check()?;
    if recomputed.len() != bounds.len() || recomputed.iter().any(|bound| {
        !bound.is_finite() || *bound < system.p.real(0)
    }) {
        return Err(Error::Numerical("invalid masked residual bounds".into()));
    }
    for &i in wanted {
        bounds[i] = recomputed[i].clone();
    }
    Ok(())
}

/// The exact-source residual for diagnostic rows, and whether the inactive
/// placeholder rows were masked.
///
/// A placeholder row's residual is the derivative of its stored solution over
/// the unit denominator. Its bound is discarded by the caller; it matters only
/// if building or bounding it fails. Within the certificate ranges of
/// `placeholder_rows_succeed` that is impossible, so the work is skipped
/// there and the full construction is kept everywhere else. The returned
/// values, bounds and errors of the active rows are unchanged either way.
#[cfg(feature = "native")]
pub(super) fn placeholder_source(
    p: crate::Precision,
    rows: &[super::source::ExactPolynomialRow],
    active: &[bool],
    center: &C,
    coefficients: &[Vec<C>],
    step: &C,
) -> Result<(super::source::ExactSourceResidual, bool)> {
    use super::source::ExactSourceResidual;
    Ok(if super::recurrence::placeholder_rows_succeed(step, coefficients) {
        (ExactSourceResidual::new_masked(p, rows, center, coefficients, active)?, true)
    } else {
        (ExactSourceResidual::new(p, rows, center, coefficients, 1)?, false)
    })
}

impl OrdinaryResidualChart {
    #[cfg(feature = "native")]
    pub(super) fn from_recurrence(
        proof: super::recurrence::Certificate,
        center: &C,
        coefficients: &Arc<Vec<Vec<C>>>,
        context: &crate::RunContext,
    ) -> Self {
        Self::Recurrence(Box::new(RecurrenceResidual {
            proof: std::cell::RefCell::new(Some(proof)),
            center: center.clone(),
            coefficients: Arc::clone(coefficients),
            cancellation: context.cancellation.clone(),
            guard_deferred: std::cell::Cell::new(false),
            screened: std::cell::Cell::new(0),
            complete: std::cell::OnceCell::new(),
        }))
    }

    /// The recurrence certificate's predicted step radius
    /// (`Certificate::predicted_radius`), while the chart still has one.
    pub(super) fn predicted_radius(
        &self,
        p: Precision,
        coefficients: &[Vec<C>],
        step: &C,
        tolerance: &Float,
    ) -> Option<Float> {
        match self {
            Self::Complete(_) => None,
            #[cfg(feature = "native")]
            Self::Recurrence(chart) => chart
                .proof
                .borrow()
                .as_ref()?
                .predicted_radius(p, coefficients, step, tolerance),
        }
    }

    /// Whole-disk defect bounds. With `screen`, a budgeted trial that the
    /// recurrence certificate and its guard can neither accept nor certify
    /// as rejected is rejected without building the complete residual, at
    /// most [`MAX_SCREENED_TRIALS`] times per chart; the caller then tries a
    /// smaller step against the same certificate. Every accepted trial still
    /// has a certified bound within its budget.
    pub(super) fn defect_bounds(
        &self,
        system: &super::CompiledSystem,
        step: &C,
        budget: Option<(&[C], &Float)>,
        screen: bool,
    ) -> Result<Vec<Float>> {
        let p = system.p;
        match self {
            Self::Complete(chart) => match budget {
                Some((values, tolerance)) => {
                    chart.defect_bounds_with_budget(p, step, values, tolerance)
                }
                None => chart.defect_bounds(p, step),
            },
            #[cfg(feature = "native")]
            Self::Recurrence(chart) => {
                chart.cancellation.check()?;
                if let Some(complete) = chart.complete.get() {
                    return complete.defect_bounds(p, step, budget);
                }

                if let Some((values, tolerance)) = budget {
                    let pending = chart.guard_deferred.get();
                    if !pending
                        && let Some(bounds) = chart.proof.borrow().as_ref()
                            .and_then(|proof| proof.certify(p, step, values, tolerance))
                    {
                        chart.cancellation.check()?;
                        return Ok(bounds);
                    }

                    let decision = chart.proof.borrow().as_ref().map(|proof| {
                        proof.guard_legacy_arithmetic(p, step, values, tolerance, &chart.cancellation)
                    });
                    chart.cancellation.check()?;
                    match decision {
                        Some(super::recurrence::GuardDecision::Accept(bounds)) if pending => {
                            return Ok(bounds);
                        }
                        Some(super::recurrence::GuardDecision::Reject {
                            mut bounds, diagnostic_rows, budgets, witness,
                        }) => {
                            if certified_rejection(
                                system, chart, step, &diagnostic_rows, &mut bounds, &budgets, witness,
                            )? {
                                chart.guard_deferred.set(true);
                                return Ok(bounds);
                            }
                        }
                        _ => {}
                    }
                    if screen
                        && chart.proof.borrow().is_some()
                        && chart.screened.get() < MAX_SCREENED_TRIALS
                    {
                        chart.screened.set(chart.screened.get() + 1);
                        return Err(Error::Accuracy(
                            "the chart's recurrence certificate does not certify the trial disk"
                                .into(),
                        ));
                    }
                }

                // This includes unbudgeted queries and any uncertain Ball
                // error, Integer admission, controller comparison or mask.
                drop(chart.proof.take());
                chart.guard_deferred.set(false);
                let complete = super::integer_residual::AdaptiveResidual::new(
                    p, &system.exact_source_rows, &chart.center, &chart.coefficients,
                    1, &chart.cancellation,
                )?;
                chart.complete.get_or_init(|| complete).defect_bounds(p, step, budget)
            }
        }
    }

    #[cfg(test)]
    pub(crate) fn selected_arithmetic(&self) -> Option<crate::ResidualArithmetic> {
        match self {
            Self::Complete(chart) => chart.selected_arithmetic(),
            #[cfg(feature = "native")]
            Self::Recurrence(_) => None,
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct RationalResidualChart {
    residuals: Vec<NumericRational>,
    exact_source: Option<super::integer_residual::AdaptiveResidual>,
}

impl RationalResidualChart {
    pub(crate) fn from_residuals(residuals: Vec<NumericRational>) -> Result<Self> {
        if residuals
            .iter()
            .any(|r| r.numerator.is_empty() || r.denominator.is_empty())
        {
            return Err(Error::InvalidInput("empty residual polynomial".into()));
        }
        Ok(Self {
            residuals,
            exact_source: None,
        })
    }
    pub(crate) fn new_with_options(
        p: Precision,
        rows: &[super::source::ExactPolynomialRow],
        center: &C,
        coefficients: &[Vec<C>],
        channels: usize,
        options: &crate::FlowOptions,
        context: &crate::RunContext,
    ) -> Result<Self> {
        let constructor = match options.residual_arithmetic {
            crate::ResidualArithmetic::Ball => super::integer_residual::AdaptiveResidual::ball,
            crate::ResidualArithmetic::AdaptiveInteger => {
                super::integer_residual::AdaptiveResidual::new
            }
        };
        Ok(Self {
            residuals: Vec::new(),
            exact_source: Some(constructor(
                p,
                rows,
                center,
                coefficients,
                channels,
                &context.cancellation,
            )?),
        })
    }

    #[cfg(test)]
    pub(crate) fn selected_arithmetic(&self) -> Option<crate::ResidualArithmetic> {
        self.exact_source.as_ref().map(|a| match a {
            super::integer_residual::AdaptiveResidual::Ball { .. } => {
                crate::ResidualArithmetic::Ball
            }
            super::integer_residual::AdaptiveResidual::Integer { .. } => {
                crate::ResidualArithmetic::AdaptiveInteger
            }
        })
    }

    pub(crate) fn defect_bounds_with_budget(
        &self,
        p: Precision,
        step: &C,
        values: &[C],
        tolerance: &Float,
    ) -> Result<Vec<Float>> {
        if let Some(source) = &self.exact_source {
            source.defect_bounds(p, step, Some((values, tolerance)))
        } else {
            self.defect_bounds(p, step)
        }
    }

    pub(crate) fn new(
        p: Precision,
        rows: &[PolynomialRow],
        center: &C,
        coefficients: &[Vec<C>],
        channels: usize,
    ) -> Result<Self> {
        let n = rows.len();
        let size = n
            .checked_mul(channels)
            .ok_or_else(|| Error::Limit("residual channel dimension overflow".into()))?;
        if n == 0
            || channels == 0
            || coefficients.is_empty()
            || coefficients.iter().any(|r| r.len() != size)
            || rows.iter().any(|r| {
                r.denominator.is_empty()
                    || r.entries.iter().any(|(j, a)| *j >= size || a.is_empty())
            })
        {
            return Err(Error::InvalidInput("residual polynomial dimensions".into()));
        }
        let ring = FixedComplexRing::new(p);
        let variable = Arc::new(PolyVariable::Temporary(0));
        let polynomial =
            |a: Vec<C>| UnivariatePolynomial::from_coefficients(&ring, a, variable.clone());
        let solutions = (0..size)
            .map(|i| polynomial(coefficients.iter().map(|r| r[i].clone()).collect()))
            .collect::<Vec<_>>();
        let mut residuals = vec![
            NumericRational {
                numerator: vec![p.zero()],
                denominator: vec![p.i(1)]
            };
            size
        ];
        for (i, row) in rows.iter().enumerate() {
            let denominator = polynomial(row.denominator.clone()).shift_var(center);
            let entries = row
                .entries
                .iter()
                .map(|(j, a)| (*j, polynomial(a.clone()).shift_var(center)))
                .collect::<Vec<_>>();
            for order in 0..channels {
                let index = order * n + i;
                let mut numerator = &denominator * &solutions[index].derivative();
                for (column, a) in &entries {
                    let shift = column / n;
                    if shift <= order {
                        let source = (order - shift) * n + column % n;
                        numerator = &numerator - &(a * &solutions[source]);
                    }
                }
                residuals[index] = NumericRational {
                    numerator: if numerator.is_zero() {
                        vec![p.zero()]
                    } else {
                        numerator.coefficients().to_vec()
                    },
                    denominator: if denominator.is_zero() {
                        vec![p.zero()]
                    } else {
                        denominator.coefficients().to_vec()
                    },
                };
            }
        }
        Ok(Self {
            residuals,
            exact_source: None,
        })
    }

    /// For every component, estimate |h| sup_{|z|<=|h|} |P'(z)-A(c+z)P(z)|.
    /// An inconclusive denominator lower bound requests a shorter step; it
    /// must never be converted into acceptance or a zero bound.
    pub(crate) fn defect_bounds(&self, p: Precision, step: &C) -> Result<Vec<Float>> {
        if let Some(source) = &self.exact_source {
            return source.defect_bounds(p, step, None);
        }
        let radius = p.norm(step);
        if !radius.is_finite() {
            return Err(Error::Accuracy("nonfinite residual disk radius".into()));
        }
        self.residuals
            .iter()
            .map(|residual| {
                let bound = crate::diffexp::rational_disk_bound(p, residual, &p.zero(), &radius)?
                    .ok_or_else(|| {
                    Error::Accuracy(
                        "cannot bound Taylor differential defect on the trial disk".into(),
                    )
                })? * &radius;
                if bound.is_finite() {
                    Ok(bound)
                } else {
                    Err(Error::Accuracy(
                        "nonfinite whole-segment differential defect".into(),
                    ))
                }
            })
            .collect()
    }
}

#[cfg(all(test, feature = "native"))]
mod recurrence_tests {
    use super::*;
    use crate::ode::{DifferentialSystem, SeriesSystem};
    use crate::{FlowOptions, ResidualArithmetic, RunContext};

    #[test]
    fn complete_residual_is_built_only_after_a_miss_and_shared_by_later_trials() -> Result<()> {
        let p = Precision { bits: 80 };
        let system = DifferentialSystem {
            variable: symbol!("recurrence_fallback::x"),
            matrix: vec![vec![Atom::num(1)]],
        }
        .compile(p, &Default::default())?;
        let initial = [p.i(1)];
        let center = p.zero();
        let options = FlowOptions {
            residual_arithmetic: ResidualArithmetic::AdaptiveInteger,
            ..Default::default()
        };
        let context = RunContext::default();
        let (coefficients, chart) =
            system.identity_transport_chart(&center, &initial, 1, &(), &options, &context)?;
        let OrdinaryResidualChart::Recurrence(deferred) = &chart else {
            panic!("the recurrence proof should be admitted");
        };
        assert!(Arc::ptr_eq(&coefficients, &deferred.coefficients));
        let radius = p.powi(&p.i(2), -80);
        let lenient = p.real(1);
        let tight = p.powi(&p.i(2), -159).re;
        assert!(deferred.complete.get().is_none());
        assert!(
            system
                .whole_segment_residual_with_budget(&chart, &radius, &initial, &lenient)?
                .is_some()
        );
        assert!(deferred.complete.get().is_none());
        assert!(
            deferred
                .proof
                .borrow()
                .as_ref()
                .unwrap()
                .certify(p, &radius, &initial, &tight)
                .is_none()
        );

        let expected = p.powi(&p.i(2), -160).re;
        assert_eq!(
            system.whole_segment_residual_with_budget(&chart, &radius, &initial, &tight)?,
            Some(vec![expected.clone()])
        );
        assert!(deferred.proof.borrow().is_none());
        let complete = deferred.complete.get().unwrap();
        assert_eq!(
            system.whole_segment_residual_with_budget(&chart, &radius, &initial, &tight)?,
            Some(vec![expected])
        );
        assert!(std::ptr::eq(complete, deferred.complete.get().unwrap()));

        context.cancellation.cancel();
        assert!(matches!(
            system.whole_segment_residual_with_budget(&chart, &radius, &initial, &tight),
            Err(Error::Cancelled)
        ));
        Ok(())
    }

    #[test]
    fn screened_trials_keep_the_certificate_and_later_build_the_complete_residual() -> Result<()> {
        let p = Precision { bits: 80 };
        let system = DifferentialSystem {
            variable: symbol!("recurrence_screen::x"),
            matrix: vec![vec![Atom::num(1)]],
        }
        .compile(p, &Default::default())?;
        let initial = [p.i(1)];
        let options = FlowOptions {
            residual_arithmetic: ResidualArithmetic::AdaptiveInteger,
            ..Default::default()
        };
        let context = RunContext::default();
        let (_, chart) =
            system.identity_transport_chart(&p.zero(), &initial, 1, &(), &options, &context)?;
        let OrdinaryResidualChart::Recurrence(deferred) = &chart else {
            panic!("the recurrence proof should be admitted");
        };
        // The certificate cannot certify this disk, which the complete
        // residual accepts (see above).
        let radius = p.powi(&p.i(2), -80);
        let tight = p.powi(&p.i(2), -159).re;
        let screened = || system.screened_whole_segment_residual(&chart, &radius, &initial, &tight);
        for _ in 0..MAX_SCREENED_TRIALS {
            assert!(matches!(screened(), Err(Error::Accuracy(_))));
            assert!(deferred.proof.borrow().is_some());
            assert!(deferred.complete.get().is_none());
        }
        // A step that the retained certificate certifies is accepted without
        // the complete residual.
        let short = (81..=160)
            .map(|k| p.powi(&p.i(2), -k))
            .find(|step| {
                deferred
                    .proof
                    .borrow()
                    .as_ref()
                    .unwrap()
                    .certify(p, step, &initial, &tight)
                    .is_some()
            })
            .expect("the certificate should certify a short enough step");
        let certified = system
            .screened_whole_segment_residual(&chart, &short, &initial, &tight)?
            .unwrap();
        assert!(crate::ode::source::bounds_fit_budget(
            p, &certified, &initial, &tight
        ));
        assert!(deferred.complete.get().is_none());
        // Once the chart's screened rejections are spent, the trial gets the
        // complete residual exactly as an unscreened one.
        assert_eq!(screened()?, Some(vec![p.powi(&p.i(2), -160).re]));
        assert!(deferred.proof.borrow().is_none());
        assert!(deferred.complete.get().is_some());
        // An unbudgeted query never screens.
        let (_, fresh) =
            system.identity_transport_chart(&p.zero(), &initial, 1, &(), &options, &context)?;
        assert!(system.whole_segment_residual(&fresh, &radius)?.is_some());
        Ok(())
    }

    #[test]
    fn unsupported_precision_exponent_and_explicit_ball_use_the_complete_chart() -> Result<()> {
        let p = Precision { bits: 80 };
        let options = FlowOptions {
            residual_arithmetic: ResidualArithmetic::AdaptiveInteger,
            ..Default::default()
        };
        let system = DifferentialSystem {
            variable: symbol!("recurrence_admission::x"),
            matrix: vec![vec![Atom::num(0)]],
        }
        .compile(p, &Default::default())?;
        let context = RunContext::default();
        let wide = Precision { bits: 4097 };
        let large = C::new(
            Float::from_raw(rug::Float::with_val(p.bits, 1) << 1_000_001i32),
            p.real(0),
        );
        for (value, arithmetic) in [
            (wide.i(1), ResidualArithmetic::AdaptiveInteger),
            (large, ResidualArithmetic::AdaptiveInteger),
            (p.i(1), ResidualArithmetic::Ball),
        ] {
            let options = FlowOptions {
                residual_arithmetic: arithmetic,
                ..options.clone()
            };
            let (_, chart) =
                system.identity_transport_chart(&p.zero(), &[value], 1, &(), &options, &context)?;
            assert!(matches!(chart, OrdinaryResidualChart::Complete(_)));
            assert_eq!(
                system.whole_segment_residual(&chart, &p.i(1))?,
                Some(vec![p.real(0)])
            );
        }
        let (_, chart) =
            system.identity_transport_chart(&p.zero(), &[p.i(1)], 1, &(), &options, &context)?;
        context.cancellation.cancel();
        assert!(matches!(
            system.whole_segment_residual_with_budget(&chart, &p.i(1), &[p.i(1)], &p.real(1)),
            Err(Error::Cancelled)
        ));
        Ok(())
    }
}
