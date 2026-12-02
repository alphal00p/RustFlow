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
    complete: std::cell::OnceCell<super::integer_residual::AdaptiveResidual>,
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
            complete: std::cell::OnceCell::new(),
        }))
    }

    pub(super) fn defect_bounds(
        &self,
        system: &super::CompiledSystem,
        step: &C,
        budget: Option<(&[C], &Float)>,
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
                let complete = if let Some(complete) = chart.complete.get() {
                    complete
                } else {
                    if let Some((values, tolerance)) = budget {
                        if let Some(bounds) = chart
                            .proof
                            .borrow()
                            .as_ref()
                            .and_then(|proof| proof.certify(p, step, values, tolerance))
                        {
                            chart.cancellation.check()?;
                            return Ok(bounds);
                        }
                    }
                    // The proof is intentionally one-sided. An overestimate,
                    // invalid budget or inconclusive denominator goes through
                    // the complete residual and its usual error/recertification path.
                    drop(chart.proof.take());
                    let complete = super::integer_residual::AdaptiveResidual::new(
                        p,
                        &system.exact_source_rows,
                        &chart.center,
                        &chart.coefficients,
                        1,
                        &chart.cancellation,
                    )?;
                    chart.complete.get_or_init(|| complete)
                };
                complete.defect_bounds(p, step, budget)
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
