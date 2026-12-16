//! The physical endpoint of an ordinary auxiliary-mass contour.
//!
//! The endpoint Frobenius expansion at `eta = 0` converges up to the nearest
//! nonzero singular point of the connection `A(eta)`. Declared nonzero
//! domains (reduction guards) are not singular points of `A`: they constrain
//! contour planning and Taylor radii, never the endpoint radius. The endpoint
//! is therefore placed from the poles of `A` alone, sized for the truncation
//! order, and moved off any nearby guard root. After matching, the truncation,
//! the matched solution's defect against the untruncated source rows (which
//! sees omitted powers even when the retained tail vanishes) and the linear
//! solve are checked at that endpoint; when the truncation or the defect is
//! too large the continuation proceeds inward on the same ray and matches
//! again. An inaccurate match is never accepted.
use crate::frobenius::defect::{DefectRows, defect_deficit};
use crate::frobenius::{FrobeniusBasis, ProjectedLimit};
use crate::ode::CompiledSystem;
use crate::{BoundaryData, ComplexFloat as C, Error, FlowOptions, Precision, Result, RunContext};
use symbolica::domains::float::{Float, Real};
use symbolica::prelude::*;

/// The endpoint must stay within this fraction of the nearest pole of `A`.
const MAXIMUM_RATIO: i64 = 8;
/// Extra decimal digits demanded of the truncation when sizing the endpoint.
const SIZING_MARGIN_DIGITS: f64 = 4.0;
/// Continuations inward after a failed truncation check.
pub(super) const MAX_RETREATS: usize = 4;
/// Candidate radii tried while avoiding guard roots.
const CLEARANCE_CANDIDATES: usize = 64;

/// Number of highest retained powers compared against the remaining series.
pub(super) fn tail_powers(order: usize) -> usize {
    (order / 5).clamp(1, 16)
}

/// The retained powers below the compared tail.
pub(super) fn truncated_powers(order: usize) -> usize {
    order.saturating_sub(tail_powers(order)).max(1)
}

/// Smallest nonzero pole modulus of `A`, capped at one. Evaluate before guard
/// roots are added to the compiled poles.
pub(super) fn inner_source_radius(p: Precision, poles: &[C]) -> Float {
    poles
        .iter()
        .map(|v| p.norm(v))
        .filter(|v| *v > p.real(0))
        .fold(p.real(1), |a, b| if a < b { a } else { b })
}

/// A positive radius whose ray point keeps a quarter of its own radius away
/// from every nonzero pole or guard root. Candidates decrease from `radius`
/// by alternating factors 3/4 and 2/3. `None` when every candidate is blocked.
fn clear_radius(
    p: Precision,
    poles: &[C],
    radius: &Float,
    ray: &dyn Fn(&Float) -> C,
) -> Option<Float> {
    let mut candidate = radius.clone();
    for k in 0..CLEARANCE_CANDIDATES {
        let point = ray(&candidate);
        let margin = candidate.clone() / 4;
        if poles
            .iter()
            .all(|q| p.norm(q) == p.real(0) || p.norm(&p.sub(&point, q)) >= margin)
        {
            return Some(candidate);
        }
        candidate = if k % 2 == 0 {
            candidate * 3 / 4
        } else {
            candidate * 2 / 3
        };
    }
    None
}

/// The ordinary endpoint radius on the prescribed ray.
///
/// `source_inner` is the nearest nonzero pole modulus of `A` (capped at one).
/// The radius is at most `source_inner / 8` and small enough that the
/// powers below the checked tail of an `order`-term expansion reach
/// `check_digits` under geometric decay. It is then moved inward, if needed,
/// to keep clear of guard roots in `poles` (which include the guards). If no
/// candidate is clear, use the guarded rule `min |pole| / 8`.
pub(super) fn endpoint_radius(
    p: Precision,
    poles: &[C],
    source_inner: &Float,
    check_digits: u32,
    order: usize,
    ray: &dyn Fn(&Float) -> C,
) -> Float {
    let cap = source_inner.clone() / MAXIMUM_RATIO;
    let exponent =
        (f64::from(check_digits) + SIZING_MARGIN_DIGITS) / truncated_powers(order) as f64;
    // An exact integer divisor rounded up keeps simple rational endpoints.
    // Beyond that, 10^-exponent is formed in MPFR: in f64 it underflows to
    // zero for thousands of check digits at low orders.
    let sized = if exponent <= 18.0 {
        source_inner.clone() / Float::with_val(p.bits, 10f64.powf(exponent).ceil())
    } else {
        let scale = (Float::with_val(p.bits, -exponent) * Float::with_val(p.bits, 10).log()).exp();
        source_inner.clone() * scale
    };
    assert!(
        sized > p.real(0) || source_inner.is_zero(),
        "endpoint radius must stay positive"
    );
    let proposed = if sized < cap { sized } else { cap };
    clear_radius(p, poles, &proposed, ray).unwrap_or_else(|| inner_source_radius(p, poles) / 8)
}

/// The endpoint basis as a checked match reads it: the series' length, its
/// values at a point split at a power, and the source defect of a matched
/// solution at that point.
pub(super) trait EndpointBasis {
    fn precision(&self) -> Precision;
    /// The number of orders of the shortest column.
    fn orders(&self) -> Result<usize>;
    /// As [`FrobeniusBasis::evaluate_split`].
    fn split(
        &self,
        point: &C,
        parameters: &ahash::HashMap<Atom, C>,
        cut: usize,
    ) -> Result<(Vec<Vec<C>>, Vec<Vec<C>>)>;
    /// As [`defect_deficit`] of this basis at `point`.
    fn deficit(
        &self,
        rows: &DefectRows,
        parameters: &ahash::HashMap<Atom, C>,
        constants: &[C],
        point: &C,
        tolerance: &Float,
    ) -> Result<f64>;
}

impl EndpointBasis for FrobeniusBasis {
    fn precision(&self) -> Precision {
        self.precision
    }

    fn orders(&self) -> Result<usize> {
        self.columns
            .iter()
            .map(|c| c.coefficients.len())
            .min()
            .ok_or_else(|| Error::InvalidInput("empty endpoint basis".into()))
    }

    fn split(
        &self,
        point: &C,
        parameters: &ahash::HashMap<Atom, C>,
        cut: usize,
    ) -> Result<(Vec<Vec<C>>, Vec<Vec<C>>)> {
        self.evaluate_split(point, parameters, cut)
    }

    fn deficit(
        &self,
        rows: &DefectRows,
        parameters: &ahash::HashMap<Atom, C>,
        constants: &[C],
        point: &C,
        tolerance: &Float,
    ) -> Result<f64> {
        defect_deficit(rows, self, parameters, constants, point, tolerance)
    }
}

/// Inputs of a checked endpoint match.
pub(super) struct EndpointMatch<'a> {
    pub(super) endpoint: &'a dyn EndpointBasis,
    pub(super) compiled: &'a CompiledSystem,
    pub(super) parameters: &'a ahash::HashMap<Atom, C>,
    pub(super) options: &'a FlowOptions,
    pub(super) context: &'a RunContext,
    /// Detour side of the contour, as in `plan_path`.
    pub(super) side: i64,
    /// Nominal decimal accuracy of the transported values.
    pub(super) check_digits: u32,
    /// The prescribed endpoint ray: radius to point.
    pub(super) ray: &'a dyn Fn(&Float) -> C,
}

/// Outcome of one checked match.
pub(super) struct CheckedLimits {
    pub(super) values: Vec<ProjectedLimit>,
    /// Endpoint finally used.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(super) point: C,
    /// Inward continuations after failed truncation checks.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(super) retreats: usize,
}

/// `log10(numerator / denominator)`, computed in MPFR so that a ratio
/// beyond the `f64` range neither underflows to a pass nor overflows.
fn log10_ratio(numerator: &Float, denominator: &Float) -> f64 {
    crate::frobenius::defect::log10_ratio(numerator, denominator)
}

impl EndpointMatch<'_> {
    /// Match the transported values at `start` and project every target.
    ///
    /// `project(constants, reference)` projects all targets for `constants`
    /// and, in the same pass, for the reference constants matched with the
    /// highest checked powers removed.
    ///
    /// Two checks at the matching point use the nominal check digits:
    /// the linear-solve residual relative to the size of its terms, and the
    /// change of every projected physical value between the full and the
    /// truncated basis, relative to its cancellation scale. A residual
    /// failure is a precision failure. A truncation failure continues the
    /// solution inward on the same ray to a radius predicted from the
    /// measured deficit, up to [`MAX_RETREATS`] times; otherwise it is an
    /// accuracy failure.
    pub(super) fn checked(
        &self,
        start: &BoundaryData,
        project: impl Fn(&[C], &[C]) -> Result<Vec<ProjectedLimit>>,
        stage: impl Fn(&str) -> Result<()>,
    ) -> Result<CheckedLimits> {
        let p = self.endpoint.precision();
        let order = self.endpoint.orders()?;
        let cut = truncated_powers(order);
        let tolerance = p.tolerance(self.check_digits);
        let mut point = start.point.clone();
        let mut values = start.values.clone();
        for retreat in 0..=MAX_RETREATS {
            self.context.cancellation.check()?;
            let (low, high) = self.endpoint.split(&point, self.parameters, cut)?;
            let full = low
                .iter()
                .zip(&high)
                .map(|(a, b)| a.iter().zip(b).map(|(x, y)| p.add(x, y)).collect())
                .collect::<Vec<Vec<C>>>();
            let constants = crate::numeric::solve(p, full.clone(), values.clone())?;
            self.check_residual(&full, &constants, &values, &tolerance)?;
            let reference = crate::numeric::solve(p, low, values.clone());
            let projected = match &reference {
                Ok(reference) => project(&constants, reference)?,
                Err(_) => project(&constants, &constants)?,
            };
            // The source defect sees omitted powers that no comparison of
            // truncations can: a gap series has an identically zero tail.
            let mut deficit = if reference.is_err() {
                f64::INFINITY
            } else {
                // Built per check, after the projection: the source rows are
                // not held while a divergent bucket refines the basis.
                self.endpoint.deficit(
                    &DefectRows::at_origin(p, &self.compiled.polynomial_rows),
                    self.parameters,
                    &constants,
                    &point,
                    &tolerance,
                )?
            };
            for limit in &projected {
                let reference = limit.reference.as_ref().ok_or_else(|| {
                    Error::InvalidInput("endpoint projection lost its reference".into())
                })?;
                let magnitude = p.norm(&limit.value);
                let mut scale = if magnitude > limit.scale {
                    magnitude
                } else {
                    limit.scale.clone()
                };
                if scale == p.real(0) {
                    scale = p.real(1);
                }
                let change = p.norm(&p.sub(&limit.value, reference));
                deficit = deficit.max(log10_ratio(&change, &(tolerance.clone() * scale)));
            }
            if deficit <= 0.0 {
                return Ok(CheckedLimits {
                    values: projected,
                    point,
                    retreats: retreat,
                });
            }
            if retreat == MAX_RETREATS {
                break;
            }
            // The compared difference scales as radius^cut. Aim two digits
            // below the tolerance; shrink by at least two and at most 2^20.
            let digits = if deficit.is_finite() {
                deficit + 2.0
            } else {
                6.0 * cut as f64
            };
            let factor = 10f64.powf(digits / cut as f64).clamp(2.0, 1_048_576.0);
            let radius = p.norm(&point) / Float::with_val(p.bits, factor);
            let radius =
                clear_radius(p, &self.compiled.poles, &radius, self.ray).ok_or_else(|| {
                    Error::Accuracy("guard roots block every inward endpoint candidate".into())
                })?;
            let next = (self.ray)(&radius);
            stage(&format!(
                "continuing to a nearer physical endpoint (radius {:.3e}, truncation deficit {deficit:.1} digits)",
                radius.to_f64()
            ))?;
            let waypoints = self.compiled.plan_path(&point, &next, self.side)?;
            // Admitted as the flow's transport is, its certificates included.
            let moved = {
                let _admitted = crate::governor::admit_in(
                    self.context,
                    crate::governor::Phase::Transport,
                    || {
                        usize::try_from(self.compiled.transport_workspace_bytes(self.options))
                            .unwrap_or(usize::MAX)
                    },
                )?;
                self.compiled.transport(
                    &BoundaryData {
                        point: point.clone(),
                        values,
                    },
                    &waypoints,
                    self.options,
                    self.context,
                )?
            };
            point = moved.point;
            values = moved.values;
        }
        Err(Error::Accuracy(format!(
            "endpoint Frobenius truncation does not reach {} digits within {MAX_RETREATS} inward continuations",
            self.check_digits
        )))
    }

    fn check_residual(
        &self,
        matrix: &[Vec<C>],
        constants: &[C],
        values: &[C],
        tolerance: &Float,
    ) -> Result<()> {
        let p = self.endpoint.precision();
        let mut worst = f64::NEG_INFINITY;
        for (row, value) in matrix.iter().zip(values) {
            let mut sum = p.zero();
            let mut scale = p.norm(value);
            for (a, c) in row.iter().zip(constants) {
                let term = p.mul(a, c);
                scale += p.norm(&term);
                sum = p.add(&sum, &term);
            }
            if scale == p.real(0) {
                continue;
            }
            let residual = p.norm(&p.sub(&sum, value));
            worst = worst.max(log10_ratio(&residual, &(tolerance.clone() * scale)));
        }
        if worst > 0.0 {
            let lost = if worst.is_finite() { worst } else { 64.0 };
            let extra = ((lost + 8.0) * std::f64::consts::LOG2_10).ceil() as u32;
            return Err(Error::InsufficientPrecision {
                minimum_bits: p.bits.saturating_add(extra.max(64)),
                context: format!(
                    "endpoint Frobenius match residual exceeds {} digits by {lost:.1} digits",
                    self.check_digits
                ),
            });
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DifferentialSystem;
    use crate::frobenius::project_limit_terms;

    struct Case {
        system: DifferentialSystem,
        epsilon: Symbol,
        /// Exact solution at a point.
        exact: fn(Precision, &C, &C) -> Vec<C>,
        weights: Vec<Vec<Atom>>,
    }

    fn eta() -> Symbol {
        symbol!("endpoint_match_tests::eta")
    }

    fn regulator() -> Symbol {
        symbol!("endpoint_match_tests::eps")
    }

    fn atom(text: &str) -> Atom {
        Atom::parse(
            &text
                .replace("eta", "endpoint_match_tests::eta")
                .replace("eps", "endpoint_match_tests::eps"),
            "endpoint_match_tests",
            Default::default(),
        )
        .unwrap()
    }

    /// y = (3/(3-eta), 5/(5-eta), eta^-eps): poles of A at 0, 3 and 5. The
    /// eta^-eps sector is dimensionally regulated and drops from the limit.
    /// Target 1 has weights 1/eta, -1/eta + 1/(eta - 1/100), 1: its
    /// divergences cancel and its finite part is 1/3 - 1/5 - 100. The weight
    /// pole at 1/100 lies inside the matching disk.
    fn weighted_case() -> Case {
        Case {
            system: DifferentialSystem {
                variable: eta(),
                matrix: vec![
                    vec![atom("1/(3-eta)"), atom("0"), atom("0")],
                    vec![atom("0"), atom("1/(5-eta)"), atom("0")],
                    vec![atom("0"), atom("0"), atom("-eps/eta")],
                ],
            },
            epsilon: regulator(),
            exact: |p, z, eps| {
                vec![
                    p.div(&p.i(3), &p.sub(&p.i(3), z)),
                    p.div(&p.i(5), &p.sub(&p.i(5), z)),
                    p.exp(&p.mul(&p.sub(&p.zero(), eps), &p.log(z))),
                ]
            },
            weights: vec![
                vec![atom("1/eta"), atom("-1/eta + 1/(eta - 1/100)"), atom("1")],
                vec![atom("1"), atom("0"), atom("0")],
            ],
        }
    }

    /// A resonant logarithmic sector at eta = 0: the basis has a log column,
    /// the solution (3/(3-eta), 0, eta^-eps) has zero amplitude on it.
    fn logarithmic_case() -> Case {
        Case {
            system: DifferentialSystem {
                variable: eta(),
                matrix: vec![
                    vec![atom("1/(3-eta)"), atom("1/eta"), atom("0")],
                    vec![atom("0"), atom("0"), atom("0")],
                    vec![atom("0"), atom("0"), atom("-eps/eta")],
                ],
            },
            epsilon: regulator(),
            exact: |p, z, eps| {
                vec![
                    p.div(&p.i(3), &p.sub(&p.i(3), z)),
                    p.zero(),
                    p.exp(&p.mul(&p.sub(&p.zero(), eps), &p.log(z))),
                ]
            },
            weights: vec![vec![atom("1 + eta/(eta-1/50)"), atom("0"), atom("0")]],
        }
    }

    struct Run {
        limits: Vec<C>,
        point: C,
        retreats: usize,
    }

    const CHECK: u32 = 60;

    fn options() -> FlowOptions {
        // Transport checks 60 digits with 60 digits of arithmetic headroom.
        FlowOptions {
            digits: 40,
            guard_digits: 30,
            series_order: 40,
            max_steps: 20_000,
            ..Default::default()
        }
    }

    /// Place the ordinary endpoint (or start at `start_radius`) and match.
    fn run(
        case: &Case,
        p: Precision,
        sign: i64,
        guards: &[Atom],
        order: usize,
        start_radius: Option<Float>,
    ) -> Result<Run> {
        let context = RunContext::default();
        let eps = p.rational(&Rational::from((1, 1000)));
        let parameters = ahash::HashMap::from_iter([(Atom::var(case.epsilon), eps.clone())]);
        let mut compiled = case.system.compile(p, &parameters)?;
        let inner = inner_source_radius(p, &compiled.poles);
        compiled.exclude_polynomials(guards)?;
        let ray = move |r: &Float| C::new(p.real(0), r.clone() * sign);
        let radius = start_radius
            .unwrap_or_else(|| endpoint_radius(p, &compiled.poles, &inner, CHECK, order, &ray));
        let point = ray(&radius);
        let endpoint =
            case.system
                .prepare_frobenius(&context)?
                .evaluate(p, &parameters, order, &context)?;
        let options = options();
        let checked = EndpointMatch {
            endpoint: &endpoint,
            compiled: &compiled,
            parameters: &parameters,
            options: &options,
            context: &context,
            side: sign,
            check_digits: CHECK,
            ray: &ray,
        }
        .checked(
            &BoundaryData {
                values: (case.exact)(p, &point, &eps),
                point,
            },
            |constants, reference| {
                case.weights
                    .iter()
                    .map(|weights| {
                        project_limit_terms(
                            &endpoint,
                            constants,
                            Some(reference),
                            weights,
                            case.epsilon,
                            eta(),
                            &parameters,
                            CHECK,
                            None,
                        )
                    })
                    .collect()
            },
            |_| Ok(()),
        )?;
        let limits = checked
            .values
            .into_iter()
            .map(|limit| {
                assert!(limit.divergences.is_empty(), "{:?}", limit.divergences);
                limit.value
            })
            .collect();
        Ok(Run {
            limits,
            point: checked.point,
            retreats: checked.retreats,
        })
    }

    fn assert_close(p: Precision, actual: &C, expected: &C, digits: u32) {
        assert!(
            p.close(actual, expected, digits),
            "{actual:?} differs from {expected:?} at {digits} digits"
        );
    }

    #[test]
    fn a_pole_endpoint_projects_weighted_targets_on_both_prescriptions() -> Result<()> {
        let p = Precision::decimal(120)?;
        let expected = p.sub(&p.rational(&Rational::from((2, 15))), &p.i(100));
        for sign in [-1, 1] {
            let run = run(&weighted_case(), p, sign, &[], 80, None)?;
            // min(1/8, 10^-(60+4)/64) = 1/10 on the prescribed ray.
            assert_close(p, &run.point, &p.div(&p.complex(0, sign), &p.i(10)), 100);
            assert_eq!(run.retreats, 0);
            assert_close(p, &run.limits[0], &expected, CHECK);
            assert_close(p, &run.limits[1], &p.i(1), CHECK);
        }
        Ok(())
    }

    #[test]
    fn logarithmic_and_regulated_endpoint_sectors_match_exactly() -> Result<()> {
        let p = Precision::decimal(120)?;
        for sign in [-1, 1] {
            let run = run(&logarithmic_case(), p, sign, &[], 80, None)?;
            assert_eq!(run.retreats, 0);
            // 1 + eta/(eta - 1/50) has finite part 1 at eta = 0.
            assert_close(p, &run.limits[0], &p.i(1), CHECK);
        }
        Ok(())
    }

    #[test]
    fn guard_roots_never_shrink_the_endpoint_and_are_avoided_when_close() -> Result<()> {
        let p = Precision::decimal(120)?;
        let expected = p.sub(&p.rational(&Rational::from((2, 15))), &p.i(100));
        for sign in [-1, 1] {
            // A canceled domain root at |eta| = 1e-12 used to set the endpoint to 1.25e-13.
            let tiny = run(
                &weighted_case(),
                p,
                sign,
                &[atom("eta^2 + 10^-24")],
                80,
                None,
            )?;
            assert_close(p, &tiny.point, &p.div(&p.complex(0, sign), &p.i(10)), 100);
            assert_close(p, &tiny.limits[0], &expected, CHECK);
            // Roots +-i/10 coincide with the proposal: step to 3/4 of it.
            let on = run(
                &weighted_case(),
                p,
                sign,
                &[atom("eta^2 + 1/100")],
                80,
                None,
            )?;
            assert_close(p, &on.point, &p.div(&p.complex(0, 3 * sign), &p.i(40)), 100);
            assert_close(p, &on.limits[0], &expected, CHECK);
            // A second guard at 3/40 blocks that candidate as well: 2/3 of it.
            let both = run(
                &weighted_case(),
                p,
                sign,
                &[atom("eta^2 + 1/100"), atom("eta^2 + 9/1600")],
                80,
                None,
            )?;
            assert_close(p, &both.point, &p.div(&p.complex(0, sign), &p.i(20)), 100);
            assert_close(p, &both.limits[0], &expected, CHECK);
            assert_eq!(both.retreats, 0);
        }
        Ok(())
    }

    #[test]
    fn blocked_candidates_fall_back_to_the_guarded_rule() -> Result<()> {
        let p = Precision::decimal(60)?;
        let ray = |r: &Float| C::new(p.real(0), r.clone());
        let one = p.real(1);
        // A guard root on every candidate radius blocks the whole sequence.
        let mut radius = one.clone() / 8;
        let mut poles = vec![p.i(-3)];
        for k in 0..CLEARANCE_CANDIDATES {
            poles.push(ray(&radius));
            radius = if k % 2 == 0 {
                radius * 3 / 4
            } else {
                radius * 2 / 3
            };
        }
        assert!(clear_radius(p, &poles, &(one.clone() / 8), &ray).is_none());
        let fallback = endpoint_radius(p, &poles, &one, 20, 80, &ray);
        assert_eq!(fallback, inner_source_radius(p, &poles) / 8);
        let point = ray(&fallback);
        assert!(
            poles
                .iter()
                .all(|q| p.norm(&p.sub(&point, q)) >= fallback.clone() * 7)
        );
        Ok(())
    }

    /// y = (1 + 9^96 (eta/(1+eta))^96, 1): A_12 = 96 9^96 eta^95/(1+eta)^97.
    /// Up to order 95 the endpoint basis is the identity, so at order 80 every
    /// truncation agrees and only the source defect sees the omitted power.
    fn gap_case() -> Case {
        Case {
            system: DifferentialSystem {
                variable: eta(),
                matrix: vec![
                    vec![atom("0"), atom("96*9^96*eta^95/(1+eta)^97")],
                    vec![atom("0"), atom("0")],
                ],
            },
            epsilon: regulator(),
            exact: |p, z, _| {
                let ratio = p.div(z, &p.add(&p.i(1), z));
                vec![
                    p.add(&p.i(1), &p.mul(&p.powi(&p.i(9), 96), &p.powi(&ratio, 96))),
                    p.i(1),
                ]
            },
            weights: vec![vec![atom("1"), atom("0")], vec![atom("0"), atom("1")]],
        }
    }

    #[test]
    fn a_gap_series_with_a_vanishing_tail_is_never_accepted() -> Result<()> {
        let p = Precision::decimal(120)?;
        for sign in [-1, 1] {
            // At |eta| = 1/8 the omitted eta^96 tail is about 4e4: the
            // order-80 truncation cannot see it, the source defect can.
            match run(&gap_case(), p, sign, &[], 80, Some(p.real(1) / 8)) {
                Ok(run) => {
                    assert!(run.retreats >= 1);
                    assert_close(p, &run.limits[0], &p.i(1), CHECK);
                    assert_close(p, &run.limits[1], &p.i(1), CHECK);
                }
                Err(error) => assert!(matches!(error, Error::Accuracy(_)), "{error:?}"),
            }
        }
        // The defect alone rejects the false match at 1/8.
        let eps = p.rational(&Rational::from((1, 1000)));
        let case = gap_case();
        let parameters = ahash::HashMap::from_iter([(Atom::var(case.epsilon), eps.clone())]);
        let compiled = case.system.compile(p, &parameters)?;
        let context = RunContext::default();
        let basis =
            case.system
                .prepare_frobenius(&context)?
                .evaluate(p, &parameters, 80, &context)?;
        let point = p.div(&p.complex(0, 1), &p.i(8));
        let exact = (case.exact)(p, &point, &eps);
        let constants = basis.match_values(&point, &exact, &parameters)?;
        // The truncation absorbs the whole tail into the constant of y0.
        assert_close(p, &constants[0], &exact[0], 50);
        assert!(p.norm(&p.sub(&exact[0], &p.i(1))) > p.real(10000));
        let rows = DefectRows::at_origin(p, &compiled.polynomial_rows);
        let deficit = defect_deficit(
            &rows,
            &basis,
            &parameters,
            &constants,
            &point,
            &p.tolerance(CHECK),
        )?;
        // The tail is about 4e4 against a 10^-CHECK tolerance.
        assert!(deficit > 40.0, "{deficit}");
        Ok(())
    }

    #[test]
    fn the_endpoint_radius_stays_positive_for_thousands_of_check_digits() -> Result<()> {
        let p = Precision::decimal(3100)?;
        let ray = |r: &Float| C::new(p.real(0), r.clone());
        let radius = endpoint_radius(p, &[], &p.real(1), 3000, 8, &ray);
        assert!(radius > p.real(0));
        // 3004 digits over 7 powers: 10^-429, far below f64's range.
        let expected =
            (Float::with_val(p.bits, -3004.0 / 7.0) * Float::with_val(p.bits, 10).log()).exp();
        assert!(p.close(&C::new(radius, p.real(0)), &C::new(expected, p.real(0)), 30));
        Ok(())
    }

    #[test]
    fn a_large_truncation_tail_continues_inward_and_stays_exact() -> Result<()> {
        let p = Precision::decimal(120)?;
        let expected = p.sub(&p.rational(&Rational::from((2, 15))), &p.i(100));
        for sign in [-1, 1] {
            // Order 40 at |eta| = 1/8 leaves ~30 digits; the check moves inward.
            let run = run(&weighted_case(), p, sign, &[], 40, Some(p.real(1) / 8))?;
            assert!(run.retreats >= 1);
            assert!(p.norm(&run.point) < p.real(1) / 8);
            assert_close(p, &run.limits[0], &expected, CHECK);
            assert_close(p, &run.limits[1], &p.i(1), CHECK);
        }
        Ok(())
    }

    #[test]
    fn an_unconverged_or_imprecise_match_is_rejected() -> Result<()> {
        // Two retained powers cannot reach 60 digits within the bounded
        // inward continuation: an accuracy error, never a silent match.
        let p = Precision::decimal(120)?;
        let outcome = run(&weighted_case(), p, -1, &[], 2, Some(p.real(1) / 8));
        assert!(
            matches!(outcome, Err(Error::Accuracy(_))),
            "{:?}",
            outcome.map(|run| (run.retreats, run.point))
        );
        // Forty arithmetic digits cannot certify a 60-digit match residual.
        let low = Precision::decimal(40)?;
        assert!(matches!(
            run(&weighted_case(), low, -1, &[], 80, None),
            Err(Error::InsufficientPrecision { minimum_bits, .. }) if minimum_bits > low.bits
        ));
        Ok(())
    }
}
