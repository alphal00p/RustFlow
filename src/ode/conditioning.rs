//! Arithmetic-conditioning diagnostic, not a full Taylor-coefficient error certificate.
//! Native directed balls enclose the polynomial on explicitly stated one-unit
//! working-precision perturbations. Coefficient-generation and inherited source
//! errors remain separate from this endpoint cancellation diagnostic.
use crate::{ComplexFloat as C, Error, Precision, Result};
use std::sync::Arc;
use symbolica::domains::float::{ComplexBall, FloatField, RealBall};
use symbolica::poly::univariate::UnivariatePolynomial;
use symbolica::prelude::*;

#[cfg(feature = "native")]
#[path = "conditioning/native.rs"]
mod native;

type BallPolynomial = UnivariatePolynomial<FloatField<ComplexBall>>;
type RealPolynomial = UnivariatePolynomial<FloatField<RealBall>>;
#[derive(Clone, Debug)]
enum ConditioningPolynomials {
    Real(Vec<RealPolynomial>),
    Complex(Vec<BallPolynomial>),
}
#[derive(Clone, Debug)]
pub(crate) struct ConditioningChart {
    /// The construction precision, which perturbs the coefficients.
    p: Precision,
    /// The coefficients in fixed-width form, evaluated in fixed-width balls
    /// whenever the check runs at the construction precision.
    #[cfg(feature = "native")]
    fixed: Option<Arc<dyn native::FixedPolynomials>>,
    /// The MPFR ball polynomials, built from the fixed form only when the
    /// fixed evaluation declines.
    polynomials: std::sync::OnceLock<ConditioningPolynomials>,
}

#[cfg(all(test, feature = "native"))]
thread_local! {
    /// Tests compare the fixed and MPFR evaluations by forcing the latter.
    pub(crate) static FORCE_MPFR_CONDITIONING: std::cell::Cell<bool> =
        const { std::cell::Cell::new(false) };
}

fn perturbation_real(p: Precision, value: &Float) -> RealBall {
    #[cfg(feature = "native")]
    {
        use symbolica::domains::float::RoundingDirection::{Down, Up};

        // The original ball packing divides its midpoint sum by two.
        // Preserve its range behavior even for a zero input.
        if value.is_zero() && rug::float::exp_min() <= 2 && rug::float::exp_max() >= 2 {
            return RealBall::exact(p.real(0));
        }
        if let Some(exponent) = super::source::stored_exponent(value) {
            let bits = p.bits.min(value.prec());
            // The radius is the same stored dyadic scaled by a power of two.
            // Keep it exact even when the value has more bits than this chart.
            if exponent - i64::from(bits) >= i64::from(rug::float::exp_min())
                && exponent <= i64::from(rug::float::exp_max())
            {
                if let Some(ball) = perturbation_registers(p.bits, value, bits) {
                    return ball;
                }
                let radius = Float::from_raw(value.to_raw().abs() >> bits);
                return RealBall::from_bounds(
                    value.sub_round(&radius, p.bits, Down),
                    value.add_round(&radius, p.bits, Up),
                );
            }
        }
    }
    let bits = p.bits.min(value.prec());
    let epsilon = Rational::from((Integer::one(), Integer::from(2).pow(u64::from(bits))));
    let center = value.to_rational();
    // Relative perturbations of the stored value measure conditioning
    // independently of coordinate scale. An absolute floor would invent
    // high-degree uncertainty even for exact zero Taylor coefficients.
    let radius = epsilon * center.clone().abs();
    RealBall::from_rational_ball(&center, &radius, p.bits)
}

#[cfg(feature = "native")]
type PerturbationRegisters = (super::source::scratch::Registers, rug::Float);

#[cfg(feature = "native")]
thread_local! {
    static PERTURBATION: std::cell::RefCell<Option<PerturbationRegisters>> =
        const { std::cell::RefCell::new(None) };
}

/// The in-range dyadic branch of [`perturbation_real`] in reusable registers:
/// the same exact radius `|value| >> shift` at the value's precision and the
/// same directed bounds and midpoint packing at `bits`, so the same ball, with
/// only its own center and radius allocated. `None` runs the allocating form.
#[cfg(feature = "native")]
fn perturbation_registers(bits: u32, value: &Float, shift: u32) -> Option<RealBall> {
    use rug::Assign;
    PERTURBATION.with(|cell| {
        let mut slot = cell.try_borrow_mut().ok()?;
        if slot
            .as_ref()
            .is_none_or(|(registers, _)| registers.bits() != bits)
        {
            *slot = Some((
                super::source::scratch::Registers::new(bits),
                rug::Float::new(bits),
            ));
        }
        let (registers, radius) = slot.as_mut()?;
        let value = value.as_raw();
        if radius.prec() != value.prec() {
            radius.set_prec(value.prec());
        }
        radius.assign(value);
        radius.abs_mut();
        *radius >>= shift;
        let mut out = super::source::scratch::Packed::new(bits);
        registers
            .centered(&mut out, value, radius)
            .then(|| RealBall {
                center: Float::from_raw(out.center),
                radius: Float::from_raw(out.radius),
            })
    })
}

pub(crate) fn perturbation_ball(p: Precision, value: &C) -> ComplexBall {
    ComplexBall::new(
        perturbation_real(p, &value.re),
        perturbation_real(p, &value.im),
    )
}

impl ConditioningChart {
    pub(crate) fn new(p: Precision, coefficients: &[Vec<C>]) -> Result<Self> {
        let n = coefficients.first().map_or(0, Vec::len);
        if n == 0
            || coefficients
                .iter()
                .any(|r| r.len() != n || r.iter().any(|x| !p.finite(x)))
        {
            return Err(Error::InvalidInput(
                "conditioning polynomial dimensions or coefficients".into(),
            ));
        }
        #[cfg(feature = "native")]
        {
            #[cfg(test)]
            let forced = FORCE_MPFR_CONDITIONING.with(|force| force.get());
            #[cfg(not(test))]
            let forced = false;
            if !forced && let Some(fixed) = native::fixed_polynomials(p.bits, coefficients) {
                return Ok(Self {
                    p,
                    fixed: Some(fixed),
                    polynomials: std::sync::OnceLock::new(),
                });
            }
        }
        Ok(Self {
            p,
            #[cfg(feature = "native")]
            fixed: None,
            polynomials: std::sync::OnceLock::from(Self::polynomials_of(p, coefficients)),
        })
    }

    fn polynomials_of(p: Precision, coefficients: &[Vec<C>]) -> ConditioningPolynomials {
        let n = coefficients.first().map_or(0, Vec::len);
        let variable = Arc::new(PolyVariable::Temporary(0));
        if coefficients
            .iter()
            .flatten()
            .all(|value| value.im.is_zero())
        {
            let ring = FloatField::from_rep(RealBall::exact(p.real(0)));
            let polynomials = (0..n)
                .map(|i| {
                    RealPolynomial::from_coefficients(
                        &ring,
                        coefficients
                            .iter()
                            .map(|r| perturbation_real(p, &r[i].re))
                            .collect(),
                        variable.clone(),
                    )
                })
                .collect();
            return ConditioningPolynomials::Real(polynomials);
        }
        let ring = FloatField::from_rep(ComplexBall::new(
            RealBall::exact(p.real(0)),
            RealBall::exact(p.real(0)),
        ));
        let polynomials = (0..n)
            .map(|i| {
                UnivariatePolynomial::from_coefficients(
                    &ring,
                    coefficients
                        .iter()
                        .map(|r| perturbation_ball(p, &r[i]))
                        .collect(),
                    variable.clone(),
                )
            })
            .collect();
        ConditioningPolynomials::Complex(polynomials)
    }

    /// The MPFR ball polynomials, rebuilt exactly from the fixed form on
    /// first use.
    fn polynomials(&self) -> &ConditioningPolynomials {
        self.polynomials.get_or_init(|| {
            #[cfg(feature = "native")]
            if let Some(fixed) = &self.fixed {
                return Self::polynomials_of(self.p, &fixed.coefficients());
            }
            unreachable!("a chart without a fixed form builds its polynomials")
        })
    }

    /// Return the strongest decimal mixed-scale tolerance checked for every
    /// component, or request re-evaluation from fresh sources at higher bits.
    pub(crate) fn check(&self, p: Precision, step: &C, values: &[C], digits: u32) -> Result<u32> {
        #[cfg(feature = "native")]
        let fixed_len = self.fixed.as_ref().map(|fixed| fixed.len());
        #[cfg(not(feature = "native"))]
        let fixed_len = None;
        let n = fixed_len.unwrap_or_else(|| match self.polynomials() {
            ConditioningPolynomials::Real(a) => a.len(),
            ConditioningPolynomials::Complex(a) => a.len(),
        });
        if values.len() != n || digits == 0 || !p.finite(step) {
            return Err(Error::InvalidInput(
                "conditioning evaluation dimensions".into(),
            ));
        }
        #[cfg(feature = "native")]
        if let Some(fixed) = &self.fixed
            && p.bits == self.p.bits
            && let Some(balls) = fixed.evaluate(p.bits, step)
        {
            return check_balls(p, balls.into_iter(), values, digits);
        }
        check_balls(p, self.mpfr_balls(p, step).into_iter(), values, digits)
    }

    /// The MPFR ball enclosures of the polynomials at the perturbed `step`.
    fn mpfr_balls(&self, p: Precision, step: &C) -> Vec<ComplexBall> {
        match self.polynomials() {
            ConditioningPolynomials::Real(polynomials) if step.im.is_zero() => {
                let argument = perturbation_real(p, &step.re);
                #[cfg(feature = "native")]
                let evaluate = native::real_evaluator(&argument);
                #[cfg(not(feature = "native"))]
                let evaluate = |a: &RealPolynomial| a.evaluate(&argument);
                polynomials
                    .iter()
                    .map(|a| ComplexBall::new(evaluate(a), RealBall::exact(p.real(0))))
                    .collect()
            }
            ConditioningPolynomials::Real(polynomials) => {
                // A real polynomial may still be evaluated on a complex path.
                // Promote its complete balls without discarding their widths.
                let ring = FloatField::from_rep(perturbation_ball(p, &p.zero()));
                let variable = Arc::new(PolyVariable::Temporary(0));
                let argument = perturbation_ball(p, step);
                #[cfg(feature = "native")]
                let evaluate = native::complex_evaluator(&argument);
                #[cfg(not(feature = "native"))]
                let evaluate = |a: &BallPolynomial| a.evaluate(&argument);
                polynomials
                    .iter()
                    .map(|a| {
                        evaluate(&BallPolynomial::from_coefficients(
                            &ring,
                            a.coefficients()
                                .iter()
                                .map(|r| ComplexBall::new(r.clone(), RealBall::exact(p.real(0))))
                                .collect(),
                            variable.clone(),
                        ))
                    })
                    .collect()
            }
            ConditioningPolynomials::Complex(polynomials) => {
                let argument = perturbation_ball(p, step);
                #[cfg(feature = "native")]
                let evaluate = native::complex_evaluator(&argument);
                #[cfg(not(feature = "native"))]
                let evaluate = |a: &BallPolynomial| a.evaluate(&argument);
                polynomials.iter().map(evaluate).collect()
            }
        }
    }
}

/// Shared diagnostic for explicitly enclosed candidate evaluations.
pub(crate) fn check_balls(
    p: Precision,
    balls: impl Iterator<Item = ComplexBall>,
    values: &[C],
    digits: u32,
) -> Result<u32> {
    let ceiling = p.bits / 4; // conservative decimal ceiling; no f64 conversion
    let mut checked = ceiling.max(digits);
    let mut tolerances = Tolerances::new(p);
    let mut minimum_bits = p.bits;
    let mut witness = 0;
    let mut worst = f64::NEG_INFINITY;
    for (index, (ball, value)) in balls.zip(values).enumerate() {
        let center = C::new(ball.re.center.clone(), ball.im.center.clone());
        // On Taylor charts the fixed-width balls (`native`) and the values
        // (`ode::fixed_taylor`) sum the same stored coefficients by the same
        // Horner steps, each rounded once to nearest, so `delta` is zero or
        // about zero by construction and no longer an independent check of
        // the values; the radius still measures their conditioning.
        let delta = p.sub(&center, value);
        let radius = ball.re.radius + ball.im.radius + delta.re.norm() + delta.im.norm();
        if !radius.is_finite() {
            return Err(Error::InsufficientPrecision {
                minimum_bits: p.bits.saturating_mul(2),
                context: "nonfinite endpoint conditioning estimate".into(),
            });
        }
        let magnitude = p.norm(value);
        let scale = if magnitude > p.real(1) {
            magnitude
        } else {
            p.real(1)
        };
        if super::transport_trace::enabled()
            && let (Some(r), Some(s)) = (
                super::transport_trace::log2(&radius),
                super::transport_trace::log2(&scale),
            )
        {
            worst = worst.max(r - s);
        }
        let ratio = radius.clone() / (tolerances.get(digits).clone() * &scale);
        if ratio > p.real(1) {
            let q = ratio.to_rational();
            let extra = q
                .numerator_ref()
                .significant_bits()
                .saturating_sub(q.denominator_ref().significant_bits())
                .saturating_add(1);
            let extra = u32::try_from(extra)
                .map_err(|_| Error::Limit("conditioning precision hint overflow".into()))?;
            let need = p
                .bits
                .checked_add(extra)
                .and_then(|n| n.checked_add(32))
                .ok_or_else(|| Error::Limit("conditioning precision hint overflow".into()))?;
            if need > minimum_bits {
                minimum_bits = need;
                witness = index;
            }
        } else {
            checked = checked_decimal_tolerance(&mut tolerances, &radius, &scale, digits, checked);
        }
    }
    // Unresolved decimal digits of the value against its relative scale.
    super::transport_trace::note("cond_lost_digits", || {
        p.bits as f64 * std::f64::consts::LOG10_2 + worst * std::f64::consts::LOG10_2
    });
    if minimum_bits > p.bits {
        Err(Error::InsufficientPrecision {
            minimum_bits,
            context: format!(
                "endpoint arithmetic cancellation in component {witness}; {digits} requested decimal digits are unresolved"
            ),
        })
    } else {
        Ok(checked)
    }
}

/// `p.tolerance(digits)` for each distinct digit count of one check. Every
/// component compares against the same few complex powers of ten; build each
/// once and compare against a copy, which is the identical value.
struct Tolerances {
    p: Precision,
    powers: Vec<(u32, Float)>,
}

impl Tolerances {
    fn new(p: Precision) -> Self {
        Self {
            p,
            powers: Vec::new(),
        }
    }

    fn get(&mut self, digits: u32) -> &Float {
        let index = match self.powers.iter().position(|(d, _)| *d == digits) {
            Some(index) => index,
            None => {
                self.powers.push((digits, self.p.tolerance(digits)));
                self.powers.len() - 1
            }
        };
        &self.powers[index].1
    }
}

/// The decimal thresholds decrease monotonically. Usually the working
/// precision already supports the ceiling; otherwise find the last passing
/// threshold without rebuilding every intervening arbitrary-precision power.
fn checked_decimal_tolerance(
    tolerances: &mut Tolerances,
    radius: &Float,
    scale: &Float,
    minimum: u32,
    ceiling: u32,
) -> u32 {
    if *radius <= tolerances.get(ceiling).clone() * scale {
        return ceiling;
    }
    let mut low = minimum;
    let mut high = ceiling;
    while high - low > 1 {
        let middle = low + (high - low) / 2;
        if *radius <= tolerances.get(middle).clone() * scale {
            low = middle;
        } else {
            high = middle;
        }
    }
    low
}

#[cfg(all(test, feature = "native"))]
#[path = "conditioning/fixed_tests.rs"]
mod fixed_tests;

#[cfg(test)]
mod decimal_search_tests {
    use super::*;

    #[test]
    fn binary_threshold_search_preserves_the_linear_scan() {
        for bits in [53, 106, 201, 400] {
            let p = Precision { bits };
            // One cache serves every search, as one check's components share it.
            let mut shared = Tolerances::new(p);
            for minimum in [1, 8, 20] {
                let ceiling = (bits / 4).max(minimum);
                for scale in [p.real(1), p.real(17), p.real(1024)] {
                    for digits in 0..=ceiling + 2 {
                        for factor in [p.real(0), p.real(1), p.real(2), p.real(3) / 2] {
                            let radius = p.tolerance(digits) * &scale * factor;
                            let mut expected = minimum;
                            for candidate in minimum + 1..=ceiling {
                                if radius > p.tolerance(candidate) * &scale {
                                    break;
                                }
                                expected = candidate;
                            }
                            assert_eq!(
                                checked_decimal_tolerance(
                                    &mut shared,
                                    &radius,
                                    &scale,
                                    minimum,
                                    ceiling,
                                ),
                                expected
                            );
                        }
                    }
                }
            }
        }
    }
}

/// Exact waypoints still identify requested displacements even if conversion
/// rounds two of them together. The first boundary point is only a Float:
/// identity is proven against that exact dyadic, not an invented exact input.
/// The numeric low-level transport deliberately has no such preflight.
pub(crate) fn exact_waypoint_conditioning(
    p: Precision,
    boundary: &C,
    exact_waypoints: &[Atom],
    points: &[C],
    digits: u32,
) -> Result<u32> {
    if exact_waypoints.len() != points.len() {
        return Err(Error::InvalidInput(
            "coordinate conditioning dimensions".into(),
        ));
    }
    let mut exact_previous = Atom::num(Complex::new(
        boundary.re.to_rational(),
        boundary.im.to_rational(),
    ));
    let mut previous = boundary.clone();
    let mut checked = (p.bits / 4).max(digits);
    for (exact, point) in exact_waypoints.iter().zip(points) {
        if !(exact - &exact_previous).together().cancel().is_zero() {
            let chart = ConditioningChart::new(p, &[vec![p.neg(&previous)], vec![point.clone()]])?;
            checked = checked.min(
                chart
                    .check(p, &p.i(1), &[p.sub(point, &previous)], digits)
                    .map_err(|error| match error {
                        Error::InsufficientPrecision {
                            minimum_bits,
                            context,
                        } => Error::InsufficientPrecision {
                            minimum_bits,
                            context: format!("exact waypoint separation: {context}"),
                        },
                        other => other,
                    })?,
            );
        }
        exact_previous = exact.clone();
        previous = point.clone();
    }
    Ok(checked)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(feature = "native")]
    fn exact_perturbation(p: Precision, value: &Float) -> RealBall {
        let center = value.to_rational();
        let denominator = Integer::from(2).pow(u64::from(p.bits.min(value.prec())));
        let radius = center.clone().abs() / Rational::from(denominator);
        RealBall::from_rational_bounds(&(&center - &radius), &(&center + &radius), p.bits)
    }

    #[cfg(feature = "native")]
    #[test]
    fn zero_perturbation_matches_rational_packing_when_two_is_out_of_range() {
        use std::ffi::{c_int, c_long};

        unsafe extern "C" {
            fn mpfr_buildopt_tls_p() -> c_int;
            fn mpfr_get_emin() -> c_long;
            fn mpfr_get_emax() -> c_long;
            fn mpfr_set_emin(exponent: c_long) -> c_int;
            fn mpfr_set_emax(exponent: c_long) -> c_int;
        }

        struct RestoreRange(c_long, c_long);

        impl Drop for RestoreRange {
            fn drop(&mut self) {
                // SAFETY: These were the valid limits at entry on this thread.
                unsafe {
                    assert_eq!(mpfr_set_emin(self.0), 0);
                    assert_eq!(mpfr_set_emax(self.1), 0);
                }
            }
        }

        // SAFETY: These queries take no pointers. Adjust the range only when
        // MPFR built it as thread-local state.
        let limits = unsafe {
            if mpfr_buildopt_tls_p() == 0 {
                return;
            }
            (mpfr_get_emin(), mpfr_get_emax())
        };
        let p = Precision { bits: 80 };
        for (minimum, maximum) in [(4, limits.1), (limits.0, 1)] {
            let _restore = RestoreRange(limits.0, limits.1);
            // SAFETY: Each pair is ordered and narrows one MPFR limit on
            // this thread. The guard restores the previous range on exit.
            unsafe {
                assert_eq!(mpfr_set_emin(minimum), 0);
                assert_eq!(mpfr_set_emax(maximum), 0);
            }
            let divisor = rug::Float::with_val(p.bits, 2);
            if minimum == 4 {
                assert!(divisor.is_zero());
            } else {
                assert!(divisor.is_infinite());
            }

            for input in [Float::with_val(103, -0.0), Float::with_val(103, 0.0)] {
                let actual = perturbation_real(p, &input);
                let expected = exact_perturbation(p, &input);
                for (actual, expected) in [
                    (&actual.center, &expected.center),
                    (&actual.radius, &expected.radius),
                ] {
                    assert_eq!(actual.prec(), expected.prec());
                    assert_eq!(actual.as_raw().is_nan(), expected.as_raw().is_nan());
                    if !expected.as_raw().is_nan() {
                        assert_eq!(actual.as_raw(), expected.as_raw());
                        assert_eq!(actual.is_sign_negative(), expected.is_sign_negative());
                    }
                }
            }
        }
    }

    #[cfg(feature = "native")]
    #[test]
    fn dyadic_perturbations_match_exact_rational_bounds() {
        for bits in [2, 53, 80, 1040, 4097] {
            let p = Precision { bits };
            for value_bits in [2, 31, bits, bits + 17] {
                for value in [-1.75, -1.0, -0.0, 0.0, 0.75, 1.0, 1.5] {
                    for exponent in [-16_384, -1, 0, 1, 16_384] {
                        let value =
                            Float::from_raw(rug::Float::with_val(value_bits, value) << exponent);
                        let actual = perturbation_real(p, &value);
                        let expected = exact_perturbation(p, &value);
                        for (actual, expected) in [
                            (&actual.center, &expected.center),
                            (&actual.radius, &expected.radius),
                        ] {
                            assert_eq!(actual.prec(), expected.prec());
                            assert_eq!(actual.as_raw(), expected.as_raw());
                            assert_eq!(actual.is_sign_negative(), expected.is_sign_negative());
                        }
                    }
                }
            }
        }
    }

    #[cfg(feature = "native")]
    #[test]
    fn exact_dyadic_balls_preserve_conditioning_within_one_ulp_of_the_budget() {
        let p = Precision { bits: 80 };
        let step = p.scale(&p.i(2), 1, 3);
        let front = C::new(
            Float::from_raw(rug::Float::with_val(103, 1) << 36),
            p.real(0),
        );
        let tail = p.neg(&p.div(&front, &step));
        let coefficients = [vec![front], vec![tail]];
        let expected = {
            let argument = exact_perturbation(p, &step.re);
            let ring = FloatField::from_rep(RealBall::exact(p.real(0)));
            let variable = Arc::new(PolyVariable::Temporary(0));
            RealPolynomial::from_coefficients(
                &ring,
                coefficients
                    .iter()
                    .map(|a| exact_perturbation(p, &a[0].re))
                    .collect(),
                variable,
            )
            .evaluate(&argument)
        };
        // This pins the MPFR perturbation balls; the fixed form bounds `|x|`
        // only to 53 bits (`fixed_tests`).
        FORCE_MPFR_CONDITIONING.with(|force| force.set(true));
        let chart = ConditioningChart::new(p, &coefficients);
        FORCE_MPFR_CONDITIONING.with(|force| force.set(false));
        let chart = chart.unwrap();
        let digits = 10;
        let mut offset = (p.tolerance(digits) - expected.radius.clone()).into_raw();
        for _ in 0..8 {
            offset.next_down();
        }
        let mut admitted = false;
        let mut rejected = false;
        for _ in 0..17 {
            let values = [C::new(
                expected.center.clone() - Float::from_raw(offset.clone()),
                p.real(0),
            )];
            let expected_check = check_balls(
                p,
                std::iter::once(ComplexBall::new(
                    expected.clone(),
                    RealBall::exact(p.real(0)),
                )),
                &values,
                digits,
            );
            admitted |= expected_check.is_ok();
            rejected |= matches!(expected_check, Err(Error::InsufficientPrecision { .. }));
            assert_eq!(
                chart
                    .check(p, &step, &values, digits)
                    .map_err(|e| e.to_string()),
                expected_check.map_err(|e| e.to_string()),
            );
            offset.next_up();
        }
        assert!(admitted && rejected);
    }

    #[test]
    fn relative_perturbations_preserve_coordinate_scaling_and_exact_zero_tails() -> Result<()> {
        let p = Precision::decimal(60)?;
        let radius = p.powi(&p.i(2), 100);
        for scale in [p.i(1), radius.clone()] {
            let mut coefficients = vec![vec![p.zero()]; 17];
            coefficients[0][0] = p.i(1);
            coefficients[16][0] = p.powi(&scale, -16);
            let chart = ConditioningChart::new(p, &coefficients)?;
            assert!(chart.check(p, &scale, &[p.i(2)], 20)? >= 20);
        }
        let mut padded = vec![vec![p.zero()]; 65];
        padded[0][0] = p.i(3);
        let chart = ConditioningChart::new(p, &padded)?;
        assert!(chart.check(p, &radius, &[p.i(3)], 20)? >= 20);
        assert!(chart.check(p, &p.div(&p.i(1), &radius), &[p.i(3)], 20)? >= 20);
        Ok(())
    }

    #[test]
    fn exact_zero_component_does_not_limit_other_component_precision() -> Result<()> {
        let p = Precision::decimal(80)?;
        let value = C::new(p.real(3), Float::with_val(16, 0));
        let chart = ConditioningChart::new(p, &[vec![value.clone()]])?;
        assert!(chart.check(p, &p.i(1), &[value], 40)? >= 40);
        Ok(())
    }
}
