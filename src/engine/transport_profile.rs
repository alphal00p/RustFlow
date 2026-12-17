//! Arithmetic precision and Taylor order of an ordinary auxiliary-mass solve.
//!
//! Accuracy targets come from `digits + guard_digits` alone. The certified
//! transport additionally needs scratch digits above its nominal check digits
//! for the residual enclosures and conditioning checks; without an explicit
//! `arithmetic_guard_digits` an ordinary transport is given that headroom
//! automatically, and its Taylor order follows the check digits. Neither
//! changes a tolerance. A precision failure of one evaluation is retried a
//! bounded number of times with more arithmetic digits at unchanged targets.
use crate::{Error, FlowOptions, Precision, Result};

/// Scratch decimal digits above the nominal transport check digits.
pub(super) const TRANSPORT_SCRATCH_DIGITS: u32 = 60;
/// Largest automatically chosen Taylor order.
pub(super) const MAX_AUTOMATIC_ORDER: usize = 240;
/// Taylor terms per nominal check digit. A chart limited by its tail reaches
/// about `10^(-1/k)` of its convergence radius with `k` terms per digit:
/// `0.46` with three against `0.32` with two, so fewer, costlier charts. On
/// the D186/D187 fits three took 17-21% fewer charts and 8-17% less transport
/// time than two; four (order 240 at 20 digits) cost more than they saved.
const ORDER_PER_CHECK_DIGIT: usize = 3;
/// Bounded local precision retries of one evaluation.
pub(crate) const LOCAL_PRECISION_RETRIES: usize = 2;
/// An uncancelled endpoint divergence whose terms already cancelled through
/// this many digits is attributed to arithmetic precision and retried; one
/// with less cancellation is a genuine divergence and is rejected.
pub(super) const PRECISION_LIMITED_CANCELLATION_DIGITS: f64 = 20.0;
/// A definite endpoint bucket at least this many digits below its
/// projection's scale (`max(scale, 1)`) is negligible beside the finite
/// part: it takes the evaluation's retry at more working digits however far
/// below its weights it lies, and is judged as strictly after it
/// (`engine::Ambiguity::resolve_definite`).
pub(super) const NEGLIGIBLE_BUCKET_DIGITS: f64 = 20.0;
/// Working digits per digit an analytically zero endpoint bucket, or a
/// precision-limited boundary match's residual, must fall by when the first
/// retry at more working digits is sized (`engine::working_digits_over`): a
/// fall of 2/3 digit per working digit is expected. The retry raises the
/// series orders by
/// only 4/5 per digit (`crate::recursive::law_orders`), and constants matched
/// from transported values fall with whatever part of their accuracy rises
/// slowest. On D2603 the buckets of its 9-, 65- and 66-master boundary flows
/// fell 0.72, 0.70 and 0.55 digits per working digit from an outer start at
/// eight source radii, and a retry sized one-to-one left eight 66-master
/// buckets 1.35 digits above their allowed noise.
pub(super) const WORKING_DIGITS_PER_FALLEN_DIGIT: f64 = 1.5;
/// Retries at more working digits of one evaluation: the first, sized by
/// [`WORKING_DIGITS_PER_FALLEN_DIGIT`], and one follow-up sized from the fall the first
/// measured (`engine::Ambiguity::resolve_definite`).
pub(super) const WORKING_RETRIES: u32 = 2;
/// Most working digits one retry at more working digits adds. A larger
/// shortfall is not chased in one step: a follow-up continues from the fall
/// the capped retry measured.
pub(super) const MAXIMUM_WORKING_RETRY_DIGITS: u32 = 160;
/// Extra working digits for a suppressed ambiguous bucket, already below its
/// allowed noise, which must then fall by half of them (six) to be a
/// numerical zero (`engine::Ambiguity::resolve`): at 0.55 to 0.72 digits per
/// working digit the fall clears that by 0.6 to 2.6 digits, where eight
/// cleared it by 0.4 to 1.8.
pub(super) const AMBIGUOUS_WORKING_DIGITS: u32 = 12;

/// Binary digits for `digits` decimal digits, at least 64.
pub(super) fn bits_for_digits(digits: f64) -> u32 {
    let bits = (digits.max(0.0) * std::f64::consts::LOG2_10).ceil();
    if bits.is_finite() && bits < f64::from(u32::MAX) {
        (bits as u32).max(64)
    } else {
        u32::MAX
    }
}

/// The nominal transport check digits of `options`, independent of any
/// arithmetic guard: see `crate::ode::transport_check_digits`.
fn nominal_check_digits(options: &FlowOptions) -> u32 {
    options.digits.saturating_add(8).max(
        options
            .digits
            .saturating_add(options.guard_digits)
            .saturating_sub(10),
    )
}

/// Decimal arithmetic digits of an ordinary transport whose evaluation
/// precision is `digits` (`digits + guard_digits + arithmetic_guard_digits`).
/// A larger explicit precision is kept.
pub(super) fn transport_digits(options: &FlowOptions, digits: u32) -> u32 {
    digits.max(nominal_check_digits(options).saturating_add(TRANSPORT_SCRATCH_DIGITS))
}

/// Taylor order of an ordinary identity-coordinate Taylor transport with
/// `check_digits` nominal digits: three terms per digit, never below the
/// requested order, at most [`MAX_AUTOMATIC_ORDER`] unless requested.
/// Padé and local-coordinate transports keep the requested order.
pub(super) fn transport_order(options: &FlowOptions, check_digits: u32) -> usize {
    if options.pade.is_some()
        || options.local_coordinate != crate::local_coordinates::LocalCoordinate::Identity
    {
        return options.series_order;
    }
    let automatic = (check_digits as usize)
        .saturating_mul(ORDER_PER_CHECK_DIGIT)
        .min(MAX_AUTOMATIC_ORDER);
    options.series_order.max(automatic)
}

/// The working precision of an ordinary evaluation, `digits + guard_digits`:
/// the precision its matched endpoint constants are checked to, whatever its
/// `arithmetic_guard_digits`. It is the accuracy floor of divergent endpoint
/// buckets (`frobenius::project_limit_terms_at_accuracy`) and is unchanged
/// by [`retry_options`].
pub(super) fn working_precision(options: &FlowOptions) -> Result<Precision> {
    Precision::decimal(
        options
            .digits
            .checked_add(options.guard_digits)
            .ok_or_else(|| Error::InvalidInput("precision overflow".into()))?,
    )
}

/// Endpoint check digits of an ordinary evaluation: a divergent bucket must
/// cancel to `10^-digits max(scale, 1)`, the check ceiling of
/// `frobenius::project_limit_terms_at_accuracy`.
pub(super) fn endpoint_check_digits(options: &FlowOptions) -> Result<u32> {
    Ok(working_precision(options)?.bits / 5)
}

/// Arithmetic guard digits of the first attempt of an ordinary evaluation
/// whose endpoint projection has divergent buckets, from
/// `factor_digits` (`frobenius::divergent_factor_digits`, the largest
/// `log10(F_b / F_0)`).
///
/// The endpoint check takes the matched constants to be accurate to the
/// working precision `w` relative to the largest constant `c`, so a bucket
/// carries `10^-w c F_b` of their uncertainty, and it accepts at most its
/// ceiling `10^-e max(scale, 1)` with `scale` about `c F_0`. The bucket is
/// therefore within its ceiling only with `log10(F_b / F_0) + e - w` more
/// digits of accuracy in the constants, which arithmetic guard digits give
/// the boundary data and recursive children they are matched from. This is
/// that excess, rounded up; zero when the working precision already
/// suffices. The transport precision changes only where the guard exceeds
/// its scratch digits, and no tolerance or target changes.
///
/// The guard is capped at the working digits. The estimate only advises the
/// first attempt, so it may at most double the working precision; a bucket
/// that needs more is left to the retries, which size themselves from what
/// the attempt reports. Without the cap an enormous finite factor sum (a
/// weight `10^400 / eta` beside a constant sector) asked for hundreds of
/// guard digits, and a larger one overflowed the precision and failed the
/// evaluation with an error of the estimate's making.
pub(super) fn divergent_bucket_guard(options: &FlowOptions, factor_digits: f64) -> Result<u32> {
    let working = options
        .digits
        .checked_add(options.guard_digits)
        .ok_or_else(|| Error::InvalidInput("precision overflow".into()))?;
    let excess = factor_digits + f64::from(endpoint_check_digits(options)?) - f64::from(working);
    Ok(if excess.is_finite() && excess > 0.0 {
        excess.ceil().min(f64::from(working)) as u32
    } else {
        0
    })
}

/// Options for a retry after `minimum_bits` were reported insufficient for
/// an evaluation at `options`: the same targets with more arithmetic digits,
/// strictly above the transport precision that failed.
pub(super) fn retry_options(options: &FlowOptions, minimum_bits: u32) -> Result<FlowOptions> {
    let nominal = options
        .digits
        .checked_add(options.guard_digits)
        .ok_or_else(|| Error::InvalidInput("precision overflow".into()))?;
    let current = transport_digits(
        options,
        nominal
            .checked_add(options.arithmetic_guard_digits)
            .ok_or_else(|| Error::InvalidInput("precision overflow".into()))?,
    );
    let next = Precision::refinement_digits(current, minimum_bits)?;
    let mut retry = options.clone();
    retry.arithmetic_guard_digits = next - nominal;
    retry.validate()?;
    Ok(retry)
}

/// Options for a retry at `extra` more working digits (`guard_digits`)
/// with at least `minimum_bits` of transport precision, the arithmetic
/// guard digits of `options` kept. Every accuracy target that feeds the
/// matched endpoint constants tightens with the working digits: the
/// transport and infinity-match check digits, the boundary data and the
/// recursive children. The caller keeps the endpoint thresholds of the
/// attempt before (`Ambiguity::thresholds`), so no tolerance it is judged
/// by changes.
///
/// The series order rises by the per-digit law of the recursive children
/// (`crate::recursive::law_orders`, 4/5 of an order per digit). The
/// physical endpoint is sized so its truncation meets the check digits
/// (`endpoint_match`), so more check digits at the same order move the match
/// inward, where the matched constants of high-power columns are amplified.
/// On D2603 (17 masters, epsilon -1/562500) eleven more working digits at
/// order 80 moved the match from radius 1.72e-2 to 1.22e-2 and its
/// analytically zero bucket fell by 2.8 digits, not 11: the retry could not
/// tell it from a pole. The law keeps the radius, so the bucket falls with
/// the added digits.
pub(super) fn working_retry_options(
    options: &FlowOptions,
    extra: u32,
    minimum_bits: u32,
) -> Result<FlowOptions> {
    let overflow = || Error::InvalidInput("precision overflow".into());
    let mut retry = options.clone();
    retry.guard_digits = retry.guard_digits.checked_add(extra).ok_or_else(overflow)?;
    retry.series_order = retry
        .series_order
        .checked_add(crate::recursive::law_orders(extra))
        .ok_or_else(overflow)?;
    retry.refine_rational_order(crate::recursive::law_rational_orders(extra));
    let evaluation = retry
        .digits
        .checked_add(retry.guard_digits)
        .and_then(|digits| digits.checked_add(retry.arithmetic_guard_digits))
        .ok_or_else(overflow)?;
    if Precision::decimal(transport_digits(&retry, evaluation))?.bits < minimum_bits {
        retry = retry_options(&retry, minimum_bits)?;
    }
    retry.validate()?;
    Ok(retry)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A retry at more working digits raises the transport check digits by
    /// as many, keeps the arithmetic guard unless more bits are asked for,
    /// and leaves the digits requested by the caller alone.
    #[test]
    fn working_retries_raise_the_check_digits_and_keep_the_target() -> Result<()> {
        let options = FlowOptions {
            guard_digits: 83,
            arithmetic_guard_digits: 12,
            ..FlowOptions::default()
        };
        let p = Precision::decimal(20 + 83 + 12)?;
        let retry = working_retry_options(&options, 11, 0)?;
        assert_eq!(retry.digits, options.digits);
        assert_eq!(retry.guard_digits, 94);
        assert_eq!(retry.arithmetic_guard_digits, 12);
        // The series order follows the recursive children's per-digit law.
        assert_eq!(retry.series_order, options.series_order + 8);
        assert_eq!(
            crate::ode::transport_check_digits(Precision::decimal(200)?, &retry),
            crate::ode::transport_check_digits(Precision::decimal(200)?, &options) + 11
        );
        assert!(working_precision(&retry)?.bits > working_precision(&options)?.bits);
        // Bits another bucket asked for are added as arithmetic digits.
        let more = working_retry_options(&options, 11, p.bits + 400)?;
        assert_eq!(more.guard_digits, 94);
        assert!(more.arithmetic_guard_digits > 12);
        assert!(
            Precision::decimal(transport_digits(
                &more,
                more.digits + more.guard_digits + more.arithmetic_guard_digits
            ))?
            .bits
                >= p.bits + 400
        );
        assert!(working_retry_options(&options, u32::MAX, 0).is_err());
        Ok(())
    }

    /// The physical endpoint of a retry at more working digits stays where
    /// the attempt before matched (D2603: order 80, 93 check digits, eleven
    /// more digits). At the same order, the endpoint would move inward,
    /// where the matched constants of high-power columns carry more of the
    /// transport's noise.
    #[test]
    fn working_retries_keep_the_physical_endpoint_radius() -> Result<()> {
        let options = FlowOptions {
            guard_digits: 83,
            arithmetic_guard_digits: 160,
            series_order: 80,
            ..FlowOptions::default()
        };
        use symbolica::prelude::RealLike;
        let p = Precision::decimal(400)?;
        let radius = |options: &FlowOptions| {
            let source_inner = p.real(1);
            let ray = |r: &symbolica::domains::float::Float| {
                crate::ComplexFloat::new(r.clone(), p.real(0))
            };
            super::super::endpoint_match::endpoint_radius(
                p,
                &[],
                &source_inner,
                crate::ode::transport_check_digits(p, options),
                options.series_order,
                &ray,
            )
            .to_f64()
        };
        assert_eq!(crate::ode::transport_check_digits(p, &options), 93);
        let attempt = radius(&options);
        for extra in [11, 23, 67] {
            let retry = working_retry_options(&options, extra, 0)?;
            assert_eq!(crate::ode::transport_check_digits(p, &retry), 93 + extra);
            assert!(
                radius(&retry) >= attempt,
                "{extra}: {} < {attempt}",
                radius(&retry)
            );
            let same_order = FlowOptions {
                series_order: options.series_order,
                ..retry
            };
            assert!(radius(&same_order) < 0.7 * attempt);
        }
        Ok(())
    }

    #[test]
    fn automatic_transport_precision_keeps_targets_and_explicit_guards() {
        let options = FlowOptions::default();
        // digits 20, guard 40: 50 check digits, 110 arithmetic digits.
        assert_eq!(nominal_check_digits(&options), 50);
        assert_eq!(transport_digits(&options, 60), 110);
        // The four-loop first grid: 20 + 69 digits check 79 digits.
        let grid = FlowOptions {
            guard_digits: 69,
            ..FlowOptions::default()
        };
        assert_eq!(transport_digits(&grid, 89), 139);
        // An explicit 160-digit guard already exceeds the automatic floor.
        assert_eq!(transport_digits(&grid, 89 + 160), 249);
        // Small guards keep digits + 8 check digits.
        let small = FlowOptions {
            guard_digits: 4,
            ..FlowOptions::default()
        };
        assert_eq!(transport_digits(&small, 24), 88);
    }

    /// The divergent-bucket accuracy floor is the working precision: it
    /// ignores the arithmetic guard and survives every precision retry, so
    /// added arithmetic digits never tighten it (the D144 failure mode).
    #[test]
    fn working_precision_ignores_arithmetic_guard_and_retries() -> Result<()> {
        let sector = FlowOptions {
            guard_digits: 40,
            arithmetic_guard_digits: 160,
            ..FlowOptions::default()
        };
        let working = working_precision(&sector)?;
        assert_eq!(working.bits, Precision::decimal(60)?.bits);
        let unguarded = FlowOptions {
            arithmetic_guard_digits: 0,
            ..sector.clone()
        };
        assert_eq!(working_precision(&unguarded)?.bits, working.bits);
        let mut current = sector;
        for minimum_bits in [1_000, 2_000] {
            let retry = retry_options(&current, minimum_bits)?;
            assert!(retry.arithmetic_guard_digits > current.arithmetic_guard_digits);
            assert_eq!(working_precision(&retry)?.bits, working.bits);
            let transport = transport_digits(
                &retry,
                retry.digits + retry.guard_digits + retry.arithmetic_guard_digits,
            );
            assert!(Precision::decimal(transport)?.bits > working.bits);
            current = retry;
        }
        Ok(())
    }

    #[test]
    fn automatic_order_follows_check_digits_within_bounds() {
        let options = FlowOptions::default();
        assert_eq!(transport_order(&options, 20), 80);
        assert_eq!(transport_order(&options, 30), 90);
        // 20 requested digits with the production guard check 60 digits.
        assert_eq!(transport_order(&options, 60), 180);
        assert_eq!(transport_order(&options, 79), 237);
        assert_eq!(transport_order(&options, 138), MAX_AUTOMATIC_ORDER);
        let high = FlowOptions {
            series_order: 400,
            ..FlowOptions::default()
        };
        assert_eq!(transport_order(&high, 79), 400);
        let mobius = FlowOptions {
            local_coordinate: crate::local_coordinates::LocalCoordinate::BalancedMobius,
            ..FlowOptions::default()
        };
        assert_eq!(transport_order(&mobius, 79), 80);
        let pade = FlowOptions {
            pade: Some(Default::default()),
            ..FlowOptions::default()
        };
        assert_eq!(transport_order(&pade, 79), 80);
    }

    #[test]
    fn precision_retries_raise_only_arithmetic_digits() -> Result<()> {
        let options = FlowOptions::default();
        let failing = Precision::decimal(110)?.bits;
        let retry = retry_options(&options, failing + 100)?;
        assert_eq!(
            (retry.digits, retry.guard_digits, retry.series_order),
            (options.digits, options.guard_digits, options.series_order)
        );
        let digits = retry.digits + retry.guard_digits + retry.arithmetic_guard_digits;
        assert!(Precision::decimal(digits)?.bits >= failing + 100);
        // A hint below the failed precision still strictly increases it.
        let again = retry_options(&retry, 64)?;
        assert!(again.arithmetic_guard_digits >= retry.arithmetic_guard_digits + 20);
        assert_eq!(
            format!(
                "{:?}",
                FlowOptions {
                    arithmetic_guard_digits: 0,
                    ..again
                }
            ),
            format!("{options:?}")
        );
        Ok(())
    }
    #[test]
    fn only_deeply_cancelled_divergences_are_attributed_to_precision() -> Result<()> {
        use crate::ComplexFloat as C;
        use crate::frobenius::{FrobeniusBasis, FrobeniusColumn, project_limit_terms};
        use symbolica::prelude::*;
        let p = Precision::decimal(100)?;
        let eps = symbol!("transport_profile_tests::eps");
        let eta = symbol!("transport_profile_tests::eta");
        let parameters =
            ahash::HashMap::from_iter([(Atom::var(eps), p.rational(&Rational::from((1, 10))))]);
        // Two exponent-zero columns: weight 1/eta pairs their constant terms
        // with eta^-1 and their linear terms with the finite part.
        let basis = |second: C| FrobeniusBasis {
            precision: p,
            columns: [p.i(10_i64.pow(10)), second]
                .into_iter()
                .map(|leading| FrobeniusColumn {
                    exponent: Atom::zero(),
                    coefficients: vec![
                        vec![vec![leading.clone(), p.zero()]],
                        vec![vec![p.i(1), p.zero()]],
                    ],
                })
                .collect(),
        };
        let weights = [Atom::num(1) / Atom::var(eta), Atom::zero()];
        let project = |second| {
            project_limit_terms(
                &basis(second),
                &[p.i(1), p.i(1)],
                None,
                &weights,
                eps,
                eta,
                &parameters,
                59,
                None,
            )
        };
        // A 1e-40 remainder of terms of size 1e10 cancelled through 50 digits.
        let remainder = p.sub(&p.i(-(10_i64.pow(10))), &C::new(p.tolerance(40), p.real(0)));
        let rounding = project(remainder)?
            .divergences
            .into_iter()
            .next()
            .expect("above the tolerance");
        assert!(rounding.cancelled_digits > 49.0 && rounding.cancelled_digits < 51.0);
        assert!(rounding.excess_digits > 18.0 && rounding.excess_digits < 20.0);
        assert!(rounding.cancelled_digits >= PRECISION_LIMITED_CANCELLATION_DIGITS);
        assert!(bits_for_digits(rounding.excess_digits + 8.0) >= 64);
        // Uncancelled terms are a genuine divergence.
        let genuine = project(p.i(3))?
            .divergences
            .into_iter()
            .next()
            .expect("divergent");
        assert!(genuine.cancelled_digits < 1.0);
        assert!(genuine.cancelled_digits < PRECISION_LIMITED_CANCELLATION_DIGITS);
        // Exact cancellation passes with the finite part 1 + 1.
        let exact = project(p.i(-(10_i64.pow(10))))?;
        assert!(exact.divergences.is_empty());
        assert!(p.close(&exact.value, &p.i(2), 90));
        Ok(())
    }
}
