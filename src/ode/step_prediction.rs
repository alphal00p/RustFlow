//! Taylor-tail step proposals for ordinary certified transport.
//!
//! A chart's own coefficients predict the largest step at which the retained
//! tail estimate of [`super::evaluate_taylor`] meets the transport tolerance.
//! The prediction only chooses the first proposal of a chart: every proposal
//! still passes the complete, unchanged acceptance checks (Taylor tail,
//! endpoint and midpoint defects, the certified whole-segment residual bound,
//! conditioning and state admission), and a rejected proposal is halved
//! exactly as under the halving policy.
use crate::ComplexFloat as C;
use symbolica::domains::float::Float;

/// Retained powers in the Taylor tail estimate of `evaluate_taylor`.
pub(crate) const TAIL_TERMS: usize = 6;

/// The predicted tail must stay below this fraction (2^-16) of its budget.
/// The tail check alone would pass at the budget itself, but the endpoint and
/// whole-segment defects carry the derivative of the same tail (about the
/// order times larger) and use the endpoint value for the mixed scale. A tail
/// grows like `r^k` with `k` near the series order, so each extra bit of
/// margin shortens the step by only about `1/k` of a bit: at orders 140-170,
/// 2^-16 costs about 7% of the step length. In cold D186 fits it removed
/// about half of the defect rejections of a quarter budget, and each
/// rejected trial costs roughly ten accepted ones.
const TAIL_BUDGET_LOG2: f64 = -16.0;

/// Bisection steps on log2 of the radius: far below one ulp of an f64 log.
const BISECTION_STEPS: usize = 60;

/// Binary orders of magnitude searched below the cap before giving up.
const SEARCH_BITS: f64 = 4096.0;

/// The f64 log-sum tail model carries rounding errors far below 1e-9 in log2,
/// even for extreme exponents. Backing the final log2 radius off by this much
/// lowers every tail power `k >= 1` by at least as much again, so the MPFR tail
/// that `evaluate_taylor` forms stays inside the predicted budget instead of
/// landing a few ulps above it. The step shrinks by under one part in 10^6.
const ROUNDING_MARGIN_LOG2: f64 = 1e-6;

fn log2_abs(x: &Float) -> Option<f64> {
    let raw = x.as_raw();
    if raw.is_zero() || !raw.is_finite() {
        return None;
    }
    let (mantissa, exponent) = raw.to_f64_exp();
    Some(mantissa.abs().log2() + f64::from(exponent))
}

/// log2 of the Euclidean modulus, `None` for zero.
fn log2_norm(value: &C) -> Option<f64> {
    match (log2_abs(&value.re), log2_abs(&value.im)) {
        (None, None) => None,
        (Some(a), None) | (None, Some(a)) => Some(a),
        (Some(a), Some(b)) => {
            let (high, low) = if a > b { (a, b) } else { (b, a) };
            Some(high + 0.5 * (1.0 + (2.0 * (low - high)).exp2()).log2())
        }
    }
}

/// log2 of sum_k 2^(a_k + k x).
fn log2_tail(terms: &[(f64, f64)], x: f64) -> f64 {
    let high = terms
        .iter()
        .map(|(k, a)| a + k * x)
        .fold(f64::NEG_INFINITY, f64::max);
    if high == f64::NEG_INFINITY {
        return high;
    }
    high + terms
        .iter()
        .map(|(k, a)| (a + k * x - high).exp2())
        .sum::<f64>()
        .log2()
}

/// Largest radius `r <= cap` at which, for every component, the tail estimate
/// `sum |c_k| r^k` over the last [`TAIL_TERMS`] retained powers is at most a
/// `2^TAIL_BUDGET_LOG2` of `tolerance * max(1, |value|)`, with `values` at the
/// chart center.
/// `None` if no prediction is available: then the caller keeps its proposal.
pub(crate) fn tail_radius(
    coefficients: &[Vec<C>],
    values: &[C],
    tolerance: &Float,
    cap: &Float,
) -> Option<Float> {
    let start = coefficients.len().checked_sub(TAIL_TERMS)?;
    // A constant term in the tail never decreases with the radius.
    if start == 0
        || values.is_empty()
        || coefficients[start..]
            .iter()
            .any(|row| row.len() != values.len())
    {
        return None;
    }
    let tolerance = log2_abs(tolerance)?;
    let x_cap = log2_abs(cap)?;
    if !x_cap.is_finite() || !tolerance.is_finite() {
        return None;
    }
    let components = values
        .iter()
        .enumerate()
        .map(|(i, value)| {
            let scale = log2_norm(value).map_or(0.0, |v| v.max(0.0));
            let terms = coefficients[start..]
                .iter()
                .enumerate()
                .filter_map(|(offset, row)| {
                    let magnitude = log2_norm(&row[i])?;
                    magnitude
                        .is_finite()
                        .then_some(((start + offset) as f64, magnitude))
                })
                .collect::<Vec<_>>();
            (terms, tolerance + scale + TAIL_BUDGET_LOG2)
        })
        .filter(|(terms, _)| !terms.is_empty())
        .collect::<Vec<_>>();
    let passes = |x: f64| {
        components
            .iter()
            .all(|(terms, budget)| log2_tail(terms, x) <= *budget)
    };
    if passes(x_cap) {
        return Some(cap.clone());
    }
    // Every tail power is positive, so the tail grows with the radius:
    // bracket the boundary between a passing `low` and a failing `high`.
    let mut high = x_cap;
    let mut width = 1.0;
    let mut low = x_cap - width;
    while !passes(low) {
        high = low;
        width *= 2.0;
        if width > SEARCH_BITS {
            return None;
        }
        low = x_cap - width;
    }
    for _ in 0..BISECTION_STEPS {
        let middle = 0.5 * (low + high);
        if passes(middle) {
            low = middle;
        } else {
            high = middle;
        }
    }
    let low = low - ROUNDING_MARGIN_LOG2;
    let exponent = low.floor();
    let fraction = (low - exponent).exp2();
    if !fraction.is_finite() || exponent.abs() > f64::from(i32::MAX / 2) {
        return None;
    }
    let mut radius = rug::Float::with_val(cap.as_raw().prec(), fraction);
    radius <<= exponent as i32;
    let radius = Float::from_raw(radius);
    (radius.is_finite() && radius > Float::with_val(cap.as_raw().prec(), 0) && radius < *cap)
        .then_some(radius)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Precision;

    /// The tail estimate exactly as `evaluate_taylor` forms it at radius `r`.
    fn tail(p: Precision, coefficients: &[Vec<C>], r: &Float, i: usize) -> Float {
        let h = C::new(r.clone(), p.real(0));
        super::super::evaluate_taylor(p, coefficients, &h).1[i].clone()
    }

    #[test]
    fn geometric_tails_predict_the_largest_passing_radius() -> crate::Result<()> {
        let p = Precision::decimal(60)?;
        // c_k = 2^k (pole at 1/2) and c_k = 3^k i (pole at 1/3).
        let order = 40;
        let coefficients = (0..=order)
            .map(|k| {
                vec![
                    p.powi(&p.i(2), k as i64),
                    p.mul(&p.complex(0, 1), &p.powi(&p.i(3), k as i64)),
                ]
            })
            .collect::<Vec<_>>();
        let values = vec![p.i(1), p.i(5)];
        let tolerance = p.tolerance(20);
        let cap = p.real(1);
        let r = tail_radius(&coefficients, &values, &tolerance, &cap).expect("prediction");
        // The predicted radius passes with the reduced budget, and a
        // slightly larger one already exceeds it: the prediction is tight.
        let reduced = tolerance.clone() * Float::with_val(p.bits, TAIL_BUDGET_LOG2.exp2());
        assert!(tail(p, &coefficients, &r, 0) <= reduced);
        assert!(tail(p, &coefficients, &r, 1) <= reduced.clone() * 5);
        let larger = r.clone() * Float::with_val(p.bits, 1.1);
        assert!(
            tail(p, &coefficients, &larger, 0) > reduced
                || tail(p, &coefficients, &larger, 1) > reduced.clone() * 5
        );
        // The pole at 1/3 binds: the radius lies well inside it.
        assert!(r < p.real(1) / 3);
        Ok(())
    }

    #[test]
    fn caps_zero_tails_and_short_series_are_respected() -> crate::Result<()> {
        let p = Precision::decimal(40)?;
        let tolerance = p.tolerance(10);
        // An entire tail (all zero) gives the cap itself.
        let zero = (0..=12).map(|_| vec![p.zero()]).collect::<Vec<_>>();
        let cap = p.real(3);
        assert_eq!(
            tail_radius(&zero, &[p.i(1)], &tolerance, &cap),
            Some(cap.clone())
        );
        // A tail that already passes at the cap keeps the cap.
        let tiny = (0..=12)
            .map(|k| vec![p.powi(&p.i(10), -(30 + k as i64))])
            .collect::<Vec<_>>();
        assert_eq!(
            tail_radius(&tiny, &[p.i(1)], &tolerance, &cap),
            Some(cap.clone())
        );
        // A series no longer than the tail has a constant term in it.
        let short = (0..TAIL_TERMS).map(|_| vec![p.i(1)]).collect::<Vec<_>>();
        assert_eq!(tail_radius(&short, &[p.i(1)], &tolerance, &cap), None);
        Ok(())
    }

    #[test]
    fn extreme_exponents_stay_in_range() -> crate::Result<()> {
        let p = Precision::decimal(50)?;
        let tolerance = p.tolerance(30);
        // Pole at 1e-300: coefficients 1e300k overflow every f64.
        let order = 30;
        let base = p.powi(&p.i(10), 300);
        let coefficients = (0..=order)
            .map(|k| vec![p.powi(&base, k as i64)])
            .collect::<Vec<_>>();
        let cap = p.powi(&p.i(10), -301).re;
        let r = tail_radius(&coefficients, &[p.i(1)], &tolerance, &cap).expect("prediction");
        assert!(r < cap);
        let reduced = tolerance.clone() * Float::with_val(p.bits, TAIL_BUDGET_LOG2.exp2());
        assert!(tail(p, &coefficients, &r, 0) <= reduced);
        assert!(r > p.powi(&p.i(10), -305).re);
        Ok(())
    }
}
