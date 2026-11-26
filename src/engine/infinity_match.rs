//! Matching on an outer, regular part of an already planned AMF contour.
use crate::{ComplexFloat as C, Error, FlowOptions, Precision, Result, frobenius::FrobeniusBasis};
use symbolica::domains::float::Float;
use symbolica::prelude::*;

/// Cut the original contour at the first crossing of the matching plane.
/// Every skipped point stays in a half-plane at least eight source radii
/// from the origin, so the infinity series stays on its original log branch.
pub(super) fn nearer_point(
    p: Precision,
    start: &C,
    path: &[C],
    outer_source: &Float,
) -> Option<(C, usize)> {
    let radius = outer_source.clone() * 8;
    let axial = |v: &C| {
        if !start.re.is_zero() {
            v.re.clone()
        } else if start.im < p.real(0) {
            -v.im.clone()
        } else {
            v.im.clone()
        }
    };
    let outer = axial(start);
    if outer <= radius.clone() * 8 || (!start.re.is_zero() && !start.im.is_zero()) {
        return None;
    }
    let mut a = start;
    for (index, b) in path.iter().enumerate() {
        let u = axial(b);
        if u > radius {
            a = b;
            continue;
        }
        if u == radius {
            return (index + 1 < path.len() && p.norm(b) < outer).then(|| (b.clone(), index + 1));
        }
        // Choose a dyadic parameter on the exterior side of the crossing.
        // Construct both coordinates exactly to preserve even very narrow
        // guarded detours. If exact construction would require large integer
        // allocations, retain the original contour and matching point.
        let budget = u64::from(p.bits).max(512) * 8;
        let fits = |x: &Float| {
            u64::from(x.prec()) + u64::from(x.as_raw().get_exp().unwrap_or(0).unsigned_abs())
                <= budget
        };
        if ![&a.re, &a.im, &b.re, &b.im, &radius].into_iter().all(fits) {
            return None;
        }
        let ua = axial(a).to_rational();
        let ub = u.to_rational();
        let scale = Rational::from(Integer::from(2).pow(64));
        let units = (((radius.to_rational() - &ub) * &scale) / (ua - &ub)).ceil();
        let fraction = Rational::from(units) / &scale;
        let interpolate = |start: &Float, end: &Float| -> Option<Float> {
            let end = end.to_rational();
            let exact = (start.to_rational() - &end) * &fraction + end;
            let bits = u32::try_from(exact.numerator_ref().significant_bits())
                .ok()?
                .max(p.bits);
            let rounded = exact.to_multi_prec_float(bits);
            (rounded.is_finite() && rounded.to_rational() == exact).then_some(rounded)
        };
        let point = C::new(interpolate(&a.re, &b.re)?, interpolate(&a.im, &b.im)?);
        return (axial(&point) >= radius && p.norm(&point) < outer).then_some((point, index));
    }
    None
}

pub(super) struct MatchingPoints {
    pub(super) start: C,
    reference: C,
    pub(super) first_waypoint: usize,
}

pub(super) fn matching_points(
    p: Precision,
    start: &C,
    path: &[C],
    outer_source: &Float,
) -> Option<MatchingPoints> {
    let (point, first_waypoint) = nearer_point(p, start, path, outer_source)?;
    let (reference, _) = nearer_point(p, start, path, &(outer_source.clone() * 8))?;
    (point != reference).then_some(MatchingPoints {
        start: point,
        reference,
        first_waypoint,
    })
}

fn weighted(p: Precision, matrix: &[Vec<C>], constants: &[C]) -> Vec<C> {
    matrix
        .iter()
        .map(|row| {
            row.iter()
                .zip(constants)
                .fold(p.zero(), |sum, (a, c)| p.add(&sum, &p.mul(a, c)))
        })
        .collect()
}

/// Compare the matched solution at the cut to a second continuation from a
/// distinct point farther out on the very same guarded contour. Keep both
/// nominal error budgets; higher basis precision does not change either.
pub(super) fn check_point(
    original: FrobeniusBasis,
    constants: &[C],
    points: &MatchingPoints,
    regulator: Symbol,
    epsilon: &Rational,
    options: &FlowOptions,
    regenerate: impl FnOnce(Precision, usize) -> Result<FrobeniusBasis>,
) -> Result<Option<Vec<C>>> {
    let Some(bits) = original.precision.bits.checked_add(64) else {
        return Ok(None);
    };
    let Some(order) = options
        .series_order
        .checked_add(16)
        .filter(|n| *n <= crate::series_limits::MAX_ORDER)
    else {
        return Ok(None);
    };
    let nominal_bits = Precision::decimal(options.digits + options.guard_digits)?.bits;
    let transport = Precision::decimal(
        options.digits + options.guard_digits + options.arithmetic_guard_digits,
    )?;
    let local_digits = crate::ode::transport_check_digits(transport, options);
    let high = Precision { bits };
    let matrix_at = |basis: &FrobeniusBasis, point: &C| {
        let p = basis.precision;
        let params = ahash::HashMap::from_iter([(Atom::var(regulator), p.rational(epsilon))]);
        basis.evaluate(&p.div(&p.i(1), point), &params)
    };
    let agrees = |a: &[C], b: &[C], digits| {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| high.close(x, y, digits))
    };
    let check = || -> Result<Option<Vec<C>>> {
        let low = weighted(
            original.precision,
            &matrix_at(&original, &points.start)?,
            constants,
        );
        let reference = weighted(
            original.precision,
            &matrix_at(&original, &points.reference)?,
            constants,
        );
        let exponents: Vec<_> = original
            .columns
            .iter()
            .map(|c| c.exponent.clone())
            .collect();
        drop(original);
        let basis = regenerate(high, order)?;
        if basis.columns.iter().map(|c| &c.exponent).ne(&exponents) {
            return Ok(None);
        }
        let at_cut = matrix_at(&basis, &points.start)?;
        if !agrees(&weighted(high, &at_cut, constants), &low, nominal_bits / 5) {
            return Ok(None);
        }

        // Refining the Frobenius arithmetic can slightly change its numerical
        // basis. Refit at an independent exterior point before comparing the
        // physical solution to the local transport tolerance.
        let at_reference = matrix_at(&basis, &points.reference)?;
        let fitted = crate::numeric::solve(
            high,
            at_reference.clone(),
            reference.iter().map(|x| high.round(x)).collect(),
        )?;
        if !agrees(
            &weighted(high, &at_reference, &fitted),
            &reference,
            local_digits,
        ) || !agrees(&weighted(high, &at_cut, &fitted), &low, local_digits)
        {
            return Ok(None);
        }
        Ok(Some(low))
    };
    match check() {
        Err(
            Error::Accuracy(_)
            | Error::Numerical(_)
            | Error::InsufficientPrecision { .. }
            | Error::Limit(_)
            | Error::Unsupported(_),
        ) => Ok(None),
        result => result,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frobenius::FrobeniusColumn;

    #[test]
    fn a_nearer_match_needs_agreement_and_cannot_hide_cancellation() -> Result<()> {
        let p = Precision::decimal(60)?;
        let points = MatchingPoints {
            start: p.complex(0, -8),
            reference: p.complex(0, -64),
            first_waypoint: 0,
        };
        let opts = FlowOptions::default();
        let eps = Rational::from((1, 160000));
        let regulator = symbol!("amf_anchor_test::eps");
        let column = |p: Precision, value: i64| FrobeniusBasis {
            precision: p,
            columns: vec![FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.i(value)]]],
            }],
        };
        for value in [1, 2] {
            let checked = check_point(
                column(p, 1),
                &[p.i(3)],
                &points,
                regulator,
                &eps,
                &opts,
                |high, order| {
                    assert_eq!(order, opts.series_order + 16);
                    assert_eq!(high.bits, p.bits + 64);
                    Ok(column(high, value))
                },
            )?;
            assert_eq!(checked.is_some(), value == 1);
        }
        // Agreement to the region threshold alone would accept this
        // perturbation. Re-matching at the exterior point exposes it at
        // the unchanged, stricter transport tolerance at the cut.
        let affected = check_point(
            column(p, 1),
            &[p.i(3)],
            &points,
            regulator,
            &eps,
            &opts,
            |hi, _| {
                let mut b = column(hi, 1);
                b.columns[0]
                    .coefficients
                    .push(vec![vec![hi.powi(&hi.i(10), -45)]]);
                Ok(b)
            },
        )?;
        assert!(affected.is_none());
        let result = check_point(
            column(p, 1),
            &[p.i(3)],
            &points,
            regulator,
            &eps,
            &opts,
            |_, _| Err(Error::Cancelled),
        );
        assert!(matches!(result, Err(Error::Cancelled)));
        Ok(())
    }

    #[test]
    fn clips_only_a_guard_dominated_exterior_prefix() -> Result<()> {
        let p = Precision::decimal(80)?;
        let start = p.complex(0, -1000000);
        let waypoint = p.complex(-1, -2);
        let (point, skip) =
            nearer_point(p, &start, std::slice::from_ref(&waypoint), &p.real(10)).unwrap();
        assert_eq!(skip, 0);
        assert!(p.norm(&point) >= p.real(80) && p.norm(&point) < p.real(85));
        assert!(point.im < p.real(0));
        let segment_fraction = p.div(&p.sub(&point, &waypoint), &p.sub(&start, &waypoint));
        assert!(segment_fraction.re > p.real(0) && segment_fraction.re < p.real(1));
        assert!(segment_fraction.im < p.tolerance(70) && segment_fraction.im > -p.tolerance(70));
        assert!(
            nearer_point(p, &start, std::slice::from_ref(&waypoint), &p.real(125000)).is_none()
        );
        assert!(nearer_point(p, &start, &[p.complex(0, -1000)], &p.real(10)).is_none());
        let outer_detour = p.complex(-7145, -14293);
        let path = [outer_detour.clone(), waypoint.clone()];
        let (cut, skip) = nearer_point(p, &start, &path, &p.real(8)).unwrap();
        assert_eq!(skip, 1);
        let ar = outer_detour.re.to_rational();
        let ai = outer_detour.im.to_rational();
        let br = waypoint.re.to_rational();
        let bi = waypoint.im.to_rational();
        assert_eq!(
            (cut.re.to_rational() - &br) * (&ai - &bi),
            (cut.im.to_rational() - &bi) * (&ar - &br)
        );
        assert!(cut.im <= p.real(-64));
        let (on_vertex, skip) =
            nearer_point(p, &start, &[p.complex(3, -64), waypoint], &p.real(8)).unwrap();
        assert_eq!(skip, 1);
        assert_eq!(on_vertex, p.complex(3, -64));
        Ok(())
    }
}
