//! Matching on an outer, regular part of an already planned AMF contour.
//!
//! The infinity series in `1/eta` converges outside the largest pole of the
//! system. A matching point at `ratio` times that radius truncates an order
//! `N` series at about `ratio^-(N+1)`, so the first candidate ratio is sized
//! from the local transport tolerance and the series order. If the check fails
//! there, the match retreats geometrically outward on the same contour before
//! the outer starting point is retained.
use super::streamed_bases::{CheckBasis, StreamedInfinity};
use crate::frobenius::defect::{DefectRows, defect_deficit};
use crate::{ComplexFloat as C, Error, FlowOptions, Precision, Result, frobenius::FrobeniusBasis};
use symbolica::domains::float::Float;
use symbolica::prelude::*;

/// Smallest matching ratio to the outer source radius.
const MINIMUM_RATIO: i64 = 8;
/// Truncation digits demanded beyond the local tolerance when sizing the ratio.
const SIZING_MARGIN_DIGITS: f64 = 6.0;
/// Outward retreats after a failed check of the sized matching point.
pub(super) const MAX_OUTWARD_RETREATS: usize = 4;
/// Radius factor of one outward retreat.
const RETREAT_FACTOR: i64 = 4;
/// Ratio between the reference point and the matching point.
const REFERENCE_FACTOR: i64 = 8;
/// Outer start, in matching radii, that leaves room for the sized nearer
/// match and one outward retreat with a factor of two to spare: each
/// candidate's reference point stays below an eighth of the outer start.
const ROOM_FACTOR: i64 = 2 * 8 * REFERENCE_FACTOR * RETREAT_FACTOR;
/// A farther outer start is chosen only if the sized matching point is at
/// least this many times nearer than the outer start it replaces.
const ROOM_GAIN: i64 = 2;

/// Radius of the nominal outer infinity start in largest poles or guard
/// roots.
pub(super) const NOMINAL_START_FACTOR: i64 = 8;
/// Largest outer-source ratio [`outer_start_radius`] moves an ordinary
/// flow's start out to: a series order too low for its check digits even at
/// this ratio is not chased farther out, where every doubling costs about
/// 1.5 more charts and a decaying component loses relative accuracy under
/// the absolute part of the chart budget.
pub(super) const MAXIMUM_START_RATIO: i64 = 64;

/// Radius of an ordinary flow's outer infinity start: eight times the
/// largest pole or guard root (`maximum`), or, where that is nearer, the
/// matching radius [`matching_ratio`] sizes for `check_digits` at `order`,
/// times the outer source radius (at most [`MAXIMUM_START_RATIO`] of them).
///
/// The start's infinity series of order `order` truncates at about
/// `(source_outer / radius)^(order+1)`, and that error enters every
/// transported value, the boundary constants of the endpoint match and every
/// recursive parent. The per-digit order law sizes a child's order for a
/// matching ratio of [`ORDER_LAW_RATIO`], where no nearer match fits between
/// a start at ratio 8 and the match, so the start carried that order at ratio
/// 8: 76 digits at order 83, 17 short of the 93 check digits. On D2603 the
/// endpoint buckets of 65- and 66-master flows, 1e-54 against an allowed
/// 5e-70, fell with the order, `log10(8)` digits per order (0.72 per working
/// digit at 4/5 order per digit), instead of with the working digits, and
/// eight small-radius samples failed after their retry at more working
/// digits. The start's source-defect check ([`outer_start`]) is unchanged; a
/// nearer match, where one fits, is planned from this start as before.
pub(super) fn outer_start_radius(
    maximum: &Float,
    source_outer: &Float,
    check_digits: u32,
    order: usize,
) -> Float {
    let nominal = maximum.clone() * NOMINAL_START_FACTOR;
    if order == 0 {
        return nominal;
    }
    let ratio = matching_ratio(check_digits, order).min(MAXIMUM_START_RATIO);
    let sized = source_outer.clone() * ratio;
    if sized > nominal { sized } else { nominal }
}

/// The outer infinity start, kept only where the matched solution's source
/// defect, every omitted power included, is within `tolerance`. A movable
/// start retreats outward on its ray by [`RETREAT_FACTOR`], at most
/// [`MAX_OUTWARD_RETREATS`] times, reporting each move; a sealed one, or one
/// still failing after the last retreat, is an accuracy error.
#[allow(clippy::too_many_arguments)]
pub(super) fn outer_start(
    rows: &DefectRows,
    basis: &FrobeniusBasis,
    parameters: &ahash::HashMap<Atom, C>,
    constants: &[C],
    mut start: C,
    movable: bool,
    tolerance: &Float,
    mut moved: impl FnMut(&C, f64) -> Result<()>,
) -> Result<C> {
    let p = basis.precision;
    for outward in 0..=MAX_OUTWARD_RETREATS {
        let deficit = defect_deficit(
            rows,
            basis,
            parameters,
            constants,
            &p.div(&p.i(1), &start),
            tolerance,
        )?;
        if deficit <= 0.0 {
            return Ok(start);
        }
        if !movable || outward == MAX_OUTWARD_RETREATS {
            return Err(Error::Accuracy(format!(
                "the infinity series misses its source equation by {deficit:.1} digits at the outer start"
            )));
        }
        start = C::new(
            start.re.clone() * RETREAT_FACTOR,
            start.im.clone() * RETREAT_FACTOR,
        );
        moved(&start, deficit)?;
    }
    unreachable!("the last retreat returns")
}

/// The local decimal tolerance a nearer match must reproduce: the check
/// digits of the transport that continues from it, at its precision `pt`.
pub(super) fn local_check_digits(pt: Precision, options: &FlowOptions) -> u32 {
    crate::ode::transport_check_digits(pt, options)
}

/// Matching radius over the outer source radius: an order `order` series
/// truncates at about `ratio^-(order+1)`, which must stay
/// [`SIZING_MARGIN_DIGITS`] below `10^-local_digits`; never below 8.
pub(super) fn matching_ratio(local_digits: u32, order: usize) -> i64 {
    if order == 0 {
        return i64::MAX;
    }
    let ratio = 10f64
        .powf((f64::from(local_digits) + SIZING_MARGIN_DIGITS) / order as f64)
        .ceil();
    if ratio.is_finite() && ratio < 1e15 {
        (ratio as i64).max(MINIMUM_RATIO)
    } else {
        i64::MAX
    }
}

/// The matching ratio the series order of a recursive child flow is sized
/// for ([`match_radius_order`]).
pub(crate) const ORDER_LAW_RATIO: f64 = 16.0;

/// The series order at which [`matching_ratio`] places a nearer match of
/// `local_digits` check digits at about [`ORDER_LAW_RATIO`] times the outer
/// source radius: `ceil((local_digits + SIZING_MARGIN_DIGITS) /
/// log10(ORDER_LAW_RATIO))`, 81 at 91 check digits (ratio 16).
///
/// The order of a matched infinity series buys only the matching radius:
/// [`matching_ratio`] sizes the match from whatever order the flow runs at,
/// and the match's defect and nearer checks hold its accuracy at any order.
/// A higher order moves the match nearer (ratio 8 from order 108 on at 91
/// digits), which saves the transport the charts in between, about 1.5
/// charts from ratio 16 to 8, while the streams cost linearly in the order.
pub(crate) fn match_radius_order(local_digits: u32) -> usize {
    let order =
        ((f64::from(local_digits) + SIZING_MARGIN_DIGITS) / ORDER_LAW_RATIO.log10()).ceil();
    if order.is_finite() && order >= 1.0 && order < 1e15 {
        order as usize
    } else {
        usize::MAX
    }
}

/// Cut the original contour at the first crossing of the matching plane at
/// `radius`. Every skipped point stays in a half-plane at least `radius` from
/// the origin, so the infinity series stays on its original log branch.
pub(super) fn nearer_point(
    p: Precision,
    start: &C,
    path: &[C],
    radius: &Float,
) -> Option<(C, usize)> {
    let radius = radius.clone();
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
    pub(super) reference: C,
    pub(super) first_waypoint: usize,
}

fn matching_points(p: Precision, start: &C, path: &[C], radius: &Float) -> Option<MatchingPoints> {
    let (point, first_waypoint) = nearer_point(p, start, path, radius)?;
    let (reference, _) = nearer_point(p, start, path, &(radius.clone() * REFERENCE_FACTOR))?;
    (point != reference).then_some(MatchingPoints {
        start: point,
        reference,
        first_waypoint,
    })
}

/// The radius, farther out on the ray of `start`, from which the nearer
/// match at the sized `ratio` and one outward retreat fit
/// ([`ROOM_FACTOR`] matching radii), when no candidate of
/// [`matching_candidates`] fits from `start` on `path`, at the sized or a
/// lowered ratio, although `start` lies at least [`ROOM_GAIN`] matching radii
/// out: a match planned from that radius would skip the exterior transport
/// from `start` inward. `None` when a candidate fits from `start`, when
/// `start` is nearer than [`ROOM_GAIN`] matching radii or not inside the
/// moved radius, or on overflow.
///
/// Only the candidates are planned from the moved radius. The outer start
/// itself, its source-defect check and its path stay as they are, and when no
/// candidate is accepted the transport starts there: the absolute part of
/// the chart budget, `tolerance * max(1, |y_i|)`, is a larger relative error
/// for a decaying component farther out.
pub(super) fn matching_room(
    p: Precision,
    start: &C,
    path: &[C],
    outer_source: &Float,
    ratio: i64,
) -> Option<Float> {
    if !matching_candidates(p, start, path, outer_source, ratio).is_empty() {
        return None;
    }
    let ratio = ratio.max(MINIMUM_RATIO);
    let outer = p.norm(start);
    let worthwhile = outer_source.clone() * ROOM_GAIN.checked_mul(ratio)?;
    let room = outer_source.clone() * ROOM_FACTOR.checked_mul(ratio)?;
    (outer >= worthwhile && outer < room && room.is_finite()).then_some(room)
}

/// The candidates planned from the moved radius of [`matching_room`] that
/// are worth taking from the unmoved `start`: the sized match, and a retreat
/// whose matching point lies nearer than `1 / ROOM_GAIN` of the way out.
///
/// The moved radius admits the sized match and one retreat, at `ratio` and
/// `RETREAT_FACTOR * ratio` outer source radii, whatever the unmoved start.
/// The window of [`matching_room`] puts the sized match about `ROOM_GAIN`
/// times nearer than the start or more. For a start within `ROOM_GAIN *
/// RETREAT_FACTOR * ratio` radii the retreat lies within a factor
/// `ROOM_GAIN` of the start or beyond it. Accepting it would transport from
/// hardly nearer, or from farther out, than without the room, where the
/// absolute part of the chart budget is a larger relative error for a
/// decaying component: such a retreat is dropped, and without the sized
/// match the transport starts at the unmoved start.
pub(super) fn gaining_candidates(
    p: Precision,
    start: &C,
    moved: Vec<MatchingPoints>,
) -> Vec<MatchingPoints> {
    let outer = p.norm(start);
    moved
        .into_iter()
        .enumerate()
        .filter(|(index, candidate)| *index == 0 || p.norm(&candidate.start) * ROOM_GAIN < outer)
        .map(|(_, candidate)| candidate)
        .collect()
}

/// Candidate matching points, nearest first: the sized ratio (at least 8,
/// lowered if its reference point would leave the guard-dominated exterior
/// prefix of the contour, where both points stay below one eighth of the
/// outer start), then up to [`MAX_OUTWARD_RETREATS`] radii, each
/// [`RETREAT_FACTOR`] times farther out, that still fit.
pub(super) fn matching_candidates(
    p: Precision,
    start: &C,
    path: &[C],
    outer_source: &Float,
    ratio: i64,
) -> Vec<MatchingPoints> {
    // Largest ratio whose reference radius stays below outer / 8.
    let outer = p.norm(start);
    let cap = (outer / (outer_source.clone() * (8 * REFERENCE_FACTOR))).to_f64();
    let mut ratio = ratio.max(MINIMUM_RATIO);
    if cap.is_nan() || ratio as f64 >= cap {
        // Halve the cap to keep the reference strictly inside it.
        let halved = (cap / 2.0).floor();
        ratio = if halved.is_finite() && halved >= MINIMUM_RATIO as f64 {
            halved.min(1e15) as i64
        } else {
            MINIMUM_RATIO
        };
    }
    let mut candidates = Vec::new();
    for _ in 0..=MAX_OUTWARD_RETREATS {
        match matching_points(p, start, path, &(outer_source.clone() * ratio)) {
            Some(points) => candidates.push(points),
            None => break,
        }
        match ratio.checked_mul(RETREAT_FACTOR) {
            Some(next) if (next as f64) < cap => ratio = next,
            _ => break,
        }
    }
    candidates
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

/// A checked nearer match: the candidate index and the solution there.
pub(super) struct Matched {
    pub(super) index: usize,
    pub(super) values: Vec<C>,
}

/// The points at which [`check_point_at`] reads its regenerated basis: the
/// coordinates `z = 1/eta` of each candidate's start and reference, in
/// candidate order, evaluated at `w` with `parameters`.
pub(super) struct CheckPoints<'a> {
    pub(super) z: &'a [C],
    pub(super) w: Precision,
    pub(super) parameters: &'a ahash::HashMap<Atom, C>,
}

/// The nearer-match candidates the outer basis and the regenerated check
/// basis are first streamed to. A later candidate is read only when every
/// earlier one was rejected; both bases then stream again, to all the
/// remaining candidates, with the same recurrences and so the same values.
/// Every check of the D187 fits accepts its first candidate, while each
/// streamed candidate costs two point sums and a source-defect sum per
/// coefficient in both bases.
pub(super) const STREAMED_CANDIDATES: usize = 1;

/// Compare the matched solution at a cut to a second continuation from a
/// distinct point farther out on the very same guarded contour. Keep both
/// nominal error budgets; higher basis precision does not change either.
///
/// Candidates are tried nearest first against one refined basis. Both bases
/// are evaluated with at least `working` precision (the transport precision),
/// so rounding in the series sums never consumes the tolerance digits and the
/// accepted values carry the transport precision.
///
/// With the source `rows` (in `u = 1/eta`), a candidate is also accepted
/// only if the matched solution's source defect there, every omitted power
/// included, stays within the local tolerance: a gap series agrees with
/// its longer truncation and is still wrong.
///
/// `regenerate(high, order, points)` builds the refined basis; it may hold
/// only its values at the stated `points`, the only ones the check reads.
/// It is called for the first [`STREAMED_CANDIDATES`] candidates and, when
/// they are all rejected, for the remaining ones (a full basis serves all).
/// `original` is the infinity basis, or its values streamed at the
/// candidates' points at [`check_precision`]; `rest(index)` gives the basis
/// for the candidates from `index` on when the streamed one holds fewer.
#[allow(clippy::too_many_arguments)]
pub(super) fn check_point_at(
    original: impl Into<OuterBasis>,
    constants: &[C],
    candidates: &[MatchingPoints],
    working: Precision,
    regulator: Symbol,
    epsilon: &Rational,
    options: &FlowOptions,
    rows: Option<&DefectRows>,
    mut regenerate: impl FnMut(Precision, usize, &CheckPoints<'_>) -> Result<CheckBasis>,
    rest: impl FnOnce(usize) -> Result<OuterBasis>,
) -> Result<Option<Matched>> {
    if candidates.is_empty() {
        return Ok(None);
    }
    let mut original = original.into();
    let Some(w) = check_precision(original.precision(), working) else {
        return Ok(None);
    };
    let bits = original.precision().bits + 64;
    let Some(order) = options
        .series_order
        .checked_add(16)
        .filter(|n| *n <= crate::series_limits::MAX_ORDER)
    else {
        return Ok(None);
    };
    let nominal_bits = Precision::decimal(options.digits + options.guard_digits)?.bits;
    let local_digits = local_check_digits(working, options);
    let high = Precision { bits };
    let params = check_parameters(w, regulator, epsilon);
    let agrees = |a: &[C], b: &[C], digits| {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| w.close(x, y, digits))
    };
    if let OuterBasis::Full(basis) = &mut original {
        basis.precision = w;
    }
    let matrix_at = |original: &OuterBasis, index: usize, reference: bool, point: &C| match original {
        OuterBasis::Full(basis) => basis.evaluate(&w.div(&w.i(1), point), &params),
        OuterBasis::Streamed(streamed) => streamed.digest.matrix(
            streamed
                .candidate_point(index, reference)
                .ok_or_else(|| Error::Numerical("a nearer candidate was not streamed".into()))?,
        ),
    };
    let check = || -> Result<Option<Matched>> {
        let exponents: Vec<_> = original.exponents().cloned().collect();
        let z = candidates
            .iter()
            .flat_map(|points| {
                [
                    w.div(&w.i(1), &points.start),
                    w.div(&w.i(1), &points.reference),
                ]
            })
            .collect::<Vec<_>>();
        let mut rest = Some(rest);
        // The regenerated basis and the candidates it holds.
        let mut regenerated: Option<(std::ops::Range<usize>, CheckBasis)> = None;
        for (index, points) in candidates.iter().enumerate() {
            if let OuterBasis::Streamed(streamed) = &original
                && !streamed.candidates.contains(&index)
            {
                let rest = rest
                    .take()
                    .ok_or_else(|| Error::Numerical("nearer candidates streamed twice".into()))?;
                original = rest(index)?;
                if let OuterBasis::Full(basis) = &mut original {
                    basis.precision = w;
                }
                if original.exponents().ne(exponents.iter()) {
                    return Ok(None);
                }
            }
            if !regenerated
                .as_ref()
                .is_some_and(|(held, _)| held.contains(&index))
            {
                let end = if index == 0 {
                    STREAMED_CANDIDATES.clamp(1, candidates.len())
                } else {
                    candidates.len()
                };
                let mut basis = regenerate(
                    high,
                    order,
                    &CheckPoints {
                        z: &z[2 * index..2 * end],
                        w,
                        parameters: &params,
                    },
                )?;
                if basis.exponents().into_iter().ne(&exponents) {
                    return Ok(None);
                }
                let held = match &mut basis {
                    CheckBasis::Full { basis, .. } => {
                        basis.precision = w;
                        0..candidates.len()
                    }
                    CheckBasis::Points { .. } => index..end,
                };
                regenerated = Some((held, basis));
            }
            let (held, basis) = regenerated.as_ref().expect("the regenerated basis");
            let regenerated_at = |i: usize| basis.matrix(i - 2 * held.start, &z[i], &params);
            let low = weighted(w, &matrix_at(&original, index, false, &points.start)?, constants);
            let at_cut = regenerated_at(2 * index)?;
            if !agrees(&weighted(w, &at_cut, constants), &low, nominal_bits / 5) {
                continue;
            }
            // Refining the Frobenius arithmetic can slightly change its
            // numerical basis. Refit at an independent exterior point before
            // comparing the physical solution to the local transport tolerance.
            if let Some(rows) = rows
                && match &original {
                    OuterBasis::Full(basis) => defect_deficit(
                        rows,
                        basis,
                        &params,
                        constants,
                        &w.div(&w.i(1), &points.start),
                        &w.tolerance(local_digits),
                    )?,
                    OuterBasis::Streamed(streamed) => streamed
                        .digest
                        .defect(
                            streamed.candidate_defect(index).ok_or_else(|| {
                                Error::Numerical("a nearer candidate was not streamed".into())
                            })?,
                            rows,
                            constants,
                            &w.tolerance(local_digits),
                        )?
                        .deficit()?,
                } > 0.0
            {
                continue;
            }
            let reference = weighted(w, &matrix_at(&original, index, true, &points.reference)?, constants);
            let at_reference = regenerated_at(2 * index + 1)?;
            let fitted = crate::numeric::solve(w, at_reference.clone(), reference.clone())?;
            if agrees(
                &weighted(w, &at_reference, &fitted),
                &reference,
                local_digits,
            ) && agrees(&weighted(w, &at_cut, &fitted), &low, local_digits)
            {
                return Ok(Some(Matched { index, values: low }));
            }
        }
        Ok(None)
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

/// The precision a nearer match checks a basis of `original` precision at:
/// 64 bits more, and at least the `working` (transport) precision. `None`
/// when the check is not run.
pub(super) fn check_precision(original: Precision, working: Precision) -> Option<Precision> {
    let bits = original.bits.checked_add(64)?;
    Some(Precision {
        bits: bits.max(working.bits),
    })
}

/// The flow parameters at the check precision `w`.
pub(super) fn check_parameters(
    w: Precision,
    regulator: Symbol,
    epsilon: &Rational,
) -> ahash::HashMap<Atom, C> {
    ahash::HashMap::from_iter([(Atom::var(regulator), w.rational(epsilon))])
}

/// The infinity basis a nearer match reads: the full basis, or its values
/// streamed at the candidates' points ([`StreamedInfinity`] with its
/// candidate requests).
pub(super) enum OuterBasis {
    Full(FrobeniusBasis),
    Streamed(StreamedInfinity),
}

impl From<FrobeniusBasis> for OuterBasis {
    fn from(basis: FrobeniusBasis) -> Self {
        Self::Full(basis)
    }
}

impl OuterBasis {
    fn precision(&self) -> Precision {
        match self {
            Self::Full(basis) => basis.precision,
            Self::Streamed(streamed) => streamed.precision,
        }
    }

    fn exponents(&self) -> Box<dyn Iterator<Item = &Atom> + '_> {
        match self {
            Self::Full(basis) => Box::new(basis.columns.iter().map(|c| &c.exponent)),
            Self::Streamed(streamed) => Box::new(streamed.exponents.iter()),
        }
    }
}

/// [`check_point_at`] with a full regenerated basis.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub(super) fn check_point(
    original: FrobeniusBasis,
    constants: &[C],
    candidates: &[MatchingPoints],
    working: Precision,
    regulator: Symbol,
    epsilon: &Rational,
    options: &FlowOptions,
    rows: Option<&DefectRows>,
    mut regenerate: impl FnMut(Precision, usize) -> Result<FrobeniusBasis>,
) -> Result<Option<Matched>> {
    check_point_at(
        original,
        constants,
        candidates,
        working,
        regulator,
        epsilon,
        options,
        rows,
        |high, order, _| regenerate(high, order).map(|basis| CheckBasis::Full { basis, _charge: None }),
        |_| Err(Error::Numerical("a full outer basis holds every candidate".into())),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frobenius::FrobeniusColumn;

    /// An ordinary flow's outer start is where its order meets the check
    /// digits: at the order law's ratio 16 (order 83 at 93 check digits) its
    /// truncation, 6 digits below the check digits there, is 25 digits below
    /// the 8^-84 of a start at eight outer source radii. A guard root farther
    /// out keeps eight times that root, and an order too low for its check
    /// digits moves the start at most 64 source radii out.
    #[test]
    fn the_outer_start_is_sized_for_the_check_digits_at_the_flow_order() -> Result<()> {
        let p = Precision::decimal(60)?;
        let source = p.real(3);
        let radius = |maximum: i64, digits: u32, order: usize| {
            outer_start_radius(&p.real(maximum), &source, digits, order).to_f64()
        };
        let order = match_radius_order(93);
        assert_eq!(order, 83);
        assert_eq!(matching_ratio(93, order), 16);
        assert_eq!(radius(3, 93, order), 48.0);
        let truncation = |ratio: f64| -((order + 1) as f64) * ratio.log10();
        assert!(truncation(16.0) <= -99.0);
        assert!(truncation(8.0) > -76.0 && truncation(8.0) < -75.0);
        // At ratio 8 or nearer, the nominal start is kept.
        assert_eq!(radius(3, 93, 120), 24.0);
        assert_eq!(radius(3, 0, 83), 24.0);
        // A guard root at 32 keeps a start at 256.
        assert_eq!(radius(32, 93, order), 256.0);
        // Too low an order is not chased beyond 64 source radii.
        assert_eq!(matching_ratio(93, 20), 89_126);
        assert_eq!(radius(3, 93, 20), 192.0);
        // No series order, no sizing.
        assert_eq!(radius(3, 93, 0), 24.0);
        Ok(())
    }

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
                std::slice::from_ref(&points),
                p,
                regulator,
                &eps,
                &opts,
                None,
                |high, order| {
                    assert_eq!(order, opts.series_order + 16);
                    assert_eq!(high.bits, p.bits + 64);
                    Ok(column(high, value))
                },
            )?;
            assert_eq!(checked.map(|m| m.index), (value == 1).then_some(0));
        }
        // Agreement to the region threshold alone would accept this
        // perturbation. Re-matching at the exterior point exposes it at
        // the unchanged, stricter transport tolerance at the cut.
        let affected = check_point(
            column(p, 1),
            &[p.i(3)],
            std::slice::from_ref(&points),
            p,
            regulator,
            &eps,
            &opts,
            None,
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
            std::slice::from_ref(&points),
            p,
            regulator,
            &eps,
            &opts,
            None,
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
            nearer_point(p, &start, std::slice::from_ref(&waypoint), &p.real(80)).unwrap();
        assert_eq!(skip, 0);
        assert!(p.norm(&point) >= p.real(80) && p.norm(&point) < p.real(85));
        assert!(point.im < p.real(0));
        let segment_fraction = p.div(&p.sub(&point, &waypoint), &p.sub(&start, &waypoint));
        assert!(segment_fraction.re > p.real(0) && segment_fraction.re < p.real(1));
        assert!(segment_fraction.im < p.tolerance(70) && segment_fraction.im > -p.tolerance(70));
        assert!(
            nearer_point(p, &start, std::slice::from_ref(&waypoint), &p.real(1000000)).is_none()
        );
        assert!(nearer_point(p, &start, &[p.complex(0, -1000)], &p.real(80)).is_none());
        let outer_detour = p.complex(-7145, -14293);
        let path = [outer_detour.clone(), waypoint.clone()];
        let (cut, skip) = nearer_point(p, &start, &path, &p.real(64)).unwrap();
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
            nearer_point(p, &start, &[p.complex(3, -64), waypoint], &p.real(64)).unwrap();
        assert_eq!(skip, 1);
        assert_eq!(on_vertex, p.complex(3, -64));
        Ok(())
    }
    #[test]
    fn the_match_radius_order_sizes_the_match_at_the_law_ratio() {
        // The production narrow grids: 91 and 93 check digits.
        assert_eq!(match_radius_order(91), 81);
        assert_eq!(matching_ratio(91, 81), 16);
        assert_eq!(match_radius_order(93), 83);
        assert_eq!(matching_ratio(93, 83), 16);
        // The per-digit law's order 112 sits at the smallest ratio.
        assert_eq!(matching_ratio(91, 112), MINIMUM_RATIO);
        for digits in 1..=2000 {
            let order = match_radius_order(digits);
            // At most the law ratio, and one order fewer would exceed it.
            assert!(matching_ratio(digits, order) <= ORDER_LAW_RATIO as i64, "{digits}");
            assert!(order == 1 || matching_ratio(digits, order - 1) > ORDER_LAW_RATIO as i64);
            assert!(order >= match_radius_order(digits.saturating_sub(1)));
        }
    }
    #[test]
    fn the_matching_ratio_follows_the_local_tolerance_and_order() {
        // 114 local digits at order 80 need 10^(120/80) = 31.6 -> 32.
        assert_eq!(matching_ratio(114, 80), 32);
        assert_eq!(matching_ratio(28, 80), 8);
        assert_eq!(matching_ratio(54, 50), 16);
        assert_eq!(matching_ratio(0, 0), i64::MAX);
        assert_eq!(matching_ratio(10_000, 1), i64::MAX);
        let opts = FlowOptions {
            digits: 20,
            guard_digits: 104,
            ..Default::default()
        };
        assert_eq!(
            local_check_digits(Precision::decimal(124).unwrap(), &opts),
            114
        );
        // The check follows the transport's own precision: 20 digits with no
        // guard check 28 digits at a 40-digit transport, not the 17 that
        // the evaluation precision alone would afford.
        let plain = FlowOptions {
            digits: 20,
            guard_digits: 0,
            ..Default::default()
        };
        assert_eq!(
            local_check_digits(Precision::decimal(40).unwrap(), &plain),
            28
        );
        assert!(local_check_digits(Precision::decimal(20).unwrap(), &plain) < 28);
    }

    #[test]
    fn candidates_retreat_geometrically_inside_the_exterior_prefix() -> Result<()> {
        let p = Precision::decimal(80)?;
        let start = p.complex(0, -1_000_000);
        let path = [p.complex(-1, -2)];
        let radii = |os: i64, ratio: i64| {
            matching_candidates(p, &start, &path, &p.real(os), ratio)
                .iter()
                .map(|c| {
                    let r = p.norm(&c.start).to_f64().round() as i64;
                    assert_eq!(p.norm(&c.reference).to_f64().round() as i64, 8 * r);
                    r
                })
                .collect::<Vec<_>>()
        };
        // References stay below 1e6 / 8: ratios below 15625 for os = 1.
        assert_eq!(radii(1, 32), [32, 128, 512, 2048, 8192]);
        assert_eq!(radii(1, 3), [8, 32, 128, 512, 2048]);
        assert_eq!(radii(100, 32), [3200, 12800]);
        // A sized ratio beyond the prefix is lowered to half its cap.
        assert_eq!(radii(1, 1 << 40), [7812]);
        assert_eq!(radii(1, i64::MAX), [7812]);
        // Without room for ratio 8 there is no nearer match.
        assert!(radii(3000, 32).is_empty());
        Ok(())
    }

    #[test]
    fn a_start_without_room_moves_out_until_the_sized_match_and_a_retreat_fit() -> Result<()> {
        let p = Precision::decimal(80)?;
        let path = [p.complex(-1, -2)];
        let os = p.real(3000);
        // 1e6 is 333 outer source radii out: ratio 8 needs 512, so no
        // candidate fits, but a match at 8 radii would skip a factor 41.
        let start = p.complex(0, -1_000_000);
        assert!(matching_candidates(p, &start, &path, &os, 8).is_empty());
        let room = matching_room(p, &start, &path, &os, 8).expect("room");
        assert_eq!(room, p.real(3000 * 512 * 8));
        let moved = C::new(p.real(0), -room);
        let radii = matching_candidates(p, &moved, &path, &os, 8)
            .iter()
            .map(|c| p.norm(&c.start).to_f64().round() as i64)
            .collect::<Vec<_>>();
        assert_eq!(radii, [24_000, 96_000]);
        // A start that already fits a candidate, or that a match could not
        // bring a factor 2 nearer, stays where it is; so does an overflow.
        assert!(matching_room(p, &p.complex(0, -2_000_000), &path, &p.real(1), 8).is_none());
        assert!(matching_room(p, &p.complex(0, -40_000), &path, &os, 8).is_none());
        assert!(matching_room(p, &start, &path, &os, i64::MAX).is_none());
        Ok(())
    }

    /// Every outer start in the room window, `[2, 512)` matching radii
    /// without a candidate at the sized or a lowered ratio, plans its
    /// candidates from 512 matching radii; any other start keeps its own.
    #[test]
    fn the_room_moves_only_starts_without_any_candidate() -> Result<()> {
        let p = Precision::decimal(80)?;
        let path = [p.complex(-1, -2)];
        let os = p.real(1);
        let radii = |start: &C, ratio: i64| {
            matching_candidates(p, start, &path, &os, ratio)
                .iter()
                .map(|c| p.norm(&c.start).to_f64().round() as i64)
                .collect::<Vec<_>>()
        };
        for ratio in [8_i64, 16, 22] {
            for outer in [
                8_i64, 15, 16, 17, 100, 511, 512, 513, 600, 1000, 1024, 1025, 1408, 1409, 3000,
                8192, 20000,
            ] {
                let start = p.complex(0, -outer);
                let fitting = radii(&start, ratio);
                let room = matching_room(p, &start, &path, &os, ratio);
                let window = fitting.is_empty() && outer >= 2 * ratio && outer < 512 * ratio;
                assert_eq!(room.is_some(), window, "ratio {ratio} outer {outer}: {fitting:?}");
                if let Some(room) = room {
                    assert_eq!(room, p.real(512 * ratio));
                    let moved = C::new(p.real(0), -room);
                    assert_eq!(radii(&moved, ratio), [ratio, 4 * ratio]);
                    assert!(matching_room(p, &moved, &path, &os, ratio).is_none());
                }
            }
        }
        // A lowered-ratio candidate is kept: ratio 22 at 1408 matches at 11,
        // and ratio 16 at 513 to 1024 at 8.
        assert_eq!(radii(&p.complex(0, -1408), 22), [11]);
        assert!(matching_room(p, &p.complex(0, -1408), &path, &os, 22).is_none());
        assert!(matching_room(p, &p.complex(0, -600), &path, &os, 16).is_none());
        Ok(())
    }

    #[test]
    fn a_failed_nearer_match_retreats_outward_and_retains_the_start_otherwise() -> Result<()> {
        let p = Precision::decimal(60)?;
        let opts = FlowOptions::default();
        let eps = Rational::from((1, 160000));
        let regulator = symbol!("amf_anchor_test::eps");
        let strict = local_check_digits(p, &opts)
            .max(Precision::decimal(opts.digits + opts.guard_digits)?.bits / 5);
        let candidates = (1..=5)
            .map(|k| {
                let r = 10_i64.pow(k);
                MatchingPoints {
                    start: p.complex(0, -r),
                    reference: p.complex(0, -8 * r),
                    first_waypoint: k as usize,
                }
            })
            .collect::<Vec<_>>();
        let basis = |p: Precision, perturbation: Option<usize>| {
            let mut coefficients = vec![vec![vec![p.i(1)]]];
            if let Some(power) = perturbation {
                coefficients.resize(power + 1, vec![vec![p.zero()]]);
                coefficients[power] = vec![vec![p.i(1)]];
            }
            FrobeniusBasis {
                precision: p,
                columns: vec![FrobeniusColumn {
                    exponent: Atom::num(0),
                    coefficients,
                }],
            }
        };
        // The refined basis differs by z^m: 10^(-km) at radius 10^k. It
        // fails at radii 10 and 100 and agrees from radius 1000 on.
        let m = strict as usize / 3 + 2;
        assert!(2 * m < strict as usize && 3 * m > strict as usize + 2);
        let matched = check_point(
            basis(p, None),
            &[p.i(3)],
            &candidates,
            p,
            regulator,
            &eps,
            &opts,
            None,
            |high, _| Ok(basis(high, Some(m))),
        )?
        .unwrap();
        assert_eq!(matched.index, 2);
        assert!(p.close(&matched.values[0], &p.i(3), 50));
        // A difference at power one fails every candidate.
        let retained = check_point(
            basis(p, None),
            &[p.i(3)],
            &candidates,
            p,
            regulator,
            &eps,
            &opts,
            None,
            |high, _| Ok(basis(high, Some(1))),
        )?;
        assert!(retained.is_none());
        // Values come back at the working precision when it is higher.
        let working = Precision::decimal(200)?;
        let matched = check_point(
            basis(p, None),
            &[p.i(3)],
            &candidates,
            working,
            regulator,
            &eps,
            &opts,
            None,
            |high, _| Ok(basis(high, None)),
        )?
        .unwrap();
        assert_eq!(matched.index, 0);
        assert!(matched.values[0].re.prec() >= working.bits);
        Ok(())
    }

    /// The reciprocal gap series: y = (1 + 9^96 (1+eta)^-96, 1), i.e.
    /// A_12 = -96 9^96 / (1+eta)^97. At infinity the order-80 basis is the
    /// identity; at the outer start |eta| = 8 the omitted u^96 is a factor
    /// (9/8)^96 too large, four times farther out it is negligible.
    #[test]
    fn a_gap_series_at_infinity_fails_its_source_defect_until_far_enough_out() -> Result<()> {
        let p = Precision::decimal(80)?;
        let eta = symbol!("amf_gap_test::eta");
        let regulator = symbol!("amf_gap_test::eps");
        let system = crate::DifferentialSystem {
            variable: eta,
            matrix: vec![
                vec![
                    Atom::num(0),
                    Atom::parse(
                        "-96*9^96/(1+amf_gap_test::eta)^97",
                        "amf_gap_test",
                        Default::default(),
                    )
                    .unwrap(),
                ],
                vec![Atom::num(0), Atom::num(0)],
            ],
        };
        let eps = Rational::from((1, 160000));
        let parameters = ahash::HashMap::from_iter([(Atom::var(regulator), p.rational(&eps))]);
        let compiled = system.compile(p, &parameters)?;
        let rows = DefectRows::at_infinity(p, &compiled.polynomial_rows);
        let context = crate::RunContext::default();
        let prepared = system
            .invert_variable(symbol!("amf_gap_test::u"))
            .prepare_frobenius(&context)?;
        let basis = prepared.evaluate(p, &parameters, 80, &context)?;
        // The infinity constants are (1, 1).
        let constants = [p.i(1), p.i(1)];
        let deficit = |radius: i64| {
            defect_deficit(
                &rows,
                &basis,
                &parameters,
                &constants,
                &p.div(&p.i(1), &p.complex(0, -radius)),
                &p.tolerance(28),
            )
            .unwrap()
        };
        assert!(deficit(8) > 20.0, "{}", deficit(8));
        assert!(deficit(32) <= 0.0, "{}", deficit(32));
        // A nearer match whose longer truncation agrees is still rejected
        // by the defect until the candidate lies far enough out.
        let opts = FlowOptions {
            series_order: 80,
            ..Default::default()
        };
        let candidates = [8i64, 32]
            .iter()
            .map(|&r| MatchingPoints {
                start: p.complex(0, -r),
                reference: p.complex(0, -8 * r),
                first_waypoint: 0,
            })
            .collect::<Vec<_>>();
        let regenerate = |high: Precision, _| prepared.evaluate(high, &parameters, 80, &context);
        let without = check_point(
            basis.clone(),
            &constants,
            &candidates,
            p,
            regulator,
            &eps,
            &opts,
            None,
            regenerate,
        )?;
        assert_eq!(without.map(|m| m.index), Some(0));
        let with = check_point(
            basis.clone(),
            &constants,
            &candidates,
            p,
            regulator,
            &eps,
            &opts,
            Some(&rows),
            |high: Precision, _| prepared.evaluate(high, &parameters, 80, &context),
        )?;
        assert_eq!(with.map(|m| m.index), Some(1));
        // A regenerated basis streamed to the candidate points decides alike.
        // The first candidate's points stream first, the remaining ones only
        // once it is rejected.
        for (rows, expected) in [(None, 0), (Some(&rows), 1)] {
            let mut streams = Vec::new();
            let streamed = check_point_at(
                basis.clone(),
                &constants,
                &candidates,
                p,
                regulator,
                &eps,
                &opts,
                rows,
                |high, order, points| {
                    streams.push(points.z.len());
                    Ok(super::super::streamed_bases::stream_points(
                        &prepared,
                        high,
                        &parameters,
                        order.min(80),
                        &context,
                        points.z,
                        points.w,
                        points.parameters,
                        |_| Ok(()),
                    )?
                    .expect("imaginary candidate points stream"))
                },
                |_| Err(Error::Numerical("a full outer basis holds every candidate".into())),
            )?;
            assert_eq!(streamed.map(|m| m.index), Some(expected));
            assert_eq!(
                streams,
                if expected == 0 {
                    vec![2 * STREAMED_CANDIDATES]
                } else {
                    vec![2 * STREAMED_CANDIDATES, 2 * (candidates.len() - STREAMED_CANDIDATES)]
                }
            );
        }
        // The infinity basis itself streamed to the outer start and to the
        // candidates: the same values there, the same source defect at the
        // start, and the same decisions and values.
        let start = p.complex(0, -8);
        let exponents = basis
            .columns
            .iter()
            .map(|c| c.exponent.clone())
            .collect::<Vec<_>>();
        let retention = crate::frobenius::stream::Retention {
            dense: vec![0; exponents.len()],
            rows: vec![Vec::new(); exponents.len()],
            exponents,
        };
        let points = |with_start: bool, streamed: std::ops::Range<usize>| {
            super::super::streamed_bases::InfinityPoints {
                start: with_start.then_some(&start),
                parameters: &parameters,
                candidates: &candidates,
                streamed,
                check: check_precision(p, p).map(|w| (w, check_parameters(w, regulator, &eps))),
                top: rows.top_orders(),
            }
        };
        for check_rows in [None, Some(&rows)] {
            let (_, outer) = super::super::streamed_bases::stream_infinity(
                &prepared,
                p,
                &parameters,
                80,
                &context,
                &retention,
                &points(true, 0..STREAMED_CANDIDATES),
                |_| Ok(()),
            )?
            .expect("imaginary points stream");
            assert_eq!(outer.candidates, 0..STREAMED_CANDIDATES);
            assert_eq!(
                format!("{:?}", outer.digest.matrix(0)?),
                format!("{:?}", basis.evaluate(&p.div(&p.i(1), &start), &parameters)?)
            );
            let at_start = outer
                .digest
                .defect(0, &rows, &constants, &p.tolerance(28))?
                .deficit()?;
            assert!(at_start > 20.0, "{at_start}");
            let full = check_point(
                basis.clone(),
                &constants,
                &candidates,
                p,
                regulator,
                &eps,
                &opts,
                check_rows,
                |high, _| prepared.evaluate(high, &parameters, 80, &context),
            )?;
            // A rejected first candidate streams the basis again to the rest.
            let mut rests = 0;
            let streamed = check_point_at(
                OuterBasis::Streamed(outer),
                &constants,
                &candidates,
                p,
                regulator,
                &eps,
                &opts,
                check_rows,
                |high, _, _| {
                    prepared
                        .evaluate(high, &parameters, 80, &context)
                        .map(|basis| CheckBasis::Full { basis, _charge: None })
                },
                |index| {
                    rests += 1;
                    let rest = super::super::streamed_bases::stream_candidates(
                        &prepared,
                        p,
                        &parameters,
                        80,
                        &context,
                        &retention.exponents,
                        &points(false, index..candidates.len()),
                        |_| Ok(()),
                    )?
                    .expect("imaginary points stream");
                    assert_eq!(rest.candidates, index..candidates.len());
                    Ok(OuterBasis::Streamed(rest))
                },
            )?;
            assert_eq!(rests, usize::from(check_rows.is_some()));
            assert!(full.is_some());
            assert_eq!(
                format!("{:?}", streamed.map(|m| (m.index, m.values))),
                format!("{:?}", full.map(|m| (m.index, m.values)))
            );
        }
        // The outer start: a sealed start at |eta| = 8 is an accuracy error,
        // a movable one retreats once, to 32, and is kept there.
        let tolerance = p.tolerance(28);
        let sealed = outer_start(
            &rows,
            &basis,
            &parameters,
            &constants,
            p.complex(0, -8),
            false,
            &tolerance,
            |_, _| unreachable!("a sealed start never moves"),
        );
        assert!(matches!(sealed, Err(Error::Accuracy(_))), "{sealed:?}");
        let mut moves = 0;
        let start = outer_start(
            &rows,
            &basis,
            &parameters,
            &constants,
            p.complex(0, -8),
            true,
            &tolerance,
            |_, deficit| {
                assert!(deficit > 20.0);
                moves += 1;
                Ok(())
            },
        )?;
        assert_eq!(moves, 1);
        assert!(p.close(&start, &p.complex(0, -32), 60));
        Ok(())
    }
}
