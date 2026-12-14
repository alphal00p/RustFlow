//! The Taylor coefficients of a chart's solution from the row form of the
//! connection, in multiprecision arithmetic.
//!
//! Above the fixed-size arithmetics (508 bits) every number is an MPFR number,
//! and the dense recurrence `(k + 1) Y_(k+1) = sum_l A_l Y_(k-l)` over the
//! series of every coupling costs `O(nnz K^2)` products at Taylor order `K`. A
//! rational connection is, row by row, `D_i(m) Y_i'(m) = sum_j P_ij(m) Y_j(m)`
//! with the polynomials of a [`RowForm`], and then
//!
//! ```text
//! W_i(k + 1) = sum_j sum_t P_ij(t) Y_j(k - t) - sum_(s >= 1) D_i(s) W_i(k + 1 - s),
//! Y_i(k + 1) = W_i(k + 1) / (k + 1),
//! ```
//!
//! with `W_i(k) = k Y_i(k)` and `D_i(0) = 1`, costs `O(K sum (deg D_i + deg P_ij))`.
//! The two give the same coefficients up to rounding. The row form runs with
//! [`GUARD_BITS`] more bits than the chart, so that its own rounding stays
//! below that of the dense recurrence that the error accounts of the chart
//! bound; a chart whose sums cancel by more than these guard bits allow, or a
//! connection with registered roots, keeps the dense recurrence.
use super::real::{Layout, SolutionSeries};
use super::series::{Dyadic, Numbers, RowForm};
use super::*;
use crate::ComplexFloat as C;

/// Charts of at most this many bits run in a fixed-size arithmetic and the
/// dense recurrence.
pub(super) const ROW_FORM_MIN_BITS: u32 = 508;

/// Bits of the row form beyond those of the chart.
pub(super) const GUARD_BITS: u32 = 64;

/// The largest cancellation, as a power of two, that the guard bits absorb with
/// a margin of 16 bits.
const CANCELLATION_BITS: i32 = GUARD_BITS as i32 - 16;

/// How a chart's solution was formed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum RowOutcome {
    /// Not attempted: fixed-size arithmetic, or a connection with roots.
    NotApplicable,
    /// The sums cancelled beyond the guard bits; the dense recurrence runs.
    Cancelled,
}

/// The row-form recurrence in `p`, from the values at the center. `None` if the
/// sums of a component cancel beyond the guard bits.
pub(super) fn row_recurrence(
    p: Precision,
    layout: &Layout<'_>,
    rows: &RowForm<Float>,
    order: usize,
    values: &[(Float, Float)],
    context: &RunContext,
) -> Result<Option<SolutionSeries<Float>>> {
    let n = layout.dimension;
    let size = n * layout.count;
    let import = |value: &Float| Float::with_val(p.bits, value.as_raw());
    let zero = p.real(0);
    let start = |value: &Float| {
        let mut series = Vec::with_capacity(order + 1);
        series.push(import(value));
        series
    };
    let mut real = values.iter().map(|(x, _)| start(x)).collect::<Vec<_>>();
    let mut imaginary = values.iter().map(|(_, y)| start(y)).collect::<Vec<_>>();
    // W(k) = k Y(k).
    let weighted = || {
        let mut series = Vec::with_capacity(order + 1);
        series.push(zero.clone());
        series
    };
    let mut weighted_real = (0..size).map(|_| weighted()).collect::<Vec<_>>();
    let mut weighted_imaginary = (0..size).map(|_| weighted()).collect::<Vec<_>>();
    // Of every component: the sum over the orders of the moduli of the
    // summands over `k + 1`, which bounds the rounding of the series in units
    // of the arithmetic, and the norm of the series.
    let mut summands = vec![0.0_f64; size];
    let mut norms = values
        .iter()
        .map(|(x, y)| x.to_f64().abs() + y.to_f64().abs())
        .collect::<Vec<_>>();
    let modulus = |x: &Float| x.to_f64().abs();
    for k in 0..order {
        context.cancellation.check()?;
        let divisor = p.real((k + 1) as i64);
        for e in 0..layout.count {
            for row in 0..n {
                let target = e * n + row;
                let (mut x, mut y) = (zero.clone(), zero.clone());
                let mut moduli = 0.0;
                if layout.active[target] {
                    for coupling in &rows.numerators[row] {
                        if coupling.order > e {
                            continue;
                        }
                        let source = (e - coupling.order) * n + coupling.column;
                        if !layout.active[source] {
                            continue;
                        }
                        for (t, a) in coupling.polynomial.iter().enumerate().take(k + 1) {
                            if a.is_zero() {
                                continue;
                            }
                            let u = a.mul_round(&real[source][k - t], p.bits, Nearest);
                            let v = a.mul_round(&imaginary[source][k - t], p.bits, Nearest);
                            moduli += modulus(&u) + modulus(&v);
                            if coupling.imaginary {
                                x = x.sub_round(&v, p.bits, Nearest);
                                y = y.add_round(&u, p.bits, Nearest);
                            } else {
                                x = x.add_round(&u, p.bits, Nearest);
                                y = y.add_round(&v, p.bits, Nearest);
                            }
                        }
                    }
                    let denominator = &rows.denominators[row];
                    for (s, d) in denominator.iter().enumerate().take(k + 2).skip(1) {
                        if d.is_zero() {
                            continue;
                        }
                        let u = d.mul_round(&weighted_real[target][k + 1 - s], p.bits, Nearest);
                        let v =
                            d.mul_round(&weighted_imaginary[target][k + 1 - s], p.bits, Nearest);
                        moduli += modulus(&u) + modulus(&v);
                        x = x.sub_round(&u, p.bits, Nearest);
                        y = y.sub_round(&v, p.bits, Nearest);
                    }
                }
                let next_real = x.div_round(&divisor, p.bits, Nearest);
                let next_imaginary = y.div_round(&divisor, p.bits, Nearest);
                summands[target] += moduli / (k + 1) as f64;
                norms[target] += modulus(&next_real) + modulus(&next_imaginary);
                real[target].push(next_real);
                imaginary[target].push(next_imaginary);
                weighted_real[target].push(x);
                weighted_imaginary[target].push(y);
            }
        }
    }
    // The rounding of a component, in units of the arithmetic, against its
    // scale `max(1, norm)`.
    let limit = 2.0_f64.powi(CANCELLATION_BITS);
    let cancelled = summands
        .iter()
        .zip(&norms)
        .any(|(&summands, &norm)| !(summands <= limit * norm.max(1.0)));
    if cancelled {
        return Ok(None);
    }
    Ok(Some(SolutionSeries { real, imaginary }))
}

impl Numbers<'_, Precision> {
    /// The solution's Taylor coefficients in a chart from the row form of the
    /// connection, with [`GUARD_BITS`] more bits, rounded to those of the chart;
    /// `Err` with the reason when the dense recurrence must run instead.
    pub(super) fn row_solution(
        &self,
        center: &Dyadic,
        unit: &Dyadic,
        layout: &Layout<'_>,
        order: usize,
        values: &[(Float, Float)],
        context: &RunContext,
    ) -> Result<std::result::Result<SolutionSeries<Float>, RowOutcome>> {
        if self.ar.bits <= ROW_FORM_MIN_BITS || !self.segment.connection.roots.is_empty() {
            return Ok(Err(RowOutcome::NotApplicable));
        }
        let wide = Precision {
            bits: self.ar.bits + GUARD_BITS,
        };
        let numbers = Numbers::new(wide, self.kernel, self.segment);
        let point = numbers.point(center, &[])?;
        let Some(rows) = numbers.row_form(center, unit, layout.count, order, &point, context)?
        else {
            return Ok(Err(RowOutcome::NotApplicable));
        };
        let Some(solution) = row_recurrence(wide, layout, &rows, order, values, context)? else {
            return Ok(Err(RowOutcome::Cancelled));
        };
        let narrow = |series: Vec<Vec<Float>>| {
            series
                .into_iter()
                .map(|component| {
                    component
                        .iter()
                        .map(|value| Float::with_val(self.ar.bits, value.as_raw()))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        Ok(Ok(SolutionSeries {
            real: narrow(solution.real),
            imaginary: narrow(solution.imaginary),
        }))
    }
}

/// The value at a singular end point of a solution that is holomorphic there,
/// from [`AlgebraicKernel::regular_endpoint`].
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct RegularEndpoint {
    /// The values at the destination, by epsilon order and component.
    pub values: Vec<Vec<C>>,
    /// Bound of the remainder of the Taylor series at the destination, relative
    /// to `max(1, |value|)`, largest over the components: the largest
    /// coefficient of the last quarter of the series continued geometrically
    /// with [`Self::convergence_ratio`], an overestimate by up to the decay over
    /// that quarter.
    pub tail_error: f64,
    /// Largest per-order decay of the coefficients over the last half of the
    /// series; below one for a solution holomorphic beyond the destination.
    pub convergence_ratio: f64,
    /// Largest differential defect of the Taylor polynomial against the exact
    /// connection at the midpoint of the segment, relative to the sum of the
    /// moduli of its terms.
    pub midpoint_defect: f64,
    /// Taylor order of the series.
    pub order: usize,
    /// Bits of the arithmetic of the series.
    pub working_bits: u32,
}

impl AlgebraicKernel {
    /// The value at `destination` of the solution through `coefficients` at
    /// `source` (by epsilon order and component), which the caller asserts to
    /// be holomorphic at `destination`, typically a zero of singular
    /// polynomials of the connection, such as the regular part of a solution at
    /// a regular singular point after a monodromy projection.
    ///
    /// One chart centered at `source` with unit `destination - source`: its
    /// Taylor series, from the row form of the connection (see the module
    /// documentation) in `p` plus guard bits to `order` terms, is summed at the
    /// destination. The radius of the series is the distance to the nearest
    /// singular point at which the solution is not holomorphic, so the call
    /// fails with [`Error::Accuracy`] unless the coefficients decay
    /// geometrically and the remainder after `order` terms lies below the
    /// precision of `p` on the scale `max(1, |value|)`: a solution with a
    /// nonzero singular component at the destination, or a singular point
    /// nearer than the destination, fails this tail test. The Taylor polynomial
    /// must also satisfy the exact connection at the segment's midpoint.
    ///
    /// Connections with registered roots are not supported. The branch of a
    /// multivalued solution is the one continued from `source` along the
    /// segment; a holomorphic one has no other.
    pub fn regular_endpoint(
        &self,
        source: &BTreeMap<Symbol, Atom>,
        destination: &BTreeMap<Symbol, Atom>,
        coefficients: &[Vec<C>],
        p: Precision,
        order: usize,
        context: &RunContext,
    ) -> Result<RegularEndpoint> {
        context.cancellation.check()?;
        let connection = &*self.connection;
        let n = connection.dimension;
        let count = coefficients.len();
        if count == 0 || count > connection.orders || coefficients.iter().any(|c| c.len() != n) {
            return Err(Error::InvalidInput(
                "regular_endpoint needs the coefficients of 1 to the prepared number of epsilon \
                 orders, each with one value per master"
                    .into(),
            ));
        }
        if !connection.roots.is_empty() {
            return Err(Error::Unsupported(
                "regular_endpoint supports connections without registered roots".into(),
            ));
        }
        if order < 8 {
            return Err(Error::InvalidInput(
                "regular_endpoint needs a Taylor order of at least 8".into(),
            ));
        }
        let ends = [source, destination]
            .map(|point| gaussian_coordinates(&connection.variables, point))
            .into_iter()
            .collect::<Result<Vec<_>>>()?;
        if ends[0] == ends[1] {
            return Err(Error::InvalidInput(
                "regular_endpoint needs distinct end points".into(),
            ));
        }
        let segment = {
            let _stage = stage(Stage::Pullback);
            Segment::new_gaussian(connection, &ends[0], &ends[1], count, context)?
        };
        let wide = Precision {
            bits: p.bits + GUARD_BITS,
        };
        let numbers = Numbers::new(wide, self, &segment);
        let dyadic = |n: i64, d: i64| Dyadic::new(&Rational::from((n, d)));
        let (center, unit) = (dyadic(0, 1)?, dyadic(1, 1)?);
        let point = numbers.point(&center, &[])?;
        let rows = {
            let _stage = stage(Stage::KernelSeries);
            numbers
                .row_form(&center, &unit, count, order, &point, context)?
                .ok_or_else(|| Error::Unsupported("no row form for this connection".into()))?
        };
        let active = vec![true; n * count];
        let layout = Layout {
            dimension: n,
            count,
            rows: &[],
            couplings: &[],
            active: &active,
        };
        let values = coefficients
            .iter()
            .flatten()
            .map(|value| (value.re.clone(), value.im.clone()))
            .collect::<Vec<_>>();
        let solution = {
            let _stage = stage(Stage::Recurrence);
            row_recurrence(wide, &layout, &rows, order, &values, context)?.ok_or_else(|| {
                Error::Accuracy(
                    "regular_endpoint: the sums of the series cancel beyond the guard bits".into(),
                )
            })?
        };
        let _checks = stage(Stage::AcceptanceChecks);
        // The sums at the destination, m = 1, from the smallest terms up.
        let sum = |series: &[Float]| {
            series
                .iter()
                .rev()
                .fold(wide.real(0), |sum, x| sum.add_round(x, wide.bits, Nearest))
        };
        let moduli = |k: usize, target: usize| {
            solution.real[target][k]
                .to_f64()
                .hypot(solution.imaginary[target][k].to_f64())
        };
        let precision = 2.0_f64.powi(-(p.bits as i32));
        let (mut tail_error, mut convergence_ratio) = (0.0_f64, 0.0_f64);
        let mut result = Vec::with_capacity(count);
        for e in 0..count {
            let mut order_values = Vec::with_capacity(n);
            for row in 0..n {
                let target = e * n + row;
                let (x, y) = (
                    sum(&solution.real[target]),
                    sum(&solution.imaginary[target]),
                );
                let scale = x.to_f64().hypot(y.to_f64()).max(1.0);
                // Decay over the last half, from the largest terms of its two quarters.
                let half = order / 2;
                let quarter = (order - half) / 2;
                let largest = |range: std::ops::Range<usize>| {
                    range.map(|k| moduli(k, target)).fold(0.0_f64, f64::max)
                };
                let early = largest(half..half + quarter);
                let late = largest(half + quarter..order + 1);
                if early > 0.0 || late > 0.0 {
                    let ratio = if early > 0.0 {
                        (late / early).powf(1.0 / (order + 1 - half - quarter) as f64)
                    } else {
                        f64::INFINITY
                    };
                    let rest = if ratio < 1.0 {
                        late * ratio / (1.0 - ratio) / scale
                    } else {
                        f64::INFINITY
                    };
                    convergence_ratio = convergence_ratio.max(ratio);
                    tail_error = tail_error.max(rest);
                }
                order_values.push(C::new(
                    Float::with_val(p.bits, x.as_raw()),
                    Float::with_val(p.bits, y.as_raw()),
                ));
            }
            result.push(order_values);
        }
        if !(tail_error <= precision) {
            return Err(Error::Accuracy(format!(
                "regular_endpoint: the Taylor series does not converge to the precision at the \
                 destination (tail bound {tail_error:.3e} at order {order}, decay {convergence_ratio:.4} \
                 per order): the solution is not holomorphic there, or a singular point is nearer \
                 than the destination"
            )));
        }
        // The differential defect at the midpoint against the exact connection.
        let middle = dyadic(1, 2)?;
        let middle_point = numbers.point(&middle, &[])?;
        let one = RealArithmetic::scaled(wide, &Integer::one());
        let matrix = numbers.matrix_at(&middle, &one, count, &middle_point)?;
        let half = wide.real(1).div_round(&wide.real(2), wide.bits, Nearest);
        let mut midpoint_defect = 0.0_f64;
        let horner = |series: &[Float]| {
            let mut value = wide.real(0);
            let mut derivative = wide.real(0);
            for x in series.iter().rev() {
                derivative = derivative
                    .mul_round(&half, wide.bits, Nearest)
                    .add_round(&value, wide.bits, Nearest);
                value = value
                    .mul_round(&half, wide.bits, Nearest)
                    .add_round(x, wide.bits, Nearest);
            }
            (value, derivative)
        };
        let evaluated = (0..n * count)
            .map(|target| {
                let (x, dx) = horner(&solution.real[target]);
                let (y, dy) = horner(&solution.imaginary[target]);
                ((x, y), (dx, dy))
            })
            .collect::<Vec<_>>();
        for e in 0..count {
            for row in 0..n {
                let target = e * n + row;
                let ((_, _), (dx, dy)) = &evaluated[target];
                let (mut x, mut y) = (dx.clone(), dy.clone());
                let mut size = dx.to_f64().hypot(dy.to_f64());
                for index in self.rows[row].clone() {
                    let position = &connection.positions[index];
                    if position.order > e {
                        continue;
                    }
                    let source = (e - position.order) * n + position.column;
                    let ((u, v), _) = &evaluated[source];
                    let (a, b) = &matrix[index];
                    // (a + i b)(u + i v)
                    let re = a.mul_round(u, wide.bits, Nearest).sub_round(
                        &b.mul_round(v, wide.bits, Nearest),
                        wide.bits,
                        Nearest,
                    );
                    let im = a.mul_round(v, wide.bits, Nearest).add_round(
                        &b.mul_round(u, wide.bits, Nearest),
                        wide.bits,
                        Nearest,
                    );
                    size += re.to_f64().hypot(im.to_f64());
                    x = x.sub_round(&re, wide.bits, Nearest);
                    y = y.sub_round(&im, wide.bits, Nearest);
                }
                if size > 0.0 {
                    midpoint_defect = midpoint_defect.max(x.to_f64().hypot(y.to_f64()) / size);
                }
            }
        }
        if !(midpoint_defect <= precision) {
            return Err(Error::Accuracy(format!(
                "regular_endpoint: the Taylor polynomial misses the connection at the midpoint \
                 (defect {midpoint_defect:.3e})"
            )));
        }
        Ok(RegularEndpoint {
            values: result,
            tail_error,
            convergence_ratio,
            midpoint_defect,
            order,
            working_bits: p.bits,
        })
    }
}
