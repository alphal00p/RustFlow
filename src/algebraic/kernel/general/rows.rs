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
//! bound. A chart whose sums cancel by more than these guard bits allow runs
//! the row form once more with the measured cancellation as guard bits (up to
//! [`MAX_GUARD_BITS`]); beyond, and for a connection with registered roots, the
//! chart keeps the dense recurrence.
//!
//! Every sum of the recurrence is accumulated exactly: its products of the
//! significands of two MPFR numbers are integers, shifted to one unit
//! `2^(top - bits - 32)` below the largest product and added, and only the sum
//! is rounded, once. A product below that unit is left out, and a shifted one
//! is truncated, each by less than the unit, `2^-32` of the rounding of the
//! sum. The components of one Taylor order are independent and are computed in
//! parallel, each by one task, so that the result does not depend on the
//! number of threads.
use super::real::{Layout, SolutionSeries};
use super::series::{Dyadic, Numbers, RowForm};
use super::*;
use crate::ComplexFloat as C;

/// Charts of at most this many bits run in a fixed-size arithmetic and the
/// dense recurrence.
pub(super) const ROW_FORM_MIN_BITS: u32 = 508;

/// Bits of the row form beyond those of the chart.
pub(super) const GUARD_BITS: u32 = 64;

/// The most guard bits of a second run of the row form of a chart whose sums
/// cancelled beyond [`GUARD_BITS`].
pub(super) const MAX_GUARD_BITS: u32 = GUARD_BITS + 1024;

/// Margin, in bits, between the cancellation that the guard bits absorb and
/// the guard bits.
const CANCELLATION_MARGIN: u32 = 16;

/// How a chart's solution was formed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum RowOutcome {
    /// Not attempted: fixed-size arithmetic, or a connection with roots.
    NotApplicable,
    /// The sums cancelled beyond the guard bits; the dense recurrence runs.
    Cancelled,
}

/// What [`row_recurrence`] gives.
pub(super) enum RowSeries {
    /// The solution's Taylor coefficients.
    Solved(SolutionSeries<Float>),
    /// The sums of a component cancel beyond the guard bits: the guard bits
    /// that would have absorbed the cancellation with the margin.
    Cancelled { needed_guard_bits: f64 },
}

/// A nonzero MPFR number as `mantissa 2^exponent`, with `|value| < 2^top` and
/// its modulus in binary64.
#[cfg(feature = "native")]
#[derive(Clone)]
struct Exact {
    mantissa: rug::Integer,
    exponent: i64,
    top: i64,
    modulus: f64,
}

#[cfg(feature = "native")]
impl Exact {
    /// `None` for zero.
    fn of(value: &Float) -> Option<Self> {
        let raw = value.as_raw();
        if raw.is_zero() {
            return None;
        }
        let (mantissa, exponent) = raw.to_integer_exp()?;
        let exponent = i64::from(exponent);
        Some(Self {
            top: exponent + i64::from(mantissa.significant_bits()),
            mantissa,
            exponent,
            modulus: raw.to_f64().abs(),
        })
    }
}

/// A sum of products accumulated exactly on the unit `2^floor`.
#[cfg(feature = "native")]
struct ExactSum {
    total: rug::Integer,
    product: rug::Integer,
    floor: i64,
}

#[cfg(feature = "native")]
impl ExactSum {
    fn new(floor: i64) -> Self {
        Self {
            total: rug::Integer::new(),
            product: rug::Integer::new(),
            floor,
        }
    }

    /// Add `a b`, or subtract it if `negative`.
    #[inline]
    fn add(&mut self, a: &Exact, b: &Exact, negative: bool) {
        if a.top + b.top <= self.floor {
            // Below one unit.
            return;
        }
        use rug::Assign;
        self.product.assign(&a.mantissa * &b.mantissa);
        let shift = a.exponent + b.exponent - self.floor;
        if shift > 0 {
            self.product <<= shift as u32;
        } else if shift < 0 {
            self.product >>= (-shift) as u32;
        }
        if negative {
            self.total -= &self.product;
        } else {
            self.total += &self.product;
        }
    }

    /// The sum rounded to `bits`.
    fn rounded(&self, bits: u32) -> Float {
        let mut value = rug::Float::with_val(bits, &self.total);
        if self.floor >= 0 {
            value <<= self.floor as u32;
        } else {
            value >>= (-self.floor) as u32;
        }
        Float::with_val(bits, &value)
    }
}

/// `f(0), ..., f(count - 1)`, in parallel where the crate has a thread pool.
#[cfg(feature = "native")]
fn map_components<T: Send>(count: usize, f: impl Fn(usize) -> T + Sync + Send) -> Vec<T> {
    #[cfg(feature = "automatic")]
    {
        use rayon::prelude::*;
        (0..count).into_par_iter().map(f).collect()
    }
    #[cfg(not(feature = "automatic"))]
    {
        (0..count).map(f).collect()
    }
}

/// The row-form recurrence in `p`, which has `guard` bits more than the chart,
/// from the values at the center.
#[cfg(feature = "native")]
pub(super) fn row_recurrence(
    p: Precision,
    guard: u32,
    layout: &Layout<'_>,
    rows: &RowForm<Float>,
    order: usize,
    values: &[(Float, Float)],
    context: &RunContext,
) -> Result<RowSeries> {
    let n = layout.dimension;
    let size = n * layout.count;
    let import = |value: &Float| Float::with_val(p.bits, value.as_raw());
    let zero = p.real(0);
    let exact = |series: &[Float]| series.iter().map(Exact::of).collect::<Vec<_>>();
    let numerators = rows
        .numerators
        .iter()
        .map(|couplings| {
            couplings
                .iter()
                .map(|coupling| exact(&coupling.polynomial))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let denominators = rows
        .denominators
        .iter()
        .map(|d| exact(d))
        .collect::<Vec<_>>();
    let start = |value: &Float| {
        let mut series = Vec::with_capacity(order + 1);
        series.push(import(value));
        series
    };
    let mut real = values.iter().map(|(x, _)| start(x)).collect::<Vec<_>>();
    let mut imaginary = values.iter().map(|(_, y)| start(y)).collect::<Vec<_>>();
    let exact_start = |series: &[Vec<Float>]| {
        series
            .iter()
            .map(|component| {
                let mut exact = Vec::with_capacity(order + 1);
                exact.push(Exact::of(&component[0]));
                exact
            })
            .collect::<Vec<_>>()
    };
    let mut exact_real = exact_start(&real);
    let mut exact_imaginary = exact_start(&imaginary);
    // W(k) = k Y(k), exact; W(0) = 0.
    let weighted = || {
        let mut series: Vec<Option<Exact>> = Vec::with_capacity(order + 1);
        series.push(None);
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
    let modulus = |x: &Option<Exact>| x.as_ref().map_or(0.0, |x| x.modulus);
    let top = |x: &Option<Exact>| x.as_ref().map(|x| x.top);
    // Units of the sums below the largest product.
    let below = i64::from(p.bits) + 32;
    for k in 0..order {
        context.cancellation.check()?;
        let next = map_components(size, |target| {
            let (e, row) = (target / n, target % n);
            if !layout.active[target] {
                return None;
            }
            // The terms of the sum: coefficient, real and imaginary part of
            // the series it multiplies, and whether the term multiplies `i`.
            let mut terms: Vec<(&Exact, &Option<Exact>, &Option<Exact>, bool)> = Vec::new();
            for (coupling, polynomial) in rows.numerators[row].iter().zip(&numerators[row]) {
                if coupling.order > e {
                    continue;
                }
                let source = (e - coupling.order) * n + coupling.column;
                if !layout.active[source] {
                    continue;
                }
                for (t, a) in polynomial.iter().enumerate().take(k + 1) {
                    if let Some(a) = a {
                        terms.push((
                            a,
                            &exact_real[source][k - t],
                            &exact_imaginary[source][k - t],
                            coupling.imaginary,
                        ));
                    }
                }
            }
            let first_denominator = terms.len();
            for (s, d) in denominators[row].iter().enumerate().take(k + 2).skip(1) {
                if let Some(d) = d {
                    terms.push((
                        d,
                        &weighted_real[target][k + 1 - s],
                        &weighted_imaginary[target][k + 1 - s],
                        false,
                    ));
                }
            }
            let mut moduli = 0.0;
            let mut largest: Option<i64> = None;
            for &(a, x, y, _) in &terms {
                moduli += a.modulus * (modulus(x) + modulus(y));
                for part in [top(x), top(y)].into_iter().flatten() {
                    let product = a.top + part;
                    largest = Some(largest.map_or(product, |largest| largest.max(product)));
                }
            }
            let floor = largest.map_or(0, |largest| largest - below);
            let (mut x, mut y) = (ExactSum::new(floor), ExactSum::new(floor));
            for (index, &(a, u, v, turned)) in terms.iter().enumerate() {
                // P (u + i v), i P (u + i v) = -P v + i P u, or -D W.
                let subtract = index >= first_denominator;
                if let Some(u) = u {
                    if turned {
                        y.add(a, u, false);
                    } else {
                        x.add(a, u, subtract);
                    }
                }
                if let Some(v) = v {
                    if turned {
                        x.add(a, v, true);
                    } else {
                        y.add(a, v, subtract);
                    }
                }
            }
            let (x, y) = (x.rounded(p.bits), y.rounded(p.bits));
            let divisor = p.real((k + 1) as i64);
            let next_real = x.div_round(&divisor, p.bits, Nearest);
            let next_imaginary = y.div_round(&divisor, p.bits, Nearest);
            Some((x, y, next_real, next_imaginary, moduli))
        });
        for (target, result) in next.into_iter().enumerate() {
            let (x, y, next_real, next_imaginary, moduli) = result
                .unwrap_or_else(|| (zero.clone(), zero.clone(), zero.clone(), zero.clone(), 0.0));
            summands[target] += moduli / (k + 1) as f64;
            norms[target] += next_real.to_f64().abs() + next_imaginary.to_f64().abs();
            exact_real[target].push(Exact::of(&next_real));
            exact_imaginary[target].push(Exact::of(&next_imaginary));
            real[target].push(next_real);
            imaginary[target].push(next_imaginary);
            weighted_real[target].push(Exact::of(&x));
            weighted_imaginary[target].push(Exact::of(&y));
        }
    }
    Ok(cancellation(guard, &summands, &norms).map_or(
        RowSeries::Solved(SolutionSeries { real, imaginary }),
        |needed_guard_bits| RowSeries::Cancelled { needed_guard_bits },
    ))
}

/// `None` if the rounding of every component, `summands` in units of the
/// arithmetic, stays `2^-(guard - margin)` below the scale `max(1, norm)`,
/// otherwise the guard bits that would have sufficed.
fn cancellation(guard: u32, summands: &[f64], norms: &[f64]) -> Option<f64> {
    let limit = 2.0_f64.powi(guard as i32 - CANCELLATION_MARGIN as i32);
    let mut worst = 0.0_f64;
    let mut cancelled = false;
    for (&summands, &norm) in summands.iter().zip(norms) {
        let scale = norm.max(1.0);
        if !(summands <= limit * scale) {
            cancelled = true;
            worst = worst.max(summands / scale);
        }
    }
    cancelled.then(|| {
        if worst.is_finite() {
            worst.log2() + f64::from(CANCELLATION_MARGIN)
        } else {
            f64::INFINITY
        }
    })
}

/// The row-form recurrence in `p`, which has `guard` bits more than the chart,
/// from the values at the center, rounded after every operation.
#[cfg(not(feature = "native"))]
pub(super) fn row_recurrence(
    p: Precision,
    guard: u32,
    layout: &Layout<'_>,
    rows: &RowForm<Float>,
    order: usize,
    values: &[(Float, Float)],
    context: &RunContext,
) -> Result<RowSeries> {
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
    let weighted = || {
        let mut series = Vec::with_capacity(order + 1);
        series.push(zero.clone());
        series
    };
    let mut weighted_real = (0..size).map(|_| weighted()).collect::<Vec<_>>();
    let mut weighted_imaginary = (0..size).map(|_| weighted()).collect::<Vec<_>>();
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
    Ok(cancellation(guard, &summands, &norms).map_or(
        RowSeries::Solved(SolutionSeries { real, imaginary }),
        |needed_guard_bits| RowSeries::Cancelled { needed_guard_bits },
    ))
}

/// Bounds, in binary64, of the moduli of the Taylor coefficients of the
/// difference of two solutions whose values at the center differ by at most
/// `input` (componentwise): the difference solves the same recurrence, so
/// `E_i(k + 1) <= (sum |P_ij(t)| E_j(k - t) + sum_(s >= 1) |D_i(s)| s' E_i(s'))
/// / (k + 1)` with `s' = k + 1 - s`, rounded upwards.
fn propagated_errors(
    layout: &Layout<'_>,
    rows: &RowForm<Float>,
    order: usize,
    input: &[f64],
) -> Vec<Vec<f64>> {
    const UP: f64 = 1.0 + 1e-12;
    let n = layout.dimension;
    let size = n * layout.count;
    let moduli = |series: &[Float]| {
        series
            .iter()
            .map(|x| x.to_f64().abs() * UP)
            .collect::<Vec<_>>()
    };
    let numerators = rows
        .numerators
        .iter()
        .map(|couplings| {
            couplings
                .iter()
                .map(|coupling| moduli(&coupling.polynomial))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let denominators = rows
        .denominators
        .iter()
        .map(|d| moduli(d))
        .collect::<Vec<_>>();
    let mut errors = input
        .iter()
        .map(|&error| {
            let mut series = Vec::with_capacity(order + 1);
            series.push(error);
            series
        })
        .collect::<Vec<_>>();
    for k in 0..order {
        let next = (0..size)
            .map(|target| {
                let (e, row) = (target / n, target % n);
                if !layout.active[target] {
                    return 0.0;
                }
                let mut bound = 0.0;
                for (coupling, polynomial) in rows.numerators[row].iter().zip(&numerators[row]) {
                    if coupling.order > e {
                        continue;
                    }
                    let source = (e - coupling.order) * n + coupling.column;
                    for (t, a) in polynomial.iter().enumerate().take(k + 1) {
                        bound += a * errors[source][k - t];
                    }
                }
                for (s, d) in denominators[row].iter().enumerate().take(k + 2).skip(1) {
                    bound += d * (k + 1 - s) as f64 * errors[target][k + 1 - s];
                }
                bound * UP / (k + 1) as f64
            })
            .collect::<Vec<_>>();
        for (target, bound) in next.into_iter().enumerate() {
            errors[target].push(bound);
        }
    }
    errors
}

/// The guard bits of a second run of the row form after a cancellation that
/// asked for `needed` guard bits, if that is a larger guard within
/// [`MAX_GUARD_BITS`].
pub(super) fn wider_guard(guard: u32, needed: f64) -> Option<u32> {
    let next = (needed.ceil() + 8.0).max(f64::from(guard) + 1.0);
    (next <= f64::from(MAX_GUARD_BITS)).then_some(next as u32)
}

/// The row form of a chart and its recurrence.
pub(super) struct RowSolved {
    pub(super) solution: SolutionSeries<Float>,
    /// Whether the row form ran a second time with more guard bits.
    pub(super) widened: bool,
}

impl Numbers<'_, Precision> {
    /// The solution's Taylor coefficients in a chart from the row form of the
    /// connection, with [`GUARD_BITS`] more bits (more after a cancellation,
    /// see the module documentation), rounded to those of the chart; `Err`
    /// with the reason when the dense recurrence must run instead.
    pub(super) fn row_solution(
        &self,
        center: &Dyadic,
        unit: &Dyadic,
        layout: &Layout<'_>,
        order: usize,
        values: &[(Float, Float)],
        context: &RunContext,
    ) -> Result<std::result::Result<RowSolved, RowOutcome>> {
        if self.ar.bits <= ROW_FORM_MIN_BITS || !self.segment.connection.roots.is_empty() {
            return Ok(Err(RowOutcome::NotApplicable));
        }
        let mut guard = GUARD_BITS;
        let mut widened = false;
        let solution = loop {
            let wide = Precision {
                bits: self.ar.bits + guard,
            };
            let numbers = Numbers::new(wide, self.kernel, self.segment);
            let point = numbers.point(center, &[])?;
            let Some(rows) =
                numbers.row_form(center, unit, layout.count, order, &point, context)?
            else {
                return Ok(Err(RowOutcome::NotApplicable));
            };
            match row_recurrence(wide, guard, layout, &rows, order, values, context)? {
                RowSeries::Solved(solution) => break solution,
                RowSeries::Cancelled { needed_guard_bits } => {
                    match wider_guard(guard, needed_guard_bits) {
                        Some(next) if !widened => {
                            guard = next;
                            widened = true;
                        }
                        _ => return Ok(Err(RowOutcome::Cancelled)),
                    }
                }
            }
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
        Ok(Ok(RowSolved {
            solution: SolutionSeries {
                real: narrow(solution.real),
                imaginary: narrow(solution.imaginary),
            },
            widened,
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
    /// Bounds of the moduli of the errors of [`Self::values`]: the errors of
    /// the coefficients at the source carried through the series, the
    /// remainder estimate of [`Self::tail_error`] and the rounding.
    pub errors: Vec<Vec<f64>>,
    /// Estimate of the remainder of the Taylor series at the destination,
    /// relative to `max(1, |value|)`, largest over the components: the smallest
    /// geometric majorant `M r^k` with the decay `r` of
    /// [`Self::convergence_ratio`] of the coefficients of the last quarter of
    /// the series, summed beyond the order. An a posteriori estimate under the
    /// assumption that the coefficients keep decaying at least as fast as over
    /// the last half; zero where it is below the binary64 range, see
    /// [`Self::tail_error_log2`]. Of a component whose coefficients of the last
    /// quarter all lie below its noise floor (see [`Self::floor_limited`]), the
    /// sum of `order + 1` more coefficients as large as the largest of them.
    pub tail_error: f64,
    /// `log2` of [`Self::tail_error`], without underflow.
    pub tail_error_log2: f64,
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
    /// Guard bits of the row form beyond `working_bits`: more than
    /// [`GUARD_BITS`] where its sums cancelled beyond those.
    pub guard_bits: u32,
    /// Components whose coefficients of the last quarter all lie below
    /// `2^-(bits + log2(order + 1) + 8)` relative to `max(1, |value|)`, where
    /// their decay is no longer measured: the floor of the errors of the
    /// coefficients at the source, carried into the series, and of the
    /// rounding. A solution holomorphic at the destination only up to such
    /// errors (for example after a monodromy projection) has coefficients that
    /// decay to this floor and stay there; their remainder is estimated as
    /// `order + 1` more coefficients at the floor instead of a geometric tail.
    pub floor_limited: usize,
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
    /// precision of `p` on the scale `max(1, |value|)`, or reach the noise
    /// floor of [`RegularEndpoint::floor_limited`]: a solution with a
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
        self.regular_endpoint_with_errors(source, destination, coefficients, &[], p, order, context)
    }

    /// [`Self::regular_endpoint`] for coefficients known up to `errors` (bounds
    /// of the moduli of their uncertainties, by epsilon order and component, or
    /// empty for exact coefficients): [`RegularEndpoint::errors`] carries them
    /// through the series to the destination.
    #[allow(clippy::too_many_arguments)]
    pub fn regular_endpoint_with_errors(
        &self,
        source: &BTreeMap<Symbol, Atom>,
        destination: &BTreeMap<Symbol, Atom>,
        coefficients: &[Vec<C>],
        errors: &[Vec<Float>],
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
        if !errors.is_empty() && (errors.len() != count || errors.iter().any(|e| e.len() != n)) {
            return Err(Error::InvalidInput(
                "regular_endpoint needs one error per coefficient, or none".into(),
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
        let dyadic = |n: i64, d: i64| Dyadic::new(&Rational::from((n, d)));
        let (center, unit) = (dyadic(0, 1)?, dyadic(1, 1)?);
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
        // With more guard bits once if the sums cancel beyond the first ones.
        let mut guard = GUARD_BITS;
        let mut widened = false;
        let (wide, numbers, rows, solution) = loop {
            let wide = Precision {
                bits: p.bits + guard,
            };
            let numbers = Numbers::new(wide, self, &segment);
            let point = numbers.point(&center, &[])?;
            let rows = {
                let _stage = stage(Stage::KernelSeries);
                numbers
                    .row_form(&center, &unit, count, order, &point, context)?
                    .ok_or_else(|| Error::Unsupported("no row form for this connection".into()))?
            };
            let outcome = {
                let _stage = stage(Stage::Recurrence);
                row_recurrence(wide, guard, &layout, &rows, order, &values, context)?
            };
            match outcome {
                RowSeries::Solved(solution) => break (wide, numbers, rows, solution),
                RowSeries::Cancelled { needed_guard_bits } => {
                    match wider_guard(guard, needed_guard_bits) {
                        Some(next) if !widened => {
                            guard = next;
                            widened = true;
                        }
                        _ => {
                            return Err(Error::Accuracy(format!(
                                "regular_endpoint: the sums of the series cancel beyond \
                                 {guard} guard bits"
                            )));
                        }
                    }
                }
            }
        };
        let _checks = stage(Stage::AcceptanceChecks);
        // The sums at the destination, m = 1, from the smallest terms up.
        let sum = |series: &[Float]| {
            series
                .iter()
                .rev()
                .fold(wide.real(0), |sum, x| sum.add_round(x, wide.bits, Nearest))
        };
        // log2 of a bound of the modulus of a coefficient, sqrt(2) max(|re|, |im|),
        // without the underflow of binary64.
        let log_modulus = |k: usize, target: usize| {
            let part = |x: &Float| {
                let raw = x.as_raw();
                if raw.is_zero() {
                    f64::NEG_INFINITY
                } else {
                    let (mantissa, exponent) = raw.to_f64_exp();
                    mantissa.abs().log2() + f64::from(exponent)
                }
            };
            part(&solution.real[target][k]).max(part(&solution.imaginary[target][k])) + 0.5
        };
        let precision = 2.0_f64.powi(-(p.bits as i32));
        let input = (0..n * count)
            .map(|target| {
                errors
                    .get(target / n)
                    .map_or(0.0, |errors| errors[target % n].to_f64().abs())
            })
            .collect::<Vec<_>>();
        let carried = propagated_errors(&layout, &rows, order, &input);
        let mut value_errors = vec![vec![0.0_f64; n]; count];
        let (mut tail_log2, mut convergence_ratio) = (f64::NEG_INFINITY, 0.0_f64);
        let mut floor_limited = 0;
        let terms = ((order + 1) as f64).log2();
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
                    range
                        .map(|k| log_modulus(k, target))
                        .fold(f64::NEG_INFINITY, f64::max)
                };
                let early = largest(half..half + quarter);
                let late = largest(half + quarter..order + 1);
                let mut own_rest = f64::NEG_INFINITY;
                // Below the floor, as many more coefficients as the series has
                // stay 8 bits below the precision.
                let floor = scale.log2() - f64::from(p.bits) - terms - 8.0;
                let at_floor = late > f64::NEG_INFINITY && late <= floor;
                if at_floor {
                    floor_limited += 1;
                    own_rest = late + terms - scale.log2();
                    tail_log2 = tail_log2.max(own_rest);
                } else if early > f64::NEG_INFINITY || late > f64::NEG_INFINITY {
                    // log2 of the decay per order.
                    let decay = if early > f64::NEG_INFINITY {
                        (late - early) / (order + 1 - half - quarter) as f64
                    } else {
                        f64::INFINITY
                    };
                    let ratio = decay.exp2();
                    // The smallest geometric majorant M ratio^k of the last
                    // quarter's coefficients, summed beyond the order:
                    // max_k |c_k| ratio^(order - k) ratio / (1 - ratio).
                    let rest = if ratio < 1.0 {
                        let envelope = (half + quarter..order + 1)
                            .map(|k| log_modulus(k, target) + (order - k) as f64 * decay)
                            .fold(f64::NEG_INFINITY, f64::max);
                        envelope + decay - (1.0 - ratio).log2() - scale.log2()
                    } else {
                        f64::INFINITY
                    };
                    convergence_ratio = convergence_ratio.max(ratio);
                    tail_log2 = tail_log2.max(rest);
                    own_rest = rest;
                }
                // The carried input errors summed at m = 1, with their own
                // geometric tail beyond the order where the series decays, the
                // remainder of the series and the rounding of the sum.
                let series = &carried[target];
                let mut carried_sum = series.iter().sum::<f64>();
                let last = series[order];
                if last > 0.0 {
                    // The decay of the carried errors over the last half.
                    let largest = |range: std::ops::Range<usize>| {
                        series[range].iter().copied().fold(0.0_f64, f64::max)
                    };
                    let (early, late) = (
                        largest(half..half + quarter),
                        largest(half + quarter..order + 1),
                    );
                    let ratio = (late / early).powf(1.0 / (order + 1 - half - quarter) as f64);
                    carried_sum += if ratio < 1.0 {
                        last * ratio / (1.0 - ratio)
                    } else if at_floor {
                        // As for the coefficients at the floor.
                        last * (order + 1) as f64
                    } else {
                        f64::INFINITY
                    };
                }
                let remainder = own_rest.exp2() * scale;
                value_errors[e][row] = (carried_sum
                    + remainder
                    + (order as f64 + 4.0) * 2.0_f64.powi(-(wide.bits as i32)) * scale)
                    * (1.0 + 1e-12);
                order_values.push(C::new(
                    Float::with_val(p.bits, x.as_raw()),
                    Float::with_val(p.bits, y.as_raw()),
                ));
            }
            result.push(order_values);
        }
        let tail_error = tail_log2.exp2();
        if !(tail_log2 <= -f64::from(p.bits)) {
            return Err(Error::Accuracy(format!(
                "regular_endpoint: the Taylor series does not converge to the precision at the \
                 destination (tail bound 2^{tail_log2:.1} at order {order}, decay {convergence_ratio:.4} \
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
            errors: value_errors,
            tail_error,
            tail_error_log2: tail_log2,
            convergence_ratio,
            midpoint_defect,
            order,
            working_bits: p.bits,
            guard_bits: guard,
            floor_limited,
        })
    }
}
