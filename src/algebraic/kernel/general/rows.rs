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
    /// remainder estimate of [`Self::tail_error`] and the rounding, the last
    /// one to the bits of the precision included.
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

/// The Laurent expansion at a singular end point of a solution that is
/// meromorphic there, from [`AlgebraicKernel::laurent_endpoint`].
///
/// Along the segment `x(t) = source + t (destination - source)` the expansion
/// is in `s = 1 - t`, so that `x - destination = s (source - destination)`:
/// `Y = sum_(i = 1..=m) poles[i - 1] s^-i + values + O(s)`. The constant term
/// does not depend on the scale of the parameter; with several coordinates
/// varying along the segment it is the one of the restriction to the segment.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct LaurentEndpoint {
    /// The constant terms of the Laurent expansions at the destination, by
    /// epsilon order and component.
    pub values: Vec<Vec<C>>,
    /// The order of the pole removed from each value, by epsilon order and
    /// component: the smallest one, up to the largest allowed, for which the
    /// terms of its constant term pass the tail test. Zero for a value
    /// holomorphic at the destination, which is then that of
    /// [`AlgebraicKernel::regular_endpoint`].
    pub pole_orders: Vec<Vec<usize>>,
    /// The largest of [`Self::pole_orders`].
    pub pole_order: usize,
    /// The coefficients of the poles in `s`: `poles[i - 1]` that of `s^-i`, for
    /// `i` from 1 to [`Self::pole_order`], by epsilon order and component; zero
    /// where the pole order of the value is smaller than `i`. Summed like
    /// [`Self::values`], without error bounds of their own.
    pub poles: Vec<Vec<Vec<C>>>,
    /// Bounds of the moduli of the errors of [`Self::values`]: those of
    /// [`Self::series_errors`] and the errors of the coefficients at the source
    /// carried through the series. The latter are unbounded (infinite) toward a
    /// singular end point unless the carried coefficients reach the noise floor
    /// (see [`RegularEndpoint::errors`]): the constant term is a linear function
    /// of the solutions meromorphic at the destination only.
    pub errors: Vec<Vec<f64>>,
    /// The remainder estimate of the tail test and the rounding (the last one
    /// to the bits of the precision included), per value: the errors for exact
    /// coefficients at the source.
    pub series_errors: Vec<Vec<f64>>,
    /// The values, by epsilon order and component, whose terms pass the tail
    /// test for no pole order up to the largest allowed: always empty from
    /// [`AlgebraicKernel::laurent_endpoint`], which fails instead. From
    /// [`AlgebraicKernel::laurent_endpoint_partial`] their pole order is the one
    /// whose last terms are smallest and their errors are infinite.
    pub unconverged: Vec<(usize, usize)>,
    /// `log2` of the remainder estimate of each value at its pole order,
    /// relative to its scale (see [`Self::tail_error`]); infinite where the
    /// terms do not decay.
    pub tail_error_log2_by_value: Vec<Vec<f64>>,
    /// `log2` of the largest term of the last quarter of each value's series at
    /// its pole order, relative to its scale: the level of what keeps an
    /// unconverged value from converging.
    pub last_terms_log2_by_value: Vec<Vec<f64>>,
    /// As [`RegularEndpoint::tail_error`], largest over the converged values,
    /// for the terms `C(k, m) g_k` of the constant term, with `g_k` the Taylor
    /// coefficients of `s^m Y`, relative to the largest modulus of the
    /// constant term and the pole coefficients of the value, at least one.
    pub tail_error: f64,
    /// `log2` of [`Self::tail_error`], without underflow.
    pub tail_error_log2: f64,
    /// Largest per-order decay of the terms of the converged values over the
    /// last half of the series.
    pub convergence_ratio: f64,
    /// As [`RegularEndpoint::midpoint_defect`]; with a pole, at `t = 2^-j`
    /// instead of `t = 1/2`, with `j` the smallest integer for which the
    /// truncated series converges to the precision there.
    pub midpoint_defect: f64,
    /// Taylor order of the series.
    pub order: usize,
    /// Bits of the arithmetic of the series.
    pub working_bits: u32,
    /// As [`RegularEndpoint::guard_bits`].
    pub guard_bits: u32,
    /// As [`RegularEndpoint::floor_limited`], among the converged values.
    pub floor_limited: usize,
}

/// The largest pole order that [`AlgebraicKernel::laurent_endpoint`] removes.
pub const MAX_LAURENT_POLE_ORDER: usize = 8;

/// `C(k, m)` exactly, if it fits an `i64`.
fn binomial(k: usize, m: usize) -> Option<i64> {
    if m > k {
        return Some(0);
    }
    let mut value: u128 = 1;
    for i in 0..m {
        // C(k, i) (k - i) = C(k, i + 1) (i + 1): every quotient is exact.
        value = value.checked_mul((k - i) as u128)? / (i as u128 + 1);
    }
    i64::try_from(value).ok()
}

/// One value of [`AlgebraicKernel::laurent_endpoint`] at one pole order.
#[derive(Clone)]
struct Term {
    value: C,
    /// `poles[j - 1]`: the coefficient of `s^-j`.
    poles: Vec<C>,
    error: f64,
    series_error: f64,
    /// `log2` of the remainder estimate, relative to the scale.
    tail_log2: f64,
    /// `log2` of the largest term of the last quarter, relative to the scale.
    last_log2: f64,
    /// The decay per order, where it was measured.
    ratio: Option<f64>,
    at_floor: bool,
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
    /// segment; a holomorphic one has no other. A solution with a pole at the
    /// destination fails; [`Self::laurent_endpoint`] gives its constant term.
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
        let result = self.endpoint(
            "regular_endpoint",
            source,
            destination,
            coefficients,
            errors,
            p,
            order,
            0,
            true,
            context,
        )?;
        Ok(RegularEndpoint {
            values: result.values,
            errors: result.errors,
            tail_error: result.tail_error,
            tail_error_log2: result.tail_error_log2,
            convergence_ratio: result.convergence_ratio,
            midpoint_defect: result.midpoint_defect,
            order: result.order,
            working_bits: result.working_bits,
            guard_bits: result.guard_bits,
            floor_limited: result.floor_limited,
        })
    }

    /// The constant term at `destination` of the Laurent expansion of the
    /// solution through `coefficients` at `source` (by epsilon order and
    /// component, with `errors` as in [`Self::regular_endpoint_with_errors`]),
    /// which the caller asserts to be meromorphic at `destination` with poles
    /// of order at most `max_pole_order` (at most [`MAX_LAURENT_POLE_ORDER`]):
    /// for example the regular part of a solution at a regular singular point
    /// after a monodromy projection, which keeps the solutions of integer
    /// exponents, poles included.
    ///
    /// The chart of [`Self::regular_endpoint`] gives the Taylor coefficients
    /// `c_k` of the solution in `t`, with the destination at `t = 1`. For a
    /// pole of order `m` (in `s = 1 - t`), `g = s^m Y` is holomorphic at the
    /// destination and its coefficients `g_k = sum_j (-1)^j C(m, j) c_(k-j)`
    /// decay geometrically, while those of `Y` grow like `k^(m - 1)`. The
    /// Laurent coefficients are those of `g` at `s = 0`: the constant term is
    /// `(-1)^m sum_k C(k, m) g_k` and the coefficient of `s^(i - m)` is
    /// `(-1)^i sum_k C(k, i) g_k`. The pole order of each value is the
    /// smallest `m` from zero whose terms `C(k, m) g_k` pass the tail test of
    /// [`Self::regular_endpoint`] (geometric decay, or the noise floor) on the
    /// scale of its largest Laurent coefficient, at least one; for a value with
    /// `m = 0` the result is that of [`Self::regular_endpoint`]. A solution
    /// with a non-integer exponent or a logarithm at the destination, a pole of
    /// a higher order, or a singular point nearer than the destination fails
    /// with [`Error::Accuracy`], which names the values that fail and the level
    /// of their last terms. The Taylor polynomial of `Y` must satisfy the exact
    /// connection at a point of the segment where it converges (see
    /// [`LaurentEndpoint::midpoint_defect`]).
    #[allow(clippy::too_many_arguments)]
    pub fn laurent_endpoint(
        &self,
        source: &BTreeMap<Symbol, Atom>,
        destination: &BTreeMap<Symbol, Atom>,
        coefficients: &[Vec<C>],
        errors: &[Vec<Float>],
        p: Precision,
        order: usize,
        max_pole_order: usize,
        context: &RunContext,
    ) -> Result<LaurentEndpoint> {
        self.checked_laurent(
            source,
            destination,
            coefficients,
            errors,
            p,
            order,
            max_pole_order,
            true,
            context,
        )
    }

    /// [`Self::laurent_endpoint`] that does not fail on the tail test of single
    /// values: those that pass it for no pole order are listed in
    /// [`LaurentEndpoint::unconverged`], with infinite errors, and the others
    /// are those of [`Self::laurent_endpoint`]. For diagnosing an input that is
    /// meromorphic at the destination only up to a small admixture of other
    /// solutions.
    #[allow(clippy::too_many_arguments)]
    pub fn laurent_endpoint_partial(
        &self,
        source: &BTreeMap<Symbol, Atom>,
        destination: &BTreeMap<Symbol, Atom>,
        coefficients: &[Vec<C>],
        errors: &[Vec<Float>],
        p: Precision,
        order: usize,
        max_pole_order: usize,
        context: &RunContext,
    ) -> Result<LaurentEndpoint> {
        self.checked_laurent(
            source,
            destination,
            coefficients,
            errors,
            p,
            order,
            max_pole_order,
            false,
            context,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn checked_laurent(
        &self,
        source: &BTreeMap<Symbol, Atom>,
        destination: &BTreeMap<Symbol, Atom>,
        coefficients: &[Vec<C>],
        errors: &[Vec<Float>],
        p: Precision,
        order: usize,
        max_pole_order: usize,
        strict: bool,
        context: &RunContext,
    ) -> Result<LaurentEndpoint> {
        if max_pole_order > MAX_LAURENT_POLE_ORDER {
            return Err(Error::InvalidInput(format!(
                "laurent_endpoint removes poles of order at most {MAX_LAURENT_POLE_ORDER}"
            )));
        }
        if binomial(order + 1, max_pole_order + 1).is_none() {
            return Err(Error::InvalidInput(
                "laurent_endpoint: the Taylor order is too large for this pole order".into(),
            ));
        }
        self.endpoint(
            "laurent_endpoint",
            source,
            destination,
            coefficients,
            errors,
            p,
            order,
            max_pole_order,
            strict,
            context,
        )
    }

    /// [`Self::laurent_endpoint`], also for [`Self::regular_endpoint`] with
    /// `max_pole_order = 0`; with `strict`, a value that fails the tail test
    /// fails the call.
    #[allow(clippy::too_many_arguments)]
    fn endpoint(
        &self,
        name: &str,
        source: &BTreeMap<Symbol, Atom>,
        destination: &BTreeMap<Symbol, Atom>,
        coefficients: &[Vec<C>],
        errors: &[Vec<Float>],
        p: Precision,
        order: usize,
        max_pole_order: usize,
        strict: bool,
        context: &RunContext,
    ) -> Result<LaurentEndpoint> {
        context.cancellation.check()?;
        let connection = &*self.connection;
        let n = connection.dimension;
        let count = coefficients.len();
        if count == 0 || count > connection.orders || coefficients.iter().any(|c| c.len() != n) {
            return Err(Error::InvalidInput(format!(
                "{name} needs the coefficients of 1 to the prepared number of epsilon \
                 orders, each with one value per master"
            )));
        }
        if !connection.roots.is_empty() {
            return Err(Error::Unsupported(format!(
                "{name} supports connections without registered roots"
            )));
        }
        if order < 8 {
            return Err(Error::InvalidInput(format!(
                "{name} needs a Taylor order of at least 8"
            )));
        }
        if !errors.is_empty() && (errors.len() != count || errors.iter().any(|e| e.len() != n)) {
            return Err(Error::InvalidInput(format!(
                "{name} needs one error per coefficient, or none"
            )));
        }
        let ends = [source, destination]
            .map(|point| gaussian_coordinates(&connection.variables, point))
            .into_iter()
            .collect::<Result<Vec<_>>>()?;
        if ends[0] == ends[1] {
            return Err(Error::InvalidInput(format!(
                "{name} needs distinct end points"
            )));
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
                                "{name}: the sums of the series cancel beyond \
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
        let negated = |x: Float| wide.real(0).sub_round(&x, wide.bits, Nearest);
        let narrow = |x: &Float, y: &Float| {
            C::new(
                Float::with_val(p.bits, x.as_raw()),
                Float::with_val(p.bits, y.as_raw()),
            )
        };
        // log2 of a bound of the modulus of a coefficient, sqrt(2) max(|re|, |im|),
        // without the underflow of binary64.
        let log_modulus = |re: &Float, im: &Float| {
            let part = |x: &Float| {
                let raw = x.as_raw();
                if raw.is_zero() {
                    f64::NEG_INFINITY
                } else {
                    let (mantissa, exponent) = raw.to_f64_exp();
                    mantissa.abs().log2() + f64::from(exponent)
                }
            };
            part(re).max(part(im)) + 0.5
        };
        let input = (0..n * count)
            .map(|target| {
                errors
                    .get(target / n)
                    .map_or(0.0, |errors| errors[target % n].to_f64().abs())
            })
            .collect::<Vec<_>>();
        let carried = propagated_errors(&layout, &rows, order, &input);
        let terms = ((order + 1) as f64).log2();
        // The coefficients of s^m Y: g_k = sum_j (-1)^j C(m, j) c_(k-j).
        let shifted = |series: &[Float], m: usize| {
            (0..=order)
                .map(|k| {
                    let mut g = series[k].clone();
                    for j in 1..=m.min(k) {
                        let weight = wide.real(binomial(m, j).expect("small binomial"));
                        let term = series[k - j].mul_round(&weight, wide.bits, Nearest);
                        g = if j % 2 == 1 {
                            g.sub_round(&term, wide.bits, Nearest)
                        } else {
                            g.add_round(&term, wide.bits, Nearest)
                        };
                    }
                    g
                })
                .collect::<Vec<_>>()
        };
        // The terms C(k, i) g_k of the coefficient of s^i of g.
        let weighted = |g: &[Float], i: usize| {
            g.iter()
                .enumerate()
                .map(|(k, x)| {
                    let weight = wide.real(binomial(k, i).expect("checked binomial"));
                    x.mul_round(&weight, wide.bits, Nearest)
                })
                .collect::<Vec<_>>()
        };
        // The constant term of one value with a pole of order m, its tail test
        // and its errors.
        let evaluate = |target: usize, m: usize| -> Term {
            let (c_re, c_im) = (&solution.real[target], &solution.imaginary[target]);
            let mut poles = vec![C::new(wide.real(0), wide.real(0)); m];
            let (re, im, x, y, scale, largest_coefficient) = if m == 0 {
                let (x, y) = (sum(c_re), sum(c_im));
                let scale = x.to_f64().hypot(y.to_f64()).max(1.0);
                (
                    std::borrow::Cow::Borrowed(c_re.as_slice()),
                    std::borrow::Cow::Borrowed(c_im.as_slice()),
                    x,
                    y,
                    scale,
                    0.0,
                )
            } else {
                let largest_coefficient = c_re
                    .iter()
                    .zip(c_im)
                    .map(|(a, b)| a.to_f64().hypot(b.to_f64()))
                    .fold(0.0_f64, f64::max);
                let (g_re, g_im) = (shifted(c_re, m), shifted(c_im, m));
                let mut scale = 1.0_f64;
                for i in 0..m {
                    let sign = |x: Float| if i % 2 == 1 { negated(x) } else { x };
                    let (a, b) = if i == 0 {
                        (sum(&g_re), sum(&g_im))
                    } else {
                        (sum(&weighted(&g_re, i)), sum(&weighted(&g_im, i)))
                    };
                    let (a, b) = (sign(a), sign(b));
                    scale = scale.max(a.to_f64().hypot(b.to_f64()));
                    // The coefficient of s^i of g is that of s^-(m - i) of Y.
                    poles[m - i - 1] = narrow(&a, &b);
                }
                let (w_re, w_im) = (weighted(&g_re, m), weighted(&g_im, m));
                let sign = |x: Float| if m % 2 == 1 { negated(x) } else { x };
                let (x, y) = (sign(sum(&w_re)), sign(sum(&w_im)));
                let scale = scale.max(x.to_f64().hypot(y.to_f64()));
                (
                    std::borrow::Cow::Owned(w_re),
                    std::borrow::Cow::Owned(w_im),
                    x,
                    y,
                    scale,
                    largest_coefficient,
                )
            };
            let log_term = |k: usize| log_modulus(&re[k], &im[k]);
            // Decay over the last half, from the largest terms of its two quarters.
            let half = order / 2;
            let quarter = (order - half) / 2;
            let largest = |range: std::ops::Range<usize>| {
                range.map(log_term).fold(f64::NEG_INFINITY, f64::max)
            };
            let early = largest(half..half + quarter);
            let late = largest(half + quarter..order + 1);
            let mut own_rest = f64::NEG_INFINITY;
            let mut measured = None;
            // Below the floor, as many more coefficients as the series has
            // stay 8 bits below the precision.
            let floor = scale.log2() - f64::from(p.bits) - terms - 8.0;
            let at_floor = late > f64::NEG_INFINITY && late <= floor;
            if at_floor {
                own_rest = late + terms - scale.log2();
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
                own_rest = if ratio < 1.0 {
                    let envelope = (half + quarter..order + 1)
                        .map(|k| log_term(k) + (order - k) as f64 * decay)
                        .fold(f64::NEG_INFINITY, f64::max);
                    envelope + decay - (1.0 - ratio).log2() - scale.log2()
                } else {
                    f64::INFINITY
                };
                measured = Some(ratio);
            }
            // The carried input errors summed at m = 1, with their own
            // geometric tail beyond the order where the series decays, the
            // remainder of the series and the rounding of the sum. For a
            // pole, those of s^m Y weighted as its terms, without
            // cancellations.
            let shifted_errors;
            let series = if m == 0 {
                &carried[target]
            } else {
                let errors = &carried[target];
                shifted_errors = (0..=order)
                    .map(|k| {
                        let g = (0..=m.min(k))
                            .map(|j| binomial(m, j).expect("small") as f64 * errors[k - j])
                            .sum::<f64>();
                        binomial(k, m).expect("checked") as f64 * g
                    })
                    .collect::<Vec<_>>();
                &shifted_errors
            };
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
            // The rounding of the coefficients, carried into the terms of a
            // pole: sum_k C(k, m) 2^m max |c| = 2^m C(order + 1, m + 1) max |c|.
            let rounded = if m == 0 {
                scale
            } else {
                let count = (0..=m).fold(1.0_f64, |product, i| {
                    product * (order + 1 - i) as f64 / (i + 1) as f64
                });
                scale.max(2.0_f64.powi(m as i32) * count * largest_coefficient)
            };
            let rounding = (order as f64 + 4.0) * 2.0_f64.powi(-(wide.bits as i32)) * rounded
                // The rounding of the value to the bits of `p`.
                + 2.0_f64.powi(-(p.bits as i32)) * x.to_f64().hypot(y.to_f64());
            Term {
                value: narrow(&x, &y),
                poles,
                error: (carried_sum + remainder + rounding) * (1.0 + 1e-12),
                series_error: (remainder + rounding) * (1.0 + 1e-12),
                tail_log2: own_rest,
                last_log2: late - scale.log2(),
                ratio: measured,
                at_floor,
            }
        };
        // Each value at the smallest pole order that passes the tail test.
        let size = n * count;
        let mut chosen: Vec<Option<(usize, Term)>> = vec![None; size];
        // Of a value that passes for no pole order: the pole order whose last
        // terms are smallest.
        let mut smallest: Vec<Option<(usize, Term)>> = vec![None; size];
        // The largest remainder estimate and decay over every value without a
        // pole, for the message of regular_endpoint.
        let (mut regular_tail, mut regular_ratio) = (f64::NEG_INFINITY, 0.0_f64);
        for m in 0..=max_pole_order {
            context.cancellation.check()?;
            for target in 0..size {
                if chosen[target].is_some() {
                    continue;
                }
                let term = evaluate(target, m);
                if m == 0 {
                    regular_tail = regular_tail.max(term.tail_log2);
                    regular_ratio = regular_ratio.max(term.ratio.unwrap_or(0.0));
                }
                if term.tail_log2 <= -f64::from(p.bits) {
                    chosen[target] = Some((m, term));
                } else if smallest[target]
                    .as_ref()
                    .is_none_or(|(_, best)| term.last_log2 < best.last_log2)
                {
                    smallest[target] = Some((m, term));
                }
            }
        }
        let unconverged = (0..size)
            .filter(|&target| chosen[target].is_none())
            .map(|target| (target / n, target % n))
            .collect::<Vec<_>>();
        if strict && !unconverged.is_empty() {
            if max_pole_order == 0 {
                return Err(Error::Accuracy(format!(
                    "regular_endpoint: the Taylor series does not converge to the precision at the \
                     destination (tail bound 2^{regular_tail:.1} at order {order}, decay {regular_ratio:.4} \
                     per order): the solution is not holomorphic there, or a singular point is nearer \
                     than the destination"
                )));
            }
            let mut failing = unconverged
                .iter()
                .map(|&(e, row)| {
                    let (m, term) = smallest[e * n + row]
                        .as_ref()
                        .expect("an unconverged value");
                    (term.last_log2, e, row, *m, term.ratio.unwrap_or(f64::NAN))
                })
                .collect::<Vec<_>>();
            failing.sort_by(|a, b| b.0.total_cmp(&a.0));
            let listed = failing
                .iter()
                .take(6)
                .map(|(last, e, row, m, ratio)| {
                    format!(
                        "order {e}, component {row}: last terms 2^{last:.1} at pole order {m}, \
                         decay {ratio:.4}"
                    )
                })
                .collect::<Vec<_>>()
                .join("; ");
            return Err(Error::Accuracy(format!(
                "{name}: {} of {size} values pass the tail test for no pole order up to \
                 {max_pole_order} at order {order}, the largest last terms first ({listed}): the \
                 solution is not meromorphic there with a pole of at most that order, or a singular \
                 point is nearer than the destination",
                unconverged.len()
            )));
        }
        let selected = (0..size)
            .map(|target| match chosen[target].take() {
                Some(selected) => (true, selected),
                None => {
                    let (m, mut term) = smallest[target].take().expect("an unconverged value");
                    term.error = f64::INFINITY;
                    term.series_error = f64::INFINITY;
                    (false, (m, term))
                }
            })
            .collect::<Vec<_>>();
        let pole_order = selected.iter().map(|(_, (m, _))| *m).max().unwrap_or(0);
        let (mut tail_log2, mut convergence_ratio) = (f64::NEG_INFINITY, 0.0_f64);
        let mut floor_limited = 0;
        for (converged, (_, term)) in &selected {
            if *converged {
                tail_log2 = tail_log2.max(term.tail_log2);
                convergence_ratio = convergence_ratio.max(term.ratio.unwrap_or(0.0));
                floor_limited += usize::from(term.at_floor);
            }
        }
        let by_value = |f: &dyn Fn(usize, &Term) -> f64| {
            (0..count)
                .map(|e| {
                    (0..n)
                        .map(|row| {
                            let (_, (m, term)) = &selected[e * n + row];
                            f(*m, term)
                        })
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        let errors = by_value(&|_, term| term.error);
        let series_errors = by_value(&|_, term| term.series_error);
        let tail_error_log2_by_value = by_value(&|_, term| term.tail_log2);
        let last_terms_log2_by_value = by_value(&|_, term| term.last_log2);
        let pole_orders = (0..count)
            .map(|e| (0..n).map(|row| selected[e * n + row].1.0).collect())
            .collect::<Vec<Vec<usize>>>();
        let poles = (1..=pole_order)
            .map(|j| {
                (0..count)
                    .map(|e| {
                        (0..n)
                            .map(|row| {
                                let (_, (m, term)) = &selected[e * n + row];
                                if j <= *m {
                                    term.poles[j - 1].clone()
                                } else {
                                    C::new(p.real(0), p.real(0))
                                }
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect::<Vec<Vec<Vec<C>>>>();
        let values = (0..count)
            .map(|e| {
                (0..n)
                    .map(|row| selected[e * n + row].1.1.value.clone())
                    .collect()
            })
            .collect::<Vec<Vec<C>>>();
        let precision = 2.0_f64.powi(-(p.bits as i32));
        // The differential defect against the exact connection at the midpoint,
        // or, with a pole at the destination (where the series converges like
        // t^k only), at t = 2^-j, where the truncation stays below the
        // precision.
        let depth = if pole_order == 0 {
            1
        } else {
            let needed = f64::from(p.bits) + 2.0 * terms + 16.0;
            ((needed / order as f64).ceil() as i64).max(1)
        };
        if depth > 62 {
            return Err(Error::InvalidInput(format!(
                "{name}: the Taylor order is too small for a defect test at this precision"
            )));
        }
        let middle = dyadic(1, 1_i64 << depth)?;
        let middle_point = numbers.point(&middle, &[])?;
        let one = RealArithmetic::scaled(wide, &Integer::one());
        let matrix = numbers.matrix_at(&middle, &one, count, &middle_point)?;
        let half = wide
            .real(1)
            .div_round(&wide.real(1_i64 << depth), wide.bits, Nearest);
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
                "{name}: the Taylor polynomial misses the connection at the midpoint \
                 (defect {midpoint_defect:.3e})"
            )));
        }
        Ok(LaurentEndpoint {
            values,
            pole_orders,
            pole_order,
            poles,
            errors,
            series_errors,
            unconverged,
            tail_error_log2_by_value,
            last_terms_log2_by_value,
            tail_error: tail_log2.exp2(),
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
