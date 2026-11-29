//! One chart of an integration: Taylor recurrence, step selection and
//! the local error estimate.
use super::*;

pub(super) struct Accepted<A: Arithmetic> {
    pub(super) values: Vec<A::Number>,
    /// Largest modulus of a Taylor coefficient of every component.
    pub(super) scales: Vec<f64>,
    pub(super) roots: Vec<A::Number>,
    pub(super) truncation: f64,
    pub(super) rounding: f64,
    /// Upper bound of the integral over the step of the weighted operator
    /// norm `max_{e,i} sum_j |A_ij| w_{e-1,j} / w_{e,i}` of the connection.
    pub(super) integrated_norm: f64,
    /// Rounding of the final polynomial evaluation, per component.
    pub(super) evaluation: Vec<f64>,
    /// Local error estimate of this step, per component.
    pub(super) local: Vec<f64>,
    /// Upper bound of the integral over the step of the modulus of every
    /// connection entry.
    pub(super) entry_integrals: Vec<f64>,
}

/// Sub-intervals of a step over which the supremum of every connection entry
/// is bounded separately for the weighted norm. More sub-intervals bring the
/// bound closer to the integral of the norm; each costs one pass over the
/// moduli of the connection series.
pub(super) const NORM_INTERVALS: usize = 4;

/// Estimate of `sum_{l >= n} t_l` for the moduli `t_0, ..., t_{n-1}` of the
/// terms of a series evaluated at a point whose ratio to the radius of
/// convergence is `ratio`. The largest of the last six terms is carried to the
/// last index as if the terms fell like `ratio^l`, continued geometrically and
/// doubled. Taking the largest of six terms keeps the estimate when single
/// terms vanish, as every other term of an even or odd series does. The
/// geometric decay assumes that the singularities on the circle of
/// convergence are poles, logarithms or algebraic branch points, whose
/// coefficients carry at most slowly varying factors on top of
/// `radius^-l`; the factor two covers those factors, not arbitrary growth.
///
/// The products are plain binary64 products, all with factors at most one
/// after the first; callers add an [`underflow_slack`].
pub(super) fn geometric_tail(terms: &[f64], ratio: f64) -> f64 {
    2.0 * carried_term(terms, ratio) * ratio / (1.0 - ratio)
}

/// The largest of the last six terms, each carried to the last index as if
/// the terms fell like `ratio^l`. Where a power of the ratio leaves the
/// binary64 normal range, the term is carried one factor at a time instead:
/// the power alone loses its precision or vanishes, its product with a large
/// term need not.
fn carried_term(terms: &[f64], ratio: f64) -> f64 {
    let mut carried = 0.0_f64;
    let mut power = 1.0;
    for (steps, &term) in terms.iter().rev().take(6).enumerate() {
        let term = if power >= f64::MIN_POSITIVE {
            term * power
        } else {
            (0..steps).fold(term, |term, _| term * ratio)
        };
        carried = nan_max(carried, term);
        power *= ratio;
    }
    carried
}

/// Upper bounds over one step of length `span` (in the chart variable) for a
/// connection given by the moduli of its series coefficients.
///
/// `entry_integrals[index]` bounds `int_0^span |A_index(m)| dm` from
/// `|A(m)| <= sum_l |a_l| m^l`; it feeds the componentwise propagation.
///
/// The returned norm bounds `int_0^span ||A(m)||_W dm` for the weighted
/// operator norm `||A||_W = max_{e,i} sum_j |A_ij| w_{e-1,j} / w_{e,i}` of the
/// epsilon-graded connection, which the Dyson series needs. A maximum of
/// integrals would not do: rows that peak in different parts of the step make
/// the integral of the maximum larger. On each of `NORM_INTERVALS` equal
/// sub-intervals every entry is bounded by its supremum
/// `sum_l |a_l| b^l` at the sub-interval's right end `b`, so the maximum over
/// rows of those suprema, times the sub-interval length, bounds the integral
/// of the norm there.
///
/// `matrix_errors` are the rounding estimates of the entries: both bounds
/// include them, so that errors are also propagated by the part of an entry
/// that its computed series lacks, as where its letters cancel to zero in the
/// working arithmetic. `powers` are the powers of `span` from
/// [`span_powers`], at least as many as the series have coefficients.
#[allow(clippy::too_many_arguments)]
pub(super) fn connection_bounds(
    kernel: &CanonicalKernel,
    count: usize,
    weights: &[f64],
    matrix_moduli: &[Vec<f64>],
    matrix_errors: &EntryRounding,
    span: f64,
    powers: &[f64],
    ratio: f64,
) -> (Vec<f64>, f64) {
    let n = kernel.dimension;
    // Per entry: the integral bound, and its suprema at the right ends of the
    // sub-intervals. With `t_l = |a_l| span^l`, the supremum at the fraction
    // `f` of the step is `sum_l t_l f^l` plus the tail of those terms, whose
    // largest carried term `max_l t_l f^l (ratio f)^(n-1-l)` over the last six
    // is `f^(n-1)` times the one at `f = 1`. All series have the same length.
    let length = matrix_moduli.first().map_or(0, Vec::len);
    let last = length.saturating_sub(1) as i32;
    let interval_length = span / NORM_INTERVALS as f64;
    let integral_factors = (0..length)
        .map(|l| span / (l + 1) as f64)
        .collect::<Vec<_>>();
    let mut fractions = [0.0_f64; NORM_INTERVALS];
    let mut tail_factors = [0.0_f64; NORM_INTERVALS];
    for (k, (fraction, factor)) in fractions.iter_mut().zip(&mut tail_factors).enumerate() {
        *fraction = (k + 1) as f64 / NORM_INTERVALS as f64;
        let scaled = ratio * *fraction;
        // A power below the binary64 range is raised to its normal floor,
        // and so is its product with the ratio: the factor multiplies a
        // carried term that may be large.
        let power = fraction.powi(last).max(f64::MIN_POSITIVE);
        *factor = mul_up(2.0 * power, scaled) / (1.0 - scaled);
    }
    let mut integrals = Vec::with_capacity(matrix_moduli.len());
    let mut suprema = vec![[0.0_f64; NORM_INTERVALS]; matrix_moduli.len()];
    let mut terms = Vec::with_capacity(length);
    let mut integral_terms = Vec::with_capacity(length);
    for (index, (moduli, supremum)) in matrix_moduli.iter().zip(&mut suprema).enumerate() {
        let error = matrix_errors.value(index);
        terms.clear();
        integral_terms.clear();
        // Every factor below is at most one (the tail factors at most
        // 8/3), so plain products lose at most half a subnormal unit each
        // below the binary64 range; the slack covers that for a series with
        // a nonzero coefficient, whose modulus is at least f64::MIN_POSITIVE.
        let slack = underflow_slack(moduli.len(), moduli.iter().any(|&modulus| modulus > 0.0));
        for ((modulus, factor), power) in moduli.iter().zip(&integral_factors).zip(powers) {
            let term = modulus * power;
            terms.push(term);
            integral_terms.push(term * factor);
        }
        integrals.push(
            integral_terms.iter().sum::<f64>()
                + geometric_tail(&integral_terms, ratio)
                + slack
                + mul_up(error, span),
        );
        let carried = carried_term(&terms, ratio);
        // The Horner sums at the four fractions, as independent chains in one
        // pass.
        let mut sums = [0.0_f64; NORM_INTERVALS];
        for &term in terms.iter().rev() {
            for (sum, &fraction) in sums.iter_mut().zip(&fractions) {
                *sum = *sum * fraction + term;
            }
        }
        for ((value, sum), &factor) in supremum.iter_mut().zip(sums).zip(&tail_factors) {
            *value = sum + carried * factor + slack + error;
        }
    }
    let mut integrated_norm = 0.0_f64;
    for interval in 0..NORM_INTERVALS {
        let mut norm = 0.0_f64;
        for e in 1..count {
            for row in 0..n {
                let mut sum = 0.0;
                for index in kernel.rows[row].clone() {
                    sum += suprema[index][interval]
                        * weights[(e - 1) * n + kernel.entries[index].column];
                }
                norm = nan_max(norm, div_up(sum, weights[e * n + row]));
            }
        }
        integrated_norm += mul_up(norm, interval_length);
    }
    (integrals, integrated_norm)
}

pub(super) struct Run<'a, A: Arithmetic> {
    pub(super) kernel: &'a CanonicalKernel,
    pub(super) ar: A,
    pub(super) tables: &'a Tables<A>,
    pub(super) exact: &'a ExactLine<'a>,
    pub(super) count: usize,
    pub(super) start: &'a [Rational],
    pub(super) direction: &'a [Rational],
    pub(super) weights: &'a [f64],
    pub(super) singularities: &'a Singularities,
    /// Local error budget on the scale `max(1, |value|)`.
    pub(super) budget: f64,
    pub(super) max_order: usize,
    /// Largest local rounding estimate, relative to the budget's scale, of a
    /// chart that rounding alone kept from its budget.
    pub(super) rounding_floor: &'a std::cell::Cell<f64>,
}

/// A step below the binary64 normal range: no chart can be built from it.
fn step_underflow() -> Error {
    Error::Numerical("canonical kernel step underflowed below the binary64 normal range".into())
}

/// Rounding estimates of the connection entries.
pub(super) enum EntryRounding {
    /// In binary64, where every letter estimate and every product with a
    /// constant's modulus is a normal number: the plain sums of earlier
    /// versions.
    Plain(Vec<f64>),
    /// With the wide exponent of the letter estimates, above 1075 bits or for
    /// constants below the binary64 range, so that a coefficient of 10^300
    /// does not multiply an estimate raised to the binary64 floor.
    Wide(Vec<Wide>),
}

impl EntryRounding {
    /// The estimate of one entry in binary64.
    pub(super) fn value(&self, index: usize) -> f64 {
        match self {
            Self::Plain(errors) => errors[index],
            Self::Wide(errors) => errors[index].value(),
        }
    }
}

/// `sum modulus * letter estimate` for every entry.
pub(super) fn entry_rounding<N>(
    constants: &[Vec<(usize, N, f64)>],
    letters: &[Wide],
) -> EntryRounding {
    if let Some(normal) = letters
        .iter()
        .map(|error| error.normal())
        .collect::<Option<Vec<_>>>()
    {
        let mut plain = Vec::with_capacity(constants.len());
        let mut underflow = false;
        for entry in constants {
            let mut error = 0.0;
            for (letter, _, modulus) in entry {
                let product = modulus * normal[*letter];
                underflow |=
                    (product < f64::MIN_POSITIVE) & (*modulus > 0.0) & (normal[*letter] > 0.0);
                error += product;
            }
            plain.push(error);
        }
        if !underflow {
            return EntryRounding::Plain(plain);
        }
    }
    EntryRounding::Wide(
        constants
            .iter()
            .map(|entry| {
                entry.iter().fold(Wide::ZERO, |sum, (letter, _, modulus)| {
                    sum.plus(letters[*letter].times(*modulus))
                })
            })
            .collect(),
    )
}

/// Maximum of two error accounts that keeps a NaN instead of dropping it.
pub(super) fn nan_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

impl<A: Arithmetic> Run<'_, A> {
    /// An exact coordinate rounded once. The letter parts with registered
    /// roots are evaluated from these numbers, so in double-double arithmetic
    /// a coordinate that is not exactly zero must lie in the domain (see
    /// [`in_domain`]), or the run ends with `InsufficientPrecision`.
    fn coordinate(&self, value: &Rational, what: &str) -> Result<A::Number> {
        let rounded = self.ar.rational(value, &Rational::zero());
        if self.exact.numerical {
            check_value(self.ar, &rounded, value.is_zero(), what)?;
        }
        Ok(rounded)
    }

    pub(super) fn point(&self, parameter: &Rational) -> Result<Vec<A::Number>> {
        self.start
            .iter()
            .zip(self.direction)
            .map(|(x, d)| self.coordinate(&(x + &(parameter * d)), "a coordinate of a chart point"))
            .collect()
    }

    /// The segment direction times the chart unit, rounded once.
    pub(super) fn scaled_direction(&self, unit: &Rational) -> Result<Vec<A::Number>> {
        self.direction
            .iter()
            .map(|d| self.coordinate(&(d * unit), "a component of the chart direction"))
            .collect()
    }

    /// In double-double arithmetic, every product of a constant with the size
    /// of a letter's logarithmic derivative that is not zero must lie in the
    /// domain: the connection entries are formed from these products, and
    /// the solution's series from products with them. The smallest and the
    /// largest constant of each letter decide.
    fn check_products(&self, connection: &Connection<A>) -> Result<()> {
        if self.ar.bounded() {
            for ((&size, &smallest), &largest) in connection
                .letter_sizes
                .iter()
                .zip(&self.tables.smallest_constants)
                .zip(&self.tables.largest_constants)
            {
                if size != 0.0 && !(in_domain(mul_up(smallest, size)) && in_domain(largest * size))
                {
                    return Err(outside_double_double(
                        "a constant times the logarithmic derivative of a letter",
                    ));
                }
            }
        }
        Ok(())
    }

    /// Connection matrix entries at one exact point, from the exact letters,
    /// in the chart variable of `unit`.
    pub(super) fn matrix_at(
        &self,
        parameter: &Rational,
        unit: &Rational,
        direction: &[A::Number],
        signs: &[A::Number],
    ) -> Result<Vec<A::Number>> {
        let ar = self.ar;
        let connection = self.kernel.connection(
            ar,
            self.tables,
            self.exact,
            parameter,
            unit,
            &self.point(parameter)?,
            direction,
            signs,
            1,
            self.budget * CONJUGATE_SHARE,
        )?;
        self.check_products(&connection)?;
        Ok(self
            .tables
            .constants
            .iter()
            .map(|letters| {
                letters.iter().fold(ar.zero(), |sum, (letter, c, _)| {
                    ar.add(&sum, &ar.mul(c, &connection.letters[*letter][0]))
                })
            })
            .collect())
    }

    /// One chart from `center` and the largest accepted step inside it.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn step(
        &self,
        center: &Rational,
        values: &[A::Number],
        signs: &[A::Number],
        diagnostics: &mut KernelDiagnostics,
        context: &RunContext,
    ) -> Result<(Rational, Accepted<A>)> {
        let ar = self.ar;
        let n = self.kernel.dimension;
        let size = n * self.count;
        let one = Rational::one();
        let remaining_exact = &one - center;
        let remaining = remaining_exact.to_f64();
        let radius = self.singularities.radius(center);
        if !(radius > 0.0) {
            return Err(Error::Numerical(
                "chart center reached a singular point of the canonical connection".into(),
            ));
        }
        // Steps, ratios and tails are binary64 quantities: a distance below
        // its normal range has lost its relative accuracy, and every step
        // drawn from it would underflow.
        if radius < f64::MIN_POSITIVE {
            return Err(Error::Numerical(format!(
                "a singular point of the canonical connection lies {radius:e} from the chart center, below the binary64 range of the step control"
            )));
        }
        // Choose the step first and the order from it: a short step inside a
        // large disk needs few orders.
        let digits = -self.budget.log10();
        let floor = 10.0_f64.powf(-(digits + 1.5) / (self.max_order.max(8) as f64 - 2.0));
        let limit = radius * STEP_FRACTION.min(floor);
        let (mut step_exact, mut step) = if remaining <= limit {
            (remaining_exact.clone(), remaining)
        } else {
            let rounded = round_step(limit);
            (exact_f64(rounded)?, rounded)
        };
        // The step becomes the chart unit, which every series of the chart
        // is divided by, so it must not round to zero; a subnormal step has
        // lost its relative accuracy.
        if !(step >= f64::MIN_POSITIVE) {
            return Err(step_underflow());
        }
        let ratio = div_up(step, radius);
        let order =
            (((digits + 1.5) / -ratio.log10()).ceil() as usize + 2).clamp(8, self.max_order.max(8));
        diagnostics.series_order = diagnostics.series_order.max(order);
        diagnostics.largest_step_ratio = diagnostics.largest_step_ratio.max(ratio);
        // Every series of this chart is expanded in m = (l - center) / unit,
        // with the first proposed step as unit. Its coefficients then fall
        // like (step / radius)^k instead of growing like radius^-k, so no
        // account overflows however close the nearest singular point is.
        let unit = step_exact.clone();
        let direction = self.scaled_direction(&unit)?;

        let kernel_stage = stage(Stage::KernelSeries);
        let connection = self.kernel.connection(
            ar,
            self.tables,
            self.exact,
            center,
            &unit,
            &self.point(center)?,
            &direction,
            signs,
            order,
            self.budget * CONJUGATE_SHARE,
        )?;
        self.check_products(&connection)?;
        // Connection series position by position, with binary64 moduli for
        // the error bounds.
        let mut matrix = Vec::with_capacity(self.kernel.entries.len());
        let mut matrix_shapes = Vec::with_capacity(self.kernel.entries.len());
        let mut matrix_moduli = Vec::with_capacity(self.kernel.entries.len());
        for letters in &self.tables.constants {
            let mut series = vec![ar.zero(); order];
            for (letter, constant, _) in letters {
                for (total, value) in series.iter_mut().zip(&connection.letters[*letter]) {
                    *total = ar.add(total, &ar.mul(constant, value));
                }
            }
            matrix_moduli.push(series.iter().map(|a| ar.magnitude(a)).collect::<Vec<_>>());
            matrix_shapes.push(ar.shape(&series));
            matrix.push(series);
        }
        let matrix_errors = entry_rounding(&self.tables.constants, &connection.letter_errors);
        drop(kernel_stage);

        let recurrence_stage = stage(Stage::Recurrence);
        // Component-major solution series: the convolutions then read
        // contiguous memory.
        let mut solution = values
            .iter()
            .map(|value| {
                let mut series = Vec::with_capacity(order + 1);
                series.push(value.clone());
                series
            })
            .collect::<Vec<_>>();
        for k in 0..order {
            context.cancellation.check()?;
            for series in solution.iter_mut().take(n) {
                series.push(ar.zero());
            }
            for e in 1..self.count {
                // The leading epsilon order is constant along the path, so
                // only its zeroth Taylor coefficient feeds the next order.
                let first = if e == 1 { k } else { 0 };
                for row in 0..n {
                    let sum = ar.row_convolution(
                        self.kernel.rows[row].clone(),
                        &self.kernel.columns,
                        (e - 1) * n,
                        &matrix,
                        &matrix_shapes,
                        &solution,
                        k,
                        first,
                    );
                    let next = ar.over_integer(&sum, k + 1);
                    solution[e * n + row].push(next);
                }
            }
        }
        let solution_moduli = solution
            .iter()
            .map(|series| series.iter().map(|a| ar.magnitude(a)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        // The largest modulus of every component's series, NaN if one is. In
        // double-double arithmetic none lies above the domain (an overflow
        // is infinite) or is NaN.
        let solution_scales = solution_moduli
            .iter()
            .map(|moduli| moduli.iter().copied().fold(0.0, nan_max))
            .collect::<Vec<_>>();
        if ar.bounded() && solution_scales.iter().any(|&scale| !(scale <= DOMAIN_HIGH)) {
            return Err(outside_double_double(
                "the solution's series at a chart center",
            ));
        }
        drop(recurrence_stage);

        let _checks = stage(Stage::AcceptanceChecks);
        let zero = Rational::zero();
        for attempt in 0..=MAX_HALVINGS {
            context.cancellation.check()?;
            if attempt > 0 {
                diagnostics.rejected_steps += 1;
                step = round_step(step / 2.0);
                if !(step >= f64::MIN_POSITIVE) {
                    return Err(step_underflow());
                }
                step_exact = exact_f64(step)?;
            }
            let ratio = div_up(step, radius);
            // The step in the chart variable: 1, then at most 1/2, 1/4, ...
            // (a halved step is rounded down to 24 significant bits).
            let span_exact = &step_exact / &unit;
            let span = span_exact.to_f64();
            // Values, derivatives, Taylor tails and evaluation rounding at
            // the end of the step.
            let h = ar.rational(&span_exact, &zero);
            let half_exact = &step_exact / &Rational::from(2);
            let half = ar.rational(&(&span_exact / &Rational::from(2)), &zero);
            let mut end = Vec::with_capacity(size);
            let mut end_derivative = Vec::with_capacity(size);
            let mut middle = Vec::with_capacity(size);
            let mut middle_derivative = Vec::with_capacity(size);
            let mut tails = Vec::with_capacity(size);
            let mut sums = Vec::with_capacity(size);
            let mut terms = Vec::with_capacity(order + 1);
            let powers = span_powers(span, order + 1);
            for (series, moduli) in solution.iter().zip(&solution_moduli) {
                let (value, derivative) = horner(ar, series, &h);
                end.push(value);
                end_derivative.push(derivative);
                let (value, derivative) = horner(ar, series, &half);
                middle.push(value);
                middle_derivative.push(derivative);
                terms.clear();
                terms.extend(
                    moduli
                        .iter()
                        .zip(&powers)
                        .map(|(&modulus, &power)| modulus * power),
                );
                // The solution is analytic in the disk up to the nearest
                // singular point, where the canonical form makes it a
                // combination of logarithms and algebraic functions; the
                // neglected terms are estimated by a geometric series in the
                // step ratio (see `geometric_tail`).
                // Plain products with factors at most one: the slack covers
                // their underflow (see `underflow_slack`).
                let slack =
                    underflow_slack(moduli.len(), moduli.iter().any(|&modulus| modulus > 0.0));
                tails.push(geometric_tail(&terms, ratio) + slack);
                sums.push(terms.iter().sum::<f64>() + slack);
            }
            // Roots at the end and the middle, continued by their series.
            let roots_at = |h: &A::Number| -> Vec<A::Number> {
                connection
                    .roots
                    .iter()
                    .map(|series| horner(ar, series, h).0)
                    .collect()
            };
            let end_parameter = center + &step_exact;
            let end_roots = roots_at(&h);
            let end_matrix = match self.matrix_at(&end_parameter, &unit, &direction, &end_roots) {
                Ok(matrix) => matrix,
                Err(Error::Accuracy(_)) => continue,
                Err(error) => return Err(error),
            };
            let middle_matrix = match self.matrix_at(
                &(center + &half_exact),
                &unit,
                &direction,
                &roots_at(&half),
            ) {
                Ok(matrix) => matrix,
                Err(Error::Accuracy(_)) => continue,
                Err(error) => return Err(error),
            };
            // Differential defect of the Taylor polynomial against the
            // connection recomputed at the exact end and middle points.
            let defect = |matrix: &[A::Number],
                          values: &[A::Number],
                          derivatives: &[A::Number]|
             -> (Vec<f64>, Vec<f64>) {
                let mut defects = vec![0.0; size];
                let mut scales = vec![0.0; size];
                for e in 0..self.count {
                    for row in 0..n {
                        let mut rhs = ar.zero();
                        let mut scale = ar.magnitude(&derivatives[e * n + row]);
                        if e > 0 {
                            for index in self.kernel.rows[row].clone() {
                                let source =
                                    &values[(e - 1) * n + self.kernel.entries[index].column];
                                let product = ar.mul(&matrix[index], source);
                                scale += ar.magnitude(&product);
                                rhs = ar.add(&rhs, &product);
                            }
                        }
                        defects[e * n + row] =
                            ar.magnitude(&ar.sub(&derivatives[e * n + row], &rhs));
                        scales[e * n + row] = scale;
                    }
                }
                (defects, scales)
            };
            let (end_defect, end_scale) = defect(&end_matrix, &end, &end_derivative);
            let (middle_defect, middle_scale) = defect(&middle_matrix, &middle, &middle_derivative);
            // Bounds of the integrated connection over the step, entry by
            // entry and in the weighted operator norm.
            let (entry_integrals, integrated_norm) = connection_bounds(
                self.kernel,
                self.count,
                self.weights,
                &matrix_moduli,
                &matrix_errors,
                span,
                &powers,
                ratio,
            );
            // The letter rounding carried by the solution, see
            // `entry_rounding`.
            let mut kernel_rounding = vec![0.0_f64; size];
            for e in 1..self.count {
                for row in 0..n {
                    let entries = self.kernel.rows[row].clone();
                    let column = |index: usize| (e - 1) * n + self.kernel.entries[index].column;
                    kernel_rounding[e * n + row] = match &matrix_errors {
                        EntryRounding::Plain(errors) => entries.fold(0.0, |rounding, index| {
                            rounding + mul_up(mul_up(errors[index], span), sums[column(index)])
                        }),
                        EntryRounding::Wide(errors) => entries
                            .fold(Wide::ZERO, |rounding, index| {
                                rounding.plus(errors[index].times(span).times(sums[column(index)]))
                            })
                            .value(),
                    };
                }
            }
            if !integrated_norm.is_finite() || entry_integrals.iter().any(|x| !x.is_finite()) {
                return Err(nonfinite_account());
            }
            let mut truncation = 0.0_f64;
            let mut rounding = 0.0_f64;
            let mut evaluation = Vec::with_capacity(size);
            let mut local = Vec::with_capacity(size);
            let mut accepted = true;
            let mut precision_limited = false;
            let mut rounding_floor = 0.0_f64;
            for i in 0..size {
                // Test before taking the maximum with one, which would hide
                // a NaN.
                let magnitude = ar.magnitude(&end[i]);
                if !magnitude.is_finite() {
                    return Err(if ar.bounded() {
                        outside_double_double("a coefficient at the end of a chart")
                    } else {
                        Error::Numerical("nonfinite value in canonical kernel transport".into())
                    });
                }
                let scale = magnitude.max(1.0);
                let local_truncation = nan_max(
                    mul_up(span, nan_max(end_defect[i], middle_defect[i])),
                    tails[i],
                );
                // Rounding of the recurrence and of the defect evaluation
                // itself, of the letters, and of the final evaluation, each
                // a magnitude times the rounding unit (see
                // `Arithmetic::rounding`).
                let noise = 4.0 * ar.rounding(mul_up(span, nan_max(end_scale[i], middle_scale[i])));
                let horner_rounding = 4.0 * ar.rounding(sums[i]);
                let local_rounding = noise + kernel_rounding[i] + horner_rounding;
                if !local_truncation.is_finite() || !local_rounding.is_finite() {
                    return Err(nonfinite_account());
                }
                if local_truncation + local_rounding > self.budget * scale {
                    accepted = false;
                    // A step cannot shrink what rounding alone exceeds.
                    if local_rounding > self.budget * scale {
                        precision_limited = true;
                        rounding_floor = rounding_floor.max(div_up(local_rounding, scale));
                    }
                }
                // Quotients by large weights are kept at the binary64 floor:
                // an underflow would let the weighted bound win the minimum
                // with an erased estimate.
                truncation = truncation.max(div_up(local_truncation, self.weights[i]));
                rounding = rounding.max(div_up(local_rounding, self.weights[i]));
                evaluation.push(horner_rounding);
                local.push(local_truncation + local_rounding);
            }
            if precision_limited {
                self.rounding_floor
                    .set(self.rounding_floor.get().max(rounding_floor));
            }
            if accepted {
                return Ok((
                    end_parameter,
                    Accepted {
                        values: end,
                        scales: solution_scales,
                        roots: end_roots,
                        truncation,
                        rounding,
                        integrated_norm,
                        evaluation,
                        local,
                        entry_integrals,
                    },
                ));
            }
            if precision_limited {
                return Err(Error::InsufficientPrecision {
                    minimum_bits: ar.bits().saturating_mul(2),
                    context: "rounding of the canonical kernel exceeds its local error budget"
                        .into(),
                });
            }
        }
        Err(Error::Accuracy(format!(
            "canonical kernel chart at parameter {} did not meet its local error budget after {MAX_HALVINGS} halvings",
            center.to_f64()
        )))
    }
}
