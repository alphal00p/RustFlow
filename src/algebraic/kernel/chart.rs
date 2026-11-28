//! One chart of an integration: Taylor recurrence, step selection and
//! the local error estimate.
use super::*;

pub(super) struct Accepted<A: Arithmetic> {
    pub(super) values: Vec<A::Number>,
    pub(super) roots: Vec<A::Number>,
    pub(super) truncation: f64,
    pub(super) rounding: f64,
    pub(super) integrated_norm: f64,
    /// Rounding of the final polynomial evaluation, per component.
    pub(super) evaluation: Vec<f64>,
    /// Local error estimate of this step, per component.
    pub(super) local: Vec<f64>,
    /// Integral over the step of the modulus of every connection entry.
    pub(super) entry_integrals: Vec<f64>,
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

/// Maximum of two error accounts that keeps a NaN instead of dropping it.
pub(super) fn nan_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

impl<A: Arithmetic> Run<'_, A> {
    pub(super) fn point(&self, parameter: &Rational) -> Vec<A::Number> {
        let zero = Rational::zero();
        self.start
            .iter()
            .zip(self.direction)
            .map(|(x, d)| self.ar.rational(&(x + &(parameter * d)), &zero))
            .collect()
    }

    /// The segment direction times the chart unit, rounded once.
    pub(super) fn scaled_direction(&self, unit: &Rational) -> Vec<A::Number> {
        let zero = Rational::zero();
        self.direction
            .iter()
            .map(|d| self.ar.rational(&(d * unit), &zero))
            .collect()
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
            &self.point(parameter),
            direction,
            signs,
            1,
            self.budget * CONJUGATE_SHARE,
        )?;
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
        let radius = self.singularities.radius(center.to_f64());
        if !(radius > 0.0) {
            return Err(Error::Numerical(
                "chart center reached a singular point of the canonical connection".into(),
            ));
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
        let ratio = step / radius;
        let order =
            (((digits + 1.5) / -ratio.log10()).ceil() as usize + 2).clamp(8, self.max_order.max(8));
        diagnostics.series_order = diagnostics.series_order.max(order);
        diagnostics.largest_step_ratio = diagnostics.largest_step_ratio.max(ratio);
        // Every series of this chart is expanded in m = (l - center) / unit,
        // with the first proposed step as unit. Its coefficients then fall
        // like (step / radius)^k instead of growing like radius^-k, so no
        // account overflows however close the nearest singular point is.
        let unit = step_exact.clone();
        let direction = self.scaled_direction(&unit);

        let kernel_stage = stage(Stage::KernelSeries);
        let connection = self.kernel.connection(
            ar,
            self.tables,
            self.exact,
            center,
            &unit,
            &self.point(center),
            &direction,
            signs,
            order,
            self.budget * CONJUGATE_SHARE,
        )?;
        // Connection series position by position, with binary64 moduli for
        // the error bounds.
        let mut matrix = Vec::with_capacity(self.kernel.entries.len());
        let mut matrix_shapes = Vec::with_capacity(self.kernel.entries.len());
        let mut matrix_moduli = Vec::with_capacity(self.kernel.entries.len());
        let mut matrix_errors = Vec::with_capacity(self.kernel.entries.len());
        for letters in &self.tables.constants {
            let mut series = vec![ar.zero(); order];
            let mut error = 0.0;
            for (letter, constant, modulus) in letters {
                for (total, value) in series.iter_mut().zip(&connection.letters[*letter]) {
                    *total = ar.add(total, &ar.mul(constant, value));
                }
                error += modulus * connection.letter_errors[*letter];
            }
            matrix_moduli.push(series.iter().map(|a| ar.magnitude(a)).collect::<Vec<_>>());
            matrix_shapes.push(ar.shape(&series));
            matrix.push(series);
            matrix_errors.push(error);
        }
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
        drop(recurrence_stage);

        let _checks = stage(Stage::AcceptanceChecks);
        let epsilon = ar.epsilon();
        let zero = Rational::zero();
        for attempt in 0..=MAX_HALVINGS {
            context.cancellation.check()?;
            if attempt > 0 {
                diagnostics.rejected_steps += 1;
                step = round_step(step / 2.0);
                step_exact = exact_f64(step)?;
            }
            let ratio = step / radius;
            // The step in the chart variable: 1, then 1/2, 1/4, ... exactly.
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
            for (series, moduli) in solution.iter().zip(&solution_moduli) {
                let (value, derivative) = horner(ar, series, &h);
                end.push(value);
                end_derivative.push(derivative);
                let (value, derivative) = horner(ar, series, &half);
                middle.push(value);
                middle_derivative.push(derivative);
                let mut power = 1.0;
                let mut sum = 0.0;
                let mut tail = 0.0_f64;
                for (k, modulus) in moduli.iter().enumerate() {
                    let term = modulus * power;
                    sum += term;
                    if k + 6 > order {
                        // |c_k| radius^k, expressed at the truncation order.
                        tail = nan_max(tail, term * ratio.powi((order - k) as i32));
                    }
                    power *= span;
                }
                // Coefficients of a solution that is regular inside the disk
                // grow no faster than radius^-k, so the neglected terms are
                // bounded by a geometric series in the step ratio.
                tails.push(2.0 * tail * ratio / (1.0 - ratio));
                sums.push(sum);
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
            // Integrated weighted norm of the connection over the step, from
            // the moduli of its series with a geometric remainder.
            let mut integrated_norm = 0.0_f64;
            let mut kernel_rounding = vec![0.0; size];
            let entry_integrals = matrix_moduli
                .iter()
                .map(|moduli| {
                    let mut power = span;
                    let mut sum = 0.0;
                    let mut last = 0.0;
                    for (l, modulus) in moduli.iter().enumerate() {
                        last = modulus * power / (l + 1) as f64;
                        sum += last;
                        power *= span;
                    }
                    sum + last * ratio / (1.0 - ratio)
                })
                .collect::<Vec<_>>();
            for e in 1..self.count {
                for row in 0..n {
                    let mut norm = 0.0;
                    let mut rounding = 0.0;
                    for index in self.kernel.rows[row].clone() {
                        let column = (e - 1) * n + self.kernel.entries[index].column;
                        norm += entry_integrals[index] * self.weights[column];
                        rounding += matrix_errors[index] * span * sums[column];
                    }
                    integrated_norm = nan_max(integrated_norm, norm / self.weights[e * n + row]);
                    kernel_rounding[e * n + row] = rounding;
                }
            }
            if !integrated_norm.is_finite() {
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
                    return Err(Error::Numerical(
                        "nonfinite value in canonical kernel transport".into(),
                    ));
                }
                let scale = magnitude.max(1.0);
                let local_truncation =
                    nan_max(span * nan_max(end_defect[i], middle_defect[i]), tails[i]);
                // Rounding of the recurrence and of the defect evaluation
                // itself, of the letters, and of the final evaluation.
                let noise = 4.0 * epsilon * span * nan_max(end_scale[i], middle_scale[i]);
                let horner_rounding = 4.0 * epsilon * sums[i];
                let local_rounding = noise + kernel_rounding[i] + horner_rounding;
                if !local_truncation.is_finite() || !local_rounding.is_finite() {
                    return Err(nonfinite_account());
                }
                if local_truncation + local_rounding > self.budget * scale {
                    accepted = false;
                    // A step cannot shrink what rounding alone exceeds.
                    if local_rounding > self.budget * scale {
                        precision_limited = true;
                        rounding_floor = rounding_floor.max(local_rounding / scale);
                    }
                }
                truncation = truncation.max(local_truncation / self.weights[i]);
                rounding = rounding.max(local_rounding / self.weights[i]);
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
