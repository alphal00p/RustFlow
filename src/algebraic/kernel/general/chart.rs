//! One chart of an integration: Taylor recurrence, step selection and the
//! local error estimate.
use super::growth::*;
use super::propagator::*;
use super::real::*;
use super::series::*;
use super::*;

/// Decimal digits added to the local budget when the Taylor order of the first
/// chart is chosen: the coefficients of a solution near a pole of order `p` fall like
/// `k^(p - 1) ratio^k`, slower than those of a logarithm.
pub(super) const ORDER_RESERVE_DIGITS: f64 = 3.0;

/// The solution and the roots at the end of an accepted step.
pub(super) struct Accepted<A: RealArithmetic> {
    pub(super) values: Vec<(A::Number, A::Number)>,
    /// Largest modulus of a Taylor coefficient of every component.
    pub(super) scales: Vec<f64>,
    pub(super) roots: Vec<RootState<A::Number>>,
    /// Largest local estimates relative to `max(1, |value|)`.
    pub(super) truncation: f64,
    pub(super) rounding: f64,
    /// Local error estimate of this step, per component.
    pub(super) local: Vec<f64>,
    pub(super) growth: StepGrowth,
    /// Signed propagator of the step, if it was wanted and is affordable.
    pub(super) propagator: Option<SignedPropagator>,
}

pub(super) struct Run<'a, A: RealArithmetic> {
    pub(super) numbers: &'a Numbers<'a, A>,
    pub(super) count: usize,
    pub(super) singularities: &'a Singularities,
    /// Components that are not identically zero.
    pub(super) active: &'a [bool],
    /// Local error budget on the scale `max(1, |value|)`.
    pub(super) budget: f64,
    pub(super) max_order: usize,
    /// Largest local rounding estimate, relative to the budget's scale, of a
    /// chart that rounding alone kept from its budget.
    pub(super) rounding_floor: &'a std::cell::Cell<f64>,
    /// What the last accepted step tells the next one.
    pub(super) last: std::cell::Cell<Option<Last>>,
    /// Decimal digits added to the local budget when the Taylor order of a
    /// chart is chosen: what the last charts needed.
    pub(super) reserve: std::cell::Cell<f64>,
    pub(super) steps: &'a Steps,
}

/// What an accepted step tells the next one.
#[derive(Clone, Copy, Debug)]
pub(super) struct Last {
    step: f64,
    /// A Taylor order that suffices for another step like it.
    order: usize,
    /// How much longer the next step may be, as far as the truncation and the growth
    /// within the step tell.
    factor: f64,
    /// Whether the solution and the growth of errors made the step shorter than the
    /// singular points and the end of the segment.
    limited: bool,
}

/// The steps of all runs of a path, accepted or rejected.
#[derive(Debug)]
pub(super) struct Steps {
    used: std::cell::Cell<usize>,
    most: usize,
}

impl Steps {
    pub(super) fn new(most: usize) -> Self {
        Self {
            used: std::cell::Cell::new(0),
            most,
        }
    }

    pub(super) fn add(&self, count: usize) {
        self.used.set(self.used.get().saturating_add(count));
    }

    /// Whether another step may be taken at a parameter of the segment.
    pub(super) fn check(&self, center: &Rational) -> Result<()> {
        if self.used.get() < self.most {
            return Ok(());
        }
        Err(Error::Limit(format!(
            "algebraic kernel step budget exhausted ({} accepted or rejected steps, those of abandoned arithmetics included) at parameter {}",
            self.used.get(),
            center.to_f64()
        )))
    }
}

fn step_underflow() -> Error {
    Error::Numerical("algebraic kernel step underflowed below the binary64 normal range".into())
}

/// Ratio of a step to the distance of the nearest singular point below which
/// that distance does not set the Taylor order.
const FAR_RATIO: f64 = 1e-2;
/// Largest number of halvings that one expansion of a chart serves.
const EXPANSION_HALVINGS: u32 = 8;
/// Sum of the moduli of the terms of a Taylor polynomial over its values at the ends
/// of a step beyond which a shorter step is tried before more bits.
const CANCELLING: f64 = 1e3;

/// What became of the trial steps of one expansion of a chart.
enum Outcome<A: RealArithmetic> {
    Accepted(Rational, Box<Accepted<A>>),
    /// The chart is to be expanded again: in a unit shorter by `2^-halvings`, to a
    /// Taylor order.
    Again {
        halvings: u32,
        order: usize,
    },
}

/// How a step whose truncation exceeds the budget by `excess` is likely to meet it:
/// halvings of the step, and the Taylor order. The last terms fell by `decay` from
/// order to order. Singular points hold that against a ratio; a solution that varies
/// because the connection is large has coefficients like those of an exponential,
/// whose ratio falls like the inverse of the order.
fn plan(excess: f64, order: usize, decay: f64, ratio: f64, highest: usize) -> (u32, usize) {
    const MOST: u32 = 60;
    let excess = excess.log10();
    let decay = decay.max(1e-300).log10();
    let ratio = ratio.max(1e-300).log10();
    let half = std::f64::consts::LOG10_2;
    for halvings in 0..MOST {
        let shorter = f64::from(halvings) * half;
        // With one digit in reserve.
        let mut rest = excess - shorter * (order + 1) as f64 + 1.0;
        if rest <= 0.0 && halvings > 0 {
            return (halvings, order);
        }
        for next in order + 1..=highest {
            let entire = decay + (order as f64 / next as f64).log10();
            rest += entire.max(ratio) - shorter;
            if rest <= 0.0 {
                return (halvings, (next + 2).min(highest));
            }
        }
    }
    (MOST, highest)
}

/// Halvings of a step over which a block of the connection is large, by its
/// [`extent`]: numbers leave the binary64 range because the step is too long.
/// `None` where the blocks change little.
fn shorter_step(extent: f64) -> Option<u32> {
    if extent <= 1.0 {
        return None;
    }
    let halvings = extent.log2().ceil();
    Some(if halvings.is_finite() {
        halvings.clamp(1.0, 60.0) as u32
    } else {
        60
    })
}

/// `sum_l moduli[l] powers[l]` with what it may have lost below the binary64 range, and
/// that slack. `terms` receives the terms.
fn sum_of_moduli(terms: &mut Vec<f64>, moduli: &[f64], powers: &[f64]) -> (f64, f64) {
    terms.clear();
    terms.extend(
        moduli
            .iter()
            .zip(powers)
            .map(|(modulus, power)| modulus * power),
    );
    let slack = underflow_slack(terms.len(), moduli.iter().any(|&modulus| modulus > 0.0));
    (terms.iter().sum::<f64>() + slack, slack)
}

impl<A: RealArithmetic> Run<'_, A> {
    /// Bounds of every position and of every coupling over the step from the
    /// moduli of the connection series.
    fn step_bounds(
        &self,
        chart: &ChartSeries<A::Number>,
        order: usize,
        span: f64,
        powers: &[f64],
    ) -> (Vec<PositionBound>, Vec<CouplingBound>) {
        let ar = self.numbers.ar;
        let connection = self.numbers.segment.connection;
        let mut bounds = vec![PositionBound::default(); connection.positions.len()];
        let mut coupling_bounds = Vec::with_capacity(chart.couplings.len());
        let mut moduli = Vec::with_capacity(order);
        let mut terms = Vec::with_capacity(order);
        for (index, coupling) in chart.couplings.iter().enumerate() {
            let series = &chart.matrix[index * order..(index + 1) * order];
            moduli.clear();
            moduli.extend(series.iter().map(|value| ar.magnitude(value)));
            let (sum, slack) = sum_of_moduli(&mut terms, &moduli, powers);
            let neglected = mul_up(chart.rests[index], powers[order]);
            let uncertain = neglected + chart.errors[index];
            coupling_bounds.push(CouplingBound {
                sum,
                neglected,
                rounding: chart.errors[index],
                uncertain,
            });
            let integral = terms
                .iter()
                .enumerate()
                .map(|(l, term)| term / (l + 1) as f64)
                .sum::<f64>()
                + slack;
            let bound = &mut bounds[coupling.position];
            bound.supremum += mul_up(sum + uncertain, span);
            bound.integral += mul_up(integral + uncertain, span);
            let position = &connection.positions[coupling.position];
            if coupling.imaginary || position.order != 0 || position.row != position.column {
                continue;
            }
            // The real part of a diagonal entry, with its sign: its value at
            // the center and the moduli of all changes.
            let center = ar.to_f64(&series[0]);
            let change = sum - moduli[0] + uncertain;
            let change = change + 4.0 * f64::EPSILON * moduli[0];
            // The powers, not raised below the binary64 range as those of the moduli are.
            let mut power = 1.0;
            let mut signed = 0.0;
            for (l, value) in series.iter().enumerate() {
                signed += ar.to_f64(value) * power / (l + 1) as f64;
                power *= span;
            }
            let rounding = 64.0 * f64::EPSILON * sum + slack;
            bound.signed_supremum = (center + change) * span;
            bound.signed_integral = (signed + uncertain + rounding) * span;
        }
        (bounds, coupling_bounds)
    }

    /// Moduli of the coefficients of degree `order` to `2 order - 1` of the
    /// defect of the Taylor polynomials of the solution against the polynomials
    /// of the connection, by component: the sums of the products
    /// `A_l y_k`, `l + k >= order`, that the recurrence leaves out. The sums over
    /// the couplings keep their signs; binary64 suffices for them, in units that
    /// every series chooses where its coefficients leave the domain. The bound of
    /// what it rounds is added to the first of every component.
    fn left_out(
        &self,
        chart: &ChartSeries<A::Number>,
        solution: &SolutionSeries<A::Number>,
        order: usize,
    ) -> Vec<f64> {
        let ar = self.numbers.ar;
        let n = self.numbers.segment.connection.dimension;
        let size = n * self.count;
        let mut matrix = vec![0.0; chart.matrix.len()];
        let exponents = matrix
            .chunks_exact_mut(order)
            .zip(chart.matrix.chunks_exact(order))
            .map(|(target, series)| binary64_series(ar, series.iter(), target))
            .collect::<Vec<_>>();
        let moduli = matrix.iter().map(|value| value.abs()).collect::<Vec<_>>();
        // In reverse, so that the products read both factors forward; and the sums of
        // the moduli from the end.
        let reversed = |series: &[Vec<A::Number>]| {
            let mut result = vec![0.0; size * (order + 1)];
            let exponents = result
                .chunks_exact_mut(order + 1)
                .zip(series)
                .zip(self.active)
                .map(|((target, series), &active)| {
                    if active {
                        binary64_series(ar, series.iter().rev(), target)
                    } else {
                        0
                    }
                })
                .collect::<Vec<_>>();
            let mut ends = result.clone();
            for series in ends.chunks_exact_mut(order + 1) {
                let mut sum = 0.0;
                for value in series {
                    sum += value.abs();
                    *value = sum;
                }
            }
            (result, exponents, ends)
        };
        let (real, imaginary) = (reversed(&solution.real), reversed(&solution.imaginary));
        let mut result = vec![0.0; size * order];
        let mut sums = [vec![0.0; order], vec![0.0; order]];
        for (row, couplings) in chart.rows.iter().enumerate() {
            // What the products of every sum lose below the binary64 range, and what
            // they and their sums round.
            let lost = underflow_slack(2 * couplings.len() * order, true);
            let unit_roundoff = (order + couplings.len() + 16) as f64 * f64::EPSILON;
            for e in 0..self.count {
                let target = e * n + row;
                if !self.active[target] {
                    continue;
                }
                for sum in &mut sums {
                    sum.fill(0.0);
                }
                let mut products = 0.0;
                let mut any = false;
                for index in couplings.clone() {
                    let coupling = &chart.couplings[index];
                    if coupling.order > e {
                        break;
                    }
                    let source = (e - coupling.order) * n + coupling.column;
                    if !self.active[source] {
                        continue;
                    }
                    any = true;
                    let a = &matrix[index * order..(index + 1) * order];
                    let range = source * (order + 1)..(source + 1) * (order + 1);
                    let (x, y) = (&real.0[range.clone()], &imaginary.0[range.clone()]);
                    let unit = |of: i64| match of + exponents[index] {
                        0 => 1.0,
                        exponent => ldexp(1.0, exponent),
                    };
                    let (real_unit, imaginary_unit) =
                        (unit(real.1[source]), unit(imaginary.1[source]));
                    let modulus = &moduli[index * order..(index + 1) * order];
                    products += dot(modulus, &real.2[range.clone()]) * real_unit
                        + dot(modulus, &imaginary.2[range]) * imaginary_unit;
                    for q in 0..order {
                        let a = &a[q..];
                        let u = dot(a, x) * real_unit;
                        let v = dot(a, y) * imaginary_unit;
                        if coupling.imaginary {
                            sums[0][q] -= v;
                            sums[1][q] += u;
                        } else {
                            sums[0][q] += u;
                            sums[1][q] += v;
                        }
                    }
                }
                if !any {
                    continue;
                }
                for ((value, x), y) in result[target * order..(target + 1) * order]
                    .iter_mut()
                    .zip(&sums[0])
                    .zip(&sums[1])
                {
                    *value = f64::hypot(*x, *y) + lost;
                }
                result[target * order] += unit_roundoff * products;
            }
        }
        result
    }

    /// One chart from `center` and the largest accepted step inside it.
    /// `bounds` are the error bounds at the center.
    pub(super) fn step(
        &self,
        center: &Rational,
        values: &[(A::Number, A::Number)],
        bounds: &[f64],
        states: &[RootState<A::Number>],
        diagnostics: &mut KernelDiagnostics,
        context: &RunContext,
    ) -> Result<(Rational, Accepted<A>)> {
        let one = Rational::one();
        let remaining_exact = &one - center;
        let remaining = remaining_exact.to_f64();
        let radius = self.singularities.radius(center);
        if !(radius > 0.0) {
            return Err(Error::Numerical(
                "chart center reached a singular point of the algebraic connection".into(),
            ));
        }
        if radius < f64::MIN_POSITIVE {
            return Err(Error::Numerical(format!(
                "a singular point of the algebraic connection lies {radius:e} from the chart center, below the binary64 range of the step control"
            )));
        }
        // The step first and the order from it.
        let highest = self.max_order.max(8);
        let digits = -self.budget.log10() + self.reserve.get();
        let floor = 10.0_f64.powf(-(digits + 1.5) / (highest as f64 - 2.0));
        let by_singular_points = radius * STEP_FRACTION.min(floor);
        // Far from every singular point, and where the solution varies faster than
        // they tell, the last step shows how fast.
        let last = self
            .last
            .get()
            .filter(|last| last.limited || 2.0 * last.step < FAR_RATIO * radius);
        let limit = match last {
            Some(last) => by_singular_points.min(last.factor * last.step),
            None => by_singular_points,
        };
        let (step_exact, step) = if remaining <= limit {
            (remaining_exact.clone(), remaining)
        } else {
            let rounded = round_step(limit);
            (exact_f64(rounded)?, rounded)
        };
        if !(step >= f64::MIN_POSITIVE) {
            return Err(step_underflow());
        }
        // Without singular points the ratio is zero, and the order starts low.
        let first_ratio = div_up(step, radius);
        let needed = ((digits + 1.5) / -first_ratio.max(1e-300).log10()).ceil();
        let mut order = (needed as usize + 2).clamp(8, highest);
        if let Some(last) = last {
            order = order.max(last.order).min(highest);
        }
        diagnostics.largest_step_ratio = diagnostics.largest_step_ratio.max(first_ratio);
        let first_order = order;
        let (mut unit_exact, mut unit) = (step_exact, step);
        loop {
            diagnostics.series_order = diagnostics.series_order.max(order);
            match self.expand(
                center,
                &unit_exact,
                unit,
                radius,
                order,
                last.is_some_and(|last| last.limited),
                values,
                bounds,
                states,
                diagnostics,
                context,
            )? {
                Outcome::Accepted(end, accepted) => {
                    let expanded = order;
                    let length = (&end - center).to_f64();
                    let ratio = div_up(length, radius);
                    let short = length < 0.999 * by_singular_points.min(remaining);
                    // The truncation grows like a power of the step.
                    let excess = div_up(accepted.truncation, self.budget);
                    let by_truncation = 0.9 * excess.max(1e-300).powf(-1.0 / (order + 1) as f64);
                    let by_growth = 1.0 / accepted.growth.load.max(0.25);
                    // Where it keeps the next step from being longer, a higher order
                    // pays, up to the one at which the cost of a Taylor series per
                    // length is least. Where the growth of errors does, a lower one may
                    // suffice.
                    let efficient = (-self.budget.log10() * std::f64::consts::LN_10) as usize;
                    let order = if by_truncation < by_growth.min(2.0) {
                        let higher = order + order.div_ceil(4);
                        higher.min(efficient).min(highest).max(order)
                    } else if excess < 1e-6 && by_growth < 2.0 {
                        (order * 3 / 4).max(8)
                    } else {
                        order
                    };
                    self.last.set(Some(Last {
                        step: length,
                        order,
                        factor: by_truncation.min(by_growth).clamp(0.5, 2.0),
                        limited: short,
                    }));
                    // A cancellation that one chart needed digits for is there
                    // in the next one too.
                    let order = expanded;
                    let reserve = self.reserve.get();
                    if order > first_order && unit == step && ratio > FAR_RATIO {
                        let missing = (order - first_order) as f64 * -ratio.log10();
                        self.reserve.set(reserve + missing);
                    } else if accepted.truncation < 1e-2 * self.budget {
                        self.reserve.set((reserve - 0.5).max(ORDER_RESERVE_DIGITS));
                    }
                    return Ok((end, *accepted));
                }
                Outcome::Again {
                    halvings,
                    order: next,
                } => {
                    self.reject(1, center, diagnostics)?;
                    // Either the unit or the order changes.
                    if halvings == 0 && next <= order {
                        return Err(Error::Numerical(
                            "algebraic kernel chart order is not settled".into(),
                        ));
                    }
                    if halvings > 0 {
                        unit = round_step(unit * power_of_two(-(halvings as i32)));
                        if !(unit >= f64::MIN_POSITIVE) {
                            return Err(step_underflow());
                        }
                        unit_exact = exact_f64(unit)?;
                    }
                    order = next.clamp(8, highest);
                }
            }
        }
    }

    /// Count rejected trial steps.
    fn reject(
        &self,
        count: usize,
        center: &Rational,
        diagnostics: &mut KernelDiagnostics,
    ) -> Result<()> {
        diagnostics.rejected_steps += count;
        self.steps.add(count);
        self.steps.check(center)
    }

    /// One expansion of a chart in `unit` to one Taylor order: the largest accepted
    /// step inside it, or how the chart should be expanded again. `limited` tells
    /// whether the last steps were limited by the solution.
    #[allow(clippy::too_many_arguments)]
    fn expand(
        &self,
        center: &Rational,
        unit: &Rational,
        unit_rounded: f64,
        radius: f64,
        order: usize,
        limited: bool,
        values: &[(A::Number, A::Number)],
        start_bounds: &[f64],
        states: &[RootState<A::Number>],
        diagnostics: &mut KernelDiagnostics,
        context: &RunContext,
    ) -> Result<Outcome<A>> {
        let highest = self.max_order.max(8);
        let numbers = self.numbers;
        let ar = numbers.ar;
        let kernel = numbers.kernel;
        let connection = numbers.segment.connection;
        let n = connection.dimension;
        let size = n * self.count;
        // Every series is expanded in m = (l - center) / unit, with the first
        // proposed step as unit.
        let (mut step_exact, mut step) = (unit.clone(), unit_rounded);
        let unit_dyadic = Dyadic::new(unit)?;
        let center_dyadic = Dyadic::new(center)?;
        let scaled_unit = ar.scaled_rational(unit);

        let kernel_stage = stage(Stage::KernelSeries);
        let point = numbers.point(&center_dyadic, states)?;
        let chart = numbers.chart_series(
            &center_dyadic,
            &unit_dyadic,
            self.count,
            order,
            &point,
            context,
        )?;
        drop(kernel_stage);
        // More terms of the numerators, where there are some, or a shorter unit.
        let more_terms = (chart.beyond && order < highest).then(|| (2 * order).min(highest));
        if !chart.bounded {
            return Ok(Outcome::Again {
                halvings: u32::from(more_terms.is_none()),
                order: more_terms.unwrap_or(order),
            });
        }

        let recurrence_stage = stage(Stage::Recurrence);
        let layout = Layout {
            dimension: n,
            count: self.count,
            rows: &chart.rows,
            couplings: &chart.couplings,
            active: self.active,
        };
        let row_solution = ar.row_solution(
            numbers,
            &center_dyadic,
            &unit_dyadic,
            &layout,
            order,
            values,
            context,
        )?;
        let solution = match row_solution {
            Some(Ok((solution, widened))) => {
                diagnostics.row_form_expansions += 1;
                diagnostics.row_form_widened += usize::from(widened);
                solution
            }
            fallback => {
                if fallback.is_some() {
                    diagnostics.row_form_fallbacks += 1;
                }
                ar.recurrence(&layout, &chart.matrix, order, values, context)?
            }
        };
        let moduli = solution
            .real
            .iter()
            .zip(&solution.imaginary)
            .zip(self.active)
            .map(|((real, imaginary), &active)| {
                if !active {
                    return Vec::new();
                }
                real.iter()
                    .zip(imaginary)
                    .map(|(x, y)| ar.magnitude(x).hypot(ar.magnitude(y)))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let scales = moduli
            .iter()
            .map(|moduli| moduli.iter().copied().fold(0.0, nan_max))
            .collect::<Vec<_>>();
        if ar.bounded() && scales.iter().any(|&scale| !(scale <= DOMAIN_HIGH)) {
            return Err(outside_double_double(
                "the solution's series at a chart center",
            ));
        }
        let left_out = self.left_out(&chart, &solution, order);
        // For a recurrence in fixed point, the largest coefficient of every coupling.
        let fixed = ar.fixed_exponent().map(|exponent| {
            let largest = chart
                .matrix
                .chunks_exact(order)
                .map(|series| {
                    series
                        .iter()
                        .map(|value| ar.magnitude(value))
                        .fold(0.0, nan_max)
                })
                .collect::<Vec<_>>();
            (exponent, largest)
        });
        drop(recurrence_stage);

        let _checks = stage(Stage::AcceptanceChecks);
        // Halvings of the unit so far, and the ones that the last trial asked for.
        let mut halvings = 0;
        let mut more = 0;
        loop {
            context.cancellation.check()?;
            if more > 0 {
                if halvings + more > EXPANSION_HALVINGS {
                    return Ok(Outcome::Again {
                        halvings: halvings + more,
                        order,
                    });
                }
                self.reject(1, center, diagnostics)?;
                halvings += more;
                step = round_step(step * power_of_two(-(more as i32)));
                if !(step >= f64::MIN_POSITIVE) {
                    return Err(step_underflow());
                }
                step_exact = exact_f64(step)?;
            }
            // What follows asks for at least one halving, or returns.
            more = 1;
            let ratio = div_up(step, radius);
            // Whether the singular points do not tell how fast the solution varies.
            let free = limited || halvings > 0 || ratio < FAR_RATIO;
            let span_exact = &step_exact / unit;
            let span = span_exact.to_f64();
            let h = rounded(ar, &span_exact);
            let powers = span_powers(span, order + 1);
            // Values and derivatives of the Taylor polynomials at the end of
            // the step, and their sums of moduli.
            let mut end = Vec::with_capacity(size);
            let mut end_derivative = Vec::with_capacity(size);
            for ((real, imaginary), &active) in solution
                .real
                .iter()
                .zip(&solution.imaginary)
                .zip(self.active)
            {
                if !active {
                    end.push((ar.zero(), ar.zero()));
                    end_derivative.push((ar.zero(), ar.zero()));
                    continue;
                }
                let (x, dx) = horner_real(ar, real, &h);
                let (y, dy) = horner_real(ar, imaginary, &h);
                end.push((x, y));
                end_derivative.push((dx, dy));
            }
            let mut terms = Vec::with_capacity(order + 1);
            let sums = moduli
                .iter()
                .map(|moduli| sum_of_moduli(&mut terms, moduli, &powers).0)
                .collect::<Vec<_>>();
            let end_parameter = center + &step_exact;
            let end_dyadic = Dyadic::new(&end_parameter)?;
            let predicted = numbers.predicted(&chart, &point, states, &h);
            let end_point = match numbers.point(&end_dyadic, &predicted) {
                Ok(point) => point,
                // The root series do not select a sheet there.
                Err(Error::Accuracy(_)) => continue,
                Err(error) => return Err(error),
            };
            if !numbers.tell_sheets(&chart, &point, &end_point, powers[order]) {
                continue;
            }
            let end_matrix =
                numbers.matrix_at(&end_dyadic, &scaled_unit, self.count, &end_point)?;
            let end_roots = end_point.states(states);
            // Differential defect of the Taylor polynomials against the
            // connection recomputed at the exact end point.
            let mut end_defect = vec![0.0; size];
            for e in 0..self.count {
                for row in 0..n {
                    let target = e * n + row;
                    if !self.active[target] {
                        continue;
                    }
                    let (mut x, mut y) = end_derivative[target].clone();
                    for position in kernel.rows[row].clone() {
                        let exact = &connection.positions[position];
                        if exact.order > e {
                            break;
                        }
                        let source = (e - exact.order) * n + exact.column;
                        if !self.active[source] {
                            continue;
                        }
                        let (a, b) = &end_matrix[position];
                        let (u, v) = &end[source];
                        if !ar.is_zero(a) {
                            x = ar.sub(&x, &ar.mul(a, u));
                            y = ar.sub(&y, &ar.mul(a, v));
                        }
                        if !ar.is_zero(b) {
                            x = ar.add(&x, &ar.mul(b, v));
                            y = ar.sub(&y, &ar.mul(b, u));
                        }
                    }
                    end_defect[target] = ar.magnitude(&x).hypot(ar.magnitude(&y));
                }
            }
            let (bounds, coupling_bounds) = self.step_bounds(&chart, order, span, &powers);
            // A series that may leave out more than it has does not represent its entry,
            // neither for the solution nor for the bounds of its errors.
            let hidden = |(coupling, bound): (&Coupling, &CouplingBound)| {
                mul_up(bound.neglected, span) > 1.0
                    && bound.neglected > bound.sum
                    && (0..self.count.saturating_sub(coupling.order))
                        .map(|e| e * n + coupling.column)
                        .any(|source| self.active[source] || start_bounds[source] > 0.0)
            };
            if chart.couplings.iter().zip(&coupling_bounds).any(hidden) {
                if let Some(order) = more_terms {
                    return Ok(Outcome::Again { halvings, order });
                }
                continue;
            }
            let too_long =
                || shorter_step(extent(&kernel.blocks, connection, &kernel.rows, &bounds));
            let growth = StepGrowth::new(
                &kernel.blocks,
                connection,
                &kernel.rows,
                &bounds,
                &ChartView {
                    rows: &chart.rows,
                    couplings: &chart.couplings,
                    series: &|index| {
                        chart.matrix[index * order..(index + 1) * order]
                            .iter()
                            .map(|value| ar.to_double(value))
                            .collect()
                    },
                    wide: &|index| {
                        chart.matrix[index * order..(index + 1) * order]
                            .iter()
                            .map(|value| ar.to_wide(value))
                            .collect()
                    },
                    bounds: &coupling_bounds,
                    order,
                    h: ar.to_double(&h),
                    span,
                    ratio,
                },
            );
            if growth.order && order < highest {
                // Neglected terms of the entries spoil the propagator of a block.
                return Ok(Outcome::Again {
                    halvings,
                    order: (order + order.div_ceil(2)).min(highest),
                });
            }
            if growth.imprecise {
                return Err(Error::InsufficientPrecision {
                    minimum_bits: ar.bits().saturating_mul(2),
                    context: "the entries of a strongly connected block of A_0 cancel beyond the digits that its error bounds need".into(),
                });
            }
            if !(growth.load <= 1.0) || growth.order {
                // A shorter step bounds the errors closer to their growth. The load falls
                // like the step, or faster where coefficients of high degrees make it.
                let load = if growth.load.is_finite() {
                    growth.load
                } else {
                    f64::from(1 << EXPANSION_HALVINGS)
                };
                let halvings = (0.5 * load.log2()).ceil();
                more = halvings.clamp(1.0, f64::from(EXPANSION_HALVINGS)) as u32;
                continue;
            }
            if !growth.is_finite() {
                let Some(halvings) = too_long() else {
                    return Err(nonfinite_account());
                };
                more = halvings;
                continue;
            }
            // The rounding of the recurrence and of the entries: every
            // product of a connection and a solution coefficient errs by the
            // rounding unit, and every entry by its own error, whatever
            // cancels between them.
            let mut products = vec![0.0_f64; size];
            let mut entry_rounding = vec![0.0_f64; size];
            // The same in fixed point, where every coefficient of a series and every
            // product errs on the scale of the largest ones: for `sum_k m^k` of the
            // former and `sum_k (k + 1) m^k` of the latter.
            let mut fixed_products = vec![0.0_f64; size];
            let every = powers.iter().sum::<f64>();
            let pairs = powers
                .iter()
                .enumerate()
                .map(|(k, power)| (k + 1) as f64 * power)
                .sum::<f64>();
            // What the connection's series leave out, times the solution.
            let mut neglected = vec![0.0_f64; size];
            for (row, couplings) in chart.rows.iter().enumerate() {
                for index in couplings.clone() {
                    let coupling = &chart.couplings[index];
                    let bound = coupling_bounds[index];
                    for e in coupling.order..self.count {
                        let source = (e - coupling.order) * n + coupling.column;
                        if !self.active[source] {
                            continue;
                        }
                        let target = e * n + row;
                        products[target] += mul_up(bound.sum, sums[source]);
                        if let Some((_, largest)) = &fixed {
                            let unit = mul_up(largest[index], pairs) + mul_up(bound.sum, every);
                            fixed_products[target] += mul_up(unit, scales[source]);
                        }
                        neglected[target] += mul_up(bound.neglected, sums[source]);
                        entry_rounding[target] += mul_up(chart.errors[index], sums[source]);
                    }
                }
            }
            let mut truncation = 0.0_f64;
            let mut rounding = 0.0_f64;
            let mut local = Vec::with_capacity(size);
            let mut accepted = true;
            let mut precision_limited = false;
            // Whether the rounding is that of terms that cancel within the step, or of
            // coefficients that only matter in the longer unit.
            let mut cancelling = false;
            let mut long_unit = false;
            let mut rounding_floor = 0.0_f64;
            // Largest excess of a truncation estimate over the budget, and the
            // components whose estimate exceeds it.
            let mut excess = 0.0_f64;
            let mut missing = Vec::new();
            // A number that is not finite.
            let mut beyond = None;
            // Whether it is what the connection's series leave out.
            let mut out_of_range = false;
            for i in 0..size {
                if !self.active[i] {
                    local.push(0.0);
                    continue;
                }
                // Tested before the maximum with one, which would hide a NaN.
                let magnitude = ar.magnitude(&end[i].0).hypot(ar.magnitude(&end[i].1));
                if !magnitude.is_finite() {
                    beyond = Some(if ar.bounded() {
                        outside_double_double("a coefficient at the end of a chart")
                    } else {
                        nonfinite_value()
                    });
                    break;
                }
                let scale = magnitude.max(1.0);
                // The defect consists of the products that the recurrence
                // leaves out and of what the connection's series leave out,
                // both bounded over the whole step. The defect measured at
                // the end of the step with the recomputed connection and those
                // products must not exceed the latter bound.
                let products_left_out = left_out[i * order..(i + 1) * order]
                    .iter()
                    .zip(&powers)
                    .map(|(modulus, power)| modulus * power)
                    .sum::<f64>()
                    * powers[order];
                let defect =
                    products_left_out + nan_max(neglected[i], products_left_out + end_defect[i]);
                let local_truncation = mul_up(span, defect);
                let noise = 4.0 * ar.rounding(mul_up(span, products[i]));
                let evaluation = 4.0 * ar.rounding(sums[i]);
                let fixed = fixed.as_ref().map_or(0.0, |(exponent, _)| {
                    let products = mul_up(span, fixed_products[i]);
                    scaled_up(products + mul_up(every, scales[i]), *exponent)
                });
                let local_rounding = noise + mul_up(span, entry_rounding[i]) + evaluation + fixed;
                if !local_truncation.is_finite() || !local_rounding.is_finite() {
                    out_of_range = !neglected[i].is_finite() && products[i].is_finite();
                    long_unit |= !fixed.is_finite();
                    beyond = Some(nonfinite_account());
                    break;
                }
                if local_truncation + local_rounding > self.budget * scale {
                    accepted = false;
                    let share = local_truncation / (self.budget * scale);
                    if share > 1.0 {
                        missing.push(i);
                    }
                    excess = excess.max(share);
                    long_unit |= fixed > 0.1 * self.budget * scale;
                    if local_rounding > self.budget * scale {
                        precision_limited = true;
                        rounding_floor = rounding_floor.max(div_up(local_rounding, scale));
                        let start = &values[i];
                        let start = ar.magnitude(&start.0).hypot(ar.magnitude(&start.1));
                        cancelling |= !(sums[i] <= CANCELLING * scale.max(start));
                    }
                }
                truncation = truncation.max(div_up(local_truncation, scale));
                rounding = rounding.max(div_up(local_rounding, scale));
                local.push(local_truncation + local_rounding);
            }
            if long_unit && halvings > 0 {
                return Ok(Outcome::Again { halvings, order });
            }
            if out_of_range {
                continue;
            }
            if let Some(error) = beyond {
                let Some(halvings) = too_long() else {
                    return Err(error);
                };
                more = halvings;
                continue;
            }
            if accepted {
                let view = StepView {
                    connection,
                    rows: &kernel.rows,
                    blocks: &kernel.blocks,
                    growth: &growth,
                    span,
                    powers: &powers,
                    ratio,
                    bounds: start_bounds,
                };
                let propagator = kernel.closure(self.count).and_then(|closure| {
                    SignedPropagator::new(
                        closure,
                        self.count,
                        chart.rows.iter().enumerate().flat_map(|(row, couplings)| {
                            let (chart, coupling_bounds) = (&chart, &coupling_bounds);
                            couplings.clone().map(move |index| {
                                let coupling = &chart.couplings[index];
                                SignedCoupling {
                                    row,
                                    column: coupling.column,
                                    order: coupling.order,
                                    imaginary: coupling.imaginary,
                                    series: &chart.matrix[index * order..(index + 1) * order],
                                    bound: coupling_bounds[index],
                                }
                            })
                        }),
                        |value| ar.to_f64(value),
                        |value| ar.magnitude(value),
                        &view,
                    )
                });
                return Ok(Outcome::Accepted(
                    end_parameter,
                    Box::new(Accepted {
                        values: end,
                        scales,
                        roots: end_roots,
                        truncation,
                        rounding,
                        local,
                        growth,
                        propagator,
                    }),
                ));
            }
            if precision_limited && !cancelling {
                self.rounding_floor.set(rounding_floor);
                return Err(Error::InsufficientPrecision {
                    minimum_bits: ar.bits().saturating_mul(2),
                    context: "rounding of the algebraic kernel exceeds its local error budget"
                        .into(),
                });
            }
            if precision_limited || !(excess > 1.0 && excess.is_finite()) || order < 7 {
                // Terms that cancel within the step, or rounding and truncation
                // together: half of it.
                continue;
            }
            // The slowest decay of the last terms over one order.
            let decay_of = |moduli: &[f64]| {
                let largest =
                    |range: Range<usize>| moduli[range].iter().copied().fold(0.0, nan_max);
                let (last, before) = (largest(order - 2..order + 1), largest(order - 5..order - 2));
                (last, before)
            };
            if halvings == 0 && !free {
                // The decay of every component that the budget could notice gives the
                // missing orders; more than twice the present order is left to a
                // shorter step.
                let mut decay = ratio;
                for moduli in moduli.iter().filter(|moduli| moduli.len() == order + 1) {
                    let (last, before) = decay_of(moduli);
                    if last > self.budget && before > 0.0 {
                        decay = nan_max(decay, (last / before).cbrt());
                    }
                }
                if decay < 0.8 {
                    let missing = (excess.log10() + 1.0) / -decay.max(1e-300).log10();
                    let next = order + missing.ceil() as usize + 2;
                    if next <= 2 * order + 8 && next <= highest {
                        return Ok(Outcome::Again {
                            halvings: 0,
                            order: next,
                        });
                    }
                    continue;
                }
            }
            // The solution varies faster than the singular points tell.
            let mut decay = 0.0_f64;
            for &index in &missing {
                let (last, before) = decay_of(&moduli[index]);
                if last > 0.0 && before > 0.0 {
                    decay = nan_max(decay, (last / before).cbrt() * span);
                }
            }
            let (shorter, mut next) = plan(excess, order, decay, ratio, highest);
            if next == order {
                more = shorter.max(1);
                continue;
            }
            if let Some(order) = more_terms {
                next = next.max(order);
            }
            return Ok(Outcome::Again {
                halvings: halvings + shorter,
                order: next,
            });
        }
    }
}

/// A series in binary64, in units of a power of two whose exponent is returned:
/// one, unless coefficients lie outside the double-double domain; then the one
/// of the largest coefficient. What underflows next to that is far below its
/// rounding in any arithmetic.
fn binary64_series<'a, A: RealArithmetic>(
    ar: A,
    series: impl Iterator<Item = &'a A::Number> + Clone,
    target: &mut [f64],
) -> i64
where
    A::Number: 'a,
{
    let mut wide = false;
    for (x, value) in target.iter_mut().zip(series.clone()) {
        *x = ar.to_f64(value);
        wide |= !in_domain(x.abs()) && !ar.is_zero(value);
    }
    if !wide {
        return 0;
    }
    let exponent = series
        .clone()
        .filter(|value| !ar.is_zero(value))
        .map(|value| {
            let scaled = ar.normalized(Scaled {
                value: value.clone(),
                exponent: 0,
            });
            let bits = ar.to_f64(&scaled.value).to_bits();
            scaled.exponent + (bits >> 52 & 0x7ff) as i64 - 1023
        })
        .max()
        .unwrap_or(0);
    for (x, value) in target.iter_mut().zip(series) {
        *x = ar.to_f64(&ar.shifted(value, -exponent));
    }
    exponent
}

/// A rational number of moderate size, rounded.
fn rounded<A: RealArithmetic>(ar: A, value: &Rational) -> A::Number {
    let scaled = ar.scaled_rational(value);
    ar.shifted(&scaled.value, scaled.exponent)
}

/// `sum_t a[t] b[t]` over the shorter length, in four independent sums.
#[inline(always)]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut lanes = [0.0; 4];
    for (a, b) in a.chunks_exact(4).zip(b.chunks_exact(4)) {
        for lane in 0..4 {
            lanes[lane] += a[lane] * b[lane];
        }
    }
    let rest = n - n % 4;
    let tail = a[rest..]
        .iter()
        .zip(&b[rest..])
        .map(|(a, b)| a * b)
        .sum::<f64>();
    lanes.iter().sum::<f64>() + tail
}

/// `sum_k series[k] m^k` and the same for the derivative, by Horner's rule.
fn horner_real<A: RealArithmetic>(
    ar: A,
    series: &[A::Number],
    m: &A::Number,
) -> (A::Number, A::Number) {
    let mut value = ar.zero();
    let mut derivative = ar.zero();
    for (k, coefficient) in series.iter().enumerate().rev() {
        value = ar.add(&ar.mul(&value, m), coefficient);
        if k > 0 {
            derivative = ar.add(&ar.mul(&derivative, m), &ar.mul(coefficient, &ar.small(k)));
        }
    }
    (value, derivative)
}
