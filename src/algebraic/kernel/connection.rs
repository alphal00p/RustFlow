//! Series of the registered roots and of the connection letters at one
//! chart center.
use super::*;

/// Series of the registered roots and of every `dlog(letter)/dl` at one center.
pub(super) struct Connection<A: Arithmetic> {
    /// Root series with `order + 1` coefficients each.
    pub(super) roots: Vec<Vec<A::Number>>,
    /// `dlog(letter)/dl` with `order` coefficients for every kept letter.
    pub(super) letters: Vec<Vec<A::Number>>,
    /// Estimated absolute rounding error of every coefficient of each letter's
    /// series, with an exponent beyond the binary64 range (see [`Wide`]).
    pub(super) letter_errors: Vec<Wide>,
    /// Largest modulus of a coefficient of the logarithmic derivative of
    /// each letter's numerator or denominator (the scale of its rounding
    /// estimate), at least `f64::MIN_POSITIVE` when not zero.
    pub(super) letter_sizes: Vec<f64>,
}

/// The logarithmic derivative of one letter part, its rounding estimate and
/// the largest modulus of its coefficients.
#[derive(Debug)]
pub(super) struct Logarithm<N> {
    pub(super) derivative: Vec<N>,
    pub(super) error: Wide,
    pub(super) size: f64,
}

impl CanonicalKernel {
    /// Evaluate one polynomial in variables and roots as a series in `l`.
    /// Returns the series and the sum of the moduli of its leading terms.
    pub(super) fn polynomial_series<A: Arithmetic>(
        &self,
        ar: A,
        polynomial: &NumericPolynomial<A::Number>,
        powers: &[Vec<Vec<A::Number>>],
        center_moduli: &[f64],
        patterns: &[Vec<A::Number>],
        order: usize,
    ) -> (Vec<A::Number>, f64) {
        let mut result = vec![ar.zero(); order + 1];
        let mut scale = 0.0_f64;
        for group in &polynomial.groups {
            let line = line_polynomial(
                ar,
                group
                    .terms
                    .iter()
                    .map(|term| (&term.coefficient, term.exponents.as_slice())),
                powers,
                order,
            );
            let leading = group
                .terms
                .iter()
                .map(|term| {
                    term.exponents.iter().zip(center_moduli).fold(
                        term.magnitude,
                        |product, (&e, &modulus)| {
                            let power = modulus.powi(i32::from(e));
                            if power >= f64::MIN_POSITIVE || modulus == 0.0 || e == 0 {
                                mul_up(product, power)
                            } else {
                                // Below the binary64 range: one factor at a
                                // time from the coefficient's modulus.
                                (0..e).fold(product, |product, _| mul_up(product, modulus))
                            }
                        },
                    )
                })
                .sum::<f64>();
            if group.pattern == 0 {
                for (total, value) in result.iter_mut().zip(&line) {
                    *total = ar.add(total, value);
                }
                scale += leading;
            } else {
                let roots = &patterns[group.pattern];
                for (i, a) in line.iter().enumerate() {
                    for (j, b) in roots.iter().enumerate().take(order + 1 - i) {
                        result[i + j] = ar.add(&result[i + j], &ar.mul(a, b));
                    }
                }
                scale += mul_up(leading, ar.magnitude(&roots[0]));
            }
        }
        (result, scale)
    }

    /// Series of every radicand at the exact chart center `parameter` in the
    /// chart variable `m = (l - parameter) / unit`, from its exact restriction
    /// to the segment, rounded once.
    pub(super) fn radicand_series<A: Arithmetic>(
        &self,
        ar: A,
        exact: &ExactLine<'_>,
        parameter: &Rational,
        unit: &Rational,
        order: usize,
    ) -> Result<Vec<Vec<A::Number>>> {
        let round = |polynomial: &LinePolynomial| -> Result<Vec<A::Number>> {
            rounded_series(
                ar,
                &polynomial.shifted(parameter, unit, order + 1),
                order + 1,
                "a registered radicand",
            )
        };
        exact
            .radicands
            .iter()
            .map(|(numerator, denominator)| {
                let numerator = round(numerator)?;
                let Some(denominator) = denominator else {
                    return Ok(numerator);
                };
                let denominator = round(denominator)?;
                if ar.is_zero(&denominator[0]) {
                    return Err(Error::Numerical(
                        "chart center lies on a pole of a registered radicand".into(),
                    ));
                }
                Ok(series_quotient(ar, &numerator, &denominator, order + 1))
            })
            .collect()
    }

    /// Roots on their sheets and the connection letters at the exact chart
    /// center `parameter`, as series in the chart variable
    /// `m = (l - parameter) / unit`. `center` is the rounded point and
    /// `direction` the rounded segment direction times `unit`. `signs` are
    /// approximate root values that select the sheet; each root is recomputed
    /// from its radicand at the working precision.
    ///
    /// Root-free letter parts come from their exact restriction to the
    /// segment, so their value and every derivative at the center are rounded
    /// once from exact numbers. Parts with registered roots are evaluated in
    /// the working arithmetic, and their cancellation is estimated. A part of
    /// the shape `P + Q m` whose rounding estimate exceeds `rounding_limit` is
    /// evaluated from the exact restrictions of `P` and `Q` instead, and if
    /// `P` and `Q m` cancel, as `dlog(P^2 - Q^2 m^2) - dlog(P - Q m)` with the
    /// norm `P^2 - Q^2 m^2` restricted exactly.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn connection<A: Arithmetic>(
        &self,
        ar: A,
        tables: &Tables<A>,
        exact: &ExactLine<'_>,
        parameter: &Rational,
        unit: &Rational,
        center: &[A::Number],
        direction: &[A::Number],
        signs: &[A::Number],
        order: usize,
        rounding_limit: f64,
    ) -> Result<Connection<A>> {
        let (powers, center_moduli) = if exact.numerical {
            (
                linear_powers(ar, center, direction, &self.max_exponents, order),
                center
                    .iter()
                    .map(|value| ar.magnitude(value))
                    .collect::<Vec<_>>(),
            )
        } else {
            (Vec::new(), Vec::new())
        };
        let radicands = self.radicand_series(ar, exact, parameter, unit, order)?;
        let mut roots = Vec::with_capacity(radicands.len());
        for (radicand, sign) in radicands.iter().zip(signs) {
            let principal = ar.principal_sqrt(&radicand[0])?;
            let opposite = ar.neg(&principal);
            let near = ar.magnitude(&ar.sub(&principal, sign));
            let far = ar.magnitude(&ar.sub(&opposite, sign));
            let (best, other, leading) = if near <= far {
                (near, far, principal)
            } else {
                (far, near, opposite)
            };
            if !(best * 4.0 < other) {
                return Err(Error::Accuracy(
                    "continued square root does not select a sheet at this chart center".into(),
                ));
            }
            roots.push(series_sqrt(ar, radicand, &leading, order + 1));
        }
        let mut patterns = Vec::with_capacity(self.patterns.len());
        patterns.push(vec![ar.one()]);
        for pattern in &self.patterns[1..] {
            let mut product: Option<Vec<A::Number>> = None;
            for &(root, power) in pattern {
                for _ in 0..power {
                    product = Some(match product {
                        None => roots[root].clone(),
                        Some(previous) => series_product(ar, &previous, &roots[root], order + 1),
                    });
                }
            }
            patterns.push(product.expect("nonempty root monomial"));
        }
        let round = |polynomial: &LinePolynomial| -> Result<Vec<A::Number>> {
            rounded_series(
                ar,
                &polynomial.shifted(parameter, unit, order + 1),
                order + 1,
                "a letter restricted to the segment",
            )
        };
        let logarithm = |series: Vec<A::Number>, scale: f64| logarithm(ar, series, scale, order);
        let part = |polynomial: &NumericPolynomial<A::Number>,
                    line: &LinePart<'_>|
         -> Result<Logarithm<A::Number>> {
            let (p, q, pattern, lines) = match line {
                LinePart::Exact(line) => {
                    // Correctly rounded: no cancellation to account for.
                    let series = round(line)?;
                    let scale = ar.magnitude(&series[0]);
                    return logarithm(series, scale);
                }
                LinePart::Numerical => {
                    let (series, scale) = self.polynomial_series(
                        ar,
                        polynomial,
                        &powers,
                        &center_moduli,
                        &patterns,
                        order,
                    );
                    return logarithm(series, scale);
                }
                LinePart::Conjugate {
                    p,
                    q,
                    pattern,
                    lines,
                } => (p, q, *pattern, lines),
            };
            let (series, scale) =
                self.polynomial_series(ar, polynomial, &powers, &center_moduli, &patterns, order);
            if let Ok(logarithm) = logarithm(series, scale)
                && logarithm.error.value() <= rounding_limit
            {
                return Ok(logarithm);
            }
            // The terms cancel beyond what the budget allows, the value
            // rounds to zero, or it lies below the double-double range.
            // Round P and Q from their exact restrictions, and if P and Q m
            // still cancel, use
            // dlog(P + Q m) = dlog(P^2 - Q^2 m^2) - dlog(P - Q m)
            // with the norm exact and P - Q m free of cancellation.
            let lines = exact.conjugate(self, p, q, pattern, lines);
            let p = round(&lines.p)?;
            let q_m = series_product(ar, &round(&lines.q)?, &patterns[pattern], order + 1);
            let scale = ar.magnitude(&p[0]) + ar.magnitude(&q_m[0]);
            let sum = p
                .iter()
                .zip(&q_m)
                .map(|(a, b)| ar.add(a, b))
                .collect::<Vec<_>>();
            let difference = p
                .iter()
                .zip(&q_m)
                .map(|(a, b)| ar.sub(a, b))
                .collect::<Vec<_>>();
            if ar.magnitude(&sum[0]) >= ar.magnitude(&difference[0]) {
                return logarithm(sum, scale);
            }
            let norm = round(&lines.norm)?;
            let norm_scale = ar.magnitude(&norm[0]);
            let mut norm = logarithm(norm, norm_scale)?;
            let conjugate = logarithm(difference, scale)?;
            for (value, subtrahend) in norm.derivative.iter_mut().zip(&conjugate.derivative) {
                *value = ar.sub(value, subtrahend);
            }
            Ok(Logarithm {
                derivative: norm.derivative,
                error: norm.error.plus(conjugate.error),
                size: nan_max(norm.size, conjugate.size),
            })
        };
        let mut letters = Vec::with_capacity(tables.letters.len());
        let mut letter_errors = Vec::with_capacity(tables.letters.len());
        let mut letter_sizes = Vec::with_capacity(tables.letters.len());
        for (letter, parts) in tables.letters.iter().zip(&exact.letters) {
            let Logarithm {
                derivative: mut series,
                mut error,
                mut size,
            } = part(&letter.numerator, &parts.0)?;
            if let (Some(denominator), Some(line)) = (&letter.denominator, &parts.1) {
                let other = part(denominator, line)?;
                for (value, subtrahend) in series.iter_mut().zip(&other.derivative) {
                    *value = ar.sub(value, subtrahend);
                }
                error = error.plus(other.error);
                size = nan_max(size, other.size);
            }
            letters.push(series);
            letter_errors.push(error);
            letter_sizes.push(size);
        }
        Ok(Connection {
            roots,
            letters,
            letter_errors,
            letter_sizes,
        })
    }
}

/// `sum_k series[k] * h^k` and the same for the derivative, by Horner's rule.
pub(super) fn horner<A: Arithmetic>(
    ar: A,
    series: &[A::Number],
    h: &A::Number,
) -> (A::Number, A::Number) {
    let mut value = ar.zero();
    let mut derivative = ar.zero();
    for (k, coefficient) in series.iter().enumerate().rev() {
        value = ar.add(&ar.mul(&value, h), coefficient);
        if k > 0 {
            derivative = ar.add(&ar.mul(&derivative, h), &ar.times_integer(coefficient, k));
        }
    }
    (value, derivative)
}

/// `dlog` of one letter part to `order` coefficients, its rounding estimate
/// and the largest modulus of its coefficients, from `order + 1` coefficients
/// of its series and the sum `scale` of the moduli of the terms of its value.
/// The estimate keeps its exponent beyond the binary64 range: above 1075 bits
/// the rounding unit alone is below it.
pub(super) fn logarithm<A: Arithmetic>(
    ar: A,
    series: Vec<A::Number>,
    scale: f64,
    order: usize,
) -> Result<Logarithm<A::Number>> {
    // The exact segment decision of the transport has found no singular
    // point on the segment, and every letter's zeros are among those of the
    // singular polynomials: a value that is zero in the working arithmetic
    // has cancelled, and more precision resolves it.
    if ar.is_zero(&series[0]) {
        return Err(Error::InsufficientPrecision {
            minimum_bits: ar.bits().saturating_mul(2),
            context: "a letter value at a chart center cancelled to zero".into(),
        });
    }
    // A lower bound of the modulus of the value, which divides the
    // estimate below.
    let leading = magnitude_below(ar, &series[0]);
    if !(leading > 0.0) || !leading.is_finite() {
        return Err(Error::Numerical(
            "a letter value at a chart center lies outside the binary64 range of the error accounts"
                .into(),
        ));
    }
    if leading < ar.smallest_accurate() {
        // Double-double arithmetic holds such a value with less than its
        // relative precision; multiprecision arithmetic holds it exactly.
        return Err(below_double_double("a letter value at a chart center"));
    }
    let derivative = logarithmic_derivative(ar, &series, order);
    // Cancellation in the letter value limits both it and its derivative to
    // `scale / leading` rounding units. The size of the derivative is taken
    // over the whole series: at a stationary point of the letter its leading
    // coefficient vanishes while the next ones carry the same relative
    // rounding.
    let slope = div_up(
        series
            .iter()
            .skip(1)
            .map(|next| ar.magnitude_bound(next))
            .fold(0.0, nan_max),
        leading,
    );
    let size = derivative
        .iter()
        .map(|value| ar.magnitude_bound(value))
        .fold(0.0, nan_max);
    // A derivative that is not zero but lies below the double-double range
    // as a whole (a letter with a huge constant term, a short segment) has
    // lost its relative precision, which the estimate below assumes; its
    // product with a large boundary coefficient would carry that loss.
    if slope > 0.0 && size < ar.smallest_accurate() {
        return Err(below_double_double(
            "the logarithmic derivative of a letter at a chart center",
        ));
    }
    // As four rounding units times the cancellation `scale / leading` times
    // the size of the series, where that product is a normal number (the
    // plain product of earlier versions), and with a wide exponent
    // otherwise.
    let cancellation = scale / leading;
    let product = cancellation * nan_max(slope, size);
    let error = if cancellation.is_normal()
        && (product == 0.0 || (product >= f64::MIN_POSITIVE && product <= f64::MAX / 4.0))
    {
        Wide::from(4.0 * product)
    } else {
        Wide::from(scale)
            .over(leading)
            .times(4.0)
            .times(nan_max(slope, size))
    }
    .scaled(ar.rounding_exponent());
    Ok(Logarithm {
        derivative,
        error,
        size,
    })
}
