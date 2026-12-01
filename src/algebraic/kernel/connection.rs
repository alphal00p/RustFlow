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
    /// For every letter, when asked for: what bounds the tail of its series
    /// beyond the series order, one entry for each of its parts.
    pub(super) tails: Vec<Vec<PartTail>>,
}

/// The logarithmic derivative of one letter part, its rounding estimate and
/// the largest modulus of its coefficients.
#[derive(Debug)]
pub(super) struct Logarithm<N> {
    pub(super) derivative: Vec<N>,
    pub(super) error: Wide,
    pub(super) size: f64,
}

/// Sizes of a series of which a letter part is a sum or product: the modulus
/// of its value and the sum of the moduli of its other coefficients, without
/// the cancellation between the numbers it is formed from.
#[derive(Clone, Copy, Debug)]
pub(super) struct Sizes {
    pub(super) value: f64,
    pub(super) rest: f64,
}

impl Sizes {
    pub(super) const ONE: Self = Self {
        value: 1.0,
        rest: 0.0,
    };

    pub(super) fn of<A: Arithmetic>(ar: A, series: &[A::Number]) -> Self {
        let mut moduli = series.iter().map(|value| ar.magnitude_bound(value));
        Self {
            value: moduli.next().unwrap_or(0.0),
            rest: moduli.sum(),
        }
    }

    /// Sizes of a product, without cancellation between its terms; a zero
    /// size times an infinite one is zero (see [`size_product`]).
    pub(super) fn times(self, other: Self) -> Self {
        Self {
            value: size_product(self.value, other.value),
            rest: size_product(self.value, other.rest)
                + size_product(self.rest, other.value + other.rest),
        }
    }
}

/// One radicand as a series.
pub(super) struct Radicand<N> {
    pub(super) series: Vec<N>,
    sizes: Sizes,
}

impl<N> Radicand<N> {
    /// Sizes of its root with the series `root`: the rounding of a
    /// coefficient of the radicand moves that of the root by its quotient
    /// by `2 root[0]`, also where the root's own coefficients cancel.
    fn root_sizes<A: Arithmetic<Number = N>>(&self, ar: A, root: &[N]) -> Sizes {
        let sizes = Sizes::of(ar, root);
        Sizes {
            value: sizes.value,
            rest: nan_max(sizes.rest, div_up(0.5 * self.sizes.rest, sizes.value)),
        }
    }
}

/// The numbers that the letter parts with registered roots are evaluated
/// from at one chart center.
pub(super) struct Numerical<A: Arithmetic> {
    /// Powers of the coordinates as series, see [`linear_powers`].
    powers: Vec<Vec<Vec<A::Number>>>,
    /// Moduli of the coordinates of the center.
    center_moduli: Vec<f64>,
    /// Sizes of every coordinate as a series.
    coordinates: Vec<Sizes>,
    /// Series of the root monomials, and their sizes.
    patterns: Vec<Vec<A::Number>>,
    pattern_sizes: Vec<Sizes>,
}

/// One polynomial in variables and roots as a series.
pub(super) struct Evaluated<N> {
    series: Vec<N>,
    /// Sum of the moduli of the terms of the value.
    scale: f64,
    /// Sum of the moduli of the terms of all other coefficients.
    spread: f64,
}

impl CanonicalKernel {
    /// Evaluate one polynomial in variables and roots as a series in `l`.
    /// In double-double arithmetic every series that is a factor of a
    /// product lies in the domain (see [`in_domain`]): each partial product
    /// of a term, and the polynomial factor of a root monomial.
    ///
    /// The sizes of the result's terms count every term with its number of
    /// rounded factors, coordinates and roots (at least one, for the
    /// coefficient alone): the rounding of each factor, and each product with
    /// it, moves the term and its Taylor coefficients by about one unit of
    /// their sizes. Where `x` and `y` round to the same number, `x^P - y^P`
    /// is zero in the working arithmetic at every point, while the rounding of
    /// the coordinates alone moves its value by up to `P` units of the terms
    /// and its derivative coefficients by up to `P - 1` more.
    pub(super) fn polynomial_series<A: Arithmetic>(
        &self,
        ar: A,
        polynomial: &NumericPolynomial<A::Number>,
        numerical: &Numerical<A>,
        order: usize,
    ) -> Result<Evaluated<A::Number>> {
        let Numerical {
            powers,
            center_moduli,
            coordinates,
            patterns,
            pattern_sizes,
        } = numerical;
        let mut result = vec![ar.zero(); order + 1];
        let mut scale = 0.0_f64;
        let mut spread = 0.0_f64;
        for group in &polynomial.groups {
            let line = line_polynomial(
                ar,
                group
                    .terms
                    .iter()
                    .map(|term| (&term.coefficient, term.exponents.as_slice())),
                powers,
                order,
                |product| scale_in_domain(ar, product, false),
            )
            .ok_or_else(|| outside_double_double("a partial product of a letter term"))?;
            if group.pattern != 0 {
                check_scale(
                    ar,
                    &line,
                    true,
                    "the polynomial factor of a root monomial in a letter",
                )?;
            }
            let root_factors = self.patterns[group.pattern]
                .iter()
                .map(|&(_, power)| usize::from(power))
                .sum::<usize>();
            let factors = |term: &NumericTerm<A::Number>| {
                (term
                    .exponents
                    .iter()
                    .map(|&e| usize::from(e))
                    .sum::<usize>()
                    + root_factors)
                    .max(1) as f64
            };
            let leading = group
                .terms
                .iter()
                .map(|term| {
                    factors(term)
                        * term.exponents.iter().zip(center_moduli).fold(
                            term.magnitude,
                            |product, (&e, &modulus)| {
                                let power = modulus.powi(i32::from(e));
                                if power >= f64::MIN_POSITIVE || modulus == 0.0 || e == 0 {
                                    size_product(product, power)
                                } else {
                                    // Below the binary64 range: one factor at a
                                    // time from the coefficient's modulus.
                                    (0..e)
                                        .fold(product, |product, _| size_product(product, modulus))
                                }
                            },
                        )
                })
                .sum::<f64>();
            // The same with the moduli of all coefficients: one factor of a
            // coordinate at a time, so that no power leaves the binary64
            // range before its coefficient scales it.
            let sizes = group.terms.iter().map(|term| {
                let sizes = term.exponents.iter().zip(coordinates).fold(
                    Sizes {
                        value: term.magnitude,
                        rest: 0.0,
                    },
                    |product, (&e, &coordinate)| {
                        (0..e).fold(product, |product, _| product.times(coordinate))
                    },
                );
                (factors(term), sizes)
            });
            if group.pattern == 0 {
                for (total, value) in result.iter_mut().zip(&line) {
                    *total = ar.add(total, value);
                }
                scale += leading;
                spread += sizes.map(|(count, term)| count * term.rest).sum::<f64>();
            } else {
                let roots = &patterns[group.pattern];
                for (i, a) in line.iter().enumerate() {
                    for (j, b) in roots.iter().enumerate().take(order + 1 - i) {
                        result[i + j] = ar.add(&result[i + j], &ar.mul(a, b));
                    }
                }
                scale += mul_up(leading, ar.magnitude(&roots[0]));
                let root = pattern_sizes[group.pattern];
                spread += sizes
                    .map(|(count, term)| count * term.times(root).rest)
                    .sum::<f64>();
            }
        }
        Ok(Evaluated {
            series: result,
            scale,
            spread,
        })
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
    ) -> Result<Vec<Radicand<A::Number>>> {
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
                let sizes = Sizes::of(ar, &numerator);
                let Some(denominator) = denominator else {
                    return Ok(Radicand {
                        series: numerator,
                        sizes,
                    });
                };
                let denominator = round(denominator)?;
                if ar.is_zero(&denominator[0]) {
                    return Err(Error::Numerical(
                        "chart center lies on a pole of a registered radicand".into(),
                    ));
                }
                let radicand = series_quotient(ar, &numerator, &denominator, order + 1);
                check_value(
                    ar,
                    &radicand[0],
                    false,
                    "the value of a registered radicand",
                )?;
                check_scale(ar, &radicand, false, "a registered radicand")?;
                // The coefficients of the quotient may cancel.
                let (quotient, divisor) = (Sizes::of(ar, &radicand), Sizes::of(ar, &denominator));
                Ok(Radicand {
                    series: radicand,
                    sizes: Sizes {
                        value: quotient.value,
                        rest: div_up(
                            sizes.rest + mul_up(divisor.rest, quotient.value + quotient.rest),
                            magnitude_below(ar, &denominator[0]),
                        ),
                    },
                })
            })
            .collect()
    }

    /// The principal root of every registered radicand at the exact segment
    /// point `parameter`, an end of the segment, where the sheets of the
    /// request and of the returned germ are defined: from the exact value of
    /// the radicand there, divided exactly for a radicand with a denominator
    /// (see [`exact_principal_sqrt`]). The value rounded, or a quotient formed,
    /// in the working arithmetic can lie on the other side of the negative
    /// real axis.
    pub(super) fn principal_roots<A: Arithmetic>(
        &self,
        ar: A,
        exact: &ExactLine<'_>,
        parameter: &Rational,
    ) -> Result<Vec<A::Number>> {
        exact
            .radicands
            .iter()
            .map(|(numerator, denominator)| {
                let mut value = numerator.value(parameter);
                if let Some(denominator) = denominator {
                    let divisor = denominator.value(parameter);
                    if Exact.is_zero(&divisor) {
                        return Err(Error::Numerical(
                            "an end of the segment lies on a pole of a registered radicand".into(),
                        ));
                    }
                    value = quotient_of(&value, &divisor);
                }
                exact_principal_sqrt(
                    ar,
                    &value,
                    "the value of a registered radicand at an end of the segment",
                )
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
    ///
    /// With `tails`, every letter also gets the data that bound the tail of
    /// its series beyond `order` over a step, one [`PartTail`] for each of
    /// its parts (two for a part evaluated through its norm).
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
        tails: bool,
    ) -> Result<Connection<A>> {
        // With tails, every part with registered roots is expanded to its
        // own length where that is higher (see `PartShape::length`), and the
        // powers, roots and radicands they are formed from to the largest;
        // their series are truncated to `order` afterwards.
        let extended = if tails {
            order.max(exact.tail_length)
        } else {
            order
        };
        let length = |shape: PartShape| {
            if tails {
                order.max(shape.expansion())
            } else {
                order
            }
        };
        let (powers, center_moduli, coordinates) = if exact.numerical {
            let center_moduli = center
                .iter()
                .map(|value| ar.magnitude(value))
                .collect::<Vec<_>>();
            let coordinates = center_moduli
                .iter()
                .zip(direction)
                .map(|(&value, d)| Sizes {
                    value,
                    rest: ar.magnitude(d),
                })
                .collect();
            (
                linear_powers(ar, center, direction, &self.numerical_exponents, extended),
                center_moduli,
                coordinates,
            )
        } else {
            (Vec::new(), Vec::new(), Vec::new())
        };
        // In double-double arithmetic the powers of the coordinates that the
        // letter parts with roots contain, with their Taylor coefficients up
        // to the series order, lie in the domain (see `in_domain`): the value
        // of each power unless the coordinate is zero, and its largest
        // coefficient unless the power is zero.
        if ar.bounded() {
            for ((variable, x), d) in powers.iter().zip(center).zip(direction) {
                let (x_zero, d_zero) = (ar.is_zero(x), ar.is_zero(d));
                for (e, power) in variable.iter().enumerate().skip(1) {
                    check_value(ar, &power[0], x_zero, "a power of a chart coordinate")?;
                    check_scale(
                        ar,
                        power,
                        x_zero && (d_zero || e > extended),
                        "the series of a power of a chart coordinate",
                    )?;
                }
            }
        }
        let radicands = self.radicand_series(ar, exact, parameter, unit, extended)?;
        let mut roots = Vec::with_capacity(radicands.len());
        let mut root_sizes = Vec::with_capacity(radicands.len());
        for (radicand, sign) in radicands.iter().zip(signs) {
            // Of the two roots of the rounded radicand, the one nearest to the
            // continued root `sign`. The pair of roots depends continuously
            // on the radicand, also across the negative real axis, where the
            // principal root jumps, so this choice needs no exact decision;
            // sheets are defined only at the ends of the segment (see
            // `principal_roots`).
            let principal = ar.principal_sqrt(&radicand.series[0])?;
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
            let root = series_sqrt(ar, &radicand.series, &leading, extended + 1);
            check_scale(ar, &root, false, "the series of a registered root")?;
            root_sizes.push(radicand.root_sizes(ar, &root));
            roots.push(root);
        }
        let mut patterns = Vec::with_capacity(self.patterns.len());
        let mut pattern_sizes = Vec::with_capacity(self.patterns.len());
        patterns.push(vec![ar.one()]);
        pattern_sizes.push(Sizes::ONE);
        for pattern in &self.patterns[1..] {
            let mut product: Option<Vec<A::Number>> = None;
            let mut sizes = Sizes::ONE;
            for &(root, power) in pattern {
                for _ in 0..power {
                    sizes = sizes.times(root_sizes[root]);
                    product = Some(match product {
                        None => roots[root].clone(),
                        Some(previous) => {
                            let next = series_product(ar, &previous, &roots[root], extended + 1);
                            check_scale(ar, &next, false, "a product of registered roots")?;
                            next
                        }
                    });
                }
            }
            patterns.push(product.expect("nonempty root monomial"));
            pattern_sizes.push(sizes);
        }
        let numerical = Numerical {
            powers,
            center_moduli,
            coordinates,
            patterns,
            pattern_sizes,
        };
        let round = |polynomial: &LinePolynomial, length: usize| -> Result<Vec<A::Number>> {
            rounded_series(
                ar,
                &polynomial.shifted(parameter, unit, length),
                length,
                "a letter restricted to the segment",
            )
        };
        let logarithm = |series: Vec<A::Number>, scale: f64, spread: f64, length: usize| {
            logarithm(ar, series, scale, spread, length)
        };
        // The moduli of the logarithmic derivative of a part that is not a
        // polynomial along the segment; `complete` where they reach beyond
        // the bound of its order of vanishing (see `PartShape::Algebraic`).
        let observed = |derivative: &[A::Number], complete: bool| {
            let moduli = derivative
                .iter()
                .map(|value| ar.wide_magnitude(value))
                .collect::<Vec<_>>();
            let scale = moduli.iter().fold(Wide::ZERO, |scale, &m| scale.larger(m));
            PartTail::Observed {
                scale,
                normalized: moduli.iter().map(|m| m.ratio(scale)).collect(),
                complete,
            }
        };
        // A root-free polynomial, from its exact restriction: correctly
        // rounded, so there is no cancellation to account for. With tails,
        // every coefficient beyond the order is rounded too, for the
        // remainder; in double-double arithmetic the largest of all
        // derivative coefficients, those beyond the order included, must lie
        // in the domain (see `rounded_series`): above it a coefficient would
        // take its part of the tail with it, and one below it is kept within
        // `2^-1075`, far below the rounding of the largest.
        let exact_part = |line: &LinePolynomial| -> Result<(Logarithm<A::Number>, Vec<PartTail>)> {
            if !tails {
                let series = round(line, order + 1)?;
                let scale = ar.magnitude(&series[0]);
                return Ok((logarithm(series, scale, 0.0, order)?, Vec::new()));
            }
            let all = line.shifted(parameter, unit, usize::MAX);
            let series = rounded_series(
                ar,
                &all,
                all.len().max(order + 1),
                "a letter restricted to the segment",
            )?;
            let scale = ar.magnitude(&series[0]);
            let result = logarithm(series[..=order].to_vec(), scale, 0.0, order)?;
            let tail = polynomial_tail(ar, &series, &result.derivative, order);
            Ok((result, vec![tail]))
        };
        // The logarithmic derivative of a part with roots from `length`
        // coefficients of its series, truncated to `order`, and with tails
        // the tail of its series.
        let root_part = |mut series: Vec<A::Number>,
                         scale: f64,
                         spread: f64,
                         shape: PartShape,
                         length: usize|
         -> Result<(Logarithm<A::Number>, Vec<PartTail>)> {
            if !tails {
                return Ok((logarithm(series, scale, spread, order)?, Vec::new()));
            }
            let (mut result, tail) = match shape {
                PartShape::Polynomial(degree) if degree <= length => {
                    // Its coefficients beyond the degree vanish: what the
                    // evaluation leaves there is rounding. Its remainder
                    // needs the logarithmic derivative to the order only.
                    series.truncate(degree + 1);
                    let result = logarithm(series.clone(), scale, spread, order)?;
                    let tail = polynomial_tail(ar, &series, &result.derivative, order);
                    (result, tail)
                }
                PartShape::Polynomial(degree) => {
                    // A polynomial of a degree beyond `MAX_TAIL_LENGTH`,
                    // expanded to the order only: its tail from its degree
                    // and the distance of its zeros.
                    let result = logarithm(series, scale, spread, order)?;
                    (result, PartTail::Zeros(degree))
                }
                _ => {
                    let result = logarithm(series, scale, spread, length)?;
                    let tail = observed(&result.derivative, shape.length() <= length);
                    (result, tail)
                }
            };
            result.derivative.truncate(order);
            Ok((result, vec![tail]))
        };
        let part = |polynomial: &NumericPolynomial<A::Number>,
                    line: &LinePart<'_>|
         -> Result<(Logarithm<A::Number>, Vec<PartTail>)> {
            let (p, q, pattern, lines, shape) = match line {
                LinePart::Exact(line) => return exact_part(line),
                LinePart::Numerical(shape) => {
                    let length = length(*shape);
                    let Evaluated {
                        series,
                        scale,
                        spread,
                    } = self.polynomial_series(ar, polynomial, &numerical, length)?;
                    return root_part(series, scale, spread, *shape, length);
                }
                LinePart::Conjugate {
                    p,
                    q,
                    pattern,
                    lines,
                    shape,
                } => (p, q, *pattern, lines, *shape),
            };
            let length = length(shape);
            if let Ok(value) = self.polynomial_series(ar, polynomial, &numerical, length)
                && let Ok(result) =
                    root_part(value.series, value.scale, value.spread, shape, length)
                && result.0.error.value() <= rounding_limit
            {
                return Ok(result);
            }
            // The terms of the value or of its derivatives cancel beyond
            // what the budget allows, the value rounds to zero, or a number
            // of the evaluation lies outside the double-double domain.
            // Round P and Q from their exact restrictions, and if P and Q m
            // still cancel, use
            // dlog(P + Q m) = dlog(P^2 - Q^2 m^2) - dlog(P - Q m)
            // with the norm exact and P - Q m free of cancellation.
            let lines = exact.conjugate(self, p, q, pattern, lines);
            let p = round(&lines.p, length + 1)?;
            let q = round(&lines.q, length + 1)?;
            let q_m = series_product(ar, &q, &numerical.patterns[pattern], length + 1);
            // P and Q are rounded once from exact numbers; Q m carries the
            // rounding of every root of m, as in `polynomial_series`.
            let roots = self.patterns[pattern].len().max(1) as f64;
            let scale = ar.magnitude(&p[0]) + roots * ar.magnitude(&q_m[0]);
            let spread = Sizes::of(ar, &p).rest
                + roots
                    * Sizes::of(ar, &q)
                        .times(numerical.pattern_sizes[pattern])
                        .rest;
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
                return root_part(sum, scale, spread, shape, length);
            }
            let (mut norm, mut tails) = exact_part(&lines.norm)?;
            let (conjugate, conjugate_tails) = root_part(difference, scale, spread, shape, length)?;
            for (value, subtrahend) in norm.derivative.iter_mut().zip(&conjugate.derivative) {
                *value = ar.sub(value, subtrahend);
            }
            tails.extend(conjugate_tails);
            Ok((
                Logarithm {
                    derivative: norm.derivative,
                    error: norm.error.plus(conjugate.error),
                    size: nan_max(norm.size, conjugate.size),
                },
                tails,
            ))
        };
        let mut letters = Vec::with_capacity(tables.letters.len());
        let mut letter_errors = Vec::with_capacity(tables.letters.len());
        let mut letter_sizes = Vec::with_capacity(tables.letters.len());
        let mut letter_tails = Vec::with_capacity(if tails { tables.letters.len() } else { 0 });
        for (letter, parts) in tables.letters.iter().zip(&exact.letters) {
            let (
                Logarithm {
                    derivative: mut series,
                    mut error,
                    mut size,
                },
                mut part_tails,
            ) = part(&letter.numerator, &parts.0)?;
            if let (Some(denominator), Some(line)) = (&letter.denominator, &parts.1) {
                let (other, other_tails) = part(denominator, line)?;
                for (value, subtrahend) in series.iter_mut().zip(&other.derivative) {
                    *value = ar.sub(value, subtrahend);
                }
                error = error.plus(other.error);
                size = nan_max(size, other.size);
                part_tails.extend(other_tails);
            }
            letters.push(series);
            letter_errors.push(error);
            letter_sizes.push(size);
            if tails {
                letter_tails.push(part_tails);
            }
        }
        // The root series for the predictions of the step's end and middle
        // keep `order + 1` coefficients, as without tails.
        for root in &mut roots {
            root.truncate(order + 1);
        }
        Ok(Connection {
            roots,
            letters,
            letter_errors,
            letter_sizes,
            tails: letter_tails,
        })
    }
}

/// The real and the imaginary component of a number in binary64, rounded to
/// the nearest.
fn binary64<A: Arithmetic>(ar: A, value: &A::Number) -> (f64, f64) {
    let (re, im) = ar.component_moduli(value);
    let (negative_re, negative_im) = ar.negative_components(value);
    (
        if negative_re { -re } else { re },
        if negative_im { -im } else { im },
    )
}

/// The tail data of a letter part that is a polynomial `L` along the segment
/// (see [`PartTail::Polynomial`]), from all its coefficients `series` in the
/// chart variable, constant term first (later zeros are allowed), and its
/// logarithmic derivative `derivative` to at least `order` coefficients.
///
/// With `S` the logarithmic derivative to `order = N` coefficients, the
/// coefficients of `R = L' - L S` vanish below `N`, and
/// `R_j = (j + 1) L_{j+1} - sum_{i > j - N} L_i S_{j-i}` for `N <= j < N + d`,
/// `d` the degree. They are formed in binary64 relative to `L_0`, which a
/// zero-free disk keeps moderate (`|L_k / L_0| <= binomial(d, k) 4^-k`), and
/// bounded with the rounding of the conversions, products and sums. Their
/// sums cancel to about the cancellation of the zeros' contributions; the
/// rounding of `S` itself is part of the letters' rounding estimate.
///
/// In multiprecision arithmetic the quotients `L_k / L_0` of a letter that
/// is constant to hundreds of digits along a short step can lie below the
/// binary64 range, where the underflow slack would replace them: the
/// remainder is then formed from the quotients times a power of two that
/// brings the largest to about one, and carries its inverse as a wide scale.
/// `S`, which such quotients make as small, enters unscaled: its products
/// with them are then below the slack in the scaled units.
pub(super) fn polynomial_tail<A: Arithmetic>(
    ar: A,
    series: &[A::Number],
    derivative: &[A::Number],
    order: usize,
) -> PartTail {
    let degree = series
        .iter()
        .rposition(|value| !ar.is_zero(value))
        .unwrap_or(0);
    if degree == 0 {
        return PartTail::Polynomial {
            normalized: Vec::new(),
            remainder: Vec::new(),
            scale: Wide::from(1.0),
        };
    }
    let leading = &series[0];
    let quotients = series[1..=degree]
        .iter()
        .map(|value| ar.div(value, leading))
        .collect::<Vec<_>>();
    let largest = quotients.iter().fold(Wide::ZERO, |largest, quotient| {
        largest.larger(ar.wide_magnitude(quotient))
    });
    let shift = match largest.exponent() {
        Some(exponent) if !ar.bounded() && exponent < -REMAINDER_SCALE_EXPONENT => exponent,
        _ => 0,
    };
    let normalized = if shift == 0 {
        quotients
            .iter()
            .map(|quotient| binary64(ar, quotient))
            .collect::<Vec<_>>()
    } else {
        let factor = ar.rational(
            &Rational::from(2).pow(shift.unsigned_abs()),
            &Rational::zero(),
        );
        quotients
            .iter()
            .map(|quotient| binary64(ar, &ar.mul(quotient, &factor)))
            .collect::<Vec<_>>()
    };
    // The last coefficients of the logarithmic derivative that the remainder
    // involves.
    let first = order.saturating_sub(degree);
    let logarithmic = derivative[first..order]
        .iter()
        .map(|value| binary64(ar, value))
        .collect::<Vec<_>>();
    let mut remainder = Vec::with_capacity(degree);
    for j in order..order + degree {
        let (mut re, mut im) = (0.0_f64, 0.0_f64);
        let mut size = 0.0_f64;
        let mut terms = 0_usize;
        if j < degree {
            let (x, y) = normalized[j];
            let factor = (j + 1) as f64;
            re += factor * x;
            im += factor * y;
            size += factor * x.hypot(y);
            terms += 1;
        }
        for i in j + 1 - order..=j.min(degree) {
            let (a, b) = normalized[i - 1];
            let (c, d) = logarithmic[j - i - first];
            re -= a * c - b * d;
            im -= a * d + b * c;
            size += a.hypot(b) * c.hypot(d);
            terms += 1;
        }
        // Four units of the conversions, products and sums per term, and
        // what products below the binary64 range lose, the conversion of
        // `L_{j+1}` times `j + 1` included.
        let converted = if j < degree { j + 1 } else { 0 };
        let bound = re.hypot(im)
            + (terms + 4) as f64 * 4.0 * f64::EPSILON * size
            + underflow_slack(2 * terms + converted, true);
        remainder.push(if bound.is_nan() { f64::NAN } else { bound });
    }
    PartTail::Polynomial {
        normalized: if shift == 0 {
            normalized.iter().map(|&(x, y)| f64::hypot(x, y)).collect()
        } else {
            quotients
                .iter()
                .map(|quotient| {
                    let (x, y) = binary64(ar, quotient);
                    f64::hypot(x, y)
                })
                .collect()
        },
        remainder,
        scale: Wide::from(1.0).scaled(shift),
    }
}

/// The binary exponent below which, in multiprecision arithmetic, the
/// largest quotient `L_k / L_0` of a polynomial part scales its remainder
/// (see [`polynomial_tail`]): far enough from the binary64 range that the
/// quotients and their products with the logarithmic derivative stay in it.
const REMAINDER_SCALE_EXPONENT: i64 = 500;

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
/// of its series, the sum `scale` of the moduli of the terms of its value and
/// the sum `spread` of the moduli of the terms of all its other coefficients
/// (zero for a series rounded once from exact coefficients). The estimate
/// keeps its exponent beyond the binary64 range: above 1075 bits the rounding
/// unit alone is below it.
pub(super) fn logarithm<A: Arithmetic>(
    ar: A,
    series: Vec<A::Number>,
    scale: f64,
    spread: f64,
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
    // In double-double arithmetic the value, which divides every coefficient
    // (through its reciprocal), its derivative coefficients and the size of
    // the logarithmic derivative, to which the estimate below is relative,
    // lie in the domain (see `in_domain`).
    check_value(ar, &series[0], false, "a letter value at a chart center")?;
    // A lower bound of the modulus of the value, which divides the
    // estimate below.
    let leading = magnitude_below(ar, &series[0]);
    if !(leading > 0.0) || !leading.is_finite() {
        return Err(Error::Numerical(
            "a letter value at a chart center lies outside the binary64 range of the error accounts"
                .into(),
        ));
    }
    // The largest derivative coefficient: in the domain, or zero for a
    // letter that is constant along the segment.
    let rest = series
        .iter()
        .skip(1)
        .map(|next| ar.magnitude_bound(next))
        .fold(0.0, nan_max);
    if ar.bounded() && !(rest == 0.0 || in_domain(rest)) {
        return Err(outside_double_double(
            "the derivative of a letter at a chart center",
        ));
    }
    let derivative = logarithmic_derivative(ar, &series, order);
    // Cancellation in the letter value limits both it and its derivative to
    // `scale / leading` rounding units. The size of the derivative is taken
    // over the whole series: at a stationary point of the letter its leading
    // coefficient vanishes while the next ones carry the same relative
    // rounding.
    let slope = div_up(rest, leading);
    let size = derivative
        .iter()
        .map(|value| ar.magnitude_bound(value))
        .fold(0.0, nan_max);
    if ar.bounded() && slope > 0.0 && !in_domain(size) {
        return Err(outside_double_double(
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
    // The terms of the derivative coefficients may cancel where those of the
    // value do not: the coefficients, even when they cancel to zero, then
    // carry the rounding of those terms, four units of a plain operation
    // times their sum, relative to the value.
    let error = if spread == 0.0 {
        error
    } else {
        error.larger(
            Wide::from(spread)
                .over(leading)
                .times(4.0)
                .scaled(ar.operation_exponent()),
        )
    };
    Ok(Logarithm {
        derivative,
        error,
        size,
    })
}
