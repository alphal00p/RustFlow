//! Numbers of one segment in one arithmetic: the connection at a point and its
//! Taylor series at a chart center.
use super::real::*;
use super::*;

/// `numerator / 2^bits`.
#[derive(Clone, Debug)]
pub(super) struct Dyadic {
    pub(super) numerator: Integer,
    pub(super) bits: usize,
}

impl Dyadic {
    pub(super) fn new(value: &Rational) -> Result<Self> {
        let denominator = value.denominator_ref();
        let bits = (denominator.significant_bits() as usize).saturating_sub(1);
        if *denominator != (&Integer::one() << bits) {
            return Err(Error::Numerical(
                "a chart parameter of the algebraic kernel is not dyadic".into(),
            ));
        }
        Ok(Self {
            numerator: value.numerator_ref().clone(),
            bits,
        })
    }

    /// The numerator over the larger denominator `2^bits`.
    fn over(&self, bits: usize) -> Integer {
        &self.numerator << (bits - self.bits)
    }
}

/// `2^(bits degree) p(at)` of an integer polynomial, exactly.
fn line_value(coefficients: &[Integer], at: &Dyadic) -> Integer {
    let Some(degree) = coefficients.len().checked_sub(1) else {
        return Integer::zero();
    };
    let mut value = coefficients[degree].clone();
    for power in (0..degree).rev() {
        value = &value * &at.numerator;
        value = &value + &(&coefficients[power] << (at.bits * (degree - power)));
    }
    value
}

/// Sheet of one registered root along the segment.
#[derive(Clone, Debug)]
pub(super) enum RootState<N> {
    /// A root of a real radicand, which has no zero on the segment: its sheet
    /// relative to the principal root does not change.
    Real { opposite: bool },
    /// A root of a complex radicand, followed by its value.
    Complex { real: N, imaginary: N },
}

/// Value of one registered root at a point.
enum RootValue<N> {
    /// `i^imaginary * modulus`, with the sign of the sheet in the modulus.
    Real {
        imaginary: bool,
        modulus: Scaled<N>,
    },
    Complex {
        real: N,
        imaginary: N,
    },
}

/// `i^phase * modulus * complex` of a product of registered roots.
struct MonomialValue<N> {
    phase: u8,
    modulus: Scaled<N>,
    complex: Option<(N, N)>,
}

/// The factors, roots and root products at one point.
pub(super) struct Point<N> {
    /// `1 / F^n` of every factor, `n = 1, 2, ...` up to its largest power.
    inverse_powers: Vec<Vec<Scaled<N>>>,
    roots: Vec<RootValue<N>>,
    monomials: Vec<MonomialValue<N>>,
}

impl<N: Clone> Point<N> {
    pub(super) fn states(&self, previous: &[RootState<N>]) -> Vec<RootState<N>> {
        self.roots
            .iter()
            .zip(previous)
            .map(|(root, state)| match root {
                RootValue::Real { .. } => state.clone(),
                RootValue::Complex { real, imaginary } => RootState::Complex {
                    real: real.clone(),
                    imaginary: imaginary.clone(),
                },
            })
            .collect()
    }
}

/// A series with the sum of the moduli of its coefficients and a bound of the
/// sum of the moduli of their errors.
#[derive(Clone)]
struct Tracked<N> {
    series: Vec<N>,
    size: f64,
    error: f64,
}

/// `F(m) / F(0)` of one factor at a chart center.
struct FactorSeries<N> {
    /// Coefficients from 1 for `m^0`.
    normalized: Tracked<N>,
    /// Bound of the sum of the moduli of the coefficients of its inverse.
    inverse: f64,
}

/// The product of registered roots over its value at the center, as a series.
enum MonomialSeries<N> {
    One,
    Real(usize),
    Complex {
        real: Vec<N>,
        imaginary: Vec<N>,
        size: f64,
        error: f64,
    },
}

/// The connection as series in the chart variable.
pub(super) struct ChartSeries<N> {
    /// Ordered by row and epsilon order.
    pub(super) couplings: Vec<Coupling>,
    pub(super) rows: Vec<Range<usize>>,
    /// `order` coefficients of every coupling.
    pub(super) matrix: Vec<N>,
    /// Bound of the rounding error of every coupling anywhere in the unit
    /// disk of the chart variable.
    pub(super) errors: Vec<f64>,
    /// Bound there of the terms of the numerators beyond the Taylor order,
    /// which no extrapolation of the retained terms could see.
    pub(super) dropped: Vec<f64>,
    /// Series of every complex root over its value at the center.
    complex_roots: Vec<Option<(Vec<N>, Vec<N>)>>,
}

/// A segment in one arithmetic.
pub(super) struct Numbers<'a, A: RealArithmetic> {
    pub(super) ar: A,
    pub(super) kernel: &'a AlgebraicKernel,
    pub(super) segment: &'a Segment<'a>,
    /// `constant * q^power` of every term that does not vanish.
    constants: Vec<Option<Scaled<A::Number>>>,
    /// The constant of every radicand with its powers of `q`.
    radicands: Vec<Scaled<A::Number>>,
}

/// Sum of the moduli of the first coefficients of `1 / p` with `p(0) = 1`,
/// continued geometrically; `imaginary` is empty for a real series.
fn inverse_norm(real: &[f64], imaginary: &[f64]) -> f64 {
    let mut series = vec![(1.0_f64, 0.0_f64)];
    let mut sum = 1.0_f64;
    for k in 1..400 {
        let mut value = (0.0, 0.0);
        for (j, &a) in real.iter().enumerate().skip(1).take(k) {
            let (x, y) = series[k - j];
            value.0 -= a * x;
            value.1 -= a * y;
        }
        for (j, &b) in imaginary.iter().enumerate().skip(1).take(k) {
            let (x, y) = series[k - j];
            value.0 += b * y;
            value.1 -= b * x;
        }
        sum += f64::hypot(value.0, value.1);
        series.push(value);
        if !sum.is_finite() {
            return sum;
        }
        // Coefficients fall at least like those of the widest chart, one
        // quarter per order; the last few bound the rest.
        if k >= 8
            && series[k - 7..]
                .iter()
                .all(|x| f64::hypot(x.0, x.1) < 1e-3 * sum)
        {
            return sum * 1.01;
        }
    }
    f64::INFINITY
}

impl<'a, A: RealArithmetic> Numbers<'a, A> {
    pub(super) fn new(ar: A, kernel: &'a AlgebraicKernel, segment: &'a Segment<'a>) -> Self {
        let connection = segment.connection;
        let mut powers = BTreeMap::<i64, Scaled<A::Number>>::new();
        let mut power = |exponent: i64| {
            powers
                .entry(exponent)
                .or_insert_with(|| {
                    let power = ar.scaled(&segment.scale.pow(exponent.unsigned_abs()));
                    if exponent >= 0 {
                        power
                    } else {
                        let one = Scaled {
                            value: ar.one(),
                            exponent: 0,
                        };
                        ar.scaled_div(&one, &power)
                    }
                })
                .clone()
        };
        let constants = connection
            .terms
            .iter()
            .zip(&segment.numerators)
            .map(|(term, line)| {
                (!line.coefficients.is_empty())
                    .then(|| ar.scaled_mul(&ar.scaled_rational(&term.constant), &power(line.power)))
            })
            .collect();
        let radicands = connection
            .roots
            .iter()
            .zip(&segment.radicands)
            .map(|(root, line)| {
                let degree = |factor: usize| connection.factors[factor].degree as i64;
                let (constant, exponent) = match (&root.radicand, line) {
                    (Radicand::Real { constant, factors }, _) => (
                        constant,
                        -factors
                            .iter()
                            .map(|&(factor, power)| degree(factor) * i64::from(power))
                            .sum::<i64>(),
                    ),
                    (
                        Radicand::Complex {
                            constant,
                            denominator,
                            ..
                        },
                        line,
                    ) => (
                        constant,
                        denominator
                            .iter()
                            .map(|&(factor, power)| degree(factor) * i64::from(power))
                            .sum::<i64>()
                            - line.as_ref().map_or(0, |line| line.2 as i64),
                    ),
                };
                ar.scaled_mul(&ar.scaled_rational(constant), &power(exponent))
            })
            .collect();
        Self {
            ar,
            kernel,
            segment,
            constants,
            radicands,
        }
    }

    /// A scaled number as a plain one. In double-double arithmetic it lies in
    /// the domain, or the run restarts in MPFR arithmetic.
    fn plain(&self, value: &Scaled<A::Number>, what: &str) -> Result<A::Number> {
        let plain = self.ar.shifted(&value.value, value.exponent);
        if self.ar.bounded()
            && !self.ar.is_zero(&value.value)
            && !in_domain(self.ar.magnitude(&plain))
        {
            return Err(outside_double_double(what));
        }
        Ok(plain)
    }

    /// Principal square root of a complex number; `x + i 0` with `x < 0` has
    /// the root `+i sqrt(-x)`.
    fn complex_sqrt(&self, x: &A::Number, y: &A::Number) -> Result<(A::Number, A::Number)> {
        let ar = self.ar;
        if ar.is_zero(x) && ar.is_zero(y) {
            return Err(Error::Numerical("square-root branch point".into()));
        }
        if ar.is_zero(y) {
            return Ok(if ar.is_negative(x) {
                (ar.zero(), ar.sqrt(&ar.neg(x)))
            } else {
                (ar.sqrt(x), ar.zero())
            });
        }
        let two = ar.small(2);
        let modulus = ar.sqrt(&ar.add(&ar.mul(x, x), &ar.mul(y, y)));
        Ok(if ar.is_negative(x) {
            let v = ar.sqrt(&ar.div(&ar.sub(&modulus, x), &two));
            let v = if ar.is_negative(y) { ar.neg(&v) } else { v };
            (ar.div(y, &ar.mul(&two, &v)), v)
        } else {
            let u = ar.sqrt(&ar.div(&ar.add(&modulus, x), &two));
            let v = ar.div(y, &ar.mul(&two, &u));
            (u, v)
        })
    }

    /// The principal value of every root at a point with the number of
    /// half turns of its phase, or the complex principal value.
    fn principal_root(
        &self,
        index: usize,
        at: &Dyadic,
        factors: &[Scaled<A::Number>],
    ) -> Result<RootValue<A::Number>> {
        let ar = self.ar;
        let root = &self.segment.connection.roots[index];
        match &root.radicand {
            Radicand::Real {
                factors: powers, ..
            } => {
                let mut value = self.radicands[index].clone();
                for &(factor, power) in powers {
                    for _ in 0..power.unsigned_abs() {
                        value = if power > 0 {
                            ar.scaled_mul(&value, &factors[factor])
                        } else {
                            ar.scaled_div(&value, &factors[factor])
                        };
                    }
                }
                let imaginary = ar.is_negative(&value.value);
                if imaginary {
                    value.value = ar.neg(&value.value);
                }
                Ok(RootValue::Real {
                    imaginary,
                    modulus: ar.scaled_sqrt(&value),
                })
            }
            Radicand::Complex { denominator, .. } => {
                let (real, imaginary, _) = self.segment.radicands[index]
                    .as_ref()
                    .ok_or_else(|| Error::Numerical("missing complex radicand".into()))?;
                let part = |coefficients: &[Integer]| {
                    let exact = line_value(coefficients, at);
                    let degree = coefficients.len().saturating_sub(1);
                    let mut value = ar.scaled(&exact);
                    value.exponent -= (at.bits * degree) as i64;
                    value = ar.scaled_mul(&value, &self.radicands[index]);
                    for &(factor, power) in denominator {
                        for _ in 0..power {
                            value = ar.scaled_div(&value, &factors[factor]);
                        }
                    }
                    self.plain(&value, "the value of a registered radicand")
                };
                let (x, y) = (part(real)?, part(imaginary)?);
                let (real, imaginary) = self.complex_sqrt(&x, &y)?;
                Ok(RootValue::Complex { real, imaginary })
            }
        }
    }

    fn factor_values(&self, at: &Dyadic) -> Result<Vec<Scaled<A::Number>>> {
        self.segment
            .factors
            .iter()
            .map(|coefficients| {
                let exact = line_value(coefficients, at);
                if exact.is_zero() {
                    return Err(Error::Numerical(
                        "a chart point lies on a singular surface of the connection".into(),
                    ));
                }
                let mut value = self.ar.scaled(&exact);
                value.exponent -= (at.bits * (coefficients.len() - 1)) as i64;
                Ok(value)
            })
            .collect()
    }

    /// Initial sheets of the roots at the start of the segment.
    pub(super) fn initial_states(
        &self,
        germ: Option<&RootGerm>,
    ) -> Result<Vec<RootState<A::Number>>> {
        let at = Dyadic {
            numerator: Integer::zero(),
            bits: 0,
        };
        let factors = self.factor_values(&at)?;
        self.segment
            .connection
            .roots
            .iter()
            .enumerate()
            .map(|(index, root)| {
                let opposite = germ
                    .and_then(|germ| germ.sheets.get(&root.symbol))
                    .is_some_and(|sheet| *sheet == RootSheet::Opposite);
                Ok(match self.principal_root(index, &at, &factors)? {
                    RootValue::Real { .. } => RootState::Real { opposite },
                    RootValue::Complex { real, imaginary } if opposite => RootState::Complex {
                        real: self.ar.neg(&real),
                        imaginary: self.ar.neg(&imaginary),
                    },
                    RootValue::Complex { real, imaginary } => {
                        RootState::Complex { real, imaginary }
                    }
                })
            })
            .collect()
    }

    /// Sheets of the roots relative to the principal ones at a point.
    pub(super) fn sheets(
        &self,
        at: &Dyadic,
        states: &[RootState<A::Number>],
    ) -> Result<BTreeMap<Symbol, RootSheet>> {
        let ar = self.ar;
        let factors = self.factor_values(at)?;
        self.segment
            .connection
            .roots
            .iter()
            .zip(states)
            .enumerate()
            .map(|(index, (root, state))| {
                let sheet = match (state, self.principal_root(index, at, &factors)?) {
                    (RootState::Real { opposite: false }, _) => RootSheet::Principal,
                    (RootState::Real { opposite: true }, _) => RootSheet::Opposite,
                    (
                        RootState::Complex { real, imaginary },
                        RootValue::Complex {
                            real: x,
                            imaginary: y,
                        },
                    ) => {
                        let distance = |sign: bool| {
                            let difference = |a: &A::Number, b: &A::Number| {
                                ar.magnitude(&if sign { ar.sub(a, b) } else { ar.add(a, b) })
                            };
                            difference(real, &x).hypot(difference(imaginary, &y))
                        };
                        let scale = ar.magnitude(&x).hypot(ar.magnitude(&y));
                        if distance(true) * 4.0 < scale {
                            RootSheet::Principal
                        } else if distance(false) * 4.0 < scale {
                            RootSheet::Opposite
                        } else {
                            return Err(Error::Accuracy(
                                "transported root sheet is ambiguous".into(),
                            ));
                        }
                    }
                    (RootState::Complex { .. }, RootValue::Real { .. }) => {
                        return Err(Error::Numerical("root registry changed".into()));
                    }
                };
                Ok((root.symbol, sheet))
            })
            .collect()
    }

    /// Factors, roots and root products at an exact point of the segment.
    /// `states` selects the sheets: the sign of a real root, and for a complex
    /// one the value that its continuation predicts.
    pub(super) fn point(
        &self,
        at: &Dyadic,
        states: &[RootState<A::Number>],
    ) -> Result<Point<A::Number>> {
        let ar = self.ar;
        let connection = self.segment.connection;
        let factors = self.factor_values(at)?;
        let one = Scaled {
            value: ar.one(),
            exponent: 0,
        };
        let inverse_powers = factors
            .iter()
            .zip(&self.kernel.largest_powers)
            .map(|(value, &largest)| {
                let mut powers: Vec<Scaled<A::Number>> = Vec::with_capacity(largest as usize);
                for _ in 0..largest {
                    powers.push(ar.scaled_div(powers.last().unwrap_or(&one), value));
                }
                powers
            })
            .collect();
        let mut roots = Vec::with_capacity(states.len());
        for (index, state) in states.iter().enumerate() {
            let principal = self.principal_root(index, at, &factors)?;
            roots.push(match (principal, state) {
                (
                    RootValue::Real {
                        imaginary,
                        mut modulus,
                    },
                    RootState::Real { opposite },
                ) => {
                    if *opposite {
                        modulus.value = ar.neg(&modulus.value);
                    }
                    RootValue::Real { imaginary, modulus }
                }
                (
                    RootValue::Complex { real, imaginary },
                    RootState::Complex {
                        real: x,
                        imaginary: y,
                    },
                ) => {
                    let distance = |sign: bool| {
                        let difference = |a: &A::Number, b: &A::Number| {
                            ar.magnitude(&if sign { ar.sub(a, b) } else { ar.add(a, b) })
                        };
                        difference(&real, x).hypot(difference(&imaginary, y))
                    };
                    let (near, far) = (distance(true), distance(false));
                    if near * 4.0 < far {
                        RootValue::Complex { real, imaginary }
                    } else if far * 4.0 < near {
                        RootValue::Complex {
                            real: ar.neg(&real),
                            imaginary: ar.neg(&imaginary),
                        }
                    } else {
                        return Err(Error::Accuracy(
                            "continued square root does not select a sheet at this chart point"
                                .into(),
                        ));
                    }
                }
                _ => return Err(Error::Numerical("root registry changed".into())),
            });
        }
        let monomials = connection
            .monomials
            .iter()
            .map(|monomial| {
                let mut value = MonomialValue {
                    phase: 0,
                    modulus: one.clone(),
                    complex: None,
                };
                for &root in monomial {
                    match &roots[root] {
                        RootValue::Real { imaginary, modulus } => {
                            value.phase += u8::from(*imaginary);
                            value.modulus = ar.scaled_mul(&value.modulus, modulus);
                        }
                        RootValue::Complex { real, imaginary } => {
                            value.complex = Some(match value.complex {
                                None => (real.clone(), imaginary.clone()),
                                Some((x, y)) => complex_product(ar, (&x, &y), (real, imaginary)),
                            });
                        }
                    }
                }
                value.phase %= 4;
                value
            })
            .collect();
        Ok(Point {
            inverse_powers,
            roots,
            monomials,
        })
    }

    /// The constant of one term at a point: everything but its numerator, the
    /// phase and the complex roots.
    fn term_constant(&self, index: usize, point: &Point<A::Number>) -> Option<Scaled<A::Number>> {
        let ar = self.ar;
        let term = &self.segment.connection.terms[index];
        let mut value = ar.scaled_mul(
            self.constants[index].as_ref()?,
            &point.monomials[term.monomial].modulus,
        );
        for &(factor, power) in &term.denominator {
            value = ar.scaled_mul(&value, &point.inverse_powers[factor][power as usize - 1]);
        }
        Some(value)
    }

    /// Real and imaginary part of every position through `count` epsilon
    /// orders at an exact point, times `unit`, from the exact numerators there.
    pub(super) fn matrix_at(
        &self,
        at: &Dyadic,
        unit: &Scaled<A::Number>,
        count: usize,
        point: &Point<A::Number>,
    ) -> Result<Vec<(A::Number, A::Number)>> {
        let ar = self.ar;
        let connection = self.segment.connection;
        let mut result = Vec::with_capacity(connection.positions.len());
        for position in &connection.positions {
            let mut sums = (ar.zero(), ar.zero());
            if position.order < count {
                for index in position.terms.clone() {
                    let Some(constant) = self.term_constant(index, point) else {
                        continue;
                    };
                    let coefficients = &self.segment.numerators[index].coefficients;
                    let mut numerator = ar.scaled(&line_value(coefficients, at));
                    numerator.exponent -= (at.bits * (coefficients.len() - 1)) as i64;
                    if ar.is_zero(&numerator.value) {
                        continue;
                    }
                    let value = ar.scaled_mul(&ar.scaled_mul(&constant, &numerator), unit);
                    let value = self.plain(&value, "an entry of the connection")?;
                    let term = &connection.terms[index];
                    let monomial = &point.monomials[term.monomial];
                    let (x, y) = match &monomial.complex {
                        None => (value, ar.zero()),
                        Some((x, y)) => (ar.mul(&value, x), ar.mul(&value, y)),
                    };
                    let (x, y) = rotated(ar, monomial.phase + u8::from(term.imaginary), x, y);
                    sums = (ar.add(&sums.0, &x), ar.add(&sums.1, &y));
                }
            }
            result.push(sums);
        }
        Ok(result)
    }

    /// Norm of the inverse of a series with leading coefficient one.
    fn inverse_norm(&self, real: &[A::Number], imaginary: &[A::Number]) -> f64 {
        let rounded = |series: &[A::Number]| {
            series
                .iter()
                .map(|value| self.ar.to_f64(value))
                .collect::<Vec<_>>()
        };
        inverse_norm(&rounded(real), &rounded(imaginary))
    }

    /// The sum of the moduli of a list of numbers.
    fn size(&self, series: &[A::Number]) -> f64 {
        series
            .iter()
            .map(|value| self.ar.magnitude(value))
            .sum::<f64>()
    }

    /// `F / F(center)` of an exact polynomial in the chart variable.
    fn factor_series(&self, exact: &[Integer]) -> FactorSeries<A::Number> {
        let ar = self.ar;
        let exponent = ar.scale_of(&exact[0]);
        let leading = ar.integer(&exact[0], -exponent);
        let series = exact
            .iter()
            .enumerate()
            .map(|(power, coefficient)| {
                if power == 0 {
                    ar.one()
                } else {
                    ar.div(&ar.integer(coefficient, -exponent), &leading)
                }
            })
            .collect::<Vec<_>>();
        let size = self.size(&series);
        let inverse = self.inverse_norm(&series, &[]);
        FactorSeries {
            normalized: Tracked {
                // Two conversions and one division.
                error: ar.operation(3.0 * (size - 1.0).max(0.0)),
                series,
                size,
            },
            inverse,
        }
    }

    /// The square root with leading coefficient one of a series with leading
    /// coefficient one.
    fn square_root(&self, factor: &FactorSeries<A::Number>, order: usize) -> Tracked<A::Number> {
        let ar = self.ar;
        let source = &factor.normalized;
        let two = ar.small(2);
        let mut series = Vec::with_capacity(order);
        series.push(ar.one());
        for k in 1..order {
            let mut value = source.series.get(k).cloned().unwrap_or_else(|| ar.zero());
            for j in 1..k {
                value = ar.sub(&value, &ar.mul(&series[j], &series[k - j]));
            }
            series.push(ar.div(&value, &two));
        }
        let size = self.size(&series);
        let inverse = self.inverse_norm(&series, &[]);
        Tracked {
            // delta s = (delta g - rounding) / (2 s)
            error: 0.5 * inverse * (source.error + 2.0 * ar.rounding(size * size)),
            series,
            size,
        }
    }

    fn product(&self, a: &Tracked<A::Number>, b: &Tracked<A::Number>) -> Tracked<A::Number> {
        let series = self.ar.polynomial_product(&a.series, &b.series);
        Tracked {
            size: self.size(&series),
            error: product_error_bound(self.ar, a, b),
            series,
        }
    }

    /// Divide a tracked series `count` times by a factor.
    fn divided(
        &self,
        series: &mut Tracked<A::Number>,
        factor: &FactorSeries<A::Number>,
        count: u32,
    ) {
        if factor.normalized.series.len() <= 1 {
            return;
        }
        for _ in 0..count {
            let before = series.size;
            self.ar
                .divide(&mut series.series, &factor.normalized.series);
            series.size = self.size(&series.series);
            series.error = factor.inverse
                * (series.error
                    + factor.normalized.error * series.size
                    + self
                        .ar
                        .rounding(before + factor.normalized.size * series.size));
        }
    }

    /// Series of every complex root over its value at the center.
    fn complex_roots(
        &self,
        factors: &[Option<FactorSeries<A::Number>>],
        center: &Integer,
        unit: &Integer,
        bits: usize,
        order: usize,
    ) -> Result<Vec<Option<(Tracked<A::Number>, Tracked<A::Number>)>>> {
        let ar = self.ar;
        self.segment
            .connection
            .roots
            .iter()
            .zip(&self.segment.radicands)
            .map(|(root, line)| {
                let (Radicand::Complex { denominator, .. }, Some((real, imaginary, _))) =
                    (&root.radicand, line)
                else {
                    return Ok(None);
                };
                let degree = real.len().max(imaginary.len()) - 1;
                // Both parts over one power of two.
                let part = |coefficients: &[Integer]| {
                    let mut padded = coefficients.to_vec();
                    padded.resize(degree + 1, Integer::zero());
                    shifted(&padded, center, unit, bits)
                };
                let (x, y) = (part(real), part(imaginary));
                let exponent = ar.scale_of(&x[0]).max(ar.scale_of(&y[0]));
                let numbers = |exact: &[Integer]| {
                    exact
                        .iter()
                        .map(|c| ar.integer(c, -exponent))
                        .collect::<Vec<_>>()
                };
                let (x, y) = (numbers(&x), numbers(&y));
                let norm = ar.add(&ar.mul(&x[0], &x[0]), &ar.mul(&y[0], &y[0]));
                let mut a = Vec::with_capacity(order);
                let mut b = Vec::with_capacity(order);
                for k in 0..order {
                    let (u, v) = match (x.get(k), y.get(k)) {
                        (Some(u), Some(v)) => (u.clone(), v.clone()),
                        _ => (ar.zero(), ar.zero()),
                    };
                    // (u + i v) / (x0 + i y0)
                    let re = ar.add(&ar.mul(&u, &x[0]), &ar.mul(&v, &y[0]));
                    let im = ar.sub(&ar.mul(&v, &x[0]), &ar.mul(&u, &y[0]));
                    a.push(ar.div(&re, &norm));
                    b.push(ar.div(&im, &norm));
                }
                let tracked = |series: Vec<A::Number>| {
                    let size = self.size(&series);
                    Tracked {
                        series,
                        size,
                        error: 0.0,
                    }
                };
                let (mut a, mut b) = (tracked(a), tracked(b));
                let total = a.size + b.size;
                a.error = ar.operation(8.0 * total);
                b.error = a.error;
                for &(factor, power) in denominator {
                    let factor = factors[factor].as_ref().ok_or_else(|| {
                        Error::Numerical("missing factor of a complex radicand".into())
                    })?;
                    self.divided(&mut a, factor, power);
                    self.divided(&mut b, factor, power);
                }
                // The square root with leading coefficient one.
                let two = ar.small(2);
                let mut re = vec![ar.one()];
                let mut im = vec![ar.zero()];
                for k in 1..order {
                    let mut u = a.series[k].clone();
                    let mut v = b.series[k].clone();
                    for j in 1..k {
                        let (p, q) =
                            complex_product(ar, (&re[j], &im[j]), (&re[k - j], &im[k - j]));
                        u = ar.sub(&u, &p);
                        v = ar.sub(&v, &q);
                    }
                    re.push(ar.div(&u, &two));
                    im.push(ar.div(&v, &two));
                }
                let (mut re, mut im) = (tracked(re), tracked(im));
                let size = re.size + im.size;
                let inverse = self.inverse_norm(&re.series, &im.series);
                let error = 0.5 * inverse * (a.error + b.error + 4.0 * ar.rounding(size * size));
                re.error = error;
                im.error = error;
                Ok(Some((re, im)))
            })
            .collect()
    }

    /// The connection through `count` epsilon orders as series of `order`
    /// coefficients in `m`, with `l = center + unit m`.
    pub(super) fn chart_series(
        &self,
        center: &Dyadic,
        unit: &Dyadic,
        count: usize,
        order: usize,
        point: &Point<A::Number>,
        context: &RunContext,
    ) -> Result<ChartSeries<A::Number>> {
        let ar = self.ar;
        let connection = self.segment.connection;
        let bits = center.bits.max(unit.bits);
        let (center, unit) = (center.over(bits), unit.over(bits));
        let factors = self
            .segment
            .factors
            .iter()
            .zip(&self.kernel.used_factors)
            .map(|(coefficients, &used)| {
                used.then(|| self.factor_series(&shifted(coefficients, &center, &unit, bits)))
            })
            .collect::<Vec<_>>();
        let complex_roots = self.complex_roots(&factors, &center, &unit, bits, order)?;
        // Products of square roots of factors, each from a shorter product.
        let mut products: Vec<Tracked<A::Number>> =
            Vec::with_capacity(self.kernel.root_products.len());
        let mut square_roots = BTreeMap::<usize, Tracked<A::Number>>::new();
        for &(previous, factor) in &self.kernel.root_products {
            let root = match square_roots.get(&factor) {
                Some(root) => root,
                None => {
                    let series = factors[factor]
                        .as_ref()
                        .ok_or_else(|| Error::Numerical("missing factor of a radicand".into()))?;
                    square_roots
                        .entry(factor)
                        .or_insert_with(|| self.square_root(series, order))
                }
            };
            let product = match previous {
                None => root.clone(),
                Some(previous) => self.product(&products[previous], root),
            };
            products.push(product);
        }
        let monomials = self
            .kernel
            .monomials
            .iter()
            .map(|monomial| {
                let mut complex: Option<(Tracked<A::Number>, Tracked<A::Number>)> = None;
                for &root in &monomial.complex {
                    let (x, y) = complex_roots[root]
                        .as_ref()
                        .ok_or_else(|| Error::Numerical("missing complex root".into()))?;
                    complex = Some(match complex {
                        None => (x.clone(), y.clone()),
                        Some((a, b)) => {
                            let combine =
                                |p: Tracked<A::Number>, q: Tracked<A::Number>, subtract: bool| {
                                    let series = p
                                        .series
                                        .iter()
                                        .zip(&q.series)
                                        .map(
                                            |(x, y)| {
                                                if subtract { ar.sub(x, y) } else { ar.add(x, y) }
                                            },
                                        )
                                        .collect::<Vec<_>>();
                                    Tracked {
                                        error: p.error + q.error + ar.operation(p.size + q.size),
                                        size: self.size(&series),
                                        series,
                                    }
                                };
                            (
                                combine(self.product(&a, x), self.product(&b, y), true),
                                combine(self.product(&a, y), self.product(&b, x), false),
                            )
                        }
                    });
                }
                Ok(match (complex, monomial.product) {
                    (None, None) => MonomialSeries::One,
                    (None, Some(product)) => MonomialSeries::Real(product),
                    (Some((x, y)), product) => {
                        let (x, y) = match product {
                            None => (x, y),
                            Some(product) => (
                                self.product(&x, &products[product]),
                                self.product(&y, &products[product]),
                            ),
                        };
                        MonomialSeries::Complex {
                            size: x.size + y.size,
                            error: x.error + y.error,
                            real: x.series,
                            imaginary: y.series,
                        }
                    }
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let scaled_unit = {
            let mut value = ar.scaled(&unit);
            value.exponent -= bits as i64;
            value
        };
        let mut couplings = Vec::new();
        let mut matrix = Vec::new();
        let mut errors = Vec::new();
        let mut dropped = Vec::new();
        let mut rows = Vec::with_capacity(connection.dimension);
        let mut positions = connection.positions.iter().enumerate().peekable();
        for row in 0..connection.dimension {
            context.cancellation.check()?;
            let start = couplings.len();
            while let Some((position_index, position)) =
                positions.next_if(|(_, position)| position.row == row)
            {
                if position.order >= count {
                    continue;
                }
                // Real and imaginary part of the entry.
                let mut sums: [Option<Vec<A::Number>>; 2] = [None, None];
                let mut sum_errors = [0.0_f64; 2];
                let mut sum_dropped = [0.0_f64; 2];
                for index in position.terms.clone() {
                    let Some(constant) = self.term_constant(index, point) else {
                        continue;
                    };
                    let term = &connection.terms[index];
                    let exact = shifted(
                        &self.segment.numerators[index].coefficients,
                        &center,
                        &unit,
                        bits,
                    );
                    let exponent = exact.iter().map(|c| ar.scale_of(c)).max().unwrap_or(0);
                    let mut constant = ar.scaled_mul(&constant, &scaled_unit);
                    constant.exponent += exponent - (bits * (exact.len() - 1)) as i64;
                    let constant = self.plain(&constant, "a constant of the connection")?;
                    let numerator = {
                        let series = exact
                            .iter()
                            .map(|c| ar.integer(c, -exponent))
                            .collect::<Vec<_>>();
                        let size = self.size(&series);
                        Tracked {
                            error: ar.operation(size),
                            series,
                            size,
                        }
                    };
                    let phase = point.monomials[term.monomial].phase + u8::from(term.imaginary);
                    // What the truncation of the numerator drops, through the
                    // factors that multiply it.
                    let beyond = numerator
                        .series
                        .iter()
                        .skip(order)
                        .map(|value| ar.magnitude(value))
                        .sum::<f64>();
                    let factor_norm = if beyond > 0.0 {
                        self.kernel.term_powers[index]
                            .iter()
                            .filter_map(|&(factor, power)| Some((factors[factor].as_ref()?, power)))
                            .map(|(factor, power)| {
                                let norm = if power > 0 {
                                    factor.inverse
                                } else {
                                    factor.normalized.size
                                };
                                norm.powi(power.abs())
                            })
                            .product::<f64>()
                    } else {
                        1.0
                    };
                    // `weight` is the modulus of the whole constant, of which
                    // `factor` is the real or imaginary part.
                    let mut contribution = |part: usize,
                                            negative: bool,
                                            series: &Tracked<A::Number>,
                                            factor: &A::Number,
                                            weight: f64,
                                            monomial: f64|
                     -> Result<()> {
                        // The constant's own roundings: conversions, powers
                        // and products of the factors and roots.
                        let size = mul_up(weight, series.size);
                        if ar.bounded()
                            && series.size > 0.0
                            && !(in_domain(weight) && in_domain(size))
                        {
                            return Err(outside_double_double("an entry of the connection"));
                        }
                        sum_errors[part] += mul_up(weight, series.error)
                            + ar.operation(self.kernel.operations[index] * size);
                        if beyond > 0.0 {
                            sum_dropped[part] +=
                                mul_up(weight, mul_up(beyond, factor_norm) * monomial);
                        }
                        let sum = sums[part].get_or_insert_with(|| vec![ar.zero(); order]);
                        for (total, value) in sum.iter_mut().zip(&series.series) {
                            let value = ar.mul(factor, value);
                            *total = if negative {
                                ar.sub(total, &value)
                            } else {
                                ar.add(total, &value)
                            };
                        }
                        Ok(())
                    };
                    let reduce = |mut series: Tracked<A::Number>| {
                        for &(factor, power) in &self.kernel.term_powers[index] {
                            let Some(factor) = &factors[factor] else {
                                continue;
                            };
                            if power > 0 {
                                self.divided(&mut series, factor, power as u32);
                            } else {
                                for _ in 0..power.unsigned_abs() {
                                    series = self.product(&factor.normalized, &series);
                                }
                            }
                        }
                        series
                    };
                    let padded = |tracked: &Tracked<A::Number>| {
                        let mut series = tracked.series.clone();
                        let complete = series.len() <= order;
                        series.resize(order, ar.zero());
                        Tracked {
                            size: if complete {
                                tracked.size
                            } else {
                                self.size(&series)
                            },
                            series,
                            error: tracked.error,
                        }
                    };
                    match &monomials[term.monomial] {
                        MonomialSeries::One => {
                            let series = reduce(padded(&numerator));
                            contribution(
                                usize::from(phase % 2),
                                phase % 4 >= 2,
                                &series,
                                &constant,
                                ar.magnitude(&constant),
                                1.0,
                            )?;
                        }
                        MonomialSeries::Real(product) => {
                            let series = reduce(self.product(&numerator, &products[*product]));
                            contribution(
                                usize::from(phase % 2),
                                phase % 4 >= 2,
                                &series,
                                &constant,
                                ar.magnitude(&constant),
                                products[*product].size,
                            )?;
                        }
                        MonomialSeries::Complex {
                            real,
                            imaginary,
                            size,
                            error,
                        } => {
                            let (x, y) = point.monomials[term.monomial]
                                .complex
                                .as_ref()
                                .ok_or_else(|| Error::Numerical("missing complex root".into()))?;
                            let part = |series: &[A::Number]| Tracked {
                                series: series.to_vec(),
                                size: *size,
                                error: *error,
                            };
                            let re = reduce(self.product(&numerator, &part(real)));
                            let im = reduce(self.product(&numerator, &part(imaginary)));
                            let (cx, cy) = (ar.mul(&constant, x), ar.mul(&constant, y));
                            let weight = ar.magnitude(&cx).hypot(ar.magnitude(&cy));
                            // i^phase (cx + i cy) (re + i im)
                            let quarter = phase % 4;
                            for (factor, series, turns) in [
                                (&cx, &re, 0_u8),
                                (&cy, &re, 1),
                                (&cx, &im, 1),
                                (&cy, &im, 2),
                            ] {
                                if ar.is_zero(factor) {
                                    continue;
                                }
                                let turns = (quarter + turns) % 4;
                                contribution(
                                    usize::from(turns % 2),
                                    turns >= 2,
                                    series,
                                    factor,
                                    weight,
                                    *size,
                                )?;
                            }
                        }
                    }
                }
                for (part, (sum, (error, beyond))) in sums
                    .into_iter()
                    .zip(sum_errors.into_iter().zip(sum_dropped))
                    .enumerate()
                {
                    let Some(sum) = sum else {
                        continue;
                    };
                    couplings.push(Coupling {
                        order: position.order,
                        column: position.column,
                        imaginary: part == 1,
                        position: position_index,
                    });
                    errors.push(error);
                    dropped.push(beyond);
                    matrix.extend(sum);
                }
            }
            rows.push(start..couplings.len());
        }
        Ok(ChartSeries {
            couplings,
            rows,
            matrix,
            errors,
            dropped,
            complex_roots: complex_roots
                .into_iter()
                .map(|root| root.map(|(x, y)| (x.series, y.series)))
                .collect(),
        })
    }

    /// Predicted values of the roots at the chart variable `m`, from their
    /// values at the center and their series.
    pub(super) fn predicted(
        &self,
        chart: &ChartSeries<A::Number>,
        center: &Point<A::Number>,
        states: &[RootState<A::Number>],
        m: &A::Number,
    ) -> Vec<RootState<A::Number>> {
        let ar = self.ar;
        center
            .roots
            .iter()
            .zip(&chart.complex_roots)
            .zip(states)
            .map(|((value, series), state)| match (value, series) {
                (RootValue::Complex { real, imaginary }, Some((re, im))) => {
                    let sum = |series: &[A::Number]| {
                        series
                            .iter()
                            .rev()
                            .fold(ar.zero(), |sum, c| ar.add(&ar.mul(&sum, m), c))
                    };
                    let (x, y) = complex_product(ar, (real, imaginary), (&sum(re), &sum(im)));
                    RootState::Complex {
                        real: x,
                        imaginary: y,
                    }
                }
                _ => state.clone(),
            })
            .collect()
    }
}

fn complex_product<A: RealArithmetic>(
    ar: A,
    (a, b): (&A::Number, &A::Number),
    (c, d): (&A::Number, &A::Number),
) -> (A::Number, A::Number) {
    (
        ar.sub(&ar.mul(a, c), &ar.mul(b, d)),
        ar.add(&ar.mul(a, d), &ar.mul(b, c)),
    )
}

/// `i^phase (x + i y)`.
fn rotated<A: RealArithmetic>(
    ar: A,
    phase: u8,
    x: A::Number,
    y: A::Number,
) -> (A::Number, A::Number) {
    match phase % 4 {
        0 => (x, y),
        1 => (ar.neg(&y), x),
        2 => (ar.neg(&x), ar.neg(&y)),
        _ => (y, ar.neg(&x)),
    }
}

/// Bound of the error of a product of two tracked series.
fn product_error_bound<A: RealArithmetic>(
    ar: A,
    a: &Tracked<A::Number>,
    b: &Tracked<A::Number>,
) -> f64 {
    a.error * (b.size + b.error) + a.size * b.error + ar.rounding(a.size * b.size)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn norms_of_inverses_cover_their_closed_forms() {
        // 1 / (1 - x / 4)^n and 1 / (1 - i x / 4)^n: (4/3)^n.
        for n in [1_i32, 2, 5, 12] {
            let mut power = vec![(1.0, 0.0)];
            let mut turned = vec![(1.0, 0.0)];
            for _ in 0..n {
                let multiply = |p: &[(f64, f64)], z: (f64, f64)| {
                    let mut next = p.to_vec();
                    next.push((0.0, 0.0));
                    for (k, x) in p.iter().enumerate() {
                        next[k + 1].0 += x.0 * z.0 - x.1 * z.1;
                        next[k + 1].1 += x.0 * z.1 + x.1 * z.0;
                    }
                    next
                };
                power = multiply(&power, (-0.25, 0.0));
                turned = multiply(&turned, (0.0, -0.25));
            }
            let exact = (4.0_f64 / 3.0).powi(n);
            let parts = |p: &[(f64, f64)]| {
                (
                    p.iter().map(|x| x.0).collect::<Vec<_>>(),
                    p.iter().map(|x| x.1).collect::<Vec<_>>(),
                )
            };
            let (real, _) = parts(&power);
            for norm in [inverse_norm(&real, &[]), {
                let (real, imaginary) = parts(&turned);
                inverse_norm(&real, &imaginary)
            }] {
                assert!(
                    norm >= exact * (1.0 - 1e-12) && norm < 1.03 * exact,
                    "{n} {norm} {exact}"
                );
            }
        }
        // A pole inside the unit disk has no norm.
        assert!(inverse_norm(&[1.0, -2.0], &[]).is_infinite());
        assert!(inverse_norm(&[1.0, f64::NAN], &[]).is_nan());
        assert_eq!(inverse_norm(&[1.0], &[]), 1.01);
    }

    #[test]
    fn values_of_line_polynomials_are_exact() {
        // 3 - 5 x + 7 x^2 at 11 / 2^4
        let polynomial = [3_i64, -5, 7].map(Integer::from);
        let at = Dyadic::new(&Rational::from((11, 16))).unwrap();
        assert_eq!((at.numerator.clone(), at.bits), (Integer::from(11), 4));
        assert_eq!(
            line_value(&polynomial, &at),
            Integer::from(3 * 256 - 5 * 11 * 16 + 7 * 121)
        );
        assert!(line_value(&[], &at).is_zero());
        assert!(Dyadic::new(&Rational::from((1, 3))).is_err());
    }
}
