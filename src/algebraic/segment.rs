//! Exact restriction of an [`ExactConnection`] to a straight segment.
//!
//! On `x(l) = x0 + l d` with rational `x0` and `d`, every variable is
//! `x_v = (a_v + b_v l) / q` with integers `a_v`, `b_v` and one common positive
//! denominator `q`. A polynomial of total degree `D` is then `q^-D` times a
//! polynomial in `l` with integer coefficients, which is formed without any
//! rational arithmetic or greatest common divisor: the integer polynomials of
//! all monomials are tabulated once per segment, and each numerator or factor is
//! an integer combination of them.
//!
//! A complex segment, between points with Gaussian rational coordinates, has
//! `x_v = (a_v + b_v l) / q` with Gaussian integers `a_v`, `b_v`, and every
//! polynomial is `q^-D (P(l) + i Q(l))` with integer polynomials `P`, `Q`. The
//! chart code works with real factors: a factor that is complex on the segment
//! is replaced by `|q^d F|^2 = P^2 + Q^2`, which has the zeros of `F` and their
//! complex conjugates (at the same distances from the real parameter axis), and
//! the conjugate `P - i Q` of every power in a denominator moves into the
//! numerator of its term, which becomes complex. Every root is then followed by
//! its value, as the roots of complex radicands are on a real segment (see
//! [`ComplexSegment`]).
use super::connection::{ExactConnection, Polynomial, Radicand};
use crate::{Error, Result, RunContext};
use std::collections::BTreeMap;
use symbolica::coefficient::Coefficient;
use symbolica::prelude::*;

/// The exact real rational coordinates of a point, in the order of the
/// system's variables.
pub(crate) fn real_coordinates(
    variables: &[Symbol],
    point: &BTreeMap<Symbol, Atom>,
) -> Result<Vec<Rational>> {
    if point.len() != variables.len() {
        return Err(Error::InvalidInput(
            "a path point must specify exactly the physical variables".into(),
        ));
    }
    variables
        .iter()
        .map(|variable| {
            let value = point.get(variable).ok_or_else(|| {
                Error::InvalidInput(
                    "a path point must specify exactly the physical variables".into(),
                )
            })?;
            let number = |value: &Atom| match value.as_view() {
                AtomView::Num(n) => match n.get_coeff_view().to_owned() {
                    Coefficient::Complex(c) if c.im.is_zero() => Some(c.re),
                    _ => None,
                },
                _ => None,
            };
            number(value)
                .or_else(|| number(&value.together().cancel()))
                .ok_or_else(|| {
                    Error::Unsupported(
                        "exact restriction to a segment requires real rational coordinates".into(),
                    )
                })
        })
        .collect()
}

/// A Gaussian rational `(real part, imaginary part)`.
pub(crate) type GaussianRational = (Rational, Rational);

/// The exact Gaussian rational coordinates of a point, in the order of the
/// system's variables.
pub(crate) fn gaussian_coordinates(
    variables: &[Symbol],
    point: &BTreeMap<Symbol, Atom>,
) -> Result<Vec<GaussianRational>> {
    if point.len() != variables.len() {
        return Err(Error::InvalidInput(
            "a path point must specify exactly the physical variables".into(),
        ));
    }
    variables
        .iter()
        .map(|variable| {
            let value = point.get(variable).ok_or_else(|| {
                Error::InvalidInput(
                    "a path point must specify exactly the physical variables".into(),
                )
            })?;
            let number = |value: &Atom| match value.as_view() {
                AtomView::Num(n) => match n.get_coeff_view().to_owned() {
                    Coefficient::Complex(c) => Some((c.re, c.im)),
                    _ => None,
                },
                _ => None,
            };
            number(value)
                .or_else(|| number(&value.together().cancel()))
                .ok_or_else(|| {
                    Error::Unsupported(
                        "exact restriction to a segment requires Gaussian rational coordinates"
                            .into(),
                    )
                })
        })
        .collect()
}

/// The numerator of one term of a matrix entry on a segment.
#[derive(Clone, Debug, Default)]
pub(crate) struct LineNumerator {
    /// Integer coefficients of the powers of the segment parameter; empty for
    /// a term that vanishes identically on the segment.
    pub(crate) coefficients: Vec<Integer>,
    /// The imaginary part of the numerator on a complex segment; empty
    /// otherwise.
    pub(crate) imaginary: Vec<Integer>,
    /// The exponents of the bases [`Segment::scales`] whose product multiplies
    /// the term (see [`Segment`]); empty for a vanishing term.
    pub(crate) power: Vec<i64>,
}

/// Real and imaginary part of a polynomial along a segment, and its degree there.
type LineRadicand = (Vec<Integer>, Vec<Integer>, usize);

/// Real and imaginary part of a polynomial in the segment parameter.
pub(crate) type GaussianLine = (Vec<Integer>, Vec<Integer>);

/// The radicand of a root on a complex segment:
/// `constant * prod_v q_v^(exponent_v) * (real + i imaginary)(l) / prod factors_a(l)^power`,
/// with the restricted factors of [`Segment::factors`] and the bases [`Segment::scales`].
#[derive(Clone, Debug)]
pub(crate) struct LineRoot {
    pub(crate) real: Vec<Integer>,
    pub(crate) imaginary: Vec<Integer>,
    pub(crate) denominator: Vec<(usize, u32)>,
    pub(crate) exponent: Vec<i64>,
}

/// What a complex segment adds to the restriction.
///
/// [`Segment::factors`] holds `q^d F(x(l))` of every factor that is real on the
/// segment and `|q^d F(x(l))|^2` of every factor that is not; the numerators of
/// the terms include the conjugates of the latter's powers in their
/// denominators. Every root is followed by its value.
#[derive(Debug)]
pub(crate) struct ComplexSegment {
    /// Every registered root, in the order of the connection.
    pub(crate) roots: Vec<LineRoot>,
}

/// An [`ExactConnection`] restricted to a segment.
///
/// The `dl` component of one term is
///
/// ```text
/// i^imaginary * constant * monomial * prod_v q_v^(power_v) * numerator(l)
///     / prod_a factors_a(l)^(n_a)
/// ```
///
/// A real segment ([`Self::new`]) has one base, the common denominator `q` of
/// all coordinates, and every polynomial is homogenized by its total degree. A
/// complex segment ([`Self::new_gaussian`]) has one base per variable, the
/// denominator `q_v` of that variable's start and direction, and a polynomial
/// `p` is scaled by `prod_v q_v^(deg_v p)` with its degrees in every variable:
/// a coordinate that does not move, with a large denominator, then enters
/// every polynomial only to its own degree.
#[derive(Debug)]
pub(crate) struct Segment<'a> {
    pub(crate) connection: &'a ExactConnection,
    /// The bases of the scale exponents: `[q]` on a real segment, `q_v` of
    /// every variable on a complex one.
    pub(crate) scales: Vec<Integer>,
    /// The scaled restriction of every factor (see above); one for a factor of
    /// other epsilon orders.
    pub(crate) factors: Vec<Vec<Integer>>,
    /// Of every term, in the order of the connection; empty for a term whose
    /// epsilon order is not needed.
    pub(crate) numerators: Vec<LineNumerator>,
    /// Real and imaginary parts of every singular polynomial of these epsilon
    /// orders, up to one positive constant.
    pub(crate) singular: Vec<(Vec<Integer>, Vec<Integer>)>,
    /// Real and imaginary parts of the numerator `q^degree (A + i B)` of every
    /// complex radicand with its degree, in the order of the roots; `None` on a
    /// complex segment, whose roots are in [`Self::complex`].
    pub(crate) radicands: Vec<Option<LineRadicand>>,
    /// The data of a complex segment; `None` for a real one.
    pub(crate) complex: Option<ComplexSegment>,
}

/// Integer polynomials in the segment parameter of every needed monomial.
struct Lines {
    scale: Integer,
    monomials: Vec<Vec<Integer>>,
}

pub(crate) fn trimmed(mut coefficients: Vec<Integer>) -> Vec<Integer> {
    while coefficients.last().is_some_and(Integer::is_zero) {
        coefficients.pop();
    }
    coefficients
}

/// Product of two integer polynomials.
pub(crate) fn product(a: &[Integer], b: &[Integer]) -> Vec<Integer> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut result = vec![Integer::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            Z.add_mul_assign(&mut result[i + j], x, y);
        }
    }
    result
}

/// The coefficients in `m` of `2^(bits degree) p((center + unit m) / 2^bits)`
/// for integers `center` and `unit`: an exact Taylor shift by repeated
/// synthetic division.
pub(crate) fn shifted(
    coefficients: &[Integer],
    center: &Integer,
    unit: &Integer,
    bits: usize,
) -> Vec<Integer> {
    let Some(degree) = coefficients.len().checked_sub(1) else {
        return Vec::new();
    };
    let mut result = coefficients
        .iter()
        .enumerate()
        .map(|(power, coefficient)| coefficient << (bits * (degree - power)))
        .collect::<Vec<_>>();
    if !center.is_zero() {
        for lowest in 0..degree {
            for power in (lowest..degree).rev() {
                let (head, tail) = result.split_at_mut(power + 1);
                Z.add_mul_assign(&mut head[power], &tail[0], center);
            }
        }
    }
    if !unit.is_one() {
        let mut power = Integer::one();
        for coefficient in result.iter_mut().skip(1) {
            power = &power * unit;
            *coefficient = &*coefficient * &power;
        }
    }
    result
}

impl Lines {
    fn new(
        connection: &ExactConnection,
        start: &[Integer],
        direction: &[Integer],
        scale: &Integer,
        needed: &[bool],
    ) -> Self {
        let mut monomials = vec![Vec::new(); needed.len()];
        monomials[0] = vec![Integer::one()];
        for (index, &(parent, variable)) in connection.table.products.iter().enumerate() {
            let index = index + 1;
            if !needed[index] {
                continue;
            }
            let (a, b) = (&start[variable as usize], &direction[variable as usize]);
            let parent = &monomials[parent as usize];
            let mut line = Vec::with_capacity(parent.len() + 1);
            for coefficient in parent {
                line.push(coefficient * a);
            }
            if !b.is_zero() {
                line.push(Integer::zero());
                for (target, coefficient) in line[1..].iter_mut().zip(parent) {
                    Z.add_mul_assign(target, coefficient, b);
                }
            }
            monomials[index] = line;
        }
        Self {
            scale: scale.clone(),
            monomials,
        }
    }

    /// `q^degree p(x(l))`.
    fn line(&self, connection: &ExactConnection, polynomial: &Polynomial) -> Vec<Integer> {
        let mut result: Vec<Integer> = Vec::new();
        let mut degree = 0;
        let raise = |result: &mut Vec<Integer>, count: usize| {
            if count > 0 && !self.scale.is_one() && !result.is_empty() {
                let factor = self.scale.pow(count as u64);
                for coefficient in result {
                    *coefficient = &*coefficient * &factor;
                }
            }
        };
        for (index, coefficient) in &polynomial.terms {
            let term_degree = usize::from(connection.table.degrees[*index as usize]);
            raise(&mut result, term_degree - degree);
            degree = term_degree;
            let line = &self.monomials[*index as usize];
            if result.len() < line.len() {
                result.resize(line.len(), Integer::zero());
            }
            for (target, value) in result.iter_mut().zip(line) {
                Z.add_mul_assign(target, value, coefficient);
            }
        }
        trimmed(result)
    }
}

/// The integer `n` of a rational `n / d` times `scale / d`.
fn scaled(value: &Rational, scale: &Integer) -> Integer {
    value.numerator_ref() * &(scale / value.denominator_ref())
}

impl Segment<'_> {
    /// `prod_v q_v^(exponents_v)` over the bases [`Self::scales`], as the
    /// integers `(numerator, denominator)` of the positive and the negative
    /// exponents. Missing exponents are zero.
    pub(crate) fn scale_parts(&self, exponents: &[i64]) -> (Integer, Integer) {
        let mut numerator = Integer::one();
        let mut denominator = Integer::one();
        for (base, &exponent) in self.scales.iter().zip(exponents) {
            if exponent == 0 || base.is_one() {
                continue;
            }
            let power = base.pow(exponent.unsigned_abs());
            if exponent > 0 {
                numerator = &numerator * &power;
            } else {
                denominator = &denominator * &power;
            }
        }
        (numerator, denominator)
    }

    /// `prod_v q_v^(exponents_v)` as an exact rational.
    pub(crate) fn scale_rational(&self, exponents: &[i64]) -> Rational {
        let (numerator, denominator) = self.scale_parts(exponents);
        &Rational::from(numerator) / &Rational::from(denominator)
    }
}

impl<'a> Segment<'a> {
    /// Restrict `connection` through `orders` epsilon orders to the segment
    /// from `start` to `end`. The segment must not lie on a singular surface.
    pub(crate) fn new(
        connection: &'a ExactConnection,
        start: &[Rational],
        end: &[Rational],
        orders: usize,
        context: &RunContext,
    ) -> Result<Self> {
        context.cancellation.check()?;
        if start.len() != connection.variables.len() || end.len() != connection.variables.len() {
            return Err(Error::InvalidInput(
                "segment end points must give exactly the system variables".into(),
            ));
        }
        if orders > connection.orders {
            return Err(Error::InvalidInput(
                "exact connection holds fewer epsilon orders than requested".into(),
            ));
        }
        let direction = start
            .iter()
            .zip(end)
            .map(|(a, b)| b - a)
            .collect::<Vec<_>>();
        let scale = start
            .iter()
            .chain(&direction)
            .fold(Integer::one(), |lcm, value| {
                lcm.lcm(value.denominator_ref())
            });
        let start = start.iter().map(|x| scaled(x, &scale)).collect::<Vec<_>>();
        let direction = direction
            .iter()
            .map(|x| scaled(x, &scale))
            .collect::<Vec<_>>();
        // The terms of the needed epsilon orders, and the monomials of their
        // numerators along the moving variables.
        let mut wanted = vec![false; connection.terms.len()];
        for position in &connection.positions {
            if position.order < orders {
                wanted[position.terms.clone()].fill(true);
            }
        }
        let mut numerator_needed = vec![false; connection.numerators.len()];
        for (term, &wanted) in connection.terms.iter().zip(&wanted) {
            for part in &term.parts {
                if wanted && !direction[part.variable].is_zero() {
                    numerator_needed[part.numerator] = true;
                }
            }
        }
        let mut needed = vec![false; connection.table.degrees.len()];
        let complex = || {
            connection
                .roots
                .iter()
                .filter_map(|root| match &root.radicand {
                    super::connection::Radicand::Real { .. } => None,
                    super::connection::Radicand::Complex {
                        real, imaginary, ..
                    } => Some((real, imaginary)),
                })
        };
        // The factors and singular polynomials of other epsilon orders do not
        // belong to this restriction, so that it does not depend on how many the
        // connection holds.
        let factor_needed = connection
            .factor_orders
            .iter()
            .map(|&first| first < orders)
            .collect::<Vec<_>>();
        let singular_polynomials = || {
            connection
                .singular
                .iter()
                .filter(|polynomial| polynomial.order < orders)
        };
        for (index, _) in connection
            .numerators
            .iter()
            .zip(&numerator_needed)
            .chain(connection.factors.iter().zip(&factor_needed))
            .filter(|(_, needed)| **needed)
            .map(|(polynomial, _)| polynomial)
            .chain(
                singular_polynomials()
                    .flat_map(|polynomial| [&polynomial.real, &polynomial.imaginary]),
            )
            .chain(complex().flat_map(|(real, imaginary)| [real, imaginary]))
            .flat_map(|polynomial| &polynomial.terms)
        {
            needed[*index as usize] = true;
        }
        for index in (1..needed.len()).rev() {
            if needed[index] {
                needed[connection.table.products[index - 1].0 as usize] = true;
            }
        }
        let lines = Lines::new(connection, &start, &direction, &scale, &needed);
        context.cancellation.check()?;
        let factors = connection
            .factors
            .iter()
            .zip(&factor_needed)
            .map(|(polynomial, &needed)| {
                if needed {
                    lines.line(connection, polynomial)
                } else {
                    vec![Integer::one()]
                }
            })
            .collect::<Vec<_>>();
        if factors.iter().any(Vec::is_empty) {
            return Err(Error::InvalidInput(
                "straight path lies identically on a singular surface of the connection".into(),
            ));
        }
        let pair = |real: &Polynomial, imaginary: &Polynomial| {
            let degree = real.degree.max(imaginary.degree);
            let [real, imaginary] = [real, imaginary].map(|polynomial| {
                let mut line = lines.line(connection, polynomial);
                let factor = scale.pow((degree - polynomial.degree) as u64);
                for coefficient in &mut line {
                    *coefficient = &*coefficient * &factor;
                }
                line
            });
            (real, imaginary, degree)
        };
        let singular = singular_polynomials()
            .map(|polynomial| {
                let (real, imaginary, _) = pair(&polynomial.real, &polynomial.imaginary);
                if real.is_empty() && imaginary.is_empty() {
                    return Err(Error::InvalidInput(
                        "straight path lies identically on a singular surface of the connection"
                            .into(),
                    ));
                }
                Ok((real, imaginary))
            })
            .collect::<Result<Vec<_>>>()?;
        let radicands = connection
            .roots
            .iter()
            .map(|root| match &root.radicand {
                super::connection::Radicand::Real { .. } => None,
                super::connection::Radicand::Complex {
                    real, imaginary, ..
                } => Some(pair(real, imaginary)),
            })
            .collect();
        let mut numerator_lines = Vec::with_capacity(connection.numerators.len());
        for (index, (polynomial, &needed)) in connection
            .numerators
            .iter()
            .zip(&numerator_needed)
            .enumerate()
        {
            if index % 64 == 0 {
                context.cancellation.check()?;
            }
            numerator_lines.push(if needed {
                lines.line(connection, polynomial)
            } else {
                Vec::new()
            });
        }
        let mut numerators = Vec::with_capacity(connection.terms.len());
        for (index, (term, &wanted)) in connection.terms.iter().zip(&wanted).enumerate() {
            if index % 64 == 0 {
                context.cancellation.check()?;
            }
            if !wanted {
                numerators.push(LineNumerator::default());
                continue;
            }
            let active = || {
                term.parts
                    .iter()
                    .filter(|part| !direction[part.variable].is_zero())
            };
            let degree = active().map(|part| part.degree).max().unwrap_or(0);
            let mut total = Vec::<Integer>::new();
            for part in active() {
                let mut line = numerator_lines[part.numerator].clone();
                if line.is_empty() {
                    continue;
                }
                for &(factor, power) in &part.complement {
                    for _ in 0..power {
                        line = product(&line, &factors[factor]);
                    }
                }
                let mut multiplier = &part.multiplier * &direction[part.variable];
                if degree > part.degree {
                    multiplier = &multiplier * &scale.pow((degree - part.degree) as u64);
                }
                if total.len() < line.len() {
                    total.resize(line.len(), Integer::zero());
                }
                for (target, coefficient) in total.iter_mut().zip(&line) {
                    Z.add_mul_assign(target, coefficient, &multiplier);
                }
            }
            let denominator_degree = term
                .denominator
                .iter()
                .map(|&(factor, power)| connection.factors[factor].degree * power as usize)
                .sum::<usize>();
            numerators.push(LineNumerator {
                coefficients: trimmed(total),
                imaginary: Vec::new(),
                power: vec![denominator_degree as i64 - degree as i64 - 1],
            });
        }
        Ok(Self {
            connection,
            scales: vec![scale],
            factors,
            numerators,
            singular,
            radicands,
            complex: None,
        })
    }
}

/// `target += multiplier * source`, extending `target` as needed.
fn add_scaled(target: &mut Vec<Integer>, source: &[Integer], multiplier: &Integer) {
    if multiplier.is_zero() || source.is_empty() {
        return;
    }
    if target.len() < source.len() {
        target.resize(source.len(), Integer::zero());
    }
    for (target, value) in target.iter_mut().zip(source) {
        Z.add_mul_assign(target, value, multiplier);
    }
}

/// The negated polynomial.
fn negated(a: &[Integer]) -> Vec<Integer> {
    a.iter().map(|c| -c).collect()
}

/// Product of two polynomials with Gaussian integer coefficients.
pub(crate) fn gaussian_product(a: &GaussianLine, b: &GaussianLine) -> GaussianLine {
    let mut real = product(&a.0, &b.0);
    add_scaled(&mut real, &product(&a.1, &b.1), &Integer::from(-1));
    let mut imaginary = product(&a.0, &b.1);
    add_scaled(&mut imaginary, &product(&a.1, &b.0), &Integer::one());
    (trimmed(real), trimmed(imaginary))
}

/// A polynomial times the Gaussian integer `re + i im`.
fn gaussian_scaled(a: &GaussianLine, (re, im): (&Integer, &Integer)) -> GaussianLine {
    let mut real = Vec::new();
    add_scaled(&mut real, &a.0, re);
    add_scaled(&mut real, &a.1, &-im);
    let mut imaginary = Vec::new();
    add_scaled(&mut imaginary, &a.0, im);
    add_scaled(&mut imaginary, &a.1, re);
    (trimmed(real), trimmed(imaginary))
}

/// Gaussian integer polynomials in the segment parameter of every needed
/// monomial of a complex segment, with one denominator per variable.
///
/// Variable `v` is `(a_v + b_v l) / q_v` on the segment, so that the monomial
/// `x^alpha` is `prod_v (a_v + b_v l)^(alpha_v) / prod_v q_v^(alpha_v)`.
struct GaussianLines {
    /// `q_v` of every variable.
    scales: Vec<Integer>,
    monomials: Vec<GaussianLine>,
    /// The exponent of every variable in every monomial of the table.
    exponents: Vec<Vec<u16>>,
    /// `q_v^k` of every variable for `k` up to its largest exponent.
    powers: Vec<Vec<Integer>>,
}

/// Componentwise maximum of two scale exponent vectors.
fn widest(a: &[i64], b: &[i64]) -> Vec<i64> {
    a.iter().zip(b).map(|(x, y)| *x.max(y)).collect()
}

/// `a + factor * b` of two scale exponent vectors.
fn added(a: &[i64], b: &[i64], factor: i64) -> Vec<i64> {
    a.iter().zip(b).map(|(x, y)| x + factor * y).collect()
}

impl GaussianLines {
    fn new(
        connection: &ExactConnection,
        start: &[(Integer, Integer)],
        direction: &[(Integer, Integer)],
        scales: &[Integer],
        needed: &[bool],
    ) -> Self {
        let variables = scales.len();
        let mut exponents = vec![vec![0_u16; variables]; needed.len()];
        for (index, &(parent, variable)) in connection.table.products.iter().enumerate() {
            let mut exponent = exponents[parent as usize].clone();
            exponent[variable as usize] += 1;
            exponents[index + 1] = exponent;
        }
        let mut monomials = vec![(Vec::new(), Vec::new()); needed.len()];
        monomials[0] = (vec![Integer::one()], Vec::new());
        for (index, &(parent, variable)) in connection.table.products.iter().enumerate() {
            let index = index + 1;
            if !needed[index] {
                continue;
            }
            let (a, b) = (&start[variable as usize], &direction[variable as usize]);
            let parent = &monomials[parent as usize];
            // parent * (a + b l)
            let constant = gaussian_scaled(parent, (&a.0, &a.1));
            let linear = gaussian_scaled(parent, (&b.0, &b.1));
            let shift = |line: &[Integer]| {
                if line.is_empty() {
                    Vec::new()
                } else {
                    std::iter::once(Integer::zero())
                        .chain(line.iter().cloned())
                        .collect()
                }
            };
            let mut real = constant.0;
            add_scaled(&mut real, &shift(&linear.0), &Integer::one());
            let mut imaginary = constant.1;
            add_scaled(&mut imaginary, &shift(&linear.1), &Integer::one());
            monomials[index] = (trimmed(real), trimmed(imaginary));
        }
        let powers = (0..variables)
            .map(|v| {
                let largest = exponents.iter().map(|e| e[v]).max().unwrap_or(0);
                let mut table = vec![Integer::one()];
                for _ in 0..largest {
                    let next = table.last().unwrap() * &scales[v];
                    table.push(next);
                }
                table
            })
            .collect();
        Self {
            scales: scales.to_vec(),
            monomials,
            exponents,
            powers,
        }
    }

    /// `q_v^k`.
    fn power(&self, variable: usize, k: u64) -> Integer {
        match self.powers[variable].get(k as usize) {
            Some(power) => power.clone(),
            None => self.scales[variable].pow(k),
        }
    }

    /// `prod_v q_v^(exponents_v)` of nonnegative exponents.
    fn product(&self, exponents: &[i64]) -> Integer {
        let mut result = Integer::one();
        for (variable, &k) in exponents.iter().enumerate() {
            debug_assert!(k >= 0, "a negative scale exponent in a numerator");
            if k > 0 && !self.scales[variable].is_one() {
                result = &result * &self.power(variable, k as u64);
            }
        }
        result
    }

    /// The degree of `polynomial` in every variable.
    fn degrees(&self, polynomial: &Polynomial) -> Vec<i64> {
        let mut result = vec![0_i64; self.scales.len()];
        for (index, _) in &polynomial.terms {
            for (target, &e) in result.iter_mut().zip(&self.exponents[*index as usize]) {
                *target = (*target).max(i64::from(e));
            }
        }
        result
    }

    /// `prod_v q_v^(target_v) p(x(l))`, for `target` at least the degrees of `p`.
    fn line_at(&self, polynomial: &Polynomial, target: &[i64]) -> GaussianLine {
        let mut real: Vec<Integer> = Vec::new();
        let mut imaginary: Vec<Integer> = Vec::new();
        let mut gap = vec![0_i64; target.len()];
        for (index, coefficient) in &polynomial.terms {
            for ((g, t), &e) in gap
                .iter_mut()
                .zip(target)
                .zip(&self.exponents[*index as usize])
            {
                *g = t - i64::from(e);
            }
            let multiplier = coefficient * &self.product(&gap);
            let (re, im) = &self.monomials[*index as usize];
            add_scaled(&mut real, re, &multiplier);
            add_scaled(&mut imaginary, im, &multiplier);
        }
        (trimmed(real), trimmed(imaginary))
    }

    /// `prod_v q_v^(deg_v p) p(x(l))` and the degrees `deg_v p`.
    fn line(&self, polynomial: &Polynomial) -> (GaussianLine, Vec<i64>) {
        let degrees = self.degrees(polynomial);
        (self.line_at(polynomial, &degrees), degrees)
    }
}

impl<'a> Segment<'a> {
    /// Restrict `connection` through `orders` epsilon orders to the straight
    /// segment between two points with Gaussian rational coordinates. A segment
    /// between real points is that of [`Self::new`], to the last bit.
    pub(crate) fn new_gaussian(
        connection: &'a ExactConnection,
        start: &[GaussianRational],
        end: &[GaussianRational],
        orders: usize,
        context: &RunContext,
    ) -> Result<Self> {
        Self::new_gaussian_scaled(connection, start, end, orders, false, context)
    }

    /// [`Self::new_gaussian`], with the denominator of every variable replaced
    /// by the common one of all coordinates if `common`: the same restriction
    /// in another normalization, which the tests compare exactly.
    pub(crate) fn new_gaussian_scaled(
        connection: &'a ExactConnection,
        start: &[GaussianRational],
        end: &[GaussianRational],
        orders: usize,
        common: bool,
        context: &RunContext,
    ) -> Result<Self> {
        if start.iter().chain(end).all(|(_, im)| im.is_zero()) {
            let real = |point: &[GaussianRational]| {
                point.iter().map(|(re, _)| re.clone()).collect::<Vec<_>>()
            };
            return Self::new(connection, &real(start), &real(end), orders, context);
        }
        context.cancellation.check()?;
        if start.len() != connection.variables.len() || end.len() != connection.variables.len() {
            return Err(Error::InvalidInput(
                "segment end points must give exactly the system variables".into(),
            ));
        }
        if orders > connection.orders {
            return Err(Error::InvalidInput(
                "exact connection holds fewer epsilon orders than requested".into(),
            ));
        }
        let direction = start
            .iter()
            .zip(end)
            .map(|(a, b)| (&b.0 - &a.0, &b.1 - &a.1))
            .collect::<Vec<_>>();
        // One denominator per variable: that of its start and its direction.
        let scales = start
            .iter()
            .zip(&direction)
            .map(|(a, d)| {
                [&a.0, &a.1, &d.0, &d.1]
                    .into_iter()
                    .fold(Integer::one(), |lcm, value| {
                        lcm.lcm(value.denominator_ref())
                    })
            })
            .collect::<Vec<_>>();
        let scales = if common {
            let lcm = scales
                .iter()
                .fold(Integer::one(), |lcm, scale| lcm.lcm(scale));
            vec![lcm; scales.len()]
        } else {
            scales
        };
        let integers = |point: &[GaussianRational]| {
            point
                .iter()
                .zip(&scales)
                .map(|((re, im), scale)| (scaled(re, scale), scaled(im, scale)))
                .collect::<Vec<_>>()
        };
        let (start, direction) = (integers(start), integers(&direction));
        let moving =
            |variable: usize| !(direction[variable].0.is_zero() && direction[variable].1.is_zero());
        let mut wanted = vec![false; connection.terms.len()];
        for position in &connection.positions {
            if position.order < orders {
                wanted[position.terms.clone()].fill(true);
            }
        }
        let mut numerator_needed = vec![false; connection.numerators.len()];
        for (term, &wanted) in connection.terms.iter().zip(&wanted) {
            for part in &term.parts {
                if wanted && moving(part.variable) {
                    numerator_needed[part.numerator] = true;
                }
            }
        }
        let factor_needed = connection
            .factor_orders
            .iter()
            .map(|&first| first < orders)
            .collect::<Vec<_>>();
        let singular_polynomials = || {
            connection
                .singular
                .iter()
                .filter(|polynomial| polynomial.order < orders)
        };
        let mut needed = vec![false; connection.table.degrees.len()];
        for (index, _) in connection
            .numerators
            .iter()
            .zip(&numerator_needed)
            .chain(connection.factors.iter().zip(&factor_needed))
            .filter(|(_, needed)| **needed)
            .map(|(polynomial, _)| polynomial)
            .chain(
                singular_polynomials()
                    .flat_map(|polynomial| [&polynomial.real, &polynomial.imaginary]),
            )
            .chain(
                connection
                    .roots
                    .iter()
                    .flat_map(|root| match &root.radicand {
                        Radicand::Real { .. } => Vec::new(),
                        Radicand::Complex {
                            real, imaginary, ..
                        } => vec![real, imaginary],
                    }),
            )
            .flat_map(|polynomial| &polynomial.terms)
        {
            needed[*index as usize] = true;
        }
        for index in (1..needed.len()).rev() {
            if needed[index] {
                needed[connection.table.products[index - 1].0 as usize] = true;
            }
        }
        let lines = GaussianLines::new(connection, &start, &direction, &scales, &needed);
        context.cancellation.check()?;
        let variables = scales.len();
        let unit = |variable: usize| {
            let mut unit = vec![0_i64; variables];
            unit[variable] = 1;
            unit
        };
        let on_surface = || {
            Error::InvalidInput(
                "straight path lies identically on a singular surface of the connection".into(),
            )
        };
        // The factors on the segment with their scale exponents, and those that
        // are complex there.
        let factor_lines = connection
            .factors
            .iter()
            .zip(&factor_needed)
            .map(|(polynomial, &needed)| needed.then(|| lines.line(polynomial)))
            .collect::<Vec<_>>();
        if factor_lines
            .iter()
            .flatten()
            .any(|((re, im), _)| re.is_empty() && im.is_empty())
        {
            return Err(on_surface());
        }
        // The scale exponents of a factor; zero for one that is not restricted
        // (whose line is one).
        let zero = vec![0_i64; variables];
        let factor_scales = factor_lines
            .iter()
            .map(|line| {
                line.as_ref()
                    .map_or_else(|| zero.clone(), |(_, scale)| scale.clone())
            })
            .collect::<Vec<_>>();
        let complex_factors = factor_lines
            .iter()
            .map(|line| line.as_ref().is_some_and(|((_, im), _)| !im.is_empty()))
            .collect::<Vec<_>>();
        let factors = factor_lines
            .iter()
            .map(|line| match line {
                None => vec![Integer::one()],
                Some(((re, im), _)) if im.is_empty() => re.clone(),
                Some(((re, im), _)) => {
                    let mut norm = product(re, re);
                    add_scaled(&mut norm, &product(im, im), &Integer::one());
                    trimmed(norm)
                }
            })
            .collect::<Vec<_>>();
        let conjugate = |factor: usize| {
            factor_lines[factor]
                .as_ref()
                .map(|((re, im), _)| (re.clone(), negated(im)))
        };
        // `prod conj(S_F F)^power` over the complex factors of a denominator.
        let mut conjugates = std::collections::HashMap::<Vec<(usize, u32)>, GaussianLine>::new();
        let mut conjugate_product = |denominator: &[(usize, u32)]| -> Option<GaussianLine> {
            let complex = denominator
                .iter()
                .filter(|(factor, _)| complex_factors[*factor])
                .copied()
                .collect::<Vec<_>>();
            if complex.is_empty() {
                return None;
            }
            Some(
                conjugates
                    .entry(complex.clone())
                    .or_insert_with(|| {
                        let mut result = (vec![Integer::one()], Vec::new());
                        for (factor, power) in complex {
                            let conjugate =
                                conjugate(factor).expect("a complex factor is restricted");
                            for _ in 0..power {
                                result = gaussian_product(&result, &conjugate);
                            }
                        }
                        result
                    })
                    .clone(),
            )
        };
        // A polynomial `real + i imaginary` with both parts at one scale.
        let pair = |real: &Polynomial, imaginary: &Polynomial| -> (GaussianLine, Vec<i64>) {
            let scale = widest(&lines.degrees(real), &lines.degrees(imaginary));
            let (a, b) = lines.line_at(real, &scale);
            let (c, d) = lines.line_at(imaginary, &scale);
            let mut re = a;
            add_scaled(&mut re, &d, &Integer::from(-1));
            let mut im = b;
            add_scaled(&mut im, &c, &Integer::one());
            ((trimmed(re), trimmed(im)), scale)
        };
        let singular = singular_polynomials()
            .map(|polynomial| {
                let (line, _) = pair(&polynomial.real, &polynomial.imaginary);
                if line.0.is_empty() && line.1.is_empty() {
                    return Err(on_surface());
                }
                Ok(line)
            })
            .collect::<Result<Vec<_>>>()?;
        let mut roots = Vec::with_capacity(connection.roots.len());
        for root in &connection.roots {
            let mut denominator = Vec::new();
            let (mut line, exponent) = match &root.radicand {
                Radicand::Real {
                    factors: powers, ..
                } => {
                    let mut line = (vec![Integer::one()], Vec::new());
                    let mut exponent = vec![0_i64; variables];
                    for &(factor, power) in powers {
                        let (restricted, scale) =
                            factor_lines[factor].as_ref().ok_or_else(|| {
                                Error::Numerical("a factor of a radicand is not restricted".into())
                            })?;
                        exponent = added(&exponent, scale, -i64::from(power));
                        if power > 0 {
                            for _ in 0..power {
                                line = gaussian_product(&line, restricted);
                            }
                        } else {
                            denominator.push((factor, power.unsigned_abs()));
                        }
                    }
                    (line, exponent)
                }
                Radicand::Complex {
                    real,
                    imaginary,
                    denominator: powers,
                    ..
                } => {
                    let (line, scale) = pair(real, imaginary);
                    let mut exponent = added(&zero, &scale, -1);
                    for &(factor, power) in powers {
                        exponent = added(&exponent, &factor_scales[factor], i64::from(power));
                        denominator.push((factor, power));
                    }
                    (line, exponent)
                }
            };
            if let Some(conjugates) = conjugate_product(&denominator) {
                line = gaussian_product(&line, &conjugates);
            }
            if line.0.is_empty() && line.1.is_empty() {
                return Err(Error::InvalidInput(
                    "straight path lies identically on a root branch locus".into(),
                ));
            }
            roots.push(LineRoot {
                real: line.0,
                imaginary: line.1,
                denominator,
                exponent,
            });
        }
        let mut numerator_lines = Vec::with_capacity(connection.numerators.len());
        for (index, (polynomial, &needed)) in connection
            .numerators
            .iter()
            .zip(&numerator_needed)
            .enumerate()
        {
            if index % 64 == 0 {
                context.cancellation.check()?;
            }
            numerator_lines.push(if needed {
                lines.line(polynomial)
            } else {
                ((Vec::new(), Vec::new()), zero.clone())
            });
        }
        let mut numerators = Vec::with_capacity(connection.terms.len());
        for (index, (term, &wanted)) in connection.terms.iter().zip(&wanted).enumerate() {
            if index % 64 == 0 {
                context.cancellation.check()?;
            }
            if !wanted {
                numerators.push(LineNumerator::default());
                continue;
            }
            // Every moving part with its restricted line and the scale of
            // `part * dx_v/dl`: the numerator's, its complement factors' and
            // `q_v` of the direction `b_v / q_v`.
            let mut parts = Vec::new();
            for part in term.parts.iter().filter(|part| moving(part.variable)) {
                let ((re, im), scale) = &numerator_lines[part.numerator];
                if re.is_empty() && im.is_empty() {
                    continue;
                }
                let mut line = (re.clone(), im.clone());
                let mut scale = added(scale, &unit(part.variable), 1);
                for &(factor, power) in &part.complement {
                    if let Some((restricted, factor_scale)) = &factor_lines[factor] {
                        for _ in 0..power {
                            line = gaussian_product(&line, restricted);
                        }
                        scale = added(&scale, factor_scale, i64::from(power));
                    }
                }
                parts.push((part, line, scale));
            }
            let common = parts
                .iter()
                .fold(zero.clone(), |common, (_, _, scale)| widest(&common, scale));
            let mut total: GaussianLine = (Vec::new(), Vec::new());
            for (part, line, scale) in &parts {
                let multiplier = &part.multiplier * &lines.product(&added(&common, scale, -1));
                let (re, im) = &direction[part.variable];
                let scaled = gaussian_scaled(line, (&(&multiplier * re), &(&multiplier * im)));
                add_scaled(&mut total.0, &scaled.0, &Integer::one());
                add_scaled(&mut total.1, &scaled.1, &Integer::one());
            }
            let mut total = (trimmed(total.0), trimmed(total.1));
            if total.0.is_empty() && total.1.is_empty() {
                numerators.push(LineNumerator::default());
                continue;
            }
            if let Some(conjugates) = conjugate_product(&term.denominator) {
                total = gaussian_product(&total, &conjugates);
            }
            // The value is `total / prod lines^n` times
            // `prod_v q_v^(sum_F n deg_v F - common_v)`: the conjugates of the
            // complex factors in the numerator and their norms in the
            // denominator leave one power of their scales.
            let power = term
                .denominator
                .iter()
                .fold(added(&zero, &common, -1), |power, &(factor, n)| {
                    added(&power, &factor_scales[factor], i64::from(n))
                });
            numerators.push(LineNumerator {
                coefficients: total.0,
                imaginary: total.1,
                power,
            });
        }
        Ok(Self {
            connection,
            scales,
            factors,
            numerators,
            singular,
            radicands: vec![None; connection.roots.len()],
            complex: Some(ComplexSegment { roots }),
        })
    }
}

#[cfg(test)]
#[path = "segment_tests.rs"]
mod tests;
