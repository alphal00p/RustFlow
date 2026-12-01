//! Exact restriction of an [`ExactConnection`] to a straight segment.
//!
//! On `x(l) = x0 + l d` with rational `x0` and `d`, every variable is
//! `x_v = (a_v + b_v l) / q` with integers `a_v`, `b_v` and one common positive
//! denominator `q`. A polynomial of total degree `D` is then `q^-D` times a
//! polynomial in `l` with integer coefficients, which is formed without any
//! rational arithmetic or greatest common divisor: the integer polynomials of
//! all monomials are tabulated once per segment, and each numerator or factor is
//! an integer combination of them.
use super::connection::{ExactConnection, Polynomial};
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

/// The numerator of one term of a matrix entry on a segment.
#[derive(Clone, Debug, Default)]
pub(crate) struct LineNumerator {
    /// Integer coefficients of the powers of the segment parameter; empty for
    /// a term that vanishes identically on the segment.
    pub(crate) coefficients: Vec<Integer>,
    /// The power of the common denominator `q` that multiplies the term (see
    /// [`Segment`]).
    pub(crate) power: i64,
}

/// Real and imaginary part of a polynomial along a segment, and its degree there.
type LineRadicand = (Vec<Integer>, Vec<Integer>, usize);

/// An [`ExactConnection`] restricted to a segment.
///
/// The `dl` component of one term is
///
/// ```text
/// i^imaginary * constant * monomial * q^power * numerator(l)
///     / prod_a factors_a(l)^(n_a)
/// ```
#[derive(Debug)]
pub(crate) struct Segment<'a> {
    pub(crate) connection: &'a ExactConnection,
    /// The common denominator `q`.
    pub(crate) scale: Integer,
    /// `q^degree F_a(x(l))` of every factor; one for a factor of other epsilon
    /// orders.
    pub(crate) factors: Vec<Vec<Integer>>,
    /// Of every term, in the order of the connection; empty for a term whose
    /// epsilon order is not needed.
    pub(crate) numerators: Vec<LineNumerator>,
    /// Real and imaginary parts of every singular polynomial of these epsilon
    /// orders, up to one positive constant.
    pub(crate) singular: Vec<(Vec<Integer>, Vec<Integer>)>,
    /// Real and imaginary parts of the numerator `q^degree (A + i B)` of every
    /// complex radicand with its degree, in the order of the roots.
    pub(crate) radicands: Vec<Option<LineRadicand>>,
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
                power: denominator_degree as i64 - degree as i64 - 1,
            });
        }
        Ok(Self {
            connection,
            scale,
            factors,
            numerators,
            singular,
            radicands,
        })
    }
}

#[cfg(test)]
#[path = "segment_tests.rs"]
mod tests;
